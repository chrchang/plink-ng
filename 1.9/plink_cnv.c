// This file is part of PLINK 1.9, copyright (C) 2005-2026 Shaun Purcell,
// Christopher Chang.
//
// This program is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
//
// This program is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with this program.  If not, see <http://www.gnu.org/licenses/>.

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "plink_common.h"

#include "plink_cluster.h"
#include "plink_cnv.h"
#include "plink_data.h"
#include "plink_filter.h"
#include "plink_misc.h"

// Segmental CNV analysis, ported from PLINK 1.07's cnv.cpp/cnvqt.cpp (plus
// the parts of segment.cpp and homozyg.cpp they relied on).
//
// Conventions:
// * A .cnv segment covers every .cnv.map position p with BP1 <= p <= BP2.
//   (PLINK 1.07 required BP1 and BP2 to both be .cnv.map positions; that's
//   always the case for a .cnv.map generated from a superset of the .cnv
//   file, and then the two definitions agree.)  A segment that covers no
//   .cnv.map position is dropped.
// * Segment length is BP2 - BP1, as in PLINK 1.07: the KB values in
//   .cnv.indiv and --cnv-kb/--cnv-max-kb both use it.
// * Segment/region intersection is inclusive on both ends, for --cnv-count
//   as well as --cnv-intersect/--cnv-exclude.  (PLINK 1.07's --cnv-count used
//   a strict comparison, so a segment that only shared an endpoint with a
//   region wasn't counted.)
// * Association and burden tests only use samples with a nonmissing
//   phenotype; .cnv.indiv and --cnv-write cover all samples that pass the
//   sample filters.

int32_t cnv_subset_load(char* subset_fname, char** subset_list_ptr, uintptr_t* subset_ct_ptr, uintptr_t* max_subset_name_len_ptr) {
  FILE* subset_file = nullptr;
  uintptr_t subset_ct = 0;
  uintptr_t max_subset_name_len = 0;
  int32_t retval = open_and_size_string_list(subset_fname, &subset_file, &subset_ct, &max_subset_name_len);
  if (retval) {
    goto cnv_subset_load_ret_1;
  }
  if (!subset_ct) {
    logerrprint("Error: Empty --cnv-subset file.\n");
    goto cnv_subset_load_ret_INVALID_FORMAT;
  }
#ifndef __LP64__
  if (((uint64_t)subset_ct) * max_subset_name_len > 0x7fffffffLLU) {
    goto cnv_subset_load_ret_NOMEM;
  }
#endif
  if (bigstack_alloc_c(subset_ct * max_subset_name_len, subset_list_ptr)) {
    goto cnv_subset_load_ret_NOMEM;
  }
  retval = load_string_list(&subset_file, max_subset_name_len, *subset_list_ptr);
  qsort(*subset_list_ptr, subset_ct, max_subset_name_len, strcmp_casted);
  *subset_ct_ptr = subset_ct;
  *max_subset_name_len_ptr = max_subset_name_len;
  while (0) {
  cnv_subset_load_ret_NOMEM:
    retval = RET_NOMEM;
    break;
  cnv_subset_load_ret_INVALID_FORMAT:
    retval = RET_INVALID_FORMAT;
    break;
  }
 cnv_subset_load_ret_1:
  fclose_cond(subset_file);
  return retval;
}

const char* cnv_intersect_filter_type_to_str(uint32_t intersect_filter_type) {
  if (intersect_filter_type & CNV_INTERSECT) {
    return "--cnv-intersect file";
  } else if (intersect_filter_type & CNV_EXCLUDE) {
    return "--cnv-exclude file";
  } else {
    return "--cnv-count file";
  }
}

// log_2(chrom_code_end) + 18 must not exceed 32 (historical limit, kept so
// that .cnv.map files usable by older builds stay usable)
#define CNV_CHROM_CODE_END_MAX (1 << 14)

typedef struct {
  uint32_t chrom_idx;
  uint32_t start;
  uint32_t end;
  uint32_t line_idx;
  char* name;
} Cnv_region;

typedef struct {
  Cnv_region* regions;
  // cummax_end[i] = max(regions[j].end) over j in [chrom start, i]
  uint32_t* cummax_end;
  // regions on chromosome c are [chrom_start[c], chrom_start[c + 1])
  uintptr_t* chrom_start;
  uint32_t chrom_code_end;
  uint32_t region_ct;
} Cnv_region_list;

static int32_t cnv_region_cmp(const void* aa, const void* bb) {
  const Cnv_region* r1 = (const Cnv_region*)aa;
  const Cnv_region* r2 = (const Cnv_region*)bb;
  if (r1->chrom_idx != r2->chrom_idx) {
    return (r1->chrom_idx < r2->chrom_idx)? -1 : 1;
  }
  if (r1->start != r2->start) {
    return (r1->start < r2->start)? -1 : 1;
  }
  if (r1->end != r2->end) {
    return (r1->end < r2->end)? -1 : 1;
  }
  return (r1->line_idx < r2->line_idx)? -1 : (r1->line_idx > r2->line_idx);
}

int32_t cnv_intersect_load(uint32_t intersect_filter_type, char* intersect_filter_fname, char* subset_list, uintptr_t subset_ct, uintptr_t max_subset_name_len, int32_t marker_pos_start, int32_t marker_pos_end, uint32_t allow_extra_chroms, Chrom_info* chrom_info_ptr, Cnv_region_list* rlp) {
  // Region list format: CHR, BP1, BP2, [name], ...
  // Regions with identical (CHR, BP1, BP2) are collapsed, keeping the first
  // one's name; this matches PLINK 1.07.  Unnamed regions are given names of
  // the form REGION-<1-based line number>.
  FILE* intersect_file = nullptr;
  const char* cift_str = cnv_intersect_filter_type_to_str(intersect_filter_type);
  uintptr_t* chrom_mask = chrom_info_ptr->chrom_mask;
  uintptr_t line_idx = 0;
  uintptr_t reverse_warning_ct = 0;
  uintptr_t region_ct = 0;
  uintptr_t name_bytes = 0;
  Cnv_region* regions = nullptr;
  char* name_buf = nullptr;
  int32_t retval = 0;
  {
    if (fopen_checked(intersect_filter_fname, "r", &intersect_file)) {
      goto cnv_intersect_load_ret_OPEN_FAIL;
    }
    // Pass 1: validate, count regions, and size the name buffer.
    // Pass 2: fill.
    for (uint32_t pass_idx = 0; pass_idx < 2; pass_idx++) {
      if (pass_idx) {
        if (!region_ct) {
          if (subset_ct) {
            logerrprint("Warning: All intervals filtered out by --cnv-subset.\n");
            break;
          }
          snprintf(g_logbuf, LOGBUFLEN, "Error: Empty %s.\n", cift_str);
          goto cnv_intersect_load_ret_INVALID_FORMAT_2;
        }
        regions = (Cnv_region*)bigstack_alloc(region_ct * sizeof(Cnv_region));
        if ((!regions) || bigstack_alloc_c(name_bytes, &name_buf)) {
          goto cnv_intersect_load_ret_NOMEM;
        }
        rewind(intersect_file);
        line_idx = 0;
        region_ct = 0;
      }
      while (fgets(g_textbuf, MAXLINELEN, intersect_file)) {
        line_idx++;
        if (!g_textbuf[MAXLINELEN - 1]) {
          snprintf(g_logbuf, LOGBUFLEN, "Error: Line %" PRIuPTR " of %s is pathologically long.\n", line_idx, cift_str);
          goto cnv_intersect_load_ret_INVALID_FORMAT_2;
        }
        char* textbuf_first_token = skip_initial_spaces(g_textbuf);
        if (is_eoln_kns(*textbuf_first_token)) {
          continue;
        }
        char* first_token_end = token_endnn(textbuf_first_token);
        char* col3_ptr = next_token_mult(first_token_end, 2);
        if (no_more_tokens_kns(col3_ptr)) {
          snprintf(g_logbuf, LOGBUFLEN, "Error: Line %" PRIuPTR " of %s has fewer tokens than expected.\n", line_idx, cift_str);
          goto cnv_intersect_load_ret_INVALID_FORMAT_2;
        }
        const uint32_t chrom_name_slen = (uintptr_t)(first_token_end - textbuf_first_token);
        *first_token_end = '\0';
        int32_t cur_chrom_code = get_chrom_code(textbuf_first_token, chrom_info_ptr, chrom_name_slen);
        if (cur_chrom_code < 0) {
          retval = try_to_add_chrom_name(textbuf_first_token, cift_str, line_idx, chrom_name_slen, allow_extra_chroms, &cur_chrom_code, chrom_info_ptr);
          if (retval) {
            goto cnv_intersect_load_ret_1;
          }
          if (cur_chrom_code >= CNV_CHROM_CODE_END_MAX) {
            logerrprint("Error: Too many distinct nonstandard chromosome/contig names for CNV module.\n");
            goto cnv_intersect_load_ret_INVALID_FORMAT;
          }
        }
        if (!IS_SET(chrom_mask, (uint32_t)cur_chrom_code)) {
          continue;
        }
        uint32_t range_start;
        uint32_t range_end;
        if (scan_uint_defcap(skip_initial_spaces(&(first_token_end[1])), &range_start) || scan_uint_defcap(col3_ptr, &range_end)) {
          snprintf(g_logbuf, LOGBUFLEN, "Error: Invalid bp coordinate on line %" PRIuPTR " of %s.\n", line_idx, cift_str);
          goto cnv_intersect_load_ret_INVALID_FORMAT_2;
        }
        if (range_end < range_start) {
          if (!pass_idx) {
            if (!reverse_warning_ct) {
              LOGERRPRINTF("Warning: End of range before start of range on line %" PRIuPTR " of\n%s.\n", line_idx, cift_str);
            }
            reverse_warning_ct++;
          }
          const uint32_t uii = range_start;
          range_start = range_end;
          range_end = uii;
        }
        if ((marker_pos_start > (int32_t)range_end) || ((marker_pos_end != -1) && (marker_pos_end < (int32_t)range_start))) {
          continue;
        }
        char* name_start = next_token(col3_ptr);
        uint32_t name_slen = 0;
        if (!no_more_tokens_kns(name_start)) {
          name_slen = strlen_se(name_start);
        }
        if (subset_ct) {
          if ((!name_slen) || (bsearch_str(name_start, name_slen, subset_list, max_subset_name_len, subset_ct) == -1)) {
            continue;
          }
        }
        if (!pass_idx) {
          if (!name_slen) {
            // "REGION-" + up to 10 digits
            name_slen = 17;
          }
          name_bytes += name_slen + 1;
        } else {
          Cnv_region* cur_region = &(regions[region_ct]);
          cur_region->chrom_idx = (uint32_t)cur_chrom_code;
          cur_region->start = range_start;
          cur_region->end = range_end;
          cur_region->line_idx = line_idx;
          cur_region->name = name_buf;
          if (name_slen) {
            name_buf = memcpyax(name_buf, name_start, name_slen, '\0');
          } else {
            name_buf = uint32toa_x(line_idx, '\0', memcpyl3a(memcpya(name_buf, "REGI", 4), "ON-"));
          }
        }
        region_ct++;
      }
      if (!feof(intersect_file)) {
        goto cnv_intersect_load_ret_READ_FAIL;
      }
    }
    if (reverse_warning_ct > 1) {
      LOGPRINTF("(%" PRIuPTR " subsequent line%s with [end of range] < [start of range].)\n", reverse_warning_ct - 1, (reverse_warning_ct == 2)? "" : "s");
    }
    const uint32_t chrom_code_end = chrom_info_ptr->max_code + 1 + chrom_info_ptr->name_ct;
    rlp->chrom_code_end = chrom_code_end;
    if (bigstack_alloc_ul(chrom_code_end + 1, &(rlp->chrom_start))) {
      goto cnv_intersect_load_ret_NOMEM;
    }
    if (!region_ct) {
      fill_ulong_zero(chrom_code_end + 1, rlp->chrom_start);
      rlp->regions = nullptr;
      rlp->cummax_end = nullptr;
      rlp->region_ct = 0;
      goto cnv_intersect_load_ret_1;
    }
    qsort(regions, region_ct, sizeof(Cnv_region), cnv_region_cmp);
    uintptr_t write_idx = 1;
    for (uintptr_t read_idx = 1; read_idx < region_ct; read_idx++) {
      const Cnv_region* prev_region = &(regions[write_idx - 1]);
      const Cnv_region* cur_region = &(regions[read_idx]);
      if ((cur_region->chrom_idx != prev_region->chrom_idx) || (cur_region->start != prev_region->start) || (cur_region->end != prev_region->end)) {
        regions[write_idx++] = *cur_region;
      }
    }
    if (write_idx < region_ct) {
      LOGPRINTF("Note: %" PRIuPTR " duplicate region%s in %s ignored.\n", region_ct - write_idx, (region_ct - write_idx == 1)? "" : "s", cift_str);
    }
    region_ct = write_idx;
    if (bigstack_alloc_ui(region_ct, &(rlp->cummax_end))) {
      goto cnv_intersect_load_ret_NOMEM;
    }
    uint32_t* cummax_end = rlp->cummax_end;
    uintptr_t* chrom_start = rlp->chrom_start;
    uint32_t cur_chrom = 0;
    chrom_start[0] = 0;
    uint32_t cur_max = 0;
    for (uintptr_t region_idx = 0; region_idx < region_ct; region_idx++) {
      const uint32_t chrom_idx = regions[region_idx].chrom_idx;
      if (chrom_idx != cur_chrom) {
        while (cur_chrom < chrom_idx) {
          chrom_start[++cur_chrom] = region_idx;
        }
        cur_max = 0;
      }
      if (regions[region_idx].end > cur_max) {
        cur_max = regions[region_idx].end;
      }
      cummax_end[region_idx] = cur_max;
    }
    while (cur_chrom < chrom_code_end) {
      chrom_start[++cur_chrom] = region_ct;
    }
    rlp->regions = regions;
    rlp->region_ct = region_ct;
    LOGPRINTF("%" PRIuPTR " region%s loaded from %s.\n", region_ct, (region_ct == 1)? "" : "s", cift_str);
  }
  while (0) {
  cnv_intersect_load_ret_NOMEM:
    retval = RET_NOMEM;
    break;
  cnv_intersect_load_ret_OPEN_FAIL:
    retval = RET_OPEN_FAIL;
    break;
  cnv_intersect_load_ret_READ_FAIL:
    retval = RET_READ_FAIL;
    break;
  cnv_intersect_load_ret_INVALID_FORMAT_2:
    logerrprintb();
  cnv_intersect_load_ret_INVALID_FORMAT:
    retval = RET_INVALID_FORMAT;
    break;
  }
 cnv_intersect_load_ret_1:
  fclose_cond(intersect_file);
  return retval;
}

// Returns the number of regions which intersect [seg_start, seg_end] under
// the given overlap rule (stopping after the first one if stop_at_first is
// set).  If match_idxs is non-null, the matching region indices are saved
// there.
static uint32_t cnv_region_matches(const Cnv_region_list* rlp, uint32_t chrom_idx, uint32_t seg_start, uint32_t seg_end, uint32_t overlap_type, double overlap_val, uint32_t stop_at_first, uint32_t* match_idxs) {
  if ((!rlp->region_ct) || (chrom_idx >= rlp->chrom_code_end)) {
    return 0;
  }
  const Cnv_region* regions = rlp->regions;
  const uint32_t* cummax_end = rlp->cummax_end;
  const uintptr_t chrom_first = rlp->chrom_start[chrom_idx];
  // binary search for the number of regions with start <= seg_end
  uintptr_t lbound = chrom_first;
  uintptr_t ubound = rlp->chrom_start[chrom_idx + 1];
  while (lbound < ubound) {
    const uintptr_t midpoint = (lbound + ubound) / 2;
    if (regions[midpoint].start <= seg_end) {
      lbound = midpoint + 1;
    } else {
      ubound = midpoint;
    }
  }
  uint32_t match_ct = 0;
  const double seg_size = (double)(1 + seg_end - seg_start);
  for (uintptr_t region_idx = lbound; region_idx > chrom_first; ) {
    --region_idx;
    if (cummax_end[region_idx] < seg_start) {
      break;
    }
    const Cnv_region* cur_region = &(regions[region_idx]);
    const uint32_t region_start = cur_region->start;
    const uint32_t region_end = cur_region->end;
    if (region_end < seg_start) {
      continue;
    }
    // now region_start <= seg_end and region_end >= seg_start
    if (overlap_type == CNV_DISRUPT) {
      // segment endpoint within region
      if (((seg_start < region_start) || (seg_start > region_end)) && ((seg_end < region_start) || (seg_end > region_end))) {
        continue;
      }
    } else if (overlap_type) {
      const uint32_t larger_start = (region_start > seg_start)? region_start : seg_start;
      const uint32_t smaller_end = (region_end < seg_end)? region_end : seg_end;
      const double numerator = (double)(1 + smaller_end - larger_start);
      double denominator;
      if (overlap_type == CNV_OVERLAP_REGION) {
        denominator = (double)(1 + region_end - region_start);
      } else if (overlap_type == CNV_OVERLAP_UNION) {
        const uint32_t smaller_start = (region_start < seg_start)? region_start : seg_start;
        const uint32_t larger_end = (region_end > seg_end)? region_end : seg_end;
        denominator = (double)(1 + larger_end - smaller_start);
      } else {
        denominator = seg_size;
      }
      // PLINK 1.07 tolerance
      if (numerator / denominator + 1e-6 < overlap_val) {
        continue;
      }
    }
    if (match_idxs) {
      match_idxs[match_ct] = region_idx;
    }
    ++match_ct;
    if (stop_at_first) {
      break;
    }
  }
  return match_ct;
}

typedef struct {
  uint32_t sample_uidx;
  uint32_t chrom_idx;
  uint32_t bp1;
  uint32_t bp2;
  uint32_t first_marker;
  uint32_t last_marker;
  uint32_t region_ct;
  uint32_t line_idx;
  uint32_t copy_ct;
  // --cnv-freq-method2 count
  uint32_t freq;
} Cnv_seg;

typedef struct {
  uint32_t min_col_ct; // minimum number of columns after IID
  uint32_t min_seglen;
  uint32_t max_seglen;
  double min_score;
  double max_score;
  uint32_t min_sites;
  uint32_t max_sites;
  uint32_t cnv_calc_type;
  int32_t marker_pos_start;
  int32_t marker_pos_end;
  uint32_t allow_extra_chroms;
  uint32_t ignore_chrom_mask;
  uint32_t intersect_filter_type;
  uint32_t overlap_type;
  double overlap_val;
  const Cnv_region_list* rlp;
} Cnv_line_filter;

#define CNV_LINE_FILTERED 0
#define CNV_LINE_REGION_FILTERED 1
#define CNV_LINE_SKIPPED_CHROM 2
#define CNV_LINE_KEPT 3

// chrom_ptr must point to the CHR column.  On success, *status_ptr is set to
// one of the CNV_LINE_... values; if it's CNV_LINE_KEPT, the chromosome,
// position, copy count, and (with --cnv-count) region count fields of
// *seg_ptr are filled.
static int32_t cnv_parse_line(char* chrom_ptr, uintptr_t line_idx, const Cnv_line_filter* lfp, Chrom_info* chrom_info_ptr, Cnv_seg* seg_ptr, uint32_t* status_ptr) {
  int32_t retval = 0;
  {
    if (no_more_tokens_kns(next_token_mult(chrom_ptr, lfp->min_col_ct - 1))) {
      snprintf(g_logbuf, LOGBUFLEN, "Error: Line %" PRIuPTR " of .cnv file has fewer tokens than expected.\n", line_idx);
      goto cnv_parse_line_ret_INVALID_FORMAT_2;
    }
    char* chrom_end = token_endnn(chrom_ptr);
    const uint32_t chrom_name_slen = (uintptr_t)(chrom_end - chrom_ptr);
    const char orig_char = *chrom_end;
    *chrom_end = '\0';
    int32_t cur_chrom_code = get_chrom_code(chrom_ptr, chrom_info_ptr, chrom_name_slen);
    if (cur_chrom_code < 0) {
      retval = try_to_add_chrom_name(chrom_ptr, ".cnv file", line_idx, chrom_name_slen, lfp->allow_extra_chroms, &cur_chrom_code, chrom_info_ptr);
      if (retval) {
        goto cnv_parse_line_ret_1;
      }
      if (cur_chrom_code >= CNV_CHROM_CODE_END_MAX) {
        logerrprint("Error: Too many distinct nonstandard chromosome/contig names for CNV module.\n");
        goto cnv_parse_line_ret_INVALID_FORMAT;
      }
    }
    *chrom_end = orig_char;
    const uint32_t chrom_idx = (uint32_t)cur_chrom_code;
    char* bp1_ptr = skip_initial_spaces(chrom_end);
    char* bp2_ptr = next_token(bp1_ptr);
    uint32_t seg_start;
    uint32_t seg_end;
    if (scan_uint_defcap(bp1_ptr, &seg_start) || scan_uint_defcap(bp2_ptr, &seg_end)) {
      snprintf(g_logbuf, LOGBUFLEN, "Error: Invalid bp coordinate on line %" PRIuPTR " of .cnv file.\n", line_idx);
      goto cnv_parse_line_ret_INVALID_FORMAT_2;
    }
    if (seg_end < seg_start) {
      snprintf(g_logbuf, LOGBUFLEN, "Error: Segment end coordinate smaller than segment start on line %" PRIuPTR " of\n.cnv file.\n", line_idx);
      goto cnv_parse_line_ret_INVALID_FORMAT_2;
    }
    char* type_ptr = next_token(bp2_ptr);
    uint32_t copy_ct = 0xffffffffU;
    if (lfp->min_col_ct >= 4) {
      if (scan_uint_defcap(type_ptr, &copy_ct)) {
        snprintf(g_logbuf, LOGBUFLEN, "Error: Invalid variant copy count on line %" PRIuPTR " of .cnv file.\n", line_idx);
        goto cnv_parse_line_ret_INVALID_FORMAT_2;
      }
    }
    double score = 0.0;
    char* score_ptr = nullptr;
    if (lfp->min_col_ct >= 5) {
      score_ptr = next_token(type_ptr);
      if (scan_double(score_ptr, &score)) {
        snprintf(g_logbuf, LOGBUFLEN, "Error: Invalid confidence score on line %" PRIuPTR " of .cnv file.\n", line_idx);
        goto cnv_parse_line_ret_INVALID_FORMAT_2;
      }
    }
    uint32_t sites = 0;
    if (lfp->min_col_ct >= 6) {
      if (scan_uint_defcap(next_token(score_ptr), &sites)) {
        snprintf(g_logbuf, LOGBUFLEN, "Error: Invalid probe count on line %" PRIuPTR " of .cnv file.\n", line_idx);
        goto cnv_parse_line_ret_INVALID_FORMAT_2;
      }
    }
    if ((!lfp->ignore_chrom_mask) && (!IS_SET(chrom_info_ptr->chrom_mask, chrom_idx))) {
      *status_ptr = CNV_LINE_SKIPPED_CHROM;
      goto cnv_parse_line_ret_1;
    }
    *status_ptr = CNV_LINE_FILTERED;
    if ((lfp->marker_pos_start > (int32_t)seg_start) || ((lfp->marker_pos_end != -1) && (lfp->marker_pos_end < (int32_t)seg_end))) {
      goto cnv_parse_line_ret_1;
    }
    const uint32_t seglen = seg_end - seg_start;
    if ((seglen < lfp->min_seglen) || (seglen > lfp->max_seglen)) {
      goto cnv_parse_line_ret_1;
    }
    if (lfp->cnv_calc_type & CNV_DEL) {
      if (copy_ct > 1) {
        goto cnv_parse_line_ret_1;
      }
    } else if (lfp->cnv_calc_type & CNV_DUP) {
      if (copy_ct < 3) {
        goto cnv_parse_line_ret_1;
      }
    }
    if ((score < lfp->min_score) || (score > lfp->max_score)) {
      goto cnv_parse_line_ret_1;
    }
    if ((sites < lfp->min_sites) || (sites > lfp->max_sites)) {
      goto cnv_parse_line_ret_1;
    }
    uint32_t region_ct = 0;
    const uint32_t intersect_filter_type = lfp->intersect_filter_type;
    if (intersect_filter_type) {
      region_ct = cnv_region_matches(lfp->rlp, chrom_idx, seg_start, seg_end, lfp->overlap_type, lfp->overlap_val, !(intersect_filter_type & CNV_COUNT), nullptr);
      if (((intersect_filter_type & CNV_INTERSECT) && (!region_ct)) || ((intersect_filter_type & CNV_EXCLUDE) && region_ct)) {
        *status_ptr = CNV_LINE_REGION_FILTERED;
        goto cnv_parse_line_ret_1;
      }
    }
    seg_ptr->chrom_idx = chrom_idx;
    seg_ptr->bp1 = seg_start;
    seg_ptr->bp2 = seg_end;
    seg_ptr->copy_ct = copy_ct;
    seg_ptr->region_ct = (intersect_filter_type & CNV_COUNT)? region_ct : 0;
    *status_ptr = CNV_LINE_KEPT;
  }
  while (0) {
  cnv_parse_line_ret_INVALID_FORMAT_2:
    logerrprintb();
  cnv_parse_line_ret_INVALID_FORMAT:
    retval = RET_INVALID_FORMAT;
    break;
  }
 cnv_parse_line_ret_1:
  return retval;
}

// Loads the next nonempty line into g_textbuf.  Returns a pointer to its first
// token, or nullptr at EOF (*retval_ptr is set on read failure or long line).
static char* cnv_next_line(FILE* cnvfile, uintptr_t* line_idx_ptr, int32_t* retval_ptr) {
  while (fgets(g_textbuf, MAXLINELEN, cnvfile)) {
    ++(*line_idx_ptr);
    if (!g_textbuf[MAXLINELEN - 1]) {
      LOGERRPRINTF("Error: Line %" PRIuPTR " of .cnv file is pathologically long.\n", *line_idx_ptr);
      *retval_ptr = RET_INVALID_FORMAT;
      return nullptr;
    }
    char* first_token = skip_initial_spaces(g_textbuf);
    if (!is_eoln_kns(*first_token)) {
      return first_token;
    }
  }
  if (!feof(cnvfile)) {
    *retval_ptr = RET_READ_FAIL;
  }
  return nullptr;
}

// Returns 1 if this is a header line (first token "FID") which should be
// skipped.  Only the first nonempty line can be a header.
static uint32_t cnv_is_header(const char* first_token) {
  return (strlen_se(first_token) == 3) && (!memcmp(first_token, "FID", 3));
}

int32_t cnv_make_map_write(FILE* new_mapfile, Chrom_info* chrom_info_ptr, uint32_t chrom_idx, uint32_t bp_pos, uintptr_t* max_marker_id_len_ptr) {
  char* wptr = chrom_name_write(chrom_info_ptr, chrom_idx, g_textbuf);
  char* wptr2 = memcpya(wptr, "\tp", 2);
  uintptr_t cur_marker_id_len;
  // this just needs to be an arbitrary unique name, so it's fine if we don't
  // use chrom_name_write() here
  wptr2 = uint32toa_x(chrom_idx, '-', wptr2);
  wptr2 = uint32toa(bp_pos, wptr2);
  cur_marker_id_len = (uintptr_t)(wptr2 - wptr);
  if (cur_marker_id_len > (*max_marker_id_len_ptr)) {
    // includes an extra character at the start, to compensate for missing
    // terminal null
    *max_marker_id_len_ptr = cur_marker_id_len;
  }
  wptr2 = memcpyl3a(wptr2, "\t0\t");
  wptr2 = uint32toa_x(bp_pos, '\n', wptr2);
  return fwrite_checked(g_textbuf, wptr2 - g_textbuf, new_mapfile);
}

int32_t cnv_make_map(FILE* cnvfile, char* new_mapname, uint32_t make_map_long, const Cnv_line_filter* lfp, Chrom_info* chrom_info_ptr, uintptr_t* max_marker_id_len_ptr, uint32_t* marker_chrom_start) {
  int64_t* marker_pos_arr = (int64_t*)g_bigstack_base;
  FILE* new_mapfile = nullptr;
  uintptr_t raw_marker_ct = 0;
  uint32_t distinct_marker_ct = 1;
  uintptr_t line_idx = 0;
  int32_t retval = 0;
  {
    logprintb();
    if (fopen_checked(new_mapname, "w", &new_mapfile)) {
      goto cnv_make_map_ret_OPEN_FAIL;
    }
    rewind(cnvfile);
    const uintptr_t max_marker_ct = bigstack_left() / sizeof(int64_t);
    uint32_t is_first_line = 1;
    while (1) {
      char* first_token = cnv_next_line(cnvfile, &line_idx, &retval);
      if (!first_token) {
        if (retval) {
          logprint("\n");
          goto cnv_make_map_ret_1;
        }
        break;
      }
      if (is_first_line) {
        is_first_line = 0;
        if (cnv_is_header(first_token)) {
          continue;
        }
      }
      char* chrom_ptr = next_token_mult(first_token, 2);
      if (no_more_tokens_kns(chrom_ptr)) {
        logprint("\n");
        LOGERRPRINTF("Error: Line %" PRIuPTR " of .cnv file has fewer tokens than expected.\n", line_idx);
        goto cnv_make_map_ret_INVALID_FORMAT;
      }
      Cnv_seg cur_seg;
      uint32_t line_status;
      retval = cnv_parse_line(chrom_ptr, line_idx, lfp, chrom_info_ptr, &cur_seg, &line_status);
      if (retval) {
        goto cnv_make_map_ret_1;
      }
      if (line_status != CNV_LINE_KEPT) {
        continue;
      }
      if (raw_marker_ct + 3 > max_marker_ct) {
        goto cnv_make_map_ret_NOMEM;
      }
      const uint64_t chrom_high = ((uint64_t)cur_seg.chrom_idx) << 32;
      marker_pos_arr[raw_marker_ct++] = (int64_t)(chrom_high | cur_seg.bp1);
      if (make_map_long && (cur_seg.bp1 != cur_seg.bp2)) {
        marker_pos_arr[raw_marker_ct++] = (int64_t)(chrom_high | cur_seg.bp2);
      }
      marker_pos_arr[raw_marker_ct++] = 1 + (int64_t)(chrom_high | cur_seg.bp2);
    }
    if (!raw_marker_ct) {
      logprint("\n");
      logerrprint("Error: No variants after filtering.\n");
      goto cnv_make_map_ret_INVALID_FORMAT;
    }
#ifdef __cplusplus
    std::sort(marker_pos_arr, &(marker_pos_arr[raw_marker_ct]));
#else
    qsort(marker_pos_arr, raw_marker_ct, sizeof(int64_t), llcmp);
#endif
    int64_t llii = marker_pos_arr[0];
    uint32_t chrom_idx = (uint32_t)(((uint64_t)llii) >> 32);
    for (uint32_t uii = 0; uii <= chrom_idx; uii++) {
      marker_chrom_start[uii] = 0;
    }
    if (cnv_make_map_write(new_mapfile, chrom_info_ptr, chrom_idx, (uint32_t)((uint64_t)llii), max_marker_id_len_ptr)) {
      goto cnv_make_map_ret_WRITE_FAIL;
    }
    for (uintptr_t ulii = 1; ulii < raw_marker_ct; ulii++) {
      if (marker_pos_arr[ulii] != llii) {
#ifdef __LP64__
        if ((++distinct_marker_ct) == 0x80000000U) {
          logprint("\n");
          logerrprint("Error: Too many distinct .cnv.map positions (max 2^31 - 1).\n");
          goto cnv_make_map_ret_INVALID_FORMAT;
        }
#else
        ++distinct_marker_ct;
#endif
        llii = marker_pos_arr[ulii];
        const uint32_t uii = (uint32_t)(((uint64_t)llii) >> 32);
        if (uii > chrom_idx) {
          do {
            marker_chrom_start[++chrom_idx] = distinct_marker_ct - 1;
          } while (chrom_idx < uii);
        }
        if (cnv_make_map_write(new_mapfile, chrom_info_ptr, chrom_idx, (uint32_t)((uint64_t)llii), max_marker_id_len_ptr)) {
          goto cnv_make_map_ret_WRITE_FAIL;
        }
      }
    }
    const uint32_t chrom_code_end = chrom_info_ptr->max_code + 1 + chrom_info_ptr->name_ct;
    do {
      marker_chrom_start[++chrom_idx] = distinct_marker_ct;
    } while (chrom_idx < chrom_code_end);
    if (fclose_null(&new_mapfile)) {
      goto cnv_make_map_ret_WRITE_FAIL;
    }
    logprint("done.\n");
  }
  while (0) {
  cnv_make_map_ret_NOMEM:
    retval = RET_NOMEM;
    break;
  cnv_make_map_ret_OPEN_FAIL:
    retval = RET_OPEN_FAIL;
    break;
  cnv_make_map_ret_WRITE_FAIL:
    retval = RET_WRITE_FAIL;
    break;
  cnv_make_map_ret_INVALID_FORMAT:
    retval = RET_INVALID_FORMAT;
    break;
  }
 cnv_make_map_ret_1:
  fclose_cond(new_mapfile);
  bigstack_reset(marker_pos_arr);
  return retval;
}

int32_t validate_cnv_map(FILE** mapfile_ptr, char* mapname, int32_t* marker_pos_start_ptr, int32_t* marker_pos_end_ptr, uint32_t allow_extra_chroms, Chrom_info* chrom_info_ptr, uintptr_t* max_marker_id_len_ptr, uint32_t* marker_chrom_start) {
  // also initializes chrom_names[] if necessary
  uint32_t chrom_idx = 0;
  int32_t last_pos = -1;
  uint32_t marker_ct = 0;
  int32_t retval = 0;
  uintptr_t max_marker_id_len = 0;
  uintptr_t line_idx = 0;
  int32_t marker_pos_start_m1 = (*marker_pos_start_ptr) - 1;
  int32_t marker_pos_end = 0x7fffffff;
  uintptr_t* chrom_mask = chrom_info_ptr->chrom_mask;
  uint32_t chrom_code_end;
  uint32_t colskip;
  uintptr_t cur_marker_id_len;
  int32_t ii;
  {
    if ((*marker_pos_end_ptr) != -1) {
      marker_pos_end = *marker_pos_end_ptr;
    }
    if (fopen_checked(mapname, "r", mapfile_ptr)) {
      goto validate_cnv_map_ret_OPEN_FAIL;
    }
    marker_chrom_start[0] = 0;
    char* textbuf_first_token;
    do {
      line_idx++;
      if (!fgets(g_textbuf, MAXLINELEN, *mapfile_ptr)) {
        if (feof(*mapfile_ptr)) {
          logerrprint("Error: Empty .cnv.map file.\n");
          goto validate_cnv_map_ret_INVALID_FORMAT;
        } else {
          goto validate_cnv_map_ret_READ_FAIL;
        }
      }
      if (!g_textbuf[MAXLINELEN - 1]) {
        goto validate_cnv_map_ret_LONG_LINE;
      }
      textbuf_first_token = skip_initial_spaces(g_textbuf);
    } while (is_eoln_kns(*textbuf_first_token));
    char* textbuf_iter = next_token_mult(textbuf_first_token, 2);
    if (no_more_tokens_kns(textbuf_iter)) {
      goto validate_cnv_map_ret_MISSING_TOKENS;
    }
    textbuf_iter = next_token(textbuf_iter);
    if (no_more_tokens_kns(textbuf_iter)) {
      // --map3 autodetect
      colskip = 1;
    } else {
      colskip = 2;
    }
    line_idx--;
    do {
      line_idx++;
      if (!g_textbuf[MAXLINELEN - 1]) {
        goto validate_cnv_map_ret_LONG_LINE;
      }
      textbuf_first_token = skip_initial_spaces(g_textbuf);
      if (is_eoln_kns(*textbuf_first_token)) {
        continue;
      }
      char* first_token_end = token_endnn(textbuf_first_token);
      if (!(*first_token_end)) {
        goto validate_cnv_map_ret_MISSING_TOKENS;
      }
      const uint32_t chrom_name_slen = (uintptr_t)(first_token_end - textbuf_first_token);
      *first_token_end = '\0';
      int32_t cur_chrom_code = get_chrom_code(textbuf_first_token, chrom_info_ptr, chrom_name_slen);
      if (cur_chrom_code < 0) {
        retval = try_to_add_chrom_name(textbuf_first_token, ".cnv.map file", line_idx, chrom_name_slen, allow_extra_chroms, &cur_chrom_code, chrom_info_ptr);
        if (retval) {
          goto validate_cnv_map_ret_1;
        }
        if (cur_chrom_code >= CNV_CHROM_CODE_END_MAX) {
          logerrprint("Error: Too many distinct nonstandard chromosome/contig names for CNV module.\n");
          goto validate_cnv_map_ret_INVALID_FORMAT;
        }
      }
      if (((uint32_t)cur_chrom_code) < chrom_idx) {
        goto validate_cnv_map_ret_UNSORTED;
      }
      char* col2_ptr = skip_initial_spaces(&(first_token_end[1]));
      char* bp_col_ptr = next_token_mult(col2_ptr, colskip);
      if (no_more_tokens_kns(bp_col_ptr)) {
        goto validate_cnv_map_ret_MISSING_TOKENS;
      }
      if (((uint32_t)cur_chrom_code) > chrom_idx) {
        do {
          marker_chrom_start[++chrom_idx] = marker_ct;
        } while (chrom_idx < ((uint32_t)cur_chrom_code));
        last_pos = -1;
      }
      if (*bp_col_ptr == '-') {
        continue;
      }
      if (scan_uint_defcap(bp_col_ptr, (uint32_t*)&ii)) {
        snprintf(g_logbuf, LOGBUFLEN, "Error: Invalid bp coordinate on line %" PRIuPTR " of .cnv.map file.\n", line_idx);
        goto validate_cnv_map_ret_INVALID_FORMAT_2;
      }
      if (ii <= last_pos) {
        goto validate_cnv_map_ret_UNSORTED;
      }
      last_pos = ii;
      if (!IS_SET(chrom_mask, chrom_idx)) {
        continue;
      }
      if ((last_pos <= marker_pos_start_m1) || (last_pos > marker_pos_end)) {
        continue;
      }
      cur_marker_id_len = strlen_se(col2_ptr);
      col2_ptr[cur_marker_id_len] = '\0';
      if (cur_marker_id_len >= max_marker_id_len) {
        max_marker_id_len = cur_marker_id_len + 1;
      }
      if (++marker_ct == 0x80000000U) {
        logerrprint("Error: Too many entries in .cnv.map file (max 2147483647).\n");
        goto validate_cnv_map_ret_INVALID_FORMAT;
      }
    } while (fgets(g_textbuf, MAXLINELEN, *mapfile_ptr));
    if (!feof(*mapfile_ptr)) {
      goto validate_cnv_map_ret_READ_FAIL;
    }
    // chromosome codes may have been added after this function was entered
    chrom_code_end = chrom_info_ptr->max_code + 1 + chrom_info_ptr->name_ct;
    do {
      marker_chrom_start[++chrom_idx] = marker_ct;
    } while (chrom_idx < chrom_code_end);
    *max_marker_id_len_ptr = max_marker_id_len;
    rewind(*mapfile_ptr);
  }
  while (0) {
  validate_cnv_map_ret_OPEN_FAIL:
    retval = RET_OPEN_FAIL;
    break;
  validate_cnv_map_ret_READ_FAIL:
    retval = RET_READ_FAIL;
    break;
  validate_cnv_map_ret_UNSORTED:
    logerrprint("Error: Unsorted .cnv.map file.\n");
    retval = RET_INVALID_FORMAT;
    break;
  validate_cnv_map_ret_MISSING_TOKENS:
    LOGERRPRINTF("Error: Line %" PRIuPTR " of .cnv.map file has fewer tokens than expected.\n", line_idx);
    retval = RET_INVALID_FORMAT;
    break;
  validate_cnv_map_ret_LONG_LINE:
    snprintf(g_logbuf, LOGBUFLEN, "Error: Line %" PRIuPTR " of .cnv.map is pathologically long.\n", line_idx);
  validate_cnv_map_ret_INVALID_FORMAT_2:
    logerrprintb();
  validate_cnv_map_ret_INVALID_FORMAT:
    retval = RET_INVALID_FORMAT;
    break;
  }
 validate_cnv_map_ret_1:
  return retval;
}

int32_t load_cnv_map(FILE* mapfile, int32_t marker_pos_start, int32_t marker_pos_end, Chrom_info* chrom_info_ptr, uintptr_t max_marker_id_len, uint32_t* marker_pos, char* marker_ids) {
  int32_t retval = 0;
  uint32_t chrom_idx = 0;
  uintptr_t* chrom_mask = chrom_info_ptr->chrom_mask;
  uint32_t colskip;
  int32_t cur_pos;
  // don't need to worry about invalid format
  {
    if (marker_pos_end == -1) {
      marker_pos_end = 0x7fffffff;
    }
    char* textbuf_first_token;
    do {
      if (!fgets(g_textbuf, MAXLINELEN, mapfile)) {
        goto load_cnv_map_ret_READ_FAIL;
      }
      textbuf_first_token = skip_initial_spaces(g_textbuf);
    } while (is_eoln_kns(*textbuf_first_token));
    char* textbuf_iter = next_token_mult(textbuf_first_token, 3);
    if (no_more_tokens_kns(textbuf_iter)) {
      colskip = 1;
    } else {
      colskip = 2;
    }
    do {
      textbuf_first_token = skip_initial_spaces(g_textbuf);
      if (is_eoln_kns(*textbuf_first_token)) {
        continue;
      }
      char* first_token_end = token_endnn(textbuf_first_token);
      const uint32_t chrom_name_slen = (uintptr_t)(first_token_end - textbuf_first_token);
      *first_token_end = '\0';
      chrom_idx = get_chrom_code(textbuf_first_token, chrom_info_ptr, chrom_name_slen);
      if (!IS_SET(chrom_mask, chrom_idx)) {
        continue;
      }
      char* col2_ptr = skip_initial_spaces(&(first_token_end[1]));
      char* col2_end = token_endnn(col2_ptr);
      char* bp_col_ptr = next_token_mult(col2_end, colskip);
      if (*bp_col_ptr == '-') {
        continue;
      }
      scan_uint_defcap(bp_col_ptr, (uint32_t*)&cur_pos);
      if ((cur_pos < marker_pos_start) || (cur_pos > marker_pos_end)) {
        continue;
      }
      memcpyx(marker_ids, col2_ptr, (uintptr_t)(col2_end - col2_ptr), '\0');
      marker_ids = &(marker_ids[max_marker_id_len]);
      *marker_pos++ = (uint32_t)cur_pos;
    } while (fgets(g_textbuf, MAXLINELEN, mapfile));
    if (!feof(mapfile)) {
      goto load_cnv_map_ret_READ_FAIL;
    }
  }
  while (0) {
  load_cnv_map_ret_READ_FAIL:
    retval = RET_READ_FAIL;
    break;
  }
  return retval;
}

// Unbiased random integer in [0, ceil).
static uint32_t cnv_rand_below(uint32_t ceil) {
  // 2^32 mod ceil
  const uint32_t lbound = (uint32_t)((0x100000000LLU) % ceil);
  uint32_t urand;
  do {
    urand = sfmt_genrand_uint32(&g_sfmt);
  } while (urand < lbound);
  return urand % ceil;
}

// Shuffles the phenotype values within each permutation cluster.  Clusters
// are given as lists of test-sample indices.
static void cnv_shuffle_cc(uint32_t perm_cluster_ct, const uint32_t* perm_cluster_starts, const uint32_t* perm_cluster_members, unsigned char* perm_is_case) {
  for (uint32_t cluster_idx = 0; cluster_idx < perm_cluster_ct; cluster_idx++) {
    const uint32_t* members = &(perm_cluster_members[perm_cluster_starts[cluster_idx]]);
    const uint32_t member_ct = perm_cluster_starts[cluster_idx + 1] - perm_cluster_starts[cluster_idx];
    for (uint32_t uii = member_ct - 1; uii; uii--) {
      const uint32_t ujj = cnv_rand_below(uii + 1);
      const unsigned char ucc = perm_is_case[members[uii]];
      perm_is_case[members[uii]] = perm_is_case[members[ujj]];
      perm_is_case[members[ujj]] = ucc;
    }
  }
}

static void cnv_shuffle_qt(uint32_t perm_cluster_ct, const uint32_t* perm_cluster_starts, const uint32_t* perm_cluster_members, double* perm_pheno) {
  for (uint32_t cluster_idx = 0; cluster_idx < perm_cluster_ct; cluster_idx++) {
    const uint32_t* members = &(perm_cluster_members[perm_cluster_starts[cluster_idx]]);
    const uint32_t member_ct = perm_cluster_starts[cluster_idx + 1] - perm_cluster_starts[cluster_idx];
    for (uint32_t uii = member_ct - 1; uii; uii--) {
      const uint32_t ujj = cnv_rand_below(uii + 1);
      const double dxx = perm_pheno[members[uii]];
      perm_pheno[members[uii]] = perm_pheno[members[ujj]];
      perm_pheno[members[ujj]] = dxx;
    }
  }
}

// PLINK 1.07's segment association statistic: 2x2 chi-square on (segment
// count, sample count - segment count) x (case, control).  When is_1sided is
// set, the statistic is zeroed if the case rate is lower than the control
// rate.
static double cnv_cc_chisq(double aff_ct, double unaff_ct, double tot_aff, double tot_unaff, uint32_t is_1sided) {
  const double aff0 = tot_aff - aff_ct;
  const double unaff0 = tot_unaff - unaff_ct;
  const double tot = tot_aff + tot_unaff;
  const double exp_aff = (tot_aff * (aff_ct + unaff_ct)) / tot;
  const double exp_unaff = (tot_unaff * (aff_ct + unaff_ct)) / tot;
  if ((exp_aff == 0) && (exp_unaff == 0)) {
    return 0;
  }
  if (is_1sided && (aff_ct * tot_unaff < unaff_ct * tot_aff)) {
    return 0;
  }
  const double exp_aff0 = (tot_aff * (aff0 + unaff0)) / tot;
  const double exp_unaff0 = (tot_unaff * (aff0 + unaff0)) / tot;
  const double chisq = (aff_ct - exp_aff) * (aff_ct - exp_aff) / exp_aff + (aff0 - exp_aff0) * (aff0 - exp_aff0) / exp_aff0 + (unaff_ct - exp_unaff) * (unaff_ct - exp_unaff) / exp_unaff + (unaff0 - exp_unaff0) * (unaff0 - exp_unaff0) / exp_unaff0;
  if (!realnum(chisq)) {
    return 0;
  }
  return chisq;
}

// Per-marker case/control segment coverage, via difference arrays.
// seg_test_idxs[] contains the test-sample index of each test segment's
// owner, and seg_lo[]/seg_hi[] the (window-extended) marker interval.
static void cnv_cc_coverage(uint32_t test_seg_ct, const uint32_t* seg_test_idxs, const uint32_t* seg_lo, const uint32_t* seg_hi, const unsigned char* perm_is_case, uint32_t marker_ct, int32_t* aff_diff, int32_t* unaff_diff) {
  fill_int_zero(marker_ct + 1, aff_diff);
  fill_int_zero(marker_ct + 1, unaff_diff);
  for (uint32_t seg_idx = 0; seg_idx < test_seg_ct; seg_idx++) {
    int32_t* cur_diff = perm_is_case[seg_test_idxs[seg_idx]]? aff_diff : unaff_diff;
    cur_diff[seg_lo[seg_idx]] += 1;
    cur_diff[seg_hi[seg_idx] + 1] -= 1;
  }
  int32_t aff_sum = 0;
  int32_t unaff_sum = 0;
  for (uint32_t marker_idx = 0; marker_idx < marker_ct; marker_idx++) {
    aff_sum += aff_diff[marker_idx];
    unaff_sum += unaff_diff[marker_idx];
    aff_diff[marker_idx] = aff_sum;
    unaff_diff[marker_idx] = unaff_sum;
  }
}

// PLINK 1.07's QT segment statistic: mean phenotype of the samples covering
// the position, minus the mean phenotype of the remaining samples.  (The
// intervals are merged per sample beforehand, so each sample is counted at
// most once; PLINK 1.07 counted segments.)  The statistic is undefined, and
// set to zero so that it never affects max(T), when either group is empty;
// since coverage doesn't depend on the phenotype permutation, that's the case
// in every replicate.
static void cnv_qt_stats(uint32_t test_seg_ct, const uint32_t* seg_test_idxs, const uint32_t* seg_lo, const uint32_t* seg_hi, const double* perm_pheno, uint32_t marker_ct, const uint32_t* cover_cts, double pheno_sum, uint32_t test_ct, uint32_t is_1sided, double* sum_buf, double* m1_buf, double* m0_buf, double* stats) {
  fill_double_zero(marker_ct + 1, sum_buf);
  for (uint32_t seg_idx = 0; seg_idx < test_seg_ct; seg_idx++) {
    const double cur_pheno = perm_pheno[seg_test_idxs[seg_idx]];
    sum_buf[seg_lo[seg_idx]] += cur_pheno;
    sum_buf[seg_hi[seg_idx] + 1] -= cur_pheno;
  }
  double running_sum = 0.0;
  for (uint32_t marker_idx = 0; marker_idx < marker_ct; marker_idx++) {
    const uint32_t cover_ct = cover_cts[marker_idx];
    running_sum += sum_buf[marker_idx];
    if (!cover_ct) {
      // reset accumulated floating-point error
      running_sum = 0.0;
    }
    const int32_t other_ct = ((int32_t)test_ct) - ((int32_t)cover_ct);
    const double m1 = cover_ct? (running_sum / ((double)cover_ct)) : 0.0;
    const double m0 = (other_ct > 0)? ((pheno_sum - running_sum) / ((double)other_ct)) : 0.0;
    double score = (cover_ct && (other_ct > 0))? (m1 - m0) : 0.0;
    if (is_1sided) {
      if (score < 0) {
        score = 0;
      }
    } else {
      score = fabs(score);
    }
    stats[marker_idx] = score;
    if (m1_buf) {
      m1_buf[marker_idx] = m1;
      m0_buf[marker_idx] = m0;
    }
  }
}

// PLINK 1.07's per-group burden summary.  Returns the segment count.
//   [0] RATE: segments per sample
//   [1] PROP: fraction of samples with 1+ segment
//   [2] TOTKB: total kb per sample with 1+ segment
//   [3] AVGKB: mean segment kb per sample with 1+ segment
//   [4] GRATE: region intersections per sample
//   [5] GPROP: fraction of samples with 1+ region intersection
//   [6] GRICH: region intersections per kb, averaged over samples with 1+
//              segment
static uint32_t cnv_burden_group(uint32_t member_ct, const uint32_t* members, const uint32_t* test_seg_cts, const double* test_kbs, const uint32_t* test_region_cts, const unsigned char* perm_is_case, uint32_t want_case, double* results) {
  uint32_t sample_ct = 0;
  uint32_t carrier_ct = 0;
  uint32_t seg_ct = 0;
  double kb_sum = 0.0;
  double kb_avg_sum = 0.0;
  uint32_t region_ct = 0;
  uint32_t region_carrier_ct = 0;
  double region_density_sum = 0.0;
  for (uint32_t member_idx = 0; member_idx < member_ct; member_idx++) {
    const uint32_t test_idx = members? members[member_idx] : member_idx;
    if (perm_is_case[test_idx] != want_case) {
      continue;
    }
    ++sample_ct;
    const uint32_t cur_seg_ct = test_seg_cts[test_idx];
    if (!cur_seg_ct) {
      continue;
    }
    ++carrier_ct;
    seg_ct += cur_seg_ct;
    const double cur_kb = test_kbs[test_idx];
    kb_sum += cur_kb;
    kb_avg_sum += cur_kb / ((double)cur_seg_ct);
    const uint32_t cur_region_ct = test_region_cts[test_idx];
    region_ct += cur_region_ct;
    region_carrier_ct += (cur_region_ct != 0);
    // PLINK 1.07 divided by zero here when all of a sample's segments had
    // length 0
    if (cur_kb > 0) {
      region_density_sum += ((double)cur_region_ct) / cur_kb;
    }
  }
  const double sample_ct_recip = sample_ct? (1.0 / ((double)sample_ct)) : 0.0;
  const double carrier_ct_recip = 1.0 / ((double)(carrier_ct? carrier_ct : 1));
  results[0] = ((double)seg_ct) * sample_ct_recip;
  results[1] = ((double)carrier_ct) * sample_ct_recip;
  results[2] = kb_sum * carrier_ct_recip;
  results[3] = kb_avg_sum * carrier_ct_recip;
  results[4] = ((double)region_ct) * sample_ct_recip;
  results[5] = ((double)region_carrier_ct) * sample_ct_recip;
  results[6] = region_density_sum * carrier_ct_recip;
  return seg_ct;
}

static void cnv_burden_stats(uint32_t test_ct, const uint32_t* test_seg_cts, const double* test_kbs, const uint32_t* test_region_cts, const unsigned char* perm_is_case, uint32_t burden_test_ct, uint32_t is_1sided, double* stats) {
  double aff_results[7];
  double unaff_results[7];
  cnv_burden_group(test_ct, nullptr, test_seg_cts, test_kbs, test_region_cts, perm_is_case, 1, aff_results);
  cnv_burden_group(test_ct, nullptr, test_seg_cts, test_kbs, test_region_cts, perm_is_case, 0, unaff_results);
  for (uint32_t test_idx = 0; test_idx < burden_test_ct; test_idx++) {
    const double dxx = aff_results[test_idx] - unaff_results[test_idx];
    stats[test_idx] = is_1sided? dxx : fabs(dxx);
  }
}

// Updates permutation success counts (ties, as defined by EPSILON, count as
// half-successes) and returns the maximum statistic.
static double cnv_perm_update(uint32_t stat_ct, const double* orig_stats, const double* perm_stats, uint32_t* perm_2success_cts) {
  double max_stat = 0.0;
  for (uint32_t stat_idx = 0; stat_idx < stat_ct; stat_idx++) {
    const double cur_stat = perm_stats[stat_idx];
    const double orig_stat = orig_stats[stat_idx];
    if (cur_stat > orig_stat + EPSILON) {
      perm_2success_cts[stat_idx] += 2;
    } else if (cur_stat > orig_stat - EPSILON) {
      perm_2success_cts[stat_idx] += 1;
    }
    if (cur_stat > max_stat) {
      max_stat = cur_stat;
    }
  }
  return max_stat;
}

// Progress display, in the style of the other permutation tests.
static void cnv_perm_progress(uint32_t perms_done, uint32_t perm_ct, uint32_t* next_display_ptr) {
  if (perms_done >= *next_display_ptr) {
    printf("\r%u permutation%s complete.", perms_done, (perms_done != 1)? "s" : "");
    fflush(stdout);
    // roughly every 1%
    *next_display_ptr = perms_done + 1 + (perm_ct / 100);
  }
}

static void cnv_perm_finish(const char* flagname, uint32_t perm_ct) {
  putc_unlocked('\r', stdout);
  LOGPRINTF("%s: %u permutation%s complete.\n", flagname, perm_ct, (perm_ct != 1)? "s" : "");
}

static char* cnv_emp1_write(uint32_t perm_2success_ct, uint32_t perm_ct, char* wptr) {
  return dtoa_g_wxp4(((double)(perm_2success_ct + 2)) / ((double)(2 * (perm_ct + 1))), 12, wptr);
}

static char* cnv_emp2_write(const double* sorted_max_stats, uint32_t perm_ct, double orig_stat, char* wptr) {
  const uintptr_t greater_ct = perm_ct - doublearr_greater_than(sorted_max_stats, perm_ct, orig_stat - EPSILON);
  return dtoa_g_wxp4(((double)(greater_ct + 1)) / ((double)(perm_ct + 1)), 12, wptr);
}

static uint32_t cnv_freq_fails(uint32_t freq_type, uint32_t freq_val, uint32_t ct) {
  // For --cnv-freq-method2, ct is the segment's own count.  For the default
  // method, ct is the segment count at a .cnv.map position, and the return
  // value indicates whether that position belongs to a region which removes
  // overlapping segments (or, for --cnv-freq-exclude-exact, a region which
  // spares them).
  if (freq_type & CNV_FREQ_EXCLUDE_ABOVE) {
    return (ct > freq_val);
  } else if (freq_type & CNV_FREQ_EXCLUDE_BELOW) {
    return (ct < freq_val);
  }
  return (ct != freq_val);
}

typedef struct {
  uint32_t test_idx;
  uint32_t lo;
  uint32_t hi;
} Cnv_ival;

static int32_t cnv_ival_cmp(const void* aa, const void* bb) {
  const Cnv_ival* i1 = (const Cnv_ival*)aa;
  const Cnv_ival* i2 = (const Cnv_ival*)bb;
  if (i1->test_idx != i2->test_idx) {
    return (i1->test_idx < i2->test_idx)? -1 : 1;
  }
  if (i1->lo != i2->lo) {
    return (i1->lo < i2->lo)? -1 : 1;
  }
  return (i1->hi < i2->hi)? -1 : (i1->hi > i2->hi);
}

typedef struct {
  uint32_t chrom_idx;
  uint32_t bp1;
  uint32_t bp2;
  uint32_t seg_idx;
} Cnv_seg_sort;

static int32_t cnv_seg_sort_cmp(const void* aa, const void* bb) {
  const Cnv_seg_sort* s1 = (const Cnv_seg_sort*)aa;
  const Cnv_seg_sort* s2 = (const Cnv_seg_sort*)bb;
  if (s1->chrom_idx != s2->chrom_idx) {
    return (s1->chrom_idx < s2->chrom_idx)? -1 : 1;
  }
  if (s1->bp1 != s2->bp1) {
    return (s1->bp1 < s2->bp1)? -1 : 1;
  }
  return (s1->seg_idx < s2->seg_idx)? -1 : (s1->seg_idx > s2->seg_idx);
}

// Frequency filters (--cnv-freq-exclude-above/-below/-exact,
// --cnv-freq-include-exact), following PLINK 1.07.  Frequencies are computed
// over all loaded segments, including those of samples with missing
// phenotypes.
//
// Default method: at each .cnv.map position, count the segments covering it.
// A "region" is a maximal run of consecutive positions on a chromosome where
// the count is above k (--cnv-freq-exclude-above), below k (-exclude-below),
// or different from k (-include-exact/-exclude-exact); it extends to the base
// before the next position (or ends at the last position of the
// chromosome).  A segment intersects a region if the overlap covers at least
// the --cnv-freq-overlap fraction of the segment (any overlap by default);
// regions are considered one at a time.  Segments intersecting a region are
// removed, except under --cnv-freq-exclude-exact, which removes the segments
// that intersect no region.
//
// --cnv-freq-method2 x: each segment's count is the number of segments
// (itself included) for which <overlap> / <union> >= x, and it's compared
// against k directly; -exclude-exact removes segments whose count equals k.
// (PLINK 1.07 treated -exclude-exact like -include-exact here.)
static int32_t cnv_freq_filter(uint32_t freq_type, uint32_t freq_val, double freq_val2, uint32_t marker_ct, const uint32_t* marker_pos, const uint32_t* marker_chrom_start, uint32_t chrom_code_end, Cnv_seg* segs, uintptr_t* seg_ct_ptr) {
  unsigned char* bigstack_mark = g_bigstack_base;
  const uintptr_t seg_ct = *seg_ct_ptr;
  int32_t retval = 0;
  {
    if (!seg_ct) {
      goto cnv_freq_filter_ret_1;
    }
    uintptr_t* seg_remove;
    if (bigstack_calloc_ul(BITCT_TO_WORDCT(seg_ct), &seg_remove)) {
      goto cnv_freq_filter_ret_NOMEM;
    }
    const uint32_t filter_type = freq_type & CNV_FREQ_FILTER;
    if (freq_type & CNV_FREQ_METHOD2) {
      // Sort by (chromosome, start); then every overlapping pair (i, j)
      // with i before j satisfies start_j <= end_i.
      Cnv_seg_sort* sorted_segs = (Cnv_seg_sort*)bigstack_alloc(seg_ct * sizeof(Cnv_seg_sort));
      if (!sorted_segs) {
        goto cnv_freq_filter_ret_NOMEM;
      }
      for (uintptr_t seg_idx = 0; seg_idx < seg_ct; seg_idx++) {
        sorted_segs[seg_idx].chrom_idx = segs[seg_idx].chrom_idx;
        sorted_segs[seg_idx].bp1 = segs[seg_idx].bp1;
        sorted_segs[seg_idx].bp2 = segs[seg_idx].bp2;
        sorted_segs[seg_idx].seg_idx = seg_idx;
        segs[seg_idx].freq = 1;
      }
      qsort(sorted_segs, seg_ct, sizeof(Cnv_seg_sort), cnv_seg_sort_cmp);
      for (uintptr_t sorted_idx = 0; sorted_idx < seg_ct; sorted_idx++) {
        const Cnv_seg_sort* seg1 = &(sorted_segs[sorted_idx]);
        const uint32_t chrom_idx = seg1->chrom_idx;
        const uint32_t start1 = seg1->bp1;
        const uint32_t end1 = seg1->bp2;
        for (uintptr_t sorted_idx2 = sorted_idx + 1; sorted_idx2 < seg_ct; sorted_idx2++) {
          const Cnv_seg_sort* seg2 = &(sorted_segs[sorted_idx2]);
          if ((seg2->chrom_idx != chrom_idx) || (seg2->bp1 > end1)) {
            break;
          }
          const uint32_t end2 = seg2->bp2;
          // start1 <= seg2->bp1 <= end1
          const uint32_t smaller_end = (end1 < end2)? end1 : end2;
          const uint32_t larger_end = (end1 < end2)? end2 : end1;
          const double overlap = ((double)(1 + smaller_end - seg2->bp1)) / ((double)(1 + larger_end - start1));
          // PLINK 1.07 tolerance
          if (overlap + 1e-6 > freq_val2) {
            segs[seg1->seg_idx].freq += 1;
            segs[seg2->seg_idx].freq += 1;
          }
        }
      }
      if (filter_type) {
        for (uintptr_t seg_idx = 0; seg_idx < seg_ct; seg_idx++) {
          uint32_t remove = cnv_freq_fails(freq_type, freq_val, segs[seg_idx].freq);
          if (filter_type == CNV_FREQ_EXCLUDE_EXACT) {
            remove = !remove;
          }
          if (remove) {
            SET_BIT(seg_idx, seg_remove);
          }
        }
      }
    } else {
      // segment count at each .cnv.map position
      uint32_t* cover_cts;
      if (bigstack_calloc_ui(marker_ct + 1, &cover_cts)) {
        goto cnv_freq_filter_ret_NOMEM;
      }
      for (uintptr_t seg_idx = 0; seg_idx < seg_ct; seg_idx++) {
        cover_cts[segs[seg_idx].first_marker] += 1;
        cover_cts[segs[seg_idx].last_marker + 1] -= 1;
      }
      uint32_t running_ct = 0;
      for (uint32_t marker_idx = 0; marker_idx < marker_ct; marker_idx++) {
        running_ct += cover_cts[marker_idx];
        cover_cts[marker_idx] = running_ct;
      }
      // Regions, as (start, end) pairs; on each chromosome they're disjoint
      // and in increasing order.  There can't be more regions than positions.
      uint32_t* region_bounds;
      uint32_t* chrom_region_start;
      if (bigstack_alloc_ui(2 * marker_ct, &region_bounds) ||
          bigstack_alloc_ui(chrom_code_end + 1, &chrom_region_start)) {
        goto cnv_freq_filter_ret_NOMEM;
      }
      uint32_t region_ct = 0;
      for (uint32_t chrom_idx = 0; chrom_idx < chrom_code_end; chrom_idx++) {
        chrom_region_start[chrom_idx] = region_ct;
        const uint32_t chrom_end = marker_chrom_start[chrom_idx + 1];
        uint32_t in_region = 0;
        for (uint32_t marker_idx = marker_chrom_start[chrom_idx]; marker_idx < chrom_end; marker_idx++) {
          const uint32_t is_region = cnv_freq_fails(freq_type, freq_val, cover_cts[marker_idx]);
          if (in_region) {
            if (!is_region) {
              region_bounds[2 * region_ct + 1] = marker_pos[marker_idx] - 1;
              ++region_ct;
              in_region = 0;
            }
          } else if (is_region) {
            region_bounds[2 * region_ct] = marker_pos[marker_idx];
            in_region = 1;
          }
        }
        if (in_region) {
          region_bounds[2 * region_ct + 1] = marker_pos[chrom_end - 1];
          ++region_ct;
        }
      }
      chrom_region_start[chrom_code_end] = region_ct;
      const double min_overlap = (freq_type & CNV_FREQ_OVERLAP)? freq_val2 : 0.0;
      for (uintptr_t seg_idx = 0; seg_idx < seg_ct; seg_idx++) {
        const Cnv_seg* cur_seg = &(segs[seg_idx]);
        const uint32_t seg_start = cur_seg->bp1;
        const uint32_t seg_end = cur_seg->bp2;
        const double seg_size = (double)(1 + seg_end - seg_start);
        uint32_t region_idx = chrom_region_start[cur_seg->chrom_idx];
        const uint32_t region_end_idx = chrom_region_start[cur_seg->chrom_idx + 1];
        // first region ending at or after seg_start
        uint32_t ubound = region_end_idx;
        while (region_idx < ubound) {
          const uint32_t midpoint = (region_idx + ubound) / 2;
          if (region_bounds[2 * midpoint + 1] < seg_start) {
            region_idx = midpoint + 1;
          } else {
            ubound = midpoint;
          }
        }
        uint32_t intersects = 0;
        for (; region_idx < region_end_idx; region_idx++) {
          const uint32_t region_start = region_bounds[2 * region_idx];
          if (region_start > seg_end) {
            break;
          }
          const uint32_t region_end = region_bounds[2 * region_idx + 1];
          const uint32_t larger_start = (region_start > seg_start)? region_start : seg_start;
          const uint32_t smaller_end = (region_end < seg_end)? region_end : seg_end;
          if (((double)(1 + smaller_end - larger_start)) / seg_size + 1e-6 >= min_overlap) {
            intersects = 1;
            break;
          }
        }
        if (filter_type == CNV_FREQ_EXCLUDE_EXACT) {
          intersects = !intersects;
        }
        if (intersects) {
          SET_BIT(seg_idx, seg_remove);
        }
      }
    }
    uintptr_t write_idx = 0;
    for (uintptr_t seg_idx = 0; seg_idx < seg_ct; seg_idx++) {
      if (!IS_SET(seg_remove, seg_idx)) {
        segs[write_idx++] = segs[seg_idx];
      }
    }
    if (filter_type) {
      const uintptr_t removed_ct = seg_ct - write_idx;
      LOGPRINTF("Frequency filter: %" PRIuPTR " segment%s removed, %" PRIuPTR " remaining.\n", removed_ct, (removed_ct == 1)? "" : "s", write_idx);
    }
    *seg_ct_ptr = write_idx;
  }
  while (0) {
  cnv_freq_filter_ret_NOMEM:
    retval = RET_NOMEM;
    break;
  }
 cnv_freq_filter_ret_1:
  bigstack_reset(bigstack_mark);
  return retval;
}

static char* cnv_fid_iid_write(const char* sample_id, uint32_t plink_maxfid, uint32_t plink_maxiid, char* wptr) {
  const char* iid_ptr = (const char*)memchr(sample_id, '\t', MAXLINELEN);
  wptr = fw_strcpyn(plink_maxfid, (uintptr_t)(iid_ptr - sample_id), sample_id, wptr);
  *wptr++ = ' ';
  ++iid_ptr;
  wptr = fw_strcpy(plink_maxiid, iid_ptr, wptr);
  *wptr++ = ' ';
  return wptr;
}

// Returns 1 iff outname names the same (existing) file as in_fname.  On
// Windows this compares full paths and clobbers the start of g_textbuf;
// elsewhere it compares device/inode, so symlinks and hard links are caught.
static uint32_t cnv_write_target_is_input(const char* in_fname, const char* outname) {
#ifdef _WIN32
  const uint32_t slen = GetFullPathName(in_fname, FNAMESIZE, g_textbuf, nullptr);
  if ((!slen) || (slen > FNAMESIZE)) {
    return 0;
  }
  return realpath_identical(outname, g_textbuf, &(g_textbuf[FNAMESIZE + 64]));
#else
  struct stat in_stat;
  struct stat out_stat;
  if (stat(in_fname, &in_stat) || stat(outname, &out_stat)) {
    return 0;
  }
  return (in_stat.st_dev == out_stat.st_dev) && (in_stat.st_ino == out_stat.st_ino);
#endif
}

int32_t plink_cnv(char* outname, char* outname_end, char* cnvname, char* mapname, char* famname, char* phenoname, char* keepname, char* removename, char* keepfamname, char* removefamname, char* filtername, char* makepheno_str, char* phenoname_str, char* update_ids_fname, char* update_parents_fname, char* update_sex_fname, char* filtervals_flattened, char* filter_attrib_sample_fname, char* filter_attrib_sample_liststr, uint32_t mfilter_col, uint32_t fam_cols, int32_t missing_pheno, char* output_missing_pheno, uint32_t mpheno_col, uint32_t pheno_modifier, double tail_bottom, double tail_top, uint64_t misc_flags, uint64_t filter_flags, uint32_t sex_missing_pheno, uint32_t update_sex_col, Cluster_info* cluster_ptr, uint32_t mwithin_col, uint32_t cnv_calc_type, uint32_t min_seglen, uint32_t max_seglen, double min_score, double max_score, uint32_t min_sites, uint32_t max_sites, uint32_t intersect_filter_type, char* intersect_filter_fname, char* subset_fname, uint32_t overlap_type, double overlap_val, uint32_t freq_type, uint32_t freq_val, double freq_val2, uint32_t test_window, uint32_t sample_mperms, uint32_t test_mperms, uint32_t test_region_mperms, int32_t marker_pos_start, int32_t marker_pos_end, Chrom_info* chrom_info_ptr) {
  unsigned char* bigstack_mark = g_bigstack_base;
  unsigned char* bigstack_end_mark = g_bigstack_end;
  FILE* cnvfile = nullptr;
  FILE* mapfile = nullptr;
  FILE* phenofile = nullptr;
  FILE* outfile = nullptr;
  char* subset_list = nullptr;
  uintptr_t subset_ct = 0;
  uintptr_t max_subset_name_len = 0;
  const uint32_t allow_extra_chroms = (misc_flags / MISC_ALLOW_EXTRA_CHROMS) & 1;
  const uint32_t analysis_req = cnv_calc_type & (CNV_SAMPLE_PERM | CNV_TEST | CNV_TEST_REGION);
  const uint32_t sample_req = analysis_req || (cnv_calc_type & CNV_WRITE);
  // case/control tests are 1-sided by default, QT tests are 2-sided by default
  const uint32_t cc_is_1sided = !(cnv_calc_type & CNV_TEST_FORCE_2SIDED);
  const uint32_t qt_is_1sided = (cnv_calc_type / CNV_TEST_FORCE_1SIDED) & 1;
  Cnv_region_list region_list;
  uint32_t* marker_chrom_start;
  uint32_t* marker_pos = nullptr;
  char* marker_ids = nullptr;
  uintptr_t max_marker_id_len = 0;
  uintptr_t unfiltered_sample_ct = 0;
  uintptr_t unfiltered_sample_ctl = 0;
  uintptr_t sample_exclude_ct = 0;
  uintptr_t sample_ct = 0;
  char* sample_ids = nullptr;
  uintptr_t max_sample_id_len = 0;
  char* paternal_ids = nullptr;
  uintptr_t max_paternal_id_len = 2;
  char* maternal_ids = nullptr;
  uintptr_t max_maternal_id_len = 2;
  uintptr_t* sex_nm = nullptr;
  uintptr_t* sex_male = nullptr;
  uintptr_t* pheno_nm = nullptr;
  uintptr_t* pheno_c = nullptr;
  double* pheno_d = nullptr;
  uintptr_t* founder_info = nullptr;
  uintptr_t* sample_exclude = nullptr;
  char* sorted_sample_ids = nullptr;
  uint32_t* sample_id_map = nullptr;
  uintptr_t cluster_ct = 0;
  uint32_t* cluster_map = nullptr;
  uint32_t* cluster_starts = nullptr;
  char* cluster_ids = nullptr;
  uintptr_t max_cluster_id_len = 0;
  uint32_t plink_maxfid = 0;
  uint32_t plink_maxiid = 0;
  uint32_t affection = 0;
  uint32_t gender_unk_ct = 0;
  uintptr_t seg_ct = 0;
  Cnv_seg* segs = nullptr;
  int32_t retval = 0;
  uint32_t marker_ct;
  uint32_t uii;
  uint32_t ujj;
  {
    if (!(cnv_calc_type & (CNV_MAKE_MAP | CNV_WRITE | CNV_SAMPLE_PERM | CNV_TEST | CNV_TEST_REGION))) {
      logerrprint("Error: No .cnv fileset command specified.  (Did you forget --cnv-write,\n--cnv-indiv-perm, --cnv-test, or --cnv-test-region?)\n");
      goto plink_cnv_ret_INVALID_CMDLINE;
    }
    if ((cnv_calc_type & CNV_TEST_REGION) && (!(intersect_filter_type & (CNV_INTERSECT | CNV_COUNT)))) {
      logerrprint("Error: --cnv-test-region requires a region list (--cnv-intersect or\n--cnv-count).\n");
      goto plink_cnv_ret_INVALID_CMDLINE;
    }
    if (bigstack_alloc_ui(MAX_POSSIBLE_CHROM + 1, &marker_chrom_start)) {
      goto plink_cnv_ret_NOMEM;
    }
    region_list.region_ct = 0;
    region_list.chrom_code_end = 0;
    if (fopen_checked(cnvname, "r", &cnvfile)) {
      goto plink_cnv_ret_OPEN_FAIL;
    }
    g_textbuf[MAXLINELEN - 1] = ' ';
    if (intersect_filter_type) {
      if (subset_fname) {
        retval = cnv_subset_load(subset_fname, &subset_list, &subset_ct, &max_subset_name_len);
        if (retval) {
          goto plink_cnv_ret_1;
        }
      }
      retval = cnv_intersect_load(intersect_filter_type, intersect_filter_fname, subset_list, subset_ct, max_subset_name_len, marker_pos_start, marker_pos_end, allow_extra_chroms, chrom_info_ptr, &region_list);
      if (retval) {
        goto plink_cnv_ret_1;
      }
    }
    Cnv_line_filter lfilter;
    // FID, IID, CHR, BP1, BP2, TYPE, SCORE, SITES
    // allow TYPE/SCORE/SITES to be missing when they aren't needed
    lfilter.min_col_ct = 3;
    if (cnv_calc_type & CNV_WRITE) {
      lfilter.min_col_ct = 6;
    } else if (min_sites || (max_sites < 0xffffffffU)) {
      lfilter.min_col_ct = 6;
    } else if ((min_score > -DBL_MAX) || (max_score < DBL_MAX)) {
      lfilter.min_col_ct = 5;
    } else if (cnv_calc_type & (CNV_DEL | CNV_DUP)) {
      lfilter.min_col_ct = 4;
    }
    lfilter.min_seglen = min_seglen;
    lfilter.max_seglen = max_seglen;
    lfilter.min_score = min_score;
    lfilter.max_score = max_score;
    lfilter.min_sites = min_sites;
    lfilter.max_sites = max_sites;
    lfilter.cnv_calc_type = cnv_calc_type;
    lfilter.marker_pos_start = marker_pos_start;
    lfilter.marker_pos_end = marker_pos_end;
    lfilter.allow_extra_chroms = allow_extra_chroms;
    lfilter.ignore_chrom_mask = 0;
    lfilter.intersect_filter_type = intersect_filter_type;
    lfilter.overlap_type = overlap_type;
    lfilter.overlap_val = overlap_val;
    lfilter.rlp = &region_list;

    if (cnv_calc_type & CNV_MAKE_MAP) {
      memcpy(outname_end, ".cnv.map", 9);
      snprintf(g_logbuf, LOGBUFLEN, "Generating %s ... ", outname);
      wordwrapb(5);
      retval = cnv_make_map(cnvfile, outname, (cnv_calc_type / CNV_MAKE_MAP_LONG) & 1, &lfilter, chrom_info_ptr, &max_marker_id_len, marker_chrom_start);
      if (retval) {
        goto plink_cnv_ret_1;
      }
      if (!sample_req) {
        goto plink_cnv_ret_1;
      }
      // use the new .cnv.map for everything else
      strcpy(mapname, outname);
    } else {
      char* sptr = (char*)memchr(mapname, 0, FNAMESIZE);
      if ((mapname[0] == '\0') || (!filename_exists("", mapname, sptr))) {
        if (mapname[0] == '\0') {
          uii = strlen(cnvname);
          if ((uii < 5) || (cnvname[uii - 4] != '.') || (!match_upper_counted(&(cnvname[uii - 3]), "CNV", 3))) {
            logerrprint("Error: No .cnv.map filename specified, and .cnv filename does not unambiguously\nspecify how an autogenerated file should be named.  Use --cnv-make-map + --out.\n");
            goto plink_cnv_ret_INVALID_CMDLINE;
          }
          memcpy(mapname, cnvname, uii);
          memcpy(&(mapname[uii]), ".map", 5);
          sptr = &(mapname[uii + 4]);
          if (filename_exists("", mapname, sptr)) {
            LOGERRPRINTFWW("Error: No .cnv.map filename specified, and natural autogeneration target (%s) already exists.\n", mapname);
            goto plink_cnv_ret_INVALID_CMDLINE;
          }
        }
        snprintf(g_logbuf, LOGBUFLEN, "Autogenerating missing %s ... ", mapname);
        wordwrapb(5);
        Cnv_line_filter autogen_filter;
        autogen_filter.min_col_ct = 3;
        autogen_filter.min_seglen = 0;
        autogen_filter.max_seglen = 0xffffffffU;
        autogen_filter.min_score = -DBL_MAX;
        autogen_filter.max_score = DBL_MAX;
        autogen_filter.min_sites = 0;
        autogen_filter.max_sites = 0xffffffffU;
        autogen_filter.cnv_calc_type = 0;
        autogen_filter.marker_pos_start = -1;
        autogen_filter.marker_pos_end = -1;
        autogen_filter.allow_extra_chroms = allow_extra_chroms;
        autogen_filter.ignore_chrom_mask = 1;
        autogen_filter.intersect_filter_type = 0;
        autogen_filter.overlap_type = 0;
        autogen_filter.overlap_val = 0.0;
        autogen_filter.rlp = nullptr;
        retval = cnv_make_map(cnvfile, mapname, 0, &autogen_filter, chrom_info_ptr, &max_marker_id_len, marker_chrom_start);
        if (retval) {
          goto plink_cnv_ret_1;
        }
      }
    }
    retval = validate_cnv_map(&mapfile, mapname, &marker_pos_start, &marker_pos_end, allow_extra_chroms, chrom_info_ptr, &max_marker_id_len, marker_chrom_start);
    if (retval) {
      goto plink_cnv_ret_1;
    }
    const uint32_t chrom_code_end = chrom_info_ptr->max_code + 1 + chrom_info_ptr->name_ct;
    marker_ct = marker_chrom_start[chrom_code_end];
    if (!marker_ct) {
      logerrprint("Error: No .cnv.map positions remaining.\n");
      goto plink_cnv_ret_ALL_MARKERS_EXCLUDED;
    }
#ifndef __LP64__
    if (((uint64_t)marker_ct) * max_marker_id_len > 0x7fffffffLLU) {
      goto plink_cnv_ret_NOMEM;
    }
#endif
    if (bigstack_alloc_ui(marker_ct, &marker_pos) ||
        bigstack_alloc_c(marker_ct * max_marker_id_len, &marker_ids)) {
      goto plink_cnv_ret_NOMEM;
    }
    retval = load_cnv_map(mapfile, marker_pos_start, marker_pos_end, chrom_info_ptr, max_marker_id_len, marker_pos, marker_ids);
    if (retval) {
      goto plink_cnv_ret_1;
    }
    fclose_null(&mapfile);
    LOGPRINTF("%u position%s loaded from %s.\n", marker_ct, (marker_ct == 1)? "" : "s", mapname);

    // Sample loading.  This follows plink1_dosage().
    uii = fam_cols & FAM_COL_6;
    if (uii && phenoname) {
      uii = (pheno_modifier & PHENO_MERGE) && (!makepheno_str);
    }
    if (update_ids_fname) {
      retval = scan_max_fam_indiv_strlen(update_ids_fname, 3, &max_sample_id_len);
      if (retval) {
        goto plink_cnv_ret_1;
      }
    } else if (update_parents_fname) {
      retval = scan_max_strlen(update_parents_fname, 3, 4, 0, '\0', &max_paternal_id_len, &max_maternal_id_len);
      if (retval) {
        goto plink_cnv_ret_1;
      }
    }
    retval = load_fam(famname, fam_cols, uii, missing_pheno, (misc_flags / MISC_AFFECTION_01) & 1, &unfiltered_sample_ct, &sample_ids, &max_sample_id_len, &paternal_ids, &max_paternal_id_len, &maternal_ids, &max_maternal_id_len, &sex_nm, &sex_male, &affection, &pheno_nm, &pheno_c, &pheno_d, &founder_info, &sample_exclude, 0);
    if (retval) {
      goto plink_cnv_ret_1;
    }
    unfiltered_sample_ctl = BITCT_TO_WORDCT(unfiltered_sample_ct);
    // .cnv lines are matched against the original sample IDs, even when
    // --update-ids is specified.
    char* match_sample_ids = sample_ids;
    if (update_ids_fname) {
      if (bigstack_alloc_c(unfiltered_sample_ct * max_sample_id_len, &match_sample_ids)) {
        goto plink_cnv_ret_NOMEM;
      }
      memcpy(match_sample_ids, sample_ids, unfiltered_sample_ct * max_sample_id_len);
    }
    if (misc_flags & MISC_MAKE_FOUNDERS_FIRST) {
      if (make_founders(unfiltered_sample_ct, unfiltered_sample_ct, sample_ids, max_sample_id_len, paternal_ids, max_paternal_id_len, maternal_ids, max_maternal_id_len, (misc_flags / MISC_MAKE_FOUNDERS_REQUIRE_2_MISSING) & 1, sample_exclude, founder_info)) {
        goto plink_cnv_ret_NOMEM;
      }
    }
    {
      uint32_t male_ct;
      uint32_t female_ct;
      count_genders(sex_nm, sex_male, sample_exclude, unfiltered_sample_ct, &male_ct, &female_ct, &gender_unk_ct);
      if (gender_unk_ct) {
        LOGPRINTF("%" PRIuPTR " %s (%u male%s, %u female%s, %u ambiguous) loaded from .fam.\n", unfiltered_sample_ct, species_str(unfiltered_sample_ct), male_ct, (male_ct == 1)? "" : "s", female_ct, (female_ct == 1)? "" : "s", gender_unk_ct);
        retval = write_nosex(outname, outname_end, unfiltered_sample_ct, sample_exclude, sex_nm, gender_unk_ct, sample_ids, max_sample_id_len);
        if (retval) {
          goto plink_cnv_ret_1;
        }
      } else {
        LOGPRINTF("%" PRIuPTR " %s (%u male%s, %u female%s) loaded from .fam.\n", unfiltered_sample_ct, species_str(unfiltered_sample_ct), male_ct, (male_ct == 1)? "" : "s", female_ct, (female_ct == 1)? "" : "s");
      }
    }
    uii = popcount_longs(pheno_nm, unfiltered_sample_ctl);
    if (uii) {
      LOGPRINTF("%u phenotype value%s loaded from .fam.\n", uii, (uii == 1)? "" : "s");
    }
    if (phenoname && fopen_checked(phenoname, "r", &phenofile)) {
      goto plink_cnv_ret_OPEN_FAIL;
    }
    if (phenofile || update_ids_fname || update_parents_fname || update_sex_fname || (filter_flags & FILTER_TAIL_PHENO)) {
      unsigned char* bigstack_mark2 = g_bigstack_base;
      retval = sort_item_ids(unfiltered_sample_ct, sample_exclude, 0, sample_ids, max_sample_id_len, 0, 0, strcmp_deref, &sorted_sample_ids, &sample_id_map);
      if (retval) {
        goto plink_cnv_ret_1;
      }
      if (makepheno_str) {
        retval = makepheno_load(phenofile, makepheno_str, unfiltered_sample_ct, sorted_sample_ids, max_sample_id_len, sample_id_map, pheno_nm, &pheno_c);
        if (retval) {
          goto plink_cnv_ret_1;
        }
      } else if (phenofile) {
        retval = load_pheno(phenofile, unfiltered_sample_ct, 0, sorted_sample_ids, max_sample_id_len, sample_id_map, missing_pheno, (misc_flags / MISC_AFFECTION_01) & 1, mpheno_col, phenoname_str, pheno_nm, &pheno_c, &pheno_d, nullptr, 0);
        if (retval) {
          if (retval == LOAD_PHENO_LAST_COL) {
            logprintb();
            retval = RET_INVALID_FORMAT;
          }
          goto plink_cnv_ret_1;
        }
      }
      if (filter_flags & FILTER_TAIL_PHENO) {
        retval = convert_tail_pheno(unfiltered_sample_ct, pheno_nm, &pheno_c, &pheno_d, tail_bottom, tail_top, (double)missing_pheno);
        if (retval) {
          goto plink_cnv_ret_1;
        }
      }
      bigstack_reset(bigstack_mark2);
    }
    if (update_ids_fname || update_parents_fname || update_sex_fname || keepname || keepfamname || removename || removefamname || filter_attrib_sample_fname || filtername) {
      unsigned char* bigstack_mark2 = g_bigstack_base;
      retval = sort_item_ids(unfiltered_sample_ct, sample_exclude, sample_exclude_ct, sample_ids, max_sample_id_len, 0, 0, strcmp_deref, &sorted_sample_ids, &sample_id_map);
      if (retval) {
        goto plink_cnv_ret_1;
      }
      const uintptr_t cur_sample_ct = unfiltered_sample_ct - sample_exclude_ct;
      if (update_ids_fname) {
        retval = update_sample_ids(update_ids_fname, sorted_sample_ids, cur_sample_ct, max_sample_id_len, sample_id_map, sample_ids);
        if (retval) {
          goto plink_cnv_ret_1;
        }
      } else {
        if (update_parents_fname) {
          retval = update_sample_parents(update_parents_fname, sorted_sample_ids, cur_sample_ct, max_sample_id_len, sample_id_map, paternal_ids, max_paternal_id_len, maternal_ids, max_maternal_id_len, founder_info);
          if (retval) {
            goto plink_cnv_ret_1;
          }
        }
        if (update_sex_fname) {
          retval = update_sample_sexes(update_sex_fname, update_sex_col, sorted_sample_ids, cur_sample_ct, max_sample_id_len, sample_id_map, sex_nm, sex_male);
          if (retval) {
            goto plink_cnv_ret_1;
          }
          uint32_t male_ct;
          uint32_t female_ct;
          count_genders(sex_nm, sex_male, sample_exclude, unfiltered_sample_ct, &male_ct, &female_ct, &gender_unk_ct);
        }
      }
      if (keepfamname) {
        retval = keep_or_remove(keepfamname, sorted_sample_ids, cur_sample_ct, max_sample_id_len, sample_id_map, unfiltered_sample_ct, sample_exclude, &sample_exclude_ct, 2, 0);
        if (retval) {
          goto plink_cnv_ret_1;
        }
      }
      if (keepname) {
        retval = keep_or_remove(keepname, sorted_sample_ids, cur_sample_ct, max_sample_id_len, sample_id_map, unfiltered_sample_ct, sample_exclude, &sample_exclude_ct, 0, 0);
        if (retval) {
          goto plink_cnv_ret_1;
        }
      }
      if (removefamname) {
        retval = keep_or_remove(removefamname, sorted_sample_ids, cur_sample_ct, max_sample_id_len, sample_id_map, unfiltered_sample_ct, sample_exclude, &sample_exclude_ct, 3, 0);
        if (retval) {
          goto plink_cnv_ret_1;
        }
      }
      if (removename) {
        retval = keep_or_remove(removename, sorted_sample_ids, cur_sample_ct, max_sample_id_len, sample_id_map, unfiltered_sample_ct, sample_exclude, &sample_exclude_ct, 1, 0);
        if (retval) {
          goto plink_cnv_ret_1;
        }
      }
      if (filter_attrib_sample_fname) {
        retval = filter_attrib_sample(filter_attrib_sample_fname, filter_attrib_sample_liststr, sorted_sample_ids, cur_sample_ct, max_sample_id_len, sample_id_map, unfiltered_sample_ct, 0, sample_exclude, &sample_exclude_ct);
        if (retval) {
          goto plink_cnv_ret_1;
        }
      }
      if (filtername) {
        if (!mfilter_col) {
          mfilter_col = 1;
        }
        retval = filter_samples_file(filtername, sorted_sample_ids, cur_sample_ct, max_sample_id_len, sample_id_map, unfiltered_sample_ct, sample_exclude, &sample_exclude_ct, filtervals_flattened, mfilter_col, 0);
        if (retval) {
          goto plink_cnv_ret_1;
        }
      }
      bigstack_reset(bigstack_mark2);
    }
    // pheno_nm_test: phenotypes usable by association tests.  Like the rest of
    // PLINK, ignore phenotypes of ambiguous-sex samples unless --allow-no-sex
    // was specified.  --cnv-write only drops them under --must-have-sex.
    uintptr_t* pheno_nm_test;
    uintptr_t* pheno_nm_write = pheno_nm;
    if (bigstack_alloc_ul(unfiltered_sample_ctl, &pheno_nm_test)) {
      goto plink_cnv_ret_NOMEM;
    }
    memcpy(pheno_nm_test, pheno_nm, unfiltered_sample_ctl * sizeof(intptr_t));
    if (gender_unk_ct && (!(sex_missing_pheno & ALLOW_NO_SEX))) {
      uii = popcount_longs_exclude(pheno_nm_test, sex_nm, unfiltered_sample_ctl);
      if (uii) {
        bitvec_and(sex_nm, unfiltered_sample_ctl, pheno_nm_test);
        if (analysis_req) {
          logerrprint("Warning: Ignoring phenotypes of missing-sex samples.  If you don't want those\nphenotypes to be ignored, use the --allow-no-sex flag.\n");
        }
      }
    }
    if (gender_unk_ct && (sex_missing_pheno & MUST_HAVE_SEX)) {
      if (bigstack_alloc_ul(unfiltered_sample_ctl, &pheno_nm_write)) {
        goto plink_cnv_ret_NOMEM;
      }
      memcpy(pheno_nm_write, pheno_nm, unfiltered_sample_ctl * sizeof(intptr_t));
      bitvec_and(sex_nm, unfiltered_sample_ctl, pheno_nm_write);
    }
    if (filter_flags & FILTER_PRUNE) {
      bitvec_ornot(pheno_nm_test, unfiltered_sample_ctl, sample_exclude);
      zero_trailing_bits(unfiltered_sample_ct, sample_exclude);
      sample_exclude_ct = popcount_longs(sample_exclude, unfiltered_sample_ctl);
      if (sample_exclude_ct == unfiltered_sample_ct) {
        LOGERRPRINTF("Error: All %s removed by --prune.\n", g_species_plural);
        goto plink_cnv_ret_ALL_SAMPLES_EXCLUDED;
      }
      LOGPRINTF("--prune: %" PRIuPTR " %s remaining.\n", unfiltered_sample_ct - sample_exclude_ct, species_str(unfiltered_sample_ct == sample_exclude_ct + 1));
    }
    if (filter_flags & (FILTER_BINARY_CASES | FILTER_BINARY_CONTROLS)) {
      if (!pheno_c) {
        logerrprint("Error: --filter-cases/--filter-controls requires a case/control phenotype.\n");
        goto plink_cnv_ret_INVALID_CMDLINE;
      }
      const uintptr_t prev_exclude_ct = sample_exclude_ct;
      filter_samples_bitfields(unfiltered_sample_ct, sample_exclude, &sample_exclude_ct, pheno_c, (filter_flags / FILTER_BINARY_CASES) & 1, pheno_nm);
      if (sample_exclude_ct == unfiltered_sample_ct) {
        LOGERRPRINTF("Error: All %s removed due to case/control status (--filter-%s).\n", g_species_plural, (filter_flags & FILTER_BINARY_CASES)? "cases" : "controls");
        goto plink_cnv_ret_ALL_SAMPLES_EXCLUDED;
      }
      const uintptr_t removed_ct = sample_exclude_ct - prev_exclude_ct;
      LOGPRINTF("%" PRIuPTR " %s removed due to case/control status (--filter-%s).\n", removed_ct, species_str(removed_ct), (filter_flags & FILTER_BINARY_CASES)? "cases" : "controls");
    }
    if (filter_flags & (FILTER_BINARY_FEMALES | FILTER_BINARY_MALES)) {
      const uintptr_t prev_exclude_ct = sample_exclude_ct;
      filter_samples_bitfields(unfiltered_sample_ct, sample_exclude, &sample_exclude_ct, sex_male, (filter_flags / FILTER_BINARY_MALES) & 1, sex_nm);
      if (sample_exclude_ct == unfiltered_sample_ct) {
        LOGERRPRINTF("Error: All %s removed due to gender filter (--filter-%s).\n", g_species_plural, (filter_flags & FILTER_BINARY_MALES)? "males" : "females");
        goto plink_cnv_ret_ALL_SAMPLES_EXCLUDED;
      }
      const uintptr_t removed_ct = sample_exclude_ct - prev_exclude_ct;
      LOGPRINTF("%" PRIuPTR " %s removed due to gender filter (--filter-%s).\n", removed_ct, species_str(removed_ct), (filter_flags & FILTER_BINARY_MALES)? "males" : "females");
    }
    if (filter_flags & (FILTER_BINARY_FOUNDERS | FILTER_BINARY_NONFOUNDERS)) {
      const uintptr_t prev_exclude_ct = sample_exclude_ct;
      filter_samples_bitfields(unfiltered_sample_ct, sample_exclude, &sample_exclude_ct, founder_info, (filter_flags / FILTER_BINARY_FOUNDERS) & 1, nullptr);
      if (sample_exclude_ct == unfiltered_sample_ct) {
        LOGERRPRINTF("Error: All %s removed due to founder status (--filter-%s).\n", g_species_plural, (filter_flags & FILTER_BINARY_FOUNDERS)? "founders" : "nonfounders");
        goto plink_cnv_ret_ALL_SAMPLES_EXCLUDED;
      }
      const uintptr_t removed_ct = sample_exclude_ct - prev_exclude_ct;
      LOGPRINTF("%" PRIuPTR " %s removed due to founder status (--filter-%s).\n", removed_ct, species_str(removed_ct), (filter_flags & FILTER_BINARY_FOUNDERS)? "founders" : "nonfounders");
    }
    if (cluster_ptr->fname || (misc_flags & MISC_FAMILY_CLUSTERS)) {
      retval = load_clusters(cluster_ptr->fname, unfiltered_sample_ct, sample_exclude, &sample_exclude_ct, sample_ids, max_sample_id_len, mwithin_col, (misc_flags / MISC_LOAD_CLUSTER_KEEP_NA) & 1, &cluster_ct, &cluster_map, &cluster_starts, &cluster_ids, &max_cluster_id_len, cluster_ptr->keep_fname, cluster_ptr->keep_flattened, cluster_ptr->remove_fname, cluster_ptr->remove_flattened, 0);
      if (retval) {
        goto plink_cnv_ret_1;
      }
    }
    sample_ct = unfiltered_sample_ct - sample_exclude_ct;
    if (!sample_ct) {
      LOGERRPRINTF("Error: No %s pass QC.\n", g_species_plural);
      goto plink_cnv_ret_ALL_SAMPLES_EXCLUDED;
    }
    bitvec_andnot(sample_exclude, unfiltered_sample_ctl, pheno_nm_test);
    calc_plink_maxfid(unfiltered_sample_ct, sample_exclude, sample_ct, sample_ids, max_sample_id_len, &plink_maxfid, &plink_maxiid);
    retval = sort_item_ids(unfiltered_sample_ct, sample_exclude, sample_exclude_ct, match_sample_ids, max_sample_id_len, 0, 0, strcmp_deref, &sorted_sample_ids, &sample_id_map);
    if (retval) {
      goto plink_cnv_ret_1;
    }

    // Load the segments.  Each segment needs to be matched to a sample,
    // pass the filters, and cover at least one .cnv.map position.
    char* id_buf;
    if (bigstack_alloc_c(max_sample_id_len, &id_buf)) {
      goto plink_cnv_ret_NOMEM;
    }
    segs = (Cnv_seg*)g_bigstack_base;
    const uintptr_t max_seg_ct = bigstack_left() / sizeof(Cnv_seg);
    uintptr_t line_idx = 0;
    uintptr_t raw_seg_ct = 0;
    uintptr_t sample_match_ct = 0;
    uintptr_t filter_pass_ct = 0;
    uintptr_t region_fail_ct = 0;
    uintptr_t unmapped_ct = 0;
    rewind(cnvfile);
    uint32_t is_first_line = 1;
    while (1) {
      char* fid_ptr = cnv_next_line(cnvfile, &line_idx, &retval);
      if (!fid_ptr) {
        if (retval) {
          goto plink_cnv_ret_1;
        }
        break;
      }
      if (is_first_line) {
        is_first_line = 0;
        if (cnv_is_header(fid_ptr)) {
          continue;
        }
      }
      ++raw_seg_ct;
      char* fid_end = token_endnn(fid_ptr);
      char* iid_ptr = skip_initial_spaces(fid_end);
      char* iid_end = token_endnn(iid_ptr);
      char* chrom_ptr = skip_initial_spaces(iid_end);
      if (is_eoln_kns(*chrom_ptr)) {
        LOGERRPRINTF("Error: Line %" PRIuPTR " of .cnv file has fewer tokens than expected.\n", line_idx);
        goto plink_cnv_ret_INVALID_FORMAT;
      }
      const uintptr_t fid_slen = (uintptr_t)(fid_end - fid_ptr);
      const uintptr_t iid_slen = (uintptr_t)(iid_end - iid_ptr);
      if (fid_slen + iid_slen + 1 >= max_sample_id_len) {
        continue;
      }
      memcpy(memcpyax(id_buf, fid_ptr, fid_slen, '\t'), iid_ptr, iid_slen);
      const int32_t sorted_idx = bsearch_str(id_buf, fid_slen + iid_slen + 1, sorted_sample_ids, max_sample_id_len, sample_ct);
      if (sorted_idx == -1) {
        continue;
      }
      ++sample_match_ct;
      if (seg_ct == max_seg_ct) {
        goto plink_cnv_ret_NOMEM;
      }
      Cnv_seg* cur_seg = &(segs[seg_ct]);
      uint32_t line_status;
      retval = cnv_parse_line(chrom_ptr, line_idx, &lfilter, chrom_info_ptr, cur_seg, &line_status);
      if (retval) {
        goto plink_cnv_ret_1;
      }
      if (line_status == CNV_LINE_SKIPPED_CHROM) {
        continue;
      }
      if (line_status == CNV_LINE_FILTERED) {
        continue;
      }
      ++filter_pass_ct;
      if (line_status == CNV_LINE_REGION_FILTERED) {
        ++region_fail_ct;
        continue;
      }
      const uint32_t chrom_idx = cur_seg->chrom_idx;
      if (chrom_idx >= chrom_code_end) {
        ++unmapped_ct;
        continue;
      }
      const uint32_t chrom_marker_start = marker_chrom_start[chrom_idx];
      const uint32_t chrom_marker_ct = marker_chrom_start[chrom_idx + 1] - chrom_marker_start;
      if (!chrom_marker_ct) {
        ++unmapped_ct;
        continue;
      }
      const uint32_t* chrom_marker_pos = &(marker_pos[chrom_marker_start]);
      // first position >= bp1, first position > bp2
      uii = uint32arr_greater_than(chrom_marker_pos, chrom_marker_ct, cur_seg->bp1);
      ujj = (cur_seg->bp2 == 0xffffffffU)? chrom_marker_ct : uint32arr_greater_than(chrom_marker_pos, chrom_marker_ct, cur_seg->bp2 + 1);
      if (uii == ujj) {
        ++unmapped_ct;
        continue;
      }
      cur_seg->first_marker = chrom_marker_start + uii;
      cur_seg->last_marker = chrom_marker_start + ujj - 1;
      cur_seg->sample_uidx = sample_id_map[(uint32_t)sorted_idx];
      cur_seg->line_idx = line_idx;
      ++seg_ct;
    }
    bigstack_alloc(seg_ct * sizeof(Cnv_seg));
    LOGPRINTF("%" PRIuPTR " .cnv entr%s scanned; %" PRIuPTR " matched a remaining sample, of which %" PRIuPTR " passed filters.\n", raw_seg_ct, (raw_seg_ct == 1)? "y" : "ies", sample_match_ct, filter_pass_ct);
    if (intersect_filter_type & CNV_INTERSECT) {
      LOGPRINTF("%" PRIuPTR " of these intersected at least one --cnv-intersect region.\n", filter_pass_ct - region_fail_ct);
    } else if (intersect_filter_type & CNV_EXCLUDE) {
      LOGPRINTF("%" PRIuPTR " of these did not intersect any --cnv-exclude region.\n", filter_pass_ct - region_fail_ct);
    }
    if (unmapped_ct) {
      LOGPRINTF("%" PRIuPTR " did not cover any .cnv.map position.\n", unmapped_ct);
    }
    LOGPRINTF("%" PRIuPTR " segment%s remaining.\n", seg_ct, (seg_ct == 1)? "" : "s");
    if (freq_type & (CNV_FREQ_FILTER | CNV_FREQ_METHOD2)) {
      retval = cnv_freq_filter(freq_type, freq_val, freq_val2, marker_ct, marker_pos, marker_chrom_start, chrom_code_end, segs, &seg_ct);
      if (retval) {
        goto plink_cnv_ret_1;
      }
    }

    if (cnv_calc_type & CNV_WRITE) {
      // Rewrite the kept .cnv lines (with possibly-updated sample IDs), and
      // write a matching .fam.
      // Compare resolved paths, so that e.g. "--cfile ./x --out x" is caught.
      // Both destinations are checked before either is opened.
      memcpy(outname_end, ".cnv", 5);
      if (cnv_write_target_is_input(cnvname, outname)) {
        logerrprint("Error: --cnv-write would overwrite the input .cnv file.  Use a different --out\nprefix.\n");
        goto plink_cnv_ret_INVALID_CMDLINE;
      }
      memcpy(outname_end, ".fam", 5);
      if (cnv_write_target_is_input(famname, outname)) {
        logerrprint("Error: --cnv-write would overwrite the input .fam file.  Use a different --out\nprefix.\n");
        goto plink_cnv_ret_INVALID_CMDLINE;
      }
      memcpy(outname_end, ".cnv", 5);
      if (fopen_checked(outname, "w", &outfile)) {
        goto plink_cnv_ret_OPEN_FAIL;
      }
      const uint32_t write_freq = (cnv_calc_type / CNV_WRITE_FREQ) & 1;
      if (fputs_checked(write_freq? "FID\tIID\tCHR\tBP1\tBP2\tTYPE\tSCORE\tSITES\tFREQ\n" : "FID\tIID\tCHR\tBP1\tBP2\tTYPE\tSCORE\tSITES\n", outfile)) {
        goto plink_cnv_ret_WRITE_FAIL;
      }
      rewind(cnvfile);
      line_idx = 0;
      uintptr_t seg_idx = 0;
      while (seg_idx < seg_ct) {
        char* fid_ptr = cnv_next_line(cnvfile, &line_idx, &retval);
        if (!fid_ptr) {
          if (!retval) {
            // file changed under us
            retval = RET_READ_FAIL;
          }
          goto plink_cnv_ret_1;
        }
        if (line_idx != segs[seg_idx].line_idx) {
          continue;
        }
        // Sample IDs may have been changed by --update-ids, so they're taken
        // from sample_ids[]; the rest of the line is copied.  The output line
        // is assembled in the second half of g_textbuf.
        char* rptr = next_token_mult(fid_ptr, 2);
        if (strlen(rptr) + max_sample_id_len > MAXLINELEN + 128) {
          LOGERRPRINTF("Error: Line %" PRIuPTR " of .cnv file is pathologically long.\n", line_idx);
          goto plink_cnv_ret_INVALID_FORMAT;
        }
        char* write_start = &(g_textbuf[MAXLINELEN]);
        char* wptr = strcpyax(write_start, &(sample_ids[segs[seg_idx].sample_uidx * max_sample_id_len]), '\t');
        for (uii = 0; uii < 6; uii++) {
          char* token_end = token_endnn(rptr);
          wptr = memcpya(wptr, rptr, (uintptr_t)(token_end - rptr));
          *wptr++ = '\t';
          rptr = skip_initial_spaces(token_end);
        }
        if (write_freq) {
          wptr = uint32toa_x(segs[seg_idx].freq, '\n', wptr);
        } else {
          wptr[-1] = '\n';
        }
        if (fwrite_checked(write_start, wptr - write_start, outfile)) {
          goto plink_cnv_ret_WRITE_FAIL;
        }
        ++seg_idx;
      }
      if (fclose_null(&outfile)) {
        goto plink_cnv_ret_WRITE_FAIL;
      }
      memcpy(outname_end, ".fam", 5);
      retval = write_fam(outname, unfiltered_sample_ct, sample_exclude, sample_ct, sample_ids, max_sample_id_len, paternal_ids, max_paternal_id_len, maternal_ids, max_maternal_id_len, sex_nm, sex_male, pheno_nm_write, pheno_c, pheno_d, output_missing_pheno, ' ', nullptr);
      if (retval) {
        goto plink_cnv_ret_1;
      }
      *outname_end = '\0';
      LOGPRINTFWW("--cnv-write: %s.cnv + %s.fam written.\n", outname, outname);
    }
    if (!analysis_req) {
      goto plink_cnv_ret_1;
    }

    // Per-sample summaries, for all remaining samples.
    uint32_t* sample_seg_cts;
    double* sample_kbs;
    uint32_t* sample_region_cts;
    if (bigstack_calloc_ui(unfiltered_sample_ct, &sample_seg_cts) ||
        bigstack_calloc_d(unfiltered_sample_ct, &sample_kbs) ||
        bigstack_calloc_ui(unfiltered_sample_ct, &sample_region_cts)) {
      goto plink_cnv_ret_NOMEM;
    }
    for (uintptr_t seg_idx = 0; seg_idx < seg_ct; seg_idx++) {
      const Cnv_seg* cur_seg = &(segs[seg_idx]);
      const uint32_t sample_uidx = cur_seg->sample_uidx;
      sample_seg_cts[sample_uidx] += 1;
      sample_kbs[sample_uidx] += ((double)(cur_seg->bp2 - cur_seg->bp1)) * 0.001;
      sample_region_cts[sample_uidx] += cur_seg->region_ct;
    }
    const uint32_t write_region_ct = (intersect_filter_type / CNV_COUNT) & 1;
    {
      memcpy(outname_end, ".cnv.indiv", 11);
      if (fopen_checked(outname, "w", &outfile)) {
        goto plink_cnv_ret_OPEN_FAIL;
      }
      char* wptr = fw_strcpyn(plink_maxfid, 3, "FID", g_textbuf);
      *wptr++ = ' ';
      wptr = fw_strcpyn(plink_maxiid, 3, "IID", wptr);
      wptr = strcpya(wptr, "      PHE     NSEG         KB      KBAVG");
      if (write_region_ct) {
        wptr = strcpya(wptr, "    COUNT");
      }
      *wptr++ = '\n';
      if (fwrite_checked(g_textbuf, wptr - g_textbuf, outfile)) {
        goto plink_cnv_ret_WRITE_FAIL;
      }
      const uint32_t omp_slen = strlen(output_missing_pheno);
      uintptr_t sample_uidx = 0;
      for (uintptr_t sample_idx = 0; sample_idx < sample_ct; sample_idx++, sample_uidx++) {
        next_unset_ul_unsafe_ck(sample_exclude, &sample_uidx);
        wptr = cnv_fid_iid_write(&(sample_ids[sample_uidx * max_sample_id_len]), plink_maxfid, plink_maxiid, g_textbuf);
        if (!IS_SET(pheno_nm, sample_uidx)) {
          wptr = fw_strcpyn(8, omp_slen, output_missing_pheno, wptr);
        } else if (pheno_c) {
          wptr = memseta(wptr, 32, 7);
          *wptr++ = '1' + IS_SET(pheno_c, sample_uidx);
        } else {
          wptr = dtoa_g_wxp4(pheno_d[sample_uidx], 8, wptr);
        }
        *wptr++ = ' ';
        const uint32_t cur_seg_ct = sample_seg_cts[sample_uidx];
        wptr = uint32toa_w8x(cur_seg_ct, ' ', wptr);
        const double cur_kb = sample_kbs[sample_uidx];
        wptr = width_force(10, wptr, dtoa_f_p3(cur_kb, wptr));
        *wptr++ = ' ';
        wptr = width_force(10, wptr, dtoa_f_p3(cur_seg_ct? (cur_kb / ((double)cur_seg_ct)) : 0.0, wptr));
        if (write_region_ct) {
          *wptr++ = ' ';
          wptr = uint32toa_w8(sample_region_cts[sample_uidx], wptr);
        }
        *wptr++ = '\n';
        if (fwrite_checked(g_textbuf, wptr - g_textbuf, outfile)) {
          goto plink_cnv_ret_WRITE_FAIL;
        }
      }
      if (fclose_null(&outfile)) {
        goto plink_cnv_ret_WRITE_FAIL;
      }
      LOGPRINTFWW("Per-sample summary written to %s .\n", outname);
    }

    // Association/burden test setup.
    const uint32_t is_qt = (pheno_d != nullptr);
    if (!pheno_c && !pheno_d) {
      logerrprint("Error: CNV association/burden tests require a phenotype.\n");
      goto plink_cnv_ret_INVALID_CMDLINE;
    }
    if (is_qt && (cnv_calc_type & (CNV_SAMPLE_PERM | CNV_TEST_REGION))) {
      LOGERRPRINTF("Error: %s requires a case/control phenotype.\n", (cnv_calc_type & CNV_SAMPLE_PERM)? "--cnv-indiv-perm" : "--cnv-test-region");
      goto plink_cnv_ret_INVALID_CMDLINE;
    }
    const uint32_t test_ct = popcount_longs(pheno_nm_test, unfiltered_sample_ctl);
    if (test_ct < 2) {
      logerrprint("Error: Fewer than two remaining samples have nonmissing phenotypes.\n");
      goto plink_cnv_ret_DEGENERATE_DATA;
    }
    uint32_t* uidx_to_test_idx;
    uint32_t* test_seg_cts;
    double* test_kbs;
    uint32_t* test_region_cts;
    unsigned char* orig_is_case = nullptr;
    unsigned char* perm_is_case = nullptr;
    double* orig_pheno = nullptr;
    double* perm_pheno = nullptr;
    if (bigstack_alloc_ui(unfiltered_sample_ct, &uidx_to_test_idx) ||
        bigstack_alloc_ui(test_ct, &test_seg_cts) ||
        bigstack_alloc_d(test_ct, &test_kbs) ||
        bigstack_alloc_ui(test_ct, &test_region_cts)) {
      goto plink_cnv_ret_NOMEM;
    }
    if (is_qt) {
      if (bigstack_alloc_d(test_ct, &orig_pheno) ||
          bigstack_alloc_d(test_ct, &perm_pheno)) {
        goto plink_cnv_ret_NOMEM;
      }
    } else {
      if (bigstack_alloc_uc(test_ct, &orig_is_case) ||
          bigstack_alloc_uc(test_ct, &perm_is_case)) {
        goto plink_cnv_ret_NOMEM;
      }
    }
    uint32_t case_ct = 0;
    double pheno_sum = 0.0;
    {
      uint32_t test_idx = 0;
      for (uint32_t sample_uidx = 0; sample_uidx < unfiltered_sample_ct; sample_uidx++) {
        if (!IS_SET(pheno_nm_test, sample_uidx)) {
          uidx_to_test_idx[sample_uidx] = 0xffffffffU;
          continue;
        }
        uidx_to_test_idx[sample_uidx] = test_idx;
        test_seg_cts[test_idx] = sample_seg_cts[sample_uidx];
        test_kbs[test_idx] = sample_kbs[sample_uidx];
        test_region_cts[test_idx] = sample_region_cts[sample_uidx];
        if (is_qt) {
          orig_pheno[test_idx] = pheno_d[sample_uidx];
          pheno_sum += pheno_d[sample_uidx];
        } else {
          orig_is_case[test_idx] = IS_SET(pheno_c, sample_uidx);
          case_ct += orig_is_case[test_idx];
        }
        ++test_idx;
      }
    }
    if ((!is_qt) && ((!case_ct) || (case_ct == test_ct))) {
      logerrprint("Error: CNV case/control tests require at least one case and one control.\n");
      goto plink_cnv_ret_DEGENERATE_DATA;
    }
    if (is_qt) {
      LOGPRINTF("%u %s with nonmissing phenotype%s.\n", test_ct, species_str(test_ct), (test_ct == 1)? "" : "s");
    } else {
      LOGPRINTF("%u case%s and %u control%s.\n", case_ct, (case_ct == 1)? "" : "s", test_ct - case_ct, (test_ct - case_ct == 1)? "" : "s");
    }

    // Permutation clusters: lists of test-sample indices.  Without
    // --within/--family, everyone is in one cluster; with them, samples not
    // assigned to a cluster are not permuted.  (cluster_starts is non-null,
    // possibly with cluster_ct == 0, whenever --within/--family was given.)
    uint32_t* test_cluster_idxs = nullptr;
    uint32_t perm_cluster_ct = 0;
    uint32_t* perm_cluster_starts;
    uint32_t* perm_cluster_members;
    if (cluster_starts) {
      if (bigstack_alloc_ui(test_ct, &test_cluster_idxs) ||
          bigstack_alloc_ui(cluster_ct + 1, &perm_cluster_starts) ||
          bigstack_alloc_ui(test_ct, &perm_cluster_members)) {
        goto plink_cnv_ret_NOMEM;
      }
      fill_uint_one(test_ct, test_cluster_idxs);
      uint32_t member_ct = 0;
      perm_cluster_starts[0] = 0;
      for (uint32_t cluster_idx = 0; cluster_idx < cluster_ct; cluster_idx++) {
        const uint32_t cluster_start_ct = member_ct;
        for (uint32_t map_idx = cluster_starts[cluster_idx]; map_idx < cluster_starts[cluster_idx + 1]; map_idx++) {
          const uint32_t test_idx = uidx_to_test_idx[cluster_map[map_idx]];
          if (test_idx != 0xffffffffU) {
            test_cluster_idxs[test_idx] = cluster_idx;
            perm_cluster_members[member_ct++] = test_idx;
          }
        }
        if (member_ct - cluster_start_ct < 2) {
          // nothing to shuffle
          member_ct = cluster_start_ct;
        } else {
          perm_cluster_starts[++perm_cluster_ct] = member_ct;
        }
      }
    } else {
      if (bigstack_alloc_ui(2, &perm_cluster_starts) ||
          bigstack_alloc_ui(test_ct, &perm_cluster_members)) {
        goto plink_cnv_ret_NOMEM;
      }
      perm_cluster_ct = 1;
      perm_cluster_starts[0] = 0;
      perm_cluster_starts[1] = test_ct;
      for (uint32_t test_idx = 0; test_idx < test_ct; test_idx++) {
        perm_cluster_members[test_idx] = test_idx;
      }
    }
    if ((sample_mperms || test_mperms || test_region_mperms) && cluster_starts) {
      if (!perm_cluster_ct) {
        logerrprint("Error: No size 2+ clusters for permutation test.\n");
        goto plink_cnv_ret_INVALID_CMDLINE;
      }
      LOGPRINTF("Permuting within %u cluster%s.\n", perm_cluster_ct, (perm_cluster_ct == 1)? "" : "s");
    }

    if (cnv_calc_type & CNV_SAMPLE_PERM) {
      // --cnv-indiv-perm: global burden test
      const uint32_t burden_test_ct = write_region_ct? 7 : 4;
      const char burden_test_names[7][6] = {"RATE", "PROP", "TOTKB", "AVGKB", "GRATE", "GPROP", "GRICH"};
      memcpy(outname_end, ".cnv.grp.summary", 17);
      if (fopen_checked(outname, "w", &outfile)) {
        goto plink_cnv_ret_OPEN_FAIL;
      }
      uint32_t max_grp_slen = 3;
      if (cluster_ct) {
        if (max_cluster_id_len - 1 > max_grp_slen) {
          max_grp_slen = max_cluster_id_len - 1;
        }
      }
      if (max_grp_slen < 8) {
        max_grp_slen = 8;
      }
      char* wptr = strcpya(g_textbuf, "        TEST ");
      wptr = fw_strcpyn(max_grp_slen, 3, "GRP", wptr);
      wptr = strcpya(wptr, "          AFF        UNAFF\n");
      if (fwrite_checked(g_textbuf, wptr - g_textbuf, outfile)) {
        goto plink_cnv_ret_WRITE_FAIL;
      }
      // Group rows: all samples, then each cluster (if there are 2+), in
      // PLINK 1.07's order.
      const uint32_t grp_ct = (cluster_ct > 1)? (1 + cluster_ct) : 1;
      double* grp_results;
      uint32_t* grp_seg_cts;
      uint32_t* cluster_member_buf = nullptr;
      if (bigstack_alloc_d(grp_ct * 14, &grp_results) ||
          bigstack_alloc_ui(grp_ct * 2, &grp_seg_cts)) {
        goto plink_cnv_ret_NOMEM;
      }
      if (grp_ct > 1) {
        if (bigstack_alloc_ui(test_ct, &cluster_member_buf)) {
          goto plink_cnv_ret_NOMEM;
        }
      }
      for (uint32_t grp_idx = 0; grp_idx < grp_ct; grp_idx++) {
        uint32_t member_ct = test_ct;
        const uint32_t* members = nullptr;
        if (grp_idx) {
          member_ct = 0;
          for (uint32_t test_idx = 0; test_idx < test_ct; test_idx++) {
            if (test_cluster_idxs[test_idx] == grp_idx - 1) {
              cluster_member_buf[member_ct++] = test_idx;
            }
          }
          members = cluster_member_buf;
        }
        double* cur_results = &(grp_results[grp_idx * 14]);
        grp_seg_cts[2 * grp_idx] = cnv_burden_group(member_ct, members, test_seg_cts, test_kbs, test_region_cts, orig_is_case, 1, cur_results);
        grp_seg_cts[2 * grp_idx + 1] = cnv_burden_group(member_ct, members, test_seg_cts, test_kbs, test_region_cts, orig_is_case, 0, &(cur_results[7]));
      }
      // As in PLINK 1.07, the all-sample rows come first (N, i.e. segment
      // count, then one row per test), followed by the per-cluster rows
      // grouped by test.
      for (uint32_t row_idx = 0; row_idx < (1 + burden_test_ct) * grp_ct; row_idx++) {
        uint32_t row_type;
        uint32_t grp_idx;
        if (row_idx <= burden_test_ct) {
          row_type = row_idx;
          grp_idx = 0;
        } else {
          const uint32_t cluster_row_idx = row_idx - 1 - burden_test_ct;
          row_type = cluster_row_idx / cluster_ct;
          grp_idx = 1 + (cluster_row_idx % cluster_ct);
        }
        {
          wptr = fw_strcpy(12, row_type? burden_test_names[row_type - 1] : "N", g_textbuf);
          *wptr++ = ' ';
          if (!grp_idx) {
            wptr = fw_strcpyn(max_grp_slen, 3, "ALL", wptr);
          } else {
            wptr = fw_strcpy(max_grp_slen, &(cluster_ids[(grp_idx - 1) * max_cluster_id_len]), wptr);
          }
          for (uint32_t is_unaff = 0; is_unaff < 2; is_unaff++) {
            *wptr++ = ' ';
            const uint32_t cur_seg_ct = grp_seg_cts[2 * grp_idx + is_unaff];
            if (!row_type) {
              wptr = memseta(wptr, 32, 2);
              wptr = uint32toa_w10(cur_seg_ct, wptr);
            } else if (grp_idx && (!cur_seg_ct)) {
              // PLINK 1.07 convention for empty within-cluster groups
              wptr = fw_strcpyn(12, 2, "-9", wptr);
            } else {
              wptr = dtoa_g_wxp4(grp_results[grp_idx * 14 + is_unaff * 7 + row_type - 1], 12, wptr);
            }
          }
          *wptr++ = '\n';
          if (fwrite_checked(g_textbuf, wptr - g_textbuf, outfile)) {
            goto plink_cnv_ret_WRITE_FAIL;
          }
        }
      }
      if (fclose_null(&outfile)) {
        goto plink_cnv_ret_WRITE_FAIL;
      }
      LOGPRINTFWW("--cnv-indiv-perm: Group summary written to %s .\n", outname);
      if (sample_mperms) {
        double orig_stats[7];
        double perm_stats[7];
        uint32_t perm_2success_cts[7];
        cnv_burden_stats(test_ct, test_seg_cts, test_kbs, test_region_cts, orig_is_case, burden_test_ct, cc_is_1sided, orig_stats);
        fill_uint_zero(7, perm_2success_cts);
        memcpy(perm_is_case, orig_is_case, test_ct);
        uint32_t next_display = 1;
        for (uint32_t perm_idx = 0; perm_idx < sample_mperms; perm_idx++) {
          cnv_shuffle_cc(perm_cluster_ct, perm_cluster_starts, perm_cluster_members, perm_is_case);
          cnv_burden_stats(test_ct, test_seg_cts, test_kbs, test_region_cts, perm_is_case, burden_test_ct, cc_is_1sided, perm_stats);
          cnv_perm_update(burden_test_ct, orig_stats, perm_stats, perm_2success_cts);
          cnv_perm_progress(perm_idx + 1, sample_mperms, &next_display);
        }
        cnv_perm_finish("--cnv-indiv-perm", sample_mperms);
        memcpy(outname_end, ".cnv.grp.summary.mperm", 23);
        if (fopen_checked(outname, "w", &outfile)) {
          goto plink_cnv_ret_OPEN_FAIL;
        }
        if (fputs_checked("    TEST         EMP1\n", outfile)) {
          goto plink_cnv_ret_WRITE_FAIL;
        }
        for (uint32_t burden_test_idx = 0; burden_test_idx < burden_test_ct; burden_test_idx++) {
          wptr = fw_strcpy(8, burden_test_names[burden_test_idx], g_textbuf);
          *wptr++ = ' ';
          wptr = cnv_emp1_write(perm_2success_cts[burden_test_idx], sample_mperms, wptr);
          *wptr++ = '\n';
          if (fwrite_checked(g_textbuf, wptr - g_textbuf, outfile)) {
            goto plink_cnv_ret_WRITE_FAIL;
          }
        }
        if (fclose_null(&outfile)) {
          goto plink_cnv_ret_WRITE_FAIL;
        }
        LOGPRINTFWW("--cnv-indiv-perm: Permutation test results written to %s .\n", outname);
      }
    }

    if (cnv_calc_type & (CNV_TEST | CNV_TEST_REGION)) {
      // Segments owned by test samples.
      uint32_t test_seg_ct = 0;
      for (uintptr_t seg_idx = 0; seg_idx < seg_ct; seg_idx++) {
        test_seg_ct += (uidx_to_test_idx[segs[seg_idx].sample_uidx] != 0xffffffffU);
      }
      uint32_t* seg_test_idxs;
      if (bigstack_alloc_ui(test_seg_ct + 1, &seg_test_idxs)) {
        goto plink_cnv_ret_NOMEM;
      }
      {
        uint32_t test_seg_idx = 0;
        for (uintptr_t seg_idx = 0; seg_idx < seg_ct; seg_idx++) {
          const uint32_t test_idx = uidx_to_test_idx[segs[seg_idx].sample_uidx];
          if (test_idx != 0xffffffffU) {
            seg_test_idxs[test_seg_idx++] = test_idx;
          }
        }
      }
      const double tot_aff = (double)case_ct;
      const double tot_unaff = (double)(test_ct - case_ct);
      if (cnv_calc_type & CNV_TEST) {
        // --cnv-test: per-position test.  Each test segment's marker interval
        // (extended by --cnv-test-window) is computed, and then each sample's
        // overlapping or adjacent intervals are merged, so that a sample is
        // counted at most once at each position.  (PLINK 1.07 counted
        // segments, which mixes segment counts with sample totals.)
        uint32_t* seg_lo;
        uint32_t* seg_hi;
        uint32_t* pos_test_idxs;
        double* orig_stats;
        double* perm_stats;
        if (bigstack_alloc_ui(test_seg_ct + 1, &seg_lo) ||
            bigstack_alloc_ui(test_seg_ct + 1, &seg_hi) ||
            bigstack_alloc_ui(test_seg_ct + 1, &pos_test_idxs)) {
          goto plink_cnv_ret_NOMEM;
        }
        uint32_t pos_ival_ct = 0;
        {
          Cnv_ival* ivals;
          if (bigstack_alloc_ui(3 * ((uintptr_t)test_seg_ct) + 3, (uint32_t**)(&ivals))) {
            goto plink_cnv_ret_NOMEM;
          }
          uint32_t test_seg_idx = 0;
          for (uintptr_t seg_idx = 0; seg_idx < seg_ct; seg_idx++) {
            const Cnv_seg* cur_seg = &(segs[seg_idx]);
            const uint32_t test_idx = uidx_to_test_idx[cur_seg->sample_uidx];
            if (test_idx == 0xffffffffU) {
              continue;
            }
            uint32_t lo = cur_seg->first_marker;
            uint32_t hi = cur_seg->last_marker;
            if (test_window) {
              // every position within test_window bp of [BP1, BP2]
              const uint32_t chrom_marker_start = marker_chrom_start[cur_seg->chrom_idx];
              const uint32_t chrom_marker_end = marker_chrom_start[cur_seg->chrom_idx + 1];
              const uint32_t bp_lo = (cur_seg->bp1 > test_window)? (cur_seg->bp1 - test_window) : 0;
              const uint64_t bp_hi = ((uint64_t)cur_seg->bp2) + test_window;
              while ((lo > chrom_marker_start) && (marker_pos[lo - 1] >= bp_lo)) {
                --lo;
              }
              while ((hi + 1 < chrom_marker_end) && (marker_pos[hi + 1] <= bp_hi)) {
                ++hi;
              }
            }
            ivals[test_seg_idx].test_idx = test_idx;
            ivals[test_seg_idx].lo = lo;
            ivals[test_seg_idx].hi = hi;
            ++test_seg_idx;
          }
          if (test_seg_ct) {
            qsort(ivals, test_seg_ct, sizeof(Cnv_ival), cnv_ival_cmp);
          }
          for (test_seg_idx = 0; test_seg_idx < test_seg_ct; test_seg_idx++) {
            const Cnv_ival* cur_ival = &(ivals[test_seg_idx]);
            if (pos_ival_ct && (pos_test_idxs[pos_ival_ct - 1] == cur_ival->test_idx) && (cur_ival->lo <= seg_hi[pos_ival_ct - 1] + 1)) {
              if (cur_ival->hi > seg_hi[pos_ival_ct - 1]) {
                seg_hi[pos_ival_ct - 1] = cur_ival->hi;
              }
              continue;
            }
            pos_test_idxs[pos_ival_ct] = cur_ival->test_idx;
            seg_lo[pos_ival_ct] = cur_ival->lo;
            seg_hi[pos_ival_ct] = cur_ival->hi;
            ++pos_ival_ct;
          }
          bigstack_reset(ivals);
        }
        if (bigstack_alloc_d(marker_ct, &orig_stats) ||
            bigstack_alloc_d(marker_ct, &perm_stats)) {
          goto plink_cnv_ret_NOMEM;
        }
        if (test_window) {
          LOGPRINTF("--cnv-test-window: Extending segments by %g kb on each side.\n", ((double)test_window) * 0.001);
        }
        int32_t* aff_cts = nullptr;
        int32_t* unaff_cts = nullptr;
        uint32_t* cover_cts = nullptr;
        double* sum_buf = nullptr;
        double* m1_buf = nullptr;
        double* m0_buf = nullptr;
        if (is_qt) {
          if (bigstack_alloc_ui(marker_ct + 1, &cover_cts) ||
              bigstack_alloc_d(marker_ct + 1, &sum_buf) ||
              bigstack_alloc_d(marker_ct, &m1_buf) ||
              bigstack_alloc_d(marker_ct, &m0_buf)) {
            goto plink_cnv_ret_NOMEM;
          }
          fill_uint_zero(marker_ct + 1, cover_cts);
          for (uint32_t ival_idx = 0; ival_idx < pos_ival_ct; ival_idx++) {
            cover_cts[seg_lo[ival_idx]] += 1;
            cover_cts[seg_hi[ival_idx] + 1] -= 1;
          }
          uint32_t running_ct = 0;
          for (uint32_t marker_idx = 0; marker_idx < marker_ct; marker_idx++) {
            running_ct += cover_cts[marker_idx];
            cover_cts[marker_idx] = running_ct;
          }
          cnv_qt_stats(pos_ival_ct, pos_test_idxs, seg_lo, seg_hi, orig_pheno, marker_ct, cover_cts, pheno_sum, test_ct, qt_is_1sided, sum_buf, m1_buf, m0_buf, orig_stats);
        } else {
          if (bigstack_alloc_i(marker_ct + 1, &aff_cts) ||
              bigstack_alloc_i(marker_ct + 1, &unaff_cts)) {
            goto plink_cnv_ret_NOMEM;
          }
          cnv_cc_coverage(pos_ival_ct, pos_test_idxs, seg_lo, seg_hi, orig_is_case, marker_ct, aff_cts, unaff_cts);
          for (uint32_t marker_idx = 0; marker_idx < marker_ct; marker_idx++) {
            orig_stats[marker_idx] = cnv_cc_chisq((double)aff_cts[marker_idx], (double)unaff_cts[marker_idx], tot_aff, tot_unaff, cc_is_1sided);
          }
        }
        uint32_t plink_maxsnp = max_marker_id_len - 1;
        if (plink_maxsnp < 4) {
          plink_maxsnp = 4;
        }
        memcpy(outname_end, is_qt? ".cnv.qt.summary" : ".cnv.summary", is_qt? 16 : 13);
        if (fopen_checked(outname, "w", &outfile)) {
          goto plink_cnv_ret_OPEN_FAIL;
        }
        char* wptr = strcpya(g_textbuf, " CHR ");
        wptr = fw_strcpyn(plink_maxsnp, 3, "SNP", wptr);
        if (is_qt) {
          wptr = strcpya(wptr, "           BP     NCNV           M1           M0\n");
        } else {
          wptr = strcpya(wptr, "           BP      AFF    UNAFF\n");
        }
        if (fwrite_checked(g_textbuf, wptr - g_textbuf, outfile)) {
          goto plink_cnv_ret_WRITE_FAIL;
        }
        {
          uint32_t chrom_idx = 0;
          for (uint32_t marker_idx = 0; marker_idx < marker_ct; marker_idx++) {
            while (marker_chrom_start[chrom_idx + 1] <= marker_idx) {
              ++chrom_idx;
            }
            wptr = width_force(4, g_textbuf, chrom_name_write(chrom_info_ptr, chrom_idx, g_textbuf));
            *wptr++ = ' ';
            wptr = fw_strcpy(plink_maxsnp, &(marker_ids[marker_idx * max_marker_id_len]), wptr);
            *wptr++ = ' ';
            wptr = memseta(wptr, 32, 2);
            wptr = uint32toa_w10x(marker_pos[marker_idx], ' ', wptr);
            if (is_qt) {
              wptr = uint32toa_w8x(cover_cts[marker_idx], ' ', wptr);
              if (cover_cts[marker_idx]) {
                wptr = dtoa_g_wxp4(m1_buf[marker_idx], 12, wptr);
              } else {
                wptr = fw_strcpyn(12, 2, "NA", wptr);
              }
              *wptr++ = ' ';
              if (cover_cts[marker_idx] != test_ct) {
                wptr = dtoa_g_wxp4(m0_buf[marker_idx], 12, wptr);
              } else {
                wptr = fw_strcpyn(12, 2, "NA", wptr);
              }
            } else {
              wptr = uint32toa_w8x((uint32_t)aff_cts[marker_idx], ' ', wptr);
              wptr = uint32toa_w8((uint32_t)unaff_cts[marker_idx], wptr);
            }
            *wptr++ = '\n';
            if (fwrite_checked(g_textbuf, wptr - g_textbuf, outfile)) {
              goto plink_cnv_ret_WRITE_FAIL;
            }
          }
        }
        if (fclose_null(&outfile)) {
          goto plink_cnv_ret_WRITE_FAIL;
        }
        LOGPRINTFWW("--cnv-test: Positional summary written to %s .\n", outname);
        if (test_mperms) {
          uint32_t* perm_2success_cts;
          double* max_stats;
          if (bigstack_calloc_ui(marker_ct, &perm_2success_cts) ||
              bigstack_alloc_d(test_mperms, &max_stats)) {
            goto plink_cnv_ret_NOMEM;
          }
          if (is_qt) {
            memcpy(perm_pheno, orig_pheno, test_ct * sizeof(double));
          } else {
            memcpy(perm_is_case, orig_is_case, test_ct);
          }
          uint32_t next_display = 1;
          for (uint32_t perm_idx = 0; perm_idx < test_mperms; perm_idx++) {
            if (is_qt) {
              cnv_shuffle_qt(perm_cluster_ct, perm_cluster_starts, perm_cluster_members, perm_pheno);
              cnv_qt_stats(pos_ival_ct, pos_test_idxs, seg_lo, seg_hi, perm_pheno, marker_ct, cover_cts, pheno_sum, test_ct, qt_is_1sided, sum_buf, nullptr, nullptr, perm_stats);
            } else {
              cnv_shuffle_cc(perm_cluster_ct, perm_cluster_starts, perm_cluster_members, perm_is_case);
              cnv_cc_coverage(pos_ival_ct, pos_test_idxs, seg_lo, seg_hi, perm_is_case, marker_ct, aff_cts, unaff_cts);
              for (uint32_t marker_idx = 0; marker_idx < marker_ct; marker_idx++) {
                perm_stats[marker_idx] = cnv_cc_chisq((double)aff_cts[marker_idx], (double)unaff_cts[marker_idx], tot_aff, tot_unaff, cc_is_1sided);
              }
            }
            max_stats[perm_idx] = cnv_perm_update(marker_ct, orig_stats, perm_stats, perm_2success_cts);
            cnv_perm_progress(perm_idx + 1, test_mperms, &next_display);
          }
          cnv_perm_finish("--cnv-test", test_mperms);
#ifdef __cplusplus
          std::sort(max_stats, &(max_stats[test_mperms]));
#else
          qsort(max_stats, test_mperms, sizeof(double), double_cmp);
#endif
          memcpy(outname_end, is_qt? ".cnv.qt.summary.mperm" : ".cnv.summary.mperm", is_qt? 22 : 19);
          if (fopen_checked(outname, "w", &outfile)) {
            goto plink_cnv_ret_OPEN_FAIL;
          }
          wptr = strcpya(g_textbuf, " CHR ");
          wptr = fw_strcpyn(plink_maxsnp, 3, "SNP", wptr);
          wptr = strcpya(wptr, "           BP         EMP1         EMP2\n");
          if (fwrite_checked(g_textbuf, wptr - g_textbuf, outfile)) {
            goto plink_cnv_ret_WRITE_FAIL;
          }
          uint32_t chrom_idx = 0;
          for (uint32_t marker_idx = 0; marker_idx < marker_ct; marker_idx++) {
            while (marker_chrom_start[chrom_idx + 1] <= marker_idx) {
              ++chrom_idx;
            }
            wptr = width_force(4, g_textbuf, chrom_name_write(chrom_info_ptr, chrom_idx, g_textbuf));
            *wptr++ = ' ';
            wptr = fw_strcpy(plink_maxsnp, &(marker_ids[marker_idx * max_marker_id_len]), wptr);
            *wptr++ = ' ';
            wptr = memseta(wptr, 32, 2);
            wptr = uint32toa_w10x(marker_pos[marker_idx], ' ', wptr);
            if (is_qt && ((!cover_cts[marker_idx]) || (cover_cts[marker_idx] == test_ct))) {
              // undefined statistic (see cnv_qt_stats())
              wptr = fw_strcpyn(12, 2, "NA", wptr);
              *wptr++ = ' ';
              wptr = fw_strcpyn(12, 2, "NA", wptr);
            } else {
              wptr = cnv_emp1_write(perm_2success_cts[marker_idx], test_mperms, wptr);
              *wptr++ = ' ';
              wptr = cnv_emp2_write(max_stats, test_mperms, orig_stats[marker_idx], wptr);
            }
            *wptr++ = '\n';
            if (fwrite_checked(g_textbuf, wptr - g_textbuf, outfile)) {
              goto plink_cnv_ret_WRITE_FAIL;
            }
          }
          if (fclose_null(&outfile)) {
            goto plink_cnv_ret_WRITE_FAIL;
          }
          LOGPRINTFWW("--cnv-test: Permutation test results written to %s .\n", outname);
        }
      }
      if (cnv_calc_type & CNV_TEST_REGION) {
        // --cnv-test-region: per-region test.  Each region's segment list is
        // computed once.
        const uint32_t region_ct = region_list.region_ct;
        uint32_t* region_seg_starts;
        uint32_t* region_write_idxs;
        uint32_t* match_buf;
        if (bigstack_calloc_ui(region_ct + 1, &region_seg_starts) ||
            bigstack_alloc_ui(region_ct + 1, &region_write_idxs) ||
            bigstack_alloc_ui(region_ct + 1, &match_buf)) {
          goto plink_cnv_ret_NOMEM;
        }
        // Pass 1 counts each region's segments; pass 2 fills
        // region_segs[region_seg_starts[r]..region_seg_starts[r + 1]) with the
        // segments' test-sample indices.  Then each region's list is reduced
        // to distinct samples, so that a sample with several segments
        // intersecting a region is counted once.  (PLINK 1.07 counted
        // segments, which mixes segment counts with sample totals.)
        uint32_t* region_segs = nullptr;
        for (uint32_t pass_idx = 0; pass_idx < 2; pass_idx++) {
          if (pass_idx) {
            uint32_t cur_start = 0;
            for (uint32_t region_idx = 0; region_idx < region_ct; region_idx++) {
              const uint32_t cur_ct = region_seg_starts[region_idx + 1];
              region_seg_starts[region_idx] = cur_start;
              region_write_idxs[region_idx] = cur_start;
              cur_start += cur_ct;
            }
            region_seg_starts[region_ct] = cur_start;
            if (bigstack_alloc_ui(cur_start + 1, &region_segs)) {
              goto plink_cnv_ret_NOMEM;
            }
          }
          uint32_t test_seg_idx = 0;
          for (uintptr_t seg_idx = 0; seg_idx < seg_ct; seg_idx++) {
            const Cnv_seg* cur_seg = &(segs[seg_idx]);
            if (uidx_to_test_idx[cur_seg->sample_uidx] == 0xffffffffU) {
              continue;
            }
            const uint32_t match_ct = cnv_region_matches(&region_list, cur_seg->chrom_idx, cur_seg->bp1, cur_seg->bp2, overlap_type, overlap_val, 0, match_buf);
            for (uii = 0; uii < match_ct; uii++) {
              const uint32_t region_idx = match_buf[uii];
              if (!pass_idx) {
                region_seg_starts[region_idx + 1] += 1;
              } else {
                region_segs[region_write_idxs[region_idx]++] = seg_test_idxs[test_seg_idx];
              }
            }
            ++test_seg_idx;
          }
        }
        {
          uint32_t write_pos = 0;
          for (uint32_t region_idx = 0; region_idx < region_ct; region_idx++) {
            const uint32_t read_start = region_seg_starts[region_idx];
            const uint32_t read_end = region_seg_starts[region_idx + 1];
            region_seg_starts[region_idx] = write_pos;
            if (read_end - read_start > 1) {
              qsort(&(region_segs[read_start]), read_end - read_start, sizeof(int32_t), uintcmp);
            }
            for (uint32_t pos = read_start; pos < read_end; pos++) {
              const uint32_t cur_test_idx = region_segs[pos];
              if ((pos == read_start) || (cur_test_idx != region_segs[pos - 1])) {
                region_segs[write_pos++] = cur_test_idx;
              }
            }
          }
          region_seg_starts[region_ct] = write_pos;
        }
        uint32_t* region_aff_cts;
        uint32_t* region_unaff_cts;
        double* orig_stats;
        double* perm_stats;
        if (bigstack_alloc_ui(region_ct, &region_aff_cts) ||
            bigstack_alloc_ui(region_ct, &region_unaff_cts) ||
            bigstack_alloc_d(region_ct, &orig_stats) ||
            bigstack_alloc_d(region_ct, &perm_stats)) {
          goto plink_cnv_ret_NOMEM;
        }
        for (uint32_t region_idx = 0; region_idx < region_ct; region_idx++) {
          uint32_t aff_ct = 0;
          for (uint32_t pos = region_seg_starts[region_idx]; pos < region_seg_starts[region_idx + 1]; pos++) {
            aff_ct += orig_is_case[region_segs[pos]];
          }
          region_aff_cts[region_idx] = aff_ct;
          region_unaff_cts[region_idx] = region_seg_starts[region_idx + 1] - region_seg_starts[region_idx] - aff_ct;
          orig_stats[region_idx] = cnv_cc_chisq((double)aff_ct, (double)region_unaff_cts[region_idx], tot_aff, tot_unaff, cc_is_1sided);
        }
        uint32_t max_region_name_slen = 6;
        for (uint32_t region_idx = 0; region_idx < region_ct; region_idx++) {
          const uint32_t slen = strlen(region_list.regions[region_idx].name);
          if (slen > max_region_name_slen) {
            max_region_name_slen = slen;
          }
        }
        if (max_region_name_slen < 16) {
          max_region_name_slen = 16;
        }
        memcpy(outname_end, ".cnv.regional.summary", 22);
        if (fopen_checked(outname, "w", &outfile)) {
          goto plink_cnv_ret_OPEN_FAIL;
        }
        char* wptr = strcpya(g_textbuf, " CHR ");
        wptr = fw_strcpyn(max_region_name_slen, 6, "REGION", wptr);
        wptr = strcpya(wptr, "          BP1          BP2      AFF    UNAFF\n");
        if (fwrite_checked(g_textbuf, wptr - g_textbuf, outfile)) {
          goto plink_cnv_ret_WRITE_FAIL;
        }
        for (uint32_t region_idx = 0; region_idx < region_ct; region_idx++) {
          const Cnv_region* cur_region = &(region_list.regions[region_idx]);
          wptr = width_force(4, g_textbuf, chrom_name_write(chrom_info_ptr, cur_region->chrom_idx, g_textbuf));
          *wptr++ = ' ';
          wptr = fw_strcpy(max_region_name_slen, cur_region->name, wptr);
          wptr = memseta(wptr, 32, 3);
          wptr = uint32toa_w10x(cur_region->start, ' ', wptr);
          wptr = memseta(wptr, 32, 2);
          wptr = uint32toa_w10x(cur_region->end, ' ', wptr);
          wptr = uint32toa_w8x(region_aff_cts[region_idx], ' ', wptr);
          wptr = uint32toa_w8x(region_unaff_cts[region_idx], '\n', wptr);
          if (fwrite_checked(g_textbuf, wptr - g_textbuf, outfile)) {
            goto plink_cnv_ret_WRITE_FAIL;
          }
        }
        if (fclose_null(&outfile)) {
          goto plink_cnv_ret_WRITE_FAIL;
        }
        LOGPRINTFWW("--cnv-test-region: Regional summary written to %s .\n", outname);
        if (test_region_mperms) {
          uint32_t* perm_2success_cts;
          double* max_stats;
          if (bigstack_calloc_ui(region_ct, &perm_2success_cts) ||
              bigstack_alloc_d(test_region_mperms, &max_stats)) {
            goto plink_cnv_ret_NOMEM;
          }
          memcpy(perm_is_case, orig_is_case, test_ct);
          uint32_t next_display = 1;
          for (uint32_t perm_idx = 0; perm_idx < test_region_mperms; perm_idx++) {
            cnv_shuffle_cc(perm_cluster_ct, perm_cluster_starts, perm_cluster_members, perm_is_case);
            for (uint32_t region_idx = 0; region_idx < region_ct; region_idx++) {
              uint32_t aff_ct = 0;
              const uint32_t region_seg_ct = region_seg_starts[region_idx + 1] - region_seg_starts[region_idx];
              for (uint32_t pos = region_seg_starts[region_idx]; pos < region_seg_starts[region_idx + 1]; pos++) {
                aff_ct += perm_is_case[region_segs[pos]];
              }
              perm_stats[region_idx] = cnv_cc_chisq((double)aff_ct, (double)(region_seg_ct - aff_ct), tot_aff, tot_unaff, cc_is_1sided);
            }
            max_stats[perm_idx] = cnv_perm_update(region_ct, orig_stats, perm_stats, perm_2success_cts);
            cnv_perm_progress(perm_idx + 1, test_region_mperms, &next_display);
          }
          cnv_perm_finish("--cnv-test-region", test_region_mperms);
#ifdef __cplusplus
          std::sort(max_stats, &(max_stats[test_region_mperms]));
#else
          qsort(max_stats, test_region_mperms, sizeof(double), double_cmp);
#endif
          memcpy(outname_end, ".cnv.regional.summary.mperm", 28);
          if (fopen_checked(outname, "w", &outfile)) {
            goto plink_cnv_ret_OPEN_FAIL;
          }
          wptr = strcpya(g_textbuf, " CHR ");
          wptr = fw_strcpyn(max_region_name_slen, 6, "REGION", wptr);
          wptr = strcpya(wptr, "         EMP1         EMP2\n");
          if (fwrite_checked(g_textbuf, wptr - g_textbuf, outfile)) {
            goto plink_cnv_ret_WRITE_FAIL;
          }
          for (uint32_t region_idx = 0; region_idx < region_ct; region_idx++) {
            const Cnv_region* cur_region = &(region_list.regions[region_idx]);
            wptr = width_force(4, g_textbuf, chrom_name_write(chrom_info_ptr, cur_region->chrom_idx, g_textbuf));
            *wptr++ = ' ';
            wptr = fw_strcpy(max_region_name_slen, cur_region->name, wptr);
            *wptr++ = ' ';
            wptr = cnv_emp1_write(perm_2success_cts[region_idx], test_region_mperms, wptr);
            *wptr++ = ' ';
            wptr = cnv_emp2_write(max_stats, test_region_mperms, orig_stats[region_idx], wptr);
            *wptr++ = '\n';
            if (fwrite_checked(g_textbuf, wptr - g_textbuf, outfile)) {
              goto plink_cnv_ret_WRITE_FAIL;
            }
          }
          if (fclose_null(&outfile)) {
            goto plink_cnv_ret_WRITE_FAIL;
          }
          LOGPRINTFWW("--cnv-test-region: Permutation test results written to %s .\n", outname);
        }
      }
    }
  }
  while (0) {
  plink_cnv_ret_NOMEM:
    retval = RET_NOMEM;
    break;
  plink_cnv_ret_OPEN_FAIL:
    retval = RET_OPEN_FAIL;
    break;
  plink_cnv_ret_WRITE_FAIL:
    retval = RET_WRITE_FAIL;
    break;
  plink_cnv_ret_INVALID_FORMAT:
    retval = RET_INVALID_FORMAT;
    break;
  plink_cnv_ret_INVALID_CMDLINE:
    retval = RET_INVALID_CMDLINE;
    break;
  plink_cnv_ret_ALL_SAMPLES_EXCLUDED:
    retval = RET_ALL_SAMPLES_EXCLUDED;
    break;
  plink_cnv_ret_ALL_MARKERS_EXCLUDED:
    retval = RET_ALL_MARKERS_EXCLUDED;
    break;
  plink_cnv_ret_DEGENERATE_DATA:
    retval = RET_DEGENERATE_DATA;
    break;
  }
 plink_cnv_ret_1:
  fclose_cond(cnvfile);
  fclose_cond(mapfile);
  fclose_cond(phenofile);
  fclose_cond(outfile);
  bigstack_double_reset(bigstack_mark, bigstack_end_mark);
  return retval;
}

int32_t plink_gvar(char* outname, char* outname_end, char* gvarname, char* mapname, char* famname) {
  logerrprint("Error: Common CNP analysis not yet supported.\n");
  return RET_CALC_NOT_YET_SUPPORTED;
}

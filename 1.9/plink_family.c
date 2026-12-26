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

#include "plink_family.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "SFMT.h"
#include "plink_assoc.h"
#include "plink_cluster.h"
#include "plink_common.h"
#include "plink_perm.h"
#include "plink_stats.h"

void family_init(Family_info* fam_ip) {
  fam_ip->mendel_max_trio_error = 1.0;
  fam_ip->mendel_max_var_error = 1.0;
  fam_ip->mendel_exclude_one_ratio = 0.0;
  fam_ip->mendel_modifier = 0;
  fam_ip->tdt_modifier = 0;
  fam_ip->tdt_mperm_val = 0;
  fam_ip->dfam_modifier = 0;
  fam_ip->dfam_mperm_val = 0;
  fam_ip->qfam_modifier = 0;
  fam_ip->qfam_mperm_val = 0;
  fam_ip->tucc_bed = 0;
}

// bottom 2 bits of index = child genotype
// middle 2 bits of index = paternal genotype
// top 2 bits of index = maternal genotype

// bits 0-7 = child increment (always 1)
// bits 8-15 = father increment
// bits 16-23 = mother increment
// bits 24-31 = female error code
const uint32_t mendel_error_table[] =
{0, 0, 0x1010101, 0x8000001,
 0, 0, 0, 0x7010001,
 0, 0, 0, 0x7010001,
 0x3000101, 0, 0, 0x7010001,
 0, 0, 0, 0x6000101,
 0, 0, 0, 0,
 0, 0, 0, 0,
 0x3000101, 0, 0, 0,
 0, 0, 0, 0x6000101,
 0, 0, 0, 0,
 0, 0, 0, 0,
 0x3000101, 0, 0, 0,
 0x4010001, 0, 0, 0x6000101,
 0x4010001, 0, 0, 0,
 0x4010001, 0, 0, 0,
 0x5000001, 0, 0x2010101, 0};

// bottom 2 bits of index = child genotype
// next 2 bits of index = maternal genotype
const uint32_t mendel_error_table_male_x[] =
{0, 0, 0, 0x9010001,
 0, 0, 0, 0,
 0, 0, 0, 0,
 0xa010001, 0, 0, 0};

int32_t get_trios_and_families(uintptr_t unfiltered_sample_ct, uintptr_t* sample_exclude, uintptr_t sample_ct, uintptr_t* founder_info, uintptr_t* sex_nm, uintptr_t* sex_male, char* sample_ids, uintptr_t max_sample_id_len, char* paternal_ids, uintptr_t max_paternal_id_len, char* maternal_ids, uintptr_t max_maternal_id_len, char** fids_ptr, uintptr_t* max_fid_len_ptr, char** iids_ptr, uintptr_t* max_iid_len_ptr, uint64_t** family_list_ptr, uint32_t* family_ct_ptr, uint64_t** trio_list_ptr, uintptr_t* trio_ct_ptr, uint32_t** trio_lookup_ptr, uint32_t include_duos, uint32_t toposort) {
  // This mirrors linkRelateds() in genedrop.cpp, and parseTrios() in trio.cpp,
  // in PLINK 1.07.
  //
  // family_list has paternal indices in low 32 bits, maternal indices in high
  // 32, sorted in child ID order.
  // trio_list has child IDs in low 32 bits, family_list indices in high 32
  // bits, in PLINK 1.07 reporting order.  (Actually, reporting order may
  // change, but this isn't a big deal.)
  // If include_duos is set, missing parental IDs are coded as
  // unfiltered_sample_ct.  include_duos must be 0 or 1.
  // If toposort is set, trio_lookup has child IDs in [4n], paternal IDs in
  // [4n+1], maternal IDs in [4n+2], and reporting sequence index in [4n+3].
  // Otherwise, it's [3n]/[3n+1]/[3n+2].  toposort must be 0 or 1.
  //
  // fids is a list of null-terminated FIDs using trio_list indices, and iids
  // is a list of IIDs using regular unfiltered indices.  If include_duos is
  // set, iids has a trailing entry set to '0'.  (fids_ptr, iids_ptr, and the
  // corresponding lengths can be nullptr.)
  //
  // PLINK 1.07 enforces <= 1 father and <= 1 mother per sample (and ambiguous
  // sex parents are not permitted), but the IDs CAN be reversed in the .fam
  // with no adverse consequences.  For backward compatibility, we replicate
  // this.  (Possible todo: report a warning exactly once when this happens.)
  // It won't be replicated in PLINK 2.0.
  unsigned char* bigstack_mark = g_bigstack_base;
  unsigned char* bigstack_end_mark = g_bigstack_end;
  uint64_t* edge_list = nullptr;
  uint32_t* toposort_queue = nullptr;
  char* fids = nullptr;
  char* iids = nullptr;
  uintptr_t unfiltered_sample_ctl = BITCT_TO_WORDCT(unfiltered_sample_ct);
  uintptr_t unfiltered_sample_ctp1l = 1 + (unfiltered_sample_ct / BITCT);
  uintptr_t sample_uidx = next_unset_unsafe(sample_exclude, 0);
  // does *not* use populate_id_htable
  uintptr_t htable_size = geqprime(2 * unfiltered_sample_ct + 1);
  uintptr_t max_fid_len = 2;
  uintptr_t max_iid_len = 2;
  uint64_t family_code = 0;
  uint32_t family_ct = 0;
  uint32_t edge_ct = 0;
  uint32_t remaining_edge_ct = 0;
  uint32_t tqueue_start = 0;
  uint32_t tqueue_end = 0;
  int32_t retval = 0;
  uintptr_t* founder_info2; // now decoupled from --make-founders
  uint64_t* family_list;
  uint64_t* trio_list_tmp;

  // Initial "hash value" is twice the lower of the two parental uidxs.  We use
  // an open addressing scheme with prime table size >2n and a form of
  // quadratic probing to ensure performance stays reasonable if someone has
  // waaay too many concubines, etc.  Specifically, given an initial hash
  // collision at position 2j, and larger parent ID k (set to n if second
  // parent is actually missing), next probe is (k+j) positions later, 3rd
  // probe after that is 3(k+j) positions after the second, etc. (all numbers
  // modulo table size).
  uint64_t* family_htable;

  uint64_t* trio_write;
  uint64_t* edge_write;
  uint32_t* family_idxs;
  uint32_t* sample_id_map;
  uint32_t* trio_lookup;
  uint32_t* uiptr;
  char* sorted_sample_ids;
  char* idbuf;
  char* idptr;
  char* iidptr;
  char* pidptr1;
  char* pidptr2;
  uint64_t trio_code;
  uint64_t edge_code;
  uint64_t ullii;
  uintptr_t family_idx;
  uintptr_t trio_ct;
  uintptr_t trio_idx;
  uintptr_t fidlen;
  uintptr_t sample_idx;
  uintptr_t slen;
  uintptr_t uidx1;
  uintptr_t uidx2;
  uintptr_t next_probe_incr;
  uintptr_t probe_incr_incr;
  uint32_t first_sex;
  uint32_t uii;
  int32_t sorted_idx;
  if (bigstack_end_alloc_ul(unfiltered_sample_ctp1l, &founder_info2) ||
      bigstack_end_alloc_ull(sample_ct, &trio_list_tmp) ||
      bigstack_end_alloc_c(sample_ct * max_sample_id_len, &sorted_sample_ids) ||
      bigstack_end_alloc_ui(sample_ct, &sample_id_map) ||
      bigstack_end_alloc_c(max_sample_id_len, &idbuf)) {
    goto get_trios_and_families_ret_NOMEM;
  }
  memcpy(founder_info2, founder_info, unfiltered_sample_ctl * sizeof(intptr_t));
  if (unfiltered_sample_ct & (BITCT - 1)) {
    SET_BIT(unfiltered_sample_ct, founder_info2);
  } else {
    founder_info2[unfiltered_sample_ctl] = 1;
  }
  if (sort_item_ids_noalloc(unfiltered_sample_ct, sample_exclude, sample_ct, sample_ids, max_sample_id_len, 0, 0, strcmp_deref, sorted_sample_ids, sample_id_map)) {
    goto get_trios_and_families_ret_1;
  }
  // over-allocate here, we shrink family_list later when we know how many
  // families there are
  if (bigstack_alloc_ull(sample_ct, &family_list) ||
      bigstack_calloc_ull(htable_size, &family_htable) ||
      bigstack_alloc_ui(htable_size, &family_idxs)) {
    goto get_trios_and_families_ret_NOMEM;
  }
  // 1. populate family_list (while using family_htable to track duplicates),
  //    determine max_iid_len, count qualifying trios
  trio_write = trio_list_tmp;
  for (sample_idx = 0; sample_idx < sample_ct; sample_uidx++, sample_idx++) {
    next_unset_ul_unsafe_ck(sample_exclude, &sample_uidx);
    idptr = &(sample_ids[sample_uidx * max_sample_id_len]);
    iidptr = (char*)memchr(idptr, '\t', max_sample_id_len);
    fidlen = (uintptr_t)((++iidptr) - idptr);
    if (fidlen > max_fid_len) {
      max_fid_len = fidlen;
    }
    slen = strlen(iidptr);
    if (slen >= max_iid_len) {
      max_iid_len = slen + 1;
    }
    if (IS_SET(founder_info, sample_uidx)) {
      continue;
    }
    memcpy(idbuf, idptr, fidlen);
    pidptr1 = &(paternal_ids[sample_uidx * max_paternal_id_len]);
    pidptr2 = &(maternal_ids[sample_uidx * max_maternal_id_len]);
    slen = strlen(pidptr1);
    if (fidlen + slen < max_sample_id_len) {
      memcpy(&(idbuf[fidlen]), pidptr1, slen + 1);
      sorted_idx = bsearch_str(idbuf, fidlen + slen, sorted_sample_ids, max_sample_id_len, sample_ct);
    } else {
      sorted_idx = -1;
    }
    first_sex = 0;
    if (sorted_idx == -1) {
      if (!include_duos) {
	SET_BIT(sample_uidx, founder_info2);
	continue;
      }
      uidx1 = unfiltered_sample_ct;
    } else {
      uidx1 = sample_id_map[(uint32_t)sorted_idx];
      if (uidx1 == sample_uidx) {
        idbuf[fidlen - 1] = ' ';
	LOGPREPRINTFWW("Error: '%s' is his/her own parent.\n", idbuf);
	goto get_trios_and_families_ret_INVALID_FORMAT_2;
      } else if (!IS_SET(sex_nm, uidx1)) {
        idbuf[fidlen - 1] = ' ';
	LOGPREPRINTFWW("Error: Parent '%s' has unspecified sex.\n", idbuf);
	goto get_trios_and_families_ret_INVALID_FORMAT_2;
      }
      first_sex = 2 - IS_SET(sex_male, uidx1);
    }
    slen = strlen(pidptr2);
    if (fidlen + slen < max_sample_id_len) {
      memcpy(&(idbuf[fidlen]), pidptr2, slen);
      sorted_idx = bsearch_str(idbuf, fidlen + slen, sorted_sample_ids, max_sample_id_len, sample_ct);
    } else {
      sorted_idx = -1;
    }
    if (sorted_idx == -1) {
      if ((!include_duos) || (uidx1 == unfiltered_sample_ct)) {
	SET_BIT(sample_uidx, founder_info2);
	continue;
      }
      if (first_sex == 1) {
	family_code = (((uint64_t)unfiltered_sample_ct) << 32) | ((uint64_t)uidx1);
      } else {
	family_code = (((uint64_t)uidx1) << 32) | ((uint64_t)unfiltered_sample_ct);
      }
      next_probe_incr = unfiltered_sample_ct + uidx1;
    } else {
      uidx2 = sample_id_map[(uint32_t)sorted_idx];
      if (uidx2 == sample_uidx) {
        idbuf[fidlen - 1] = ' ';
	LOGPREPRINTFWW("Error: '%s' is their own parent.\n", idbuf);
	goto get_trios_and_families_ret_INVALID_FORMAT_2;
      } else if (!IS_SET(sex_nm, uidx2)) {
        idbuf[fidlen - 1] = ' ';
	LOGPREPRINTFWW("Error: Parent '%s' has unspecified sex.\n", idbuf);
	goto get_trios_and_families_ret_INVALID_FORMAT_2;
      }
      uii = IS_SET(sex_male, uidx2);
      if (2 - uii == first_sex) {
	idptr[fidlen - 1] = ' ';
	LOGPREPRINTFWW("Error: '%s' has two %sies.\n", idptr, (first_sex == 1)? "dadd" : "momm");
	goto get_trios_and_families_ret_INVALID_FORMAT_2;
      }
      if (uii) {
        family_code = (((uint64_t)uidx1) << 32) | ((uint64_t)uidx2);
      } else {
        family_code = (((uint64_t)uidx2) << 32) | ((uint64_t)uidx1);
      }
      next_probe_incr = uidx1 + uidx2;
      if (uidx1 > uidx2) {
	uidx1 = uidx2;
      }
    }
    probe_incr_incr = next_probe_incr * 2;
    uidx1 *= 2; // now current probe position
    while (1) {
      ullii = family_htable[uidx1];
      if (!ullii) {
	family_idx = family_ct++;
	family_list[family_idx] = family_code;
        family_htable[uidx1] = family_code;
	family_idxs[uidx1] = family_idx;
	break;
      } else if (ullii == family_code) {
	family_idx = family_idxs[uidx1];
	break;
      }
      uidx1 += next_probe_incr;
      if (uidx1 >= htable_size) {
        uidx1 -= htable_size;
      }
      // quadratic probing implementation that avoids 64-bit modulus operation
      // on 32-bit systems
      next_probe_incr += probe_incr_incr;
      if (next_probe_incr >= htable_size) {
	next_probe_incr -= htable_size;
      }
    }
    *trio_write++ = (((uint64_t)family_idx) << 32) | ((uint64_t)sample_uidx);
  }
  trio_ct = (uintptr_t)(trio_write - trio_list_tmp);
  bigstack_reset(bigstack_mark);
  bigstack_alloc(family_ct * sizeof(int64_t)); // family_list
  bigstack_end_reset(trio_list_tmp);
  if (bigstack_alloc_ull(trio_ct, &trio_write)) {
    goto get_trios_and_families_ret_NOMEM;
  }
  memcpy(trio_write, trio_list_tmp, trio_ct * sizeof(int64_t));
#ifdef __cplusplus
  std::sort((int64_t*)trio_write, (int64_t*)(&(trio_write[trio_ct])));
#else
  qsort(trio_write, trio_ct, sizeof(int64_t), llcmp);
#endif
  bigstack_end_reset(founder_info2);
  if (bigstack_alloc_ui(trio_ct * (3 + toposort), &trio_lookup)) {
    goto get_trios_and_families_ret_NOMEM;
  }
  if (fids_ptr) {
    if (bigstack_alloc_c(trio_ct * max_fid_len, &fids) ||
	bigstack_alloc_c((unfiltered_sample_ct + include_duos) * max_iid_len, &iids)) {
      goto get_trios_and_families_ret_NOMEM;
    }
  }
  if (toposort) {
    if (bigstack_alloc_ull(trio_ct * 2, &edge_list)) {
      goto get_trios_and_families_ret_NOMEM;
    }
    // Edge list excludes founder parents; edge codes have parental uidx in
    // high 32 bits, trio idx in low 32.
    edge_write = edge_list;
    for (trio_idx = 0; trio_idx < trio_ct; trio_idx++) {
      family_code = family_list[(uintptr_t)(trio_write[trio_idx] >> 32)];
      if (!is_set(founder_info2, family_code >> 32)) {
	*edge_write++ = (family_code & 0xffffffff00000000LLU) | ((uint64_t)trio_idx);
      }
      if (!is_set(founder_info2, (uint32_t)family_code)) {
        *edge_write++ = ((family_code & 0xffffffffLLU) << 32) | ((uint64_t)trio_idx);
      }
    }
    edge_ct = (uintptr_t)(edge_write - edge_list);
    if (edge_ct) {
#ifdef __cplusplus
      std::sort((int64_t*)edge_list, (int64_t*)(&(edge_list[edge_ct])));
#else
      qsort(edge_list, edge_ct, sizeof(int64_t), llcmp);
#endif
    }
    bigstack_shrink_top(edge_list, edge_ct * sizeof(int64_t));
    if (bigstack_alloc_ui(trio_ct, &toposort_queue)) {
      goto get_trios_and_families_ret_NOMEM;
    }
    remaining_edge_ct = edge_ct;
  }
  *family_list_ptr = family_list;
  *family_ct_ptr = family_ct;
  *trio_list_ptr = trio_write;
  *trio_ct_ptr = trio_ct;
  *trio_lookup_ptr = trio_lookup;
  if (max_fid_len_ptr) {
    *max_fid_len_ptr = max_fid_len;
  }
  if (fids_ptr) {
    *fids_ptr = fids;
    *iids_ptr = iids;
    *max_iid_len_ptr = max_iid_len;
    sample_uidx = next_unset_unsafe(sample_exclude, 0);
    for (sample_idx = 0; sample_idx < sample_ct; sample_uidx++, sample_idx++) {
      next_unset_ul_unsafe_ck(sample_exclude, &sample_uidx);
      idptr = &(sample_ids[sample_uidx * max_sample_id_len]);
      iidptr = (char*)memchr(idptr, '\t', max_fid_len);
      strcpy(&(iids[sample_uidx * max_iid_len]), &(iidptr[1]));
    }
    if (include_duos) {
      memcpy(&(iids[unfiltered_sample_ct * max_iid_len]), "0", 2);
    }
  }
  uiptr = trio_lookup;
  for (trio_idx = 0; trio_idx < trio_ct; trio_idx++) {
    trio_code = trio_write[trio_idx];
    sample_uidx = (uint32_t)trio_code;
    if (fids_ptr) {
      idptr = &(sample_ids[sample_uidx * max_sample_id_len]);
      iidptr = (char*)memchr(idptr, '\t', max_fid_len);
      fidlen = (uintptr_t)(iidptr - idptr);
      memcpyx(&(fids[trio_idx * max_fid_len]), idptr, fidlen, '\0');
    }
    family_code = family_list[(uintptr_t)(trio_code >> 32)];
    if (!toposort) {
      *uiptr++ = sample_uidx;
      *uiptr++ = (uint32_t)family_code;
      *uiptr++ = (uint32_t)(family_code >> 32);
    } else if (is_set(founder_info2, family_code >> 32) && is_set(founder_info2, (uint32_t)family_code)) {
      // Just populate the "no incoming edges" queue here.
      toposort_queue[tqueue_end++] = trio_idx;
    }
  }
  if (toposort) {
    // Kahn A. B. (1962) Topological sorting of large networks.
    // Communications of the ACM, 5.
    // This is a breadth-first implementation.
    while (tqueue_start < tqueue_end) {
      trio_idx = toposort_queue[tqueue_start++];
      trio_code = trio_write[trio_idx];
      sample_uidx = (uint32_t)trio_code;
      family_code = family_list[(uintptr_t)(trio_code >> 32)];
      *uiptr++ = sample_uidx;
      *uiptr++ = (uint32_t)family_code;
      *uiptr++ = (uint32_t)(family_code >> 32);
      *uiptr++ = trio_idx;
      if (remaining_edge_ct) {
        SET_BIT(sample_uidx, founder_info2);
        ullii = ((uint64_t)sample_uidx) << 32;
        uii = uint64arr_greater_than(edge_list, edge_ct, ullii);
        ullii |= 0xffffffffLLU;
        while (uii < edge_ct) {
          edge_code = edge_list[uii];
          if (edge_code > ullii) {
	    break;
	  }
	  remaining_edge_ct--;
	  // look up child, see if other parent is now a founder
	  trio_code = trio_write[(uint32_t)edge_code];
	  family_code = family_list[(uintptr_t)(trio_code >> 32)];
	  if (is_set(founder_info2, family_code >> 32) && is_set(founder_info2, (uint32_t)family_code)) {
	    toposort_queue[tqueue_end++] = (uint32_t)edge_code;
	  }
	  uii++;
	}
      }
    }
    if (remaining_edge_ct) {
      logerrprint("Error: Pedigree graph is cyclic.  Check for evidence of time travel abuse in\nyour cohort.\n");
      goto get_trios_and_families_ret_INVALID_FORMAT;
    }
    bigstack_reset(edge_list);
  }
  while (0) {
  get_trios_and_families_ret_NOMEM:
    retval = RET_NOMEM;
    break;
  get_trios_and_families_ret_INVALID_FORMAT_2:
    logerrprintb();
  get_trios_and_families_ret_INVALID_FORMAT:
    retval = RET_INVALID_FORMAT;
    break;
  }
 get_trios_and_families_ret_1:
  if (retval) {
    bigstack_reset(bigstack_mark);
  }
  bigstack_end_reset(bigstack_end_mark);
  return retval;
}

uint32_t erase_mendel_errors(uintptr_t unfiltered_sample_ct, uintptr_t* loadbuf, uintptr_t* workbuf, uintptr_t* sex_male, uint32_t* trio_lookup, uint32_t trio_ct, uint32_t is_x, uint32_t multigen) {
  uint32_t* uiptr = trio_lookup;
  uint32_t cur_errors = 0;
  uint32_t trio_idx;
  uint32_t lookup_idx;
  uintptr_t ulii;
  uintptr_t uljj;
  uint32_t uii;
  uint32_t ujj;
  uint32_t ukk;
  uint32_t umm;
  uint32_t unn;
  uint32_t uoo;
  uint32_t upp;
  memcpy(workbuf, loadbuf, (unfiltered_sample_ct + 3) / 4);
  SET_BIT_DBL(unfiltered_sample_ct, workbuf);
  if (!multigen) {
    for (trio_idx = 0; trio_idx < trio_ct; trio_idx++) {
      uii = *uiptr++;
      ujj = *uiptr++;
      ukk = *uiptr++;
      umm = EXTRACT_2BIT_GENO(workbuf, uii);
      unn = EXTRACT_2BIT_GENO(workbuf, ukk);
      if ((!is_x) || (!is_set(sex_male, uii))) {
        umm = mendel_error_table[umm | (EXTRACT_2BIT_GENO(workbuf, ujj) << 2) | (unn << 4)];
      } else {
	umm = mendel_error_table_male_x[umm | (unn << 2)];
      }
      if (umm) {
	ulii = loadbuf[uii / BITCT2];
	uljj = ONELU << (2 * (uii % BITCT2));
	loadbuf[uii / BITCT2] = (ulii & (~(3 * uljj))) | uljj;
	if (umm & 0x100) {
	  ulii = loadbuf[ujj / BITCT2];
	  uljj = ONELU << (2 * (ujj % BITCT2));
	  loadbuf[ujj / BITCT2] = (ulii & (~(3 * uljj))) | uljj;
	}
	if (umm & 0x10000) {
	  ulii = loadbuf[ukk / BITCT2];
	  uljj = ONELU << (2 * (ukk % BITCT2));
	  loadbuf[ukk / BITCT2] = (ulii & (~(3 * uljj))) | uljj;
	}
	cur_errors++;
      }
    }
  } else {
    for (lookup_idx = 0; lookup_idx < trio_ct; lookup_idx++) {
      uii = *uiptr++;
      ujj = *uiptr++;
      ukk = *uiptr++;
      trio_idx = *uiptr++;
      unn = uii / BITCT2;
      uoo = ujj / BITCT2;
      upp = ukk / BITCT2;
      const uint32_t uqq = 2 * (uii % BITCT2);
      ujj = 2 * (ujj % BITCT2);
      ukk = 2 * (ukk % BITCT2);
      ulii = (workbuf[unn] >> uqq) & 3;
      uljj = ((workbuf[uoo] >> ujj) & 3) | (((workbuf[upp] >> ukk) & 3) << 2);
      if (is_x && is_set(sex_male, uii)) {
	// son's X comes from his mother, so ignore the father
	uljj = (uljj >> 2) * 5;
      }
      if (ulii != 1) {
        // bugfix (10 Apr 2018): is_set(sex_male, uii) didn't work since we had
        // replaced the value with twice the low-order bits
	if ((!is_x) || (!is_set(sex_male, uii))) {
          umm = mendel_error_table[ulii | (uljj << 2)];
	} else {
	  umm = mendel_error_table_male_x[ulii | (uljj & 12)];
	}
        if (umm) {
	  ulii = loadbuf[unn];
	  uljj = ONELU << uqq;
	  loadbuf[unn] = (ulii & (~(3 * uljj))) | uljj;
	  if (umm & 0x100) {
	    ulii = loadbuf[uoo];
	    uljj = ONELU << ujj;
	    loadbuf[uoo] = (ulii & (~(3 * uljj))) | uljj;
	  }
	  if (umm & 0x10000) {
	    ulii = loadbuf[upp];
	    uljj = ONELU << ukk;
	    loadbuf[upp] = (ulii & (~(3 * uljj))) | uljj;
	  }
	  cur_errors++;
	}
      } else if (!uljj) {
	// both parents are homozygous for the same allele, so child genotype
	// is "known" for the purpose of checking grandchild genotypes
	workbuf[unn] &= ~(ONELU << uqq);
      } else if (uljj == 15) {
	workbuf[unn] |= (2 * ONELU) << uqq;
      }
      // no need to fill "known" heterozygous genotype, since that's treated
      // the same way as a missing genotype
    }
  }
  return cur_errors;
}

void fill_mendel_errstr(uint32_t error_code, char** allele_ptrs, uint32_t* alens, char* wbuf, uint32_t* len_ptr) {
  char* wptr;
  uint32_t len;
  if (error_code < 10) {
    wbuf[0] = ' ';
    wbuf[1] = error_code + '0';
  } else {
    memcpy(wbuf, "10", 2);
  }
  if (!alens[0]) {
    // lazy fill
    alens[0] = strlen(allele_ptrs[0]);
    alens[1] = strlen(allele_ptrs[1]);
  }
  // PLINK 1.07 may fail to put space here when there are long allele codes; we
  // don't replicate that.  (We actually force two spaces here since the error
  // column itself contains spaces.)
  wptr = memseta(&(wbuf[2]), 32, 2);
  switch (error_code) {
  case 1:
    len = 5 * alens[0] + alens[1] + 10;
    if (len < 20) {
      wptr = memseta(wptr, 32, 20 - len);
    }
    wptr = memcpyax(wptr, allele_ptrs[0], alens[0], '/');
    wptr = memcpya(wptr, allele_ptrs[0], alens[0]);
    wptr = memcpyl3a(wptr, " x ");
    wptr = memcpyax(wptr, allele_ptrs[0], alens[0], '/');
    wptr = memcpya(wptr, allele_ptrs[0], alens[0]);
    wptr = memcpya(wptr, " -> ", 4);
    wptr = memcpyax(wptr, allele_ptrs[0], alens[0], '/');
    wptr = memcpya(wptr, allele_ptrs[1], alens[1]);
    break;
  case 2:
    len = alens[0] + 5 * alens[1] + 10;
    if (len < 20) {
      wptr = memseta(wptr, 32, 20 - len);
    }
    wptr = memcpyax(wptr, allele_ptrs[1], alens[1], '/');
    wptr = memcpya(wptr, allele_ptrs[1], alens[1]);
    wptr = memcpyl3a(wptr, " x ");
    wptr = memcpyax(wptr, allele_ptrs[1], alens[1], '/');
    wptr = memcpya(wptr, allele_ptrs[1], alens[1]);
    wptr = memcpya(wptr, " -> ", 4);
    wptr = memcpyax(wptr, allele_ptrs[0], alens[0], '/');
    wptr = memcpya(wptr, allele_ptrs[1], alens[1]);
    break;
  case 3:
    len = 2 * alens[0] + 2 * alens[1] + 12;
    if (len < 20) {
      wptr = memseta(wptr, 32, 20 - len);
    }
    wptr = memcpyax(wptr, allele_ptrs[1], alens[1], '/');
    wptr = memcpya(wptr, allele_ptrs[1], alens[1]);
    wptr = memcpya(wptr, " x */* -> ", 10);
    wptr = memcpyax(wptr, allele_ptrs[0], alens[0], '/');
    wptr = memcpya(wptr, allele_ptrs[0], alens[0]);
    break;
  case 4:
  case 10:
    len = 2 * alens[0] + 2 * alens[1] + 12;
    if (len < 20) {
      wptr = memseta(wptr, 32, 20 - len);
    }
    wptr = memcpya(wptr, "*/* x ", 6);
    wptr = memcpyax(wptr, allele_ptrs[1], alens[1], '/');
    wptr = memcpya(wptr, allele_ptrs[1], alens[1]);
    wptr = memcpya(wptr, " -> ", 4);
    wptr = memcpyax(wptr, allele_ptrs[0], alens[0], '/');
    wptr = memcpya(wptr, allele_ptrs[0], alens[0]);
    break;
  case 5:
    len = 2 * alens[0] + 4 * alens[1] + 10;
    if (len < 20) {
      wptr = memseta(wptr, 32, 20 - len);
    }
    wptr = memcpyax(wptr, allele_ptrs[1], alens[1], '/');
    wptr = memcpya(wptr, allele_ptrs[1], alens[1]);
    wptr = memcpyl3a(wptr, " x ");
    wptr = memcpyax(wptr, allele_ptrs[1], alens[1], '/');
    wptr = memcpya(wptr, allele_ptrs[1], alens[1]);
    wptr = memcpya(wptr, " -> ", 4);
    wptr = memcpyax(wptr, allele_ptrs[0], alens[0], '/');
    wptr = memcpya(wptr, allele_ptrs[0], alens[0]);
    break;
  case 6:
    len = 2 * alens[0] + 2 * alens[1] + 12;
    if (len < 20) {
      wptr = memseta(wptr, 32, 20 - len);
    }
    wptr = memcpyax(wptr, allele_ptrs[0], alens[0], '/');
    wptr = memcpya(wptr, allele_ptrs[0], alens[0]);
    wptr = memcpya(wptr, " x */* -> ", 10);
    wptr = memcpyax(wptr, allele_ptrs[1], alens[1], '/');
    wptr = memcpya(wptr, allele_ptrs[1], alens[1]);
    break;
  case 7:
  case 9:
    len = 2 * alens[0] + 2 * alens[1] + 12;
    if (len < 20) {
      wptr = memseta(wptr, 32, 20 - len);
    }
    wptr = memcpya(wptr, "*/* x ", 6);
    wptr = memcpyax(wptr, allele_ptrs[0], alens[0], '/');
    wptr = memcpya(wptr, allele_ptrs[0], alens[0]);
    wptr = memcpya(wptr, " -> ", 4);
    wptr = memcpyax(wptr, allele_ptrs[1], alens[1], '/');
    wptr = memcpya(wptr, allele_ptrs[1], alens[1]);
    break;
  case 8:
    len = 4 * alens[0] + 2 * alens[1] + 10;
    if (len < 20) {
      wptr = memseta(wptr, 32, 20 - len);
    }
    wptr = memcpyax(wptr, allele_ptrs[0], alens[0], '/');
    wptr = memcpya(wptr, allele_ptrs[0], alens[0]);
    wptr = memcpyl3a(wptr, " x ");
    wptr = memcpyax(wptr, allele_ptrs[0], alens[0], '/');
    wptr = memcpya(wptr, allele_ptrs[0], alens[0]);
    wptr = memcpya(wptr, " -> ", 4);
    wptr = memcpyax(wptr, allele_ptrs[1], alens[1], '/');
    wptr = memcpya(wptr, allele_ptrs[1], alens[1]);
    break;
  }
  *wptr++ = '\n';
  *len_ptr = (uintptr_t)(wptr - wbuf);
}

int32_t mendel_error_scan(Family_info* fam_ip, FILE* bedfile, uintptr_t bed_offset, char* outname, char* outname_end, uint32_t plink_maxfid, uint32_t plink_maxiid, uint32_t plink_maxsnp, uint32_t allow_no_variants, uintptr_t unfiltered_marker_ct, uintptr_t* marker_exclude, uintptr_t* marker_exclude_ct_ptr, uintptr_t* marker_reverse, char* marker_ids, uintptr_t max_marker_id_len, char** marker_allele_ptrs, uintptr_t max_marker_allele_len, uintptr_t unfiltered_sample_ct, uintptr_t* sample_exclude, uintptr_t* sample_exclude_ct_ptr, uintptr_t* founder_info, uintptr_t* sex_nm, uintptr_t* sex_male, char* sample_ids, uintptr_t max_sample_id_len, char* paternal_ids, uintptr_t max_paternal_id_len, char* maternal_ids, uintptr_t max_maternal_id_len, uint32_t hh_exists, Chrom_info* chrom_info_ptr, uint32_t calc_mendel) {
  unsigned char* bigstack_mark = g_bigstack_base;
  FILE* outfile = nullptr;
  FILE* outfile_l = nullptr;
  uintptr_t* sample_male_include2 = nullptr;
  uintptr_t* error_locs = nullptr;
  char* varptr = nullptr;
  char* chrom_name_ptr = nullptr;
  unsigned char* cur_errors = nullptr;
  uint64_t* family_error_cts = nullptr;
  uint32_t* child_cts = nullptr;
  uintptr_t marker_ct = unfiltered_marker_ct - *marker_exclude_ct_ptr;
  uintptr_t unfiltered_sample_ct4 = (unfiltered_sample_ct + 3) / 4;
  uintptr_t unfiltered_sample_ctp1l2 = 1 + (unfiltered_sample_ct / BITCT2);
  uintptr_t final_mask = get_final_mask(unfiltered_sample_ct);
  uintptr_t sample_ct = unfiltered_sample_ct - *sample_exclude_ct_ptr;
  uintptr_t marker_uidx = ~ZEROLU;
  uint64_t tot_error_ct = 0;
  uint32_t unfiltered_sample_ctl2m1 = (unfiltered_sample_ct - 1) / BITCT2;
  uint32_t include_duos = (fam_ip->mendel_modifier / MENDEL_DUOS) & 1;
  uint32_t multigen = (fam_ip->mendel_modifier / MENDEL_MULTIGEN) & 1;
  uint32_t var_first = fam_ip->mendel_modifier & MENDEL_FILTER_VAR_FIRST;
  uint32_t full_error_list = calc_mendel && (!(fam_ip->mendel_modifier & MENDEL_SUMMARIES_ONLY));
  uint32_t varlen = 0;
  uint32_t chrom_name_len = 0;
  uint32_t new_marker_exclude_ct = 0;
  uint32_t error_ct_fill = 0;
  int32_t retval = 0;
  char chrom_name_buf[5];
  char* errstrs[10];
  uint32_t errstr_lens[11];
  uint32_t alens[2];
  char* fids;
  char* iids;
  char* wptr;
  char* cptr;
  uint64_t* family_list;
  uint64_t* trio_list;
  uintptr_t* loadbuf;
  uint32_t* trio_lookup;
  uint32_t* error_cts;
  uint32_t* error_cts_tmp;
  uint32_t* error_cts_tmp2;
  uint32_t* uiptr;
#ifdef __LP64__
  __m128i* vptr;
  __m128i* vptr2;
#endif
  uintptr_t trio_ct4;
  uintptr_t max_fid_len;
  uintptr_t max_iid_len;
  uintptr_t trio_ct;
  uintptr_t trio_ctl;
  uintptr_t trio_idx;
  uintptr_t lookup_idx;
  uintptr_t ulii;
  uintptr_t uljj;
  double exclude_one_ratio;
  double dxx;
  double dyy;
  uint64_t trio_code;
  uint64_t family_code;
  uint32_t family_ct;
  uint32_t var_error_max;
  uint32_t cur_error_ct;
  uint32_t chrom_fo_idx;
  uint32_t chrom_idx;
  uint32_t chrom_end;
  uint32_t is_x;
  uint32_t uii;
  uint32_t ujj;
  uint32_t ukk;
  uint32_t umm;
  uint32_t unn;
  marker_ct -= count_non_autosomal_markers(chrom_info_ptr, marker_exclude, 0, 1);
  if ((!marker_ct) || is_set(chrom_info_ptr->haploid_mask, 0)) {
    logerrprint("Warning: Skipping --me/--mendel since there is no autosomal or Xchr data.\n");
    goto mendel_error_scan_ret_1;
  }
  retval = get_trios_and_families(unfiltered_sample_ct, sample_exclude, sample_ct, founder_info, sex_nm, sex_male, sample_ids, max_sample_id_len, paternal_ids, max_paternal_id_len, maternal_ids, max_maternal_id_len, &fids, &max_fid_len, &iids, &max_iid_len, &family_list, &family_ct, &trio_list, &trio_ct, &trio_lookup, include_duos, multigen);
  if (retval) {
    goto mendel_error_scan_ret_1;
  }
  if (!trio_ct) {
    LOGERRPRINTF("Warning: Skipping --me/--mendel since there are no %strios.\n", include_duos? "duos or " : "");
    goto mendel_error_scan_ret_1;
  }
  if (family_ct > 0x55555555U) {
    // may as well document this limit
    logerrprint("Error: Too many families for --me/--mendel.\n");
    goto mendel_error_scan_ret_INVALID_CMDLINE;
  }

  trio_ct4 = (trio_ct + 3) / 4;
  trio_ctl = BITCT_TO_WORDCT(trio_ct);
  var_error_max = (int32_t)(fam_ip->mendel_max_var_error * (1 + SMALL_EPSILON) * ((intptr_t)trio_ct));
  if (bigstack_alloc_ul(unfiltered_sample_ctp1l2, &loadbuf) ||
      bigstack_calloc_ui(trio_ct * 3, &error_cts) ||
      bigstack_calloc_ui(trio_ct4 * 4, &error_cts_tmp)) {
    goto mendel_error_scan_ret_NOMEM;
  }
  if (!var_first) {
    error_cts_tmp2 = error_cts_tmp;
  } else {
    if (bigstack_calloc_ui(trio_ct4 * 4, &error_cts_tmp2)) {
      goto mendel_error_scan_ret_NOMEM;
    }
  }
  loadbuf[unfiltered_sample_ctp1l2 - 1] = 0;
  hh_exists &= XMHH_EXISTS;
  if (alloc_raw_haploid_filters(unfiltered_sample_ct, hh_exists, 0, sample_exclude, sex_male, nullptr, &sample_male_include2)) {
    goto mendel_error_scan_ret_NOMEM;
  }
  alens[0] = 0;
  alens[1] = 0;
  if (calc_mendel) {
    // ugh, this calculation was totally off before.
    // * max_marker_allele_len includes trailing null (though forgetting this
    //   was harmless)
    // * minimum buffer size was 25, not 21, due to inclusion of error code and
    //   following double-space in the string (forgetting this was NOT
    //   harmless)
    ulii = max_marker_allele_len * 6 + 9;
    if (ulii < 25) {
      ulii = 25;
    }
    if (bigstack_alloc_ull(family_ct * 3, &family_error_cts) ||
        bigstack_alloc_ui(family_ct, &child_cts) ||
        bigstack_alloc_c(ulii * 10, &(errstrs[0]))) {
      goto mendel_error_scan_ret_NOMEM;
    }
    for (uii = 1; uii < 10; uii++) {
      errstrs[uii] = &(errstrs[0][uii * ulii]);
    }
    if (multigen && full_error_list) {
      if (bigstack_calloc_ul(trio_ctl, &error_locs) ||
	  bigstack_alloc_uc(trio_ct, &cur_errors)) {
	goto mendel_error_scan_ret_NOMEM;
      }
    }
    if (full_error_list) {
      memcpy(outname_end, ".mendel", 8);
      if (fopen_checked(outname, "w", &outfile)) {
	goto mendel_error_scan_ret_OPEN_FAIL;
      }
      snprintf(g_textbuf, TEXTBUF_SIZE, "%%%us %%%us  CHR %%%us   CODE                 ERROR\n", plink_maxfid, plink_maxiid, plink_maxsnp);
      fprintf(outfile, g_textbuf, "FID", "KID", "SNP");
    }
    memcpy(outname_end, ".lmendel", 9);
    if (fopen_checked(outname, "w", &outfile_l)) {
      goto mendel_error_scan_ret_OPEN_FAIL;
    }
    // replicate harmless 'N' misalignment bug
    snprintf(g_textbuf, TEXTBUF_SIZE, " CHR %%%us   N\n", plink_maxsnp);
    fprintf(outfile_l, g_textbuf, "SNP");
  } else {
    // suppress warning
    fill_ulong_zero(10, (uintptr_t*)errstrs);
  }
  for (chrom_fo_idx = 0; chrom_fo_idx < chrom_info_ptr->chrom_ct; chrom_fo_idx++) {
    chrom_idx = chrom_info_ptr->chrom_file_order[chrom_fo_idx];
    is_x = (((uint32_t)chrom_info_ptr->xymt_codes[X_OFFSET]) == chrom_idx);
    if ((IS_SET(chrom_info_ptr->haploid_mask, chrom_idx) && (!is_x)) || (((uint32_t)chrom_info_ptr->xymt_codes[MT_OFFSET]) == chrom_idx)) {
      continue;
    }
    chrom_end = chrom_info_ptr->chrom_fo_vidx_start[chrom_fo_idx + 1];
    uii = next_unset(marker_exclude, chrom_info_ptr->chrom_fo_vidx_start[chrom_fo_idx], chrom_end);
    if (uii == chrom_end) {
      continue;
    }
    if (calc_mendel) {
      chrom_name_ptr = chrom_name_buf5w4write(chrom_info_ptr, chrom_idx, &chrom_name_len, chrom_name_buf);
    }
    if (uii != marker_uidx) {
      marker_uidx = uii;
      goto mendel_error_scan_seek;
    }
    while (1) {
      if (load_raw2(unfiltered_sample_ct4, unfiltered_sample_ctl2m1, final_mask, bedfile, loadbuf)) {
	goto mendel_error_scan_ret_READ_FAIL;
      }
      if (IS_SET(marker_reverse, marker_uidx)) {
        reverse_loadbuf(unfiltered_sample_ct, (unsigned char*)loadbuf);
      }
      if (hh_exists && is_x) {
	hh_reset((unsigned char*)loadbuf, sample_male_include2, unfiltered_sample_ct);
      }
      // missing parents are treated as having uidx equal to
      // unfiltered_sample_ct, and we set the corresponding genotype to always
      // be missing.  This lets us avoid special-casing duos.
      SET_BIT_DBL(unfiltered_sample_ct, loadbuf);
      uiptr = trio_lookup;
      cur_error_ct = 0;
      if (calc_mendel) {
	varptr = &(marker_ids[marker_uidx * max_marker_id_len]);
	varlen = strlen(varptr);
	alens[0] = 0;
	alens[1] = 0;
	fill_uint_zero(11, errstr_lens);
      }
      if (!multigen) {
	for (trio_idx = 0; trio_idx < trio_ct; trio_idx++) {
	  uii = *uiptr++;
	  ujj = *uiptr++;
	  ukk = *uiptr++;
	  umm = EXTRACT_2BIT_GENO(loadbuf, uii);
	  unn = EXTRACT_2BIT_GENO(loadbuf, ukk);
	  if ((!is_x) || (!is_set(sex_male, uii))) {
            umm = mendel_error_table[umm | (EXTRACT_2BIT_GENO(loadbuf, ujj) << 2) | (unn << 4)];
	  } else {
	    umm = mendel_error_table_male_x[umm | (unn << 2)];
	  }
	  if (umm) {
	    error_cts_tmp2[trio_idx] += umm & 0xffffff;
	    cur_error_ct++;
	    if (full_error_list) {
	      umm >>= 24;
	      wptr = fw_strcpy(plink_maxfid, &(fids[trio_idx * max_fid_len]), g_textbuf);
	      *wptr++ = ' ';
	      wptr = fw_strcpy(plink_maxiid, &(iids[uii * max_iid_len]), wptr);
	      *wptr++ = ' ';
	      wptr = memcpyax(wptr, chrom_name_ptr, chrom_name_len, ' ');
	      wptr = fw_strcpyn(plink_maxsnp, varlen, varptr, wptr);
	      wptr = memseta(wptr, 32, 5);
	      if (fwrite_checked(g_textbuf, wptr - g_textbuf, outfile)) {
		goto mendel_error_scan_ret_WRITE_FAIL;
	      }
	      if (!errstr_lens[umm]) {
		fill_mendel_errstr(umm, &(marker_allele_ptrs[2 * marker_uidx]), alens, errstrs[umm - 1], &(errstr_lens[umm]));
	      }
	      if (fwrite_checked(errstrs[umm - 1], errstr_lens[umm], outfile)) {
		goto mendel_error_scan_ret_WRITE_FAIL;
	      }
	    }
	  }
	}
      } else {
	for (lookup_idx = 0; lookup_idx < trio_ct; lookup_idx++) {
	  uii = *uiptr++;
	  ujj = *uiptr++;
	  ukk = *uiptr++;
          trio_idx = *uiptr++;
          uljj = EXTRACT_2BIT_GENO(loadbuf, ujj) | (EXTRACT_2BIT_GENO(loadbuf, ukk) << 2);
	  if (is_x && is_set(sex_male, uii)) {
	    // son's X comes from his mother, so ignore the father
	    uljj = (uljj >> 2) * 5;
	  }
	  umm = uii / BITCT2;
	  ujj = 2 * (uii % BITCT2);
	  ulii = (loadbuf[umm] >> ujj) & 3;
	  if (ulii != 1) {
	    if ((!is_x) || (!is_set(sex_male, uii))) {
	      umm = mendel_error_table[ulii | (uljj << 2)];
	    } else {
	      umm = mendel_error_table_male_x[ulii | (uljj & 12)];
	    }
	    if (umm) {
	      error_cts_tmp2[trio_idx] += umm & 0xffffff;
	      cur_error_ct++;
	      if (full_error_list) {
	        set_bit(trio_idx, error_locs);
		umm >>= 24;
                cur_errors[trio_idx] = (unsigned char)umm;
	      }
	    }
	  } else if (!uljj) {
	    loadbuf[umm] &= ~(ONELU << ujj);
          } else if (uljj == 15) {
	    loadbuf[umm] |= (2 * ONELU) << ujj;
	  }
	}
	if (full_error_list && cur_error_ct) {
          trio_idx = 0;
	  for (uii = 0; uii < cur_error_ct; trio_idx++, uii++) {
            next_set_ul_unsafe_ck(error_locs, &trio_idx);
	    wptr = fw_strcpy(plink_maxfid, &(fids[trio_idx * max_fid_len]), g_textbuf);
	    *wptr++ = ' ';
	    wptr = fw_strcpy(plink_maxiid, &(iids[((uint32_t)trio_list[trio_idx]) * max_iid_len]), wptr);
	    *wptr++ = ' ';
	    wptr = memcpyax(wptr, chrom_name_ptr, chrom_name_len, ' ');
	    wptr = fw_strcpyn(plink_maxsnp, varlen, varptr, wptr);
	    wptr = memseta(wptr, 32, 5);
	    if (fwrite_checked(g_textbuf, wptr - g_textbuf, outfile)) {
	      goto mendel_error_scan_ret_WRITE_FAIL;
	    }
	    umm = cur_errors[trio_idx];
	    if (!errstr_lens[umm]) {
	      fill_mendel_errstr(umm, &(marker_allele_ptrs[2 * marker_uidx]), alens, errstrs[umm - 1], &(errstr_lens[umm]));
	    }
	    if (fwrite_checked(errstrs[umm - 1], errstr_lens[umm], outfile)) {
	      goto mendel_error_scan_ret_WRITE_FAIL;
	    }
	  }
          fill_ulong_zero(trio_ctl, error_locs);
	}
      }
      if (calc_mendel) {
	if (fwrite_checked(chrom_name_ptr, chrom_name_len, outfile_l)) {
	  goto mendel_error_scan_ret_WRITE_FAIL;
	}
	g_textbuf[0] = ' ';
	wptr = fw_strcpyn(plink_maxsnp, varlen, varptr, &(g_textbuf[1]));
        *wptr++ = ' ';
        wptr = uint32toa_w4x(cur_error_ct, '\n', wptr);
	if (fwrite_checked(g_textbuf, wptr - g_textbuf, outfile_l)) {
	  goto mendel_error_scan_ret_WRITE_FAIL;
	}
      }
      if (cur_error_ct) {
	if (cur_error_ct > var_error_max) {
	  SET_BIT(marker_uidx, marker_exclude);
	  new_marker_exclude_ct++;
          if (var_first) {
            // bugfix (31 Jul 2025)
            fill_uint_zero(trio_ct, error_cts_tmp2);
          }
	}
	if ((cur_error_ct <= var_error_max) || (!var_first)) {
	  if (var_first) {
#ifdef __LP64__
	    vptr = (__m128i*)error_cts_tmp;
	    vptr2 = (__m128i*)error_cts_tmp2;
	    for (trio_idx = 0; trio_idx < trio_ct4; trio_idx++) {
	      *vptr = _mm_add_epi64(*vptr, *vptr2++);
	      vptr++;
	    }
#else
            for (trio_idx = 0; trio_idx < trio_ct; trio_idx++) {
	      error_cts_tmp[trio_idx] += error_cts_tmp2[trio_idx];
	    }
#endif
	    fill_uint_zero(trio_ct, error_cts_tmp2);
	  }
	  error_ct_fill++;
	  if (error_ct_fill == 255) {
	    uiptr = error_cts;
            for (trio_idx = 0; trio_idx < trio_ct; trio_idx++) {
	      uii = error_cts_tmp[trio_idx];
	      *uiptr += (unsigned char)uii;
	      uiptr++;
	      *uiptr += (unsigned char)(uii >> 8);
	      uiptr++;
	      *uiptr += uii >> 16;
	      uiptr++;
	    }
	    fill_uint_zero(trio_ct, error_cts_tmp);
	    error_ct_fill = 0;
	  }
	}
      }
      tot_error_ct += cur_error_ct;
      if (++marker_uidx == chrom_end) {
	break;
      }
      if (IS_SET(marker_exclude, marker_uidx)) {
        marker_uidx = next_unset_ul(marker_exclude, marker_uidx, chrom_end);
      mendel_error_scan_seek:
        if (fseeko(bedfile, bed_offset + ((uint64_t)marker_uidx) * unfiltered_sample_ct4, SEEK_SET)) {
	  goto mendel_error_scan_ret_READ_FAIL;
	}
	if (marker_uidx == chrom_end) {
	  break;
	}
      }
    }
  }
  if (error_ct_fill) {
    uiptr = error_cts;
    for (trio_idx = 0; trio_idx < trio_ct; trio_idx++) {
      uii = error_cts_tmp[trio_idx];
      *uiptr += (unsigned char)uii;
      uiptr++;
      *uiptr += (unsigned char)(uii >> 8);
      uiptr++;
      *uiptr += uii >> 16;
      uiptr++;
    }
  }
  LOGPRINTF("--me/--mendel: %" PRIu64 " Mendel error%s detected.\n", tot_error_ct, (tot_error_ct == 1)? "" : "s");
  if (calc_mendel) {
    if (full_error_list) {
      if (fclose_null(&outfile)) {
	goto mendel_error_scan_ret_WRITE_FAIL;
      }
    }
    if (fclose_null(&outfile_l)) {
      goto mendel_error_scan_ret_WRITE_FAIL;
    }
    outname_end[1] = 'f';
    if (fopen_checked(outname, "w", &outfile)) {
      goto mendel_error_scan_ret_OPEN_FAIL;
    }
    snprintf(g_textbuf, TEXTBUF_SIZE, "%%%us %%%us %%%us   CHLD    N\n", plink_maxfid, plink_maxiid, plink_maxiid);
    fprintf(outfile, g_textbuf, "FID", "PAT", "MAT");
    fill_ull_zero(family_ct * 3, family_error_cts);
    fill_uint_zero(family_ct, child_cts);
    for (trio_idx = 0; trio_idx < trio_ct; trio_idx++) {
      uii = (uint32_t)(trio_list[trio_idx] >> 32);
      child_cts[uii] += 1;
      family_error_cts[uii * 3] += error_cts[trio_idx * 3];
      family_error_cts[uii * 3 + 1] += error_cts[trio_idx * 3 + 1];
      family_error_cts[uii * 3 + 2] += error_cts[trio_idx * 3 + 2];
    }
    for (uii = 0; uii < family_ct; uii++) {
      family_code = family_list[uii];
      ujj = (uint32_t)family_code; // paternal uidx
      ukk = (uint32_t)(family_code >> 32); // maternal uidx
      if (ujj < unfiltered_sample_ct) {
	// bleah, fids[] isn't in right order for this lookup
	cptr = &(sample_ids[ujj * max_sample_id_len]);
	wptr = fw_strcpyn(plink_maxfid, (uintptr_t)(((char*)memchr(cptr, '\t', max_sample_id_len)) - cptr), cptr, g_textbuf);
      } else {
	cptr = &(sample_ids[ukk * max_sample_id_len]);
	wptr = fw_strcpyn(plink_maxfid, (uintptr_t)(((char*)memchr(cptr, '\t', max_sample_id_len)) - cptr), cptr, g_textbuf);
	// wptr = memseta(g_textbuf, 32, plink_maxfid - 1);
	// *wptr++ = '0';
      }
      *wptr++ = ' ';
      if (ujj != unfiltered_sample_ct) {
        wptr = fw_strcpy(plink_maxiid, &(iids[ujj * max_iid_len]), wptr);
      } else {
	wptr = memseta(wptr, 32, plink_maxiid - 1);
	*wptr++ = '0';
      }
      *wptr++ = ' ';
      if (ukk != unfiltered_sample_ct) {
        wptr = fw_strcpy(plink_maxiid, &(iids[ukk * max_iid_len]), wptr);
      } else {
	wptr = memseta(wptr, 32, plink_maxiid - 1);
	*wptr++ = '0';
      }
      *wptr++ = ' ';
      wptr = uint32toa_w6x(child_cts[uii], ' ', wptr);
      if (family_error_cts[uii * 3] < 10000) {
	wptr = uint32toa_w4((uint32_t)family_error_cts[uii * 3], wptr);
      } else {
        wptr = int64toa(family_error_cts[uii * 3], wptr);
      }
      *wptr++ = '\n';
      if (fwrite_checked(g_textbuf, wptr - g_textbuf, outfile)) {
	goto mendel_error_scan_ret_WRITE_FAIL;
      }
    }
    if (fclose_null(&outfile)) {
      goto mendel_error_scan_ret_WRITE_FAIL;
    }
    outname_end[1] = 'i';
    if (fopen_checked(outname, "w", &outfile)) {
      goto mendel_error_scan_ret_OPEN_FAIL;
    }
    snprintf(g_textbuf, TEXTBUF_SIZE, "%%%us %%%us   N\n", plink_maxfid, plink_maxiid);
    fprintf(outfile, g_textbuf, "FID", "IID");
    uii = 0xffffffffU; // family idx
    for (trio_idx = 0; trio_idx < trio_ct; trio_idx++) {
      trio_code = trio_list[trio_idx];
      ujj = (uint32_t)(trio_code >> 32);
      if (ujj != uii) {
	uii = ujj;
        family_code = family_list[uii];
	wptr = fw_strcpy(plink_maxfid, &(fids[trio_idx * max_fid_len]), g_textbuf);
	*wptr++ = ' ';
	ujj = (uint32_t)family_code;
	if (ujj != unfiltered_sample_ct) {
	  wptr = fw_strcpy(plink_maxiid, &(iids[ujj * max_iid_len]), wptr);
	  *wptr++ = ' ';
	  if (family_error_cts[3 * uii + 1] < 10000) {
	    wptr = uint32toa_w4((uint32_t)family_error_cts[3 * uii + 1], wptr);
	  } else {
	    wptr = int64toa(family_error_cts[3 * uii + 1], wptr);
	  }
	  if (fwrite_checked(g_textbuf, wptr - g_textbuf, outfile)) {
	    goto mendel_error_scan_ret_WRITE_FAIL;
	  }
	}
	ukk = (uint32_t)(family_code >> 32);
	if (ukk != unfiltered_sample_ct) {
	  if (ujj != unfiltered_sample_ct) {
	    putc_unlocked('\n', outfile);
	  }
	  wptr = fw_strcpy(plink_maxiid, &(iids[ukk * max_iid_len]), &(g_textbuf[plink_maxfid + 1]));
	  *wptr++ = ' ';
	  if (family_error_cts[3 * uii + 2] < 10000) {
	    wptr = uint32toa_w4((uint32_t)family_error_cts[3 * uii + 2], wptr);
	  } else {
	    wptr = int64toa(family_error_cts[3 * uii + 2], wptr);
	  }
	  if (fwrite_checked(g_textbuf, wptr - g_textbuf, outfile)) {
	    goto mendel_error_scan_ret_WRITE_FAIL;
	  }
	}
	putc_unlocked(' ', outfile); // PLINK 1.07 formatting quirk
	putc_unlocked('\n', outfile);
      }
      wptr = fw_strcpy(plink_maxiid, &(iids[((uint32_t)trio_code) * max_iid_len]), &(g_textbuf[plink_maxfid + 1]));
      *wptr++ = ' ';
      wptr = uint32toa_w4x(error_cts[trio_idx * 3], '\n', wptr);
      if (fwrite_checked(g_textbuf, wptr - g_textbuf, outfile)) {
	goto mendel_error_scan_ret_WRITE_FAIL;
      }
    }
    *outname_end = '\0';
    LOGPRINTFWW("Reports written to %s%s%s.imendel + %s.fmendel + %s.lmendel .\n", full_error_list? outname : "", full_error_list? ".mendel + " : "", outname, outname, outname);
  }
  if (fam_ip->mendel_modifier & MENDEL_FILTER) {
    *marker_exclude_ct_ptr += new_marker_exclude_ct;
    if ((unfiltered_marker_ct == *marker_exclude_ct_ptr) && (!allow_no_variants)) {
      logerrprint("Error: All variants excluded by --me.\n");
      goto mendel_error_scan_ret_ALL_MARKERS_EXCLUDED;
    }
    if (var_first) {
      marker_ct -= new_marker_exclude_ct;
    }
    uii = (int32_t)(fam_ip->mendel_max_trio_error * (1 + SMALL_EPSILON) * ((intptr_t)marker_ct));
    if (uii < marker_ct) {
      exclude_one_ratio = fam_ip->mendel_exclude_one_ratio;
      for (trio_idx = 0; trio_idx < trio_ct; trio_idx++) {
	if (error_cts[trio_idx * 3] > uii) {
	  trio_code = trio_list[trio_idx];
	  family_code = family_list[(uintptr_t)(trio_code >> 32)];
	  ujj = (uint32_t)family_code;
	  ukk = (uint32_t)(family_code >> 32);
          if (exclude_one_ratio == 0.0) {
	    set_bit((uint32_t)trio_code, sample_exclude);
	    if (ujj < unfiltered_sample_ct) {
	      set_bit(ujj, sample_exclude);
	    }
	    if (ukk < unfiltered_sample_ct) {
	      set_bit(ukk, sample_exclude);
	    }
	  } else if ((exclude_one_ratio == -1) || (ujj == unfiltered_sample_ct) || (ukk == unfiltered_sample_ct)) {
            set_bit((uint32_t)trio_code, sample_exclude);
	  } else {
            // bugfix (6 Aug 2025): looked up wrong array, ugh
	    dxx = (double)((int32_t)error_cts[trio_idx * 3 + 1]);
	    dyy = (double)((int32_t)error_cts[trio_idx * 3 + 2]);
	    if (dxx > exclude_one_ratio * dyy) {
	      set_bit(ujj, sample_exclude);
	    } else if (dyy > exclude_one_ratio * dxx) {
	      set_bit(ukk, sample_exclude);
	    } else {
	      set_bit((uint32_t)trio_code, sample_exclude);
	    }
	  }
	}
      }
    }
    ulii = popcount_longs(sample_exclude, BITCT_TO_WORDCT(unfiltered_sample_ct));
    if (unfiltered_sample_ct == ulii) {
      LOGERRPRINTF("Error: All %s excluded by --me.\n", g_species_plural);
      goto mendel_error_scan_ret_ALL_SAMPLES_EXCLUDED;
    }
    *sample_exclude_ct_ptr = ulii;
    ulii -= unfiltered_sample_ct - sample_ct;
    LOGPRINTF("%u variant%s and %" PRIuPTR " %s excluded.\n", new_marker_exclude_ct, (new_marker_exclude_ct == 1)? "" : "s", ulii, species_str(ulii));
  }
  while (0) {
  mendel_error_scan_ret_NOMEM:
    retval = RET_NOMEM;
    break;
  mendel_error_scan_ret_OPEN_FAIL:
    retval = RET_OPEN_FAIL;
    break;
  mendel_error_scan_ret_READ_FAIL:
    retval = RET_READ_FAIL;
    break;
  mendel_error_scan_ret_WRITE_FAIL:
    retval = RET_WRITE_FAIL;
    break;
  mendel_error_scan_ret_INVALID_CMDLINE:
    retval = RET_INVALID_CMDLINE;
    break;
  mendel_error_scan_ret_ALL_MARKERS_EXCLUDED:
    retval = RET_ALL_MARKERS_EXCLUDED;
    break;
  mendel_error_scan_ret_ALL_SAMPLES_EXCLUDED:
    retval = RET_ALL_SAMPLES_EXCLUDED;
    break;
  }
 mendel_error_scan_ret_1:
  bigstack_reset(bigstack_mark);
  fclose_cond(outfile);
  fclose_cond(outfile_l);
  return retval;
}

int32_t populate_pedigree_rel_info(Pedigree_rel_info* pri_ptr, uintptr_t unfiltered_sample_ct, char* sample_ids, uintptr_t max_sample_id_len, char* paternal_ids, uintptr_t max_paternal_id_len, char* maternal_ids, uintptr_t max_maternal_id_len, uintptr_t* founder_info) {
  // possible todo: if any families have been entirely filtered out, don't
  // construct pedigree for them
  uintptr_t unfiltered_sample_ctl = BITCT_TO_WORDCT(unfiltered_sample_ct);
  uintptr_t unfiltered_sample_ctlm = unfiltered_sample_ctl * BITCT;
  uintptr_t max_family_id_len = 0;
  uintptr_t max_indiv_id_len = 0;
  uintptr_t max_pm_id_len = MAXV(max_paternal_id_len, max_maternal_id_len);
  char* last_family_id = nullptr;
  double* tmp_rel_space = nullptr;
  double* tmp_rel_writer = nullptr;
  uint32_t* uiptr2 = nullptr;
  int32_t max_family_nf = 0;
  unsigned char* bigstack_mark;
  unsigned char* bigstack_mark2;
  int32_t ii;
  int32_t jj;
  int32_t kk;
  int32_t mm;
  uint32_t uii;
  uint32_t ujj;
  uint32_t ukk;
  uint32_t initial_family_blocks;
  uintptr_t ulii;
  uintptr_t sample_uidx;
  uint64_t ullii;
  char* family_ids;
  char* cur_sample_id;
  char* cur_family_id;
  char* id_ptr;
  uint32_t* family_sizes;
  uint32_t* uiptr;
  uint32_t fidx;
  int32_t family_size;
  uint32_t* remaining_sample_idxs;
  int32_t* remaining_sample_parent_idxs; // -1 = no parent (or nonshared)
  uint32_t remaining_sample_ct;
  uint32_t sample_idx_write;
  char* indiv_ids; // within a single family
  uint32_t* sample_id_lookup;
  uint32_t family_id_ct;
  uint32_t* fis_ptr;
  char* stray_parent_ids;
  intptr_t stray_parent_ct;
  uintptr_t* processed_samples;
  uint32_t founder_ct;
  uint32_t* complete_sample_idxs;
  uintptr_t complete_sample_idx_ct;
  double* rs_ptr;
  double* rel_writer;
  double dxx;

  for (sample_uidx = 0; sample_uidx < unfiltered_sample_ct; sample_uidx++) {
    ujj = strlen_se(&(sample_ids[sample_uidx * max_sample_id_len])) + 1;
    if (ujj > max_family_id_len) {
      max_family_id_len = ujj;
    }
    ujj = strlen(&(sample_ids[sample_uidx * max_sample_id_len + ujj]));
    if (ujj >= max_indiv_id_len) {
      max_indiv_id_len = ujj + 1;
    }
  }
  if (bigstack_alloc_ui(unfiltered_sample_ct, &(pri_ptr->family_info_space)) ||
      bigstack_alloc_ui(unfiltered_sample_ct, &(pri_ptr->family_rel_nf_idxs)) ||
      bigstack_alloc_ui(unfiltered_sample_ct, &(pri_ptr->family_idxs)) ||
      bigstack_alloc_c(unfiltered_sample_ct * max_family_id_len, &family_ids) ||
      bigstack_alloc_ui(unfiltered_sample_ct, &family_sizes)) {
    return RET_NOMEM;
  }

  // copy all the items over in order, then qsort, then eliminate duplicates
  // and count family sizes.
  cur_family_id = family_ids;
  cur_sample_id = sample_ids;
  uiptr = family_sizes;
  *uiptr = 1;
  jj = strlen_se(cur_sample_id);
  memcpyx(cur_family_id, cur_sample_id, jj, 0);
  for (sample_uidx = 1; sample_uidx < unfiltered_sample_ct; sample_uidx++) {
    cur_sample_id = &(cur_sample_id[max_sample_id_len]);
    mm = strlen_se(cur_sample_id);
    if ((jj != mm) || memcmp(cur_family_id, cur_sample_id, mm)) {
      cur_family_id = &(cur_family_id[max_family_id_len]);
      memcpyx(cur_family_id, cur_sample_id, mm, 0);
      jj = mm;
      *(++uiptr) = 1;
    } else {
      *uiptr += 1;
    }
  }
  initial_family_blocks = 1 + (uint32_t)(uiptr - family_sizes);
  if (qsort_ext(family_ids, initial_family_blocks, max_family_id_len, strcmp_deref, (char*)family_sizes, sizeof(int32_t))) {
    return RET_NOMEM;
  }

  last_family_id = family_ids;
  cur_family_id = &(family_ids[max_family_id_len]);
  family_id_ct = 1;
  uii = 1; // read idx
  if (initial_family_blocks != 1) {
    uiptr = family_sizes;
    while (strcmp(cur_family_id, last_family_id)) {
      family_id_ct++;
      uiptr++;
      last_family_id = cur_family_id;
      cur_family_id = &(cur_family_id[max_family_id_len]);
      uii++;
      if (uii == initial_family_blocks) {
	break;
      }
    }
    if (uii < initial_family_blocks) {
      uiptr2 = uiptr; // family_sizes read pointer
      *uiptr += *(++uiptr2);
      uii++;
      cur_family_id = &(cur_family_id[max_family_id_len]); // read pointer
      while (uii < initial_family_blocks) {
	while (!strcmp(cur_family_id, last_family_id)) {
	  *uiptr += *(++uiptr2);
	  uii++;
	  if (uii == initial_family_blocks) {
	    break;
	  }
	  cur_family_id = &(cur_family_id[max_family_id_len]);
	}
	if (uii < initial_family_blocks) {
	  *(++uiptr) = *(++uiptr2);
	  last_family_id = &(last_family_id[max_family_id_len]);
	  strcpy(last_family_id, cur_family_id);
	  family_id_ct++;
	  uii++;
	  cur_family_id = &(cur_family_id[max_family_id_len]);
	}
      }
    }
  }

  if (family_id_ct < unfiltered_sample_ct) {
    uiptr = family_sizes;
    bigstack_shrink_top(family_ids, family_id_ct * max_family_id_len);
    bigstack_alloc_ui(family_id_ct, &family_sizes);
    if (family_sizes < uiptr) {
      // copy back
      for (uii = 0; uii < family_id_ct; uii++) {
	family_sizes[uii] = *uiptr++;
      }
    }
  }
  pri_ptr->family_ids = family_ids;
  pri_ptr->family_id_ct = family_id_ct;
  pri_ptr->max_family_id_len = max_family_id_len;
  pri_ptr->family_sizes = family_sizes;

  if (bigstack_alloc_ui(family_id_ct + 1, &(pri_ptr->family_info_offsets)) ||
      bigstack_alloc_ul(family_id_ct + 1, &(pri_ptr->family_rel_space_offsets)) ||
      bigstack_calloc_ui(family_id_ct, &(pri_ptr->family_founder_cts))) {
    return RET_NOMEM;
  }

  ii = 0; // running family_info offset
  for (fidx = 0; fidx < family_id_ct; fidx++) {
    family_size = pri_ptr->family_sizes[fidx];
    pri_ptr->family_info_offsets[fidx] = ii;
    ii += family_size;
  }

  if (bigstack_calloc_ui(family_id_ct, &uiptr)) {
    return RET_NOMEM;
  }

  // Fill family_idxs, family_founder_cts, and founder portion of
  // family_rel_nf_idxs.
  cur_sample_id = sample_ids;
  for (sample_uidx = 0; sample_uidx < unfiltered_sample_ct; sample_uidx++) {
    kk = bsearch_str(cur_sample_id, strlen_se(cur_sample_id), family_ids, max_family_id_len, family_id_ct);
    pri_ptr->family_idxs[sample_uidx] = kk;
    if (IS_SET(founder_info, sample_uidx)) {
      pri_ptr->family_founder_cts[(uint32_t)kk] += 1;
      pri_ptr->family_rel_nf_idxs[sample_uidx] = uiptr[(uint32_t)kk];
      uiptr[kk] += 1;
    }
    cur_sample_id = &(cur_sample_id[max_sample_id_len]);
  }
  bigstack_reset(uiptr);
  ulii = 0; // running rel_space offset
  for (fidx = 0; fidx < family_id_ct; fidx++) {
    family_size = pri_ptr->family_sizes[fidx];
    pri_ptr->family_rel_space_offsets[fidx] = ulii;
    kk = pri_ptr->family_founder_cts[fidx];
    if (family_size - kk > max_family_nf) {
      max_family_nf = family_size - kk;
    }
    // No need to explicitly store the (kk * (kk - 1)) / 2 founder-founder
    // relationships.
    ulii += (((int64_t)family_size) * (family_size - 1) - ((int64_t)kk) * (kk - 1)) / 2;
  }

  // make it safe to determine size of blocks by subtracting from the next
  // offset, even if we're at the last family
  pri_ptr->family_info_offsets[family_id_ct] = unfiltered_sample_ct;
  pri_ptr->family_rel_space_offsets[family_id_ct] = ulii;
  if (bigstack_alloc_d(ulii, &(pri_ptr->rel_space))) {
    return RET_NOMEM;
  }

  bigstack_mark = g_bigstack_base;
  if (bigstack_alloc_ui(family_id_ct, &uiptr)) {
    return RET_NOMEM;
  }
  // populate family_info_space
  for (fidx = 0; fidx < family_id_ct; fidx++) {
    uiptr[fidx] = pri_ptr->family_info_offsets[fidx];
  }
  for (sample_uidx = 0; sample_uidx < unfiltered_sample_ct; sample_uidx++) {
    fidx = pri_ptr->family_idxs[sample_uidx];
    pri_ptr->family_info_space[uiptr[fidx]] = sample_uidx;
    uiptr[fidx] += 1;
  }
  bigstack_reset(bigstack_mark);

  ulii = QUATERCT_TO_WORDCT(max_family_nf);
  if (bigstack_alloc_ul(unfiltered_sample_ctl + ulii, &processed_samples)) {
    return RET_NOMEM;
  }
  fill_ulong_one(ulii, &(processed_samples[unfiltered_sample_ctl]));

  bigstack_mark2 = g_bigstack_base;
  for (fidx = 0; fidx < family_id_ct; fidx++) {
    family_size = family_sizes[fidx];
    founder_ct = pri_ptr->family_founder_cts[fidx];
    remaining_sample_ct = family_size - founder_ct;
    stray_parent_ct = 0;
    if (remaining_sample_ct) {
      memcpy(processed_samples, founder_info, unfiltered_sample_ctl * sizeof(intptr_t));
      if (bigstack_alloc_ui(family_size, &complete_sample_idxs) ||
          bigstack_alloc_ui(remaining_sample_ct, &remaining_sample_idxs) ||
          bigstack_alloc_c(family_size * max_indiv_id_len, &indiv_ids) ||
          bigstack_alloc_ui(family_size, &sample_id_lookup) ||
          bigstack_alloc_i(remaining_sample_ct * 2, &remaining_sample_parent_idxs) ||
          bigstack_alloc_c(remaining_sample_ct * 2 * max_pm_id_len, &stray_parent_ids)) {
	return RET_NOMEM;
      }
      ii = pri_ptr->family_info_offsets[fidx];
      fis_ptr = &(pri_ptr->family_info_space[ii]);
      rs_ptr = &(pri_ptr->rel_space[pri_ptr->family_rel_space_offsets[fidx]]);
      rel_writer = rs_ptr;
      cur_sample_id = indiv_ids;
      for (ii = 0; ii < family_size; ii++) {
	kk = fis_ptr[(uint32_t)ii];
	jj = strlen_se(&(sample_ids[kk * max_sample_id_len])) + 1;
	strcpy(cur_sample_id, &(sample_ids[kk * max_sample_id_len + jj]));
	cur_sample_id = &(cur_sample_id[max_indiv_id_len]);
	sample_id_lookup[(uint32_t)ii] = ii;
      }

      if (qsort_ext(indiv_ids, family_size, max_indiv_id_len, strcmp_deref, (char*)sample_id_lookup, sizeof(int32_t))) {
	return RET_NOMEM;
      }
      // Compile list of non-founder family member indices, and identify
      // parents who are referred to by sample ID but are NOT in the dataset.
      ii = 0; // family_info_space index
      complete_sample_idx_ct = 0;
      cur_sample_id = stray_parent_ids;
      for (uii = 0; uii < remaining_sample_ct; uii++) {
	while (IS_SET(founder_info, fis_ptr[ii])) {
	  complete_sample_idxs[complete_sample_idx_ct++] = fis_ptr[ii];
	  ii++;
	}
	kk = fis_ptr[ii++];

	// does not track sex for now
	id_ptr = &(paternal_ids[((uint32_t)kk) * max_paternal_id_len]);
	if (memcmp("0", id_ptr, 2)) {
	  ujj = strlen(id_ptr);
	  mm = bsearch_str(id_ptr, ujj, indiv_ids, max_indiv_id_len, family_size);
	  if (mm == -1) {
	    memcpy(cur_sample_id, id_ptr, ujj + 1);
	    cur_sample_id = &(cur_sample_id[max_pm_id_len]);
	    stray_parent_ct++;
	    remaining_sample_parent_idxs[uii * 2] = -2;
	  } else {
            remaining_sample_parent_idxs[uii * 2] = fis_ptr[sample_id_lookup[(uint32_t)mm]];
	  }
	} else {
          remaining_sample_parent_idxs[uii * 2] = -1;
	}
	id_ptr = &(maternal_ids[((uint32_t)kk) * max_maternal_id_len]);
	if (memcmp("0", id_ptr, 2)) {
	  ujj = strlen(id_ptr);
          mm = bsearch_str(id_ptr, ujj, indiv_ids, max_indiv_id_len, family_size);
	  if (mm == -1) {
	    memcpy(cur_sample_id, id_ptr, ujj + 1);
	    cur_sample_id = &(cur_sample_id[max_pm_id_len]);
	    stray_parent_ct++;
	    remaining_sample_parent_idxs[uii * 2 + 1] = -2;
	  } else {
	    remaining_sample_parent_idxs[uii * 2 + 1] = fis_ptr[sample_id_lookup[(uint32_t)mm]];
	  }
	} else {
	  remaining_sample_parent_idxs[uii * 2 + 1] = -1;
	}
        remaining_sample_idxs[uii] = kk;
      }
      while (ii < family_size) {
	complete_sample_idxs[complete_sample_idx_ct++] = fis_ptr[(uint32_t)ii];
	ii++;
      }
      qsort(stray_parent_ids, stray_parent_ct, max_pm_id_len, strcmp_casted);
      cur_sample_id = stray_parent_ids;
      ii = 0; // read idx
      jj = 0; // write idx

      // Now filter out all such parents who aren't referenced at least twice.
      while (ii + 1 < stray_parent_ct) {
        if (strcmp(&(stray_parent_ids[ii * max_pm_id_len]), &(stray_parent_ids[(ii + 1) * max_pm_id_len]))) {
	  ii++;
	  continue;
	}
	ii++;
	strcpy(cur_sample_id, &(stray_parent_ids[ii * max_pm_id_len]));
	do {
	  ii++;
        } while ((ii < stray_parent_ct) && (!strcmp(cur_sample_id, &(stray_parent_ids[ii * max_pm_id_len]))));
        cur_sample_id = &(cur_sample_id[max_pm_id_len]);
	jj++;
      }
      stray_parent_ct = jj;

      // Now allocate temporary relatedness table between nonfounders and
      // stray parents with multiple references.
      if (stray_parent_ct) {
        if (bigstack_alloc_d((family_size - founder_ct) * stray_parent_ct, &tmp_rel_space)) {
	  return RET_NOMEM;
        }
	tmp_rel_writer = tmp_rel_space;
      }

      // Now fill in remainder of remaining_sample_parent_idxs.
      for (uii = 0; uii < remaining_sample_ct; uii++) {
	jj = remaining_sample_idxs[uii];
	if (remaining_sample_parent_idxs[uii * 2] == -2) {
	  kk = bsearch_str_nl(&(paternal_ids[((uint32_t)jj) * max_paternal_id_len]), stray_parent_ids, max_pm_id_len, stray_parent_ct);
	  if (kk != -1) {
	    kk += unfiltered_sample_ctlm;
	  }
	  remaining_sample_parent_idxs[uii * 2] = kk;
	}
	if (remaining_sample_parent_idxs[uii * 2 + 1] == -2) {
	  kk = bsearch_str_nl(&(maternal_ids[((uint32_t)jj) * max_maternal_id_len]), stray_parent_ids, max_pm_id_len, stray_parent_ct);
	  if (kk != -1) {
	    kk += unfiltered_sample_ctlm;
	  }
	  remaining_sample_parent_idxs[uii * 2 + 1] = kk;
	}
      }
      ullii = ((uint64_t)founder_ct) * (founder_ct - 1);
      while (remaining_sample_ct) {
	sample_idx_write = 0;
	for (uii = 0; uii < remaining_sample_ct; uii++) {
	  kk = remaining_sample_parent_idxs[uii * 2];
	  mm = remaining_sample_parent_idxs[uii * 2 + 1];
	  jj = remaining_sample_idxs[uii];
	  if (((kk == -1) || is_set(processed_samples, kk)) && ((mm == -1) || is_set(processed_samples, mm))) {
	    for (ujj = 0; ujj < founder_ct; ujj++) {
	      // relationship between kk and ujjth founder
	      if ((kk >= (int32_t)unfiltered_sample_ct) || (kk == -1)) {
		dxx = 0.0;
	      } else if (is_set(founder_info, kk)) {
		if (kk == (int32_t)complete_sample_idxs[ujj]) {
		  dxx = 0.5;
		} else {
		  dxx = 0.0;
		}
	      } else {
		ukk = pri_ptr->family_rel_nf_idxs[(uint32_t)kk];
                dxx = 0.5 * rs_ptr[((uint64_t)ukk * (ukk - 1) - ullii) / 2 + ujj];
	      }
	      // -1 means no maternal ID, and is_set() must not see it: the
	      // paternal chains above and below check for it first, these two
	      // did not, and is_set(founder_info, -1) indexes far out of
	      // bounds.  Reachable with --genome --filter-cases on any dataset
	      // with parental IDs, once the workspace is small enough to take
	      // this branch.
	      if ((mm == -1) || (mm >= (int32_t)unfiltered_sample_ct)) {
	      } else if (is_set(founder_info, mm)) {
		if (mm == (int32_t)complete_sample_idxs[ujj]) {
		  dxx += 0.5;
		}
	      } else if (mm < (int32_t)unfiltered_sample_ct) {
		ukk = pri_ptr->family_rel_nf_idxs[(uint32_t)mm];
		dxx += 0.5 * rs_ptr[((uint64_t)ukk * (ukk - 1) - ullii) / 2 + ujj];
	      }
	      *rel_writer++ = dxx;
	    }
	    for (; ujj < complete_sample_idx_ct; ujj++) {
	      if (kk == -1) {
		dxx = 0.0;
	      } else if (kk >= (int32_t)unfiltered_sample_ct) {
		dxx = 0.5 * tmp_rel_space[(ujj - founder_ct) * stray_parent_ct + kk - unfiltered_sample_ctlm];
	      } else if (is_set(founder_info, kk)) {
                dxx = 0.5 * rs_ptr[((uint64_t)ujj * (ujj - 1) - ullii) / 2 + pri_ptr->family_rel_nf_idxs[kk]];
	      } else {
		ukk = pri_ptr->family_rel_nf_idxs[kk];
		if (ukk == ujj) {
		  dxx = 0.5;
		} else if (ukk < ujj) {
		  dxx = 0.5 * rs_ptr[((uint64_t)ujj * (ujj - 1) - ullii) / 2 + ukk];
		} else {
		  dxx = 0.5 * rs_ptr[((uint64_t)ukk * (ukk - 1) - ullii) / 2 + ujj];
		}
	      }
	      if (mm == -1) {
	      } else if (mm >= (int32_t)unfiltered_sample_ct) {
		dxx += 0.5 * tmp_rel_space[(ujj - founder_ct) * stray_parent_ct + mm - unfiltered_sample_ctlm];
	      } else if (is_set(founder_info, mm)) {
		dxx += 0.5 * rs_ptr[((uint64_t)ujj * (ujj - 1) - ullii) / 2 + pri_ptr->family_rel_nf_idxs[mm]];
	      } else {
		ukk = pri_ptr->family_rel_nf_idxs[mm];
		if (ukk == ujj) {
		  dxx += 0.5;
		} else if (ukk < ujj) {
		  dxx += 0.5 * rs_ptr[((uint64_t)ujj * (ujj - 1) - ullii) / 2 + ukk];
		} else {
		  dxx += 0.5 * rs_ptr[((uint64_t)ukk * (ukk - 1) - ullii) / 2 + ujj];
		}
	      }
	      *rel_writer++ = dxx;
	    }
	    for (ujj = 0; ujj < (uintptr_t)stray_parent_ct; ujj++) {
	      if (kk >= (int32_t)unfiltered_sample_ct) {
		if ((uint32_t)kk == ujj + unfiltered_sample_ctlm) {
		  dxx = 0.5;
		} else {
		  dxx = 0.0;
		}
	      } else if (kk == -1) {
                dxx = 0.0;
	      } else {
		ukk = pri_ptr->family_rel_nf_idxs[kk];
		if (ukk < founder_ct) {
		  dxx = 0.0;
		} else {
                  dxx = 0.5 * tmp_rel_space[(ukk - founder_ct) * stray_parent_ct + ujj];
		}
	      }
	      if (mm >= (int32_t)unfiltered_sample_ct) {
		if ((uint32_t)mm == ujj + unfiltered_sample_ctlm) {
		  dxx += 0.5;
		}
	      } else if (mm != -1) {
		ukk = pri_ptr->family_rel_nf_idxs[mm];
		if (ukk >= founder_ct) {
		  dxx += 0.5 * tmp_rel_space[(ukk - founder_ct) * stray_parent_ct + ujj];
		}
	      }
	      *tmp_rel_writer++ = dxx;
	    }
	    pri_ptr->family_rel_nf_idxs[jj] = complete_sample_idx_ct;
	    complete_sample_idxs[complete_sample_idx_ct++] = jj;
	    set_bit(jj, processed_samples);
	  } else {
            remaining_sample_parent_idxs[sample_idx_write * 2] = kk;
	    remaining_sample_parent_idxs[sample_idx_write * 2 + 1] = mm;
	    remaining_sample_idxs[sample_idx_write++] = jj;
	  }
	}
	if (sample_idx_write == remaining_sample_ct) {
	  logerrprint("Error: Pedigree graph is cyclic.  Check for evidence of time travel abuse in\nyour cohort.\n");
	  return RET_INVALID_FORMAT;
	}
	remaining_sample_ct = sample_idx_write;
      }
      bigstack_reset(bigstack_mark2);
    }
  }
  bigstack_reset(bigstack_mark);
  return 0;
}

int32_t tdt_poo(pthread_t* threads, FILE* bedfile, uintptr_t bed_offset, char* outname, char* outname_end, double output_min_p, uintptr_t unfiltered_marker_ct, uintptr_t* marker_exclude, uintptr_t marker_ct_ax, char* marker_ids, uintptr_t max_marker_id_len, uint32_t plink_maxsnp, char** marker_allele_ptrs, uintptr_t max_marker_allele_len, uintptr_t* marker_reverse, uintptr_t unfiltered_sample_ct, uintptr_t* sex_male, uintptr_t* sample_male_include2, uint32_t* trio_nuclear_lookup, uint32_t family_ct, char* sample_ids, uintptr_t max_sample_id_len, Chrom_info* chrom_info_ptr, uint32_t hh_exists, Family_info* fam_ip, uintptr_t* loadbuf, uintptr_t* workbuf, char* textbuf, uintptr_t textbuf_blen, double* orig_chisq, uint32_t* trio_error_lookup, uintptr_t trio_ct) {
  FILE* outfile = nullptr;
  // uint64_t mendel_error_ct = 0;
  double pat_a2transmit_recip = 0.0;
  double mat_a1transmit_recip = 0.0;
  uintptr_t unfiltered_sample_ct4 = (unfiltered_sample_ct + 3) / 4;
  uintptr_t final_mask = get_final_mask(unfiltered_sample_ct);
  uintptr_t marker_uidx = ~ZEROLU;
  uintptr_t markers_done = 0;
  uintptr_t pct = 1;
  uintptr_t pct_thresh = marker_ct_ax / 100;
  uint32_t unfiltered_sample_ctl2m1 = (unfiltered_sample_ct - 1) / BITCT2;
  uint32_t multigen = (fam_ip->mendel_modifier / MENDEL_MULTIGEN) & 1;
  int32_t retval = 0;
  // index bits 0-1: child genotype
  // index bits 2-3: paternal genotype
  // index bits 4-5: maternal genotype
  // entry bit 1: paternal observation?
  // entry bit 9: maternal observation?
  // entry bit 16 & 24: hhh?
  // entry bit 17: paternal A1 transmitted?
  // entry bit 25: maternal A1 transmitted?
  // bugfix (10 Oct 2018): missed a few chrX possibilities
  const uint32_t poo_table[] =
    {0, 0, 0, 0,
     0, 0, 0, 0,
     0x20002, 0, 2, 0,
     0, 0, 0, 0,
     0, 0, 0, 0,
     0, 0, 0, 0,
     0, 0, 0, 0,
     0, 0, 0, 0,
     0x2000200, 0, 0x200, 0x200,
     0, 0, 0, 0,
     0x2020202, 0, 0x1010202, 0x202,
     0x2000200, 0, 0x2000200, 0x200,
     0, 0, 0, 0,
     0, 0, 0, 0,
     0, 0, 0x20002, 2};
  char* wptr_start;
  char* wptr;
  char* wptr2;
  uint32_t* lookup_ptr;
  const uint32_t* poo_table_ptr;
  double chisq;
  double pat_a1transmit;
  double cur_a2transmit;
  double dxx;
  uintptr_t ulii;
  uintptr_t uljj;
  uint32_t chrom_fo_idx;
  uint32_t chrom_idx;
  uint32_t chrom_end;
  uint32_t family_idx;
  uint32_t cur_child_ct;
  uint32_t child_idx;
  uint32_t is_x;

  // use a vertical popcount-like strategy here
  uint32_t poo_acc;
  uint32_t poo_acc_ct;
  uint32_t poo_obs_pat_x2;
  uint32_t poo_obs_mat_x2;
  uint32_t poo_pat_a1transmit_x2;
  uint32_t poo_mat_a1transmit_x2;

  uint32_t uii;
  uint32_t ujj;
  uint32_t ukk;
  memcpy(outname_end, ".tdt.poo", 9);
  if (fopen_checked(outname, "w", &outfile)) {
    goto tdt_poo_ret_OPEN_FAIL;
  }
  snprintf(textbuf, textbuf_blen, " CHR %%%us  A1:A2      T:U_PAT    CHISQ_PAT        P_PAT      T:U_MAT    CHISQ_MAT        P_MAT        Z_POO        P_POO \n", plink_maxsnp);
  fprintf(outfile, textbuf, "SNP");
  fputs("--tdt poo: 0%", stdout);
  fflush(stdout);
  for (chrom_fo_idx = 0; chrom_fo_idx < chrom_info_ptr->chrom_ct; chrom_fo_idx++) {
    chrom_idx = chrom_info_ptr->chrom_file_order[chrom_fo_idx];
    is_x = ((int32_t)chrom_idx == chrom_info_ptr->xymt_codes[X_OFFSET]);
    if ((IS_SET(chrom_info_ptr->haploid_mask, chrom_idx) && (!is_x)) || (((uint32_t)chrom_info_ptr->xymt_codes[MT_OFFSET]) == chrom_idx)) {
      continue;
    }
    chrom_end = chrom_info_ptr->chrom_fo_vidx_start[chrom_fo_idx + 1];
    uii = next_unset(marker_exclude, chrom_info_ptr->chrom_fo_vidx_start[chrom_fo_idx], chrom_end);
    if (uii == chrom_end) {
      continue;
    }
    wptr_start = width_force(4, textbuf, chrom_name_write(chrom_info_ptr, chrom_idx, textbuf));
    *wptr_start++ = ' ';
    if (uii != marker_uidx) {
      marker_uidx = uii;
      goto tdt_poo_scan_seek;
    }
    while (1) {
      if (load_raw2(unfiltered_sample_ct4, unfiltered_sample_ctl2m1, final_mask, bedfile, loadbuf)) {
	goto tdt_poo_ret_READ_FAIL;
      }
      if (IS_SET(marker_reverse, marker_uidx)) {
	reverse_loadbuf(unfiltered_sample_ct, (unsigned char*)loadbuf);
      }
      if (hh_exists && is_x) {
        hh_reset((unsigned char*)loadbuf, sample_male_include2, unfiltered_sample_ct);
      }
      // mendel_error_ct += erase_mendel_errors(unfiltered_sample_ct, loadbuf, workbuf, sex_male, trio_error_lookup, trio_ct, is_x, multigen);
      erase_mendel_errors(unfiltered_sample_ct, loadbuf, workbuf, sex_male, trio_error_lookup, trio_ct, is_x, multigen);
      lookup_ptr = trio_nuclear_lookup;
      poo_acc = 0;
      poo_acc_ct = 0;
      poo_obs_pat_x2 = 0;
      poo_obs_mat_x2 = 0;
      poo_pat_a1transmit_x2 = 0;
      poo_mat_a1transmit_x2 = 0;
      for (family_idx = 0; family_idx < family_ct; family_idx++) {
        uii = *lookup_ptr++;
        ujj = *lookup_ptr++;
        cur_child_ct = *lookup_ptr++;
        ulii = EXTRACT_2BIT_GENO(loadbuf, uii);
        uljj = EXTRACT_2BIT_GENO(loadbuf, ujj);
        ukk = ulii | (uljj << 2);
	if ((0x4d04 >> ukk) & 1) {
	  // 1+ het parents, no missing
	  // xor doesn't work here since we need to track fathers and mothers
	  // separately
	  poo_table_ptr = &(poo_table[4 * ukk]);
          for (child_idx = 0; child_idx < cur_child_ct; child_idx++) {
            ukk = *lookup_ptr++;
            poo_acc += poo_table_ptr[EXTRACT_2BIT_GENO(loadbuf, ukk)];
	    if (++poo_acc_ct == 127) {
	      // accumulator about to overflow, unpack it
              poo_obs_pat_x2 += (unsigned char)poo_acc;
              poo_obs_mat_x2 += (unsigned char)(poo_acc >> 8);
              poo_pat_a1transmit_x2 += (unsigned char)(poo_acc >> 16);
              poo_mat_a1transmit_x2 += poo_acc >> 24;
              poo_acc = 0;
              poo_acc_ct = 0;
	    }
	  }
	} else {
          lookup_ptr = &(lookup_ptr[cur_child_ct]);
	}
      }
      if (poo_acc_ct) {
	poo_obs_pat_x2 += (unsigned char)poo_acc;
	poo_obs_mat_x2 += (unsigned char)(poo_acc >> 8);
	poo_pat_a1transmit_x2 += (unsigned char)(poo_acc >> 16);
	poo_mat_a1transmit_x2 += poo_acc >> 24;
      }
      wptr = fw_strcpy(plink_maxsnp, &(marker_ids[marker_uidx * max_marker_id_len]), wptr_start);
      *wptr++ = ' ';
      wptr2 = strcpyax(wptr, marker_allele_ptrs[2 * marker_uidx], ':');
      wptr2 = strcpya(wptr2, marker_allele_ptrs[2 * marker_uidx + 1]);
      wptr = width_force(6, wptr, wptr2);
      *wptr++ = ' ';
      pat_a1transmit = 0.5 * ((double)poo_pat_a1transmit_x2);
      cur_a2transmit = 0.5 * ((double)(poo_obs_pat_x2 - poo_pat_a1transmit_x2));
      wptr2 = dtoa_g_wxp4x(pat_a1transmit, 1, ':', wptr);
      wptr2 = dtoa_g_wxp4(cur_a2transmit, 1, wptr2);
      wptr = width_force(12, wptr, wptr2);
      *wptr++ = ' ';
      if (poo_obs_pat_x2) {
	pat_a2transmit_recip = 1.0 / cur_a2transmit;
	dxx = pat_a1transmit - cur_a2transmit;
	chisq = dxx * dxx / (pat_a1transmit + cur_a2transmit);
	wptr = dtoa_g_wxp4x(chisq, 12, ' ', wptr);
	wptr = dtoa_g_wxp4(MAXV(chiprob_p(chisq, 1), output_min_p), 12, wptr);
      } else {
	wptr = memcpya(wptr, "          NA           NA", 25);
      }
      *wptr++ = ' ';
      dxx = 0.5 * ((double)poo_mat_a1transmit_x2);
      cur_a2transmit = 0.5 * ((double)(poo_obs_mat_x2 - poo_mat_a1transmit_x2));
      wptr2 = dtoa_g_wxp4x(dxx, 1, ':', wptr);
      wptr2 = dtoa_g_wxp4(cur_a2transmit, 1, wptr2);
      wptr = width_force(12, wptr, wptr2);
      *wptr++ = ' ';
      if (poo_obs_mat_x2) {
	mat_a1transmit_recip = 1.0 / dxx;
	chisq = dxx - cur_a2transmit;
	chisq = chisq * chisq / (dxx + cur_a2transmit);
	wptr = dtoa_g_wxp4x(chisq, 12, ' ', wptr);
	wptr = dtoa_g_wxp4(MAXV(chiprob_p(chisq, 1), output_min_p), 12, wptr);
      } else {
	wptr = memcpya(wptr, "          NA           NA", 25);
      }
      *wptr++ = ' ';
      if (poo_pat_a1transmit_x2 && poo_mat_a1transmit_x2 && (poo_obs_pat_x2 > poo_pat_a1transmit_x2) && (poo_obs_mat_x2 > poo_mat_a1transmit_x2)) {
	// Z-score
	dxx = (log(pat_a1transmit * pat_a2transmit_recip * mat_a1transmit_recip * cur_a2transmit) / sqrt(1.0 / pat_a1transmit + pat_a2transmit_recip + mat_a1transmit_recip + 1.0 / cur_a2transmit));

        wptr = dtoa_g_wxp4x(dxx, 12, ' ', wptr);
	if (orig_chisq) {
	  // --adjust input
	  orig_chisq[markers_done] = dxx * dxx;
	}
	dxx = normdist(-fabs(dxx)) * 2;
	wptr = dtoa_g_wxp4(MAXV(dxx, output_min_p), 12, wptr);
      } else {
	wptr = memcpya(wptr, "          NA           NA", 25);
	if (orig_chisq) {
	  orig_chisq[markers_done] = -1;
	}
      }
      wptr = memcpya(wptr, " \n", 2);
      // 1.07 implementation does not support pfilter; we might want to add it
      if (fwrite_checked(textbuf, wptr - textbuf, outfile)) {
	goto tdt_poo_ret_WRITE_FAIL;
      }
      if (++markers_done >= pct_thresh) {
	if (pct > 10) {
	  putc_unlocked('\b', stdout);
	}
	pct = (markers_done * 100LLU) / marker_ct_ax;
	if (pct < 100) {
	  printf("\b\b%" PRIuPTR "%%", pct);
	  fflush(stdout);
	  pct_thresh = ((++pct) * ((uint64_t)marker_ct_ax)) / 100;
	}
      }
      if (++marker_uidx == chrom_end) {
	break;
      }
      if (IS_SET(marker_exclude, marker_uidx)) {
	marker_uidx = next_unset_ul(marker_exclude, marker_uidx, chrom_end);
      tdt_poo_scan_seek:
	if (fseeko(bedfile, bed_offset + ((uint64_t)marker_uidx) * unfiltered_sample_ct4, SEEK_SET)) {
	  goto tdt_poo_ret_READ_FAIL;
	}
	if (marker_uidx == chrom_end) {
	  break;
	}
      }
    }
  }
  if (fclose_null(&outfile)) {
    goto tdt_poo_ret_WRITE_FAIL;
  }
  putc_unlocked('\r', stdout);
  LOGPRINTF("--tdt poo: Report written to %s .\n", outname);
  while (0) {
  tdt_poo_ret_OPEN_FAIL:
    retval = RET_OPEN_FAIL;
    break;
  tdt_poo_ret_READ_FAIL:
    retval = RET_READ_FAIL;
    break;
  tdt_poo_ret_WRITE_FAIL:
    retval = RET_WRITE_FAIL;
    break;
  }
  fclose_cond(outfile);
  return retval;
}

// index bits 0-1: child genotype
// index bits 2-3: XOR of parental genotypes
// entry bits 0-15: observation count increment
// entry bits 16-31: A1 transmission increment
// het + hom A1 parents, hom A2 child (or vice versa) needs to be in the table
// because of Xchr; fortunately, that's actually all that's necessary to
// handle X properly.
static const uint32_t g_tdt_table[] =
  {0x20002, 0, 0x10002, 2,
   0x10001, 0, 0x10001, 1,
   0x10001, 0, 1, 1};

// index bits 0-1: case genotype
// index bits 2-3: ctrl genotype
// entry bit 0: single-observation?
// entry bit 8: double-observation?
// entry bit 16: single-obs = case A2 excess?
// entry bit 24: double-obs = case A2 excess?
static const uint32_t g_parentdt_table[] =
  {0, 0, 1, 0x100,
   0, 0, 0, 0,
   0x10001, 0, 0, 1,
   0x1000100, 0, 0x10001, 0};

static int32_t tdt_mperm(pthread_t* threads, FILE* bedfile, uintptr_t bed_offset, char* outname, char* outname_end, double pfilter, uintptr_t unfiltered_marker_ct, uintptr_t* marker_exclude, uintptr_t marker_ct, char* marker_ids, uintptr_t max_marker_id_len, uint32_t plink_maxsnp, uintptr_t* marker_reverse, uintptr_t unfiltered_sample_ct, uintptr_t* sex_male, uintptr_t* sample_male_include2, uint32_t hh_exists, Chrom_info* chrom_info_ptr, const uint32_t* trio_nuclear_lookup, uint32_t family_ct, uint32_t* trio_error_lookup, uintptr_t trio_ct, uint32_t multigen, uint32_t tdt_modifier, uint32_t mperm_val, uint32_t mperm_save);

int32_t tdt(pthread_t* threads, FILE* bedfile, uintptr_t bed_offset, char* outname, char* outname_end, double ci_size, double ci_zt, double pfilter, double output_min_p, uint32_t mtest_adjust, double adjust_lambda, uintptr_t unfiltered_marker_ct, uintptr_t* marker_exclude, uintptr_t marker_ct, char* marker_ids, uintptr_t max_marker_id_len, uint32_t plink_maxsnp, uint32_t* marker_pos, char** marker_allele_ptrs, uintptr_t max_marker_allele_len, uintptr_t* marker_reverse, uintptr_t unfiltered_sample_ct, uintptr_t* sample_exclude, uintptr_t sample_ct, Aperm_info* apip, uint32_t mperm_save, uintptr_t* pheno_nm, uintptr_t* pheno_c, uintptr_t* founder_info, uintptr_t* sex_nm, uintptr_t* sex_male, char* sample_ids, uintptr_t max_sample_id_len, char* paternal_ids, uintptr_t max_paternal_id_len, char* maternal_ids, uintptr_t max_maternal_id_len, Chrom_info* chrom_info_ptr, uint32_t hh_exists, Family_info* fam_ip) {
  unsigned char* bigstack_mark = g_bigstack_base;
  FILE* outfile = nullptr;
  char* textbuf = g_textbuf;
  uintptr_t textbuf_blen = MAXLINELEN;
  double* orig_chisq = nullptr; // pval if exact test
  uint64_t last_parents = 0;
  // uint64_t mendel_error_ct = 0;
  double chisq = 0;
  uintptr_t unfiltered_sample_ct4 = (unfiltered_sample_ct + 3) / 4;
  uintptr_t unfiltered_sample_ctl2 = QUATERCT_TO_WORDCT(unfiltered_sample_ct);
  uintptr_t unfiltered_sample_ctp1l2 = 1 + (unfiltered_sample_ct / BITCT2);
  uintptr_t final_mask = get_final_mask(unfiltered_sample_ct);
  uintptr_t marker_uidx = ~ZEROLU;
  uintptr_t markers_done = 0;
  uintptr_t pct = 1;
  uint32_t unfiltered_sample_ctl2m1 = (unfiltered_sample_ct - 1) / BITCT2;
  uint32_t multigen = (fam_ip->mendel_modifier / MENDEL_MULTIGEN) & 1;
  uint32_t display_ci = (ci_size > 0);
  uint32_t is_exact = fam_ip->tdt_modifier & TDT_EXACT;
  uint32_t is_midp = fam_ip->tdt_modifier & TDT_MIDP;
  uint32_t poo_test = fam_ip->tdt_modifier & TDT_POO;
  // uint32_t perm_count = fam_ip->tdt_modifier & TDT_PERM_COUNT;
  // uint32_t case_trio_ct = 0;
  uint32_t is_discordant = 0;
  uint32_t discord_exists = 0;
  uint32_t cur_child_ct = 0xffffffffU;
  int32_t retval = 0;
  const uint32_t* tdt_table = g_tdt_table;
  const uint32_t* parentdt_table = g_parentdt_table;
  char* fids;
  char* iids;
  char* wptr_start;
  char* wptr;
  char* wptr2;
  uint64_t* family_list;
  uint64_t* trio_list;
  uintptr_t* loadbuf;
  uintptr_t* workbuf;
  uintptr_t* sample_male_include2;
  uintptr_t* marker_exclude_tmp;
  uint32_t* trio_error_lookup;

  // sequences of variable-length nuclear family records.
  // [0]: father uidx
  // [1]: mother uidx
  // [2]: number of children (n)
  // [3..(2+n)]: child uidxs
  // [3+n]: father uidx for next record
  // etc.
  uint32_t* trio_nuclear_lookup;
  uint32_t* lookup_ptr;
  uint32_t* marker_idx_to_uidx;
  const uint32_t* tdt_table_ptr;
  uint64_t cur_trio;
  uint64_t cur_parents;
  uintptr_t max_fid_len;
  uintptr_t max_iid_len;
  uintptr_t trio_ct;
  uintptr_t trio_idx;
  uintptr_t pct_thresh;
  uintptr_t ulii;
  uintptr_t uljj;
  double pval;
  double odds_ratio;
  double untransmitted_recip;
  double dxx;
  uint32_t chrom_fo_idx;
  uint32_t chrom_idx;
  uint32_t chrom_end;
  uint32_t is_x;
  uint32_t family_ct;
  uint32_t family_idx;
  uint32_t child_idx;

  // use a vertical popcount-like strategy here
  uint32_t parentdt_acc;
  uint32_t parentdt_acc_ct;
  uint32_t parentdt_obs_ct1;
  uint32_t parentdt_obs_ct2;
  uint32_t parentdt_case_a2_excess1;
  uint32_t parentdt_case_a2_excess2;

  uint32_t tdt_obs_ct;
  uint32_t tdt_a1_trans_ct;
  uint32_t uii;
  uint32_t ujj;
  uint32_t ukk;
  uint32_t umm;
  marker_ct -= count_non_autosomal_markers(chrom_info_ptr, marker_exclude, 0, 1);
  if ((!marker_ct) || is_set(chrom_info_ptr->haploid_mask, 0)) {
    logerrprint("Warning: Skipping --tdt since there is no autosomal or Xchr data.\n");
    goto tdt_ret_1;
  }
  retval = get_trios_and_families(unfiltered_sample_ct, sample_exclude, sample_ct, founder_info, sex_nm, sex_male, sample_ids, max_sample_id_len, paternal_ids, max_paternal_id_len, maternal_ids, max_maternal_id_len, &fids, &max_fid_len, &iids, &max_iid_len, &family_list, &family_ct, &trio_list, &trio_ct, &trio_error_lookup, 0, multigen);
  if (retval) {
    goto tdt_ret_1;
  }
  if (!trio_ct) {
    logerrprint("Warning: Skipping --tdt since there are no trios.\n");
    goto tdt_ret_1;
  }
  // now assemble list of nuclear families with at least one case child
  if (bigstack_alloc_ui(3LU * family_ct + trio_ct, &trio_nuclear_lookup)) {
    goto tdt_ret_NOMEM;
  }
  lookup_ptr = trio_nuclear_lookup;
  family_ct = 0;
  // note that trio_list is already sorted by family, so we can just traverse
  // it in order.
  for (trio_idx = 0; trio_idx < trio_ct; trio_idx++) {
    cur_trio = trio_list[trio_idx];
    ukk = (uint32_t)cur_trio;
    cur_parents = family_list[(uintptr_t)(cur_trio >> 32)];
    if (cur_parents != last_parents) {
      // cur_child_ct initialized to maxint instead of 0 to prevent this from
      // triggering on the first family
      if (!cur_child_ct) {
        if (!is_discordant) {
	  // don't need to track previous family after all
          lookup_ptr = &(lookup_ptr[-3]);
	} else {
	  family_ct++;
	}
      } else if (cur_child_ct != 0xffffffffU) {
	// case_trio_ct += cur_child_ct;
        lookup_ptr[-(1 + (int32_t)cur_child_ct)] = cur_child_ct | (is_discordant << 31);
	family_ct++;
      }
      last_parents = cur_parents;
      uii = (uint32_t)cur_parents;
      ujj = (uint32_t)(cur_parents >> 32);
      if ((uii < unfiltered_sample_ct) && (ujj < unfiltered_sample_ct)) {
	umm = is_set(pheno_c, uii);
	is_discordant = (!poo_test) && is_set(pheno_nm, uii) && is_set(pheno_nm, ujj) && (umm ^ is_set(pheno_c, ujj));
	if (!is_discordant) {
	  *lookup_ptr++ = uii;
	  *lookup_ptr++ = ujj;
	} else {
	  discord_exists = 1;
	  // safe to reverse order of parents so that case parent comes first
	  if (umm) {
	    *lookup_ptr++ = uii;
	    *lookup_ptr++ = ujj;
	  } else {
	    *lookup_ptr++ = ujj;
	    *lookup_ptr++ = uii;
	  }
	  *lookup_ptr = 0x80000000U;
	}
	lookup_ptr++;
	cur_child_ct = 0;
	goto tdt_get_case_children;
      } else {
	cur_child_ct = 0xffffffffU;
      }
    } else if (cur_child_ct != 0xffffffffU) {
    tdt_get_case_children:
      if (is_set(pheno_c, ukk)) {
	cur_child_ct++;
	*lookup_ptr++ = ukk;
      }
    }
  }
  if (!cur_child_ct) {
    if (!is_discordant) {
      lookup_ptr = &(lookup_ptr[-3]);
    } else {
      family_ct++;
    }
  } else if (cur_child_ct != 0xffffffffU) {
    // case_trio_ct += cur_child_ct;
    lookup_ptr[-(1 + (int32_t)cur_child_ct)] = cur_child_ct | (is_discordant << 31);
    family_ct++;
  }
  if (lookup_ptr == trio_nuclear_lookup) {
    LOGERRPRINTF("Warning: Skipping --tdt%s since there are no trios with an affected child%s.\n", poo_test? " poo" : "", poo_test? "" : ", and no\ndiscordant parent pairs");
    goto tdt_ret_1;
  }
  bigstack_shrink_top(trio_nuclear_lookup, ((uintptr_t)(lookup_ptr - trio_nuclear_lookup)) * sizeof(int32_t));

  if (mtest_adjust) {
    if (bigstack_alloc_d(marker_ct, &orig_chisq)) {
      goto tdt_ret_NOMEM;
    }
  }
  if (bigstack_alloc_ul(unfiltered_sample_ctl2, &loadbuf) ||
      bigstack_alloc_ul(unfiltered_sample_ctp1l2, &workbuf)) {
    goto tdt_ret_NOMEM;
  }
  loadbuf[unfiltered_sample_ctl2 - 1] = 0;
  workbuf[unfiltered_sample_ctp1l2 - 1] = 0;
  hh_exists &= XMHH_EXISTS;
  // bugfix (11 Nov 2026): sample_exclude is an exclude mask, so is_include
  // must be 0; otherwise heterozygous haploid calls of males on chrX weren't
  // set to missing.
  if (alloc_raw_haploid_filters(unfiltered_sample_ct, hh_exists, 0, sample_exclude, sex_male, nullptr, &sample_male_include2)) {
    goto tdt_ret_NOMEM;
  }
  ulii = 2 * max_marker_allele_len + plink_maxsnp + MAX_ID_SLEN + 256;
  if (ulii > textbuf_blen) {
    if (bigstack_alloc_c(ulii, &textbuf)) {
      goto tdt_ret_NOMEM;
    }
    textbuf_blen = ulii;
  }
  if (poo_test) {
    retval = tdt_poo(threads, bedfile, bed_offset, outname, outname_end, output_min_p, unfiltered_marker_ct, marker_exclude, marker_ct, marker_ids, max_marker_id_len, plink_maxsnp, marker_allele_ptrs, max_marker_allele_len, marker_reverse, unfiltered_sample_ct, sex_male, sample_male_include2, trio_nuclear_lookup, family_ct, sample_ids, max_sample_id_len, chrom_info_ptr, hh_exists, fam_ip, loadbuf, workbuf, textbuf, textbuf_blen, orig_chisq, trio_error_lookup, trio_ct);
    if (retval) {
      goto tdt_ret_1;
    }
    if (mtest_adjust) {
      outname_end[4] = '\0';
      goto tdt_multcomp;
    }
    goto tdt_ret_1;
  }
  pct_thresh = marker_ct / 100;
  memcpy(outname_end, ".tdt", 5);
  if (fopen_checked(outname, "w", &outfile)) {
    goto tdt_ret_OPEN_FAIL;
  }
  snprintf(textbuf, textbuf_blen, " CHR %%%us           BP  A1  A2      T      U           OR ", plink_maxsnp);
  fprintf(outfile, textbuf, "SNP");
  if (display_ci) {
    uii = (uint32_t)((int32_t)(ci_size * (100 + EPSILON)));
    if (uii >= 10) {
      fprintf(outfile, "         L%u          U%u ", uii, uii);
    } else {
      fprintf(outfile, "          L%u           U%u ", uii, uii);
    }
  }
  if (!is_exact) {
    fputs("       CHISQ ", outfile);
  }
  fputs("           P ", outfile);
  if (discord_exists) {
    fputs("     A:U_PAR    CHISQ_PAR        P_PAR    CHISQ_COM        P_COM ", outfile);
  }
  if (putc_checked('\n', outfile)) {
    goto tdt_ret_WRITE_FAIL;
  }
  fputs("--tdt: 0%", stdout);
  fflush(stdout);
  for (chrom_fo_idx = 0; chrom_fo_idx < chrom_info_ptr->chrom_ct; chrom_fo_idx++) {
    chrom_idx = chrom_info_ptr->chrom_file_order[chrom_fo_idx];
    is_x = ((int32_t)chrom_idx == chrom_info_ptr->xymt_codes[X_OFFSET]);
    if ((IS_SET(chrom_info_ptr->haploid_mask, chrom_idx) && (!is_x)) || (((uint32_t)chrom_info_ptr->xymt_codes[MT_OFFSET]) == chrom_idx)) {
      continue;
    }
    chrom_end = chrom_info_ptr->chrom_fo_vidx_start[chrom_fo_idx + 1];
    uii = next_unset(marker_exclude, chrom_info_ptr->chrom_fo_vidx_start[chrom_fo_idx], chrom_end);
    if (uii == chrom_end) {
      continue;
    }
    wptr_start = width_force(4, textbuf, chrom_name_write(chrom_info_ptr, chrom_idx, textbuf));
    *wptr_start++ = ' ';
    if (uii != marker_uidx) {
      marker_uidx = uii;
      goto tdt_scan_seek;
    }
    while (1) {
      if (load_raw2(unfiltered_sample_ct4, unfiltered_sample_ctl2m1, final_mask, bedfile, loadbuf)) {
	goto tdt_ret_READ_FAIL;
      }
      if (IS_SET(marker_reverse, marker_uidx)) {
	reverse_loadbuf(unfiltered_sample_ct, (unsigned char*)loadbuf);
      }
      if (hh_exists && is_x) {
	hh_reset((unsigned char*)loadbuf, sample_male_include2, unfiltered_sample_ct);
      }
      // 1. iterate through all trios, setting Mendel errors to missing
      // 2. iterate through trio_nuclear_lookup:
      //    a. if either parent isn't genotyped, skip the family
      //    b. if parents are discordant, increment parenTDT counts
      //    c. if at least one het parent, iterate through genotyped children,
      //       incrementing regular TDT counts.
      // mendel_error_ct += erase_mendel_errors(unfiltered_sample_ct, loadbuf, workbuf, trio_error_lookup, trio_ct, multigen);
      erase_mendel_errors(unfiltered_sample_ct, loadbuf, workbuf, sex_male, trio_error_lookup, trio_ct, is_x, multigen);
      lookup_ptr = trio_nuclear_lookup;
      parentdt_acc = 0;
      parentdt_acc_ct = 0;
      parentdt_obs_ct1 = 0;
      parentdt_obs_ct2 = 0;
      parentdt_case_a2_excess1 = 0;
      parentdt_case_a2_excess2 = 0;
      tdt_obs_ct = 0;
      tdt_a1_trans_ct = 0;
      for (family_idx = 0; family_idx < family_ct; family_idx++) {
	uii = *lookup_ptr++;
	ujj = *lookup_ptr++;
	cur_child_ct = *lookup_ptr++;
        ulii = EXTRACT_2BIT_GENO(loadbuf, uii);
        uljj = EXTRACT_2BIT_GENO(loadbuf, ujj);
        ukk = ulii | (uljj << 2);
	if (cur_child_ct & 0x80000000U) {
          // discordant
	  cur_child_ct ^= 0x80000000U;
	  if ((0x22f2 >> ukk) & 1) {
	    // at least one missing parent, skip both parenTDT and regular TDT
	    lookup_ptr = &(lookup_ptr[cur_child_ct]);
	    continue;
	  }
	  parentdt_acc += parentdt_table[ukk];
	  if (++parentdt_acc_ct == 255) {
	    // accumulator about to overflow, unpack it
	    parentdt_obs_ct1 += (unsigned char)parentdt_acc;
	    parentdt_obs_ct2 += (unsigned char)(parentdt_acc >> 8);
	    parentdt_case_a2_excess1 += (unsigned char)(parentdt_acc >> 16);
	    parentdt_case_a2_excess2 += parentdt_acc >> 24;
	    parentdt_acc = 0;
	    parentdt_acc_ct = 0;
	  }
	  if (!cur_child_ct) {
	    continue;
	  }
	}
        if ((0x4d04 >> ukk) & 1) {
	  // 1+ het parents, no missing
          tdt_table_ptr = &(tdt_table[4 * (ulii ^ uljj)]);
          for (child_idx = 0; child_idx < cur_child_ct; child_idx++) {
            ukk = *lookup_ptr++;
	    umm = tdt_table_ptr[EXTRACT_2BIT_GENO(loadbuf, ukk)];
	    tdt_obs_ct += (uint16_t)umm;
            tdt_a1_trans_ct += umm >> 16;
	  }
	} else {
	  lookup_ptr = &(lookup_ptr[cur_child_ct]);
	}
      }
      if (is_exact) {
	pval = binom_2sided(tdt_a1_trans_ct, tdt_obs_ct, is_midp);
	if (mtest_adjust) {
	  orig_chisq[markers_done] = pval;
	}
      } else if (!tdt_obs_ct) {
	pval = -9;
	if (mtest_adjust) {
	  orig_chisq[markers_done] = -9;
	}
      } else {
	dxx = (double)(((int32_t)tdt_obs_ct) - 2 * ((int32_t)tdt_a1_trans_ct));
	chisq = dxx * dxx / ((double)((int32_t)tdt_obs_ct));
	if (mtest_adjust) {
	  orig_chisq[markers_done] = chisq;
	}
	pval = chiprob_p(chisq, 1);
      }
      if ((pfilter == 2.0) || ((pval <= pfilter) && (pval >= 0.0))) {
	wptr = fw_strcpy(plink_maxsnp, &(marker_ids[marker_uidx * max_marker_id_len]), wptr_start);
	wptr = memseta(wptr, 32, 3);
	wptr = uint32toa_w10x(marker_pos[marker_uidx], ' ', wptr);
	wptr = fw_strcpy(3, marker_allele_ptrs[2 * marker_uidx], wptr);
	*wptr++ = ' ';
	wptr = fw_strcpy(3, marker_allele_ptrs[2 * marker_uidx + 1], wptr);
	*wptr++ = ' ';
	wptr = uint32toa_w6x(tdt_a1_trans_ct, ' ', wptr);
	uii = tdt_obs_ct - tdt_a1_trans_ct; // untransmitted
	wptr = uint32toa_w6x(uii, ' ', wptr);
	if (uii) {
	  untransmitted_recip = 1.0 / ((double)((int32_t)uii));
	  dxx = (double)((int32_t)tdt_a1_trans_ct);
	  odds_ratio = dxx * untransmitted_recip;
	  wptr = dtoa_g_wxp4x(odds_ratio, 12, ' ', wptr);
	  if (display_ci && (!tdt_a1_trans_ct)) {
	    // OR is 0, so the CI is undefined
	    wptr = memcpya(wptr, "          NA           NA ", 26);
	  } else if (display_ci) {
	    odds_ratio = log(odds_ratio);
	    dxx = ci_zt * sqrt(1.0 / dxx + untransmitted_recip);
	    wptr = dtoa_g_wxp4x(exp(odds_ratio - dxx), 12, ' ', wptr);
	    wptr = dtoa_g_wxp4x(exp(odds_ratio + dxx), 12, ' ', wptr);
	  }
	} else {
	  wptr = memcpya(wptr, "          NA ", 13);
	  if (display_ci) {
	    wptr = memcpya(wptr, "          NA           NA ", 26);
	  }
	}
        if (is_exact) {
	  wptr = dtoa_g_wxp4x(MAXV(pval, output_min_p), 12, ' ', wptr);
	} else {
	  if (pval >= 0) {
	    wptr = dtoa_g_wxp4x(chisq, 12, ' ', wptr);
            wptr = dtoa_g_wxp4x(MAXV(pval, output_min_p), 12, ' ', wptr);
	  } else {
	    wptr = memcpya(wptr, "          NA           NA ", 26);
	  }
	}
	if (discord_exists) {
	  if (parentdt_acc_ct) {
	    parentdt_obs_ct1 += (unsigned char)parentdt_acc;
	    parentdt_obs_ct2 += (unsigned char)(parentdt_acc >> 8);
	    parentdt_case_a2_excess1 += (unsigned char)(parentdt_acc >> 16);
	    parentdt_case_a2_excess2 += parentdt_acc >> 24;
	  }
	  uii = parentdt_case_a2_excess1 + 2 * parentdt_case_a2_excess2;
	  ujj = parentdt_obs_ct1 + 2 * parentdt_obs_ct2;
	  wptr2 = uint32toa_x(uii, ':', wptr);
	  wptr2 = uint32toa(ujj - uii, wptr2);
          wptr = width_force(12, wptr, wptr2);
          *wptr++ = ' ';
	  // No exact test for now since we're dealing with a sum of step-1 and
	  // step-2 binomial distributions.  If anyone wants it, though, it can
	  // be implemented as follows:
	  // 1. Preallocate a size-O(n) buffer; it'll actually be useful here.
	  // 2. Compute actual (not just relative) likelihoods for both
	  //    component binomial distributions, and save them in the buffer.
	  //    Note futility thresholds.  (It may be worthwhile to cache the
	  //    most common distributions, especially since that also enables a
	  //    faster binom_2sided() variant.)
	  // 3. The likelihood of sum k is then
	  //      p1(k) * p2(0) + p1(k-2) * p2(1) + ... + p1(0) * p2(k/2)
	  //    if k is even, and
	  //      p1(k) * p2(0) + ... + p1(1) * p2((k-1)/2)
	  //    if k is odd.
	  //    These sums are unimodal, so evaluation should start from the
	  //    center and employ the usual early-termination logic to bring
	  //    complexity down to O(sqrt(n)).  (To check: is the distribution
	  //    of final likelihoods also unimodal?  Poisson binomial
	  //    distribution is still unimodal, but that's variable p, not
	  //    variable step size.)
	  //    Because there's no unknown scaling factor to worry about, we
	  //    can simply guess where the start of the other tail is and
	  //    examine adjacent likelihoods until we've verified where the
	  //    crossover point is.
	  //    Then, we can use a heuristic to decide between summing tail or
	  //    summing central likelihoods for determination of the final
	  //    p-value.  (Due to catastrophic cancellation, we should always
	  //    use the tail approach if our point likelihood is smaller than,
	  //    say, 10^{-6}.  But there are at least a few common cases, e.g.
	  //    pval=1, where the central approach is much better.)
	  //    General-case computational complexity is O(n), and the most
	  //    common cases are O(sqrt(n)).
	  if (!ujj) {
	    wptr = memcpya(wptr, "          NA           NA", 25);
	  } else {
	    dxx = (double)(((int32_t)ujj) - 2 * ((int32_t)uii));
	    chisq = dxx * dxx / ((double)((intptr_t)((uintptr_t)(ujj + 2 * parentdt_obs_ct2))));
	    wptr = dtoa_g_wxp4x(chisq, 12, ' ', wptr);
	    dxx = chiprob_p(chisq, 1);
	    wptr = dtoa_g_wxp4(MAXV(dxx, output_min_p), 12, wptr);
	  }
	  *wptr++ = ' ';
	  uii += tdt_a1_trans_ct;
	  ujj += tdt_obs_ct;
	  if (!ujj) {
	    wptr = memcpya(wptr, "          NA           NA", 25);
	  } else {
	    // okay, these casting choices, which are only relevant if there
	    // are close to a billion samples, are silly, but may as well make
	    // them consistent with each other.
            dxx = (double)((intptr_t)((uintptr_t)ujj) - 2 * ((intptr_t)((uintptr_t)uii)));
	    chisq = dxx * dxx / ((double)((intptr_t)(((uintptr_t)ujj) + 2 * parentdt_obs_ct2)));
	    wptr = dtoa_g_wxp4x(chisq, 12, ' ', wptr);
	    dxx = chiprob_p(chisq, 1);
	    wptr = dtoa_g_wxp4(MAXV(dxx, output_min_p), 12, wptr);
	  }
	}
	wptr = memcpya(wptr, " \n", 2);
        if (fwrite_checked(textbuf, wptr - textbuf, outfile)) {
	  goto tdt_ret_WRITE_FAIL;
	}
      }

      if (++markers_done >= pct_thresh) {
        if (pct > 10) {
	  putc_unlocked('\b', stdout);
	}
	pct = (markers_done * 100LLU) / marker_ct;
        if (pct < 100) {
	  printf("\b\b%" PRIuPTR "%%", pct);
          fflush(stdout);
          pct_thresh = ((++pct) * ((uint64_t)marker_ct)) / 100;
	}
      }
      if (++marker_uidx == chrom_end) {
	break;
      }
      if (IS_SET(marker_exclude, marker_uidx)) {
        marker_uidx = next_unset_ul(marker_exclude, marker_uidx, chrom_end);
      tdt_scan_seek:
	if (fseeko(bedfile, bed_offset + ((uint64_t)marker_uidx) * unfiltered_sample_ct4, SEEK_SET)) {
	  goto tdt_ret_READ_FAIL;
	}
	if (marker_uidx == chrom_end) {
	  break;
	}
      }
    }
  }
  putc_unlocked('\r', stdout);
  LOGPRINTF("--tdt: Report written to %s .\n", outname);
  if (fclose_null(&outfile)) {
    goto tdt_ret_WRITE_FAIL;
  }
  if (fam_ip->tdt_modifier & TDT_MPERM) {
    retval = tdt_mperm(threads, bedfile, bed_offset, outname, outname_end, pfilter, unfiltered_marker_ct, marker_exclude, marker_ct, marker_ids, max_marker_id_len, plink_maxsnp, marker_reverse, unfiltered_sample_ct, sex_male, sample_male_include2, hh_exists, chrom_info_ptr, trio_nuclear_lookup, family_ct, trio_error_lookup, trio_ct, multigen, fam_ip->tdt_modifier, fam_ip->tdt_mperm_val, mperm_save);
    if (retval) {
      goto tdt_ret_1;
    }
    outname_end[4] = '\0';
  }
  if (mtest_adjust) {
  tdt_multcomp:
    ulii = BITCT_TO_WORDCT(unfiltered_marker_ct);
    if (bigstack_alloc_ui(marker_ct, &marker_idx_to_uidx) ||
        bigstack_alloc_ul(ulii, &marker_exclude_tmp)) {
      goto tdt_ret_NOMEM;
    }
    // need a custom marker_exclude that's set at Y/haploid/MT
    memcpy(marker_exclude_tmp, marker_exclude, ulii * sizeof(intptr_t));
    for (chrom_fo_idx = 0; chrom_fo_idx < chrom_info_ptr->chrom_ct; chrom_fo_idx++) {
      chrom_idx = chrom_info_ptr->chrom_file_order[chrom_fo_idx];
      if ((is_set(chrom_info_ptr->haploid_mask, chrom_idx) && ((int32_t)chrom_idx != chrom_info_ptr->xymt_codes[X_OFFSET])) || ((int32_t)chrom_idx == chrom_info_ptr->xymt_codes[MT_OFFSET])) {
	uii = chrom_info_ptr->chrom_fo_vidx_start[chrom_fo_idx];
	fill_bits(uii, chrom_info_ptr->chrom_fo_vidx_start[chrom_fo_idx + 1] - uii, marker_exclude_tmp);
      }
    }
    fill_idx_to_uidx(marker_exclude_tmp, unfiltered_marker_ct, marker_ct, marker_idx_to_uidx);
    retval = multcomp(outname, outname_end, marker_idx_to_uidx, marker_ct, marker_ids, max_marker_id_len, plink_maxsnp, chrom_info_ptr, is_exact? nullptr : orig_chisq, pfilter, output_min_p, mtest_adjust, 0, adjust_lambda, nullptr, is_exact? orig_chisq : nullptr);
    if (retval) {
      goto tdt_ret_1;
    }
  }
  while (0) {
  tdt_ret_NOMEM:
    retval = RET_NOMEM;
    break;
  tdt_ret_OPEN_FAIL:
    retval = RET_OPEN_FAIL;
    break;
  tdt_ret_READ_FAIL:
    retval = RET_READ_FAIL;
    break;
  tdt_ret_WRITE_FAIL:
    retval = RET_WRITE_FAIL;
    break;
  }
 tdt_ret_1:
  bigstack_reset(bigstack_mark);
  fclose_cond(outfile);
  return retval;
}

int32_t get_sibship_info(uintptr_t unfiltered_sample_ct, uintptr_t* sample_exclude, uintptr_t sample_ct, uintptr_t* pheno_nm, uintptr_t* founder_info, char* sample_ids, uintptr_t max_sample_id_len, uintptr_t max_fid_len, char* paternal_ids, uintptr_t max_paternal_id_len, char* maternal_ids, uintptr_t max_maternal_id_len, uint64_t* family_list, uint64_t* trio_list, uint32_t family_ct, uintptr_t trio_ct, uint32_t test_type, uintptr_t** size_one_sibships_ptr, uintptr_t** lm_eligible_ptr, uintptr_t** lm_within2_founder_ptr, uint32_t** fs_starts_ptr, uint32_t** fss_contents_ptr, uint32_t** sample_lm_to_fss_idx_ptr, uint32_t* fs_ct_ptr, uint32_t* lm_ct_ptr, uint32_t* singleton_ct_ptr) {
  // On top of get_trios_and_families()'s return values, we need the following
  // information for the main dfam() and qfam() loops:
  // 1. sample idx -> family/sibship idx array
  // 2. fs_starts[]/fs_contents[] arrays describing family/sibship idx ->
  //    sample idxs mapping.
  // We may as well sort size-1 sibships/singleton founders to the end; this
  // lets us get away with a smaller fs_starts[] array and a faster loop.
  // There is also some qfam-specific initialization here (e.g. a divorcee with
  // children from two different spouses may be excluded from the linear
  // model).  test_type is zero for dfam and nonzero for qfam.

  // It's probably appropriate to split this into two functions in the future,
  // one for dfam and one for qfam; the differences make this difficult to
  // maintain.
  unsigned char* bigstack_end_mark = g_bigstack_end;
  uintptr_t unfiltered_sample_ctl = BITCT_TO_WORDCT(unfiltered_sample_ct);
  uintptr_t sample_ctl = BITCT_TO_WORDCT(sample_ct);
  uintptr_t max_merged_id_len = max_fid_len + max_paternal_id_len + max_maternal_id_len + sizeof(int32_t);
  uintptr_t trio_idx = 0;
  uintptr_t* tmp_within2_founder = nullptr;
  uintptr_t* lm_within2_founder = nullptr;
  uintptr_t* lm_eligible = nullptr;
  uint32_t is_within2 = (test_type == QFAM_WITHIN2);
  uint32_t family_idx = 0;
  uint32_t fssc_idx = 0;
  int32_t retval = 0;
  char* merged_ids;
  char* bufptr;
  char* bufptr2;
  char* bufptr3;
  uintptr_t* not_in_family;
  uintptr_t* ulptr;
  uintptr_t* ulptr2;
  uint32_t* sample_uidx_to_idx;
  uint32_t* sample_to_fss_idx;
  uint32_t* sample_lm_to_fss_idx;
  uint32_t* fs_starts;
  uint32_t* fss_contents;
  unsigned char* bigstack_end_mark2;
  uintptr_t cur_sample_ct;
  uintptr_t sample_uidx;
  uintptr_t sample_idx;
  uintptr_t ulii;
  uint64_t ullii;
  uint32_t slen;
  uint32_t uii;
  uint32_t ujj;
  uint32_t ukk;
  uint32_t umm;
  if (test_type) {
    if (is_within2) {
      if (bigstack_alloc_ul(sample_ctl, &lm_within2_founder)) {
	goto get_sibship_info_ret_NOMEM;
      }
    }
    if (bigstack_alloc_ul(sample_ctl, &lm_eligible)) {
      goto get_sibship_info_ret_NOMEM;
    }
  }
  if (test_type) {
    // shrink later
    if (bigstack_alloc_ui(sample_ct + 2 * family_ct, &fss_contents)) {
      goto get_sibship_info_ret_NOMEM;
    }
    // this is the equivalent of PLINK 1.07's family pointers
    if (bigstack_end_alloc_ui(sample_ct, &sample_to_fss_idx)) {
      goto get_sibship_info_ret_NOMEM;
    }
  } else {
    if (bigstack_alloc_ui(sample_ct, &sample_to_fss_idx)) {
      goto get_sibship_info_ret_NOMEM;
    }
    // shrink later
    if (bigstack_alloc_ui(sample_ct + 2 * family_ct, &fss_contents)) {
      goto get_sibship_info_ret_NOMEM;
    }
  }
  bigstack_end_mark2 = g_bigstack_end;

  if (bigstack_end_alloc_ul(unfiltered_sample_ctl, &not_in_family) ||

      // Temporary bitfields used to track which parents are (i) part of
      // multiple families, and (ii) not a child in any of them.  To ensure
      // results are not dependent on the order of samples in the dataset, we
      // now exclude these parents from the QFAM permutation.  (todo: compute
      // an average in this case instead?)
      // ulptr = is a double-parent
      // ulptr2 = is a child
      bigstack_end_alloc_ui(unfiltered_sample_ct, &sample_uidx_to_idx) ||
      bigstack_end_calloc_ul(unfiltered_sample_ctl, &ulptr) ||
      bigstack_end_calloc_ul(unfiltered_sample_ctl, &ulptr2)) {
    goto get_sibship_info_ret_NOMEM;
  }
  if (is_within2) {
    if (bigstack_end_calloc_ul(unfiltered_sample_ctl, &tmp_within2_founder)) {
      goto get_sibship_info_ret_NOMEM;
    }
  }

  bitarr_invert_copy(sample_exclude, unfiltered_sample_ct, not_in_family);
  fill_uint_one(sample_ct, sample_to_fss_idx);
  fill_uidx_to_idx(sample_exclude, unfiltered_sample_ct, sample_ct, sample_uidx_to_idx);
  if (family_ct) {
    // iterate over all parents
    while (1) {
      ullii = family_list[family_idx];
      // uii, ukk = unfiltered idxs of father, mother respectively
      // ujj, umm = filtered idxs
      uii = (uint32_t)ullii;
      ujj = sample_uidx_to_idx[uii];
      fss_contents[fssc_idx++] = ujj;
      ukk = (uint32_t)(ullii >> 32);
      umm = sample_uidx_to_idx[ukk];
      if (is_within2) {
	if (is_set(pheno_nm, uii) && is_set(pheno_nm, ukk)) {
	  set_bit(uii, tmp_within2_founder);
	  set_bit(ukk, tmp_within2_founder);
	}
      }
      if (is_set(not_in_family, uii)) {
	if (sample_to_fss_idx[ujj] == 0xffffffffU) {
	  // missing father
	  sample_to_fss_idx[ujj] = family_idx;
	}
	clear_bit(uii, not_in_family);
      } else {
	set_bit(uii, ulptr);
      }
      fss_contents[fssc_idx++] = umm;
      if (is_set(not_in_family, ukk)) {
	if (sample_to_fss_idx[umm] == 0xffffffffU) {
	  // missing mother
	  sample_to_fss_idx[umm] = family_idx;
	}
	clear_bit(ukk, not_in_family);
      } else {
	set_bit(ukk, ulptr);
      }

      ullii = trio_list[trio_idx];
      // do-while since there's at least one trio for each set of parents
      do {
	uii = (uint32_t)ullii;
	ujj = sample_uidx_to_idx[uii];
	fss_contents[fssc_idx++] = ujj;
	sample_to_fss_idx[ujj] = family_idx;
	set_bit(uii, ulptr2);
	if (++trio_idx == trio_ct) {
	  goto get_sibship_info_first_pass_done;
	}
	ullii = trio_list[trio_idx];
      } while ((uint32_t)(ullii >> 32) == family_idx);
      family_idx++;
    }
  }
 get_sibship_info_first_pass_done:
  bitvec_andnot(ulptr2, unfiltered_sample_ctl, not_in_family);
  if (test_type) {
    bitvec_andnot(ulptr2, unfiltered_sample_ctl, ulptr);
  } else {
    bitarr_invert_copy(ulptr2, unfiltered_sample_ct, ulptr);
  }
  // qfam: ulptr = double-parents who aren't also a child of two parents in
  //               immediate dataset
  // dfam: ulptr = everyone who isn't a child of two parents in immediate
  //               dataset

  if (is_within2) {
    bitvec_andnot(ulptr, unfiltered_sample_ctl, tmp_within2_founder);
    bitvec_and(founder_info, unfiltered_sample_ctl, tmp_within2_founder);
    // now this only consists of founder parents who (i) aren't in multiple
    // families, and (ii) have a different phenotype from their partner.
    copy_bitarr_subset_excl(tmp_within2_founder, sample_exclude, unfiltered_sample_ct, sample_ct, lm_within2_founder);
  }
  if (test_type) {
    bitvec_andnot_reversed_args(pheno_nm, unfiltered_sample_ctl, ulptr);
    if (test_type == QFAM_WITHIN1) {
      bitvec_andnot(founder_info, unfiltered_sample_ctl, ulptr);
    }
    copy_bitarr_subset_excl(ulptr, sample_exclude, unfiltered_sample_ct, sample_ct, lm_eligible);
    bitvec_andnot_copy(not_in_family, founder_info, unfiltered_sample_ctl, ulptr);
  } else {
    bitvec_and(pheno_nm, unfiltered_sample_ctl, ulptr);
    bitvec_andnot(founder_info, unfiltered_sample_ctl, ulptr);
  }
  bigstack_end_reset(ulptr);

  // qfam: not a parent or child in a trio, not a founder
  // dfam: not a child in a trio, not a founder; parent ok

  cur_sample_ct = popcount_longs(ulptr, unfiltered_sample_ctl);
  // sibship members are written in addition to the family entries, and may
  // not be in not_in_family (e.g. DFAM sibs that are also parents)
  bigstack_shrink_top(fss_contents, (fssc_idx + popcount_longs(not_in_family, unfiltered_sample_ctl) + cur_sample_ct) * sizeof(int32_t));

  if (bigstack_alloc_ui(1 + family_ct + (cur_sample_ct / 2), &fs_starts)) {
    goto get_sibship_info_ret_NOMEM;
  }
  family_idx = 0;
  if (trio_ct) {
    fs_starts[0] = 0;
    ulii = 0; // first trio_idx in family
    for (trio_idx = 1; trio_idx < trio_ct; trio_idx++) {
      uii = (uint32_t)(trio_list[trio_idx] >> 32);
      if (uii > family_idx) {
	family_idx++;
	fs_starts[family_idx] = fs_starts[family_idx - 1] + 2 + trio_idx - ulii;
        ulii = trio_idx;
      }
    }
    family_idx++;
  }
  if (cur_sample_ct > 1) {
    // identify size-2+ sibships
    if (bigstack_end_alloc_c(max_merged_id_len * cur_sample_ct, &merged_ids)) {
      goto get_sibship_info_ret_NOMEM;
    }
    for (sample_uidx = 0, sample_idx = 0; sample_idx < cur_sample_ct; sample_uidx++, sample_idx++) {
      next_set_ul_unsafe_ck(ulptr, &sample_uidx);
      bufptr = &(sample_ids[sample_uidx * max_sample_id_len]);
      bufptr2 = (char*)memchr(bufptr, '\t', max_sample_id_len);
      bufptr3 = memcpya(&(merged_ids[sample_idx * max_merged_id_len]), bufptr, 1 + ((uintptr_t)(bufptr2 - bufptr)));
      bufptr3 = strcpyax(bufptr3, &(paternal_ids[sample_uidx * max_paternal_id_len]), '\t');
      bufptr3 = strcpyax(bufptr3, &(maternal_ids[sample_uidx * max_maternal_id_len]), '\0');
      memcpy(bufptr3, &sample_uidx, sizeof(int32_t)); // assumes little-endian
    }
    qsort(merged_ids, cur_sample_ct, max_merged_id_len, strcmp_casted);
    bufptr = merged_ids;
    for (sample_idx = 1; sample_idx < cur_sample_ct; sample_idx++) {
      slen = strlen(bufptr) + 1;
      bufptr2 = &(merged_ids[sample_idx * max_merged_id_len]);
      if (!memcmp(bufptr, bufptr2, slen)) {
        fs_starts[family_idx] = fssc_idx;
	// Packed straight after a variable-length string, so not aligned.
	memcpy(&uii, &(bufptr[slen]), sizeof(uint32_t));
	clear_bit(uii, not_in_family);
	ujj = sample_uidx_to_idx[uii];
        fss_contents[fssc_idx++] = ujj;
        sample_to_fss_idx[ujj] = family_idx;
	do {
	  memcpy(&uii, &(bufptr2[slen]), sizeof(uint32_t));
	  clear_bit(uii, not_in_family);
	  ujj = sample_uidx_to_idx[uii];
          sample_to_fss_idx[ujj] = family_idx;
          fss_contents[fssc_idx++] = ujj;
	  if (++sample_idx == cur_sample_ct) {
	    family_idx++;
	    goto get_sibship_info_second_pass_done;
	  }
	  bufptr2 = &(merged_ids[sample_idx * max_merged_id_len]);
	} while (!memcmp(bufptr, bufptr2, slen));
	family_idx++;
      }
      bufptr = bufptr2;
    }
  }
 get_sibship_info_second_pass_done:
  *fs_ct_ptr = family_idx;
  fs_starts[family_idx] = fssc_idx;
  bigstack_shrink_top(fs_starts, (family_idx + 1) * sizeof(int32_t));
  if (test_type) {
    // for qfam, save singletons, and collapse sample_to_fss_idx to
    // sample_lm_to_fss_idx
    ulii = popcount_longs(not_in_family, unfiltered_sample_ctl);
    for (sample_uidx = 0, sample_idx = 0; sample_idx < ulii; sample_uidx++, sample_idx++) {
      next_set_ul_unsafe_ck(not_in_family, &sample_uidx);
      ujj = sample_uidx_to_idx[sample_uidx];
      fss_contents[fssc_idx++] = ujj;
      sample_to_fss_idx[ujj] = family_idx + sample_idx;
    }
    *singleton_ct_ptr = ulii;
    bigstack_end_reset(bigstack_end_mark2);
    ulii = popcount_longs(lm_eligible, sample_ctl);
    if (bigstack_alloc_ui(ulii, &sample_lm_to_fss_idx)) {
      goto get_sibship_info_ret_NOMEM;
    }
    for (sample_uidx = 0, sample_idx = 0; sample_idx < ulii; sample_uidx++, sample_idx++) {
      next_set_ul_unsafe_ck(lm_eligible, &sample_uidx);
      sample_lm_to_fss_idx[sample_idx] = sample_to_fss_idx[sample_uidx];
    }
    *lm_eligible_ptr = lm_eligible;
    *lm_within2_founder_ptr = lm_within2_founder;
    *sample_lm_to_fss_idx_ptr = sample_lm_to_fss_idx;
    *lm_ct_ptr = ulii;
  } else {
    // bugfix: for DFAM, we also need to prevent size-1 sibships from being
    // included in the unrelated cluster
    if (bigstack_alloc_ul(unfiltered_sample_ctl, size_one_sibships_ptr)) {
      goto get_sibship_info_ret_NOMEM;
    }
    memcpy(*size_one_sibships_ptr, not_in_family, unfiltered_sample_ctl * sizeof(intptr_t));
    bitvec_and(ulptr, unfiltered_sample_ctl, *size_one_sibships_ptr);

    // return sample_to_fss_idx in place of sample_lm_to_fss_idx
    *sample_lm_to_fss_idx_ptr = sample_to_fss_idx;
  }
  *fs_starts_ptr = fs_starts;
  *fss_contents_ptr = fss_contents;

  while (0) {
  get_sibship_info_ret_NOMEM:
    retval = RET_NOMEM;
    break;
  }
  bigstack_end_reset(bigstack_end_mark);
  return retval;
}

// multithread globals
static double* g_maxt_thread_results;
static double* g_mperm_save_all;

static uintptr_t* g_loadbuf;
static uintptr_t* g_lm_eligible;
static uintptr_t* g_lm_within2_founder;
static uintptr_t* g_qfam_flip;
static uintptr_t* g_nm_fss;
static uintptr_t* g_nm_lm;
static uintptr_t* g_nm_lm_all;
static uint32_t* g_qfam_permute;
static uint32_t* g_permute_edit;
static uint32_t* g_perm_2success_ct;
static uint32_t* g_perm_attempt_ct;
static uint32_t* g_fs_starts;
static uint32_t* g_fss_contents;
static uint32_t* g_sample_lm_to_fss_idx;
static unsigned char* g_perm_adapt_stop;
static uint32_t g_adapt_m_table[MODEL_BLOCKSIZE];
static double* g_orig_stat;
static double* g_pheno_d2;
static double* g_qfam_pheno_raw;
static double* g_qfam_pheno_buf;
static double* g_qfam_b;
static double* g_qfam_w;
static double* g_beta_sum;
static double* g_beta_ssq;
static uint32_t* g_beta_fail_cts;
static uintptr_t g_cur_perm_ct;
static uintptr_t g_qfam_sample_ct;
static double g_qt_sum_all;
static double g_qt_ssq_all;
static uint32_t g_test_type;
static uint32_t g_xfam_thread_ct;
static uint32_t g_fs_ct;
static uint32_t g_singleton_ct;
static uint32_t g_lm_ct;
static uint32_t g_family_ct;
static uint32_t g_block_size;
static uint32_t g_perms_done;
static uint32_t g_first_adapt_check;
static double g_adaptive_intercept;
static double g_adaptive_slope;
static double g_aperm_alpha;
static double g_adaptive_ci_zt;

// --tdt max(T) permutation test.
//
// Each replicate flips a fair coin for every nuclear family, and if it comes
// up heads, every transmission in that family is swapped with the
// corresponding untransmitted allele.  This is valid under the null
// hypothesis of no association even in the presence of linkage, it keeps
// siblings' transmissions together, and since a family's coin is shared by
// all variants, LD is preserved, so the max(T) correction is appropriate.
// For the parenTDT, a second independent coin per family swaps the case and
// control parents' labels.
//
// A flip negates the family's contribution to (# of untransmitted A1 -
// # of transmitted A1) (respectively, the corresponding parenTDT sum), and
// the denominators of all three statistics don't change.  So, letting S be
// the observed sum, the permuted sum is S - 2 * [sum of flipped families'
// contributions].  The latter is computed 8 families at a time, with a
// 256-entry table of partial sums.

static const uint32_t* g_tdt_lookup;
static uintptr_t* g_tdt_loadbuf;
static unsigned char* g_tdt_flipa;
static unsigned char* g_tdt_flipp;
static int32_t* g_tdt_fam_vals;
static int32_t* g_tdt_accs;
static double* g_tdt_pmemo;
static uint32_t* g_tdt_pmemo_stamps;
static uint32_t* g_tdt_stamp_cts;
static uintptr_t g_tdt_loadbuf_wct;
static uintptr_t g_tdt_pmemo_size;
static uint32_t g_tdt_family_ct;
static uint32_t g_tdt_chunk_ct;
static uint32_t g_tdt_perm_mode;
static uint32_t g_tdt_midp;
static uint32_t g_tdt_thread_ct;
static uint32_t g_tdt_block_start;

#define TDT_PMODE_CHISQ 0
#define TDT_PMODE_EXACT 1
#define TDT_PMODE_PAR 2
#define TDT_PMODE_COM 3

void tdt_flip_sums(const int32_t* fam_vals, const unsigned char* flips, uint32_t chunk_ct, uintptr_t perm_ct, int32_t* acc) {
  // acc[p] := sum of fam_vals[] entries for families flipped in permutation p
  int32_t table[256];
  const int32_t* cur_vals;
  const unsigned char* cur_flips;
  uintptr_t perm_idx;
  uint32_t chunk_idx;
  uint32_t uii;
  fill_int_zero(perm_ct, acc);
  for (chunk_idx = 0; chunk_idx < chunk_ct; chunk_idx++) {
    cur_vals = &(fam_vals[chunk_idx * 8]);
    if (!(cur_vals[0] | cur_vals[1] | cur_vals[2] | cur_vals[3] | cur_vals[4] | cur_vals[5] | cur_vals[6] | cur_vals[7])) {
      continue;
    }
    table[0] = 0;
    for (uii = 1; uii < 256; uii++) {
      table[uii] = table[uii & (uii - 1)] + cur_vals[__builtin_ctz(uii)];
    }
    cur_flips = &(flips[chunk_idx * perm_ct]);
    for (perm_idx = 0; perm_idx < perm_ct; perm_idx++) {
      acc[perm_idx] += table[cur_flips[perm_idx]];
    }
  }
}

static inline double tdt_exact_pval(uint32_t abs_sum, uint32_t obs_ct, uint32_t midp, double* memo, uint32_t* stamps, uint32_t stamp) {
  // abs_sum = |obs_ct - 2 * [A1 transmission count]|, so the smaller of the
  // two transmission counts is (obs_ct - abs_sum) / 2.
  const uint32_t min_ct = (obs_ct - abs_sum) / 2;
  if (stamps[min_ct] != stamp) {
    stamps[min_ct] = stamp;
    memo[min_ct] = binom_2sided(min_ct, obs_ct, midp);
  }
  return memo[min_ct];
}

THREAD_RET_TYPE tdt_maxt_thread(void* arg) {
  uintptr_t tidx = (uintptr_t)arg;
  const uintptr_t perm_ct = g_perm_vec_ct;
  const uintptr_t perm_ctcl = round_up_pow2(perm_ct, CACHELINE_INT32);
  const uintptr_t perm_ctcl8m = round_up_pow2(perm_ct, CACHELINE_DBL);
  const uintptr_t loadbuf_wct = g_tdt_loadbuf_wct;
  const uint32_t thread_ct = g_tdt_thread_ct;
  const uint32_t family_ct = g_tdt_family_ct;
  const uint32_t chunk_ct = g_tdt_chunk_ct;
  const uint32_t perm_mode = g_tdt_perm_mode;
  const uint32_t midp = g_tdt_midp;
  const uint32_t need_tdt = (perm_mode != TDT_PMODE_PAR);
  const uint32_t need_par = (perm_mode >= TDT_PMODE_PAR);
  const unsigned char* flipa = g_tdt_flipa;
  const unsigned char* flipp = g_tdt_flipp;
  int32_t* deltas = &(g_tdt_fam_vals[tidx * 16 * ((uintptr_t)chunk_ct)]);
  int32_t* par_vals = &(deltas[8 * ((uintptr_t)chunk_ct)]);
  int32_t* acc_tdt = &(g_tdt_accs[tidx * 2 * perm_ctcl]);
  int32_t* acc_par = &(acc_tdt[perm_ctcl]);
  double* maxt_results = &(g_maxt_thread_results[tidx * perm_ctcl8m]);
  double* pmemo = nullptr;
  uint32_t* pmemo_stamps = nullptr;
  double* orig_stat = g_orig_stat;
  uint32_t* perm_2success_ct = g_perm_2success_ct;
  double* msa_ptr = nullptr;
  const uint32_t* lookup_ptr;
  const uint32_t* tdt_table_ptr;
  uintptr_t* loadbuf_ptr;
  uintptr_t perm_idx;
  double stat;
  double denom_recip;
  uint32_t marker_bidx;
  uint32_t marker_bceil;
  uint32_t marker_idx;
  uint32_t family_idx;
  uint32_t cur_child_ct;
  uint32_t child_idx;
  uint32_t paternal_geno;
  uint32_t maternal_geno;
  uint32_t parent_idx;
  uint32_t entry;
  uint32_t tdt_obs_ct;
  uint32_t par_denom;
  uint32_t denom;
  uint32_t orig_abs_sum;
  uint32_t cur_abs_sum;
  uint32_t success_2incr;
  uint32_t stamp;
  int32_t tdt_sum;
  int32_t par_sum;
  int32_t cur_sum;
  int32_t family_delta;
  if (perm_mode == TDT_PMODE_EXACT) {
    pmemo = &(g_tdt_pmemo[tidx * g_tdt_pmemo_size]);
    pmemo_stamps = &(g_tdt_pmemo_stamps[tidx * g_tdt_pmemo_size]);
  }
  while (1) {
    marker_bidx = (((uint64_t)tidx) * g_block_size) / thread_ct;
    marker_bceil = (((uint64_t)tidx + 1) * g_block_size) / thread_ct;
    for (; marker_bidx < marker_bceil; marker_bidx++) {
      marker_idx = g_tdt_block_start + marker_bidx;
      loadbuf_ptr = &(g_tdt_loadbuf[marker_bidx * loadbuf_wct]);
      if (g_mperm_save_all) {
	msa_ptr = &(g_mperm_save_all[marker_idx * perm_ct]);
      }
      // Same counting logic as the main tdt() loop, but each family's
      // contribution is saved.
      fill_int_zero(16 * ((uintptr_t)chunk_ct), deltas);
      tdt_obs_ct = 0;
      tdt_sum = 0;
      par_denom = 0;
      par_sum = 0;
      lookup_ptr = g_tdt_lookup;
      for (family_idx = 0; family_idx < family_ct; family_idx++) {
	paternal_geno = EXTRACT_2BIT_GENO(loadbuf_ptr, lookup_ptr[0]);
	maternal_geno = EXTRACT_2BIT_GENO(loadbuf_ptr, lookup_ptr[1]);
	cur_child_ct = lookup_ptr[2];
	lookup_ptr = &(lookup_ptr[3]);
	parent_idx = paternal_geno | (maternal_geno << 2);
	if (cur_child_ct & 0x80000000U) {
	  // discordant parents, case parent first
	  cur_child_ct ^= 0x80000000U;
	  if ((0x22f2 >> parent_idx) & 1) {
	    lookup_ptr = &(lookup_ptr[cur_child_ct]);
	    continue;
	  }
	  entry = g_parentdt_table[parent_idx];
	  // contribution to (obs1 + 2 * obs2) - 2 * (excess1 + 2 * excess2)
	  family_delta = (int32_t)((entry & 1) + ((entry >> 7) & 2)) - (int32_t)(((entry >> 15) & 2) + ((entry >> 22) & 4));
	  par_vals[family_idx] = family_delta;
	  par_sum += family_delta;
	  par_denom += (entry & 1) + ((entry >> 6) & 4);
	  if (!cur_child_ct) {
	    continue;
	  }
	}
	if ((0x4d04 >> parent_idx) & 1) {
	  tdt_table_ptr = &(g_tdt_table[4 * (paternal_geno ^ maternal_geno)]);
	  family_delta = 0;
	  for (child_idx = 0; child_idx < cur_child_ct; child_idx++) {
	    entry = tdt_table_ptr[EXTRACT_2BIT_GENO(loadbuf_ptr, lookup_ptr[child_idx])];
	    tdt_obs_ct += (uint16_t)entry;
	    family_delta += (int32_t)((uint16_t)entry) - (int32_t)(2 * (entry >> 16));
	  }
	  deltas[family_idx] = family_delta;
	  tdt_sum += family_delta;
	}
	lookup_ptr = &(lookup_ptr[cur_child_ct]);
      }
      if (perm_mode <= TDT_PMODE_EXACT) {
	cur_sum = tdt_sum;
	denom = tdt_obs_ct;
      } else if (perm_mode == TDT_PMODE_PAR) {
	cur_sum = par_sum;
	denom = par_denom;
      } else {
	cur_sum = tdt_sum + par_sum;
	denom = tdt_obs_ct + par_denom;
      }
      if (!denom) {
	orig_stat[marker_idx] = -9;
	if (msa_ptr) {
	  for (perm_idx = 0; perm_idx < perm_ct; perm_idx++) {
	    *msa_ptr++ = -9;
	  }
	}
	continue;
      }
      orig_abs_sum = abs(cur_sum);
      denom_recip = 1.0 / ((double)denom);
      stamp = 0;
      if (perm_mode == TDT_PMODE_EXACT) {
	stamp = ++g_tdt_stamp_cts[tidx];
	orig_stat[marker_idx] = tdt_exact_pval(orig_abs_sum, denom, midp, pmemo, pmemo_stamps, stamp);
      } else {
	orig_stat[marker_idx] = ((double)orig_abs_sum) * ((double)orig_abs_sum) * denom_recip;
      }
      if (need_tdt) {
	tdt_flip_sums(deltas, flipa, chunk_ct, perm_ct, acc_tdt);
      }
      if (need_par) {
	tdt_flip_sums(par_vals, flipp, chunk_ct, perm_ct, acc_par);
      }
      success_2incr = 0;
      for (perm_idx = 0; perm_idx < perm_ct; perm_idx++) {
	if (perm_mode <= TDT_PMODE_EXACT) {
	  cur_sum = tdt_sum - 2 * acc_tdt[perm_idx];
	} else if (perm_mode == TDT_PMODE_PAR) {
	  cur_sum = par_sum - 2 * acc_par[perm_idx];
	} else {
	  cur_sum = tdt_sum + par_sum - 2 * (acc_tdt[perm_idx] + acc_par[perm_idx]);
	}
	cur_abs_sum = abs(cur_sum);
	// The denominator is the same in every permutation, so EMP1 can be
	// determined exactly from the integer sums.
	if (cur_abs_sum > orig_abs_sum) {
	  success_2incr += 2;
	} else if (cur_abs_sum == orig_abs_sum) {
	  success_2incr++;
	}
	if (perm_mode == TDT_PMODE_EXACT) {
	  stat = tdt_exact_pval(cur_abs_sum, denom, midp, pmemo, pmemo_stamps, stamp);
	  if (maxt_results[perm_idx] > stat) {
	    maxt_results[perm_idx] = stat;
	  }
	} else {
	  stat = ((double)cur_abs_sum) * ((double)cur_abs_sum) * denom_recip;
	  if (maxt_results[perm_idx] < stat) {
	    maxt_results[perm_idx] = stat;
	  }
	}
	if (msa_ptr) {
	  *msa_ptr++ = stat;
	}
      }
      perm_2success_ct[marker_idx] += success_2incr;
    }
    if ((!tidx) || g_is_last_thread_block) {
      THREAD_RETURN;
    }
    THREAD_BLOCK_FINISH(tidx);
  }
}

static int32_t tdt_mperm(pthread_t* threads, FILE* bedfile, uintptr_t bed_offset, char* outname, char* outname_end, double pfilter, uintptr_t unfiltered_marker_ct, uintptr_t* marker_exclude, uintptr_t marker_ct, char* marker_ids, uintptr_t max_marker_id_len, uint32_t plink_maxsnp, uintptr_t* marker_reverse, uintptr_t unfiltered_sample_ct, uintptr_t* sex_male, uintptr_t* sample_male_include2, uint32_t hh_exists, Chrom_info* chrom_info_ptr, const uint32_t* trio_nuclear_lookup, uint32_t family_ct, uint32_t* trio_error_lookup, uintptr_t trio_ct, uint32_t multigen, uint32_t tdt_modifier, uint32_t mperm_val, uint32_t mperm_save) {
  // Variants and families are the same as in the main tdt() report: X is
  // included, while Y, MT, and other haploid chromosomes are skipped.
  unsigned char* bigstack_mark = g_bigstack_base;
  FILE* outfile = nullptr;
  FILE* outfile_msa = nullptr;
  const uintptr_t unfiltered_marker_ctl = BITCT_TO_WORDCT(unfiltered_marker_ct);
  const uintptr_t unfiltered_sample_ct4 = (unfiltered_sample_ct + 3) / 4;
  const uintptr_t unfiltered_sample_ctl2 = QUATERCT_TO_WORDCT(unfiltered_sample_ct);
  const uintptr_t unfiltered_sample_ctp1l2 = 1 + (unfiltered_sample_ct / BITCT2);
  const uintptr_t final_mask = get_final_mask(unfiltered_sample_ct);
  const uint32_t unfiltered_sample_ctl2m1 = (unfiltered_sample_ct - 1) / BITCT2;
  const uint32_t chunk_ct = (family_ct + 7) / 8;
  const uint32_t perm_count = tdt_modifier & TDT_PERM_COUNT;
  const uint32_t perms_total = mperm_val;
  uint32_t perm_mode = TDT_PMODE_CHISQ;
  uint32_t thread_ct = MINV(g_thread_ct, MODEL_BLOCKSIZE);
  uint32_t perms_done = 0;
  uint32_t pct = 0;
  int32_t retval = 0;
  const char* stat_name;
  uintptr_t* marker_exclude_tdt;
  uintptr_t* loadbuf_raw;
  uintptr_t* workbuf;
  double* orig_stat;
  double* maxt_extreme_stat;
  double* dptr;
  unsigned char* bigstack_mark2;
  unsigned char* flip_write;
  const uint32_t* lookup_ptr;
  char* wptr_start;
  char* wptr;
  uintptr_t marker_uidx;
  uintptr_t marker_idx;
  uintptr_t perm_vec_ct;
  uintptr_t perm_vec_ctcl;
  uintptr_t perm_vec_ctcl8m;
  uintptr_t bytes_per_perm;
  uintptr_t bytes_avail;
  uintptr_t perm_idx;
  uintptr_t ulii;
  double pval;
  double dxx;
  double dyy;
  uint32_t chrom_fo_idx;
  uint32_t chrom_idx;
  uint32_t chrom_end;
  uint32_t is_x;
  uint32_t block_size;
  uint32_t is_last_block;
  uint32_t family_idx;
  uint32_t max_tdt_obs_ct;
  uint32_t flip_ct;
  uint32_t flip_idx;
  uint32_t rand_word;
  uint32_t uii;
  uint32_t ujj;
  uint32_t x_ct;
  // (family, root family) pairs for discordant-parent families sharing a
  // parent with a lower-indexed one; see below
  uint32_t* par_links = nullptr;
  uint32_t par_link_ct = 0;
  if (tdt_modifier & TDT_PARENPERM1) {
    perm_mode = TDT_PMODE_PAR;
    stat_name = "   CHISQ_PAR";
  } else if (tdt_modifier & TDT_PARENPERM2) {
    perm_mode = TDT_PMODE_COM;
    stat_name = "   CHISQ_COM";
  } else if (tdt_modifier & TDT_EXACT) {
    perm_mode = TDT_PMODE_EXACT;
    stat_name = "           P";
  } else {
    stat_name = "   CHISQ_TDT";
  }
  // each child contributes at most 2 transmissions
  max_tdt_obs_ct = 0;
  lookup_ptr = trio_nuclear_lookup;
  for (family_idx = 0; family_idx < family_ct; family_idx++) {
    uii = lookup_ptr[2] & 0x7fffffff;
    max_tdt_obs_ct += 2 * uii;
    lookup_ptr = &(lookup_ptr[3 + uii]);
  }
  g_tdt_lookup = trio_nuclear_lookup;
  g_tdt_family_ct = family_ct;
  g_tdt_chunk_ct = chunk_ct;
  g_tdt_perm_mode = perm_mode;
  g_tdt_midp = (tdt_modifier & TDT_MIDP)? 1 : 0;
  g_tdt_loadbuf_wct = unfiltered_sample_ctl2;
  g_tdt_pmemo_size = round_up_pow2(max_tdt_obs_ct / 2 + 1, CACHELINE_DBL);
  g_mperm_save_all = nullptr;
  if (bigstack_alloc_ul(unfiltered_marker_ctl, &marker_exclude_tdt)) {
    goto tdt_mperm_ret_NOMEM;
  }
  memcpy(marker_exclude_tdt, marker_exclude, unfiltered_marker_ctl * sizeof(intptr_t));
  // The parenTDT permutation swaps the case and control parents' labels,
  // which is only valid when their genotypes are exchangeable under the null
  // hypothesis.  That isn't true on chrX, where fathers are hemizygous, so
  // chrX is excluded from the parentdt1/parentdt2 permutation test.
  // (Flipping transmissions is still valid there, since only mothers can be
  // heterozygous.)
  x_ct = 0;
  for (chrom_fo_idx = 0; chrom_fo_idx < chrom_info_ptr->chrom_ct; chrom_fo_idx++) {
    chrom_idx = chrom_info_ptr->chrom_file_order[chrom_fo_idx];
    is_x = ((int32_t)chrom_idx == chrom_info_ptr->xymt_codes[X_OFFSET]);
    if ((is_set(chrom_info_ptr->haploid_mask, chrom_idx) && (!is_x)) || ((int32_t)chrom_idx == chrom_info_ptr->xymt_codes[MT_OFFSET]) || (is_x && (perm_mode >= TDT_PMODE_PAR))) {
      uii = chrom_info_ptr->chrom_fo_vidx_start[chrom_fo_idx];
      ujj = chrom_info_ptr->chrom_fo_vidx_start[chrom_fo_idx + 1];
      if (is_x) {
	x_ct = (ujj - uii) - popcount_bit_idx(marker_exclude_tdt, uii, ujj);
      }
      fill_bits(uii, ujj - uii, marker_exclude_tdt);
    }
  }
  marker_ct = unfiltered_marker_ct - popcount_longs(marker_exclude_tdt, unfiltered_marker_ctl);
  if (x_ct) {
    LOGPRINTF("--tdt %s: Excluding %u chrX variant%s from the permutation test\n(swapping fathers' and mothers' phenotypes isn't valid there).\n", (perm_mode == TDT_PMODE_PAR)? "parentdt1" : "parentdt2", x_ct, (x_ct == 1)? "" : "s");
  }
  if (!marker_ct) {
    logerrprint("Warning: Skipping --tdt permutation test since no variants remain.\n");
    goto tdt_mperm_ret_1;
  }
  if (thread_ct > marker_ct) {
    thread_ct = marker_ct;
  }
  g_tdt_thread_ct = thread_ct;
  if (bigstack_alloc_d(marker_ct, &orig_stat) ||
      bigstack_calloc_ui(marker_ct, &g_perm_2success_ct) ||
      bigstack_alloc_d(perms_total, &maxt_extreme_stat) ||
      bigstack_alloc_ul(unfiltered_sample_ctl2, &loadbuf_raw) ||
      bigstack_alloc_ul(unfiltered_sample_ctp1l2, &workbuf) ||
      bigstack_alloc_ul(MODEL_BLOCKSIZE * unfiltered_sample_ctl2, &g_tdt_loadbuf) ||
      bigstack_alloc_i(16 * ((uintptr_t)chunk_ct) * thread_ct, &g_tdt_fam_vals) ||
      bigstack_calloc_ui(thread_ct, &g_tdt_stamp_cts)) {
    goto tdt_mperm_ret_NOMEM;
  }
  if (perm_mode == TDT_PMODE_EXACT) {
    if (bigstack_alloc_d(g_tdt_pmemo_size * thread_ct, &g_tdt_pmemo) ||
        bigstack_calloc_ui(g_tdt_pmemo_size * thread_ct, &g_tdt_pmemo_stamps)) {
      goto tdt_mperm_ret_NOMEM;
    }
  }
  if (perm_mode >= TDT_PMODE_PAR) {
    // A parent can belong to several nuclear families with discordant
    // parents (e.g. an affected father with two unaffected partners).
    // Swapping the parental labels independently in each would give that
    // parent conflicting labels, so the families connected by shared parents
    // are swapped together: each such family copies the coin flip of the
    // lowest-indexed family in its component.  (Families sharing no parent
    // are unaffected, so the random stream is the same as before.)
    uint32_t* family_root;
    uint32_t* parent_owner;
    if (bigstack_alloc_ui(family_ct, &family_root) ||
        bigstack_alloc_ui(unfiltered_sample_ct, &parent_owner)) {
      goto tdt_mperm_ret_NOMEM;
    }
    fill_uint_one(unfiltered_sample_ct, parent_owner);
    lookup_ptr = trio_nuclear_lookup;
    for (family_idx = 0; family_idx < family_ct; family_idx++) {
      family_root[family_idx] = family_idx;
      uii = lookup_ptr[2];
      if (uii & 0x80000000U) {
        for (ujj = 0; ujj < 2; ujj++) {
          const uint32_t parent_idx = lookup_ptr[ujj];
          const uint32_t owner = parent_owner[parent_idx];
          if (owner == 0xffffffffU) {
            parent_owner[parent_idx] = family_idx;
            continue;
          }
          // union, keeping the lower root
          uint32_t root1 = owner;
          while (family_root[root1] != root1) {
            root1 = family_root[root1];
          }
          uint32_t root2 = family_idx;
          while (family_root[root2] != root2) {
            root2 = family_root[root2];
          }
          if (root1 < root2) {
            family_root[root2] = root1;
          } else {
            family_root[root1] = root2;
          }
        }
      }
      lookup_ptr = &(lookup_ptr[3 + (uii & 0x7fffffff)]);
    }
    // Every root is lower than the families pointing to it, so one ascending
    // pass resolves each family to its final root.
    for (family_idx = 0; family_idx < family_ct; family_idx++) {
      uii = family_root[family_root[family_idx]];
      family_root[family_idx] = uii;
      par_link_ct += (uii != family_idx);
    }
    bigstack_reset(parent_owner);
    if (par_link_ct) {
      if (bigstack_alloc_ui(2 * par_link_ct, &par_links)) {
        goto tdt_mperm_ret_NOMEM;
      }
      ujj = 0;
      for (family_idx = 0; family_idx < family_ct; family_idx++) {
        uii = family_root[family_idx];
        if (uii != family_idx) {
          par_links[ujj++] = family_idx;
          par_links[ujj++] = uii;
        }
      }
      LOGPRINTF("--tdt %s: %u famil%s share%s a parent with another discordant-parent family;\nparental labels are swapped jointly within each connected group.\n", (perm_mode == TDT_PMODE_PAR)? "parentdt1" : "parentdt2", par_link_ct, (par_link_ct == 1)? "y" : "ies", (par_link_ct == 1)? "s" : "");
    }
  }
  g_orig_stat = orig_stat;
  loadbuf_raw[unfiltered_sample_ctl2 - 1] = 0;
  workbuf[unfiltered_sample_ctp1l2 - 1] = 0;
  if (perm_mode == TDT_PMODE_EXACT) {
    for (perm_idx = 0; perm_idx < perms_total; perm_idx++) {
      maxt_extreme_stat[perm_idx] = 1;
    }
  } else {
    fill_double_zero(perms_total, maxt_extreme_stat);
  }
  if (mperm_save & MPERM_DUMP_ALL) {
    memcpy(outname_end, ".mperm.dump.all", 16);
    if (fopen_checked(outname, "w", &outfile_msa)) {
      goto tdt_mperm_ret_OPEN_FAIL;
    }
    LOGPRINTFWW("Dumping all permutation %svalues to %s .\n", (perm_mode == TDT_PMODE_EXACT)? "p-" : "chi-square ", outname);
  }

  // Size permutation batches to fit in the remaining workspace, so that
  // usually only one pass is needed.  (The coin flips are drawn in
  // permutation order, so results don't depend on the batch size or thread
  // count.)
  flip_ct = (perm_mode == TDT_PMODE_COM)? 2 : 1;
  bytes_per_perm = chunk_ct * flip_ct + thread_ct * (2 * sizeof(int32_t) + sizeof(double));
  if (mperm_save & MPERM_DUMP_ALL) {
    bytes_per_perm += marker_ct * sizeof(double);
  }
  ulii = 4 * CACHELINE + thread_ct * 2 * CACHELINE;
  bytes_avail = bigstack_left();
  if (bytes_avail <= ulii + bytes_per_perm) {
    goto tdt_mperm_ret_NOMEM;
  }
  perm_vec_ct = (bytes_avail - ulii) / bytes_per_perm;
  if (perm_vec_ct > perms_total) {
    perm_vec_ct = perms_total;
  }

  fputs("0%", stdout);
  fflush(stdout);
  do {
    bigstack_mark2 = g_bigstack_base;
    if (perm_vec_ct > perms_total - perms_done) {
      perm_vec_ct = perms_total - perms_done;
    }
    g_perm_vec_ct = perm_vec_ct;
    perm_vec_ctcl = round_up_pow2(perm_vec_ct, CACHELINE_INT32);
    perm_vec_ctcl8m = round_up_pow2(perm_vec_ct, CACHELINE_DBL);
    // parentdt1 only uses g_tdt_flipp, so g_tdt_flipa isn't allocated there
    // (flip_ct must count exactly the arrays allocated here).
    g_tdt_flipa = nullptr;
    g_tdt_flipp = nullptr;
    if (((perm_mode != TDT_PMODE_PAR) && bigstack_alloc_uc(chunk_ct * perm_vec_ct, &g_tdt_flipa)) ||
        ((perm_mode >= TDT_PMODE_PAR) && bigstack_alloc_uc(chunk_ct * perm_vec_ct, &g_tdt_flipp)) ||
        bigstack_alloc_i(thread_ct * 2 * perm_vec_ctcl, &g_tdt_accs) ||
        bigstack_alloc_d(thread_ct * perm_vec_ctcl8m, &g_maxt_thread_results)) {
      goto tdt_mperm_ret_NOMEM;
    }
    if (mperm_save & MPERM_DUMP_ALL) {
      if (bigstack_alloc_d(marker_ct * perm_vec_ct, &g_mperm_save_all)) {
	goto tdt_mperm_ret_NOMEM;
      }
    }
    // chunk-major layout, so that tdt_flip_sums() scans each chunk's flips
    // sequentially; but the random words are consumed in permutation order.
    for (perm_idx = 0; perm_idx < perm_vec_ct; perm_idx++) {
      for (flip_idx = 0; flip_idx < flip_ct; flip_idx++) {
	if ((perm_mode == TDT_PMODE_PAR) || flip_idx) {
	  flip_write = &(g_tdt_flipp[perm_idx]);
	} else {
	  flip_write = &(g_tdt_flipa[perm_idx]);
	}
	rand_word = 0;
	for (uii = 0; uii < chunk_ct; uii++) {
	  if (!(uii % 4)) {
	    rand_word = sfmt_genrand_uint32(&g_sfmt);
	  }
	  flip_write[uii * perm_vec_ct] = (unsigned char)rand_word;
	  rand_word >>= 8;
	}
      }
      for (uii = 0; uii < par_link_ct; uii++) {
	// copy the root family's flip
	const uint32_t cur_fam = par_links[2 * uii];
	const uint32_t root_fam = par_links[2 * uii + 1];
	const uint32_t root_bit = (g_tdt_flipp[(root_fam / 8) * perm_vec_ct + perm_idx] >> (root_fam % 8)) & 1;
	unsigned char* cur_flip_ptr = &(g_tdt_flipp[(cur_fam / 8) * perm_vec_ct + perm_idx]);
	*cur_flip_ptr = (*cur_flip_ptr & (~(1U << (cur_fam % 8)))) | (root_bit << (cur_fam % 8));
      }
    }
    dyy = (perm_mode == TDT_PMODE_EXACT)? 1.0 : 0.0;
    for (ulii = 0; ulii < thread_ct * perm_vec_ctcl8m; ulii++) {
      g_maxt_thread_results[ulii] = dyy;
    }

    marker_uidx = next_unset_unsafe(marker_exclude_tdt, 0);
    if (fseeko(bedfile, bed_offset + ((uint64_t)marker_uidx) * unfiltered_sample_ct4, SEEK_SET)) {
      goto tdt_mperm_ret_READ_FAIL;
    }
    chrom_end = 0;
    is_x = 0;
    marker_idx = 0;
    do {
      block_size = 0;
      do {
	if (marker_uidx >= chrom_end) {
	  chrom_fo_idx = get_variant_chrom_fo_idx(chrom_info_ptr, marker_uidx);
	  chrom_end = chrom_info_ptr->chrom_fo_vidx_start[chrom_fo_idx + 1];
	  is_x = ((int32_t)chrom_info_ptr->chrom_file_order[chrom_fo_idx] == chrom_info_ptr->xymt_codes[X_OFFSET]);
	}
	if (load_raw2(unfiltered_sample_ct4, unfiltered_sample_ctl2m1, final_mask, bedfile, loadbuf_raw)) {
	  goto tdt_mperm_ret_READ_FAIL;
	}
	if (IS_SET(marker_reverse, marker_uidx)) {
	  reverse_loadbuf(unfiltered_sample_ct, (unsigned char*)loadbuf_raw);
	}
	if (hh_exists && is_x) {
	  hh_reset((unsigned char*)loadbuf_raw, sample_male_include2, unfiltered_sample_ct);
	}
	erase_mendel_errors(unfiltered_sample_ct, loadbuf_raw, workbuf, sex_male, trio_error_lookup, trio_ct, is_x, multigen);
	memcpy(&(g_tdt_loadbuf[block_size * unfiltered_sample_ctl2]), loadbuf_raw, unfiltered_sample_ctl2 * sizeof(intptr_t));
	block_size++;
	if (marker_idx + block_size == marker_ct) {
	  break;
	}
	marker_uidx++;
	if (IS_SET(marker_exclude_tdt, marker_uidx)) {
	  marker_uidx = next_unset_ul_unsafe(marker_exclude_tdt, marker_uidx);
	  if (fseeko(bedfile, bed_offset + ((uint64_t)marker_uidx) * unfiltered_sample_ct4, SEEK_SET)) {
	    goto tdt_mperm_ret_READ_FAIL;
	  }
	}
      } while (block_size < MODEL_BLOCKSIZE);
      g_block_size = block_size;
      g_tdt_block_start = marker_idx;
      is_last_block = (marker_idx + block_size == marker_ct);
      if (spawn_threads2(threads, &tdt_maxt_thread, thread_ct, is_last_block)) {
	goto tdt_mperm_ret_THREAD_CREATE_FAIL;
      }
      ulii = 0;
      tdt_maxt_thread((void*)ulii);
      join_threads2(threads, thread_ct, is_last_block);
      marker_idx += block_size;
    } while (marker_idx < marker_ct);

    for (uii = 0; uii < thread_ct; uii++) {
      dptr = &(g_maxt_thread_results[uii * perm_vec_ctcl8m]);
      for (perm_idx = 0; perm_idx < perm_vec_ct; perm_idx++) {
	dxx = dptr[perm_idx];
	if (perm_mode == TDT_PMODE_EXACT) {
	  if (dxx < maxt_extreme_stat[perms_done + perm_idx]) {
	    maxt_extreme_stat[perms_done + perm_idx] = dxx;
	  }
	} else if (dxx > maxt_extreme_stat[perms_done + perm_idx]) {
	  maxt_extreme_stat[perms_done + perm_idx] = dxx;
	}
      }
    }
    if (outfile_msa) {
      if ((!perms_done) && mperm_dump_write_line(outfile_msa, orig_stat, marker_ct, 1, 0)) {
	goto tdt_mperm_ret_WRITE_FAIL;
      }
      for (perm_idx = 0; perm_idx < perm_vec_ct; perm_idx++) {
	if (mperm_dump_write_line(outfile_msa, &(g_mperm_save_all[perm_idx]), marker_ct, perm_vec_ct, perms_done + perm_idx + 1)) {
	  goto tdt_mperm_ret_WRITE_FAIL;
	}
      }
      g_mperm_save_all = nullptr;
    }
    perms_done += perm_vec_ct;
    bigstack_reset(bigstack_mark2);
    if (perms_done < perms_total) {
      if (pct >= 10) {
	putc_unlocked('\b', stdout);
      }
      pct = (perms_done * 100LLU) / perms_total;
      printf("\b\b%u%%", pct);
      fflush(stdout);
    }
  } while (perms_done < perms_total);
  if (pct >= 10) {
    putc_unlocked('\b', stdout);
  }
  fputs("\b\b", stdout);
  LOGPRINTF("--tdt: %u max(T) permutation%s complete.\n", perms_total, (perms_total == 1)? "" : "s");
  if (outfile_msa && fclose_null(&outfile_msa)) {
    goto tdt_mperm_ret_WRITE_FAIL;
  }

  if (mperm_save & MPERM_DUMP_BEST) {
    memcpy(outname_end, ".mperm.dump.best", 17);
    LOGPRINTFWW("Dumping best permutation %svalues to %s .\n", (perm_mode == TDT_PMODE_EXACT)? "p-" : "chi-square ", outname);
    if (fopen_checked(outname, "w", &outfile)) {
      goto tdt_mperm_ret_OPEN_FAIL;
    }
    dxx = (perm_mode == TDT_PMODE_EXACT)? 1.0 : 0.0;
    for (marker_idx = 0; marker_idx < marker_ct; marker_idx++) {
      dyy = orig_stat[marker_idx];
      if (dyy < 0) {
	continue;
      }
      if ((perm_mode == TDT_PMODE_EXACT)? (dyy < dxx) : (dyy > dxx)) {
	dxx = dyy;
      }
    }
    memcpy(g_textbuf, "0 ", 2);
    wptr = dtoa_gx(dxx, '\n', &(g_textbuf[2]));
    if (fwrite_checked(g_textbuf, (uintptr_t)(wptr - g_textbuf), outfile)) {
      goto tdt_mperm_ret_WRITE_FAIL;
    }
    for (perm_idx = 0; perm_idx < perms_total; perm_idx++) {
      wptr = uint32toa_x(perm_idx + 1, ' ', g_textbuf);
      wptr = dtoa_gx(maxt_extreme_stat[perm_idx], '\n', wptr);
      if (fwrite_checked(g_textbuf, (uintptr_t)(wptr - g_textbuf), outfile)) {
	goto tdt_mperm_ret_WRITE_FAIL;
      }
    }
    if (fclose_null(&outfile)) {
      goto tdt_mperm_ret_WRITE_FAIL;
    }
  }

  memcpy(outname_end, ".tdt.mperm", 11);
  if (fopen_checked(outname, "w", &outfile)) {
    goto tdt_mperm_ret_OPEN_FAIL;
  }
  snprintf(g_textbuf, TEXTBUF_SIZE, " CHR %%%us %s         EMP1         EMP2 \n", plink_maxsnp, stat_name);
  fprintf(outfile, g_textbuf, "SNP");
#ifdef __cplusplus
  std::sort(maxt_extreme_stat, &(maxt_extreme_stat[perms_total]));
#else
  qsort(maxt_extreme_stat, perms_total, sizeof(double), double_cmp);
#endif
  dyy = 1.0 / ((double)((int32_t)perms_total + 1));
  dxx = 0.5 * dyy;
  marker_uidx = next_unset_unsafe(marker_exclude_tdt, 0);
  chrom_end = 0;
  wptr_start = nullptr;
  for (marker_idx = 0; marker_idx < marker_ct; marker_idx++, marker_uidx++) {
    next_unset_ul_unsafe_ck(marker_exclude_tdt, &marker_uidx);
    if (marker_uidx >= chrom_end) {
      chrom_fo_idx = get_variant_chrom_fo_idx(chrom_info_ptr, marker_uidx);
      chrom_end = chrom_info_ptr->chrom_fo_vidx_start[chrom_fo_idx + 1];
      wptr_start = width_force(4, g_textbuf, chrom_name_write(chrom_info_ptr, chrom_info_ptr->chrom_file_order[chrom_fo_idx], g_textbuf));
      *wptr_start++ = ' ';
    }
    pval = ((double)(g_perm_2success_ct[marker_idx] + 2)) * dxx;
    if (orig_stat[marker_idx] < 0) {
      if (pfilter != 2.0) {
	continue;
      }
    } else if (pval > pfilter) {
      continue;
    }
    wptr = fw_strcpy(plink_maxsnp, &(marker_ids[marker_uidx * max_marker_id_len]), wptr_start);
    *wptr++ = ' ';
    if (orig_stat[marker_idx] < 0) {
      wptr = memcpya(wptr, "          NA           NA           NA", 38);
    } else {
      wptr = dtoa_g_wxp4x(orig_stat[marker_idx], 12, ' ', wptr);
      if (!perm_count) {
	wptr = dtoa_g_wxp4x(pval, 12, ' ', wptr);
      } else {
	wptr = dtoa_g_wxp4x(((double)g_perm_2success_ct[marker_idx]) * 0.5, 12, ' ', wptr);
      }
      if (perm_mode == TDT_PMODE_EXACT) {
	uii = doublearr_leq_ct(maxt_extreme_stat, perms_total, orig_stat[marker_idx] * (1.0 + EPSILON));
      } else {
	uii = perms_total - doublearr_greater_than(maxt_extreme_stat, perms_total, orig_stat[marker_idx] - EPSILON);
      }
      if (!perm_count) {
	wptr = dtoa_g_wxp4(((double)(uii + 1)) * dyy, 12, wptr);
      } else {
	wptr = dtoa_g_wxp4((double)uii, 12, wptr);
      }
    }
    wptr = memcpya(wptr, " \n", 2);
    if (fwrite_checked(g_textbuf, (uintptr_t)(wptr - g_textbuf), outfile)) {
      goto tdt_mperm_ret_WRITE_FAIL;
    }
  }
  if (fclose_null(&outfile)) {
    goto tdt_mperm_ret_WRITE_FAIL;
  }
  LOGPRINTFWW("--tdt: Permutation test report written to %s .\n", outname);
  while (0) {
  tdt_mperm_ret_NOMEM:
    retval = RET_NOMEM;
    break;
  tdt_mperm_ret_OPEN_FAIL:
    retval = RET_OPEN_FAIL;
    break;
  tdt_mperm_ret_READ_FAIL:
    retval = RET_READ_FAIL;
    break;
  tdt_mperm_ret_WRITE_FAIL:
    retval = RET_WRITE_FAIL;
    break;
  tdt_mperm_ret_THREAD_CREATE_FAIL:
    retval = RET_THREAD_CREATE_FAIL;
    break;
  }
 tdt_mperm_ret_1:
  g_mperm_save_all = nullptr;
  fclose_cond(outfile);
  fclose_cond(outfile_msa);
  bigstack_reset(bigstack_mark);
  return retval;
}

// note that 4 is encoded as 0 since they're treated the same.
// tried encoding this in a single 32-bit integer, but that appears to be
// slower.
const uint8_t dfam_allele_ct_table[] =
{0, 0, 3, 0,
 0, 0, 0, 0,
 3, 0, 2, 1,
 0, 0, 1, 0};

void dfam_sibship_calc(uint32_t cur_case_ct, uint32_t case_hom_a1_ct, uint32_t case_het_ct, uint32_t cur_ctrl_ct, uint32_t ctrl_hom_a1_ct, uint32_t ctrl_het_ct, uint32_t* total_a1_count_ptr, double* numer_ptr, double* denom_ptr, double* total_expected_ptr) {
  if (!cur_ctrl_ct) {
    return;
  }
  uint32_t hom_a1_ct = case_hom_a1_ct + ctrl_hom_a1_ct;
  uint32_t het_ct = case_het_ct + ctrl_het_ct;
  uint32_t total_ct = cur_case_ct + cur_ctrl_ct;
  uint32_t case_a1_ct = 2 * case_hom_a1_ct + case_het_ct;
  *total_a1_count_ptr += case_a1_ct;
  if (((!hom_a1_ct) && (!het_ct)) || (het_ct == total_ct) || (hom_a1_ct == total_ct)) {
    *total_expected_ptr += (double)((int32_t)case_a1_ct);
    return;
  }
  double hom_a1_ctd = (double)((int32_t)hom_a1_ct);
  double het_ctd = (double)((int32_t)het_ct);
  double case_ctd = (double)((int32_t)cur_case_ct);
  double ctrl_ctd = (double)((int32_t)cur_ctrl_ct);
  double total_ctd = (double)((int32_t)total_ct);
  double total_ct_recip = 1.0 / total_ctd;
  double case_proportion = case_ctd * total_ct_recip;
  double case_expected_hom_a1 = case_proportion * hom_a1_ctd;
  double case_expected_het = case_proportion * het_ctd;
  double case_ctrl_div_xxxm1 = case_proportion * ctrl_ctd / (total_ctd * (total_ctd - 1));
  double case_var_hom_a1 = case_ctrl_div_xxxm1 * hom_a1_ctd * (total_ctd - hom_a1_ctd);
  double case_var_het = case_ctrl_div_xxxm1 * het_ctd * (total_ctd - het_ctd);
  double case_neg_covar = case_ctrl_div_xxxm1 * hom_a1_ctd * het_ctd;
  double case_expected_a1_ct = 2 * case_expected_hom_a1 + case_expected_het;
  double case_var_a1_ct = 4 * (case_var_hom_a1 - case_neg_covar) + case_var_het;
  *numer_ptr += (double)((int32_t)case_a1_ct) - case_expected_a1_ct;
  *denom_ptr += case_var_a1_ct;
  *total_expected_ptr += case_expected_a1_ct;
}

// --dfam permutation test.
//
// As in PLINK 1.07, each replicate
// * flips a fair coin for every nuclear family with at least one affected
//   child; at variants where both parents are genotyped and at least one is
//   heterozygous, heads swaps every affected child's transmitted and
//   untransmitted alleles (the children's true phenotypes are used here),
//   and
// * shuffles the affected/unaffected labels within each cluster that is
//   analyzed with the sibship or unrelated-cluster statistic: every nuclear
//   family with both affected and unaffected children (used at variants
//   where its parents aren't informative), every sibship with both, and
//   every cluster of unrelateds with both.
// Both are shared by all variants in the replicate.  (PLINK 1.07's
// transmission permutation ignored the children's genotypes, giving every
// affected child in a family the same coin-flip transmissions, and never
// transmitting one allele from each of two heterozygous parents.)
//
// A flip negates the family's contribution to twice the numerator and doesn't
// change the denominator, so that part is handled as in tdt_mperm().  The
// shuffled labels are stored as one bitvector per cluster (each cluster
// starts on a word boundary); the per-cluster expected value and variance are
// recomputed from case counts within each genotype class.

typedef struct {
  uint32_t word_start;
  uint32_t word_ct;
  uint32_t case_ct;
  uint32_t geno_ct;
  uint32_t hom_a1_ct;
  uint32_t het_ct;
  uint32_t is_unrelated;
} Dfam_cluster_info;

static uintptr_t* g_dfam_loadbuf;
static const uint32_t* g_dfam_iter;
static const uintptr_t* g_dfam_pheno;
static const uint32_t* g_dfam_cluster_members;
static const uint32_t* g_dfam_cluster_starts;
static const uint32_t* g_dfam_cluster_word_starts;
static const uint32_t* g_dfam_cluster_case_cts;
static const uintptr_t* g_dfam_orig_case_words;
static uintptr_t* g_dfam_case_perms;
static unsigned char* g_dfam_flips;
static int32_t* g_dfam_fam_vals;
static int32_t* g_dfam_accs;
static uintptr_t* g_dfam_masks;
static Dfam_cluster_info* g_dfam_active;
static unsigned char* g_dfam_fallback;
static double* g_dfam_perm_orig;
static const uint32_t* g_dfam_marker_idxs;
static uintptr_t g_dfam_loadbuf_wct;
static uint32_t g_dfam_tdt_fam_ct;
static uint32_t g_dfam_all_case_ct;
static uint32_t g_dfam_mixed_ct;
static uint32_t g_dfam_cluster_ct;
static uint32_t g_dfam_unrelated_cluster_ct;
static uint32_t g_dfam_total_cw;
static uint32_t g_dfam_thread_ct;
static uint32_t g_dfam_perms_done;
static uint32_t g_dfam_is_adaptive;

static inline void dfam_cluster_add(const Dfam_cluster_info* cip, const uintptr_t* case_words, const uintptr_t* hom_a1_mask, const uintptr_t* het_mask, const uintptr_t* missing_mask, double* numer_ptr, double* denom_ptr) {
  // Same formulas as dfam_sibship_calc() and the unrelated-cluster code in
  // dfam(), for the given set of cases.
  const uint32_t word_start = cip->word_start;
  const uint32_t word_end = word_start + cip->word_ct;
  uint32_t case_missing_ct = 0;
  uint32_t case_hom_a1_ct = 0;
  uint32_t case_het_ct = 0;
  uint32_t widx;
  for (widx = word_start; widx < word_end; widx++) {
    const uintptr_t cur_word = case_words[widx];
    case_missing_ct += popcount_long(cur_word & missing_mask[widx]);
    case_hom_a1_ct += popcount_long(cur_word & hom_a1_mask[widx]);
    case_het_ct += popcount_long(cur_word & het_mask[widx]);
  }
  const uint32_t cur_case_ct = cip->case_ct - case_missing_ct;
  const uint32_t geno_ct = cip->geno_ct;
  const uint32_t cur_ctrl_ct = geno_ct - cur_case_ct;
  if ((!cur_case_ct) || (!cur_ctrl_ct)) {
    return;
  }
  const double total_ctd = (double)((int32_t)geno_ct);
  const double case_proportion = ((double)((int32_t)cur_case_ct)) / total_ctd;
  const double ctrl_ctd = (double)((int32_t)cur_ctrl_ct);
  const double hom_a1_ctd = (double)((int32_t)cip->hom_a1_ct);
  const double het_ctd = (double)((int32_t)cip->het_ct);
  const double case_a1_ctd = (double)((int32_t)(2 * case_hom_a1_ct + case_het_ct));
  double case_expected_a1_ct;
  double case_var_a1_ct;
  if (!cip->is_unrelated) {
    const double case_ctrl_div_xxxm1 = case_proportion * ctrl_ctd / (total_ctd * (total_ctd - 1));
    const double case_var_hom_a1 = case_ctrl_div_xxxm1 * hom_a1_ctd * (total_ctd - hom_a1_ctd);
    const double case_var_het = case_ctrl_div_xxxm1 * het_ctd * (total_ctd - het_ctd);
    const double case_neg_covar = case_ctrl_div_xxxm1 * hom_a1_ctd * het_ctd;
    case_expected_a1_ct = 2 * case_proportion * hom_a1_ctd + case_proportion * het_ctd;
    case_var_a1_ct = 4 * (case_var_hom_a1 - case_neg_covar) + case_var_het;
  } else {
    const double a1_ctd = 2 * hom_a1_ctd + het_ctd;
    case_expected_a1_ct = case_proportion * a1_ctd;
    case_var_a1_ct = case_expected_a1_ct * (2 * total_ctd - a1_ctd) * ctrl_ctd / (total_ctd * (2 * total_ctd - 1));
  }
  *numer_ptr += case_a1_ctd - case_expected_a1_ct;
  *denom_ptr += case_var_a1_ct;
}

THREAD_RET_TYPE dfam_perm_thread(void* arg) {
  uintptr_t tidx = (uintptr_t)arg;
  const uintptr_t perm_ct = g_perm_vec_ct;
  const uintptr_t perm_ctcl = round_up_pow2(perm_ct, CACHELINE_INT32);
  const uintptr_t perm_ctcl8m = round_up_pow2(perm_ct, CACHELINE_DBL);
  const uintptr_t loadbuf_wct = g_dfam_loadbuf_wct;
  const uint32_t thread_ct = g_dfam_thread_ct;
  const uint32_t tdt_fam_ct = g_dfam_tdt_fam_ct;
  const uint32_t all_case_ct = g_dfam_all_case_ct;
  const uint32_t mixed_ct = g_dfam_mixed_ct;
  const uint32_t cluster_ct = g_dfam_cluster_ct;
  const uint32_t sib_cluster_end = cluster_ct - g_dfam_unrelated_cluster_ct;
  const uint32_t chunk_ct = (tdt_fam_ct + 7) / 8;
  const uint32_t total_cw = g_dfam_total_cw;
  const uint32_t is_adaptive = g_dfam_is_adaptive;
  const uint32_t perms_done = g_dfam_perms_done;
  const uintptr_t* pheno = g_dfam_pheno;
  const uint32_t* cluster_members = g_dfam_cluster_members;
  const uint32_t* cluster_starts = g_dfam_cluster_starts;
  const uint32_t* cluster_word_starts = g_dfam_cluster_word_starts;
  const uint32_t* cluster_case_cts = g_dfam_cluster_case_cts;
  const uintptr_t* orig_case_words = g_dfam_orig_case_words;
  const uintptr_t* case_perms = g_dfam_case_perms;
  const unsigned char* flips = g_dfam_flips;
  int32_t* deltas = &(g_dfam_fam_vals[tidx * 8 * ((uintptr_t)chunk_ct)]);
  int32_t* acc = &(g_dfam_accs[tidx * perm_ctcl]);
  uintptr_t* hom_a1_mask = &(g_dfam_masks[tidx * 3 * ((uintptr_t)total_cw)]);
  uintptr_t* het_mask = &(hom_a1_mask[total_cw]);
  uintptr_t* missing_mask = &(het_mask[total_cw]);
  Dfam_cluster_info* active = &(g_dfam_active[tidx * ((uintptr_t)cluster_ct)]);
  double* maxt_results = is_adaptive? nullptr : (&(g_maxt_thread_results[tidx * perm_ctcl8m]));
  double* perm_orig = g_dfam_perm_orig;
  uint32_t* perm_2success_ct = g_perm_2success_ct;
  double* msa_ptr = nullptr;
  const uint32_t* iter_ptr;
  const uint32_t* member_ptr;
  uintptr_t* loadbuf_ptr;
  Dfam_cluster_info* cip;
  uintptr_t perm_idx;
  double numer;
  double denom;
  double quarter_quad_denom;
  double stat;
  double stat_high;
  double stat_low;
  double pval;
  double dxx;
  uint32_t marker_bidx;
  uint32_t marker_bceil;
  uint32_t marker_idx;
  uint32_t fam_idx;
  uint32_t cluster_idx;
  uint32_t active_ct;
  uint32_t sibling_ct;
  uint32_t sib_idx;
  uint32_t sample_idx;
  uint32_t cur_geno;
  uint32_t parental_a1_ct;
  uint32_t case_ct;
  uint32_t case_a1_ct;
  uint32_t quad_denom;
  uint32_t member_idx;
  uint32_t member_ct;
  uint32_t word_start;
  uint32_t success_2incr;
  uint32_t next_adapt_check;
  uint32_t uii;
  int32_t tdt_sum;
  // whether each mixed family falls back on the sibship statistic at the
  // current variant
  unsigned char* fallback = &(g_dfam_fallback[tidx * ((uintptr_t)mixed_ct)]);
  while (1) {
    marker_bidx = (((uint64_t)tidx) * g_block_size) / thread_ct;
    marker_bceil = (((uint64_t)tidx + 1) * g_block_size) / thread_ct;
    for (; marker_bidx < marker_bceil; marker_bidx++) {
      marker_idx = g_dfam_marker_idxs[marker_bidx];
      loadbuf_ptr = &(g_dfam_loadbuf[marker_bidx * loadbuf_wct]);
      if (g_mperm_save_all) {
	msa_ptr = &(g_mperm_save_all[marker_idx * perm_ct]);
      }
      // TDT component (true phenotypes)
      fill_int_zero(8 * ((uintptr_t)chunk_ct), deltas);
      tdt_sum = 0;
      quad_denom = 0;
      iter_ptr = g_dfam_iter;
      for (fam_idx = 0; fam_idx < tdt_fam_ct; fam_idx++) {
	parental_a1_ct = dfam_allele_ct_table[EXTRACT_2BIT_GENO(loadbuf_ptr, iter_ptr[0]) * 4 + EXTRACT_2BIT_GENO(loadbuf_ptr, iter_ptr[1])];
	sibling_ct = iter_ptr[2];
	iter_ptr = &(iter_ptr[3]);
	if (fam_idx >= all_case_ct) {
	  fallback[fam_idx - all_case_ct] = !parental_a1_ct;
	}
	if (parental_a1_ct) {
	  case_ct = 0;
	  case_a1_ct = 0;
	  for (sib_idx = 0; sib_idx < sibling_ct; sib_idx++) {
	    sample_idx = iter_ptr[sib_idx];
	    cur_geno = EXTRACT_2BIT_GENO(loadbuf_ptr, sample_idx);
	    if ((cur_geno == 1) || ((fam_idx >= all_case_ct) && (!IS_SET(pheno, sample_idx)))) {
	      continue;
	    }
	    case_ct++;
	    case_a1_ct += (4 - cur_geno) / 2;
	  }
	  deltas[fam_idx] = (int32_t)(2 * case_a1_ct) - (int32_t)(case_ct * parental_a1_ct);
	  tdt_sum += deltas[fam_idx];
	  quad_denom += (2 - (parental_a1_ct & 1)) * case_ct;
	}
	iter_ptr = &(iter_ptr[sibling_ct]);
      }
      quarter_quad_denom = 0.25 * ((double)quad_denom);
      // label-permuted clusters whose genotypes aren't all identical
      active_ct = 0;
      for (cluster_idx = 0; cluster_idx < cluster_ct; cluster_idx++) {
	if ((cluster_idx < mixed_ct) && (!fallback[cluster_idx])) {
	  continue;
	}
	member_ptr = &(cluster_members[cluster_starts[cluster_idx]]);
	member_ct = cluster_starts[cluster_idx + 1] - cluster_starts[cluster_idx];
	word_start = cluster_word_starts[cluster_idx];
	cip = &(active[active_ct]);
	cip->word_start = word_start;
	cip->word_ct = cluster_word_starts[cluster_idx + 1] - word_start;
	cip->hom_a1_ct = 0;
	cip->het_ct = 0;
	cip->geno_ct = member_ct;
	fill_ulong_zero(cip->word_ct, &(hom_a1_mask[word_start]));
	fill_ulong_zero(cip->word_ct, &(het_mask[word_start]));
	fill_ulong_zero(cip->word_ct, &(missing_mask[word_start]));
	for (member_idx = 0; member_idx < member_ct; member_idx++) {
	  cur_geno = EXTRACT_2BIT_GENO(loadbuf_ptr, member_ptr[member_idx]);
	  if (cur_geno == 1) {
	    SET_BIT(member_idx, &(missing_mask[word_start]));
	    cip->geno_ct -= 1;
	  } else if (cur_geno == 0) {
	    SET_BIT(member_idx, &(hom_a1_mask[word_start]));
	    cip->hom_a1_ct += 1;
	  } else if (cur_geno == 2) {
	    SET_BIT(member_idx, &(het_mask[word_start]));
	    cip->het_ct += 1;
	  }
	}
	uii = cip->geno_ct;
	if ((uii <= 1) || ((!cip->hom_a1_ct) && (!cip->het_ct)) || (cip->hom_a1_ct == uii) || (cip->het_ct == uii)) {
	  continue;
	}
	cip->case_ct = cluster_case_cts[cluster_idx];
	cip->is_unrelated = (cluster_idx >= sib_cluster_end);
	active_ct++;
      }
      // observed statistic, computed the same way as the permuted ones so
      // that ties are recognized
      numer = 0.5 * ((double)tdt_sum);
      denom = quarter_quad_denom;
      for (uii = 0; uii < active_ct; uii++) {
	dfam_cluster_add(&(active[uii]), orig_case_words, hom_a1_mask, het_mask, missing_mask, &numer, &denom);
      }
      // A variant whose observed statistic is undefined (no cases genotyped in
      // any active cluster, say) can still have a defined statistic under
      // some relabelings, so it must still take part in max(T).  Only
      // variants that are uninformative under every replicate, which depends
      // only on the genotypes, are skipped.
      if ((denom == 0.0) && (is_adaptive || ((!quad_denom) && (!active_ct)))) {
	perm_orig[marker_idx] = -9;
	if (is_adaptive) {
	  g_perm_adapt_stop[marker_idx] = 1;
	  g_perm_attempt_ct[marker_idx] = 0;
	} else if (msa_ptr) {
	  for (perm_idx = 0; perm_idx < perm_ct; perm_idx++) {
	    *msa_ptr++ = -9;
	  }
	}
	continue;
      }
      if (denom == 0.0) {
	// no EMP1 for this variant; nothing exceeds DBL_MAX
	perm_orig[marker_idx] = -9;
	stat_high = DBL_MAX;
	stat_low = DBL_MAX;
      } else {
	stat = numer * numer / denom;
	perm_orig[marker_idx] = stat;
	stat_high = stat + EPSILON;
	stat_low = stat - EPSILON;
      }
      tdt_flip_sums(deltas, flips, chunk_ct, perm_ct, acc);
      success_2incr = 0;
      next_adapt_check = g_first_adapt_check;
      for (perm_idx = 0; perm_idx < perm_ct; perm_idx++) {
	numer = 0.5 * ((double)(tdt_sum - 2 * acc[perm_idx]));
	denom = quarter_quad_denom;
	for (uii = 0; uii < active_ct; uii++) {
	  dfam_cluster_add(&(active[uii]), &(case_perms[perm_idx * total_cw]), hom_a1_mask, het_mask, missing_mask, &numer, &denom);
	}
	stat = (denom == 0.0)? 0.0 : (numer * numer / denom);
	if (stat > stat_high) {
	  success_2incr += 2;
	} else if (stat > stat_low) {
	  success_2incr++;
	}
	if (is_adaptive) {
	  if (perms_done + perm_idx + 1 == next_adapt_check) {
	    uii = perm_2success_ct[marker_idx] + success_2incr;
	    if (uii) {
	      pval = ((double)((int32_t)uii + 2)) / ((double)(2 * ((int32_t)next_adapt_check + 1)));
	      dxx = g_adaptive_ci_zt * sqrt(pval * (1 - pval) / ((int32_t)next_adapt_check));
	      if ((pval - dxx > g_aperm_alpha) || (pval + dxx < g_aperm_alpha)) {
		g_perm_adapt_stop[marker_idx] = 1;
		g_perm_attempt_ct[marker_idx] = next_adapt_check;
		break;
	      }
	    }
	    next_adapt_check += (int32_t)(g_adaptive_intercept + ((int32_t)next_adapt_check) * g_adaptive_slope);
	  }
	} else {
	  if (maxt_results[perm_idx] < stat) {
	    maxt_results[perm_idx] = stat;
	  }
	  if (msa_ptr) {
	    *msa_ptr++ = stat;
	  }
	}
      }
      perm_2success_ct[marker_idx] += success_2incr;
    }
    if ((!tidx) || g_is_last_thread_block) {
      THREAD_RETURN;
    }
    THREAD_BLOCK_FINISH(tidx);
  }
}

static int32_t dfam_perm(pthread_t* threads, FILE* bedfile, uintptr_t bed_offset, char* outname, char* outname_end, double pfilter, uintptr_t unfiltered_marker_ct, uintptr_t* marker_exclude, uintptr_t marker_ct, char* marker_ids, uintptr_t max_marker_id_len, uint32_t plink_maxsnp, uintptr_t* marker_reverse, uintptr_t unfiltered_sample_ct, uintptr_t* sex_male, Chrom_info* chrom_info_ptr, uintptr_t* dfam_sample_exclude, uint32_t dfam_sample_ct, uintptr_t* dfam_pheno_c, const uint32_t* dfam_iteration_order, uint32_t family_all_case_children_ct, uint32_t family_mixed_ct, uint32_t sibship_mixed_ct, uint32_t unrelated_cluster_ct, const double* orig_chisq, uint32_t* trio_error_lookup, uintptr_t trio_ct, uint32_t multigen, uint32_t dfam_modifier, uint32_t mperm_val, Aperm_info* apip, uint32_t mperm_save, uint32_t perm_batch_size) {
  // Variants and families are the same as in the main dfam() report.
  unsigned char* bigstack_mark = g_bigstack_base;
  FILE* outfile = nullptr;
  FILE* outfile_msa = nullptr;
  const uintptr_t unfiltered_sample_ct4 = (unfiltered_sample_ct + 3) / 4;
  const uintptr_t unfiltered_sample_ctl2 = QUATERCT_TO_WORDCT(unfiltered_sample_ct);
  const uintptr_t unfiltered_sample_ctp1l2 = 1 + (unfiltered_sample_ct / BITCT2);
  const uintptr_t dfam_sample_ctl2 = QUATERCT_TO_WORDCT(dfam_sample_ct);
  const uintptr_t final_mask = get_final_mask(unfiltered_sample_ct);
  const uint32_t unfiltered_sample_ctl2m1 = (unfiltered_sample_ct - 1) / BITCT2;
  const uint32_t is_adaptive = (dfam_modifier & DFAM_PERM)? 1 : 0;
  const uint32_t perm_count = dfam_modifier & DFAM_PERM_COUNT;
  const uint32_t tdt_fam_ct = family_all_case_children_ct + family_mixed_ct;
  const uint32_t chunk_ct = (tdt_fam_ct + 7) / 8;
  const uint32_t cluster_ct = family_mixed_ct + sibship_mixed_ct + unrelated_cluster_ct;
  const uint32_t perms_total = is_adaptive? apip->max : mperm_val;
  uint32_t thread_ct = MINV(g_thread_ct, MODEL_BLOCKSIZE);
  uint32_t perms_done = 0;
  uint32_t marker_unstopped_ct = marker_ct;
  uint32_t pct = 0;
  int32_t retval = 0;
  uintptr_t* loadbuf_raw;
  uintptr_t* workbuf;
  uintptr_t* orig_case_words;
  uintptr_t* case_words;
  uint32_t* cluster_members;
  uint32_t* cluster_starts;
  uint32_t* cluster_word_starts;
  uint32_t* cluster_case_cts;
  uint32_t* marker_idxs;
  uint32_t* shuffle_buf;
  double* maxt_extreme_stat = nullptr;
  double* perm_orig;
  double* dptr;
  unsigned char* bigstack_mark2;
  const uint32_t* iter_ptr;
  char* wptr_start;
  char* wptr;
  uintptr_t marker_uidx;
  uintptr_t prev_uidx;
  uintptr_t marker_idx;
  uintptr_t perm_vec_ct;
  uintptr_t perm_vec_ctcl;
  uintptr_t perm_vec_ctcl8m;
  uintptr_t bytes_per_perm;
  uintptr_t bytes_avail;
  uintptr_t perm_idx;
  uintptr_t ulii;
  double pval;
  double dxx;
  double dyy;
  uint32_t total_cw;
  uint32_t max_cluster_size;
  uint32_t cluster_idx;
  uint32_t member_ct;
  uint32_t member_idx;
  uint32_t case_ct;
  uint32_t fam_idx;
  uint32_t chrom_fo_idx;
  uint32_t chrom_end;
  uint32_t block_size;
  uint32_t is_last_block;
  uint32_t rand_word;
  uint32_t lbound;
  uint32_t urand;
  uint32_t uii;
  uint32_t ujj;
  if (thread_ct > marker_ct) {
    thread_ct = marker_ct;
  }
  // Cluster structure: mixed families (children only), mixed sibships, then
  // clusters of unrelateds, in dfam_iteration_order's order.
  if (bigstack_alloc_ui(cluster_ct + 1, &cluster_starts) ||
      bigstack_alloc_ui(cluster_ct + 1, &cluster_word_starts) ||
      bigstack_alloc_ui(cluster_ct + 1, &cluster_case_cts)) {
    goto dfam_perm_ret_NOMEM;
  }
  iter_ptr = dfam_iteration_order;
  for (fam_idx = 0; fam_idx < family_all_case_children_ct; fam_idx++) {
    iter_ptr = &(iter_ptr[3 + iter_ptr[2]]);
  }
  // first pass: sizes
  {
    const uint32_t* iter_ptr2 = iter_ptr;
    ulii = 0;
    total_cw = 0;
    max_cluster_size = 0;
    for (cluster_idx = 0; cluster_idx < cluster_ct; cluster_idx++) {
      if (cluster_idx < family_mixed_ct) {
	iter_ptr2 = &(iter_ptr2[2]);
      }
      member_ct = *iter_ptr2++;
      cluster_starts[cluster_idx] = ulii;
      cluster_word_starts[cluster_idx] = total_cw;
      ulii += member_ct;
      total_cw += BITCT_TO_WORDCT(member_ct);
      if (member_ct > max_cluster_size) {
	max_cluster_size = member_ct;
      }
      iter_ptr2 = &(iter_ptr2[member_ct]);
    }
    cluster_starts[cluster_ct] = ulii;
    cluster_word_starts[cluster_ct] = total_cw;
  }
  if (bigstack_alloc_ui(cluster_starts[cluster_ct] + 1, &cluster_members) ||
      bigstack_calloc_ul(total_cw + 1, &orig_case_words) ||
      bigstack_alloc_ui(max_cluster_size + 1, &shuffle_buf)) {
    goto dfam_perm_ret_NOMEM;
  }
  for (cluster_idx = 0; cluster_idx < cluster_ct; cluster_idx++) {
    if (cluster_idx < family_mixed_ct) {
      iter_ptr = &(iter_ptr[2]);
    }
    member_ct = *iter_ptr++;
    case_ct = 0;
    for (member_idx = 0; member_idx < member_ct; member_idx++) {
      uii = iter_ptr[member_idx];
      cluster_members[cluster_starts[cluster_idx] + member_idx] = uii;
      if (IS_SET(dfam_pheno_c, uii)) {
	SET_BIT(member_idx, &(orig_case_words[cluster_word_starts[cluster_idx]]));
	case_ct++;
      }
    }
    cluster_case_cts[cluster_idx] = case_ct;
    iter_ptr = &(iter_ptr[member_ct]);
  }

  if (bigstack_alloc_d(marker_ct, &perm_orig) ||
      bigstack_calloc_ui(marker_ct, &g_perm_2success_ct) ||
      bigstack_alloc_ui(MODEL_BLOCKSIZE, &marker_idxs) ||
      bigstack_alloc_ul(unfiltered_sample_ctl2, &loadbuf_raw) ||
      bigstack_alloc_ul(unfiltered_sample_ctp1l2, &workbuf) ||
      bigstack_alloc_ul(MODEL_BLOCKSIZE * dfam_sample_ctl2, &g_dfam_loadbuf) ||
      bigstack_alloc_i(8 * ((uintptr_t)chunk_ct) * thread_ct + 1, &g_dfam_fam_vals) ||
      bigstack_alloc_ul(3 * ((uintptr_t)total_cw) * thread_ct + 1, &g_dfam_masks) ||
      bigstack_alloc_uc(((uintptr_t)thread_ct) * family_mixed_ct + 1, &g_dfam_fallback) ||
      bigstack_alloc_uc(((uintptr_t)thread_ct) * cluster_ct * sizeof(Dfam_cluster_info) + 1, (unsigned char**)(&g_dfam_active))) {
    goto dfam_perm_ret_NOMEM;
  }
  loadbuf_raw[unfiltered_sample_ctl2 - 1] = 0;
  workbuf[unfiltered_sample_ctp1l2 - 1] = 0;
  for (ulii = 1; ulii <= MODEL_BLOCKSIZE; ulii++) {
    g_dfam_loadbuf[dfam_sample_ctl2 * ulii - 1] = 0;
  }
  if (is_adaptive) {
    if (bigstack_alloc_ui(marker_ct, &g_perm_attempt_ct) ||
        bigstack_calloc_uc(round_up_pow2(marker_ct, BYTECT), &g_perm_adapt_stop)) {
      goto dfam_perm_ret_NOMEM;
    }
    for (marker_idx = 0; marker_idx < marker_ct; marker_idx++) {
      g_perm_attempt_ct[marker_idx] = perms_total;
    }
    g_aperm_alpha = apip->alpha;
    g_adaptive_ci_zt = ltqnorm(1 - apip->beta / (2.0 * ((intptr_t)marker_ct)));
    g_adaptive_intercept = apip->init_interval;
    g_adaptive_slope = apip->interval_slope;
    if (apip->min < apip->init_interval) {
      g_first_adapt_check = (int32_t)(apip->init_interval);
    } else {
      g_first_adapt_check = apip->min;
    }
    mperm_save = 0;
  } else {
    if (bigstack_calloc_d(perms_total, &maxt_extreme_stat)) {
      goto dfam_perm_ret_NOMEM;
    }
    // never reached, since the first check is past the last permutation
    g_first_adapt_check = 0xffffffffU;
  }
  if (mperm_save & MPERM_DUMP_ALL) {
    memcpy(outname_end, ".mperm.dump.all", 16);
    if (fopen_checked(outname, "w", &outfile_msa)) {
      goto dfam_perm_ret_OPEN_FAIL;
    }
    LOGPRINTFWW("Dumping all permutation chi-square values to %s .\n", outname);
  }
  g_dfam_iter = dfam_iteration_order;
  g_dfam_pheno = dfam_pheno_c;
  g_dfam_cluster_members = cluster_members;
  g_dfam_cluster_starts = cluster_starts;
  g_dfam_cluster_word_starts = cluster_word_starts;
  g_dfam_cluster_case_cts = cluster_case_cts;
  g_dfam_orig_case_words = orig_case_words;
  g_dfam_perm_orig = perm_orig;
  g_dfam_marker_idxs = marker_idxs;
  g_dfam_loadbuf_wct = dfam_sample_ctl2;
  g_dfam_tdt_fam_ct = tdt_fam_ct;
  g_dfam_all_case_ct = family_all_case_children_ct;
  g_dfam_mixed_ct = family_mixed_ct;
  g_dfam_cluster_ct = cluster_ct;
  g_dfam_unrelated_cluster_ct = unrelated_cluster_ct;
  g_dfam_total_cw = total_cw;
  g_dfam_thread_ct = thread_ct;
  g_dfam_is_adaptive = is_adaptive;
  g_mperm_save_all = nullptr;

  // Batch sizing: max(T) permutations are sized to fit in the remaining
  // workspace (usually one pass); adaptive permutations use
  // --perm-batch-size, so that stopped variants stop costing anything.  The
  // random numbers are consumed in permutation order, so results don't
  // depend on the batch size or thread count.
  bytes_per_perm = chunk_ct + total_cw * sizeof(intptr_t) + thread_ct * (sizeof(int32_t) + sizeof(double));
  if (mperm_save & MPERM_DUMP_ALL) {
    bytes_per_perm += marker_ct * sizeof(double);
  }
  ulii = 4 * CACHELINE + thread_ct * 2 * CACHELINE;
  bytes_avail = bigstack_left();
  if (bytes_avail <= ulii + bytes_per_perm) {
    goto dfam_perm_ret_NOMEM;
  }
  perm_vec_ct = (bytes_avail - ulii) / bytes_per_perm;
  if (is_adaptive && (perm_vec_ct > perm_batch_size)) {
    perm_vec_ct = perm_batch_size;
  }
  if (perm_vec_ct > perms_total) {
    perm_vec_ct = perms_total;
  }

  fputs("0%", stdout);
  fflush(stdout);
  do {
    bigstack_mark2 = g_bigstack_base;
    if (perm_vec_ct > perms_total - perms_done) {
      perm_vec_ct = perms_total - perms_done;
    }
    g_perm_vec_ct = perm_vec_ct;
    g_dfam_perms_done = perms_done;
    perm_vec_ctcl = round_up_pow2(perm_vec_ct, CACHELINE_INT32);
    perm_vec_ctcl8m = round_up_pow2(perm_vec_ct, CACHELINE_DBL);
    if (bigstack_alloc_uc(chunk_ct * perm_vec_ct + 1, &g_dfam_flips) ||
        bigstack_calloc_ul(total_cw * perm_vec_ct + 1, &g_dfam_case_perms) ||
        bigstack_alloc_i(thread_ct * perm_vec_ctcl, &g_dfam_accs)) {
      goto dfam_perm_ret_NOMEM;
    }
    if (!is_adaptive) {
      if (bigstack_calloc_d(thread_ct * perm_vec_ctcl8m, &g_maxt_thread_results)) {
	goto dfam_perm_ret_NOMEM;
      }
      if (mperm_save & MPERM_DUMP_ALL) {
	if (bigstack_alloc_d(marker_ct * perm_vec_ct, &g_mperm_save_all)) {
	  goto dfam_perm_ret_NOMEM;
	}
      }
    } else if (perms_done) {
      while (g_first_adapt_check <= perms_done) {
	// APERM_MAX prevents an infinite loop here
	g_first_adapt_check += (int32_t)(apip->init_interval + ((int32_t)g_first_adapt_check) * apip->interval_slope);
      }
    }
    // For each permutation: family transmission coins (chunk-major storage),
    // then a uniformly random set of case_ct cases within each cluster.
    for (perm_idx = 0; perm_idx < perm_vec_ct; perm_idx++) {
      rand_word = 0;
      for (uii = 0; uii < chunk_ct; uii++) {
	if (!(uii % 4)) {
	  rand_word = sfmt_genrand_uint32(&g_sfmt);
	}
	g_dfam_flips[uii * perm_vec_ct + perm_idx] = (unsigned char)rand_word;
	rand_word >>= 8;
      }
      case_words = &(g_dfam_case_perms[perm_idx * total_cw]);
      for (cluster_idx = 0; cluster_idx < cluster_ct; cluster_idx++) {
	member_ct = cluster_starts[cluster_idx + 1] - cluster_starts[cluster_idx];
	case_ct = cluster_case_cts[cluster_idx];
	// partial Fisher-Yates shuffle
	for (member_idx = 0; member_idx < member_ct; member_idx++) {
	  shuffle_buf[member_idx] = member_idx;
	}
	for (member_idx = 0; member_idx < case_ct; member_idx++) {
	  ujj = member_ct - member_idx;
	  lbound = (uint32_t)(4294967296LLU % ujj);
	  do {
	    urand = sfmt_genrand_uint32(&g_sfmt);
	  } while (urand < lbound);
	  uii = member_idx + (urand % ujj);
	  ujj = shuffle_buf[uii];
	  shuffle_buf[uii] = shuffle_buf[member_idx];
	  shuffle_buf[member_idx] = ujj;
	  SET_BIT(ujj, &(case_words[cluster_word_starts[cluster_idx]]));
	}
      }
    }

    marker_uidx = next_unset_unsafe(marker_exclude, 0);
    marker_idx = 0;
    if (is_adaptive) {
      while (g_perm_adapt_stop[marker_idx]) {
	marker_idx++;
	marker_uidx++;
	next_unset_ul_unsafe_ck(marker_exclude, &marker_uidx);
      }
    }
    if (fseeko(bedfile, bed_offset + ((uint64_t)marker_uidx) * unfiltered_sample_ct4, SEEK_SET)) {
      goto dfam_perm_ret_READ_FAIL;
    }
    ujj = 0; // unstopped variants processed so far in this pass
    do {
      block_size = 0;
      do {
	if (load_raw2(unfiltered_sample_ct4, unfiltered_sample_ctl2m1, final_mask, bedfile, loadbuf_raw)) {
	  goto dfam_perm_ret_READ_FAIL;
	}
	if (IS_SET(marker_reverse, marker_uidx)) {
	  reverse_loadbuf(unfiltered_sample_ct, (unsigned char*)loadbuf_raw);
	}
	erase_mendel_errors(unfiltered_sample_ct, loadbuf_raw, workbuf, sex_male, trio_error_lookup, trio_ct, 0, multigen);
	copy_quaterarr_nonempty_subset_excl(loadbuf_raw, dfam_sample_exclude, unfiltered_sample_ct, dfam_sample_ct, &(g_dfam_loadbuf[block_size * dfam_sample_ctl2]));
	marker_idxs[block_size++] = marker_idx;
	prev_uidx = marker_uidx;
	if (++ujj == marker_unstopped_ct) {
	  break;
	}
	// advance to the next unstopped variant
	do {
	  marker_idx++;
	  marker_uidx++;
	  next_unset_ul_unsafe_ck(marker_exclude, &marker_uidx);
	} while (is_adaptive && g_perm_adapt_stop[marker_idx]);
	if ((marker_uidx != prev_uidx + 1) && fseeko(bedfile, bed_offset + ((uint64_t)marker_uidx) * unfiltered_sample_ct4, SEEK_SET)) {
	  goto dfam_perm_ret_READ_FAIL;
	}
      } while (block_size < MODEL_BLOCKSIZE);
      g_block_size = block_size;
      is_last_block = (ujj == marker_unstopped_ct);
      if (spawn_threads2(threads, &dfam_perm_thread, thread_ct, is_last_block)) {
	goto dfam_perm_ret_THREAD_CREATE_FAIL;
      }
      ulii = 0;
      dfam_perm_thread((void*)ulii);
      join_threads2(threads, thread_ct, is_last_block);
    } while (!is_last_block);

    if (!is_adaptive) {
      for (uii = 0; uii < thread_ct; uii++) {
	dptr = &(g_maxt_thread_results[uii * perm_vec_ctcl8m]);
	for (perm_idx = 0; perm_idx < perm_vec_ct; perm_idx++) {
	  if (dptr[perm_idx] > maxt_extreme_stat[perms_done + perm_idx]) {
	    maxt_extreme_stat[perms_done + perm_idx] = dptr[perm_idx];
	  }
	}
      }
      if (outfile_msa) {
	if ((!perms_done) && mperm_dump_write_line(outfile_msa, perm_orig, marker_ct, 1, 0)) {
	  goto dfam_perm_ret_WRITE_FAIL;
	}
	for (perm_idx = 0; perm_idx < perm_vec_ct; perm_idx++) {
	  if (mperm_dump_write_line(outfile_msa, &(g_mperm_save_all[perm_idx]), marker_ct, perm_vec_ct, perms_done + perm_idx + 1)) {
	    goto dfam_perm_ret_WRITE_FAIL;
	  }
	}
	g_mperm_save_all = nullptr;
      }
    }
    perms_done += perm_vec_ct;
    bigstack_reset(bigstack_mark2);
    if (is_adaptive) {
      marker_unstopped_ct = marker_ct - popcount01_longs((uintptr_t*)g_perm_adapt_stop, (marker_ct + sizeof(intptr_t) - 1) / sizeof(intptr_t));
    }
    if ((perms_done < perms_total) && marker_unstopped_ct && (((perms_done * 100LLU) / perms_total) != pct)) {
      if (pct >= 10) {
	putc_unlocked('\b', stdout);
      }
      pct = (perms_done * 100LLU) / perms_total;
      printf("\b\b%u%%", pct);
      fflush(stdout);
    }
  } while ((perms_done < perms_total) && marker_unstopped_ct);
  if (pct >= 10) {
    putc_unlocked('\b', stdout);
  }
  fputs("\b\b", stdout);
  if (is_adaptive) {
    uii = 0;
    for (marker_idx = 0; marker_idx < marker_ct; marker_idx++) {
      if (g_perm_attempt_ct[marker_idx] > uii) {
	uii = g_perm_attempt_ct[marker_idx];
      }
    }
    LOGPRINTF("--dfam: %u adaptive permutation%s complete.\n", uii, (uii == 1)? "" : "s");
  } else {
    LOGPRINTF("--dfam: %u max(T) permutation%s complete.\n", perms_total, (perms_total == 1)? "" : "s");
  }
  if (outfile_msa && fclose_null(&outfile_msa)) {
    goto dfam_perm_ret_WRITE_FAIL;
  }

  if (mperm_save & MPERM_DUMP_BEST) {
    memcpy(outname_end, ".mperm.dump.best", 17);
    LOGPRINTFWW("Dumping best permutation chi-square values to %s .\n", outname);
    if (fopen_checked(outname, "w", &outfile)) {
      goto dfam_perm_ret_OPEN_FAIL;
    }
    dxx = 0.0;
    for (marker_idx = 0; marker_idx < marker_ct; marker_idx++) {
      if (perm_orig[marker_idx] > dxx) {
	dxx = perm_orig[marker_idx];
      }
    }
    memcpy(g_textbuf, "0 ", 2);
    wptr = dtoa_gx(dxx, '\n', &(g_textbuf[2]));
    if (fwrite_checked(g_textbuf, (uintptr_t)(wptr - g_textbuf), outfile)) {
      goto dfam_perm_ret_WRITE_FAIL;
    }
    for (perm_idx = 0; perm_idx < perms_total; perm_idx++) {
      wptr = uint32toa_x(perm_idx + 1, ' ', g_textbuf);
      wptr = dtoa_gx(maxt_extreme_stat[perm_idx], '\n', wptr);
      if (fwrite_checked(g_textbuf, (uintptr_t)(wptr - g_textbuf), outfile)) {
	goto dfam_perm_ret_WRITE_FAIL;
      }
    }
    if (fclose_null(&outfile)) {
      goto dfam_perm_ret_WRITE_FAIL;
    }
  }

  memcpy(outname_end, is_adaptive? ".dfam.perm" : ".dfam.mperm", is_adaptive? 11 : 12);
  if (fopen_checked(outname, "w", &outfile)) {
    goto dfam_perm_ret_OPEN_FAIL;
  }
  snprintf(g_textbuf, TEXTBUF_SIZE, " CHR %%%us    CHISQ_TDT         EMP1 %s \n", plink_maxsnp, is_adaptive? "          NP" : "        EMP2");
  fprintf(outfile, g_textbuf, "SNP");
  if (!is_adaptive) {
#ifdef __cplusplus
    std::sort(maxt_extreme_stat, &(maxt_extreme_stat[perms_total]));
#else
    qsort(maxt_extreme_stat, perms_total, sizeof(double), double_cmp);
#endif
  }
  dyy = 1.0 / ((double)((int32_t)perms_total + 1));
  marker_uidx = next_unset_unsafe(marker_exclude, 0);
  chrom_end = 0;
  wptr_start = nullptr;
  for (marker_idx = 0; marker_idx < marker_ct; marker_idx++, marker_uidx++) {
    next_unset_ul_unsafe_ck(marker_exclude, &marker_uidx);
    if (marker_uidx >= chrom_end) {
      chrom_fo_idx = get_variant_chrom_fo_idx(chrom_info_ptr, marker_uidx);
      chrom_end = chrom_info_ptr->chrom_fo_vidx_start[chrom_fo_idx + 1];
      wptr_start = width_force(4, g_textbuf, chrom_name_write(chrom_info_ptr, chrom_info_ptr->chrom_file_order[chrom_fo_idx], g_textbuf));
      *wptr_start++ = ' ';
    }
    uii = is_adaptive? g_perm_attempt_ct[marker_idx] : perms_total;
    pval = ((double)(g_perm_2success_ct[marker_idx] + 2)) / ((double)(2 * (uii + 1)));
    if (perm_orig[marker_idx] < 0) {
      if (pfilter != 2.0) {
	continue;
      }
    } else if (pval > pfilter) {
      continue;
    }
    wptr = fw_strcpy(plink_maxsnp, &(marker_ids[marker_uidx * max_marker_id_len]), wptr_start);
    *wptr++ = ' ';
    if (perm_orig[marker_idx] < 0) {
      wptr = memcpya(wptr, "          NA           NA           NA", 38);
    } else {
      wptr = dtoa_g_wxp4x(orig_chisq[marker_idx], 12, ' ', wptr);
      if (!perm_count) {
	wptr = dtoa_g_wxp4x(pval, 12, ' ', wptr);
      } else {
	wptr = dtoa_g_wxp4x(((double)g_perm_2success_ct[marker_idx]) * 0.5, 12, ' ', wptr);
      }
      if (is_adaptive) {
	wptr = memseta(wptr, 32, 2);
	wptr = uint32toa_w10(uii, wptr);
      } else {
	ujj = perms_total - doublearr_greater_than(maxt_extreme_stat, perms_total, perm_orig[marker_idx] - EPSILON);
	if (!perm_count) {
	  wptr = dtoa_g_wxp4(((double)(ujj + 1)) * dyy, 12, wptr);
	} else {
	  wptr = dtoa_g_wxp4((double)ujj, 12, wptr);
	}
      }
    }
    wptr = memcpya(wptr, " \n", 2);
    if (fwrite_checked(g_textbuf, (uintptr_t)(wptr - g_textbuf), outfile)) {
      goto dfam_perm_ret_WRITE_FAIL;
    }
  }
  if (fclose_null(&outfile)) {
    goto dfam_perm_ret_WRITE_FAIL;
  }
  LOGPRINTFWW("--dfam: Permutation test report written to %s .\n", outname);
  while (0) {
  dfam_perm_ret_NOMEM:
    retval = RET_NOMEM;
    break;
  dfam_perm_ret_OPEN_FAIL:
    retval = RET_OPEN_FAIL;
    break;
  dfam_perm_ret_READ_FAIL:
    retval = RET_READ_FAIL;
    break;
  dfam_perm_ret_WRITE_FAIL:
    retval = RET_WRITE_FAIL;
    break;
  dfam_perm_ret_THREAD_CREATE_FAIL:
    retval = RET_THREAD_CREATE_FAIL;
    break;
  }
  g_mperm_save_all = nullptr;
  fclose_cond(outfile);
  fclose_cond(outfile_msa);
  bigstack_reset(bigstack_mark);
  return retval;
}

int32_t dfam(pthread_t* threads, FILE* bedfile, uintptr_t bed_offset, char* outname, char* outname_end, double pfilter, double output_min_p, uint32_t mtest_adjust, double adjust_lambda, uintptr_t unfiltered_marker_ct, uintptr_t* marker_exclude_orig, uintptr_t marker_ct_orig, char* marker_ids, uintptr_t max_marker_id_len, uint32_t plink_maxsnp, char** marker_allele_ptrs, uintptr_t max_marker_allele_len, uintptr_t* marker_reverse, uintptr_t unfiltered_sample_ct, uintptr_t* sample_exclude, uintptr_t sample_ct, uint32_t cluster_ct, uint32_t* cluster_map, uint32_t* cluster_starts, Aperm_info* apip, uint32_t mperm_save, uintptr_t* pheno_c, uintptr_t* founder_info, uintptr_t* sex_nm, uintptr_t* sex_male, char* sample_ids, uintptr_t max_sample_id_len, char* paternal_ids, uintptr_t max_paternal_id_len, char* maternal_ids, uintptr_t max_maternal_id_len, Chrom_info* chrom_info_ptr, uint32_t hh_exists, uint32_t within_cmdflag, uint32_t perm_batch_size, Family_info* fam_ip, Set_info* sip) {
  unsigned char* bigstack_mark = g_bigstack_base;
  FILE* outfile = nullptr;
  FILE* outfile_msa = nullptr;
  char* textbuf = g_textbuf;
  uintptr_t textbuf_blen = MAXLINELEN;
  uintptr_t marker_ct_orig_autosomal = marker_ct_orig;
  uintptr_t unfiltered_marker_ctl = BITCT_TO_WORDCT(unfiltered_marker_ct);
  uintptr_t unfiltered_sample_ct4 = (unfiltered_sample_ct + 3) / 4;
  uintptr_t unfiltered_sample_ctl = BITCT_TO_WORDCT(unfiltered_sample_ct);
  uintptr_t unfiltered_sample_ctl2 = QUATERCT_TO_WORDCT(unfiltered_sample_ct);
  uintptr_t unfiltered_sample_ctp1l2 = 1 + (unfiltered_sample_ct / BITCT2);
  uintptr_t final_mask = get_final_mask(unfiltered_sample_ct);
  uintptr_t* marker_exclude_orig_autosomal = marker_exclude_orig;
  uintptr_t* founder_pnm = nullptr;
  double* orig_chisq = nullptr;
  uint32_t unfiltered_sample_ctl2m1 = (unfiltered_sample_ct - 1) / BITCT2;
  uint32_t multigen = (fam_ip->mendel_modifier / MENDEL_MULTIGEN) & 1;
  uint32_t is_set_test = fam_ip->dfam_modifier & DFAM_SET_TEST;
  uint32_t do_perms = fam_ip->dfam_modifier & (DFAM_PERM | DFAM_MPERM);
  uint32_t do_perms_nst = do_perms && (!is_set_test);
  uint32_t fill_orig_chisq = do_perms || mtest_adjust;
  uint32_t no_unrelateds = (fam_ip->dfam_modifier & DFAM_NO_UNRELATEDS) || (within_cmdflag && (!cluster_ct));
  uint32_t family_all_case_children_ct = 0;
  uint32_t family_mixed_ct = 0;
  uint32_t sibship_mixed_ct = 0;
  uint32_t unrelated_cluster_ct = 0;
  uint32_t pct = 0;
  int32_t retval = 0;
  uintptr_t* pheno_nm;
  uintptr_t* dfam_pheno_c;
  uintptr_t* loadbuf_raw;
  uintptr_t* loadbuf_ptr;
  uintptr_t* workbuf;
  uintptr_t* marker_exclude;
  uintptr_t* dfam_sample_exclude;
  uintptr_t* size_one_sibships;
  uint32_t mu_table[MODEL_BLOCKSIZE];
  char* wptr;
  uint64_t* family_list;
  uint64_t* trio_list;
  uint32_t* trio_error_lookup;
  uint32_t* fs_starts;
  uint32_t* fss_contents;
  uint32_t* sample_to_fss_idx;
  uint32_t* dfam_iteration_order;
  uint32_t* idx_to_uidx;
  uint32_t* sample_uidx_to_idx;
  uint32_t* sample_to_cluster;
  uint32_t* cluster_ctrl_case_cts;
  uint32_t* cluster_write_idxs;
  uint32_t* cur_dfam_ptr;
  uintptr_t marker_ct;
  uintptr_t marker_uidx; // loading
  uintptr_t marker_uidx2; // writing
  uintptr_t trio_ct;
  uintptr_t max_fid_len;
  uintptr_t ulii;
  double numer;
  double denom;
  double total_expected;
  double case_proportion;
  double case_expected_a1_ct;
  double case_var_a1_ct;
  double chisq;
  double pval;
  double dxx;
  uint32_t family_ct;
  uint32_t fs_ct;
  uint32_t sample_uidx;
  uint32_t sample_idx;
  uint32_t fs_idx;
  uint32_t fssc_start;
  uint32_t fssc_end;
  uint32_t fssc_idx;
  uint32_t unrelated_cluster_idx;
  uint32_t write_idx;
  uint32_t cur_ctrl_ct;
  uint32_t cur_case_ct;
  uint32_t dfam_sample_ct;
  uint32_t dfam_sample_ctl2;
  uint32_t chrom_fo_idx;
  uint32_t chrom_idx;
  uint32_t block_size;
  uint32_t block_end;
  uint32_t marker_bidx;
  uint32_t loop_end;
  uint32_t marker_idx;
  uint32_t paternal_id;
  uint32_t maternal_id;
  uint32_t paternal_geno;
  uint32_t maternal_geno;
  uint32_t sibling_ct;
  uint32_t parental_a1_ct;
  uint32_t sib_idx;
  uint32_t cur_geno;
  uint32_t case_a1_ct;
  uint32_t quad_denom;
  uint32_t total_count;
  uint32_t twice_total_expected;
  uint32_t case_hom_a1_ct;
  uint32_t case_het_ct;
  uint32_t ctrl_hom_a1_ct;
  uint32_t ctrl_het_ct;
  uint32_t hom_a1_ct;
  uint32_t het_ct;
  uint32_t uii;
  uint32_t ujj;
  int32_t twice_numer;
  uii = count_non_autosomal_markers(chrom_info_ptr, marker_exclude_orig, 1, 1);
  if (uii) {
    LOGPRINTF("Excluding %u X/MT/haploid variant%s from DFAM test.\n", uii, (uii == 1)? "" : "s");
    if (uii == marker_ct_orig_autosomal) {
      logerrprint("Error: No variants remaining for DFAM analysis.\n");
      goto dfam_ret_INVALID_CMDLINE;
    }
    marker_ct_orig_autosomal -= uii;
    if (bigstack_alloc_ul(unfiltered_marker_ctl, &marker_exclude_orig_autosomal)) {
      goto dfam_ret_NOMEM;
    }
    memcpy(marker_exclude_orig_autosomal, marker_exclude_orig, unfiltered_marker_ctl * sizeof(intptr_t));
    for (chrom_fo_idx = 0; chrom_fo_idx < chrom_info_ptr->chrom_ct; chrom_fo_idx++) {
      chrom_idx = chrom_info_ptr->chrom_file_order[chrom_fo_idx];
      if (is_set(chrom_info_ptr->haploid_mask, chrom_idx) || ((int32_t)chrom_idx == chrom_info_ptr->xymt_codes[MT_OFFSET])) {
	uii = chrom_info_ptr->chrom_fo_vidx_start[chrom_fo_idx];
	fill_bits(uii, chrom_info_ptr->chrom_fo_vidx_start[chrom_fo_idx + 1] - uii, marker_exclude_orig_autosomal);
      }
    }
  } else if (is_set(chrom_info_ptr->haploid_mask, 0)) {
    logerrprint("Error: DFAM test does not support haploid data.\n");
    goto dfam_ret_INVALID_CMDLINE;
  }
  // bugfix (3 Jan 2020): last argument needs to be a word, not bit, count
  uii = popcount_longs_exclude(pheno_c, sample_exclude, unfiltered_sample_ctl);
  if (!uii) {
    logerrprint("Error: DFAM test requires at least one case.\n");
    goto dfam_ret_INVALID_CMDLINE;
  }
  marker_exclude = marker_exclude_orig_autosomal;
  marker_ct = marker_ct_orig_autosomal;

  // PLINK 1.07 treats missing phenotypes as controls here
  if (bigstack_alloc_ul(unfiltered_sample_ctl, &pheno_nm)) {
    goto dfam_ret_NOMEM;
  }
  bitarr_invert_copy(sample_exclude, unfiltered_sample_ct, pheno_nm);
  if (is_set_test) {
    if (bigstack_alloc_ul(unfiltered_sample_ctl, &founder_pnm)) {
      goto dfam_ret_NOMEM;
    }
    memcpy(founder_pnm, pheno_nm, unfiltered_sample_ctl * sizeof(intptr_t));
    bitvec_and(founder_info, unfiltered_sample_ctl, founder_pnm);
    if (extract_set_union_unfiltered(sip, nullptr, unfiltered_marker_ct, marker_exclude_orig_autosomal, &marker_exclude, &marker_ct)) {
      goto dfam_ret_NOMEM;
    }
  }

  // no --mendel-duos support for now
  retval = get_trios_and_families(unfiltered_sample_ct, sample_exclude, sample_ct, founder_info, sex_nm, sex_male, sample_ids, max_sample_id_len, paternal_ids, max_paternal_id_len, maternal_ids, max_maternal_id_len, nullptr, &max_fid_len, nullptr, nullptr, &family_list, &family_ct, &trio_list, &trio_ct, &trio_error_lookup, 0, multigen);
  if (retval) {
    goto dfam_ret_1;
  }
#ifdef __LP64__
  if ((12 * sample_ct + 2 * family_ct) > 0xffffffffLLU) {
    logerrprint("Error: Too many samples and families for DFAM test.\n");
    goto dfam_ret_INVALID_CMDLINE;
  }
#endif
  if (get_sibship_info(unfiltered_sample_ct, sample_exclude, sample_ct, pheno_nm, founder_info, sample_ids, max_sample_id_len, max_fid_len, paternal_ids, max_paternal_id_len, maternal_ids, max_maternal_id_len, family_list, trio_list, family_ct, trio_ct, 0, &size_one_sibships, nullptr, nullptr, &fs_starts, &fss_contents, &sample_to_fss_idx, &fs_ct, nullptr, nullptr)) {
    goto dfam_ret_NOMEM;
  }
  // Prepare final family, sibship, and unrelated cluster data structures.
  // * Families with at least one affected child are processed using regular
  //   TDT logic when possible; however, when both parents have homozygous
  //   calls, or they aren't both genotyped, we fall back on sibship logic.
  //   (Families with no affected children are entirely excluded from the
  //   test.)
  // * Only sibships with at least one affected child and one unaffected child
  //   are considered.  (I.e. the sibship fallback never applies to families
  //   with only affected children.)
  // * Only unrelated clusters with at least one affected and one unaffected
  //   member are considered.
  // The data structures are optimized for the permutation test, since the
  // computation is nearly I/O-bound without it.  Phenotypes are permuted
  // within each sibship/unrelated cluster, while transmitted alleles are
  // permuted in case-containing families.
  if (bigstack_alloc_ul(unfiltered_sample_ctl, &dfam_sample_exclude) ||
      // shrink this later
      bigstack_alloc_ui(sample_ct + (sample_ct / 2), &dfam_iteration_order) ||
      bigstack_alloc_ui(sample_ct, &idx_to_uidx)) {
    goto dfam_ret_NOMEM;
  }
  fill_all_bits(unfiltered_sample_ct, dfam_sample_exclude);
  fill_idx_to_uidx(sample_exclude, unfiltered_sample_ct, sample_ct, idx_to_uidx);
  cur_dfam_ptr = dfam_iteration_order;
  for (fs_idx = 0; fs_idx < family_ct; fs_idx++) {
    // Scan for families with only case children.
    fssc_start = fs_starts[fs_idx] + 2;
    fssc_end = fs_starts[fs_idx + 1];
    cur_case_ct = 0;
    for (fssc_idx = fssc_start; fssc_idx < fssc_end; fssc_idx++) {
      cur_case_ct += is_set(pheno_c, idx_to_uidx[fss_contents[fssc_idx]]);
    }
    if (cur_case_ct == fssc_end - fssc_start) {
      family_all_case_children_ct++;
      // Could point to fss_contents, but I assume it's a better idea to
      // optimize the inner loop for data locality and linear access.
      // These family entries are temporarily stored as:
      // [0-1]: parent uidxs
      // [2]: number of children
      // [3...]: child uidxs
      // We collapse the indexes again later.
      sample_uidx = idx_to_uidx[fss_contents[fssc_start - 2]];
      clear_bit(sample_uidx, dfam_sample_exclude);
      *cur_dfam_ptr++ = sample_uidx;

      sample_uidx = idx_to_uidx[fss_contents[fssc_start - 1]];
      clear_bit(sample_uidx, dfam_sample_exclude);
      *cur_dfam_ptr++ = sample_uidx;

      *cur_dfam_ptr++ = cur_case_ct;
      for (fssc_idx = fssc_start; fssc_idx < fssc_end; fssc_idx++) {
	sample_uidx = idx_to_uidx[fss_contents[fssc_idx]];
	clear_bit(sample_uidx, dfam_sample_exclude);
	*cur_dfam_ptr++ = sample_uidx;
      }
    }
  }
  for (fs_idx = 0; fs_idx < family_ct; fs_idx++) {
    // Scan for families with at least one case and one control child.
    fssc_start = fs_starts[fs_idx] + 2;
    fssc_end = fs_starts[fs_idx + 1];
    cur_case_ct = 0;
    for (fssc_idx = fssc_start; fssc_idx < fssc_end; fssc_idx++) {
      cur_case_ct += is_set(pheno_c, idx_to_uidx[fss_contents[fssc_idx]]);
    }
    sibling_ct = fssc_end - fssc_start;
    if (cur_case_ct && (cur_case_ct != sibling_ct)) {
      family_mixed_ct++;
      sample_uidx = idx_to_uidx[fss_contents[fssc_start - 2]];
      clear_bit(sample_uidx, dfam_sample_exclude);
      *cur_dfam_ptr++ = sample_uidx;

      sample_uidx = idx_to_uidx[fss_contents[fssc_start - 1]];
      clear_bit(sample_uidx, dfam_sample_exclude);
      *cur_dfam_ptr++ = sample_uidx;

      *cur_dfam_ptr++ = sibling_ct;
      for (fssc_idx = fssc_start; fssc_idx < fssc_end; fssc_idx++) {
	sample_uidx = idx_to_uidx[fss_contents[fssc_idx]];
	clear_bit(sample_uidx, dfam_sample_exclude);
	*cur_dfam_ptr++ = sample_uidx;
      }
    }
  }
  for (; fs_idx < fs_ct; fs_idx++) {
    // Scan for sibships with at least one case and one control.
    fssc_start = fs_starts[fs_idx];
    fssc_end = fs_starts[fs_idx + 1];
    cur_case_ct = 0;
    for (fssc_idx = fssc_start; fssc_idx < fssc_end; fssc_idx++) {
      cur_case_ct += is_set(pheno_c, idx_to_uidx[fss_contents[fssc_idx]]);
    }
    sibling_ct = fssc_end - fssc_start;
    if (cur_case_ct && (cur_case_ct != sibling_ct)) {
      sibship_mixed_ct++;
      // [0]: sibling ct
      // [1...]: member uidxs
      *cur_dfam_ptr++ = sibling_ct;
      for (fssc_idx = fssc_start; fssc_idx < fssc_end; fssc_idx++) {
	sample_uidx = idx_to_uidx[fss_contents[fssc_idx]];
	clear_bit(sample_uidx, dfam_sample_exclude);
	*cur_dfam_ptr++ = sample_uidx;
      }
    }
  }
  if (!no_unrelateds) {
    if (bigstack_alloc_ui(sample_ct, &sample_to_cluster)) {
      goto dfam_ret_NOMEM;
    }
    // --within on an empty file actually causes --dfam to behave differently
    // (no unrelated cluster at all) than no --within at all (one big unrelated
    // cluster) in PLINK 1.07.  Replicate this for now.
    if (within_cmdflag) {
      if (fill_sample_to_cluster(unfiltered_sample_ct, sample_exclude, sample_ct, cluster_ct, cluster_map, cluster_starts, sample_to_cluster, nullptr)) {
	goto dfam_ret_NOMEM;
      }
    } else {
      fill_uint_zero(sample_ct, sample_to_cluster);
      cluster_ct = 1;
    }
    for (sample_idx = 0; sample_idx < sample_ct; sample_idx++) {
      // Remove families and size-2+ sibships.
      // bugfix: also remove size-1 sibships.
      if ((sample_to_fss_idx[sample_idx] != 0xffffffffU) || IS_SET(size_one_sibships, idx_to_uidx[sample_idx])) {
	sample_to_cluster[sample_idx] = 0xffffffffU;
      }
    }

    if (bigstack_calloc_ui(cluster_ct * 2, &cluster_ctrl_case_cts) ||
        bigstack_alloc_ui(cluster_ct, &cluster_write_idxs)) {
      goto dfam_ret_NOMEM;
    }
    for (sample_uidx = 0, sample_idx = 0; sample_idx < sample_ct; sample_uidx++, sample_idx++) {
      next_unset_unsafe_ck(sample_exclude, &sample_uidx);
      unrelated_cluster_idx = sample_to_cluster[sample_idx];
      if (unrelated_cluster_idx != 0xffffffffU) {
	cluster_ctrl_case_cts[2 * unrelated_cluster_idx + is_set(pheno_c, sample_uidx)] += 1;
      }
    }
    // Construct reduced clusters -> samples map.
    write_idx = 0;
    for (unrelated_cluster_idx = 0; unrelated_cluster_idx < cluster_ct; unrelated_cluster_idx++) {
      cur_ctrl_ct = cluster_ctrl_case_cts[2 * unrelated_cluster_idx];
      cur_case_ct = cluster_ctrl_case_cts[2 * unrelated_cluster_idx + 1];
      if (cur_ctrl_ct && cur_case_ct) {
	unrelated_cluster_ct++;
	uii = cur_ctrl_ct + cur_case_ct;
	cur_dfam_ptr[write_idx++] = uii;
	cluster_write_idxs[unrelated_cluster_idx] = write_idx;
	write_idx += uii;
      }
    }
    for (sample_uidx = 0, sample_idx = 0; sample_idx < sample_ct; sample_uidx++, sample_idx++) {
      next_unset_unsafe_ck(sample_exclude, &sample_uidx);
      unrelated_cluster_idx = sample_to_cluster[sample_idx];
      if (unrelated_cluster_idx != 0xffffffffU) {
        cur_ctrl_ct = cluster_ctrl_case_cts[2 * unrelated_cluster_idx];
	cur_case_ct = cluster_ctrl_case_cts[2 * unrelated_cluster_idx + 1];
	if (cur_ctrl_ct && cur_case_ct) {
	  uii = cluster_write_idxs[unrelated_cluster_idx];
	  cur_dfam_ptr[uii] = sample_uidx;
	  clear_bit(sample_uidx, dfam_sample_exclude);
	  cluster_write_idxs[unrelated_cluster_idx] = uii + 1;
	}
      }
    }
    cur_dfam_ptr = &(cur_dfam_ptr[write_idx]);
  }
  bigstack_reset((unsigned char*)idx_to_uidx);
  bigstack_shrink_top(dfam_iteration_order, (cur_dfam_ptr - dfam_iteration_order) * sizeof(int32_t));
  dfam_sample_ct = unfiltered_sample_ct - popcount_longs(dfam_sample_exclude, unfiltered_sample_ctl);
  if (!dfam_sample_ct) {
    // Everything downstream assumes at least one sample: the buffer-clearing
    // loop below indexes [dfam_sample_ctl2 * i - 1], and
    // copy_quaterarr_nonempty_subset_excl() asserts a nonempty subset.  A
    // release build has no assertions, so this used to write before the
    // buffer and shift a 64-bit value by 64.
    logerrprint("Error: No samples remain for --dfam after family-structure filtering.\n");
    goto dfam_ret_INVALID_CMDLINE;
  }
  dfam_sample_ctl2 = QUATERCT_TO_WORDCT(dfam_sample_ct);
  if (bigstack_alloc_ui(unfiltered_sample_ct, &sample_uidx_to_idx)) {
    goto dfam_ret_NOMEM;
  }
  fill_uidx_to_idx(dfam_sample_exclude, unfiltered_sample_ct, dfam_sample_ct, sample_uidx_to_idx);
  cur_dfam_ptr = dfam_iteration_order;
  uii = family_all_case_children_ct + family_mixed_ct;
  for (fs_idx = 0; fs_idx < uii; fs_idx++) {
    *cur_dfam_ptr = sample_uidx_to_idx[*cur_dfam_ptr];
    cur_dfam_ptr++;
    *cur_dfam_ptr = sample_uidx_to_idx[*cur_dfam_ptr];
    cur_dfam_ptr++;
    sibling_ct = *cur_dfam_ptr++;
    for (sib_idx = 0; sib_idx < sibling_ct; sib_idx++) {
      *cur_dfam_ptr = sample_uidx_to_idx[*cur_dfam_ptr];
      cur_dfam_ptr++;
    }
  }
  uii = sibship_mixed_ct + unrelated_cluster_ct;
  for (fs_idx = 0; fs_idx < uii; fs_idx++) {
    sibling_ct = *cur_dfam_ptr++;
    for (sib_idx = 0; sib_idx < sibling_ct; sib_idx++) {
      *cur_dfam_ptr = sample_uidx_to_idx[*cur_dfam_ptr];
      cur_dfam_ptr++;
    }
  }
  bigstack_reset((unsigned char*)sample_uidx_to_idx);
  if (bigstack_alloc_ul(dfam_sample_ctl2, &dfam_pheno_c) ||
      bigstack_alloc_ul(unfiltered_sample_ctl2, &loadbuf_raw) ||
      bigstack_alloc_ul(unfiltered_sample_ctp1l2, &workbuf) ||
      bigstack_alloc_ul(MODEL_BLOCKSIZE * ((uintptr_t)dfam_sample_ctl2), &g_loadbuf)) {
    goto dfam_ret_NOMEM;
  }
  copy_bitarr_subset_excl(pheno_c, dfam_sample_exclude, unfiltered_sample_ct, dfam_sample_ct, dfam_pheno_c);
  loadbuf_raw[unfiltered_sample_ctl2 - 1] = 0;
  workbuf[unfiltered_sample_ctp1l2 - 1] = 0;
  for (ulii = 1; ulii <= MODEL_BLOCKSIZE; ulii++) {
    // defensive
    g_loadbuf[dfam_sample_ctl2 * ulii - 1] = 0;
  }
  // no X/haploid/MT, so no haploid filters

  if (fill_orig_chisq) {
    if (bigstack_alloc_d(marker_ct, &orig_chisq)) {
      goto dfam_ret_NOMEM;
    }
    g_orig_stat = orig_chisq;
  }

  ulii = 2 * max_marker_allele_len + plink_maxsnp + MAX_ID_SLEN + 256;
  if (ulii > textbuf_blen) {
    if (bigstack_alloc_c(ulii, &textbuf)) {
      goto dfam_ret_NOMEM;
    }
    textbuf_blen = ulii;
  }

  memcpy(outname_end, ".dfam", 6);
  if (fopen_checked(outname, "w", &outfile)) {
    goto dfam_ret_OPEN_FAIL;
  }
  LOGPRINTFWW5("Writing --dfam results to %s ... ", outname);
  fflush(stdout);
  snprintf(textbuf, textbuf_blen, " CHR %%%us   A1   A2      OBS      EXP        CHISQ            P \n", plink_maxsnp);
  fprintf(outfile, textbuf, "SNP");
  loop_end = marker_ct / 100;

  fputs("0%", stdout);
  fflush(stdout);
  chrom_fo_idx = 0xffffffffU;
  marker_uidx = next_unset_unsafe(marker_exclude, 0);
  if (fseeko(bedfile, bed_offset + ((uint64_t)marker_uidx) * unfiltered_sample_ct4, SEEK_SET)) {
    goto dfam_ret_READ_FAIL;
  }
  marker_idx = 0;
  do {
    // since X/haploid/MT is not supported, ignore chromosome boundaries in
    // this loop
    block_size = 0;
    block_end = marker_ct - marker_idx;
    if (block_end > MODEL_BLOCKSIZE) {
      block_end = MODEL_BLOCKSIZE;
    }
    do {
      if (load_raw2(unfiltered_sample_ct4, unfiltered_sample_ctl2m1, final_mask, bedfile, loadbuf_raw)) {
	goto dfam_ret_READ_FAIL;
      }
      if (IS_SET(marker_reverse, marker_uidx)) {
	reverse_loadbuf(unfiltered_sample_ct, (unsigned char*)loadbuf_raw);
      }
      erase_mendel_errors(unfiltered_sample_ct, loadbuf_raw, workbuf, sex_male, trio_error_lookup, trio_ct, 0, multigen);
      copy_quaterarr_nonempty_subset_excl(loadbuf_raw, dfam_sample_exclude, unfiltered_sample_ct, dfam_sample_ct, &(g_loadbuf[block_size * dfam_sample_ctl2]));
      mu_table[block_size++] = marker_uidx;
      if (marker_idx + block_size == marker_ct) {
	break;
      }
      marker_uidx++;
      if (IS_SET(marker_exclude, marker_uidx)) {
	marker_uidx = next_unset_ul_unsafe(marker_exclude, marker_uidx);
	if (fseeko(bedfile, bed_offset + ((uint64_t)marker_uidx) * unfiltered_sample_ct4, SEEK_SET)) {
	  goto dfam_ret_READ_FAIL;
	}
      }
    } while (block_size < block_end);
    // Calculate original chi-square values and write to disk:
    // 1. Iterate through nuclear families with only case children.  If both
    //    parents are not heterozygous, either parent has a missing call, or
    //    all children have missing calls, skip.  Otherwise,
    //      twice_numer          += 2 * [A1 allele count among kids] -
    //                              ([# of kids] * [parental A1 allele ct])
    //      quad_denom           += # of het parents
    //      total_count          += [A1 allele count among kids]
    //      twice_total_expected += [# of kids] * [parental A1 allele ct]
    // 2. Iterate through nuclear families with at least one case and at
    //    least one control child.  If all case children have missing calls,
    //    skip.  Otherwise, if both parents are not heterozygous, or either
    //    parent has a missing call, handle the children as in step 3.
    //    Otherwise,
    //      twice_numer          += 2 * [A1 allele count among case kids] -
    //                              ([# of case kids] * [parental A1 ct])
    //      quad_denom           += # of het parents
    //      total_count          += [A1 allele count among case kids]
    //      twice_total_expected += [# of case kids] * [parental A1 ct]
    // 3. Iterate through mixed sibships.  If all case siblings, or all
    //    control siblings, have missing genotypes, skip.  Otherwise (see
    //    lines 420-456 of PLINK 1.07 dfam.cpp),
    //      case_expected_hom_a1 := [case sib ct] * [sib hom A1 ct] /
    //                              [sib ct]
    //      case_expected_het    := [case sib ct] * [sib het ct] / [sib ct]
    //      case_var_hom_a1      := ([case sib ct] * [ctrl sib ct] *
    //                               [sib hom A1 ct] * [sib non-hom-A1]) /
    //                              ([sib ct] * [sib ct] * ([sib ct - 1]))
    //      case_var_het         := ([case sib ct] * [ctrl sib ct] *
    //                               [sib het ct] * [sib non-het]) /
    //                              ([sib ct] * [sib ct] * ([sib ct - 1]))
    //      case_neg_covar       := ([case sib ct] * [ctrl sib ct] *
    //      (between case hom a1     [sib hom A1 ct] * [sib het ct]) /
    //       and case het cts)      ([sib ct] * [sib ct] * ([sib ct] - 1))
    //      case_expected_a1_ct  := 2 * case_expected_hom_a1 +
    //                              case_expected_het
    //      case_var_a1_ct       := 4 * case_var_hom_a1 + case_var_het -
    //                              4 * case_neg_covar
    //      numer          += case_a1_ct - case_expected_a1_ct
    //      denom          += case_var_a1_ct
    //      total_count    += case_a1_ct
    //      total_expected += case_expected_a1_ct
    //    Shortcut when all genotypes are identical (this is common):
    //      total_count    += case_a1_ct
    //      total_expected += case_a1_ct
    //      We could entirely skip this instead, but that would lead to a
    //      different output file than 1.07.
    // 4. Iterate through clusters of unrelateds.  If all genotypes are
    //    missing or identical, skip.  Otherwise (see lines 557-571 of
    //    dfam.cpp),
    //      case_expected_a1_ct := [case ct] * [A1 ct] / [cluster size]
    //      case_var_a1_ct      := ([case ct] * [ctrl ct]
    //                              [A1 ct] * [A2 ct]) /
    //                             (([clst size]^2) * (2 * [clst size] - 1))
    //      numer          += case_a1_ct - case_expected_a1_ct
    //      denom          += case_var_a1_ct
    //      total_count    += case_a1_ct
    //      total_expected += case_expected_a1_ct
    for (marker_bidx = 0; marker_bidx < block_size; marker_bidx++) {
      marker_uidx2 = mu_table[marker_bidx];
      // marker_idx_to_uidx[marker_idx + marker_bidx] = marker_uidx2;
      loadbuf_ptr = &(g_loadbuf[marker_bidx * dfam_sample_ctl2]);
      cur_dfam_ptr = dfam_iteration_order;
      twice_numer = 0;
      quad_denom = 0;
      total_count = 0;
      numer = 0.0;
      denom = 0.0;
      twice_total_expected = 0;
      total_expected = 0;
      for (fs_idx = 0; fs_idx < family_all_case_children_ct; fs_idx++) {
        paternal_id = *cur_dfam_ptr++;
        maternal_id = *cur_dfam_ptr++;
        sibling_ct = *cur_dfam_ptr++;
        paternal_geno = EXTRACT_2BIT_GENO(loadbuf_ptr, paternal_id);
        maternal_geno = EXTRACT_2BIT_GENO(loadbuf_ptr, maternal_id);
        parental_a1_ct = dfam_allele_ct_table[paternal_geno * 4 + maternal_geno];
        if (!parental_a1_ct) {
          cur_dfam_ptr = &(cur_dfam_ptr[sibling_ct]);
          continue;
        }
        cur_case_ct = 0;
        case_a1_ct = 0;
        for (sib_idx = 0; sib_idx < sibling_ct; sib_idx++) {
          sample_idx = *cur_dfam_ptr++;
          cur_geno = EXTRACT_2BIT_GENO(loadbuf_ptr, sample_idx);
          if (cur_geno == 1) {
            continue;
          }
          cur_case_ct++;
          case_a1_ct += (4 - cur_geno) / 2;
        }
        if (cur_case_ct) {
          twice_numer += (int32_t)(2 * case_a1_ct) - (int32_t)(cur_case_ct * parental_a1_ct);
          quad_denom += (2 - (parental_a1_ct & 1)) * cur_case_ct;
          total_count += case_a1_ct;
          twice_total_expected += cur_case_ct * parental_a1_ct;
        }
      }
      for (fs_idx = 0; fs_idx < family_mixed_ct; fs_idx++) {
        paternal_id = *cur_dfam_ptr++;
        maternal_id = *cur_dfam_ptr++;
        sibling_ct = *cur_dfam_ptr++;
        paternal_geno = EXTRACT_2BIT_GENO(loadbuf_ptr, paternal_id);
        maternal_geno = EXTRACT_2BIT_GENO(loadbuf_ptr, maternal_id);
        parental_a1_ct = dfam_allele_ct_table[paternal_geno * 4 + maternal_geno];
        cur_case_ct = 0;
        cur_ctrl_ct = 0;
        case_hom_a1_ct = 0;
        case_het_ct = 0;
        ctrl_hom_a1_ct = 0;
        ctrl_het_ct = 0;
        for (sib_idx = 0; sib_idx < sibling_ct; sib_idx++) {
          sample_idx = *cur_dfam_ptr++;
          cur_geno = EXTRACT_2BIT_GENO(loadbuf_ptr, sample_idx);
          if (cur_geno == 1) {
            continue;
          }
          if (IS_SET(dfam_pheno_c, sample_idx)) {
            cur_case_ct++;
            if (cur_geno != 3) {
      	if (cur_geno == 2) {
      	  case_het_ct++;
      	} else {
      	  case_hom_a1_ct++;
      	}
            }
          } else {
            cur_ctrl_ct++;
            if (cur_geno != 3) {
      	if (cur_geno == 2) {
                ctrl_het_ct++;
      	} else {
      	  ctrl_hom_a1_ct++;
      	}
            }
          }
        }
        if (!cur_case_ct) {
          continue;
        }
        if (!parental_a1_ct) {
          dfam_sibship_calc(cur_case_ct, case_hom_a1_ct, case_het_ct, cur_ctrl_ct, ctrl_hom_a1_ct, ctrl_het_ct, &total_count, &numer, &denom, &total_expected);
        } else {
          case_a1_ct = 2 * case_hom_a1_ct + case_het_ct;
          twice_numer += (int32_t)(2 * case_a1_ct) - (int32_t)(cur_case_ct * parental_a1_ct);
          quad_denom += (2 - (parental_a1_ct & 1)) * cur_case_ct;
          total_count += case_a1_ct;
          twice_total_expected += cur_case_ct * parental_a1_ct;
        }
      }
      numer += 0.5 * ((double)twice_numer);
      denom += 0.25 * ((double)quad_denom);
      total_expected += 0.5 * ((double)twice_total_expected);
      for (fs_idx = 0; fs_idx < sibship_mixed_ct; fs_idx++) {
        sibling_ct = *cur_dfam_ptr++;
        cur_case_ct = 0;
        cur_ctrl_ct = 0;
        case_hom_a1_ct = 0;
        case_het_ct = 0;
        ctrl_hom_a1_ct = 0;
        ctrl_het_ct = 0;
        for (sib_idx = 0; sib_idx < sibling_ct; sib_idx++) {
          sample_idx = *cur_dfam_ptr++;
          cur_geno = EXTRACT_2BIT_GENO(loadbuf_ptr, sample_idx);
          if (cur_geno == 1) {
            continue;
          }
          if (IS_SET(dfam_pheno_c, sample_idx)) {
            cur_case_ct++;
            if (cur_geno != 3) {
      	if (cur_geno == 2) {
      	  case_het_ct++;
      	} else {
      	  case_hom_a1_ct++;
      	}
            }
          } else {
            cur_ctrl_ct++;
            if (cur_geno != 3) {
      	if (cur_geno == 2) {
                ctrl_het_ct++;
      	} else {
      	  ctrl_hom_a1_ct++;
      	}
            }
          }
        }
        if (!cur_case_ct) {
          continue;
        }
        dfam_sibship_calc(cur_case_ct, case_hom_a1_ct, case_het_ct, cur_ctrl_ct, ctrl_hom_a1_ct, ctrl_het_ct, &total_count, &numer, &denom, &total_expected);
      }
      for (unrelated_cluster_idx = 0; unrelated_cluster_idx < unrelated_cluster_ct; unrelated_cluster_idx++) {
        sibling_ct = *cur_dfam_ptr++; // not actually siblings
        cur_case_ct = 0;
        cur_ctrl_ct = 0;
        case_hom_a1_ct = 0;
        case_het_ct = 0;
        ctrl_hom_a1_ct = 0;
        ctrl_het_ct = 0;
        for (sib_idx = 0; sib_idx < sibling_ct; sib_idx++) {
          sample_idx = *cur_dfam_ptr++;
          cur_geno = EXTRACT_2BIT_GENO(loadbuf_ptr, sample_idx);
          if (cur_geno == 1) {
            continue;
          }
          if (IS_SET(dfam_pheno_c, sample_idx)) {
            cur_case_ct++;
            if (cur_geno != 3) {
      	if (cur_geno == 2) {
      	  case_het_ct++;
      	} else {
      	  case_hom_a1_ct++;
      	}
            }
          } else {
            cur_ctrl_ct++;
            if (cur_geno != 3) {
      	if (cur_geno == 2) {
      	  ctrl_het_ct++;
      	} else {
      	  ctrl_hom_a1_ct++;
      	}
            }
          }
        }
        case_a1_ct = 2 * case_hom_a1_ct + case_het_ct;
        hom_a1_ct = case_hom_a1_ct + ctrl_hom_a1_ct;
        het_ct = case_het_ct + ctrl_het_ct;
        uii = cur_case_ct + cur_ctrl_ct;
        if ((uii <= 1) || ((!hom_a1_ct) && (!het_ct)) || (hom_a1_ct == uii) || (het_ct == uii)) {
          continue;
        }
        total_count += case_a1_ct;
        if ((!cur_case_ct) || (!cur_ctrl_ct)) {
          total_expected += (double)((int32_t)case_a1_ct);
          continue;
        }
        dxx = ((double)((int32_t)uii));
        case_proportion = ((double)((int32_t)cur_case_ct)) / dxx;
        ujj = 2 * hom_a1_ct + het_ct;
        case_expected_a1_ct = case_proportion * ((double)((int32_t)ujj));
        case_var_a1_ct = case_expected_a1_ct * ((double)((int32_t)(2 * uii - ujj))) * ((double)((int32_t)cur_ctrl_ct)) / (dxx * (2 * dxx - 1));
        numer += case_a1_ct - case_expected_a1_ct;
        denom += case_var_a1_ct;
        total_expected += case_expected_a1_ct;
      }
      chisq = numer * numer / denom;
      if (fill_orig_chisq) {
        orig_chisq[marker_idx + marker_bidx] = chisq;
      }
      pval = chiprob_p(chisq, 1);
      if ((pfilter == 2.0) || ((pval <= pfilter) && (pval >= 0.0))) {
        wptr = width_force(4, textbuf, chrom_name_write(chrom_info_ptr, get_variant_chrom(chrom_info_ptr, marker_uidx2), textbuf));
        *wptr++ = ' ';
        wptr = fw_strcpy(plink_maxsnp, &(marker_ids[marker_uidx2 * max_marker_id_len]), wptr);
        *wptr++ = ' ';
        wptr = fw_strcpy(4, marker_allele_ptrs[2 * marker_uidx2], wptr);
        *wptr++ = ' ';
        wptr = fw_strcpy(4, marker_allele_ptrs[2 * marker_uidx2 + 1], wptr);
        *wptr++ = ' ';
        wptr = uint32toa_w8x(total_count, ' ', wptr);
        wptr = dtoa_g_wxp4x(total_expected, 8, ' ', wptr);
        if (denom != 0.0) {
          wptr = dtoa_g_wxp4x(chisq, 12, ' ', wptr);
          wptr = dtoa_g_wxp4(pval, 12, wptr);
        } else {
          wptr = memcpya(wptr, "          NA           NA", 25);
        }
        wptr = memcpya(wptr, " \n", 2);
        if (fwrite_checked(textbuf, wptr - textbuf, outfile)) {
          goto dfam_ret_WRITE_FAIL;
        }
      }
    }
    marker_idx += block_size;
    if (marker_idx >= loop_end) {
      if (marker_idx < marker_ct) {
	if (pct >= 10) {
	  putc_unlocked('\b', stdout);
	}
        pct = (marker_idx * 100LLU) / marker_ct;
	printf("\b\b%u%%", pct);
	fflush(stdout);
	loop_end = (((uint64_t)pct + 1LLU) * marker_ct) / 100;
      }
    }
  } while (marker_idx < marker_ct);
  if (pct >= 10) {
    putc_unlocked('\b', stdout);
  }
  fputs("\b\b", stdout);
  logprint("done.\n");
  if (fclose_null(&outfile)) {
    goto dfam_ret_WRITE_FAIL;
  }
  if (!is_set_test) {
    if (mtest_adjust) {
      if (bigstack_alloc_ui(marker_ct, &idx_to_uidx)) {
	goto dfam_ret_NOMEM;
      }
      fill_idx_to_uidx(marker_exclude, unfiltered_marker_ct, marker_ct, idx_to_uidx);
      retval = multcomp(outname, outname_end, idx_to_uidx, marker_ct, marker_ids, max_marker_id_len, plink_maxsnp, chrom_info_ptr, orig_chisq, pfilter, output_min_p, mtest_adjust, 0, adjust_lambda, nullptr, nullptr);
      if (retval) {
	goto dfam_ret_1;
      }
      bigstack_reset(idx_to_uidx);
    }
    if (do_perms_nst) {
      retval = dfam_perm(threads, bedfile, bed_offset, outname, outname_end, pfilter, unfiltered_marker_ct, marker_exclude, marker_ct, marker_ids, max_marker_id_len, plink_maxsnp, marker_reverse, unfiltered_sample_ct, sex_male, chrom_info_ptr, dfam_sample_exclude, dfam_sample_ct, dfam_pheno_c, dfam_iteration_order, family_all_case_children_ct, family_mixed_ct, sibship_mixed_ct, unrelated_cluster_ct, orig_chisq, trio_error_lookup, trio_ct, multigen, fam_ip->dfam_modifier, fam_ip->dfam_mperm_val, apip, mperm_save, perm_batch_size);
      if (retval) {
	goto dfam_ret_1;
      }
    }
  }

  while (0) {
  dfam_ret_NOMEM:
    retval = RET_NOMEM;
    break;
  dfam_ret_OPEN_FAIL:
    retval = RET_OPEN_FAIL;
    break;
  dfam_ret_READ_FAIL:
    retval = RET_READ_FAIL;
    break;
  dfam_ret_WRITE_FAIL:
    retval = RET_WRITE_FAIL;
    break;
  dfam_ret_INVALID_CMDLINE:
    retval = RET_INVALID_CMDLINE;
    break;
  }
 dfam_ret_1:
  bigstack_reset(bigstack_mark);
  fclose_cond(outfile);
  fclose_cond(outfile_msa);
  return retval;
}

void uint32_permute(uint32_t* perm_arr, uint32_t* precomputed_mods, sfmt_t* sfmtp, uint32_t ct) {
  // Sets perm_arr[0..(ct-1)] to a random permutation of 0..(ct-1).  Assumes
  // ct >= 2.
  // Will probably go into plink_common at some point.
  uint32_t write_idx;
  uint32_t lbound;
  uint32_t urand;
  perm_arr[0] = 0;
  for (write_idx = 1; write_idx < ct; write_idx++) {
    lbound = *precomputed_mods++;
    do {
      urand = sfmt_genrand_uint32(sfmtp);
    } while (urand < lbound);
    // integer modulus is slow.  some of the other permutation generators
    // handle many at once, in a manner that allows magic number divide to be
    // employed efficiently.
    urand %= write_idx + 1;
    perm_arr[write_idx] = perm_arr[urand];
    perm_arr[urand] = write_idx;
  }
}

void qfam_compute_bw(uintptr_t* loadbuf, uintptr_t sample_ct, uint32_t* fs_starts, uint32_t* fss_contents, uint32_t* sample_lm_to_fss_idx, uintptr_t* lm_eligible, uintptr_t* lm_within2_founder, uint32_t family_ct, uint32_t fs_ct, uint32_t singleton_ct, uint32_t lm_ct, uintptr_t* nm_fss, uintptr_t* nm_lm, double* pheno_d2, double qt_sum_all, double qt_ssq_all, double* qfam_b, double* qfam_w, double* qt_sum_ptr, double* qt_ssq_ptr) {
  uint32_t* fs_starts_ptr = fs_starts;
  double qt_sum = qt_sum_all;
  double qt_ssq = qt_ssq_all;
  uint32_t fss_ct = fs_ct + singleton_ct;
  uint32_t* fss_ptr;
  uint32_t* fss_end;
  uintptr_t ulii;
  uintptr_t uljj;
  double dxx;
  uint32_t cur_idx;
  uint32_t cur_start;
  uint32_t cur_end;
  uint32_t sib_ct;
  uint32_t sample_uidx;
  uint32_t sample_idx;
  uint32_t fss_idx;
  uint32_t uii;
  fill_all_bits(fss_ct, nm_fss);
  cur_start = *fs_starts_ptr++;
  for (cur_idx = 0; cur_idx < family_ct; cur_idx++) {
    cur_end = *fs_starts_ptr++;
    sample_uidx = fss_contents[cur_start];
    uii = fss_contents[cur_start + 1];
    ulii = EXTRACT_2BIT_GENO(loadbuf, sample_uidx);
    uljj = EXTRACT_2BIT_GENO(loadbuf, uii);
    if ((ulii != 1) && (uljj != 1)) {
      // both parents nonmissing
      qfam_b[cur_idx] = 0.5 * (double)(4 - ((intptr_t)((ulii + (ulii == 0)) + (uljj + (uljj == 0)))));
    } else {
      // check siblings
      sib_ct = cur_end - cur_start - 2;
      fss_ptr = &(fss_contents[cur_start + 2]);
      fss_end = &(fss_contents[cur_end]);
      uljj = 0;
      do {
        sample_uidx = *fss_ptr++;
        ulii = EXTRACT_2BIT_GENO(loadbuf, sample_uidx);
        if (ulii != 1) {
          uljj += ulii + (ulii == 0);
	} else {
	  sib_ct--;
	}
      } while (fss_ptr < fss_end);
      if (sib_ct) {
        qfam_b[cur_idx] = ((double)((intptr_t)(2 * (uintptr_t)sib_ct) - ((intptr_t)uljj))) / ((double)((int32_t)sib_ct));
      } else {
	clear_bit(cur_idx, nm_fss);
      }
    }
    cur_start = cur_end;
  }
  fss_ptr = &(fss_contents[cur_start]);
  for (; cur_idx < fs_ct; cur_idx++) {
    // sibships
    cur_end = *fs_starts_ptr++;
    sib_ct = cur_end - cur_start;
    fss_end = &(fss_contents[cur_end]);
    uljj = 0;
    do {
      sample_uidx = *fss_ptr++;
      ulii = EXTRACT_2BIT_GENO(loadbuf, sample_uidx);
      if (ulii != 1) {
        uljj += ulii + (ulii == 0);
      } else {
        sib_ct--;
      }
    } while (fss_ptr < fss_end);
    if (sib_ct) {
      qfam_b[cur_idx] = ((double)((intptr_t)(2 * (uintptr_t)sib_ct) - ((intptr_t)uljj))) / ((double)((int32_t)sib_ct));
    } else {
      clear_bit(cur_idx, nm_fss);
    }
    cur_start = cur_end;
  }
  for (; cur_idx < fss_ct; cur_idx++) {
    // singletons
    sample_uidx = *fss_ptr++;
    ulii = EXTRACT_2BIT_GENO(loadbuf, sample_uidx);
    if (ulii != 1) {
      qfam_b[cur_idx] = (double)(2 - (intptr_t)(ulii + (ulii == 0)));
    } else {
      clear_bit(cur_idx, nm_fss);
    }
  }
  fill_all_bits(lm_ct, nm_lm);
  for (sample_uidx = 0, sample_idx = 0; sample_idx < lm_ct; sample_uidx++, sample_idx++) {
    next_set_unsafe_ck(lm_eligible, &sample_uidx);
    ulii = EXTRACT_2BIT_GENO(loadbuf, sample_uidx);
    if (ulii != 1) {
      fss_idx = sample_lm_to_fss_idx[sample_idx];
      if (!is_set(nm_fss, fss_idx)) {
	goto qfam_compute_bw_skip;
      }
      if (lm_within2_founder && is_set(lm_within2_founder, sample_uidx)) {
	uii = fs_starts[fss_idx];
	if (fss_contents[uii] == sample_uidx) {
	  uii = fss_contents[uii + 1];
	} else {
	  // assert: fss_contents[uii + 1] == sample_uidx
          uii = fss_contents[uii];
	}
        if (EXTRACT_2BIT_GENO(loadbuf, uii) == 1) {
	  goto qfam_compute_bw_skip;
	}
      }
      qfam_w[sample_idx] = ((double)(2 - (intptr_t)(ulii + (ulii == 0)))) - qfam_b[fss_idx];
    } else {
    qfam_compute_bw_skip:
      dxx = pheno_d2[sample_idx];
      qt_sum -= dxx;
      qt_ssq -= dxx * dxx;
      clear_bit(sample_idx, nm_lm);
    }
  }
  // 1.07 also excludes the nonmissing parent when only one out of two parents
  // are genotyped, and no kids are (even when said parent has their own
  // genotyped parents, etc.).  We don't do this.
  *qt_sum_ptr = qt_sum;
  *qt_ssq_ptr = qt_ssq;
}

void flip_precalc(uint32_t lm_ct, double* qfam_w, double* pheno_d2, uintptr_t* nm_lm, double* geno_sum_ptr, double* geno_ssq_ptr, double* qt_g_prod_ptr) {
  // --qfam{-parents} optimizations:
  // * geno_ssq is constant, so we precompute it.
  // * The inner loop can also skip W=0 samples.  So we clear those nm_lm bits.
  // * We can also precompute geno_sum and qt_g_prod under the assumption of no
  //   flips, and then patch them for each flip
  double geno_sum = 0.0;
  double geno_ssq = 0.0;
  double qt_g_prod = 0.0;
  double cur_geno;
  uint32_t sample_idx;
  for (sample_idx = 0; sample_idx < lm_ct; sample_idx++) {
    if (!is_set(nm_lm, sample_idx)) {
      sample_idx = next_set(nm_lm, sample_idx, lm_ct);
      if (sample_idx == lm_ct) {
	break;
      }
    }
    cur_geno = qfam_w[sample_idx];
    if (fabs(cur_geno) < SMALL_EPSILON) {
      clear_bit(sample_idx, nm_lm);
    } else {
      geno_sum += cur_geno;
      geno_ssq += cur_geno * cur_geno;
      qt_g_prod += cur_geno * pheno_d2[sample_idx];
    }
  }
  *geno_sum_ptr = geno_sum * 0.5;
  *geno_ssq_ptr = geno_ssq;
  *qt_g_prod_ptr = qt_g_prod * 0.5;
}

static uint32_t qfam_pheno_constant(const uintptr_t* nm_lm, const double* pheno_d2, uint32_t lm_ct) {
  // Whether every sample in the current variant's regression has the same
  // phenotype.  nm_lm must not have been processed by flip_precalc() yet.
  uint32_t first_idx = next_set(nm_lm, 0, lm_ct);
  uint32_t sample_idx;
  for (sample_idx = first_idx + 1; sample_idx < lm_ct; sample_idx++) {
    if (is_set(nm_lm, sample_idx) && (pheno_d2[sample_idx] != pheno_d2[first_idx])) {
      return 0;
    }
  }
  return 1;
}

static double* qfam_recenter_pheno(const uintptr_t* nm_lm, const double* pheno_raw, double qt_ssq_all, uint32_t lm_ct, uint32_t nind, double* pheno_d2, double* pheno_buf, double* qt_sum_ptr, double* qt_ssq_ptr) {
  // pheno_d2[] is centered across all lm_ct samples.  If samples missing from
  // the current variant's regression account for most of the variance, that
  // isn't good enough: cancellation error becomes significant.  In that case,
  // this centers the included samples' phenotypes, and updates the sums.
  // Returns the phenotype array to use.  nm_lm must not have been processed by
  // flip_precalc() yet.
  double qt_sum = *qt_sum_ptr;
  double qt_ssq;
  double qt_mean;
  double dxx;
  uint32_t sample_idx;
  uint32_t uii;
  if ((nind == lm_ct) || (nind < 3) || ((*qt_ssq_ptr) - qt_sum * qt_sum / ((double)((int32_t)nind)) > 0.01 * qt_ssq_all)) {
    return pheno_d2;
  }
  qt_sum = 0.0;
  for (sample_idx = 0, uii = 0; uii < nind; sample_idx++, uii++) {
    next_set_unsafe_ck(nm_lm, &sample_idx);
    qt_sum += pheno_raw[sample_idx];
  }
  qt_mean = qt_sum / ((double)((int32_t)nind));
  qt_sum = 0.0;
  qt_ssq = 0.0;
  for (sample_idx = 0, uii = 0; uii < nind; sample_idx++, uii++) {
    next_set_unsafe_ck(nm_lm, &sample_idx);
    dxx = pheno_raw[sample_idx] - qt_mean;
    pheno_buf[sample_idx] = dxx;
    qt_sum += dxx;
    qt_ssq += dxx * dxx;
  }
  *qt_sum_ptr = qt_sum;
  *qt_ssq_ptr = qt_ssq;
  return pheno_buf;
}

// When a centered sum of squares is smaller than this multiple of the
// corresponding uncentered sum of squares, it may be dominated by accumulated
// rounding error, so we switch to a slower but more accurate computation.
#define QFAM_SUSPICIOUS_SSQ_RATIO 1e-6

static inline double qfam_get_geno(uint32_t test_type, const uint32_t* sample_lm_to_fss_idx, const double* qfam_b, const double* qfam_w, const uint32_t* qfam_permute, const uintptr_t* qfam_flip, uint32_t sample_idx) {
  uint32_t fss_idx;
  if (test_type & (QFAM_WITHIN1 | QFAM_WITHIN2)) {
    return is_set(qfam_flip, sample_idx)? (-qfam_w[sample_idx]) : qfam_w[sample_idx];
  }
  fss_idx = qfam_permute[sample_lm_to_fss_idx[sample_idx]];
  if (test_type != QFAM_TOTAL) {
    return qfam_b[fss_idx];
  }
  return is_set(qfam_flip, fss_idx)? (qfam_b[fss_idx] - qfam_w[sample_idx]) : (qfam_b[fss_idx] + qfam_w[sample_idx]);
}

static uint32_t qfam_regress_accurate(uint32_t test_type, uint32_t nind, const uint32_t* sample_lm_to_fss_idx, const uintptr_t* nm_lm_all, const double* pheno_raw, const double* qfam_b, const double* qfam_w, const uint32_t* qfam_permute, const uintptr_t* qfam_flip, double* beta_ptr, double* tstat_ptr) {
  // Slow path of qfam_regress(), for constant genotypes and (almost) exact
  // fits.  This computes residuals directly, so the only rounding error that
  // matters is that of individual residuals; it doesn't increase with sample
  // size.
  double nind_recip = 1.0 / ((double)((int32_t)nind));
  double qt_center = 0.0;
  double geno_center = 0.0;
  double qt_abs_mean = 0.0;
  double geno_abs_mean = 0.0;
  double geno_min = INFINITY;
  double geno_max = -INFINITY;
  double beta = 0.0;
  double resid_ssq = 0.0;
  double geno_ssq = 0.0;
  double resid_mean = 0.0;
  double geno_mean = 0.0;
  double geno_sum;
  double resid_sum;
  double resid_g_prod;
  double cur_geno;
  double dxx;
  double dyy;
  uint32_t is_exact = 1;
  uint32_t pass_idx;
  uint32_t sample_idx;
  uint32_t uii;
  for (sample_idx = 0, uii = 0; uii < nind; sample_idx++, uii++) {
    next_set_unsafe_ck(nm_lm_all, &sample_idx);
    cur_geno = qfam_get_geno(test_type, sample_lm_to_fss_idx, qfam_b, qfam_w, qfam_permute, qfam_flip, sample_idx);
    qt_center += pheno_raw[sample_idx];
    geno_center += cur_geno;
    qt_abs_mean += fabs(pheno_raw[sample_idx]);
    geno_abs_mean += fabs(cur_geno);
    if (cur_geno < geno_min) {
      geno_min = cur_geno;
    }
    if (cur_geno > geno_max) {
      geno_max = cur_geno;
    }
  }
  if (geno_max - geno_min < SMALL_EPSILON) {
    return 1;
  }
  // These two don't need to be exact.
  qt_center *= nind_recip;
  geno_center *= nind_recip;
  qt_abs_mean *= nind_recip;
  geno_abs_mean *= nind_recip;
  // First pass gets an initial estimate of beta; the others correct it (and
  // the means), based on the residuals.
  for (pass_idx = 0; pass_idx < 3; pass_idx++) {
    geno_sum = 0.0;
    geno_ssq = 0.0;
    resid_sum = 0.0;
    resid_ssq = 0.0;
    resid_g_prod = 0.0;
    is_exact = 1;
    for (sample_idx = 0, uii = 0; uii < nind; sample_idx++, uii++) {
      next_set_unsafe_ck(nm_lm_all, &sample_idx);
      cur_geno = qfam_get_geno(test_type, sample_lm_to_fss_idx, qfam_b, qfam_w, qfam_permute, qfam_flip, sample_idx);
      dxx = cur_geno - geno_center - geno_mean;
      dyy = pheno_raw[sample_idx] - qt_center - resid_mean - beta * dxx;
      geno_sum += dxx;
      geno_ssq += dxx * dxx;
      resid_sum += dyy;
      resid_ssq += dyy * dyy;
      resid_g_prod += dxx * dyy;
      // Allow for an error of 16 * 2^{-52} times the magnitude of the operands.
      // (This includes inexact representation of the phenotypes.)  The means
      // account for error in the intercept.
      if (fabs(dyy) > (16 * 2.220446049250313e-16) * (fabs(pheno_raw[sample_idx]) + qt_abs_mean + fabs(beta) * (fabs(cur_geno) + geno_abs_mean))) {
        is_exact = 0;
      }
    }
    if (pass_idx < 2) {
      beta += (resid_g_prod - resid_sum * geno_sum * nind_recip) / (geno_ssq - geno_sum * geno_sum * nind_recip);
      resid_mean += resid_sum * nind_recip;
      geno_mean += geno_sum * nind_recip;
    }
  }
  *beta_ptr = beta;
  // The fit is exact iff every residual can be explained by rounding error.
  // (Don't compare sums here: with enough samples, that would hide a small
  // number of genuine residuals.)
  if (is_exact) {
    *tstat_ptr = (beta < 0.0)? (-INFINITY) : INFINITY;
  } else {
    *tstat_ptr = beta * sqrt(((double)((int32_t)(nind - 2))) * geno_ssq / resid_ssq);
  }
  return 0;
}

static inline uint32_t qfam_regress(uint32_t test_type, uint32_t nind, uint32_t lm_ct, uint32_t* sample_lm_to_fss_idx, uintptr_t* nm_lm, uintptr_t* nm_lm_all, double* pheno_d2, double* pheno_raw, double* qfam_b, double* qfam_w, uint32_t* qfam_permute, uintptr_t* qfam_flip, double nind_recip, double qt_sum, double qt_ssq, double geno_sum, double geno_ssq, double qt_g_prod, double* beta_ptr, double* tstat_ptr) {
  // Returns 0 on success.  Caller is responsible for excluding constant
  // phenotypes.  t-statistic is +/-infinity when the fit is exact; this is
  // reported as NA for the original data, but still counts as more extreme
  // than any finite statistic during permutation.
  if (nind < 3) {
    return 1;
  }
  uint32_t sample_idx = 0;
  uint32_t sample_idx2 = 0;
  uintptr_t* ulptr;
  uintptr_t* ulptr2;
  uintptr_t cur_word;
  double cur_geno;
  double qt_mean;
  double geno_mean;
  double qt_var;
  double geno_var;
  double qt_g_covar;
  double beta;
  double dxx;
  uint32_t fss_idx;
  if (test_type & (QFAM_WITHIN1 | QFAM_WITHIN2)) {
    ulptr = nm_lm;
    ulptr2 = qfam_flip;
    for (; sample_idx < lm_ct; sample_idx += BITCT) {
      cur_word = (*ulptr++) & (*ulptr2++);
      while (cur_word) {
	sample_idx2 = sample_idx + CTZLU(cur_word);
	dxx = -qfam_w[sample_idx2];
	geno_sum += dxx;
	qt_g_prod += dxx * pheno_d2[sample_idx2];
	cur_word &= cur_word - 1;
      }
    }
    geno_sum *= 2;
    qt_g_prod *= 2;
  } else {
    for (; sample_idx2 < nind; sample_idx++) {
      next_set_unsafe_ck(nm_lm, &sample_idx);
      fss_idx = qfam_permute[sample_lm_to_fss_idx[sample_idx]];
      cur_geno = qfam_b[fss_idx];
      if (test_type == QFAM_TOTAL) {
	dxx = qfam_w[sample_idx];
	if (is_set(qfam_flip, fss_idx)) {
	  cur_geno -= dxx;
	} else {
	  cur_geno += dxx;
	}
      }
      geno_sum += cur_geno;
      geno_ssq += cur_geno * cur_geno;
      qt_g_prod += cur_geno * pheno_d2[sample_idx];
      sample_idx2++;
    }
  }
  qt_mean = qt_sum * nind_recip;
  geno_mean = geno_sum * nind_recip;
  dxx = 1.0 / ((double)((int32_t)(nind - 1)));
  qt_var = (qt_ssq - qt_sum * qt_mean) * dxx;
  geno_var = geno_ssq - geno_sum * geno_mean;
  if (geno_var <= geno_ssq * QFAM_SUSPICIOUS_SSQ_RATIO) {
    return qfam_regress_accurate(test_type, nind, sample_lm_to_fss_idx, nm_lm_all, pheno_raw, qfam_b, qfam_w, qfam_permute, qfam_flip, beta_ptr, tstat_ptr);
  }
  geno_var *= dxx;

  qt_g_covar = (qt_g_prod - qt_sum * geno_mean) * dxx;
  dxx = 1.0 / geno_var;
  beta = qt_g_covar * dxx;
  dxx = qt_var * dxx - beta * beta;
  if (dxx * geno_var * ((double)((int32_t)(nind - 1))) <= qt_ssq * QFAM_SUSPICIOUS_SSQ_RATIO) {
    return qfam_regress_accurate(test_type, nind, sample_lm_to_fss_idx, nm_lm_all, pheno_raw, qfam_b, qfam_w, qfam_permute, qfam_flip, beta_ptr, tstat_ptr);
  }
  *beta_ptr = beta;
  *tstat_ptr = beta * sqrt(((double)((int32_t)(nind - 2))) / dxx);
  return 0;
}

THREAD_RET_TYPE qfam_thread(void* arg) {
  uintptr_t tidx = (uintptr_t)arg;
  uint32_t qfam_thread_ct = g_xfam_thread_ct;
  uint32_t fs_ct = g_fs_ct;
  uint32_t lm_ct = g_lm_ct;
  uint32_t singleton_ct = g_singleton_ct;
  uint32_t fss_ct = fs_ct + singleton_ct;
  uint32_t fss_ctl = BITCT_TO_WORDCT(fss_ct);
  uint32_t lm_ctl = BITCT_TO_WORDCT(lm_ct);
  uint32_t test_type = g_test_type;
  uint32_t only_within = (test_type & (QFAM_WITHIN1 | QFAM_WITHIN2))? 1 : 0;
  uintptr_t* lm_eligible = g_lm_eligible;
  uintptr_t* lm_within2_founder = g_lm_within2_founder;
  uintptr_t* qfam_flip = g_qfam_flip;
  uintptr_t* nm_fss = &(g_nm_fss[tidx * round_up_pow2(fss_ctl, CACHELINE_WORD)]);
  uintptr_t* nm_lm = &(g_nm_lm[tidx * round_up_pow2(lm_ctl, CACHELINE_WORD)]);
  uintptr_t* nm_lm_all = &(g_nm_lm_all[tidx * round_up_pow2(lm_ctl, CACHELINE_WORD)]);
  double* qfam_b = &(g_qfam_b[tidx * round_up_pow2(fss_ct, CACHELINE_DBL)]);
  double* qfam_w = &(g_qfam_w[tidx * round_up_pow2(lm_ct, CACHELINE_DBL)]);
  double* pheno_d2 = g_pheno_d2;
  double* pheno_raw = g_qfam_pheno_raw;
  double* pheno_buf = &(g_qfam_pheno_buf[tidx * round_up_pow2(lm_ct, CACHELINE_DBL)]);
  double* cur_pheno;
  double* beta_sum = g_beta_sum;
  double* beta_ssq = g_beta_ssq;
  uint32_t* qfam_permute = only_within? nullptr : g_qfam_permute;
  uint32_t* permute_edit_buf = only_within? nullptr : (&(g_permute_edit[tidx * round_up_pow2(fss_ct, CACHELINE_INT32)]));
  uint32_t* perm_2success_ct = g_perm_2success_ct;
  uint32_t* perm_attempt_ct = g_perm_attempt_ct;
  uint32_t* fs_starts = g_fs_starts;
  uint32_t* fss_contents = g_fss_contents;
  uint32_t* sample_lm_to_fss_idx = g_sample_lm_to_fss_idx;
  uint32_t* perm_ptr = nullptr;
  uint32_t* beta_fail_cts = g_beta_fail_cts;
  uintptr_t cur_perm_ct = g_cur_perm_ct;
  uintptr_t sample_ct = g_qfam_sample_ct;
  uintptr_t sample_ctl2 = QUATERCT_TO_WORDCT(sample_ct);
  uintptr_t flip_ctl = only_within? lm_ctl : fss_ctl;
  double adaptive_intercept = g_adaptive_intercept;
  double adaptive_slope = g_adaptive_slope;
  double adaptive_ci_zt = g_adaptive_ci_zt;
  double aperm_alpha = g_aperm_alpha;
  double qt_sum_all = g_qt_sum_all;
  double qt_ssq_all = g_qt_ssq_all;
  double geno_sum = 0.0;
  double geno_ssq = 0.0;
  double qt_g_prod = 0.0;
  uint32_t pidx_offset = g_perms_done;
  uint32_t family_ct = g_family_ct;
  uint32_t first_adapt_check = g_first_adapt_check;
  uintptr_t* __restrict__ loadbuf;
  uintptr_t pidx;
  unsigned char* perm_adapt_stop;
  double* orig_stat;
  double stat_high;
  double stat_low;
  double qt_sum;
  double qt_ssq;
  double nind_recip;
  double beta;
  double cur_beta_sum;
  double cur_beta_ssq;
  double tstat;
  double pval;
  double dxx;
  double dyy;
  double dzz;
  uint32_t marker_bidx;
  uint32_t marker_bceil;
  uint32_t marker_idx;
  uint32_t success_2start;
  uint32_t success_2incr;
  uint32_t next_adapt_check;
  uint32_t cur_beta_fail_cts;
  uint32_t cur_fss_ct;
  uint32_t nind;
  uint32_t orig_fss_idx;
  uint32_t new_fss_idx;
  uint32_t uii;
  uint32_t ujj;
  while (1) {
    if (g_block_size <= qfam_thread_ct) {
      if (g_block_size <= tidx) {
	goto qfam_thread_skip_all;
      }
      marker_bidx = tidx;
      marker_bceil = tidx + 1;
    } else {
      marker_bidx = (((uint64_t)tidx) * g_block_size) / qfam_thread_ct;
      marker_bceil = (((uint64_t)tidx + 1) * g_block_size) / qfam_thread_ct;
    }
    loadbuf = g_loadbuf;
    perm_adapt_stop = g_perm_adapt_stop;
    orig_stat = g_orig_stat;
    for (; marker_bidx < marker_bceil; marker_bidx++) {
      marker_idx = g_adapt_m_table[marker_bidx];
      if (perm_adapt_stop[marker_idx]) {
        continue;
      }
      success_2start = perm_2success_ct[marker_idx];
      success_2incr = 0;
      next_adapt_check = first_adapt_check;
      stat_high = orig_stat[marker_idx] + EPSILON;
      stat_low = orig_stat[marker_idx] - EPSILON;
      qfam_compute_bw(&(loadbuf[sample_ctl2 * marker_bidx]), sample_ct, fs_starts, fss_contents, sample_lm_to_fss_idx, lm_eligible, lm_within2_founder, family_ct, fs_ct, singleton_ct, lm_ct, nm_fss, nm_lm, pheno_d2, qt_sum_all, qt_ssq_all, qfam_b, qfam_w, &qt_sum, &qt_ssq);
      cur_fss_ct = popcount_longs(nm_fss, fss_ctl);
      nind = popcount_longs(nm_lm, lm_ctl);
      nind_recip = 1.0 / ((double)((int32_t)nind));
      cur_pheno = qfam_recenter_pheno(nm_lm, pheno_raw, qt_ssq_all, lm_ct, nind, pheno_d2, pheno_buf, &qt_sum, &qt_ssq);
      // flip_precalc() clears nm_lm bits
      memcpy(nm_lm_all, nm_lm, lm_ctl * sizeof(intptr_t));
      if (only_within) {
	flip_precalc(lm_ct, qfam_w, cur_pheno, nm_lm, &geno_sum, &geno_ssq, &qt_g_prod);
      }
      cur_beta_sum = 0.0;
      cur_beta_ssq = 0.0;
      cur_beta_fail_cts = 0;

      for (pidx = 0; pidx < cur_perm_ct;) {
	if (!only_within) {
	  perm_ptr = &(qfam_permute[fss_ct * pidx]);
          if (cur_fss_ct != fss_ct) {
	    memcpy(permute_edit_buf, perm_ptr, fss_ct * sizeof(int32_t));
	    for (orig_fss_idx = 0, uii = 0; uii < cur_fss_ct; orig_fss_idx++, uii++) {
	      // Necessary to edit permutation so that nonmissing families are
	      // mapped to nonmissing families.  See PLINK 1.07 qfam.cpp.
	      next_set_unsafe_ck(nm_fss, &orig_fss_idx);
	      new_fss_idx = permute_edit_buf[orig_fss_idx];
	      if (is_set(nm_fss, new_fss_idx)) {
		continue;
	      }
	      // Walk through permutation cycle, swapping until a nonmissing
	      // family is found.
	      while (1) {
		ujj = permute_edit_buf[new_fss_idx];
		permute_edit_buf[new_fss_idx] = new_fss_idx;
		if (is_set(nm_fss, ujj)) {
		  break;
		}
		new_fss_idx = ujj;
	      }
	      permute_edit_buf[orig_fss_idx] = ujj;
	    }
	    perm_ptr = permute_edit_buf;
	  }
	}
	if (!qfam_regress(test_type, nind, lm_ct, sample_lm_to_fss_idx, nm_lm, nm_lm_all, cur_pheno, pheno_raw, qfam_b, qfam_w, perm_ptr, &(qfam_flip[pidx * flip_ctl]), nind_recip, qt_sum, qt_ssq, geno_sum, geno_ssq, qt_g_prod, &beta, &tstat)) {
	  cur_beta_sum += beta;
	  cur_beta_ssq += beta * beta;
	  tstat = fabs(tstat);
	  if (tstat > stat_high) {
	    success_2incr += 2;
	  } else if (tstat > stat_low) {
	    success_2incr++;
	  }
	} else {
	  // conservative handling of permutation regression failure
	  success_2incr += 2;
	  cur_beta_fail_cts++;
	}
	if (++pidx == next_adapt_check - pidx_offset) {
	  // won't ever get here with fixed number of permutations
          uii = success_2start + success_2incr;
	  if (uii) {
	    pval = ((double)((int32_t)uii + 2)) / ((double)(2 * ((int32_t)next_adapt_check + 1)));
	    dxx = adaptive_ci_zt * sqrt(pval * (1 - pval) / ((int32_t)next_adapt_check));
            dyy = pval - dxx; // lower bound
            dzz = pval + dxx; // upper bound
            if ((dyy > aperm_alpha) || (dzz < aperm_alpha)) {
              perm_adapt_stop[marker_idx] = 1;
              perm_attempt_ct[marker_idx] = next_adapt_check;
              break;
	    }
	  }
	  next_adapt_check += (int32_t)(adaptive_intercept + ((int32_t)next_adapt_check) * adaptive_slope);
	}
      }
      perm_2success_ct[marker_idx] += success_2incr;
      if (beta_sum) {
	beta_sum[marker_idx] += cur_beta_sum;
	beta_ssq[marker_idx] += cur_beta_ssq;
	if (cur_beta_fail_cts) {
	  beta_fail_cts[marker_idx] += cur_beta_fail_cts;
	}
      }
    }
  qfam_thread_skip_all:
    if ((!tidx) || g_is_last_thread_block) {
      THREAD_RETURN;
    }
    THREAD_BLOCK_FINISH(tidx);
  }
}

int32_t qfam(pthread_t* threads, FILE* bedfile, uintptr_t bed_offset, char* outname, char* outname_end, uintptr_t unfiltered_marker_ct, uintptr_t* marker_exclude, uintptr_t marker_ct, char* marker_ids, uintptr_t max_marker_id_len, uint32_t plink_maxsnp, uint32_t* marker_pos, char** marker_allele_ptrs, uintptr_t* marker_reverse, uintptr_t unfiltered_sample_ct, uintptr_t* sample_exclude, uintptr_t sample_ct, Aperm_info* apip, uintptr_t* pheno_nm, double* pheno_d, uintptr_t* founder_info, uintptr_t* sex_nm, uintptr_t* sex_male, char* sample_ids, uintptr_t max_sample_id_len, char* paternal_ids, uintptr_t max_paternal_id_len, char* maternal_ids, uintptr_t max_maternal_id_len, Chrom_info* chrom_info_ptr, uint32_t hh_exists, uint32_t perm_batch_size, Family_info* fam_ip) {
  // Fortunately, this can use some of qassoc()'s logic instead of punting to
  // LAPACK, since it doesn't support covariates.
  unsigned char* bigstack_mark = g_bigstack_base;
  FILE* outfile = nullptr;
  uintptr_t unfiltered_sample_ct4 = (unfiltered_sample_ct + 3) / 4;
  uintptr_t unfiltered_sample_ctl2 = QUATERCT_TO_WORDCT(unfiltered_sample_ct);
  uintptr_t unfiltered_sample_ctp1l2 = 1 + (unfiltered_sample_ct / BITCT2);
  uintptr_t sample_ctl2 = QUATERCT_TO_WORDCT(sample_ct);
  uintptr_t final_mask = get_final_mask(unfiltered_sample_ct);
  double qt_sum_all = 0.0;
  double qt_ssq_all = 0.0;
  double geno_sum = 0.0;
  double geno_ssq = 0.0;
  double qt_g_prod = 0.0;
  double* orig_beta = nullptr;
  char* chrom_name_ptr = nullptr;
  uint32_t unfiltered_sample_ctl2m1 = (unfiltered_sample_ct - 1) / BITCT2;
  uint32_t test_type = fam_ip->qfam_modifier & QFAM_TEST;
  uint32_t perm_adapt = fam_ip->qfam_modifier & QFAM_PERM;
  uint32_t multigen = (fam_ip->mendel_modifier / MENDEL_MULTIGEN) & 1;
  uint32_t only_within = (test_type & (QFAM_WITHIN1 | QFAM_WITHIN2))? 1 : 0;
  uint32_t perm_count = fam_ip->qfam_modifier & QFAM_PERM_COUNT;
  uint32_t emp_se = fam_ip->qfam_modifier & QFAM_EMP_SE;
  uint32_t perms_done = 0;
  uint32_t chrom_idx = 0;
  uint32_t qfam_thread_ct = g_thread_ct;
  uint32_t chrom_name_len = 0;
  uint32_t regress_fail_ct = 0;
  uint32_t pct = 0;
  int32_t mt_code = chrom_info_ptr->xymt_codes[MT_OFFSET];
  int32_t retval = 0;
  const char qfam_flag_suffixes[][8] = {"within", "parents", "total", "between"};
  const char qfam_test_str[][6] = {"WITH ", " TOT ", " BET "};
  const char* qfam_test_ptr = qfam_test_str[0];
  char chrom_name_buf[3 + MAX_CHROM_TEXTNUM_SLEN];
  uint32_t mu_table[MODEL_BLOCKSIZE];
  const char* flag_suffix;
  uintptr_t* lm_within2_founder;
  uintptr_t* nm_fss;
  uintptr_t* nm_lm;
  uintptr_t* nm_lm_all;
  uintptr_t* lm_eligible;
  uintptr_t* loadbuf_raw;
  uintptr_t* workbuf;
  uintptr_t* dummy_flip;
  uintptr_t* loadbuf_ptr;
  uintptr_t* ulptr;
  char* bufptr;
  unsigned char* perm_adapt_stop;
  double* pheno_d2;
  double* pheno_raw;
  double* pheno_buf;
  double* cur_pheno;
  double* qfam_b;
  double* qfam_w;
  double* orig_stat_ptr;
  uint64_t* family_list;
  uint64_t* trio_list;
  uint32_t* precomputed_mods;
  uint32_t* trio_error_lookup;
  uint32_t* fs_starts;
  uint32_t* fss_contents;
  uint32_t* sample_lm_to_fss_idx;
  uint32_t* dummy_perm;
  uint32_t* uiptr;
  uintptr_t trio_ct;
  uintptr_t max_fid_len;
  uintptr_t fss_ct;
  uintptr_t fss_ctl;
  uintptr_t flip_ctl;
  uintptr_t cur_perm_ct;
  uintptr_t marker_unstopped_ct;
  uintptr_t marker_uidx;
  uintptr_t marker_uidx_cur;
  uintptr_t marker_idx_base;
  uintptr_t marker_idx;
  uintptr_t marker_idx2_base;
  uintptr_t block_idx;
  uintptr_t block_size;
  uintptr_t ulii;
  uintptr_t uljj;
  double nind_recip;
  double qt_sum;
  double qt_ssq;
  double beta;
  double tstat;
  double dxx;
  uint32_t family_ct;
  uint32_t fs_ct;
  uint32_t singleton_ct;
  uint32_t lm_ct;
  uint32_t lm_ctl;
  uint32_t perms_total;
  uint32_t chrom_fo_idx;
  uint32_t chrom_end;
  uint32_t seek_flag;
  uint32_t nind;
  uint32_t loop_end;
  uint32_t is_last_block;
  uint32_t uii;
  uint32_t ujj;
  uint32_t ukk;
  if (test_type == QFAM_WITHIN1) {
    flag_suffix = qfam_flag_suffixes[0];
  } else if (test_type == QFAM_WITHIN2) {
    flag_suffix = qfam_flag_suffixes[1];
  } else if (test_type == QFAM_TOTAL) {
    flag_suffix = qfam_flag_suffixes[2];
    qfam_test_ptr = qfam_test_str[1];
  } else {
    flag_suffix = qfam_flag_suffixes[3];
    qfam_test_ptr = qfam_test_str[2];
  }

  uii = count_non_autosomal_markers(chrom_info_ptr, marker_exclude, 1, 1);
  if (uii) {
    LOGPRINTF("Excluding %u X/MT/haploid variant%s from QFAM test.\n", uii, (uii == 1)? "" : "s");
    if (uii == marker_ct) {
      logerrprint("Error: No variants remaining for QFAM analysis.\n");
      goto qfam_ret_INVALID_CMDLINE;
    }
    marker_ct -= uii;
  } else if (is_set(chrom_info_ptr->haploid_mask, 0)) {
    logerrprint("Error: QFAM test does not currently support haploid data.\n");
    goto qfam_ret_INVALID_CMDLINE;
  }
  // no --mendel-duos support for now
  retval = get_trios_and_families(unfiltered_sample_ct, sample_exclude, sample_ct, founder_info, sex_nm, sex_male, sample_ids, max_sample_id_len, paternal_ids, max_paternal_id_len, maternal_ids, max_maternal_id_len, nullptr, &max_fid_len, nullptr, nullptr, &family_list, &family_ct, &trio_list, &trio_ct, &trio_error_lookup, 0, multigen);
  if (retval) {
    goto qfam_ret_1;
  }
  g_family_ct = family_ct;
#ifdef __LP64__
  // no need to check in 32-bit case since a nomem error would have occurred
  // earlier...
  // (okay, no need to check anyway, but best to document this overflow
  // possibility.)
  if ((sample_ct + 2 * family_ct) > 0xffffffffLLU) {
    logerrprint("Error: Too many samples and families for QFAM test.\n");
    goto qfam_ret_INVALID_CMDLINE;
  }
#endif
  if (get_sibship_info(unfiltered_sample_ct, sample_exclude, sample_ct, pheno_nm, founder_info, sample_ids, max_sample_id_len, max_fid_len, paternal_ids, max_paternal_id_len, maternal_ids, max_maternal_id_len, family_list, trio_list, family_ct, trio_ct, test_type, nullptr, &lm_eligible, &lm_within2_founder, &fs_starts, &fss_contents, &sample_lm_to_fss_idx, &fs_ct, &lm_ct, &singleton_ct)) {
    goto qfam_ret_NOMEM;
  }
  fss_ct = fs_ct + singleton_ct;
  if (fss_ct < 2) {
    logerrprint("Error: QFAM test requires at least two families.\n");
    goto qfam_ret_INVALID_CMDLINE;
  } else if (lm_ct < 3) {
    LOGERRPRINTF("Error: Less than three eligible %ss for QFAM test.\n", (test_type == QFAM_WITHIN1)? "nonfounder" : "sample");
    goto qfam_ret_INVALID_CMDLINE;
  }
  g_fs_starts = fs_starts;
  g_fss_contents = fss_contents;
  g_sample_lm_to_fss_idx = sample_lm_to_fss_idx;
  g_lm_eligible = lm_eligible;
  g_lm_within2_founder = lm_within2_founder;
  g_test_type = test_type;
  g_qfam_sample_ct = sample_ct;
  g_fs_ct = fs_ct;
  g_singleton_ct = singleton_ct;
  g_lm_ct = lm_ct;
  g_xfam_thread_ct = qfam_thread_ct;
  fss_ctl = BITCT_TO_WORDCT(fss_ct);
  lm_ctl = BITCT_TO_WORDCT(lm_ct);
  flip_ctl = only_within? lm_ctl : fss_ctl;

  if (bigstack_calloc_uc(round_up_pow2(marker_ct, BYTECT), &perm_adapt_stop) ||
      bigstack_calloc_ui(marker_ct, &g_perm_2success_ct)) {
    goto qfam_ret_NOMEM;
  }
  g_perm_adapt_stop = perm_adapt_stop;

  if (perm_adapt) {
    g_aperm_alpha = apip->alpha;
    perms_total = apip->max;
    if (bigstack_alloc_ui(marker_ct, &g_perm_attempt_ct)) {
      goto qfam_ret_NOMEM;
    }
    ujj = apip->max;
    for (uii = 0; uii < marker_ct; uii++) {
      g_perm_attempt_ct[uii] = ujj;
    }
    g_adaptive_ci_zt = ltqnorm(1 - apip->beta / (2.0 * ((intptr_t)marker_ct)));
    if (apip->min < apip->init_interval) {
      g_first_adapt_check = (int32_t)(apip->init_interval);
    } else {
      g_first_adapt_check = apip->min;
    }
    g_adaptive_intercept = apip->init_interval;
    g_adaptive_slope = apip->interval_slope;
  } else {
    g_perm_attempt_ct = nullptr;
    perms_total = fam_ip->qfam_mperm_val;
    g_first_adapt_check = perms_total + 1;
    g_aperm_alpha = 0.0;
    g_adaptive_ci_zt = 0.0;
    g_adaptive_intercept = 0.0;
    g_adaptive_slope = 0.0;
  }
  outname_end = memcpya(outname_end, ".qfam.", 6);
  outname_end = strcpya(outname_end, flag_suffix);
  *outname_end = '\0';
  if (bigstack_alloc_ul(unfiltered_sample_ctl2, &loadbuf_raw) ||
      bigstack_alloc_ul(unfiltered_sample_ctp1l2, &workbuf)) {
    goto qfam_ret_NOMEM;
  }
  loadbuf_raw[unfiltered_sample_ctl2 - 1] = 0;
  workbuf[unfiltered_sample_ctp1l2 - 1] = 0;
  if (fopen_checked(outname, "w", &outfile)) {
    goto qfam_ret_OPEN_FAIL;
  }
  if (perms_total < perm_batch_size) {
    perm_batch_size = perms_total;
  }
  if (!only_within) {
    if (bigstack_alloc_ui(perm_batch_size * fss_ct, &g_qfam_permute) ||
        bigstack_alloc_ui(round_up_pow2(fss_ct, CACHELINE_INT32) * qfam_thread_ct, &g_permute_edit)) {
      goto qfam_ret_NOMEM;
    }
  }
  if (emp_se) {
    if (bigstack_alloc_d(marker_ct, &orig_beta) ||
        bigstack_calloc_d(marker_ct, &g_beta_sum) ||
        bigstack_calloc_d(marker_ct, &g_beta_ssq) ||
        bigstack_calloc_ui(marker_ct, &g_beta_fail_cts)) {
      goto qfam_ret_NOMEM;
    }
  } else {
    g_beta_sum = nullptr;
    g_beta_ssq = nullptr;
    g_beta_fail_cts = nullptr;
  }
  if (bigstack_alloc_ul(MODEL_BLOCKSIZE * sample_ctl2, &g_loadbuf) ||
      bigstack_alloc_d(marker_ct, &g_orig_stat) ||
      bigstack_alloc_ul(perm_batch_size * flip_ctl, &g_qfam_flip) ||
      bigstack_alloc_ui(fss_ct - 1, &precomputed_mods) ||
      bigstack_alloc_ul(round_up_pow2(fss_ct, CACHELINE_BIT) * qfam_thread_ct, &nm_fss) ||
      bigstack_alloc_ul(round_up_pow2(lm_ct, CACHELINE_BIT) * qfam_thread_ct, &nm_lm) ||
      bigstack_alloc_ul(round_up_pow2(lm_ctl, CACHELINE_WORD) * qfam_thread_ct, &nm_lm_all) ||
      bigstack_alloc_d(lm_ct, &pheno_d2) ||
      bigstack_alloc_d(lm_ct, &pheno_raw) ||
      bigstack_alloc_d(round_up_pow2(lm_ct, CACHELINE_DBL) * qfam_thread_ct, &pheno_buf) ||
      bigstack_alloc_d(round_up_pow2(fss_ct, CACHELINE_DBL) * qfam_thread_ct, &qfam_b) ||
      bigstack_alloc_d(round_up_pow2(lm_ct, CACHELINE_DBL) * qfam_thread_ct, &qfam_w) ||
      bigstack_alloc_ui(fss_ct, &dummy_perm) ||
      bigstack_alloc_ul(MAXV(flip_ctl, fss_ctl), &dummy_flip)) {
    // dummy_flip is also used to generate one random bit per
    // family/singleton, even when flip_ctl is based on lm_ct
    goto qfam_ret_NOMEM;
  }
  for (uii = 0, ujj = 0, ukk = 0; ujj < sample_ct; uii++, ujj++) {
    next_unset_unsafe_ck(sample_exclude, &uii);
    if (!is_set(lm_eligible, ujj)) {
      continue;
    }
    dxx = pheno_d[uii];
    pheno_raw[ukk] = dxx;
    pheno_d2[ukk++] = dxx;
    qt_sum_all += dxx;
  }
  // Center phenotypes, to limit cancellation error in the sums of squares.
  dxx = qt_sum_all / ((double)((int32_t)lm_ct));
  qt_sum_all = 0.0;
  for (uii = 0; uii < lm_ct; uii++) {
    pheno_d2[uii] -= dxx;
    qt_sum_all += pheno_d2[uii];
    qt_ssq_all += pheno_d2[uii] * pheno_d2[uii];
  }
  g_nm_fss = nm_fss;
  g_nm_lm = nm_lm;
  g_nm_lm_all = nm_lm_all;
  g_qfam_b = qfam_b;
  g_qfam_w = qfam_w;
  g_pheno_d2 = pheno_d2;
  g_qfam_pheno_raw = pheno_raw;
  g_qfam_pheno_buf = pheno_buf;
  g_qt_sum_all = qt_sum_all;
  g_qt_ssq_all = qt_ssq_all;
  precompute_mods(fss_ct, precomputed_mods);
  for (ulii = 1; ulii <= MODEL_BLOCKSIZE; ulii++) {
    g_loadbuf[ulii * sample_ctl2 - 1] = 0;
  }
  for (uii = 0; uii < fss_ct; uii++) {
    dummy_perm[uii] = uii;
  }
  fill_ulong_zero(flip_ctl, dummy_flip);

  LOGPRINTFWW("--qfam-%s: Permuting %" PRIuPTR " families/singletons, and including %u %s in linear regression.\n", flag_suffix, fss_ct, lm_ct, g_species_plural);
  LOGPRINTFWW5("Writing report to %s ... ", outname);
  fputs("0%", stdout);
  fflush(stdout);
  // deliberately rename last field to RAW_P to reduce likelihood of
  // misinterpretation.  --adjust also disabled.
  snprintf(g_textbuf, TEXTBUF_SIZE, " CHR %%%us         BP   A1       TEST     NIND       BETA         STAT        RAW_P\n", plink_maxsnp);
  fprintf(outfile, g_textbuf, "SNP");
  marker_unstopped_ct = marker_ct;
  loop_end = marker_ct / 100;

  while (1) {
    g_perms_done = perms_done;
    cur_perm_ct = perm_batch_size;
    if (perm_adapt && perms_done) {
      while (g_first_adapt_check <= perms_done) {
	g_first_adapt_check += (int32_t)(apip->init_interval + ((int32_t)g_first_adapt_check) * apip->interval_slope);
      }
    }
    if (cur_perm_ct > perms_total - perms_done) {
      cur_perm_ct = perms_total - perms_done;
    }
    g_cur_perm_ct = cur_perm_ct;

    // PLINK 1.07 actually generates new sets of permutations for each marker;
    // we don't bother with that.  (Maybe we should still use multithreaded
    // permutation generation, since integer divison/modulus sucks that badly?
    // Todo: test with a dataset with ~10k samples.)
    if (only_within) {
      fill_ulong_zero(cur_perm_ct * lm_ctl, g_qfam_flip);
      ujj = fss_ctl * (BITCT / 32);
      ulptr = g_qfam_flip;
      for (ulii = 0; ulii < cur_perm_ct; ulii++) {
        uiptr = (uint32_t*)dummy_flip;
	for (uii = 0; uii < ujj; uii++) {
          uiptr[uii] = sfmt_genrand_uint32(&g_sfmt);
	}
        for (uii = 0; uii < lm_ct; uii++) {
          if (is_set(dummy_flip, sample_lm_to_fss_idx[uii])) {
	    set_bit(uii, ulptr);
	  }
	}
	ulptr = &(ulptr[lm_ctl]);
      }
      fill_ulong_zero(lm_ctl, dummy_flip);
    } else {
      for (ulii = 0; ulii < cur_perm_ct; ulii++) {
	uint32_permute(&(g_qfam_permute[ulii * fss_ct]), &(precomputed_mods[-1]), &g_sfmt, fss_ct);
      }
      uiptr = (uint32_t*)g_qfam_flip;
      uljj = cur_perm_ct * fss_ctl * (BITCT / 32);
      for (ulii = 0; ulii < uljj; ulii++) {
	*uiptr++ = sfmt_genrand_uint32(&g_sfmt);
      }
    }
    marker_uidx = next_unset_unsafe(marker_exclude, 0);
    marker_idx_base = 0; // regular filtered index
    marker_idx2_base = 0; // after also accounting for adaptive stop
    chrom_fo_idx = 0xffffffffU; // deliberate overflow
    chrom_end = 0;
    seek_flag = 1;
    do {
      block_size = marker_unstopped_ct - marker_idx2_base;
      if (block_size > MODEL_BLOCKSIZE) {
	block_size = MODEL_BLOCKSIZE;
      }
      for (block_idx = 0, marker_idx = marker_idx_base; block_idx < block_size; marker_uidx++, marker_idx++) {
	if (IS_SET(marker_exclude, marker_uidx)) {
          // bugfix (16 Sep 2020): set -> unset
	  marker_uidx = next_unset_ul_unsafe(marker_exclude, marker_uidx);
	  seek_flag = 1;
	}
	if (marker_uidx >= chrom_end) {
	  while (1) {
	    do {
	      chrom_end = chrom_info_ptr->chrom_fo_vidx_start[(++chrom_fo_idx) + 1U];
	    } while (marker_uidx >= chrom_end);
	    chrom_idx = chrom_info_ptr->chrom_file_order[chrom_fo_idx];
	    if ((!IS_SET(chrom_info_ptr->haploid_mask, chrom_idx)) && (chrom_idx != (uint32_t)mt_code)) {
	      break;
	    }
	    seek_flag = 1;
	    marker_uidx = next_unset_unsafe(marker_exclude, chrom_end);
	  }
	}
	if (perm_adapt_stop[marker_idx]) {
	  seek_flag = 1;
	  continue;
	}
	if (seek_flag) {
	  if (fseeko(bedfile, bed_offset + ((uint64_t)marker_uidx) * unfiltered_sample_ct4, SEEK_SET)) {
	    goto qfam_ret_READ_FAIL;
	  }
	  seek_flag = 0;
	}
	if (load_raw2(unfiltered_sample_ct4, unfiltered_sample_ctl2m1, final_mask, bedfile, loadbuf_raw)) {
	  goto qfam_ret_READ_FAIL;
	}
	if (IS_SET(marker_reverse, marker_uidx)) {
	  reverse_loadbuf(unfiltered_sample_ct, (unsigned char*)loadbuf_raw);
	}
	erase_mendel_errors(unfiltered_sample_ct, loadbuf_raw, workbuf, sex_male, trio_error_lookup, trio_ct, 0, multigen);
	loadbuf_ptr = &(g_loadbuf[block_idx * sample_ctl2]);
	copy_quaterarr_nonempty_subset_excl(loadbuf_raw, sample_exclude, unfiltered_sample_ct, sample_ct, loadbuf_ptr);
	g_adapt_m_table[block_idx] = marker_idx;
	mu_table[block_idx++] = marker_uidx;
      }
      if (!perms_done) {
	orig_stat_ptr = &(g_orig_stat[marker_idx_base]);
	chrom_end = 0;
	for (block_idx = 0; block_idx < block_size; block_idx++) {
	  marker_uidx_cur = mu_table[block_idx];
	  if (marker_uidx_cur >= chrom_end) {
	    // note that chrom_fo_idx/chrom_end state actually needs to be
	    // restored at the end of this loop.  fortunately, that
	    // automatically happens.
	    chrom_fo_idx = get_variant_chrom_fo_idx(chrom_info_ptr, marker_uidx_cur);
	    chrom_idx = chrom_info_ptr->chrom_file_order[chrom_fo_idx];
	    chrom_end = chrom_info_ptr->chrom_fo_vidx_start[chrom_fo_idx + 1];
	    chrom_name_ptr = chrom_name_buf5w4write(chrom_info_ptr, chrom_idx, &chrom_name_len, chrom_name_buf);
	  }
	  bufptr = memcpyax(g_textbuf, chrom_name_ptr, chrom_name_len, ' ');
	  bufptr = fw_strcpy(plink_maxsnp, &(marker_ids[marker_uidx_cur * max_marker_id_len]), bufptr);
	  *bufptr++ = ' ';
	  bufptr = uint32toa_w10x(marker_pos[marker_uidx_cur], ' ', bufptr);
	  if (fwrite_checked(g_textbuf, bufptr - g_textbuf, outfile)) {
	    goto qfam_ret_WRITE_FAIL;
	  }
	  fputs_w4(marker_allele_ptrs[marker_uidx_cur * 2], outfile);
	  loadbuf_ptr = &(g_loadbuf[block_idx * sample_ctl2]);
	  qfam_compute_bw(loadbuf_ptr, sample_ct, fs_starts, fss_contents, sample_lm_to_fss_idx, lm_eligible, lm_within2_founder, family_ct, fs_ct, singleton_ct, lm_ct, nm_fss, nm_lm, pheno_d2, qt_sum_all, qt_ssq_all, qfam_b, qfam_w, &qt_sum, &qt_ssq);
	  nind = popcount_longs(nm_lm, lm_ctl);
	  bufptr = memseta(g_textbuf, 32, 7);
	  bufptr = memcpya(bufptr, qfam_test_ptr, 5);
	  bufptr = uint32toa_w8x(nind, ' ', bufptr);
	  nind_recip = 1.0 / ((double)((int32_t)nind));
	  cur_pheno = qfam_recenter_pheno(nm_lm, pheno_raw, qt_ssq_all, lm_ct, nind, pheno_d2, pheno_buf, &qt_sum, &qt_ssq);
	  uii = qfam_pheno_constant(nm_lm, cur_pheno, lm_ct);
	  memcpy(nm_lm_all, nm_lm, lm_ctl * sizeof(intptr_t));
	  if (only_within) {
	    flip_precalc(lm_ct, qfam_w, cur_pheno, nm_lm, &geno_sum, &geno_ssq, &qt_g_prod);
          }
	  if ((!uii) && (!qfam_regress(test_type, nind, lm_ct, sample_lm_to_fss_idx, nm_lm, nm_lm_all, cur_pheno, pheno_raw, qfam_b, qfam_w, dummy_perm, dummy_flip, nind_recip, qt_sum, qt_ssq, geno_sum, geno_ssq, qt_g_prod, &beta, &tstat)) && realnum(tstat)) {
	    bufptr = dtoa_g_wxp4x(beta, 10, ' ', bufptr);
	    bufptr = dtoa_g_wxp4x(tstat, 12, ' ', bufptr);
	    // do not apply --output-min-p since only the empirical p-value is
	    // supposed to be postprocessed here, not this one
	    bufptr = dtoa_g_wxp4x(calc_tprob(tstat, nind - 2), 12, '\n', bufptr);
	    if (emp_se) {
	      orig_beta[marker_idx_base + block_idx] = beta;
	    }
	    *orig_stat_ptr++ = fabs(tstat);
	  } else {
	    bufptr = memcpya(bufptr, "        NA           NA           NA\n", 37);
	    perm_adapt_stop[marker_idx_base + block_idx] = 1;
	    *orig_stat_ptr++ = -9;
	    regress_fail_ct++;
	  }
	  if (fwrite_checked(g_textbuf, bufptr - g_textbuf, outfile)) {
	    goto qfam_ret_WRITE_FAIL;
	  }
	}
      }
      g_block_size = block_size;
      is_last_block = (marker_idx2_base + block_size == marker_unstopped_ct);
      if (spawn_threads2(threads, &qfam_thread, qfam_thread_ct, is_last_block)) {
	goto qfam_ret_THREAD_CREATE_FAIL;
      }
      ulii = 0;
      qfam_thread((void*)ulii);
      join_threads2(threads, qfam_thread_ct, is_last_block);
      marker_idx_base = marker_idx;
      marker_idx2_base += block_size;
      if ((!perms_done) && (marker_idx2_base >= loop_end) && (marker_idx2_base != marker_unstopped_ct)) {
	if (pct >= 10) {
	  putc_unlocked('\b', stdout);
	}
	pct = (marker_idx2_base * 100LLU) / marker_unstopped_ct;
	printf("\b\b%u%%", pct);
	fflush(stdout);
	loop_end = (((uint64_t)pct + 1LLU) * marker_unstopped_ct) / 100;
      }
    } while (marker_idx2_base < marker_unstopped_ct);

    if (!perms_done) {
      if (fclose_null(&outfile)) {
	goto qfam_ret_WRITE_FAIL;
      }
      if (pct >= 10) {
	putc_unlocked('\b', stdout);
      }
      fputs("\b\b", stdout);
      logprint("done.\n");
      if (regress_fail_ct) {
	LOGPRINTF("%u regression failure%s (excluding th%s from permutation test).\n", regress_fail_ct, (regress_fail_ct == 1)? "" : "s", (regress_fail_ct == 1)? "is" : "ese");
      }
    }
    perms_done += cur_perm_ct;
    if (perms_done == perms_total) {
      break;
    }
    printf("\r%u permutations complete.", perms_done);
    fflush(stdout);
    marker_unstopped_ct = marker_ct - popcount_longs((uintptr_t*)perm_adapt_stop, (marker_ct + sizeof(intptr_t) - 1) / sizeof(intptr_t));
  }
  putc_unlocked('\r', stdout);
  memcpy(outname_end, ".perm", 6);
  if (fopen_checked(outname, "w", &outfile)) {
    goto qfam_ret_OPEN_FAIL;
  }
  snprintf(g_textbuf, TEXTBUF_SIZE, emp_se? " CHR %%%us         BETA     EMP_BETA       EMP_SE         EMP1           NP \n" : " CHR %%%us         EMP1           NP \n", plink_maxsnp);
  fprintf(outfile, g_textbuf, "SNP");
  chrom_fo_idx = 0xffffffffU;
  chrom_end = 0;
  for (marker_uidx = 0, marker_idx = 0; marker_idx < marker_ct; marker_uidx++, marker_idx++) {
    next_unset_ul_unsafe_ck(marker_exclude, &marker_uidx);
    if (marker_uidx >= chrom_end) {
      while (1) {
	do {
	  chrom_end = chrom_info_ptr->chrom_fo_vidx_start[(++chrom_fo_idx) + 1U];
	} while (marker_uidx >= chrom_end);
	chrom_idx = chrom_info_ptr->chrom_file_order[chrom_fo_idx];
	if ((!IS_SET(chrom_info_ptr->haploid_mask, chrom_idx)) && (chrom_idx != (uint32_t)mt_code)) {
	  break;
	}
	marker_uidx = next_unset_unsafe(marker_exclude, chrom_end);
      }
      chrom_name_ptr = chrom_name_buf5w4write(chrom_info_ptr, chrom_idx, &chrom_name_len, chrom_name_buf);
    }
    bufptr = memcpyax(g_textbuf, chrom_name_ptr, chrom_name_len, ' ');
    bufptr = fw_strcpy(plink_maxsnp, &(marker_ids[marker_uidx * max_marker_id_len]), bufptr);
    *bufptr++ = ' ';
    if (g_orig_stat[marker_idx] == -9) {
      if (emp_se) {
	bufptr = memcpya(bufptr, "          NA           NA           NA ", 39);
      }
      bufptr = memcpya(bufptr, "          NA           NA\n", 26);
    } else {
      uii = g_perm_2success_ct[marker_idx];
      if (g_perm_attempt_ct) {
	ujj = g_perm_attempt_ct[marker_idx];
      } else {
	ujj = perms_total;
      }
      if (emp_se) {
	bufptr = dtoa_g_wxp4x(orig_beta[marker_idx], 12, ' ', bufptr);
	ukk = ujj - g_beta_fail_cts[marker_idx];
	if (!ukk) {
          bufptr = memcpya(bufptr, "          NA           NA ", 26);
	} else {
	  dxx = g_beta_sum[marker_idx] / ((double)((int32_t)ukk));
	  bufptr = dtoa_g_wxp4x(dxx, 12, ' ', bufptr);
	  if (ukk == 1) {
	    bufptr = memcpya(bufptr, "          NA ", 13);
	  } else {
	    dxx = g_beta_ssq[marker_idx] - g_beta_sum[marker_idx] * dxx;
	    dxx = sqrt(MAXV(dxx, 0.0) / ((double)((int32_t)(ukk - 1))));
	    bufptr = dtoa_g_wxp4x(dxx, 12, ' ', bufptr);
	  }
	}
      }
      if (!perm_count) {
        dxx = ((double)(uii + 2)) / ((double)(2 * (ujj + 1)));
      } else {
	dxx = ((double)uii) * 0.5;
      }
      bufptr = dtoa_g_wxp4(dxx, 12, bufptr);
      bufptr = memseta(bufptr, 32, 3);
      bufptr = uint32toa_w10x(ujj, '\n', bufptr);
    }
    if (fwrite_checked(g_textbuf, bufptr - g_textbuf, outfile)) {
      goto qfam_ret_WRITE_FAIL;
    }
  }
  if (fclose_null(&outfile)) {
    goto qfam_ret_WRITE_FAIL;
  }
  LOGPRINTFWW("Permutation test report written to %s .\n", outname);
  while (0) {
  qfam_ret_NOMEM:
    retval = RET_NOMEM;
    break;
  qfam_ret_OPEN_FAIL:
    retval = RET_OPEN_FAIL;
    break;
  qfam_ret_READ_FAIL:
    retval = RET_READ_FAIL;
    break;
  qfam_ret_WRITE_FAIL:
    retval = RET_WRITE_FAIL;
    break;
  qfam_ret_INVALID_CMDLINE:
    retval = RET_INVALID_CMDLINE;
    break;
  qfam_ret_THREAD_CREATE_FAIL:
    retval = RET_THREAD_CREATE_FAIL;
    break;
  }
 qfam_ret_1:
  bigstack_reset(bigstack_mark);
  fclose_cond(outfile);
  return retval;
}

// bottom 2 bits of index = child genotype
// middle 2 bits of index = paternal genotype
// top 2 bits of index = maternal genotype

// bottom 2 bits of result = child genotype
// top 2 bits of result = untransmitted genotype
const uintptr_t tucc_table[] =
{0, 5, 5, 5,
 5, 5, 5, 5,
 8, 5, 2, 5,
 5, 5, 10, 5,
 5, 5, 5, 5,
 5, 5, 5, 5,
 5, 5, 5, 5,
 5, 5, 5, 5,
 8, 5, 2, 5,
 5, 5, 5, 5,
 12, 5, 10, 3,
 5, 5, 14, 11,
 5, 5, 10, 5,
 5, 5, 5, 5,
 5, 5, 14, 11,
 5, 5, 5, 15};

int32_t make_pseudocontrols(FILE* bedfile, uintptr_t bed_offset, char* outname, char* outname_end, uintptr_t unfiltered_marker_ct, uintptr_t* marker_exclude, uintptr_t marker_ct, char* marker_ids, uintptr_t max_marker_id_blen, double* marker_cms, uint32_t* marker_pos, char** marker_allele_ptrs, uintptr_t max_marker_allele_blen, uintptr_t* marker_reverse, uintptr_t unfiltered_sample_ct, uintptr_t* sample_exclude, uintptr_t sample_ct, uintptr_t* founder_info, uintptr_t* sex_nm, uintptr_t* sex_male, char* sample_ids, uintptr_t max_sample_id_blen, char* paternal_ids, uintptr_t max_paternal_id_blen, char* maternal_ids, uintptr_t max_maternal_id_blen, Chrom_info* chrom_info_ptr, Family_info* fam_ip) {
  unsigned char* bigstack_mark = g_bigstack_base;
  FILE* outfile = NULL;
  int32_t retval = 0;
  {
    const uint32_t unfiltered_marker_ctl = BITCT_TO_WORDCT(unfiltered_marker_ct);
    const uint32_t sex_mt_variant_ct = count_non_autosomal_markers(chrom_info_ptr, marker_exclude, 1, 1);
    if (sex_mt_variant_ct) {
      LOGPRINTF("Excluding %u X/MT/haploid variant%s from --tucc dataset.\n", sex_mt_variant_ct, (sex_mt_variant_ct == 1)? "" : "s");
      if (sex_mt_variant_ct == marker_ct) {
	logerrprint("Error: No variants remaining for --tucc.\n");
	goto make_pseudocontrols_ret_INVALID_CMDLINE;
      }
      marker_ct -= sex_mt_variant_ct;
      uintptr_t* marker_exclude_new;
      if (bigstack_alloc_ul(unfiltered_marker_ctl, &marker_exclude_new)) {
	goto make_pseudocontrols_ret_NOMEM;
      }
      memcpy(marker_exclude_new, marker_exclude, unfiltered_marker_ctl * sizeof(intptr_t));
      for (uint32_t chrom_fo_idx = 0; chrom_fo_idx < chrom_info_ptr->chrom_ct; ++chrom_fo_idx) {
	const uint32_t chrom_idx = chrom_info_ptr->chrom_file_order[chrom_fo_idx];
	if (is_set(chrom_info_ptr->haploid_mask, chrom_idx) || ((int32_t)chrom_idx == chrom_info_ptr->xymt_codes[MT_OFFSET])) {
	  const uint32_t variant_uidx_start = chrom_info_ptr->chrom_fo_vidx_start[chrom_fo_idx];
	  fill_bits(variant_uidx_start, chrom_info_ptr->chrom_fo_vidx_start[chrom_fo_idx + 1] - variant_uidx_start, marker_exclude_new);
	}
      }
      marker_exclude = marker_exclude_new;
    } else if (is_set(chrom_info_ptr->haploid_mask, 0)) {
      logerrprint("Error: --tucc test does not support haploid data.\n");
      goto make_pseudocontrols_ret_INVALID_CMDLINE;
    }
    const uint32_t multigen = (fam_ip->mendel_modifier / MENDEL_MULTIGEN) & 1;
    uint64_t* family_list;
    uint64_t* trio_list;
    uint32_t* trio_error_lookup;
    uint32_t family_ct;
    uintptr_t trio_ct;
    retval = get_trios_and_families(unfiltered_sample_ct, sample_exclude, sample_ct, founder_info, sex_nm, sex_male, sample_ids, max_sample_id_blen, paternal_ids, max_paternal_id_blen, maternal_ids, max_maternal_id_blen, nullptr, nullptr, nullptr, nullptr, &family_list, &family_ct, &trio_list, &trio_ct, &trio_error_lookup, 0, multigen);
    if (retval) {
      goto make_pseudocontrols_ret_1;
    }
    if (!trio_ct) {
      LOGERRPRINTF("Warning: Skipping --tucc since there are no trios.\n");
      goto make_pseudocontrols_ret_1;
    } else if (trio_ct > 0x3fffffff) {
      logerrprint("Error: Too many trios for --tucc.\n");
      goto make_pseudocontrols_ret_INVALID_CMDLINE;
    }
    // main write buffer size requirements:
    //   write-bed:
    //     MAXLINELEN + max(max_sample_id_blen + 16,
    //                      max_chrom_slen + max_marker_id_blen +
    //                        2 * max_marker_allele_blen + 48,
    //                      trio_ct2 + sizeof(intptr_t) - 1)
    //   ped:
    //     MAXLINELEN + max(max_sample_id_blen + 16,
    //                      2 * max_marker_allele_blen)
    const uint32_t write_bed = fam_ip->tucc_bed;
    const uintptr_t trio_ct2 = (trio_ct + 1) / 2;
    char* chrom_buf = nullptr;
    uintptr_t writebuf_blen = max_sample_id_blen + 16;
    if (write_bed) {
      if (writebuf_blen < trio_ct2 + BYTECT - 1) {
	writebuf_blen = trio_ct2 + BYTECT - 1;
      }
      const uint32_t max_chrom_slen = get_max_chrom_slen(chrom_info_ptr);
      if (bigstack_alloc_c(max_chrom_slen + 1, &chrom_buf)) {
	goto make_pseudocontrols_ret_NOMEM;
      }
      if (writebuf_blen < max_chrom_slen + max_marker_id_blen + 2 * max_marker_allele_blen + 48) {
	writebuf_blen = max_chrom_slen + max_marker_id_blen + 2 * max_marker_allele_blen + 48;
      }
    } else {
      if (writebuf_blen < 2 * max_marker_allele_blen) {
	writebuf_blen = 2 * max_marker_allele_blen;
      }
    }
    writebuf_blen += MAXLINELEN;
    const uintptr_t unfiltered_sample_ctl2m1 = (unfiltered_sample_ct - 1) / BITCT2;
    const uintptr_t unfiltered_sample_ctp1l2 = 1 + (unfiltered_sample_ct / BITCT2);
    uintptr_t* loadbuf;
    uintptr_t* workbuf;
    char* writebuf;
    if (bigstack_alloc_ul(unfiltered_sample_ctl2m1 + 1, &loadbuf) ||
	bigstack_alloc_ul(unfiltered_sample_ctp1l2, &workbuf) ||
	bigstack_alloc_c(writebuf_blen, &writebuf)) {
      goto make_pseudocontrols_ret_NOMEM;
    }
    loadbuf[unfiltered_sample_ctl2m1] = 0;
    workbuf[unfiltered_sample_ctp1l2 - 1] = 0;
    char* writebuf_flush = &(writebuf[MAXLINELEN]);
    const char* output_missing_geno_ptr = g_output_missing_geno_ptr;
    unsigned char* new_bed_contents = nullptr;
    unsigned char* uwrite_iter;
    if (write_bed) {
      strcpy(outname_end, ".tucc.fam");
      if (fopen_checked(outname, "wb", &outfile)) {
	goto make_pseudocontrols_ret_OPEN_FAIL;
      }
      char* write_iter = writebuf;
      for (uintptr_t trio_idx = 0; trio_idx < trio_ct; ++trio_idx) {
	const uintptr_t child_uidx = (uint32_t)trio_list[trio_idx];
	const char* child_sample_id = (const char*)(&(sample_ids[child_uidx * max_sample_id_blen]));
	const uint32_t child_sample_id_slen = strlen(child_sample_id);
	const char child_sex_char = sexchar(sex_nm, sex_male, child_uidx);
	for (uint32_t is_pseudocontrol = 0; is_pseudocontrol < 2; ++is_pseudocontrol) {
	  write_iter = memcpyax(write_iter, child_sample_id, child_sample_id_slen, '_');
	  *write_iter++ = 'T' + is_pseudocontrol;
	  write_iter = strcpya(write_iter, "\t0\t0\t");
	  *write_iter++ = child_sex_char;
	  *write_iter++ = '\t';
	  *write_iter++ = '2' - is_pseudocontrol;
#ifdef _WIN32
	  *write_iter++ = '\r';
#endif
	  *write_iter++ = '\n';
	  if (write_iter >= writebuf_flush) {
	    if (fwrite_checked(writebuf, write_iter - writebuf, outfile)) {
	      goto make_pseudocontrols_ret_WRITE_FAIL;
	    }
	    write_iter = writebuf;
	  }
	}
      }
      if (write_iter != writebuf) {
	if (fwrite_checked(writebuf, write_iter - writebuf, outfile)) {
	  goto make_pseudocontrols_ret_WRITE_FAIL;
	}
      }
      if (fclose_null(&outfile)) {
	goto make_pseudocontrols_ret_WRITE_FAIL;
      }

      memcpy(&(outname_end[6]), "bi", 2);
      if (fopen_checked(outname, "wb", &outfile)) {
	goto make_pseudocontrols_ret_OPEN_FAIL;
      }
      write_iter = writebuf;
      const char* missing_geno_ptr = g_missing_geno_ptr;
      uint32_t variant_uidx = 0;
      uint32_t chrom_fo_idx = 0xffffffffU;
      uint32_t chrom_end = 0;
      uint32_t chrom_name_blen = 0;
      for (uint32_t variant_idx = 0; variant_idx < marker_ct; ++variant_idx, ++variant_uidx) {
	next_unset_unsafe_ck(marker_exclude, &variant_uidx);
	if (variant_uidx >= chrom_end) {
	  do {
	    ++chrom_fo_idx;
	    chrom_end = chrom_info_ptr->chrom_fo_vidx_start[chrom_fo_idx + 1];
	  } while (variant_uidx >= chrom_end);
	  const uint32_t chrom_idx = chrom_info_ptr->chrom_file_order[chrom_fo_idx];
	  char* chrom_name_end = chrom_name_write(chrom_info_ptr, chrom_idx, chrom_buf);
	  *chrom_name_end = '\t';
	  chrom_name_blen = 1 + (uintptr_t)(chrom_name_end - chrom_buf);
	}
	write_iter = memcpya(write_iter, chrom_buf, chrom_name_blen);
	write_iter = strcpyax(write_iter, &(marker_ids[variant_uidx * max_marker_id_blen]), '\t');
	if (!marker_cms) {
	  *write_iter++ = '0';
	} else {
	  write_iter = dtoa_g_wxp8(marker_cms[variant_uidx], 1, write_iter);
	}
	*write_iter++ = '\t';
	write_iter = uint32toa_x(marker_pos[variant_uidx], '\t', write_iter);
	write_iter = strcpyax(write_iter, cond_replace(marker_allele_ptrs[2 * variant_uidx], missing_geno_ptr, output_missing_geno_ptr), '\t');
	write_iter = strcpya(write_iter, cond_replace(marker_allele_ptrs[2 * variant_uidx + 1], missing_geno_ptr, output_missing_geno_ptr));
#ifdef _WIN32
	*write_iter++ = '\r';
#endif
	*write_iter++ = '\n';
	if (write_iter >= writebuf_flush) {
	  if (fwrite_checked(writebuf, write_iter - writebuf, outfile)) {
	    goto make_pseudocontrols_ret_WRITE_FAIL;
	  }
	  write_iter = writebuf;
	}
      }
      if (write_iter != writebuf) {
	if (fwrite_checked(writebuf, write_iter - writebuf, outfile)) {
	  goto make_pseudocontrols_ret_WRITE_FAIL;
	}
      }
      if (fclose_null(&outfile)) {
	goto make_pseudocontrols_ret_WRITE_FAIL;
      }

      memcpy(&(outname_end[7]), "ed", 2);
      if (fopen_checked(outname, "wb", &outfile)) {
	goto make_pseudocontrols_ret_OPEN_FAIL;
      }
      uwrite_iter = (unsigned char*)memcpyl3a(writebuf, "l\x1b\x01");
    } else {
      if (bigstack_alloc_uc(trio_ct2 * marker_ct + BYTECT, &new_bed_contents)) {
	goto make_pseudocontrols_ret_NOMEM;
      }
      uwrite_iter = new_bed_contents;

      // never flush
      writebuf_flush = (char*)(&(new_bed_contents[trio_ct2 * marker_ct + BYTECT]));
    }
    if (fseeko(bedfile, bed_offset, SEEK_SET)) {
      goto make_pseudocontrols_ret_READ_FAIL;
    }
    const uintptr_t unfiltered_sample_ct4 = (unfiltered_sample_ct + 3) / 4;
    const uintptr_t final_mask = get_final_mask(unfiltered_sample_ct);
    const uint32_t write_word_ct_m1 = (trio_ct - 1) / (BITCT / 4);
    uint32_t variant_uidx = 0;
    for (uint32_t variant_idx = 0; variant_idx < marker_ct; ++variant_idx, ++variant_uidx) {
      if (is_set(marker_exclude, variant_uidx)) {
	variant_uidx = next_unset_unsafe(marker_exclude, variant_uidx);
	if (fseeko(bedfile, bed_offset + ((uint64_t)variant_uidx) * unfiltered_sample_ct4, SEEK_SET)) {
	  goto make_pseudocontrols_ret_READ_FAIL;
	}
      }
      if (load_raw2(unfiltered_sample_ct4, unfiltered_sample_ctl2m1, final_mask, bedfile, loadbuf)) {
	goto make_pseudocontrols_ret_READ_FAIL;
      }
      if (IS_SET(marker_reverse, variant_uidx)) {
	reverse_loadbuf(unfiltered_sample_ct, (unsigned char*)loadbuf);
      }
      // 1. iterate through all trios, setting Mendel errors to missing
      // 2. iterate through trio_list:
      //    a. if child or either parent isn't genotyped, save missing genos
      //    b. otherwise, save appropriate 4-bit genotype pair
      erase_mendel_errors(unfiltered_sample_ct, loadbuf, workbuf, sex_male, trio_error_lookup, trio_ct, 0, multigen);
      uint32_t loop_len = BITCT / 4;
      const uint64_t* trio_list_iter = trio_list;
      // Kept as a byte pointer: uwrite_iter advances in trio_ct2-byte steps,
      // so casting it to uintptr_t* forms a misaligned pointer even before
      // anything is stored through it.
      unsigned char* uwrite_alias = uwrite_iter;
      uint32_t widx = 0;
      while (1) {
	if (widx >= write_word_ct_m1) {
	  if (widx > write_word_ct_m1) {
	    break;
	  }
	  loop_len = 1 + ((trio_ct - 1) % (BITCT / 4));
	}
	uintptr_t cur_write_word = 0;
	for (uint32_t trio_idx_lowbits = 0; trio_idx_lowbits < loop_len; ++trio_idx_lowbits) {
	  const uint64_t trio_code = *trio_list_iter++;
	  const uint64_t family_code = family_list[trio_code >> 32];
	  const uint32_t table_index = EXTRACT_2BIT_GENO(loadbuf, ((uint32_t)trio_code)) + 4 * EXTRACT_2BIT_GENO(loadbuf, ((uint32_t)family_code)) + 16 * EXTRACT_2BIT_GENO(loadbuf, (family_code >> 32));
	  cur_write_word |= tucc_table[table_index] << (trio_idx_lowbits * 4);
	}
        memcpy(&(uwrite_alias[widx++ * sizeof(uintptr_t)]), &cur_write_word, sizeof(uintptr_t));
      }
      uwrite_iter = &(uwrite_iter[trio_ct2]);
      if (uwrite_iter >= ((unsigned char*)writebuf_flush)) {
	if (fwrite_checked(writebuf, uwrite_iter - ((unsigned char*)writebuf), outfile)) {
	  goto make_pseudocontrols_ret_WRITE_FAIL;
	}
	uwrite_iter = (unsigned char*)writebuf;
      }
    }
    if (write_bed) {
      if (uwrite_iter != (unsigned char*)writebuf) {
	if (fwrite_checked(writebuf, uwrite_iter - ((unsigned char*)writebuf), outfile)) {
	  goto make_pseudocontrols_ret_WRITE_FAIL;
	}
      }
      if (fclose_null(&outfile)) {
	goto make_pseudocontrols_ret_WRITE_FAIL;
      }
      outname_end[6] = '\0';
      LOGPRINTFWW("--tucc write-bed: Pseudo cases/controls written to %sbed + %sbim + %sfam .\n", outname, outname, outname);
    } else {
      strcpy(outname_end, ".tucc.ped");
      if (fopen_checked(outname, "wb", &outfile)) {
	goto make_pseudocontrols_ret_OPEN_FAIL;
      }
      writebuf_flush = &(writebuf[MAXLINELEN]);
      char missing4[4];
      missing4[0] = ' ';
      missing4[1] = *output_missing_geno_ptr;
      missing4[2] = ' ';
      missing4[3] = *output_missing_geno_ptr;
      char* write_iter = writebuf;
      for (uintptr_t trio_idx = 0; trio_idx < trio_ct; ++trio_idx) {
	const uintptr_t child_uidx = (uint32_t)trio_list[trio_idx];
	const char* child_fid = (const char*)(&(sample_ids[child_uidx * max_sample_id_blen]));
	const char* iid_start = (const char*)memchr(child_fid, '\t', max_sample_id_blen);
	const uint32_t fid_slen = (uintptr_t)(iid_start - child_fid);
	++iid_start;
	const uint32_t iid_slen = strlen(iid_start);
	const char child_sex_char = sexchar(sex_nm, sex_male, child_uidx);
	for (uint32_t is_pseudocontrol = 0; is_pseudocontrol < 2; ++is_pseudocontrol) {
	  write_iter = memcpyax(write_iter, child_fid, fid_slen, ' ');
	  write_iter = memcpyax(write_iter, iid_start, iid_slen, '_');
	  *write_iter++ = 'T' + is_pseudocontrol;
	  write_iter = strcpya(write_iter, " 0 0 ");
	  *write_iter++ = child_sex_char;
	  *write_iter++ = ' ';
	  *write_iter++ = '2' - is_pseudocontrol;
	  *write_iter++ = ' ';
	  if (write_iter >= writebuf_flush) {
	    if (fwrite_checked(writebuf, write_iter - writebuf, outfile)) {
	      goto make_pseudocontrols_ret_WRITE_FAIL;
	    }
	    write_iter = writebuf;
	  }
	  variant_uidx = 0;
	  const unsigned char* cur_geno_base = &(new_bed_contents[trio_idx / 2]);
	  const uint32_t cur_shift = ((trio_idx % 2) * 2 + is_pseudocontrol) * 2;
	  for (uint32_t variant_idx = 0; variant_idx < marker_ct; ++variant_idx, ++variant_uidx) {
	    next_unset_unsafe_ck(marker_exclude, &variant_uidx);
	    const uint32_t cur_geno = (cur_geno_base[variant_idx * trio_ct2] >> cur_shift) & 3;
	    if (cur_geno == 1) {
	      write_iter = memcpya(write_iter, missing4, 4);
	    } else {
	      *write_iter++ = ' ';
	      const char* a1_allele = marker_allele_ptrs[2 * variant_uidx];
	      const char* a2_allele = marker_allele_ptrs[2 * variant_uidx + 1];
	      if (cur_geno == 3) {
		write_iter = strcpya(write_iter, a2_allele);
	      } else {
		write_iter = strcpya(write_iter, a1_allele);
	      }
	      *write_iter++ = ' ';
	      if (cur_geno == 0) {
		write_iter = strcpya(write_iter, a1_allele);
	      } else {
		write_iter = strcpya(write_iter, a2_allele);
	      }
	    }
	    if (write_iter >= writebuf_flush) {
	      if (fwrite_checked(writebuf, write_iter - writebuf, outfile)) {
		goto make_pseudocontrols_ret_WRITE_FAIL;
	      }
	      write_iter = writebuf;
	    }
	  }
#ifdef _WIN32
	  *write_iter++ = '\r';
#endif
	  *write_iter++ = '\n';
	}
      }
      if (write_iter != writebuf) {
	if (fwrite_checked(writebuf, write_iter - writebuf, outfile)) {
	  goto make_pseudocontrols_ret_WRITE_FAIL;
	}
      }
      if (fclose_null(&outfile)) {
	goto make_pseudocontrols_ret_WRITE_FAIL;
      }
      LOGPRINTFWW("--tucc: Pseudo cases/controls written to %s .\n", outname);
    }
  }
  while (0) {
  make_pseudocontrols_ret_NOMEM:
    retval = RET_NOMEM;
    break;
  make_pseudocontrols_ret_OPEN_FAIL:
    retval = RET_OPEN_FAIL;
    break;
  make_pseudocontrols_ret_READ_FAIL:
    retval = RET_READ_FAIL;
    break;
  make_pseudocontrols_ret_WRITE_FAIL:
    retval = RET_WRITE_FAIL;
    break;
  make_pseudocontrols_ret_INVALID_CMDLINE:
    retval = RET_INVALID_CMDLINE;
    break;
  }
 make_pseudocontrols_ret_1:
  bigstack_reset(bigstack_mark);
  fclose_cond(outfile);
  return retval;
}

// --assoc gene-dropping permutation test.
//
// PLINK 1.07's implementation picked each transmitted allele by allele code
// rather than by haplotype, reused those choices for every variant (so even
// unlinked variants were perfectly coupled), could generate children from
// their parents' stale genotypes in multigenerational pedigrees, and treated
// chrX/chrY/MT as autosomal.
//
// The niche gene-dropping fills is a stratification-robust empirical p-value
// for an ordinary population-based statistic, with founder genotypes held
// fixed.  Only the meioses we can see are randomized: a sample whose father
// and mother are both present is a "child", and everyone else keeps their
// observed genotype.
//
// Adaptive permutation (EMP1 only) supports multigenerational pedigrees.
// Variants are independent of each other (each gets its own random stream),
// so no phase information is needed: children are processed in topological
// order, and in each replicate each randomized child draws one allele from
// each heterozygous parent's *current-replicate* genotype.  At each variant,
// a child is randomized unless
//   - a parent is held fixed with a missing genotype (an unknown founder
//     genotype can't be simulated without a population model), or
//   - its connected pedigree (parent links, duos included) has a Mendel
//     error at the variant: some child's observed call is impossible given
//     its ancestors' observed calls, with missing calls and absent parents
//     unconstrained.  We can't tell which call is wrong, and cutting only
//     the child's incoming edges would make the set of cut edges depend on
//     the observed transmissions (a randomizable parent's observed call can
//     be what exposes the error), so the whole pedigree is held fixed.
//     This depends only on the data, and a simulated configuration is never
//     flagged.  The cost in power can be large for big pedigrees, so the
//     help text recommends --set-me-missing.
// A randomized child whose own call is missing still gets a hidden genotype,
// which is passed on to its children; the call stays missing in the
// statistic, so allele-observation counts never change.
//
// A child held fixed (including a child with only one parent present)
// still depends on its parents: if it, or a fixed descendant through it,
// has an observed call, a randomized parent would lose its real correlation
// with that call in the replicates only, inflating the false-positive rate
// when relatives share phenotypes.  Such parents are frozen (held fixed)
// too, which can cascade up the pedigree; this repeats until nothing
// changes.  (On chrX, a son doesn't depend on his father.)
//
// "Known about its ancestors" is tracked as an interval of possible values
// per sample (a single value when the call is observed), propagated from
// parents to children.  Every multi-value interval of diploid dosages
// contains 1, and a heterozygous parent can transmit either allele, so
// per-child interval checks guarantee that the observed calls are jointly
// possible.  On chrX that argument fails for a randomized male with a missing
// call (his daughters could demand different alleles from him), so his
// daughters are held fixed instead, unless his simulated allele is
// determined.
//
// Every choice of what to randomize may depend on missingness and on the
// calls of samples held fixed, but never on the observed call of a sample
// being randomized: otherwise the choice itself would select on the
// transmissions being tested (e.g. randomizing a sample only when its
// observed call is homozygous).  The Mendel-error flag is the one exception,
// and it's safe because no simulated configuration can be flagged.  On
// chrX, Mendel errors that only show up jointly (daughters demanding
// different alleles from a father with a missing call) are found by
// genotype elimination over nuclear families.  A father named in the .fam
// file but excluded from the analysis takes part when two or more samples
// name him (as in populate_pedigree_rel_info()'s stray parents), so
// excluding him doesn't hide the error.  He connects pedigrees only on chrX,
// where his single allele constrains his daughters; elsewhere an absent
// parent can always be heterozygous, so pedigrees stay as the parent links
// in the analyzed dataset define them.
//
// QT: the statistic is computed from per-genotype-class counts and sums of
// phenotypes centered over the variant's analyzed samples, so a phenotype
// mean far from theirs costs no precision.  yss - ess still cancels for
// near-perfect fits, so mathematically tied statistics (a transmission
// pattern and its complement) could compare unequal; fits with r^2 > 0.9999
// are recomputed with a directly summed residual (within-class deviations,
// plus deviation from linearity when all three classes are present), and
// fits whose residual is below rounding noise count as perfect.
//
// max(T): independent draws across variants would break the LD between
// them, so instead one fair coin is flipped per child per chromosome.  On
// heads, both of the child's transmissions are complemented across the
// whole chromosome, which preserves the (unobserved) crossovers:
//   child_dosage' = father_dosage + mother_dosage - child_dosage
// This works even when all three are heterozygous (the dosage then can't
// change), at the cost of fewer possible randomizations.  The complement
// rule needs fixed parental genotypes, so max(T) rejects multigenerational
// pedigrees (any randomized child with a child of its own in the dataset,
// even with the other parent absent), and only randomizes children whose
// call and parents' calls are all nonmissing; the Mendel-error rule is the
// same as above.
//
// chrX: a male child's only X comes from his mother (dosage' = mother -
// child, in allele units); a female child's paternal allele is her father's
// only allele.  Children of unknown sex are held fixed on chrX.  chrY, MT,
// and other haploid chromosomes have no random transmission, so they are
// excluded.
//
// Variants where no phenotyped child's genotype can change, or (QT) where
// the analyzed phenotypes are constant, are reported as NA and excluded
// from max(T).  A variant whose observed statistic is undefined but whose
// replicates can have a defined one (e.g. monomorphic among phenotyped
// samples only before gene-dropping) is reported as NA but still takes part
// in max(T).  Ties are recognized with a relative tolerance, since
// orig - EPSILON rounds back to orig for huge statistics.
//
// --linear/--logistic genedrop (glm_genedrop()) reuse all of the above with
// a regression statistic supplied by plink_glm.c: the "phenotyped" samples
// are the regression's analyzed samples (phenotype and covariates present),
// and each replicate's genotypes are written into a collapsed .bed-encoded
// buffer that the backend refits from scratch.  Failed regressions are
// excluded from the variant-specific EMP1 calculation (as with
// label-swapping permutation) and from each replicate's maximum statistic.
// EMP2 is computed across all replicates with at least one successful
// regression, one reference distribution shared by every variant (EMP2
// conditioned on each variant's own regression succeeding would not
// control the familywise error rate).  Consequently, EMP2 can occasionally
// be smaller than EMP1, particularly when regression failures are frequent
// at the tested variant.  A variant whose observed regression fails is NA,
// but still takes part in max(T) when a child's genotype can change.

typedef struct gd_kid_struct {
  double y; // QT phenotype (centered over the variant's analyzed samples)
  uint32_t kid_idx; // for coin lookup
  uint32_t is_case;
  uint32_t cur_a; // observed A1 allele count
  uint32_t comp_a; // allele count after complement
  uint32_t scale; // QT genotype value per allele (1 diploid, 2 haploid)
  uint32_t pheno_idx;
} Gd_kid;

// adaptive permutation: one randomized child at one variant
typedef struct gd_node_struct {
  double y; // QT phenotype (centered over the variant's analyzed samples)
  uint32_t slot;
  uint32_t fslot; // unused for chrX males
  uint32_t mslot;
  uint32_t mode; // GD_AUTOSOMAL, GD_X_MALE, GD_X_FEMALE
  uint32_t contrib; // 1 if the child's call enters the statistic
  uint32_t is_case;
  uint32_t cur_a; // observed A1 allele count
  uint32_t scale; // QT genotype value per allele (1 diploid, 2 haploid)
  uint32_t pheno_idx;
} Gd_node;

typedef struct gd_tally_struct {
  // QT: per genotype class (0-2), sample count and sum of phenotypes
  // centered over this variant's analyzed samples; total sum of squares
  double nk[3];
  double sk[3];
  double tss;
  uint32_t case_a1;
  uint32_t case_obs;
  uint32_t ctrl_a1;
  uint32_t ctrl_obs;
  uint32_t nanal;
  uint32_t y_varies; // QT: analyzed phenotypes not all identical
} Gd_tally;

static uintptr_t* g_gd_loadbuf;
static uintptr_t g_gd_loadbuf_wct;
static const uint32_t* g_gd_pheno_uidxs;
static const unsigned char* g_gd_pheno_male;
static const unsigned char* g_gd_pheno_case;
static const double* g_gd_pheno_y;
static const uint32_t* g_gd_kid_info; // child, father, mother, pheno_idx
static const uintptr_t* g_gd_sex_nm;
static const unsigned char* g_gd_block_is_x;
static const uint32_t* g_gd_block_slot;
static Gd_kid* g_gd_kids;
static double* g_gd_orig_stat;
static uint32_t* g_gd_2success;
static uint32_t* g_gd_attempt;
static uintptr_t* g_gd_coins;
static double* g_gd_maxt_results;
static double* g_gd_msa;
static sfmt_t* g_gd_sfmts;
// adaptive-permutation pedigree: slots [0, node_ct) are the children in
// topological order, and slots [node_ct, slot_ct) are the other parents
static const uint32_t* g_gd_slot_uidx;
static const unsigned char* g_gd_slot_sex; // 0 = female, 1 = male, 2 = unknown
static const uint32_t* g_gd_node_parents; // father slot, mother slot
static const uint32_t* g_gd_node_pheno; // pheno_idx, or UINT32_MAX
static unsigned char* g_gd_pedws;
static Gd_node* g_gd_nodes;
static const Gd_glm_backend* g_gd_glm; // --linear/--logistic statistic
static uint32_t* g_gd_fail; // regression failures per variant (glm only)
static unsigned char* g_gd_qt_gbuf; // QT: per-thread genotype values
static double* g_gd_qt_yc; // QT: per-thread per-variant centered phenotypes
static const uint32_t* g_gd_slot_comp; // connected-pedigree index
static const uint32_t* g_gd_kid_comp; // max(T): each child's pedigree
static uintptr_t* g_gd_mendel_ct; // per thread, cacheline-spaced
static uintptr_t g_gd_pedws_stride;
static uint32_t g_gd_comp_ct;
// chrX Mendel-error detection.  Entities: pedigree slots [0, slot_ct), then
// "extra kids" (samples outside the pedigree whose father is a stray
// father), then stray fathers (fathers named in the .fam file but absent
// from the analyzed dataset, named by two or more samples of known sex).
// Nuclear families: parents (father, mother entity; UINT32_MAX = absent),
// children of known sex in [kid_start[f], kid_start[f + 1]).
static const uint32_t* g_gd_comp_to_xcomp;
static const uint32_t* g_gd_xfam_comp;
static uint32_t g_gd_xcomp_ct;
static const uint32_t* g_gd_extra_uidx;
static const unsigned char* g_gd_extra_sex;
static uint32_t g_gd_extra_ct;
static uint32_t g_gd_elim_ct; // total entity count
static const uint32_t* g_gd_xfam_parents;
static const uint32_t* g_gd_xfam_kid_start;
static const uint32_t* g_gd_xfam_kids;
static uint32_t g_gd_xfam_ct;
static uint32_t g_gd_slot_ct;
static uint32_t g_gd_node_ct;
static uintptr_t g_gd_perm_ct;
static double g_gd_aperm_alpha;
static double g_gd_aperm_intercept;
static double g_gd_aperm_slope;
static double g_gd_aperm_ci_zt;
static uint32_t g_gd_seed[4];
static uint32_t g_gd_pheno_ct;
static uint32_t g_gd_kid_ct;
static uint32_t g_gd_kid_ctl;
static uint32_t g_gd_thread_ct;
static uint32_t g_gd_is_qt;
static uint32_t g_gd_fisher;
static uint32_t g_gd_midp;
static uint32_t g_gd_maxt;
static uint32_t g_gd_aperm_max;
static uint32_t g_gd_aperm_first;
static uint32_t g_gd_block_start;
static uint32_t g_gd_block_size;

#define GD_MISSING 3

#define GD_QT_UNANALYZED 255

// max(T) maximum of a replicate whose regressions all fail
#define GD_MAXT_UNDEF -1.0

// r^2 above which gd_qt_tsq() defers to gd_qt_tsq_stable(): the fast
// formula's relative error is ~1e-16 / (1 - r^2), which must stay well below
// the tie tolerance (2^-30).
#define GD_QT_R2_STABLE_MAX 0.9999

// residual / explained sum of squares at or below which a fit is treated as
// perfect (rounding noise is ~1e-30; real fits that good don't occur)
#define GD_QT_PERFECT_FIT_RSS 1e-20

#define GD_AUTOSOMAL 0
#define GD_X_MALE 1
#define GD_X_FEMALE 2

// per-variant states of pedigree slots
#define GD_FIXED 0
#define GD_FIXED_MISSING 1
#define GD_CONST 2 // randomized, but only one outcome is possible
#define GD_RANDOM 3

static const uint32_t g_gd_a1_dosage[4] = {2, GD_MISSING, 1, 0};

static void gd_scan_tally(const uintptr_t* loadbuf, uint32_t is_x, unsigned char* qt_gbuf, double* qt_yc, Gd_tally* tallyp) {
  // Fills *tallyp with the observed statistic's components.  QT: also fills
  // qt_gbuf[] with each phenotyped sample's genotype value (0-2), or
  // GD_QT_UNANALYZED, and qt_yc[] with the analyzed samples' phenotypes
  // centered over the analyzed samples (two-pass, so a phenotype mean far
  // from the analyzed samples' doesn't cost precision).
  const uint32_t pheno_ct = g_gd_pheno_ct;
  const uint32_t is_qt = g_gd_is_qt;
  const uint32_t* pheno_uidxs = g_gd_pheno_uidxs;
  const unsigned char* pheno_male = g_gd_pheno_male;
  const unsigned char* pheno_case = g_gd_pheno_case;
  const double* pheno_y = g_gd_pheno_y;
  double ysum = 0.0;
  uint32_t case_a1 = 0;
  uint32_t case_obs = 0;
  uint32_t ctrl_a1 = 0;
  uint32_t ctrl_obs = 0;
  uint32_t nanal = 0;
  uint32_t y_varies = 0;
  uint32_t pheno_idx;
  uint32_t code;
  uint32_t ploidy;
  uint32_t aa;
  double yy;
  double y_first = 0.0;
  for (pheno_idx = 0; pheno_idx < pheno_ct; pheno_idx++) {
    code = EXTRACT_2BIT_GENO(loadbuf, pheno_uidxs[pheno_idx]);
    if (is_qt) {
      qt_gbuf[pheno_idx] = GD_QT_UNANALYZED;
    }
    if (code == 1) {
      continue;
    }
    if (is_x && pheno_male[pheno_idx]) {
      if (code == 2) {
	// heterozygous haploid call; treated as missing, as in --assoc
	continue;
      }
      ploidy = 1;
      aa = (code == 0);
    } else {
      ploidy = 2;
      aa = g_gd_a1_dosage[code];
    }
    if (is_qt) {
      qt_gbuf[pheno_idx] = aa * (3 - ploidy);
      yy = pheno_y[pheno_idx];
      if (!nanal) {
	y_first = yy;
      } else if (yy != y_first) {
	y_varies = 1;
      }
      nanal++;
      ysum += yy;
    } else if (pheno_case[pheno_idx]) {
      case_a1 += aa;
      case_obs += ploidy;
    } else {
      ctrl_a1 += aa;
      ctrl_obs += ploidy;
    }
  }
  if (is_qt) {
    double ymean = nanal? (ysum / ((double)((int32_t)nanal))) : 0.0;
    double tss = 0.0;
    uint32_t gg;
    for (gg = 0; gg < 3; gg++) {
      tallyp->nk[gg] = 0.0;
      tallyp->sk[gg] = 0.0;
    }
    for (pheno_idx = 0; pheno_idx < pheno_ct; pheno_idx++) {
      gg = qt_gbuf[pheno_idx];
      if (gg != GD_QT_UNANALYZED) {
	yy = pheno_y[pheno_idx] - ymean;
	qt_yc[pheno_idx] = yy;
	tallyp->nk[gg] += 1.0;
	tallyp->sk[gg] += yy;
	tss += yy * yy;
      }
    }
    tallyp->tss = tss;
  }
  tallyp->case_a1 = case_a1;
  tallyp->case_obs = case_obs;
  tallyp->ctrl_a1 = ctrl_a1;
  tallyp->ctrl_obs = ctrl_obs;
  tallyp->nanal = nanal;
  tallyp->y_varies = y_varies;
}

static uint32_t gd_scan_variant(const uintptr_t* loadbuf, uint32_t is_x, const unsigned char* comp_flag, const double* qt_yc, Gd_kid* kids) {
  // max(T): fills kids[] with the children whose genotype can change on
  // complement.  Returns the number of such children.  Children in a
  // pedigree with a Mendel error at this variant are held fixed.
  const uint32_t kid_ct = g_gd_kid_ct;
  const uint32_t is_qt = g_gd_is_qt;
  const unsigned char* pheno_male = g_gd_pheno_male;
  const unsigned char* pheno_case = g_gd_pheno_case;
  const uint32_t* kid_info = g_gd_kid_info;
  const uint32_t* kid_comp = g_gd_kid_comp;
  const uintptr_t* sex_nm = g_gd_sex_nm;
  Gd_kid* kid_write = kids;
  uint32_t pheno_idx;
  uint32_t kid_idx;
  uint32_t code;
  uint32_t aa;
  uint32_t fd;
  uint32_t md;
  uint32_t lo;
  uint32_t hi;
  uint32_t comp;
  uint32_t scale;
  for (kid_idx = 0; kid_idx < kid_ct; kid_idx++) {
    if (comp_flag[kid_comp[kid_idx]]) {
      continue;
    }
    const uint32_t* cur_info = &(kid_info[4 * kid_idx]);
    const uint32_t child_code = EXTRACT_2BIT_GENO(loadbuf, cur_info[0]);
    const uint32_t mother_code = EXTRACT_2BIT_GENO(loadbuf, cur_info[2]);
    pheno_idx = cur_info[3];
    if ((child_code == 1) || (mother_code == 1)) {
      continue;
    }
    md = g_gd_a1_dosage[mother_code];
    if (!is_x) {
      code = EXTRACT_2BIT_GENO(loadbuf, cur_info[1]);
      if (code == 1) {
	continue;
      }
      fd = g_gd_a1_dosage[code];
      aa = g_gd_a1_dosage[child_code];
      // range of possible child dosages; contiguous, so this is also the
      // Mendel consistency check
      lo = (fd == 2) + (md == 2);
      hi = (fd != 0) + (md != 0);
      comp = fd + md - aa;
      scale = 1;
    } else if (pheno_male[pheno_idx]) {
      if (child_code == 2) {
	continue;
      }
      aa = (child_code == 0);
      lo = (md == 2);
      hi = (md != 0);
      comp = md - aa;
      scale = 2;
    } else {
      if (!IS_SET(sex_nm, cur_info[0])) {
	continue;
      }
      code = EXTRACT_2BIT_GENO(loadbuf, cur_info[1]);
      if ((code == 1) || (code == 2)) {
	// father missing, or heterozygous haploid call
	continue;
      }
      fd = (code == 0); // paternal allele
      aa = g_gd_a1_dosage[child_code];
      lo = fd + (md == 2);
      hi = fd + (md != 0);
      comp = 2 * fd + md - aa;
      scale = 1;
    }
    if ((aa < lo) || (aa > hi) || (lo == hi)) {
      // Mendel error, or deterministic transmission
      continue;
    }
    if (comp == aa) {
      continue;
    }
    kid_write->kid_idx = kid_idx;
    kid_write->pheno_idx = pheno_idx;
    kid_write->cur_a = aa;
    kid_write->comp_a = comp;
    kid_write->scale = scale;
    if (is_qt) {
      kid_write->y = qt_yc[pheno_idx];
      kid_write->is_case = 0;
    } else {
      kid_write->y = 0.0;
      kid_write->is_case = pheno_case[pheno_idx];
    }
    kid_write++;
  }
  return (uint32_t)(kid_write - kids);
}

static inline uint32_t gd_elim_male(const unsigned char* slot_sex, const unsigned char* extra_sex, uint32_t slot_ct, uint32_t kid_entity) {
  // chrX nuclear-family children always have known sex
  return (kid_entity < slot_ct)? slot_sex[kid_entity] : extra_sex[kid_entity - slot_ct];
}

static uint32_t gd_x_eliminate(const uintptr_t* loadbuf, const unsigned char* obs, unsigned char* comp_flag) {
  // chrX: the per-child interval check above can't see that a male with a
  // missing call must transmit the *same* allele to all his daughters (also
  // through daughters with missing calls).  Genotype elimination (Lange &
  // Goradia 1987) over the nuclear families catches that: repeatedly drop
  // each sample's possible values that no combination of its nuclear
  // family's possible values supports, and flag the pedigree when a family
  // has no consistent combination left.  This is exact for pedigrees
  // without loops; with loops it can miss an inconsistency, but it never
  // flags a Mendelian configuration.
  // On entry, comp_flag[] has the autosomal components flagged by the
  // per-child checks.  A chrX component (which can join several autosomal
  // components through a stray father) is flagged when any of its
  // autosomal components is, or when elimination fails in it; on return,
  // comp_flag[] has every autosomal component of a flagged chrX component
  // set.  Returns the number of flagged chrX components.  The chrX flags,
  // dom[] and kid_poss[] (indexed by entity) are scratch, after
  // comp_flag[].
  const uint32_t slot_ct = g_gd_slot_ct;
  const uint32_t extra_ct = g_gd_extra_ct;
  const uint32_t elim_ct = g_gd_elim_ct;
  const uint32_t* extra_uidx = g_gd_extra_uidx;
  const unsigned char* extra_sex = g_gd_extra_sex;
  const uint32_t xfam_ct = g_gd_xfam_ct;
  const unsigned char* slot_sex = g_gd_slot_sex;
  const uint32_t comp_ct = g_gd_comp_ct;
  const uint32_t xcomp_ct = g_gd_xcomp_ct;
  const uint32_t* comp_to_xcomp = g_gd_comp_to_xcomp;
  const uint32_t* xfam_comp = g_gd_xfam_comp;
  const uint32_t* xfam_parents = g_gd_xfam_parents;
  const uint32_t* xfam_kid_start = g_gd_xfam_kid_start;
  const uint32_t* xfam_kids = g_gd_xfam_kids;
  unsigned char* xflag = &(comp_flag[comp_ct]);
  unsigned char* dom = &(xflag[xcomp_ct]);
  unsigned char* kid_poss = &(dom[elim_ct]);
  uint32_t flagged_ct = 0;
  uint32_t changed;
  uint32_t slot;
  uint32_t aa;
  uint32_t code;
  uint32_t comp_idx;
  memset(xflag, 0, xcomp_ct);
  for (comp_idx = 0; comp_idx < comp_ct; comp_idx++) {
    if (comp_flag[comp_idx]) {
      xflag[comp_to_xcomp[comp_idx]] = 1;
    }
  }
  for (slot = 0; slot < slot_ct; slot++) {
    aa = obs[slot];
    // bit v set = value v possible (allele count; males are haploid)
    if (aa != GD_MISSING) {
      dom[slot] = 1U << aa;
    } else {
      dom[slot] = (slot_sex[slot] == 1)? 3 : 7;
    }
  }
  for (uint32_t extra_idx = 0; extra_idx < extra_ct; extra_idx++) {
    code = EXTRACT_2BIT_GENO(loadbuf, extra_uidx[extra_idx]);
    if (extra_sex[extra_idx]) {
      // heterozygous haploid call treated as missing
      dom[slot_ct + extra_idx] = (code == 0)? 2 : ((code == 3)? 1 : 3);
    } else {
      dom[slot_ct + extra_idx] = (code == 1)? 7 : (1U << g_gd_a1_dosage[code]);
    }
  }
  for (slot = slot_ct + extra_ct; slot < elim_ct; slot++) {
    dom[slot] = 3;
  }
  do {
    changed = 0;
    for (uint32_t fam_idx = 0; fam_idx < xfam_ct; fam_idx++) {
      const uint32_t fslot = xfam_parents[2 * fam_idx];
      const uint32_t mslot = xfam_parents[2 * fam_idx + 1];
      const uint32_t kid_start = xfam_kid_start[fam_idx];
      const uint32_t kid_end = xfam_kid_start[fam_idx + 1];
      const uint32_t xcomp_idx = xfam_comp[fam_idx];
      if (xflag[xcomp_idx]) {
	continue;
      }
      // an absent father's allele is free; an absent mother acts like a
      // heterozygote (either allele)
      const uint32_t fdom = (fslot == UINT32_MAX)? 3 : dom[fslot];
      const uint32_t mdom = (mslot == UINT32_MAX)? 2 : dom[mslot];
      uint32_t new_fdom = 0;
      uint32_t new_mdom = 0;
      uint32_t kid_idx;
      for (kid_idx = kid_start; kid_idx < kid_end; kid_idx++) {
	kid_poss[xfam_kids[kid_idx]] = 0;
      }
      for (uint32_t fv = 0; fv < 2; fv++) {
	if (!((fdom >> fv) & 1)) {
	  continue;
	}
	for (uint32_t mv = 0; mv < 3; mv++) {
	  if (!((mdom >> mv) & 1)) {
	    continue;
	  }
	  // possible maternal alleles, as a value bitmask
	  const uint32_t mtrans = (mv == 0)? 1 : ((mv == 2)? 2 : 3);
	  for (kid_idx = kid_start; kid_idx < kid_end; kid_idx++) {
	    slot = xfam_kids[kid_idx];
	    if (!(dom[slot] & (gd_elim_male(slot_sex, extra_sex, slot_ct, slot)? mtrans : (mtrans << fv)))) {
	      break;
	    }
	  }
	  if (kid_idx < kid_end) {
	    continue;
	  }
	  new_fdom |= 1U << fv;
	  new_mdom |= 1U << mv;
	  for (kid_idx = kid_start; kid_idx < kid_end; kid_idx++) {
	    slot = xfam_kids[kid_idx];
	    kid_poss[slot] |= dom[slot] & (gd_elim_male(slot_sex, extra_sex, slot_ct, slot)? mtrans : (mtrans << fv));
	  }
	}
      }
      if (!new_fdom) {
	xflag[xcomp_idx] = 1;
	continue;
      }
      if ((fslot != UINT32_MAX) && (new_fdom != dom[fslot])) {
	dom[fslot] = new_fdom;
	changed = 1;
      }
      if ((mslot != UINT32_MAX) && (new_mdom != dom[mslot])) {
	dom[mslot] = new_mdom;
	changed = 1;
      }
      for (kid_idx = kid_start; kid_idx < kid_end; kid_idx++) {
	slot = xfam_kids[kid_idx];
	if (kid_poss[slot] != dom[slot]) {
	  dom[slot] = kid_poss[slot];
	  changed = 1;
	}
      }
    }
  } while (changed);
  for (comp_idx = 0; comp_idx < xcomp_ct; comp_idx++) {
    flagged_ct += xflag[comp_idx];
  }
  for (comp_idx = 0; comp_idx < comp_ct; comp_idx++) {
    comp_flag[comp_idx] = xflag[comp_to_xcomp[comp_idx]];
  }
  return flagged_ct;
}

static uint32_t gd_load_obs_and_flag_mendel(const uintptr_t* loadbuf, uint32_t is_x, unsigned char* ws, unsigned char* comp_flag) {
  // Loads each pedigree slot's observed call into ws[slot_ct..2*slot_ct),
  // and sets comp_flag[] for the connected pedigrees with a Mendel error at
  // this variant: a child (one or both parents present) whose observed call
  // is impossible given its ancestors' observed calls, with missing calls
  // and absent parents unconstrained.  This depends only on the data, never
  // on which transmissions are randomized; and since every simulated
  // configuration is Mendelian, a replicate could never be flagged.  Returns
  // the number of flagged pedigrees.
  const uint32_t slot_ct = g_gd_slot_ct;
  const uint32_t node_ct = g_gd_node_ct;
  const uint32_t comp_ct = g_gd_comp_ct;
  const uint32_t* slot_uidx = g_gd_slot_uidx;
  const unsigned char* slot_sex = g_gd_slot_sex;
  const uint32_t* node_parents = g_gd_node_parents;
  const uint32_t* slot_comp = g_gd_slot_comp;
  unsigned char* obs = &(ws[slot_ct]);
  // scratch ranges; gd_scan_ped() overwrites these afterward
  unsigned char* lo = &(ws[5 * slot_ct]);
  unsigned char* hi = &(ws[6 * slot_ct]);
  uint32_t flagged_ct = 0;
  uint32_t slot;
  uint32_t code;
  uint32_t aa;
  uint32_t fslot;
  uint32_t mslot;
  uint32_t sex;
  uint32_t ll;
  uint32_t hh;
  memset(comp_flag, 0, comp_ct);
  for (slot = 0; slot < slot_ct; slot++) {
    code = EXTRACT_2BIT_GENO(loadbuf, slot_uidx[slot]);
    sex = slot_sex[slot];
    if (code == 1) {
      aa = GD_MISSING;
    } else if (is_x && (sex == 1)) {
      // heterozygous haploid call treated as missing, as in --assoc
      aa = (code == 2)? GD_MISSING : (code == 0);
    } else {
      aa = g_gd_a1_dosage[code];
    }
    obs[slot] = aa;
    if (slot >= node_ct) {
      // founder
      if (aa == GD_MISSING) {
	lo[slot] = 0;
	hi[slot] = (is_x && (sex == 1))? 1 : 2;
      } else {
	lo[slot] = aa;
	hi[slot] = aa;
      }
    }
  }
  for (slot = 0; slot < node_ct; slot++) {
    aa = obs[slot];
    fslot = node_parents[2 * slot];
    mslot = node_parents[2 * slot + 1];
    sex = slot_sex[slot];
    if (is_x && (sex == 2)) {
      // ploidy unknown: no check (such a sample can't be a parent)
      lo[slot] = 0;
      hi[slot] = 2;
      continue;
    }
    // maternal transmission
    if (mslot == UINT32_MAX) {
      ll = 0;
      hh = 1;
    } else {
      ll = (lo[mslot] == 2);
      hh = (hi[mslot] != 0);
    }
    if (!is_x) {
      if (fslot == UINT32_MAX) {
	hh += 1;
      } else {
	ll += (lo[fslot] == 2);
	hh += (hi[fslot] != 0);
      }
    } else if (!sex) {
      // a daughter's paternal allele is her father's only allele
      if (fslot == UINT32_MAX) {
	hh += 1;
      } else {
	ll += lo[fslot];
	hh += hi[fslot];
      }
    }
    if (aa == GD_MISSING) {
      lo[slot] = ll;
      hi[slot] = hh;
    } else {
      if (((aa < ll) || (aa > hh)) && (!comp_flag[slot_comp[slot]])) {
	comp_flag[slot_comp[slot]] = 1;
	flagged_ct++;
      }
      lo[slot] = aa;
      hi[slot] = aa;
    }
  }
  if (is_x) {
    // counts chrX components instead
    flagged_ct = gd_x_eliminate(loadbuf, obs, comp_flag);
  }
  return flagged_ct;
}

static uint32_t gd_scan_ped(uint32_t is_x, unsigned char* ws, const unsigned char* comp_flag, const double* qt_yc, Gd_node* nodes) {
  // Adaptive permutation: decides which children are randomized at this
  // variant, initializes ws's genotype array for the simulation, and fills
  // nodes[] (in topological order) with the randomized children that can
  // affect the statistic.  Returns the number of such children.  Requires
  // gd_load_obs_and_flag_mendel() to have been called.
  const uint32_t slot_ct = g_gd_slot_ct;
  const uint32_t node_ct = g_gd_node_ct;
  const uint32_t is_qt = g_gd_is_qt;
  const uint32_t* slot_comp = g_gd_slot_comp;
  const unsigned char* slot_sex = g_gd_slot_sex;
  const uint32_t* node_parents = g_gd_node_parents;
  const uint32_t* node_pheno = g_gd_node_pheno;
  const unsigned char* pheno_case = g_gd_pheno_case;
  // val[]: genotype used by the simulation (fixed and constant slots only;
  //   randomized slots are overwritten in each replicate)
  // olo[]/ohi[]: range of values consistent with the observed calls of the
  //   sample and its ancestors
  // slo[]/shi[]: range of values the simulation can produce
  unsigned char* val = ws;
  unsigned char* obs = &(ws[slot_ct]);
  unsigned char* state = &(ws[2 * slot_ct]);
  unsigned char* olo = &(ws[3 * slot_ct]);
  unsigned char* ohi = &(ws[4 * slot_ct]);
  unsigned char* slo = &(ws[5 * slot_ct]);
  unsigned char* shi = &(ws[6 * slot_ct]);
  unsigned char* needed = &(ws[7 * slot_ct]);
  unsigned char* frozen = &(ws[8 * slot_ct]);
  unsigned char* info = &(ws[9 * slot_ct]);
  Gd_node* node_write = nodes;
  uint32_t slot;
  uint32_t aa;
  uint32_t fslot;
  uint32_t mslot;
  uint32_t sex;
  uint32_t ol;
  uint32_t oh;
  uint32_t sl;
  uint32_t sh;
  uint32_t pheno_idx;
  uint32_t contrib;
  uint32_t changed;
  // A Mendel error freezes its entire connected pedigree: we can't tell
  // which call is wrong, and cutting only the child's incoming edges would
  // make the set of cut edges depend on the observed transmissions.
  for (slot = 0; slot < node_ct; slot++) {
    frozen[slot] = comp_flag[slot_comp[slot]];
  }
  while (1) {
    // Decide who is randomized, given the frozen set.  Founders
    // (parent-only slots) first, then the children in topological order.
    for (uint32_t slot_ii = 0; slot_ii < slot_ct; slot_ii++) {
      slot = slot_ii + node_ct;
      if (slot >= slot_ct) {
	slot -= slot_ct;
      }
      aa = obs[slot];
      if (slot < node_ct) {
	fslot = node_parents[2 * slot];
	mslot = node_parents[2 * slot + 1];
	sex = slot_sex[slot];
	if (frozen[slot] || (fslot == UINT32_MAX) || (mslot == UINT32_MAX) || (is_x && (sex == 2)) || (state[mslot] == GD_FIXED_MISSING)) {
	  goto gd_scan_ped_fixed;
	}
	// possible maternal transmissions
	ol = (olo[mslot] == 2);
	oh = (ohi[mslot] != 0);
	sl = (slo[mslot] == 2);
	sh = (shi[mslot] != 0);
	if ((!is_x) || (!sex)) {
	  if (state[fslot] == GD_FIXED_MISSING) {
	    goto gd_scan_ped_fixed;
	  }
	  if (!is_x) {
	    ol += (olo[fslot] == 2);
	    oh += (ohi[fslot] != 0);
	    sl += (slo[fslot] == 2);
	    sh += (shi[fslot] != 0);
	  } else {
	    if ((obs[fslot] == GD_MISSING) && (slo[fslot] != shi[fslot])) {
	      // Randomized father with a missing call whose simulated allele
	      // isn't determined: his daughters could jointly demand different
	      // alleles from him.  This must not depend on any randomized
	      // sample's observed call (olo/ohi do, through his ancestors), or
	      // the choice of what to randomize would depend on the very
	      // transmissions being tested.
	      goto gd_scan_ped_fixed;
	    }
	    ol += olo[fslot];
	    oh += olo[fslot];
	    sl += slo[fslot];
	    sh += shi[fslot];
	  }
	}
	if (aa != GD_MISSING) {
	  if ((aa < ol) || (aa > oh)) {
	    // can't happen outside a flagged pedigree (these ranges are never
	    // wider than the flagging pass's), but hold it fixed if it does
	    goto gd_scan_ped_fixed;
	  }
	  ol = aa;
	  oh = aa;
	}
	olo[slot] = ol;
	ohi[slot] = oh;
	slo[slot] = sl;
	shi[slot] = sh;
	if (sl == sh) {
	  // if the call is observed, it must be this value
	  state[slot] = GD_CONST;
	  val[slot] = sl;
	} else {
	  state[slot] = GD_RANDOM;
	  needed[slot] = 0;
	}
	continue;
      }
    gd_scan_ped_fixed:
      info[slot] = (aa != GD_MISSING);
      if (aa == GD_MISSING) {
	state[slot] = GD_FIXED_MISSING;
      } else {
	state[slot] = GD_FIXED;
	val[slot] = aa;
	olo[slot] = aa;
	ohi[slot] = aa;
	slo[slot] = aa;
	shi[slot] = aa;
      }
    }
    // A fixed child whose genotype is (or whose fixed descendants' genotypes
    // are) observed carries information about its parents, so a randomized
    // parent of one would lose its real correlation with the child in the
    // replicates.  Freeze such parents, and repeat until nothing changes.
    // (On chrX, a son doesn't depend on his father.)
    changed = 0;
    for (slot = node_ct; slot;) {
      slot--;
      if ((state[slot] >= GD_CONST) || (!info[slot])) {
	continue;
      }
      for (uint32_t parent_idx = (is_x && (slot_sex[slot] == 1)); parent_idx < 2; parent_idx++) {
	const uint32_t pslot = node_parents[2 * slot + parent_idx];
	if (pslot == UINT32_MAX) {
	  continue;
	}
	if (state[pslot] == GD_RANDOM) {
	  frozen[pslot] = 1;
	  changed = 1;
	} else {
	  info[pslot] = 1;
	}
      }
    }
    if (!changed) {
      break;
    }
  }
  // Only simulate randomized children whose call enters the statistic, and
  // their randomized ancestors.
  for (slot = node_ct; slot;) {
    slot--;
    if (state[slot] != GD_RANDOM) {
      continue;
    }
    if ((node_pheno[slot] != UINT32_MAX) && (obs[slot] != GD_MISSING)) {
      needed[slot] = 1;
    }
    if (needed[slot]) {
      needed[node_parents[2 * slot + 1]] = 1;
      if ((!is_x) || (!slot_sex[slot])) {
	needed[node_parents[2 * slot]] = 1;
      }
    }
  }
  for (slot = 0; slot < node_ct; slot++) {
    if ((state[slot] != GD_RANDOM) || (!needed[slot])) {
      continue;
    }
    sex = slot_sex[slot];
    pheno_idx = node_pheno[slot];
    aa = obs[slot];
    contrib = (pheno_idx != UINT32_MAX) && (aa != GD_MISSING);
    node_write->slot = slot;
    node_write->fslot = node_parents[2 * slot];
    node_write->mslot = node_parents[2 * slot + 1];
    node_write->mode = is_x? (sex? GD_X_MALE : GD_X_FEMALE) : GD_AUTOSOMAL;
    node_write->contrib = contrib;
    node_write->pheno_idx = pheno_idx;
    node_write->cur_a = contrib? aa : 0;
    node_write->scale = (is_x && sex)? 2 : 1;
    if (!contrib) {
      node_write->y = 0.0;
      node_write->is_case = 0;
    } else if (is_qt) {
      node_write->y = qt_yc[pheno_idx];
      node_write->is_case = 0;
    } else {
      node_write->y = 0.0;
      node_write->is_case = pheno_case[pheno_idx];
    }
    node_write++;
  }
  return (uint32_t)(node_write - nodes);
}

static inline double gd_tie_tol(double orig) {
  // chi-square / squared t tie tolerance
  return (orig > 1.0)? (orig * EPSILON) : EPSILON;
}

static uintptr_t gd_doublearr_leq_ct(const double* sorted_dbl_arr, uintptr_t arr_length, double dxx) {
  // number of elements <= dxx in a nondecreasing array
  uintptr_t lo = 0;
  uintptr_t hi = arr_length;
  uintptr_t mid;
  while (lo < hi) {
    mid = (lo + hi) / 2;
    if (sorted_dbl_arr[mid] <= dxx) {
      lo = mid + 1;
    } else {
      hi = mid;
    }
  }
  return lo;
}

static int32_t gd_pair_cmp(const void* aa, const void* bb) {
  // (key, value) uint64 pairs, by key then value
  const uint64_t* pa = (const uint64_t*)aa;
  const uint64_t* pb = (const uint64_t*)bb;
  if (pa[0] != pb[0]) {
    return (pa[0] < pb[0])? -1 : 1;
  }
  return (pa[1] < pb[1])? -1 : (pa[1] > pb[1]);
}

static uint32_t gd_uf_find(uint32_t* parent, uint32_t xx) {
  // union-find root, with path halving
  while (parent[xx] != xx) {
    parent[xx] = parent[parent[xx]];
    xx = parent[xx];
  }
  return xx;
}

static void gd_copy_sample_id(const char* sample_ids, uintptr_t max_sample_id_len, uintptr_t sample_uidx) {
  // copies 'FID IID' to g_textbuf
  char* wptr = strcpya(g_textbuf, &(sample_ids[sample_uidx * max_sample_id_len]));
  *wptr = '\0';
  *((char*)memchr(g_textbuf, '\t', max_sample_id_len)) = ' ';
}

static inline double gd_cc_stat(uint32_t case_a1, uint32_t case_obs, uint32_t ctrl_a1, uint32_t ctrl_obs, uint32_t fisher, uint32_t midp) {
  // chi-square statistic, or Fisher p-value
  const uint32_t case_a2 = case_obs - case_a1;
  const uint32_t ctrl_a2 = ctrl_obs - ctrl_a1;
  if (fisher) {
    if ((!(case_a1 + ctrl_a1)) || (!(case_a2 + ctrl_a2))) {
      return 1.0;
    }
    return fisher22(ctrl_a2, ctrl_a1, case_a2, case_a1, midp);
  }
  return chi22_eval(case_a2, case_obs, case_a2 + ctrl_a2, case_obs + ctrl_obs);
}

static inline double gd_qt_tsq(uint32_t nanal, const double* nk, const double* sk, double tss) {
  // Squared Wald t-statistic of the --assoc QT regression, from the genotype
  // class counts nk[] (exact integers, so the zero-variance check is exact)
  // and the class sums sk[] of phenotypes centered over the analyzed
  // samples, whose total sum of squares is tss.
  // Returns -1 for near-perfect fits: yss - ess loses log10(1 / (1 - r^2))
  // digits to cancellation, and mathematically equal statistics (e.g. a
  // transmission pattern and its complement) must still compare as ties, so
  // those are recomputed by gd_qt_tsq_stable().
  const double nn = (double)((int32_t)nanal);
  const double sg = nk[1] + 2 * nk[2];
  const double gss_n = nn * (nk[1] + 4 * nk[2]) - sg * sg;
  double gbar;
  double gy;
  double ysum;
  double yss;
  double ess;
  if (gss_n <= 0.0) {
    return 0.0;
  }
  gbar = sg / nn;
  // weights sum to zero, so this doesn't depend on how well sk[] is centered
  gy = (-gbar) * sk[0] + (1 - gbar) * sk[1] + (2 - gbar) * sk[2];
  ysum = sk[0] + sk[1] + sk[2];
  yss = tss - ysum * ysum / nn;
  ess = gy * gy * nn / gss_n;
  if (!(ess < GD_QT_R2_STABLE_MAX * yss)) {
    return -1.0;
  }
  return (nn - 2) * ess / (yss - ess);
}

static inline void gd_qt_move(uint32_t old_g, uint32_t new_g, double yy, double* nk, double* sk) {
  nk[old_g] -= 1.0;
  sk[old_g] -= yy;
  nk[new_g] += 1.0;
  sk[new_g] += yy;
}

static double gd_qt_tsq_stable(const unsigned char* qt_gbuf, const double* qt_yc, uint32_t pheno_ct) {
  // Squared t-statistic with the residual sum of squares computed directly:
  // within-genotype-class deviations (from each class's first value, so a
  // constant class contributes exactly zero) plus, when all three classes
  // are present, the class means' weighted deviation from the fitted line.
  // Fits whose residual sum is below rounding noise count as perfect.
  double nk[3] = {0.0, 0.0, 0.0};
  double dk[3] = {0.0, 0.0, 0.0};
  double yref[3] = {0.0, 0.0, 0.0};
  double mk[3];
  double nn;
  double ybar = 0.0;
  double gbar;
  double gss = 0.0;
  double gy = 0.0;
  double beta;
  double ess;
  double rss = 0.0;
  double dxx;
  uint32_t class_ct = 0;
  uint32_t pheno_idx;
  uint32_t gg;
  uint32_t kk;
  for (pheno_idx = 0; pheno_idx < pheno_ct; pheno_idx++) {
    gg = qt_gbuf[pheno_idx];
    if (gg != GD_QT_UNANALYZED) {
      if (nk[gg] == 0.0) {
	yref[gg] = qt_yc[pheno_idx];
      }
      nk[gg] += 1.0;
      dk[gg] += qt_yc[pheno_idx] - yref[gg];
    }
  }
  nn = nk[0] + nk[1] + nk[2];
  for (kk = 0; kk < 3; kk++) {
    if (nk[kk] != 0.0) {
      class_ct++;
      dk[kk] /= nk[kk];
      mk[kk] = yref[kk] + dk[kk];
      ybar += nk[kk] * mk[kk];
    }
  }
  ybar /= nn;
  gbar = (nk[1] + 2 * nk[2]) / nn;
  for (kk = 0; kk < 3; kk++) {
    if (nk[kk] != 0.0) {
      dxx = ((double)((int32_t)kk)) - gbar;
      gss += nk[kk] * dxx * dxx;
      gy += nk[kk] * dxx * (mk[kk] - ybar);
    }
  }
  if (class_ct < 2) {
    return 0.0;
  }
  beta = gy / gss;
  ess = beta * gy;
  for (pheno_idx = 0; pheno_idx < pheno_ct; pheno_idx++) {
    gg = qt_gbuf[pheno_idx];
    if (gg != GD_QT_UNANALYZED) {
      dxx = qt_yc[pheno_idx] - yref[gg] - dk[gg];
      rss += dxx * dxx;
    }
  }
  if (class_ct == 3) {
    for (kk = 0; kk < 3; kk++) {
      dxx = mk[kk] - ybar - beta * (((double)((int32_t)kk)) - gbar);
      rss += nk[kk] * dxx * dxx;
    }
  }
  if (!(ess > 0.0)) {
    return 0.0;
  }
  if (rss <= ess * GD_QT_PERFECT_FIT_RSS) {
    return 1e300;
  }
  return (nn - 2) * ess / rss;
}

static inline void gd_glm_set_geno(uintptr_t* cbuf, uint32_t idx, uint32_t aa, uint32_t scale) {
  // writes allele count aa (A1 count; haploid when scale == 2) to position
  // idx of a collapsed 2-bit genotype buffer, in .bed encoding
  const uintptr_t code = (scale == 2)? (aa? 0 : 3) : ((aa == 2)? 0 : ((aa == 1)? 2 : 3));
  const uint32_t shift = 2 * (idx % BITCT2);
  uintptr_t* wptr = &(cbuf[idx / BITCT2]);
  *wptr = ((*wptr) & (~(((uintptr_t)3) << shift))) | (code << shift);
}

THREAD_RET_TYPE gd_thread(void* arg) {
  const uintptr_t tidx = (uintptr_t)arg;
  const uintptr_t loadbuf_wct = g_gd_loadbuf_wct;
  const uint32_t thread_ct = g_gd_thread_ct;
  const uint32_t is_qt = g_gd_is_qt;
  const uint32_t fisher = g_gd_fisher;
  const uint32_t midp = g_gd_midp;
  const uint32_t maxt = g_gd_maxt;
  const uint32_t kid_ctl = g_gd_kid_ctl;
  const Gd_glm_backend* glmp = g_gd_glm;
  uintptr_t* cbuf = glmp? glmp->collapsed_buf(tidx) : nullptr;
  uint32_t fail_ct;
  uint32_t changed;
  Gd_kid* kids = maxt? (&(g_gd_kids[tidx * ((uintptr_t)g_gd_kid_ct)])) : nullptr;
  Gd_node* nodes = maxt? nullptr : (&(g_gd_nodes[tidx * ((uintptr_t)g_gd_node_ct)]));
  unsigned char* pedws = &(g_gd_pedws[tidx * g_gd_pedws_stride]);
  unsigned char* qt_gbuf = g_gd_qt_gbuf? (&(g_gd_qt_gbuf[tidx * round_up_pow2(g_gd_pheno_ct, CACHELINE)])) : nullptr;
  double* qt_yc = g_gd_qt_yc? (&(g_gd_qt_yc[tidx * round_up_pow2(g_gd_pheno_ct, CACHELINE_DBL)])) : nullptr;
  unsigned char* comp_flag = &(pedws[10 * ((uintptr_t)g_gd_slot_ct)]);
  uintptr_t* mendel_ct_ptr = &(g_gd_mendel_ct[tidx * (CACHELINE / sizeof(intptr_t))]);
  double* orig_stat = g_gd_orig_stat;
  uint32_t* success_2ct = g_gd_2success;
  uint32_t* attempt_ct = g_gd_attempt;
  sfmt_t* sfmtp = maxt? nullptr : (&(g_gd_sfmts[tidx]));
  const uintptr_t perm_ct = g_gd_perm_ct;
  double* maxt_results = maxt? (&(g_gd_maxt_results[tidx * round_up_pow2(perm_ct, CACHELINE_DBL)])) : nullptr;
  const uintptr_t* coins;
  const uintptr_t* cur_coins;
  const Gd_kid* kid_ptr;
  const Gd_kid* kids_end = nullptr;
  const Gd_node* node_ptr;
  const Gd_node* nodes_end = nullptr;
  double* msa_ptr;
  Gd_tally tally;
  uintptr_t perm_idx;
  double orig;
  double stat;
  double stat_high;
  double stat_low;
  double rep_nk[3];
  double rep_sk[3];
  double pval;
  double dxx;
  uint32_t informative;
  uint32_t init_key[5];
  uint32_t marker_bidx;
  uint32_t marker_bceil;
  uint32_t marker_idx;
  uint32_t rand_kid_ct;
  uint32_t success_2incr;
  uint32_t next_check;
  uint32_t aperm_max;
  uint32_t rand_word;
  uint32_t rand_left;
  uint32_t new_a;
  uint32_t pd;
  uint32_t bits;
  int32_t d_case;
  int32_t d_ctrl;
  int32_t da;
  while (1) {
    marker_bidx = (((uint64_t)tidx) * g_gd_block_size) / thread_ct;
    marker_bceil = (((uint64_t)tidx + 1) * g_gd_block_size) / thread_ct;
    for (; marker_bidx < marker_bceil; marker_bidx++) {
      marker_idx = g_gd_block_start + marker_bidx;
      const uintptr_t* loadbuf = &(g_gd_loadbuf[marker_bidx * loadbuf_wct]);
      const uint32_t is_x = g_gd_block_is_x[marker_bidx];
      if (glmp) {
	glmp->load(tidx, loadbuf, is_x);
      } else {
	gd_scan_tally(loadbuf, is_x, qt_gbuf, qt_yc, &tally);
      }
      *mendel_ct_ptr += gd_load_obs_and_flag_mendel(loadbuf, is_x, pedws, comp_flag);
      if (maxt) {
	rand_kid_ct = gd_scan_variant(loadbuf, is_x, comp_flag, qt_yc, kids);
	kids_end = &(kids[rand_kid_ct]);
      } else {
	rand_kid_ct = gd_scan_ped(is_x, pedws, comp_flag, qt_yc, nodes);
	nodes_end = &(nodes[rand_kid_ct]);
      }
      msa_ptr = g_gd_msa? (&(g_gd_msa[((uintptr_t)marker_idx) * perm_ct])) : nullptr;
      // A variant is informative if some replicate can have a defined
      // statistic.  The observed statistic may still be undefined (e.g. the
      // variant is monomorphic among phenotyped samples, but not after
      // gene-dropping); such a variant has no EMP1, but must still take part
      // in max(T).
      orig = -9;
      informative = 0;
      if (rand_kid_ct) {
	if (glmp) {
	  // the analyzed samples, phenotypes, and covariates are the same in
	  // every replicate; whether a replicate's regression is defined is
	  // only known by trying
	  informative = 1;
	  orig = glmp->stat(tidx, is_x);
	  if (orig < 0) {
	    orig = -9;
	  }
	} else if (is_qt) {
	  // the analyzed samples, and therefore their phenotypes, are the
	  // same in every replicate
	  if ((tally.nanal > 2) && tally.y_varies) {
	    informative = 1;
	    if (((tally.nk[0] != 0.0) + (tally.nk[1] != 0.0) + (tally.nk[2] != 0.0)) > 1) {
	      orig = gd_qt_tsq(tally.nanal, tally.nk, tally.sk, tally.tss);
	      if (orig < 0.0) {
		orig = gd_qt_tsq_stable(qt_gbuf, qt_yc, g_gd_pheno_ct);
	      }
	    }
	  }
	} else if (tally.case_obs && tally.ctrl_obs) {
	  informative = 1;
	  if ((tally.case_a1 + tally.ctrl_a1) && (tally.case_obs + tally.ctrl_obs - tally.case_a1 - tally.ctrl_a1)) {
	    orig = gd_cc_stat(tally.case_a1, tally.case_obs, tally.ctrl_a1, tally.ctrl_obs, fisher, midp);
	  }
	}
      }
      orig_stat[marker_idx] = orig;
      if ((!informative) || ((orig < 0) && (!maxt))) {
	if (!maxt) {
	  attempt_ct[marker_idx] = 0;
	}
	if (msa_ptr) {
	  for (perm_idx = 0; perm_idx < perm_ct; perm_idx++) {
	    msa_ptr[perm_idx] = -9;
	  }
	}
	continue;
      }
      if (orig < 0) {
	// no EMP1; nothing is counted
	stat_high = fisher? -1.0 : DBL_MAX;
	stat_low = stat_high;
      } else if (fisher) {
	stat_high = orig * (1.0 + EPSILON);
	stat_low = orig * (1.0 - EPSILON);
      } else {
	// relative tolerance, so that exact ties are still recognized when
	// orig - EPSILON would round back to orig
	dxx = gd_tie_tol(orig);
	stat_high = orig + dxx;
	stat_low = orig - dxx;
      }
      success_2incr = 0;
      if (maxt) {
	coins = &(g_gd_coins[((uintptr_t)g_gd_block_slot[marker_bidx]) * perm_ct * kid_ctl]);
	fail_ct = 0;
	for (perm_idx = 0; perm_idx < perm_ct; perm_idx++) {
	  cur_coins = &(coins[perm_idx * kid_ctl]);
	  if (glmp) {
	    for (kid_ptr = kids; kid_ptr < kids_end; kid_ptr++) {
	      if (IS_SET(cur_coins, kid_ptr->kid_idx)) {
		gd_glm_set_geno(cbuf, kid_ptr->pheno_idx, kid_ptr->comp_a, kid_ptr->scale);
	      }
	    }
	    stat = glmp->stat(tidx, is_x);
	    for (kid_ptr = kids; kid_ptr < kids_end; kid_ptr++) {
	      if (IS_SET(cur_coins, kid_ptr->kid_idx)) {
		gd_glm_set_geno(cbuf, kid_ptr->pheno_idx, kid_ptr->cur_a, kid_ptr->scale);
	      }
	    }
	    if (stat < 0) {
	      fail_ct++;
	      if (msa_ptr) {
		msa_ptr[perm_idx] = -9;
	      }
	      continue;
	    }
	    goto gd_thread_maxt_count;
	  }
	  d_case = 0;
	  d_ctrl = 0;
	  if (is_qt) {
	    memcpy(rep_nk, tally.nk, 3 * sizeof(double));
	    memcpy(rep_sk, tally.sk, 3 * sizeof(double));
	  }
	  for (kid_ptr = kids; kid_ptr < kids_end; kid_ptr++) {
	    if (IS_SET(cur_coins, kid_ptr->kid_idx)) {
	      da = ((int32_t)kid_ptr->comp_a) - ((int32_t)kid_ptr->cur_a);
	      if (is_qt) {
		gd_qt_move(kid_ptr->scale * kid_ptr->cur_a, kid_ptr->scale * kid_ptr->comp_a, kid_ptr->y, rep_nk, rep_sk);
	      } else if (kid_ptr->is_case) {
		d_case += da;
	      } else {
		d_ctrl += da;
	      }
	    }
	  }
	  if (is_qt) {
	    stat = gd_qt_tsq(tally.nanal, rep_nk, rep_sk, tally.tss);
	    if (stat < 0.0) {
	      for (kid_ptr = kids; kid_ptr < kids_end; kid_ptr++) {
		if (IS_SET(cur_coins, kid_ptr->kid_idx)) {
		  qt_gbuf[kid_ptr->pheno_idx] = kid_ptr->scale * kid_ptr->comp_a;
		}
	      }
	      stat = gd_qt_tsq_stable(qt_gbuf, qt_yc, g_gd_pheno_ct);
	      for (kid_ptr = kids; kid_ptr < kids_end; kid_ptr++) {
		qt_gbuf[kid_ptr->pheno_idx] = kid_ptr->scale * kid_ptr->cur_a;
	      }
	    }
	  } else {
	    stat = gd_cc_stat(tally.case_a1 + d_case, tally.case_obs, tally.ctrl_a1 + d_ctrl, tally.ctrl_obs, fisher, midp);
	  }
	gd_thread_maxt_count:
	  if (fisher) {
	    if (stat < stat_low) {
	      success_2incr += 2;
	    } else if (stat <= stat_high) {
	      success_2incr++;
	    }
	    if (maxt_results[perm_idx] > stat) {
	      maxt_results[perm_idx] = stat;
	    }
	  } else {
	    if (stat > stat_high) {
	      success_2incr += 2;
	    } else if (stat >= stat_low) {
	      success_2incr++;
	    }
	    if (maxt_results[perm_idx] < stat) {
	      maxt_results[perm_idx] = stat;
	    }
	  }
	  if (msa_ptr) {
	    msa_ptr[perm_idx] = stat;
	  }
	}
	success_2ct[marker_idx] += success_2incr;
	if (g_gd_fail) {
	  g_gd_fail[marker_idx] += fail_ct;
	}
	continue;
      }
      // adaptive
      init_key[0] = g_gd_seed[0];
      init_key[1] = g_gd_seed[1];
      init_key[2] = g_gd_seed[2];
      init_key[3] = g_gd_seed[3];
      init_key[4] = marker_idx;
      sfmt_init_by_array(sfmtp, init_key, 5);
      aperm_max = g_gd_aperm_max;
      next_check = g_gd_aperm_first;
      rand_word = 0;
      rand_left = 0;
      fail_ct = 0;
      for (perm_idx = 0; perm_idx < aperm_max;) {
	d_case = 0;
	d_ctrl = 0;
	if (is_qt) {
	  memcpy(rep_nk, tally.nk, 3 * sizeof(double));
	  memcpy(rep_sk, tally.sk, 3 * sizeof(double));
	}
	for (node_ptr = nodes; node_ptr < nodes_end; node_ptr++) {
	  if (!rand_left) {
	    rand_word = sfmt_genrand_uint32(sfmtp);
	    rand_left = 16;
	  }
	  bits = rand_word & 3;
	  rand_word >>= 2;
	  rand_left--;
	  // bit 1 picks the maternal allele, bit 0 the paternal allele
	  pd = pedws[node_ptr->mslot];
	  new_a = (pd == 1)? (bits >> 1) : (pd >> 1);
	  if (node_ptr->mode == GD_AUTOSOMAL) {
	    pd = pedws[node_ptr->fslot];
	    new_a += (pd == 1)? (bits & 1) : (pd >> 1);
	  } else if (node_ptr->mode == GD_X_FEMALE) {
	    new_a += pedws[node_ptr->fslot];
	  }
	  pedws[node_ptr->slot] = new_a;
	  if (!node_ptr->contrib) {
	    continue;
	  }
	  if (glmp) {
	    continue;
	  }
	  da = ((int32_t)new_a) - ((int32_t)node_ptr->cur_a);
	  if (!da) {
	    continue;
	  }
	  if (is_qt) {
	    gd_qt_move(node_ptr->scale * node_ptr->cur_a, node_ptr->scale * new_a, node_ptr->y, rep_nk, rep_sk);
	  } else if (node_ptr->is_case) {
	    d_case += da;
	  } else {
	    d_ctrl += da;
	  }
	}
	if (glmp) {
	  // every contributing child's genotype is rewritten in each
	  // replicate, so nothing needs to be restored afterward (the buffer is
	  // reloaded for the next variant)
	  changed = 0;
	  for (node_ptr = nodes; node_ptr < nodes_end; node_ptr++) {
	    if (node_ptr->contrib) {
	      new_a = pedws[node_ptr->slot];
	      gd_glm_set_geno(cbuf, node_ptr->pheno_idx, new_a, node_ptr->scale);
	      changed |= (new_a != node_ptr->cur_a);
	    }
	  }
	  stat = changed? glmp->stat(tidx, is_x) : orig;
	  if (stat < 0) {
	    fail_ct++;
	    goto gd_thread_adapt_check;
	  }
	} else if (is_qt) {
	  stat = gd_qt_tsq(tally.nanal, rep_nk, rep_sk, tally.tss);
	  if (stat < 0.0) {
	    for (node_ptr = nodes; node_ptr < nodes_end; node_ptr++) {
	      if (node_ptr->contrib) {
		qt_gbuf[node_ptr->pheno_idx] = node_ptr->scale * pedws[node_ptr->slot];
	      }
	    }
	    stat = gd_qt_tsq_stable(qt_gbuf, qt_yc, g_gd_pheno_ct);
	    for (node_ptr = nodes; node_ptr < nodes_end; node_ptr++) {
	      if (node_ptr->contrib) {
		qt_gbuf[node_ptr->pheno_idx] = node_ptr->scale * node_ptr->cur_a;
	      }
	    }
	  }
	} else {
	  stat = gd_cc_stat(tally.case_a1 + d_case, tally.case_obs, tally.ctrl_a1 + d_ctrl, tally.ctrl_obs, fisher, midp);
	}
	if (fisher) {
	  if (stat < stat_low) {
	    success_2incr += 2;
	  } else if (stat <= stat_high) {
	    success_2incr++;
	  }
	} else {
	  if (stat > stat_high) {
	    success_2incr += 2;
	  } else if (stat >= stat_low) {
	    success_2incr++;
	  }
	}
      gd_thread_adapt_check:
	if (++perm_idx == next_check) {
	  // regression failures (glm only) don't count as replicates
	  if (success_2incr && (next_check > fail_ct)) {
	    pval = ((double)((int32_t)success_2incr + 2)) / ((double)(2 * ((int32_t)(next_check - fail_ct) + 1)));
	    dxx = g_gd_aperm_ci_zt * sqrt(pval * (1 - pval) / ((int32_t)(next_check - fail_ct)));
	    if ((pval - dxx > g_gd_aperm_alpha) || (pval + dxx < g_gd_aperm_alpha)) {
	      break;
	    }
	  }
	  next_check += (int32_t)(g_gd_aperm_intercept + ((int32_t)next_check) * g_gd_aperm_slope);
	}
      }
      attempt_ct[marker_idx] = perm_idx - fail_ct;
      success_2ct[marker_idx] = success_2incr;
    }
    if ((!tidx) || g_is_last_thread_block) {
      THREAD_RETURN;
    }
    THREAD_BLOCK_FINISH(tidx);
  }
}

static int32_t genedrop_run(pthread_t* threads, FILE* bedfile, uintptr_t bed_offset, char* outname, char* outname_end, uint32_t model_modifier, uint32_t model_mperm_val, double pfilter, uintptr_t unfiltered_marker_ct, uintptr_t* marker_exclude, uintptr_t marker_ct, char* marker_ids, uintptr_t max_marker_id_len, uint32_t plink_maxsnp, uintptr_t* marker_reverse, Chrom_info* chrom_info_ptr, uintptr_t unfiltered_sample_ct, uintptr_t* sample_exclude, uintptr_t sample_ct, Aperm_info* apip, uint32_t mperm_save, uintptr_t* pheno_nm, uintptr_t* pheno_c, double* pheno_d, uintptr_t* founder_info, uintptr_t* sex_nm, uintptr_t* sex_male, char* sample_ids, uintptr_t max_sample_id_len, char* paternal_ids, uintptr_t max_paternal_id_len, char* maternal_ids, uintptr_t max_maternal_id_len, const Gd_glm_backend* glmp) {
  // Genedrop permutation engine.  With glmp == nullptr, the statistic is
  // --assoc's (pheno_d nullptr: case/control); otherwise glmp's regression
  // statistic, with pheno_nm = the regression's analyzed samples.
  unsigned char* bigstack_mark = g_bigstack_base;
  FILE* outfile = nullptr;
  FILE* outfile_msa = nullptr;
  const uintptr_t unfiltered_marker_ctl = BITCT_TO_WORDCT(unfiltered_marker_ct);
  const uintptr_t unfiltered_sample_ctl = BITCT_TO_WORDCT(unfiltered_sample_ct);
  const uintptr_t unfiltered_sample_ct4 = (unfiltered_sample_ct + 3) / 4;
  const uintptr_t unfiltered_sample_ctl2 = QUATERCT_TO_WORDCT(unfiltered_sample_ct);
  const uintptr_t final_mask = get_final_mask(unfiltered_sample_ct);
  const uint32_t unfiltered_sample_ctl2m1 = (unfiltered_sample_ct - 1) / BITCT2;
  const uint32_t is_qt = (pheno_d != nullptr) && (!glmp);
  const uint32_t fisher = (!is_qt) && (model_modifier & MODEL_FISHER);
  const uint32_t maxt = (model_modifier & MODEL_MPERM)? 1 : 0;
  const uint32_t perm_count = model_modifier & MODEL_PERM_COUNT;
  const uint32_t perms_total = maxt? model_mperm_val : apip->max;
  const int32_t x_code = chrom_info_ptr->xymt_codes[X_OFFSET];
  const int32_t mt_code = chrom_info_ptr->xymt_codes[MT_OFFSET];
  const char* flag_str = glmp? glmp->flag_str : "--assoc genedrop";
  uint32_t thread_ct = MINV(g_thread_ct, MODEL_BLOCKSIZE);
  uint32_t perms_done = 0;
  uint32_t pass_ct = 1;
  uint32_t pass_idx = 0;
  uint32_t pct = 0;
  uint32_t slot_ct = 0;
  int32_t retval = 0;
  uintptr_t perm_vec_ct = 0;
  double* maxt_extreme_stat = nullptr;
  uint64_t* family_list;
  uint64_t* trio_list;
  uint32_t* trio_lookup;
  uintptr_t* is_child;
  uintptr_t* marker_exclude_gd;
  uint32_t* pheno_uidxs;
  uint32_t* uidx_to_pheno;
  unsigned char* pheno_male;
  unsigned char* pheno_case = nullptr;
  double* pheno_y = nullptr;
  uint32_t* kid_info;
  uint32_t* uidx_to_slot;
  uint32_t* indeg;
  uint32_t* edge_start;
  uint32_t* edges;
  uint32_t* topo_order;
  uint32_t* slot_uidx = nullptr;
  unsigned char* slot_sex = nullptr;
  uint32_t* node_parents = nullptr;
  uint32_t* node_pheno = nullptr;
  uint32_t node_ct = 0;
  uint32_t full_trio_ct;
  uint32_t* slot_comp = nullptr;
  uint32_t* kid_comp = nullptr;
  uint32_t comp_ct = 0;
  uint64_t* xfam_pairs;
  uint32_t* xfam_parents = nullptr;
  uint32_t* xfam_kid_start = nullptr;
  uint32_t* xfam_kids = nullptr;
  uint32_t xfam_ct = 0;
  uint32_t* extra_uidx = nullptr;
  unsigned char* extra_sex = nullptr;
  uint32_t* ent_stray = nullptr;
  uint32_t extra_ct = 0;
  uint32_t* ent_xcomp = nullptr;
  uint32_t* comp_to_xcomp = nullptr;
  uint32_t* xfam_comp = nullptr;
  uint32_t xcomp_ct = 0;
  uint32_t slot_xcomp_ct = 0;
  uint32_t uomm;
  uint32_t stray_ct = 0;
  uint32_t elim_ct = 0;
  uint32_t ukk;
  uint32_t umm;
  uint32_t ped_slot_ct = 0;
  uint32_t* chrom_slots;
  unsigned char* block_is_x;
  uint32_t* block_slot;
  double* orig_stat;
  unsigned char* bigstack_mark2;
  uintptr_t* coin_write;
  double* dptr;
  char* wptr_start;
  char* wptr;
  char* outname_end2;
  uintptr_t trio_ct;
  uintptr_t marker_uidx;
  uintptr_t marker_idx;
  uintptr_t sample_uidx;
  uintptr_t perm_idx;
  uintptr_t perm_vec_ctcl8m;
  uintptr_t bytes_per_perm;
  uintptr_t bytes_avail;
  uintptr_t ulii;
  double pval;
  double dxx;
  double dyy;
  uint32_t family_ct;
  uint32_t trio_idx;
  uint32_t pheno_ct;
  uint32_t pheno_idx;
  uint32_t kid_ct;
  uint32_t kid_ctl;
  uint32_t chrom_fo_idx;
  uint32_t chrom_idx;
  uint32_t chrom_end;
  uint32_t cur_slot;
  uint32_t is_x;
  uint32_t block_size;
  uint32_t is_last_block;
  uint32_t na_ct;
  uint32_t slot_idx;
  uint32_t uii;
  uint32_t ujj;
  if (perms_total < 1) {
    goto assoc_genedrop_ret_1;
  }
  retval = get_trios_and_families(unfiltered_sample_ct, sample_exclude, sample_ct, founder_info, sex_nm, sex_male, sample_ids, max_sample_id_len, paternal_ids, max_paternal_id_len, maternal_ids, max_maternal_id_len, nullptr, nullptr, nullptr, nullptr, &family_list, &family_ct, &trio_list, &trio_ct, &trio_lookup, 1, 0);
  if (retval) {
    goto assoc_genedrop_ret_1;
  }
  // trio_lookup includes duos (absent parent = unfiltered_sample_ct): a
  // child held fixed for lack of a second parent still depends on the
  // parent that is present.  is_child marks children with both parents
  // present.
  if (bigstack_calloc_ul(unfiltered_sample_ctl, &is_child)) {
    goto assoc_genedrop_ret_NOMEM;
  }
  full_trio_ct = 0;
  for (trio_idx = 0; trio_idx < trio_ct; trio_idx++) {
    if ((trio_lookup[3 * trio_idx + 1] != unfiltered_sample_ct) && (trio_lookup[3 * trio_idx + 2] != unfiltered_sample_ct)) {
      SET_BIT(trio_lookup[3 * trio_idx], is_child);
      full_trio_ct++;
    }
  }
  if (maxt) {
    for (trio_idx = 0; trio_idx < trio_ct; trio_idx++) {
      for (uii = 1; uii < 3; uii++) {
	sample_uidx = trio_lookup[3 * trio_idx + uii];
	if ((sample_uidx != unfiltered_sample_ct) && IS_SET(is_child, sample_uidx)) {
	  gd_copy_sample_id(sample_ids, max_sample_id_len, sample_uidx);
	  LOGERRPRINTFWW("Error: %s max(T) permutation does not support multigenerational pedigrees ('%s' has a parent and a child in the dataset); use adaptive permutation instead.\n", flag_str, g_textbuf);
	  goto assoc_genedrop_ret_INVALID_CMDLINE;
	}
      }
    }
  }

  pheno_ct = popcount_longs(pheno_nm, unfiltered_sample_ctl);
  if (bigstack_alloc_ui(pheno_ct, &pheno_uidxs) ||
      bigstack_alloc_ui(unfiltered_sample_ct, &uidx_to_pheno) ||
      bigstack_alloc_uc(pheno_ct, &pheno_male)) {
    goto assoc_genedrop_ret_NOMEM;
  }
  if (is_qt) {
    if (bigstack_alloc_d(pheno_ct, &pheno_y)) {
      goto assoc_genedrop_ret_NOMEM;
    }
  } else {
    if (bigstack_alloc_uc(pheno_ct, &pheno_case)) {
      goto assoc_genedrop_ret_NOMEM;
    }
  }
  fill_uint_one(unfiltered_sample_ct, uidx_to_pheno);
  dxx = 0.0;
  sample_uidx = 0;
  for (pheno_idx = 0; pheno_idx < pheno_ct; pheno_idx++, sample_uidx++) {
    next_set_ul_unsafe_ck(pheno_nm, &sample_uidx);
    pheno_uidxs[pheno_idx] = sample_uidx;
    uidx_to_pheno[sample_uidx] = pheno_idx;
    pheno_male[pheno_idx] = IS_SET(sex_male, sample_uidx);
    if (is_qt) {
      // raw: gd_scan_tally() centers over each variant's analyzed samples
      pheno_y[pheno_idx] = pheno_d[sample_uidx];
    } else {
      pheno_case[pheno_idx] = pheno_c? IS_SET(pheno_c, sample_uidx) : 0;
    }
  }
  if (bigstack_alloc_ui(4 * trio_ct, &kid_info)) {
    goto assoc_genedrop_ret_NOMEM;
  }
  kid_ct = 0;
  for (trio_idx = 0; trio_idx < trio_ct; trio_idx++) {
    sample_uidx = trio_lookup[3 * trio_idx];
    if (!IS_SET(pheno_nm, sample_uidx)) {
      continue;
    }
    if (!IS_SET(is_child, sample_uidx)) {
      continue;
    }
    memcpy(&(kid_info[4 * kid_ct]), &(trio_lookup[3 * trio_idx]), 3 * sizeof(int32_t));
    kid_info[4 * kid_ct + 3] = uidx_to_pheno[sample_uidx];
    kid_ct++;
  }
  if (!kid_ct) {
    LOGERRPRINTFWW("Warning: Skipping %s permutation test since no sample with a phenotype has both parents in the dataset.\n", flag_str);
    goto assoc_genedrop_ret_1;
  }
  kid_ctl = BITCT_TO_WORDCT(kid_ct);
  {
    // Sort the children (including duo children, who are always held
    // fixed) topologically (Kahn's algorithm), then assign slots: children
    // first, in that order, then the remaining parents.
    if (bigstack_alloc_ui(unfiltered_sample_ct + 1, &uidx_to_slot) ||
	bigstack_alloc_ui(trio_ct, &indeg) ||
	bigstack_calloc_ui(trio_ct + 1, &edge_start) ||
	bigstack_alloc_ui(2 * trio_ct, &edges) ||
	bigstack_alloc_ui(trio_ct, &topo_order) ||
	bigstack_alloc_ui(3 * trio_ct, &slot_uidx) ||
	bigstack_alloc_uc(3 * trio_ct, &slot_sex) ||
	bigstack_alloc_ui(2 * trio_ct, &node_parents) ||
	bigstack_alloc_ui(trio_ct, &node_pheno)) {
      goto assoc_genedrop_ret_NOMEM;
    }
    // uidx_to_slot[unfiltered_sample_ct] (absent parent) stays UINT32_MAX
    fill_uint_one(unfiltered_sample_ct + 1, uidx_to_slot);
    for (trio_idx = 0; trio_idx < trio_ct; trio_idx++) {
      uidx_to_slot[trio_lookup[3 * trio_idx]] = trio_idx;
    }
    for (trio_idx = 0; trio_idx < trio_ct; trio_idx++) {
      indeg[trio_idx] = 0;
      for (uii = 1; uii < 3; uii++) {
	ujj = uidx_to_slot[trio_lookup[3 * trio_idx + uii]];
	if (ujj != UINT32_MAX) {
	  indeg[trio_idx] += 1;
	  edge_start[ujj + 1] += 1;
	}
      }
    }
    for (trio_idx = 0; trio_idx < trio_ct; trio_idx++) {
      edge_start[trio_idx + 1] += edge_start[trio_idx];
    }
    for (trio_idx = 0; trio_idx < trio_ct; trio_idx++) {
      for (uii = 1; uii < 3; uii++) {
	ujj = uidx_to_slot[trio_lookup[3 * trio_idx + uii]];
	if (ujj != UINT32_MAX) {
	  edges[edge_start[ujj]++] = trio_idx;
	}
      }
    }
    for (trio_idx = trio_ct; trio_idx; trio_idx--) {
      edge_start[trio_idx] = edge_start[trio_idx - 1];
    }
    edge_start[0] = 0;
    node_ct = 0;
    for (trio_idx = 0; trio_idx < trio_ct; trio_idx++) {
      if (!indeg[trio_idx]) {
	topo_order[node_ct++] = trio_idx;
      }
    }
    for (uii = 0; uii < node_ct; uii++) {
      trio_idx = topo_order[uii];
      for (ujj = edge_start[trio_idx]; ujj < edge_start[trio_idx + 1]; ujj++) {
	if (!(--indeg[edges[ujj]])) {
	  topo_order[node_ct++] = edges[ujj];
	}
      }
    }
    if (node_ct < trio_ct) {
      // Every unsorted child has an unsorted parent; walking up trio_ct
      // times from one of them lands on a cycle.
      for (trio_idx = 0; !indeg[trio_idx]; trio_idx++);
      for (uii = 0; uii < trio_ct; uii++) {
	ujj = uidx_to_slot[trio_lookup[3 * trio_idx + 1]];
	if ((ujj == UINT32_MAX) || (!indeg[ujj])) {
	  ujj = uidx_to_slot[trio_lookup[3 * trio_idx + 2]];
	}
	trio_idx = ujj;
      }
      gd_copy_sample_id(sample_ids, max_sample_id_len, trio_lookup[3 * trio_idx]);
      LOGERRPRINTFWW("Error: Pedigree loop detected ('%s' is listed as their own ancestor).\n", g_textbuf);
      goto assoc_genedrop_ret_INVALID_FORMAT;
    }
    for (uii = 0; uii < node_ct; uii++) {
      sample_uidx = trio_lookup[3 * topo_order[uii]];
      uidx_to_slot[sample_uidx] = uii;
      slot_uidx[uii] = sample_uidx;
      node_pheno[uii] = IS_SET(pheno_nm, sample_uidx)? uidx_to_pheno[sample_uidx] : UINT32_MAX;
    }
    ped_slot_ct = node_ct;
    for (uii = 0; uii < node_ct; uii++) {
      for (ujj = 1; ujj < 3; ujj++) {
	sample_uidx = trio_lookup[3 * topo_order[uii] + ujj];
	if (sample_uidx == unfiltered_sample_ct) {
	  node_parents[2 * uii + ujj - 1] = UINT32_MAX;
	  continue;
	}
	if (uidx_to_slot[sample_uidx] == UINT32_MAX) {
	  uidx_to_slot[sample_uidx] = ped_slot_ct;
	  slot_uidx[ped_slot_ct++] = sample_uidx;
	}
	node_parents[2 * uii + ujj - 1] = uidx_to_slot[sample_uidx];
      }
    }
    for (uii = 0; uii < ped_slot_ct; uii++) {
      sample_uidx = slot_uidx[uii];
      slot_sex[uii] = IS_SET(sex_nm, sample_uidx)? IS_SET(sex_male, sample_uidx) : 2;
    }
    // Stray fathers (as in populate_pedigree_rel_info()): a father named in
    // the .fam file but absent from the analyzed dataset still gives all his
    // daughters the same chrX allele, so each one named by two or more
    // samples of known sex becomes an entity for chrX Mendel-error
    // detection, as do his children outside the pedigree.  (Mothers needn't
    // be tracked: one with a missing call can always be heterozygous.)
    // Entities: slots, then extra kids, then stray fathers.
    {
      const uintptr_t max_key_len = max_sample_id_len + max_paternal_id_len + sizeof(int32_t);
      char* sorted_ids;
      uint32_t* id_map;
      char* stray_keys;
      char* key_ptr;
      const char* fid_end;
      const char* pid;
      uintptr_t fidlen;
      uintptr_t plen;
      uint32_t cand_ct = 0;
      uint32_t group_end;
      if (sort_item_ids(unfiltered_sample_ct, sample_exclude, unfiltered_sample_ct - sample_ct, sample_ids, max_sample_id_len, 0, 0, strcmp_deref, &sorted_ids, &id_map) ||
	  bigstack_alloc_c(sample_ct * max_key_len, &stray_keys) ||
	  bigstack_alloc_ui(sample_ct, &extra_uidx) ||
	  bigstack_alloc_uc(sample_ct, &extra_sex) ||
	  bigstack_alloc_ui(ped_slot_ct + sample_ct, &ent_stray)) {
	goto assoc_genedrop_ret_NOMEM;
      }
      sample_uidx = 0;
      for (uii = 0; uii < sample_ct; sample_uidx++, uii++) {
	next_unset_ul_unsafe_ck(sample_exclude, &sample_uidx);
	if (!IS_SET(sex_nm, sample_uidx)) {
	  continue;
	}
	pid = &(paternal_ids[sample_uidx * max_paternal_id_len]);
	if ((pid[0] == '0') && (!pid[1])) {
	  continue;
	}
	fid_end = (const char*)memchr(&(sample_ids[sample_uidx * max_sample_id_len]), '\t', max_sample_id_len);
	fidlen = 1 + (uintptr_t)(fid_end - (&(sample_ids[sample_uidx * max_sample_id_len])));
	plen = strlen(pid);
	key_ptr = memcpya(&(stray_keys[cand_ct * max_key_len]), &(sample_ids[sample_uidx * max_sample_id_len]), fidlen);
	memcpy(key_ptr, pid, plen + 1);
	if ((fidlen + plen < max_sample_id_len) && (bsearch_str(&(stray_keys[cand_ct * max_key_len]), fidlen + plen, sorted_ids, max_sample_id_len, sample_ct) != -1)) {
	  // father is in the dataset
	  continue;
	}
	umm = (uint32_t)sample_uidx;
	memcpy(&(key_ptr[plen + 1]), &umm, sizeof(int32_t));
	cand_ct++;
      }
      if (cand_ct) {
	qsort(stray_keys, cand_ct, max_key_len, strcmp_casted);
      }
      fill_uint_one(ped_slot_ct + sample_ct, ent_stray);
      for (uii = 0; uii < cand_ct; uii = group_end) {
	key_ptr = &(stray_keys[uii * max_key_len]);
	for (group_end = uii + 1; (group_end < cand_ct) && (!strcmp(key_ptr, &(stray_keys[group_end * max_key_len]))); group_end++);
	if (group_end - uii < 2) {
	  continue;
	}
	for (ujj = uii; ujj < group_end; ujj++) {
	  key_ptr = &(stray_keys[ujj * max_key_len]);
	  memcpy(&umm, &(key_ptr[strlen(key_ptr) + 1]), sizeof(int32_t));
	  ukk = uidx_to_slot[umm];
	  if (ukk == UINT32_MAX) {
	    ukk = ped_slot_ct + extra_ct;
	    extra_uidx[extra_ct] = umm;
	    extra_sex[extra_ct++] = IS_SET(sex_male, umm);
	  }
	  ent_stray[ukk] = stray_ct;
	}
	stray_ct++;
      }
      elim_ct = ped_slot_ct + extra_ct + stray_ct;
    }
    // Connected pedigrees, for the Mendel error rule: union-find over parent
    // links.  On chrX, stray fathers also connect their children, so chrX
    // components (ent_xcomp[], over all entities) are unions of autosomal
    // components (slot_comp[], over slots) plus extra kids and stray
    // fathers.
    if (bigstack_alloc_ui(ped_slot_ct, &slot_comp)) {
      goto assoc_genedrop_ret_NOMEM;
    }
    for (uii = 0; uii < ped_slot_ct; uii++) {
      slot_comp[uii] = uii;
    }
    for (uii = 0; uii < node_ct; uii++) {
      for (ujj = 0; ujj < 2; ujj++) {
	ukk = node_parents[2 * uii + ujj];
	if (ukk == UINT32_MAX) {
	  continue;
	}
	ukk = gd_uf_find(slot_comp, ukk);
	umm = gd_uf_find(slot_comp, uii);
	if (ukk != umm) {
	  slot_comp[MAXV(ukk, umm)] = MINV(ukk, umm);
	}
      }
    }
    for (uii = 0; uii < ped_slot_ct; uii++) {
      slot_comp[uii] = gd_uf_find(slot_comp, uii);
    }
    // each root is its set's smallest index, so it's relabeled before the
    // rest of its set
    comp_ct = 0;
    for (uii = 0; uii < ped_slot_ct; uii++) {
      ukk = slot_comp[uii];
      slot_comp[uii] = (ukk == uii)? (comp_ct++) : slot_comp[ukk];
    }
    if (bigstack_alloc_ui(elim_ct, &ent_xcomp)) {
      goto assoc_genedrop_ret_NOMEM;
    }
    for (uii = 0; uii < elim_ct; uii++) {
      ent_xcomp[uii] = uii;
    }
    for (uii = 0; uii < ped_slot_ct + extra_ct; uii++) {
      for (ujj = 0; ujj < 2; ujj++) {
	if (ujj) {
	  if (ent_stray[uii] == UINT32_MAX) {
	    continue;
	  }
	  ukk = ped_slot_ct + extra_ct + ent_stray[uii];
	} else {
	  if (uii >= node_ct) {
	    continue;
	  }
	  for (umm = 0; umm < 2; umm++) {
	    ukk = node_parents[2 * uii + umm];
	    if (ukk == UINT32_MAX) {
	      continue;
	    }
	    ukk = gd_uf_find(ent_xcomp, ukk);
	    uomm = gd_uf_find(ent_xcomp, uii);
	    if (ukk != uomm) {
	      ent_xcomp[MAXV(ukk, uomm)] = MINV(ukk, uomm);
	    }
	  }
	  continue;
	}
	ukk = gd_uf_find(ent_xcomp, ukk);
	uomm = gd_uf_find(ent_xcomp, uii);
	if (ukk != uomm) {
	  ent_xcomp[MAXV(ukk, uomm)] = MINV(ukk, uomm);
	}
      }
    }
    for (uii = 0; uii < elim_ct; uii++) {
      ent_xcomp[uii] = gd_uf_find(ent_xcomp, uii);
    }
    // each root is its set's smallest index, so it's relabeled before the
    // rest of its set; sets containing a pedigree slot are numbered first
    xcomp_ct = 0;
    for (uii = 0; uii < elim_ct; uii++) {
      ukk = ent_xcomp[uii];
      ent_xcomp[uii] = (ukk == uii)? (xcomp_ct++) : ent_xcomp[ukk];
    }
    // all slots belong to components [0, slot_xcomp_ct) since each set's
    // root is its smallest entity
    slot_xcomp_ct = 0;
    for (uii = 0; uii < ped_slot_ct; uii++) {
      if (ent_xcomp[uii] >= slot_xcomp_ct) {
	slot_xcomp_ct = ent_xcomp[uii] + 1;
      }
    }
    // chrX nuclear families: children of known sex grouped by (father,
    // mother); a child with no father entity gets its own family, and
    // families in components without a pedigree slot are dropped.
    if (bigstack_alloc_ull(2 * ((uintptr_t)(ped_slot_ct + extra_ct)), &xfam_pairs) ||
	bigstack_alloc_ui(2 * (ped_slot_ct + extra_ct), &xfam_parents) ||
	bigstack_alloc_ui(ped_slot_ct + extra_ct + 1, &xfam_kid_start) ||
	bigstack_alloc_ui(ped_slot_ct + extra_ct, &xfam_kids)) {
      goto assoc_genedrop_ret_NOMEM;
    }
    ujj = 0;
    for (uii = 0; uii < ped_slot_ct + extra_ct; uii++) {
      if (uii < ped_slot_ct) {
	if (slot_sex[uii] == 2) {
	  continue;
	}
      }
      if (ent_xcomp[uii] >= slot_xcomp_ct) {
	continue;
      }
      if (uii < node_ct) {
	ukk = node_parents[2 * uii];
	umm = node_parents[2 * uii + 1];
      } else {
	ukk = UINT32_MAX;
	umm = UINT32_MAX;
      }
      if ((ukk == UINT32_MAX) && (ent_stray[uii] != UINT32_MAX)) {
	ukk = ped_slot_ct + extra_ct + ent_stray[uii];
      }
      if (ukk == UINT32_MAX) {
	if (uii >= node_ct) {
	  continue;
	}
	// unique family: high bit set, then the child's entity
	xfam_pairs[2 * ujj] = (1LLU << 63) | uii;
      } else {
	// an absent mother acts like a heterozygote independently for each
	// child, so children with absent mothers can share a family
	xfam_pairs[2 * ujj] = (((uint64_t)ukk) << 32) | umm;
      }
      xfam_pairs[2 * ujj + 1] = uii;
      ujj++;
    }
    if (ujj) {
      qsort(xfam_pairs, ujj, 2 * sizeof(int64_t), gd_pair_cmp);
    }
    xfam_ct = 0;
    for (uii = 0; uii < ujj; uii++) {
      if ((!uii) || (xfam_pairs[2 * uii] != xfam_pairs[2 * uii - 2])) {
	xfam_kid_start[xfam_ct] = uii;
	if (xfam_pairs[2 * uii] >> 63) {
	  xfam_parents[2 * xfam_ct] = node_parents[2 * xfam_pairs[2 * uii + 1]];
	  xfam_parents[2 * xfam_ct + 1] = node_parents[2 * xfam_pairs[2 * uii + 1] + 1];
	} else {
	  xfam_parents[2 * xfam_ct] = (uint32_t)(xfam_pairs[2 * uii] >> 32);
	  xfam_parents[2 * xfam_ct + 1] = (uint32_t)xfam_pairs[2 * uii];
	}
	xfam_ct++;
      }
      xfam_kids[uii] = (uint32_t)xfam_pairs[2 * uii + 1];
    }
    xfam_kid_start[xfam_ct] = ujj;
    if (bigstack_alloc_ui(comp_ct, &comp_to_xcomp) ||
	bigstack_alloc_ui(xfam_ct + 1, &xfam_comp)) {
      goto assoc_genedrop_ret_NOMEM;
    }
    for (uii = 0; uii < ped_slot_ct; uii++) {
      comp_to_xcomp[slot_comp[uii]] = ent_xcomp[uii];
    }
    for (uii = 0; uii < xfam_ct; uii++) {
      xfam_comp[uii] = ent_xcomp[xfam_kids[xfam_kid_start[uii]]];
    }
    if (maxt) {
      if (bigstack_alloc_ui(kid_ct, &kid_comp)) {
	goto assoc_genedrop_ret_NOMEM;
      }
      for (uii = 0; uii < kid_ct; uii++) {
	kid_comp[uii] = slot_comp[uidx_to_slot[kid_info[4 * uii]]];
      }
      LOGPRINTFWW("%s: Randomizing transmissions to %u sample%s with a phenotype and both parents present; all other genotypes are held fixed.\n", flag_str, kid_ct, (kid_ct == 1)? "" : "s");
    } else {
      LOGPRINTFWW("%s: Randomizing transmissions to %u sample%s with both parents present (%u with a phenotype); founder genotypes are held fixed.\n", flag_str, full_trio_ct, (full_trio_ct == 1)? "" : "s", kid_ct);
    }
  }

  if (bigstack_alloc_ul(unfiltered_marker_ctl, &marker_exclude_gd) ||
      bigstack_alloc_ui(chrom_info_ptr->chrom_ct, &chrom_slots)) {
    goto assoc_genedrop_ret_NOMEM;
  }
  memcpy(marker_exclude_gd, marker_exclude, unfiltered_marker_ctl * sizeof(intptr_t));
  ujj = 0;
  for (chrom_fo_idx = 0; chrom_fo_idx < chrom_info_ptr->chrom_ct; chrom_fo_idx++) {
    chrom_idx = chrom_info_ptr->chrom_file_order[chrom_fo_idx];
    is_x = ((int32_t)chrom_idx == x_code);
    uii = chrom_info_ptr->chrom_fo_vidx_start[chrom_fo_idx];
    chrom_end = chrom_info_ptr->chrom_fo_vidx_start[chrom_fo_idx + 1];
    if ((is_set(chrom_info_ptr->haploid_mask, chrom_idx) && (!is_x)) || ((int32_t)chrom_idx == mt_code)) {
      ujj += (chrom_end - uii) - popcount_bit_idx(marker_exclude_gd, uii, chrom_end);
      fill_bits(uii, chrom_end - uii, marker_exclude_gd);
    } else if (is_x && glmp && glmp->exclude_x) {
      // not part of the regression analysis either
      fill_bits(uii, chrom_end - uii, marker_exclude_gd);
    }
    if (popcount_bit_idx(marker_exclude_gd, uii, chrom_end) < chrom_end - uii) {
      chrom_slots[chrom_fo_idx] = slot_ct++;
    } else {
      chrom_slots[chrom_fo_idx] = 0xffffffffU;
    }
  }
  if (ujj) {
    LOGPRINTF("%s: Excluding %u chrY/MT/haploid variant%s (no random\ntransmission).\n", flag_str, ujj, (ujj == 1)? "" : "s");
  }
  marker_ct = unfiltered_marker_ct - popcount_longs(marker_exclude_gd, unfiltered_marker_ctl);
  if (!marker_ct) {
    LOGERRPRINTF("Warning: Skipping %s permutation test since no variants remain.\n", flag_str);
    goto assoc_genedrop_ret_1;
  }
  if (thread_ct > marker_ct) {
    thread_ct = marker_ct;
  }
  g_gd_fail = nullptr;
  if (glmp && bigstack_calloc_ui(marker_ct, &g_gd_fail)) {
    goto assoc_genedrop_ret_NOMEM;
  }
  if (bigstack_alloc_d(marker_ct, &orig_stat) ||
      bigstack_calloc_ui(marker_ct, &g_gd_2success) ||
      bigstack_alloc_ul(MODEL_BLOCKSIZE * unfiltered_sample_ctl2, &g_gd_loadbuf) ||
      bigstack_alloc_uc(MODEL_BLOCKSIZE, &block_is_x) ||
      bigstack_alloc_ui(MODEL_BLOCKSIZE, &block_slot)) {
    goto assoc_genedrop_ret_NOMEM;
  }
  g_gd_kids = nullptr;
  g_gd_nodes = nullptr;
  g_gd_pedws = nullptr;
  if (maxt) {
    g_gd_kids = (Gd_kid*)bigstack_alloc(((uintptr_t)thread_ct) * kid_ct * sizeof(Gd_kid));
    if (!g_gd_kids) {
      goto assoc_genedrop_ret_NOMEM;
    }
  } else {
    g_gd_nodes = (Gd_node*)bigstack_alloc(((uintptr_t)thread_ct) * node_ct * sizeof(Gd_node));
    if (!g_gd_nodes) {
      goto assoc_genedrop_ret_NOMEM;
    }
  }
  // 10 per-slot arrays, comp_flag[], chrX component flags, then
  // gd_x_eliminate()'s 2 per-entity arrays
  g_gd_pedws_stride = round_up_pow2(10 * ((uintptr_t)ped_slot_ct) + comp_ct + xcomp_ct + 2 * ((uintptr_t)elim_ct), CACHELINE);
  g_gd_qt_gbuf = nullptr;
  g_gd_qt_yc = nullptr;
  if (is_qt && (bigstack_alloc_uc(thread_ct * round_up_pow2(pheno_ct, CACHELINE), &g_gd_qt_gbuf) ||
                bigstack_alloc_d(thread_ct * round_up_pow2(pheno_ct, CACHELINE_DBL), &g_gd_qt_yc))) {
    goto assoc_genedrop_ret_NOMEM;
  }
  if (bigstack_alloc_uc(thread_ct * g_gd_pedws_stride, &g_gd_pedws) ||
      bigstack_calloc_ul(thread_ct * (CACHELINE / sizeof(intptr_t)), &g_gd_mendel_ct)) {
    goto assoc_genedrop_ret_NOMEM;
  }
  g_gd_attempt = nullptr;
  g_gd_sfmts = nullptr;
  g_gd_coins = nullptr;
  g_gd_maxt_results = nullptr;
  g_gd_msa = nullptr;
  if (maxt) {
    if (bigstack_alloc_d(perms_total, &maxt_extreme_stat)) {
      goto assoc_genedrop_ret_NOMEM;
    }
    // glm: a replicate whose regressions all fail has no defined maximum
    // (GD_MAXT_UNDEF), and doesn't count as a replicate for EMP2; failed
    // regressions in other replicates are just absent from the maximum
    dxx = fisher? 1.0 : (glmp? GD_MAXT_UNDEF : 0.0);
    for (perm_idx = 0; perm_idx < perms_total; perm_idx++) {
      maxt_extreme_stat[perm_idx] = dxx;
    }
    if (mperm_save & MPERM_DUMP_ALL) {
      memcpy(outname_end, ".mperm.dump.all", 16);
      if (fopen_checked(outname, "w", &outfile_msa)) {
	goto assoc_genedrop_ret_OPEN_FAIL;
      }
      LOGPRINTFWW("Dumping all permutation %s to %s .\n", glmp? glmp->stat_desc : (fisher? "p-values" : (is_qt? "squared t-statistic values" : "chi-square values")), outname);
    }
    // Size permutation batches to fit in the remaining workspace.  The coins
    // are drawn in permutation order, so results don't depend on the batch
    // size or thread count.
    bytes_per_perm = ((uintptr_t)slot_ct) * kid_ctl * sizeof(intptr_t) + thread_ct * sizeof(double);
    if (outfile_msa) {
      bytes_per_perm += marker_ct * sizeof(double);
    }
    ulii = 4 * CACHELINE + thread_ct * CACHELINE;
    bytes_avail = bigstack_left();
    if (bytes_avail <= ulii + bytes_per_perm) {
      goto assoc_genedrop_ret_NOMEM;
    }
    perm_vec_ct = (bytes_avail - ulii) / bytes_per_perm;
    if (perm_vec_ct > perms_total) {
      perm_vec_ct = perms_total;
    }
    pass_ct = (perms_total + perm_vec_ct - 1) / perm_vec_ct;
  } else {
    if (bigstack_alloc_ui(marker_ct, &g_gd_attempt)) {
      goto assoc_genedrop_ret_NOMEM;
    }
    g_gd_sfmts = (sfmt_t*)bigstack_alloc(thread_ct * sizeof(sfmt_t));
    if (!g_gd_sfmts) {
      goto assoc_genedrop_ret_NOMEM;
    }
    // each variant gets its own random stream, seeded from these words and
    // its index, so results don't depend on the thread count
    for (uii = 0; uii < 4; uii++) {
      g_gd_seed[uii] = sfmt_genrand_uint32(&g_sfmt);
    }
    g_gd_aperm_max = apip->max;
    if (apip->min < apip->init_interval) {
      g_gd_aperm_first = (int32_t)(apip->init_interval);
    } else {
      g_gd_aperm_first = apip->min;
    }
    g_gd_aperm_alpha = apip->alpha;
    g_gd_aperm_intercept = apip->init_interval;
    g_gd_aperm_slope = apip->interval_slope;
    g_gd_aperm_ci_zt = ltqnorm(1 - apip->beta / (2.0 * ((intptr_t)marker_ct)));
  }
  g_gd_loadbuf_wct = unfiltered_sample_ctl2;
  g_gd_pheno_uidxs = pheno_uidxs;
  g_gd_pheno_male = pheno_male;
  g_gd_pheno_case = pheno_case;
  g_gd_pheno_y = pheno_y;
  g_gd_kid_info = kid_info;
  g_gd_slot_uidx = slot_uidx;
  g_gd_slot_sex = slot_sex;
  g_gd_node_parents = node_parents;
  g_gd_node_pheno = node_pheno;
  g_gd_slot_ct = ped_slot_ct;
  g_gd_slot_comp = slot_comp;
  g_gd_kid_comp = kid_comp;
  g_gd_comp_ct = comp_ct;
  g_gd_xfam_parents = xfam_parents;
  g_gd_xfam_kid_start = xfam_kid_start;
  g_gd_xfam_kids = xfam_kids;
  g_gd_xfam_ct = xfam_ct;
  g_gd_comp_to_xcomp = comp_to_xcomp;
  g_gd_xfam_comp = xfam_comp;
  g_gd_xcomp_ct = xcomp_ct;
  g_gd_extra_uidx = extra_uidx;
  g_gd_extra_sex = extra_sex;
  g_gd_extra_ct = extra_ct;
  g_gd_elim_ct = elim_ct;
  g_gd_node_ct = node_ct;
  g_gd_sex_nm = sex_nm;
  g_gd_block_is_x = block_is_x;
  g_gd_block_slot = block_slot;
  g_gd_orig_stat = orig_stat;
  g_gd_pheno_ct = pheno_ct;
  g_gd_kid_ct = kid_ct;
  g_gd_kid_ctl = kid_ctl;
  g_gd_thread_ct = thread_ct;
  g_gd_is_qt = is_qt;
  g_gd_fisher = fisher;
  g_gd_midp = (model_modifier & MODEL_FISHER_MIDP)? 1 : 0;
  g_gd_maxt = maxt;
  g_gd_glm = glmp;
  g_gd_perm_ct = 0;

  fputs("0%", stdout);
  fflush(stdout);
  do {
    bigstack_mark2 = g_bigstack_base;
    if (maxt) {
      if (perm_vec_ct > perms_total - perms_done) {
	perm_vec_ct = perms_total - perms_done;
      }
      g_gd_perm_ct = perm_vec_ct;
      perm_vec_ctcl8m = round_up_pow2(perm_vec_ct, CACHELINE_DBL);
      if (bigstack_alloc_ul(((uintptr_t)slot_ct) * perm_vec_ct * kid_ctl, &g_gd_coins) ||
	  bigstack_alloc_d(thread_ct * perm_vec_ctcl8m, &g_gd_maxt_results)) {
	goto assoc_genedrop_ret_NOMEM;
      }
      if (outfile_msa) {
	if (bigstack_alloc_d(marker_ct * perm_vec_ct, &g_gd_msa)) {
	  goto assoc_genedrop_ret_NOMEM;
	}
      }
      for (perm_idx = 0; perm_idx < perm_vec_ct; perm_idx++) {
	for (slot_idx = 0; slot_idx < slot_ct; slot_idx++) {
	  coin_write = &(g_gd_coins[(slot_idx * perm_vec_ct + perm_idx) * kid_ctl]);
	  for (uii = 0; uii < kid_ctl; uii++) {
#ifdef __LP64__
	    ulii = sfmt_genrand_uint32(&g_sfmt);
	    coin_write[uii] = ulii | (((uintptr_t)sfmt_genrand_uint32(&g_sfmt)) << 32);
#else
	    coin_write[uii] = sfmt_genrand_uint32(&g_sfmt);
#endif
	  }
	}
      }
      dxx = fisher? 1.0 : (glmp? GD_MAXT_UNDEF : 0.0);
      for (ulii = 0; ulii < thread_ct * perm_vec_ctcl8m; ulii++) {
	g_gd_maxt_results[ulii] = dxx;
      }
    }
    marker_uidx = next_unset_unsafe(marker_exclude_gd, 0);
    if (fseeko(bedfile, bed_offset + ((uint64_t)marker_uidx) * unfiltered_sample_ct4, SEEK_SET)) {
      goto assoc_genedrop_ret_READ_FAIL;
    }
    chrom_end = 0;
    is_x = 0;
    cur_slot = 0;
    marker_idx = 0;
    do {
      block_size = 0;
      do {
	if (marker_uidx >= chrom_end) {
	  chrom_fo_idx = get_variant_chrom_fo_idx(chrom_info_ptr, marker_uidx);
	  chrom_end = chrom_info_ptr->chrom_fo_vidx_start[chrom_fo_idx + 1];
	  is_x = ((int32_t)chrom_info_ptr->chrom_file_order[chrom_fo_idx] == x_code);
	  cur_slot = chrom_slots[chrom_fo_idx];
	}
	ulii = block_size * unfiltered_sample_ctl2;
	if (load_raw2(unfiltered_sample_ct4, unfiltered_sample_ctl2m1, final_mask, bedfile, &(g_gd_loadbuf[ulii]))) {
	  goto assoc_genedrop_ret_READ_FAIL;
	}
	if (IS_SET(marker_reverse, marker_uidx)) {
	  reverse_loadbuf(unfiltered_sample_ct, (unsigned char*)(&(g_gd_loadbuf[ulii])));
	}
	block_is_x[block_size] = is_x;
	block_slot[block_size] = cur_slot;
	block_size++;
	if (marker_idx + block_size == marker_ct) {
	  break;
	}
	marker_uidx++;
	if (IS_SET(marker_exclude_gd, marker_uidx)) {
	  marker_uidx = next_unset_ul_unsafe(marker_exclude_gd, marker_uidx);
	  if (fseeko(bedfile, bed_offset + ((uint64_t)marker_uidx) * unfiltered_sample_ct4, SEEK_SET)) {
	    goto assoc_genedrop_ret_READ_FAIL;
	  }
	}
      } while (block_size < MODEL_BLOCKSIZE);
      g_gd_block_size = block_size;
      g_gd_block_start = marker_idx;
      is_last_block = (marker_idx + block_size == marker_ct);
      if (spawn_threads2(threads, &gd_thread, thread_ct, is_last_block)) {
	goto assoc_genedrop_ret_THREAD_CREATE_FAIL;
      }
      ulii = 0;
      gd_thread((void*)ulii);
      join_threads2(threads, thread_ct, is_last_block);
      marker_idx += block_size;
      uii = (((uint64_t)pass_idx) * marker_ct + marker_idx) * 100LLU / (((uint64_t)pass_ct) * marker_ct);
      if (uii > pct) {
	if (pct >= 10) {
	  putc_unlocked('\b', stdout);
	}
	pct = uii;
	printf("\b\b%u%%", pct);
	fflush(stdout);
      }
    } while (marker_idx < marker_ct);
    if (maxt) {
      for (uii = 0; uii < thread_ct; uii++) {
	dptr = &(g_gd_maxt_results[uii * perm_vec_ctcl8m]);
	for (perm_idx = 0; perm_idx < perm_vec_ct; perm_idx++) {
	  dxx = dptr[perm_idx];
	  if (fisher) {
	    if (dxx < maxt_extreme_stat[perms_done + perm_idx]) {
	      maxt_extreme_stat[perms_done + perm_idx] = dxx;
	    }
	  } else if (dxx > maxt_extreme_stat[perms_done + perm_idx]) {
	    maxt_extreme_stat[perms_done + perm_idx] = dxx;
	  }
	}
      }
      if (outfile_msa) {
	if ((!perms_done) && mperm_dump_write_line(outfile_msa, orig_stat, marker_ct, 1, 0)) {
	  goto assoc_genedrop_ret_WRITE_FAIL;
	}
	for (perm_idx = 0; perm_idx < perm_vec_ct; perm_idx++) {
	  if (mperm_dump_write_line(outfile_msa, &(g_gd_msa[perm_idx]), marker_ct, perm_vec_ct, perms_done + perm_idx + 1)) {
	    goto assoc_genedrop_ret_WRITE_FAIL;
	  }
	}
	g_gd_msa = nullptr;
      }
      perms_done += perm_vec_ct;
    }
    pass_idx++;
    bigstack_reset(bigstack_mark2);
  } while (maxt && (perms_done < perms_total));
  if (pct >= 10) {
    putc_unlocked('\b', stdout);
  }
  fputs("\b\b", stdout);
  if (!maxt) {
    perms_done = 0;
    for (marker_idx = 0; marker_idx < marker_ct; marker_idx++) {
      if (g_gd_attempt[marker_idx] > perms_done) {
	perms_done = g_gd_attempt[marker_idx];
      }
    }
  }
  LOGPRINTF("%s: %u %s permutation%s complete.\n", flag_str, perms_done, maxt? "max(T)" : "(adaptive)", (perms_done == 1)? "" : "s");
  ulii = 0;
  for (uii = 0; uii < thread_ct; uii++) {
    ulii += g_gd_mendel_ct[uii * (CACHELINE / sizeof(intptr_t))];
  }
  // max(T) rescans every variant in each pass
  ulii /= pass_ct;
  if (ulii) {
    LOGERRPRINTFWW("Warning: %s: Mendel errors froze %" PRIuPTR " (pedigree, variant) pair%s; all transmissions in a pedigree are held fixed at a variant where it has a Mendel error.  If this costs too much power, consider setting Mendel errors to missing first (--make-bed --set-me-missing).\n", flag_str, ulii, (ulii == 1)? "" : "s");
  }
  na_ct = 0;
  for (marker_idx = 0; marker_idx < marker_ct; marker_idx++) {
    na_ct += (orig_stat[marker_idx] < 0);
  }
  if (na_ct) {
    LOGPRINTFWW("%s: %u variant%s had no valid observed test statistic, or no child genotype the permutation could change; %s reported as NA.\n", flag_str, na_ct, (na_ct == 1)? "" : "s", (na_ct == 1)? "it is" : "they are");
  }
  if (outfile_msa && fclose_null(&outfile_msa)) {
    goto assoc_genedrop_ret_WRITE_FAIL;
  }
  if (maxt && (mperm_save & MPERM_DUMP_BEST)) {
    memcpy(outname_end, ".mperm.dump.best", 17);
    LOGPRINTFWW("Dumping best permutation %s to %s .\n", glmp? glmp->stat_desc : (fisher? "p-values" : (is_qt? "squared t-statistic values" : "chi-square values")), outname);
    if (fopen_checked(outname, "w", &outfile)) {
      goto assoc_genedrop_ret_OPEN_FAIL;
    }
    // glm: undefined when every observed regression failed
    dxx = fisher? 1.0 : (glmp? GD_MAXT_UNDEF : 0.0);
    for (marker_idx = 0; marker_idx < marker_ct; marker_idx++) {
      dyy = orig_stat[marker_idx];
      if (dyy < 0) {
	continue;
      }
      if (fisher? (dyy < dxx) : (dyy > dxx)) {
	dxx = dyy;
      }
    }
    memcpy(g_textbuf, "0 ", 2);
    if (dxx == GD_MAXT_UNDEF) {
      wptr = memcpyl3a(&(g_textbuf[2]), "NA\n");
    } else {
      wptr = dtoa_gx(dxx, '\n', &(g_textbuf[2]));
    }
    if (fwrite_checked(g_textbuf, (uintptr_t)(wptr - g_textbuf), outfile)) {
      goto assoc_genedrop_ret_WRITE_FAIL;
    }
    for (perm_idx = 0; perm_idx < perms_total; perm_idx++) {
      wptr = uint32toa_x(perm_idx + 1, ' ', g_textbuf);
      if (maxt_extreme_stat[perm_idx] == GD_MAXT_UNDEF) {
	wptr = memcpyl3a(wptr, "NA\n");
      } else {
	wptr = dtoa_gx(maxt_extreme_stat[perm_idx], '\n', wptr);
      }
      if (fwrite_checked(g_textbuf, (uintptr_t)(wptr - g_textbuf), outfile)) {
	goto assoc_genedrop_ret_WRITE_FAIL;
      }
    }
    if (fclose_null(&outfile)) {
      goto assoc_genedrop_ret_WRITE_FAIL;
    }
  }

  if (glmp) {
    outname_end2 = strcpya(outname_end, glmp->out_suffix);
  } else if (is_qt) {
    outname_end2 = memcpya(outname_end, ".qassoc", 7);
  } else if (fisher) {
    outname_end2 = memcpya(outname_end, ".assoc.fisher", 13);
  } else {
    outname_end2 = memcpya(outname_end, ".assoc", 6);
  }
  memcpy(outname_end2, maxt? ".mperm" : ".perm", maxt? 7 : 6);
  if (fopen_checked(outname, "w", &outfile)) {
    goto assoc_genedrop_ret_OPEN_FAIL;
  }
  snprintf(g_textbuf, TEXTBUF_SIZE, " CHR %%%us         EMP1 %s \n", plink_maxsnp, maxt? "        EMP2" : "          NP");
  fprintf(outfile, g_textbuf, "SNP");
  if (maxt) {
#ifdef __cplusplus
    std::sort(maxt_extreme_stat, &(maxt_extreme_stat[perms_total]));
#else
    qsort(maxt_extreme_stat, perms_total, sizeof(double), double_cmp);
#endif
  }
  ujj = perms_total;
  if (maxt && glmp) {
    // sorted, so the undefined maxima come first
    for (ujj = 0; (ujj < perms_total) && (maxt_extreme_stat[ujj] == GD_MAXT_UNDEF); ujj++);
    ujj = perms_total - ujj;
  }
  // ujj = number of replicates with a defined maximum: EMP2's denominator
  dyy = 1.0 / ((double)((int32_t)ujj + 1));
  marker_uidx = next_unset_unsafe(marker_exclude_gd, 0);
  chrom_end = 0;
  wptr_start = nullptr;
  for (marker_idx = 0; marker_idx < marker_ct; marker_idx++, marker_uidx++) {
    next_unset_ul_unsafe_ck(marker_exclude_gd, &marker_uidx);
    if (marker_uidx >= chrom_end) {
      chrom_fo_idx = get_variant_chrom_fo_idx(chrom_info_ptr, marker_uidx);
      chrom_end = chrom_info_ptr->chrom_fo_vidx_start[chrom_fo_idx + 1];
      wptr_start = width_force(4, g_textbuf, chrom_name_write(chrom_info_ptr, chrom_info_ptr->chrom_file_order[chrom_fo_idx], g_textbuf));
      *wptr_start++ = ' ';
    }
    if (orig_stat[marker_idx] < 0) {
      if (pfilter != 2.0) {
	continue;
      }
      pval = 0;
    } else {
      if (maxt) {
	// regression failures don't count as replicates
	pval = ((double)(g_gd_2success[marker_idx] + 2)) / ((double)(2 * (perms_total - (g_gd_fail? g_gd_fail[marker_idx] : 0) + 1)));
      } else {
	pval = ((double)(g_gd_2success[marker_idx] + 2)) / ((double)(2 * (g_gd_attempt[marker_idx] + 1)));
      }
      if (pval > pfilter) {
	continue;
      }
    }
    wptr = fw_strcpy(plink_maxsnp, &(marker_ids[marker_uidx * max_marker_id_len]), wptr_start);
    *wptr++ = ' ';
    if (orig_stat[marker_idx] < 0) {
      wptr = memcpya(wptr, "          NA           NA", 25);
    } else {
      if (!perm_count) {
	wptr = dtoa_g_wxp4x(pval, 12, ' ', wptr);
      } else {
	wptr = dtoa_g_wxp4x(((double)g_gd_2success[marker_idx]) * 0.5, 12, ' ', wptr);
      }
      if (maxt) {
	// replicates whose best statistic is at least as extreme, ties
	// included (an underflowed Fisher p-value of 0 ties with 0)
	if (fisher) {
	  uii = gd_doublearr_leq_ct(maxt_extreme_stat, perms_total, orig_stat[marker_idx] * (1.0 + EPSILON));
	} else {
	  uii = perms_total - doublearr_greater_than(maxt_extreme_stat, perms_total, orig_stat[marker_idx] - gd_tie_tol(orig_stat[marker_idx]));
	}
	if (!perm_count) {
	  wptr = dtoa_g_wxp4(((double)(uii + 1)) * dyy, 12, wptr);
	} else {
	  wptr = dtoa_g_wxp4((double)uii, 12, wptr);
	}
      } else {
	wptr = memseta(wptr, 32, 2);
	wptr = uint32toa_w10(g_gd_attempt[marker_idx], wptr);
      }
    }
    wptr = memcpya(wptr, " \n", 2);
    if (fwrite_checked(g_textbuf, (uintptr_t)(wptr - g_textbuf), outfile)) {
      goto assoc_genedrop_ret_WRITE_FAIL;
    }
  }
  if (fclose_null(&outfile)) {
    goto assoc_genedrop_ret_WRITE_FAIL;
  }
  LOGPRINTFWW("%s: Permutation test report written to %s .\n", flag_str, outname);
  while (0) {
  assoc_genedrop_ret_NOMEM:
    retval = RET_NOMEM;
    break;
  assoc_genedrop_ret_OPEN_FAIL:
    retval = RET_OPEN_FAIL;
    break;
  assoc_genedrop_ret_READ_FAIL:
    retval = RET_READ_FAIL;
    break;
  assoc_genedrop_ret_WRITE_FAIL:
    retval = RET_WRITE_FAIL;
    break;
  assoc_genedrop_ret_INVALID_CMDLINE:
    retval = RET_INVALID_CMDLINE;
    break;
  assoc_genedrop_ret_INVALID_FORMAT:
    retval = RET_INVALID_FORMAT;
    break;
  assoc_genedrop_ret_THREAD_CREATE_FAIL:
    retval = RET_THREAD_CREATE_FAIL;
    break;
  }
 assoc_genedrop_ret_1:
  g_gd_msa = nullptr;
  g_gd_glm = nullptr;
  fclose_cond(outfile);
  fclose_cond(outfile_msa);
  bigstack_reset(bigstack_mark);
  return retval;
}

int32_t assoc_genedrop(pthread_t* threads, FILE* bedfile, uintptr_t bed_offset, char* outname, char* outname_end, uint32_t model_modifier, uint32_t model_mperm_val, double pfilter, uintptr_t unfiltered_marker_ct, uintptr_t* marker_exclude, uintptr_t marker_ct, char* marker_ids, uintptr_t max_marker_id_len, uint32_t plink_maxsnp, uintptr_t* marker_reverse, Chrom_info* chrom_info_ptr, uintptr_t unfiltered_sample_ct, uintptr_t* sample_exclude, uintptr_t sample_ct, Aperm_info* apip, uint32_t mperm_save, uintptr_t* pheno_nm, uintptr_t* pheno_c, double* pheno_d, uintptr_t* founder_info, uintptr_t* sex_nm, uintptr_t* sex_male, char* sample_ids, uintptr_t max_sample_id_len, char* paternal_ids, uintptr_t max_paternal_id_len, char* maternal_ids, uintptr_t max_maternal_id_len) {
  return genedrop_run(threads, bedfile, bed_offset, outname, outname_end, model_modifier, model_mperm_val, pfilter, unfiltered_marker_ct, marker_exclude, marker_ct, marker_ids, max_marker_id_len, plink_maxsnp, marker_reverse, chrom_info_ptr, unfiltered_sample_ct, sample_exclude, sample_ct, apip, mperm_save, pheno_nm, pheno_c, pheno_d, founder_info, sex_nm, sex_male, sample_ids, max_sample_id_len, paternal_ids, max_paternal_id_len, maternal_ids, max_maternal_id_len, nullptr);
}

int32_t glm_genedrop(pthread_t* threads, FILE* bedfile, uintptr_t bed_offset, char* outname, char* outname_end, uint32_t maxt, uint32_t mperm_val, double pfilter, uintptr_t unfiltered_marker_ct, uintptr_t* marker_exclude, uintptr_t marker_ct, char* marker_ids, uintptr_t max_marker_id_len, uint32_t plink_maxsnp, uintptr_t* marker_reverse, Chrom_info* chrom_info_ptr, uintptr_t unfiltered_sample_ct, uintptr_t* sample_exclude, uintptr_t sample_ct, Aperm_info* apip, uint32_t mperm_save, uintptr_t* founder_info, uintptr_t* sex_nm, uintptr_t* sex_male, const Gd_ped_ids* ped_ids, const Gd_glm_backend* glmp) {
  const uint32_t model_modifier = (maxt? MODEL_MPERM : MODEL_PERM) | (glmp->perm_count? MODEL_PERM_COUNT : 0);
  return genedrop_run(threads, bedfile, bed_offset, outname, outname_end, model_modifier, mperm_val, pfilter, unfiltered_marker_ct, marker_exclude, marker_ct, marker_ids, max_marker_id_len, plink_maxsnp, marker_reverse, chrom_info_ptr, unfiltered_sample_ct, sample_exclude, sample_ct, apip, mperm_save, glmp->load_mask, nullptr, nullptr, founder_info, sex_nm, sex_male, ped_ids->sample_ids, ped_ids->max_sample_id_len, ped_ids->paternal_ids, ped_ids->max_paternal_id_len, ped_ids->maternal_ids, ped_ids->max_maternal_id_len, glmp);
}

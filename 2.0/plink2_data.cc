// This file is part of PLINK 2.0, copyright (C) 2005-2026 Shaun Purcell,
// Christopher Chang, Benjamin Demaille.
//
// This program is free software: you can redistribute it and/or modify it
// under the terms of the GNU General Public License as published by the Free
// Software Foundation, either version 3 of the License, or (at your option)
// any later version.
//
// This program is distributed in the hope that it will be useful, but WITHOUT
// ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
// FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for
// more details.
//
// You should have received a copy of the GNU General Public License
// along with this program.  If not, see <http://www.gnu.org/licenses/>.

#include "plink2_data.h"

#include <assert.h>
#include <errno.h>
#include <limits.h>
#include <stddef.h>
#include <string.h>
#include <stdlib.h>
#include <time.h>  // time()
#include <unistd.h>  // unlink()

#include "include/pgenlib_mtwrite.h"
#include "include/pgenlib_write.h"
#include "include/plink2_bgzf.h"
#include "include/plink2_bits.h"
#include "include/plink2_htable.h"
#include "include/plink2_simd.h"
#include "include/plink2_string.h"
#include "include/plink2_thread.h"
#include "plink2_compress_stream.h"
#include "plink2_decompress.h"
#include "plink2_family.h"
#include "plink2_pgen_emit.h"
#include "plink2_pvar.h"

#ifdef __cplusplus
namespace plink2 {
#endif

PglErr WriteMapOrBim(const char* outname, const uintptr_t* variant_include, const ChrInfo* cip, const uint32_t* variant_bps, const char* const* variant_ids, const uintptr_t* allele_idx_offsets, const char* const* allele_storage, const AlleleCode* allele_permute, const double* variant_cms, uint32_t variant_ct, uint32_t max_allele_slen, char delim, char output_missing_geno_char, uint32_t output_zst, uint32_t thread_ct) {
  // - Normally generates a .bim file.  Set max_allele_slen to zero to generate
  //   a .map.
  // - Errors out when writing .bim if any remaining variant is multiallelic
  //   and allele_permute[allele_idx_offsets + 2] isn't kMissingAlleleCode.
  // - Multiallelic-split case is handled by WriteBimSplit().
  unsigned char* bigstack_mark = g_bigstack_base;
  char* cswritep = nullptr;
  CompressStreamState css;
  PglErr reterr = kPglRetSuccess;
  PreinitCstream(&css);
  {
    const uint32_t max_chr_blen = GetMaxChrSlen(cip) + 1;
    // includes trailing tab
    char* chr_buf;
    if (unlikely(bigstack_alloc_c(max_chr_blen, &chr_buf))) {
      goto WriteMapOrBim_ret_NOMEM;
    }
    const uintptr_t overflow_buf_size = kCompressStreamBlock + max_chr_blen + kMaxIdSlen + 512 + 2 * max_allele_slen;
    reterr = InitCstreamAlloc(outname, 0, output_zst, thread_ct, overflow_buf_size, &css, &cswritep);
    if (unlikely(reterr)) {
      goto WriteMapOrBim_ret_1;
    }

    uintptr_t variant_uidx_base = 0;
    uintptr_t cur_bits = variant_include[0];
    uint32_t chr_fo_idx = UINT32_MAX;
    uint32_t chr_end = 0;
    uint32_t chr_buf_blen = 0;
    uint32_t a1_code = 1;
    uint32_t a2_aidx = 0;
    for (uint32_t variant_idx = 0; variant_idx != variant_ct; ++variant_idx) {
      const uint32_t variant_uidx = BitIter1(variant_include, &variant_uidx_base, &cur_bits);
      if (variant_uidx >= chr_end) {
        do {
          ++chr_fo_idx;
          chr_end = cip->chr_fo_vidx_start[chr_fo_idx + 1];
        } while (variant_uidx >= chr_end);
        char* chr_name_end = chrtoa(cip, cip->chr_file_order[chr_fo_idx], chr_buf);
        *chr_name_end = delim;
        chr_buf_blen = 1 + S_CAST(uintptr_t, chr_name_end - chr_buf);
      }
      cswritep = memcpya(cswritep, chr_buf, chr_buf_blen);
      cswritep = strcpyax(cswritep, variant_ids[variant_uidx], delim);
      if (!variant_cms) {
        *cswritep++ = '0';
      } else {
        cswritep = dtoa_g_p8(variant_cms[variant_uidx], cswritep);
      }
      *cswritep++ = delim;
      cswritep = u32toa(variant_bps[variant_uidx], cswritep);
      if (max_allele_slen) {
        *cswritep++ = delim;
        uintptr_t allele_idx_offset_base = variant_uidx * 2;
        if (allele_idx_offsets) {
          allele_idx_offset_base = allele_idx_offsets[variant_uidx];
          const uint32_t cur_allele_ct = allele_idx_offsets[variant_uidx + 1] - allele_idx_offset_base;
          if ((cur_allele_ct > 2) && ((!allele_permute) || (allele_permute[allele_idx_offset_base + 2] != kMissingAlleleCode))) {
            // not actually unlikely at this point, but simplest to stay
            // consistent
            // see e.g. https://www.biostars.org/p/9531649/ for a reason NOT
            // to mention --max-alleles in the error message
            logputs("\n");
            logerrprintfww("Error: %s cannot contain multiallelic variants.\n", outname);
            goto WriteMapOrBim_ret_INCONSISTENT_INPUT;
          }
        }
        const char* const* cur_alleles = &(allele_storage[allele_idx_offset_base]);
        // note that VCF ref allele corresponds to A2, not A1
        // bugfix (16 Mar 2025): forgot to implement --output-missing-genotype
        // for .bim output
        const char* cur_a1;
        uint32_t cur_a1_slen;
        if (allele_permute) {
          const AlleleCode* cur_allele_permute = &(allele_permute[allele_idx_offset_base]);
          // shouldn't be possible for this to be missing via permute
          a2_aidx = cur_allele_permute[0];

          a1_code = cur_allele_permute[1];
          if (a1_code == kMissingAlleleCode) {
            goto WriteMapOrBim_a1_missing;
          }
        }
        cur_a1 = cur_alleles[a1_code];
        cur_a1_slen = strlen(cur_a1);
        if (!strequal_k(cur_a1, ".", cur_a1_slen)) {
          cswritep = memcpya(cswritep, cur_a1, cur_a1_slen);
        } else {
        WriteMapOrBim_a1_missing:
          *cswritep++ = output_missing_geno_char;
        }
        *cswritep++ = delim;
        const char* cur_a2 = cur_alleles[a2_aidx];
        const uint32_t cur_a2_slen = strlen(cur_a2);
        if (!strequal_k(cur_a2, ".", cur_a2_slen)) {
          cswritep = memcpya(cswritep, cur_a2, cur_a2_slen);
        } else {
          *cswritep++ = output_missing_geno_char;
        }
      }
      AppendBinaryEoln(&cswritep);
      if (unlikely(Cswrite(&css, &cswritep))) {
        goto WriteMapOrBim_ret_WRITE_FAIL;
      }
    }
    if (unlikely(CswriteCloseNull(&css, cswritep))) {
      goto WriteMapOrBim_ret_WRITE_FAIL;
    }
  }
  while (0) {
  WriteMapOrBim_ret_NOMEM:
    reterr = kPglRetNomem;
    break;
  WriteMapOrBim_ret_WRITE_FAIL:
    reterr = kPglRetWriteFail;
    break;
  WriteMapOrBim_ret_INCONSISTENT_INPUT:
    reterr = kPglRetInconsistentInput;
    break;
  }
 WriteMapOrBim_ret_1:
  CswriteCloseCond(&css, cswritep);
  BigstackReset(bigstack_mark);
  return reterr;
}

PglErr PvarInfoReloadHeader(TextStream* pvar_reload_txsp, char** line_iterp, uint32_t* info_col_idx_ptr) {
  char* line_iter;
  do {
    PglErr reterr = TextNextLineLstrip(pvar_reload_txsp, &line_iter);
    if (unlikely(reterr)) {
      return reterr;
    }
  } while (!tokequal_k(line_iter, "#CHROM"));
  uint32_t info_col_idx = 0;
  do {
    line_iter = NextToken(line_iter);
    ++info_col_idx;
  } while (!tokequal_k(line_iter, "INFO"));
  *line_iterp = line_iter;
  *info_col_idx_ptr = info_col_idx;
  return kPglRetSuccess;
}

// May use all remaining workspace memory.
PglErr PvarInfoOpenAndReloadHeader(const char* pvar_info_reload, uint32_t calc_thread_ct, TextStream* pvar_reload_txsp, char** line_iterp, uint32_t* info_col_idx_ptr) {
  PglErr reterr = SizeAndInitTextStream(pvar_info_reload, bigstack_left(), calc_thread_ct, pvar_reload_txsp);
  if (unlikely(reterr)) {
    return reterr;
  }
  return PvarInfoReloadHeader(pvar_reload_txsp, line_iterp, info_col_idx_ptr);
}

void PvarInfoWrite(uint32_t info_pr_flag_present, uint32_t is_pr, char* info_token, char** write_iter_ptr) {
  char* info_token_end = CurTokenEndFar(info_token);
  uint32_t info_token_slen = info_token_end - info_token;
  char* info_token_pr = nullptr;
  if (info_pr_flag_present) {
    info_token_pr = InfoPrStart(info_token_slen, info_token);
  }
  char* write_iter = *write_iter_ptr;
  if (is_pr || (!info_token_pr))  {
    write_iter = memcpya(write_iter, info_token, info_token_slen);
    if (is_pr && (!info_token_pr)) {
      if ((info_token_slen == 1) && (info_token[0] == '.')) {
        write_iter[-1] = 'P';
        *write_iter++ = 'R';
      } else {
        write_iter = strcpya_k(write_iter, ";PR");
      }
    }
  } else {
    // possible with --real-ref-alleles/--ref-from-fa
    if (info_token_pr == info_token) {
      if (info_token_slen == 2) {
        *write_iter++ = '.';
      } else {
        write_iter = memcpya(write_iter, &(info_token[3]), info_token_slen - 3);
      }
    } else {
      write_iter = memcpya(write_iter, info_token, S_CAST(uintptr_t, info_token_pr - info_token) - 1);
      const char* pr_end = &(info_token_pr[2]);
      write_iter = memcpya(write_iter, pr_end, info_token_end - pr_end);
    }
  }
  *write_iter_ptr = write_iter;
}

PglErr PvarInfoReload(uint32_t info_col_idx, uint32_t variant_uidx, TextStream* pvar_reload_txsp, char** line_iterp, uint32_t* trs_variant_uidx_ptr) {
  uint32_t trs_variant_uidx = *trs_variant_uidx_ptr;
  char* line_iter = AdvPastDelim(*line_iterp, '\n');
  if (trs_variant_uidx < variant_uidx) {
    TextSetPos(line_iter, pvar_reload_txsp);
    PglErr reterr = TextSkipNz(variant_uidx - trs_variant_uidx, pvar_reload_txsp);
    if (unlikely(reterr)) {
      return reterr;
    }
    line_iter = TextLineEnd(pvar_reload_txsp);
    trs_variant_uidx = variant_uidx;
  }
  PglErr reterr = TextNextLineLstripUnsafe(pvar_reload_txsp, &line_iter);
  if (unlikely(reterr)) {
    return reterr;
  }
  *line_iterp = NextTokenMultFar(line_iter, info_col_idx);

  // index *after* just-loaded line.
  *trs_variant_uidx_ptr = trs_variant_uidx + 1;
  return kPglRetSuccess;
}

PglErr PvarInfoReloadAndWrite(uint32_t info_pr_flag_present, uint32_t info_col_idx, uint32_t variant_uidx, uint32_t is_pr, TextStream* pvar_reload_txsp, char** line_iterp, char** write_iter_ptr, uint32_t* trs_variant_uidx_ptr) {
  PglErr reterr = PvarInfoReload(info_col_idx, variant_uidx, pvar_reload_txsp, line_iterp, trs_variant_uidx_ptr);
  if (unlikely(reterr)) {
    return reterr;
  }
  PvarInfoWrite(info_pr_flag_present, is_pr, *line_iterp, write_iter_ptr);
  return kPglRetSuccess;
}

PglErr PvarInfoPermuteWrite(const AlleleCode* cur_allele_permute, const char* const* info_keys, const uint32_t* info_keys_htable, const char* variant_id, const char* info_subtoken_iter, uint32_t info_keys_htable_size, uint32_t allele_ct, uint32_t is_pr, char** write_iter_ptr, const char** info_allele_val_starts, uint32_t* info_allele_val_slens) {
  const char* info_token_end = CurTokenEndFar(info_subtoken_iter);
  const uint32_t info_token_slen = info_token_end - info_subtoken_iter;
  char* write_iter = *write_iter_ptr;
  if ((info_token_slen == 1) && (info_subtoken_iter[0] == '.')) {
    if (is_pr) {
      write_iter = strcpya_k(write_iter, "PR");
    } else {
      *write_iter++ = '.';
    }
    *write_iter_ptr = write_iter;
    return kPglRetSuccess;
  }
  // Some logic shared with WritePvar{Split,Join}() and merge.
  const char* const write_start = write_iter;
  while (1) {
    const char* info_subtoken_end = AdvToDelimOrEnd(info_subtoken_iter, info_token_end, ';');
    const char* key_end = AdvToDelimOrEnd(info_subtoken_iter, info_subtoken_end, '=');
    const uint32_t key_slen = key_end - info_subtoken_iter;
    const uint32_t kidx = IdHtableFindNnt(info_subtoken_iter, info_keys, info_keys_htable, key_slen, info_keys_htable_size);
    if (unlikely(kidx == UINT32_MAX)) {
      logputs("\n");
      if (key_slen <= 77) {
        char* err_write_iter = strcpya_k(g_logbuf, "Error: INFO key '");
        err_write_iter = memcpya(err_write_iter, info_subtoken_iter, key_slen);
        err_write_iter = strcpya_k(err_write_iter, "' for variant ID '");
        err_write_iter = strcpya(err_write_iter, variant_id);
        strcpy_k(err_write_iter, "' missing from header.\n");
      } else {
        // key_slen could overflow buffer, so don't unconditionally print it.
        // (Threshold could be a lot higher, but .log readability goes down
        // past 77.)
        snprintf(g_logbuf, kLogbufSize, "Error: INFO key for variant ID '%s' missing from header.\n", variant_id);
      }
      WordWrapB(0);
      logerrputsb();
      return kPglRetMalformedInput;
    }
    const int32_t knum = const_container_of(info_keys[kidx], InfoVtype, key)->num;
    if (knum != kInfoVtypeSkip) {
      if (key_end == info_subtoken_end) {
        if (unlikely(knum)) {
          logputs("\n");
          logerrprintfww("Error: INFO key '%s' for variant ID '%s' does not have an accompanying value.\n", info_keys[kidx], variant_id);
          return kPglRetMalformedInput;
        }
        write_iter = memcpyax(write_iter, info_subtoken_iter, key_slen, ';');
      } else {
        if (unlikely(!knum)) {
          logputs("\n");
          logerrprintfww("Error: INFO key '%s' for variant ID '%s' has an accompanying value, despite being of type Flag.\n", info_keys[kidx], variant_id);
          return kPglRetMalformedInput;
        }
        if ((!IsInfoVtypeARSkip(knum)) || strequal_k(key_end, "=.", info_subtoken_end - key_end)) {
          // No reordering.
          // Considered expanding =. to =.,.,. here since the VCF specification
          // does not make it obvious that the former is allowed for Number=A
          // and Number=R, but decided against it because it would be
          // inconsistent with how INFO for non-permuted variants is left
          // unchanged.
          write_iter = memcpyax(write_iter, info_subtoken_iter, info_subtoken_end - info_subtoken_iter, ';');
        } else {
          // Number=A or Number=R.
          // For Number=A, we associate a missing value with the original REF
          // allele.
          write_iter = memcpyax(write_iter, info_subtoken_iter, key_slen, '=');
          info_subtoken_iter = &(key_end[1]);
          const uint32_t aidx_start = knum - kInfoVtypeR;
          if (knum == kInfoVtypeA) {
            info_allele_val_starts[0] = &(g_one_char_strs[92]); // '.'
            info_allele_val_slens[0] = 1;
          }
          for (uint32_t read_aidx = aidx_start; ; ) {
            const char* val_end = AdvToDelimOrEnd(info_subtoken_iter, info_subtoken_end, ',');
            info_allele_val_starts[read_aidx] = info_subtoken_iter;
            info_allele_val_slens[read_aidx] = val_end - info_subtoken_iter;
            ++read_aidx;
            if (val_end == info_subtoken_end) {
              if (unlikely(read_aidx != allele_ct)) {
                logputs("\n");
                logerrprintfww("Error: Too few values for INFO key '%s', variant ID '%s'.\n", info_keys[kidx], variant_id);
                return kPglRetMalformedInput;
              }
              break;
            }
            if (unlikely(read_aidx == allele_ct)) {
              logputs("\n");
              logerrprintfww("Error: Too many values for INFO key '%s', variant ID '%s'.\n", info_keys[kidx], variant_id);
              return kPglRetMalformedInput;
            }
            info_subtoken_iter = &(val_end[1]);
          }
          for (uint32_t write_aidx = aidx_start; write_aidx != allele_ct; ++write_aidx) {
            const uint32_t read_aidx = cur_allele_permute[write_aidx];
            if (read_aidx == kMissingAlleleCode) {
              break;
            }
            write_iter = memcpyax(write_iter, info_allele_val_starts[read_aidx], info_allele_val_slens[read_aidx], ',');
          }
          write_iter[-1] = ';';
        }
      }
    }
    if (info_subtoken_end == info_token_end) {
      break;
    }
    info_subtoken_iter = &(info_subtoken_end[1]);
  }
  if (is_pr) {
    write_iter = strcpya_k(write_iter, "PR");
  } else if (write_iter == write_start) {
    // every INFO key was skipped
    *write_iter++ = '.';
  } else {
    --write_iter;
  }
  *write_iter_ptr = write_iter;
  return kPglRetSuccess;
}

PglErr PvarInfoPermuteReloadAndWrite(const AlleleCode* cur_allele_permute, const char* const* info_keys, const uint32_t* info_keys_htable, const char* variant_id, uint32_t info_col_idx, uint32_t info_keys_htable_size, uint32_t variant_uidx, uint32_t allele_ct, uint32_t is_pr, TextStream* pvar_reload_txsp, char** line_iterp, char** write_iter_ptr, uint32_t* trs_variant_uidx_ptr, const char** info_allele_val_starts, uint32_t* info_allele_val_slens) {
  PglErr reterr = PvarInfoReload(info_col_idx, variant_uidx, pvar_reload_txsp, line_iterp, trs_variant_uidx_ptr);
  if (unlikely(reterr)) {
    return reterr;
  }
  return PvarInfoPermuteWrite(cur_allele_permute, info_keys, info_keys_htable, variant_id, *line_iterp, info_keys_htable_size, allele_ct, is_pr, write_iter_ptr, info_allele_val_starts, info_allele_val_slens);
}

void InitInfoFromCols(InfoFromColsParams* ifc_params_ptr) {
  ifc_params_ptr->fname = nullptr;
  ifc_params_ptr->colspecs_flattened = nullptr;
  ifc_params_ptr->id_only = 0;
}

void CleanupInfoFromCols(InfoFromColsParams* ifc_params_ptr) {
  free_cond(ifc_params_ptr->fname);
  free_cond(ifc_params_ptr->colspecs_flattened);
}

// Index = InfoFromCols type code; 0 = not specified.
static const char* const kInfoTypeStrs[] = {"", "Integer", "Float", "Flag", "Character", "String"};
CONSTI32(kIfcTypeNone, 0);
CONSTI32(kIfcTypeInteger, 1);
CONSTI32(kIfcTypeFloat, 2);
CONSTI32(kIfcTypeFlag, 3);
CONSTI32(kIfcTypeCharacter, 4);
CONSTI32(kIfcTypeString, 5);
CONSTI32(kIfcTypeCt, 6);

static uint32_t InfoTypeCode(const char* type_str, uint32_t slen) {
  for (uint32_t type_code = 1; type_code != kIfcTypeCt; ++type_code) {
    if ((strlen(kInfoTypeStrs[type_code]) == slen) && memequal(kInfoTypeStrs[type_code], type_str, slen)) {
      return type_code;
    }
  }
  return kIfcTypeNone;
}

PglErr InfoFromColsParseSpecs(const char* const* specs, uint32_t spec_ct, char** colspecs_flattened_ptr) {
  uintptr_t tot_blen = 1;
  for (uint32_t spec_idx = 0; spec_idx != spec_ct; ++spec_idx) {
    // column, key <= 2 * slen; Number <= slen; Type <= 9 chars; 4 nulls
    tot_blen += 3 * strlen(specs[spec_idx]) + 16;
  }
  char* write_iter;
  if (unlikely(pgl_malloc(tot_blen, &write_iter))) {
    return kPglRetNomem;
  }
  *colspecs_flattened_ptr = write_iter;
  const char* spec = nullptr;
  for (uint32_t spec_idx = 0; spec_idx != spec_ct; ++spec_idx) {
    spec = specs[spec_idx];
    const char* spec_end = &(spec[strlen(spec)]);
    const char* col_end = AdvToDelimOrEnd(spec, spec_end, ',');
    if (unlikely(col_end == spec)) {
      snprintf(g_logbuf, kLogbufSize, "Error: Invalid --info-from-cols argument '%s' (empty column name).\n", spec);
      goto InfoFromColsParseSpecs_ret_INVALID_CMDLINE_WW;
    }
    const char* key = spec;
    uint32_t key_slen = col_end - spec;
    const char* numstr = nullptr;
    uint32_t num_slen = 0;
    int32_t num = 0;
    uint32_t type_code = kIfcTypeNone;
    uint32_t id_seen = 0;
    for (const char* field_iter = col_end; field_iter != spec_end; ) {
      ++field_iter;
      const char* field_end = AdvToDelimOrEnd(field_iter, spec_end, ',');
      const char* eq_ptr = AdvToDelimOrEnd(field_iter, field_end, '=');
      const char* val = &(eq_ptr[1]);
      const uint32_t name_slen = eq_ptr - field_iter;
      const uint32_t val_slen = (eq_ptr == field_end)? 0 : (field_end - val);
      if (unlikely(!val_slen)) {
        snprintf(g_logbuf, kLogbufSize, "Error: Invalid --info-from-cols argument '%s' (expected <name>=<value> after each comma).\n", spec);
        goto InfoFromColsParseSpecs_ret_INVALID_CMDLINE_WW;
      }
      if (strequal_k(field_iter, "ID", name_slen)) {
        if (unlikely(id_seen)) {
          goto InfoFromColsParseSpecs_ret_DUPLICATE_FIELD;
        }
        id_seen = 1;
        key = val;
        key_slen = val_slen;
      } else if (strequal_k(field_iter, "Number", name_slen)) {
        if (unlikely(numstr)) {
          goto InfoFromColsParseSpecs_ret_DUPLICATE_FIELD;
        }
        uint32_t dummy = 0;
        if (unlikely(FillInfoVtypeNum(val, val_slen, &dummy, &num))) {
          snprintf(g_logbuf, kLogbufSize, "Error: Invalid Number in --info-from-cols argument '%s' (a nonnegative integer, A, R, G, or . expected).\n", spec);
          goto InfoFromColsParseSpecs_ret_INVALID_CMDLINE_WW;
        }
        numstr = val;
        num_slen = val_slen;
      } else if (strequal_k(field_iter, "Type", name_slen)) {
        if (unlikely(type_code)) {
          goto InfoFromColsParseSpecs_ret_DUPLICATE_FIELD;
        }
        type_code = InfoTypeCode(val, val_slen);
        if (unlikely(!type_code)) {
          snprintf(g_logbuf, kLogbufSize, "Error: Invalid Type in --info-from-cols argument '%s' (Integer, Float, Flag, Character, or String expected).\n", spec);
          goto InfoFromColsParseSpecs_ret_INVALID_CMDLINE_WW;
        }
      } else {
        snprintf(g_logbuf, kLogbufSize, "Error: Invalid --info-from-cols argument '%s' (only ID=, Number=, and Type= may follow the column name).\n", spec);
        goto InfoFromColsParseSpecs_ret_INVALID_CMDLINE_WW;
      }
      field_iter = field_end;
    }
    // As in VCF, Number=0 and Type=Flag go together.
    if (type_code == kIfcTypeFlag) {
      if (!numstr) {
        numstr = "0";
        num_slen = 1;
      } else if (unlikely(num != 0)) {
        goto InfoFromColsParseSpecs_ret_FLAG_MISMATCH;
      }
    } else if (numstr && (num == 0)) {
      if (unlikely(type_code)) {
        goto InfoFromColsParseSpecs_ret_FLAG_MISMATCH;
      }
      type_code = kIfcTypeFlag;
    }
    write_iter = memcpyax(write_iter, spec, col_end - spec, '\0');
    write_iter = memcpyax(write_iter, key, key_slen, '\0');
    if (numstr) {
      write_iter = memcpya(write_iter, numstr, num_slen);
    }
    *write_iter++ = '\0';
    write_iter = strcpyax(write_iter, kInfoTypeStrs[type_code], '\0');
  }
  *write_iter = '\0';
  return kPglRetSuccess;
 InfoFromColsParseSpecs_ret_DUPLICATE_FIELD:
  snprintf(g_logbuf, kLogbufSize, "Error: Invalid --info-from-cols argument '%s' (repeated field).\n", spec);
  goto InfoFromColsParseSpecs_ret_INVALID_CMDLINE_WW;
 InfoFromColsParseSpecs_ret_FLAG_MISMATCH:
  snprintf(g_logbuf, kLogbufSize, "Error: Invalid --info-from-cols argument '%s' (Number=0 and Type=Flag must go together).\n", spec);
 InfoFromColsParseSpecs_ret_INVALID_CMDLINE_WW:
  WordWrapB(0);
  logerrputsb();
  return kPglRetInvalidCmdline;
}

// VCF 4.3+: ^([A-Za-z_][0-9A-Za-z_.]*|1000G)$
static uint32_t IsValidInfoKey(const char* key, uint32_t slen) {
  if ((!slen) || (slen > kMaxInfoKeySlen)) {
    return 0;
  }
  if (strequal_k(key, "1000G", slen)) {
    return 1;
  }
  for (uint32_t pos = 0; pos != slen; ++pos) {
    const unsigned char ucc = key[pos];
    if ((ucc == '_') || (S_CAST(unsigned char, (ucc | 0x20) - 'a') < 26)) {
      continue;
    }
    if (pos && (IsDigit(ucc) || (ucc == '.'))) {
      continue;
    }
    return 0;
  }
  return 1;
}

static uint32_t InfoFromColsKeyIdx(const InfoFromCols* ifcp, const char* key, uint32_t key_slen) {
  const char* const* keys = ifcp->keys;
  const uint32_t* key_slens = ifcp->key_slens;
  const uint32_t key_ct = ifcp->key_ct;
  for (uint32_t key_idx = 0; key_idx != key_ct; ++key_idx) {
    if ((key_slens[key_idx] == key_slen) && memequal(keys[key_idx], key, key_slen)) {
      return key_idx;
    }
  }
  return UINT32_MAX;
}

// info_start points to the INFO field just written for variant_uidx, and
// *write_iter_ptr to its end.  This removes the variant's entries for any
// key being replaced, and appends the imported entries.
void InfoFromColsApply(const InfoFromCols* ifcp, const AlleleCode* cur_allele_permute, uint32_t variant_uidx, uint32_t allele_ct, char* info_start, char** write_iter_ptr, const char** info_allele_val_starts, uint32_t* info_allele_val_slens) {
  const char* new_str = ifcp->variant_strs[variant_uidx];
  if (!new_str) {
    return;
  }
  char* write_iter = *write_iter_ptr;
  if ((write_iter == &(info_start[1])) && (info_start[0] == '.')) {
    write_iter = info_start;
  } else if (ifcp->replaced_key_ct) {
    char* info_end = write_iter;
    char* read_iter = info_start;
    write_iter = info_start;
    while (1) {
      char* entry_end = AdvToDelimOrEnd(read_iter, info_end, ';');
      char* key_end = AdvToDelimOrEnd(read_iter, entry_end, '=');
      const uint32_t key_idx = InfoFromColsKeyIdx(ifcp, read_iter, key_end - read_iter);
      if ((key_idx == UINT32_MAX) || (!IsSet(ifcp->replaced_keys, key_idx))) {
        const uint32_t entry_slen = entry_end - read_iter;
        if (write_iter != read_iter) {
          memmove(write_iter, read_iter, entry_slen);
        }
        write_iter = &(write_iter[entry_slen]);
        *write_iter++ = ';';
      }
      if (entry_end == info_end) {
        break;
      }
      read_iter = &(entry_end[1]);
    }
    if (write_iter != info_start) {
      --write_iter;
    }
  }
  if (!new_str[0]) {
    if (write_iter == info_start) {
      *write_iter++ = '.';
    }
    *write_iter_ptr = write_iter;
    return;
  }
  if (write_iter != info_start) {
    *write_iter++ = ';';
  }
  uint32_t alleles_permuted = 0;
  if (ifcp->ar_key_ct && cur_allele_permute) {
    for (uint32_t aidx = 0; aidx != allele_ct; ++aidx) {
      if (cur_allele_permute[aidx] != aidx) {
        alleles_permuted = 1;
        break;
      }
    }
  }
  if (!alleles_permuted) {
    *write_iter_ptr = strcpya(write_iter, new_str);
    return;
  }
  // Same Number=A/R remapping as PvarInfoPermuteWrite(); value counts were
  // validated at load time.
  const char* new_str_end = &(new_str[strlen(new_str)]);
  const char* entry_iter = new_str;
  while (1) {
    const char* entry_end = AdvToDelimOrEnd(entry_iter, new_str_end, ';');
    const char* key_end = AdvToDelimOrEnd(entry_iter, entry_end, '=');
    const uint32_t key_slen = key_end - entry_iter;
    const int32_t knum = ifcp->key_nums[InfoFromColsKeyIdx(ifcp, entry_iter, key_slen)];
    if ((!IsInfoVtypeARSkip(knum)) || (key_end == entry_end) || strequal_k(key_end, "=.", entry_end - key_end)) {
      write_iter = memcpyax(write_iter, entry_iter, entry_end - entry_iter, ';');
    } else {
      write_iter = memcpyax(write_iter, entry_iter, key_slen, '=');
      const uint32_t aidx_start = knum - kInfoVtypeR;
      if (knum == kInfoVtypeA) {
        info_allele_val_starts[0] = &(g_one_char_strs[92]);  // '.'
        info_allele_val_slens[0] = 1;
      }
      const char* val_iter = &(key_end[1]);
      for (uint32_t read_aidx = aidx_start; read_aidx != allele_ct; ++read_aidx) {
        const char* val_end = AdvToDelimOrEnd(val_iter, entry_end, ',');
        info_allele_val_starts[read_aidx] = val_iter;
        info_allele_val_slens[read_aidx] = val_end - val_iter;
        val_iter = &(val_end[1]);
      }
      for (uint32_t write_aidx = aidx_start; write_aidx != allele_ct; ++write_aidx) {
        const uint32_t read_aidx = cur_allele_permute[write_aidx];
        if (read_aidx == kMissingAlleleCode) {
          break;
        }
        write_iter = memcpyax(write_iter, info_allele_val_starts[read_aidx], info_allele_val_slens[read_aidx], ',');
      }
      write_iter[-1] = ';';
    }
    if (entry_end == new_str_end) {
      break;
    }
    entry_iter = &(entry_end[1]);
  }
  *write_iter_ptr = &(write_iter[-1]);
}

// Sets *num_ptr to the header-declared Number of key, or kInfoVtypeSkip when
// the header does not declare it; in the former case, also returns the
// declared Number and Type strings (Type may be absent).
static BoolErr InfoHeaderKeyNum(const char* xheader, uintptr_t xheader_blen, const char* key, uint32_t key_slen, int32_t* num_ptr, const char** numstr_ptr, uint32_t* num_slen_ptr, const char** typestr_ptr, uint32_t* type_slen_ptr) {
  *num_ptr = kInfoVtypeSkip;
  const char* xheader_end = &(xheader[xheader_blen]);
  for (const char* line_end = xheader; line_end != xheader_end; ) {
    const char* xheader_iter = line_end;
    line_end = AdvPastDelim(xheader_iter, '\n');
    if (!StrStartsWithUnsafe(xheader_iter, "##INFO=<")) {
      continue;
    }
    xheader_iter = &(xheader_iter[strlen("##INFO=<")]);
    const char* idval;
    uint32_t id_slen;
    if (unlikely(HkvlineIdK(&xheader_iter, &idval, &id_slen))) {
      return 1;
    }
    if ((id_slen != key_slen) || (!memequal(idval, key, key_slen))) {
      continue;
    }
    uint32_t dummy;
    if (HkvlineFindK(xheader_iter, "Number", numstr_ptr, num_slen_ptr) || FillInfoVtypeNum(*numstr_ptr, *num_slen_ptr, &dummy, num_ptr)) {
      return 1;
    }
    if (HkvlineFindK(xheader_iter, "Type", typestr_ptr, type_slen_ptr)) {
      *typestr_ptr = nullptr;
      *type_slen_ptr = 0;
    }
    return 0;
  }
  return 0;
}

// Per-key value-shape tracking, for keys the header doesn't declare.
CONSTI32(kfIfcSeenValue, 1);
CONSTI32(kfIfcNotInt, 2);
CONSTI32(kfIfcNotFloat, 4);
CONSTI32(kfIfcNotSingle, 8);
CONSTI32(kfIfcNotA, 16);
CONSTI32(kfIfcNotR, 32);

// VCF Integer: 32-bit, with the bottom 8 values reserved.
static uint32_t IsVcfInt(const char* str, const char* str_end) {
  const uint32_t is_neg = (*str == '-');
  if (is_neg || (*str == '+')) {
    ++str;
  }
  const uint32_t digit_ct = str_end - str;
  if ((!digit_ct) || (digit_ct > 10)) {
    return 0;
  }
  int64_t val = 0;
  for (; str != str_end; ++str) {
    const uint32_t cur_digit = ctou32(*str) - 48;
    if (cur_digit >= 10) {
      return 0;
    }
    val = val * 10 + cur_digit;
  }
  return (val <= 2147483647) && ((!is_neg) || (val <= 2147483640));
}

// Token types when lexing an --info-from-cols line; imported key k is
// kIfcColFirstKey + k.
CONSTI32(kIfcColId, 0);
CONSTI32(kIfcColChrom, 1);
CONSTI32(kIfcColPos, 2);
CONSTI32(kIfcColRef, 3);
CONSTI32(kIfcColAlt, 4);
CONSTI32(kIfcColFirstKey, 5);

static uint32_t StrequalCounted(const char* nts, const char* buf, uint32_t slen) {
  return (strlen(nts) == slen) && memequal(nts, buf, slen);
}

// Row keys: ID alone; or #CHROM + POS + ID, optionally with REF and/or ALT.
// kfIfcKey* bits are 1 << kIfcCol*.
static inline uint64_t IfcHashMix(uint64_t hh, uint64_t xx) {
  hh = (hh ^ xx) * 0x9e3779b97f4a7c15LLU;
  return hh ^ (hh >> 29);
}

static uint64_t IfcVariantKeyHash(const char* const* cur_alleles, const char* variant_id, uint32_t allele_ct, uint32_t chr_code, uint32_t bp, uint32_t key_cols) {
  uint64_t hh = Hash64(variant_id, strlen(variant_id));
  if (key_cols & (1 << kIfcColChrom)) {
    hh = IfcHashMix(hh, (S_CAST(uint64_t, chr_code) << 32) | bp);
  }
  if (key_cols & (1 << kIfcColRef)) {
    hh = IfcHashMix(hh, Hash64(cur_alleles[0], strlen(cur_alleles[0])));
  }
  if (key_cols & (1 << kIfcColAlt)) {
    for (uint32_t aidx = 1; aidx != allele_ct; ++aidx) {
      hh = IfcHashMix(hh, Hash64(cur_alleles[aidx], strlen(cur_alleles[aidx])));
    }
  }
  return hh;
}

// Must agree with IfcVariantKeyHash().
static uint64_t IfcRowKeyHash(const char* const* token_ptrs, const uint32_t* token_slens, uint32_t chr_code, uint32_t bp, uint32_t key_cols) {
  uint64_t hh = Hash64(token_ptrs[kIfcColId], token_slens[kIfcColId]);
  if (key_cols & (1 << kIfcColChrom)) {
    hh = IfcHashMix(hh, (S_CAST(uint64_t, chr_code) << 32) | bp);
  }
  if (key_cols & (1 << kIfcColRef)) {
    hh = IfcHashMix(hh, Hash64(token_ptrs[kIfcColRef], token_slens[kIfcColRef]));
  }
  if (key_cols & (1 << kIfcColAlt)) {
    const char* alt_iter = token_ptrs[kIfcColAlt];
    const char* alt_end = &(alt_iter[token_slens[kIfcColAlt]]);
    while (1) {
      const char* cur_alt_end = AdvToDelimOrEnd(alt_iter, alt_end, ',');
      hh = IfcHashMix(hh, Hash64(alt_iter, cur_alt_end - alt_iter));
      if (cur_alt_end == alt_end) {
        break;
      }
      alt_iter = &(cur_alt_end[1]);
    }
  }
  return hh;
}

static const char* const* IfcVariantAlleles(const uintptr_t* allele_idx_offsets, const char* const* allele_storage, uint32_t variant_uidx, uint32_t* allele_ct_ptr) {
  uintptr_t allele_idx_offset_base = variant_uidx * 2;
  *allele_ct_ptr = 2;
  if (allele_idx_offsets) {
    allele_idx_offset_base = allele_idx_offsets[variant_uidx];
    *allele_ct_ptr = allele_idx_offsets[variant_uidx + 1] - allele_idx_offset_base;
  }
  return &(allele_storage[allele_idx_offset_base]);
}

static uint32_t IfcVariantKeysEqual(const ChrInfo* cip, const uint32_t* variant_bps, const char* const* variant_ids, const uintptr_t* allele_idx_offsets, const char* const* allele_storage, uint32_t variant_uidx1, uint32_t variant_uidx2, uint32_t key_cols) {
  if (!strequal_overread(variant_ids[variant_uidx1], variant_ids[variant_uidx2])) {
    return 0;
  }
  if (key_cols & (1 << kIfcColChrom)) {
    if ((variant_bps[variant_uidx1] != variant_bps[variant_uidx2]) || (GetVariantChr(cip, variant_uidx1) != GetVariantChr(cip, variant_uidx2))) {
      return 0;
    }
  }
  if (key_cols & ((1 << kIfcColRef) | (1 << kIfcColAlt))) {
    uint32_t allele_ct1;
    uint32_t allele_ct2;
    const char* const* alleles1 = IfcVariantAlleles(allele_idx_offsets, allele_storage, variant_uidx1, &allele_ct1);
    const char* const* alleles2 = IfcVariantAlleles(allele_idx_offsets, allele_storage, variant_uidx2, &allele_ct2);
    if ((key_cols & (1 << kIfcColRef)) && (!strequal_overread(alleles1[0], alleles2[0]))) {
      return 0;
    }
    if (key_cols & (1 << kIfcColAlt)) {
      if (allele_ct1 != allele_ct2) {
        return 0;
      }
      for (uint32_t aidx = 1; aidx != allele_ct1; ++aidx) {
        if (!strequal_overread(alleles1[aidx], alleles2[aidx])) {
          return 0;
        }
      }
    }
  }
  return 1;
}

static uint32_t IfcRowMatchesVariant(const ChrInfo* cip, const uint32_t* variant_bps, const char* const* variant_ids, const char* const* cur_alleles, const char* const* token_ptrs, const uint32_t* token_slens, uint32_t variant_uidx, uint32_t allele_ct, uint32_t chr_code, uint32_t bp, uint32_t key_cols) {
  if (!StrequalCounted(variant_ids[variant_uidx], token_ptrs[kIfcColId], token_slens[kIfcColId])) {
    return 0;
  }
  if (key_cols & (1 << kIfcColChrom)) {
    if ((variant_bps[variant_uidx] != bp) || (GetVariantChr(cip, variant_uidx) != chr_code)) {
      return 0;
    }
  }
  if ((key_cols & (1 << kIfcColRef)) && (!StrequalCounted(cur_alleles[0], token_ptrs[kIfcColRef], token_slens[kIfcColRef]))) {
    return 0;
  }
  if (key_cols & (1 << kIfcColAlt)) {
    const char* alt_iter = token_ptrs[kIfcColAlt];
    const char* alt_end = &(alt_iter[token_slens[kIfcColAlt]]);
    for (uint32_t aidx = 1; ; ++aidx) {
      const char* cur_alt_end = AdvToDelimOrEnd(alt_iter, alt_end, ',');
      if ((aidx == allele_ct) || (!StrequalCounted(cur_alleles[aidx], alt_iter, cur_alt_end - alt_iter))) {
        return 0;
      }
      if (cur_alt_end == alt_end) {
        return (aidx + 1 == allele_ct);
      }
      alt_iter = &(cur_alt_end[1]);
    }
  }
  return 1;
}

// Hash table entries are (high 32 bits of hash) << 32 | variant_uidx, with
// bit 31 set when multiple loaded variants share the key (only the first
// copy to be inserted is in the table).  That's only an error if a row
// references the key, as with other plink2 ID lookups.  UINT64_MAX = empty.
static const uint64_t kIfcHtableDupBit = 0x80000000LLU;

typedef struct IfcHtableCtxStruct {
  const uintptr_t* variant_include;
  const ChrInfo* cip;
  const uint32_t* variant_bps;
  const char* const* variant_ids;
  const uintptr_t* allele_idx_offsets;
  const char* const* allele_storage;
  const uint32_t* variant_uidx_starts;
  uintptr_t key_htable_size;
  uint32_t variant_ct;
  uint32_t key_cols;

  uint64_t* key_htable;
} IfcHtableCtx;

static void IfcHtableFillMain(uint32_t tidx, uint32_t thread_ct, IfcHtableCtx* ctx) {
  const uint32_t variant_ct = ctx->variant_ct;
  const uint32_t variant_idx_start = (variant_ct * S_CAST(uint64_t, tidx)) / thread_ct;
  const uint32_t variant_idx_end = (variant_ct * (S_CAST(uint64_t, tidx) + 1)) / thread_ct;
  if (variant_idx_start == variant_idx_end) {
    return;
  }
  const uintptr_t* variant_include = ctx->variant_include;
  const ChrInfo* cip = ctx->cip;
  const uint32_t* variant_bps = ctx->variant_bps;
  const char* const* variant_ids = ctx->variant_ids;
  const uintptr_t* allele_idx_offsets = ctx->allele_idx_offsets;
  const char* const* allele_storage = ctx->allele_storage;
  const uintptr_t key_htable_mask = ctx->key_htable_size - 1;
  const uint32_t key_cols = ctx->key_cols;
  uint64_t* key_htable = ctx->key_htable;
  uintptr_t variant_uidx_base;
  uintptr_t cur_bits;
  BitIter1Start(variant_include, ctx->variant_uidx_starts[tidx], &variant_uidx_base, &cur_bits);
  uint32_t chr_fo_idx = GetVariantChrFoIdx(cip, ctx->variant_uidx_starts[tidx]);
  uint32_t chr_end = cip->chr_fo_vidx_start[chr_fo_idx + 1];
  uint32_t chr_code = cip->chr_file_order[chr_fo_idx];
  for (uint32_t variant_idx = variant_idx_start; variant_idx != variant_idx_end; ++variant_idx) {
    const uint32_t variant_uidx = BitIter1(variant_include, &variant_uidx_base, &cur_bits);
    if (variant_uidx >= chr_end) {
      do {
        ++chr_fo_idx;
        chr_end = cip->chr_fo_vidx_start[chr_fo_idx + 1];
      } while (variant_uidx >= chr_end);
      chr_code = cip->chr_file_order[chr_fo_idx];
    }
    uint32_t allele_ct;
    const char* const* cur_alleles = IfcVariantAlleles(allele_idx_offsets, allele_storage, variant_uidx, &allele_ct);
    const uint64_t hh = IfcVariantKeyHash(cur_alleles, variant_ids[variant_uidx], allele_ct, chr_code, variant_bps[variant_uidx], key_cols);
    const uint64_t new_entry = (hh & 0xffffffff00000000LLU) | variant_uidx;
    for (uintptr_t hidx = hh & key_htable_mask; ; hidx = (hidx + 1) & key_htable_mask) {
      // Atomic loads, since a plain 64-bit load can tear in 32-bit builds.
      uint64_t entry = __atomic_load_n(&(key_htable[hidx]), __ATOMIC_ACQUIRE);
      if (entry == UINT64_MAX) {
        if (ATOMIC_COMPARE_EXCHANGE_N_U64(&(key_htable[hidx]), &entry, new_entry, 0, __ATOMIC_ACQ_REL, __ATOMIC_ACQUIRE)) {
          break;
        }
        // entry now holds what another thread inserted.
      }
      if (((entry ^ hh) < (1LLU << 32)) && IfcVariantKeysEqual(cip, variant_bps, variant_ids, allele_idx_offsets, allele_storage, S_CAST(uint32_t, entry & (~kIfcHtableDupBit)), variant_uidx, key_cols)) {
        if (!(entry & kIfcHtableDupBit)) {
          // Only the duplicate bit can change once a slot is filled, so
          // concurrent writers all store the same value.
          __atomic_store_n(&(key_htable[hidx]), entry | kIfcHtableDupBit, __ATOMIC_RELAXED);
        }
        break;
      }
    }
  }
}

THREAD_FUNC_DECL IfcHtableThread(void* raw_arg) {
  ThreadGroupFuncArg* arg = S_CAST(ThreadGroupFuncArg*, raw_arg);
  const uint32_t tidx = arg->tidx;
  IfcHtableCtx* ctx = S_CAST(IfcHtableCtx*, arg->sharedp->context);
  // Main thread is the last fill thread.
  const uint32_t thread_ct = GetThreadCt(arg->sharedp) + 1;
  const uintptr_t key_htable_size = ctx->key_htable_size;
  const uintptr_t fill_start = RoundDownPow2((key_htable_size * S_CAST(uint64_t, tidx)) / thread_ct, kInt64PerCacheline);
  const uintptr_t fill_end = RoundDownPow2((key_htable_size * (S_CAST(uint64_t, tidx) + 1)) / thread_ct, kInt64PerCacheline);
  SetAllU64Arr(fill_end - fill_start, &(ctx->key_htable[fill_start]));
  if (THREAD_BLOCK_FINISH(arg)) {
    THREAD_RETURN;
  }
  IfcHtableFillMain(tidx, thread_ct, ctx);
  THREAD_RETURN;
}

// Errors found by row-processing threads, in the order the checks happen
// within a line.  Codes >= kIfcErrFlagValue are found after the row-key
// repeat check, which the main thread does.
CONSTI32(kIfcErrNone, 0);
CONSTI32(kIfcErrMissingTokens, 1);
CONSTI32(kIfcErrInvalidPos, 2);
CONSTI32(kIfcErrMultiMatch, 3);
CONSTI32(kIfcErrFlagValue, 4);
CONSTI32(kIfcErrBadChar, 5);
CONSTI32(kIfcErrType, 6);
CONSTI32(kIfcErrValueCt, 7);

CONSTI32(kIfcBlockLineCt, 65536);
// Block line buffers only need to hold one ordinary line; a line that doesn't
// fit in an empty block is processed by the main thread instead.
CONSTI32(kIfcMaxBlockBytes, 1 << 25);

// Blocks are split into up to kIfcBlockChunkCt equal-size chunks, which
// threads claim one at a time (the cores may run at different speeds).
CONSTI32(kIfcBlockChunkCt, 64);
CONSTI32(kIfcErrRepeatedKey, 8);

typedef struct IfcRowCtxStruct {
  const ChrInfo* cip;
  const uint32_t* variant_bps;
  const char* const* variant_ids;
  const uintptr_t* allele_idx_offsets;
  const char* const* allele_storage;
  const uint64_t* key_htable;
  uintptr_t key_htable_mask;
  uint32_t key_cols;
  const uint32_t* col_types;
  const uint32_t* col_skips;
  uint32_t relevant_col_ct;
  uint32_t type_ct;
  const char* const* keys;
  const uint32_t* key_slens;
  const int32_t* key_nums;
  const uint32_t* key_types;
  uint32_t key_ct;
  uintptr_t key_slen_sum;

  // Double-buffered blocks: the main thread fills one while the workers
  // process the other.  Each line's composed string is written to
  // scratch_bufs[] at a position bounded by (line offset) +
  // (line idx) * key_slen_sum, and copied to its final location while the
  // workers process the next block.  (The main thread refills line_offsets[]
  // during the copy, so that step only uses the per-chunk arrays.)
  char* line_bufs[2];
  uint32_t* line_offsets[2];
  char* scratch_bufs[2];
  uint32_t* match_uidxs[2];
  uint32_t* str_slens[2];
  const char** chunk_scratch_starts[2];
  uintptr_t* chunk_bytes_needed[2];
  char** chunk_dests[2];
  uint32_t line_cts[2];
  uint32_t chunk_line_cts[2];
  uint32_t cur_parity;
  uint32_t copy_pending;
  uint32_t next_compose_chunk;
  uint32_t next_copy_chunk;

  // Per chunk of the current block.  err_lines[] entries are block line
  // indexes, UINT32_MAX if none.
  uint32_t* err_lines;
  uint32_t* err_codes;
  uint32_t* err_key_idxs;
  uint32_t* err_chars;

  // per-thread, plus one more slot for the main thread
  const char** token_ptrs;
  uint32_t* token_slens;
  uint32_t* key_seen_flags;
  uint32_t* max_slens;

  const char** variant_strs;
} IfcRowCtx;

// Composes the INFO string for one matched row at *write_iter_ptr.  Returns
// an error code (and sets *err_key_idx_ptr/*err_char_ptr) on bad input.
static uint32_t IfcComposeLine(const IfcRowCtx* ctx, const char* const* token_ptrs, const uint32_t* token_slens, uint32_t allele_ct, char** write_iter_ptr, uint32_t* key_seen_flags, uint32_t* err_key_idx_ptr, uint32_t* err_char_ptr) {
  const char* const* keys = ctx->keys;
  const uint32_t* key_slens = ctx->key_slens;
  const int32_t* key_nums = ctx->key_nums;
  const uint32_t* key_types = ctx->key_types;
  const uint32_t key_ct = ctx->key_ct;
  char* write_iter = *write_iter_ptr;
  for (uint32_t key_idx = 0; key_idx != key_ct; ++key_idx) {
    const char* val = token_ptrs[kIfcColFirstKey + key_idx];
    const uint32_t val_slen = token_slens[kIfcColFirstKey + key_idx];
    if (strequal_k(val, "NA", val_slen) || strequal_k(val, ".", val_slen)) {
      continue;
    }
    const int32_t knum = key_nums[key_idx];
    const uint32_t key_type = key_types[key_idx];
    *err_key_idx_ptr = key_idx;
    if (!knum) {
      // Flag
      if (val_slen == 1) {
        if (val[0] == '0') {
          continue;
        }
        if (val[0] == '1') {
          write_iter = memcpyax(write_iter, keys[key_idx], key_slens[key_idx], ';');
          continue;
        }
      }
      return kIfcErrFlagValue;
    }
    write_iter = memcpyax(write_iter, keys[key_idx], key_slens[key_idx], '=');
    const char* val_end = &(val[val_slen]);
    uint32_t elem_ct = 0;
    uint32_t seen_flags = kfIfcSeenValue;
    for (const char* elem_iter = val; ; ) {
      const char* elem_end = AdvToDelimOrEnd(elem_iter, val_end, ',');
      const uint32_t elem_slen = elem_end - elem_iter;
      ++elem_ct;
      if (strequal_k(elem_iter, "NA", elem_slen)) {
        *write_iter++ = '.';
      } else {
        for (uint32_t pos = 0; pos != elem_slen; ++pos) {
          const char cc = elem_iter[pos];
          if (unlikely((cc == ';') || (cc == '='))) {
            *err_char_ptr = ctou32(cc);
            return kIfcErrBadChar;
          }
        }
        write_iter = memcpya(write_iter, elem_iter, elem_slen);
        if ((key_type != kIfcTypeString) && (!strequal_k(elem_iter, ".", elem_slen))) {
          if (!IsVcfInt(elem_iter, elem_end)) {
            seen_flags |= kfIfcNotInt;
            double dxx;
            if (ScanadvDouble(elem_iter, &dxx) != elem_end) {
              seen_flags |= kfIfcNotFloat;
            }
          }
          if (unlikely(((key_type == kIfcTypeInteger) && (seen_flags & kfIfcNotInt)) ||
                       ((key_type == kIfcTypeFloat) && (seen_flags & kfIfcNotFloat)) ||
                       ((key_type == kIfcTypeCharacter) && (elem_slen != 1)))) {
            return kIfcErrType;
          }
        }
      }
      *write_iter++ = ',';
      if (elem_end == val_end) {
        break;
      }
      elem_iter = &(elem_end[1]);
    }
    write_iter[-1] = ';';
    if (elem_ct != 1) {
      seen_flags |= kfIfcNotSingle;
    }
    if (elem_ct + 1 != allele_ct) {
      seen_flags |= kfIfcNotA;
    }
    if (elem_ct != allele_ct) {
      seen_flags |= kfIfcNotR;
    }
    if (unlikely(((knum == kInfoVtypeA) && (seen_flags & kfIfcNotA)) || ((knum == kInfoVtypeR) && (seen_flags & kfIfcNotR)) || ((knum > 0) && (S_CAST(uint32_t, knum) != elem_ct)))) {
      return kIfcErrValueCt;
    }
    key_seen_flags[key_idx] |= seen_flags;
  }
  *write_iter_ptr = write_iter;
  return kIfcErrNone;
}

static inline uintptr_t IfcScratchOffset(const uint32_t* line_offsets, uint32_t line_idx, uintptr_t key_slen_sum) {
  return line_offsets[line_idx] + S_CAST(uintptr_t, line_idx) * key_slen_sum;
}

static void IfcCopyChunkStrs(uint32_t parity, uint32_t chunk_idx, IfcRowCtx* ctx) {
  const uint32_t chunk_line_ct = ctx->chunk_line_cts[parity];
  const uint32_t line_idx_start = chunk_idx * chunk_line_ct;
  const uint32_t line_idx_end = MINV(line_idx_start + chunk_line_ct, ctx->line_cts[parity]);
  const uint32_t* match_uidxs = ctx->match_uidxs[parity];
  const uint32_t* str_slens = ctx->str_slens[parity];
  const char** variant_strs = ctx->variant_strs;
  const char* read_iter = ctx->chunk_scratch_starts[parity][chunk_idx];
  char* write_iter = ctx->chunk_dests[parity][chunk_idx];
  for (uint32_t line_idx = line_idx_start; line_idx != line_idx_end; ++line_idx) {
    const uint32_t variant_uidx = match_uidxs[line_idx];
    if (variant_uidx == UINT32_MAX) {
      continue;
    }
    const uint32_t slen = str_slens[line_idx];
    memcpyx(write_iter, read_iter, slen, '\0');
    variant_strs[variant_uidx] = write_iter;
    write_iter = &(write_iter[slen + 1]);
    read_iter = &(read_iter[slen]);
  }
}

// Matches one row and, if it matches a loaded variant, composes its INFO
// string at *write_iter_ptr (without a trailing ';').  *variant_uidx_ptr is
// UINT32_MAX when there's no match.  Returns an error code on bad input.
static uint32_t IfcProcessLine(const IfcRowCtx* ctx, const char* line_start, const char** token_ptrs, uint32_t* token_slens, uint32_t* key_seen_flags, char** write_iter_ptr, uint32_t* variant_uidx_ptr, uint32_t* err_key_idx_ptr, uint32_t* err_char_ptr) {
  *variant_uidx_ptr = UINT32_MAX;
  if (!TokenLexK0(line_start, ctx->col_types, ctx->col_skips, ctx->relevant_col_ct, token_ptrs, token_slens)) {
    return kIfcErrMissingTokens;
  }
  const ChrInfo* cip = ctx->cip;
  const uint32_t key_cols = ctx->key_cols;
  uint32_t chr_code = 0;
  uint32_t bp = 0;
  if (key_cols & (1 << kIfcColChrom)) {
    if (unlikely(ScanUintDefcap(token_ptrs[kIfcColPos], &bp))) {
      return kIfcErrInvalidPos;
    }
    // An unrecognized or unloaded chromosome just fails to match.
    chr_code = GetChrCodeCounted(cip, token_slens[kIfcColChrom], K_CAST(char*, token_ptrs[kIfcColChrom]));
  }
  const uint64_t hh = IfcRowKeyHash(token_ptrs, token_slens, chr_code, bp, key_cols);
  const uint64_t* key_htable = ctx->key_htable;
  const uintptr_t key_htable_mask = ctx->key_htable_mask;
  for (uintptr_t hidx = hh & key_htable_mask; ; hidx = (hidx + 1) & key_htable_mask) {
    const uint64_t entry = key_htable[hidx];
    if (entry == UINT64_MAX) {
      return kIfcErrNone;
    }
    if ((entry ^ hh) < (1LLU << 32)) {
      const uint32_t cand_uidx = S_CAST(uint32_t, entry & (~kIfcHtableDupBit));
      uint32_t allele_ct;
      const char* const* cur_alleles = IfcVariantAlleles(ctx->allele_idx_offsets, ctx->allele_storage, cand_uidx, &allele_ct);
      if (IfcRowMatchesVariant(cip, ctx->variant_bps, ctx->variant_ids, cur_alleles, token_ptrs, token_slens, cand_uidx, allele_ct, chr_code, bp, key_cols)) {
        *variant_uidx_ptr = cand_uidx;
        if (unlikely(entry & kIfcHtableDupBit)) {
          return kIfcErrMultiMatch;
        }
        char* str_start = *write_iter_ptr;
        const uint32_t err_code = IfcComposeLine(ctx, token_ptrs, token_slens, allele_ct, write_iter_ptr, key_seen_flags, err_key_idx_ptr, err_char_ptr);
        if ((!err_code) && (*write_iter_ptr != str_start)) {
          *write_iter_ptr -= 1;  // trailing ';'
        }
        return err_code;
      }
    }
  }
}

static PglErr IfcErrPrint(const IfcRowCtx* ctx, const char* fname, uintptr_t line_idx, uint32_t err_code, uint32_t variant_uidx, uint32_t err_key_idx, uint32_t err_char) {
  const char* err_key = ctx->keys[err_key_idx];
  PglErr reterr = kPglRetMalformedInput;
  switch (err_code) {
  case kIfcErrMissingTokens:
    snprintf(g_logbuf, kLogbufSize, "Error: Line %" PRIuPTR " of %s has fewer tokens than expected.\n", line_idx, fname);
    break;
  case kIfcErrInvalidPos:
    snprintf(g_logbuf, kLogbufSize, "Error: Invalid POS on line %" PRIuPTR " of %s.\n", line_idx, fname);
    break;
  case kIfcErrMultiMatch:
    if (ctx->key_cols) {
      snprintf(g_logbuf, kLogbufSize, "Error: Line %" PRIuPTR " of %s matches multiple loaded variants (ID '%s' at position %u).\n", line_idx, fname, ctx->variant_ids[variant_uidx], ctx->variant_bps[variant_uidx]);
    } else {
      snprintf(g_logbuf, kLogbufSize, "Error: Line %" PRIuPTR " of %s matches multiple loaded variants (ID '%s'). (Add #CHROM and POS columns, and optionally REF/ALT, to distinguish them.)\n", line_idx, fname, ctx->variant_ids[variant_uidx]);
    }
    reterr = kPglRetInconsistentInput;
    break;
  case kIfcErrFlagValue:
    snprintf(g_logbuf, kLogbufSize, "Error: Line %" PRIuPTR " of %s has an invalid value for Flag INFO key '%s' (0, 1, or NA expected).\n", line_idx, fname, err_key);
    break;
  case kIfcErrBadChar:
    snprintf(g_logbuf, kLogbufSize, "Error: Line %" PRIuPTR " of %s has a value containing '%c', which INFO values cannot contain.\n", line_idx, fname, S_CAST(char, err_char));
    break;
  case kIfcErrType:
    snprintf(g_logbuf, kLogbufSize, "Error: Line %" PRIuPTR " of %s has a value that isn't a valid %s, for INFO key '%s'.\n", line_idx, fname, kInfoTypeStrs[ctx->key_types[err_key_idx]], err_key);
    break;
  case kIfcErrValueCt:
    snprintf(g_logbuf, kLogbufSize, "Error: Line %" PRIuPTR " of %s has the wrong number of values for INFO key '%s'.\n", line_idx, fname, err_key);
    break;
  default:
    // kIfcErrRepeatedKey
    snprintf(g_logbuf, kLogbufSize, "Error: Line %" PRIuPTR " of %s has the same row key as an earlier line (variant ID '%s').\n", line_idx, fname, ctx->variant_ids[variant_uidx]);
    reterr = kPglRetInconsistentInput;
  }
  WordWrapB(0);
  logerrputsb();
  return reterr;
}

THREAD_FUNC_DECL IfcRowThread(void* raw_arg) {
  ThreadGroupFuncArg* arg = S_CAST(ThreadGroupFuncArg*, raw_arg);
  const uint32_t tidx = arg->tidx;
  IfcRowCtx* ctx = S_CAST(IfcRowCtx*, arg->sharedp->context);
  const uintptr_t key_slen_sum = ctx->key_slen_sum;
  const char** token_ptrs = &(ctx->token_ptrs[tidx * ctx->type_ct]);
  uint32_t* token_slens = &(ctx->token_slens[tidx * ctx->type_ct]);
  uint32_t* key_seen_flags = &(ctx->key_seen_flags[tidx * ctx->key_ct]);
  uint32_t max_slen = 0;
  do {
    const uint32_t parity = ctx->cur_parity;
    if (ctx->copy_pending) {
      const uint32_t prev_parity = 1 - parity;
      const uint32_t prev_chunk_ct = DivUp(ctx->line_cts[prev_parity], ctx->chunk_line_cts[prev_parity]);
      while (1) {
        const uint32_t chunk_idx = __atomic_fetch_add(&ctx->next_copy_chunk, 1, __ATOMIC_RELAXED);
        if (chunk_idx >= prev_chunk_ct) {
          break;
        }
        IfcCopyChunkStrs(prev_parity, chunk_idx, ctx);
      }
    }
    const uint32_t line_ct = ctx->line_cts[parity];
    const uint32_t chunk_line_ct = ctx->chunk_line_cts[parity];
    const uint32_t chunk_ct = DivUp(line_ct, chunk_line_ct);
    const char* line_buf = ctx->line_bufs[parity];
    const uint32_t* line_offsets = ctx->line_offsets[parity];
    uint32_t* match_uidxs = ctx->match_uidxs[parity];
    uint32_t* str_slens = ctx->str_slens[parity];
    while (1) {
      const uint32_t chunk_idx = __atomic_fetch_add(&ctx->next_compose_chunk, 1, __ATOMIC_RELAXED);
      if (chunk_idx >= chunk_ct) {
        break;
      }
      const uint32_t line_idx_start = chunk_idx * chunk_line_ct;
      const uint32_t line_idx_end = MINV(line_idx_start + chunk_line_ct, line_ct);
      char* write_iter = &(ctx->scratch_bufs[parity][IfcScratchOffset(line_offsets, line_idx_start, key_slen_sum)]);
      ctx->chunk_scratch_starts[parity][chunk_idx] = write_iter;
      uintptr_t bytes_needed = 0;
      uint32_t err_line = UINT32_MAX;
      uint32_t err_code = kIfcErrNone;
      uint32_t err_key_idx = 0;
      uint32_t err_char = 0;
      for (uint32_t line_idx = line_idx_start; line_idx != line_idx_end; ++line_idx) {
        char* str_start = write_iter;
        uint32_t variant_uidx;
        err_code = IfcProcessLine(ctx, &(line_buf[line_offsets[line_idx]]), token_ptrs, token_slens, key_seen_flags, &write_iter, &variant_uidx, &err_key_idx, &err_char);
        match_uidxs[line_idx] = variant_uidx;
        if (unlikely(err_code)) {
          err_line = line_idx;
          break;
        }
        if (variant_uidx == UINT32_MAX) {
          continue;
        }
        const uint32_t slen = write_iter - str_start;
        str_slens[line_idx] = slen;
        bytes_needed += slen + 1;
        if (slen > max_slen) {
          max_slen = slen;
        }
      }
      ctx->chunk_bytes_needed[parity][chunk_idx] = bytes_needed;
      ctx->err_lines[chunk_idx] = err_line;
      ctx->err_codes[chunk_idx] = err_code;
      ctx->err_key_idxs[chunk_idx] = err_key_idx;
      ctx->err_chars[chunk_idx] = err_char;
    }
    ctx->max_slens[tidx] = max_slen;
  } while (!THREAD_BLOCK_FINISH(arg));
  THREAD_RETURN;
}

PglErr LoadInfoFromCols(const InfoFromColsParams* ifc_params_ptr, const uintptr_t* variant_include, const ChrInfo* cip, const uint32_t* variant_bps, const char* const* variant_ids, const uintptr_t* allele_idx_offsets, const char* const* allele_storage, const char* xheader, uintptr_t xheader_blen, uint32_t raw_variant_ct, uint32_t variant_ct, uint32_t max_thread_ct, InfoFromCols* ifcp, char** new_xheader_ptr, uintptr_t* new_xheader_blen_ptr) {
  unsigned char* bigstack_mark = g_bigstack_base;
  unsigned char* bigstack_end_mark = g_bigstack_end;
  const char* fname = ifc_params_ptr->fname;
  uintptr_t line_idx = 0;
  PglErr reterr = kPglRetSuccess;
  TextStream txs;
  PreinitTextStream(&txs);
  ThreadGroup tg;
  PreinitThreads(&tg);
  {
    uintptr_t* already_seen;
    const char** variant_strs;
    if (unlikely(bigstack_calloc_w(BitCtToWordCt(raw_variant_ct), &already_seen) ||
                 bigstack_end_calloc_kcp(raw_variant_ct, &variant_strs))) {
      goto LoadInfoFromCols_ret_NOMEM;
    }
    // Imported values are stored off the end of bigstack, so don't let the
    // text stream take most of the workspace.
    reterr = SizeAndInitTextStream(fname, bigstack_left() / 4, MAXV(max_thread_ct - 1, 1), &txs);
    if (unlikely(reterr)) {
      goto LoadInfoFromCols_ret_TSTREAM_FAIL;
    }
    char* line_start;
    do {
      ++line_idx;
      line_start = TextGet(&txs);
      if (unlikely(!line_start)) {
        if (TextStreamErrcode2(&txs, &reterr)) {
          goto LoadInfoFromCols_ret_TSTREAM_FAIL;
        }
        snprintf(g_logbuf, kLogbufSize, "Error: %s has no header line.\n", fname);
        goto LoadInfoFromCols_ret_MALFORMED_INPUT_WW;
      }
    } while (StrStartsWithUnsafe(line_start, "##"));

    // Header line.  A leading '#' belongs to the first column name.
    char* header_iter = line_start;
    if (*header_iter == '#') {
      ++header_iter;
    }
    uint32_t col_ct = 0;
    for (char* col_iter = header_iter; ; ) {
      ++col_ct;
      col_iter = FirstNonTspace(CurTokenEnd(col_iter));
      if (IsEolnKns(*col_iter)) {
        break;
      }
    }
    const char** col_names;
    uint32_t* col_slens;
    uint32_t* col_to_type;
    if (unlikely(bigstack_alloc_kcp(col_ct, &col_names) ||
                 bigstack_alloc_u32(col_ct, &col_slens) ||
                 bigstack_alloc_u32(col_ct, &col_to_type))) {
      goto LoadInfoFromCols_ret_NOMEM;
    }
    SetAllU32Arr(col_ct, col_to_type);
    {
      char* col_iter = header_iter;
      for (uint32_t col_idx = 0; col_idx != col_ct; ++col_idx) {
        char* token_end = CurTokenEnd(col_iter);
        col_names[col_idx] = col_iter;
        col_slens[col_idx] = token_end - col_iter;
        col_iter = FirstNonTspace(token_end);
      }
    }
    uint32_t special_cols_present = 0;  // bit i set = column type i present
    for (uint32_t col_idx = 0; col_idx != col_ct; ++col_idx) {
      const char* col_name = col_names[col_idx];
      const uint32_t col_slen = col_slens[col_idx];
      uint32_t col_type = UINT32_MAX;
      if (strequal_k(col_name, "ID", col_slen)) {
        col_type = kIfcColId;
      } else if (strequal_k(col_name, "CHROM", col_slen)) {
        col_type = kIfcColChrom;
      } else if (strequal_k(col_name, "POS", col_slen)) {
        col_type = kIfcColPos;
      } else if (strequal_k(col_name, "REF", col_slen)) {
        col_type = kIfcColRef;
      } else if (strequal_k(col_name, "ALT", col_slen)) {
        col_type = kIfcColAlt;
      } else if (strequal_k(col_name, "PROVISIONAL_REF?", col_slen)) {
        col_type = kIfcColFirstKey;  // never imported by default
      }
      if (col_type < kIfcColFirstKey) {
        if (unlikely(special_cols_present & (1 << col_type))) {
          snprintf(g_logbuf, kLogbufSize, "Error: Duplicate %s column in %s.\n", col_name, fname);
          goto LoadInfoFromCols_ret_MALFORMED_INPUT_WW;
        }
        special_cols_present |= 1 << col_type;
        col_to_type[col_idx] = col_type;
      } else if (col_type == kIfcColFirstKey) {
        // mark as reserved without assigning a key
        col_to_type[col_idx] = UINT32_MAXM1;
      }
    }
    if (unlikely(!(special_cols_present & (1 << kIfcColId)))) {
      snprintf(g_logbuf, kLogbufSize, "Error: No ID column in %s.\n", fname);
      goto LoadInfoFromCols_ret_MALFORMED_INPUT_WW;
    }
    {
      // Row keys are #CHROM + POS + ID (+ REF/ALT) when both #CHROM and POS
      // are present, and ID alone otherwise (e.g. default --freq output),
      // with any other variant-matching columns ignored.
      const uint32_t chrom_pos_mask = (1 << kIfcColChrom) | (1 << kIfcColPos);
      const uint32_t ignorable_mask = chrom_pos_mask | (1 << kIfcColRef) | (1 << kIfcColAlt);
      const uint32_t id_only = ifc_params_ptr->id_only;
      if ((id_only || ((special_cols_present & chrom_pos_mask) != chrom_pos_mask)) && (special_cols_present & ignorable_mask)) {
        for (uint32_t col_idx = 0; col_idx != col_ct; ++col_idx) {
          const uint32_t col_type = col_to_type[col_idx];
          if ((col_type < kIfcColFirstKey) && (col_type != kIfcColId)) {
            col_to_type[col_idx] = UINT32_MAXM1;
          }
        }
        special_cols_present &= ~ignorable_mask;
        if (!id_only) {
          logprintfww("--info-from-cols: %s doesn't have both #CHROM and POS columns, so rows are matched by ID alone.\n", fname);
        }
      }
    }

    // Imported columns.  Key and column-name strings are copied to the end of
    // bigstack, since the header line won't survive the next TextGet().
    uint32_t key_ct = 0;
    const char* colspecs_iter = ifc_params_ptr->colspecs_flattened;
    if (colspecs_iter) {
      for (const char* iter = colspecs_iter; *iter; ) {
        for (uint32_t uii = 0; uii != 4; ++uii) {
          iter = &(strnul(iter)[1]);
        }
        ++key_ct;
      }
    } else {
      for (uint32_t col_idx = 0; col_idx != col_ct; ++col_idx) {
        key_ct += (col_to_type[col_idx] == UINT32_MAX);
      }
    }
    if (unlikely(!key_ct)) {
      snprintf(g_logbuf, kLogbufSize, "Error: No columns to import from %s.\n", fname);
      goto LoadInfoFromCols_ret_INCONSISTENT_INPUT_WW;
    }
    const char** keys;
    const char** key_col_names;
    uint32_t* key_slens;
    int32_t* key_nums;
    // Number strings for new keys' header lines; nullptr = infer.
    const char** key_numstrs;
    uint32_t* key_types;
    uint32_t* key_seen_flags;
    uintptr_t* replaced_keys;
    if (unlikely(bigstack_end_alloc_kcp(key_ct, &keys) ||
                 bigstack_end_alloc_kcp(key_ct, &key_col_names) ||
                 bigstack_end_alloc_u32(key_ct, &key_slens) ||
                 bigstack_end_alloc_i32(key_ct, &key_nums) ||
                 bigstack_end_calloc_kcp(key_ct, &key_numstrs) ||
                 bigstack_end_calloc_u32(key_ct, &key_types) ||
                 bigstack_end_calloc_u32(key_ct, &key_seen_flags) ||
                 bigstack_end_calloc_w(BitCtToWordCt(key_ct), &replaced_keys))) {
      goto LoadInfoFromCols_ret_NOMEM;
    }
    {
      uint32_t col_idx = 0;
      for (uint32_t key_idx = 0; key_idx != key_ct; ++key_idx) {
        const char* col_name;
        uint32_t col_slen;
        const char* key;
        uint32_t key_slen;
        const char* spec_numstr = "";
        const char* spec_typestr = "";
        if (colspecs_iter) {
          col_name = colspecs_iter;
          col_slen = strlen(col_name);
          key = &(colspecs_iter[col_slen + 1]);
          key_slen = strlen(key);
          spec_numstr = &(key[key_slen + 1]);
          spec_typestr = &(strnul(spec_numstr)[1]);
          colspecs_iter = &(strnul(spec_typestr)[1]);
          uint32_t found_col_idx = UINT32_MAX;
          for (uint32_t cur_col_idx = 0; cur_col_idx != col_ct; ++cur_col_idx) {
            if ((col_slens[cur_col_idx] == col_slen) && memequal(col_names[cur_col_idx], col_name, col_slen)) {
              if (unlikely(found_col_idx != UINT32_MAX)) {
                snprintf(g_logbuf, kLogbufSize, "Error: Column name '%s' appears multiple times in %s.\n", col_name, fname);
                goto LoadInfoFromCols_ret_MALFORMED_INPUT_WW;
              }
              found_col_idx = cur_col_idx;
            }
          }
          if (unlikely(found_col_idx == UINT32_MAX)) {
            snprintf(g_logbuf, kLogbufSize, "Error: No column named '%s' in %s.\n", col_name, fname);
            goto LoadInfoFromCols_ret_INCONSISTENT_INPUT_WW;
          }
          const uint32_t prev_col_type = col_to_type[found_col_idx];
          if (unlikely(prev_col_type != UINT32_MAX)) {
            if ((prev_col_type >= kIfcColFirstKey) && (prev_col_type != UINT32_MAXM1)) {
              snprintf(g_logbuf, kLogbufSize, "Error: Column '%s' is named more than once in --info-from-cols.\n", col_name);
            } else {
              snprintf(g_logbuf, kLogbufSize, "Error: --info-from-cols cannot import the %s column.\n", col_name);
            }
            goto LoadInfoFromCols_ret_INCONSISTENT_INPUT_WW;
          }
          col_to_type[found_col_idx] = kIfcColFirstKey + key_idx;
        } else {
          while (col_to_type[col_idx] != UINT32_MAX) {
            ++col_idx;
          }
          col_name = col_names[col_idx];
          col_slen = col_slens[col_idx];
          key = col_name;
          key_slen = col_slen;
          col_to_type[col_idx] = kIfcColFirstKey + key_idx;
          ++col_idx;
        }
        if (unlikely(!IsValidInfoKey(key, key_slen))) {
          char* write_iter = strcpya_k(g_logbuf, "Error: '");
          write_iter = memcpya(write_iter, key, MINV(key_slen, 80));
          strcpy_k(write_iter, "' is not a valid INFO key. (Use --info-from-cols's <column>,ID=<key> syntax to import the column under a different name.)\n");
          goto LoadInfoFromCols_ret_INCONSISTENT_INPUT_WW;
        }
        if (unlikely(strequal_k(key, "PR", key_slen))) {
          logerrputs("Error: --info-from-cols cannot write INFO/PR, since " PROG_NAME_STR " reserves it for the\nprovisional-reference flag.\n");
          goto LoadInfoFromCols_ret_INCONSISTENT_INPUT;
        }
        char* key_copy;
        char* col_name_copy;
        if (unlikely(bigstack_end_alloc_c(key_slen + 1, &key_copy) ||
                     bigstack_end_alloc_c(col_slen + 1, &col_name_copy))) {
          goto LoadInfoFromCols_ret_NOMEM;
        }
        memcpyx(key_copy, key, key_slen, '\0');
        memcpyx(col_name_copy, col_name, col_slen, '\0');
        for (uint32_t prev_key_idx = 0; prev_key_idx != key_idx; ++prev_key_idx) {
          if (unlikely((key_slens[prev_key_idx] == key_slen) && memequal(keys[prev_key_idx], key_copy, key_slen))) {
            snprintf(g_logbuf, kLogbufSize, "Error: INFO key '%s' would be imported more than once.\n", key_copy);
            goto LoadInfoFromCols_ret_INCONSISTENT_INPUT_WW;
          }
        }
        keys[key_idx] = key_copy;
        key_col_names[key_idx] = col_name_copy;
        key_slens[key_idx] = key_slen;
        key_nums[key_idx] = kInfoVtypeSkip;
        const char* hdr_numstr = nullptr;
        uint32_t hdr_num_slen = 0;
        const char* hdr_typestr = nullptr;
        uint32_t hdr_type_slen = 0;
        if (xheader) {
          if (unlikely(InfoHeaderKeyNum(xheader, xheader_blen, key_copy, key_slen, &key_nums[key_idx], &hdr_numstr, &hdr_num_slen, &hdr_typestr, &hdr_type_slen))) {
            logerrputs("Error: Malformed ##INFO header line in variant file.\n");
            goto LoadInfoFromCols_ret_MALFORMED_INPUT;
          }
        }
        if (key_nums[key_idx] != kInfoVtypeSkip) {
          // Already declared: the declaration stays, and any Number/Type
          // given on the command line must agree with it.
          SetBit(key_idx, replaced_keys);
          if (unlikely((spec_numstr[0] && ((strlen(spec_numstr) != hdr_num_slen) || (!memequal(spec_numstr, hdr_numstr, hdr_num_slen)))) ||
                       (spec_typestr[0] && ((!hdr_typestr) || (strlen(spec_typestr) != hdr_type_slen) || (!memequal(spec_typestr, hdr_typestr, hdr_type_slen)))))) {
            snprintf(g_logbuf, kLogbufSize, "Error: --info-from-cols Number/Type for INFO key '%s' conflicts with its existing ##INFO header line.\n", key_copy);
            goto LoadInfoFromCols_ret_INCONSISTENT_INPUT_WW;
          }
          // Unrecognized declared types are treated as String.
          key_types[key_idx] = hdr_typestr? InfoTypeCode(hdr_typestr, hdr_type_slen) : kIfcTypeNone;
          if (!key_types[key_idx]) {
            key_types[key_idx] = kIfcTypeString;
          }
        } else {
          if (spec_numstr[0]) {
            uint32_t dummy;
            FillInfoVtypeNum(spec_numstr, strlen(spec_numstr), &dummy, &key_nums[key_idx]);
            key_numstrs[key_idx] = spec_numstr;
          }
          key_types[key_idx] = InfoTypeCode(spec_typestr, strlen(spec_typestr));
        }
      }
    }
    // Lexing plan: relevant columns in file order.
    uint32_t* col_types;
    uint32_t* col_skips;
    const uint32_t type_ct = kIfcColFirstKey + key_ct;
    if (unlikely(bigstack_alloc_u32(col_ct, &col_types) ||
                 bigstack_alloc_u32(col_ct, &col_skips))) {
      goto LoadInfoFromCols_ret_NOMEM;
    }
    uint32_t relevant_col_ct = 0;
    {
      uint32_t prev_col_idx = 0;
      for (uint32_t col_idx = 0; col_idx != col_ct; ++col_idx) {
        const uint32_t col_type = col_to_type[col_idx];
        if (col_type >= type_ct) {
          continue;
        }
        col_types[relevant_col_ct] = col_type;
        col_skips[relevant_col_ct] = col_idx - prev_col_idx;
        prev_col_idx = col_idx;
        ++relevant_col_ct;
      }
    }
    const uint32_t key_cols = special_cols_present & ((1 << kIfcColChrom) | (1 << kIfcColRef) | (1 << kIfcColAlt));

    uintptr_t key_slen_sum = 0;
    for (uint32_t key_idx = 0; key_idx != key_ct; ++key_idx) {
      key_slen_sum += key_slens[key_idx] + 2;
    }
    // Hash table over loaded variants' row keys; see kIfcHtableDupBit.
    uint64_t* key_htable;
    uintptr_t key_htable_size = 2;
    while (key_htable_size < 2 * S_CAST(uintptr_t, variant_ct)) {
      key_htable_size *= 2;
    }
    if (unlikely(bigstack_alloc_u64(key_htable_size, &key_htable))) {
      goto LoadInfoFromCols_ret_NOMEM;
    }
    {
      uint32_t htable_thread_ct = variant_ct / 65536;
      if (!htable_thread_ct) {
        htable_thread_ct = 1;
      } else if (htable_thread_ct > max_thread_ct) {
        htable_thread_ct = max_thread_ct;
      }
      uint32_t* variant_uidx_starts;
      if (unlikely(bigstack_alloc_u32(htable_thread_ct, &variant_uidx_starts))) {
        goto LoadInfoFromCols_ret_NOMEM;
      }
      if (variant_ct) {
        FillU32SubsetStarts(variant_include, htable_thread_ct, 0, variant_ct, variant_uidx_starts);
      }
      IfcHtableCtx hctx;
      hctx.variant_include = variant_include;
      hctx.cip = cip;
      hctx.variant_bps = variant_bps;
      hctx.variant_ids = variant_ids;
      hctx.allele_idx_offsets = allele_idx_offsets;
      hctx.allele_storage = allele_storage;
      hctx.variant_uidx_starts = variant_uidx_starts;
      hctx.key_htable_size = key_htable_size;
      hctx.variant_ct = variant_ct;
      hctx.key_cols = key_cols;
      hctx.key_htable = key_htable;
      if (htable_thread_ct > 1) {
        if (unlikely(SetThreadCt(htable_thread_ct - 1, &tg))) {
          goto LoadInfoFromCols_ret_NOMEM;
        }
        SetThreadFuncAndData(IfcHtableThread, &hctx, &tg);
        if (unlikely(SpawnThreads(&tg))) {
          goto LoadInfoFromCols_ret_THREAD_CREATE_FAIL;
        }
      }
      const uintptr_t fill_start = RoundDownPow2((key_htable_size * S_CAST(uint64_t, htable_thread_ct - 1)) / htable_thread_ct, kInt64PerCacheline);
      SetAllU64Arr(key_htable_size - fill_start, &(key_htable[fill_start]));
      if (htable_thread_ct > 1) {
        JoinThreads(&tg);
        DeclareLastThreadBlock(&tg);
        if (unlikely(SpawnThreads(&tg))) {
          goto LoadInfoFromCols_ret_THREAD_CREATE_FAIL;
        }
      }
      IfcHtableFillMain(htable_thread_ct - 1, htable_thread_ct, &hctx);
      if (htable_thread_ct > 1) {
        JoinThreads(&tg);
      }
      BigstackReset(variant_uidx_starts);
    }

    // Rows: the main thread reads lines into blocks, and worker threads match
    // and compose them.  The main thread then checks for repeated row keys
    // and reports the first error in file order.
    const uint32_t row_thread_ct = MAXV(max_thread_ct, 2) - 1;
    uintptr_t line_buf_cap = RoundDownPow2(bigstack_left() / 64, kCacheline);
    if (line_buf_cap > kIfcMaxBlockBytes) {
      line_buf_cap = kIfcMaxBlockBytes;
    }
    const uintptr_t scratch_cap = line_buf_cap + key_slen_sum;
    IfcRowCtx ctx;
    ctx.cip = cip;
    ctx.variant_bps = variant_bps;
    ctx.variant_ids = variant_ids;
    ctx.allele_idx_offsets = allele_idx_offsets;
    ctx.allele_storage = allele_storage;
    ctx.key_htable = key_htable;
    ctx.key_htable_mask = key_htable_size - 1;
    ctx.key_cols = key_cols;
    ctx.col_types = col_types;
    ctx.col_skips = col_skips;
    ctx.relevant_col_ct = relevant_col_ct;
    ctx.type_ct = type_ct;
    ctx.keys = keys;
    ctx.key_slens = key_slens;
    ctx.key_nums = key_nums;
    ctx.key_types = key_types;
    ctx.key_ct = key_ct;
    ctx.key_slen_sum = key_slen_sum;
    ctx.variant_strs = variant_strs;
    ctx.copy_pending = 0;
    for (uint32_t parity = 0; parity != 2; ++parity) {
      // TokenLexK0() may read a vector past the last line.
      if (unlikely(bigstack_alloc_c(line_buf_cap + kCacheline, &ctx.line_bufs[parity]) ||
                   bigstack_alloc_u32(kIfcBlockLineCt + 1, &ctx.line_offsets[parity]) ||
                   bigstack_alloc_c(scratch_cap, &ctx.scratch_bufs[parity]) ||
                   bigstack_alloc_u32(kIfcBlockLineCt, &ctx.match_uidxs[parity]) ||
                   bigstack_alloc_u32(kIfcBlockLineCt, &ctx.str_slens[parity]) ||
                   bigstack_alloc_kcp(kIfcBlockChunkCt, &ctx.chunk_scratch_starts[parity]) ||
                   bigstack_alloc_w(kIfcBlockChunkCt, &ctx.chunk_bytes_needed[parity]) ||
                   bigstack_alloc_cp(kIfcBlockChunkCt, &ctx.chunk_dests[parity]))) {
        goto LoadInfoFromCols_ret_NOMEM;
      }
      ctx.line_cts[parity] = 0;
      ctx.chunk_line_cts[parity] = 1;
    }
    if (unlikely(bigstack_alloc_kcp((row_thread_ct + 1) * type_ct, &ctx.token_ptrs) ||
                 bigstack_alloc_u32((row_thread_ct + 1) * type_ct, &ctx.token_slens) ||
                 bigstack_calloc_u32((row_thread_ct + 1) * key_ct, &ctx.key_seen_flags) ||
                 bigstack_calloc_u32(row_thread_ct + 1, &ctx.max_slens) ||
                 bigstack_alloc_u32(kIfcBlockChunkCt, &ctx.err_lines) ||
                 bigstack_alloc_u32(kIfcBlockChunkCt, &ctx.err_codes) ||
                 bigstack_alloc_u32(kIfcBlockChunkCt, &ctx.err_key_idxs) ||
                 bigstack_alloc_u32(kIfcBlockChunkCt, &ctx.err_chars))) {
      goto LoadInfoFromCols_ret_NOMEM;
    }
    if (unlikely(SetThreadCt(row_thread_ct, &tg))) {
      goto LoadInfoFromCols_ret_NOMEM;
    }
    SetThreadFuncAndData(IfcRowThread, &ctx, &tg);
    char* alloc_base = R_CAST(char*, g_bigstack_base);
    char* alloc_end = R_CAST(char*, g_bigstack_end);
    uintptr_t miss_ct = 0;
    uint32_t hit_ct = 0;
    uintptr_t block_first_line_idxs[2];
    uintptr_t lines_read = line_idx;
    char* pending_line = nullptr;
    uintptr_t pending_blen = 0;
    uint32_t eof = 0;
    uint32_t threads_running = 0;
    // Slots for lines the main thread processes itself.
    const char** main_token_ptrs = &(ctx.token_ptrs[row_thread_ct * type_ct]);
    uint32_t* main_token_slens = &(ctx.token_slens[row_thread_ct * type_ct]);
    uint32_t* main_key_seen_flags = &(ctx.key_seen_flags[row_thread_ct * key_ct]);
    // parity only advances when a block is handed to the workers.
    for (uint32_t parity = 0; ; ) {
      char* line_buf = ctx.line_bufs[parity];
      uint32_t* line_offsets = ctx.line_offsets[parity];
      uint32_t line_ct = 0;
      uintptr_t line_buf_used = 0;
      // A pending line that doesn't fit in an empty block is processed by
      // the main thread, in file order, after the workers' current block.
      const uint32_t oversized = pending_line && ((pending_blen > line_buf_cap) || (pending_blen + key_slen_sum > scratch_cap));
      block_first_line_idxs[parity] = (pending_line && (!oversized))? lines_read : (lines_read + 1);
      if (!oversized) {
        if (pending_line) {
          line_offsets[0] = 0;
          memcpy(line_buf, pending_line, pending_blen);
          line_buf_used = pending_blen;
          line_ct = 1;
          pending_line = nullptr;
        }
        while ((line_ct != kIfcBlockLineCt) && (!eof)) {
          char* cur_line = TextGet(&txs);
          if (!cur_line) {
            if (unlikely(TextStreamErrcode2(&txs, &reterr))) {
              goto LoadInfoFromCols_ret_TSTREAM_FAIL;
            }
            eof = 1;
            break;
          }
          ++lines_read;
          const uintptr_t blen = TextLineEnd(&txs) - cur_line;
          if ((line_buf_used + blen > line_buf_cap) || (line_buf_used + blen + (line_ct + 1) * key_slen_sum > scratch_cap)) {
            pending_line = cur_line;
            pending_blen = blen;
            break;
          }
          line_offsets[line_ct++] = line_buf_used;
          memcpy(&(line_buf[line_buf_used]), cur_line, blen);
          line_buf_used += blen;
        }
        line_offsets[line_ct] = line_buf_used;
      }
      if (threads_running) {
        JoinThreads(&tg);
        threads_running = 0;
        ctx.copy_pending = 0;
        // Check the block the workers just finished.
        const uint32_t prev_parity = 1 - parity;
        const uint32_t prev_line_ct = ctx.line_cts[prev_parity];
        const uint32_t prev_chunk_ct = DivUp(prev_line_ct, ctx.chunk_line_cts[prev_parity]);
        const uint32_t* match_uidxs = ctx.match_uidxs[prev_parity];
        uint32_t err_line = UINT32_MAX;
        uint32_t err_chunk_idx = 0;
        for (uint32_t chunk_idx = 0; chunk_idx != prev_chunk_ct; ++chunk_idx) {
          if (ctx.err_lines[chunk_idx] != UINT32_MAX) {
            err_line = ctx.err_lines[chunk_idx];
            err_chunk_idx = chunk_idx;
            break;
          }
        }
        const uint32_t scan_end = MINV(prev_line_ct, err_line);
        for (uint32_t block_line_idx = 0; block_line_idx != scan_end; ++block_line_idx) {
          const uint32_t variant_uidx = match_uidxs[block_line_idx];
          if (variant_uidx == UINT32_MAX) {
            ++miss_ct;
            continue;
          }
          if (unlikely(IsSet(already_seen, variant_uidx))) {
            reterr = IfcErrPrint(&ctx, fname, block_first_line_idxs[prev_parity] + block_line_idx, kIfcErrRepeatedKey, variant_uidx, 0, 0);
            goto LoadInfoFromCols_ret_1;
          }
          SetBit(variant_uidx, already_seen);
          ++hit_ct;
        }
        if (unlikely(err_line != UINT32_MAX)) {
          uint32_t err_code = ctx.err_codes[err_chunk_idx];
          const uint32_t variant_uidx = match_uidxs[err_line];
          if ((err_code >= kIfcErrFlagValue) && IsSet(already_seen, variant_uidx)) {
            err_code = kIfcErrRepeatedKey;
          }
          reterr = IfcErrPrint(&ctx, fname, block_first_line_idxs[prev_parity] + err_line, err_code, variant_uidx, ctx.err_key_idxs[err_chunk_idx], ctx.err_chars[err_chunk_idx]);
          goto LoadInfoFromCols_ret_1;
        }
        // Reserve final storage for the block's strings; the workers copy
        // them there during their next round.
        const uintptr_t* chunk_bytes_needed = ctx.chunk_bytes_needed[prev_parity];
        uintptr_t total_bytes_needed = 0;
        for (uint32_t chunk_idx = 0; chunk_idx != prev_chunk_ct; ++chunk_idx) {
          total_bytes_needed += chunk_bytes_needed[chunk_idx];
        }
        if (unlikely(S_CAST(uintptr_t, alloc_end - alloc_base) < total_bytes_needed)) {
          goto LoadInfoFromCols_ret_NOMEM;
        }
        alloc_end -= total_bytes_needed;
        char* dest_iter = alloc_end;
        char** chunk_dests = ctx.chunk_dests[prev_parity];
        for (uint32_t chunk_idx = 0; chunk_idx != prev_chunk_ct; ++chunk_idx) {
          chunk_dests[chunk_idx] = dest_iter;
          dest_iter = &(dest_iter[chunk_bytes_needed[chunk_idx]]);
        }
        ctx.copy_pending = 1;
      }
      if (oversized) {
        // Compose at the bottom of the free region and move it to the top.
        // (The pending copy, if any, writes above alloc_end.)
        if (unlikely(S_CAST(uintptr_t, alloc_end - alloc_base) < pending_blen + key_slen_sum + 1)) {
          goto LoadInfoFromCols_ret_NOMEM;
        }
        char* write_iter = alloc_base;
        uint32_t variant_uidx;
        uint32_t err_key_idx = 0;
        uint32_t err_char = 0;
        uint32_t err_code = IfcProcessLine(&ctx, pending_line, main_token_ptrs, main_token_slens, main_key_seen_flags, &write_iter, &variant_uidx, &err_key_idx, &err_char);
        if ((variant_uidx != UINT32_MAX) && ((!err_code) || (err_code >= kIfcErrFlagValue)) && IsSet(already_seen, variant_uidx)) {
          err_code = kIfcErrRepeatedKey;
        }
        if (unlikely(err_code)) {
          reterr = IfcErrPrint(&ctx, fname, lines_read, err_code, variant_uidx, err_key_idx, err_char);
          goto LoadInfoFromCols_ret_1;
        }
        if (variant_uidx == UINT32_MAX) {
          ++miss_ct;
        } else {
          SetBit(variant_uidx, already_seen);
          ++hit_ct;
          const uintptr_t slen = write_iter - alloc_base;
          alloc_end -= slen + 1;
          memmove(alloc_end, alloc_base, slen);
          alloc_end[slen] = '\0';
          variant_strs[variant_uidx] = alloc_end;
          if (slen > ctx.max_slens[row_thread_ct]) {
            ctx.max_slens[row_thread_ct] = slen;
          }
        }
        pending_line = nullptr;
        continue;
      }
      ctx.line_cts[parity] = line_ct;
      ctx.chunk_line_cts[parity] = MAXV(DivUp(line_ct, kIfcBlockChunkCt), 1);
      ctx.cur_parity = parity;
      ctx.next_compose_chunk = 0;
      ctx.next_copy_chunk = 0;
      if (!line_ct) {
        if (pending_line) {
          // The block's first line was oversized.
          continue;
        }
        // Only the last block's strings remain to be copied.
        if (ctx.copy_pending) {
          DeclareLastThreadBlock(&tg);
          if (unlikely(SpawnThreads(&tg))) {
            goto LoadInfoFromCols_ret_THREAD_CREATE_FAIL;
          }
          JoinThreads(&tg);
        }
        break;
      }
      if (unlikely(SpawnThreads(&tg))) {
        goto LoadInfoFromCols_ret_THREAD_CREATE_FAIL;
      }
      threads_running = 1;
      parity = 1 - parity;
    }
    BigstackEndSet(alloc_end);
    uint32_t max_slen = 0;
    for (uint32_t tidx = 0; tidx <= row_thread_ct; ++tidx) {
      if (ctx.max_slens[tidx] > max_slen) {
        max_slen = ctx.max_slens[tidx];
      }
      const uint32_t* thread_key_seen_flags = &(ctx.key_seen_flags[tidx * key_ct]);
      for (uint32_t key_idx = 0; key_idx != key_ct; ++key_idx) {
        key_seen_flags[key_idx] |= thread_key_seen_flags[key_idx];
      }
    }

    // Header lines for new keys.  Number and Type not given on the command
    // line are inferred from the values: Number=1 if no cell has a comma,
    // else A or R if every cell has that many values, else '.'; Type=Integer
    // if every value is one, else Float if every value is numeric, else
    // String.
    uintptr_t new_xheader_blen = xheader_blen;
    uint32_t new_key_ct = 0;
    for (uint32_t key_idx = 0; key_idx != key_ct; ++key_idx) {
      if (!IsSet(replaced_keys, key_idx)) {
        ++new_key_ct;
        new_xheader_blen += key_slens[key_idx] + 2 * strlen(key_col_names[key_idx]) + (key_numstrs[key_idx]? strlen(key_numstrs[key_idx]) : 0) + 128;
      }
    }
    char* new_xheader;
    if (unlikely(bigstack_end_alloc_c(new_xheader_blen, &new_xheader))) {
      goto LoadInfoFromCols_ret_NOMEM;
    }
    char* xheader_write_iter = new_xheader;
    if (xheader_blen) {
      xheader_write_iter = memcpya(xheader_write_iter, xheader, xheader_blen);
    }
    uint32_t ar_key_ct = 0;
    for (uint32_t key_idx = 0; key_idx != key_ct; ++key_idx) {
      if (!IsSet(replaced_keys, key_idx)) {
        const uint32_t seen_flags = key_seen_flags[key_idx];
        int32_t knum = key_nums[key_idx];
        const char* numstr = key_numstrs[key_idx];
        if (numstr) {
        } else if (!(seen_flags & kfIfcNotSingle)) {
          knum = 1;
          numstr = "1";
        } else if (!(seen_flags & kfIfcNotA)) {
          knum = kInfoVtypeA;
          numstr = "A";
        } else if (!(seen_flags & kfIfcNotR)) {
          knum = kInfoVtypeR;
          numstr = "R";
        } else {
          knum = kInfoVtypeUnknown;
          numstr = ".";
        }
        key_nums[key_idx] = knum;
        const char* typestr = "String";
        if (key_types[key_idx]) {
          typestr = kInfoTypeStrs[key_types[key_idx]];
        } else if (seen_flags & kfIfcSeenValue) {
          if (!(seen_flags & kfIfcNotInt)) {
            typestr = "Integer";
          } else if (!(seen_flags & kfIfcNotFloat)) {
            typestr = "Float";
          }
        }
        xheader_write_iter = strcpya_k(xheader_write_iter, "##INFO=<ID=");
        xheader_write_iter = strcpya(xheader_write_iter, keys[key_idx]);
        xheader_write_iter = strcpya_k(xheader_write_iter, ",Number=");
        xheader_write_iter = strcpya(xheader_write_iter, numstr);
        xheader_write_iter = strcpya_k(xheader_write_iter, ",Type=");
        xheader_write_iter = strcpya(xheader_write_iter, typestr);
        xheader_write_iter = strcpya_k(xheader_write_iter, ",Description=\"Imported from column ");
        for (const char* col_iter = key_col_names[key_idx]; *col_iter; ++col_iter) {
          const char cc = *col_iter;
          if ((cc == '"') || (cc == '\\')) {
            *xheader_write_iter++ = '\\';
          }
          *xheader_write_iter++ = cc;
        }
        xheader_write_iter = strcpya_k(xheader_write_iter, " by --info-from-cols\">");
        AppendBinaryEoln(&xheader_write_iter);
      }
      if (IsInfoVtypeARSkip(key_nums[key_idx])) {
        ++ar_key_ct;
      }
    }

    ifcp->variant_strs = variant_strs;
    ifcp->keys = keys;
    ifcp->key_slens = key_slens;
    ifcp->key_nums = key_nums;
    ifcp->replaced_keys = replaced_keys;
    ifcp->key_ct = key_ct;
    ifcp->replaced_key_ct = key_ct - new_key_ct;
    ifcp->ar_key_ct = ar_key_ct;
    ifcp->max_slen = max_slen;
    *new_xheader_ptr = new_xheader;
    *new_xheader_blen_ptr = xheader_write_iter - new_xheader;
    char* log_write_iter = strcpya_k(g_logbuf, "--info-from-cols: ");
    log_write_iter = u32toa(key_ct, log_write_iter);
    log_write_iter = strcpya_k(log_write_iter, " INFO key");
    if (key_ct != 1) {
      *log_write_iter++ = 's';
    }
    log_write_iter = strcpya_k(log_write_iter, " (");
    log_write_iter = u32toa(new_key_ct, log_write_iter);
    log_write_iter = strcpya_k(log_write_iter, " new) loaded for ");
    log_write_iter = u32toa(hit_ct, log_write_iter);
    log_write_iter = strcpya_k(log_write_iter, " variant");
    if (hit_ct != 1) {
      *log_write_iter++ = 's';
    }
    strcpy_k(log_write_iter, ".\n");
    logputsb();
    if (miss_ct) {
      logerrprintfww("Warning: %" PRIuPTR " --info-from-cols row key%s did not match any loaded variant.\n", miss_ct, (miss_ct == 1)? "" : "s");
    }
    bigstack_end_mark = g_bigstack_end;
  }
  while (0) {
  LoadInfoFromCols_ret_NOMEM:
    reterr = kPglRetNomem;
    break;
  LoadInfoFromCols_ret_TSTREAM_FAIL:
    TextStreamErrPrint(fname, &txs);
    break;
  LoadInfoFromCols_ret_THREAD_CREATE_FAIL:
    reterr = kPglRetThreadCreateFail;
    break;
  LoadInfoFromCols_ret_MALFORMED_INPUT_WW:
    WordWrapB(0);
    logerrputsb();
  LoadInfoFromCols_ret_MALFORMED_INPUT:
    reterr = kPglRetMalformedInput;
    break;
  LoadInfoFromCols_ret_INCONSISTENT_INPUT_WW:
    WordWrapB(0);
    logerrputsb();
  LoadInfoFromCols_ret_INCONSISTENT_INPUT:
    reterr = kPglRetInconsistentInput;
    break;
  }
 LoadInfoFromCols_ret_1:
  CleanupThreads(&tg);
  CleanupTextStream2(fname, &txs, &reterr);
  BigstackReset(bigstack_mark);
  BigstackEndReset(bigstack_end_mark);
  return reterr;
}

void AppendChrsetLine(const ChrInfo* cip, char** write_iter_ptr) {
  char* write_iter = strcpya_k(*write_iter_ptr, "##chrSet=<ID=1,");
  if (!(cip->haploid_mask[0] & 1)) {
    write_iter = strcpya_k(write_iter, "autosomePairCt=");
    write_iter = u32toa(cip->autosome_ct, write_iter);
    if (!IsI32Neg(cip->xymt_codes[kChrOffsetX])) {
      write_iter = strcpya_k(write_iter, ",X");
    }
    if (!IsI32Neg(cip->xymt_codes[kChrOffsetY])) {
      write_iter = strcpya_k(write_iter, ",Y");
    }
    if (!IsI32Neg(cip->xymt_codes[kChrOffsetXY])) {
      write_iter = strcpya_k(write_iter, ",XY");
    }
    if (!IsI32Neg(cip->xymt_codes[kChrOffsetMT])) {
      write_iter = strcpya_k(write_iter, ",M");
    }
    if (!IsI32Neg(cip->xymt_codes[kChrOffsetPAR1])) {
      write_iter = strcpya_k(write_iter, ",PAR1");
    }
    if (!IsI32Neg(cip->xymt_codes[kChrOffsetPAR2])) {
      write_iter = strcpya_k(write_iter, ",PAR2");
    }
  } else {
    write_iter = strcpya_k(write_iter, "haploidAutosomeCt=");
    write_iter = u32toa(cip->autosome_ct, write_iter);
  }
  *write_iter++ = '>';
  *write_iter_ptr = write_iter;
  AppendBinaryEoln(write_iter_ptr);
}

// fileformat, fileDate, source
void AppendVcfHeaderStart(uint32_t v43, char** cswritepp) {
  char* cswritep = *cswritepp;
  cswritep = strcpya_k(cswritep, "##fileformat=VCFv4.");
  *cswritep++ = v43 + '2';
  cswritep = strcpya_k(cswritep, EOLN_STR "##fileDate=");
  time_t rawtime;
  time(&rawtime);
  const struct tm* loctime = localtime(&rawtime);
  cswritep += strftime(cswritep, kMaxMediumLine, "%Y%m%d", loctime);
  cswritep = strcpya_k(cswritep, EOLN_STR "##source=PLINKv2.0" EOLN_STR);
  *cswritepp = cswritep;
  return;
}

/*
// Note that the order-of-operations page lists this as happening right after
// the filtering performed by LoadPvar().  Which is effectively true, since we
// ignore variant_include (this is safe since LoadPvar() always initializes
// all variant_bps[] and allele_storage[] entries appropriately).
// possible todo: ChrInfo can have a length field, which is initialized by the
// ##contig header line when possible, but when that doesn't exist LoadPvar()
// can conditionally detect INFO/END and take that into account.  (Or a reason
// to keep the entire info_end array in memory may emerge.)
//
// Update (10 Apr 2022): Discontinuing lower-bound length= entries in exported
// VCF/BCF headers, since --fa can now be used whenever length values are
// needed.
uint32_t ChrLenLbound(const ChrInfo* cip, const uint32_t* variant_bps, const uintptr_t* allele_idx_offsets, const char* const* allele_storage, const uint32_t* new_variant_idx_to_old, uint32_t chr_fo_idx, uint32_t max_allele_slen, UnsortedVar vpos_sortstatus) {
  const uint32_t vidx_start = cip->chr_fo_vidx_start[chr_fo_idx];
  const uint32_t vidx_end = cip->chr_fo_vidx_start[chr_fo_idx + 1];
  assert(vidx_start != vidx_end);
  if (!(vpos_sortstatus & kfUnsortedVarBp)) {
    if (!new_variant_idx_to_old) {
      if (max_allele_slen == 1) {
        return variant_bps[vidx_end - 1];
      }
      uint32_t bp_end = 0;
      for (uint32_t vidx = vidx_end; vidx != vidx_start; ) {
        --vidx;
        const uint32_t cur_bp = variant_bps[vidx];
        if (cur_bp + max_allele_slen <= bp_end) {
          break;
        }
        uintptr_t allele_idx_offset_base = vidx * 2;
        if (allele_idx_offsets) {
          allele_idx_offset_base = allele_idx_offsets[vidx];
        }
        // We only care about reference-allele length.
        const uint32_t cur_bp_end = cur_bp + strlen(allele_storage[allele_idx_offset_base]) - 1;
        if (cur_bp_end > bp_end) {
          bp_end = cur_bp_end;
        }
      }
      return bp_end;
    }
    if (max_allele_slen == 1) {
      return variant_bps[new_variant_idx_to_old[vidx_end - 1]];
    }
    uint32_t bp_end = 0;
    for (uint32_t new_vidx = vidx_end; new_vidx != vidx_start; ) {
      --new_vidx;
      const uint32_t old_vidx = new_variant_idx_to_old[new_vidx];
      const uint32_t cur_bp = variant_bps[old_vidx];
      if (cur_bp + max_allele_slen <= bp_end) {
        break;
      }
      uintptr_t allele_idx_offset_base = old_vidx * 2;
      if (allele_idx_offsets) {
        allele_idx_offset_base = allele_idx_offsets[old_vidx];
      }
      const uint32_t cur_bp_end = cur_bp + strlen(allele_storage[allele_idx_offset_base]) - 1;
      if (cur_bp_end > bp_end) {
        bp_end = cur_bp_end;
      }
    }
    return bp_end;
  }
  uint32_t bp_end = U32ArrMax(&(variant_bps[vidx_start]), vidx_end - vidx_start);
  if (max_allele_slen == 1) {
    return bp_end;
  }
  uint32_t min_check_bp = 0;
  if (bp_end >= max_allele_slen) {
    min_check_bp = bp_end + 1 - max_allele_slen;
  }
  for (uint32_t vidx = vidx_start; vidx != vidx_end; ++vidx) {
    const uint32_t cur_bp = variant_bps[vidx];
    if (cur_bp < min_check_bp) {
      continue;
    }
    uintptr_t allele_idx_offset_base = vidx * 2;
    if (allele_idx_offsets) {
      allele_idx_offset_base = allele_idx_offsets[vidx];
    }
    const uint32_t cur_bp_end = cur_bp + strlen(allele_storage[allele_idx_offset_base]) - 1;
    if (cur_bp_end > bp_end) {
      bp_end = cur_bp_end;
    }
  }
  return bp_end;
}
*/

uint64_t FindContigHeaderLineLengthStr(const char* contig_line_end) {
  // Similar to BcfHeaderLineIdxCheck() in plink2_import.cc.
  // It would be simpler to insist on a null-terminated input string and then
  // just use strstr() to search for ",length="; that would almost always do
  // the right thing.  But the VCF specification allows that substring to also
  // appear in e.g. the middle of a Description value.
  const char* line_iter = contig_line_end;
  uint64_t retval = 0;
  while (1) {
    const char* tag_start = &(line_iter[1]);
    if (memequal_sk(tag_start, "length=")) {
      if (unlikely(retval)) {
        logerrputs("Error: Malformed ##contig line in .pvar file (multiple length= fields).\n");
        return UINT64_MAX;
      }
      line_iter = &(tag_start[7]);
      if (unlikely(*line_iter == '"')) {
        logerrputs("Error: Malformed ##contig line in .pvar file (length= field has string instead\nof integer value).\n");
        return UINT64_MAX;
      }
      retval = line_iter - contig_line_end;
      line_iter = strchrnul2_n(line_iter, ',', '>');
      retval |= S_CAST(uint64_t, line_iter - contig_line_end) << 32;
      if (*line_iter == ',') {
        continue;
      }
      if (unlikely(*line_iter == '\n')) {
        logerrputs("Error: Malformed ##contig line in .pvar file (no '>' terminator).\n");
        return UINT64_MAX;
      }
      return retval;
    }
    line_iter = AdvPastDelim(tag_start, '=');
    if (*line_iter != '"') {
      line_iter = strchrnul_n(line_iter, ',');
      if (*line_iter == ',') {
        continue;
      }
      // Could also verify that there's a '>'-terminator?
      return retval;
    }
    // Need to worry about backslash-escaped characters.
    ++line_iter;
    while (1) {
      line_iter = strchrnul2_n(line_iter, '\\', '"');
      const char cc = *line_iter;
      if (cc == '"') {
        break;
      }
      if (unlikely((cc == '\n') || (line_iter[1] == '\n'))) {
        logerrputs("Error: Malformed ##contig line in .pvar file (no '>' terminator).\n");
        return UINT64_MAX;
      }
      line_iter = &(line_iter[2]);
    }
    ++line_iter;
    const char cc = *line_iter;
    if (cc == ',') {
      continue;
    }
    if (likely(cc == '>')) {
      return retval;
    }
    logerrputs("Error: Malformed ##contig line in .pvar file (string value doesn't end with\ncomma or '>').\n");
    return UINT64_MAX;
  }
}

char* WriteRestOfHeaderLine(const char* hkvline_iter, const char* idval, const char* closing_gt, uint32_t id_slen, char* write_iter) {
  if (idval > hkvline_iter) {
    // Copy entries before ",ID=".
    const char* idkey_prestart = &(idval[-4]);
    *write_iter++ = ',';
    write_iter = memcpya(write_iter, hkvline_iter, idkey_prestart - hkvline_iter);
  }
  const char* idval_end = &(idval[id_slen]);
  return memcpya(write_iter, idval_end, closing_gt - idval_end);
}

// Read: assumes hkvline_iter, idval, and id_slen are return values from
//       HkvlineId(), and closing_gt points to the closing '>'.
// Write: assumes ID key=value has been written, but NOT trailing comma, and
//        finishes in an analogous state.
BoolErr FixAndWriteContigHeaderLine(const char* hkvline_iter, const char* idval, const char* closing_gt, uint32_t id_slen, uint32_t contig_len, char** writep_ptr) {
  if (hkvline_iter > closing_gt) {
    // Only ID field present in input.
    char* writep = strcpya_k(*writep_ptr, ",length=");
    *writep_ptr = u32toa(contig_len, writep);
    return 0;
  }
  const char* idval_end = &(idval[id_slen]);
  const char* lenvalstr_start;
  uint32_t lenval_slen;
  IntErr interr = HkvlineFindK(hkvline_iter, "length", &lenvalstr_start, &lenval_slen);
  if (interr) {
    if (unlikely(S_CAST(int32_t, interr) == 2)) {
      return 1;
    }
    // Existing header line doesn't contain a length.  Place the length
    // immediately after the ID, and then append the rest of the existing line.
    char* writep = strcpya_k(*writep_ptr, ",length=");
    writep = u32toa_x(contig_len, ',', writep);
    if (idval < hkvline_iter) {
      writep = memcpya(writep, hkvline_iter, closing_gt - hkvline_iter);
    } else {
      const char* idkey_prestart = &(idval[-4]);
      writep = memcpya(writep, hkvline_iter, idkey_prestart - hkvline_iter);
      writep = memcpya(writep, idval_end, closing_gt - idval_end);
    }
    *writep_ptr = writep;
    return 0;
  }
  char* writep = *writep_ptr;
  const char* lenvalstr_end = &(lenvalstr_start[lenval_slen]);
  *writep++ = ',';
  if (idval < lenvalstr_start) {
    // Usual case: ID was before length in input.
    if (idval < hkvline_iter) {
      writep = memcpya(writep, hkvline_iter, lenvalstr_start - hkvline_iter);
    } else {
      const char* idkey_prestart = &(idval[-4]);
      writep = memcpya(writep, hkvline_iter, idkey_prestart - hkvline_iter);
      writep = memcpya(writep, idval_end, lenvalstr_start - idval_end);
    }
    writep = u32toa(contig_len, writep);
    writep = memcpya(writep, lenvalstr_end, closing_gt - lenvalstr_end);
  } else {
    // ID is later.
    writep = memcpya(writep, hkvline_iter, lenvalstr_start - hkvline_iter);
    writep = u32toa(contig_len, writep);
    const char* idkey_prestart = &(idval[-4]);
    writep = memcpya(writep, lenvalstr_end, idkey_prestart - lenvalstr_end);
    writep = memcpya(writep, idval_end, closing_gt - idval_end);
  }
  *writep_ptr = writep;
  return 0;
}

BoolErr CsWriteRestOfHeaderLine(const char* hkvline_iter, const char* idval, const char* line_end, uint32_t id_slen, CompressStreamState* css_ptr, char** writep_ptr) {
  if (idval > hkvline_iter) {
    // Copy entries before ",ID=".
    const char* idkey_prestart = &(idval[-4]);
    char* cswritep = *writep_ptr;
    *cswritep++ = ',';
    *writep_ptr = cswritep;
    if (unlikely(CsputsStd(hkvline_iter, idkey_prestart - hkvline_iter, css_ptr, writep_ptr))) {
      return 1;
    }
  }
  const char* idval_end = &(idval[id_slen]);
  return CsputsStd(idval_end, line_end - idval_end, css_ptr, writep_ptr);
}

PglErr CsFixAndWriteContigHeaderLine(const char* hkvline_iter, const char* idval, const char* line_end, uint32_t id_slen, uint32_t contig_len, CompressStreamState* css_ptr, char** writep_ptr) {
  if (hkvline_iter[-1] == '>') {
    // Only ID field present in input.
    char* cswritep = strcpya_k(*writep_ptr, ",length=");
    *writep_ptr = u32toa_x(contig_len, '>', cswritep);
    AppendBinaryEoln(writep_ptr);
    return Cswrite(css_ptr, writep_ptr)? kPglRetWriteFail : kPglRetSuccess;
  }
  const char* idval_end = &(idval[id_slen]);
  const char* lenvalstr_start;
  uint32_t lenval_slen;
  IntErr interr = HkvlineFindK(hkvline_iter, "length", &lenvalstr_start, &lenval_slen);
  if (interr) {
    if (unlikely(S_CAST(int32_t, interr) == 2)) {
      logerrputs("Error: Malformed ##contig line in .pvar file.\n");
      return kPglRetMalformedInput;
    }
    // Existing header line doesn't contain a length.  Place the length
    // immediately after the ID, and then append the rest of the existing line.
    char* cswritep = strcpya_k(*writep_ptr, ",length=");
    *writep_ptr = u32toa_x(contig_len, ',', cswritep);
    if (idval < hkvline_iter) {
      return CsputsStd(hkvline_iter, line_end - hkvline_iter, css_ptr, writep_ptr)? kPglRetWriteFail : kPglRetSuccess;
    }
    const char* idkey_prestart = &(idval[-4]);
    if (unlikely(CsputsStd(hkvline_iter, idkey_prestart - hkvline_iter, css_ptr, writep_ptr) ||
                 CsputsStd(idval_end, line_end - idval_end, css_ptr, writep_ptr))) {
      return kPglRetWriteFail;
    }
    return kPglRetSuccess;
  }
  char* cswritep = *writep_ptr;
  const char* lenvalstr_end = &(lenvalstr_start[lenval_slen]);
  *cswritep++ = ',';
  if (idval < lenvalstr_start) {
    // Usual case: ID was before length in input.
    if (idval < hkvline_iter) {
      if (unlikely(CsputsStd(hkvline_iter, lenvalstr_start - hkvline_iter, css_ptr, &cswritep))) {
        return kPglRetWriteFail;
      }
    } else {
      const char* idkey_prestart = &(idval[-4]);
      if (unlikely(CsputsStd(hkvline_iter, idkey_prestart - hkvline_iter, css_ptr, &cswritep) ||
                   CsputsStd(idval_end, lenvalstr_start - idval_end, css_ptr, &cswritep))) {
        return kPglRetWriteFail;
      }
    }
    *writep_ptr = u32toa(contig_len, cswritep);
    return CsputsStd(lenvalstr_end, line_end - lenvalstr_end, css_ptr, writep_ptr)? kPglRetWriteFail : kPglRetSuccess;
  }
  // ID is later.
  if (unlikely(CsputsStd(hkvline_iter, lenvalstr_start - hkvline_iter, css_ptr, &cswritep))) {
    return kPglRetWriteFail;
  }
  *writep_ptr = u32toa(contig_len, cswritep);
  const char* idkey_prestart = &(idval[-4]);
  if (unlikely(CsputsStd(lenvalstr_end, idkey_prestart - lenvalstr_end, css_ptr, writep_ptr) ||
               CsputsStd(idval_end, line_end - idval_end, css_ptr, writep_ptr))) {
    return kPglRetWriteFail;
  }
  return kPglRetSuccess;
}

// chr_remap (length kChrRawEnd) is non-null iff --rename-chrs was applied; it
// maps the chromosome codes named by the original ##contig lines to the new
// codes.
PglErr PvarXheaderWrite(const uintptr_t* variant_include, const ChrInfo* cip, const uint32_t* contig_lens, const uint32_t* chr_remap, uintptr_t xheader_blen, uint32_t vcfheader, uint32_t write_filter, uint32_t write_info, uint32_t append_info_pr_header_line, char* xheader, CompressStreamState* css_ptr, char** cswritepp) {
  unsigned char* bigstack_mark = g_bigstack_base;
  PglErr reterr = kPglRetSuccess;
  {
    if ((!vcfheader) && (!contig_lens) && (!chr_remap)) {
      if (write_filter && write_info) {
        if (unlikely(CsputsStd(xheader, xheader_blen, css_ptr, cswritepp))) {
          goto PvarXheaderWrite_ret_WRITE_FAIL;
        }
      } else {
        // Filter out FILTER/INFO definitions iff the corresponding column has
        // been removed.
        const char* copy_start = xheader;
        const char* xheader_end = &(xheader[xheader_blen]);
        for (const char* xheader_iter = xheader; xheader_iter != xheader_end; ) {
          const char* next_line_start = AdvPastDelim(xheader_iter, '\n');
          if (((!write_filter) && StrStartsWithUnsafe(xheader_iter, "##FILTER=<")) ||
              ((!write_info) && StrStartsWithUnsafe(xheader_iter, "##INFO=<"))) {
            if (copy_start != xheader_iter) {
              if (unlikely(CsputsStd(copy_start, xheader_iter - copy_start, css_ptr, cswritepp))) {
                goto PvarXheaderWrite_ret_WRITE_FAIL;
              }
            }
            copy_start = next_line_start;
          }
          xheader_iter = next_line_start;
        }
        if (copy_start != xheader_end) {
          if (unlikely(CsputsStd(copy_start, xheader_end - copy_start, css_ptr, cswritepp))) {
            goto PvarXheaderWrite_ret_WRITE_FAIL;
          }
        }
      }
    } else {
      // See the start of ExportVcf().
      if (vcfheader) {
        AppendVcfHeaderStart(1, cswritepp);
      }
      const uint32_t chr_ctl = BitCtToWordCt(cip->chr_ct);
      uintptr_t* written_contig_header_lines;
      if (unlikely(bigstack_calloc_w(chr_ctl, &written_contig_header_lines))) {
        goto PvarXheaderWrite_ret_NOMEM;
      }
      // If neither vcfheader nor contig_lens is set, we're only here to apply
      // chr_remap; other ##contig lines are kept as is, and missing ones are
      // not filled in.
      const uint32_t regen_contigs = vcfheader || contig_lens;
      // ##contig lines for codes that --rename-chrs assigned to another
      // chromosome, without renaming the original holder away, are stale.
      uintptr_t* stale_chr_codes = nullptr;
      if (chr_remap) {
        if (unlikely(bigstack_calloc_w(kChrMaskWords, &stale_chr_codes))) {
          goto PvarXheaderWrite_ret_NOMEM;
        }
        for (uint32_t chr_idx = 0; chr_idx != kChrRawEnd; ++chr_idx) {
          if (chr_remap[chr_idx] != chr_idx) {
            SetBit(chr_remap[chr_idx], stale_chr_codes);
          }
        }
        for (uint32_t chr_idx = 0; chr_idx != kChrRawEnd; ++chr_idx) {
          if (chr_remap[chr_idx] != chr_idx) {
            ClearBit(chr_idx, stale_chr_codes);
          }
        }
      }
      uint32_t contig_zero_written = 0;
      char* cswritep = *cswritepp;
      // ExportVcf() has to perform a customized --merge-par operation, so it
      // has special handling of chrX/PAR1/PAR2 ##contig header lines.  We omit
      // that here.
      char* xheader_end = &(xheader[xheader_blen]);
      for (char* line_end = xheader; line_end != xheader_end; ) {
        char* line_start = line_end;
        line_end = AdvPastDelim(line_start, '\n');
        if (StrStartsWithUnsafe(line_start, "##contig=<")) {
          char* hkvline_iter = &(line_start[strlen("##contig=<")]);
          char* idval;
          uint32_t id_slen;
          if (unlikely(HkvlineId(&hkvline_iter, &idval, &id_slen))) {
            logerrputs("Error: Malformed ##contig line in .pvar file.\n");
            goto PvarXheaderWrite_ret_MALFORMED_INPUT;
          }
          uint32_t chr_idx = GetChrCodeCounted(cip, id_slen, idval);
          if (chr_remap && (!IsI32Neg(chr_idx))) {
            if (IsSet(stale_chr_codes, chr_idx)) {
              continue;
            }
            if (!regen_contigs) {
              const uint32_t new_chr_idx = chr_remap[chr_idx];
              if (new_chr_idx == chr_idx) {
                if (unlikely(CsputsStd(line_start, line_end - line_start, css_ptr, &cswritep))) {
                  goto PvarXheaderWrite_ret_WRITE_FAIL;
                }
              } else {
                cswritep = strcpya_k(cswritep, "##contig=<ID=");
                cswritep = chrtoa(cip, new_chr_idx, cswritep);
                if (unlikely(CsWriteRestOfHeaderLine(hkvline_iter, idval, line_end, id_slen, css_ptr, &cswritep))) {
                  goto PvarXheaderWrite_ret_WRITE_FAIL;
                }
              }
              continue;
            }
            chr_idx = chr_remap[chr_idx];
          } else if (!regen_contigs) {
            if (unlikely(CsputsStd(line_start, line_end - line_start, css_ptr, &cswritep))) {
              goto PvarXheaderWrite_ret_WRITE_FAIL;
            }
            continue;
          }
          if (hkvline_iter[-1] == '>') {
            // regenerate instead of keeping
            continue;
          }
          if (IsI32Neg(chr_idx) || (!IsSet(cip->chr_mask, chr_idx))) {
            continue;
          }
          const uint32_t chr_fo_idx = cip->chr_idx_to_foidx[chr_idx];
          if (unlikely(IsSet(written_contig_header_lines, chr_fo_idx))) {
            logerrputs("Error: Duplicate ##contig line in .pvar file.\n");
            goto PvarXheaderWrite_ret_MALFORMED_INPUT;
          }
          SetBit(chr_fo_idx, written_contig_header_lines);
          // if --output-chr was used at some point, we need to sync the
          // ##contig chromosome code with the code in the .pvar body.
          char* chr_name_write_start = strcpya_k(cswritep, "##contig=<ID=");
          char* chr_name_write_end = chrtoa(cip, chr_idx, chr_name_write_start);
          if ((*chr_name_write_start == '0') && (chr_name_write_end == &(chr_name_write_start[1]))) {
            // --allow-extra-chr 0 special case
            // note that cswritep has *not* been advanced
            contig_zero_written = 1;  // technically we write this a bit later
            continue;
          }
          cswritep = chr_name_write_end;
          if (contig_lens && contig_lens[chr_idx]) {
            reterr = CsFixAndWriteContigHeaderLine(hkvline_iter, idval, line_end, id_slen, contig_lens[chr_idx], css_ptr, &cswritep);
            if (unlikely(reterr)) {
              goto PvarXheaderWrite_ret_1;
            }
          } else {
            if (unlikely(CsWriteRestOfHeaderLine(hkvline_iter, idval, line_end, id_slen, css_ptr, &cswritep))) {
              goto PvarXheaderWrite_ret_WRITE_FAIL;
            }
          }
        } else {
          if (((!write_filter) && StrStartsWithUnsafe(line_start, "##FILTER=<")) ||
              ((!write_info) && StrStartsWithUnsafe(line_start, "##INFO=<"))) {
            continue;
          }
          if (unlikely(CsputsStd(line_start, line_end - line_start, css_ptr, &cswritep))) {
            goto PvarXheaderWrite_ret_WRITE_FAIL;
          }
        }
      }
      // fill in the missing ##contig lines
      if (contig_zero_written) {
        cswritep = strcpya_k(cswritep, "##contig=<ID=0,length=2147483645>" EOLN_STR);
      }
      for (uint32_t chr_fo_idx = 0; regen_contigs && (chr_fo_idx != cip->chr_ct); ++chr_fo_idx) {
        if (IsSet(written_contig_header_lines, chr_fo_idx)) {
          continue;
        }
        const uint32_t chr_idx = cip->chr_file_order[chr_fo_idx];
        // AllBitsAreZero() doesn't do what we want in the --sort-vars case,
        // but fortunately we don't need it there.
        if ((!IsSet(cip->chr_mask, chr_idx)) || (variant_include && AllBitsAreZero(variant_include, cip->chr_fo_vidx_start[chr_fo_idx], cip->chr_fo_vidx_start[chr_fo_idx + 1]))) {
          continue;
        }
        char* chr_name_write_start = strcpya_k(cswritep, "##contig=<ID=");
        char* chr_name_write_end = chrtoa(cip, chr_idx, chr_name_write_start);
        if ((*chr_name_write_start == '0') && (chr_name_write_end == &(chr_name_write_start[1]))) {
          // --allow-extra-chr 0 special case
          if (contig_zero_written) {
            continue;
          }
          contig_zero_written = 1;
          cswritep = strcpya_k(chr_name_write_end, ",length=2147483645");
        } else if (contig_lens && contig_lens[chr_idx]) {
          cswritep = strcpya_k(chr_name_write_end, ",length=");
          cswritep = u32toa(contig_lens[chr_idx], cswritep);
        } else {
          cswritep = chr_name_write_end;
        }
        *cswritep++ = '>';
        AppendBinaryEoln(&cswritep);
        if (unlikely(Cswrite(css_ptr, &cswritep))) {
          goto PvarXheaderWrite_ret_WRITE_FAIL;
        }
      }
      *cswritepp = cswritep;
    }
    if (append_info_pr_header_line) {
      *cswritepp = strcpya_k(*cswritepp, "##INFO=<ID=PR,Number=0,Type=Flag,Description=\"Provisional reference allele, may not be based on real reference genome\">" EOLN_STR);
    }
  }
  while (0) {
  PvarXheaderWrite_ret_NOMEM:
    reterr = kPglRetNomem;
    break;
  PvarXheaderWrite_ret_WRITE_FAIL:
    reterr = kPglRetWriteFail;
    break;
  PvarXheaderWrite_ret_MALFORMED_INPUT:
    reterr = kPglRetMalformedInput;
    break;
  }
 PvarXheaderWrite_ret_1:
  BigstackReset(bigstack_mark);
  return reterr;
}

BoolErr PvarInfoWriteStatus(const uintptr_t* variant_include, const uintptr_t* nonref_flags, uint32_t raw_variant_ct, InfoFlags info_flags, uint32_t nonref_flags_storage, PvarPsamFlags pvar_psam_flags, uint32_t force_info, const char** pvar_info_reload_ptr, uint32_t* write_info_ptr, uint32_t* write_info_pr_ptr) {
  const uint32_t all_nonref = (nonref_flags_storage == 2);
  uint32_t write_info_pr = all_nonref;
  if ((*pvar_info_reload_ptr) && (!(pvar_psam_flags & kfPvarColXinfo))) {
    // bugfix (6 Feb 2021): don't write INFO column when INFO column
    // explicitly excluded here, but pvar_info_reload is needed for some
    // other reason (e.g. VCF/BCF export, --rm-dup)
    *pvar_info_reload_ptr = nullptr;
  }
  // force_info: --info-from-cols adds entries even when the input has no INFO
  // column.
  const uint32_t write_info = (pvar_psam_flags & kfPvarColInfo) || (*pvar_info_reload_ptr) || force_info;
  if (write_info && nonref_flags) {
    const uint32_t raw_variant_ctl = BitCtToWordCt(raw_variant_ct);
    write_info_pr = !IntersectionIsEmpty(variant_include, nonref_flags, raw_variant_ctl);
  }
  *write_info_ptr = write_info;
  *write_info_pr_ptr = write_info_pr && write_info;
  return ((*write_info_pr_ptr) && (info_flags & kfInfoPrNonflagPresent));
}

PglErr WritePvar(const char* outname, const uintptr_t* variant_include, const ChrInfo* cip, const uint32_t* variant_bps, const char* const* variant_ids, const uintptr_t* allele_idx_offsets, const char* const* allele_storage, const AlleleCode* allele_permute, const uintptr_t* qual_present, const float* quals, const uintptr_t* filter_present, const uintptr_t* filter_npass, const char* const* filter_storage, const uintptr_t* nonref_flags, const char* pvar_info_reload, const double* variant_cms, const uint32_t* contig_lens, const char* const* info_keys, const uint32_t* info_keys_htable, const InfoFromCols* ifcp, uint32_t raw_variant_ct, uint32_t variant_ct, uint32_t max_allele_ct, uint32_t max_allele_slen, uintptr_t xheader_blen, InfoFlags info_flags, uint32_t nonref_flags_storage, uint32_t max_filter_slen, uint32_t info_reload_slen, uint32_t info_keys_htable_size, PvarPsamFlags pvar_psam_flags, char output_missing_geno_char, uint32_t write_info, uint32_t write_info_pr, uint32_t thread_ct, char* xheader) {
  // split/join cases handled by WritePvarSplit() and WritePvarJoin()
  unsigned char* bigstack_mark = g_bigstack_base;
  char* cswritep = nullptr;
  PglErr reterr = kPglRetSuccess;
  CompressStreamState css;
  TextStream pvar_reload_txs;
  PreinitCstream(&css);
  PreinitTextStream(&pvar_reload_txs);
  {
    const uint32_t max_chr_blen = GetMaxChrSlen(cip) + 1;
    // includes trailing tab
    char* chr_buf;

    if (unlikely(bigstack_alloc_c(max_chr_blen, &chr_buf))) {
      goto WritePvar_ret_NOMEM;
    }
    const char** info_allele_val_starts = nullptr;
    uint32_t* info_allele_val_slens = nullptr;
    if (allele_permute && write_info) {
      if (unlikely(bigstack_alloc_kcp(max_allele_ct, &info_allele_val_starts) ||
                   bigstack_alloc_u32(max_allele_ct, &info_allele_val_slens))) {
        goto WritePvar_ret_NOMEM;
      }
    }
    uintptr_t overflow_buf_size = kCompressStreamBlock + max_chr_blen + kMaxIdSlen + 512 + 2 * max_allele_slen + max_filter_slen + info_reload_slen;
    if (ifcp) {
      overflow_buf_size += ifcp->max_slen + 1;
    }
    if (overflow_buf_size < 2 * kCompressStreamBlock) {
      overflow_buf_size = 2 * kCompressStreamBlock;
    }
    const uint32_t output_zst = (pvar_psam_flags / kfPvarZs) & 1;
    reterr = InitCstreamAlloc(outname, 0, output_zst, thread_ct, overflow_buf_size, &css, &cswritep);
    if (unlikely(reterr)) {
      goto WritePvar_ret_1;
    }
    const uint32_t raw_variant_ctl = BitCtToWordCt(raw_variant_ct);
    const uint32_t all_nonref = (nonref_flags_storage == 2);

    uint32_t write_filter = 0;
    if (pvar_psam_flags & kfPvarColFilter) {
      write_filter = 1;
    } else if ((pvar_psam_flags & kfPvarColMaybefilter) && filter_present) {
      write_filter = !IntersectionIsEmpty(variant_include, filter_present, raw_variant_ctl);
    }
    char* pvar_info_line_iter = nullptr;
    uint32_t info_col_idx = 0;  // could save this during first load instead
    const uint32_t info_pr_flag_present = (info_flags / kfInfoPrFlagPresent) & 1;
    if (pvar_psam_flags & (kfPvarColXheader | kfPvarColVcfheader)) {
      reterr = PvarXheaderWrite(variant_include, cip, contig_lens, nullptr, xheader_blen, (pvar_psam_flags / kfPvarColVcfheader) & 1, write_filter, write_info, write_info_pr && (!info_pr_flag_present), xheader, &css, &cswritep);
      if (unlikely(reterr)) {
        goto WritePvar_ret_1;
      }
    }
    // bugfix (30 Jul 2017): may be necessary to reload INFO when no ## lines
    // are in the header... er, should we still allow this?
    if (pvar_info_reload) {
      reterr = PvarInfoOpenAndReloadHeader(pvar_info_reload, 1 + (thread_ct > 1), &pvar_reload_txs, &pvar_info_line_iter, &info_col_idx);
      if (unlikely(reterr)) {
        goto WritePvar_ret_TSTREAM_FAIL;
      }
    }
    if (cip->chrset_source) {
      AppendChrsetLine(cip, &cswritep);
    }
    cswritep = strcpya_k(cswritep, "#CHROM\tPOS\tID\tREF\tALT");

    uint32_t write_qual = 0;
    if (pvar_psam_flags & kfPvarColQual) {
      write_qual = 1;
    } else if ((pvar_psam_flags & kfPvarColMaybequal) && qual_present) {
      write_qual = !IntersectionIsEmpty(variant_include, qual_present, raw_variant_ctl);
    }
    if (write_qual) {
      cswritep = strcpya_k(cswritep, "\tQUAL");
    }

    if (write_filter) {
      cswritep = strcpya_k(cswritep, "\tFILTER");
    }

    if (write_info) {
      cswritep = strcpya_k(cswritep, "\tINFO");
    }

    uint32_t write_cm = 0;
    if (pvar_psam_flags & kfPvarColCm) {
      write_cm = 1;
    } else if ((pvar_psam_flags & kfPvarColMaybecm) && variant_cms) {
      if (raw_variant_ct == variant_ct) {
        // nonzero_cm_present check was performed
        write_cm = 1;
      } else {
        uintptr_t variant_uidx_base = 0;
        uintptr_t cur_bits = variant_include[0];
        for (uint32_t variant_idx = 0; variant_idx != variant_ct; ++variant_idx) {
          const uintptr_t variant_uidx = BitIter1(variant_include, &variant_uidx_base, &cur_bits);
          if (variant_cms[variant_uidx] != 0.0) {
            write_cm = 1;
            break;
          }
        }
      }
    }
    if (write_cm) {
      cswritep = strcpya_k(cswritep, "\tCM");
    }
    AppendBinaryEoln(&cswritep);

    const AlleleCode* cur_allele_permute = nullptr;
    uint32_t trs_variant_uidx = 0;
    uintptr_t variant_uidx_base = 0;
    uintptr_t cur_bits = variant_include[0];
    uint32_t chr_fo_idx = UINT32_MAX;
    uint32_t chr_end = 0;
    uint32_t chr_buf_blen = 0;
    uint32_t ref_allele_idx = 0;
    uint32_t alt1_code = 1;
    uint32_t cur_allele_ct = 2;
    uint32_t alleles_permuted = 0;
    uint32_t pct = 0;
    uint32_t next_print_variant_idx = (variant_ct + 99) / 100;
    fputs("0%", stdout);
    fflush(stdout);
    for (uint32_t variant_idx = 0; variant_idx != variant_ct; ++variant_idx) {
      const uint32_t variant_uidx = BitIter1(variant_include, &variant_uidx_base, &cur_bits);
      if (variant_uidx >= chr_end) {
        do {
          ++chr_fo_idx;
          chr_end = cip->chr_fo_vidx_start[chr_fo_idx + 1];
        } while (variant_uidx >= chr_end);
        char* chr_name_end = chrtoa(cip, cip->chr_file_order[chr_fo_idx], chr_buf);
        *chr_name_end = '\t';
        chr_buf_blen = 1 + S_CAST(uintptr_t, chr_name_end - chr_buf);
      }
      cswritep = memcpya(cswritep, chr_buf, chr_buf_blen);
      cswritep = u32toa_x(variant_bps[variant_uidx], '\t', cswritep);
      const char* variant_id = variant_ids[variant_uidx];
      cswritep = strcpyax(cswritep, variant_id, '\t');
      uintptr_t allele_idx_offset_base;
      if (!allele_idx_offsets) {
        allele_idx_offset_base = variant_uidx * 2;
      } else {
        allele_idx_offset_base = allele_idx_offsets[variant_uidx];
        cur_allele_ct = allele_idx_offsets[variant_uidx + 1] - allele_idx_offset_base;
      }
      const char* const* cur_alleles = &(allele_storage[allele_idx_offset_base]);
      if (allele_permute) {
        cur_allele_permute = &(allele_permute[allele_idx_offset_base]);
        ref_allele_idx = cur_allele_permute[0];
        alt1_code = cur_allele_permute[1];
      }
      // bugfix (2 Jan 2021): forgot to apply --output-missing-genotype setting
      // here.
      // This check is only need for REF and ALT1; later ALTs are not permitted
      // to be missing.
      const char* ref_allele = cur_alleles[ref_allele_idx];
      const uint32_t ref_allele_slen = strlen(ref_allele);
      if (!strequal_k(ref_allele, ".", ref_allele_slen)) {
        cswritep = memcpya(cswritep, ref_allele, ref_allele_slen);
      } else {
        *cswritep++ = output_missing_geno_char;
      }
      *cswritep++ = '\t';
      if ((alt1_code != kMissingAlleleCode) && (!strequal_k_unsafe(cur_alleles[alt1_code], "."))) {
        cswritep = strcpya(cswritep, cur_alleles[alt1_code]);
      } else {
        *cswritep++ = output_missing_geno_char;
      }
      if (unlikely(Cswrite(&css, &cswritep))) {
        goto WritePvar_ret_WRITE_FAIL;
      }
      if (cur_allele_ct > 2) {
        for (uint32_t aidx = 2; aidx != cur_allele_ct; ++aidx) {
          uint32_t write_aidx = aidx;
          if (cur_allele_permute) {
            write_aidx = cur_allele_permute[aidx];
            if (write_aidx == kMissingAlleleCode) {
              break;
            }
          }
          *cswritep++ = ',';
          cswritep = strcpya(cswritep, cur_alleles[write_aidx]);
          if (unlikely(Cswrite(&css, &cswritep))) {
            goto WritePvar_ret_WRITE_FAIL;
          }
        }
      }

      if (write_qual) {
        *cswritep++ = '\t';
        if ((!qual_present) || (!IsSet(qual_present, variant_uidx))) {
          *cswritep++ = '.';
        } else {
          cswritep = ftoa_g(quals[variant_uidx], cswritep);
        }
      }

      if (write_filter) {
        *cswritep++ = '\t';
        if ((!filter_present) || (!IsSet(filter_present, variant_uidx))) {
          *cswritep++ = '.';
        } else if (!IsSet(filter_npass, variant_uidx)) {
          cswritep = strcpya_k(cswritep, "PASS");
        } else {
          cswritep = strcpya(cswritep, filter_storage[variant_uidx]);
        }
      }

      if (write_info) {
        *cswritep++ = '\t';
        char* info_start = cswritep;
        const uint32_t is_pr = all_nonref || (nonref_flags && IsSet(nonref_flags, variant_uidx));
        if (pvar_info_line_iter) {
          if (cur_allele_permute) {
            alleles_permuted = 0;
            for (uint32_t aidx = 0; aidx != cur_allele_ct; ++aidx) {
              if (cur_allele_permute[aidx] != aidx) {
                alleles_permuted = 1;
                break;
              }
            }
          }
          if (!alleles_permuted) {
            reterr = PvarInfoReloadAndWrite(info_pr_flag_present, info_col_idx, variant_uidx, is_pr, &pvar_reload_txs, &pvar_info_line_iter, &cswritep, &trs_variant_uidx);
            if (unlikely(reterr)) {
              goto WritePvar_ret_TSTREAM_FAIL;
            }
          } else {
            reterr = PvarInfoPermuteReloadAndWrite(cur_allele_permute, info_keys, info_keys_htable, variant_id, info_col_idx, info_keys_htable_size, variant_uidx, cur_allele_ct, is_pr, &pvar_reload_txs, &pvar_info_line_iter, &cswritep, &trs_variant_uidx, info_allele_val_starts, info_allele_val_slens);
            if (unlikely(reterr)) {
              if (reterr == kPglRetMalformedInput) {
                goto WritePvar_ret_1;
              }
              goto WritePvar_ret_TSTREAM_FAIL;
            }
          }
        } else {
          if (is_pr) {
            cswritep = strcpya_k(cswritep, "PR");
          } else {
            *cswritep++ = '.';
          }
        }
        if (ifcp) {
          InfoFromColsApply(ifcp, cur_allele_permute, variant_uidx, cur_allele_ct, info_start, &cswritep, info_allele_val_starts, info_allele_val_slens);
        }
      }

      if (write_cm) {
        *cswritep++ = '\t';
        if (!variant_cms) {
          *cswritep++ = '0';
        } else {
          cswritep = dtoa_g_p8(variant_cms[variant_uidx], cswritep);
        }
      }
      AppendBinaryEoln(&cswritep);
      if (variant_idx >= next_print_variant_idx) {
        if (pct > 10) {
          putc_unlocked('\b', stdout);
        }
        pct = (variant_idx * 100LLU) / variant_ct;
        printf("\b\b%u%%", pct++);
        fflush(stdout);
        next_print_variant_idx = (pct * S_CAST(uint64_t, variant_ct) + 99) / 100;
      }
    }
    if (unlikely(CswriteCloseNull(&css, cswritep))) {
      goto WritePvar_ret_WRITE_FAIL;
    }
    if (pct > 10) {
      putc_unlocked('\b', stdout);
    }
    fputs("\b\b", stdout);
  }
  while (0) {
  WritePvar_ret_NOMEM:
    reterr = kPglRetNomem;
    break;
  WritePvar_ret_TSTREAM_FAIL:
    TextStreamErrPrint(pvar_info_reload, &pvar_reload_txs);
    break;
  WritePvar_ret_WRITE_FAIL:
    reterr = kPglRetWriteFail;
    break;
  }
 WritePvar_ret_1:
  CswriteCloseCond(&css, cswritep);
  CleanupTextStream2(pvar_info_reload, &pvar_reload_txs, &reterr);
  BigstackReset(bigstack_mark);
  return reterr;
}

PglErr WriteFam(const char* outname, const uintptr_t* sample_include, const PedigreeIdInfo* piip, const uintptr_t* sex_nm, const uintptr_t* sex_male, const PhenoCol* pheno_cols, const uint32_t* new_sample_idx_to_old, const char* legacy_output_missing_pheno, uint32_t sample_ct, uint32_t pheno_ct, char delim) {
  FILE* outfile = nullptr;
  PglErr reterr = kPglRetSuccess;
  {
    if (unlikely(fopen_checked(outname, FOPEN_WB, &outfile))) {
      goto WriteFam_ret_OPEN_FAIL;
    }
    uintptr_t* pheno_nm = nullptr;
    uintptr_t* pheno_cc = nullptr;
    double* pheno_qt = nullptr;
    // .fam files don't support categorical phenotypes
    const uint32_t pheno_idx = FirstCcOrQtPhenoIdx(pheno_cols, pheno_ct);
    if (pheno_idx != UINT32_MAX) {
      const PhenoDtype type_code = pheno_cols[pheno_idx].type_code;
      pheno_nm = pheno_cols[pheno_idx].nonmiss;
      if (type_code == kPhenoDtypeCc) {
        pheno_cc = pheno_cols[pheno_idx].data.cc;
      } else {
        pheno_qt = pheno_cols[pheno_idx].data.qt;
      }
    }
    const uint32_t lomp_slen = strlen(legacy_output_missing_pheno);

    // possible todo: warning if two sample IDs only differ in SID?  (check for
    // this if any file is being exported that can't have a SID column)
    const char* sample_ids = piip->sii.sample_ids;
    const char* paternal_ids = piip->parental_id_info.paternal_ids;
    const char* maternal_ids = piip->parental_id_info.maternal_ids;
    const uintptr_t max_sample_id_blen = piip->sii.max_sample_id_blen;
    const uintptr_t max_paternal_id_blen = piip->parental_id_info.max_paternal_id_blen;
    const uintptr_t max_maternal_id_blen = piip->parental_id_info.max_maternal_id_blen;
    uintptr_t sample_uidx_base = 0;
    uintptr_t cur_bits = sample_include[0];
    uint32_t sample_uidx2 = 0;
    char* write_iter = g_textbuf;
    char* textbuf_flush = &(write_iter[kMaxMediumLine]);
    // not really necessary to make sample_uidx increment dependent on
    // new_sample_idx_to_old == nullptr
    for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
      uintptr_t sample_uidx;
      if (!new_sample_idx_to_old) {
        sample_uidx = BitIter1(sample_include, &sample_uidx_base, &cur_bits);
      } else {
        do {
          sample_uidx = new_sample_idx_to_old[sample_uidx2++];
        } while (!IsSet(sample_include, sample_uidx));
      }
      const char* cur_sample_id = &(sample_ids[max_sample_id_blen * sample_uidx]);
      if (delim == '\t') {
        write_iter = strcpya(write_iter, cur_sample_id);
      } else {
        const char* fid_end = AdvToDelim(cur_sample_id, '\t');
        write_iter = memcpyax(write_iter, cur_sample_id, fid_end - cur_sample_id, delim);
        write_iter = strcpya(write_iter, &(fid_end[1]));
      }
      *write_iter++ = delim;
      write_iter = strcpyax(write_iter, &(paternal_ids[max_paternal_id_blen * sample_uidx]), delim);
      write_iter = strcpyax(write_iter, &(maternal_ids[max_maternal_id_blen * sample_uidx]), delim);
      *write_iter++ = Sexchar(sex_nm, sex_male, sample_uidx);
      *write_iter++ = delim;
      if ((!pheno_nm) || (!IsSet(pheno_nm, sample_uidx))) {
        write_iter = memcpya(write_iter, legacy_output_missing_pheno, lomp_slen);
      } else if (pheno_cc) {
        // do we want to allow user to force 0/1 output?
        *write_iter++ = '1' + IsSet(pheno_cc, sample_uidx);
      } else {
        write_iter = dtoa_g(pheno_qt[sample_uidx], write_iter);
      }
      AppendBinaryEoln(&write_iter);
      if (unlikely(fwrite_ck(textbuf_flush, outfile, &write_iter))) {
        goto WriteFam_ret_WRITE_FAIL;
      }
    }
    if (unlikely(fclose_flush_null(textbuf_flush, write_iter, &outfile))) {
      goto WriteFam_ret_WRITE_FAIL;
    }
  }
  while (0) {
  WriteFam_ret_OPEN_FAIL:
    reterr = kPglRetOpenFail;
    break;
  WriteFam_ret_WRITE_FAIL:
    reterr = kPglRetWriteFail;
    break;
  }
  fclose_cond(outfile);
  return reterr;
}

uint32_t DataFidColIsRequired(const uintptr_t* sample_include, const SampleIdInfo* siip, uint32_t sample_ct, uint32_t maybe_modifier) {
  if (maybe_modifier & 2) {
    return 1;
  }
  if ((!(maybe_modifier & 1)) || (!(siip->flags & kfSampleIdFidPresent))) {
    return 0;
  }
  const char* sample_ids = siip->sample_ids;
  const uintptr_t max_sample_id_blen = siip->max_sample_id_blen;
  uintptr_t sample_uidx_base = 0;
  uintptr_t cur_bits = sample_include[0];
  for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
    const uintptr_t sample_uidx = BitIter1(sample_include, &sample_uidx_base, &cur_bits);
    if (!memequal_sk(&(sample_ids[sample_uidx * max_sample_id_blen]), "0\t")) {
      return 1;
    }
  }
  return 0;
}

uint32_t DataSidColIsRequired(const uintptr_t* sample_include, const char* sids, uint32_t sample_ct, uint32_t max_sid_blen, uint32_t maybe_modifier) {
  // note that MAYBESID and SID can both be set
  if (maybe_modifier & 2) {
    return 1;
  }
  if (sids && (maybe_modifier & 1)) {
    uintptr_t sample_uidx_base = 0;
    uintptr_t cur_bits = sample_include[0];
    for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
      const uintptr_t sample_uidx = BitIter1(sample_include, &sample_uidx_base, &cur_bits);
      if (!strequal_k_unsafe(&(sids[sample_uidx * max_sid_blen]), "0")) {
        return 1;
      }
    }
  }
  return 0;
}

uint32_t DataParentalColsAreRequired(const uintptr_t* sample_include, const SampleIdInfo* siip, const ParentalIdInfo* parental_id_infop, uint32_t sample_ct, uint32_t maybe_modifier) {
  if (maybe_modifier & 2) {
    return 1;
  }
  if ((!(maybe_modifier & 1)) || (!(siip->flags & kfSampleIdParentsPresent))) {
    return 0;
  }
  const char* paternal_ids = parental_id_infop->paternal_ids;
  const char* maternal_ids = parental_id_infop->maternal_ids;
  const uintptr_t max_paternal_id_blen = parental_id_infop->max_paternal_id_blen;
  const uintptr_t max_maternal_id_blen = parental_id_infop->max_maternal_id_blen;
  uintptr_t sample_uidx_base = 0;
  uintptr_t cur_bits = sample_include[0];
  for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
    const uintptr_t sample_uidx = BitIter1(sample_include, &sample_uidx_base, &cur_bits);
    if ((!strequal_k_unsafe(&(paternal_ids[sample_uidx * max_paternal_id_blen]), "0")) || (!strequal_k_unsafe(&(maternal_ids[sample_uidx * max_maternal_id_blen]), "0"))) {
      return 1;
    }
  }
  return 0;
}

char* AppendPhenoStr(const PhenoCol* pheno_col, const char* output_missing_pheno, uint32_t omp_slen, uint32_t sample_uidx, char* write_iter) {
  const PhenoDtype type_code = pheno_col->type_code;
  if (type_code <= kPhenoDtypeQt) {
    if (!IsSet(pheno_col->nonmiss, sample_uidx)) {
      write_iter = memcpya(write_iter, output_missing_pheno, omp_slen);
    } else if (type_code == kPhenoDtypeCc) {
      *write_iter++ = '1' + IsSet(pheno_col->data.cc, sample_uidx);
    } else {
      write_iter = dtoa_g(pheno_col->data.qt[sample_uidx], write_iter);
    }
  } else {
    write_iter = strcpya(write_iter, pheno_col->category_names[pheno_col->data.cat[sample_uidx]]);
  }
  return write_iter;
}

char* AppendPhenoStrEx(const PhenoCol* pheno_col, const char* output_missing_pheno, uint32_t omp_slen, uint32_t sample_uidx, char ctrl_char, char* write_iter) {
  const PhenoDtype type_code = pheno_col->type_code;
  if (type_code <= kPhenoDtypeQt) {
    if (!IsSet(pheno_col->nonmiss, sample_uidx)) {
      write_iter = memcpya(write_iter, output_missing_pheno, omp_slen);
    } else if (type_code == kPhenoDtypeCc) {
      *write_iter++ = ctrl_char + IsSet(pheno_col->data.cc, sample_uidx);
    } else {
      write_iter = dtoa_g(pheno_col->data.qt[sample_uidx], write_iter);
    }
  } else {
    write_iter = strcpya(write_iter, pheno_col->category_names[pheno_col->data.cat[sample_uidx]]);
  }
  return write_iter;
}

PglErr WritePsam(const char* outname, const uintptr_t* sample_include, const SampleIdInfo* siip, const ParentalIdInfo* parental_id_infop, const uintptr_t* sex_nm, const uintptr_t* sex_male, const PhenoCol* pheno_cols, const char* pheno_names, const uint32_t* new_sample_idx_to_old, const char* output_missing_pheno, uint32_t sample_ct, uint32_t pheno_ct, uintptr_t max_pheno_name_blen, PvarPsamFlags pvar_psam_flags, uint32_t psam_01) {
  FILE* outfile = nullptr;
  PglErr reterr = kPglRetSuccess;
  {
    if (unlikely(fopen_checked(outname, FOPEN_WB, &outfile))) {
      goto WritePsam_ret_OPEN_FAIL;
    }
    const uint32_t omp_slen = strlen(output_missing_pheno);

    char* textbuf_flush = &(g_textbuf[kMaxMediumLine]);

    const char* sample_ids = siip->sample_ids;
    const char* sids = siip->sids;
    const char* paternal_ids = parental_id_infop->paternal_ids;
    const char* maternal_ids = parental_id_infop->maternal_ids;
    const uintptr_t max_sample_id_blen = siip->max_sample_id_blen;
    const uintptr_t max_sid_blen = siip->max_sid_blen;
    const uintptr_t max_paternal_id_blen = parental_id_infop->max_paternal_id_blen;
    const uintptr_t max_maternal_id_blen = parental_id_infop->max_maternal_id_blen;
    const uint32_t write_fid = DataFidColIsRequired(sample_include, siip, sample_ct, pvar_psam_flags / kfPsamColMaybefid);
    const uint32_t write_sid = DataSidColIsRequired(sample_include, sids, sample_ct, max_sid_blen, pvar_psam_flags / kfPsamColMaybesid);
    const uint32_t write_parents = DataParentalColsAreRequired(sample_include, siip, parental_id_infop, sample_ct, pvar_psam_flags / kfPsamColMaybeparents);
    const uint32_t write_sex = (pvar_psam_flags / kfPsamColSex) & 1;
    const uint32_t write_empty_pheno = (pvar_psam_flags & kfPsamColPheno1) && (!pheno_ct);
    const uint32_t write_phenos = (pvar_psam_flags & (kfPsamColPheno1 | kfPsamColPhenos)) && pheno_ct;
    if (write_phenos && (!(pvar_psam_flags & kfPsamColPhenos))) {
      pheno_ct = 1;
    }
    char* write_iter = g_textbuf;
    *write_iter++ = '#';
    if (write_fid) {
      write_iter = strcpya_k(write_iter, "FID\t");
    }
    write_iter = strcpya_k(write_iter, "IID");
    if (write_sid) {
      write_iter = strcpya_k(write_iter, "\tSID");
    }
    if (write_parents) {
      write_iter = strcpya_k(write_iter, "\tPAT\tMAT");
    }
    if (write_sex) {
      write_iter = strcpya_k(write_iter, "\tSEX");
    }
    if (write_phenos) {
      for (uint32_t pheno_idx = 0; pheno_idx != pheno_ct; ++pheno_idx) {
        *write_iter++ = '\t';
        const char* cur_pheno_name = &(pheno_names[pheno_idx * max_pheno_name_blen]);
        const uint32_t cur_pheno_name_slen = strlen(cur_pheno_name);
        if (strequal_k(cur_pheno_name, "SEX", cur_pheno_name_slen)) {
          if (unlikely(write_sex)) {
            logerrputs("Error: .psam file cannot have both a regular SEX column and a phenotype named\n'SEX'.  Exclude or rename one of these columns.\n");
            goto WritePsam_ret_INCONSISTENT_INPUT;
          }
          // does this phenotype column conform to the SEX column format?
          // case/control is always ok, but quantitative or categorical needs
          // to be checked
          const PhenoCol* sex_col = &(pheno_cols[pheno_idx]);
          if (sex_col->type_code != kPhenoDtypeCc) {
            // could bitwise-and sample_include and pheno_nm before the loop
            const uintptr_t* pheno_nm = sex_col->nonmiss;
            uintptr_t sample_uidx_base = 0;
            uintptr_t cur_bits = sample_include[0];
            if (sex_col->type_code == kPhenoDtypeQt) {
              const double* pheno_vals = sex_col->data.qt;
              for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
                const uintptr_t sample_uidx = BitIter1(sample_include, &sample_uidx_base, &cur_bits);
                if (IsSet(pheno_nm, sample_uidx)) {
                  const double dxx = pheno_vals[sample_uidx];
                  // tolerate '-9' and '0' as missing values, and anything in
                  // [1, 2] (could be reasonable to represent XXY, etc. with
                  // decimals).
                  if (unlikely(((dxx < 1.0) && (dxx != -9.0) && (dxx != 0.0)) || (dxx > 2.0))) {
                    logerrputs("Error: .psam numeric SEX values are expected to be in {-9, 0, 1, 2}.\n");
                    goto WritePsam_ret_INCONSISTENT_INPUT;
                  }
                }
              }
            } else {
              assert(sex_col->type_code == kPhenoDtypeCat);
              const uint32_t nonnull_cat_ct = sex_col->nonnull_category_ct;
              if (nonnull_cat_ct) {
                const char* const* cur_category_names = sex_col->category_names;
                // tolerate 'M' and 'm' being present simultaneously, etc.
                uint32_t male_cat_idx1 = 0;
                uint32_t male_cat_idx2 = 0;
                uint32_t female_cat_idx1 = 0;
                uint32_t female_cat_idx2 = 0;
                for (uint32_t cat_idx = 1; cat_idx <= nonnull_cat_ct; ++cat_idx) {
                  const char* cur_cat_name = cur_category_names[cat_idx];
                  if (!cur_cat_name[1]) {
                    uint32_t first_char_code = ctou32(cur_cat_name[0]);
                    first_char_code &= 0xdf;
                    if (first_char_code == 70) {
                      if (!female_cat_idx1) {
                        female_cat_idx1 = cat_idx;
                      } else {
                        female_cat_idx2 = cat_idx;
                      }
                    } else if (first_char_code == 77) {
                      if (!male_cat_idx1) {
                        male_cat_idx1 = cat_idx;
                      } else {
                        male_cat_idx2 = cat_idx;
                      }
                    }
                  }
                }
                if (S_CAST(uint32_t, (male_cat_idx1 != 0) + (male_cat_idx2 != 0) + (female_cat_idx1 != 0) + (female_cat_idx2 != 0)) < nonnull_cat_ct) {
                  const uint32_t* pheno_vals = sex_col->data.cat;
                  for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
                    const uintptr_t sample_uidx = BitIter1(sample_include, &sample_uidx_base, &cur_bits);
                    if (IsSet(pheno_nm, sample_uidx)) {
                      const uint32_t cur_cat_idx = pheno_vals[sample_uidx];
                      if (unlikely((cur_cat_idx != male_cat_idx1) && (cur_cat_idx != female_cat_idx1) && (cur_cat_idx != male_cat_idx2) && (cur_cat_idx != female_cat_idx2))) {
                        logerrputs("Error: .psam alphabetic SEX values are expected to be in {'F', 'f', 'M', 'm'}.\n");
                        goto WritePsam_ret_INCONSISTENT_INPUT;
                      }
                    }
                  }
                }
              }
            }
          }
        }
        write_iter = memcpya(write_iter, cur_pheno_name, cur_pheno_name_slen);
        if (unlikely(fwrite_ck(textbuf_flush, outfile, &write_iter))) {
          goto WritePsam_ret_WRITE_FAIL;
        }
      }
    } else if (write_empty_pheno) {
      write_iter = strcpya_k(write_iter, "\tPHENO1");
    }
    AppendBinaryEoln(&write_iter);

    const char ctrl_char = '1' - psam_01;
    uintptr_t sample_uidx_base = 0;
    uintptr_t cur_bits = sample_include[0];
    uint32_t sample_uidx2 = 0;
    // not really necessary to make sample_uidx increment dependent on
    // new_sample_idx_to_old == nullptr
    for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
      uintptr_t sample_uidx;
      if (!new_sample_idx_to_old) {
        sample_uidx = BitIter1(sample_include, &sample_uidx_base, &cur_bits);
      } else {
        do {
          sample_uidx = new_sample_idx_to_old[sample_uidx2++];
        } while (!IsSet(sample_include, sample_uidx));
      }
      write_iter = AppendXid(sample_ids, sids, write_fid, write_sid, max_sample_id_blen, max_sid_blen, sample_uidx, write_iter);
      if (write_parents) {
        *write_iter++ = '\t';
        write_iter = strcpyax(write_iter, &(paternal_ids[max_paternal_id_blen * sample_uidx]), '\t');
        write_iter = strcpya(write_iter, &(maternal_ids[max_maternal_id_blen * sample_uidx]));
      }
      if (write_sex) {
        *write_iter++ = '\t';
        if (IsSet(sex_nm, sample_uidx)) {
          *write_iter++ = '2' - IsSet(sex_male, sample_uidx);
        } else {
          // this is better than '0' since it allows the raw column to be used
          // as --covar input
          // (can't do this for .fam export, though: not worth the
          // compatibility issues)
          write_iter = strcpya_k(write_iter, "NA");
        }
      }
      if (write_phenos) {
        for (uint32_t pheno_idx = 0; pheno_idx != pheno_ct; ++pheno_idx) {
          *write_iter++ = '\t';
          write_iter = AppendPhenoStrEx(&(pheno_cols[pheno_idx]), output_missing_pheno, omp_slen, sample_uidx, ctrl_char, write_iter);
          if (unlikely(fwrite_ck(textbuf_flush, outfile, &write_iter))) {
            goto WritePsam_ret_WRITE_FAIL;
          }
        }
      } else {
        if (write_empty_pheno) {
          *write_iter++ = '\t';
          write_iter = memcpya(write_iter, output_missing_pheno, omp_slen);
        }
        if (unlikely(fwrite_ck(textbuf_flush, outfile, &write_iter))) {
          goto WritePsam_ret_WRITE_FAIL;
        }
      }
      AppendBinaryEoln(&write_iter);
    }
    if (unlikely(fclose_flush_null(textbuf_flush, write_iter, &outfile))) {
      goto WritePsam_ret_WRITE_FAIL;
    }
  }
  while (0) {
  WritePsam_ret_OPEN_FAIL:
    reterr = kPglRetOpenFail;
    break;
  WritePsam_ret_WRITE_FAIL:
    reterr = kPglRetWriteFail;
    break;
  WritePsam_ret_INCONSISTENT_INPUT:
    reterr = kPglRetInconsistentInput;
    break;
  }
  fclose_cond(outfile);
  return reterr;
}

/*
// unaligned accesses here.
void BitvecPermute(const uintptr_t* bitvec, const uint32_t* new_sample_idx_to_old, uint32_t sample_ct, unsigned char* writebuf) {
  const uint32_t sample_ctl_m1 = BitCtToWordCt(sample_ct) - 1;
  uint32_t widx = 0;
  uint32_t cur_word_entry_ct = kBitsPerWord;
  const uint32_t* new_sample_idx_to_old_base = new_sample_idx_to_old;
  uintptr_t* writebuf_walias = (uintptr_t*)writebuf;
  while (1) {
    if (widx == sample_ctl_m1) {
      cur_word_entry_ct = 1 + ((sample_ct - 1) % kBitsPerWord);
    }
    uintptr_t cur_word = 0;
    for (uint32_t uii = 0; uii != cur_word_entry_ct; ++uii) {
      cur_word |= IsSet(bitvec, new_sample_idx_to_old_base[uii]) << uii;
    }
    if (widx == sample_ctl_m1) {
      memcpy(&(writebuf_walias[widx]), &cur_word, (cur_word_entry_ct + (CHAR_BIT - 1)) / CHAR_BIT);
      return;
    }
    writebuf_walias[widx++] = cur_word;
    new_sample_idx_to_old_base = &(new_sample_idx_to_old_base[kBitsPerWord]);
  }
}
*/

// Now assumes trailing bits of genovec have been zeroed out.
// writebuf need not be word-aligned.
void GenovecPermute(const uintptr_t* genovec, const uint32_t* old_sample_idx_to_new, uint32_t sample_ct, unsigned char* writebuf) {
  const uintptr_t most_common_geno_word = MostCommonGenoUnsafe(genovec, sample_ct) * kMask5555;
  const uint32_t sample_ctl2_m1 = NypCtToWordCt(sample_ct) - 1;
  // er, this is probably suboptimal in no-unaligned case...
  for (uint32_t widx = 0; widx != sample_ctl2_m1; ++widx) {
    CopyToUnalignedOffsetW(writebuf, &most_common_geno_word, widx);
  }
  const uint32_t trailing_bit_ct = 2 * ModNz(sample_ct, kBitsPerWordD2);
  SubwordStore(bzhi_max(most_common_geno_word, trailing_bit_ct), DivUp(trailing_bit_ct, CHAR_BIT), &(writebuf[sample_ctl2_m1 * kBytesPerWord]));

  for (uint32_t widx = 0; ; ++widx) {
    uintptr_t geno_word_xor;
    if (widx >= sample_ctl2_m1) {
      if (widx > sample_ctl2_m1) {
        return;
      }
      geno_word_xor = bzhi_max(most_common_geno_word ^ genovec[widx], trailing_bit_ct);
    } else {
      geno_word_xor = most_common_geno_word ^ genovec[widx];
    }
    if (!geno_word_xor) {
      continue;
    }
    const uint32_t* cur_old_sample_idx_to_new = &(old_sample_idx_to_new[widx * kBitsPerWordD2]);
    do {
      const uint32_t bit_read_shift_ct = ctzw(geno_word_xor) & (kBitsPerWord - 2);
      const uintptr_t cur_geno_xor = (geno_word_xor >> bit_read_shift_ct) & 3;
      const uint32_t new_sample_idx = cur_old_sample_idx_to_new[bit_read_shift_ct / 2];
      const uint32_t new_byte_idx = new_sample_idx / 4;
      const uint32_t bit_write_shift_ct = 2 * (new_sample_idx % 4);
      // Value has been preset to most_common_geno, so if we xor it with
      // (most_common_geno ^ actual_geno), the result is actual_geno.
      writebuf[new_byte_idx] ^= cur_geno_xor << bit_write_shift_ct;
      geno_word_xor &= (~(3 * k1LU)) << bit_read_shift_ct;
    } while (geno_word_xor);
  }
}

void GenovecPermuteSubset(const uintptr_t* genovec, const uintptr_t* sample_include, const uintptr_t* sample_include_interleaved_vec, const uint32_t* old_sample_uidx_to_new, uint32_t raw_sample_ct, uint32_t sample_ct, void* writebuf) {
  unsigned char* writebuf_uc = S_CAST(unsigned char*, writebuf);
  if (sample_ct == raw_sample_ct) {
    GenovecPermute(genovec, old_sample_uidx_to_new, sample_ct, writebuf_uc);
    return;
  }
  STD_ARRAY_DECL(uint32_t, 4, genocounts);
  GenoarrCountSubsetFreqs(genovec, sample_include_interleaved_vec, raw_sample_ct, sample_ct, genocounts);
  uintptr_t most_common_geno = 0;
  uint32_t most_common_geno_ct = genocounts[0];
  if (most_common_geno_ct * 2 < sample_ct) {
    for (uintptr_t cur_geno = 1; cur_geno != 4; ++cur_geno) {
      if (most_common_geno_ct < genocounts[cur_geno]) {
        most_common_geno = cur_geno;
        most_common_geno_ct = genocounts[cur_geno];
      }
    }
  }
  const uintptr_t most_common_geno_word = most_common_geno * kMask5555;
  const uint32_t sample_ctl2_m1 = NypCtToWordCt(sample_ct) - 1;
  for (uint32_t widx = 0; widx != sample_ctl2_m1; ++widx) {
    CopyToUnalignedOffsetW(writebuf_uc, &most_common_geno_word, widx);
  }
  const uint32_t write_trailing_bit_ct = 2 * ModNz(sample_ct, kBitsPerWordD2);
  SubwordStore(bzhi_max(most_common_geno_word, write_trailing_bit_ct), DivUp(write_trailing_bit_ct, CHAR_BIT), &(writebuf_uc[sample_ctl2_m1 * kBytesPerWord]));
  if (most_common_geno_ct == sample_ct) {
    return;
  }

  const uint32_t raw_sample_ctl2_m1 = NypCtToWordCt(raw_sample_ct) - 1;
  const Halfword* sample_include_alias = DowncastKWToHW(sample_include);
  for (uint32_t widx = 0; ; ++widx) {
    uintptr_t geno_word_xor;
    if (widx >= raw_sample_ctl2_m1) {
      if (widx > raw_sample_ctl2_m1) {
        return;
      }
      geno_word_xor = bzhi_max(most_common_geno_word ^ genovec[widx], 2 * ModNz(raw_sample_ct, kBitsPerWordD2));
    } else {
      geno_word_xor = most_common_geno_word ^ genovec[widx];
    }
    if (!geno_word_xor) {
      continue;
    }
    geno_word_xor &= UnpackHalfwordToWord(sample_include_alias[widx]) * 3;
    if (!geno_word_xor) {
      continue;
    }
    const uint32_t* cur_old_sample_uidx_to_new = &(old_sample_uidx_to_new[widx * kBitsPerWordD2]);
    do {
      const uint32_t bit_read_shift_ct = ctzw(geno_word_xor) & (kBitsPerWord - 2);
      const uintptr_t cur_geno_xor = (geno_word_xor >> bit_read_shift_ct) & 3;
      const uint32_t new_sample_idx = cur_old_sample_uidx_to_new[bit_read_shift_ct / 2];
      const uint32_t new_byte_idx = new_sample_idx / 4;
      const uint32_t bit_write_shift_ct = 2 * (new_sample_idx % 4);
      writebuf_uc[new_byte_idx] ^= cur_geno_xor << bit_write_shift_ct;
      geno_word_xor &= (~(3 * k1LU)) << bit_read_shift_ct;
    } while (geno_word_xor);
  }
}

// Revised phaseraw:
//   4 byte het_ct, 4 byte explicit_phasepresent_ct
//   first half, up to (1 + (het_ct / kBitsPerWord)) words
//   second half, rounded up to vector boundary
void UnpackHphase(const uintptr_t* __restrict all_hets, const uintptr_t* __restrict phaseraw, uint32_t raw_sample_ct, uintptr_t** phasepresent_ptr, uintptr_t* __restrict phaseinfo) {
  const uint32_t raw_sample_ctl = BitCtToWordCt(raw_sample_ct);
  const uint32_t het_ct = S_CAST(uint32_t, phaseraw[0]);
  const uintptr_t* aux2a = &(phaseraw[8 / kBytesPerWord]);
  if (!(aux2a[0] & 1)) {
    // phase always present
    *phasepresent_ptr = nullptr;
    ExpandBytearr(aux2a, all_hets, raw_sample_ctl, het_ct, 1, phaseinfo);
  } else {
    // bugfix (4 Mar 2018): need to pass raw_phasepresent_ct, not het_ct
#ifdef __LP64__
    const uint32_t raw_phasepresent_ct = phaseraw[0] >> 32;
#else
    const uint32_t raw_phasepresent_ct = phaseraw[1];
#endif
    const uintptr_t* aux2b = &(aux2a[1 + (het_ct / kBitsPerWord)]);
    ExpandBytearrNested(aux2b, aux2a, all_hets, raw_sample_ctl, raw_phasepresent_ct, 1, *phasepresent_ptr, phaseinfo);
  }
}

void UnpackHphaseSubset(const uintptr_t* __restrict all_hets, const uintptr_t* __restrict phaseraw, const uintptr_t* __restrict sample_include, uint32_t sample_ct, uintptr_t** phasepresent_ptr, uintptr_t* __restrict phaseinfo) {
  // const uint32_t raw_sample_ctl = BitCtToWordCt(raw_sample_ct);
  // const uint32_t het_ct = PopcountWords(all_hets, raw_sample_ctl);
  const uint32_t het_ct = S_CAST(uint32_t, phaseraw[0]);
  const uintptr_t* aux2a = &(phaseraw[8 / kBytesPerWord]);
  if (!(aux2a[0] & 1)) {
    // phase always present
    *phasepresent_ptr = nullptr;
    ExpandThenSubsetBytearr(aux2a, all_hets, sample_include, het_ct, sample_ct, 1, phaseinfo);
  } else {
    const uint32_t first_half_word_ct = 1 + (het_ct / kBitsPerWord);
    // const uint32_t raw_phasepresent_ct = PopcountWords(phaseraw, first_half_word_ct) - 1;
#ifdef __LP64__
    const uint32_t raw_phasepresent_ct = phaseraw[0] >> 32;
#else
    const uint32_t raw_phasepresent_ct = phaseraw[1];
#endif
    const uintptr_t* aux2b = &(aux2a[first_half_word_ct]);

    // see "if (explicit_phasepresent) {}" block in PgrGetRaw().  Could
    // change this convention.
    ExpandThenSubsetBytearrNested(aux2b, aux2a, all_hets, sample_include, sample_ct, raw_phasepresent_ct, 1, *phasepresent_ptr, phaseinfo);
  }
}

void UnpackAndPermuteHphase(const uintptr_t* __restrict all_hets, const uintptr_t* __restrict phaseraw, const uintptr_t* sample_include, const uint32_t* old_sample_uidx_to_new, uint32_t raw_sample_ct, uint32_t sample_ct, uintptr_t** phasepresent_ptr, uintptr_t* __restrict phaseinfo) {
  const uintptr_t* aux2a_iter = &(phaseraw[8 / kBytesPerWord]);
  const uint32_t* old_sample_uidx_to_new_iter = old_sample_uidx_to_new;
  const uint32_t raw_sample_ctl = BitCtToWordCt(raw_sample_ct);
  const uint32_t sample_ctl = BitCtToWordCt(sample_ct);
  uintptr_t aux2a_word = *aux2a_iter++;
  uint32_t read_idx_lowbits = 1;
  ZeroWArr(sample_ctl, phaseinfo);
  if (!(aux2a_word & 1)) {
    // phase always present
    *phasepresent_ptr = nullptr;
    for (uint32_t widx = 0; widx != raw_sample_ctl; ++widx) {
      uintptr_t new_phasepresent_word = all_hets[widx];
      const uint32_t read_idx_lowbits_end = read_idx_lowbits + PopcountWord(new_phasepresent_word);
      uintptr_t tmp_phaseinfo_input_word = aux2a_word >> read_idx_lowbits;
      if (read_idx_lowbits_end >= kBitsPerWord) {
        // always safe to read an extra word off the end
        aux2a_word = *aux2a_iter++;
        if (read_idx_lowbits) {
          tmp_phaseinfo_input_word |= aux2a_word << (kBitsPerWord - read_idx_lowbits);
        }
      }
      // no need to mask off top bits of tmp_phaseinfo_input_word
      read_idx_lowbits = read_idx_lowbits_end % kBitsPerWord;
      if (!sample_include) {
#ifdef USE_AVX2
        uintptr_t phaseinfo_bits_to_set = _pdep_u64(tmp_phaseinfo_input_word, new_phasepresent_word);
        while (phaseinfo_bits_to_set) {
          const uint32_t sample_uidx_lowbits = ctzw(phaseinfo_bits_to_set);
          const uint32_t new_sample_idx = old_sample_uidx_to_new_iter[sample_uidx_lowbits];
          SetBit(new_sample_idx, phaseinfo);
          phaseinfo_bits_to_set &= phaseinfo_bits_to_set - 1;
        }
#else
        while (new_phasepresent_word) {
          const uint32_t sample_uidx_lowbits = ctzw(new_phasepresent_word);
          if (tmp_phaseinfo_input_word & 1) {
            const uint32_t new_sample_idx = old_sample_uidx_to_new_iter[sample_uidx_lowbits];
            SetBit(new_sample_idx, phaseinfo);
          }
          tmp_phaseinfo_input_word >>= 1;
          new_phasepresent_word &= new_phasepresent_word - 1;
        }
#endif
      } else {
#ifdef USE_AVX2
        uintptr_t phaseinfo_bits_to_set = _pdep_u64(tmp_phaseinfo_input_word, new_phasepresent_word) & sample_include[widx];
        while (phaseinfo_bits_to_set) {
          const uint32_t sample_uidx_lowbits = ctzw(phaseinfo_bits_to_set);
          const uint32_t new_sample_idx = old_sample_uidx_to_new_iter[sample_uidx_lowbits];
          SetBit(new_sample_idx, phaseinfo);
          phaseinfo_bits_to_set &= phaseinfo_bits_to_set - 1;
        }
#else
        uintptr_t masked_phasepresent_word = new_phasepresent_word & sample_include[widx];
        while (masked_phasepresent_word) {
          const uint32_t sample_uidx_lowbits = ctzw(masked_phasepresent_word);
          const uintptr_t lowmask = (k1LU << sample_uidx_lowbits) - k1LU;
          if ((tmp_phaseinfo_input_word >> PopcountWord(new_phasepresent_word & lowmask)) & 1) {
            const uint32_t new_sample_idx = old_sample_uidx_to_new_iter[sample_uidx_lowbits];
            SetBit(new_sample_idx, phaseinfo);
          }
          masked_phasepresent_word &= masked_phasepresent_word - 1;
        }
#endif
      }
      old_sample_uidx_to_new_iter = &(old_sample_uidx_to_new_iter[kBitsPerWord]);
    }
    return;
  }
  uintptr_t* phasepresent = *phasepresent_ptr;
  const uint32_t het_ct = S_CAST(uint32_t, phaseraw[0]);
  const uintptr_t* phaseinfo_read_iter = &(phaseraw[(8 / kBytesPerWord) + 1 + (het_ct / kBitsPerWord)]);
  uintptr_t phaseinfo_read_word = *phaseinfo_read_iter++;
  uint32_t phaseinfo_read_idx_lowbits = 0;
  ZeroWArr(sample_ctl, phasepresent);
  for (uint32_t widx = 0; widx != raw_sample_ctl; ++widx) {
    uintptr_t geno_hets = all_hets[widx];
    if (geno_hets) {
      const uint32_t read_idx_lowbits_end = read_idx_lowbits + PopcountWord(geno_hets);
      uintptr_t tmp_phasepresent_input_word = aux2a_word >> read_idx_lowbits;
      if (read_idx_lowbits_end >= kBitsPerWord) {
        // always safe to read an extra word off the end, when
        // read_idx_lowbits_end == kBitsPerWord and we're at the last word
        aux2a_word = *aux2a_iter++;
        if (read_idx_lowbits) {
          tmp_phasepresent_input_word |= aux2a_word << (kBitsPerWord - read_idx_lowbits);
        }
      }
      tmp_phasepresent_input_word = bzhi_max(tmp_phasepresent_input_word, read_idx_lowbits_end - read_idx_lowbits);
      read_idx_lowbits = read_idx_lowbits_end % kBitsPerWord;
      if (tmp_phasepresent_input_word) {
        const uint32_t read_phasepresent_ct = PopcountWord(tmp_phasepresent_input_word);
        uintptr_t tmp_phaseinfo_input_word;
        // avoid reading off end of phaseinfo here
        if (phaseinfo_read_idx_lowbits != kBitsPerWord) {
          const uint32_t phaseinfo_read_idx_lowbits_end = phaseinfo_read_idx_lowbits + read_phasepresent_ct;
          tmp_phaseinfo_input_word = phaseinfo_read_word >> phaseinfo_read_idx_lowbits;
          if (phaseinfo_read_idx_lowbits_end < kBitsPerWord) {
            phaseinfo_read_idx_lowbits = phaseinfo_read_idx_lowbits_end;
          } else {
            phaseinfo_read_word = *phaseinfo_read_iter++;
            if (phaseinfo_read_idx_lowbits) {
              tmp_phaseinfo_input_word |= phaseinfo_read_word << (kBitsPerWord - phaseinfo_read_idx_lowbits);
            }
            phaseinfo_read_idx_lowbits = phaseinfo_read_idx_lowbits_end - kBitsPerWord;
          }
        } else {
          // special case, can't right-shift 64
          phaseinfo_read_word = *phaseinfo_read_iter++;
          phaseinfo_read_idx_lowbits = read_phasepresent_ct;
          tmp_phaseinfo_input_word = phaseinfo_read_word;
        }
        // no need to mask off top bits of tmp_phaseinfo_input_word
        if (!sample_include) {
#ifdef USE_AVX2
          for (uintptr_t phasepresent_bits_to_set = _pdep_u64(tmp_phasepresent_input_word, geno_hets); ; ) {
            const uint32_t new_sample_idx = old_sample_uidx_to_new_iter[ctzw(phasepresent_bits_to_set)];
            const uint32_t new_sample_widx = new_sample_idx / kBitsPerWord;
            const uint32_t new_sample_lowbits = new_sample_idx % kBitsPerWord;
            const uintptr_t shifted_bit = k1LU << new_sample_lowbits;
            phasepresent[new_sample_widx] |= shifted_bit;
            if (tmp_phaseinfo_input_word & 1) {
              phaseinfo[new_sample_widx] |= shifted_bit;
            }
            // branchless version doesn't seem to be any better here; probably
            // due to additional random memory access.
            // phaseinfo[new_sample_widx] |= (tmp_phaseinfo_input_word & 1) << new_sample_lowbits;

            phasepresent_bits_to_set &= phasepresent_bits_to_set - 1;
            if (!phasepresent_bits_to_set) {
              break;
            }
            tmp_phaseinfo_input_word >>= 1;
          }
#else
          for (; ; tmp_phasepresent_input_word >>= 1) {
            if (tmp_phasepresent_input_word & 1) {
              const uint32_t new_sample_idx = old_sample_uidx_to_new_iter[ctzw(geno_hets)];
              const uint32_t new_sample_widx = new_sample_idx / kBitsPerWord;
              const uint32_t new_sample_lowbits = new_sample_idx % kBitsPerWord;
              const uintptr_t shifted_bit = k1LU << new_sample_lowbits;
              phasepresent[new_sample_widx] |= shifted_bit;
              if (tmp_phaseinfo_input_word & 1) {
                phaseinfo[new_sample_widx] |= shifted_bit;
              }
              if (tmp_phasepresent_input_word == 1) {
                break;
              }
              tmp_phaseinfo_input_word >>= 1;
            }
            geno_hets &= geno_hets - 1;
          }
#endif
        } else {
          const uintptr_t sample_include_word = sample_include[widx];
#ifdef USE_AVX2
          const uintptr_t phasepresent_word_expanded = _pdep_u64(tmp_phasepresent_input_word, geno_hets);
          uintptr_t phasepresent_bits_to_set = phasepresent_word_expanded & sample_include_word;
          if (phasepresent_bits_to_set) {
            // tmp_phaseinfo_input_word gives us the phasing state of the
            // positions in phasepresent_word_expanded.
            // However, we're only iterating over the positions in
            // (phasepresent_word_expanded & sample_include_word).
            // (can replace sample_include_word with phasepresent_bits_to_set
            // in this expression)
            uintptr_t collapsed_phaseinfo_input_word = _pext_u64(tmp_phaseinfo_input_word, _pext_u64(sample_include_word, phasepresent_word_expanded));
            while (1) {
              const uint32_t new_sample_idx = old_sample_uidx_to_new_iter[ctzw(phasepresent_bits_to_set)];
              const uint32_t new_sample_widx = new_sample_idx / kBitsPerWord;
              const uint32_t new_sample_lowbits = new_sample_idx % kBitsPerWord;
              const uintptr_t shifted_bit = k1LU << new_sample_lowbits;
              phasepresent[new_sample_widx] |= shifted_bit;
              if (collapsed_phaseinfo_input_word & 1) {
                phaseinfo[new_sample_widx] |= shifted_bit;
              }

              phasepresent_bits_to_set &= phasepresent_bits_to_set - 1;
              if (!phasepresent_bits_to_set) {
                break;
              }
              collapsed_phaseinfo_input_word >>= 1;
            }
          }
#else
          for (; ; tmp_phasepresent_input_word >>= 1) {
            if (tmp_phasepresent_input_word & 1) {
              const uintptr_t geno_hets_lowbit = geno_hets & (-geno_hets);
              if (sample_include_word & geno_hets_lowbit) {
                const uint32_t sample_uidx_lowbits = ctzw(geno_hets_lowbit);
                const uint32_t new_sample_idx = old_sample_uidx_to_new_iter[sample_uidx_lowbits];
                const uint32_t new_sample_widx = new_sample_idx / kBitsPerWord;
                const uint32_t new_sample_lowbits = new_sample_idx % kBitsPerWord;
                const uintptr_t shifted_bit = k1LU << new_sample_lowbits;
                phasepresent[new_sample_widx] |= shifted_bit;
                if (tmp_phaseinfo_input_word & 1) {
                  phaseinfo[new_sample_widx] |= shifted_bit;
                }
              }
              if (tmp_phasepresent_input_word == 1) {
                break;
              }
              tmp_phaseinfo_input_word >>= 1;
            }
            geno_hets &= geno_hets - 1;
          }
#endif
        }
      }
    }
    old_sample_uidx_to_new_iter = &(old_sample_uidx_to_new_iter[kBitsPerWord]);
  }
}


// these also work on dphaseraw
void CopyDosage(const uintptr_t* __restrict read_dosagepresent, const Dosage* read_dosagevals, uint32_t raw_sample_ct, uint32_t dosage_ct, uintptr_t* __restrict write_dosagepresent, Dosage* write_dosagevals, uint32_t* write_dosage_ct_ptr) {
  const uint32_t raw_sample_ctl = BitCtToWordCt(raw_sample_ct);
  *write_dosage_ct_ptr = dosage_ct;
  memcpy(write_dosagepresent, read_dosagepresent, raw_sample_ctl * sizeof(intptr_t));
  memcpy(write_dosagevals, read_dosagevals, dosage_ct * sizeof(Dosage));
}

uint32_t CopyAndPermute8bit(const uintptr_t* __restrict sample_include, const uintptr_t* __restrict src_subset, const void* __restrict src_vals, const uint32_t* __restrict old_sample_uidx_to_new, uint32_t new_sample_ct, uint32_t val_ct, uintptr_t* __restrict dst_subset, void* __restrict dst_vals) {
  const uint32_t new_sample_ctl = BitCtToWordCt(new_sample_ct);
  ZeroWArr(new_sample_ctl, dst_subset);
  const unsigned char* src_vals_uc = S_CAST(const unsigned char*, src_vals);
  unsigned char* dst_vals_uc = S_CAST(unsigned char*, dst_vals);

  uintptr_t cur_bits = src_subset[0];
  uint32_t new_val_ct;
  if (!sample_include) {
    uintptr_t old_sample_uidx_base = 0;
    for (uint32_t old_val_idx = 0; old_val_idx != val_ct; ++old_val_idx) {
      const uint32_t old_sample_uidx = BitIter1(src_subset, &old_sample_uidx_base, &cur_bits);
      const uint32_t new_sample_idx = old_sample_uidx_to_new[old_sample_uidx];
      SetBit(new_sample_idx, dst_subset);
      dst_vals_uc[new_sample_idx] = src_vals_uc[old_val_idx];
    }
    new_val_ct = val_ct;
  } else {
    uintptr_t widx = 0;
    new_val_ct = 0;
    for (uint32_t old_val_idx = 0; old_val_idx != val_ct; ++old_val_idx) {
      const uintptr_t old_sample_uidx_lowbit = BitIter1y(src_subset, &widx, &cur_bits);
      if (!(sample_include[widx] & old_sample_uidx_lowbit)) {
        continue;
      }
      const uint32_t old_sample_uidx = widx * kBitsPerWord + ctzw(old_sample_uidx_lowbit);
      const uint32_t new_sample_idx = old_sample_uidx_to_new[old_sample_uidx];
      SetBit(new_sample_idx, dst_subset);
      dst_vals_uc[new_sample_idx] = src_vals_uc[old_val_idx];
      ++new_val_ct;
    }
  }
  uintptr_t new_sample_idx_base = 0;
  cur_bits = dst_subset[0];
  for (uint32_t new_val_idx = 0; new_val_idx != new_val_ct; ++new_val_idx) {
    const uint32_t new_sample_idx = BitIter1(dst_subset, &new_sample_idx_base, &cur_bits);
    dst_vals_uc[new_val_idx] = dst_vals_uc[new_sample_idx];
  }
  return new_val_ct;
}

uint32_t CopyAndPermute16bit(const uintptr_t* __restrict sample_include, const uintptr_t* __restrict src_subset, const void* __restrict src_vals, const uint32_t* __restrict old_sample_uidx_to_new, uint32_t new_sample_ct, uint32_t val_ct, uintptr_t* __restrict dst_subset, void* __restrict dst_vals) {
  const uint32_t new_sample_ctl = BitCtToWordCt(new_sample_ct);
  ZeroWArr(new_sample_ctl, dst_subset);
  const uint16_t* src_vals_u16 = S_CAST(const uint16_t*, src_vals);
  uint16_t* dst_vals_u16 = S_CAST(uint16_t*, dst_vals);

  uintptr_t cur_bits = src_subset[0];
  uint32_t new_val_ct;
  if (!sample_include) {
    uintptr_t old_sample_uidx_base = 0;
    for (uint32_t old_val_idx = 0; old_val_idx != val_ct; ++old_val_idx) {
      const uint32_t old_sample_uidx = BitIter1(src_subset, &old_sample_uidx_base, &cur_bits);
      const uint32_t new_sample_idx = old_sample_uidx_to_new[old_sample_uidx];
      SetBit(new_sample_idx, dst_subset);
      dst_vals_u16[new_sample_idx] = src_vals_u16[old_val_idx];
    }
    new_val_ct = val_ct;
  } else {
    uintptr_t widx = 0;
    new_val_ct = 0;
    for (uint32_t old_val_idx = 0; old_val_idx != val_ct; ++old_val_idx) {
      const uintptr_t old_sample_uidx_lowbit = BitIter1y(src_subset, &widx, &cur_bits);
      if (!(sample_include[widx] & old_sample_uidx_lowbit)) {
        continue;
      }
      const uint32_t old_sample_uidx = widx * kBitsPerWord + ctzw(old_sample_uidx_lowbit);
      const uint32_t new_sample_idx = old_sample_uidx_to_new[old_sample_uidx];
      SetBit(new_sample_idx, dst_subset);
      dst_vals_u16[new_sample_idx] = src_vals_u16[old_val_idx];
      ++new_val_ct;
    }
  }
  uintptr_t new_sample_idx_base = 0;
  cur_bits = dst_subset[0];
  for (uint32_t new_val_idx = 0; new_val_idx != new_val_ct; ++new_val_idx) {
    const uint32_t new_sample_idx = BitIter1(dst_subset, &new_sample_idx_base, &cur_bits);
    dst_vals_u16[new_val_idx] = dst_vals_u16[new_sample_idx];
  }
  return new_val_ct;
}

uint32_t Dense8bitToSparse(const uintptr_t* __restrict set, uint32_t sample_ctl, void* __restrict vals) {
  unsigned char* vals_uc = S_CAST(unsigned char*, vals);
  uint32_t write_idx = 0;
  for (uint32_t widx = 0; widx != sample_ctl; ++widx) {
    uintptr_t set_word = set[widx];
    if (!set_word) {
      continue;
    }
    unsigned char* cur_vals_read = &(vals_uc[widx * kBitsPerWord]);
    do {
      const uint32_t sample_idx_lowbits = ctzw(set_word);
      vals_uc[write_idx++] = cur_vals_read[sample_idx_lowbits];
      set_word &= set_word - 1;
    } while (set_word);
  }
  return write_idx;
}

uint32_t Dense16bitToSparse(const uintptr_t* __restrict set, uint32_t sample_ctl, void* __restrict vals) {
  uint16_t* vals_u16 = S_CAST(uint16_t*, vals);
  uint32_t write_idx = 0;
  for (uint32_t widx = 0; widx != sample_ctl; ++widx) {
    uintptr_t set_word = set[widx];
    if (!set_word) {
      continue;
    }
    uint16_t* cur_vals_read = &(vals_u16[widx * kBitsPerWord]);
    do {
      const uint32_t sample_idx_lowbits = ctzw(set_word);
      vals_u16[write_idx++] = cur_vals_read[sample_idx_lowbits];
      set_word &= set_word - 1;
    } while (set_word);
  }
  return write_idx;
}

// Requires trailing bits of genovec to be zeroed out.
// "Flat" = don't separate one_cts and two_cts.
void GetMFlatCounts64(const uintptr_t* __restrict sample_include, const uintptr_t* __restrict sample_include_interleaved_vec, const PgenVariant* pgvp, uint32_t raw_sample_ct, uint32_t sample_ct, uint32_t allele_ct, STD_ARRAY_REF(uint32_t, 4) genocounts, uint64_t* all_dosages) {
  if (sample_ct == raw_sample_ct) {
    GenoarrCountFreqsUnsafe(pgvp->genovec, sample_ct, genocounts);
  } else {
    GenoarrCountSubsetFreqs(pgvp->genovec, sample_include_interleaved_vec, raw_sample_ct, sample_ct, genocounts);
  }
  all_dosages[0] = 2 * genocounts[0] + genocounts[1];
  all_dosages[1] = 2 * genocounts[2] + genocounts[1];
  ZeroU64Arr(allele_ct - 2, &(all_dosages[2]));
  const AlleleCode* patch_01_vals = pgvp->patch_01_vals;
  const AlleleCode* patch_10_vals = pgvp->patch_10_vals;
  const uint32_t patch_01_ct = pgvp->patch_01_ct;
  const uint32_t patch_10_ct = pgvp->patch_10_ct;
  if (sample_ct == raw_sample_ct) {
    all_dosages[1] -= patch_01_ct + 2 * patch_10_ct;
    for (uint32_t uii = 0; uii != patch_01_ct; ++uii) {
      all_dosages[patch_01_vals[uii]] += 1;
    }
    const uint32_t patch_10_ct_x2 = patch_10_ct * 2;
    for (uint32_t uii = 0; uii != patch_10_ct_x2; ++uii) {
      all_dosages[patch_10_vals[uii]] += 1;
    }
  } else {
    if (patch_01_ct) {
      const uintptr_t* patch_01_set = pgvp->patch_01_set;
      uintptr_t sample_widx = 0;
      uintptr_t patch_01_bits = patch_01_set[0];
      uint32_t subsetted_patch_01_ct = 0;
      for (uint32_t uii = 0; uii != patch_01_ct; ++uii) {
        const uintptr_t lowbit = BitIter1y(patch_01_set, &sample_widx, &patch_01_bits);
        if (sample_include[sample_widx] & lowbit) {
          all_dosages[patch_01_vals[uii]] += 1;
          ++subsetted_patch_01_ct;
        }
      }
      all_dosages[1] -= subsetted_patch_01_ct;
    }
    if (patch_10_ct) {
      const uintptr_t* patch_10_set = pgvp->patch_10_set;
      uintptr_t sample_widx = 0;
      uintptr_t patch_10_bits = patch_10_set[0];
      uint32_t subsetted_patch_10_ct = 0;
      for (uint32_t uii = 0; uii != patch_10_ct; ++uii) {
        const uintptr_t lowbit = BitIter1y(patch_10_set, &sample_widx, &patch_10_bits);
        if (sample_include[sample_widx] & lowbit) {
          all_dosages[patch_10_vals[2 * uii]] += 1;
          all_dosages[patch_10_vals[2 * uii + 1]] += 1;
          ++subsetted_patch_10_ct;
        }
      }
      all_dosages[1] -= 2 * subsetted_patch_10_ct;
    }
  }
}

// one_cts[]/two_cts[] for the samples in sample_include (nullptr = all
// samples), given their hardcall genocounts.
static void GetMCounts64Main(const uintptr_t* __restrict sample_include, const PgenVariant* pgvp, uint32_t allele_ct, STD_ARRAY_KREF(uint32_t, 4) genocounts, uint64_t* __restrict one_cts, uint64_t* __restrict two_cts) {
  one_cts[0] = genocounts[1];
  one_cts[1] = genocounts[1];
  ZeroU64Arr(allele_ct - 2, &(one_cts[2]));
  two_cts[0] = genocounts[0];
  two_cts[1] = genocounts[2];
  ZeroU64Arr(allele_ct - 2, &(two_cts[2]));
  const AlleleCode* patch_01_vals = pgvp->patch_01_vals;
  const AlleleCode* patch_10_vals = pgvp->patch_10_vals;
  const uint32_t patch_01_ct = pgvp->patch_01_ct;
  const uint32_t patch_10_ct = pgvp->patch_10_ct;
  if (!sample_include) {
    one_cts[1] -= patch_01_ct;
    for (uint32_t uii = 0; uii != patch_01_ct; ++uii) {
      one_cts[patch_01_vals[uii]] += 1;
    }
    two_cts[1] -= patch_10_ct;
    const AlleleCode* patch_10_vals_iter = patch_10_vals;
    for (uint32_t uii = 0; uii != patch_10_ct; ++uii) {
      const AlleleCode code_lo = *patch_10_vals_iter++;
      const AlleleCode code_hi = *patch_10_vals_iter++;
      if (code_lo == code_hi) {
        two_cts[code_lo] += 1;
      } else {
        one_cts[code_lo] += 1;
        one_cts[code_hi] += 1;
      }
    }
  } else {
    if (patch_01_ct) {
      const uintptr_t* patch_01_set = pgvp->patch_01_set;
      uintptr_t sample_widx = 0;
      uintptr_t patch_01_bits = patch_01_set[0];
      uint32_t subsetted_patch_01_ct = 0;
      for (uint32_t uii = 0; uii != patch_01_ct; ++uii) {
        const uintptr_t lowbit = BitIter1y(patch_01_set, &sample_widx, &patch_01_bits);
        if (sample_include[sample_widx] & lowbit) {
          one_cts[patch_01_vals[uii]] += 1;
          ++subsetted_patch_01_ct;
        }
      }
      one_cts[1] -= subsetted_patch_01_ct;
    }
    if (patch_10_ct) {
      const uintptr_t* patch_10_set = pgvp->patch_10_set;
      uintptr_t sample_widx = 0;
      uintptr_t patch_10_bits = patch_10_set[0];
      uint32_t subsetted_patch_10_ct = 0;
      for (uint32_t uii = 0; uii != patch_10_ct; ++uii) {
        const uintptr_t lowbit = BitIter1y(patch_10_set, &sample_widx, &patch_10_bits);
        if (sample_include[sample_widx] & lowbit) {
          ++subsetted_patch_10_ct;
          const AlleleCode code_lo = patch_10_vals[2 * uii];
          const AlleleCode code_hi = patch_10_vals[2 * uii + 1];
          if (code_lo == code_hi) {
            two_cts[code_lo] += 1;
          } else {
            one_cts[code_lo] += 1;
            one_cts[code_hi] += 1;
          }
        }
      }
      two_cts[1] -= subsetted_patch_10_ct;
    }
  }
}

void GetMCounts64(const uintptr_t* __restrict sample_include, const uintptr_t* __restrict sample_include_interleaved_vec, const PgenVariant* pgvp, uint32_t raw_sample_ct, uint32_t sample_ct, uint32_t allele_ct, STD_ARRAY_REF(uint32_t, 4) genocounts, uint64_t* __restrict one_cts, uint64_t* __restrict two_cts) {
  // This mirrors GetMultiallelicCountsAndDosage16s().
  if (sample_ct == raw_sample_ct) {
    GenoarrCountFreqsUnsafe(pgvp->genovec, sample_ct, genocounts);
  } else {
    GenoarrCountSubsetFreqs(pgvp->genovec, sample_include_interleaved_vec, raw_sample_ct, sample_ct, genocounts);
  }
  GetMCounts64Main((sample_ct == raw_sample_ct)? nullptr : sample_include, pgvp, allele_ct, genocounts, one_cts, two_cts);
}

// For a multiallelic record read raw by PgrGetMD(): per-allele dosage sums
// over the samples in sample_include, using dosages where present and
// hardcalls elsewhere, in PgrGetMDCounts()'s all_dosages[] units (16384 = one
// allele copy; every call is treated as diploid, so a haploid call counts as
// two copies).  If ssqs is non-null, it gets the corresponding sums of
// squares, as PgrGetMDCounts() uses them for MaCH-r2.  two_cts_buf must have
// room for allele_ct entries, and hc_mask_buf for BitCtToWordCt(raw_sample_ct)
// words.  Returns the number of samples with a dosage or a nonmissing
// hardcall.
static uint32_t GetMDosageSums(const uintptr_t* __restrict sample_include, const PgenVariant* pgvp, uint32_t raw_sample_ct, uint32_t allele_ct, uintptr_t* __restrict hc_mask_buf, uint64_t* __restrict two_cts_buf, uint64_t* __restrict sums, uint64_t* __restrict ssqs) {
  const uint32_t raw_sample_ctl = BitCtToWordCt(raw_sample_ct);
  const uint32_t dosage_ct = pgvp->dosage_ct;
  const uintptr_t* hc_mask = sample_include;
  if (dosage_ct) {
    BitvecInvmaskCopy(sample_include, pgvp->dosage_present, raw_sample_ctl, hc_mask_buf);
    hc_mask = hc_mask_buf;
  }
  const uint32_t hc_ct = PopcountWords(hc_mask, raw_sample_ctl);
  STD_ARRAY_DECL(uint32_t, 4, genocounts);
  GenoarrCountSubsetFreqs2(pgvp->genovec, hc_mask, raw_sample_ct, hc_ct, genocounts);
  GetMCounts64Main(hc_mask, pgvp, allele_ct, genocounts, sums, two_cts_buf);
  for (uint32_t aidx = 0; aidx != allele_ct; ++aidx) {
    const uint64_t one_ct = sums[aidx];
    const uint64_t two_ct = two_cts_buf[aidx];
    sums[aidx] = one_ct * kDosageMid + two_ct * kDosageMax;
    if (ssqs) {
      ssqs[aidx] = one_ct * kDosageMid * kDosageMid + two_ct * kDosageMax * kDosageMax;
    }
  }
  uint32_t nm_ct = hc_ct - genocounts[3];
  if (dosage_ct) {
    const uintptr_t* dosage_present = pgvp->dosage_present;
    const uint16_t* dosage_main = pgvp->dosage_main;
    // Rare-alt entries are concatenated over the samples in
    // multidosage_present, a subset of dosage_present.
    const uintptr_t* multidosage_present = pgvp->multidosage_present;
    const unsigned char* multidosage_cts = pgvp->multidosage_cts;
    const AlleleCode* multidosage_codes = pgvp->multidosage_codes;
    const uint16_t* multidosage_vals = pgvp->multidosage_vals;
    uint32_t multidosage_sample_rem = pgvp->multidosage_sample_ct;
    uintptr_t sample_uidx_base = 0;
    uintptr_t dosage_present_bits = dosage_present[0];
    for (uint32_t dosage_idx = 0; dosage_idx != dosage_ct; ++dosage_idx) {
      const uintptr_t sample_uidx = BitIter1(dosage_present, &sample_uidx_base, &dosage_present_bits);
      uint32_t rare_ct = 0;
      if (multidosage_sample_rem && IsSet(multidosage_present, sample_uidx)) {
        rare_ct = *multidosage_cts++;
        --multidosage_sample_rem;
      }
      if (!IsSet(sample_include, sample_uidx)) {
        multidosage_codes = &(multidosage_codes[rare_ct]);
        multidosage_vals = &(multidosage_vals[rare_ct]);
        continue;
      }
      const uint64_t alt_dosage = dosage_main[dosage_idx];
      uint64_t rare_sum = 0;
      for (uint32_t entry_idx = 0; entry_idx != rare_ct; ++entry_idx) {
        const AlleleCode cur_code = *multidosage_codes++;
        const uint64_t cur_val = *multidosage_vals++;
        rare_sum += cur_val;
        sums[cur_code] += cur_val;
        if (ssqs) {
          ssqs[cur_code] += cur_val * cur_val;
        }
      }
      const uint64_t ref_dosage = kDosageMax - alt_dosage;
      const uint64_t alt1_dosage = alt_dosage - rare_sum;
      sums[0] += ref_dosage;
      sums[1] += alt1_dosage;
      if (ssqs) {
        ssqs[0] += ref_dosage * ref_dosage;
        ssqs[1] += alt1_dosage * alt1_dosage;
      }
      ++nm_ct;
    }
  }
  return nm_ct;
}

// How chrX imputation-r2 is computed, given the sexes of the (main) sample
// set.  Unknown-sex samples always make it NA.
ENUM_U31_DEF_START()
  kXImpR2Na,
  // All female: same as an autosome.
  kXImpR2Female,
  // All male: same as chrY.
  kXImpR2Male,
  // Minimac3-r2 with both sexes present: female and male statistics are
  // combined at the haplotype level, with each male contributing one
  // haplotype.  (MaCH-r2 has no clean equivalent here, so it's NA.)
  kXImpR2Mixed
ENUM_U31_DEF_END(XImpR2Mode);

// The expected-variance term is computed as 2 * sum_{j<k} A_j A_k / H instead
// of H - sum_k A_k^2 / H, so that it's exactly zero for monomorphic subsets.
static double Minimac3ExpectedVariance(const double* hap_sums, uint32_t allele_ct, double hap_ct) {
  double cross_sum = 0.0;
  double prefix_sum = 0.0;
  for (uint32_t allele_idx = 0; allele_idx != allele_ct; ++allele_idx) {
    cross_sum += hap_sums[allele_idx] * prefix_sum;
    prefix_sum += hap_sums[allele_idx];
  }
  return 2 * cross_sum / hap_ct;
}

// sums[] and r2 are PgrGetMDCounts() results (minimac3-r2 form) for a sample
// subset in which every call is treated as diploid.  This adds the subset's
// haplotype count, per-allele haplotype dosage sums, and haplotype
// sum-of-squared-norms (one allele copy = 1) to the accumulators, scaled by
// hap_mult: 0.5 for male haploid calls, which are stored as two identical
// haplotypes.
static void AddMinimac3R2Stats(const uint64_t* sums, double r2, uint32_t allele_ct, double hap_mult, double* hap_ct_ptr, double* acc_hap_sums, double* hap_ssq_ptr, double* tmp_hap_sums) {
  double hap_ct = 0.0;
  double meansq_sum = 0.0;
  for (uint32_t allele_idx = 0; allele_idx != allele_ct; ++allele_idx) {
    const double cur_hap_sum = u63tod(sums[allele_idx]) * (1.0 / kDosageMid);
    tmp_hap_sums[allele_idx] = cur_hap_sum;
    hap_ct += cur_hap_sum;
    meansq_sum += cur_hap_sum * cur_hap_sum;
  }
  if (hap_ct == 0.0) {
    return;
  }
  meansq_sum /= hap_ct;
  double hap_ssq = meansq_sum;
  const double expected_variance = Minimac3ExpectedVariance(tmp_hap_sums, allele_ct, hap_ct);
  // r2 is NaN when pgenlib's (exact) expected variance is zero.
  if ((expected_variance != 0.0) && (r2 == r2)) {
    hap_ssq += r2 * expected_variance;
  }
  for (uint32_t allele_idx = 0; allele_idx != allele_ct; ++allele_idx) {
    acc_hap_sums[allele_idx] += tmp_hap_sums[allele_idx] * hap_mult;
  }
  *hap_ct_ptr += hap_ct * hap_mult;
  *hap_ssq_ptr += hap_ssq * hap_mult;
}

typedef struct LoadAlleleAndGenoCountsCtxStruct {
  const uintptr_t* variant_include;
  const ChrInfo* cip;
  const uintptr_t* allele_idx_offsets;
  const uintptr_t* sample_include;
  uintptr_t* sample_include_interleaved_vec;
  uint32_t* sample_include_cumulative_popcounts;
  const uintptr_t* sex_male;
  const uintptr_t* sex_nonfemale;
  uintptr_t* sex_male_interleaved_vec;
  uintptr_t* sex_nonfemale_interleaved_vec;
  uint32_t* sex_nonfemale_cumulative_popcounts;
  uintptr_t* nosex_interleaved_vec;
  // Only filled when x_imp_r2_mode == kXImpR2Mixed.
  uintptr_t* sex_female;
  uintptr_t* sex_female_interleaved_vec;
  uint32_t* sex_female_cumulative_popcounts;
  const uintptr_t* founder_info;
  uintptr_t* founder_info_interleaved_vec;
  uint32_t* founder_info_cumulative_popcounts;
  uintptr_t* founder_male;
  uintptr_t* founder_nonfemale;
  uintptr_t* founder_male_interleaved_vec;
  uintptr_t* founder_nonfemale_interleaved_vec;
  uint32_t* founder_nonfemale_cumulative_popcounts;
  uintptr_t* founder_nosex_interleaved_vec;
  uint32_t raw_sample_ct;
  uint32_t sample_ct;
  uint32_t founder_ct;
  uint32_t male_ct;
  uint32_t nosex_ct;
  uint32_t chry_missingstat_sample_ct;
  uint32_t founder_male_ct;
  uint32_t founder_nosex_ct;
  uint32_t founder_chry_missingstat_sample_ct;
  uint32_t first_hap_uidx;
  uint32_t is_minimac3_r2;
  XImpR2Mode x_imp_r2_mode;

  PgenReader** pgr_ptrs;

  uintptr_t** genovecs;
  uintptr_t** thread_read_mhc;
  uintptr_t** dosage_presents;
  Dosage** dosage_mains;
  uint64_t** all_dosages;
  // 4 * max_allele_ct entries per thread, when chrX imputation-r2 is computed.
  uint64_t** x_imp_r2_bufs;
  // Rare-alt dosage buffers (multidosage_* fields only) for PgrGetMD() reads of
  // multiallelic chrX/chrY records, and GetMDosageSums() workspaces
  // (raw_sample_ctl words; 3 * max_allele_ct entries).  Null unless the file
  // has multiallelic dosages and chrX/chrY dosages are needed.
  PgenVariant* md_pgvs;
  uintptr_t** md_hc_masks;
  uint64_t** md_sum_bufs;
  uint32_t* read_variant_uidx_starts;

  // shouldn't need array, or errno storage, since kPglRetMalformedInput is the
  // only possible error for now
  uint64_t err_info;

  uint32_t cur_block_size;

  unsigned char* allele_presents_bytearr;
  uint64_t* allele_ddosages;
  STD_ARRAY_PTR_DECL(uint32_t, 3, raw_geno_cts);
  uint32_t* variant_missing_hc_cts;
  uint32_t* variant_missing_dosage_cts;
  uint32_t* variant_hethap_cts;
  uint64_t* founder_allele_ddosages;
  STD_ARRAY_PTR_DECL(uint32_t, 3, founder_raw_geno_cts);
  STD_ARRAY_PTR_DECL(uint32_t, 3, x_male_geno_cts);
  STD_ARRAY_PTR_DECL(uint32_t, 3, founder_x_male_geno_cts);
  STD_ARRAY_PTR_DECL(uint32_t, 3, x_nosex_geno_cts);
  STD_ARRAY_PTR_DECL(uint32_t, 3, founder_x_nosex_geno_cts);
  double* imp_r2_vals;

  // Non-null when the per-sample missingness counts are being accumulated in
  // this pass instead of a separate one; see LoadAlleleAndGenoCounts().  Only
  // autosomal biallelic variants are handled here, so no hethap accumulator
  // is needed.
  uintptr_t** missing_hc_acc1;
} LoadAlleleAndGenoCountsCtx;

// max_difflist_len to pass to PgrGetDifflistOrGenovec() when counting
// missing calls.  LD-compressed records are only returned as difflists when
// the merged list is at most 1/4 of the usual limit: merging longer lists
// costs more than the full-width update it saves.
static inline uint32_t MissingDifflistLimit(const PgenReader* pgrp, uint32_t variant_uidx, uint32_t max_difflist_len) {
  return VrtypeLdCompressed(PgrGetVrtype(pgrp, variant_uidx))? (max_difflist_len / 4) : max_difflist_len;
}

// Adds 1 to missing_cts[sample_uidx] for every missing call in a sparse
// record.  This lets a mostly-nonmissing variant skip the full-width
// missingness bitarray and vertical-count update; the callers add these
// per-thread counts to the vertical-count totals at the end.  (Incrementing
// the vertical count's 32-bit layer directly, at VcountScramble1() indexes,
// avoids the extra array but was ~10% slower overall.)
// Trailing raregeno entries are zeroed here.
static void DifflistMissingIncr(uint32_t difflist_len, const uint32_t* difflist_sample_ids, uintptr_t* raregeno, uint32_t* missing_cts) {
  ZeroTrailingNyps(difflist_len, raregeno);
  const uint32_t raregeno_word_ct = NypCtToWordCt(difflist_len);
  for (uint32_t widx = 0; widx != raregeno_word_ct; ++widx) {
    const uintptr_t raregeno_word = raregeno[widx];
    uintptr_t missing_word = raregeno_word & (raregeno_word >> 1) & kMask5555;
    if (missing_word) {
      const uint32_t* cur_difflist_sample_ids = &(difflist_sample_ids[widx * kBitsPerWordD2]);
      do {
        const uint32_t difflist_idx = ctzw(missing_word) / 2;
        missing_cts[cur_difflist_sample_ids[difflist_idx]] += 1;
        missing_word &= missing_word - 1;
      } while (missing_word);
    }
  }
}

// Computes chrX imputation-r2 for the main sample set; see XImpR2Mode.  buf
// must have room for 4 * allele_ct entries.  The reader's subset index is
// cleared afterward, since the rest of the chrX code path reads raw.
static PglErr ComputeXImpR2(const LoadAlleleAndGenoCountsCtx* ctx, uint32_t variant_uidx, uint32_t allele_ct, PgenReader* pgrp, PgrSampleSubsetIndex* pssi_ptr, uint64_t* buf, double* imp_r2_ptr) {
  const XImpR2Mode mode = ctx->x_imp_r2_mode;
  if (mode == kXImpR2Na) {
    *imp_r2_ptr = 0.0 / 0.0;
    return kPglRetSuccess;
  }
  STD_ARRAY_DECL(uint32_t, 4, genocounts);
  uint32_t het_ct;
  PglErr reterr;
  if (mode != kXImpR2Mixed) {
    // Males are handled as on chrY: MaCH-r2 with the haploid correction, which
    // is also minimac3-r2 for haploid data.
    const uint32_t is_male = (mode == kXImpR2Male);
    PgrSetSampleSubsetIndex(ctx->sample_include_cumulative_popcounts, pgrp, pssi_ptr);
    reterr = PgrGetMDCounts(ctx->sample_include, ctx->sample_include_interleaved_vec, *pssi_ptr, ctx->sample_ct, variant_uidx, ctx->is_minimac3_r2 && (!is_male), pgrp, imp_r2_ptr, &het_ct, genocounts, buf);
    if (is_male) {
      *imp_r2_ptr *= 0.5;
    }
  } else {
    uint64_t* female_sums = buf;
    uint64_t* male_sums = &(buf[2 * allele_ct]);
    double female_r2;
    double male_r2;
    PgrSetSampleSubsetIndex(ctx->sex_female_cumulative_popcounts, pgrp, pssi_ptr);
    reterr = PgrGetMDCounts(ctx->sex_female, ctx->sex_female_interleaved_vec, *pssi_ptr, ctx->sample_ct - ctx->male_ct, variant_uidx, 1, pgrp, &female_r2, &het_ct, genocounts, female_sums);
    if (likely(!reterr)) {
      // No unknown-sex samples, so sex_nonfemale == sex_male.
      PgrSetSampleSubsetIndex(ctx->sex_nonfemale_cumulative_popcounts, pgrp, pssi_ptr);
      reterr = PgrGetMDCounts(ctx->sex_male, ctx->sex_male_interleaved_vec, *pssi_ptr, ctx->male_ct, variant_uidx, 0, pgrp, &male_r2, &het_ct, genocounts, male_sums);
    }
    if (likely(!reterr)) {
      double hap_sums[kPglMaxAlleleCt];
      double tmp_hap_sums[kPglMaxAlleleCt];
      ZeroDArr(allele_ct, hap_sums);
      double hap_ct = 0.0;
      double hap_ssq = 0.0;
      AddMinimac3R2Stats(female_sums, female_r2, allele_ct, 1.0, &hap_ct, hap_sums, &hap_ssq, tmp_hap_sums);
      // male_r2 is in MaCH-r2 form (twice minimac3-r2 for these duplicated
      // haplotypes).
      AddMinimac3R2Stats(male_sums, 0.5 * male_r2, allele_ct, 0.5, &hap_ct, hap_sums, &hap_ssq, tmp_hap_sums);
      double imp_r2 = 0.0 / 0.0;
      if (hap_ct != 0.0) {
        const double expected_variance = Minimac3ExpectedVariance(hap_sums, allele_ct, hap_ct);
        if (expected_variance != 0.0) {
          double meansq_sum = 0.0;
          for (uint32_t allele_idx = 0; allele_idx != allele_ct; ++allele_idx) {
            meansq_sum += hap_sums[allele_idx] * hap_sums[allele_idx];
          }
          imp_r2 = (hap_ssq - meansq_sum / hap_ct) / expected_variance;
        }
      }
      *imp_r2_ptr = imp_r2;
    }
  }
  PgrClearSampleSubsetIndex(pgrp, pssi_ptr);
  return reterr;
}

THREAD_FUNC_DECL LoadAlleleAndGenoCountsThread(void* raw_arg) {
  ThreadGroupFuncArg* arg = S_CAST(ThreadGroupFuncArg*, raw_arg);
  const uintptr_t tidx = arg->tidx;
  LoadAlleleAndGenoCountsCtx* ctx = S_CAST(LoadAlleleAndGenoCountsCtx*, arg->sharedp->context);

  const uintptr_t* variant_include = ctx->variant_include;
  const ChrInfo* cip = ctx->cip;
  const uintptr_t* allele_idx_offsets = ctx->allele_idx_offsets;
  const uint32_t thread_ct = GetThreadCt(arg->sharedp);
  const uint32_t subset_ct = (ctx->founder_info != nullptr) + 1;
  const uint32_t raw_sample_ct = ctx->raw_sample_ct;
  const uint32_t raw_sample_ctl = BitCtToWordCt(raw_sample_ct);
  const uint32_t first_hap_uidx = ctx->first_hap_uidx;
  const uint32_t is_minimac3_r2 = ctx->is_minimac3_r2;
  const uint32_t y_code = cip->xymt_codes[kChrOffsetY];
  PgenReader* pgrp = ctx->pgr_ptrs[tidx];
  PgenVariant pgv;
  pgv.genovec = ctx->genovecs[tidx];
  SetPgvThreadMhcNull(raw_sample_ct, tidx, ctx->thread_read_mhc, &pgv);
  pgv.dosage_present = nullptr;
  pgv.dosage_main = nullptr;
  if (ctx->dosage_presents) {
    pgv.dosage_present = ctx->dosage_presents[tidx];
    pgv.dosage_main = ctx->dosage_mains[tidx];
  }
  uint64_t* x_imp_r2_buf = ctx->x_imp_r2_bufs? ctx->x_imp_r2_bufs[tidx] : nullptr;
  pgv.multidosage_present = nullptr;
  pgv.multidosage_cts = nullptr;
  pgv.multidosage_codes = nullptr;
  pgv.multidosage_vals = nullptr;
  pgv.multidphase_present = nullptr;
  pgv.multidphase_cts = nullptr;
  pgv.multidphase_codes = nullptr;
  pgv.multidphase_delta = nullptr;
  uintptr_t* md_hc_mask = nullptr;
  uint64_t* md_sum_buf = nullptr;
  if (ctx->md_pgvs) {
    const PgenVariant* md_pgvp = &(ctx->md_pgvs[tidx]);
    pgv.multidosage_present = md_pgvp->multidosage_present;
    pgv.multidosage_cts = md_pgvp->multidosage_cts;
    pgv.multidosage_codes = md_pgvp->multidosage_codes;
    pgv.multidosage_vals = md_pgvp->multidosage_vals;
    md_hc_mask = ctx->md_hc_masks[tidx];
    md_sum_buf = ctx->md_sum_bufs[tidx];
  }
  uint64_t* all_dosages = nullptr;
  if (ctx->all_dosages) {
    all_dosages = ctx->all_dosages[tidx];
  }
  uint32_t is_y = 0;
  uint32_t is_nonxy_haploid = 0;
  uint32_t x_start = 0;
  uint32_t x_code;
  if (XymtExists(cip, kChrOffsetX, &x_code)) {
    const uint32_t x_chr_fo_idx = cip->chr_idx_to_foidx[x_code];
    x_start = cip->chr_fo_vidx_start[x_chr_fo_idx];
  }
  uint32_t allele_ct = 2;
  const uint32_t acc1_vec_ct = BitCtToVecCt(raw_sample_ct);
  uintptr_t* missing_hc_acc1 = nullptr;
  VecW* missing_hc_acc4 = nullptr;
  VecW* missing_hc_acc8 = nullptr;
  VecW* missing_hc_acc32 = nullptr;
  uint32_t all_ct_rem15 = 15;
  uint32_t all_ct_rem255d15 = 17;
  const uint32_t fuse_max_difflist_len = raw_sample_ct / kPglMaxDifflistLenDivisor;
  uintptr_t* fuse_raregeno = nullptr;
  uint32_t* fuse_difflist_sample_ids = nullptr;
  uint32_t* fuse_sparse_missing_cts = nullptr;
  if (ctx->missing_hc_acc1) {
    missing_hc_acc1 = ctx->missing_hc_acc1[tidx];
    ZeroWArr(acc1_vec_ct * kWordsPerVec * 45, missing_hc_acc1);
    missing_hc_acc4 = &(R_CAST(VecW*, missing_hc_acc1)[acc1_vec_ct]);
    missing_hc_acc8 = &(missing_hc_acc4[acc1_vec_ct * 4]);
    missing_hc_acc32 = &(missing_hc_acc8[acc1_vec_ct * 8]);
    // Difflist buffers follow the accumulator in the same allocation; see
    // LoadAlleleAndGenoCounts().
    fuse_raregeno = &(missing_hc_acc1[DivUp(acc1_vec_ct * (45 * k1LU * kBytesPerVec), kCacheline) * kWordsPerCacheline]);
    fuse_difflist_sample_ids = R_CAST(uint32_t*, &(fuse_raregeno[DivUp(fuse_max_difflist_len, kNypsPerCacheline) * kWordsPerCacheline]));
    fuse_sparse_missing_cts = &(fuse_difflist_sample_ids[DivUp(fuse_max_difflist_len, kInt32PerCacheline) * kInt32PerCacheline]);
    ZeroU32Arr(raw_sample_ct, fuse_sparse_missing_cts);
  }
  uint64_t new_err_info;
  do {
    const uintptr_t cur_block_size = ctx->cur_block_size;
    // no overflow danger since cur_block_size <= 2^16, tidx < (2^16 - 1)
    const uint32_t cur_idx_end = ((tidx + 1) * cur_block_size) / thread_ct;
    const uintptr_t* sample_include = ctx->sample_include;
    const uintptr_t* sample_include_interleaved_vec = ctx->sample_include_interleaved_vec;
    const uint32_t* sample_include_cumulative_popcounts = ctx->sample_include_cumulative_popcounts;
    const uintptr_t* sex_male = ctx->sex_male;
    const uintptr_t* sex_male_interleaved_vec = ctx->sex_male_interleaved_vec;
    const uintptr_t* sex_nonfemale = ctx->sex_nonfemale;
    const uintptr_t* sex_nonfemale_interleaved_vec = ctx->sex_nonfemale_interleaved_vec;
    const uint32_t* sex_nonfemale_cumulative_popcounts = ctx->sex_nonfemale_cumulative_popcounts;
    const uintptr_t* nosex_interleaved_vec = ctx->nosex_interleaved_vec;
    uint32_t sample_ct = ctx->sample_ct;
    uint32_t male_ct = ctx->male_ct;
    uint32_t nosex_ct = ctx->nosex_ct;
    uint32_t nonfemale_ct = male_ct + nosex_ct;
    uint32_t chry_missingstat_sample_ct = ctx->chry_missingstat_sample_ct;
    unsigned char* allele_presents_bytearr = ctx->allele_presents_bytearr;
    uint64_t* allele_ddosages = ctx->allele_ddosages;
    STD_ARRAY_PTR_DECL(uint32_t, 3, raw_geno_cts) = ctx->raw_geno_cts;
    uint32_t* variant_missing_hc_cts = ctx->variant_missing_hc_cts;
    uint32_t* variant_missing_dosage_cts = ctx->variant_missing_dosage_cts;
    uint32_t* variant_hethap_cts = ctx->variant_hethap_cts;
    STD_ARRAY_PTR_DECL(uint32_t, 3, x_male_geno_cts) = ctx->x_male_geno_cts;
    STD_ARRAY_PTR_DECL(uint32_t, 3, x_nosex_geno_cts) = ctx->x_nosex_geno_cts;
    double* imp_r2_vals = ctx->imp_r2_vals;
    pgv.dosage_ct = 0;
    for (uint32_t subset_idx = 0; ; ) {
      // bugfix (29 Dec 2019): this boolean can change with subset_idx
      const uint32_t no_multiallelic_branch = (!variant_hethap_cts) && (!allele_presents_bytearr) && (!allele_ddosages) && (!imp_r2_vals);
      PgrSampleSubsetIndex pssi;
      PgrSetSampleSubsetIndex(sample_include_cumulative_popcounts, pgrp, &pssi);
      uint32_t reader_is_raw = 0;
      // only the first subset pass accumulates; the second one re-reads the
      // same variants for the founder counts.
      const uint32_t fuse_missing = missing_hc_acc1 && (!subset_idx) && (!imp_r2_vals);
      uint32_t cur_idx = (tidx * cur_block_size) / thread_ct;
      uintptr_t variant_uidx_base;
      uintptr_t variant_include_bits;
      BitIter1Start(variant_include, ctx->read_variant_uidx_starts[tidx], &variant_uidx_base, &variant_include_bits);
      uint32_t chr_end = 0;
      uint32_t is_x_or_y = 0;
      STD_ARRAY_DECL(uint32_t, 4, genocounts);
      STD_ARRAY_DECL(uint32_t, 4, sex_specific_genocounts);
      for (; cur_idx != cur_idx_end; ++cur_idx) {
        const uint32_t variant_uidx = BitIter1(variant_include, &variant_uidx_base, &variant_include_bits);
        if (variant_uidx >= chr_end) {
          const uint32_t chr_fo_idx = GetVariantChrFoIdx(cip, variant_uidx);
          const uint32_t chr_idx = cip->chr_file_order[chr_fo_idx];
          chr_end = cip->chr_fo_vidx_start[chr_fo_idx + 1];
          is_y = 0;
          is_nonxy_haploid = 0;
          if (chr_idx == x_code) {
            is_x_or_y = 1;
            PgrClearSampleSubsetIndex(pgrp, &pssi);
            reader_is_raw = 1;
          } else if (chr_idx == y_code) {
            is_x_or_y = 1;
            is_y = 1;
            // ugh
            if ((nonfemale_ct == chry_missingstat_sample_ct) && ((!allele_presents_bytearr) || (sample_ct == nonfemale_ct))) {
              PgrSetSampleSubsetIndex(sex_nonfemale_cumulative_popcounts, pgrp, &pssi);
              reader_is_raw = 0;
            } else {
              PgrClearSampleSubsetIndex(pgrp, &pssi);
              reader_is_raw = 1;
            }
          } else {
            // true for MT
            is_nonxy_haploid = IsSet(cip->haploid_mask, chr_idx);
            // Accumulating per-sample missingness requires raw reads, so the
            // subset index has to stay cleared across the chromosomes that
            // take that path.
            if (fuse_missing && (!is_nonxy_haploid)) {
              if (!reader_is_raw) {
                PgrClearSampleSubsetIndex(pgrp, &pssi);
                reader_is_raw = 1;
              }
            } else if (is_x_or_y || reader_is_raw) {
              PgrSetSampleSubsetIndex(sample_include_cumulative_popcounts, pgrp, &pssi);
              reader_is_raw = 0;
            }
            is_x_or_y = 0;
          }
        }
        uintptr_t cur_allele_idx_offset;
        if (!allele_idx_offsets) {
          cur_allele_idx_offset = 2 * variant_uidx;
        } else {
          cur_allele_idx_offset = allele_idx_offsets[variant_uidx];
          allele_ct = allele_idx_offsets[variant_uidx + 1] - cur_allele_idx_offset;
        }
        uint32_t hethap_ct;
        if ((allele_ct == 2) || no_multiallelic_branch) {
          uint64_t cur_dosages[2];
          if (!is_x_or_y) {
            if (fuse_missing && (!is_nonxy_haploid)) {
              // Raw read, so that this pass can also tally per-sample
              // missingness; the genotype counts this loop needs are then
              // derived here instead of by PgrGetDCounts().  Restricted to
              // dosage-free biallelic autosomes by the caller, which is what
              // makes the two cheap to compute from the same buffer.
              // Sparse records are read as difflists, so that they can skip
              // the full-width missingness update; see DifflistMissingIncr().
              uint32_t difflist_common_geno;
              uint32_t difflist_len;
              const PglErr reterr = PgrGetDifflistOrGenovec(nullptr, pssi, raw_sample_ct, MissingDifflistLimit(pgrp, variant_uidx, fuse_max_difflist_len), variant_uidx, pgrp, pgv.genovec, &difflist_common_geno, fuse_raregeno, fuse_difflist_sample_ids, &difflist_len);
              if (unlikely(reterr)) {
                new_err_info = (S_CAST(uint64_t, variant_uidx) << 32) | S_CAST(uint32_t, reterr);
                goto LoadAlleleAndGenoCountsThread_err;
              }
              if (difflist_common_geno < 3) {
                DifflistMissingIncr(difflist_len, fuse_difflist_sample_ids, fuse_raregeno, fuse_sparse_missing_cts);
                if (sample_ct == raw_sample_ct) {
                  GenoarrCountFreqsUnsafe(fuse_raregeno, difflist_len, genocounts);
                  genocounts[difflist_common_geno] += raw_sample_ct - difflist_len;
                } else {
                  STD_ARRAY_FILL0(genocounts);
                  uint32_t included_ct = 0;
                  for (uint32_t difflist_idx = 0; difflist_idx != difflist_len; ++difflist_idx) {
                    if (IsSet(sample_include, fuse_difflist_sample_ids[difflist_idx])) {
                      genocounts[GetNyparrEntry(fuse_raregeno, difflist_idx)] += 1;
                      ++included_ct;
                    }
                  }
                  genocounts[difflist_common_geno] += sample_ct - included_ct;
                }
              } else {
                if (difflist_common_geno == 3) {
                  PgrDifflistToGenovecUnsafe(fuse_raregeno, fuse_difflist_sample_ids, 3, raw_sample_ct, difflist_len, pgv.genovec);
                }
                ZeroTrailingNyps(raw_sample_ct, pgv.genovec);
                GenoarrToMissingnessUnsafe(pgv.genovec, raw_sample_ct, missing_hc_acc1);
                VcountIncr1To4(missing_hc_acc1, acc1_vec_ct, missing_hc_acc4);
                if (!(--all_ct_rem15)) {
                  Vcount0Incr4To8(acc1_vec_ct * 4, missing_hc_acc4, missing_hc_acc8);
                  all_ct_rem15 = 15;
                  if (!(--all_ct_rem255d15)) {
                    Vcount0Incr8To32(acc1_vec_ct * 8, missing_hc_acc8, missing_hc_acc32);
                    all_ct_rem255d15 = 17;
                  }
                }
                if (sample_ct == raw_sample_ct) {
                  GenoarrCountFreqsUnsafe(pgv.genovec, raw_sample_ct, genocounts);
                } else {
                  GenoarrCountSubsetFreqs(pgv.genovec, sample_include_interleaved_vec, raw_sample_ct, sample_ct, genocounts);
                }
              }
              // matches GetBasicGenotypeCountsAndDosage16s()'s hardcall path
              cur_dosages[0] = (genocounts[0] * 2 + genocounts[1]) * 16384LLU;
              cur_dosages[1] = (genocounts[2] * 2 + genocounts[1]) * 16384LLU;
            } else {
              const PglErr reterr = PgrGetDCounts(sample_include, sample_include_interleaved_vec, pssi, sample_ct, variant_uidx, is_minimac3_r2, pgrp, imp_r2_vals? (&(imp_r2_vals[variant_uidx])) : nullptr, genocounts, cur_dosages);
              if (unlikely(reterr)) {
                new_err_info = (S_CAST(uint64_t, variant_uidx) << 32) | S_CAST(uint32_t, reterr);
                goto LoadAlleleAndGenoCountsThread_err;
              }
            }
            if (allele_presents_bytearr) {
              if (cur_dosages[0]) {
                allele_presents_bytearr[cur_allele_idx_offset] = 128;
              }
              if (cur_dosages[1]) {
                allele_presents_bytearr[cur_allele_idx_offset + 1] = 128;
              }
            }
            if (!is_nonxy_haploid) {
              hethap_ct = 0;
              if (allele_ddosages) {
                // ...but save all allele counts here.
                allele_ddosages[cur_allele_idx_offset] = cur_dosages[0] * 2;
                allele_ddosages[cur_allele_idx_offset + 1] = cur_dosages[1] * 2;
              }
            } else {
              // this hethap_ct can be inaccurate in multiallelic case
              hethap_ct = genocounts[1];
              if (imp_r2_vals && (!is_minimac3_r2)) {
                // Assuming the input data isn't malformed "phased haploid",
                // minimac3-r2 is independent of haploid/diploid state; only
                // mach-r2 requires a haploid correction.
                imp_r2_vals[variant_uidx] *= 0.5;
              }
              if (allele_ddosages) {
                allele_ddosages[cur_allele_idx_offset] = cur_dosages[0];
                allele_ddosages[cur_allele_idx_offset + 1] = cur_dosages[1];
              }
            }
          } else if (is_y) {
            if ((nonfemale_ct == chry_missingstat_sample_ct) && ((!allele_presents_bytearr) || (sample_ct == nonfemale_ct))) {
              const PglErr reterr = PgrGetDCounts(sex_nonfemale, sex_nonfemale_interleaved_vec, pssi, nonfemale_ct, variant_uidx, 0, pgrp, imp_r2_vals? (&(imp_r2_vals[variant_uidx])) : nullptr, genocounts, cur_dosages);
              if (unlikely(reterr)) {
                new_err_info = (S_CAST(uint64_t, variant_uidx) << 32) | S_CAST(uint32_t, reterr);
                goto LoadAlleleAndGenoCountsThread_err;
              }
              hethap_ct = genocounts[1];
              if (imp_r2_vals) {
                // PgrGetDCounts() was called in MaCH-r2 mode, and the
                // haploid-corrected MaCH-r2 is minimac3-r2 here.
                imp_r2_vals[variant_uidx] *= 0.5;
              }
              if (allele_presents_bytearr) {
                if (cur_dosages[0]) {
                  allele_presents_bytearr[cur_allele_idx_offset] = 128;
                }
                if (cur_dosages[1]) {
                  allele_presents_bytearr[cur_allele_idx_offset + 1] = 128;
                }
              }
              if (allele_ddosages) {
                allele_ddosages[cur_allele_idx_offset] = cur_dosages[0];
                allele_ddosages[cur_allele_idx_offset + 1] = cur_dosages[1];
              }
              if (raw_geno_cts) {
                STD_ARRAY_REF(uint32_t, 3) cur_raw_geno_cts = raw_geno_cts[variant_uidx];
                cur_raw_geno_cts[0] = genocounts[0];
                cur_raw_geno_cts[1] = genocounts[1];
                cur_raw_geno_cts[2] = genocounts[2];
              }
            } else {
              // females need to be counted for allele_presents, and ignored
              // elsewhere.
              // unknown-sex might need to be excluded from missing-genotype
              // and hethap counts.
              const PglErr reterr = PgrGetD(nullptr, pssi, raw_sample_ct, variant_uidx, pgrp, pgv.genovec, pgv.dosage_present, pgv.dosage_main, &pgv.dosage_ct);
              if (unlikely(reterr)) {
                new_err_info = (S_CAST(uint64_t, variant_uidx) << 32) | S_CAST(uint32_t, reterr);
                goto LoadAlleleAndGenoCountsThread_err;
              }
              const uint32_t dosage_is_relevant = pgv.dosage_ct && ((sample_ct == raw_sample_ct) || (!IntersectionIsEmpty(sample_include, pgv.dosage_present, raw_sample_ctl)));
              if (allele_presents_bytearr) {
                if (dosage_is_relevant) {
                  // at least one dosage value is present, that's all we need
                  // to know
                  allele_presents_bytearr[cur_allele_idx_offset] = 128;
                  allele_presents_bytearr[cur_allele_idx_offset + 1] = 128;
                } else {
                  // only hardcalls matter
                  // bugfix (31 Jul 2018): forgot to initialize genocounts here
                  // possible todo: use a specialized function which just
                  // checks which alleles exist
                  if (sample_ct == raw_sample_ct) {
                    ZeroTrailingNyps(raw_sample_ct, pgv.genovec);
                    GenoarrCountFreqsUnsafe(pgv.genovec, sample_ct, genocounts);
                  } else {
                    GenoarrCountSubsetFreqs(pgv.genovec, sample_include_interleaved_vec, raw_sample_ct, sample_ct, genocounts);
                  }
                  if (genocounts[0] || genocounts[1]) {
                    allele_presents_bytearr[cur_allele_idx_offset] = 128;
                  }
                  if (genocounts[1] || genocounts[2]) {
                    allele_presents_bytearr[cur_allele_idx_offset + 1] = 128;
                  }
                }
              }
              GenoarrCountSubsetFreqs(pgv.genovec, sex_nonfemale_interleaved_vec, raw_sample_ct, nonfemale_ct, genocounts);
              hethap_ct = genocounts[1];
              // x2, x4 since this is haploid
              uintptr_t alt1_ct_x2 = genocounts[2] * 2 + hethap_ct;
              uintptr_t alt1_sq_sum_x4 = genocounts[2] * (4 * k1LU) + hethap_ct;
              uint64_t alt1_ddosage = 0;  // in 32768ths
              uint64_t alt1_ddosage_sq_sum = 0;
              uint32_t additional_dosage_ct = 0;
              if (dosage_is_relevant) {
                // bugfix (22 Sep 2026): this must skip females, since
                // genocounts[] only covers nonfemales, and sample_uidx was
                // never advanced, so every dosage was paired with sample 0's
                // hardcall.
                uintptr_t sample_uidx_base = 0;
                uintptr_t dosage_present_bits = pgv.dosage_present[0];
                for (uint32_t dosage_idx = 0; dosage_idx != pgv.dosage_ct; ++dosage_idx) {
                  const uintptr_t sample_uidx = BitIter1(pgv.dosage_present, &sample_uidx_base, &dosage_present_bits);
                  if (IsSet(sex_nonfemale, sample_uidx)) {
                    const uintptr_t cur_dosage_val = pgv.dosage_main[dosage_idx];
                    alt1_ddosage += cur_dosage_val;
                    alt1_ddosage_sq_sum += cur_dosage_val * cur_dosage_val;
                    const uintptr_t hardcall_code = GetNyparrEntry(pgv.genovec, sample_uidx);
                    if (hardcall_code != 3) {
                      alt1_ct_x2 -= hardcall_code;
                      alt1_sq_sum_x4 -= hardcall_code * hardcall_code;
                    } else {
                      ++additional_dosage_ct;
                    }
                  }
                }
              }
              const uintptr_t obs_ct = nonfemale_ct + additional_dosage_ct - genocounts[3];
              alt1_ddosage += alt1_ct_x2 * S_CAST(uint64_t, kDosageMid);
              alt1_ddosage_sq_sum += alt1_sq_sum_x4 * 0x10000000LLU;
              cur_dosages[0] = obs_ct * S_CAST(uint64_t, kDosageMax) - alt1_ddosage;
              cur_dosages[1] = alt1_ddosage;
              if (imp_r2_vals) {
                // minimac3-r2 and mach-r2 are identical in haploid case
                const double dosage_sumd = u63tod(alt1_ddosage);
                const double dosage_avg = dosage_sumd / u31tod(obs_ct);
                const double dosage_variance = u63tod(alt1_ddosage_sq_sum) - dosage_sumd * dosage_avg;
                imp_r2_vals[variant_uidx] = dosage_variance / (dosage_sumd * (32768 - dosage_avg));
              }
              if (allele_ddosages) {
                allele_ddosages[cur_allele_idx_offset] = cur_dosages[0];
                allele_ddosages[cur_allele_idx_offset + 1] = alt1_ddosage;
              }
              // argh, these values must be saved before potential male-only
              // clobber.
              if (raw_geno_cts) {
                STD_ARRAY_REF(uint32_t, 3) cur_raw_geno_cts = raw_geno_cts[variant_uidx];
                cur_raw_geno_cts[0] = genocounts[0];
                cur_raw_geno_cts[1] = genocounts[1];
                cur_raw_geno_cts[2] = genocounts[2];
              }
              if (chry_missingstat_sample_ct != nonfemale_ct) {
                // By default, we include unknown-sex samples in
                // allele-frequency and imputation-r2 computations, but exclude
                // them from missing-rate stats (and hethap stats because they
                // can't be cleanly separated out)
                GenoarrCountSubsetFreqs(pgv.genovec, sex_male_interleaved_vec, raw_sample_ct, male_ct, genocounts);
                hethap_ct = genocounts[1];
                // cur_dosages[0] + cur_dosages[1] used later to compute
                // missing-dosage rate.
                uint32_t male_missing_ct = genocounts[3];
                if (dosage_is_relevant && male_missing_ct) {
                  const uint32_t raw_sample_ctl2 = NypCtToWordCt(raw_sample_ct);
                  const uintptr_t* genovec = pgv.genovec;
                  const Halfword* sex_male_hwalias = DowncastKWToHW(sex_male);
                  const Halfword* dosage_present_hwalias = DowncastWToHW(pgv.dosage_present);
                  for (uint32_t widx = 0; widx != raw_sample_ctl2; ++widx) {
                    const Halfword hw = Pack11ToHalfword(genovec[widx]) & sex_male_hwalias[widx] & dosage_present_hwalias[widx];
                    if (hw) {
                      male_missing_ct -= PopcountHW(hw);
                    }
                  }
                }
                const uintptr_t male_dosage_obs_ct = male_ct - male_missing_ct;
                cur_dosages[0] = male_dosage_obs_ct * S_CAST(uint64_t, kDosageMax);
                cur_dosages[1] = 0;
              }
            }
          } else {
            // chrX
            const PglErr reterr = PgrGetD(nullptr, pssi, raw_sample_ct, variant_uidx, pgrp, pgv.genovec, pgv.dosage_present, pgv.dosage_main, &pgv.dosage_ct);
            if (unlikely(reterr)) {
              new_err_info = (S_CAST(uint64_t, variant_uidx) << 32) | S_CAST(uint32_t, reterr);
              goto LoadAlleleAndGenoCountsThread_err;
            }
            if (sample_ct == raw_sample_ct) {
              ZeroTrailingNyps(raw_sample_ct, pgv.genovec);
              GenoarrCountFreqsUnsafe(pgv.genovec, sample_ct, genocounts);
            } else {
              GenoarrCountSubsetFreqs(pgv.genovec, sample_include_interleaved_vec, raw_sample_ct, sample_ct, genocounts);
            }
            GenoarrCountSubsetFreqs(pgv.genovec, sex_male_interleaved_vec, raw_sample_ct, male_ct, sex_specific_genocounts);
            hethap_ct = sex_specific_genocounts[1];
            // Imputation r2 is computed separately, by ComputeXImpR2().

            if (allele_presents_bytearr) {
              if (pgv.dosage_ct && ((sample_ct == raw_sample_ct) || (!IntersectionIsEmpty(sample_include, pgv.dosage_present, raw_sample_ctl)))) {
                // at least one dosage value is present, that's all we need to
                // know
                allele_presents_bytearr[cur_allele_idx_offset] = 128;
                allele_presents_bytearr[cur_allele_idx_offset + 1] = 128;
              } else {
                // only hardcalls matter
                if (genocounts[0] || genocounts[1]) {
                  allele_presents_bytearr[cur_allele_idx_offset] = 128;
                }
                if (genocounts[1] || genocounts[2]) {
                  allele_presents_bytearr[cur_allele_idx_offset + 1] = 128;
                }
              }
            }
            if (allele_ddosages) {
              uintptr_t alt1_ct = 4 * genocounts[2] + 2 * genocounts[1] - 2 * sex_specific_genocounts[2] - hethap_ct;  // nonmales count twice
              uint64_t alt1_ddosage = 0;  // in 32768ths, nonmales count twice
              uint32_t additional_dosage_ct = 0;  // missing hardcalls only; nonmales count twice
              // bugfix (12 Jul 2018): dosage_present may be null if dosage_ct
              // == 0
              if (pgv.dosage_ct) {
                uintptr_t sample_uidx_base = 0;
                uintptr_t dosage_present_bits = pgv.dosage_present[0];
                if (sample_ct == raw_sample_ct) {
                  for (uint32_t dosage_idx = 0; dosage_idx != pgv.dosage_ct; ++dosage_idx) {
                    const uintptr_t sample_uidx = BitIter1(pgv.dosage_present, &sample_uidx_base, &dosage_present_bits);
                    const uintptr_t cur_dosage_val = pgv.dosage_main[dosage_idx];
                    const uintptr_t sex_multiplier = 2 - IsSet(sex_male, sample_uidx);
                    alt1_ddosage += cur_dosage_val * sex_multiplier;

                    // could call GenoarrCountSubsetIntersectFreqs() twice
                    // instead, but since we've already manually extracted the
                    // sex bit it probably doesn't help?
                    const uintptr_t hardcall_code = GetNyparrEntry(pgv.genovec, sample_uidx);
                    if (hardcall_code != 3) {
                      alt1_ct -= hardcall_code * sex_multiplier;
                    } else {
                      additional_dosage_ct += sex_multiplier;
                    }
                  }
                } else {
                  for (uint32_t dosage_idx = 0; dosage_idx != pgv.dosage_ct; ++dosage_idx) {
                    const uintptr_t sample_uidx = BitIter1(pgv.dosage_present, &sample_uidx_base, &dosage_present_bits);
                    if (IsSet(sample_include, sample_uidx)) {
                      const uintptr_t cur_dosage_val = pgv.dosage_main[dosage_idx];
                      const uintptr_t sex_multiplier = 2 - IsSet(sex_male, sample_uidx);
                      alt1_ddosage += cur_dosage_val * sex_multiplier;
                      const uintptr_t hardcall_code = GetNyparrEntry(pgv.genovec, sample_uidx);
                      if (hardcall_code != 3) {
                        alt1_ct -= hardcall_code * sex_multiplier;
                      } else {
                        additional_dosage_ct += sex_multiplier;
                      }
                    }
                  }
                }
              }
              alt1_ddosage += alt1_ct * S_CAST(uint64_t, kDosageMid);

              // bugfix (14 May 2018): this didn't correctly distinguish
              // between missing vs. 'replaced' hardcalls
              const uintptr_t weighted_obs_ct = (2 * (sample_ct - genocounts[3]) - male_ct + sex_specific_genocounts[3] + additional_dosage_ct) * (2 * k1LU);

              allele_ddosages[cur_allele_idx_offset] = weighted_obs_ct * S_CAST(uint64_t, kDosageMid) - alt1_ddosage;
              allele_ddosages[cur_allele_idx_offset + 1] = alt1_ddosage;
            }
            if (x_male_geno_cts) {
              STD_ARRAY_REF(uint32_t, 3) cur_x_male_geno_cts = x_male_geno_cts[variant_uidx - x_start];
              cur_x_male_geno_cts[0] = sex_specific_genocounts[0];
              cur_x_male_geno_cts[1] = sex_specific_genocounts[1];
              cur_x_male_geno_cts[2] = sex_specific_genocounts[2];
            }
            // bugfix (19 Sep 2026): x_nosex_geno_cts can be defined without
            // x_male_geno_cts
            if (x_nosex_geno_cts) {
              GenoarrCountSubsetFreqs(pgv.genovec, nosex_interleaved_vec, raw_sample_ct, nosex_ct, sex_specific_genocounts);
              STD_ARRAY_REF(uint32_t, 3) cur_nosex_geno_cts = x_nosex_geno_cts[variant_uidx - x_start];
              cur_nosex_geno_cts[0] = sex_specific_genocounts[0];
              cur_nosex_geno_cts[1] = sex_specific_genocounts[1];
              cur_nosex_geno_cts[2] = sex_specific_genocounts[2];
            }
          }
          if (variant_missing_dosage_cts) {
            uint32_t missing_dosage_ct;
            if (!is_x_or_y) {
              missing_dosage_ct = sample_ct - ((cur_dosages[0] + cur_dosages[1]) / kDosageMax);
            } else if (is_y) {
              missing_dosage_ct = chry_missingstat_sample_ct - ((cur_dosages[0] + cur_dosages[1]) / kDosageMax);
            } else {
              if (pgv.dosage_ct) {
                ZeroTrailingNyps(raw_sample_ct, pgv.genovec);
                if (sample_ct == raw_sample_ct) {
                  missing_dosage_ct = GenoarrCountMissingInvsubsetUnsafe(pgv.genovec, pgv.dosage_present, raw_sample_ct);
                } else {
                  // genocounts[3] is already restricted to sample_include;
                  // subtract the missing hardcalls that have a dosage
                  missing_dosage_ct = genocounts[3];
                  const uint32_t raw_sample_ctl2 = NypCtToWordCt(raw_sample_ct);
                  const uintptr_t* genovec = pgv.genovec;
                  const Halfword* sample_include_hwalias = DowncastKWToHW(sample_include);
                  const Halfword* dosage_present_hwalias = DowncastWToHW(pgv.dosage_present);
                  for (uint32_t widx = 0; widx != raw_sample_ctl2; ++widx) {
                    const Halfword hw = Pack11ToHalfword(genovec[widx]) & sample_include_hwalias[widx] & dosage_present_hwalias[widx];
                    if (hw) {
                      missing_dosage_ct -= PopcountHW(hw);
                    }
                  }
                }
              } else {
                missing_dosage_ct = genocounts[3];
              }
            }
            variant_missing_dosage_cts[variant_uidx] = missing_dosage_ct;
          }
        } else {
          // multiallelic cases
          // Nonzero when all_dosages[] covers the samples that missing-dosage
          // counts are relative to.
          uint32_t md_counts_sample_ct = 0;
          if (!is_x_or_y) {
            const PglErr reterr = PgrGetMDCounts(sample_include, sample_include_interleaved_vec, pssi, sample_ct, variant_uidx, is_minimac3_r2, pgrp, imp_r2_vals? (&(imp_r2_vals[variant_uidx])) : nullptr, &hethap_ct, genocounts, all_dosages);
            if (unlikely(reterr)) {
              new_err_info = (S_CAST(uint64_t, variant_uidx) << 32) | S_CAST(uint32_t, reterr);
              goto LoadAlleleAndGenoCountsThread_err;
            }
            md_counts_sample_ct = sample_ct;
            if (allele_presents_bytearr) {
              for (uintptr_t aidx = 0; aidx != allele_ct; ++aidx) {
                if (all_dosages[aidx]) {
                  allele_presents_bytearr[cur_allele_idx_offset + aidx] = 128;
                }
              }
            }
            if (!is_nonxy_haploid) {
              hethap_ct = 0;
              if (allele_ddosages) {
                for (uintptr_t aidx = 0; aidx != allele_ct; ++aidx) {
                  allele_ddosages[cur_allele_idx_offset + aidx] = all_dosages[aidx] * 2;
                }
              }
            } else {
              if (imp_r2_vals && (!is_minimac3_r2)) {
                imp_r2_vals[variant_uidx] *= 0.5;
              }
              if (allele_ddosages) {
                memcpy(&(allele_ddosages[cur_allele_idx_offset]), all_dosages, allele_ct * sizeof(int64_t));
              }
            }
          } else if (is_y) {
            if ((nonfemale_ct == chry_missingstat_sample_ct) && ((!allele_presents_bytearr) || (sample_ct == nonfemale_ct))) {
              const PglErr reterr = PgrGetMDCounts(sex_nonfemale, sex_nonfemale_interleaved_vec, pssi, nonfemale_ct, variant_uidx, 0, pgrp, imp_r2_vals? (&(imp_r2_vals[variant_uidx])) : nullptr, &hethap_ct, genocounts, all_dosages);
              if (unlikely(reterr)) {
                new_err_info = (S_CAST(uint64_t, variant_uidx) << 32) | S_CAST(uint32_t, reterr);
                goto LoadAlleleAndGenoCountsThread_err;
              }
              md_counts_sample_ct = chry_missingstat_sample_ct;
              // MaCH-r2 mode; see the biallelic case.
              if (imp_r2_vals) {
                imp_r2_vals[variant_uidx] *= 0.5;
              }
              if (allele_presents_bytearr) {
                for (uintptr_t aidx = 0; aidx != allele_ct; ++aidx) {
                  if (all_dosages[aidx]) {
                    allele_presents_bytearr[cur_allele_idx_offset + aidx] = 128;
                  }
                }
              }
              if (allele_ddosages) {
                memcpy(&(allele_ddosages[cur_allele_idx_offset]), all_dosages, allele_ct * sizeof(int64_t));
              }
              if (raw_geno_cts) {
                STD_ARRAY_REF(uint32_t, 3) cur_raw_geno_cts = raw_geno_cts[variant_uidx];
                cur_raw_geno_cts[0] = genocounts[0];
                cur_raw_geno_cts[1] = genocounts[1];
                cur_raw_geno_cts[2] = genocounts[2];
              }
            } else {
              // females need to be counted for allele_presents, and ignored
              // elsewhere.
              // unknown-sex might need to be excluded from missing-genotype
              // and hethap counts.
              // md_sum_buf is only allocated when multiallelic dosages may be
              // present.
              const PglErr reterr = md_sum_buf? PgrGetMD(nullptr, pssi, raw_sample_ct, variant_uidx, pgrp, &pgv) : PgrGetM(nullptr, pssi, raw_sample_ct, variant_uidx, pgrp, &pgv);
              if (unlikely(reterr)) {
                new_err_info = (S_CAST(uint64_t, variant_uidx) << 32) | S_CAST(uint32_t, reterr);
                goto LoadAlleleAndGenoCountsThread_err;
              }
              const uint32_t has_dosage = md_sum_buf && pgv.dosage_ct;
              ZeroTrailingNyps(raw_sample_ct, pgv.genovec);
              uint64_t* two_cts = &(all_dosages[allele_ct]);
              uintptr_t hethap_x2 = 0;
              if (!has_dosage) {
                // possible todo: use a specialized function which just checks
                // which alleles exist
                GetMFlatCounts64(sample_include, sample_include_interleaved_vec, &pgv, raw_sample_ct, sample_ct, allele_ct, genocounts, all_dosages);
                if (allele_presents_bytearr) {
                  for (uintptr_t aidx = 0; aidx != allele_ct; ++aidx) {
                    if (all_dosages[aidx]) {
                      allele_presents_bytearr[cur_allele_idx_offset + aidx] = 128;
                    }
                  }
                }

                GetMCounts64(sex_nonfemale, sex_nonfemale_interleaved_vec, &pgv, raw_sample_ct, nonfemale_ct, allele_ct, genocounts, all_dosages, two_cts);
                if (allele_ddosages) {
                  for (uintptr_t aidx = 0; aidx != allele_ct; ++aidx) {
                    allele_ddosages[cur_allele_idx_offset + aidx] = all_dosages[aidx] * kDosageMid + two_cts[aidx] * kDosageMax;
                  }
                }
                for (uint32_t aidx = 0; aidx != allele_ct; ++aidx) {
                  hethap_x2 += all_dosages[aidx];
                }
                if (imp_r2_vals) {
                  for (uint32_t aidx = 0; aidx != allele_ct; ++aidx) {
                    const uint64_t one_ct = all_dosages[aidx];
                    const uint64_t two_ct = two_cts[aidx];
                    // now sums
                    all_dosages[aidx] = one_ct * kDosageMid + two_ct * kDosageMax;
                    // now ssqs
                    two_cts[aidx] = one_ct * kDosageMid * kDosageMid + two_ct * kDosageMax * kDosageMax;
                  }
                  imp_r2_vals[variant_uidx] = 0.5 * MultiallelicDiploidMachR2(all_dosages, two_cts, nonfemale_ct - genocounts[3], allele_ct);
                }
              } else {
                uint64_t* md_sums = md_sum_buf;
                uint64_t* md_ssqs = &(md_sum_buf[allele_ct]);
                uint64_t* md_two_cts = &(md_sum_buf[2 * allele_ct]);
                if (allele_presents_bytearr) {
                  GetMDosageSums(sample_include, &pgv, raw_sample_ct, allele_ct, md_hc_mask, md_two_cts, md_sums, nullptr);
                  for (uintptr_t aidx = 0; aidx != allele_ct; ++aidx) {
                    if (md_sums[aidx]) {
                      allele_presents_bytearr[cur_allele_idx_offset + aidx] = 128;
                    }
                  }
                }
                const uint32_t nm_ct = GetMDosageSums(sex_nonfemale, &pgv, raw_sample_ct, allele_ct, md_hc_mask, md_two_cts, md_sums, imp_r2_vals? md_ssqs : nullptr);
                if (allele_ddosages) {
                  memcpy(&(allele_ddosages[cur_allele_idx_offset]), md_sums, allele_ct * sizeof(int64_t));
                }
                if (imp_r2_vals) {
                  imp_r2_vals[variant_uidx] = 0.5 * MultiallelicDiploidMachR2(md_sums, md_ssqs, nm_ct, allele_ct);
                }
                // Hardcall-based genotype and hethap counts.
                GetMCounts64(sex_nonfemale, sex_nonfemale_interleaved_vec, &pgv, raw_sample_ct, nonfemale_ct, allele_ct, genocounts, all_dosages, two_cts);
                for (uint32_t aidx = 0; aidx != allele_ct; ++aidx) {
                  hethap_x2 += all_dosages[aidx];
                }
              }
              // argh
              if (raw_geno_cts) {
                STD_ARRAY_REF(uint32_t, 3) cur_raw_geno_cts = raw_geno_cts[variant_uidx];
                cur_raw_geno_cts[0] = genocounts[0];
                cur_raw_geno_cts[1] = genocounts[1];
                cur_raw_geno_cts[2] = genocounts[2];
              }
              if (nonfemale_ct != chry_missingstat_sample_ct) {
                GetMCounts64(sex_male, sex_male_interleaved_vec, &pgv, raw_sample_ct, male_ct, allele_ct, genocounts, all_dosages, two_cts);
                hethap_x2 = 0;
                for (uint32_t aidx = 0; aidx != allele_ct; ++aidx) {
                  hethap_x2 += all_dosages[aidx];
                }
              }
              hethap_ct = hethap_x2 / 2;
              if (has_dosage && variant_missing_dosage_cts) {
                // Missing-dosage counts are relative to the chrY missing-stat
                // samples (males, or all nonfemales).
                GetMDosageSums((nonfemale_ct != chry_missingstat_sample_ct)? sex_male : sex_nonfemale, &pgv, raw_sample_ct, allele_ct, md_hc_mask, &(md_sum_buf[2 * allele_ct]), all_dosages, nullptr);
                md_counts_sample_ct = chry_missingstat_sample_ct;
              }
            }
          } else {
            // chrX
            // md_sum_buf is only allocated when multiallelic dosages may be
            // present.
            const PglErr reterr = md_sum_buf? PgrGetMD(nullptr, pssi, raw_sample_ct, variant_uidx, pgrp, &pgv) : PgrGetM(nullptr, pssi, raw_sample_ct, variant_uidx, pgrp, &pgv);
            if (unlikely(reterr)) {
              new_err_info = (S_CAST(uint64_t, variant_uidx) << 32) | S_CAST(uint32_t, reterr);
              goto LoadAlleleAndGenoCountsThread_err;
            }
            const uint32_t has_dosage = md_sum_buf && pgv.dosage_ct;
            ZeroTrailingNyps(raw_sample_ct, pgv.genovec);
            // Imputation r2 is computed separately, by ComputeXImpR2(), so
            // flat counts are fine.
            GetMFlatCounts64(sample_include, sample_include_interleaved_vec, &pgv, raw_sample_ct, sample_ct, allele_ct, genocounts, all_dosages);

            // Double all counts, then subtract male counts.
            for (uint32_t aidx = 0; aidx != allele_ct; ++aidx) {
              all_dosages[aidx] *= 2;
            }
            GenoarrCountSubsetFreqs(pgv.genovec, sex_male_interleaved_vec, raw_sample_ct, male_ct, sex_specific_genocounts);
            hethap_ct = sex_specific_genocounts[1];
            if (male_ct) {
              all_dosages[0] -= 2 * sex_specific_genocounts[0] + hethap_ct;

              // may underflow
              all_dosages[1] -= 2 * sex_specific_genocounts[2] + hethap_ct;

              if (pgv.patch_01_ct) {
                uintptr_t sample_widx = 0;
                uintptr_t patch_01_bits = pgv.patch_01_set[0];
                uint32_t male_patch_01_ct = 0;
                for (uint32_t uii = 0; uii != pgv.patch_01_ct; ++uii) {
                  const uintptr_t lowbit = BitIter1y(pgv.patch_01_set, &sample_widx, &patch_01_bits);
                  if (sex_male[sample_widx] & lowbit) {
                    ++male_patch_01_ct;
                    all_dosages[pgv.patch_01_vals[uii]] -= 1;
                  }
                }
                all_dosages[1] += male_patch_01_ct;
              }
              if (pgv.patch_10_ct) {
                uintptr_t sample_widx = 0;
                uintptr_t patch_10_bits = pgv.patch_10_set[0];
                uint32_t male_patch_10_ct = 0;
                for (uint32_t uii = 0; uii != pgv.patch_10_ct; ++uii) {
                  const uintptr_t lowbit = BitIter1y(pgv.patch_10_set, &sample_widx, &patch_10_bits);
                  if (sex_male[sample_widx] & lowbit) {
                    ++male_patch_10_ct;
                    const AlleleCode code_lo = pgv.patch_10_vals[2 * uii];
                    const AlleleCode code_hi = pgv.patch_10_vals[2 * uii + 1];
                    all_dosages[code_lo] -= 1;
                    all_dosages[code_hi] -= 1;
                    hethap_ct += (code_lo != code_hi);
                  }
                }
                all_dosages[1] += male_patch_10_ct * 2;
              }
            }
            if (!has_dosage) {
              if (allele_presents_bytearr) {
                for (uintptr_t allele_idx = 0; allele_idx != allele_ct; ++allele_idx) {
                  if (all_dosages[allele_idx]) {
                    allele_presents_bytearr[cur_allele_idx_offset + allele_idx] = 128;
                  }
                }
              }
              if (allele_ddosages) {
                for (uintptr_t aidx = 0; aidx != allele_ct; ++aidx) {
                  allele_ddosages[cur_allele_idx_offset + aidx] = all_dosages[aidx] * kDosageMid;
                }
              }
            } else {
              // Same arithmetic as above, with dosages: every sample's
              // (diploid-scale) sums count twice, minus the males' once, so
              // each male call counts as one copy.  (Unknown-sex samples count
              // as diploid, as in the biallelic case.)
              uint64_t* male_sums = md_sum_buf;
              uint64_t* md_two_cts = &(md_sum_buf[2 * allele_ct]);
              GetMDosageSums(sample_include, &pgv, raw_sample_ct, allele_ct, md_hc_mask, md_two_cts, all_dosages, nullptr);
              if (male_ct) {
                GetMDosageSums(sex_male, &pgv, raw_sample_ct, allele_ct, md_hc_mask, md_two_cts, male_sums, nullptr);
              } else {
                ZeroU64Arr(allele_ct, male_sums);
              }
              for (uintptr_t aidx = 0; aidx != allele_ct; ++aidx) {
                const uint64_t cur_ddosage = 2 * all_dosages[aidx] - male_sums[aidx];
                if (allele_presents_bytearr && cur_ddosage) {
                  allele_presents_bytearr[cur_allele_idx_offset + aidx] = 128;
                }
                if (allele_ddosages) {
                  allele_ddosages[cur_allele_idx_offset + aidx] = cur_ddosage;
                }
              }
              // all_dosages[] now covers sample_include, for the missing-dosage
              // count.
              md_counts_sample_ct = sample_ct;
            }
            if (x_male_geno_cts) {
              STD_ARRAY_REF(uint32_t, 3) cur_x_male_geno_cts = x_male_geno_cts[variant_uidx - x_start];
              cur_x_male_geno_cts[0] = sex_specific_genocounts[0];
              cur_x_male_geno_cts[1] = sex_specific_genocounts[1];
              cur_x_male_geno_cts[2] = sex_specific_genocounts[2];
            }
            if (x_nosex_geno_cts) {
              GenoarrCountSubsetFreqs(pgv.genovec, nosex_interleaved_vec, raw_sample_ct, nosex_ct, sex_specific_genocounts);
              STD_ARRAY_REF(uint32_t, 3) cur_nosex_geno_cts = x_nosex_geno_cts[variant_uidx - x_start];
              cur_nosex_geno_cts[0] = sex_specific_genocounts[0];
              cur_nosex_geno_cts[1] = sex_specific_genocounts[1];
              cur_nosex_geno_cts[2] = sex_specific_genocounts[2];
            }
          }
          if (variant_missing_dosage_cts) {
            uint32_t missing_dosage_ct = genocounts[3];
            if (md_counts_sample_ct) {
              // Each nonmissing sample contributes kDosageMax in total.  (For
              // hardcall-only records, this equals genocounts[3].)
              uint64_t dosage_tot = 0;
              for (uintptr_t aidx = 0; aidx != allele_ct; ++aidx) {
                dosage_tot += all_dosages[aidx];
              }
              missing_dosage_ct = md_counts_sample_ct - (dosage_tot / kDosageMax);
            }
            variant_missing_dosage_cts[variant_uidx] = missing_dosage_ct;
          }
        }
        if (imp_r2_vals && is_x_or_y && (!is_y)) {
          const PglErr reterr = ComputeXImpR2(ctx, variant_uidx, allele_ct, pgrp, &pssi, x_imp_r2_buf, &(imp_r2_vals[variant_uidx]));
          if (unlikely(reterr)) {
            new_err_info = (S_CAST(uint64_t, variant_uidx) << 32) | S_CAST(uint32_t, reterr);
            goto LoadAlleleAndGenoCountsThread_err;
          }
        }
        if (raw_geno_cts && (!is_y)) {
          STD_ARRAY_REF(uint32_t, 3) cur_raw_geno_cts = raw_geno_cts[variant_uidx];
          cur_raw_geno_cts[0] = genocounts[0];
          cur_raw_geno_cts[1] = genocounts[1];
          cur_raw_geno_cts[2] = genocounts[2];
        }
        if (variant_missing_hc_cts) {
          variant_missing_hc_cts[variant_uidx] = genocounts[3];
          if (variant_hethap_cts && (variant_uidx >= first_hap_uidx)) {
            variant_hethap_cts[variant_uidx - first_hap_uidx] = hethap_ct;
          }
        }
      }
      if (++subset_idx == subset_ct) {
        break;
      }
      sample_include = ctx->founder_info;
      sample_include_interleaved_vec = ctx->founder_info_interleaved_vec;
      sample_include_cumulative_popcounts = ctx->founder_info_cumulative_popcounts;
      sex_male = ctx->founder_male;
      sex_male_interleaved_vec = ctx->founder_male_interleaved_vec;
      sex_nonfemale = ctx->founder_nonfemale;
      sex_nonfemale_interleaved_vec = ctx->founder_nonfemale_interleaved_vec;
      sex_nonfemale_cumulative_popcounts = ctx->founder_nonfemale_cumulative_popcounts;

      nosex_interleaved_vec = ctx->founder_nosex_interleaved_vec;

      sample_ct = ctx->founder_ct;
      male_ct = ctx->founder_male_ct;
      nosex_ct = ctx->founder_nosex_ct;
      nonfemale_ct = male_ct + nosex_ct;
      chry_missingstat_sample_ct = ctx->founder_chry_missingstat_sample_ct;
      allele_presents_bytearr = nullptr;
      allele_ddosages = ctx->founder_allele_ddosages;
      variant_missing_hc_cts = nullptr;
      variant_missing_dosage_cts = nullptr;
      raw_geno_cts = ctx->founder_raw_geno_cts;
      x_male_geno_cts = ctx->founder_x_male_geno_cts;
      x_nosex_geno_cts = ctx->founder_x_nosex_geno_cts;
      imp_r2_vals = nullptr;
    }
    while (0) {
    LoadAlleleAndGenoCountsThread_err:
      UpdateU64IfSmaller(new_err_info, &ctx->err_info);
    }
  } while (!THREAD_BLOCK_FINISH(arg));
  if (missing_hc_acc1) {
    VcountIncr4To8(missing_hc_acc4, acc1_vec_ct * 4, missing_hc_acc8);
    VcountIncr8To32(missing_hc_acc8, acc1_vec_ct * 8, missing_hc_acc32);
  }
  THREAD_RETURN;
}

PglErr LoadAlleleAndGenoCounts(const uintptr_t* sample_include, const uintptr_t* founder_info, const uintptr_t* sex_nm, const uintptr_t* sex_male, const uintptr_t* variant_include, const ChrInfo* cip, const uintptr_t* allele_idx_offsets, uint32_t raw_sample_ct, uint32_t sample_ct, uint32_t founder_ct, uint32_t male_ct, uint32_t nosex_ct, uint32_t raw_variant_ct, uint32_t variant_ct, uint32_t first_hap_uidx, uint32_t is_minimac3_r2, uint32_t y_nosex_missing_stats, uint32_t max_thread_ct, uintptr_t pgr_alloc_cacheline_ct, PgenFileInfo* pgfip, uintptr_t* allele_presents, uint64_t* allele_ddosages, uint64_t* founder_allele_ddosages, uint32_t* variant_missing_hc_cts, uint32_t* variant_missing_dosage_cts, uint32_t* variant_hethap_cts, STD_ARRAY_PTR_DECL(uint32_t, 3, raw_geno_cts), STD_ARRAY_PTR_DECL(uint32_t, 3, founder_raw_geno_cts), STD_ARRAY_PTR_DECL(uint32_t, 3, x_male_geno_cts), STD_ARRAY_PTR_DECL(uint32_t, 3, founder_x_male_geno_cts), STD_ARRAY_PTR_DECL(uint32_t, 3, x_nosex_geno_cts), STD_ARRAY_PTR_DECL(uint32_t, 3, founder_x_nosex_geno_cts), double* imp_r2_vals, uint32_t* sample_missing_hc_incr, uint32_t* x_imp_r2_computed_ptr) {
  unsigned char* bigstack_mark = g_bigstack_base;
  unsigned char* bigstack_end_mark = g_bigstack_end;
  PglErr reterr = kPglRetSuccess;
  ThreadGroup tg;
  PreinitThreads(&tg);
  LoadAlleleAndGenoCountsCtx ctx;
  *x_imp_r2_computed_ptr = 0;
  {
    if (!variant_ct) {
      goto LoadAlleleAndGenoCounts_ret_1;
    }

    // four cases:
    // 1. allele_ddosages, raw_geno_cts, and/or variant_missing_{hc,dosage}_cts
    //    required, and that's it
    // 2. founder_allele_ddosages and/or founder_raw_geno_cts required, and
    //    that's it
    // 3. both required, and founder_ct != sample_ct.
    // 4. both required, and founder_ct == sample_ct.  caller is expected to
    //    make founder_allele_ddosages and allele_ddosages point to the same
    //    memory, ditto for founder_raw_geno_cts/raw_geno_cts.
    const uint32_t only_founder_cts_required = (!allele_presents) && (!allele_ddosages) && (!raw_geno_cts) && (!variant_missing_hc_cts) && (!variant_missing_dosage_cts);
    const uint32_t two_subsets_required = (founder_ct != sample_ct) && (!only_founder_cts_required) && (founder_allele_ddosages || founder_raw_geno_cts);
    ctx.cip = cip;
    ctx.sample_include = only_founder_cts_required? founder_info : sample_include;
    ctx.raw_sample_ct = raw_sample_ct;
    ctx.sample_ct = only_founder_cts_required? founder_ct : sample_ct;
    ctx.allele_ddosages = only_founder_cts_required? founder_allele_ddosages : allele_ddosages;
    ctx.raw_geno_cts = only_founder_cts_required? founder_raw_geno_cts : raw_geno_cts;
    ctx.x_male_geno_cts = only_founder_cts_required? founder_x_male_geno_cts : x_male_geno_cts;
    ctx.x_nosex_geno_cts = only_founder_cts_required? founder_x_nosex_geno_cts : x_nosex_geno_cts;
    ctx.imp_r2_vals = imp_r2_vals;
    const uint32_t raw_sample_ctl = BitCtToWordCt(raw_sample_ct);
    const uint32_t raw_sample_ctv = BitCtToVecCt(raw_sample_ct);
    if (unlikely(bigstack_alloc_w(raw_sample_ctv * kWordsPerVec, &ctx.sample_include_interleaved_vec) ||
                 bigstack_alloc_u32(raw_sample_ctl, &ctx.sample_include_cumulative_popcounts) ||
                 bigstack_alloc_w(raw_sample_ctv * kWordsPerVec, &ctx.sex_male_interleaved_vec) ||
                 bigstack_alloc_u32(raw_sample_ctl, &ctx.sex_nonfemale_cumulative_popcounts))) {
      goto LoadAlleleAndGenoCounts_ret_NOMEM;
    }
    FillInterleavedMaskVec(ctx.sample_include, raw_sample_ctv, ctx.sample_include_interleaved_vec);
    FillCumulativePopcounts(ctx.sample_include, raw_sample_ctl, ctx.sample_include_cumulative_popcounts);
    if ((founder_ct == sample_ct) || (!only_founder_cts_required)) {
      ctx.sex_male = sex_male;
    } else {
      // no nonfounder counts required
      uintptr_t* new_sex_male;
      if (unlikely(bigstack_alloc_w(raw_sample_ctv * kWordsPerVec, &new_sex_male))) {
        goto LoadAlleleAndGenoCounts_ret_NOMEM;
      }
      BitvecAndCopy(sex_male, founder_info, raw_sample_ctl, new_sex_male);
      ZeroTrailingWords(raw_sample_ctl, new_sex_male);
      ctx.sex_male = new_sex_male;
    }
    FillInterleavedMaskVec(ctx.sex_male, raw_sample_ctv, ctx.sex_male_interleaved_vec);
    // slightly wasteful, but founder_male_ct isn't precomputed
    ctx.male_ct = PopcountWords(ctx.sex_male, raw_sample_ctl);
    ctx.nosex_ct = 0;
    if (nosex_ct) {
      uintptr_t* sex_nonfemale;
      if (unlikely(bigstack_alloc_w(raw_sample_ctv * kWordsPerVec, &sex_nonfemale) ||
                   bigstack_alloc_w(raw_sample_ctv * kWordsPerVec, &ctx.sex_nonfemale_interleaved_vec))) {
        goto LoadAlleleAndGenoCounts_ret_NOMEM;
      }
      if ((founder_ct == sample_ct) || (!only_founder_cts_required)) {
        // bugfix (30 May 2025): sex_nonfemale initialization was incorrect
        // when sample_ct != raw_sample_ct
        BitvecXor3Copy(ctx.sample_include, ctx.sex_male, sex_nm, raw_sample_ctl, sex_nonfemale);
      } else {
        BitvecInvmaskCopy(founder_info, sex_nm, raw_sample_ctl, sex_nonfemale);
        BitvecOr(ctx.sex_male, raw_sample_ctl, sex_nonfemale);
      }
      ZeroTrailingWords(raw_sample_ctl, sex_nonfemale);
      ctx.sex_nonfemale = sex_nonfemale;
      const uint32_t nonfemale_ct = PopcountWords(sex_nonfemale, raw_sample_ctl);
      ctx.nosex_ct = nonfemale_ct - ctx.male_ct;
      FillInterleavedMaskVec(sex_nonfemale, raw_sample_ctv, ctx.sex_nonfemale_interleaved_vec);
    } else {
      ctx.sex_nonfemale = ctx.sex_male;
      ctx.sex_nonfemale_interleaved_vec = ctx.sex_male_interleaved_vec;
    }
    FillCumulativePopcounts(ctx.sex_nonfemale, raw_sample_ctl, ctx.sex_nonfemale_cumulative_popcounts);
    ctx.chry_missingstat_sample_ct = y_nosex_missing_stats? (ctx.male_ct + ctx.nosex_ct) : ctx.male_ct;
    ctx.nosex_interleaved_vec = nullptr;
    uintptr_t* nosex_buf = nullptr;
    if (x_nosex_geno_cts || founder_x_nosex_geno_cts) {
      if (unlikely(bigstack_end_alloc_w(raw_sample_ctl, &nosex_buf) ||
                   bigstack_alloc_w(raw_sample_ctv * kWordsPerVec, &ctx.nosex_interleaved_vec))) {
        goto LoadAlleleAndGenoCounts_ret_NOMEM;
      }
      BitvecInvmaskCopy(ctx.sample_include, sex_nm, raw_sample_ctl, nosex_buf);
      ZeroTrailingWords(raw_sample_ctl, nosex_buf);
      FillInterleavedMaskVec(nosex_buf, raw_sample_ctv, ctx.nosex_interleaved_vec);
    }

    ctx.variant_missing_hc_cts = variant_missing_hc_cts;
    ctx.variant_missing_dosage_cts = variant_missing_dosage_cts;
    ctx.variant_hethap_cts = variant_hethap_cts;
    ctx.first_hap_uidx = first_hap_uidx;
    ctx.is_minimac3_r2 = is_minimac3_r2;
    ctx.x_imp_r2_mode = kXImpR2Na;
    ctx.sex_female = nullptr;
    ctx.sex_female_interleaved_vec = nullptr;
    ctx.sex_female_cumulative_popcounts = nullptr;
    uint32_t x_code_unused;
    if (imp_r2_vals && ctx.sample_ct && (!ctx.nosex_ct) && XymtExists(cip, kChrOffsetX, &x_code_unused)) {
      if (!ctx.male_ct) {
        ctx.x_imp_r2_mode = kXImpR2Female;
      } else if (ctx.male_ct == ctx.sample_ct) {
        ctx.x_imp_r2_mode = kXImpR2Male;
      } else if (is_minimac3_r2) {
        ctx.x_imp_r2_mode = kXImpR2Mixed;
        if (unlikely(bigstack_alloc_w(raw_sample_ctv * kWordsPerVec, &ctx.sex_female) ||
                     bigstack_alloc_w(raw_sample_ctv * kWordsPerVec, &ctx.sex_female_interleaved_vec) ||
                     bigstack_alloc_u32(raw_sample_ctl, &ctx.sex_female_cumulative_popcounts))) {
          goto LoadAlleleAndGenoCounts_ret_NOMEM;
        }
        BitvecInvmaskCopy(ctx.sample_include, ctx.sex_male, raw_sample_ctl, ctx.sex_female);
        ZeroTrailingWords(raw_sample_ctl, ctx.sex_female);
        FillInterleavedMaskVec(ctx.sex_female, raw_sample_ctv, ctx.sex_female_interleaved_vec);
        FillCumulativePopcounts(ctx.sex_female, raw_sample_ctl, ctx.sex_female_cumulative_popcounts);
      }
    }
    *x_imp_r2_computed_ptr = (ctx.x_imp_r2_mode != kXImpR2Na);

    ctx.founder_info = nullptr;
    ctx.founder_info_interleaved_vec = nullptr;
    ctx.founder_info_cumulative_popcounts = nullptr;
    ctx.founder_male = nullptr;
    ctx.founder_male_interleaved_vec = nullptr;
    ctx.founder_nonfemale = nullptr;
    ctx.founder_nonfemale_interleaved_vec = nullptr;
    ctx.founder_nonfemale_cumulative_popcounts = nullptr;
    ctx.founder_nosex_interleaved_vec = nullptr;
    ctx.founder_ct = 0;
    ctx.founder_male_ct = 0;
    ctx.founder_nosex_ct = 0;
    ctx.founder_chry_missingstat_sample_ct = 0;
    ctx.founder_allele_ddosages = nullptr;
    ctx.founder_raw_geno_cts = nullptr;
    ctx.founder_x_male_geno_cts = nullptr;
    ctx.founder_x_nosex_geno_cts = nullptr;
    if (two_subsets_required) {
      if (founder_ct) {
        ctx.founder_info = founder_info;
        if (unlikely(bigstack_alloc_w(raw_sample_ctv * kWordsPerVec, &ctx.founder_info_interleaved_vec) ||
                     bigstack_alloc_u32(raw_sample_ctl, &ctx.founder_info_cumulative_popcounts) ||
                     bigstack_alloc_w(raw_sample_ctv * kWordsPerVec, &ctx.founder_male) ||
                     bigstack_alloc_w(raw_sample_ctv * kWordsPerVec, &ctx.founder_male_interleaved_vec) ||
                     bigstack_alloc_u32(raw_sample_ctl, &ctx.founder_nonfemale_cumulative_popcounts))) {
          goto LoadAlleleAndGenoCounts_ret_NOMEM;
        }
        FillInterleavedMaskVec(founder_info, raw_sample_ctv, ctx.founder_info_interleaved_vec);
        FillCumulativePopcounts(founder_info, raw_sample_ctl, ctx.founder_info_cumulative_popcounts);
        BitvecAndCopy(sex_male, founder_info, raw_sample_ctl, ctx.founder_male);
        ZeroTrailingWords(raw_sample_ctl, ctx.founder_male);
        FillInterleavedMaskVec(ctx.founder_male, raw_sample_ctv, ctx.founder_male_interleaved_vec);
        ctx.founder_male_ct = PopcountWords(ctx.founder_male, raw_sample_ctl);
        if (ctx.nosex_ct) {
          if (unlikely(bigstack_alloc_w(raw_sample_ctv * kWordsPerVec, &ctx.founder_nonfemale) ||
                       bigstack_alloc_w(raw_sample_ctv * kWordsPerVec, &ctx.founder_nonfemale_interleaved_vec))) {
            goto LoadAlleleAndGenoCounts_ret_NOMEM;
          }
          BitvecInvmaskCopy(founder_info, sex_nm, raw_sample_ctl, ctx.founder_nonfemale);
          BitvecOr(ctx.founder_male, raw_sample_ctl, ctx.founder_nonfemale);
          ZeroTrailingWords(raw_sample_ctl, ctx.founder_nonfemale);
          const uint32_t founder_nonfemale_ct = PopcountWords(ctx.founder_nonfemale, raw_sample_ctl);
          ctx.founder_nosex_ct = founder_nonfemale_ct - ctx.founder_male_ct;
          FillInterleavedMaskVec(ctx.founder_nonfemale, raw_sample_ctv, ctx.founder_nonfemale_interleaved_vec);
        } else {
          ctx.founder_nonfemale = ctx.founder_male;
          ctx.founder_nonfemale_interleaved_vec = ctx.founder_male_interleaved_vec;
        }
        FillCumulativePopcounts(ctx.founder_nonfemale, raw_sample_ctl, ctx.founder_nonfemale_cumulative_popcounts);
        ctx.founder_chry_missingstat_sample_ct = y_nosex_missing_stats? (ctx.founder_male_ct + ctx.founder_nosex_ct) : ctx.founder_male_ct;
        if (ctx.founder_nosex_ct) {
          // caller currently responsible for ensuring that when
          // founder_nosex_ct is zero, founder_x_nosex_geno_cts == nullptr
          if (founder_x_nosex_geno_cts) {
            if (unlikely(bigstack_alloc_w(raw_sample_ctv * kWordsPerVec, &ctx.founder_nosex_interleaved_vec))) {
              goto LoadAlleleAndGenoCounts_ret_NOMEM;
            }
            BitvecAnd(founder_info, raw_sample_ctl, nosex_buf);
            ZeroTrailingWords(raw_sample_ctl, nosex_buf);
            FillInterleavedMaskVec(nosex_buf, raw_sample_ctv, ctx.founder_nosex_interleaved_vec);
            ctx.founder_x_nosex_geno_cts = founder_x_nosex_geno_cts;
          }
        }
        ctx.founder_ct = founder_ct;
        ctx.founder_allele_ddosages = founder_allele_ddosages;
        ctx.founder_raw_geno_cts = founder_raw_geno_cts;
        ctx.founder_x_male_geno_cts = founder_x_male_geno_cts;
      } else {
        if (founder_allele_ddosages) {
          ZeroU64Arr(allele_idx_offsets? allele_idx_offsets[raw_variant_ct] : (2 * raw_variant_ct), founder_allele_ddosages);
        }
        if (founder_raw_geno_cts) {
          memset(founder_raw_geno_cts, 0, raw_variant_ct * (3 * sizeof(int32_t)));
        }
      }
    } else if (founder_ct == sample_ct) {
      // bugfix: some founder and some nonfounder counts required
      if ((!ctx.allele_ddosages) && founder_allele_ddosages) {
        ctx.allele_ddosages = founder_allele_ddosages;
      }
      if ((!ctx.raw_geno_cts) && founder_raw_geno_cts) {
        ctx.raw_geno_cts = founder_raw_geno_cts;
      }
      if ((!ctx.x_male_geno_cts) && founder_x_male_geno_cts) {
        ctx.x_male_geno_cts = founder_x_male_geno_cts;
      }
      if ((!ctx.x_nosex_geno_cts) && founder_x_nosex_geno_cts) {
        ctx.x_nosex_geno_cts = founder_x_nosex_geno_cts;
      }
    }
    const uintptr_t raw_allele_ct = allele_idx_offsets? allele_idx_offsets[raw_variant_ct] : (2 * raw_variant_ct);
    // the fused per-sample missingness tally still needs the pass even when
    // there are no (founder) samples to count genotypes for
    if ((!ctx.sample_ct) && (!sample_missing_hc_incr)) {
      if (allele_presents) {
        ZeroWArr(BitCtToWordCt(raw_allele_ct), allele_presents);
      }
      if (ctx.allele_ddosages) {
        ZeroU64Arr(raw_allele_ct, ctx.allele_ddosages);
      }
      if (ctx.raw_geno_cts) {
        memset(ctx.raw_geno_cts, 0, raw_variant_ct * (3 * sizeof(int32_t)));
      }
      // early exit
      goto LoadAlleleAndGenoCounts_ret_1;
    }
    BigstackEndReset(bigstack_end_mark);  // free nosex_buf
    if (allele_presents) {
      const uintptr_t raw_allele_ct_a64 = RoundUpPow2(raw_allele_ct, kCacheline);
      if (unlikely(bigstack_left() < raw_allele_ct_a64)) {
        goto LoadAlleleAndGenoCounts_ret_NOMEM;
      }
      // fill byte-array instead of bitarray so multithreading works
      ctx.allele_presents_bytearr = S_CAST(unsigned char*, bigstack_alloc_raw(raw_allele_ct_a64));
      memset(ctx.allele_presents_bytearr, 0, raw_allele_ct_a64);
    } else {
      ctx.allele_presents_bytearr = nullptr;
    }

    uint32_t unused_chr_code;
    uint32_t unused_chr_code2;
    uint32_t xy_complications_present = ((allele_presents || allele_ddosages || founder_allele_ddosages || variant_missing_dosage_cts) && XymtExists(cip, kChrOffsetX, &unused_chr_code)) || (((ctx.chry_missingstat_sample_ct != ctx.male_ct + ctx.nosex_ct) || (allele_presents && (sample_ct != male_ct))) && XymtExists(cip, kChrOffsetY, &unused_chr_code2));
    const uint32_t xy_dosages_needed = (pgfip->gflags & kfPgenGlobalDosagePresent) && xy_complications_present;

    // todo: check when this saturates
    uint32_t calc_thread_ct = (max_thread_ct > 2)? (max_thread_ct - 1) : max_thread_ct;
    const uint32_t max_allele_ct = pgfip->max_allele_ct;
    uint32_t mhc_needed = 0;
    ctx.thread_read_mhc = nullptr;
    if ((max_allele_ct > 2) && (variant_hethap_cts || allele_presents || allele_ddosages || founder_allele_ddosages || imp_r2_vals)) {
      if (unlikely(bigstack_alloc_u64p(calc_thread_ct, &ctx.all_dosages))) {
        goto LoadAlleleAndGenoCounts_ret_NOMEM;
      }
      mhc_needed = (xy_complications_present || ((variant_hethap_cts || imp_r2_vals) && XymtExists(cip, kChrOffsetX, &unused_chr_code)));
      for (uint32_t tidx = 0; tidx != calc_thread_ct; ++tidx) {
        // double allocation size, to leave room for chrY ssqs
        if (unlikely(bigstack_alloc_u64(max_allele_ct * 2, &(ctx.all_dosages[tidx])))) {
          goto LoadAlleleAndGenoCounts_ret_NOMEM;
        }
      }
    } else {
      ctx.all_dosages = nullptr;
    }
    ctx.md_pgvs = nullptr;
    ctx.md_hc_masks = nullptr;
    ctx.md_sum_bufs = nullptr;
    if (xy_dosages_needed && ctx.all_dosages) {
      // ctx.all_dosages is non-null iff max_allele_ct > 2 and per-allele
      // counts are needed.
      const uint32_t md_allele_ct = MultiallelicDosageMaxAlleleCt(variant_include, allele_idx_offsets, pgfip->vrtypes, variant_ct);
      if (md_allele_ct) {
        if (unlikely(BIGSTACK_ALLOC_X(PgenVariant, calc_thread_ct, &ctx.md_pgvs) ||
                     bigstack_alloc_wp(calc_thread_ct, &ctx.md_hc_masks) ||
                     bigstack_alloc_u64p(calc_thread_ct, &ctx.md_sum_bufs))) {
          goto LoadAlleleAndGenoCounts_ret_NOMEM;
        }
        for (uint32_t tidx = 0; tidx != calc_thread_ct; ++tidx) {
          uint32_t* md_u_unused;
          int32_t* md_d_unused;
          if (unlikely(BigstackAllocMultidosage(raw_sample_ct, md_allele_ct, 0, &(ctx.md_pgvs[tidx]), &md_u_unused, &md_d_unused) ||
                       bigstack_alloc_w(raw_sample_ctl, &(ctx.md_hc_masks[tidx])) ||
                       bigstack_alloc_u64(max_allele_ct * 3, &(ctx.md_sum_bufs[tidx])))) {
            goto LoadAlleleAndGenoCounts_ret_NOMEM;
          }
        }
      }
    }
    ctx.x_imp_r2_bufs = nullptr;
    if (ctx.x_imp_r2_mode != kXImpR2Na) {
      if (unlikely(bigstack_alloc_u64p(calc_thread_ct, &ctx.x_imp_r2_bufs))) {
        goto LoadAlleleAndGenoCounts_ret_NOMEM;
      }
      for (uint32_t tidx = 0; tidx != calc_thread_ct; ++tidx) {
        if (unlikely(bigstack_alloc_u64(max_allele_ct * 4, &(ctx.x_imp_r2_bufs[tidx])))) {
          goto LoadAlleleAndGenoCounts_ret_NOMEM;
        }
      }
    }
    // When the caller asked for it, per-sample missingness is tallied here
    // rather than in a second pass over the same data.
    ctx.missing_hc_acc1 = nullptr;
    uintptr_t thread_alloc_cacheline_ct = 0;
    const uint32_t acc1_vec_ct = BitCtToVecCt(raw_sample_ct);
    const uintptr_t acc1_alloc_cacheline_ct = DivUp(acc1_vec_ct * (45 * k1LU * kBytesPerVec), kCacheline);
    // followed by raregeno and difflist_sample_ids buffers for sparse reads,
    // and per-sample missing counts from those reads
    const uint32_t fuse_max_difflist_len = raw_sample_ct / kPglMaxDifflistLenDivisor;
    const uintptr_t fuse_extra_cacheline_ct = DivUp(fuse_max_difflist_len, kNypsPerCacheline) + DivUp(fuse_max_difflist_len, kInt32PerCacheline) + DivUp(raw_sample_ct, kInt32PerCacheline);
    if (sample_missing_hc_incr) {
      if (unlikely(bigstack_alloc_wp(calc_thread_ct, &ctx.missing_hc_acc1))) {
        goto LoadAlleleAndGenoCounts_ret_NOMEM;
      }
      thread_alloc_cacheline_ct = acc1_alloc_cacheline_ct + fuse_extra_cacheline_ct;
    }
    STD_ARRAY_DECL(unsigned char*, 2, main_loadbufs);
    // defensive
    ctx.dosage_presents = nullptr;
    ctx.dosage_mains = nullptr;
    uint32_t read_block_size;
    // todo: check if raw_sample_ct should be replaced with sample_ct here
    if (unlikely(PgenMtLoadInit(variant_include, raw_sample_ct, variant_ct, bigstack_left(), pgr_alloc_cacheline_ct, thread_alloc_cacheline_ct, 0, 0, pgfip, &calc_thread_ct, &ctx.genovecs, mhc_needed? (&ctx.thread_read_mhc) : nullptr, nullptr, nullptr, xy_dosages_needed? (&ctx.dosage_presents) : nullptr, xy_dosages_needed? (&ctx.dosage_mains) : nullptr, nullptr, nullptr, &read_block_size, nullptr, main_loadbufs, &ctx.pgr_ptrs, &ctx.read_variant_uidx_starts))) {
      goto LoadAlleleAndGenoCounts_ret_NOMEM;
    }
    if (unlikely(SetThreadCt(calc_thread_ct, &tg))) {
      goto LoadAlleleAndGenoCounts_ret_NOMEM;
    }
    if (ctx.missing_hc_acc1) {
      const uintptr_t acc1_alloc = (acc1_alloc_cacheline_ct + fuse_extra_cacheline_ct) * kCacheline;
      for (uint32_t tidx = 0; tidx != calc_thread_ct; ++tidx) {
        ctx.missing_hc_acc1[tidx] = S_CAST(uintptr_t*, bigstack_alloc_raw(acc1_alloc));
      }
    }
    ctx.variant_include = variant_include;
    ctx.allele_idx_offsets = allele_idx_offsets;
    ctx.err_info = (~0LLU) << 32;
    SetThreadFuncAndData(LoadAlleleAndGenoCountsThread, &ctx, &tg);

    logputs("Calculating allele frequencies... ");
    fputs("0%", stdout);
    fflush(stdout);
    uint32_t pct = 0;

    uint32_t parity = 0;
    uint32_t read_block_idx = 0;
    uint32_t next_print_variant_idx = (variant_ct + 99) / 100;
    for (uint32_t variant_idx = 0; ; ) {
      const uint32_t cur_block_size = MultireadNonempty(variant_include, &tg, raw_variant_ct, read_block_size, pgfip, &read_block_idx, &reterr);
      if (unlikely(reterr)) {
        goto LoadAlleleAndGenoCounts_ret_PGR_FAIL;
      }
      if (variant_idx) {
        JoinThreads(&tg);
        reterr = S_CAST(PglErr, ctx.err_info);
        if (unlikely(reterr)) {
          PgenErrPrintNV(reterr, ctx.err_info >> 32);
          goto LoadAlleleAndGenoCounts_ret_1;
        }
      }
      if (!IsLastBlock(&tg)) {
        ctx.cur_block_size = cur_block_size;
        ComputeUidxStartPartition(variant_include, cur_block_size, calc_thread_ct, read_block_idx * read_block_size, ctx.read_variant_uidx_starts);
        PgrCopyBaseAndOffset(pgfip, calc_thread_ct, ctx.pgr_ptrs);
        if (variant_idx + cur_block_size == variant_ct) {
          DeclareLastThreadBlock(&tg);
        }
        if (unlikely(SpawnThreads(&tg))) {
          goto LoadAlleleAndGenoCounts_ret_THREAD_CREATE_FAIL;
        }
      }

      parity = 1 - parity;
      if (variant_idx == variant_ct) {
        break;
      }
      if (variant_idx >= next_print_variant_idx) {
        if (pct > 10) {
          putc_unlocked('\b', stdout);
        }
        pct = (variant_idx * 100LLU) / variant_ct;
        printf("\b\b%u%%", pct++);
        fflush(stdout);
        next_print_variant_idx = (pct * S_CAST(uint64_t, variant_ct) + 99) / 100;
      }

      ++read_block_idx;
      variant_idx += cur_block_size;
      // crucially, this is independent of the PgenReader block_base
      // pointers
      pgfip->block_base = main_loadbufs[parity];
    }
    if (ctx.missing_hc_acc1) {
      // Autosomal contribution only; the caller runs LoadSampleMissingCts()
      // over the remaining chromosomes and this adds to that result.
      const uint32_t sample_ctv = acc1_vec_ct * kBitsPerVec;
      const uintptr_t acc32_offset = acc1_vec_ct * (13 * k1LU * kWordsPerVec);
      uint32_t* scrambled_missing_hc_cts = R_CAST(uint32_t*, &(ctx.missing_hc_acc1[0][acc32_offset]));
      for (uint32_t tidx = 1; tidx != calc_thread_ct; ++tidx) {
        const uint32_t* thread_scrambled_missing_hc_cts = R_CAST(uint32_t*, &(ctx.missing_hc_acc1[tidx][acc32_offset]));
        for (uint32_t uii = 0; uii != sample_ctv; ++uii) {
          scrambled_missing_hc_cts[uii] += thread_scrambled_missing_hc_cts[uii];
        }
      }
      for (uint32_t sample_uidx = 0; sample_uidx != raw_sample_ct; ++sample_uidx) {
        sample_missing_hc_incr[sample_uidx] += scrambled_missing_hc_cts[VcountScramble1(sample_uidx)];
      }
      // sparse-read counts, laid out as in LoadAlleleAndGenoCountsThread()
      const uintptr_t sparse_cts_offset = (acc1_alloc_cacheline_ct + DivUp(fuse_max_difflist_len, kNypsPerCacheline) + DivUp(fuse_max_difflist_len, kInt32PerCacheline)) * kWordsPerCacheline;
      for (uint32_t tidx = 0; tidx != calc_thread_ct; ++tidx) {
        const uint32_t* thread_sparse_missing_cts = R_CAST(uint32_t*, &(ctx.missing_hc_acc1[tidx][sparse_cts_offset]));
        for (uint32_t sample_uidx = 0; sample_uidx != raw_sample_ct; ++sample_uidx) {
          sample_missing_hc_incr[sample_uidx] += thread_sparse_missing_cts[sample_uidx];
        }
      }
    }
    if (allele_presents) {
      const uintptr_t raw_allele_ctl = BitCtToWordCt(raw_allele_ct);
      allele_presents[raw_allele_ctl - 1] = 0;
#ifdef __LP64__
      // todo: better ARM implementation
      const uintptr_t vec_ct = DivUp(raw_allele_ct, kBytesPerVec);
      VecUc* bytearr_alias = R_CAST(VecUc*, ctx.allele_presents_bytearr);
      Vec8thUint* allele_presents_alias = R_CAST(Vec8thUint*, allele_presents);
      for (uintptr_t vec_idx = 0; vec_idx != vec_ct; ++vec_idx) {
        allele_presents_alias[vec_idx] = vecuc_movemask(bytearr_alias[vec_idx]);
      }
#else
      const uintptr_t twovec_ct = DivUp(raw_allele_ct, 8);
      uintptr_t* bytearr_iter = R_CAST(uintptr_t*, ctx.allele_presents_bytearr);
      unsigned char* allele_presents_iter = R_CAST(unsigned char*, allele_presents);
      unsigned char* allele_presents_stop = &(allele_presents_iter[twovec_ct]);
      for (; allele_presents_iter != allele_presents_stop; ++allele_presents_iter) {
        // 31,23,15,7 -> 3,2,1,0: multiply by number with bits 0,7,14,21 set,
        // then right-shift
        uintptr_t cur_word = ((*bytearr_iter++) * 0x204081) >> 28;
        cur_word |= ((*bytearr_iter++) * 0x204081) >> 24;
        *allele_presents_iter = cur_word;
      }
#endif
    }
    if (pct > 10) {
      putc_unlocked('\b', stdout);
    }
    fputs("\b\b", stdout);
    logputs("done.\n");
  }
  while (0) {
  LoadAlleleAndGenoCounts_ret_NOMEM:
    reterr = kPglRetNomem;
    break;
  LoadAlleleAndGenoCounts_ret_PGR_FAIL:
    PgenErrPrintN(reterr);
    break;
  LoadAlleleAndGenoCounts_ret_THREAD_CREATE_FAIL:
    reterr = kPglRetThreadCreateFail;
    break;
  }
 LoadAlleleAndGenoCounts_ret_1:
  CleanupThreads(&tg);
  BigstackDoubleReset(bigstack_mark, bigstack_end_mark);
  pgfip->block_base = nullptr;
  return reterr;
}

void ApplyHardCallThresh(const uintptr_t* dosage_present, const Dosage* dosage_main, uint32_t dosage_ct, uint32_t hard_call_halfdist, uintptr_t* genovec) {
  uintptr_t sample_uidx_base = 0;
  uintptr_t cur_bits = dosage_present[0];
  for (uint32_t dosage_idx = 0; dosage_idx != dosage_ct; ++dosage_idx) {
    const uintptr_t sample_uidx = BitIter1(dosage_present, &sample_uidx_base, &cur_bits);
    const uint32_t dosage_int = dosage_main[dosage_idx];
    const uint32_t halfdist = BiallelicDosageHalfdist(dosage_int);
    const uintptr_t widx = sample_uidx / kBitsPerWordD2;
    uintptr_t prev_geno_word = genovec[widx];
    const uint32_t shift = (sample_uidx % kBitsPerWordD2) * 2;
    uintptr_t new_geno;
    if (halfdist < hard_call_halfdist) {
      new_geno = 3;
    } else {
      new_geno = (dosage_int + kDosage4th) / kDosageMid;
    }
    const uintptr_t prev_geno = (prev_geno_word >> shift) & 3;
    const uintptr_t geno_xor = new_geno ^ prev_geno;
    if (geno_xor) {
      genovec[widx] = prev_geno_word ^ (geno_xor << shift);
    }
  }
}

void FillMissingFromBiallelicDosage(const uintptr_t* dosage_present, const Dosage* dosage_main, uint32_t dosage_ct, uintptr_t* genovec) {
  uintptr_t sample_uidx_base = 0;
  uintptr_t cur_bits = dosage_present[0];
  for (uint32_t dosage_idx = 0; dosage_idx != dosage_ct; ++dosage_idx) {
    const uintptr_t sample_uidx = BitIter1(dosage_present, &sample_uidx_base, &cur_bits);
    const uintptr_t widx = sample_uidx / kBitsPerWordD2;
    const uint32_t shift = 2 * (sample_uidx % kBitsPerWordD2);
    uintptr_t geno_word = genovec[widx];
    if (((geno_word >> shift) & 3) != 3) {
      // not missing, don't recalculate
      continue;
    }
    const uint32_t dosage_int = dosage_main[dosage_idx];
    // Ties are rounded in favor of the lower-index allele, which reduces to
    // rounding down in the biallelic case.
    // uintptr_t new_geno = (dosage_int + kDosage4th - 1) / kDosageMid;
    const uintptr_t three_minus_new_geno = (7 * kDosage4th - dosage_int) / kDosageMid;
    geno_word ^= three_minus_new_geno << shift;
    genovec[widx] = geno_word;
  }
}

uint32_t ApplyHardCallThreshPhased(const uintptr_t* dosage_present, const Dosage* dosage_main, uint32_t dosage_ct, uint32_t hard_call_halfdist, uintptr_t* genovec, uintptr_t* phasepresent, uintptr_t* phaseinfo, uintptr_t* dphase_present, SDosage* dphase_delta, SDosage* tmp_dphase_delta) {
  // Generate new hphase values when we're converting a hardcall from
  // missing/hom to het, and abs(dphase_delta) > 0.5.  Erase explicit dphase in
  // that case if dphase_delta is maximal.
  //
  // Erase hphase value when we're converting a hardcall from het to
  // missing/hom.  If hardcall was previously phased and no explicit dphase
  // value existed, add it.
  //
  // Since both insertions and deletions are possible, we write the updated
  // dphase_delta to a buffer and copy it back, instead of editing in place.
  //
  // Returns final dphase_ct.
  //
  // Some extraneous phaseinfo bits may be set on return.
  const SDosage* dphase_read_iter = dphase_delta;
  SDosage* dphase_write_iter = tmp_dphase_delta;
  uintptr_t sample_uidx_base = 0;
  uintptr_t cur_bits = dosage_present[0];
  for (uint32_t dosage_idx = 0; dosage_idx != dosage_ct; ++dosage_idx) {
    const uintptr_t sample_uidx = BitIter1(dosage_present, &sample_uidx_base, &cur_bits);
    const uint32_t dosage_int = dosage_main[dosage_idx];
    const uint32_t halfdist = BiallelicDosageHalfdist(dosage_int);
    const uintptr_t widx = sample_uidx / kBitsPerWordD2;
    uintptr_t prev_geno_word = genovec[widx];
    const uint32_t shift = (sample_uidx % kBitsPerWordD2) * 2;
    uintptr_t new_geno;
    if (halfdist < hard_call_halfdist) {
      new_geno = 3;
    } else {
      new_geno = (dosage_int + kDosage4th) / kDosageMid;
    }
    const uintptr_t prev_geno = (prev_geno_word >> shift) & 3;
    const uintptr_t geno_xor = new_geno ^ prev_geno;
    const uint32_t cur_hphase_present = IsSet(phasepresent, sample_uidx);
    if (IsSet(dphase_present, sample_uidx)) {
      int32_t dphase_delta_val = *dphase_read_iter++;
      *dphase_write_iter++ = dphase_delta_val;
      if (geno_xor) {
        if (new_geno == 1) {
          const uint32_t neg_sign_bit = -(S_CAST(uint32_t, dphase_delta_val) >> 31);
          const uint32_t abs_dphase_delta_val = (S_CAST(uint32_t, dphase_delta_val) ^ neg_sign_bit) - neg_sign_bit;
          if (abs_dphase_delta_val > kDosage4th) {
            SetBit(sample_uidx, phasepresent);
            AssignBit(sample_uidx, neg_sign_bit + 1, phaseinfo);
            // is dphase_delta maximal?
            if ((abs_dphase_delta_val == dosage_int) || (abs_dphase_delta_val + dosage_int == kDosageMax)) {
              ClearBit(sample_uidx, dphase_present);
              --dphase_write_iter;
            }
          }
        } else {
          ClearBit(sample_uidx, phasepresent);
        }
        genovec[widx] = prev_geno_word ^ (geno_xor << shift);
      }
    } else {
      if (geno_xor) {
        if (cur_hphase_present) {
          assert(new_geno != 1);
          ClearBit(sample_uidx, phasepresent);
          SetBit(sample_uidx, dphase_present);
          int32_t new_dphase_delta_val = DosageHomdist(dosage_int);
          if (!IsSet(phaseinfo, sample_uidx)) {
            new_dphase_delta_val = -new_dphase_delta_val;
          }
          *dphase_write_iter++ = new_dphase_delta_val;
        }
        genovec[widx] = prev_geno_word ^ (geno_xor << shift);
      }
    }
  }
  const uint32_t dphase_ct = dphase_write_iter - tmp_dphase_delta;
  memcpy(dphase_delta, tmp_dphase_delta, dphase_ct * sizeof(Dosage));
  return dphase_ct;
}

uint32_t FillMissingFromBiallelicDosagePhased(const uintptr_t* dosage_present, const Dosage* dosage_main, uint32_t dosage_ct, uintptr_t* genovec, uintptr_t* phasepresent, uintptr_t* phaseinfo, uintptr_t* dphase_present, SDosage* dphase_delta) {
  // Generate new hphase values when we're creating a new het hardcall, and
  // abs(dphase_delta) > 0.5.  Erase explicit dphase in that case if
  // dphase_delta is maximal.
  //
  // Only deletions to dphase_delta[] are possible, so we edit in place.
  //
  // Returns final dphase_ct.
  uint32_t dphase_read_idx = 0;
  uint32_t dphase_write_idx = 0;
  uintptr_t sample_uidx_base = 0;
  uintptr_t cur_bits = dosage_present[0];
  uint32_t dosage_idx = 0;
  for (; dosage_idx != dosage_ct; ++dosage_idx) {
    const uintptr_t sample_uidx = BitIter1(dosage_present, &sample_uidx_base, &cur_bits);
    const uintptr_t widx = sample_uidx / kBitsPerWordD2;
    const uint32_t shift = 2 * (sample_uidx % kBitsPerWordD2);
    uintptr_t geno_word = genovec[widx];
    if (((geno_word >> shift) & 3) != 3) {
      if (IsSet(dphase_present, sample_uidx)) {
        if (dphase_read_idx != dphase_write_idx) {
          dphase_delta[dphase_write_idx] = dphase_delta[dphase_read_idx];
        }
        ++dphase_read_idx;
        ++dphase_write_idx;
      }
      continue;
    }
    const uint32_t dosage_int = dosage_main[dosage_idx];
    const uintptr_t three_minus_new_geno = (7 * kDosage4th - dosage_int) / kDosageMid;
    geno_word ^= three_minus_new_geno << shift;
    genovec[widx] = geno_word;
    if (!IsSet(dphase_present, sample_uidx)) {
      continue;
    }
    const int32_t dphase_delta_val = dphase_delta[dphase_read_idx];
    if (dphase_write_idx != dphase_read_idx) {
      dphase_delta[dphase_write_idx] = dphase_delta_val;
    }
    ++dphase_read_idx;
    ++dphase_write_idx;
    if (three_minus_new_geno != 2) {
      continue;
    }
    const uint32_t neg_sign_bit = -(S_CAST(uint32_t, dphase_delta_val) >> 31);
    const uint32_t abs_dphase_delta_val = (S_CAST(uint32_t, dphase_delta_val) ^ neg_sign_bit) - neg_sign_bit;
    if (abs_dphase_delta_val > kDosage4th) {
      SetBit(sample_uidx, phasepresent);
      AssignBit(sample_uidx, neg_sign_bit + 1, phaseinfo);
      // is dphase_delta maximal?
      if ((abs_dphase_delta_val == dosage_int) || (abs_dphase_delta_val + dosage_int == kDosageMax)) {
        ClearBit(sample_uidx, dphase_present);
        --dphase_write_idx;
      }
    }
  }
  return dphase_write_idx;
}

uintptr_t InitWriteAlleleIdxOffsets(const uintptr_t* variant_include, const uintptr_t* allele_idx_offsets, const AlleleCode* allele_permute, const uint32_t* new_variant_idx_to_old, uint32_t variant_ct, uintptr_t* new_allele_idx_offsets) {
  uintptr_t cur_offset = 0;
  if (allele_permute) {
    uintptr_t variant_uidx_base = 0;
    uintptr_t cur_bits = 0;
    if (!new_variant_idx_to_old) {
      cur_bits = variant_include[0];
    }
    for (uint32_t variant_idx = 0; variant_idx != variant_ct; ++variant_idx) {
      uint32_t variant_uidx;
      if (new_variant_idx_to_old) {
        variant_uidx = new_variant_idx_to_old[variant_idx];
      } else {
        variant_uidx = BitIter1(variant_include, &variant_uidx_base, &cur_bits);
      }
      new_allele_idx_offsets[variant_idx] = cur_offset;
      const uintptr_t old_offset_start = allele_idx_offsets[variant_uidx];
      const uintptr_t old_offset_end = allele_idx_offsets[variant_uidx + 1];
      uint32_t cur_allele_ct = old_offset_end - old_offset_start;
      if (cur_allele_ct == 2) {
        cur_offset += 2;
        continue;
      }
      uint32_t aidx = 2;
      for (; aidx != cur_allele_ct; ++aidx) {
        if (allele_permute[old_offset_start + aidx] == kMissingAlleleCode) {
          break;
        }
      }
      cur_offset += aidx;
    }
  } else if (!new_variant_idx_to_old) {
    uintptr_t variant_uidx_base = 0;
    uintptr_t cur_bits = variant_include[0];
    for (uint32_t variant_idx = 0; variant_idx != variant_ct; ++variant_idx) {
      const uintptr_t variant_uidx = BitIter1(variant_include, &variant_uidx_base, &cur_bits);
      new_allele_idx_offsets[variant_idx] = cur_offset;
      cur_offset += allele_idx_offsets[variant_uidx + 1] - allele_idx_offsets[variant_uidx];
    }
  } else {
    for (uint32_t variant_idx = 0; variant_idx != variant_ct; ++variant_idx) {
      const uint32_t variant_uidx = new_variant_idx_to_old[variant_idx];
      new_allele_idx_offsets[variant_idx] = cur_offset;
      cur_offset += allele_idx_offsets[variant_uidx + 1] - allele_idx_offsets[variant_uidx];
    }
  }
  return cur_offset;
}

// Join behavior:
// - Require sorted input .pvar for now, though it won't be difficult to lift
//   this restriction later.  Ok for input to contain multiallelic variants.
// - Variants are only joined when they share CHROM, POS, and REF; this is
//   enough to invert multiallelics=-.  (bcftools norm -m + also merges
//   overlapping deletions; that is left to a future --normalize mode.)
//   Variants at position 0 are never joined, since the position is unknown.
// - Dosages are not supported yet; the user must specify 'erase-dosage'.
// - Don't need to do anything different when chr:pos only appears once in a
//   biallelic variant, or in a multiallelic variant in "+any" mode.  For
//   multiallelic variants in +both/+snps mode, error out if the variant is
//   mixed SNP/non-SNP.
// - Variants with a symbolic ALT allele are never joined, in any mode.
//   (bcftools norm -m + only joins SNPs and indels.)
// - When multiple variants have the same chr:pos:
//   - In +snps mode, also don't need to do anything different for non-SNPs.
//   - Otherwise, create up to two linked lists of input variant records
//     (need to distinguish SNPs from non-SNPs in +both mode).
//   - Error out if any ALT allele is duplicated (note that --pmerge must
//     support this).
//   - Final ALT allele order is based on allele frequency (highest first),
//     with ties broken by natural-sort.
//   - ID: 1. If --set-all-var-ids specified, apply template.
//         2. Otherwise, keep original variant ID if all sources identical and
//            nonmissing.
//         3. Otherwise, if vid-join specified, check if all original IDs are
//            nonmissing and contain exactly one ';' per extra ALT allele.  If
//            so, join on ';' in final ALT allele order.
//         4. Otherwise, set to --set-missing-var-ids template or missing code.
//   - QUAL is minimum of inputs ('.' treated as positive infinity).  FILTER is
//     natural-sorted union of non-PASS values; if all inputs were '.'/PASS,
//     output is PASS unless all inputs were missing.
//   - INFO join is based on the Number field in the key's header line.  (If
//     there's no header line corresponding to a key, we error out.)  For
//     Number=A, we join in the obvious manner.  For Number=R (or Number=G in
//     the haploid case), we replace the reference allele entry with . iff
//     there's any string mismatch (e.g. '13' and '13.0' will be treated as
//     unequal), and print a warning (with more than 3 warnings, later warnings
//     are only written to log file).  For diploid Number=G, we do the same for
//     the hom-ref entry.  For Number=0, we error out if the header line Type
//     isn't Flag, and the final flag is set iff any of the original variants
//     have the flag set.  For the other cases (Number=<fixed constant> or
//     '.'), we replace the value with '.' if there's any string mismatch.
//     The key won't appear at all iff it doesn't appear in any of the original
//     variants (not even a '.').
//   - We error out if the joined variant has total ALT dosage > ~2.02, or
//     either side of the total ALT phased dosage > ~1.01.  (We scale the
//     components down if there's a <1% overflow.)
// - Missing ALTs... ugh.  Have to permit this in biallelic case, but don't
//   allow it elsewhere.  This forces a SNP (if REF is single-char) and/or
//   non-SNP (if REF is multichar) entry to be written when no corresponding
//   regular ALT is present, genotype writing/merging will error out if a
//   missing allele has any dosage, and QUAL/FILTER/INFO is merged as usual
//   when there are multiple missing-ALT same-type variants at the same
//   position.  However, when a regular ALT is present, the missing-ALT
//   variants are completely ignored.

// The simplest design involves precomputing the entire (new variant idx, new
// allele idx) -> (old variant uidx, old allele idx) mapping here, and
// referring to that in both the .pvar and .pgen writers.  Unfortunately, that
// has a rather high memory requirement of 5 bytes per allele (assuming
// sizeof(AlleleCode) == 1).  While that's smaller than the 8 bytes/allele we
// pay for allele_storage[], and also practically always smaller than the
// 21+[variant ID len] per variant we pay for variant_bps + variant_ids +
// allele_idx_offsets, it's still worth some effort to avoid; in particular, we
// want an 8 GiB workspace to be sufficient for most operations on the full
// 1000 Genomes phase 3 variant set (~84.8 million), and that's barely true
// right now, so a bit of additional complexity to avoid losing ~850 MB is
// justified.
//
// Thus, we only save the number of alleles in each new variant here, and force
// the which-allele-comes-from-where computation (as well as SNP vs. non-SNP
// vs. symbolic handling) to be repeated in the .pvar and .pgen writers.  This
// sucks, but being forced to perform an ordinary analysis on a remote machine
// rather than locally sucks a bit more.
//
// Incidentally, another place to look, if it's important to further reduce
// memory requirements, is internal representation of the FILTER field.  The
// current design gains a bit of extra speed by simply storing the non-./PASS
// strings without parsing them further; but we could put them into a temporary
// storage location and then convert to bitarray + string table at the end of
// LoadPvar().  (Note that we already use only bitarrays when all FILTER values
// are ./PASS, though.)

ENUM_U31_DEF_START()
  kJoinVtypeError,
  kJoinVtypeSnp,
  kJoinVtypeNonsnp,
  kJoinVtypeMixedSnpNonsnp,
  kJoinVtypeSymbolic,
  kJoinVtypeEnd
ENUM_U31_DEF_END(JoinVtype);

typedef struct JoinCountsStruct {
  uintptr_t snp_ct;
  uintptr_t nonsnp_ct;
  uint32_t missalt_snp_ct;
  uint32_t missalt_nonsnp_ct;
} JoinCounts;

JoinVtype JoinCount(const char* const* cur_alleles, uintptr_t allele_ct, JoinCounts* jcp) {
  jcp->snp_ct = 0;
  jcp->nonsnp_ct = 0;
  jcp->missalt_snp_ct = 0;
  jcp->missalt_nonsnp_ct = 0;
  for (uintptr_t allele_idx = 1; allele_idx != allele_ct; ++allele_idx) {
    if (cur_alleles[allele_idx][0] == '<') {
      return kJoinVtypeSymbolic;
    }
  }
  if (cur_alleles[0][1] == '\0') {
    for (uintptr_t allele_idx = 1; allele_idx != allele_ct; ++allele_idx) {
      const char* cur_allele = cur_alleles[allele_idx];
      if (cur_allele[1] == '\0') {
        if (cur_allele[0] == '.') {
          if (allele_ct == 2) {
            jcp->missalt_snp_ct = 1;
            return kJoinVtypeSnp;
          }
          return kJoinVtypeError;
        }
        jcp->snp_ct += 1;
      } else {
        jcp->nonsnp_ct += 1;
      }
    }
    if (jcp->nonsnp_ct) {
      return jcp->snp_ct? kJoinVtypeMixedSnpNonsnp : kJoinVtypeNonsnp;
    }
    return kJoinVtypeSnp;
  }
  for (uint32_t allele_idx = 1; allele_idx != allele_ct; ++allele_idx) {
    const char* cur_allele = cur_alleles[allele_idx];
    if (strequal_k_unsafe(cur_allele, ".")) {
      if (allele_ct == 2) {
        jcp->missalt_nonsnp_ct = 1;
        return kJoinVtypeNonsnp;
      }
      return kJoinVtypeError;
    }
  }
  jcp->nonsnp_ct = allele_ct - 1;
  return kJoinVtypeNonsnp;
}

// Iterates over the chr:pos blocks of variant_include.  Variants at position 0
// (unknown) are never joined, so each one forms its own block.
typedef struct JoinBlockIterStruct {
  const uintptr_t* variant_include;
  const ChrInfo* cip;
  const uint32_t* variant_bps;
  uintptr_t uidx_base;
  uintptr_t cur_bits;
  uint32_t variant_idx;
  uint32_t variant_ct;
  uint32_t chr_fo_idx;
  uint32_t chr_end;
} JoinBlockIter;

void JoinBlockIterInit(const uintptr_t* variant_include, const ChrInfo* cip, const uint32_t* variant_bps, uint32_t variant_ct, JoinBlockIter* jbip) {
  jbip->variant_include = variant_include;
  jbip->cip = cip;
  jbip->variant_bps = variant_bps;
  jbip->uidx_base = 0;
  jbip->cur_bits = variant_include[0];
  jbip->variant_idx = 0;
  jbip->variant_ct = variant_ct;
  jbip->chr_fo_idx = UINT32_MAX;
  jbip->chr_end = 0;
}

// Returns the number of variants in the next block (0 at the end), and saves
// their uidxs to block_uidxs[] when it isn't nullptr.  jbip->chr_fo_idx is
// the block's chromosome.
uint32_t JoinNextBlock(JoinBlockIter* jbip, uint32_t* block_uidxs) {
  uint32_t variant_idx = jbip->variant_idx;
  const uint32_t variant_ct = jbip->variant_ct;
  if (variant_idx == variant_ct) {
    return 0;
  }
  const uintptr_t* variant_include = jbip->variant_include;
  const uint32_t variant_uidx = BitIter1(variant_include, &jbip->uidx_base, &jbip->cur_bits);
  if (variant_uidx >= jbip->chr_end) {
    const uint32_t* chr_fo_vidx_start = jbip->cip->chr_fo_vidx_start;
    uint32_t chr_fo_idx = jbip->chr_fo_idx;
    do {
      ++chr_fo_idx;
    } while (variant_uidx >= chr_fo_vidx_start[chr_fo_idx + 1]);
    jbip->chr_fo_idx = chr_fo_idx;
    jbip->chr_end = chr_fo_vidx_start[chr_fo_idx + 1];
  }
  if (block_uidxs) {
    block_uidxs[0] = variant_uidx;
  }
  ++variant_idx;
  uint32_t block_size = 1;
  const uint32_t bp = jbip->variant_bps[variant_uidx];
  if (bp) {
    const uint32_t chr_end = jbip->chr_end;
    for (; variant_idx != variant_ct; ++variant_idx) {
      uintptr_t uidx_base = jbip->uidx_base;
      uintptr_t cur_bits = jbip->cur_bits;
      const uint32_t next_uidx = BitIter1(variant_include, &uidx_base, &cur_bits);
      if ((next_uidx >= chr_end) || (jbip->variant_bps[next_uidx] != bp)) {
        break;
      }
      jbip->uidx_base = uidx_base;
      jbip->cur_bits = cur_bits;
      if (block_uidxs) {
        block_uidxs[block_size] = next_uidx;
      }
      ++block_size;
    }
  }
  jbip->variant_idx = variant_idx;
  return block_size;
}

uint32_t JoinMaxBlockSize(const uintptr_t* variant_include, const ChrInfo* cip, const uint32_t* variant_bps, uint32_t variant_ct) {
  JoinBlockIter jbi;
  JoinBlockIterInit(variant_include, cip, variant_bps, variant_ct, &jbi);
  uint32_t max_block_size = 0;
  while (1) {
    const uint32_t block_size = JoinNextBlock(&jbi, nullptr);
    if (!block_size) {
      return max_block_size;
    }
    if (block_size > max_block_size) {
      max_block_size = block_size;
    }
  }
}

ENUM_U31_DEF_START()
  kJoinClassSnp,
  kJoinClassNonsnp,
  // Never joined with anything else.
  kJoinClassNone
ENUM_U31_DEF_END(JoinClass);

// Assumes jvt != kJoinVtypeError, and the mixed SNP/non-SNP case was already
// rejected in +both/+snps modes.
JoinClass GetJoinClass(JoinVtype jvt, MakePlink2Flags join_mode) {
  if (jvt == kJoinVtypeSnp) {
    return kJoinClassSnp;
  }
  if ((join_mode == kfMakePlink2MJoinSnps) || (jvt == kJoinVtypeSymbolic)) {
    return kJoinClassNone;
  }
  // In +any mode, SNPs and non-SNPs with the same REF allele are joined.
  return (join_mode == kfMakePlink2MJoinAny)? kJoinClassSnp : kJoinClassNonsnp;
}

// Partitions the variants in one chr:pos block into join groups.  Two
// variants are joined iff they have the same class and the same REF allele.
// On return, group g's members are block indices
//   group_members[group_starts[g]..group_starts[g+1]),
// in file order, and groups are ordered by first appearance.  When a group
// has a regular ALT allele, its missing-ALT members are dropped.  Returns the
// number of groups.
// rec_classes[], rec_groups[] and group_reps[] are scratch arrays of length
// block_size; group_starts[] must have room for block_size + 1 entries.
// Assumes PlanMultiallelicJoin() already validated the input.
uint32_t JoinGroupBlock(const uint32_t* block_uidxs, const uintptr_t* allele_idx_offsets, const char* const* allele_storage, MakePlink2Flags join_mode, uint32_t block_size, uint32_t* rec_classes, uint32_t* rec_groups, uint32_t* group_reps, uint32_t* group_members, uint32_t* group_starts) {
  uint32_t group_ct = 0;
  for (uint32_t rec_idx = 0; rec_idx != block_size; ++rec_idx) {
    uint32_t allele_ct;
    const char* const* cur_alleles = GetVariantAlleles(allele_idx_offsets, allele_storage, block_uidxs[rec_idx], &allele_ct);
    JoinCounts jc;
    const JoinVtype jvt = JoinCount(cur_alleles, allele_ct, &jc);
    const JoinClass jclass = GetJoinClass(jvt, join_mode);
    const uint32_t is_missalt = jc.missalt_snp_ct || jc.missalt_nonsnp_ct;
    uint32_t group_idx = 0;
    if (jclass != kJoinClassNone) {
      for (; group_idx != group_ct; ++group_idx) {
        const uint32_t rep_idx = group_reps[group_idx];
        if (rec_classes[rep_idx] == jclass) {
          uint32_t rep_allele_ct;
          const char* const* rep_alleles = GetVariantAlleles(allele_idx_offsets, allele_storage, block_uidxs[rep_idx], &rep_allele_ct);
          if (!strcmp(rep_alleles[0], cur_alleles[0])) {
            break;
          }
        }
      }
    } else {
      group_idx = group_ct;
    }
    if (group_idx == group_ct) {
      group_reps[group_ct] = rec_idx;
      ++group_ct;
    }
    rec_classes[rec_idx] = jclass;
    rec_groups[rec_idx] = group_idx * 2 + is_missalt;
  }
  // Count regular-ALT members of each group.
  uint32_t* group_regular_cts = group_reps;
  ZeroU32Arr(group_ct, group_regular_cts);
  for (uint32_t rec_idx = 0; rec_idx != block_size; ++rec_idx) {
    const uint32_t rec_group = rec_groups[rec_idx];
    if (!(rec_group & 1)) {
      group_regular_cts[rec_group / 2] += 1;
    }
  }
  ZeroU32Arr(group_ct + 1, group_starts);
  for (uint32_t rec_idx = 0; rec_idx != block_size; ++rec_idx) {
    const uint32_t rec_group = rec_groups[rec_idx];
    const uint32_t group_idx = rec_group / 2;
    if ((!(rec_group & 1)) || (!group_regular_cts[group_idx])) {
      group_starts[group_idx + 1] += 1;
    } else {
      rec_groups[rec_idx] = UINT32_MAX;
    }
  }
  for (uint32_t group_idx = 0; group_idx != group_ct; ++group_idx) {
    group_starts[group_idx + 1] += group_starts[group_idx];
  }
  // Fill in file order, using group_reps[] as write cursors.
  uint32_t* group_write_idxs = group_reps;
  memcpy(group_write_idxs, group_starts, group_ct * sizeof(int32_t));
  for (uint32_t rec_idx = 0; rec_idx != block_size; ++rec_idx) {
    const uint32_t rec_group = rec_groups[rec_idx];
    if (rec_group != UINT32_MAX) {
      group_members[group_write_idxs[rec_group / 2]++] = rec_idx;
    }
  }
  return group_ct;
}

// Returns the number of alleles in the variant written for a join group.
// Single-member groups are written unchanged.  A group whose members all have
// a missing ALT allele becomes a single missing-ALT variant.
uint32_t JoinGroupAlleleCt(const uint32_t* block_uidxs, const uint32_t* members, const uintptr_t* allele_idx_offsets, const char* const* allele_storage, uint32_t member_ct) {
  uint32_t allele_ct;
  const char* const* cur_alleles = GetVariantAlleles(allele_idx_offsets, allele_storage, block_uidxs[members[0]], &allele_ct);
  if ((member_ct == 1) || (!strcmp(cur_alleles[1], "."))) {
    // Missing-ALT members are only kept when there's no regular ALT.
    return allele_ct;
  }
  uint32_t write_allele_ct = allele_ct;
  for (uint32_t member_idx = 1; member_idx != member_ct; ++member_idx) {
    GetVariantAlleles(allele_idx_offsets, allele_storage, block_uidxs[members[member_idx]], &allele_ct);
    write_allele_ct += allele_ct - 1;
  }
  return write_allele_ct;
}

// *write_allele_idx_offsetsp is assumed to be initialized to nullptr.
PglErr PlanMultiallelicJoin(const uintptr_t* variant_include, const ChrInfo* cip, const uint32_t* variant_bps, const char* const* variant_ids, const uintptr_t* allele_idx_offsets, const char* const* allele_storage, MakePlink2Flags flags, uint32_t* write_variant_ctp, const uintptr_t** write_allele_idx_offsetsp, uint32_t* max_write_allele_ctp) {
  unsigned char* bigstack_end_mark = g_bigstack_end;
  uint32_t variant_uidx = 0;
  PglErr reterr = kPglRetSuccess;
  {
    const uint32_t variant_ct = *write_variant_ctp;
    const MakePlink2Flags join_mode = flags & kfMakePlink2MMask;
    const uint32_t max_block_size = JoinMaxBlockSize(variant_include, cip, variant_bps, variant_ct);
    uint32_t* block_uidxs;
    uint32_t* rec_classes;
    uint32_t* rec_groups;
    uint32_t* group_reps;
    uint32_t* group_members;
    uint32_t* group_starts;
    const char** group_alts;
    uint32_t* group_alt_uidxs;
    if (unlikely(bigstack_end_alloc_u32(max_block_size, &block_uidxs) ||
                 bigstack_end_alloc_u32(max_block_size, &rec_classes) ||
                 bigstack_end_alloc_u32(max_block_size, &rec_groups) ||
                 bigstack_end_alloc_u32(max_block_size, &group_reps) ||
                 bigstack_end_alloc_u32(max_block_size, &group_members) ||
                 bigstack_end_alloc_u32(max_block_size + 1, &group_starts) ||
                 bigstack_end_alloc_kcp(kPglMaxAlleleCt, &group_alts) ||
                 bigstack_end_alloc_u32(kPglMaxAlleleCt, &group_alt_uidxs))) {
      goto PlanMultiallelicJoin_ret_NOMEM;
    }
    // Validate each variant first.
    {
      uintptr_t variant_uidx_base = 0;
      uintptr_t cur_bits = variant_include[0];
      for (uint32_t variant_idx = 0; variant_idx != variant_ct; ++variant_idx) {
        variant_uidx = BitIter1(variant_include, &variant_uidx_base, &cur_bits);
        uint32_t allele_ct;
        const char* const* cur_alleles = GetVariantAlleles(allele_idx_offsets, allele_storage, variant_uidx, &allele_ct);
        JoinCounts jc;
        const JoinVtype jvt = JoinCount(cur_alleles, allele_ct, &jc);
        if (unlikely(jvt == kJoinVtypeError)) {
          goto PlanMultiallelicJoin_ret_MULTIALLELIC_MISSING_ALT;
        }
        if (unlikely((join_mode != kfMakePlink2MJoinAny) && (jvt == kJoinVtypeMixedSnpNonsnp))) {
          logerrprintfww("Error: Variant '%s' is mixed SNP/non-SNP; multiallelics=+both and +snps don't permit this.\n", variant_ids[variant_uidx]);
          goto PlanMultiallelicJoin_ret_INCONSISTENT_INPUT;
        }
      }
    }
    uintptr_t* write_allele_idx_offsets = R_CAST(uintptr_t*, g_bigstack_base);
    uintptr_t* write_allele_idx_offsets_stop = R_CAST(uintptr_t*, BigstackEndRoundedDown());
    if (write_allele_idx_offsets == write_allele_idx_offsets_stop) {
      goto PlanMultiallelicJoin_ret_NOMEM;
    }
    write_allele_idx_offsets_stop = &(write_allele_idx_offsets_stop[-1]);
    uintptr_t* write_allele_idx_offsets_iter = write_allele_idx_offsets;
    *write_allele_idx_offsets_iter++ = 0;
    uintptr_t cur_offset = 0;
    uint32_t max_write_allele_ct = 2;
    JoinBlockIter jbi;
    JoinBlockIterInit(variant_include, cip, variant_bps, variant_ct, &jbi);
    while (1) {
      const uint32_t block_size = JoinNextBlock(&jbi, block_uidxs);
      if (!block_size) {
        break;
      }
      uint32_t group_ct = 1;
      group_members[0] = 0;
      group_starts[0] = 0;
      group_starts[1] = 1;
      if (block_size > 1) {
        group_ct = JoinGroupBlock(block_uidxs, allele_idx_offsets, allele_storage, join_mode, block_size, rec_classes, rec_groups, group_reps, group_members, group_starts);
      }
      if (unlikely(&(write_allele_idx_offsets_iter[group_ct]) > write_allele_idx_offsets_stop)) {
        goto PlanMultiallelicJoin_ret_NOMEM;
      }
      for (uint32_t group_idx = 0; group_idx != group_ct; ++group_idx) {
        const uint32_t* members = &(group_members[group_starts[group_idx]]);
        const uint32_t member_ct = group_starts[group_idx + 1] - group_starts[group_idx];
        const uint32_t write_allele_ct = JoinGroupAlleleCt(block_uidxs, members, allele_idx_offsets, allele_storage, member_ct);
        if (write_allele_ct > max_write_allele_ct) {
          if (unlikely(write_allele_ct > kPglMaxAlleleCt)) {
            variant_uidx = block_uidxs[members[0]];
            goto PlanMultiallelicJoin_ret_TOO_MANY_ALTS;
          }
          max_write_allele_ct = write_allele_ct;
        }
        if ((member_ct > 1) && (write_allele_ct > 2)) {
          // Duplicate ALT alleles are not permitted.
          uint32_t alt_ct = 0;
          for (uint32_t member_idx = 0; member_idx != member_ct; ++member_idx) {
            const uint32_t cur_uidx = block_uidxs[members[member_idx]];
            uint32_t allele_ct;
            const char* const* cur_alleles = GetVariantAlleles(allele_idx_offsets, allele_storage, cur_uidx, &allele_ct);
            for (uint32_t allele_idx = 1; allele_idx != allele_ct; ++allele_idx) {
              const char* cur_alt = cur_alleles[allele_idx];
              for (uint32_t prev_alt_idx = 0; prev_alt_idx != alt_ct; ++prev_alt_idx) {
                if (unlikely(!strcmp(group_alts[prev_alt_idx], cur_alt))) {
                  logerrprintfww("Error: Variants '%s' and '%s' have the same position, REF allele, and ALT allele '%s'; they can't be joined.\n", variant_ids[group_alt_uidxs[prev_alt_idx]], variant_ids[cur_uidx], cur_alt);
                  goto PlanMultiallelicJoin_ret_INCONSISTENT_INPUT;
                }
              }
              group_alts[alt_ct] = cur_alt;
              group_alt_uidxs[alt_ct] = cur_uidx;
              ++alt_ct;
            }
          }
        }
        cur_offset += write_allele_ct;
        *write_allele_idx_offsets_iter++ = cur_offset;
      }
    }
    *write_variant_ctp = S_CAST(uintptr_t, write_allele_idx_offsets_iter - write_allele_idx_offsets) - 1;
    *max_write_allele_ctp = max_write_allele_ct;
    if (max_write_allele_ct > 2) {
      BigstackBaseSet(write_allele_idx_offsets_iter);
      *write_allele_idx_offsetsp = write_allele_idx_offsets;
    }
  }
  while (0) {
  PlanMultiallelicJoin_ret_NOMEM:
    reterr = kPglRetNomem;
    break;
  PlanMultiallelicJoin_ret_MULTIALLELIC_MISSING_ALT:
    logerrprintfww("Error: Variant '%s' is multiallelic with a missing ALT allele; variant-join doesn't permit this.\n", variant_ids[variant_uidx]);
  PlanMultiallelicJoin_ret_INCONSISTENT_INPUT:
    reterr = kPglRetInconsistentInput;
    break;
  PlanMultiallelicJoin_ret_TOO_MANY_ALTS:
    logerrprintfww("Error: Joining the variants at the position of '%s' would create a variant with too many ALT alleles for this " PROG_NAME_STR " build.\n", variant_ids[variant_uidx]);
    reterr = kPglRetNotYetSupported;
    break;
  }
  BigstackEndReset(bigstack_end_mark);
  return reterr;
}

PglErr PlanMultiallelicSplit(const uintptr_t* variant_include, const uintptr_t* allele_idx_offsets, const char* const* allele_storage, uint32_t max_allele_ct, MakePlink2Flags flags, uint32_t* write_variant_ctp, const uintptr_t** write_allele_idx_offsetsp) {
  PglErr reterr = kPglRetSuccess;
  {
    const uint32_t variant_ct = *write_variant_ctp;
    const uint32_t only_split_snps = ((flags & kfMakePlink2MMask) == kfMakePlink2MSplitSnps);
    uintptr_t* write_allele_idx_offsets = nullptr;
    uintptr_t* write_allele_idx_offsets_stop = nullptr;
    uintptr_t* write_allele_idx_offsets_iter = nullptr;
    if (only_split_snps) {
      write_allele_idx_offsets = R_CAST(uintptr_t*, g_bigstack_base);
      write_allele_idx_offsets_stop = R_CAST(uintptr_t*, g_bigstack_end);
      if (S_CAST(uintptr_t, write_allele_idx_offsets_stop - write_allele_idx_offsets) <= max_allele_ct) {
        goto PlanMultiallelicSplit_ret_NOMEM;
      }
      write_allele_idx_offsets_stop -= max_allele_ct;
      write_allele_idx_offsets_iter = write_allele_idx_offsets;
      *write_allele_idx_offsets_iter++ = 0;
    }
    uintptr_t cur_offset = 0;
    uintptr_t write_variant_ct = 0;
    uintptr_t variant_uidx_base = 0;
    uintptr_t cur_bits = variant_include[0];
    for (uint32_t variant_idx = 0; variant_idx != variant_ct; ++variant_idx) {
      const uint32_t variant_uidx = BitIter1(variant_include, &variant_uidx_base, &cur_bits);
      const uintptr_t allele_idx_offset_base = allele_idx_offsets[variant_uidx];
      const uint32_t allele_ct = allele_idx_offsets[variant_uidx + 1] - allele_idx_offset_base;
      if (allele_ct == 2) {
        if (only_split_snps) {
          cur_offset += 2;
          *write_allele_idx_offsets_iter++ = cur_offset;
        }
        ++write_variant_ct;
      } else {
        if (only_split_snps) {
          const char* const* cur_alleles = &(allele_storage[allele_idx_offset_base]);
          uint32_t do_split = 1;
          for (uint32_t allele_idx = 0; allele_idx != allele_ct; ++allele_idx) {
            if (cur_alleles[allele_idx][1] != '\0') {
              do_split = 0;
              break;
            }
          }
          if (do_split) {
            for (uint32_t allele_idx = 1; allele_idx != allele_ct; ++allele_idx) {
              cur_offset += 2;
              *write_allele_idx_offsets_iter++ = cur_offset;
            }
            write_variant_ct += allele_ct - 1;
          } else {
            cur_offset += allele_ct;
            *write_allele_idx_offsets_iter++ = cur_offset;
            ++write_variant_ct;
          }
          if (write_allele_idx_offsets_iter > write_allele_idx_offsets_stop) {
            goto PlanMultiallelicSplit_ret_NOMEM;
          }
        } else {
          write_variant_ct += allele_ct - 1;
        }
      }
    }
    if (write_variant_ct > kPglMaxVariantCt) {
      logerrputs("Error: " PROG_NAME_STR " does not support more than 2^31 - 3 variants.  We recommend using\nother software for very deep studies of small numbers of genomes.\n");
      goto PlanMultiallelicSplit_ret_INCONSISTENT_INPUT;
    }
    *write_variant_ctp = write_variant_ct;
    if (only_split_snps && (cur_offset != 2 * write_variant_ct)) {
      assert(cur_offset > 2 * write_variant_ct);
      if (unlikely(BigstackBaseSetChecked(write_allele_idx_offsets_iter))) {
        goto PlanMultiallelicSplit_ret_NOMEM;
      }
      *write_allele_idx_offsetsp = write_allele_idx_offsets;
    }
  }
  while (0) {
  PlanMultiallelicSplit_ret_NOMEM:
    reterr = kPglRetNomem;
    break;
  PlanMultiallelicSplit_ret_INCONSISTENT_INPUT:
    reterr = kPglRetInconsistentInput;
    break;
  }
  return reterr;
}

// Returns 1 iff there are exactly (allele_ct - 2) semicolons in
// orig_variant_id, and no two are adjacent (or leading/trailing).
uint32_t VaridSplitOk(const char* orig_variant_id, uint32_t allele_ct) {
  const char* id_iter = orig_variant_id;
  for (uint32_t aidx = 2; aidx != allele_ct; ++aidx) {
    const char* tok_end = strchr(id_iter, ';');
    if ((!tok_end) || (tok_end == id_iter)) {
      return 0;
    }
    id_iter = &(tok_end[1]);
  }
  return (*id_iter != '\0') && (!strchr(id_iter, ';'));
}

// Similar to WriteMapOrBim(), but there are enough small differences to
// justify making this a separate function instead of clogging the original
// with more conditionals.
PglErr WriteBimSplit(const char* outname, const uintptr_t* variant_include, const ChrInfo* cip, const uint32_t* variant_bps, const char* const* variant_ids, const uintptr_t* allele_idx_offsets, const char* const* allele_storage, const double* variant_cms, const char* varid_template_str, const char* missing_varid_match, uint32_t variant_ct, uint32_t max_allele_slen, uint32_t new_variant_id_max_allele_slen, uint32_t varid_split, uint32_t varid_dup, MiscFlags misc_flags, char output_missing_geno_char, uint32_t output_zst, uint32_t thread_ct) {
  unsigned char* bigstack_mark = g_bigstack_base;
  char* cswritep = nullptr;
  CompressStreamState css;
  PglErr reterr = kPglRetSuccess;
  PreinitCstream(&css);
  {
    const uint32_t max_chr_blen = GetMaxChrSlen(cip) + 1;
    // includes trailing tab
    char* chr_buf;
    if (unlikely(bigstack_alloc_c(max_chr_blen, &chr_buf))) {
      goto WriteBimSplit_ret_NOMEM;
    }
    const uint32_t varid_dup_nosplit = varid_dup && (!varid_split);
    VaridTemplate* varid_templatep = nullptr;
    uint32_t missing_varid_slen = 0;
    uint32_t missing_varid_match_blen = 0; // nonzero iff --set-missing-var-ids
    if (varid_template_str) {
      if (!missing_varid_match) {
        missing_varid_match = &(g_one_char_strs[92]); // '.'
      }
      missing_varid_slen = strlen(missing_varid_match);
      if (misc_flags & kfMiscSetMissingVarIds) {
        missing_varid_match_blen = missing_varid_slen + 1;
      }
      if (unlikely(BIGSTACK_ALLOC_X(VaridTemplate, 1, &varid_templatep))) {
        goto WriteBimSplit_ret_NOMEM;
      }
      const uint32_t new_variant_id_overflow_missing = (misc_flags / kfMiscNewVarIdOverflowMissing) & 1;
      const uint32_t overflow_substitute_blen = new_variant_id_overflow_missing? (missing_varid_slen + 1) : 0;
      VaridTemplateInit(varid_template_str, missing_varid_match, chr_buf, new_variant_id_max_allele_slen, overflow_substitute_blen, varid_templatep);
      if (varid_dup) {
        for (uint32_t uii = 0; uii != varid_templatep->insert_ct; ++uii) {
          const uint32_t insert_type = varid_templatep->insert_types[uii];
          if ((insert_type == 3) || ((insert_type == 2) && (varid_templatep->allele_flags & kfVaridTemplateAlleleAsciiOrder))) {
            // Could define what takes precedence here, but simpler to prohibit
            // this combination.
            logputs("\n");
            logerrputs("Error: 'vid-[split-]dup' cannot be used with a --set-all-var-ids or\n--set-missing-var-ids template string containing a non-REF allele.\n");
            goto WriteBimSplit_ret_INVALID_CMDLINE;
          }
        }
      }
    }
    // A generated ID can hold two truncated alleles and exceed kMaxIdSlen;
    // leave room for it, so that it can be rejected after it's written.
    uint32_t max_id_slen = kMaxIdSlen;
    if (varid_templatep) {
      const uint32_t worst_case_id_slen = VaridWorstCaseSlen(varid_templatep, max_chr_blen - 1, MINV(max_allele_slen, new_variant_id_max_allele_slen));
      if (worst_case_id_slen > max_id_slen) {
        max_id_slen = worst_case_id_slen;
      }
    }
    const uintptr_t overflow_buf_size = kCompressStreamBlock + max_chr_blen + max_id_slen + 512 + 2 * max_allele_slen;
    reterr = InitCstreamAlloc(outname, 0, output_zst, thread_ct, overflow_buf_size, &css, &cswritep);
    if (unlikely(reterr)) {
      goto WriteBimSplit_ret_1;
    }

    const VaridTemplate* cur_varid_templatep = nullptr;
    const char* varid_token_start = nullptr; // for vid-split
    uint32_t max_allele_overflow_slen = 0;
    uint32_t chr_fo_idx = UINT32_MAX;
    uint32_t chr_end = 0;
    uint32_t chr_buf_blen = 0;
    uintptr_t variant_uidx_base = 0;
    uintptr_t cur_bits = variant_include[0];
    for (uint32_t variant_idx = 0; variant_idx != variant_ct; ++variant_idx) {
      const uint32_t variant_uidx = BitIter1(variant_include, &variant_uidx_base, &cur_bits);
      if (variant_uidx >= chr_end) {
        do {
          ++chr_fo_idx;
          chr_end = cip->chr_fo_vidx_start[chr_fo_idx + 1];
        } while (variant_uidx >= chr_end);
        char* chr_name_end = chrtoa(cip, cip->chr_file_order[chr_fo_idx], chr_buf);
        *chr_name_end = '\t';
        const uint32_t chr_slen = chr_name_end - chr_buf;
        chr_buf_blen = 1 + chr_slen;
        if (varid_templatep) {
          const int32_t chr_slen_delta = chr_slen - varid_templatep->chr_slen;
          varid_templatep->chr_slen = chr_slen;
          varid_templatep->base_len += chr_slen_delta;
        }
      }
      const uintptr_t allele_idx_offset_base = allele_idx_offsets[variant_uidx];
      const uint32_t orig_allele_ct = allele_idx_offsets[variant_uidx + 1] - allele_idx_offset_base;
      const char* const* cur_alleles = &(allele_storage[allele_idx_offset_base]);
      const char* orig_variant_id = variant_ids[variant_uidx];
      const char* ref_allele = cur_alleles[0];
      const uint32_t ref_allele_slen = strlen(ref_allele);
      uint32_t keep_orig_id = 1;
      if ((orig_allele_ct > 2) && (!varid_dup_nosplit)) {
        keep_orig_id = 0;
        if (varid_templatep && (!missing_varid_match_blen)) {
          cur_varid_templatep = varid_templatep;
        } else {
          cur_varid_templatep = nullptr;
          if (varid_split) {
            if (VaridSplitOk(orig_variant_id, orig_allele_ct)) {
              varid_token_start = orig_variant_id;
            } else if (varid_dup) {
              keep_orig_id = 1;
            } else {
              varid_token_start = nullptr;
            }
          }
          if ((!varid_token_start) && varid_templatep) {
            // --set-missing-var-ids usually applies here when it's specified;
            // the exceptions are when vid-split was also specified and the
            // split succeeded, or vid-split-dup was specified.
            // (In the latter case, this value is ignored anyway.)
            cur_varid_templatep = varid_templatep;
          }
        }
      }
      const uint32_t cur_bp = variant_bps[variant_uidx];
      // We already verified that no variants to be written have >2 alleles, so
      // we don't need to distinguish between '-' and '-snps'.
      for (uint32_t alt_allele_idx = 1; alt_allele_idx != orig_allele_ct; ++alt_allele_idx) {
        cswritep = memcpya(cswritep, chr_buf, chr_buf_blen);
        const char* cur_alt_allele = cur_alleles[alt_allele_idx];
        const uint32_t cur_alt_allele_slen = strlen(cur_alt_allele);
        if (keep_orig_id) {
          cswritep = strcpyax(cswritep, orig_variant_id, '\t');
        } else {
          if (cur_varid_templatep) {
            // Always true in --set-all-var-ids case.  True in
            // --set-missing-var-ids case when vid-split unspecified, or split
            // failed.
            char* id_start = cswritep;
            cswritep = VaridTemplateWrite(cur_varid_templatep, ref_allele, cur_alt_allele, cur_bp, ref_allele_slen, 0, cur_alt_allele_slen, &max_allele_overflow_slen, cswritep);
            if (unlikely(S_CAST(uintptr_t, cswritep - id_start) > kMaxIdSlen)) {
              goto WriteBimSplit_ret_ID_TOO_LONG;
            }
            *cswritep++ = '\t';
          } else if (varid_token_start) {
            const char* varid_token_end = Strchrnul(varid_token_start, ';');
            // If substring matches missing code and --set-missing-var-ids is
            // specified, we replace it.
            if (varid_templatep && (S_CAST(uintptr_t, varid_token_end - varid_token_start) == missing_varid_slen) && memequal(varid_token_start, missing_varid_match, missing_varid_slen)) {
              char* id_start = cswritep;
              cswritep = VaridTemplateWrite(varid_templatep, ref_allele, cur_alt_allele, cur_bp, ref_allele_slen, 0, cur_alt_allele_slen, &max_allele_overflow_slen, cswritep);
              if (unlikely(S_CAST(uintptr_t, cswritep - id_start) > kMaxIdSlen)) {
                goto WriteBimSplit_ret_ID_TOO_LONG;
              }
            } else {
              cswritep = memcpya(cswritep, varid_token_start, varid_token_end - varid_token_start);
            }
            *cswritep++ = '\t';
            varid_token_start = &(varid_token_end[1]);
          } else {
            cswritep = memcpyax(cswritep, missing_varid_match, missing_varid_slen, '\t');
          }
        }
        if (!variant_cms) {
          *cswritep++ = '0';
        } else {
          cswritep = dtoa_g_p8(variant_cms[variant_uidx], cswritep);
        }
        *cswritep++ = '\t';
        cswritep = u32toa(cur_bp, cswritep);
        *cswritep++ = '\t';
        // note that VCF ref allele corresponds to A2, not A1
        // bugfix (16 Mar 2025): forgot to implement --output-missing-genotype
        // for .bim output
        if (!strequal_k(cur_alt_allele, ".", cur_alt_allele_slen)) {
          cswritep = memcpya(cswritep, cur_alt_allele, cur_alt_allele_slen);
        } else {
          *cswritep++ = output_missing_geno_char;
        }
        *cswritep++ = '\t';
        if (!strequal_k(ref_allele, ".", ref_allele_slen)) {
          cswritep = memcpya(cswritep, ref_allele, ref_allele_slen);
        } else {
          *cswritep++ = output_missing_geno_char;
        }
        AppendBinaryEoln(&cswritep);
        if (unlikely(Cswrite(&css, &cswritep))) {
          goto WriteBimSplit_ret_WRITE_FAIL;
        }
      }
    }
    if (unlikely(CswriteCloseNull(&css, cswritep))) {
      goto WriteBimSplit_ret_WRITE_FAIL;
    }
    if (unlikely(max_allele_overflow_slen && (!(misc_flags & (kfMiscNewVarIdOverflowMissing | kfMiscNewVarIdOverflowTruncate))))) {
      logputs("\n");
      logerrprintf("Error: Allele code(s) too long for --set-%s-var-ids.\n", (misc_flags & kfMiscSetMissingVarIds)? "missing" : "all");
      // Not a precise bound, but in practice this should print the more useful
      // message >99% of the time.
      if (max_allele_overflow_slen < kMaxIdSlen / 2) {
        logerrprintfww("The longest observed allele code in this dataset has length %u. If you're fine with the corresponding ID length, rerun with \"--new-id-max-allele-len %u\" added to your command line.\n", max_allele_overflow_slen, max_allele_overflow_slen);
      } else {
        logerrprintfww("The longest observed allele code in this dataset has length %u. We recommend deciding on a length-limit, and then adding \"--new-id-max-allele-len <limit> missing\" to your command line to cause variants with longer allele codes to be assigned '.' IDs. (You can then process just those variants with another script, if necessary.)\n", max_allele_overflow_slen);
      }
      goto WriteBimSplit_ret_INCONSISTENT_INPUT;
    }
  }
  while (0) {
  WriteBimSplit_ret_NOMEM:
    reterr = kPglRetNomem;
    break;
  WriteBimSplit_ret_WRITE_FAIL:
    reterr = kPglRetWriteFail;
    break;
  WriteBimSplit_ret_INVALID_CMDLINE:
    reterr = kPglRetInvalidCmdline;
    break;
  WriteBimSplit_ret_ID_TOO_LONG:
    logputs("\n");
    logerrprintfww("Error: --set-%s-var-ids generated a variant ID longer than " MAX_ID_SLEN_STR " characters while splitting multiallelic variants. Use a smaller --new-id-max-allele-len limit.\n", (misc_flags & kfMiscSetMissingVarIds)? "missing" : "all");
    reterr = kPglRetInconsistentInput;
    break;
  WriteBimSplit_ret_INCONSISTENT_INPUT:
    reterr = kPglRetInconsistentInput;
    break;
  }
 WriteBimSplit_ret_1:
  CswriteCloseCond(&css, cswritep);
  BigstackReset(bigstack_mark);
  return reterr;
}

BoolErr FillInfoVtypeNum(const char* numstr, uint32_t num_slen, uint32_t* info_has_g_keyp, int32_t* info_vtype_num_ptr) {
  if (num_slen == 1) {
    const char num_char = numstr[0];
    if (num_char < '0') {
      if (likely(num_char == '.')) {
        *info_vtype_num_ptr = kInfoVtypeUnknown;
      } else {
        return 1;
      }
    } else if (num_char > '9') {
      if (num_char == 'A') {
        *info_vtype_num_ptr = kInfoVtypeA;
      } else if (num_char == 'R') {
        *info_vtype_num_ptr = kInfoVtypeR;
      } else if (likely(num_char == 'G')) {
        *info_has_g_keyp = 1;
        *info_vtype_num_ptr = kInfoVtypeUnknown;
      } else {
        return 1;
      }
    } else {
      *info_vtype_num_ptr = num_char - '0';
    }
    return 0;
  }
  const char* numstr_iter = numstr;
  uint32_t val;
  if (unlikely(ScanmovPosintCapped(0x3fffffff, &numstr_iter, &val) || (numstr_iter != &(numstr[num_slen])))) {
    return 1;
  }
  *info_vtype_num_ptr = val;
  return 0;
}

// info_keys[] entries point to the (variable-size) key[] member of InfoVtype
// structs.  We use [const_]container_of(x)->num to look up the associated
// Number= value.
// Assumes info_has_g_key initialized to 0.
// Sets INFO/PR Flag num to kInfoVtypeSkip.
PglErr ParseInfoHeader(const char* xheader, uintptr_t xheader_blen, uint32_t* info_has_g_keyp, const char* const** info_keys_ptr, uint32_t* info_key_ctp, uint32_t** info_keys_htablep, uint32_t* info_keys_htable_sizep) {
  unsigned char* bigstack_mark = g_bigstack_base;
  unsigned char* bigstack_end_mark = g_bigstack_end;
  PglErr reterr = kPglRetSuccess;
  {
    // Parsing loop is similar to that in ExportVcf().
    const char* xheader_iter = xheader;
    const char* xheader_end = &(xheader[xheader_blen]);
    const char* line_end = xheader;
    unsigned char* tmp_alloc_end = g_bigstack_end;
    const char** info_keys = R_CAST(const char**, bigstack_mark);
    const char** info_keys_iter = info_keys;
    while (line_end != xheader_end) {
      xheader_iter = line_end;
      line_end = AdvPastDelim(xheader_iter, '\n');
      if (!StrStartsWithUnsafe(xheader_iter, "##INFO=<")) {
        continue;
      }
      xheader_iter = &(xheader_iter[strlen("##INFO=<")]);
      const char* idval;
      uint32_t id_slen;
      if (unlikely(HkvlineIdK(&xheader_iter, &idval, &id_slen))) {
        goto ParseInfoHeader_ret_MALFORMED_INFO_HEADER_LINE;
      }
      if (id_slen > kMaxInfoKeySlen) {
        logerrputs("Error: " PROG_NAME_STR " does not support INFO keys longer than " MAX_INFO_KEY_SLEN_STR " characters.\n");
        // VCF spec doesn't specify a limit, so this isn't "malformed input",
        // and not marked as unlikely() even though it is.
        // We enforce a limit so we can safely print INFO keys in error
        // messages, etc.; it's trivial to increase the limit if it's ever
        // necessary.
        reterr = kPglRetNotYetSupported;
        goto ParseInfoHeader_ret_1;
      }
      const uintptr_t entry_byte_ct = RoundUpPow2(offsetof(InfoVtype, key) + 1 + id_slen, sizeof(intptr_t));
      if (S_CAST(uintptr_t, tmp_alloc_end - R_CAST(unsigned char*, info_keys_iter)) < entry_byte_ct + 8) {
        goto ParseInfoHeader_ret_NOMEM;
      }
      tmp_alloc_end -= entry_byte_ct;
      InfoVtype* new_entry = R_CAST(InfoVtype*, tmp_alloc_end);
      memcpyx(new_entry->key, idval, id_slen, '\0');
      *info_keys_iter++ = new_entry->key;

      const char* numstr;
      uint32_t num_slen;
      int32_t num;
      if (unlikely(HkvlineFindK(xheader_iter, "Number", &numstr, &num_slen) ||
                   FillInfoVtypeNum(numstr, num_slen, info_has_g_keyp, &num))) {
        goto ParseInfoHeader_ret_MALFORMED_INFO_HEADER_LINE;
      }
      if ((!num) && strequal_k(new_entry->key, "PR", id_slen)) {
        num = kInfoVtypeSkip;
      }
      new_entry->num = num;
    }
    const uintptr_t info_key_ct = info_keys_iter - info_keys;
#ifdef __LP64__
    if (unlikely(info_key_ct > 0x7ffffffdU)) {
      logerrputs("Error: " PROG_NAME_STR " does not support more than 2^31 - 3 INFO keys.\n");
      reterr = kPglRetMalformedInput;
      goto ParseInfoHeader_ret_1;
    }
#endif
    assert(info_key_ct);
    *info_key_ctp = info_key_ct;
    BigstackEndSet(tmp_alloc_end);
    bigstack_end_mark = g_bigstack_end;
    const uintptr_t info_key_ctl = BitCtToWordCt(info_key_ct);
    uintptr_t* dummy_include;
    if (unlikely(BigstackBaseSetChecked(info_keys_iter) ||
                 bigstack_end_alloc_w(info_key_ctl, &dummy_include))) {
      goto ParseInfoHeader_ret_NOMEM;
    }
    SetAllBits(info_key_ct, dummy_include);
    reterr = AllocAndPopulateIdHtableMt(dummy_include, info_keys, info_key_ct, bigstack_left() / 32, 1, info_keys_htablep, nullptr, info_keys_htable_sizep, nullptr);
    if (unlikely(reterr)) {
      goto ParseInfoHeader_ret_1;
    }
    *info_keys_ptr = info_keys;
    bigstack_mark = g_bigstack_base;
  }
  while (0) {
  ParseInfoHeader_ret_NOMEM:
    reterr = kPglRetNomem;
    break;
  ParseInfoHeader_ret_MALFORMED_INFO_HEADER_LINE:
    logputs("\n");
    logerrputs("Error: Malformed or unrecognized INFO header line.\n");
    reterr = kPglRetMalformedInput;
    break;
  }
 ParseInfoHeader_ret_1:
  BigstackDoubleReset(bigstack_mark, bigstack_end_mark);
  return reterr;
}

PglErr WritePvarSplit(const char* outname, const uintptr_t* variant_include, const ChrInfo* cip, const uint32_t* variant_bps, const char* const* variant_ids, const uintptr_t* allele_idx_offsets, const char* const* allele_storage, const uintptr_t* qual_present, const float* quals, const uintptr_t* filter_present, const uintptr_t* filter_npass, const char* const* filter_storage, const uintptr_t* nonref_flags, const char* pvar_info_reload, const double* variant_cms, const uint32_t* contig_lens, const char* varid_template_str, const char* missing_varid_match, const char* const* info_keys, const uint32_t* info_keys_htable, uint32_t raw_variant_ct, uint32_t variant_ct, uint32_t max_allele_ct, uint32_t max_allele_slen, uint32_t new_variant_id_max_allele_slen, uintptr_t xheader_blen, InfoFlags info_flags, uint32_t nonref_flags_storage, uint32_t max_filter_slen, uint32_t info_reload_slen, uint32_t info_key_ct, uint32_t info_keys_htable_size, MiscFlags misc_flags, MakePlink2Flags make_plink2_flags, PvarPsamFlags pvar_psam_flags, char output_missing_geno_char, uint32_t write_info, uint32_t write_info_pr, uint32_t thread_ct, char* xheader) {
  unsigned char* bigstack_mark = g_bigstack_base;
  char* cswritep = nullptr;
  PglErr reterr = kPglRetSuccess;
  CompressStreamState css;
  TextStream pvar_reload_txs;
  PreinitCstream(&css);
  PreinitTextStream(&pvar_reload_txs);
  {
    const uint32_t max_chr_blen = GetMaxChrSlen(cip) + 1;
    // includes trailing tab
    char* chr_buf;

    if (unlikely(bigstack_alloc_c(max_chr_blen, &chr_buf))) {
      goto WritePvarSplit_ret_NOMEM;
    }
    const uint32_t new_variant_id_overflow_missing = (misc_flags / kfMiscNewVarIdOverflowMissing) & 1;
    const uint32_t varid_dup = (make_plink2_flags / kfMakePlink2VaridDup) & 1;
    VaridTemplate* varid_templatep = nullptr;
    if (!missing_varid_match) {
      missing_varid_match = &(g_one_char_strs[92]); // '.'
    }
    uint32_t missing_varid_slen = strlen(missing_varid_match);
    uint32_t missing_varid_match_blen = 0; // nonzero iff --set-missing-var-ids
    if (varid_template_str) {
      if (misc_flags & kfMiscSetMissingVarIds) {
        missing_varid_match_blen = missing_varid_slen + 1;
      }
      if (unlikely(BIGSTACK_ALLOC_X(VaridTemplate, 1, &varid_templatep))) {
        goto WritePvarSplit_ret_NOMEM;
      }
      const uint32_t overflow_substitute_blen = new_variant_id_overflow_missing? (missing_varid_slen + 1) : 0;
      VaridTemplateInit(varid_template_str, missing_varid_match, chr_buf, new_variant_id_max_allele_slen, overflow_substitute_blen, varid_templatep);
      if (varid_dup) {
        for (uint32_t uii = 0; uii != varid_templatep->insert_ct; ++uii) {
          const uint32_t insert_type = varid_templatep->insert_types[uii];
          if ((insert_type == 3) || ((insert_type == 2) && (varid_templatep->allele_flags & kfVaridTemplateAlleleAsciiOrder))) {
            // Could define what takes precedence here, but simpler to prohibit
            // this combination.
            logputs("\n");
            logerrputs("Error: 'vid-[split-]dup' cannot be used with a --set-all-var-ids or\n--set-missing-var-ids template string containing a non-REF allele.\n");
            goto WritePvarSplit_ret_INVALID_CMDLINE;
          }
        }
      }
    }

    // A generated ID can hold two truncated alleles and exceed kMaxIdSlen;
    // leave room for it, so that it can be rejected after it's written.
    uint32_t max_id_slen = kMaxIdSlen;
    if (varid_templatep) {
      const uint32_t worst_case_id_slen = VaridWorstCaseSlen(varid_templatep, max_chr_blen - 1, MINV(max_allele_slen, new_variant_id_max_allele_slen));
      if (worst_case_id_slen > max_id_slen) {
        max_id_slen = worst_case_id_slen;
      }
    }
    uintptr_t overflow_buf_size = kCompressStreamBlock + max_chr_blen + max_id_slen + 512 + 2 * max_allele_slen + max_filter_slen + info_reload_slen;
    if (overflow_buf_size < 2 * kCompressStreamBlock) {
      overflow_buf_size = 2 * kCompressStreamBlock;
    }
    const uint32_t output_zst = (pvar_psam_flags / kfPvarZs) & 1;
    reterr = InitCstreamAlloc(outname, 0, output_zst, thread_ct, overflow_buf_size, &css, &cswritep);
    if (unlikely(reterr)) {
      goto WritePvarSplit_ret_1;
    }

    const uint32_t raw_variant_ctl = BitCtToWordCt(raw_variant_ct);
    const uint32_t all_nonref = (nonref_flags_storage == 2);

    char* pvar_info_line_iter = nullptr;
    uint32_t write_filter = 0;
    if (pvar_psam_flags & kfPvarColFilter) {
      write_filter = 1;
    } else if ((pvar_psam_flags & kfPvarColMaybefilter) && filter_present) {
      write_filter = !IntersectionIsEmpty(variant_include, filter_present, raw_variant_ctl);
    }
    uint32_t info_col_idx = 0;  // could save this during first load instead
    const uint32_t info_pr_flag_present = (info_flags / kfInfoPrFlagPresent) & 1;
    if (pvar_psam_flags & (kfPvarColXheader | kfPvarColVcfheader)) {
      reterr = PvarXheaderWrite(variant_include, cip, contig_lens, nullptr, xheader_blen, (pvar_psam_flags / kfPvarColVcfheader) & 1, write_filter, write_info, write_info_pr && (!info_pr_flag_present), xheader, &css, &cswritep);
      if (unlikely(reterr)) {
        goto WritePvarSplit_ret_1;
      }
    }
    // could also make this an array-of-structs
    uint32_t* info_key_order = nullptr;
    const char** info_starts = nullptr;
    const char** info_ends = nullptr;
    const char** info_curs = nullptr;
    uint32_t* info_ref_blens = nullptr;
    char* missing_comma_str = nullptr;
    if (pvar_info_reload) {
      if (unlikely(bigstack_alloc_u32(info_key_ct, &info_key_order) ||
                   bigstack_alloc_kcp(info_key_ct, &info_starts) ||
                   bigstack_alloc_kcp(info_key_ct, &info_ends) ||
                   bigstack_alloc_kcp(info_key_ct, &info_curs) ||
                   bigstack_alloc_u32(info_key_ct, &info_ref_blens) ||
                   bigstack_alloc_c(2 * max_allele_ct, &missing_comma_str))) {
        goto WritePvarSplit_ret_NOMEM;
      }
      reterr = PvarInfoOpenAndReloadHeader(pvar_info_reload, 1 + (thread_ct > 1), &pvar_reload_txs, &pvar_info_line_iter, &info_col_idx);
      if (unlikely(reterr)) {
        goto WritePvarSplit_ret_TSTREAM_FAIL;
      }
      // .,.,.,
      u16set(missing_comma_str, 0x2c2e, max_allele_ct);
    }
    if (cip->chrset_source) {
      AppendChrsetLine(cip, &cswritep);
    }
    cswritep = strcpya_k(cswritep, "#CHROM\tPOS\tID\tREF\tALT");

    uint32_t write_qual = 0;
    if (pvar_psam_flags & kfPvarColQual) {
      write_qual = 1;
    } else if ((pvar_psam_flags & kfPvarColMaybequal) && qual_present) {
      write_qual = !IntersectionIsEmpty(variant_include, qual_present, raw_variant_ctl);
    }
    if (write_qual) {
      cswritep = strcpya_k(cswritep, "\tQUAL");
    }
    if (write_filter) {
      cswritep = strcpya_k(cswritep, "\tFILTER");
    }
    if (write_info) {
      cswritep = strcpya_k(cswritep, "\tINFO");
    }

    uint32_t write_cm = 0;
    if (pvar_psam_flags & kfPvarColCm) {
      write_cm = 1;
    } else if ((pvar_psam_flags & kfPvarColMaybecm) && variant_cms) {
      if (raw_variant_ct == variant_ct) {
        // nonzero_cm_present check was performed
        write_cm = 1;
      } else {
        uintptr_t variant_uidx_base = 0;
        uintptr_t cur_bits = variant_include[0];
        for (uint32_t variant_idx = 0; variant_idx != variant_ct; ++variant_idx) {
          const uintptr_t variant_uidx = BitIter1(variant_include, &variant_uidx_base, &cur_bits);
          if (variant_cms[variant_uidx] != 0.0) {
            write_cm = 1;
            break;
          }
        }
      }
    }
    if (write_cm) {
      cswritep = strcpya_k(cswritep, "\tCM");
    }
    AppendBinaryEoln(&cswritep);

    const VaridTemplate* cur_varid_templatep = nullptr;
    const char* varid_token_start = nullptr; // for vid-split
    const uint32_t varid_split = (make_plink2_flags / kfMakePlink2VaridSemicolon) & 1;
    const uint32_t varid_dup_nosplit = varid_dup && (!varid_split);
    const uint32_t split_just_snps = ((make_plink2_flags & (kfMakePlink2MSplitBase * 3)) == kfMakePlink2MSplitSnps);
    uint32_t max_allele_overflow_slen = 0;
    uint32_t trs_variant_uidx = 0;
    uintptr_t variant_uidx_base = 0;
    uintptr_t cur_bits = variant_include[0];
    uint32_t chr_fo_idx = UINT32_MAX;
    uint32_t chr_end = 0;
    uint32_t chr_buf_blen = 0;
    uint32_t orig_allele_ct = 2;
    uint32_t cur_info_key_ct = 0;
    uint32_t pct = 0;
    uint32_t next_print_variant_idx = (variant_ct + 99) / 100;
    fputs("0%", stdout);
    fflush(stdout);
    for (uint32_t variant_idx = 0; variant_idx != variant_ct; ++variant_idx) {
      const uint32_t variant_uidx = BitIter1(variant_include, &variant_uidx_base, &cur_bits);
      if (variant_uidx >= chr_end) {
        do {
          ++chr_fo_idx;
          chr_end = cip->chr_fo_vidx_start[chr_fo_idx + 1];
        } while (variant_uidx >= chr_end);
        char* chr_name_end = chrtoa(cip, cip->chr_file_order[chr_fo_idx], chr_buf);
        *chr_name_end = '\t';
        const uint32_t chr_slen = chr_name_end - chr_buf;
        chr_buf_blen = 1 + chr_slen;
        if (varid_templatep) {
          const int32_t chr_slen_delta = chr_slen - varid_templatep->chr_slen;
          varid_templatep->chr_slen = chr_slen;
          varid_templatep->base_len += chr_slen_delta;
        }
      }
      uintptr_t allele_idx_offset_base;
      if (!allele_idx_offsets) {
        allele_idx_offset_base = variant_uidx * 2;
      } else {
        allele_idx_offset_base = allele_idx_offsets[variant_uidx];
        orig_allele_ct = allele_idx_offsets[variant_uidx + 1] - allele_idx_offset_base;
      }
      const char* const* cur_alleles = &(allele_storage[allele_idx_offset_base]);
      const char* orig_variant_id = variant_ids[variant_uidx];
      const char* ref_allele = cur_alleles[0];
      const uint32_t ref_allele_slen = strlen(ref_allele);
      const uint32_t cur_bp = variant_bps[variant_uidx];
      uint32_t split_ct_p1 = orig_allele_ct;
      uint32_t keep_orig_id = 1;
      if (orig_allele_ct > 2) {
        if (!varid_dup_nosplit) {
          keep_orig_id = 0;
          if (varid_templatep && (!missing_varid_match_blen)) {
            cur_varid_templatep = varid_templatep;
          } else {
            cur_varid_templatep = nullptr;
            if (varid_split) {
              varid_token_start = nullptr;
              if (VaridSplitOk(orig_variant_id, orig_allele_ct)) {
                varid_token_start = orig_variant_id;
              } else if (varid_dup) {
                keep_orig_id = 1;
              }
            }
            if ((!varid_token_start) && varid_templatep) {
              // Note that --set-missing-var-ids almost always applies here
              // when it's specified; only exception is when vid-split was also
              // specified and the split succeeded.
              cur_varid_templatep = varid_templatep;
            }
          }
        }
        // Necessary to distinguish between '-' and '-snps' here.
        if (split_just_snps) {
          for (uint32_t uii = 0; uii != orig_allele_ct; ++uii) {
            if (cur_alleles[uii][1]) {
              split_ct_p1 = 2;
              break;
            }
          }
        }
        if ((split_ct_p1 != 2) && pvar_info_line_iter) {
          reterr = PvarInfoReload(info_col_idx, variant_uidx, &pvar_reload_txs, &pvar_info_line_iter, &trs_variant_uidx);
          if (unlikely(reterr)) {
            goto WritePvarSplit_ret_TSTREAM_FAIL;
          }
          char* info_subtoken_iter = pvar_info_line_iter;
          pvar_info_line_iter = CurTokenEnd(pvar_info_line_iter);
          cur_info_key_ct = 0;
          // special case: if entire info field is '.', treat as zero keys
          if ((info_subtoken_iter[0] != '.') || (pvar_info_line_iter != &(info_subtoken_iter[1]))) {
            while (1) {
              if (unlikely(cur_info_key_ct == info_key_ct)) {
                snprintf(g_logbuf, kLogbufSize, "Error: Too many INFO keys for variant ID '%s'.\n", orig_variant_id);
                goto WritePvarSplit_ret_MALFORMED_INPUT_WW;
              }
              char* info_subtoken_end = AdvToDelimOrEnd(info_subtoken_iter, pvar_info_line_iter, ';');
              char* key_end = AdvToDelimOrEnd(info_subtoken_iter, info_subtoken_end, '=');
              const uint32_t key_slen = key_end - info_subtoken_iter;
              const uint32_t kidx = IdHtableFindNnt(info_subtoken_iter, info_keys, info_keys_htable, key_slen, info_keys_htable_size);
              if (unlikely(kidx == UINT32_MAX)) {
                if (key_slen <= 77) {
                  char* err_write_iter = strcpya_k(g_logbuf, "Error: INFO key '");
                  err_write_iter = memcpya(err_write_iter, info_subtoken_iter, key_slen);
                  err_write_iter = strcpya_k(err_write_iter, "' for variant ID '");
                  err_write_iter = strcpya(err_write_iter, orig_variant_id);
                  strcpy_k(err_write_iter, "' missing from header.\n");
                } else {
                  snprintf(g_logbuf, kLogbufSize, "Error: INFO key for variant ID '%s' missing from header.\n", orig_variant_id);
                }
                goto WritePvarSplit_ret_MALFORMED_INPUT_WW;
              }
              const int32_t knum = const_container_of(info_keys[kidx], InfoVtype, key)->num;
              if (knum != kInfoVtypeSkip) {
                info_key_order[cur_info_key_ct] = kidx;
                if (key_end == info_subtoken_end) {
                  if (unlikely(knum)) {
                    snprintf(g_logbuf, kLogbufSize, "Error: INFO key '%s' for variant ID '%s' does not have an accompanying value.\n", info_keys[kidx], orig_variant_id);
                    goto WritePvarSplit_ret_MALFORMED_INPUT_WW;
                  }
                } else {
                  if (unlikely(!knum)) {
                    snprintf(g_logbuf, kLogbufSize, "Error: INFO key '%s' for variant ID '%s' has an accompanying value, despite being of type Flag.\n", info_keys[kidx], orig_variant_id);
                    goto WritePvarSplit_ret_MALFORMED_INPUT_WW;
                  }
                  info_subtoken_iter = &(key_end[1]);

                  // don't actually need this for Number=A case
                  info_starts[cur_info_key_ct] = info_subtoken_iter;

                  info_ends[cur_info_key_ct] = info_subtoken_end;
                  if (IsInfoVtypeARSkip(knum)) {
                    // (Don't need to do anything else for kInfoVtypeUnknown
                    // or positive; we unconditionally copy all the text in
                    // those cases.)

                    // Single '.' for Number=A or Number=R is acceptable input
                    // for multiallelic variants:
                    //   https://github.com/samtools/hts-specs/issues/609
                    // We treat this like a comma-separated list of missing
                    // values.
                    const uint32_t info_subtoken_slen = info_subtoken_end - info_subtoken_iter;
                    if ((info_subtoken_slen == 1) && (info_subtoken_iter[0] == '.')) {
                      info_starts[cur_info_key_ct] = missing_comma_str;
                      if (knum == kInfoVtypeA) {
                        info_ends[cur_info_key_ct] = &(missing_comma_str[split_ct_p1 * 2 - 3]);
                        info_curs[cur_info_key_ct] = missing_comma_str;
                      } else {
                        info_ends[cur_info_key_ct] = &(missing_comma_str[split_ct_p1 * 2 - 1]);
                        info_ref_blens[cur_info_key_ct] = 2;
                        info_curs[cur_info_key_ct] = &(missing_comma_str[2]);
                      }
                    } else {
                      if (knum == kInfoVtypeA) {
                        info_curs[cur_info_key_ct] = info_subtoken_iter;
                      } else {
                        char* ref_value_end = S_CAST(char*, memchr(info_subtoken_iter, ',', info_subtoken_slen));
                        if (unlikely(!ref_value_end)) {
                          snprintf(g_logbuf, kLogbufSize, "Error: Too few values for INFO key '%s', variant ID '%s'.\n", info_keys[kidx], orig_variant_id);
                          goto WritePvarSplit_ret_MALFORMED_INPUT_WW;
                        }
                        ++ref_value_end;
                        info_ref_blens[cur_info_key_ct] = ref_value_end - info_subtoken_iter;
                        info_curs[cur_info_key_ct] = ref_value_end;
                      }
                    }
                  }
                }
                ++cur_info_key_ct;
              }
              if (info_subtoken_end == pvar_info_line_iter) {
                break;
              }
              info_subtoken_iter = &(info_subtoken_end[1]);
            }
          }
        }
      }
      for (uint32_t alt_allele_idx = 1; alt_allele_idx != split_ct_p1; ++alt_allele_idx) {
        cswritep = memcpya(cswritep, chr_buf, chr_buf_blen);
        cswritep = u32toa_x(cur_bp, '\t', cswritep);
        const char* cur_alt_allele = cur_alleles[alt_allele_idx];
        const uint32_t cur_alt_allele_slen = strlen(cur_alt_allele);
        if ((split_ct_p1 == 2) || keep_orig_id) {
          cswritep = strcpyax(cswritep, orig_variant_id, '\t');
          if (!strequal_k_unsafe(ref_allele, ".")) {
            cswritep = memcpya(cswritep, ref_allele, ref_allele_slen);
          } else {
            *cswritep++ = output_missing_geno_char;
          }
          *cswritep++ = '\t';
          if (!strequal_k_unsafe(cur_alt_allele, ".")) {
            cswritep = memcpya(cswritep, cur_alt_allele, cur_alt_allele_slen);
          } else {
            *cswritep++ = output_missing_geno_char;
          }
          if (unlikely(Cswrite(&css, &cswritep))) {
            goto WritePvarSplit_ret_WRITE_FAIL;
          }
          if ((orig_allele_ct > 2) && (split_ct_p1 == 2)) {
            // -snps non-split case
            for (uint32_t allele_idx = 2; allele_idx != orig_allele_ct; ++allele_idx) {
              *cswritep++ = ',';
              cswritep = strcpya(cswritep, cur_alleles[allele_idx]);
              if (unlikely(Cswrite(&css, &cswritep))) {
                goto WritePvarSplit_ret_WRITE_FAIL;
              }
            }
          }
        } else {
          if (cur_varid_templatep) {
            // Always true in --set-all-var-ids case.  True in
            // --set-missing-var-ids case when vid-split unspecified, or split
            // failed.
            char* id_start = cswritep;
            cswritep = VaridTemplateWrite(cur_varid_templatep, ref_allele, cur_alt_allele, cur_bp, ref_allele_slen, 0, cur_alt_allele_slen, &max_allele_overflow_slen, cswritep);
            if (unlikely(S_CAST(uintptr_t, cswritep - id_start) > kMaxIdSlen)) {
              goto WritePvarSplit_ret_ID_TOO_LONG;
            }
            *cswritep++ = '\t';
          } else if (varid_token_start) {
            const char* varid_token_end = Strchrnul(varid_token_start, ';');
            // If substring matches missing code and --set-missing-var-ids is
            // specified, we replace it.
            if (varid_templatep && (S_CAST(uintptr_t, varid_token_end - varid_token_start) == missing_varid_slen) && memequal(varid_token_start, missing_varid_match, missing_varid_slen)) {
              char* id_start = cswritep;
              cswritep = VaridTemplateWrite(varid_templatep, ref_allele, cur_alt_allele, cur_bp, ref_allele_slen, 0, cur_alt_allele_slen, &max_allele_overflow_slen, cswritep);
              if (unlikely(S_CAST(uintptr_t, cswritep - id_start) > kMaxIdSlen)) {
                goto WritePvarSplit_ret_ID_TOO_LONG;
              }
            } else {
              cswritep = memcpya(cswritep, varid_token_start, varid_token_end - varid_token_start);
            }
            *cswritep++ = '\t';
            varid_token_start = &(varid_token_end[1]);
          } else {
            cswritep = memcpyax(cswritep, missing_varid_match, missing_varid_slen, '\t');
          }
          if (!strequal_k_unsafe(ref_allele, ".")) {
            cswritep = memcpya(cswritep, ref_allele, ref_allele_slen);
          } else {
            *cswritep++ = output_missing_geno_char;
          }
          *cswritep++ = '\t';
          if (!strequal_k_unsafe(cur_alt_allele, ".")) {
            cswritep = memcpya(cswritep, cur_alt_allele, cur_alt_allele_slen);
          } else {
            *cswritep++ = output_missing_geno_char;
          }
          if (unlikely(Cswrite(&css, &cswritep))) {
            goto WritePvarSplit_ret_WRITE_FAIL;
          }
        }
        if (write_qual) {
          *cswritep++ = '\t';
          if ((!qual_present) || (!IsSet(qual_present, variant_uidx))) {
            *cswritep++ = '.';
          } else {
            cswritep = ftoa_g(quals[variant_uidx], cswritep);
          }
        }

        if (write_filter) {
          *cswritep++ = '\t';
          if ((!filter_present) || (!IsSet(filter_present, variant_uidx))) {
            *cswritep++ = '.';
          } else if (!IsSet(filter_npass, variant_uidx)) {
            cswritep = strcpya_k(cswritep, "PASS");
          } else {
            cswritep = strcpya(cswritep, filter_storage[variant_uidx]);
          }
        }

        if (write_info) {
          *cswritep++ = '\t';
          const uint32_t is_pr = all_nonref || (nonref_flags && IsSet(nonref_flags, variant_uidx));
          if (pvar_info_line_iter) {
            if (split_ct_p1 == 2) {
              reterr = PvarInfoReloadAndWrite(info_pr_flag_present, info_col_idx, variant_uidx, is_pr, &pvar_reload_txs, &pvar_info_line_iter, &cswritep, &trs_variant_uidx);
              if (unlikely(reterr)) {
                goto WritePvarSplit_ret_TSTREAM_FAIL;
              }
            } else {
              if (!cur_info_key_ct) {
                if (is_pr) {
                  cswritep = strcpya_k(cswritep, "PR");
                } else {
                  *cswritep++ = '.';
                }
              } else {
                const uint32_t is_last_allele = (alt_allele_idx + 1 == split_ct_p1);
                for (uint32_t kpos = 0; kpos != cur_info_key_ct; ++kpos) {
                  const uint32_t kidx = info_key_order[kpos];
                  const char* cur_key_str = info_keys[kidx];
                  cswritep = strcpya(cswritep, cur_key_str);
                  const int32_t knum = const_container_of(info_keys[kidx], InfoVtype, key)->num;
                  if (knum) {
                    *cswritep++ = '=';
                    const char* cur_info_start = info_starts[kpos];
                    const char* cur_info_end = info_ends[kpos];
                    if (!IsInfoVtypeARSkip(knum)) {
                      cswritep = memcpya(cswritep, cur_info_start, cur_info_end - cur_info_start);
                    } else {
                      if (knum != kInfoVtypeA) {
                        cswritep = memcpya(cswritep, cur_info_start, info_ref_blens[kpos]);
                      }
                      // okay, this needs a better name
                      const char* cur_info_cur = info_curs[kpos];

                      const char* subtoken_end = AdvToDelimOrEnd(cur_info_cur, cur_info_end, ',');
                      if (unlikely((subtoken_end == cur_info_end) != is_last_allele)) {
                        snprintf(g_logbuf, kLogbufSize, "Error: Wrong number of values for INFO key '%s', variant ID '%s'.\n", cur_key_str, orig_variant_id);
                        goto WritePvarSplit_ret_MALFORMED_INPUT_WW;
                      }
                      cswritep = memcpya(cswritep, cur_info_cur, subtoken_end - cur_info_cur);
                      info_curs[kpos] = &(subtoken_end[1]);
                    }
                  }
                  *cswritep++ = ';';
                }
                if (is_pr) {
                  cswritep = strcpya_k(cswritep, "PR");
                } else {
                  --cswritep;
                }
              }
            }
          } else {
            if (is_pr) {
              cswritep = strcpya_k(cswritep, "PR");
            } else {
              *cswritep++ = '.';
            }
          }
        }

        if (write_cm) {
          *cswritep++ = '\t';
          if (!variant_cms) {
            *cswritep++ = '0';
          } else {
            cswritep = dtoa_g_p8(variant_cms[variant_uidx], cswritep);
          }
        }
        AppendBinaryEoln(&cswritep);
      }
      if (variant_idx >= next_print_variant_idx) {
        if (pct > 10) {
          putc_unlocked('\b', stdout);
        }
        pct = (variant_idx * 100LLU) / variant_ct;
        printf("\b\b%u%%", pct++);
        fflush(stdout);
        next_print_variant_idx = (pct * S_CAST(uint64_t, variant_ct) + 99) / 100;
      }
    }
    if (unlikely(CswriteCloseNull(&css, cswritep))) {
      goto WritePvarSplit_ret_WRITE_FAIL;
    }
    if (pct > 10) {
      putc_unlocked('\b', stdout);
    }
    fputs("\b\b", stdout);
    if (unlikely(max_allele_overflow_slen && (!(misc_flags & (kfMiscNewVarIdOverflowMissing | kfMiscNewVarIdOverflowTruncate))))) {
      logputs("\n");
      logerrprintf("Error: Allele code(s) too long for --set-%s-var-ids.\n", (misc_flags & kfMiscSetMissingVarIds)? "missing" : "all");
      // Not a precise bound, but in practice this should print the more useful
      // message >99% of the time.
      if (max_allele_overflow_slen < kMaxIdSlen / 2) {
        logerrprintfww("The longest observed allele code in this dataset has length %u. If you're fine with the corresponding ID length, rerun with \"--new-id-max-allele-len %u\" added to your command line.\n", max_allele_overflow_slen, max_allele_overflow_slen);
      } else {
        logerrprintfww("The longest observed allele code in this dataset has length %u. We recommend deciding on a length-limit, and then adding \"--new-id-max-allele-len <limit> missing\" to your command line to cause variants with longer allele codes to be assigned '.' IDs. (You can then process just those variants with another script, if necessary.)\n", max_allele_overflow_slen);
      }
      goto WritePvarSplit_ret_INCONSISTENT_INPUT;
    }
  }
  while (0) {
  WritePvarSplit_ret_NOMEM:
    reterr = kPglRetNomem;
    break;
  WritePvarSplit_ret_TSTREAM_FAIL:
    TextStreamErrPrint(pvar_info_reload, &pvar_reload_txs);
    break;
  WritePvarSplit_ret_WRITE_FAIL:
    reterr = kPglRetWriteFail;
    break;
  WritePvarSplit_ret_INVALID_CMDLINE:
    reterr = kPglRetInvalidCmdline;
    break;
  WritePvarSplit_ret_MALFORMED_INPUT_WW:
    logputs("\n");
    WordWrapB(0);
    logerrputsb();
    reterr = kPglRetMalformedInput;
    break;
  WritePvarSplit_ret_ID_TOO_LONG:
    logputs("\n");
    logerrprintfww("Error: --set-%s-var-ids generated a variant ID longer than " MAX_ID_SLEN_STR " characters while splitting multiallelic variants. Use a smaller --new-id-max-allele-len limit.\n", (misc_flags & kfMiscSetMissingVarIds)? "missing" : "all");
    reterr = kPglRetInconsistentInput;
    break;
  WritePvarSplit_ret_INCONSISTENT_INPUT:
    reterr = kPglRetInconsistentInput;
    break;
  }
 WritePvarSplit_ret_1:
  CswriteCloseCond(&css, cswritep);
  CleanupTextStream2(pvar_info_reload, &pvar_reload_txs, &reterr);
  BigstackReset(bigstack_mark);
  return reterr;
}

// Final filter_keys is natural-sorted.
// Return values are allocated on bottom of bigstack.
// Caller must initialize all return values to correspond to the null table.
PglErr MakeFilterHtable(const uintptr_t* variant_include, const uintptr_t* filter_npass, const char* const* filter_storage, uint32_t variant_ct, const char*** filter_keys_ptr, uint32_t** filter_keys_htable_ptr, uint32_t* filter_key_ct_ptr, uint32_t* filter_keys_htable_size_ptr) {
  unsigned char* bigstack_end_mark = g_bigstack_end;
  PglErr reterr = kPglRetSuccess;
  {
    // Start with empty size-128 table, which will practically always be enough
    // while still being small relative to L1 cache.  Double table size
    // whenever load factor reaches 0.25; there shouldn't be *that* many
    // distinct filters.
    // TODO: check if this should use strset instead
    // possible todo: multithread this scan, merge results at the end; can also
    // separate this stage from the rest of the function.
    uint32_t table_size = 128;
    uint32_t hash_shift = 25; // 32 - log2(table_size)
    uint32_t filter_key_ct = 0;
    char** filter_tokens;
    if (unlikely(bigstack_end_calloc_cp(table_size, &filter_tokens))) {
      goto MakeFilterHtable_ret_NOMEM;
    }

    unsigned char* tmp_alloc_base = g_bigstack_base;
    unsigned char* tmp_alloc_end = g_bigstack_end;
    uintptr_t variant_widx = 0;
    uintptr_t cur_bits = variant_include[0];
    for (uint32_t variant_idx = 0; variant_idx != variant_ct; ++variant_idx) {
      const uintptr_t lowbit = BitIter1y(variant_include, &variant_widx, &cur_bits);
      if (lowbit & filter_npass[variant_widx]) {
        const char* filter_iter = filter_storage[variant_widx * kBitsPerWord + ctzw(lowbit)];
        while (1) {
          const char* token_end = Strchrnul(filter_iter, ';');
          const uint32_t cur_id_slen = token_end - filter_iter;
          for (uint32_t hashval = Hash32(filter_iter, cur_id_slen) >> hash_shift; ; ) {
            char* cur_token_ptr = filter_tokens[hashval];
            if (!cur_token_ptr) {
              char* storage_loc;
              if (StoreStringAtBase(tmp_alloc_end, filter_iter, cur_id_slen, &tmp_alloc_base, &storage_loc)) {
                goto MakeFilterHtable_ret_NOMEM;
              }
              ++filter_key_ct;
              if (filter_key_ct * 4 < table_size) {
                filter_tokens[hashval] = storage_loc;
                break;
              }
#ifdef __LP64__
              if (unlikely(hash_shift == 1)) {
                // this is technically "not yet supported", but I fail to see a
                // valid use case for >536 million distinct FILTER keys...
                logerrprintf("Error: Too many distinct FILTER keys (max 2^29 - 1).\n");
                goto MakeFilterHtable_ret_MALFORMED_INPUT;
              }
#endif
              // It's fine for the new table to overlap the old table, since we
              // can iterate through all the strings by walking forward from
              // g_bigstack_base.
              const uintptr_t extra_byte_ct = table_size * sizeof(intptr_t);
              if (unlikely(S_CAST(uintptr_t, tmp_alloc_end - tmp_alloc_base) < extra_byte_ct)) {
                goto MakeFilterHtable_ret_NOMEM;
              }
              tmp_alloc_end -= extra_byte_ct;
              filter_tokens = R_CAST(char**, tmp_alloc_end);
              memset(filter_tokens, 0, 2 * extra_byte_ct);
              table_size *= 2;
              --hash_shift;
              char* rehash_iter = R_CAST(char*, g_bigstack_base);
              for (uint32_t uii = 0; uii != filter_key_ct; ++uii) {
                char* rehash_token_end = strnul(rehash_iter);
                const uint32_t rehash_id_slen = rehash_token_end - rehash_iter;
                for (uint32_t rehashval = Hash32(rehash_iter, rehash_id_slen) >> hash_shift; ; ) {
                  if (!filter_tokens[rehashval]) {
                    filter_tokens[rehashval] = rehash_iter;
                    break;
                  }
                  if (++rehashval == table_size) {
                    rehashval = 0;
                  }
                }
                rehash_iter = &(rehash_token_end[1]);
              }
              break;
            }
            if (strequal_unsafe(filter_iter, cur_token_ptr, cur_id_slen)) {
              break;
            }
            if (++hashval == table_size) {
              hashval = 0;
            }
          }
          if (!(*token_end)) {
            break;
          }
          filter_iter = &(token_end[1]);
        }
      }
    }
    if (!filter_key_ct) {
      // All nonpassing variants were already filtered out.
      // Caller already initialized null table.
      goto MakeFilterHtable_ret_1;
    }
    char* token_iter = R_CAST(char*, g_bigstack_base);
    const uint32_t filter_keys_htable_size = GetHtableFastSize(filter_key_ct);
    if (unlikely(BigstackBaseSetChecked(tmp_alloc_base) ||
                 bigstack_alloc_kcp(filter_key_ct, filter_keys_ptr) ||
                 bigstack_alloc_u32(filter_keys_htable_size, filter_keys_htable_ptr))) {
      goto MakeFilterHtable_ret_NOMEM;
    }
    const char** filter_keys = *filter_keys_ptr;
    for (uint32_t uii = 0; uii != filter_key_ct; ++uii) {
      filter_keys[uii] = token_iter;
      char* token_end = strnul(token_iter);
      token_iter = &(token_end[1]);
    }
    StrptrArrNsort(filter_key_ct, filter_keys);
    *filter_key_ct_ptr = filter_key_ct;
    *filter_keys_htable_size_ptr = filter_keys_htable_size;
    uint32_t* filter_keys_htable = *filter_keys_htable_ptr;
    SetAllU32Arr(filter_keys_htable_size, filter_keys_htable);
    for (uint32_t uii = 0; uii != filter_key_ct; ++uii) {
      HtableAddNondup(filter_keys[uii], strlen(filter_keys[uii]), filter_keys_htable_size, uii, filter_keys_htable);
    }
  }
  while (0) {
  MakeFilterHtable_ret_NOMEM:
    reterr = kPglRetNomem;
    break;
#ifdef __LP64__
  MakeFilterHtable_ret_MALFORMED_INPUT:
    reterr = kPglRetMalformedInput;
    break;
#endif
  }
 MakeFilterHtable_ret_1:
  BigstackEndReset(bigstack_end_mark);
  return reterr;
}

typedef struct JoinAltStruct {
  double freq;
  const char* allele;
  uint32_t member_idx;
  uint32_t src_allele_idx;
  uint32_t remap_idx;
} JoinAlt;

int32_t JoinAltCmp(const void* aa, const void* bb) {
  const JoinAlt* alt_a = S_CAST(const JoinAlt*, aa);
  const JoinAlt* alt_b = S_CAST(const JoinAlt*, bb);
  if (alt_a->freq != alt_b->freq) {
    return (alt_a->freq > alt_b->freq)? -1 : 1;
  }
  return strcmp_natural_uncasted(alt_a->allele, alt_b->allele);
}

// For a join group with 2+ members, computes the alleles of the joined
// variant: REF first, then the ALT alleles in decreasing frequency order, with
// ties broken by natural sort (only natural sort when allele_freqs is
// nullptr).  alt_buf[] is left in final ALT order.  Also fills
// allele_remap[], so that allele k of the i-th member maps to joined allele
// allele_remap[s_i + k], where s_i is the sum of the previous members' allele
// counts.  Returns the joined allele count.
uint32_t JoinGroupAlleles(const uint32_t* block_uidxs, const uint32_t* members, const uintptr_t* allele_idx_offsets, const char* const* allele_storage, const double* allele_freqs, uint32_t member_ct, JoinAlt* alt_buf, const char** write_alleles, AlleleCode* allele_remap) {
  uint32_t allele_ct;
  const char* const* cur_alleles = GetVariantAlleles(allele_idx_offsets, allele_storage, block_uidxs[members[0]], &allele_ct);
  write_alleles[0] = cur_alleles[0];
  if (!strcmp(cur_alleles[1], ".")) {
    // All members have a missing ALT allele.
    write_alleles[1] = cur_alleles[1];
    for (uint32_t member_idx = 0; member_idx != member_ct; ++member_idx) {
      allele_remap[2 * member_idx] = 0;
      allele_remap[2 * member_idx + 1] = 1;
      alt_buf[member_idx].member_idx = member_idx;
      alt_buf[member_idx].src_allele_idx = 1;
    }
    return 2;
  }
  uint32_t alt_ct = 0;
  uint32_t remap_idx = 0;
  for (uint32_t member_idx = 0; member_idx != member_ct; ++member_idx) {
    const uint32_t variant_uidx = block_uidxs[members[member_idx]];
    cur_alleles = GetVariantAlleles(allele_idx_offsets, allele_storage, variant_uidx, &allele_ct);
    const double* cur_freqs = nullptr;
    if (allele_freqs) {
      const uintptr_t allele_idx_offset_base = allele_idx_offsets? allele_idx_offsets[variant_uidx] : (variant_uidx * S_CAST(uintptr_t, 2));
      cur_freqs = &(allele_freqs[allele_idx_offset_base - variant_uidx]);
    }
    // allele_freqs[] omits the last allele.
    double last_freq = 1.0;
    allele_remap[remap_idx++] = 0;
    for (uint32_t allele_idx = 1; allele_idx != allele_ct; ++allele_idx) {
      double cur_freq = 0.0;
      if (cur_freqs) {
        last_freq -= cur_freqs[allele_idx - 1];
        cur_freq = (allele_idx + 1 == allele_ct)? last_freq : cur_freqs[allele_idx];
      }
      JoinAlt* cur_alt = &(alt_buf[alt_ct++]);
      cur_alt->freq = cur_freq;
      cur_alt->allele = cur_alleles[allele_idx];
      cur_alt->member_idx = member_idx;
      cur_alt->src_allele_idx = allele_idx;
      cur_alt->remap_idx = remap_idx++;
    }
  }
  qsort(alt_buf, alt_ct, sizeof(JoinAlt), JoinAltCmp);
  for (uint32_t alt_idx = 0; alt_idx != alt_ct; ++alt_idx) {
    write_alleles[alt_idx + 1] = alt_buf[alt_idx].allele;
    allele_remap[alt_buf[alt_idx].remap_idx] = alt_idx + 1;
  }
  return alt_ct + 1;
}

// Returns the value token with the given index in [start, end), or nullptr if
// there are too few.  A lone '.' stands for any number of missing values.
const char* NthInfoValue(const char* start, const char* end, uint32_t idx, const char** value_endp) {
  if ((end == &(start[1])) && (start[0] == '.')) {
    *value_endp = end;
    return start;
  }
  for (; idx; --idx) {
    start = S_CAST(const char*, memchr(start, ',', end - start));
    if (!start) {
      return nullptr;
    }
    ++start;
  }
  *value_endp = AdvToDelimOrEnd(start, end, ',');
  return start;
}

uint32_t InfoValueCt(const char* start, const char* end) {
  if ((end == &(start[1])) && (start[0] == '.')) {
    return UINT32_MAX;
  }
  uint32_t ct = 1;
  for (; start != end; ++start) {
    ct += (*start == ',');
  }
  return ct;
}

// A lone '.', or a list of '.'s for a key with a fixed value count.
uint32_t InfoValueIsMissing(const char* start, const char* end) {
  for (; start != end; start = &(start[2])) {
    if ((start[0] != '.') || ((&(start[1]) != end) && (start[1] != ','))) {
      return 0;
    }
    if (&(start[1]) == end) {
      break;
    }
  }
  return 1;
}

typedef struct JoinInfoValStruct {
  const char* start;
  const char* end;
  uint32_t stamp;
} JoinInfoVal;

PglErr WritePvarJoin(const char* outname, const uintptr_t* variant_include, const ChrInfo* cip, const uint32_t* variant_bps, const char* const* variant_ids, const uintptr_t* allele_idx_offsets, const char* const* allele_storage, const double* allele_freqs, const uintptr_t* qual_present, const float* quals, const uintptr_t* filter_present, const uintptr_t* filter_npass, const char* const* filter_storage, const uintptr_t* nonref_flags, const char* pvar_info_reload, const double* variant_cms, const uint32_t* contig_lens, const char* varid_template_str, const char* varid_multi_template_str, const char* varid_multi_nonsnp_template_str, const char* missing_varid_match, const char* const* info_keys, const uint32_t* info_keys_htable, uint32_t raw_variant_ct, uint32_t variant_ct, uint32_t max_allele_slen, uint32_t new_variant_id_max_allele_slen, uintptr_t xheader_blen, InfoFlags info_flags, uint32_t nonref_flags_storage, uint32_t max_filter_slen, uint32_t info_reload_slen, uint32_t info_key_ct, uint32_t info_keys_htable_size, MiscFlags misc_flags, MakePlink2Flags make_plink2_flags, PvarPsamFlags pvar_psam_flags, char output_missing_geno_char, MergeQualMode merge_qual_mode, MergeFilterMode merge_filter_mode, MergeInfoCmMode merge_info_mode, MergeInfoCmMode merge_cm_mode, uint32_t write_info, uint32_t write_info_pr, uint32_t thread_ct, char* xheader) {
  unsigned char* bigstack_mark = g_bigstack_base;
  char* cswritep = nullptr;
  uint32_t variant_uidx = 0;
  PglErr reterr = kPglRetSuccess;
  CompressStreamState css;
  TextStream pvar_reload_txs;
  PreinitCstream(&css);
  PreinitTextStream(&pvar_reload_txs);
  {
    // --merge-{qual,filter,info,cm}-mode apply to join groups the way they
    // apply to --pmerge[-list]; 'erase' removes the column.
    if (merge_info_mode == kMergeInfoCmModeErase) {
      pvar_info_reload = nullptr;
      write_info = 0;
      write_info_pr = 0;
    }
    const uint32_t max_chr_blen = GetMaxChrSlen(cip) + 1;
    // includes trailing tab
    char* chr_buf;
    if (unlikely(bigstack_alloc_c(max_chr_blen, &chr_buf))) {
      goto WritePvarJoin_ret_NOMEM;
    }
    const uint32_t new_variant_id_overflow_missing = (misc_flags / kfMiscNewVarIdOverflowMissing) & 1;
    if (!missing_varid_match) {
      missing_varid_match = &(g_one_char_strs[92]); // '.'
    }
    const uint32_t missing_varid_slen = strlen(missing_varid_match);
    uint32_t set_all_var_ids = 0;
    VaridTemplate* varid_templates[3];
    varid_templates[0] = nullptr;
    varid_templates[1] = nullptr;
    varid_templates[2] = nullptr;
    if (varid_template_str) {
      set_all_var_ids = !(misc_flags & kfMiscSetMissingVarIds);
      const char* template_strs[3];
      template_strs[0] = varid_template_str;
      template_strs[1] = varid_multi_template_str;
      template_strs[2] = varid_multi_nonsnp_template_str;
      const uint32_t overflow_substitute_blen = new_variant_id_overflow_missing? (missing_varid_slen + 1) : 0;
      for (uint32_t template_idx = 0; template_idx != 3; ++template_idx) {
        if (template_strs[template_idx]) {
          if (unlikely(BIGSTACK_ALLOC_X(VaridTemplate, 1, &(varid_templates[template_idx])))) {
            goto WritePvarJoin_ret_NOMEM;
          }
          VaridTemplateInit(template_strs[template_idx], missing_varid_match, chr_buf, new_variant_id_max_allele_slen, overflow_substitute_blen, varid_templates[template_idx]);
        }
      }
    }
    const uint32_t varid_join = (make_plink2_flags / kfMakePlink2VaridSemicolon) & 1;
    const uint32_t max_block_size = JoinMaxBlockSize(variant_include, cip, variant_bps, variant_ct);

    // A generated ID can hold two truncated alleles and exceed kMaxIdSlen;
    // leave room for it, so that it can be rejected after it's written.
    uint32_t max_id_slen = kMaxIdSlen;
    for (uint32_t template_idx = 0; template_idx != 3; ++template_idx) {
      if (varid_templates[template_idx]) {
        const uint32_t worst_case_id_slen = VaridWorstCaseSlen(varid_templates[template_idx], max_chr_blen - 1, MINV(max_allele_slen, new_variant_id_max_allele_slen));
        if (worst_case_id_slen > max_id_slen) {
          max_id_slen = worst_case_id_slen;
        }
      }
    }
    uintptr_t overflow_buf_size = kCompressStreamBlock + max_chr_blen + max_id_slen + 512 + 2 * S_CAST(uintptr_t, max_allele_slen) + S_CAST(uintptr_t, max_block_size) * (max_filter_slen + info_reload_slen + 2);
    if (overflow_buf_size < 2 * kCompressStreamBlock) {
      overflow_buf_size = 2 * kCompressStreamBlock;
    }
    const uint32_t output_zst = (pvar_psam_flags / kfPvarZs) & 1;
    reterr = InitCstreamAlloc(outname, 0, output_zst, thread_ct, overflow_buf_size, &css, &cswritep);
    if (unlikely(reterr)) {
      goto WritePvarJoin_ret_1;
    }

    const uint32_t raw_variant_ctl = BitCtToWordCt(raw_variant_ct);
    const uint32_t all_nonref = (nonref_flags_storage == 2);
    char* pvar_info_line_iter = nullptr;
    uint32_t write_filter = 0;
    if (pvar_psam_flags & kfPvarColFilter) {
      write_filter = 1;
    } else if ((pvar_psam_flags & kfPvarColMaybefilter) && filter_present) {
      write_filter = !IntersectionIsEmpty(variant_include, filter_present, raw_variant_ctl);
    }
    if (merge_filter_mode == kMergeFilterModeErase) {
      write_filter = 0;
    }
    uint32_t info_col_idx = 0;  // could save this during first load instead
    const uint32_t info_pr_flag_present = (info_flags / kfInfoPrFlagPresent) & 1;
    if (pvar_psam_flags & (kfPvarColXheader | kfPvarColVcfheader)) {
      reterr = PvarXheaderWrite(variant_include, cip, contig_lens, nullptr, xheader_blen, (pvar_psam_flags / kfPvarColVcfheader) & 1, write_filter, write_info, write_info_pr && (!info_pr_flag_present), xheader, &css, &cswritep);
      if (unlikely(reterr)) {
        goto WritePvarJoin_ret_1;
      }
    }
    if (cip->chrset_source) {
      AppendChrsetLine(cip, &cswritep);
    }
    cswritep = strcpya_k(cswritep, "#CHROM\tPOS\tID\tREF\tALT");
    uint32_t write_qual = 0;
    if (pvar_psam_flags & kfPvarColQual) {
      write_qual = 1;
    } else if ((pvar_psam_flags & kfPvarColMaybequal) && qual_present) {
      write_qual = !IntersectionIsEmpty(variant_include, qual_present, raw_variant_ctl);
    }
    if (merge_qual_mode == kMergeQualModeErase) {
      write_qual = 0;
    }
    if (write_qual) {
      cswritep = strcpya_k(cswritep, "\tQUAL");
    }
    if (write_filter) {
      cswritep = strcpya_k(cswritep, "\tFILTER");
    }
    uint32_t info_end_key_idx = UINT32_MAX;
    if (pvar_info_reload) {
      info_end_key_idx = IdHtableFindNoOverread("END", info_keys, info_keys_htable, strlen("END"), info_keys_htable_size);
    }
    if (write_info) {
      cswritep = strcpya_k(cswritep, "\tINFO");
    }
    uint32_t write_cm = 0;
    if (pvar_psam_flags & kfPvarColCm) {
      write_cm = 1;
    } else if ((pvar_psam_flags & kfPvarColMaybecm) && variant_cms) {
      if (raw_variant_ct == variant_ct) {
        // nonzero_cm_present check was performed
        write_cm = 1;
      } else {
        uintptr_t variant_uidx_base = 0;
        uintptr_t cur_bits = variant_include[0];
        for (uint32_t variant_idx = 0; variant_idx != variant_ct; ++variant_idx) {
          const uintptr_t cur_uidx = BitIter1(variant_include, &variant_uidx_base, &cur_bits);
          if (variant_cms[cur_uidx] != 0.0) {
            write_cm = 1;
            break;
          }
        }
      }
    }
    if (merge_cm_mode == kMergeInfoCmModeErase) {
      write_cm = 0;
    }
    if (write_cm) {
      cswritep = strcpya_k(cswritep, "\tCM");
    }
    AppendBinaryEoln(&cswritep);

    uint32_t* block_uidxs;
    uint32_t* rec_classes;
    uint32_t* rec_groups;
    uint32_t* group_reps;
    uint32_t* group_members;
    uint32_t* group_starts;
    JoinAlt* alt_buf;
    const char** write_alleles;
    AlleleCode* allele_remap;
    char* alt_token_buf;
    if (unlikely(bigstack_alloc_u32(max_block_size, &block_uidxs) ||
                 bigstack_alloc_u32(max_block_size, &rec_classes) ||
                 bigstack_alloc_u32(max_block_size, &rec_groups) ||
                 bigstack_alloc_u32(max_block_size, &group_reps) ||
                 bigstack_alloc_u32(max_block_size, &group_members) ||
                 bigstack_alloc_u32(max_block_size + 1, &group_starts) ||
                 BIGSTACK_ALLOC_X(JoinAlt, MAXV(max_block_size, kPglMaxAlleleCt), &alt_buf) ||
                 bigstack_alloc_kcp(kPglMaxAlleleCt, &write_alleles) ||
                 bigstack_alloc_ac(2 * max_block_size + kPglMaxAlleleCt, &allele_remap) ||
                 bigstack_alloc_c(kPglMaxAlleleCt * (max_allele_slen + 1), &alt_token_buf))) {
      goto WritePvarJoin_ret_NOMEM;
    }
    // Filter tokens of the current group.
    char* filter_buf = nullptr;
    const char** filter_tokens = nullptr;
    if (write_filter && filter_npass) {
      if (unlikely(bigstack_alloc_c(max_block_size * S_CAST(uintptr_t, max_filter_slen + 1), &filter_buf) ||
                   bigstack_alloc_kcp(max_block_size * S_CAST(uintptr_t, max_filter_slen / 2 + 1), &filter_tokens))) {
        goto WritePvarJoin_ret_NOMEM;
      }
    }
    // INFO of every variant in a block with 2+ variants, since join groups
    // can interleave.
    char* info_buf = nullptr;
    char** rec_infos = nullptr;
    JoinInfoVal* info_vals = nullptr;
    uint32_t* info_key_stamps = nullptr;
    uint32_t* info_key_order = nullptr;
    if (pvar_info_reload && (max_block_size > 1)) {
      if (unlikely(bigstack_alloc_c(max_block_size * S_CAST(uintptr_t, info_reload_slen + 1), &info_buf) ||
                   bigstack_alloc_cp(max_block_size, &rec_infos) ||
                   BIGSTACK_ALLOC_X(JoinInfoVal, max_block_size * S_CAST(uintptr_t, info_key_ct), &info_vals) ||
                   bigstack_calloc_u32(info_key_ct, &info_key_stamps) ||
                   bigstack_alloc_u32(info_key_ct, &info_key_order))) {
        goto WritePvarJoin_ret_NOMEM;
      }
      for (uintptr_t ulii = 0; ulii != max_block_size * S_CAST(uintptr_t, info_key_ct); ++ulii) {
        info_vals[ulii].stamp = 0;
      }
    }
    if (pvar_info_reload) {
      // This claims the rest of the workspace.
      reterr = PvarInfoOpenAndReloadHeader(pvar_info_reload, 1 + (thread_ct > 1), &pvar_reload_txs, &pvar_info_line_iter, &info_col_idx);
      if (unlikely(reterr)) {
        goto WritePvarJoin_ret_TSTREAM_FAIL;
      }
    }
    uint32_t info_stamp = 0;
    uint32_t info_mismatch_ct = 0;
    uint32_t max_allele_overflow_slen = 0;
    uint32_t trs_variant_uidx = 0;
    uint32_t chr_fo_idx = UINT32_MAX;
    uint32_t chr_buf_blen = 0;
    uint32_t pct = 0;
    uint32_t next_print_variant_idx = (variant_ct + 99) / 100;
    JoinBlockIter jbi;
    JoinBlockIterInit(variant_include, cip, variant_bps, variant_ct, &jbi);
    fputs("0%", stdout);
    fflush(stdout);
    while (1) {
      // Index of the block's first variant; jbi.variant_idx is past the block
      // after JoinNextBlock(), and would print '100%' on the last one.
      const uint32_t block_start_variant_idx = jbi.variant_idx;
      const uint32_t block_size = JoinNextBlock(&jbi, block_uidxs);
      if (!block_size) {
        break;
      }
      if (block_start_variant_idx >= next_print_variant_idx) {
        if (pct > 10) {
          putc_unlocked('\b', stdout);
        }
        pct = (block_start_variant_idx * 100LLU) / variant_ct;
        printf("\b\b%u%%", pct++);
        fflush(stdout);
        next_print_variant_idx = (pct * S_CAST(uint64_t, variant_ct) + 99) / 100;
      }
      if (jbi.chr_fo_idx != chr_fo_idx) {
        chr_fo_idx = jbi.chr_fo_idx;
        char* chr_name_end = chrtoa(cip, cip->chr_file_order[chr_fo_idx], chr_buf);
        *chr_name_end = '\t';
        const uint32_t chr_slen = chr_name_end - chr_buf;
        chr_buf_blen = 1 + chr_slen;
        for (uint32_t template_idx = 0; template_idx != 3; ++template_idx) {
          VaridTemplate* cur_templatep = varid_templates[template_idx];
          if (cur_templatep) {
            const int32_t chr_slen_delta = chr_slen - cur_templatep->chr_slen;
            cur_templatep->chr_slen = chr_slen;
            cur_templatep->base_len += chr_slen_delta;
          }
        }
      }
      const uint32_t cur_bp = variant_bps[block_uidxs[0]];
      uint32_t group_ct = 1;
      group_members[0] = 0;
      group_starts[0] = 0;
      group_starts[1] = 1;
      if (block_size > 1) {
        group_ct = JoinGroupBlock(block_uidxs, allele_idx_offsets, allele_storage, make_plink2_flags & kfMakePlink2MMask, block_size, rec_classes, rec_groups, group_reps, group_members, group_starts);
        if (info_buf) {
          char* info_buf_iter = info_buf;
          for (uint32_t rec_idx = 0; rec_idx != block_size; ++rec_idx) {
            reterr = PvarInfoReload(info_col_idx, block_uidxs[rec_idx], &pvar_reload_txs, &pvar_info_line_iter, &trs_variant_uidx);
            if (unlikely(reterr)) {
              goto WritePvarJoin_ret_TSTREAM_FAIL;
            }
            const char* info_token_end = CurTokenEnd(pvar_info_line_iter);
            rec_infos[rec_idx] = info_buf_iter;
            info_buf_iter = memcpyax(info_buf_iter, pvar_info_line_iter, info_token_end - pvar_info_line_iter, '\0');
          }
        }
      }
      for (uint32_t group_idx = 0; group_idx != group_ct; ++group_idx) {
        const uint32_t* members = &(group_members[group_starts[group_idx]]);
        const uint32_t member_ct = group_starts[group_idx + 1] - group_starts[group_idx];
        cswritep = memcpya(cswritep, chr_buf, chr_buf_blen);
        cswritep = u32toa_x(cur_bp, '\t', cswritep);
        if (member_ct == 1) {
          // Written unchanged.
          variant_uidx = block_uidxs[members[0]];
          cswritep = strcpyax(cswritep, variant_ids[variant_uidx], '\t');
          uint32_t allele_ct;
          const char* const* cur_alleles = GetVariantAlleles(allele_idx_offsets, allele_storage, variant_uidx, &allele_ct);
          for (uint32_t allele_idx = 0; allele_idx != allele_ct; ++allele_idx) {
            const char* cur_allele = cur_alleles[allele_idx];
            if (allele_idx > 1) {
              *cswritep++ = ',';
            }
            if (!strequal_k_unsafe(cur_allele, ".")) {
              cswritep = strcpya(cswritep, cur_allele);
            } else {
              *cswritep++ = output_missing_geno_char;
            }
            if (!allele_idx) {
              *cswritep++ = '\t';
            }
            if (unlikely(Cswrite(&css, &cswritep))) {
              goto WritePvarJoin_ret_WRITE_FAIL;
            }
          }
          if (write_qual) {
            *cswritep++ = '\t';
            if ((!qual_present) || (!IsSet(qual_present, variant_uidx))) {
              *cswritep++ = '.';
            } else {
              cswritep = ftoa_g(quals[variant_uidx], cswritep);
            }
          }
          if (write_filter) {
            *cswritep++ = '\t';
            if ((!filter_present) || (!IsSet(filter_present, variant_uidx))) {
              *cswritep++ = '.';
            } else if (!IsSet(filter_npass, variant_uidx)) {
              cswritep = strcpya_k(cswritep, "PASS");
            } else {
              cswritep = strcpya(cswritep, filter_storage[variant_uidx]);
            }
          }
          if (write_info) {
            *cswritep++ = '\t';
            const uint32_t is_pr = all_nonref || (nonref_flags && IsSet(nonref_flags, variant_uidx));
            if (pvar_info_line_iter) {
              if (block_size > 1) {
                PvarInfoWrite(info_pr_flag_present, is_pr, rec_infos[members[0]], &cswritep);
              } else {
                reterr = PvarInfoReloadAndWrite(info_pr_flag_present, info_col_idx, variant_uidx, is_pr, &pvar_reload_txs, &pvar_info_line_iter, &cswritep, &trs_variant_uidx);
                if (unlikely(reterr)) {
                  goto WritePvarJoin_ret_TSTREAM_FAIL;
                }
              }
            } else if (is_pr) {
              cswritep = strcpya_k(cswritep, "PR");
            } else {
              *cswritep++ = '.';
            }
          }
          if (write_cm) {
            *cswritep++ = '\t';
            if (!variant_cms) {
              *cswritep++ = '0';
            } else {
              cswritep = dtoa_g_p8(variant_cms[variant_uidx], cswritep);
            }
          }
          AppendBinaryEoln(&cswritep);
          continue;
        }
        variant_uidx = block_uidxs[members[0]];
        const uint32_t write_allele_ct = JoinGroupAlleles(block_uidxs, members, allele_idx_offsets, allele_storage, allele_freqs, member_ct, alt_buf, write_alleles, allele_remap);
        const char* ref_allele = write_alleles[0];
        const uint32_t ref_allele_slen = strlen(ref_allele);
        char* alt_token_end = alt_token_buf;
        for (uint32_t allele_idx = 1; allele_idx != write_allele_ct; ++allele_idx) {
          if (allele_idx > 1) {
            *alt_token_end++ = ',';
          }
          alt_token_end = strcpya(alt_token_end, write_alleles[allele_idx]);
        }
        *alt_token_end = '\0';

        // ID
        const char* shared_id = variant_ids[variant_uidx];
        for (uint32_t member_idx = 1; member_idx != member_ct; ++member_idx) {
          if (strcmp(shared_id, variant_ids[block_uidxs[members[member_idx]]])) {
            shared_id = nullptr;
            break;
          }
        }
        if (shared_id && strequal_overread(shared_id, missing_varid_match)) {
          shared_id = nullptr;
        }
        uint32_t id_written = 0;
        if ((!set_all_var_ids) && shared_id) {
          cswritep = strcpya(cswritep, shared_id);
          id_written = 1;
        } else if ((!set_all_var_ids) && varid_join && (write_allele_ct > 2)) {
          // Each member ID must be nonmissing, with one ';'-separated token
          // per ALT allele.
          uintptr_t id_blen = 0;
          for (uint32_t member_idx = 0; member_idx != member_ct; ++member_idx) {
            const uint32_t cur_uidx = block_uidxs[members[member_idx]];
            const char* cur_id = variant_ids[cur_uidx];
            uint32_t allele_ct;
            GetVariantAlleles(allele_idx_offsets, allele_storage, cur_uidx, &allele_ct);
            if (strequal_overread(cur_id, missing_varid_match) || (!VaridSplitOk(cur_id, allele_ct))) {
              id_blen = 0;
              break;
            }
            id_blen += strlen(cur_id) + 1;
          }
          if (id_blen && (id_blen <= kMaxIdSlen + 1)) {
            for (uint32_t alt_idx = 0; alt_idx != write_allele_ct - 1; ++alt_idx) {
              const JoinAlt* cur_alt = &(alt_buf[alt_idx]);
              const char* token_start = variant_ids[block_uidxs[members[cur_alt->member_idx]]];
              for (uint32_t uii = 1; uii != cur_alt->src_allele_idx; ++uii) {
                token_start = &(strchr(token_start, ';')[1]);
              }
              const char* token_end = Strchrnul(token_start, ';');
              if (alt_idx) {
                *cswritep++ = ';';
              }
              cswritep = memcpya(cswritep, token_start, token_end - token_start);
            }
            id_written = 1;
          }
        }
        if (!id_written) {
          if (varid_templates[0]) {
            const VaridTemplate* cur_varid_templatep = varid_templates[0];
            const uint32_t extra_alt_ct = write_allele_ct - 2;
            const uint32_t alt_token_slen = alt_token_end - alt_token_buf;
            if (extra_alt_ct && (varid_templates[1] || varid_templates[2])) {
              if (varid_templates[1]) {
                cur_varid_templatep = varid_templates[1];
              }
              if (varid_templates[2] && ((ref_allele_slen > 1) || (alt_token_slen != 2 * extra_alt_ct + 1))) {
                cur_varid_templatep = varid_templates[2];
              }
            }
            char* id_start = cswritep;
            cswritep = VaridTemplateWrite(cur_varid_templatep, ref_allele, alt_token_buf, cur_bp, ref_allele_slen, extra_alt_ct, alt_token_slen, &max_allele_overflow_slen, cswritep);
            if (unlikely(S_CAST(uintptr_t, cswritep - id_start) > kMaxIdSlen)) {
              goto WritePvarJoin_ret_ID_TOO_LONG;
            }
          } else {
            cswritep = memcpya(cswritep, missing_varid_match, missing_varid_slen);
          }
        }
        *cswritep++ = '\t';

        // REF, ALT
        cswritep = memcpyax(cswritep, ref_allele, ref_allele_slen, '\t');
        for (uint32_t allele_idx = 1; allele_idx != write_allele_ct; ++allele_idx) {
          if (allele_idx > 1) {
            *cswritep++ = ',';
          }
          const char* cur_allele = write_alleles[allele_idx];
          if (!strequal_k_unsafe(cur_allele, ".")) {
            cswritep = strcpya(cswritep, cur_allele);
          } else {
            *cswritep++ = output_missing_geno_char;
          }
          if (unlikely(Cswrite(&css, &cswritep))) {
            goto WritePvarJoin_ret_WRITE_FAIL;
          }
        }

        // QUAL, following --merge-qual-mode.
        if (write_qual) {
          *cswritep++ = '\t';
          float cur_qual = 0.0;
          uint32_t qual_found = 0;
          if (qual_present) {
            if (merge_qual_mode == kMergeQualModeFirst) {
              qual_found = IsSet(qual_present, variant_uidx);
              cur_qual = quals[variant_uidx];
            } else {
              uint32_t nm_qual_ct = 0;
              for (uint32_t member_idx = 0; member_idx != member_ct; ++member_idx) {
                const uint32_t cur_uidx = block_uidxs[members[member_idx]];
                if (!IsSet(qual_present, cur_uidx)) {
                  continue;
                }
                const float member_qual = quals[cur_uidx];
                if (!nm_qual_ct) {
                  cur_qual = member_qual;
                  if (merge_qual_mode == kMergeQualModeNmFirst) {
                    nm_qual_ct = 1;
                    break;
                  }
                } else if (merge_qual_mode == kMergeQualModeMin) {
                  if (member_qual < cur_qual) {
                    cur_qual = member_qual;
                  }
                } else if (member_qual != cur_qual) {
                  // 'nm-match' conflict
                  nm_qual_ct = 0;
                  break;
                }
                ++nm_qual_ct;
              }
              // 'min' requires every value to be present.
              qual_found = nm_qual_ct && ((merge_qual_mode != kMergeQualModeMin) || (nm_qual_ct == member_ct));
            }
          }
          if (qual_found) {
            cswritep = ftoa_g(cur_qual, cswritep);
          } else {
            *cswritep++ = '.';
          }
        }

        // FILTER, following --merge-filter-mode.  'np-union' writes the
        // natural-sorted union of the non-PASS values, or PASS if there are
        // none, unless every value was missing.  'nm-match' compares values
        // as sets of tokens, with PASS a value of its own.
        if (write_filter) {
          *cswritep++ = '\t';
          uint32_t filter_found = 0;
          uint32_t filter_token_ct = 0;
          if (filter_present) {
            char* filter_buf_iter = filter_buf;
            uint32_t nm_member_ct = 0;
            uint32_t pass_found = 0;
            for (uint32_t member_idx = 0; member_idx != member_ct; ++member_idx) {
              const uint32_t cur_uidx = block_uidxs[members[member_idx]];
              if (!IsSet(filter_present, cur_uidx)) {
                if (merge_filter_mode == kMergeFilterModeFirst) {
                  break;
                }
                continue;
              }
              filter_found = 1;
              ++nm_member_ct;
              if (!IsSet(filter_npass, cur_uidx)) {
                pass_found = 1;
                if ((merge_filter_mode == kMergeFilterModeFirst) || (merge_filter_mode == kMergeFilterModeNmFirst)) {
                  break;
                }
                continue;
              }
              if ((merge_filter_mode == kMergeFilterModeNmMatch) && (nm_member_ct > 1)) {
                // Compare the token set with the first nonmissing value's.
                uint32_t cur_token_ct = 0;
                const char* token_start = filter_storage[cur_uidx];
                while (1) {
                  const char* token_end = Strchrnul(token_start, ';');
                  const uint32_t token_slen = token_end - token_start;
                  uint32_t token_idx = 0;
                  for (; token_idx != filter_token_ct; ++token_idx) {
                    if (strequal_unsafe(filter_tokens[token_idx], token_start, token_slen)) {
                      break;
                    }
                  }
                  if (token_idx == filter_token_ct) {
                    cur_token_ct = UINT32_MAX;
                    break;
                  }
                  ++cur_token_ct;
                  if (!(*token_end)) {
                    break;
                  }
                  token_start = &(token_end[1]);
                }
                if (cur_token_ct != filter_token_ct) {
                  filter_found = 0;
                  break;
                }
                continue;
              }
              const char* token_start = filter_storage[cur_uidx];
              while (1) {
                const char* token_end = Strchrnul(token_start, ';');
                const uint32_t token_slen = token_end - token_start;
                uint32_t token_idx = 0;
                for (; token_idx != filter_token_ct; ++token_idx) {
                  if (strequal_unsafe(filter_tokens[token_idx], token_start, token_slen)) {
                    break;
                  }
                }
                if (token_idx == filter_token_ct) {
                  filter_tokens[filter_token_ct++] = filter_buf_iter;
                  filter_buf_iter = memcpyax(filter_buf_iter, token_start, token_slen, '\0');
                }
                if (!(*token_end)) {
                  break;
                }
                token_start = &(token_end[1]);
              }
              if ((merge_filter_mode == kMergeFilterModeFirst) || (merge_filter_mode == kMergeFilterModeNmFirst)) {
                break;
              }
            }
            if ((merge_filter_mode == kMergeFilterModeNmMatch) && pass_found && filter_token_ct) {
              filter_found = 0;
            }
          }
          if (!filter_found) {
            *cswritep++ = '.';
          } else if (!filter_token_ct) {
            cswritep = strcpya_k(cswritep, "PASS");
          } else {
            qsort(filter_tokens, filter_token_ct, sizeof(intptr_t), strcmp_natural_deref);
            for (uint32_t token_idx = 0; token_idx != filter_token_ct; ++token_idx) {
              if (token_idx) {
                *cswritep++ = ';';
              }
              cswritep = strcpya(cswritep, filter_tokens[token_idx]);
            }
          }
        }

        if (write_info) {
          *cswritep++ = '\t';
          // As with --pmerge, INFO/PR is only set when every member's REF
          // allele is provisional.
          uint32_t is_pr = all_nonref;
          if (nonref_flags) {
            is_pr = 1;
            for (uint32_t member_idx = 0; member_idx != member_ct; ++member_idx) {
              if (!IsSet(nonref_flags, block_uidxs[members[member_idx]])) {
                is_pr = 0;
                break;
              }
            }
          }
          uint32_t cur_key_ct = 0;
          if (pvar_info_line_iter) {
            // Index each member's INFO values by key.
            ++info_stamp;
            for (uint32_t member_idx = 0; member_idx != member_ct; ++member_idx) {
              char* info_iter = rec_infos[members[member_idx]];
              const char* info_end = CurTokenEnd(info_iter);
              if ((info_end == &(info_iter[1])) && (info_iter[0] == '.')) {
                continue;
              }
              JoinInfoVal* cur_info_vals = &(info_vals[member_idx * S_CAST(uintptr_t, info_key_ct)]);
              const char* cur_variant_id = variant_ids[block_uidxs[members[member_idx]]];
              while (1) {
                const char* subtoken_end = AdvToDelimOrEnd(info_iter, info_end, ';');
                const char* key_end = AdvToDelimOrEnd(info_iter, subtoken_end, '=');
                const uint32_t key_slen = key_end - info_iter;
                const uint32_t kidx = IdHtableFindNnt(info_iter, info_keys, info_keys_htable, key_slen, info_keys_htable_size);
                if (unlikely(kidx == UINT32_MAX)) {
                  if (key_slen <= 77) {
                    char* err_write_iter = strcpya_k(g_logbuf, "Error: INFO key '");
                    err_write_iter = memcpya(err_write_iter, info_iter, key_slen);
                    err_write_iter = strcpya_k(err_write_iter, "' for variant ID '");
                    err_write_iter = strcpya(err_write_iter, cur_variant_id);
                    strcpy_k(err_write_iter, "' missing from header.\n");
                  } else {
                    snprintf(g_logbuf, kLogbufSize, "Error: INFO key for variant ID '%s' missing from header.\n", cur_variant_id);
                  }
                  goto WritePvarJoin_ret_MALFORMED_INPUT_WW;
                }
                const int32_t knum = const_container_of(info_keys[kidx], InfoVtype, key)->num;
                if (knum != kInfoVtypeSkip) {
                  if (key_end == subtoken_end) {
                    if (unlikely(knum)) {
                      snprintf(g_logbuf, kLogbufSize, "Error: INFO key '%s' for variant ID '%s' does not have an accompanying value.\n", info_keys[kidx], cur_variant_id);
                      goto WritePvarJoin_ret_MALFORMED_INPUT_WW;
                    }
                  } else if (unlikely(!knum)) {
                    snprintf(g_logbuf, kLogbufSize, "Error: INFO key '%s' for variant ID '%s' has an accompanying value, despite being of type Flag.\n", info_keys[kidx], cur_variant_id);
                    goto WritePvarJoin_ret_MALFORMED_INPUT_WW;
                  }
                  if (info_key_stamps[kidx] != info_stamp) {
                    info_key_stamps[kidx] = info_stamp;
                    info_key_order[cur_key_ct++] = kidx;
                  }
                  JoinInfoVal* cur_val = &(cur_info_vals[kidx]);
                  cur_val->stamp = info_stamp;
                  cur_val->start = (key_end == subtoken_end)? key_end : &(key_end[1]);
                  cur_val->end = subtoken_end;
                }
                if (subtoken_end == info_end) {
                  break;
                }
                info_iter = K_CAST(char*, &(subtoken_end[1]));
              }
            }
            for (uint32_t key_pos = 0; key_pos != cur_key_ct; ++key_pos) {
              // Flush before, not after, each key: the trailing ';' is
              // removed below, so it must still be in the buffer then.
              if (unlikely(Cswrite(&css, &cswritep))) {
                goto WritePvarJoin_ret_WRITE_FAIL;
              }
              const uint32_t kidx = info_key_order[key_pos];
              const char* cur_key_str = info_keys[kidx];
              const int32_t knum = const_container_of(cur_key_str, InfoVtype, key)->num;
              cswritep = strcpya(cswritep, cur_key_str);
              if (!knum) {
                // Flag: set iff any member has it.
                *cswritep++ = ';';
                continue;
              }
              *cswritep++ = '=';
              if (!IsInfoVtypeARSkip(knum)) {
                // Follow --merge-info-mode.  'first' keeps the value of the
                // first member which has the key, 'nm-first' keeps the first
                // nonmissing value, and 'nm-match' keeps the nonmissing value
                // iff the members agree on it.  INFO/END values must always
                // agree.
                const MergeInfoCmMode key_mode = (kidx == info_end_key_idx)? kMergeInfoCmModeNmMatch : merge_info_mode;
                const JoinInfoVal* first_val = nullptr;
                uint32_t mismatch = 0;
                for (uint32_t member_idx = 0; member_idx != member_ct; ++member_idx) {
                  const JoinInfoVal* cur_val = &(info_vals[member_idx * S_CAST(uintptr_t, info_key_ct) + kidx]);
                  if (cur_val->stamp != info_stamp) {
                    continue;
                  }
                  if (key_mode == kMergeInfoCmModeFirst) {
                    first_val = cur_val;
                    break;
                  }
                  if (InfoValueIsMissing(cur_val->start, cur_val->end)) {
                    continue;
                  }
                  if (!first_val) {
                    first_val = cur_val;
                    if (key_mode == kMergeInfoCmModeNmFirst) {
                      break;
                    }
                  } else if (((cur_val->end - cur_val->start) != (first_val->end - first_val->start)) || (!memequal(cur_val->start, first_val->start, cur_val->end - cur_val->start))) {
                    mismatch = 1;
                    break;
                  }
                }
                if (!first_val) {
                  // Every value is missing.
                  *cswritep++ = '.';
                } else if (!mismatch) {
                  cswritep = memcpya(cswritep, first_val->start, first_val->end - first_val->start);
                } else {
                  if (unlikely(kidx == info_end_key_idx)) {
                    snprintf(g_logbuf, kLogbufSize, "Error: Variants at the position of '%s' can't be joined, since their INFO/END values differ.\n", variant_ids[variant_uidx]);
                    goto WritePvarJoin_ret_INCONSISTENT_INPUT_WW;
                  }
                  *cswritep++ = '.';
                  ++info_mismatch_ct;
                }
              } else {
                // Number=A or Number=R.
                for (uint32_t member_idx = 0; member_idx != member_ct; ++member_idx) {
                  const JoinInfoVal* cur_val = &(info_vals[member_idx * S_CAST(uintptr_t, info_key_ct) + kidx]);
                  if (cur_val->stamp != info_stamp) {
                    continue;
                  }
                  const uint32_t value_ct = InfoValueCt(cur_val->start, cur_val->end);
                  uint32_t allele_ct;
                  GetVariantAlleles(allele_idx_offsets, allele_storage, block_uidxs[members[member_idx]], &allele_ct);
                  if (unlikely((value_ct != UINT32_MAX) && (value_ct != allele_ct - (knum == kInfoVtypeA)))) {
                    snprintf(g_logbuf, kLogbufSize, "Error: Wrong number of values for INFO key '%s', variant ID '%s'.\n", cur_key_str, variant_ids[block_uidxs[members[member_idx]]]);
                    goto WritePvarJoin_ret_MALFORMED_INPUT_WW;
                  }
                }
                const uint32_t aidx_start = knum - kInfoVtypeR;
                if (!aidx_start) {
                  // REF value: the only one which can come from more than one
                  // member.  Follow --merge-info-mode, as above.
                  const char* ref_val_start = nullptr;
                  const char* ref_val_end = nullptr;
                  uint32_t mismatch = 0;
                  for (uint32_t member_idx = 0; member_idx != member_ct; ++member_idx) {
                    const JoinInfoVal* cur_val = &(info_vals[member_idx * S_CAST(uintptr_t, info_key_ct) + kidx]);
                    if (cur_val->stamp != info_stamp) {
                      continue;
                    }
                    const char* cur_end;
                    const char* cur_start = NthInfoValue(cur_val->start, cur_val->end, 0, &cur_end);
                    if (merge_info_mode == kMergeInfoCmModeFirst) {
                      ref_val_start = cur_start;
                      ref_val_end = cur_end;
                      break;
                    }
                    if ((cur_end == &(cur_start[1])) && (cur_start[0] == '.')) {
                      continue;
                    }
                    if (!ref_val_start) {
                      ref_val_start = cur_start;
                      ref_val_end = cur_end;
                      if (merge_info_mode == kMergeInfoCmModeNmFirst) {
                        break;
                      }
                    } else if (((cur_end - cur_start) != (ref_val_end - ref_val_start)) || (!memequal(cur_start, ref_val_start, cur_end - cur_start))) {
                      mismatch = 1;
                      break;
                    }
                  }
                  if (!ref_val_start) {
                    *cswritep++ = '.';
                  } else if (!mismatch) {
                    cswritep = memcpya(cswritep, ref_val_start, ref_val_end - ref_val_start);
                  } else {
                    *cswritep++ = '.';
                    ++info_mismatch_ct;
                  }
                  *cswritep++ = ',';
                }
                for (uint32_t alt_idx = 0; alt_idx != write_allele_ct - 1; ++alt_idx) {
                  const JoinAlt* cur_alt = &(alt_buf[alt_idx]);
                  const JoinInfoVal* cur_val = &(info_vals[cur_alt->member_idx * S_CAST(uintptr_t, info_key_ct) + kidx]);
                  if (cur_val->stamp != info_stamp) {
                    *cswritep++ = '.';
                  } else {
                    const char* cur_end;
                    const char* cur_start = NthInfoValue(cur_val->start, cur_val->end, cur_alt->src_allele_idx - aidx_start, &cur_end);
                    cswritep = memcpya(cswritep, cur_start, cur_end - cur_start);
                  }
                  *cswritep++ = ',';
                }
                --cswritep;
              }
              *cswritep++ = ';';
            }
          }
          if (!cur_key_ct) {
            if (is_pr) {
              cswritep = strcpya_k(cswritep, "PR");
            } else {
              *cswritep++ = '.';
            }
          } else if (is_pr) {
            cswritep = strcpya_k(cswritep, "PR");
          } else {
            --cswritep;
          }
        }

        // CM, following --merge-cm-mode, with 0 treated as missing.
        if (write_cm) {
          *cswritep++ = '\t';
          double cur_cm = 0.0;
          if (variant_cms) {
            if (merge_cm_mode == kMergeInfoCmModeFirst) {
              cur_cm = variant_cms[variant_uidx];
            } else {
              for (uint32_t member_idx = 0; member_idx != member_ct; ++member_idx) {
                const double member_cm = variant_cms[block_uidxs[members[member_idx]]];
                if (member_cm == 0.0) {
                  continue;
                }
                if (cur_cm == 0.0) {
                  cur_cm = member_cm;
                  if (merge_cm_mode == kMergeInfoCmModeNmFirst) {
                    break;
                  }
                } else if (member_cm != cur_cm) {
                  // 'nm-match' conflict
                  cur_cm = 0.0;
                  break;
                }
              }
            }
          }
          if (cur_cm == 0.0) {
            *cswritep++ = '0';
          } else {
            cswritep = dtoa_g_p8(cur_cm, cswritep);
          }
        }
        AppendBinaryEoln(&cswritep);
        if (unlikely(Cswrite(&css, &cswritep))) {
          goto WritePvarJoin_ret_WRITE_FAIL;
        }
      }
      if (unlikely(Cswrite(&css, &cswritep))) {
        goto WritePvarJoin_ret_WRITE_FAIL;
      }
    }
    if (unlikely(CswriteCloseNull(&css, cswritep))) {
      goto WritePvarJoin_ret_WRITE_FAIL;
    }
    if (pct > 10) {
      putc_unlocked('\b', stdout);
    }
    fputs("\b\b", stdout);
    if (unlikely(max_allele_overflow_slen && (!(misc_flags & (kfMiscNewVarIdOverflowMissing | kfMiscNewVarIdOverflowTruncate))))) {
      logputs("\n");
      logerrprintf("Error: Allele code(s) too long for --set-%s-var-ids.\n", (misc_flags & kfMiscSetMissingVarIds)? "missing" : "all");
      if (max_allele_overflow_slen < kMaxIdSlen / 2) {
        logerrprintfww("The longest observed allele code in this dataset has length %u. If you're fine with the corresponding ID length, rerun with \"--new-id-max-allele-len %u\" added to your command line.\n", max_allele_overflow_slen, max_allele_overflow_slen);
      } else {
        logerrprintfww("The longest observed allele code in this dataset has length %u. We recommend deciding on a length-limit, and then adding \"--new-id-max-allele-len <limit> missing\" to your command line to cause variants with longer allele codes to be assigned '.' IDs. (You can then process just those variants with another script, if necessary.)\n", max_allele_overflow_slen);
      }
      goto WritePvarJoin_ret_INCONSISTENT_INPUT;
    }
    if (info_mismatch_ct) {
      logputs("\n");
      logerrprintfww("Warning: %u INFO value%s set to '.' during variant-join, since the variants being joined disagreed.\n", info_mismatch_ct, (info_mismatch_ct == 1)? " was" : "s were");
    }
  }
  while (0) {
  WritePvarJoin_ret_NOMEM:
    reterr = kPglRetNomem;
    break;
  WritePvarJoin_ret_TSTREAM_FAIL:
    TextStreamErrPrint(pvar_info_reload, &pvar_reload_txs);
    break;
  WritePvarJoin_ret_WRITE_FAIL:
    reterr = kPglRetWriteFail;
    break;
  WritePvarJoin_ret_MALFORMED_INPUT_WW:
    logputs("\n");
    WordWrapB(0);
    logerrputsb();
    reterr = kPglRetMalformedInput;
    break;
  WritePvarJoin_ret_ID_TOO_LONG:
    logputs("\n");
    logerrprintfww("Error: --set-%s-var-ids generated a variant ID longer than " MAX_ID_SLEN_STR " characters while joining multiallelic variants. Use a smaller --new-id-max-allele-len limit.\n", (misc_flags & kfMiscSetMissingVarIds)? "missing" : "all");
    reterr = kPglRetInconsistentInput;
    break;
  WritePvarJoin_ret_INCONSISTENT_INPUT_WW:
    logputs("\n");
    WordWrapB(0);
    logerrputsb();
  WritePvarJoin_ret_INCONSISTENT_INPUT:
    reterr = kPglRetInconsistentInput;
    break;
  }
 WritePvarJoin_ret_1:
  CswriteCloseCond(&css, cswritep);
  CleanupTextStream2(pvar_info_reload, &pvar_reload_txs, &reterr);
  BigstackReset(bigstack_mark);
  return reterr;
}

void FillAllelePermuteSubset(const AlleleCode* allele_permute, const uintptr_t* variant_include, const uintptr_t* allele_idx_offsets, const uintptr_t* write_allele_idx_offsets, const uint32_t* new_variant_idx_to_old, uint32_t variant_ct, AlleleCode* write_allele_permute) {
  if (!new_variant_idx_to_old) {
    uintptr_t variant_uidx_base = 0;
    uintptr_t cur_bits = variant_include[0];
    if (!allele_idx_offsets) {
      for (uint32_t variant_idx = 0; variant_idx != variant_ct; ++variant_idx) {
        const uintptr_t variant_uidx = BitIter1(variant_include, &variant_uidx_base, &cur_bits);
        memcpy(&(write_allele_permute[variant_idx * 2]), &(allele_permute[variant_uidx * 2]), 2 * sizeof(AlleleCode));
      }
      return;
    }
    AlleleCode* write_allele_permute_iter = write_allele_permute;
    uint32_t write_allele_ct = 2;
    for (uint32_t variant_idx = 0; variant_idx != variant_ct; ++variant_idx) {
      const uintptr_t variant_uidx = BitIter1(variant_include, &variant_uidx_base, &cur_bits);
      const uintptr_t allele_idx_offset_base = allele_idx_offsets[variant_uidx];
      if (write_allele_idx_offsets) {
        write_allele_ct = write_allele_idx_offsets[variant_idx + 1] - write_allele_idx_offsets[variant_idx];
      }
      memcpy(write_allele_permute_iter, &(allele_permute[allele_idx_offset_base]), write_allele_ct * sizeof(AlleleCode));
      write_allele_permute_iter = &(write_allele_permute_iter[write_allele_ct]);
    }
    return;
  }
  if (!allele_idx_offsets) {
    for (uint32_t variant_idx = 0; variant_idx != variant_ct; ++variant_idx) {
      const uintptr_t variant_uidx = new_variant_idx_to_old[variant_idx];
      memcpy(&(write_allele_permute[variant_idx * 2]), &(allele_permute[variant_uidx * 2]), 2 * sizeof(AlleleCode));
    }
    return;
  }
  AlleleCode* write_allele_permute_iter = write_allele_permute;
  uint32_t write_allele_ct = 2;
  for (uint32_t variant_idx = 0; variant_idx != variant_ct; ++variant_idx) {
    const uintptr_t variant_uidx = new_variant_idx_to_old[variant_idx];
    const uintptr_t allele_idx_offset_base = allele_idx_offsets[variant_uidx];
    if (write_allele_idx_offsets) {
      write_allele_ct = write_allele_idx_offsets[variant_idx + 1] - write_allele_idx_offsets[variant_idx];
    }
    memcpy(write_allele_permute_iter, &(allele_permute[allele_idx_offset_base]), write_allele_ct * sizeof(AlleleCode));
    write_allele_permute_iter = &(write_allele_permute_iter[write_allele_ct]);
  }
}

// Returned arrays are allocated at end of bigstack.
// possible todo: use more compact representation.  PLINK 1.9's setdefs are one
// possibility, there are others.
PglErr ZeroClusterInit(const uintptr_t* sample_include, const uint32_t* new_sample_idx_to_old, const PhenoCol* pheno_cols, const char* pheno_names, const uintptr_t* variant_include, const uint32_t* new_variant_idx_to_old, const char* const* variant_ids, const char* zero_cluster_fname, const char* zero_cluster_phenoname, uint32_t raw_sample_ct, uint32_t sample_ct, uint32_t pheno_ct, uintptr_t max_pheno_name_blen, uint32_t raw_variant_ct, uint32_t variant_ct, uint32_t max_variant_id_slen, uint32_t max_thread_ct, uint64_t** zero_cluster_entries_ptr, uintptr_t*** zero_cluster_interleaved_masks_ptr, uintptr_t*** zero_cluster_bitmasks_ptr, uintptr_t* zero_cluster_entry_ct_ptr) {
  unsigned char* bigstack_mark = g_bigstack_base;
  uintptr_t line_idx = 0;
  PglErr reterr = kPglRetSuccess;
  TextStream txs;
  PreinitTextStream(&txs);
  {
    const PhenoCol* pheno_col;
    if (zero_cluster_phenoname) {
      const uint32_t blen = 1 + strlen(zero_cluster_phenoname);
      if (unlikely(blen > max_pheno_name_blen)) {
        goto ZeroClusterInit_ret_PHENO_NOT_FOUND;
      }
      const char* pheno_names_iter = pheno_names;
      for (uint32_t pheno_idx = 0; ; ++pheno_idx, pheno_names_iter = &(pheno_names_iter[max_pheno_name_blen])) {
        if (unlikely(pheno_idx == pheno_ct)) {
          goto ZeroClusterInit_ret_PHENO_NOT_FOUND;
        }
        if (memequal(zero_cluster_phenoname, pheno_names_iter, blen)) {
          pheno_col = &(pheno_cols[pheno_idx]);
          if (unlikely(pheno_col->type_code != kPhenoDtypeCat)) {
            snprintf(g_logbuf, kLogbufSize, "Error: --zero-cluster phenotype '%s' is not categorical.\n", zero_cluster_phenoname);
            goto ZeroClusterInit_ret_INCONSISTENT_INPUT_WW;
          }
          break;
        }
      }
    } else {
      uint32_t cat_pheno_idx = UINT32_MAX;
      for (uint32_t pheno_idx = 0; pheno_idx != pheno_ct; ++pheno_idx) {
        if (pheno_cols[pheno_idx].type_code == kPhenoDtypeCat) {
          if (unlikely(cat_pheno_idx != UINT32_MAX)) {
            logerrputs("Error: --zero-cluster: Multiple categorical phenotypes loaded; you must specify\nthe name of the phenotype to use.\n");
            goto ZeroClusterInit_ret_INCONSISTENT_INPUT;
          }
          cat_pheno_idx = pheno_idx;
        }
      }
      if (unlikely(cat_pheno_idx == UINT32_MAX)) {
        logerrputs("Error: --zero-cluster: No categorical phenotypes loaded.\n");
        goto ZeroClusterInit_ret_INCONSISTENT_INPUT;
      }
      pheno_col = &(pheno_cols[cat_pheno_idx]);
    }

    const char** category_names = pheno_col->category_names;
    const uint32_t cat_ct = pheno_col->nonnull_category_ct + 1;
    const uint32_t cat_ctl = BitCtToWordCt(cat_ct);
    const uint32_t catname_htable_size = GetHtableFastSize(cat_ct);
    uintptr_t* seen_cats;
    uint32_t* catname_htable;
    if (unlikely(bigstack_calloc_w(cat_ctl, &seen_cats) ||
                 bigstack_alloc_u32(catname_htable_size, &catname_htable))) {
      goto ZeroClusterInit_ret_NOMEM;
    }
    unsigned char* bigstack_mark2 = R_CAST(unsigned char*, catname_htable);
    SetAllU32Arr(catname_htable_size, catname_htable);
    for (uint32_t cat_idx = 0; cat_idx != cat_ct; ++cat_idx) {
      const char* cat_name = category_names[cat_idx];
      HtableAddNondup(cat_name, strlen(cat_name), catname_htable_size, cat_idx, catname_htable);
    }

    reterr = InitTextStream(zero_cluster_fname, kTextStreamBlenFast, 1, &txs);
    if (unlikely(reterr)) {
      goto ZeroClusterInit_ret_TSTREAM_FAIL;
    }

    uint32_t* variant_include_cumulative_popcounts = nullptr;
    uint32_t* old_variant_uidx_to_new = nullptr;
    if (new_variant_idx_to_old) {
      if (unlikely(bigstack_alloc_u32(raw_variant_ct, &old_variant_uidx_to_new))) {
        goto ZeroClusterInit_ret_NOMEM;
      }
      InvertU32Arr(new_variant_idx_to_old, raw_variant_ct, variant_ct, max_thread_ct, old_variant_uidx_to_new);
    } else {
      const uint32_t raw_variant_ctl = BitCtToWordCt(raw_variant_ct);
      if (unlikely(bigstack_alloc_u32(raw_variant_ctl, &variant_include_cumulative_popcounts))) {
        goto ZeroClusterInit_ret_NOMEM;
      }
      FillCumulativePopcounts(variant_include, raw_variant_ctl, variant_include_cumulative_popcounts);
    }

    uint32_t* variant_id_htable;
    uint32_t* htable_dup_base = nullptr;
    uint32_t dup_ct = 0;
    uint32_t variant_id_htable_size = 0;
    reterr = AllocAndPopulateIdHtableMt(variant_include, variant_ids, variant_ct, bigstack_left() / 2, max_thread_ct, &variant_id_htable, &htable_dup_base, &variant_id_htable_size, &dup_ct);
    if (unlikely(reterr)) {
      goto ZeroClusterInit_ret_1;
    }

    // Main entry list grows down from g_bigstack_end.
    uint64_t* entries_end = R_CAST(uint64_t*, g_bigstack_end);
    uint64_t* entries_iter = entries_end;
    uint64_t* entries_limit = R_CAST(uint64_t*, g_bigstack_base);
    uintptr_t reported_entry_ct = 0;
    uintptr_t skip_ct = 0;
    while (1) {
      ++line_idx;
      const char* line_start = TextGet(&txs);
      if (!line_start) {
        if (likely(!TextStreamErrcode2(&txs, &reterr))) {
          break;
        }
        goto ZeroClusterInit_ret_TSTREAM_FAIL;
      }

      const char* variant_id_end = CurTokenEnd(line_start);
      const char* cat_id_start = FirstNonTspace(variant_id_end);
      if (unlikely(IsEolnKns(*cat_id_start))) {
        logerrprintfww("Error: Line %" PRIuPTR " of --zero-cluster file has fewer tokens than expected.\n", line_idx);
        goto ZeroClusterInit_ret_MALFORMED_INPUT;
      }
      uint32_t cur_llidx;
      uint32_t variant_uidx = VariantIdDupHtableFind(line_start, variant_ids, variant_id_htable, htable_dup_base, variant_id_end - line_start, variant_id_htable_size, max_variant_id_slen, &cur_llidx);
      if (variant_uidx == UINT32_MAX) {
        ++skip_ct;
        continue;
      }

      const uint32_t cat_id_slen = strlen_se(cat_id_start);
      const uint32_t cat_idx = IdHtableFindNnt(cat_id_start, category_names, catname_htable, cat_id_slen, catname_htable_size);
      if (cat_idx == UINT32_MAX) {
        ++skip_ct;
        continue;
      }
      ++reported_entry_ct;
      SetBit(cat_idx, seen_cats);

      for (; ; cur_llidx = htable_dup_base[cur_llidx + 1]) {
        if (unlikely(entries_iter == entries_limit)) {
          goto ZeroClusterInit_ret_NOMEM;
        }
        --entries_iter;
        uintptr_t write_variant_idx;
        if (old_variant_uidx_to_new) {
          write_variant_idx = old_variant_uidx_to_new[variant_uidx];
        } else {
          write_variant_idx = RawToSubsettedPos(variant_include, variant_include_cumulative_popcounts, variant_uidx);
        }
        *entries_iter = (S_CAST(uint64_t, write_variant_idx) << 32) | cat_idx;
        if (cur_llidx == UINT32_MAX) {
          break;
        }
        variant_uidx = htable_dup_base[cur_llidx];
      }
    }
    BigstackReset(bigstack_mark2);
    // May be different from reported_entry_ct when variant IDs are duplicated.
    const uintptr_t entry_ct = entries_end - entries_iter;
    *zero_cluster_entry_ct_ptr = entry_ct;
    if (entry_ct) {
      // Convenient to have a sentinel at the end.
      --entries_iter;
      *entries_iter = S_CAST(uint64_t, variant_ct) << 32;

      STD_SORT_PAR_UNSEQ(entry_ct + 1, u64cmp, entries_iter);
      BigstackEndSet(entries_iter);
      *zero_cluster_entries_ptr = entries_iter;

      uint32_t* old_sample_uidx_to_new = nullptr;
      if (new_sample_idx_to_old) {
        if (unlikely(bigstack_alloc_u32(raw_sample_ct, &old_sample_uidx_to_new))) {
          goto ZeroClusterInit_ret_NOMEM;
        }
        InvertU32Arr(new_sample_idx_to_old, raw_sample_ct, sample_ct, max_thread_ct, old_sample_uidx_to_new);
      }

      if (unlikely(bigstack_end_alloc_wp(cat_ct, zero_cluster_interleaved_masks_ptr) ||
                   bigstack_end_alloc_wp(cat_ct, zero_cluster_bitmasks_ptr))) {
        goto ZeroClusterInit_ret_NOMEM;
      }
      uintptr_t** zero_cluster_interleaved_masks = *zero_cluster_interleaved_masks_ptr;
      uintptr_t** zero_cluster_bitmasks = *zero_cluster_bitmasks_ptr;
      const uint32_t sample_ctaw2 = NypCtToAlignedWordCt(sample_ct);
      const uint32_t sample_ctaw = BitCtToAlignedWordCt(sample_ct);
      for (uint32_t cat_idx = 0; cat_idx != cat_ct; ++cat_idx) {
        if (!IsSet(seen_cats, cat_idx)) {
          zero_cluster_interleaved_masks[cat_idx] = nullptr;
          zero_cluster_bitmasks[cat_idx] = nullptr;
          continue;
        }
        if (unlikely(bigstack_end_alloc_w(sample_ctaw2, &(zero_cluster_interleaved_masks[cat_idx])) ||
                     bigstack_end_calloc_w(sample_ctaw, &(zero_cluster_bitmasks[cat_idx])))) {
          goto ZeroClusterInit_ret_NOMEM;
        }
      }
      const uint32_t* cat = pheno_col->data.cat;
      uintptr_t sample_uidx_base = 0;
      uintptr_t cur_bits = sample_include[0];
      for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
        const uintptr_t sample_uidx = BitIter1(sample_include, &sample_uidx_base, &cur_bits);
        const uint32_t cat_idx = cat[sample_uidx];
        if (IsSet(seen_cats, cat_idx)) {
          const uint32_t new_idx = old_sample_uidx_to_new? old_sample_uidx_to_new[sample_uidx] : sample_idx;
          SetBit(new_idx, zero_cluster_bitmasks[cat_idx]);
        }
      }
      const uint32_t sample_ctv = sample_ctaw / kWordsPerVec;
      for (uint32_t cat_idx = 0; cat_idx != cat_ct; ++cat_idx) {
        const uintptr_t* bitmask = zero_cluster_bitmasks[cat_idx];
        if (bitmask) {
          FillInterleavedMaskVec(bitmask, sample_ctv, zero_cluster_interleaved_masks[cat_idx]);
        }
      }
    } else {
      *zero_cluster_entries_ptr = nullptr;
      *zero_cluster_interleaved_masks_ptr = nullptr;
      *zero_cluster_bitmasks_ptr = nullptr;
    }

    if (!skip_ct) {
      snprintf(g_logbuf, kLogbufSize, "--zero-cluster: %" PRIuPTR " entr%s loaded.\n", reported_entry_ct, (reported_entry_ct == 1)? "y" : "ies");
    } else {
      snprintf(g_logbuf, kLogbufSize, "--zero-cluster: %" PRIuPTR " entr%s loaded, %" PRIuPTR " skipped.\n", reported_entry_ct, (reported_entry_ct == 1)? "y" : "ies", skip_ct);
    }
    logputsb();
  }
  while (0) {
  ZeroClusterInit_ret_NOMEM:
    reterr = kPglRetNomem;
    break;
  ZeroClusterInit_ret_TSTREAM_FAIL:
    TextStreamErrPrint("--zero-cluster file", &txs);
    break;
  ZeroClusterInit_ret_MALFORMED_INPUT:
    reterr = kPglRetMalformedInput;
    break;
  ZeroClusterInit_ret_PHENO_NOT_FOUND:
    snprintf(g_logbuf, kLogbufSize, "Error: --zero-cluster phenotype name '%s' not found.\n", zero_cluster_phenoname);
  ZeroClusterInit_ret_INCONSISTENT_INPUT_WW:
    WordWrapB(0);
    logerrputsb();
  ZeroClusterInit_ret_INCONSISTENT_INPUT:
    reterr = kPglRetInconsistentInput;
    break;
  }
 ZeroClusterInit_ret_1:
  CleanupTextStream2("--zero-cluster file", &txs, &reterr);
  BigstackReset(bigstack_mark);
  return reterr;
}

// Returned arrays are allocated at bottom of bigstack.
PglErr FlipSubsetInit(const uintptr_t* sample_include, const uint32_t* new_sample_idx_to_old, const SampleIdInfo* siip, const uintptr_t* variant_include, const uint32_t* new_variant_idx_to_old, const char* const* variant_ids, const AlleleCode* allele_permute, const uintptr_t* allele_idx_offsets, const uintptr_t* write_allele_idx_offsets, const char* const* allele_storage, const FlipInfo* flip_info_ptr, uint32_t raw_sample_ct, uint32_t sample_ct, uint32_t raw_variant_ct, uint32_t variant_ct, uint32_t max_variant_id_slen, uint32_t max_thread_ct, uintptr_t** flip_subset_samples_interleaved_ptr, uintptr_t** flip_subset_samples_ptr, uintptr_t** flip_subset_variants_ptr, AlleleCode** flip_subset_permute_ptr) {
  unsigned char* bigstack_mark = g_bigstack_base;
  PglErr reterr = kPglRetSuccess;
  {
    const uint32_t sample_ctaw2 = NypCtToAlignedWordCt(sample_ct);
    const uint32_t sample_ctaw = BitCtToAlignedWordCt(sample_ct);
    const uint32_t variant_ctl = BitCtToWordCt(variant_ct);
    const uintptr_t write_total_allele_ct = write_allele_idx_offsets? write_allele_idx_offsets[variant_ct] : (2 * variant_ct);
    if (unlikely(bigstack_alloc_w(sample_ctaw2, flip_subset_samples_interleaved_ptr) ||
                 bigstack_alloc_w(sample_ctaw, flip_subset_samples_ptr) ||
                 bigstack_alloc_w(variant_ctl, flip_subset_variants_ptr) ||
                 bigstack_alloc_ac(write_total_allele_ct, flip_subset_permute_ptr))) {
      goto FlipSubsetInit_ret_NOMEM;
    }
    unsigned char* bigstack_mark2 = g_bigstack_base;

    uintptr_t* flip_subset_variants = *flip_subset_variants_ptr;
    {
      uint32_t* variant_include_cumulative_popcounts = nullptr;
      uint32_t* old_variant_uidx_to_new = nullptr;
      if (new_variant_idx_to_old) {
        if (unlikely(bigstack_alloc_u32(raw_variant_ct, &old_variant_uidx_to_new))) {
          goto FlipSubsetInit_ret_NOMEM;
        }
        InvertU32Arr(new_variant_idx_to_old, raw_variant_ct, variant_ct, max_thread_ct, old_variant_uidx_to_new);
      } else {
        const uint32_t raw_variant_ctl = BitCtToWordCt(raw_variant_ct);
        if (unlikely(bigstack_alloc_u32(raw_variant_ctl, &variant_include_cumulative_popcounts))) {
          goto FlipSubsetInit_ret_NOMEM;
        }
        FillCumulativePopcounts(variant_include, raw_variant_ctl, variant_include_cumulative_popcounts);
      }
      // TODO: debug this
      reterr = LoadTokensNondupReindex(flip_info_ptr->fname, variant_include, variant_include_cumulative_popcounts, old_variant_uidx_to_new, variant_ids, "flip", variant_ct, max_variant_id_slen, max_thread_ct, flip_subset_variants);
      if (unlikely(reterr)) {
        goto FlipSubsetInit_ret_1;
      }
      BigstackReset(bigstack_mark2);
    }

    uintptr_t* subset_uidxs;
    reterr = LoadSampleIds(flip_info_ptr->subset_fname, sample_include, siip, "flip-subset", raw_sample_ct, sample_ct, kfLoadSampleIds0, &subset_uidxs, nullptr);
    if (unlikely(reterr)) {
      goto FlipSubsetInit_ret_1;
    }

    uintptr_t* flip_subset_samples = *flip_subset_samples_ptr;
    if (new_sample_idx_to_old) {
      ZeroWArr(sample_ctaw, flip_subset_samples);
      for (uint32_t new_sample_idx = 0; new_sample_idx != sample_ct; ++new_sample_idx) {
        const uint32_t old_sample_uidx = new_sample_idx_to_old[new_sample_idx];
        if (IsSet(subset_uidxs, old_sample_uidx)) {
          SetBit(new_sample_idx, flip_subset_samples);
        }
      }
    } else {
      CopyBitarrSubset(subset_uidxs, sample_include, sample_ct, flip_subset_samples);
#ifdef USE_SSE2
      const uint32_t sample_ctl = BitCtToWordCt(sample_ct);
      ZeroWArr(sample_ctaw - sample_ctl, &(flip_subset_samples[sample_ctl]));
#endif
    }
    const uint32_t sample_ctv = sample_ctaw / kWordsPerVec;
    FillInterleavedMaskVec(flip_subset_samples, sample_ctv, *flip_subset_samples_interleaved_ptr);

    const uint32_t flip_variant_ct = PopcountWords(flip_subset_variants, variant_ctl);
    const uint32_t permissive = (flip_info_ptr->flags / kfFlipPermissive) & 1;
    const char* dash_ptr = &(g_one_char_strs[90]);
    // dash = ASCII 45.  relevant allele codes are '.' (46), 'A' (65), 'C'
    // (67), 'G' (71), 'N' (78), 'T' (84), and lowercase letters (+32).
    // When table entry is nonzero, flipped allele code is
    // &(dash_ptr[table entry]).
    uint8_t dash_ptrdiff_table[144] = {
      0, 0, 2, 0, 0, 0,
      0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
      0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
      0, 0, 78, 0, 0, 0, 52, 0, 0, 0, 0, 0, 0, 0, 44, 0,
      0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 66, 0, 0, 0,
      0, 0, 0, 0, 0, 0, 0, 0, 40, 0, 0, 0, 0, 0, 0, 0,
      0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
      0, 0, 78, 0, 0, 0, 52, 0, 0, 0, 0, 0, 0, 0, 44, 0,
      0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 66, 0, 0, 0,
      0, 0, 0, 0, 0, 0, 0, 0, 40, 0};
    AlleleCode flip_aidxs[79];
    for (uint32_t uii = 0; uii != 79; ++uii) {
      flip_aidxs[uii] = kMissingAlleleCode;
    }
    AlleleCode* flip_subset_permute = *flip_subset_permute_ptr;
    const AlleleCode* cur_allele_permute = nullptr;
    uint32_t nonsnp_ct = 0;
    uintptr_t variant_uidx_base = 0;
    uintptr_t cur_bits = variant_include[0];
    uint32_t cur_allele_ct = 2;
    for (uint32_t variant_idx = 0; variant_idx != variant_ct; ++variant_idx) {
      uint32_t variant_uidx;
      if (new_variant_idx_to_old) {
        if (!IsSet(flip_subset_variants, variant_idx)) {
          continue;
        }
        variant_uidx = new_variant_idx_to_old[variant_idx];
      } else {
        variant_uidx = BitIter1(variant_include, &variant_uidx_base, &cur_bits);
        if (!IsSet(flip_subset_variants, variant_idx)) {
          continue;
        }
      }
      uintptr_t read_allele_idx_offset_base = variant_uidx * 2;
      uintptr_t write_allele_idx_offset_base = variant_idx * 2;
      if (allele_idx_offsets) {
        read_allele_idx_offset_base = allele_idx_offsets[variant_uidx];
        cur_allele_ct = allele_idx_offsets[variant_uidx + 1] - read_allele_idx_offset_base;
        if (write_allele_idx_offsets) {
          write_allele_idx_offset_base = write_allele_idx_offsets[variant_idx];
        }
      }
      const char* const* cur_alleles = &(allele_storage[read_allele_idx_offset_base]);
      uint32_t non_acgtn_found = 0;
      flip_aidxs[2] = kMissingAlleleCode;
      flip_aidxs[40] = kMissingAlleleCode;
      flip_aidxs[44] = kMissingAlleleCode;
      flip_aidxs[52] = kMissingAlleleCode;
      flip_aidxs[66] = kMissingAlleleCode;
      flip_aidxs[78] = kMissingAlleleCode;
      if (allele_permute) {
        cur_allele_permute = &(allele_permute[read_allele_idx_offset_base]);
      }
      for (uint32_t aidx = 0; aidx != cur_allele_ct; ++aidx) {
        const uint32_t string_aidx = cur_allele_permute? cur_allele_permute[aidx] : aidx;
        const uintptr_t ptr_diff = cur_alleles[string_aidx] - dash_ptr;
        if (ptr_diff >= 144) {
          non_acgtn_found = 1;
          break;
        }
        const uint32_t flipped_offset = dash_ptrdiff_table[ptr_diff];
        if (!flipped_offset) {
          non_acgtn_found = 1;
          break;
        }
        if (flip_aidxs[flipped_offset] != kMissingAlleleCode) {
          snprintf(g_logbuf, kLogbufSize, "Error: Variant '%s' in --flip file has duplicate allele.\n", variant_ids[variant_uidx]);
          goto FlipSubsetInit_ret_INCONSISTENT_INPUT_WW;
        }
        flip_aidxs[flipped_offset] = aidx;
      }
      if (non_acgtn_found) {
        if (unlikely(!permissive)) {
          snprintf(g_logbuf, kLogbufSize, "Error: Variant '%s' in --flip file is not a SNP. (Add the 'permissive' modifier to skip instead of erroring out.)\n", variant_ids[variant_uidx]);
          goto FlipSubsetInit_ret_INCONSISTENT_INPUT_WW;
        }
        ++nonsnp_ct;
        // this variant must not be flipped by the writer
        ClearBit(variant_idx, flip_subset_variants);
        continue;
      }
      // 'N' allele code is allowed to appear in a genotype, but '.' is not
      // allowed to appear.
      flip_aidxs[2] = kMissingAlleleCode;

      AlleleCode* cur_permute_write = &(flip_subset_permute[write_allele_idx_offset_base]);
      for (uint32_t aidx = 0; aidx != cur_allele_ct; ++aidx) {
        const uint32_t string_aidx = cur_allele_permute? cur_allele_permute[aidx] : aidx;
        uintptr_t ptr_diff = cur_alleles[string_aidx] - dash_ptr;
        if (ptr_diff > 80) {
          ptr_diff -= 64;
        }
        cur_permute_write[aidx] = flip_aidxs[ptr_diff];
      }
    }
    const uint32_t flip_sample_ct = PopcountWords(flip_subset_samples, sample_ctaw);
    if (!nonsnp_ct) {
      logprintf("--flip-subset: %u sample%s and %u variant%s loaded.\n", flip_sample_ct, (flip_sample_ct == 1)? "" : "s", flip_variant_ct, (flip_variant_ct == 1)? "" : "s");
    } else {
      logprintfww("--flip-subset: %u sample%s and %u variant%s loaded, %u non-SNP%s skipped.\n", flip_sample_ct, (flip_sample_ct == 1)? "" : "s", flip_variant_ct - nonsnp_ct, (flip_variant_ct - nonsnp_ct == 1)? "" : "s", nonsnp_ct, (nonsnp_ct == 1)? "" : "s");
    }
    if ((flip_sample_ct == 0) || (flip_variant_ct == nonsnp_ct)) {
      *flip_subset_samples_interleaved_ptr = nullptr;
      *flip_subset_samples_ptr = nullptr;
      *flip_subset_variants_ptr = nullptr;
      *flip_subset_permute_ptr = nullptr;
    } else {
      bigstack_mark = bigstack_mark2;
    }
  }
  while (0) {
  FlipSubsetInit_ret_NOMEM:
    reterr = kPglRetNomem;
    break;
  FlipSubsetInit_ret_INCONSISTENT_INPUT_WW:
    WordWrapB(0);
    logerrputsb();
    reterr = kPglRetInconsistentInput;
    break;
  }
 FlipSubsetInit_ret_1:
  BigstackReset(bigstack_mark);
  return reterr;
}

BoolErr FlipSubsetBiallelicGenovecIrreg(const uintptr_t* flip_subset_samples_interleaved, const AlleleCode* cur_flip_subset_permute, const uintptr_t* genovec, uint32_t sample_ctv2) {
  // Irregular possibilities:
  // - Both cur_flip_subset_permute entries are kMissingAlleleCode; this occurs
  //   for A/C, A/G, C/T, and G/T SNPs.  Error out unless all genotypes are
  //   missing.
  // - cur_flip_subset_permute[k]=k for one k (happens with a 'N' allele code),
  //   and the other entry is kMissingAlleleCode.
  if (cur_flip_subset_permute[0] == 0) {
    assert(cur_flip_subset_permute[1] == kMissingAlleleCode);
    return !InterleavedSubsetIs03(genovec, flip_subset_samples_interleaved, sample_ctv2);
  }
  assert(cur_flip_subset_permute[0] == kMissingAlleleCode);
  if (cur_flip_subset_permute[1] == 1) {
    return !InterleavedSubsetIs23(genovec, flip_subset_samples_interleaved, sample_ctv2);
  }
  assert(cur_flip_subset_permute[1] == kMissingAlleleCode);
  return !InterleavedSubsetAllMissing(genovec, flip_subset_samples_interleaved, sample_ctv2);
}

BoolErr FlipSubsetBiallelicGenovec(const uintptr_t* flip_subset_samples_interleaved, const AlleleCode* cur_flip_subset_permute, uint32_t sample_ctv2, uintptr_t* genovec) {
  if (cur_flip_subset_permute[0] == 1) {
    // Ordinary flip.
    InterleavedInvert(flip_subset_samples_interleaved, sample_ctv2, genovec);
    return 0;
  }
  return FlipSubsetBiallelicGenovecIrreg(flip_subset_samples_interleaved, cur_flip_subset_permute, genovec, sample_ctv2);
}

// May set extraneous phaseinfo bits.
BoolErr FlipSubsetBiallelic(const uintptr_t* flip_subset_samples_interleaved, const uintptr_t* flip_subset_samples, const AlleleCode* cur_flip_subset_permute, const uintptr_t* dosagepresent, const uintptr_t* dphasepresent, uint32_t sample_ct, uint32_t is_hphase, uint32_t dosage_ct, uint32_t dphase_ct, uintptr_t* genovec, uintptr_t* phaseinfo, Dosage* dosage_main, SDosage* dphase_delta) {
  const uint32_t sample_ctv2 = NypCtToVecCt(sample_ct);
  if (cur_flip_subset_permute[0] == 1) {
    // Ordinary flip.
    InterleavedInvert(flip_subset_samples_interleaved, sample_ctv2, genovec);
    if (is_hphase) {
      const uint32_t sample_ctl = BitCtToWordCt(sample_ct);
      BitvecXor(flip_subset_samples, sample_ctl, phaseinfo);
    }
    if (dosage_ct) {
      BiallelicDosage16InvertSubset(dosagepresent, flip_subset_samples, dosage_ct, dosage_main);
      if (dphase_ct) {
        BiallelicDphase16InvertSubset(dphasepresent, flip_subset_samples, dphase_ct, dphase_delta);
      }
    }
    return 0;
  }
  // In these cases, error out if any --flip-subset sample has a dosage.
  if (dosage_ct) {
    const uint32_t sample_ctl = BitCtToWordCt(sample_ct);
    if (!IntersectionIsEmpty(flip_subset_samples, dosagepresent, sample_ctl)) {
      return 1;
    }
    // no need to check dphasepresent since it must be a subset of
    // dosagepresent
  }
  return FlipSubsetBiallelicGenovecIrreg(flip_subset_samples_interleaved, cur_flip_subset_permute, genovec, sample_ctv2);
}

BoolErr FlipSubsetMultiallelic(const uintptr_t* flip_subset_samples, const AlleleCode* cur_flip_subset_permute, uint32_t sample_ct, uint32_t is_hphase, uintptr_t* genovec, uint32_t* rare01_ctp, uintptr_t* patch_01_set, AlleleCode* patch_01_vals, uint32_t* rare10_ctp, uintptr_t* patch_10_set, AlleleCode* patch_10_vals, uintptr_t* phaseinfo, AlleleCode* wide_codes_buf) {
  PglMultiallelicSparseToDense(genovec, patch_01_set, patch_01_vals, patch_10_set, patch_10_vals, nullptr, sample_ct, *rare01_ctp, *rare10_ctp, nullptr, wide_codes_buf);
  const uint32_t word_ct = BitCtToWordCt(sample_ct);
  for (uint32_t widx = 0; widx != word_ct; ++widx) {
    uintptr_t flip_subset_word = flip_subset_samples[widx];
    if (!flip_subset_word) {
      continue;
    }
    uintptr_t phase_reverse_word = 0;
    AlleleCode* word_wide_codes = &(wide_codes_buf[widx * (2 * kBitsPerWord)]);
    do {
      const uint32_t sample_idx_lowbits = ctzw(flip_subset_word);
      AlleleCode* cur_wide_codes = &(word_wide_codes[2 * sample_idx_lowbits]);
      const AlleleCode in_ac0 = cur_wide_codes[0];
      if (in_ac0 != kMissingAlleleCode) {
        const AlleleCode in_ac1 = cur_wide_codes[1];
        AlleleCode out_ac0 = cur_flip_subset_permute[in_ac0];
        AlleleCode out_ac1 = cur_flip_subset_permute[in_ac1];
        if (out_ac0 > out_ac1) {
          const AlleleCode tmp_ac = out_ac0;
          out_ac0 = out_ac1;
          out_ac1 = tmp_ac;
          phase_reverse_word |= flip_subset_word & (-flip_subset_word);
        }
        if (unlikely(out_ac1 == kMissingAlleleCode)) {
          return 1;
        }
        cur_wide_codes[0] = out_ac0;
        cur_wide_codes[1] = out_ac1;
      }
      flip_subset_word &= flip_subset_word - 1;
    } while (flip_subset_word);
    if (is_hphase) {
      phaseinfo[widx] ^= phase_reverse_word;
    }
  }
  PglMultiallelicDenseToSparse(wide_codes_buf, sample_ct, genovec, patch_01_set, patch_01_vals, patch_10_set, patch_10_vals, rare01_ctp, rare10_ctp);
  return 0;
}

FLAGSET_DEF_START()
  kfPlink2Write0,
  kfPlink2WriteSetInvalidHaploidMissing = (1 << 0),
  kfPlink2WriteSetInvalidHaploidMissingKeepDosage = (1 << 1),
  kfPlink2WriteSetMixedMtMissing = (1 << 2),
  kfPlink2WriteSetMixedMtMissingKeepDosage = (1 << 3),
  kfPlink2WriteSetMeMissing = (1 << 4),
  kfPlink2WriteFillMissingWithRef = (1 << 5),
  kfPlink2WriteLateDosageErase = (1 << 6),
  kfPlink2WriteFillMissingFromDosage = (1 << 7),
  // no need for sample_sort, determined by collapsed_sort_map != nullptr?
  kfPlink2WritePlink1 = (1 << 8)
FLAGSET_DEF_END(Plink2WriteFlags);
// todo: add .pgen-specific stuff

typedef struct MakeCommonStruct {
  const ChrInfo* cip;
  const uintptr_t* sample_include;

  // These are currently applied before sample permutation by
  // MakeBedlikeThread(), but *after* sample permutation by MakePgenThread();
  // should clean that up.
  uintptr_t* sex_male_collapsed;
  uintptr_t* sex_male_collapsed_interleaved;
  uintptr_t* sex_female_collapsed_interleaved;

  const AlleleCode* write_allele_permute;
  uint64_t* zero_cluster_entries;
  uintptr_t** zero_cluster_interleaved_masks;
  uintptr_t** zero_cluster_bitmasks;
  uintptr_t* flip_subset_samples_interleaved;
  uintptr_t* flip_subset_samples;
  uintptr_t* flip_subset_variants;
  AlleleCode* flip_subset_permute;
  uintptr_t zero_cluster_entry_ct;
  FamilyInfo family_info;
  uint32_t raw_sample_ct;
  uint32_t sample_ct;
  uint32_t male_ct;
  uint32_t female_ct;
  Plink2WriteFlags plink2_write_flags;
  uint32_t hard_call_halfdist;
} MakeCommon;

typedef struct MakeBedlikeCtxStruct {
  const MakeCommon* mcp;

  const uintptr_t* variant_include;
  uint32_t* sample_include_cumulative_popcounts;
  // unlike MakePgenCtx, old_sample_idx is subsetted here
  const uint32_t* old_sample_idx_to_new;

  PgenReader** pgr_ptrs;

  uint32_t* read_variant_uidx_starts;
  uint32_t cur_block_write_ct;

  uintptr_t** genovecs;
  uintptr_t** dosage_presents;
  Dosage** dosage_mains;
  uintptr_t** thread_genovec_bufs;

  unsigned char* writebufs[2];
  uint64_t* thread_mendel_error_cts;
  uint64_t err_info;
} MakeBedlikeCtx;


THREAD_FUNC_DECL MakeBedlikeThread(void* raw_arg) {
  ThreadGroupFuncArg* arg = S_CAST(ThreadGroupFuncArg*, raw_arg);
  const uintptr_t tidx = arg->tidx;
  MakeBedlikeCtx* ctx = S_CAST(MakeBedlikeCtx*, arg->sharedp->context);

  PgenReader* pgrp = ctx->pgr_ptrs[tidx];
  uintptr_t* genovec = ctx->genovecs[tidx];
  const MakeCommon* mcp = ctx->mcp;
  uintptr_t* dosage_present = nullptr;
  Dosage* dosage_main = nullptr;
  uint32_t hard_call_halfdist = 0;
  if (ctx->dosage_presents) {
    dosage_present = ctx->dosage_presents[tidx];
    dosage_main = ctx->dosage_mains[tidx];
    hard_call_halfdist = mcp->hard_call_halfdist;
  }
  uintptr_t* genovec_buf = ctx->thread_genovec_bufs? ctx->thread_genovec_bufs[tidx] : nullptr;
  const uintptr_t* variant_include = ctx->variant_include;
  const ChrInfo* cip = mcp->cip;
  const FamilyInfo* fip = &(mcp->family_info);
  const uintptr_t* sample_include = mcp->sample_include;
  PgrSampleSubsetIndex pssi;
  PgrSetSampleSubsetIndex(ctx->sample_include_cumulative_popcounts, pgrp, &pssi);
  const uintptr_t* sex_male_collapsed = mcp->sex_male_collapsed;
  const uintptr_t* sex_male_collapsed_interleaved = mcp->sex_male_collapsed_interleaved;
  const uintptr_t* sex_female_collapsed_interleaved = mcp->sex_female_collapsed_interleaved;
  const uint64_t* zero_cluster_entries = mcp->zero_cluster_entries;
  const uint64_t* zero_cluster_entries_iter = nullptr;
  uintptr_t** zero_cluster_interleaved_masks = mcp->zero_cluster_interleaved_masks;
  const uintptr_t* flip_subset_samples_interleaved = mcp->flip_subset_samples_interleaved;
  const uintptr_t* flip_subset_variants = mcp->flip_subset_variants;
  const AlleleCode* flip_subset_permute = mcp->flip_subset_permute;
  const uint32_t* old_sample_idx_to_new = ctx->old_sample_idx_to_new;
  const Plink2WriteFlags plink2_write_flags = mcp->plink2_write_flags;
  const uint32_t set_invalid_haploid_missing = plink2_write_flags & kfPlink2WriteSetInvalidHaploidMissing;
  const uint32_t set_mixed_mt_missing = plink2_write_flags & kfPlink2WriteSetMixedMtMissing;
  const uint32_t set_me_missing = plink2_write_flags & kfPlink2WriteSetMeMissing;
  const uint32_t fill_missing_with_ref = plink2_write_flags & kfPlink2WriteFillMissingWithRef;
  const uint32_t write_plink1 = plink2_write_flags & kfPlink2WritePlink1;
  const uint32_t sample_ct = mcp->sample_ct;
  const uint32_t sample_ctl2 = NypCtToWordCt(sample_ct);
  const uint32_t sample_ctv2 = NypCtToVecCt(sample_ct);
  // bugfix (5 Jan 2024): (write_idx * sample_ct4) could overflow when
  // sample_ct4 was a uint32_t
  const uintptr_t sample_ct4 = NypCtToByteCt(sample_ct);
  const uint32_t male_ct = mcp->male_ct;
  const uint32_t female_ct = mcp->female_ct;
  const uint32_t calc_thread_ct = GetThreadCt(arg->sharedp);
  const AlleleCode* write_allele_permute = mcp->write_allele_permute;
  const AlleleCode* write_allele_permute_iter = nullptr;
  const uint32_t x_code = cip->xymt_codes[kChrOffsetX];
  const uint32_t y_code = cip->xymt_codes[kChrOffsetY];
  const uint32_t mt_code = cip->xymt_codes[kChrOffsetMT];
  const uintptr_t zero_cluster_entry_ct = mcp->zero_cluster_entry_ct;
  uint64_t mendel_error_ct = 0;
  uint32_t next_zero_cluster_idx = UINT32_MAX;
  uint32_t variant_idx_offset = 0;
  uint32_t parity = 0;
  uint64_t new_err_info = 0;
  do {
    const uintptr_t cur_block_write_ct = ctx->cur_block_write_ct;
    uint32_t write_idx = (tidx * cur_block_write_ct) / calc_thread_ct;
    const uint32_t write_idx_end = ((tidx + 1) * cur_block_write_ct) / calc_thread_ct;
    unsigned char* writebuf_iter = &(ctx->writebufs[parity][write_idx * sample_ct4]);
    uintptr_t variant_uidx_base;
    uintptr_t cur_bits;
    BitIter1Start(variant_include, ctx->read_variant_uidx_starts[tidx], &variant_uidx_base, &cur_bits);
    if (zero_cluster_entries) {
      zero_cluster_entries_iter = &(zero_cluster_entries[LowerBoundNonemptyU64(zero_cluster_entries, zero_cluster_entry_ct, S_CAST(uint64_t, write_idx + variant_idx_offset) << 32)]);
      next_zero_cluster_idx = ((*zero_cluster_entries_iter) >> 32) - variant_idx_offset;
    }
    if (write_allele_permute) {
      write_allele_permute_iter = &(write_allele_permute[variant_idx_offset * 2]);
    }
    uint32_t chr_end = 0;
    uint32_t is_x = 0;
    uint32_t is_y = 0;
    uint32_t is_haploid_nonmt = 0;
    uint32_t is_mt = 0;
    for (; write_idx != write_idx_end; ++write_idx) {
      const uint32_t variant_uidx = BitIter1(variant_include, &variant_uidx_base, &cur_bits);
      if (variant_uidx >= chr_end) {
        const uint32_t chr_fo_idx = GetVariantChrFoIdx(cip, variant_uidx);
        const uint32_t chr_idx = cip->chr_file_order[chr_fo_idx];
        chr_end = cip->chr_fo_vidx_start[chr_fo_idx + 1];
        is_x = (chr_idx == x_code);
        is_y = (chr_idx == y_code);
        is_mt = (chr_idx == mt_code);
        is_haploid_nonmt = IsSet(cip->haploid_mask, chr_idx) && (!is_mt);
      }
      // todo: Multiallelic -> two-specific-alleles downcode.
      // This is pretty straightforward if we're just saving hardcalls:
      // with 1 copy of one allele and zero copies of the other allele, we
      // default to saving a missing call (in the diploid case).
      // If dosages are involved, things are a bit less obvious: what if the
      // unincluded alleles have a total dosage of 0.1?  0.5?  It'll be
      // necessary to define a new flag allowing this threshold to be
      // configured.
      // I'm currently inclined to set unincluded dosage >= 0.5 to missing, and
      // otherwise the dosages are scaled up to sum to 2.
      // (Note that the multiallelic split operation won't work this way; it
      // has to use the convention that REF = anything other than the current
      // ALT allele.  Probably also want to support that here.)
      if (!hard_call_halfdist) {
        // if multiallelic:
        //   if split: call PgrGet1()
        //   otherwise, if erase-alt2+: call PgrGet2()
        //   otherwise, error out
        PglErr reterr;
        if (!write_allele_permute_iter) {
          reterr = PgrGet(sample_include, pssi, sample_ct, variant_uidx, pgrp, genovec);
        } else {
          const uint32_t allele_idx0 = write_allele_permute_iter[write_idx * 2];
          uint32_t allele_idx1 = write_allele_permute_iter[write_idx * 2 + 1];
          if (allele_idx1 == kMissingAlleleCode) {
            allele_idx1 = (allele_idx0 == 0);
          }
          reterr = PgrGet2(sample_include, pssi, sample_ct, variant_uidx, allele_idx0, allele_idx1, pgrp, genovec);
        }
        if (unlikely(reterr)) {
          new_err_info = (S_CAST(uint64_t, variant_uidx) << 32) | S_CAST(uint32_t, reterr);
          goto MakeBedlikeThread_err;
        }
      } else {
        // this isn't fully implemented yet.

        // quasi-bugfix (4 Dec 2017): it's user-hostile to make
        // --hard-call-threshold not apply here.
        uint32_t dosage_ct;
        // if multiallelic:
        //    if split: call PgrGet1D()
        //    otherwise, if allele_permute + erase-alt2+: call PgrGetMD(),
        //      rescale
        //    otherwise, error out
        const PglErr reterr = PgrGetD(sample_include, pssi, sample_ct, variant_uidx, pgrp, genovec, dosage_present, dosage_main, &dosage_ct);
        if (unlikely(reterr)) {
          new_err_info = (S_CAST(uint64_t, variant_uidx) << 32) | S_CAST(uint32_t, reterr);
          goto MakeBedlikeThread_err;
        }
        ApplyHardCallThresh(dosage_present, dosage_main, dosage_ct, hard_call_halfdist, genovec);
      }
      if (set_invalid_haploid_missing && is_haploid_nonmt) {
        if (is_x) {
          SetMaleHetMissing(sex_male_collapsed_interleaved, sample_ctv2, genovec);
        } else {
          // all hets to missing
          SetHetMissing(sample_ctl2, genovec);
          if (is_y) {
            InterleavedSetMissing(sex_female_collapsed_interleaved, sample_ctv2, genovec);
          }
        }
      } else if (set_mixed_mt_missing && is_mt) {
        SetHetMissing(sample_ctl2, genovec);
      } else if (set_me_missing) {
        uint32_t patch_01_ct = 0;
        uint32_t patch_10_ct = 0;
        mendel_error_ct += EraseMendelErrors(fip, sex_male_collapsed, sex_male_collapsed_interleaved, nullptr, sex_female_collapsed_interleaved, sample_ct, male_ct, female_ct, is_x, is_y, is_mt, genovec, &patch_01_ct, nullptr, nullptr, &patch_10_ct, nullptr, nullptr, nullptr, genovec_buf, nullptr);
      }
      while (next_zero_cluster_idx == write_idx) {
        const uint32_t cat_idx = S_CAST(uint32_t, *zero_cluster_entries_iter);
        InterleavedSetMissing(zero_cluster_interleaved_masks[cat_idx], sample_ctv2, genovec);
        ++zero_cluster_entries_iter;
        next_zero_cluster_idx = (*zero_cluster_entries_iter >> 32) - variant_idx_offset;
      }
      if (flip_subset_variants && IsSet(flip_subset_variants, variant_idx_offset + write_idx)) {
        if (unlikely(FlipSubsetBiallelicGenovec(flip_subset_samples_interleaved, &(flip_subset_permute[(variant_idx_offset + write_idx) * 2]), sample_ctv2, genovec))) {
          new_err_info = (S_CAST(uint64_t, variant_uidx) << 32) | S_CAST(uint32_t, kPglRetInconsistentInput);
          goto MakeBedlikeThread_err;
        }
      }
      if (fill_missing_with_ref) {
        if (!is_y) {
          SetMissingRef(sample_ctl2, genovec);
        } else {
          SetMissingRefY(sex_female_collapsed_interleaved, sample_ctv2, genovec);
        }
      }
      if (write_plink1) {
        PgrPlink2ToPlink1InplaceUnsafe(sample_ct, genovec);
      }
      ZeroTrailingNyps(sample_ct, genovec);
      if (!old_sample_idx_to_new) {
        writebuf_iter = memcpyua(writebuf_iter, genovec, sample_ct4);
      } else {
        GenovecPermute(genovec, old_sample_idx_to_new, sample_ct, writebuf_iter);
        writebuf_iter = &(writebuf_iter[sample_ct4]);
      }
    }
    parity = 1 - parity;
    variant_idx_offset += cur_block_write_ct;
    while (0) {
    MakeBedlikeThread_err:
      UpdateU64IfSmaller(new_err_info, &ctx->err_info);
    }
  } while (!THREAD_BLOCK_FINISH(arg));
  if (ctx->thread_mendel_error_cts) {
    ctx->thread_mendel_error_cts[tidx] = mendel_error_ct;
  }
  THREAD_RETURN;
}

// initialized mcp fields: cip, fip, sex_male_collapsed,
// sex_male_collapsed_interleaved, sex_female_collapsed_interleaved,
// write_allele_permute, flip_subset_*, raw_sample_ct, sample_ct, male_ct,
// female_ct, plink2_write_flags
PglErr MakeBedlikeMain(const uintptr_t* sample_include, const uint32_t* new_sample_idx_to_old, const uintptr_t* variant_include, uint32_t raw_variant_ct, uint32_t variant_ct, uint32_t max_thread_ct, uint32_t hard_call_thresh, MakePlink2Flags make_plink2_flags, uintptr_t pgr_alloc_cacheline_ct, PgenFileInfo* pgfip, MakeCommon* mcp, char* outname, char* outname_end) {
  FILE* outfile = nullptr;
  PglErr reterr = kPglRetSuccess;
  ThreadGroup tg;
  PreinitThreads(&tg);
  MakeBedlikeCtx ctx;
  {
    assert(variant_ct);
    const uint32_t sample_ct = mcp->sample_ct;
    assert(sample_ct);
    if (make_plink2_flags & kfMakePlink2MMask) {
      logerrputs("Error: Multiallelic-split fixed-width output is not implemented yet.\n");
      reterr = kPglRetNotYetSupported;
      goto MakeBedlikeMain_ret_1;
    }
    // fixed-width
    const uint32_t make_pgen = make_plink2_flags & kfMakePgen;
    if (make_pgen) {
      snprintf(outname_end, kMaxOutfnameExtBlen, ".pgen");
    } else {
      snprintf(outname_end, kMaxOutfnameExtBlen, ".bed");
    }
    if (unlikely(fopen_checked(outname, FOPEN_WB, &outfile))) {
      goto MakeBedlikeMain_ret_OPEN_FAIL;
    }
    if (make_pgen) {
      fwrite_unlocked("l\x1b\x02", 3, 1, outfile);
      fwrite_unlocked(&variant_ct, 4, 1, outfile);
      fwrite_unlocked(&sample_ct, 4, 1, outfile);
      if (!pgfip->nonref_flags) {
        const PgenGlobalFlags gflags = pgfip->gflags;
        uint32_t uii = 64;
        if (gflags & kfPgenGlobalAllNonref) {
          uii = 128;
        }
        putc_unlocked(uii, outfile);
      } else {
        putc_unlocked(192, outfile);
        const uintptr_t* write_nonref_flags = pgfip->nonref_flags;
        if (variant_ct != raw_variant_ct) {
          // nonref_flags is indexed by raw variant index
          uintptr_t* subsetted_nonref_flags;
          if (unlikely(bigstack_alloc_w(BitCtToWordCt(variant_ct), &subsetted_nonref_flags))) {
            goto MakeBedlikeMain_ret_NOMEM;
          }
          CopyBitarrSubset(pgfip->nonref_flags, variant_include, variant_ct, subsetted_nonref_flags);
          write_nonref_flags = subsetted_nonref_flags;
        }
        fwrite_unlocked(write_nonref_flags, DivUp(variant_ct, CHAR_BIT), 1, outfile);
      }
      if (unlikely(ferror_unlocked(outfile))) {
        goto MakeBedlikeMain_ret_WRITE_FAIL;
      }
    } else {
      if (unlikely(fwrite_checked("l\x1b\x01", 3, outfile))) {
        goto MakeBedlikeMain_ret_WRITE_FAIL;
      }
    }
    logprintfww5("Writing %s ... ", outname);
    fputs("0%", stdout);
    fflush(stdout);
    uint32_t pct = 0;
    const uint32_t raw_sample_ct = mcp->raw_sample_ct;
    const uint32_t raw_sample_ctl = BitCtToWordCt(raw_sample_ct);
    const uintptr_t sample_ct4 = NypCtToByteCt(sample_ct);
    if (unlikely(bigstack_alloc_u32(raw_sample_ctl, &ctx.sample_include_cumulative_popcounts))) {
      goto MakeBedlikeMain_ret_NOMEM;
    }
    FillCumulativePopcounts(sample_include, raw_sample_ctl, ctx.sample_include_cumulative_popcounts);
    // tried more threads, pointless since this is too I/O-bound
    // (exception: reordering samples)
    uint32_t calc_thread_ct = (max_thread_ct > 2)? (max_thread_ct - 1) : max_thread_ct;
    ctx.old_sample_idx_to_new = nullptr;
    if (!new_sample_idx_to_old) {
      // Without BMI2 instructions, subsetting is most expensive with
      // sample_ct near 2/3 of raw_sample_ct; up to ~7 compute threads are
      // useful in that case.  (See CopyNyparrNonemptySubset().)
      // With them, 1-2 compute threads appear to suffice.
#ifdef USE_AVX2
      const uint32_t calc_thread_max = 2;
#else
      uint64_t numer;
      if (sample_ct * (3 * k1LU) <= raw_sample_ct * (2 * k1LU)) {
        numer = sample_ct * (9 * k1LU);
      } else {
        numer = (raw_sample_ct - sample_ct) * (18 * k1LU);
      }
      const uint32_t calc_thread_max = 1 + (numer / raw_sample_ct);
#endif
      if (calc_thread_max < calc_thread_ct) {
        calc_thread_ct = calc_thread_max;
      }
    } else {
      uint32_t* old_sample_idx_to_new;
      if (unlikely(bigstack_alloc_u32(raw_sample_ct, &old_sample_idx_to_new))) {
        goto MakeBedlikeMain_ret_NOMEM;
      }
      if (sample_ct == raw_sample_ct) {
        for (uint32_t new_sample_idx = 0; new_sample_idx != sample_ct; ++new_sample_idx) {
          old_sample_idx_to_new[new_sample_idx_to_old[new_sample_idx]] = new_sample_idx;
        }
      } else {
        for (uint32_t new_sample_idx = 0; new_sample_idx != sample_ct; ++new_sample_idx) {
          const uint32_t old_sample_uidx = new_sample_idx_to_old[new_sample_idx];
          old_sample_idx_to_new[RawToSubsettedPos(sample_include, ctx.sample_include_cumulative_popcounts, old_sample_uidx)] = new_sample_idx;
        }
      }
      ctx.old_sample_idx_to_new = old_sample_idx_to_new;
    }

    if (make_plink2_flags & kfMakeBed) {
      mcp->plink2_write_flags |= kfPlink2WritePlink1;
    }

    mcp->hard_call_halfdist = 0;
    if ((hard_call_thresh != UINT32_MAX) && (pgfip->gflags & (kfPgenGlobalDosagePresent | kfPgenGlobalDosagePhasePresent))) {
      mcp->hard_call_halfdist = kDosage4th - hard_call_thresh;
    }
    ctx.thread_genovec_bufs = nullptr;
    ctx.thread_mendel_error_cts = nullptr;
    uintptr_t thread_xalloc_cacheline_ct = 0;
    if (make_plink2_flags & kfMakePlink2SetMeMissing) {
      if (unlikely(bigstack_alloc_wp(calc_thread_ct, &ctx.thread_genovec_bufs) ||
                   bigstack_alloc_u64(calc_thread_ct, &ctx.thread_mendel_error_cts))) {
        goto MakeBedlikeMain_ret_NOMEM;
      }
      thread_xalloc_cacheline_ct += NypCtToCachelineCt(sample_ct + mcp->family_info.duo_exists);
    }
    uintptr_t bytes_left = bigstack_left();
    if (unlikely(bytes_left < kCacheline)) {
      goto MakeBedlikeMain_ret_NOMEM;
    }
    bytes_left -= kCacheline;  // defend against adverse per-variant-alloc rounding
    STD_ARRAY_DECL(unsigned char*, 2, main_loadbufs);
    ctx.dosage_presents = nullptr;
    ctx.dosage_mains = nullptr;
    uint32_t read_block_size;
    if (unlikely(PgenMtLoadInit(variant_include, sample_ct, variant_ct, bigstack_left(), pgr_alloc_cacheline_ct, thread_xalloc_cacheline_ct, 2 * sample_ct4, 0, pgfip, &calc_thread_ct, &ctx.genovecs, nullptr, nullptr, nullptr, mcp->hard_call_halfdist? (&ctx.dosage_presents) : nullptr, mcp->hard_call_halfdist? (&ctx.dosage_mains) : nullptr, nullptr, nullptr, &read_block_size, nullptr, main_loadbufs, &ctx.pgr_ptrs, &ctx.read_variant_uidx_starts))) {
      goto MakeBedlikeMain_ret_NOMEM;
    }
    if (ctx.thread_genovec_bufs) {
      for (uint32_t tidx = 0; tidx != calc_thread_ct; ++tidx) {
        unsigned char* cur_alloc = S_CAST(unsigned char*, bigstack_alloc_raw(thread_xalloc_cacheline_ct * kCacheline));
        ctx.thread_genovec_bufs[tidx] = R_CAST(uintptr_t*, cur_alloc);
        // cur_alloc = &(cur_alloc[geno_vec_ct * kBytesPerVec]);
      }
    }
    if (unlikely(bigstack_alloc_uc(sample_ct4 * read_block_size, &(ctx.writebufs[0])) ||
                 bigstack_alloc_uc(sample_ct4 * read_block_size, &(ctx.writebufs[1])))) {
      assert(0);
      goto MakeBedlikeMain_ret_NOMEM;
    }
    if (unlikely(SetThreadCt(calc_thread_ct, &tg))) {
      goto MakeBedlikeMain_ret_NOMEM;
    }

    ctx.variant_include = variant_include;
    mcp->sample_include = sample_include;
    mcp->sample_ct = sample_ct;
    ctx.mcp = mcp;
    ctx.err_info = (~0LLU) << 32;
    SetThreadFuncAndData(MakeBedlikeThread, &ctx, &tg);

    // Main workflow:
    // 1. Set n=0, load/skip block 0
    //
    // 2. Spawn threads processing block n
    // 3. If n>0, write results for block (n-1)
    // 4. Increment n by 1
    // 5. Load/skip block n unless eof
    // 6. Join threads
    // 7. Goto step 2 unless eof
    //
    // 8. Write results for last block
    uint32_t parity = 0;
    uint32_t read_block_idx = 0;
    uint32_t prev_variant_idx = 0;
    uint32_t next_print_variant_idx = (variant_ct + 99) / 100;
    for (uint32_t variant_idx = 0; ; ) {
      const uint32_t cur_block_write_ct = MultireadNonempty(variant_include, &tg, raw_variant_ct, read_block_size, pgfip, &read_block_idx, &reterr);
      if (unlikely(reterr)) {
        goto MakeBedlikeMain_ret_PGR_FAIL;
      }
      if (variant_idx) {
        JoinThreads(&tg);
        reterr = S_CAST(PglErr, ctx.err_info);
        if (unlikely(reterr)) {
          // this should only be possible in MakePgenRobust()
          assert(reterr != kPglRetWriteFail);

          if (reterr == kPglRetInconsistentInput) {
            logputs("\n");
            logerrprintfww("Error: --flip-subset: Cannot flip (0-based) variant #%u.\n", S_CAST(uint32_t, ctx.err_info >> 32));
          } else {
            PgenErrPrintNV(reterr, ctx.err_info >> 32);
          }
          goto MakeBedlikeMain_ret_1;
        }
      }
      if (!IsLastBlock(&tg)) {
        ctx.cur_block_write_ct = cur_block_write_ct;
        ComputeUidxStartPartition(variant_include, cur_block_write_ct, calc_thread_ct, read_block_idx * read_block_size, ctx.read_variant_uidx_starts);
        PgrCopyBaseAndOffset(pgfip, calc_thread_ct, ctx.pgr_ptrs);
        if (variant_idx + cur_block_write_ct == variant_ct) {
          DeclareLastThreadBlock(&tg);
        }
        if (unlikely(SpawnThreads(&tg))) {
          goto MakeBedlikeMain_ret_THREAD_CREATE_FAIL;
        }
      }
      parity = 1 - parity;
      if (variant_idx) {
        // write *previous* block results
        if (unlikely(fwrite_checked(ctx.writebufs[parity], (variant_idx - prev_variant_idx) * sample_ct4, outfile))) {
          goto MakeBedlikeMain_ret_WRITE_FAIL;
        }
        if (variant_idx == variant_ct) {
          break;
        }
        if (variant_idx >= next_print_variant_idx) {
          if (pct > 10) {
            putc_unlocked('\b', stdout);
          }
          pct = (variant_idx * 100LLU) / variant_ct;
          printf("\b\b%u%%", pct++);
          fflush(stdout);
          next_print_variant_idx = (pct * S_CAST(uint64_t, variant_ct) + 99) / 100;
        }
        prev_variant_idx = variant_idx;
      }
      ++read_block_idx;
      variant_idx += cur_block_write_ct;
      // crucially, this is independent of the PgenReader block_base pointers
      pgfip->block_base = main_loadbufs[parity];
    }
    if (unlikely(fclose_null(&outfile))) {
      goto MakeBedlikeMain_ret_WRITE_FAIL;
    }
    if (pct > 10) {
      putc_unlocked('\b', stdout);
    }
    fputs("\b\b", stdout);
    logputs("done.\n");
    if (ctx.thread_mendel_error_cts) {
      uint64_t mendel_error_ct = ctx.thread_mendel_error_cts[0];
      for (uint32_t tidx = 1; tidx != calc_thread_ct; ++tidx) {
        mendel_error_ct += ctx.thread_mendel_error_cts[tidx];
      }
      logprintf("--set-me-missing: %" PRIu64 " Mendel error%s addressed.\n", mendel_error_ct, (mendel_error_ct == 1)? "" : "s");
    }
    // BigstackReset(bigstack_mark);
  }
  while (0) {
  MakeBedlikeMain_ret_NOMEM:
    reterr = kPglRetNomem;
    break;
  MakeBedlikeMain_ret_OPEN_FAIL:
    reterr = kPglRetOpenFail;
    break;
  MakeBedlikeMain_ret_PGR_FAIL:
    PgenErrPrintN(reterr);
    break;
  MakeBedlikeMain_ret_WRITE_FAIL:
    reterr = kPglRetWriteFail;
    break;
  MakeBedlikeMain_ret_THREAD_CREATE_FAIL:
    reterr = kPglRetThreadCreateFail;
    break;
  }
 MakeBedlikeMain_ret_1:
  CleanupThreads(&tg);
  fclose_cond(outfile);
  // parent will free memory
  return reterr;
}

// ***** --make-pgen multiallelic dosage support *****

// Rare-alt dosage (or dosage-phase) entries in PgenVariant form: samples in
// present, their entry counts in cts, and their (allele code, value) pairs
// concatenated in sample order.  vals holds int16s for dosage-phase entries.
typedef struct RareAltListStruct {
  uintptr_t* present;
  unsigned char* cts;
  AlleleCode* codes;
  uint16_t* vals;
  uint32_t sample_ct;
  uint32_t entry_ct;
} RareAltList;

// Per-thread workspace.  lists[0..1] hold dosage entries and lists[2..3]
// dosage-phase entries; each pair is double-buffered so that allele remapping
// can read one and write the other.
typedef struct MakeMultidosageBufsStruct {
  RareAltList lists[4];
  unsigned char* dense_cts;  // sample_ct
  uint32_t* offsets;  // sample_ct
  uintptr_t* genovec_snapshot;  // sample_ct nyps
  uintptr_t* bitvec_tmp;  // sample_ct bits
  // for --hard-call-threshold etc.
  AlleleCode* wide_codes;  // 2 * sample_ct, plus padding
  uintptr_t* patch_01_set;
  AlleleCode* patch_01_vals;
  uintptr_t* patch_10_set;
  AlleleCode* patch_10_vals;
} MakeMultidosageBufs;

static uintptr_t RareAltListCachelineCt(uint32_t sample_ct, uint64_t entry_ct) {
  return BitCtToCachelineCt(sample_ct) + DivUp(sample_ct, kCacheline) + DivUpU64(entry_ct, kCacheline) + DivUpU64(2 * entry_ct, kCacheline);
}

static uintptr_t MakeMultidosageBufsCachelineCt(uint32_t sample_ct, uint32_t max_allele_ct, uint32_t dphase_present) {
  const uint64_t entry_ct = S_CAST(uint64_t, sample_ct) * MINV(max_allele_ct - 2, 255);
  return 2 * (1 + dphase_present) * RareAltListCachelineCt(sample_ct, entry_ct) + DivUp(sample_ct, kCacheline) + Int32CtToCachelineCt(sample_ct) + NypCtToCachelineCt(sample_ct) + BitCtToCachelineCt(sample_ct) + DivUp(2 * sample_ct + 8, kCacheline) + 2 * BitCtToCachelineCt(sample_ct) + DivUp(sample_ct, kCacheline) + DivUp(2 * sample_ct, kCacheline);
}

// Caller must have verified that MakeMultidosageBufsCachelineCt() cachelines
// are available.
static void AllocMakeMultidosageBufs(uint32_t sample_ct, uint32_t max_allele_ct, uint32_t dphase_present, MakeMultidosageBufs* bufsp) {
  const uint64_t entry_ct = S_CAST(uint64_t, sample_ct) * MINV(max_allele_ct - 2, 255);
  for (uint32_t list_idx = 0; list_idx != 4; ++list_idx) {
    RareAltList* listp = &(bufsp->lists[list_idx]);
    if ((list_idx >= 2) && (!dphase_present)) {
      memset(listp, 0, sizeof(RareAltList));
      continue;
    }
    listp->present = S_CAST(uintptr_t*, bigstack_alloc_raw(BitCtToCachelineCt(sample_ct) * kCacheline));
    listp->cts = S_CAST(unsigned char*, bigstack_alloc_raw(DivUp(sample_ct, kCacheline) * kCacheline));
    listp->codes = S_CAST(AlleleCode*, bigstack_alloc_raw(DivUpU64(entry_ct, kCacheline) * kCacheline));
    listp->vals = S_CAST(uint16_t*, bigstack_alloc_raw(DivUpU64(2 * entry_ct, kCacheline) * kCacheline));
    listp->sample_ct = 0;
    listp->entry_ct = 0;
  }
  bufsp->dense_cts = S_CAST(unsigned char*, bigstack_alloc_raw(DivUp(sample_ct, kCacheline) * kCacheline));
  bufsp->offsets = S_CAST(uint32_t*, bigstack_alloc_raw(Int32CtToCachelineCt(sample_ct) * kCacheline));
  bufsp->genovec_snapshot = S_CAST(uintptr_t*, bigstack_alloc_raw(NypCtToCachelineCt(sample_ct) * kCacheline));
  bufsp->bitvec_tmp = S_CAST(uintptr_t*, bigstack_alloc_raw(BitCtToCachelineCt(sample_ct) * kCacheline));
  // GenoarrLookup256x2bx4() writes whole groups of 4 samples.
  bufsp->wide_codes = S_CAST(AlleleCode*, bigstack_alloc_raw(DivUp(2 * sample_ct + 8, kCacheline) * kCacheline));
  bufsp->patch_01_set = S_CAST(uintptr_t*, bigstack_alloc_raw(BitCtToCachelineCt(sample_ct) * kCacheline));
  bufsp->patch_10_set = S_CAST(uintptr_t*, bigstack_alloc_raw(BitCtToCachelineCt(sample_ct) * kCacheline));
  bufsp->patch_01_vals = S_CAST(AlleleCode*, bigstack_alloc_raw(DivUp(sample_ct, kCacheline) * kCacheline));
  bufsp->patch_10_vals = S_CAST(AlleleCode*, bigstack_alloc_raw(DivUp(2 * sample_ct, kCacheline) * kCacheline));
}

// Parses one rare-alt track pair in PgrGetRaw()'s format (see
// pgenlib_read.h) into *listp, aliasing the load buffer.  Returns the end of
// the pair.
static uintptr_t* ParseRawRareAlt(uintptr_t* iter, uint32_t raw_sample_ct, RareAltList* listp) {
  const uintptr_t entry_ct = iter[0];
  iter = &(iter[kWordsPerVec]);
  listp->present = iter;
  listp->sample_ct = PopcountWords(iter, BitCtToWordCt(raw_sample_ct));
  listp->entry_ct = entry_ct;
  iter = &(iter[BitCtToAlignedWordCt(raw_sample_ct)]);
  listp->codes = R_CAST(AlleleCode*, iter);
  iter = &(iter[kWordsPerVec * DivUp(entry_ct, kBytesPerVec)]);
  listp->vals = R_CAST(uint16_t*, iter);
  iter = &(iter[kWordsPerVec * DivUp(2 * entry_ct, kBytesPerVec)]);
  listp->cts = R_CAST(unsigned char*, iter);
  return &(iter[kWordsPerVec * DivUp(listp->sample_ct, kBytesPerVec)]);
}

// Copies the entries of the samples in sample_include (raw indexes; nullptr =
// all), in the order given by old_sample_uidx_to_new (nullptr = unchanged).
static void CopyRareAltSubset(const RareAltList* srcp, const uintptr_t* sample_include, const uint32_t* old_sample_uidx_to_new, uint32_t sample_ct, unsigned char* dense_cts, uint32_t* offsets, RareAltList* dstp) {
  memset(dense_cts, 0, sample_ct);
  // Pass 1: entry counts by new sample index.
  uintptr_t sample_uidx_base = 0;
  uintptr_t cur_bits = srcp->present[0];
  uint32_t rank_widx = 0;
  uint32_t rank_base = 0;
  for (uint32_t src_idx = 0; src_idx != srcp->sample_ct; ++src_idx) {
    const uintptr_t sample_uidx = BitIter1(srcp->present, &sample_uidx_base, &cur_bits);
    if (sample_include && (!IsSet(sample_include, sample_uidx))) {
      continue;
    }
    uint32_t new_idx = sample_uidx;
    if (old_sample_uidx_to_new) {
      new_idx = old_sample_uidx_to_new[sample_uidx];
    } else if (sample_include) {
      const uint32_t widx = sample_uidx / kBitsPerWord;
      for (; rank_widx != widx; ++rank_widx) {
        rank_base += PopcountWord(sample_include[rank_widx]);
      }
      new_idx = rank_base + PopcountWord(bzhi(sample_include[widx], sample_uidx % kBitsPerWord));
    }
    dense_cts[new_idx] = srcp->cts[src_idx];
  }
  // Pass 2: present bitarray, packed counts, and offsets.
  ZeroWArr(BitCtToWordCt(sample_ct), dstp->present);
  uint32_t dst_sample_ct = 0;
  uint32_t entry_offset = 0;
  for (uint32_t new_idx = 0; new_idx != sample_ct; ++new_idx) {
    const uint32_t cur_ct = dense_cts[new_idx];
    if (cur_ct) {
      SetBit(new_idx, dstp->present);
      dstp->cts[dst_sample_ct++] = cur_ct;
      offsets[new_idx] = entry_offset;
      entry_offset += cur_ct;
    }
  }
  dstp->sample_ct = dst_sample_ct;
  dstp->entry_ct = entry_offset;
  // Pass 3: entries.
  sample_uidx_base = 0;
  cur_bits = srcp->present[0];
  rank_widx = 0;
  rank_base = 0;
  uint32_t src_entry_offset = 0;
  for (uint32_t src_idx = 0; src_idx != srcp->sample_ct; ++src_idx) {
    const uintptr_t sample_uidx = BitIter1(srcp->present, &sample_uidx_base, &cur_bits);
    const uint32_t cur_ct = srcp->cts[src_idx];
    if ((!sample_include) || IsSet(sample_include, sample_uidx)) {
      uint32_t new_idx = sample_uidx;
      if (old_sample_uidx_to_new) {
        new_idx = old_sample_uidx_to_new[sample_uidx];
      } else if (sample_include) {
        const uint32_t widx = sample_uidx / kBitsPerWord;
        for (; rank_widx != widx; ++rank_widx) {
          rank_base += PopcountWord(sample_include[rank_widx]);
        }
        new_idx = rank_base + PopcountWord(bzhi(sample_include[widx], sample_uidx % kBitsPerWord));
      }
      const uint32_t dst_entry_offset = offsets[new_idx];
      memcpy(&(dstp->codes[dst_entry_offset]), &(srcp->codes[src_entry_offset]), cur_ct * sizeof(AlleleCode));
      memcpy(&(dstp->vals[dst_entry_offset]), &(srcp->vals[src_entry_offset]), cur_ct * sizeof(int16_t));
    }
    src_entry_offset += cur_ct;
  }
}

// Drops (in place) the entries of samples not in keep; keep == nullptr drops
// everything.
static void FilterRareAlt(const uintptr_t* keep, uint32_t sample_ct, RareAltList* listp) {
  if (!listp->sample_ct) {
    return;
  }
  if (!keep) {
    ZeroWArr(BitCtToWordCt(sample_ct), listp->present);
    listp->sample_ct = 0;
    listp->entry_ct = 0;
    return;
  }
  uintptr_t sample_idx_base = 0;
  uintptr_t cur_bits = listp->present[0];
  uint32_t read_entry_offset = 0;
  uint32_t write_idx = 0;
  uint32_t write_entry_offset = 0;
  const uint32_t read_sample_ct = listp->sample_ct;
  for (uint32_t read_idx = 0; read_idx != read_sample_ct; ++read_idx) {
    const uintptr_t sample_idx = BitIter1(listp->present, &sample_idx_base, &cur_bits);
    const uint32_t cur_ct = listp->cts[read_idx];
    if (IsSet(keep, sample_idx)) {
      listp->cts[write_idx++] = cur_ct;
      memmove(&(listp->codes[write_entry_offset]), &(listp->codes[read_entry_offset]), cur_ct * sizeof(AlleleCode));
      memmove(&(listp->vals[write_entry_offset]), &(listp->vals[read_entry_offset]), cur_ct * sizeof(int16_t));
      write_entry_offset += cur_ct;
    } else {
      ClearBit(sample_idx, listp->present);
    }
    read_entry_offset += cur_ct;
  }
  listp->sample_ct = write_idx;
  listp->entry_ct = write_entry_offset;
}

// Sequential reader for a RareAltList, for samples visited in increasing
// order.
typedef struct RareAltCursorStruct {
  const RareAltList* listp;
  uintptr_t sample_idx_base;
  uintptr_t cur_bits;
  uint32_t list_idx;
  uint32_t entry_offset;
  uint32_t next_sample_idx;  // UINT32_MAX when exhausted
} RareAltCursor;

static void RareAltCursorAdvance(RareAltCursor* rcp) {
  const RareAltList* listp = rcp->listp;
  if (rcp->list_idx == listp->sample_ct) {
    rcp->next_sample_idx = UINT32_MAX;
    return;
  }
  rcp->next_sample_idx = BitIter1(listp->present, &(rcp->sample_idx_base), &(rcp->cur_bits));
}

static void RareAltCursorInit(const RareAltList* listp, RareAltCursor* rcp) {
  rcp->listp = listp;
  rcp->sample_idx_base = 0;
  rcp->cur_bits = listp->sample_ct? listp->present[0] : 0;
  rcp->list_idx = 0;
  rcp->entry_offset = 0;
  RareAltCursorAdvance(rcp);
}

// Returns sample_idx's entry count, and points *codes_ptr/*vals_ptr at its
// entries.
static uint32_t RareAltCursorGet(uint32_t sample_idx, RareAltCursor* rcp, const AlleleCode** codes_ptr, const uint16_t** vals_ptr) {
  if (rcp->next_sample_idx != sample_idx) {
    return 0;
  }
  const RareAltList* listp = rcp->listp;
  const uint32_t cur_ct = listp->cts[rcp->list_idx];
  *codes_ptr = &(listp->codes[rcp->entry_offset]);
  *vals_ptr = &(listp->vals[rcp->entry_offset]);
  rcp->list_idx += 1;
  rcp->entry_offset += cur_ct;
  RareAltCursorAdvance(rcp);
  return cur_ct;
}

// Appends one sample's entries to *listp; (codes, vals) pairs must be sorted
// by code.
static void RareAltAppend(uint32_t sample_idx, const uint32_t* codes, const int32_t* vals, uint32_t ct, RareAltList* listp) {
  if (!ct) {
    return;
  }
  SetBit(sample_idx, listp->present);
  listp->cts[listp->sample_ct++] = ct;
  for (uint32_t uii = 0; uii != ct; ++uii) {
    listp->codes[listp->entry_ct] = codes[uii];
    listp->vals[listp->entry_ct] = S_CAST(uint16_t, vals[uii]);
    listp->entry_ct += 1;
  }
}

// Maps one sample's per-allele values (allele codes in read space) to write
// space, returning the write-space ref value; the rare-alt (write code >= 2)
// nonzero values are returned sorted by code in out_codes/out_vals.
// Returns UINT32_MAX in *out_ct_ptr if a nonzero value maps to a dropped
// allele.
static int32_t RemapAlleleVals(const uint32_t* read_codes, const int32_t* read_vals, uint32_t ct, const AlleleCode* remap, uint32_t* out_codes, int32_t* out_vals, uint32_t* out_ct_ptr) {
  int32_t ref_val = 0;
  uint32_t out_ct = 0;
  for (uint32_t uii = 0; uii != ct; ++uii) {
    const int32_t cur_val = read_vals[uii];
    if (!cur_val) {
      continue;
    }
    const uint32_t write_code = remap[read_codes[uii]];
    if (write_code == kMissingAlleleCode) {
      *out_ct_ptr = UINT32_MAX;
      return 0;
    }
    if (!write_code) {
      ref_val = cur_val;
    } else if (write_code >= 2) {
      // insertion sort; out_ct is at most 255
      uint32_t pos = out_ct++;
      while (pos && (out_codes[pos - 1] > write_code)) {
        out_codes[pos] = out_codes[pos - 1];
        out_vals[pos] = out_vals[pos - 1];
        --pos;
      }
      out_codes[pos] = write_code;
      out_vals[pos] = cur_val;
    }
  }
  *out_ct_ptr = out_ct;
  return ref_val;
}

// Applies an allele permutation to a multiallelic variant's dosages:
// dosage_main and dphase_delta values are rewritten in place, and the
// rare-alt lists are rebuilt from *md_srcp/*mdp_srcp into *md_dstp/*mdp_dstp.
// remap[read allele index] is the write allele index, or kMissingAlleleCode
// for a dropped allele (which must have no dosage).
// If remap_samples is non-null, only those samples are remapped; the others
// keep their values.  Every rare-alt list entry must belong to a sample in
// dosage_present (resp. dphase_present).
static BoolErr RemapMultiallelicDosages(const uintptr_t* dosage_present, const uintptr_t* dphase_present, const uintptr_t* remap_samples, const AlleleCode* remap, uint32_t sample_ct, uint32_t dosage_ct, uint32_t dphase_ct, const RareAltList* md_srcp, const RareAltList* mdp_srcp, Dosage* dosage_main, SDosage* dphase_delta, RareAltList* md_dstp, RareAltList* mdp_dstp) {
  ZeroWArr(BitCtToWordCt(sample_ct), md_dstp->present);
  md_dstp->sample_ct = 0;
  md_dstp->entry_ct = 0;
  if (dphase_ct) {
    ZeroWArr(BitCtToWordCt(sample_ct), mdp_dstp->present);
    mdp_dstp->sample_ct = 0;
    mdp_dstp->entry_ct = 0;
  }
  RareAltCursor md_cursor;
  RareAltCursor mdp_cursor;
  RareAltCursorInit(md_srcp, &md_cursor);
  if (dphase_ct) {
    RareAltCursorInit(mdp_srcp, &mdp_cursor);
  }
  // read alleles 0, 1, and up to 255 rare alts
  uint32_t read_codes[257];
  int32_t read_vals[257];
  uint32_t write_codes[257];
  int32_t write_vals[257];
  uintptr_t sample_idx_base = 0;
  uintptr_t cur_bits = dosage_present[0];
  uint32_t dphase_idx = 0;
  for (uint32_t dosage_idx = 0; dosage_idx != dosage_ct; ++dosage_idx) {
    const uintptr_t sample_idx = BitIter1(dosage_present, &sample_idx_base, &cur_bits);
    const AlleleCode* rare_codes;
    const uint16_t* rare_vals;
    uint32_t rare_ct = RareAltCursorGet(sample_idx, &md_cursor, &rare_codes, &rare_vals);
    const uint32_t dphase_here = dphase_ct && IsSet(dphase_present, sample_idx);
    if (remap_samples && (!IsSet(remap_samples, sample_idx))) {
      // Copy the entries unchanged.
      for (uint32_t pass = 0; pass != 1 + dphase_here; ++pass) {
        if (pass) {
          rare_ct = RareAltCursorGet(sample_idx, &mdp_cursor, &rare_codes, &rare_vals);
          ++dphase_idx;
        }
        for (uint32_t uii = 0; uii != rare_ct; ++uii) {
          write_codes[uii] = rare_codes[uii];
          write_vals[uii] = rare_vals[uii];
        }
        RareAltAppend(sample_idx, write_codes, write_vals, rare_ct, pass? mdp_dstp : md_dstp);
      }
      continue;
    }
    const int32_t main_dosage = dosage_main[dosage_idx];
    int32_t alt1_dosage = main_dosage;
    for (uint32_t uii = 0; uii != rare_ct; ++uii) {
      read_codes[2 + uii] = rare_codes[uii];
      read_vals[2 + uii] = rare_vals[uii];
      alt1_dosage -= rare_vals[uii];
    }
    read_codes[0] = 0;
    read_vals[0] = kDosageMax - main_dosage;
    read_codes[1] = 1;
    read_vals[1] = alt1_dosage;
    uint32_t write_ct;
    const int32_t write_ref_dosage = RemapAlleleVals(read_codes, read_vals, rare_ct + 2, remap, write_codes, write_vals, &write_ct);
    if (unlikely(write_ct == UINT32_MAX)) {
      return 1;
    }
    dosage_main[dosage_idx] = kDosageMax - write_ref_dosage;
    RareAltAppend(sample_idx, write_codes, write_vals, write_ct, md_dstp);
    if (dphase_here) {
      // Deltas sum to zero over all alleles, so the alt-sum delta is minus
      // the ref delta.
      rare_ct = RareAltCursorGet(sample_idx, &mdp_cursor, &rare_codes, &rare_vals);
      const int32_t main_delta = dphase_delta[dphase_idx];
      int32_t alt1_delta = main_delta;
      for (uint32_t uii = 0; uii != rare_ct; ++uii) {
        const int32_t cur_delta = S_CAST(int16_t, rare_vals[uii]);
        read_codes[2 + uii] = rare_codes[uii];
        read_vals[2 + uii] = cur_delta;
        alt1_delta -= cur_delta;
      }
      read_codes[0] = 0;
      read_vals[0] = -main_delta;
      read_codes[1] = 1;
      read_vals[1] = alt1_delta;
      const int32_t write_ref_delta = RemapAlleleVals(read_codes, read_vals, rare_ct + 2, remap, write_codes, write_vals, &write_ct);
      if (unlikely(write_ct == UINT32_MAX)) {
        return 1;
      }
      dphase_delta[dphase_idx] = -write_ref_delta;
      RareAltAppend(sample_idx, write_codes, write_vals, write_ct, mdp_dstp);
      ++dphase_idx;
    }
  }
  return 0;
}

// 'keep-dosage' (--set-invalid-haploid-missing/--set-mixed-mt-missing) for a
// multiallelic record: sets the heterozygous hardcalls (including altx/alty)
// of the samples in sample_mask (nullptr = all) to missing.  Those samples
// keep their dosages, and the ones without a dosage get one equal to the
// cleared hardcall (one copy of each of its alleles).  The rare-alt dosage
// entries are rebuilt from *md_srcp (whose samples must all be in
// dosage_present) into *md_dstp, and the new patch arrays are written to
// md_bufsp's buffers (with *patch_..._ptr updated to point at them).
static void MultiallelicHetMissingKeepdosage(const uintptr_t* sample_mask, const RareAltList* md_srcp, uint32_t sample_ct, MakeMultidosageBufs* md_bufsp, uintptr_t* genovec, uintptr_t** patch_01_set_ptr, AlleleCode** patch_01_vals_ptr, uintptr_t** patch_10_set_ptr, AlleleCode** patch_10_vals_ptr, uint32_t* patch_01_ct_ptr, uint32_t* patch_10_ct_ptr, uintptr_t* dosage_present, Dosage* dosage_main, uint32_t* dosage_ct_ptr, RareAltList* md_dstp) {
  const uint32_t sample_ctl = BitCtToWordCt(sample_ct);
  AlleleCode* wide_codes = md_bufsp->wide_codes;
  PglMultiallelicSparseToDense(genovec, *patch_01_set_ptr, *patch_01_vals_ptr, *patch_10_set_ptr, *patch_10_vals_ptr, nullptr, sample_ct, *patch_01_ct_ptr, *patch_10_ct_ptr, nullptr, wide_codes);
  // new dosage_main values are staged in offsets[]
  uint32_t* new_dosage_main = md_bufsp->offsets;
  uintptr_t* new_dosage_present = md_bufsp->bitvec_tmp;
  ZeroWArr(sample_ctl, new_dosage_present);
  ZeroWArr(sample_ctl, md_dstp->present);
  md_dstp->sample_ct = 0;
  md_dstp->entry_ct = 0;
  RareAltCursor md_cursor;
  RareAltCursorInit(md_srcp, &md_cursor);
  const uint32_t dosage_ct = *dosage_ct_ptr;
  uint32_t dosage_idx = 0;
  uint32_t new_dosage_ct = 0;
  // one sample's entries: up to 255 rare alts
  uint32_t entry_codes[256];
  int32_t entry_vals[256];
  for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
    AlleleCode* cur_codes = &(wide_codes[2 * sample_idx]);
    const uint32_t is_het = (cur_codes[0] != cur_codes[1]) && (cur_codes[0] != kMissingAlleleCode) && ((!sample_mask) || IsSet(sample_mask, sample_idx));
    if (dosage_ct && IsSet(dosage_present, sample_idx)) {
      const AlleleCode* rare_codes;
      const uint16_t* rare_vals;
      const uint32_t rare_ct = RareAltCursorGet(sample_idx, &md_cursor, &rare_codes, &rare_vals);
      for (uint32_t uii = 0; uii != rare_ct; ++uii) {
        entry_codes[uii] = rare_codes[uii];
        entry_vals[uii] = rare_vals[uii];
      }
      SetBit(sample_idx, new_dosage_present);
      new_dosage_main[new_dosage_ct++] = dosage_main[dosage_idx++];
      RareAltAppend(sample_idx, entry_codes, entry_vals, rare_ct, md_dstp);
    } else if (is_het) {
      // cur_codes[1] > cur_codes[0] >= 0
      uint32_t entry_ct = 0;
      for (uint32_t uii = 0; uii != 2; ++uii) {
        if (cur_codes[uii] >= 2) {
          entry_codes[entry_ct] = cur_codes[uii];
          entry_vals[entry_ct++] = kDosageMid;
        }
      }
      SetBit(sample_idx, new_dosage_present);
      new_dosage_main[new_dosage_ct++] = kDosageMid * (1 + (cur_codes[0] != 0));
      RareAltAppend(sample_idx, entry_codes, entry_vals, entry_ct, md_dstp);
    }
    if (is_het) {
      cur_codes[0] = kMissingAlleleCode;
      cur_codes[1] = kMissingAlleleCode;
    }
  }
  memcpy(dosage_present, new_dosage_present, sample_ctl * sizeof(intptr_t));
  for (uint32_t uii = 0; uii != new_dosage_ct; ++uii) {
    dosage_main[uii] = new_dosage_main[uii];
  }
  *dosage_ct_ptr = new_dosage_ct;
  *patch_01_set_ptr = md_bufsp->patch_01_set;
  *patch_01_vals_ptr = md_bufsp->patch_01_vals;
  *patch_10_set_ptr = md_bufsp->patch_10_set;
  *patch_10_vals_ptr = md_bufsp->patch_10_vals;
  PglMultiallelicDenseToSparse(wide_codes, sample_ct, genovec, *patch_01_set_ptr, *patch_01_vals_ptr, *patch_10_set_ptr, *patch_10_vals_ptr, patch_01_ct_ptr, patch_10_ct_ptr);
}

// Erases the dosages and dosage-phase values of samples whose hardcalls went
// from nonmissing (in old_genovec) to missing (in new_genovec).
static void EraseNewlyMissingDosages(const uintptr_t* old_genovec, const uintptr_t* new_genovec, uint32_t sample_ct, uintptr_t* erase_buf, uint32_t* dosage_ct_ptr, uintptr_t* dosage_present, Dosage* dosage_main, uint32_t* dphase_ct_ptr, uintptr_t* dphase_present, SDosage* dphase_delta) {
  const uint32_t sample_ctl2 = NypCtToWordCt(sample_ct);
  Halfword* erase_buf_alias = DowncastWToHW(erase_buf);
  for (uint32_t widx = 0; widx != sample_ctl2; ++widx) {
    erase_buf_alias[widx] = Pack11ToHalfword(new_genovec[widx]) & (~Pack11ToHalfword(old_genovec[widx]));
  }
  if (sample_ctl2 % 2) {
    erase_buf_alias[sample_ctl2] = 0;
  }
  ZeroTrailingBits(sample_ct, erase_buf);
  EraseDosages(erase_buf, dosage_ct_ptr, dosage_present, dosage_main);
  if (dphase_present) {
    EraseDphases(erase_buf, dphase_ct_ptr, dphase_present, dphase_delta);
  }
}

// --hard-call-threshold, 'fill-missing-from-dosage', and
// --dosage-erase-threshold for a multiallelic record with dosages; see
// plink2_help.cc for the definitions.  (With two alleles, these reduce to the
// biallelic code's rules, except that maximal dosage-phase values are never
// replaced by implicit ones, since that's prohibited with more than two
// alleles.)
// hc_thresh and erase_thresh are distances in dosage units (16384 = one copy),
// or UINT32_MAX when the operation is inactive.  phasepresent may be nullptr
// when no phase information can be present.  Hardcalls are rewritten via the
// patch buffers in *md_bufsp; *patch_*_ptr are updated to point to them.
// --hard-call-threshold, 'fill-missing-from-dosage', and
// --dosage-erase-threshold for a biallelic record with dosages.
// write_phasepresent must be an explicit phased-het set when *is_hphase_ptr
// is set (and non-null whenever phase or dosage-erase processing may need it).
static void ApplyBiallelicDosageCallOps(uint32_t sample_ct, uint32_t hard_call_halfdist, uint32_t fill_missing_from_dosage, uint32_t dosage_erase_halfdist, uintptr_t* write_genovec, uintptr_t* write_phasepresent, uintptr_t* write_phaseinfo, uintptr_t* write_dosagepresent, Dosage* write_dosagevals, uintptr_t* write_dphasepresent, SDosage* write_dphasedeltas, SDosage* tmp_dphasedeltas, uint32_t* is_hphase_ptr, uint32_t* write_dosage_ct_ptr, uint32_t* write_dphase_ct_ptr) {
  const uint32_t sample_ctl = BitCtToWordCt(sample_ct);
  uint32_t is_hphase = *is_hphase_ptr;
  uint32_t write_dosage_ct = *write_dosage_ct_ptr;
  uint32_t write_dphase_ct = *write_dphase_ct_ptr;
  if (write_dphasepresent && is_hphase && (!write_dphase_ct)) {
    // bugfix (29 Apr 2019): write_dphasepresent not guaranteed to be
    // non-null.
    ZeroWArr(sample_ctl, write_dphasepresent);
  }
  if (hard_call_halfdist) {
    if ((!is_hphase) && (!write_dphase_ct)) {
      ApplyHardCallThresh(write_dosagepresent, write_dosagevals, write_dosage_ct, hard_call_halfdist, write_genovec);
    } else {
      if (!is_hphase) {
        ZeroWArr(sample_ctl, write_phasepresent);
      }
      write_dphase_ct = ApplyHardCallThreshPhased(write_dosagepresent, write_dosagevals, write_dosage_ct, hard_call_halfdist, write_genovec, write_phasepresent, write_phaseinfo, write_dphasepresent, write_dphasedeltas, tmp_dphasedeltas);
      is_hphase = !AllWordsAreZero(write_phasepresent, sample_ctl);
    }
  }
  if (fill_missing_from_dosage) {
    if ((!is_hphase) && (!write_dphase_ct)) {
      FillMissingFromBiallelicDosage(write_dosagepresent, write_dosagevals, write_dosage_ct, write_genovec);
    } else {
      if (!is_hphase) {
        ZeroWArr(sample_ctl, write_phasepresent);
      }
      write_dphase_ct = FillMissingFromBiallelicDosagePhased(write_dosagepresent, write_dosagevals, write_dosage_ct, write_genovec, write_phasepresent, write_phaseinfo, write_dphasepresent, write_dphasedeltas);
      is_hphase = !AllWordsAreZero(write_phasepresent, sample_ctl);
    }
  }
  if (dosage_erase_halfdist < kDosage4th) {
    // Hardcall-phase with an implicit dosage-phase value needs no special
    // handling: the phased rule (BiallelicDphaseErasable()) reduces to the
    // unphased one there.
    uint32_t dosage_read_idx = 0;
    uintptr_t sample_widx = 0;
    uintptr_t cur_bits = write_dosagepresent[0];
    uint32_t dosage_write_idx;
    if (!write_dphase_ct) {
      for (; dosage_read_idx != write_dosage_ct; ++dosage_read_idx) {
        const uint32_t sample_uidx_lowbits = BitIter1x(write_dosagepresent, &sample_widx, &cur_bits);
        const uint32_t dosage_int = write_dosagevals[dosage_read_idx];
        const uint32_t halfdist = BiallelicDosageHalfdist(dosage_int);
        if (halfdist >= dosage_erase_halfdist) {
          write_dosagepresent[sample_widx] ^= k1LU << sample_uidx_lowbits;
          break;
        }
      }
      dosage_write_idx = dosage_read_idx;
      while (++dosage_read_idx < write_dosage_ct) {
        const uint32_t sample_uidx_lowbits = BitIter1x(write_dosagepresent, &sample_widx, &cur_bits);
        const uint32_t dosage_int = write_dosagevals[dosage_read_idx];
        const uint32_t halfdist = BiallelicDosageHalfdist(dosage_int);
        if (halfdist < dosage_erase_halfdist) {
          write_dosagevals[dosage_write_idx++] = dosage_int;
        } else {
          write_dosagepresent[sample_widx] ^= k1LU << sample_uidx_lowbits;
        }
      }
    } else {
      // Explicit dosage-phase: see BiallelicDphaseErasable().
      uint32_t dphase_read_idx = 0;
      uintptr_t lowbit = 0;
      for (; dosage_read_idx != write_dosage_ct; ++dosage_read_idx) {
        lowbit = BitIter1y(write_dosagepresent, &sample_widx, &cur_bits);
        const uint32_t dosage_int = write_dosagevals[dosage_read_idx];
        if (!(write_dphasepresent[sample_widx] & lowbit)) {
          // necessary for this to be separate to handle odd
          // dosage_int, missing phase case correctly
          const uint32_t halfdist = BiallelicDosageHalfdist(dosage_int);
          if (halfdist >= dosage_erase_halfdist) {
            break;
          }
        } else {
          const int32_t dphase_delta = write_dphasedeltas[dphase_read_idx++];
          if (BiallelicDphaseErasable(dosage_int + dphase_delta, dosage_int - dphase_delta, dosage_erase_halfdist)) {
            break;
          }
        }
      }
      dosage_write_idx = dosage_read_idx;
      if (dosage_read_idx < write_dosage_ct) {
        uint32_t dphase_write_idx = dphase_read_idx;
        if (write_dphasepresent[sample_widx] & lowbit) {
          --dphase_write_idx;
          write_dphasepresent[sample_widx] ^= lowbit;
        }
        write_dosagepresent[sample_widx] ^= lowbit;
        while (++dosage_read_idx < write_dosage_ct) {
          lowbit = BitIter1y(write_dosagepresent, &sample_widx, &cur_bits);
          const uint32_t dosage_int = write_dosagevals[dosage_read_idx];
          if (!(write_dphasepresent[sample_widx] & lowbit)) {
            const uint32_t halfdist = BiallelicDosageHalfdist(dosage_int);
            if (halfdist < dosage_erase_halfdist) {
              write_dosagevals[dosage_write_idx++] = dosage_int;
            } else {
              write_dosagepresent[sample_widx] ^= lowbit;
            }
          } else {
            const int32_t dphase_delta = write_dphasedeltas[dphase_read_idx++];
            if (!BiallelicDphaseErasable(dosage_int + dphase_delta, dosage_int - dphase_delta, dosage_erase_halfdist)) {
              write_dosagevals[dosage_write_idx++] = dosage_int;
              write_dphasedeltas[dphase_write_idx++] = dphase_delta;
            } else {
              write_dosagepresent[sample_widx] ^= lowbit;
              write_dphasepresent[sample_widx] ^= lowbit;
            }
          }
        }
        write_dphase_ct = dphase_write_idx;
      }
    }
    write_dosage_ct = dosage_write_idx;
  }
  *is_hphase_ptr = is_hphase;
  *write_dosage_ct_ptr = write_dosage_ct;
  *write_dphase_ct_ptr = write_dphase_ct;
}

static void ApplyMultiallelicDosageCallOps(const RareAltList* mdp, const RareAltList* mdpp, uint32_t sample_ct, uint32_t hc_thresh, uint32_t fill_missing, uint32_t erase_thresh, MakeMultidosageBufs* md_bufsp, uintptr_t* genovec, uintptr_t** patch_01_set_ptr, AlleleCode** patch_01_vals_ptr, uintptr_t** patch_10_set_ptr, AlleleCode** patch_10_vals_ptr, uint32_t* patch_01_ct_ptr, uint32_t* patch_10_ct_ptr, uintptr_t* phasepresent, uintptr_t* phaseinfo, uintptr_t* dosage_present, Dosage* dosage_main, uint32_t* dosage_ct_ptr, uintptr_t* dphase_present, SDosage* dphase_delta, uint32_t* dphase_ct_ptr) {
  AlleleCode* wide_codes = md_bufsp->wide_codes;
  PglMultiallelicSparseToDense(genovec, *patch_01_set_ptr, *patch_01_vals_ptr, *patch_10_set_ptr, *patch_10_vals_ptr, nullptr, sample_ct, *patch_01_ct_ptr, *patch_10_ct_ptr, nullptr, wide_codes);
  uintptr_t* erase_map = md_bufsp->bitvec_tmp;
  ZeroWArr(BitCtToWordCt(sample_ct), erase_map);
  uint32_t erase_ct = 0;
  RareAltCursor md_cursor;
  RareAltCursor mdp_cursor;
  RareAltCursorInit(mdp, &md_cursor);
  RareAltCursorInit(mdpp, &mdp_cursor);
  const uint32_t dosage_ct = *dosage_ct_ptr;
  const uint32_t dphase_ct = *dphase_ct_ptr;
  SampleAlleleVals sav;
  uintptr_t sample_idx_base = 0;
  uintptr_t cur_bits = dosage_present[0];
  uint32_t dphase_idx = 0;
  for (uint32_t dosage_idx = 0; dosage_idx != dosage_ct; ++dosage_idx) {
    const uintptr_t sample_idx = BitIter1(dosage_present, &sample_idx_base, &cur_bits);
    // Gather per-allele dosages and deltas.
    const AlleleCode* rare_codes;
    const uint16_t* rare_vals;
    const uint32_t rare_ct = RareAltCursorGet(sample_idx, &md_cursor, &rare_codes, &rare_vals);
    const int32_t main_dosage = dosage_main[dosage_idx];
    sav.codes[0] = 0;
    sav.codes[1] = 1;
    sav.u[0] = kDosageMax - main_dosage;
    sav.u[1] = main_dosage;
    sav.d[0] = 0;
    sav.d[1] = 0;
    for (uint32_t uii = 0; uii != rare_ct; ++uii) {
      sav.codes[2 + uii] = rare_codes[uii];
      sav.u[2 + uii] = rare_vals[uii];
      sav.u[1] -= rare_vals[uii];
      sav.d[2 + uii] = 0;
    }
    sav.ct = rare_ct + 2;
    const uint32_t has_dphase = dphase_ct && IsSet(dphase_present, sample_idx);
    if (has_dphase) {
      const int32_t main_delta = dphase_delta[dphase_idx++];
      sav.d[0] = -main_delta;
      sav.d[1] = main_delta;
      const AlleleCode* dphase_codes;
      const uint16_t* dphase_vals;
      const uint32_t dphase_rare_ct = RareAltCursorGet(sample_idx, &mdp_cursor, &dphase_codes, &dphase_vals);
      // dosage-phase entries are a subset of the dosage entries
      uint32_t entry_idx = 2;
      for (uint32_t uii = 0; uii != dphase_rare_ct; ++uii) {
        while (sav.codes[entry_idx] != dphase_codes[uii]) {
          ++entry_idx;
        }
        const int32_t cur_delta = S_CAST(int16_t, dphase_vals[uii]);
        sav.d[entry_idx] = cur_delta;
        sav.d[1] -= cur_delta;
      }
    }
    // Hardcall updates.
    const uint32_t old_a1 = wide_codes[2 * sample_idx];
    const uint32_t old_a2 = wide_codes[2 * sample_idx + 1];
    uint32_t new_a1 = old_a1;
    uint32_t new_a2 = old_a2;
    if (hc_thresh != UINT32_MAX) {
      const uint32_t dist_x2 = RoundAlleleVals(&sav, &new_a1, &new_a2);
      if (dist_x2 > 2 * hc_thresh) {
        new_a1 = kMissingAlleleCode;
        new_a2 = kMissingAlleleCode;
      }
    }
    if (fill_missing && (new_a1 == kMissingAlleleCode)) {
      uint32_t cand_a1;
      uint32_t cand_a2;
      NearestHardcall(&sav, &cand_a1, &cand_a2);
      // must be consistent with the dosage
      if (HardcallL1Dist(&sav, cand_a1, cand_a2) <= 16384) {
        new_a1 = cand_a1;
        new_a2 = cand_a2;
      }
    }
    if ((new_a1 != old_a1) || (new_a2 != old_a2)) {
      wide_codes[2 * sample_idx] = new_a1;
      wide_codes[2 * sample_idx + 1] = new_a2;
      if (phasepresent) {
        ClearBit(sample_idx, phasepresent);
        if (has_dphase && (new_a1 != new_a2) && (new_a1 != kMissingAlleleCode)) {
          uint32_t phaseinfo_bit;
          if (MultiallelicHetPhased(&sav, new_a1, new_a2, &phaseinfo_bit)) {
            SetBit(sample_idx, phasepresent);
            AssignBit(sample_idx, phaseinfo_bit, phaseinfo);
          }
        }
      }
    }
    // Dosage erasure.
    if (erase_thresh != UINT32_MAX) {
      const uint32_t do_erase = MultiallelicDosageErasable(&sav, has_dphase, erase_thresh);
      if (do_erase) {
        SetBit(sample_idx, erase_map);
        ++erase_ct;
      }
    }
  }
  PglMultiallelicDenseToSparse(wide_codes, sample_ct, genovec, md_bufsp->patch_01_set, md_bufsp->patch_01_vals, md_bufsp->patch_10_set, md_bufsp->patch_10_vals, patch_01_ct_ptr, patch_10_ct_ptr);
  *patch_01_set_ptr = md_bufsp->patch_01_set;
  *patch_01_vals_ptr = md_bufsp->patch_01_vals;
  *patch_10_set_ptr = md_bufsp->patch_10_set;
  *patch_10_vals_ptr = md_bufsp->patch_10_vals;
  if (erase_ct) {
    EraseDosages(erase_map, dosage_ct_ptr, dosage_present, dosage_main);
    if (dphase_ct) {
      EraseDphases(erase_map, dphase_ct_ptr, dphase_present, dphase_delta);
    }
  }
}

// Scans the variants --make-pgen will write for multiallelic dosage records
// (dosage data, and more than two read or write alleles).  Returns the
// largest such allele count, or 0 if there are none.  Also returns the
// largest number of words PgrGetRaw() can append for one variant's rare-alt
// tracks, and the largest total for one write block of kPglVblockSize
// variants.
// new_variant_idx_to_old == nullptr means variants are written in their
// original order.
// With multiallelic split (write_variant_ct > variant_ct), split variants are
// passed to MakePgenThread() as biallelic records, so only the unsplit ones
// count.
// If all_multiallelic is set ('keep-dosage', which can add dosages to
// hardcall-only records), every multiallelic record counts toward the
// returned allele count; the raw sizes still only cover records with
// dosages.
static uint32_t ScanMultiallelicDosages(const uintptr_t* variant_include, const uint32_t* new_variant_idx_to_old, const uintptr_t* allele_idx_offsets, const uintptr_t* write_allele_idx_offsets, const unsigned char* vrtypes, uint32_t raw_sample_ct, uint32_t variant_ct, uint32_t write_variant_ct, uint32_t read_dosage_present, uint32_t dphase_present, uint32_t all_multiallelic, uintptr_t* max_variant_raw_word_ct_ptr, uint64_t* max_vblock_raw_word_ct_ptr) {
  uint32_t max_allele_ct = 0;
  uintptr_t max_variant_raw_word_ct = 0;
  uint64_t max_vblock_raw_word_ct = 0;
  uint64_t cur_vblock_raw_word_ct = 0;
  uintptr_t variant_uidx_base = 0;
  uintptr_t cur_bits = variant_include[0];
  uint32_t write_idx = 0;
  for (uint32_t read_idx = 0; read_idx != variant_ct; ++read_idx) {
    const uint32_t variant_uidx = new_variant_idx_to_old? new_variant_idx_to_old[read_idx] : BitIter1(variant_include, &variant_uidx_base, &cur_bits);
    const uint32_t read_allele_ct = allele_idx_offsets? (allele_idx_offsets[variant_uidx + 1] - allele_idx_offsets[variant_uidx]) : 2;
    const uint32_t write_allele_ct = write_allele_idx_offsets? (write_allele_idx_offsets[write_idx + 1] - write_allele_idx_offsets[write_idx]) : 2;
    const uint32_t cur_write_idx = write_idx;
    if ((variant_ct != write_variant_ct) && (read_allele_ct != write_allele_ct)) {
      write_idx += read_allele_ct - 1;
      continue;
    }
    ++write_idx;
    if (!(cur_write_idx % kPglVblockSize)) {
      cur_vblock_raw_word_ct = 0;
    }
    // vrtypes == nullptr for fixed-width storage, where every record has
    // dosages if any does.
    const uint32_t read_dosage = read_dosage_present && ((!vrtypes) || (vrtypes[variant_uidx] & 0x60));
    if ((!read_dosage) && (!all_multiallelic)) {
      continue;
    }
    const uint32_t cur_max = MAXV(read_allele_ct, write_allele_ct);
    if (cur_max <= 2) {
      continue;
    }
    if (cur_max > max_allele_ct) {
      max_allele_ct = cur_max;
    }
    if (read_dosage && (read_allele_ct > 2)) {
      const uintptr_t cur_raw_word_ct = PgrGetRawRareAltMaxWordCt(raw_sample_ct, read_allele_ct) * (1 + dphase_present);
      if (cur_raw_word_ct > max_variant_raw_word_ct) {
        max_variant_raw_word_ct = cur_raw_word_ct;
      }
      cur_vblock_raw_word_ct += cur_raw_word_ct;
      if (cur_vblock_raw_word_ct > max_vblock_raw_word_ct) {
        max_vblock_raw_word_ct = cur_vblock_raw_word_ct;
      }
    }
  }
  assert(write_idx == write_variant_ct);
  *max_variant_raw_word_ct_ptr = max_variant_raw_word_ct;
  *max_vblock_raw_word_ct_ptr = max_vblock_raw_word_ct;
  return max_allele_ct;
}

// Replaces the old blanket "multiallelic dosages aren't supported yet"
// --make-pgen check.  Sets *max_md_allele_ct_ptr to the largest allele count
// among multiallelic dosage records (0 if none), and in that case adds
// kfPgenGlobalMultiallelicDosagePresent to the read and write flags.
// With 'keep-dosage', every multiallelic record is treated as a possible
// multiallelic dosage record.
// (Variant-join is handled by MakePgenJoin() instead.)
static PglErr PrepareMakePgenMultidosage(const uintptr_t* variant_include, const uint32_t* new_variant_idx_to_old, const uintptr_t* allele_idx_offsets, const uintptr_t* write_allele_idx_offsets, const unsigned char* vrtypes, uint32_t raw_sample_ct, uint32_t variant_ct, uint32_t write_variant_ct, const MakeCommon* mcp, PgenGlobalFlags* read_gflags_ptr, PgenGlobalFlags* write_gflags_ptr, uint32_t* max_md_allele_ct_ptr, uintptr_t* max_variant_raw_word_ct_ptr, uint64_t* max_vblock_raw_word_ct_ptr) {
  *max_md_allele_ct_ptr = 0;
  *max_variant_raw_word_ct_ptr = 0;
  *max_vblock_raw_word_ct_ptr = 0;
  const PgenGlobalFlags write_gflags = *write_gflags_ptr;
  const PgenGlobalFlags read_gflags = *read_gflags_ptr;
  // Dosages may be read but not written (erase-dosage with
  // --hard-call-threshold), or written but not read ('keep-dosage').
  if ((!((read_gflags | write_gflags) & kfPgenGlobalDosagePresent)) || ((!allele_idx_offsets) && (!write_allele_idx_offsets))) {
    return kPglRetSuccess;
  }
  assert(variant_ct <= write_variant_ct);
  const uint32_t keep_dosage = !!(mcp->plink2_write_flags & (kfPlink2WriteSetInvalidHaploidMissingKeepDosage | kfPlink2WriteSetMixedMtMissingKeepDosage));
  const uint32_t read_dosage_present = !!(read_gflags & kfPgenGlobalDosagePresent);
  // Otherwise, only read-side dosages can produce multiallelic dosage records
  // here.
  if ((!read_dosage_present) && (!keep_dosage)) {
    return kPglRetSuccess;
  }
  const uint32_t max_md_allele_ct = ScanMultiallelicDosages(variant_include, new_variant_idx_to_old, allele_idx_offsets, write_allele_idx_offsets, vrtypes, raw_sample_ct, variant_ct, write_variant_ct, read_dosage_present, (read_gflags / kfPgenGlobalDosagePhasePresent) & 1, keep_dosage, max_variant_raw_word_ct_ptr, max_vblock_raw_word_ct_ptr);
  if (!max_md_allele_ct) {
    return kPglRetSuccess;
  }
  if (read_dosage_present) {
    *read_gflags_ptr |= kfPgenGlobalMultiallelicDosagePresent;
  }
  if (write_gflags & kfPgenGlobalDosagePresent) {
    *write_gflags_ptr |= kfPgenGlobalMultiallelicDosagePresent;
  }
  *max_md_allele_ct_ptr = max_md_allele_ct;
  return kPglRetSuccess;
}

// Multiallelic split, dosage (or dosage-phase) side.  Given one input
// variant's dosage_present/dosage_main and rare-alt entries (as filled by
// PgrGetMDp()), computes each dosage sample's ALT1 value (alt-sum minus the
// rare-alt values), and the range of its rare-alt entries.
// Works for int16 dosage-phase deltas too, since uint16 arithmetic wraps.
static void InitSplitDosages(const uintptr_t* dosage_present, const uint16_t* main_vals, const uintptr_t* rare_present, const unsigned char* rare_cts, const uint16_t* rare_vals, uint32_t dosage_ct, uint32_t rare_sample_ct, uint16_t* alt1_vals, uint32_t* entry_nexts, uint32_t* entry_ends) {
  uintptr_t sample_uidx_base = 0;
  uintptr_t cur_bits = dosage_present[0];
  uintptr_t rare_uidx_base = 0;
  uintptr_t rare_bits = rare_sample_ct? rare_present[0] : 0;
  uint32_t rare_idx = 0;
  uint32_t next_rare_uidx = rare_sample_ct? BitIter1(rare_present, &rare_uidx_base, &rare_bits) : UINT32_MAX;
  uint32_t entry_offset = 0;
  for (uint32_t dosage_idx = 0; dosage_idx != dosage_ct; ++dosage_idx) {
    const uintptr_t sample_uidx = BitIter1(dosage_present, &sample_uidx_base, &cur_bits);
    uint16_t alt1_val = main_vals[dosage_idx];
    entry_nexts[dosage_idx] = entry_offset;
    if (sample_uidx == next_rare_uidx) {
      const uint32_t entry_end = entry_offset + rare_cts[rare_idx];
      for (; entry_offset != entry_end; ++entry_offset) {
        alt1_val -= rare_vals[entry_offset];
      }
      ++rare_idx;
      next_rare_uidx = (rare_idx != rare_sample_ct)? BitIter1(rare_present, &rare_uidx_base, &rare_bits) : UINT32_MAX;
    }
    entry_ends[dosage_idx] = entry_offset;
    alt1_vals[dosage_idx] = alt1_val;
  }
}

// Appends the raw biallelic dosage (or dosage-phase) section, as parsed by
// MakePgenThread(), for split variant aidx (the input's ALT allele index).
// Must be called with aidx = 1, 2, ... in order, since it advances
// entry_nexts.
static void AppendSplitDosageRaw(const uintptr_t* dosage_present, const uint16_t* alt1_vals, const AlleleCode* rare_codes, const uint16_t* rare_vals, uint32_t raw_sample_ct, uint32_t dosage_ct, uint32_t aidx, uint32_t* entry_nexts, const uint32_t* entry_ends, uintptr_t** loadbuf_iterp) {
  uintptr_t* present_write = *loadbuf_iterp;
  const uint32_t raw_sample_ctl = BitCtToWordCt(raw_sample_ct);
  const uint32_t raw_sample_ctaw = BitCtToAlignedWordCt(raw_sample_ct);
  memcpy(present_write, dosage_present, raw_sample_ctl * sizeof(intptr_t));
  ZeroWArr(raw_sample_ctaw - raw_sample_ctl, &(present_write[raw_sample_ctl]));
  uint16_t* vals_write = R_CAST(uint16_t*, &(present_write[raw_sample_ctaw]));
  if (aidx == 1) {
    memcpy(vals_write, alt1_vals, dosage_ct * sizeof(int16_t));
  } else {
    for (uint32_t dosage_idx = 0; dosage_idx != dosage_ct; ++dosage_idx) {
      const uint32_t entry_idx = entry_nexts[dosage_idx];
      uint16_t cur_val = 0;
      if ((entry_idx != entry_ends[dosage_idx]) && (rare_codes[entry_idx] == aidx)) {
        cur_val = rare_vals[entry_idx];
        entry_nexts[dosage_idx] = entry_idx + 1;
      }
      vals_write[dosage_idx] = cur_val;
    }
  }
  *loadbuf_iterp = &(present_write[raw_sample_ctaw + DosageCtToAlignedWordCt(dosage_ct)]);
}

// Multiallelic split state: one input variant, decoded and with per-ALT
// sample lists built, from which MakeSplitAppendRaw() synthesizes the raw
// record (in PgrGetRaw()'s format) of any of its split variants.
typedef struct MakeSplitStateStruct {
  PgenVariant pgv;
  uint32_t* alt_regular_one_cts;
  uint32_t* alt_invphase_one_cts;
  uint32_t* alt_two_cts;
  uint32_t* alt_sample_idx_buf;
  uint32_t** alt_regular_one_sample_idx_starts;
  uint32_t** alt_invphase_one_sample_idx_starts;
  uint32_t** alt_two_sample_idx_starts;
  uint16_t* split_alt1_dosages;
  uint16_t* split_alt1_deltas;
  uint32_t* split_md_nexts;
  uint32_t* split_md_ends;
  uint32_t* split_mdp_nexts;
  uint32_t* split_mdp_ends;
  uint32_t raw_sample_ct;
  uint32_t read_phase_present;
  // currently loaded variant (UINT32_MAX if none)
  uint32_t loaded_uidx;
  uint32_t het_ct;
  // the rare-alt dosage entry cursors are positioned for this ALT index
  uint32_t next_aidx;
} MakeSplitState;

static BoolErr AllocMakeSplitState(uint32_t raw_sample_ct, uint32_t max_read_allele_ct, uint32_t read_phase_present, uint32_t read_dosage_present, uint32_t read_dphase_present, MakeSplitState* ssp) {
  const uint32_t raw_sample_ctl = BitCtToWordCt(raw_sample_ct);
  const uint32_t raw_sample_ctl2 = NypCtToWordCt(raw_sample_ct);
  PgenVariant* pgvp = &ssp->pgv;
  PreinitPgv(pgvp);
  ssp->alt_invphase_one_cts = nullptr;
  ssp->alt_invphase_one_sample_idx_starts = nullptr;
  ssp->split_alt1_dosages = nullptr;
  ssp->split_alt1_deltas = nullptr;
  ssp->split_md_nexts = nullptr;
  ssp->split_md_ends = nullptr;
  ssp->split_mdp_nexts = nullptr;
  ssp->split_mdp_ends = nullptr;
  ssp->raw_sample_ct = raw_sample_ct;
  ssp->read_phase_present = read_phase_present;
  ssp->loaded_uidx = UINT32_MAX;
  if (unlikely(bigstack_alloc_w(raw_sample_ctl2, &pgvp->genovec) ||
               bigstack_alloc_w(raw_sample_ctl, &pgvp->patch_01_set) ||
               bigstack_alloc_ac(raw_sample_ct, &pgvp->patch_01_vals) ||
               bigstack_alloc_w(raw_sample_ctl, &pgvp->patch_10_set) ||
               bigstack_alloc_ac(2 * raw_sample_ct, &pgvp->patch_10_vals) ||
               bigstack_alloc_u32(max_read_allele_ct, &ssp->alt_regular_one_cts) ||
               bigstack_alloc_u32(max_read_allele_ct, &ssp->alt_two_cts) ||
               bigstack_alloc_u32(2 * raw_sample_ct + 1, &ssp->alt_sample_idx_buf) ||
               bigstack_alloc_u32p(max_read_allele_ct + 1, &ssp->alt_regular_one_sample_idx_starts) ||
               bigstack_alloc_u32p(max_read_allele_ct + 1, &ssp->alt_two_sample_idx_starts))) {
    return 1;
  }
  if (read_phase_present) {
    if (unlikely(bigstack_alloc_w(raw_sample_ctl, &pgvp->phasepresent) ||
                 bigstack_alloc_w(raw_sample_ctl, &pgvp->phaseinfo) ||
                 bigstack_alloc_u32(max_read_allele_ct, &ssp->alt_invphase_one_cts) ||
                 bigstack_alloc_u32p(max_read_allele_ct + 1, &ssp->alt_invphase_one_sample_idx_starts))) {
      return 1;
    }
  }
  if (read_dosage_present) {
    // Each split variant gets the dosage (and dosage-phase value) of its ALT
    // allele, with the other ALT alleles lumped with REF.
    if (unlikely(bigstack_alloc_w(raw_sample_ctl, &pgvp->dosage_present) ||
                 bigstack_alloc_dosage(raw_sample_ct, &pgvp->dosage_main) ||
                 bigstack_alloc_u16(raw_sample_ct, &ssp->split_alt1_dosages) ||
                 bigstack_alloc_u32(raw_sample_ct, &ssp->split_md_nexts) ||
                 bigstack_alloc_u32(raw_sample_ct, &ssp->split_md_ends))) {
      return 1;
    }
    const uintptr_t max_entry_ct = S_CAST(uintptr_t, raw_sample_ct) * MINV(MAXV(max_read_allele_ct, 3) - 2, 255);
    if (unlikely(bigstack_alloc_w(raw_sample_ctl, &pgvp->multidosage_present) ||
                 bigstack_alloc_uc(raw_sample_ct, &pgvp->multidosage_cts) ||
                 bigstack_alloc_ac(max_entry_ct, &pgvp->multidosage_codes) ||
                 bigstack_alloc_u16(max_entry_ct, &pgvp->multidosage_vals))) {
      return 1;
    }
    if (read_dphase_present) {
      if (unlikely(bigstack_alloc_w(raw_sample_ctl, &pgvp->dphase_present) ||
                   bigstack_alloc_dphase(raw_sample_ct, &pgvp->dphase_delta) ||
                   bigstack_alloc_u16(raw_sample_ct, &ssp->split_alt1_deltas) ||
                   bigstack_alloc_u32(raw_sample_ct, &ssp->split_mdp_nexts) ||
                   bigstack_alloc_u32(raw_sample_ct, &ssp->split_mdp_ends) ||
                   bigstack_alloc_w(raw_sample_ctl, &pgvp->multidphase_present) ||
                   bigstack_alloc_uc(raw_sample_ct, &pgvp->multidphase_cts) ||
                   bigstack_alloc_ac(max_entry_ct, &pgvp->multidphase_codes) ||
                   bigstack_alloc_i16(max_entry_ct, &pgvp->multidphase_delta))) {
        return 1;
      }
    }
  }
  return 0;
}

// Positions the rare-alt entry cursors as if AppendSplitDosageRaw() had been
// called for ALT indexes 1..(aidx - 1).  (Each sample's rare-alt codes are
// increasing, and those calls consume exactly the entries with smaller
// codes.)
static void SplitDosageSeek(const AlleleCode* rare_codes, uint32_t dosage_ct, uint32_t aidx, uint32_t* entry_nexts, const uint32_t* entry_ends) {
  for (uint32_t dosage_idx = 0; dosage_idx != dosage_ct; ++dosage_idx) {
    uint32_t entry_idx = entry_nexts[dosage_idx];
    const uint32_t entry_end = entry_ends[dosage_idx];
    while ((entry_idx != entry_end) && (rare_codes[entry_idx] < aidx)) {
      ++entry_idx;
    }
    entry_nexts[dosage_idx] = entry_idx;
  }
}

// Loads read_variant_uidx (with read_allele_ct alleles) into *ssp.
static PglErr MakeSplitLoad(uint32_t read_variant_uidx, uint32_t read_allele_ct, PgenReader* pgrp, MakeSplitState* ssp) {
  const uint32_t raw_sample_ct = ssp->raw_sample_ct;
  const uint32_t raw_sample_ctl2 = NypCtToWordCt(raw_sample_ct);
  PgenVariant* pgvp = &ssp->pgv;
  uint32_t* alt_regular_one_cts = ssp->alt_regular_one_cts;
  uint32_t* alt_invphase_one_cts = ssp->alt_invphase_one_cts;
  uint32_t* alt_two_cts = ssp->alt_two_cts;
  uint32_t* alt_sample_idx_buf = ssp->alt_sample_idx_buf;
  uint32_t** alt_regular_one_sample_idx_starts = ssp->alt_regular_one_sample_idx_starts;
  uint32_t** alt_invphase_one_sample_idx_starts = ssp->alt_invphase_one_sample_idx_starts;
  uint32_t** alt_two_sample_idx_starts = ssp->alt_two_sample_idx_starts;
  uint16_t* split_alt1_dosages = ssp->split_alt1_dosages;
  uint16_t* split_alt1_deltas = ssp->split_alt1_deltas;
  uint32_t* split_md_nexts = ssp->split_md_nexts;
  uint32_t* split_md_ends = ssp->split_md_ends;
  uint32_t* split_mdp_nexts = ssp->split_mdp_nexts;
  uint32_t* split_mdp_ends = ssp->split_mdp_ends;
  PgrSampleSubsetIndex null_pssi;
  PgrClearSampleSubsetIndex(nullptr, &null_pssi);
  // 1. read into normal, not raw representation
  PglErr reterr;
  if (ssp->read_phase_present) {
    reterr = PgrGetMDp(nullptr, null_pssi, raw_sample_ct, read_variant_uidx, pgrp, pgvp);
  } else {
    reterr = PgrGetMD(nullptr, null_pssi, raw_sample_ct, read_variant_uidx, pgrp, pgvp);
  }
  if (unlikely(reterr)) {
    return reterr;
  }

  // 2a. count # of each alt
  // 2b. create het and hom lists for each alt
  uintptr_t* genovec = pgvp->genovec;
  ZeroTrailingNyps(raw_sample_ct, genovec);
  uint32_t raw_01_ct;
  uint32_t raw_10_ct;
  GenovecCount12Unsafe(genovec, raw_sample_ct, &raw_01_ct, &raw_10_ct);
  ZeroU32Arr(read_allele_ct, alt_regular_one_cts);
  alt_regular_one_cts[1] = raw_01_ct - pgvp->patch_01_ct;
  for (uint32_t rarealt_idx = 0; rarealt_idx != pgvp->patch_01_ct; ++rarealt_idx) {
    alt_regular_one_cts[pgvp->patch_01_vals[rarealt_idx]] += 1;
  }
  ZeroU32Arr(read_allele_ct, alt_two_cts);
  if (!pgvp->phasepresent_ct) {
    for (uint32_t uii = 0; uii != pgvp->patch_10_ct; ++uii) {
      const AlleleCode ac0 = pgvp->patch_10_vals[2 * uii];
      const AlleleCode ac1 = pgvp->patch_10_vals[2 * uii + 1];
      if (ac0 == ac1) {
        alt_two_cts[ac0] += 1;
      } else {
        alt_regular_one_cts[ac0] += 1;
        alt_regular_one_cts[ac1] += 1;
      }
    }
  } else {
    ZeroU32Arr(read_allele_ct, alt_invphase_one_cts);
    for (uint32_t uii = 0; uii != pgvp->patch_10_ct; ++uii) {
      const AlleleCode ac0 = pgvp->patch_10_vals[2 * uii];
      const AlleleCode ac1 = pgvp->patch_10_vals[2 * uii + 1];
      if (ac0 == ac1) {
        alt_two_cts[ac0] += 1;
      } else {
        alt_invphase_one_cts[ac0] += 1;
        alt_regular_one_cts[ac1] += 1;
      }
    }
  }

  alt_two_cts[1] = raw_10_ct - pgvp->patch_10_ct;
  ssp->het_ct = raw_01_ct + pgvp->patch_10_ct;
  for (uint32_t aidx = 2; aidx != read_allele_ct; ++aidx) {
    ssp->het_ct -= alt_two_cts[aidx];
  }

  uint32_t* sample_idx_buf_iter = alt_sample_idx_buf;
  alt_regular_one_sample_idx_starts[0] = alt_sample_idx_buf;
  for (uint32_t aidx = 1; aidx != read_allele_ct; ++aidx) {
    alt_regular_one_sample_idx_starts[aidx] = sample_idx_buf_iter;
    sample_idx_buf_iter = &(sample_idx_buf_iter[alt_regular_one_cts[aidx]]);
  }
  alt_regular_one_sample_idx_starts[read_allele_ct] = sample_idx_buf_iter;
  if (pgvp->phasepresent_ct) {
    alt_invphase_one_sample_idx_starts[0] = sample_idx_buf_iter;
    for (uint32_t aidx = 1; aidx != read_allele_ct - 1; ++aidx) {
      alt_invphase_one_sample_idx_starts[aidx] = sample_idx_buf_iter;
      sample_idx_buf_iter = &(sample_idx_buf_iter[alt_invphase_one_cts[aidx]]);
    }
    alt_invphase_one_sample_idx_starts[read_allele_ct - 1] = sample_idx_buf_iter;
    alt_invphase_one_sample_idx_starts[read_allele_ct] = sample_idx_buf_iter;
  }
  alt_two_sample_idx_starts[0] = sample_idx_buf_iter;
  for (uint32_t aidx = 1; aidx != read_allele_ct; ++aidx) {
    alt_two_sample_idx_starts[aidx] = sample_idx_buf_iter;
    sample_idx_buf_iter = &(sample_idx_buf_iter[alt_two_cts[aidx]]);
  }
  alt_two_sample_idx_starts[read_allele_ct] = sample_idx_buf_iter;

  Halfword* patch_01_set_alias = R_CAST(Halfword*, pgvp->patch_01_set);
  Halfword* patch_10_set_alias = R_CAST(Halfword*, pgvp->patch_10_set);
  uint32_t idx_01 = 0;
  uint32_t idx_10 = 0;
  for (uint32_t widx = 0; widx != raw_sample_ctl2; ++widx) {
    const uintptr_t geno_word = genovec[widx];
    const uint32_t sample_idx_offset = widx * kBitsPerWordD2;
    uintptr_t geno_01 = Word01(geno_word);
    if (geno_01) {
      if (!pgvp->patch_01_ct) {
        // patch_01_set not initialized in this case
        do {
          const uint32_t sample_idx = sample_idx_offset + ctzw(geno_01) / 2;
          alt_regular_one_sample_idx_starts[1][0] = sample_idx;
          alt_regular_one_sample_idx_starts[1] += 1;
          geno_01 &= geno_01 - 1;
        } while (geno_01);
      } else {
        uint32_t geno_01_hw = PackWordToHalfword(geno_01);
        const uint32_t patch_01_hw = patch_01_set_alias[widx];
        do {
          const uint32_t lowbit = geno_01_hw & (-geno_01_hw);
          const uint32_t sample_idx = sample_idx_offset + ctzu32(lowbit);
          if (lowbit & patch_01_hw) {
            AlleleCode ac = pgvp->patch_01_vals[idx_01];
            alt_regular_one_sample_idx_starts[ac][0] = sample_idx;
            alt_regular_one_sample_idx_starts[ac] += 1;
            ++idx_01;
          } else {
            alt_regular_one_sample_idx_starts[1][0] = sample_idx;
            alt_regular_one_sample_idx_starts[1] += 1;
          }
          geno_01_hw ^= lowbit;
        } while (geno_01_hw);
      }
    }
    uintptr_t geno_10 = Word10(geno_word);
    if (geno_10) {
      if (!pgvp->patch_10_ct) {
        // patch_10_set not initialized in this case
        do {
          const uint32_t sample_idx = sample_idx_offset + ctzw(geno_10) / 2;
          alt_two_sample_idx_starts[1][0] = sample_idx;
          alt_two_sample_idx_starts[1] += 1;
          geno_10 &= geno_10 - 1;
        } while (geno_10);
      } else {
        uint32_t geno_10_hw = PackWordToHalfword(geno_10);
        const uint32_t patch_10_hw = patch_10_set_alias[widx];
        if (!pgvp->phasepresent_ct) {
          do {
            const uint32_t lowbit = geno_10_hw & (-geno_10_hw);
            const uint32_t sample_idx = sample_idx_offset + ctzu32(lowbit);
            if (lowbit & patch_10_hw) {
              AlleleCode ac0 = pgvp->patch_10_vals[2 * idx_10];
              AlleleCode ac1 = pgvp->patch_10_vals[2 * idx_10 + 1];
              if (ac0 == ac1) {
                alt_two_sample_idx_starts[ac0][0] = sample_idx;
                alt_two_sample_idx_starts[ac0] += 1;
              } else {
                alt_regular_one_sample_idx_starts[ac0][0] = sample_idx;
                alt_regular_one_sample_idx_starts[ac0] += 1;
                alt_regular_one_sample_idx_starts[ac1][0] = sample_idx;
                alt_regular_one_sample_idx_starts[ac1] += 1;
              }
              ++idx_10;
            } else {
              alt_two_sample_idx_starts[1][0] = sample_idx;
              alt_two_sample_idx_starts[1] += 1;
            }
            geno_10_hw ^= lowbit;
          } while (geno_10_hw);
        } else {
          do {
            const uint32_t lowbit = geno_10_hw & (-geno_10_hw);
            const uint32_t sample_idx = sample_idx_offset + ctzu32(lowbit);
            if (lowbit & patch_10_hw) {
              AlleleCode ac0 = pgvp->patch_10_vals[2 * idx_10];
              AlleleCode ac1 = pgvp->patch_10_vals[2 * idx_10 + 1];
              if (ac0 == ac1) {
                alt_two_sample_idx_starts[ac0][0] = sample_idx;
                alt_two_sample_idx_starts[ac0] += 1;
              } else {
                alt_invphase_one_sample_idx_starts[ac0][0] = sample_idx;
                alt_invphase_one_sample_idx_starts[ac0] += 1;
                alt_regular_one_sample_idx_starts[ac1][0] = sample_idx;
                alt_regular_one_sample_idx_starts[ac1] += 1;
              }
              ++idx_10;
            } else {
              alt_two_sample_idx_starts[1][0] = sample_idx;
              alt_two_sample_idx_starts[1] += 1;
            }
            geno_10_hw ^= lowbit;
          } while (geno_10_hw);
        }
      }
    }
  }
  for (uint32_t aidx = read_allele_ct - 1; aidx; --aidx) {
    alt_regular_one_sample_idx_starts[aidx] = alt_regular_one_sample_idx_starts[aidx - 1];
    alt_two_sample_idx_starts[aidx] = alt_two_sample_idx_starts[aidx - 1];
  }
  if (pgvp->phasepresent_ct) {
    for (uint32_t aidx = read_allele_ct - 1; aidx; --aidx) {
      alt_invphase_one_sample_idx_starts[aidx] = alt_invphase_one_sample_idx_starts[aidx - 1];
    }
    // bugfix: within each word, 0/x hets were appended before
    // y/x hets, so the alt2+ lists may be out of sample order;
    // the hphase-writing loop below requires sorted lists.
    for (uint32_t aidx = 2; aidx != read_allele_ct; ++aidx) {
      uint32_t* regular_start = alt_regular_one_sample_idx_starts[aidx];
      STD_SORT(alt_regular_one_sample_idx_starts[aidx + 1] - regular_start, u32cmp, regular_start);
    }
  }
  if (pgvp->dosage_ct) {
    InitSplitDosages(pgvp->dosage_present, pgvp->dosage_main, pgvp->multidosage_present, pgvp->multidosage_cts, pgvp->multidosage_vals, pgvp->dosage_ct, pgvp->multidosage_sample_ct, split_alt1_dosages, split_md_nexts, split_md_ends);
    if (pgvp->dphase_ct) {
      InitSplitDosages(pgvp->dphase_present, R_CAST(uint16_t*, pgvp->dphase_delta), pgvp->multidphase_present, pgvp->multidphase_cts, R_CAST(uint16_t*, pgvp->multidphase_delta), pgvp->dphase_ct, pgvp->multidphase_sample_ct, split_alt1_deltas, split_mdp_nexts, split_mdp_ends);
    }
  }

  for (uint32_t widx = 0; widx != raw_sample_ctl2; ++widx) {
    // keep 3s, set 1s and 2s to 0
    genovec[widx] = Word11(genovec[widx]) * 3;
  }
  ssp->loaded_uidx = read_variant_uidx;
  ssp->next_aidx = 1;
  return kPglRetSuccess;
}

// Appends the raw record of split variant write_aidx (the input's ALT allele
// index) of the loaded variant at *loadbuf_iterp, and sets *loaded_vrtype
// (if non-null).  Successive calls for the same loaded variant must have
// increasing write_aidx.
static void MakeSplitAppendRaw(uint32_t write_aidx, MakeSplitState* ssp, uintptr_t** loadbuf_iterp, unsigned char* loaded_vrtype) {
  const uint32_t raw_sample_ct = ssp->raw_sample_ct;
  const uint32_t raw_sample_ctl2 = NypCtToWordCt(raw_sample_ct);
  const uint32_t raw_sample_ctv2 = NypCtToVecCt(raw_sample_ct);
  const PgenVariant* pgvp = &ssp->pgv;
  uint32_t** alt_regular_one_sample_idx_starts = ssp->alt_regular_one_sample_idx_starts;
  uint32_t** alt_invphase_one_sample_idx_starts = ssp->alt_invphase_one_sample_idx_starts;
  uint32_t** alt_two_sample_idx_starts = ssp->alt_two_sample_idx_starts;
  uint16_t* split_alt1_dosages = ssp->split_alt1_dosages;
  uint16_t* split_alt1_deltas = ssp->split_alt1_deltas;
  uint32_t* split_md_nexts = ssp->split_md_nexts;
  uint32_t* split_md_ends = ssp->split_md_ends;
  uint32_t* split_mdp_nexts = ssp->split_mdp_nexts;
  uint32_t* split_mdp_ends = ssp->split_mdp_ends;
  uintptr_t* loadbuf_iter = *loadbuf_iterp;
  // 3. synthesize raw
  //   (save to loaded_vrtypes if necessary)
  //   genovec, vector-aligned
  //   if hphase present and relevant:
  //     (compute het_ct; het_ctdl := het_ct / kBitsPerWord)
  //     (first_half_byte_ct := 1 + (het_ct / CHAR_BIT))
  //     <uint32 het_ct>
  //     <uint32 raw_phasepresent_ct if explicit>
  //     <first_half_byte_ct phasepresent or phaseinfo bytes>
  //     <0-pad up to word boundary, to make popcount safe>
  //     [if explicit phasepresent, i.e. lowest bit set:
  //       (second_half_byte_ct := DivUp(raw_phasepresent_ct, 8))
  //       <second_half_byte_ct phaseinfo contents>
  //     ]
  //     align up to vector boundary
  uintptr_t* new_genovec = loadbuf_iter;
  memcpy(new_genovec, pgvp->genovec, raw_sample_ctl2 * sizeof(intptr_t));
  loadbuf_iter = &(loadbuf_iter[raw_sample_ctv2 * kWordsPerVec]);
  uint32_t new_phasepresent_ct = 0;
  uint32_t new_het_ct = 0;
  uint32_t* regular_stop = alt_regular_one_sample_idx_starts[write_aidx + 1];
  if (pgvp->phasepresent_ct) {
    uint32_t* regular_iter = alt_regular_one_sample_idx_starts[write_aidx];
    uint32_t* invphase_iter = alt_invphase_one_sample_idx_starts[write_aidx];
    uint32_t* invphase_stop = alt_invphase_one_sample_idx_starts[write_aidx + 1];
    new_het_ct = (regular_stop - regular_iter) + (invphase_stop - invphase_iter);
    if (pgvp->phasepresent_ct == ssp->het_ct) {
      new_phasepresent_ct = new_het_ct;
    } else {
      uintptr_t* phasepresent = pgvp->phasepresent;
      for (; regular_iter != regular_stop; ++regular_iter) {
        new_phasepresent_ct += IsSet(phasepresent, *regular_iter);
      }
      for (; invphase_iter != invphase_stop; ++invphase_iter) {
        new_phasepresent_ct += IsSet(phasepresent, *invphase_iter);
      }
    }
  }
  uint32_t* two_stop = alt_two_sample_idx_starts[write_aidx + 1];
  for (uint32_t* two_iter = alt_two_sample_idx_starts[write_aidx]; two_iter != two_stop; ++two_iter) {
    const uint32_t sample_uidx = *two_iter;
    SetBit(sample_uidx * 2 + 1, new_genovec);
  }
  uint32_t* regular_iter = alt_regular_one_sample_idx_starts[write_aidx];
  if (!new_phasepresent_ct) {
    for (; regular_iter != regular_stop; ++regular_iter) {
      const uint32_t sample_uidx = *regular_iter;
      SetBit(sample_uidx * 2, new_genovec);
    }
    if (pgvp->phasepresent_ct) {
      uint32_t* invphase_stop = alt_invphase_one_sample_idx_starts[write_aidx + 1];
      for (uint32_t* invphase_iter = alt_invphase_one_sample_idx_starts[write_aidx]; invphase_iter != invphase_stop; ++invphase_iter) {
        const uint32_t sample_uidx = *invphase_iter;
        SetBit(sample_uidx * 2, new_genovec);
      }
    }
    if (loaded_vrtype) {
      *loaded_vrtype = 0;
    }
  } else {
    // need to write raw hphase
    const uint32_t het_ctdl = new_het_ct / kBitsPerWord;
    uintptr_t* shifted_part1 = &(loadbuf_iter[8 / kBytesPerWord]);
    uintptr_t* part1_end = &(shifted_part1[1 + het_ctdl]);
    uint32_t* invphase_iter = alt_invphase_one_sample_idx_starts[write_aidx];
    uint32_t* invphase_stop = alt_invphase_one_sample_idx_starts[write_aidx + 1];
    const uint32_t orig_regular_end = *regular_stop;
    const uint32_t orig_invphase_end = *invphase_stop;
    // sentinel value to simplify the next loop.
    *invphase_stop = UINT32_MAX;
    // must grab this before setting *regular_stop, in case
    // they overlap; and after setting *invphase_stop, in case
    // this list is empty
    uint32_t invphase_idx = *invphase_iter++;

    *regular_stop = UINT32_MAX;
    uint32_t regular_idx = *regular_iter++;
    uint32_t shifted_het_idx = 1;
    if (new_phasepresent_ct == new_het_ct) {
      loadbuf_iter[0] = new_het_ct;
#ifndef __LP64__
      loadbuf_iter[1] = 0;
#endif
      // shifted_part1 is phaseinfo
      shifted_part1[0] = 0;
      shifted_part1[het_ctdl] = 0;
      while (regular_idx != invphase_idx) {
        uintptr_t is_inverted = (invphase_idx < regular_idx);
        uint32_t sample_uidx;
        if (is_inverted) {
          sample_uidx = invphase_idx;
          invphase_idx = *invphase_iter++;
        } else {
          sample_uidx = regular_idx;
          regular_idx = *regular_iter++;
        }
        SetBit(sample_uidx * 2, new_genovec);
        AssignBit(shifted_het_idx, is_inverted ^ IsSet(pgvp->phaseinfo, sample_uidx), shifted_part1);
        ++shifted_het_idx;
      }
      assert(shifted_het_idx == new_het_ct + 1);
      loadbuf_iter = part1_end;
    } else {
#ifdef __LP64__
      loadbuf_iter[0] = new_het_ct | (S_CAST(uint64_t, new_phasepresent_ct) << 32);
#else
      loadbuf_iter[0] = new_het_ct;
      loadbuf_iter[1] = new_phasepresent_ct;
#endif
      // bugfix: the explicit-phasepresent flag was previously
      // set before this memset, so it was always cleared.
      memset(shifted_part1, 0, (1 + het_ctdl) * sizeof(intptr_t));
      shifted_part1[0] = 1;
      // shifted_part1 is phasepresent
      // part1_end is start of phaseinfo
      const uint32_t new_phasepresent_ctl = BitCtToWordCt(new_phasepresent_ct);
      part1_end[new_phasepresent_ctl - 1] = 0;
      uint32_t phasepresent_idx = 0;
      while (regular_idx != invphase_idx) {
        uintptr_t is_inverted = (invphase_idx < regular_idx);
        uint32_t sample_uidx;
        if (is_inverted) {
          sample_uidx = invphase_idx;
          invphase_idx = *invphase_iter++;
        } else {
          sample_uidx = regular_idx;
          regular_idx = *regular_iter++;
        }
        SetBit(sample_uidx * 2, new_genovec);
        if (IsSet(pgvp->phasepresent, sample_uidx)) {
          SetBit(shifted_het_idx, shifted_part1);
          AssignBit(phasepresent_idx, is_inverted ^ IsSet(pgvp->phaseinfo, sample_uidx), part1_end);
          ++phasepresent_idx;
        }
        ++shifted_het_idx;
      }
      assert(phasepresent_idx == new_phasepresent_ct);
      // bugfix: skip past phasepresent and phaseinfo, so the
      // next variant doesn't overwrite them.
      loadbuf_iter = &(part1_end[new_phasepresent_ctl]);
    }
    assert(regular_idx == UINT32_MAX);
    *regular_stop = orig_regular_end;
    *invphase_stop = orig_invphase_end;
    AlignWToVec(&loadbuf_iter);
    if (loaded_vrtype) {
      *loaded_vrtype = 0x10;
    }
  }
  if (pgvp->dosage_ct) {
    if (write_aidx != ssp->next_aidx) {
      // resuming partway through this variant's split
      SplitDosageSeek(pgvp->multidosage_codes, pgvp->dosage_ct, write_aidx, split_md_nexts, split_md_ends);
      if (pgvp->dphase_ct) {
        SplitDosageSeek(pgvp->multidphase_codes, pgvp->dphase_ct, write_aidx, split_mdp_nexts, split_mdp_ends);
      }
    }
    AppendSplitDosageRaw(pgvp->dosage_present, split_alt1_dosages, pgvp->multidosage_codes, pgvp->multidosage_vals, raw_sample_ct, pgvp->dosage_ct, write_aidx, split_md_nexts, split_md_ends, &loadbuf_iter);
    *loaded_vrtype |= 0x20;
    if (pgvp->dphase_ct) {
      AppendSplitDosageRaw(pgvp->dphase_present, split_alt1_deltas, pgvp->multidphase_codes, R_CAST(uint16_t*, pgvp->multidphase_delta), raw_sample_ct, pgvp->dphase_ct, write_aidx, split_mdp_nexts, split_mdp_ends, &loadbuf_iter);
      *loaded_vrtype |= 0x80;
    }
  }
  ssp->next_aidx = write_aidx + 1;
  *loadbuf_iterp = loadbuf_iter;
}

// Marks a MakePgenCtx.err_info error as a raw-record load failure (worker-
// side raw loading), so that it's reported as such even when its code is
// shared with a transformation error (kPglRetInconsistentInput from both
// PgrGetRaw() and --flip-subset).
CONSTI32(kMakePgenRawErrFlag, 0x40000000);

typedef struct MakePgenCtxStruct {
  MakeCommon* mcp;

  uint32_t* old_sample_uidx_to_new;
  uintptr_t* sample_include_interleaved_vec;
  // combine existing chr_mask/xymt_codes/haploid_mask/chr_idx_to_foidx with
  // new collapsed chromosome boundary table
  uint32_t* write_chr_fo_vidx_start;
  const uintptr_t* write_allele_idx_offsets;
  const uintptr_t* sex_female_collapsed;
  uint32_t dosage_erase_halfdist;

  uintptr_t** loadbuf_thread_starts[2];
  // phase, dosage
  unsigned char* loaded_vrtypes[2];
  // iff trim-alts makes write_allele_idx_offsets[x+1] -
  // write_allele_idx_offsets[x] an undercount of input alleles
  AlleleCode* loaded_allele_cts[2];

  uint32_t cur_block_write_ct;
  // Segment i of the current block comprises variants
  // [i * seg_size, (i + 1) * seg_size); loadbuf_thread_starts[][i] points to
  // the first one's raw record.  Thread tidx processes segment tidx, except
  // in emitters mode, where threads claim segments with next_seg_idx.
  uint32_t seg_size;
  uint32_t next_seg_idx;

  // Exactly one of spgwp, pwcs, and emitters is non-null.  With emitters
  // (parallel MakePgenRobust()), thread tidx records each variant's append
  // call with emitters[tidx], into emits[parity][write_idx] and the
  // emit_max_byte_ct-byte slot write_idx of emit_arenas[parity].
  STPgenWriter* spgwp;
  PgenWriterCommon** pwcs;
  PgenEmitter* emitters;
  PgenEmit* emits[2];
  unsigned char* emit_arenas[2];
  uintptr_t emit_max_byte_ct;
  // When worker_pgrs is non-null (parallel MakePgenRobust() without
  // multiallelic split), the main thread only PgfiMultiread()s each block,
  // and thread tidx fills its segment of the loadbuf itself, with
  // PgrGetRaw() calls on its block-load reader worker_pgrs[tidx]; the
  // variants are read_uidxs[parity][write_idx].
  PgenReader* worker_pgrs;
  uint32_t* read_uidxs[2];
  PgenGlobalFlags read_gflags;
  // With multiallelic split: split_aidxs[parity][write_idx] is the input ALT
  // index of a split variant (0 if not split), whose raw record thread tidx
  // synthesizes with worker_split_states[tidx]; allele_idx_offsets is the
  // input's.
  MakeSplitState* worker_split_states;
  uint32_t* split_aidxs[2];
  const uintptr_t* allele_idx_offsets;
  uintptr_t** thread_write_genovecs;
  uintptr_t** thread_write_mhc;
  uintptr_t** thread_genovec_bufs;
  uintptr_t** thread_erase_maps;
  AlleleCode** thread_ac_remap;
  AlleleCode** thread_wide_codes;
  uintptr_t** thread_ac_flipped;
  uintptr_t** thread_write_phasepresents;
  uintptr_t** thread_write_phaseinfos;
  uintptr_t** thread_all_hets;
  uintptr_t** thread_write_dosagepresents;
  Dosage** thread_write_dosagevals;
  uintptr_t** thread_write_dphasepresents;
  SDosage** thread_write_dphasedeltas;
  // nullptr unless multiallelic dosage records are present
  MakeMultidosageBufs* thread_md_bufs;
  uint64_t* thread_mendel_error_cts;
  uint64_t err_info;
  int32_t write_errno;
} MakePgenCtx;

// One-thread-per-vblock is sensible for possibly-phased biallelic data, where
// subsetting and LD-compression are a substantial fraction of processing time,
// and memory requirements tend to be low enough that it's actually reasonable
// for each thread job to comprise 64k variants.
// Beyond that... the VCF/.pgen division of labor looks nice, but far too much
// of the work is usually being done in the initial PgrGetRaw() call, so just
// fall back on single-threaded invocation of the same function; only
// difference is that the worker thread owns the writer object.
//
// Possible todo: it doesn't come up frequently, but sorting a .pgen that is
// thoroughly out of order can be very slow due to all the nonsequential I/O.
// That could be accelerated with the pvar-INFO temporary-file strategy (split
// into remaining-workspace-sized original-order shard files, then load one
// entire shard at a time and write it out in the correct order).
// May want to benchmark on Linux first to see if this is a real problem; the
// horrible benchmark result motivating this comment was on macOS, which is
// known to have a sketchy filesystem.
THREAD_FUNC_DECL MakePgenThread(void* raw_arg) {
  ThreadGroupFuncArg* arg = S_CAST(ThreadGroupFuncArg*, raw_arg);
  const uintptr_t tidx = arg->tidx;
  MakePgenCtx* ctx = S_CAST(MakePgenCtx*, arg->sharedp->context);

  const uint32_t* old_sample_uidx_to_new = ctx->old_sample_uidx_to_new;
  const MakeCommon* mcp = ctx->mcp;
  const ChrInfo* cip = mcp->cip;
  const FamilyInfo* fip = &(mcp->family_info);
  const uint32_t* write_chr_fo_vidx_start = ctx->write_chr_fo_vidx_start;
  const uintptr_t* write_allele_idx_offsets = ctx->write_allele_idx_offsets;

  const AlleleCode* write_allele_permute = mcp->write_allele_permute;
  const uintptr_t* sample_include = mcp->sample_include;
  const uintptr_t* sample_include_interleaved_vec = ctx->sample_include_interleaved_vec;

  const uintptr_t* sex_male_collapsed = mcp->sex_male_collapsed;

  const uintptr_t* sex_male_collapsed_interleaved = mcp->sex_male_collapsed_interleaved;
  const uintptr_t* sex_female_collapsed = ctx->sex_female_collapsed;
  const uintptr_t* sex_female_collapsed_interleaved = mcp->sex_female_collapsed_interleaved;
  const uint64_t* zero_cluster_entries = mcp->zero_cluster_entries;
  const uint64_t* zero_cluster_entries_iter = nullptr;
  uintptr_t** zero_cluster_interleaved_masks = mcp->zero_cluster_interleaved_masks;
  uintptr_t** zero_cluster_bitmasks = mcp->zero_cluster_bitmasks;
  const uintptr_t* flip_subset_samples_interleaved = mcp->flip_subset_samples_interleaved;
  const uintptr_t* flip_subset_samples = mcp->flip_subset_samples;
  const uintptr_t* flip_subset_variants = mcp->flip_subset_variants;
  const AlleleCode* flip_subset_permute = mcp->flip_subset_permute;
  const uint32_t raw_sample_ct = mcp->raw_sample_ct;
  const uint32_t sample_ct = mcp->sample_ct;
  const uint32_t sample_ctl2 = NypCtToWordCt(sample_ct);
  const uint32_t sample_ctv2 = NypCtToVecCt(sample_ct);
  const uint32_t male_ct = mcp->male_ct;
  const uint32_t female_ct = mcp->female_ct;
  const uint32_t raw_sample_ctaw2 = NypCtToAlignedWordCt(raw_sample_ct);
  const uint32_t raw_sample_ctaw = BitCtToAlignedWordCt(raw_sample_ct);
  const uint32_t raw_sample_ctl = BitCtToWordCt(raw_sample_ct);
  const uint32_t sample_ctl = BitCtToWordCt(sample_ct);
  const uint32_t x_code = cip->xymt_codes[kChrOffsetX];
  const uint32_t y_code = cip->xymt_codes[kChrOffsetY];
  const uint32_t mt_code = cip->xymt_codes[kChrOffsetMT];
  const uintptr_t zero_cluster_entry_ct = mcp->zero_cluster_entry_ct;

  const Plink2WriteFlags plink2_write_flags = mcp->plink2_write_flags;
  const uint32_t set_invalid_haploid_missing = plink2_write_flags & kfPlink2WriteSetInvalidHaploidMissing;
  const uint32_t set_invalid_haploid_missing_keep_dosage = plink2_write_flags & kfPlink2WriteSetInvalidHaploidMissingKeepDosage;
  const uint32_t set_mixed_mt_missing = plink2_write_flags & kfPlink2WriteSetMixedMtMissing;
  const uint32_t set_mixed_mt_missing_keep_dosage = plink2_write_flags & kfPlink2WriteSetMixedMtMissingKeepDosage;
  const uint32_t set_me_missing = plink2_write_flags & kfPlink2WriteSetMeMissing;
  const uint32_t fill_missing_with_ref = plink2_write_flags & kfPlink2WriteFillMissingWithRef;
  const uint32_t late_dosage_erase = plink2_write_flags & kfPlink2WriteLateDosageErase;
  const uint32_t fill_missing_from_dosage = plink2_write_flags & kfPlink2WriteFillMissingFromDosage;

  const uint32_t hard_call_halfdist = mcp->hard_call_halfdist;
  const uint32_t dosage_erase_halfdist = ctx->dosage_erase_halfdist;

  STPgenWriter* spgwp = ctx->spgwp;
  PgenWriterCommon* pwcp = nullptr;
  PgenEmitter* emp = nullptr;
  if (spgwp) {
    // make this function stand out as an intrusive one
    pwcp = &GET_PRIVATE(*spgwp, pwc);
  } else if (ctx->pwcs) {
    pwcp = ctx->pwcs[tidx];
  } else {
    emp = &(ctx->emitters[tidx]);
  }
  const uint32_t seg_size = ctx->seg_size;
  uintptr_t* write_genovec = nullptr;
  // assumes sample_include == nullptr if sample_ct == raw_sample_ct
  if (old_sample_uidx_to_new || sample_include) {
    write_genovec = ctx->thread_write_genovecs[tidx];
    write_genovec[sample_ctl2 - 1] = 0;
  }
  uintptr_t* write_patch_01_set = nullptr;
  AlleleCode* write_patch_01_vals = nullptr;
  uintptr_t* write_patch_10_set = nullptr;
  AlleleCode* write_patch_10_vals = nullptr;
  AlleleCode* ac_remap = nullptr;
  AlleleCode* wide_codes_buf = nullptr;
  uintptr_t* ac_flipped = nullptr;
  if (ctx->thread_write_mhc) {
    ExpandMhc(sample_ct, ctx->thread_write_mhc[tidx], &write_patch_01_set, &write_patch_01_vals, &write_patch_10_set, &write_patch_10_vals);
    if (ctx->thread_wide_codes) {
      wide_codes_buf = ctx->thread_wide_codes[tidx];
      if (ctx->thread_ac_remap) {
        ac_remap = ctx->thread_ac_remap[tidx];
        ac_flipped = ctx->thread_ac_flipped[tidx];
      }
    }
  }
  uintptr_t* write_phasepresent = nullptr;
  uintptr_t* write_phaseinfo = nullptr;
  uintptr_t* all_hets = nullptr;
  if (ctx->thread_write_phasepresents) {
    write_phasepresent = ctx->thread_write_phasepresents[tidx];
    write_phaseinfo = ctx->thread_write_phaseinfos[tidx];
    if (ctx->thread_all_hets) {
      all_hets = ctx->thread_all_hets[tidx];
    }
  }
  uintptr_t* write_dosagepresent = nullptr;
  Dosage* write_dosagevals = nullptr;
  uintptr_t* write_dphasepresent = nullptr;
  SDosage* write_dphasedeltas = nullptr;
  SDosage* tmp_dphasedeltas = nullptr;
  if (ctx->thread_write_dosagepresents) {
    write_dosagepresent = ctx->thread_write_dosagepresents[tidx];
    write_dosagevals = ctx->thread_write_dosagevals[tidx];
    if (ctx->thread_write_dphasepresents) {
      write_dphasepresent = ctx->thread_write_dphasepresents[tidx];
      write_dphasedeltas = ctx->thread_write_dphasedeltas[tidx];
      tmp_dphasedeltas = &(write_dphasedeltas[RoundUpPow2(sample_ct, kCacheline / 2)]);
    }
  }
  MakeMultidosageBufs* md_bufs = ctx->thread_md_bufs? (&(ctx->thread_md_bufs[tidx])) : nullptr;
  uintptr_t* erase_map = nullptr;
  uintptr_t* genovec_buf = nullptr;
  if (ctx->thread_erase_maps) {
    erase_map = ctx->thread_erase_maps[tidx];
    if (ctx->thread_genovec_bufs) {
      genovec_buf = ctx->thread_genovec_bufs[tidx];
    }
  }
  uint64_t mendel_error_ct = 0;
  uint32_t next_zero_cluster_idx = UINT32_MAX;
  uint32_t variant_idx_offset = 0;
  uint32_t read_allele_ct = 2;
  uint32_t write_allele_ct = 2;
  uint32_t parity = 0;
  uint64_t new_err_info = 0;
  do {
    const uintptr_t cur_block_write_ct = ctx->cur_block_write_ct;
    // Thread tidx processes segment tidx; or, with emitters, claims segments
    // until none are left (they vary a lot in cost).
    uint32_t seg_idx = tidx;
  MakePgenThread_next_seg:
    if (emp) {
      seg_idx = __atomic_fetch_add(&ctx->next_seg_idx, 1, __ATOMIC_RELAXED);
    }
    const uint32_t seg_start = seg_idx * seg_size;
    uint32_t write_idx = seg_start;
    const uint32_t write_idx_end = MINV(write_idx + seg_size, cur_block_write_ct);
    uintptr_t* loadbuf_iter = (write_idx < write_idx_end)? ctx->loadbuf_thread_starts[parity][seg_idx] : nullptr;
    unsigned char* loaded_vrtypes = ctx->loaded_vrtypes[parity];
    AlleleCode* loaded_allele_cts = ctx->loaded_allele_cts[parity];
    PgenEmit* emits = ctx->emits[parity];
    unsigned char* emit_arena = ctx->emit_arenas[parity];
    const uintptr_t emit_max_byte_ct = ctx->emit_max_byte_ct;
    if (zero_cluster_entries) {
      zero_cluster_entries_iter = &(zero_cluster_entries[LowerBoundNonemptyU64(zero_cluster_entries, zero_cluster_entry_ct, S_CAST(uint64_t, write_idx + variant_idx_offset) << 32)]);
      next_zero_cluster_idx = (*zero_cluster_entries_iter >> 32) - variant_idx_offset;
    }
    uint32_t loaded_vrtype = 0;
    uint32_t chr_end_bidx = 0;
    uint32_t is_x = 0;
    uint32_t is_y = 0;
    uint32_t is_haploid_nonmt = 0;
    uint32_t is_mt = 0;
    if (ctx->worker_pgrs) {
      PgenReader* pgrp = &(ctx->worker_pgrs[tidx]);
      const uint32_t* read_uidxs = ctx->read_uidxs[parity];
      const uint32_t* split_aidxs = ctx->split_aidxs[parity];
      const PgenGlobalFlags read_gflags = ctx->read_gflags;
      uintptr_t* raw_iter = loadbuf_iter;
      for (uint32_t widx = write_idx; widx < write_idx_end; ++widx) {
        const uint32_t read_uidx = read_uidxs[widx];
        unsigned char* cur_loaded_vrtype = loaded_vrtypes? (&(loaded_vrtypes[widx])) : nullptr;
        PglErr raw_reterr = kPglRetSuccess;
        const uint32_t split_aidx = split_aidxs? split_aidxs[widx] : 0;
        if (!split_aidx) {
          raw_reterr = PgrGetRaw(read_uidx, read_gflags, pgrp, &raw_iter, cur_loaded_vrtype);
        } else {
          MakeSplitState* ssp = &(ctx->worker_split_states[tidx]);
          if (ssp->loaded_uidx != read_uidx) {
            const uintptr_t* allele_idx_offsets = ctx->allele_idx_offsets;
            raw_reterr = MakeSplitLoad(read_uidx, allele_idx_offsets[read_uidx + 1] - allele_idx_offsets[read_uidx], pgrp, ssp);
          }
          if (!raw_reterr) {
            MakeSplitAppendRaw(split_aidx, ssp, &raw_iter, cur_loaded_vrtype);
          }
        }
        if (unlikely(raw_reterr)) {
          new_err_info = (S_CAST(uint64_t, widx + variant_idx_offset) << 32) | kMakePgenRawErrFlag | S_CAST(uint32_t, raw_reterr);
          goto MakePgenThread_err;
        }
      }
    }
    // write_idx may start larger than write_idx_end
    for (; write_idx < write_idx_end; ++write_idx) {
      if (loaded_vrtypes) {
        loaded_vrtype = loaded_vrtypes[write_idx];
      }
      if (write_idx >= chr_end_bidx) {
        // const uint32_t chr_fo_idx = LastLeqU32(write_chr_fo_vidx_start, 0, cip->chr_ct, write_idx + variant_idx_offset);
        const uint32_t chr_fo_idx = LowerBoundNonemptyU32(&(write_chr_fo_vidx_start[1]), cip->chr_ct, write_idx + variant_idx_offset + 1);
        const uint32_t chr_idx = cip->chr_file_order[chr_fo_idx];
        chr_end_bidx = write_chr_fo_vidx_start[chr_fo_idx + 1] - variant_idx_offset;
        is_x = (chr_idx == x_code);
        is_y = (chr_idx == y_code);
        is_mt = (chr_idx == mt_code);
        is_haploid_nonmt = IsSet(cip->haploid_mask, chr_idx) && (!is_mt);
      }
      uintptr_t* cur_vrec_end = &(loadbuf_iter[raw_sample_ctaw2]);
      uintptr_t write_allele_idx_offset_base = (write_idx + variant_idx_offset) * 2;
      if (write_allele_idx_offsets) {
        write_allele_idx_offset_base = write_allele_idx_offsets[write_idx + variant_idx_offset];
        write_allele_ct = write_allele_idx_offsets[write_idx + variant_idx_offset + 1] - write_allele_idx_offset_base;
        read_allele_ct = write_allele_ct;
      }
      if (loaded_allele_cts) {
        read_allele_ct = loaded_allele_cts[write_idx];
      }
      const uint32_t is_mhc = loaded_vrtype & 8;
      uint32_t read_rare01_ct = 0;
      uint32_t read_rare10_ct = 0;
      uintptr_t* read_patch_01_set = nullptr;
      AlleleCode* read_patch_01_vals = nullptr;
      uintptr_t* read_patch_10_set = nullptr;
      AlleleCode* read_patch_10_vals = nullptr;
      if (is_mhc) {
        read_rare01_ct = cur_vrec_end[0];
        read_rare10_ct = cur_vrec_end[1];
        cur_vrec_end = &(cur_vrec_end[RoundUpPow2(2, kWordsPerVec)]);
        if (read_rare01_ct) {
          read_patch_01_set = cur_vrec_end;
          cur_vrec_end = &(cur_vrec_end[raw_sample_ctl]);
          read_patch_01_vals = R_CAST(AlleleCode*, cur_vrec_end);
          cur_vrec_end = &(cur_vrec_end[DivUp(read_rare01_ct, kBytesPerWord / sizeof(AlleleCode))]);
          AlignWToVec(&cur_vrec_end);
        }
        if (read_rare10_ct) {
          read_patch_10_set = cur_vrec_end;
          cur_vrec_end = &(cur_vrec_end[raw_sample_ctl]);
          read_patch_10_vals = R_CAST(AlleleCode*, cur_vrec_end);
          cur_vrec_end = &(cur_vrec_end[DivUp(read_rare10_ct, kBytesPerWord / (2 * sizeof(AlleleCode)))]);
          AlignWToVec(&cur_vrec_end);
        }
      }
      uint32_t is_hphase = loaded_vrtype & 0x10;
      uintptr_t* cur_phaseraw = nullptr;
      if (is_hphase) {
        // tried skipping this and using ExpandThenSubsetBytearr in simplest
        // case, not worthwhile
        if (!read_rare10_ct) {
          PgrDetectGenoarrHets(loadbuf_iter, raw_sample_ct, all_hets);
        } else {
          PgrDetectGenoarrHetsMultiallelic(loadbuf_iter, read_patch_10_set, read_patch_10_vals, raw_sample_ct, all_hets);
        }
        cur_phaseraw = cur_vrec_end;
        const uint32_t het_ct = S_CAST(uint32_t, cur_phaseraw[0]);
#ifdef __LP64__
        const uint32_t explicit_phasepresent_ct = cur_phaseraw[0] >> 32;
#else
        const uint32_t explicit_phasepresent_ct = cur_phaseraw[1];
#endif
        const uint32_t phaseraw_word_ct = (8 / kBytesPerWord) + 1 + (het_ct / kBitsPerWord) + DivUp(explicit_phasepresent_ct, kBitsPerWord);
        cur_vrec_end = &(cur_vrec_end[RoundUpPow2(phaseraw_word_ct, kWordsPerVec)]);
      }
      const uint32_t is_dosage = loaded_vrtype & 0x60;
      const uint32_t is_dphase = loaded_vrtype & 0x80;
      uintptr_t* cur_write_phasepresent = write_phasepresent;
      uintptr_t* cur_dosagepresent = nullptr;
      Dosage* cur_dosagevals = nullptr;
      uintptr_t* cur_dphasepresent = nullptr;
      SDosage* cur_dphasedelta = nullptr;
      uint32_t read_dosage_ct = 0;
      uint32_t read_dphase_ct = 0;
      if (is_dosage) {
        // PgrGetRaw() packs dosage_main and dphase_delta to their actual
        // lengths.
        cur_dosagepresent = cur_vrec_end;
        cur_dosagevals = R_CAST(Dosage*, &(cur_dosagepresent[raw_sample_ctaw]));
        read_dosage_ct = PopcountWords(cur_dosagepresent, raw_sample_ctl);
        cur_vrec_end = &(cur_vrec_end[raw_sample_ctaw + DosageCtToAlignedWordCt(read_dosage_ct)]);

        if (is_dphase) {
          cur_dphasepresent = cur_vrec_end;
          cur_dphasedelta = R_CAST(SDosage*, &(cur_dphasepresent[raw_sample_ctaw]));
          read_dphase_ct = PopcountWords(cur_dphasepresent, raw_sample_ctl);
          cur_vrec_end = &(cur_vrec_end[raw_sample_ctaw + DosageCtToAlignedWordCt(read_dphase_ct)]);
        }
      }
      // Multiallelic dosage records: PgrGetRaw() appended the rare-alt
      // dosage (and dosage-phase) lists, since read_gflags then includes
      // kfPgenGlobalMultiallelicDosagePresent.  cur_md/cur_mdp track the
      // current version of these lists through the transformations below.
      RareAltList read_md;
      RareAltList read_mdp;
      RareAltList* cur_md = nullptr;
      RareAltList* cur_mdp = nullptr;
      read_mdp.sample_ct = 0;
      read_mdp.entry_ct = 0;
      if (is_dosage && (read_allele_ct > 2)) {
        cur_vrec_end = ParseRawRareAlt(cur_vrec_end, raw_sample_ct, &read_md);
        if (is_dphase) {
          cur_vrec_end = ParseRawRareAlt(cur_vrec_end, raw_sample_ct, &read_mdp);
        }
        if (old_sample_uidx_to_new || sample_include) {
          cur_md = &(md_bufs->lists[0]);
          CopyRareAltSubset(&read_md, sample_include, old_sample_uidx_to_new, sample_ct, md_bufs->dense_cts, md_bufs->offsets, cur_md);
          if (is_dphase) {
            cur_mdp = &(md_bufs->lists[2]);
            CopyRareAltSubset(&read_mdp, sample_include, old_sample_uidx_to_new, sample_ct, md_bufs->dense_cts, md_bufs->offsets, cur_mdp);
          } else {
            cur_mdp = &read_mdp;
          }
        } else {
          // This thread is permitted to mutate the input here.
          cur_md = &read_md;
          cur_mdp = &read_mdp;
        }
      }
      uint32_t write_rare01_ct = 0;
      uint32_t write_rare10_ct = 0;
      uint32_t write_dosage_ct = 0;
      uint32_t write_dphase_ct = 0;
      if (old_sample_uidx_to_new) {
        ZeroTrailingNyps(raw_sample_ct, loadbuf_iter);
        GenovecPermuteSubset(loadbuf_iter, sample_include, sample_include_interleaved_vec, old_sample_uidx_to_new, raw_sample_ct, sample_ct, write_genovec);
        // bugfix (22 Apr 2022): need to pass sample_ct rather than
        // raw_sample_ct to these functions.
        if (read_rare01_ct) {
          write_rare01_ct = CopyAndPermute8bit(sample_include, read_patch_01_set, read_patch_01_vals, old_sample_uidx_to_new, sample_ct, read_rare01_ct, write_patch_01_set, write_patch_01_vals);
        }
        if (read_rare10_ct) {
          write_rare10_ct = CopyAndPermute16bit(sample_include, read_patch_10_set, read_patch_10_vals, old_sample_uidx_to_new, sample_ct, read_rare10_ct, write_patch_10_set, write_patch_10_vals);
        }
        if (is_hphase) {
          UnpackAndPermuteHphase(all_hets, cur_phaseraw, sample_include, old_sample_uidx_to_new, raw_sample_ct, sample_ct, &cur_write_phasepresent, write_phaseinfo);
        }
        if (is_dosage) {
          write_dosage_ct = CopyAndPermute16bit(sample_include, cur_dosagepresent, cur_dosagevals, old_sample_uidx_to_new, sample_ct, read_dosage_ct, write_dosagepresent, write_dosagevals);
          if (is_dphase) {
            write_dphase_ct = CopyAndPermute16bit(sample_include, cur_dphasepresent, cur_dphasedelta, old_sample_uidx_to_new, sample_ct, read_dphase_ct, write_dphasepresent, write_dphasedeltas);
          }
        }
      } else if (sample_include) {
        CopyNyparrNonemptySubset(loadbuf_iter, sample_include, raw_sample_ct, sample_ct, write_genovec);
        if (is_mhc) {
          write_rare01_ct = Copy1bit8Subset(read_patch_01_set, read_patch_01_vals, sample_include, read_rare01_ct, sample_ct, write_patch_01_set, write_patch_01_vals);
          write_rare10_ct = Copy1bit16Subset(read_patch_10_set, read_patch_10_vals, sample_include, read_rare10_ct, sample_ct, write_patch_10_set, write_patch_10_vals);
        }
        if (is_hphase) {
          UnpackHphaseSubset(all_hets, cur_phaseraw, sample_include, sample_ct, &cur_write_phasepresent, write_phaseinfo);
        }
        if (is_dosage) {
          write_dosage_ct = Copy1bit16Subset(cur_dosagepresent, cur_dosagevals, sample_include, read_dosage_ct, sample_ct, write_dosagepresent, write_dosagevals);
          if (is_dphase) {
            write_dphase_ct = Copy1bit16Subset(cur_dphasepresent, cur_dphasedelta, sample_include, read_dphase_ct, sample_ct, write_dphasepresent, write_dphasedeltas);
          }
        }
      } else {
        // This thread is permitted to mutate the input.  But we need to be
        // careful about variable-size components like
        // write_patch_{01,10}_vals.
        write_genovec = loadbuf_iter;
        if (is_mhc) {
          write_rare01_ct = read_rare01_ct;
          write_rare10_ct = read_rare10_ct;
          // Allele permutation and --flip-subset can increase the number of
          // rare-alt patch entries, so they can't safely be applied in place.
          if ((!write_allele_permute) && (!flip_subset_variants)) {
            write_patch_01_set = read_patch_01_set;
            write_patch_10_set = read_patch_10_set;
            write_patch_01_vals = read_patch_01_vals;
            write_patch_10_vals = read_patch_10_vals;
          } else {
            if (write_rare01_ct) {
              memcpy(write_patch_01_set, read_patch_01_set, sample_ctl * sizeof(intptr_t));
              memcpy(write_patch_01_vals, read_patch_01_vals, sizeof(AlleleCode) * write_rare01_ct);
            } else {
              ZeroWArr(sample_ctl, write_patch_01_set);
            }
            if (write_rare10_ct) {
              memcpy(write_patch_10_set, read_patch_10_set, sample_ctl * sizeof(intptr_t));
              memcpy(write_patch_10_vals, read_patch_10_vals, 2 * sizeof(AlleleCode) * write_rare10_ct);
            } else {
              ZeroWArr(sample_ctl, write_patch_10_set);
            }
          }
        }
        if (is_hphase) {
          UnpackHphase(all_hets, cur_phaseraw, sample_ct, &cur_write_phasepresent, write_phaseinfo);
        }
        if (is_dosage) {
          CopyDosage(cur_dosagepresent, cur_dosagevals, sample_ct, read_dosage_ct, write_dosagepresent, write_dosagevals, &write_dosage_ct);
          if (is_dphase) {
            CopyDosage(cur_dphasepresent, R_CAST(Dosage*, cur_dphasedelta), sample_ct, read_dphase_ct, write_dphasepresent, R_CAST(Dosage*, write_dphasedeltas), &write_dphase_ct);
          }
        }
      }
      // multiallelic -> biallelic split:
      //   main thread will probably compute split mapping in advance (bitarray
      //   with filtered-and-split variant indices, set bit = unsplit variant
      //   or last variant in a split group)?  same pre-split variant can be
      //   loaded multiple times.
      // biallelic -> multiallelic merge:
      //   could require no multiallelic variants in remainder of dataset?
      //   if handled with pgenlib, PgfiMultiread,
      //   PgfiMultireadGetCachelineReq, and PgrGetRaw would need to be
      //   extended to take a merge-info parameter.  +both will be tricky...
      //   probably not worth it.
      //   compute merge pattern in MakePgenRobust() before main loop instead.
      //   main thread also performs the actual merge.
      // both should require sorted .pvar.
      // neither should require any handling in this function.
      if (write_allele_permute) {
        const AlleleCode* cur_write_allele_permute = &(write_allele_permute[write_allele_idx_offset_base]);
        uint32_t allele_order_changed = 0;
        for (uint32_t aidx = 0; aidx != read_allele_ct; ++aidx) {
          const uint32_t read_aidx = cur_write_allele_permute[aidx];
          if (read_aidx != aidx) {
            if (read_aidx != kMissingAlleleCode) {
              allele_order_changed = 1;
            }
            break;
          }
        }
        if (allele_order_changed) {
          if (read_allele_ct == 2) {
            GenovecInvertUnsafe(sample_ct, write_genovec);
            if (is_hphase) {
              // trailing bits don't matter
              BitvecInvert(sample_ctl, write_phaseinfo);
            }
            if (write_dosage_ct) {
              BiallelicDosage16Invert(write_dosage_ct, write_dosagevals);
              if (write_dphase_ct) {
                BiallelicDphase16Invert(write_dphase_ct, write_dphasedeltas);
              }
            }
          } else {
            // cur_write_allele_permute[write_aidx] is read_aidx.  Invert.
            for (uint32_t write_aidx = 0; write_aidx != write_allele_ct; ++write_aidx) {
              const uint32_t read_aidx = cur_write_allele_permute[write_aidx];
              ac_remap[read_aidx] = write_aidx;
            }
            PglMultiallelicSparseToDense(write_genovec, write_patch_01_set, write_patch_01_vals, write_patch_10_set, write_patch_10_vals, ac_remap, sample_ct, write_rare01_ct, write_rare10_ct, ac_flipped, wide_codes_buf);
            if (is_hphase) {
              BitvecXor(ac_flipped, sample_ctl, write_phaseinfo);
            }
            PglMultiallelicDenseToSparse(wide_codes_buf, sample_ct, write_genovec, write_patch_01_set, write_patch_01_vals, write_patch_10_set, write_patch_10_vals, &write_rare01_ct, &write_rare10_ct);
          }
        }
        if (cur_md && write_dosage_ct) {
          // Remap each sample's per-allele dosages (and deltas).  This also
          // handles dropped (trimmed) alleles, which must have no dosage.
          AlleleCode md_remap[kPglMaxAlleleCt + 1];
          memset(md_remap, kMissingAlleleCode, read_allele_ct * sizeof(AlleleCode));
          for (uint32_t write_aidx = 0; write_aidx != write_allele_ct; ++write_aidx) {
            const uint32_t read_aidx = cur_write_allele_permute[write_aidx];
            if (read_aidx != kMissingAlleleCode) {
              md_remap[read_aidx] = write_aidx;
            }
          }
          RareAltList* md_dst = (cur_md == &(md_bufs->lists[0]))? (&(md_bufs->lists[1])) : (&(md_bufs->lists[0]));
          RareAltList* mdp_dst = (cur_mdp == &(md_bufs->lists[2]))? (&(md_bufs->lists[3])) : (&(md_bufs->lists[2]));
          if (unlikely(RemapMultiallelicDosages(write_dosagepresent, write_dphasepresent, nullptr, md_remap, sample_ct, write_dosage_ct, write_dphase_ct, cur_md, cur_mdp, write_dosagevals, write_dphasedeltas, md_dst, mdp_dst))) {
            new_err_info = (S_CAST(uint64_t, write_idx + variant_idx_offset) << 32) | S_CAST(uint32_t, kPglRetInconsistentInput);
            goto MakePgenThread_err;
          }
          cur_md = md_dst;
          if (write_dphase_ct) {
            cur_mdp = mdp_dst;
          }
        }
      }
      if (write_dosage_ct && (write_allele_ct > 2) && (hard_call_halfdist || fill_missing_from_dosage || (dosage_erase_halfdist < kDosage4th))) {
        // explicit phasepresent required
        if (write_phasepresent) {
          if (!is_hphase) {
            ZeroWArr(sample_ctl, write_phasepresent);
          } else if (!cur_write_phasepresent) {
            if (write_rare10_ct) {
              PgrDetectGenoarrHetsMultiallelic(write_genovec, write_patch_10_set, write_patch_10_vals, sample_ct, write_phasepresent);
            } else {
              PgrDetectGenoarrHets(write_genovec, sample_ct, write_phasepresent);
            }
          } else if (cur_write_phasepresent != write_phasepresent) {
            memcpy(write_phasepresent, cur_write_phasepresent, sample_ctl * sizeof(intptr_t));
          }
          cur_write_phasepresent = write_phasepresent;
        }
        RareAltList empty_list;
        memset(&empty_list, 0, sizeof(RareAltList));
        ApplyMultiallelicDosageCallOps(cur_md? cur_md : (&empty_list), (cur_md && write_dphase_ct)? cur_mdp : (&empty_list), sample_ct, hard_call_halfdist? (kDosage4th - hard_call_halfdist) : UINT32_MAX, fill_missing_from_dosage, (dosage_erase_halfdist < kDosage4th)? (kDosage4th - dosage_erase_halfdist) : UINT32_MAX, md_bufs, write_genovec, &write_patch_01_set, &write_patch_01_vals, &write_patch_10_set, &write_patch_10_vals, &write_rare01_ct, &write_rare10_ct, write_phasepresent, write_phaseinfo, write_dosagepresent, write_dosagevals, &write_dosage_ct, write_dphasepresent, write_dphasedeltas, &write_dphase_ct);
        if (write_phasepresent) {
          is_hphase = !AllWordsAreZero(write_phasepresent, sample_ctl);
        }
        if (late_dosage_erase) {
          write_dosage_ct = 0;
          write_dphase_ct = 0;
        }
      } else if (write_dosage_ct) {
        if (hard_call_halfdist || fill_missing_from_dosage || (dosage_erase_halfdist < kDosage4th)) {
          assert((!write_rare01_ct) && (!write_rare10_ct));
          if (is_hphase && (!cur_write_phasepresent)) {
            // explicit phasepresent required for these
            cur_write_phasepresent = write_phasepresent;
            // unsafe to just copy all_hets, because we may have resorted
            PgrDetectGenoarrHets(write_genovec, sample_ct, write_phasepresent);
          }
          ApplyBiallelicDosageCallOps(sample_ct, hard_call_halfdist, fill_missing_from_dosage, dosage_erase_halfdist, write_genovec, write_phasepresent, write_phaseinfo, write_dosagepresent, write_dosagevals, write_dphasepresent, write_dphasedeltas, tmp_dphasedeltas, &is_hphase, &write_dosage_ct, &write_dphase_ct);
        }
        if (late_dosage_erase) {
          write_dosage_ct = 0;
          write_dphase_ct = 0;
        }
      }
      // moved after --hard-call-threshold, since it makes sense to
      // immediately erase fresh het haploid calls
      // For multiallelic dosage records, the hardcall-erasing operations below
      // don't erase the dosages of altx/alty hets they set to missing; that's
      // handled afterward, by comparing against a genovec snapshot.
      // Multiallelic 'keep-dosage' is handled separately, since the biallelic
      // helpers would attribute new dosages to ALT1.
      const uint32_t md_keep_dosage = (write_allele_ct > 2) && ((set_invalid_haploid_missing_keep_dosage && is_haploid_nonmt) || (set_mixed_mt_missing_keep_dosage && is_mt));
      const uint32_t md_erase_check = (!md_keep_dosage) && cur_md && write_dosage_ct && ((set_invalid_haploid_missing && is_haploid_nonmt) || (set_mixed_mt_missing && is_mt));
      if (md_erase_check) {
        memcpy(md_bufs->genovec_snapshot, write_genovec, sample_ctl2 * sizeof(intptr_t));
      }
      if (md_keep_dosage) {
        // As in the biallelic case, the affected samples lose their
        // dosage-phase values.
        if (is_x) {
          EraseMaleDphases(sex_male_collapsed, &write_dphase_ct, write_dphasepresent, write_dphasedeltas);
        } else {
          write_dphase_ct = 0;
        }
        RareAltList empty_list;
        memset(&empty_list, 0, sizeof(RareAltList));
        if (cur_md) {
          FilterRareAlt(write_dosagepresent, sample_ct, cur_md);
        }
        RareAltList* md_dst = (cur_md == &(md_bufs->lists[0]))? (&(md_bufs->lists[1])) : (&(md_bufs->lists[0]));
        MultiallelicHetMissingKeepdosage(is_x? sex_male_collapsed : nullptr, cur_md? cur_md : (&empty_list), sample_ct, md_bufs, write_genovec, &write_patch_01_set, &write_patch_01_vals, &write_patch_10_set, &write_patch_10_vals, &write_rare01_ct, &write_rare10_ct, write_dosagepresent, write_dosagevals, &write_dosage_ct, md_dst);
        cur_md = md_dst;
        if (is_x) {
          if (is_hphase && cur_write_phasepresent) {
            if (!write_rare10_ct) {
              MaskGenoarrHetsUnsafe(write_genovec, sample_ctl2, cur_write_phasepresent);
            } else {
              MaskGenoarrHetsMultiallelicUnsafe(write_genovec, write_patch_10_set, write_patch_10_vals, sample_ctl2, cur_write_phasepresent);
            }
            is_hphase = !AllWordsAreZero(write_phasepresent, sample_ctl);
          }
        } else {
          if (is_y) {
            // all female chrY calls to missing, dosages included
            InterleavedSetMissingCleardosage(sex_female_collapsed, sex_female_collapsed_interleaved, sample_ctv2, write_genovec, &write_dosage_ct, write_dosagepresent, write_dosagevals);
            if (write_rare01_ct) {
              ClearGenoarrMissing1bit8Unsafe(write_genovec, &write_rare01_ct, write_patch_01_set, write_patch_01_vals);
            }
            if (write_rare10_ct) {
              ClearGenoarrMissing1bit16Unsafe(write_genovec, &write_rare10_ct, write_patch_10_set, write_patch_10_vals);
            }
          }
          is_hphase = 0;
        }
      } else if (set_invalid_haploid_missing && is_haploid_nonmt) {
        if (is_x) {
          EraseMaleDphases(sex_male_collapsed, &write_dphase_ct, write_dphasepresent, write_dphasedeltas);
          if (!set_invalid_haploid_missing_keep_dosage) {
            // need to erase dosages associated with the hardcalls we're
            // about to clear

            // male 0/x hets to missing
            SetMaleHetMissingCleardosage(sex_male_collapsed, sex_male_collapsed_interleaved, sample_ctv2, write_genovec, &write_dosage_ct, write_dosagepresent, write_dosagevals);
            // male x/y hets to missing
            if (write_rare10_ct) {
              SetMaleAltxyHetMissing(sex_male_collapsed, write_genovec, &write_rare10_ct, write_patch_10_set, write_patch_10_vals);
            }
          } else {
            assert(!write_rare01_ct);
            assert(!write_rare10_ct);
            // need to generate a new unphased dosage for each cleared
            // hardcall lacking a dosage entry
            SetMaleHetMissingKeepdosage(sex_male_collapsed, sex_male_collapsed_interleaved, sample_ctl2, write_genovec, &write_dosage_ct, write_dosagepresent, write_dosagevals);
          }
          if (is_hphase && cur_write_phasepresent) {
            // bugfix (28 Jul 2018): I was on crack when I moved this code
            // before SetMaleHetMissing{Clear,Keep}dosage() on 31 Mar
            if (!write_rare10_ct) {
              MaskGenoarrHetsUnsafe(write_genovec, sample_ctl2, cur_write_phasepresent);
            } else {
              MaskGenoarrHetsMultiallelicUnsafe(write_genovec, write_patch_10_set, write_patch_10_vals, sample_ctl2, cur_write_phasepresent);
            }
            is_hphase = !AllWordsAreZero(write_phasepresent, sample_ctl);
          }
          if (write_rare01_ct) {
            ClearGenoarrMissing1bit8Unsafe(write_genovec, &write_rare01_ct, write_patch_01_set, write_patch_01_vals);
          }
        } else {
          // all hets to missing
          // may want to move is_hphase zeroing in front
          if (!set_invalid_haploid_missing_keep_dosage) {
            SetHetMissingCleardosage(sample_ctl2, write_genovec, &write_dosage_ct, write_dosagepresent, write_dosagevals);
          } else {
            // bugfix: SetHetMissingKeepdosage() requires trailing genovec entries
            // to be zero (otherwise they can yield dosages past the last sample)
            ZeroTrailingNyps(sample_ct, write_genovec);
            SetHetMissingKeepdosage(sample_ctl2, write_genovec, &write_dosage_ct, write_dosagepresent, write_dosagevals);
          }
          if (is_y) {
            InterleavedSetMissingCleardosage(sex_female_collapsed, sex_female_collapsed_interleaved, sample_ctv2, write_genovec, &write_dosage_ct, write_dosagepresent, write_dosagevals);
            // bugfix: drop the patch entries of female altx/altx calls that
            // were just set to missing
            if (write_rare10_ct) {
              ClearGenoarrMissing1bit16Unsafe(write_genovec, &write_rare10_ct, write_patch_10_set, write_patch_10_vals);
            }
          }
          is_hphase = 0;
          write_rare01_ct = 0;
          if (write_rare10_ct) {
            // bugfix (6 Aug 2025): had the wrong operation here
            SetAltxyHetMissing(write_genovec, &write_rare10_ct, write_patch_10_set, write_patch_10_vals);
          }
          write_dphase_ct = 0;
        }
      } else if (set_mixed_mt_missing && is_mt) {
        if (!set_mixed_mt_missing_keep_dosage) {
          // all hets to missing
          SetHetMissingCleardosage(sample_ctl2, write_genovec, &write_dosage_ct, write_dosagepresent, write_dosagevals);
        } else {
          // bugfix: SetHetMissingKeepdosage() requires trailing genovec entries
          // to be zero (otherwise they can yield dosages past the last sample)
          ZeroTrailingNyps(sample_ct, write_genovec);
          SetHetMissingKeepdosage(sample_ctl2, write_genovec, &write_dosage_ct, write_dosagepresent, write_dosagevals);
        }
        is_hphase = 0;
        write_rare01_ct = 0;
        if (write_rare10_ct) {
          SetAltxyHetMissing(write_genovec, &write_rare10_ct, write_patch_10_set, write_patch_10_vals);
        }
        write_dphase_ct = 0;
      }
      if (md_erase_check) {
        EraseNewlyMissingDosages(md_bufs->genovec_snapshot, write_genovec, sample_ct, md_bufs->bitvec_tmp, &write_dosage_ct, write_dosagepresent, write_dosagevals, &write_dphase_ct, write_dphasepresent, write_dphasedeltas);
      }
      if (erase_map) {
        uint32_t at_least_one_geno_erased = 0;
        if (set_me_missing) {
          ZeroWArr(sample_ctl, erase_map);
          const uint32_t cur_mendel_error_ct = EraseMendelErrors(fip, sex_male_collapsed, sex_male_collapsed_interleaved, sex_female_collapsed, sex_female_collapsed_interleaved, sample_ct, male_ct, female_ct, is_x, is_y, is_mt, write_genovec, &write_rare01_ct, write_patch_01_set, write_patch_01_vals, &write_rare10_ct, write_patch_10_set, write_patch_10_vals, erase_map, genovec_buf, wide_codes_buf);
          mendel_error_ct += cur_mendel_error_ct;
          at_least_one_geno_erased = (cur_mendel_error_ct != 0);
        }
        if (next_zero_cluster_idx == write_idx) {
          if (!set_me_missing) {
            ZeroWArr(sample_ctl, erase_map);
          }
          at_least_one_geno_erased = 1;
          do {
            const uint32_t cat_idx = S_CAST(uint32_t, *zero_cluster_entries_iter);
            InterleavedSetMissing(zero_cluster_interleaved_masks[cat_idx], sample_ctv2, write_genovec);
            BitvecOr(zero_cluster_bitmasks[cat_idx], sample_ctl, erase_map);
            ++zero_cluster_entries_iter;
            next_zero_cluster_idx = (*zero_cluster_entries_iter >> 32) - variant_idx_offset;
          } while (next_zero_cluster_idx == write_idx);
          // drop patch entries for newly-missing hardcalls
          if (write_rare01_ct) {
            ClearGenoarrMissing1bit8Unsafe(write_genovec, &write_rare01_ct, write_patch_01_set, write_patch_01_vals);
          }
          if (write_rare10_ct) {
            ClearGenoarrMissing1bit16Unsafe(write_genovec, &write_rare10_ct, write_patch_10_set, write_patch_10_vals);
          }
        }
        if (at_least_one_geno_erased) {
          // bugfix: when cur_write_phasepresent is null (every het phased),
          // write_phasepresent holds a previous variant's contents; this
          // could drop the variant's phase.  (Nothing needs to change in
          // that case, since the erased genotypes are no longer hets.)
          if (is_hphase && cur_write_phasepresent) {
            BitvecInvmask(erase_map, sample_ctl, cur_write_phasepresent);
            is_hphase = !AllWordsAreZero(cur_write_phasepresent, sample_ctl);
          }
          EraseDosages(erase_map, &write_dosage_ct, write_dosagepresent, write_dosagevals);
          EraseDphases(erase_map, &write_dphase_ct, write_dphasepresent, write_dphasedeltas);
        }
      }
      if (flip_subset_variants && IsSet(flip_subset_variants, variant_idx_offset + write_idx)) {
        const AlleleCode* cur_flip_subset_permute = &(flip_subset_permute[write_allele_idx_offset_base]);
        if (write_allele_ct == 2) {
          if (unlikely(FlipSubsetBiallelic(flip_subset_samples_interleaved, flip_subset_samples, cur_flip_subset_permute, write_dosagepresent, write_dphasepresent, sample_ct, is_hphase, write_dosage_ct, write_dphase_ct, write_genovec, write_phaseinfo, write_dosagevals, write_dphasedeltas))) {
            new_err_info = (S_CAST(uint64_t, write_idx + variant_idx_offset) << 32) | S_CAST(uint32_t, kPglRetInconsistentInput);
            goto MakePgenThread_err;
          }
        } else {
          if (cur_md && write_dosage_ct) {
            // Apply the same allele permutation to the --flip-subset samples'
            // dosages; it's an error for one with a nonzero dosage on an
            // allele without a complement.  Dosage-phase deltas are
            // per-haplotype, so unlike the hardcall phase, they don't need to
            // be adjusted when the allele order of a het changes.
            // First drop the rare-alt entries of samples whose dosages were
            // erased above.
            FilterRareAlt(write_dosagepresent, sample_ct, cur_md);
            if (cur_mdp) {
              FilterRareAlt(write_dphase_ct? write_dphasepresent : nullptr, sample_ct, cur_mdp);
            }
            RareAltList* md_dst = (cur_md == &(md_bufs->lists[0]))? (&(md_bufs->lists[1])) : (&(md_bufs->lists[0]));
            RareAltList* mdp_dst = (cur_mdp == &(md_bufs->lists[2]))? (&(md_bufs->lists[3])) : (&(md_bufs->lists[2]));
            if (unlikely(RemapMultiallelicDosages(write_dosagepresent, write_dphasepresent, flip_subset_samples, cur_flip_subset_permute, sample_ct, write_dosage_ct, write_dphase_ct, cur_md, cur_mdp, write_dosagevals, write_dphasedeltas, md_dst, mdp_dst))) {
              new_err_info = (S_CAST(uint64_t, write_idx + variant_idx_offset) << 32) | S_CAST(uint32_t, kPglRetInconsistentInput);
              goto MakePgenThread_err;
            }
            cur_md = md_dst;
            if (write_dphase_ct) {
              cur_mdp = mdp_dst;
            }
          }
          if (unlikely(FlipSubsetMultiallelic(flip_subset_samples, cur_flip_subset_permute, sample_ct, is_hphase, write_genovec, &write_rare01_ct, write_patch_01_set, write_patch_01_vals, &write_rare10_ct, write_patch_10_set, write_patch_10_vals, write_phaseinfo, wide_codes_buf))) {
            new_err_info = (S_CAST(uint64_t, write_idx + variant_idx_offset) << 32) | S_CAST(uint32_t, kPglRetInconsistentInput);
            goto MakePgenThread_err;
          }
        }
      }
      if (fill_missing_with_ref) {
        if (!write_dosage_ct) {
          if (!is_y) {
            SetMissingRef(sample_ctl2, write_genovec);
          } else {
            SetMissingRefY(sex_female_collapsed_interleaved, sample_ctv2, write_genovec);
          }
        } else {
          if (!is_y) {
            SetMissingRefDosage(write_dosagepresent, sample_ct, write_genovec);
          } else {
            SetMissingRefDosageY(sex_female_collapsed, write_dosagepresent, sample_ct, write_genovec);
          }
        }
      }
      ZeroTrailingNyps(sample_ct, write_genovec);
      if (emp) {
        PgenEmit* emitp = &(emits[write_idx]);
        emitp->kind = kPgenEmitNone;
        emp->emit = emitp;
        emp->arena_iter = &(emit_arena[write_idx * emit_max_byte_ct]);
        emp->arena_end = &(emp->arena_iter[emit_max_byte_ct]);
      } else if (spgwp) {
        if (pwcp->fwrite_bufp >= &(pwcp->fwrite_buf[kPglFwriteBlockSize])) {
          const uintptr_t cur_byte_ct = pwcp->fwrite_bufp - pwcp->fwrite_buf;
          if (unlikely(fwrite_checked(pwcp->fwrite_buf, cur_byte_ct, GET_PRIVATE(*spgwp, pgen_outfile)))) {
            // only one writer thread, so don't need to worry about clobbering
            // information about another error
            ctx->write_errno = errno;

            new_err_info = (S_CAST(uint64_t, write_idx + variant_idx_offset) << 32) | S_CAST(uint32_t, kPglRetWriteFail);
            goto MakePgenThread_err;
          }
          pwcp->vblock_fpos_offset += cur_byte_ct;
          pwcp->fwrite_bufp = pwcp->fwrite_buf;
        }
      }
      if ((write_allele_ct > 2) && write_dosage_ct) {
        // Multiallelic dosage record.  Drop rare-alt entries of samples whose
        // dosage (or dosage-phase value) was erased above.
        PgenVariant pgv;
        memset(&pgv, 0, sizeof(PgenVariant));
        if (cur_md) {
          FilterRareAlt(write_dosagepresent, sample_ct, cur_md);
          // (cur_mdp is null when 'keep-dosage' gave a hardcall-only record
          // its dosages)
          if (cur_mdp) {
            FilterRareAlt(write_dphase_ct? write_dphasepresent : nullptr, sample_ct, cur_mdp);
          }
          pgv.multidosage_present = cur_md->present;
          pgv.multidosage_cts = cur_md->cts;
          pgv.multidosage_codes = cur_md->codes;
          pgv.multidosage_vals = cur_md->vals;
          pgv.multidosage_sample_ct = cur_md->sample_ct;
          if (write_dphase_ct) {
            pgv.multidphase_present = cur_mdp->present;
            pgv.multidphase_cts = cur_mdp->cts;
            pgv.multidphase_codes = cur_mdp->codes;
            pgv.multidphase_delta = R_CAST(int16_t*, cur_mdp->vals);
            pgv.multidphase_sample_ct = cur_mdp->sample_ct;
          }
        }
        pgv.genovec = write_genovec;
        pgv.patch_01_set = write_patch_01_set;
        pgv.patch_01_vals = write_patch_01_vals;
        pgv.patch_01_ct = write_rare01_ct;
        pgv.patch_10_set = write_patch_10_set;
        pgv.patch_10_vals = write_patch_10_vals;
        pgv.patch_10_ct = write_rare10_ct;
        if (is_hphase) {
          // The writer needs an exact phased-het set.
          uintptr_t* phased_hets = md_bufs->bitvec_tmp;
          if (write_rare10_ct) {
            PgrDetectGenoarrHetsMultiallelic(write_genovec, write_patch_10_set, write_patch_10_vals, sample_ct, phased_hets);
          } else {
            PgrDetectGenoarrHets(write_genovec, sample_ct, phased_hets);
          }
          if (cur_write_phasepresent) {
            BitvecAnd(cur_write_phasepresent, sample_ctl, phased_hets);
          }
          pgv.phasepresent = phased_hets;
          pgv.phaseinfo = write_phaseinfo;
          pgv.phasepresent_ct = PopcountWords(phased_hets, sample_ctl);
        }
        pgv.dosage_present = write_dosagepresent;
        pgv.dosage_main = write_dosagevals;
        pgv.dosage_ct = write_dosage_ct;
        pgv.dphase_present = write_dphasepresent;
        pgv.dphase_delta = write_dphasedeltas;
        pgv.dphase_ct = write_dphase_ct;
        PglErr write_reterr = kPglRetSuccess;
        if (emp) {
          PgenEmitMultiallelicGenovecDphase16(&pgv, write_allele_ct, emp);
        } else {
          write_reterr = PwcAppendMultiallelicGenovecDphase16(&pgv, write_allele_ct, pwcp);
        }
        if (unlikely(write_reterr)) {
          new_err_info = (S_CAST(uint64_t, write_idx + variant_idx_offset) << 32) | S_CAST(uint32_t, write_reterr);
          goto MakePgenThread_err;
        }
      } else if ((!write_rare01_ct) && (!write_rare10_ct)) {
        if ((!is_hphase) && (!write_dphase_ct)) {
          if (emp) {
            PgenEmitBiallelicGenovecDosage16(write_genovec, write_dosagepresent, write_dosagevals, write_dosage_ct, emp);
          } else if (unlikely(PwcAppendBiallelicGenovecDosage16(write_genovec, write_dosagepresent, write_dosagevals, write_dosage_ct, pwcp))) {
            new_err_info = (S_CAST(uint64_t, write_idx + variant_idx_offset) << 32) | S_CAST(uint32_t, kPglRetVarRecordTooLarge);
            goto MakePgenThread_err;
          }
        } else {
          if (!is_hphase) {
            ZeroWArr(sample_ctl, write_phasepresent);
          }
          // extraneous phaseinfo bits may be set
          if (emp) {
            PgenEmitBiallelicGenovecDphase16(write_genovec, cur_write_phasepresent, write_phaseinfo, write_dosagepresent, write_dphasepresent, write_dosagevals, write_dphasedeltas, write_dosage_ct, write_dphase_ct, emp);
          } else if (unlikely(PwcAppendBiallelicGenovecDphase16(write_genovec, cur_write_phasepresent, write_phaseinfo, write_dosagepresent, write_dphasepresent, write_dosagevals, write_dphasedeltas, write_dosage_ct, write_dphase_ct, pwcp))) {
            new_err_info = (S_CAST(uint64_t, write_idx + variant_idx_offset) << 32) | S_CAST(uint32_t, kPglRetVarRecordTooLarge);
            goto MakePgenThread_err;
          }
        }
      } else {
        // multiallelic, no dosages (multiallelic dosage records were written
        // above)
        if (!is_hphase) {
          if (emp) {
            PgenEmitMultiallelicSparse(write_genovec, write_patch_01_set, write_patch_01_vals, write_patch_10_set, write_patch_10_vals, write_allele_ct, write_rare01_ct, write_rare10_ct, emp);
          } else if (unlikely(PwcAppendMultiallelicSparse(write_genovec, write_patch_01_set, write_patch_01_vals, write_patch_10_set, write_patch_10_vals, write_allele_ct, write_rare01_ct, write_rare10_ct, pwcp))) {
            new_err_info = (S_CAST(uint64_t, write_idx + variant_idx_offset) << 32) | S_CAST(uint32_t, kPglRetVarRecordTooLarge);
            goto MakePgenThread_err;
          }
        } else {
          if (emp) {
            PgenEmitMultiallelicGenovecHphase(write_genovec, write_patch_01_set, write_patch_01_vals, write_patch_10_set, write_patch_10_vals, cur_write_phasepresent, write_phaseinfo, write_allele_ct, write_rare01_ct, write_rare10_ct, emp);
          } else if (unlikely(PwcAppendMultiallelicGenovecHphase(write_genovec, write_patch_01_set, write_patch_01_vals, write_patch_10_set, write_patch_10_vals, cur_write_phasepresent, write_phaseinfo, write_allele_ct, write_rare01_ct, write_rare10_ct, pwcp))) {
            new_err_info = (S_CAST(uint64_t, write_idx + variant_idx_offset) << 32) | S_CAST(uint32_t, kPglRetVarRecordTooLarge);
            goto MakePgenThread_err;
          }
        }
      }
      loadbuf_iter = cur_vrec_end;
    }
    if (emp && (seg_start < write_idx_end)) {
      goto MakePgenThread_next_seg;
    }
    parity = 1 - parity;
    variant_idx_offset += cur_block_write_ct;
    while (0) {
    MakePgenThread_err:
      UpdateU64IfSmaller(new_err_info, &ctx->err_info);
    }
  } while (!THREAD_BLOCK_FINISH(arg));
  if (ctx->thread_mendel_error_cts) {
    ctx->thread_mendel_error_cts[tidx] = mendel_error_ct;
  }
  THREAD_RETURN;
}

void SplitNonrefFlags(const uintptr_t* old_nonref_flags, const uintptr_t* variant_include, const uintptr_t* allele_idx_offsets, const char* const* allele_storage, uint32_t variant_ct, uint32_t only_split_snps, uintptr_t* nonref_flags_write) {
  // Variant-iteration logic based off PlanMultiallelicSplit().
  // Assumes nonref_flags_write zeroed out.
  uint32_t write_variant_idx = 0;
  uintptr_t variant_uidx_base = 0;
  uintptr_t cur_bits = variant_include[0];
  for (uint32_t variant_idx = 0; variant_idx != variant_ct; ++variant_idx) {
    const uint32_t variant_uidx = BitIter1(variant_include, &variant_uidx_base, &cur_bits);
    const uintptr_t allele_idx_offset_base = allele_idx_offsets[variant_uidx];
    const uint32_t allele_ct = allele_idx_offsets[variant_uidx + 1] - allele_idx_offset_base;
    uint32_t write_variant_idx_next = write_variant_idx + allele_ct - 1;
    if ((allele_ct > 2) && only_split_snps) {
      const char* const* cur_alleles = &(allele_storage[allele_idx_offset_base]);
      for (uint32_t aidx = 0; aidx != allele_ct; ++aidx) {
        if (cur_alleles[aidx][1] != '\0') {
          write_variant_idx_next = write_variant_idx + 1;
          break;
        }
      }
    }
    if (IsSet(old_nonref_flags, variant_uidx)) {
      FillBitsNz(write_variant_idx, write_variant_idx_next, nonref_flags_write);
    }
    write_variant_idx = write_variant_idx_next;
  }
}

// Parallel MakePgenRobust() worker cap for jobs without per-sample work.
// (M2 Pro measurements; on dosage data with 5k-20k samples, 12 threads were
// 6-15% slower than 8.)
CONSTI32(kMakePgenRobustLightMaxWorkerCt, 7);

// Parallel MakePgenRobust() segment-size cap, in variants.
CONSTI32(kMakePgenRobustMaxSegSize, 64);

static PglErr MakePgenRobustReplay(const PgenEmit* emits, uint32_t emit_ct, STPgenWriter* spgwp) {
  for (uint32_t emit_idx = 0; emit_idx != emit_ct; ++emit_idx) {
    const PglErr reterr = PgenEmitReplay(&(emits[emit_idx]), spgwp);
    if (unlikely(reterr)) {
      return reterr;
    }
  }
  return kPglRetSuccess;
}

// Worker-side raw loading (see MakePgenCtx.worker_pgrs) sizing pre-pass:
// sets *max_byte_ct_ptr to the largest span PgfiMultiread() must load for a
// block of block_size consecutive output variants (starting from the first
// one's LD base).  Returns 1 if some block's span covers over 4x as many
// variant_include variants as the block needs; it's better to fall back on
// per-variant reads for such scattered blocks (possible with --sort-vars).
// With multiallelic split (write_variant_ct > variant_ct; the variants are
// never reordered then), an input variant yields one output variant per ALT
// allele when its allele count differs from the output's.
static BoolErr MakePgenRobustBlockSpans(const uintptr_t* variant_include, const uint32_t* new_variant_idx_to_old, const uintptr_t* allele_idx_offsets, const uintptr_t* write_allele_idx_offsets, const PgenFileInfo* pgfip, uint32_t variant_ct, uint32_t write_variant_ct, uint32_t block_size, uint64_t* max_byte_ct_ptr) {
  uint64_t max_byte_ct = 0;
  uintptr_t variant_uidx_base = 0;
  uintptr_t cur_bits = variant_include[0];
  if (write_variant_ct != variant_ct) {
    assert(!new_variant_idx_to_old);
    uint32_t write_idx = 0;
    uint32_t cur_block_idx = UINT32_MAX;
    uint32_t cur_uidx_min = 0;
    uint32_t cur_uidx_max = 0;
    for (uint32_t variant_idx = 0; variant_idx != variant_ct; ++variant_idx) {
      const uint32_t variant_uidx = BitIter1(variant_include, &variant_uidx_base, &cur_bits);
      const uint32_t read_allele_ct = allele_idx_offsets[variant_uidx + 1] - allele_idx_offsets[variant_uidx];
      // (write_allele_idx_offsets is null when the output is all-biallelic)
      const uint32_t write_allele_ct = write_allele_idx_offsets? (write_allele_idx_offsets[write_idx + 1] - write_allele_idx_offsets[write_idx]) : 2;
      const uint32_t rec_ct = (read_allele_ct == write_allele_ct)? 1 : (read_allele_ct - 1);
      const uint32_t last_block_idx = (write_idx + rec_ct - 1) / block_size;
      for (uint32_t block_idx = write_idx / block_size; block_idx <= last_block_idx; ++block_idx) {
        if (block_idx != cur_block_idx) {
          if (cur_block_idx != UINT32_MAX) {
            const uint64_t byte_ct = GetPgfiFpos(pgfip, cur_uidx_max + 1) - GetPgfiLdbaseFpos(pgfip, cur_uidx_min);
            max_byte_ct = MAXV(max_byte_ct, byte_ct);
          }
          cur_block_idx = block_idx;
          cur_uidx_min = variant_uidx;
        }
        cur_uidx_max = variant_uidx;
      }
      write_idx += rec_ct;
    }
    const uint64_t byte_ct = GetPgfiFpos(pgfip, cur_uidx_max + 1) - GetPgfiLdbaseFpos(pgfip, cur_uidx_min);
    *max_byte_ct_ptr = MAXV(max_byte_ct, byte_ct);
    return 0;
  }
  for (uint32_t block_start = 0; block_start < variant_ct; block_start += block_size) {
    const uint32_t block_end = MINV(block_start + block_size, variant_ct);
    uint32_t uidx_min;
    uint32_t uidx_max;
    if (!new_variant_idx_to_old) {
      uidx_min = BitIter1(variant_include, &variant_uidx_base, &cur_bits);
      uidx_max = uidx_min;
      for (uint32_t variant_idx = block_start + 1; variant_idx != block_end; ++variant_idx) {
        uidx_max = BitIter1(variant_include, &variant_uidx_base, &cur_bits);
      }
    } else {
      uidx_min = UINT32_MAX;
      uidx_max = 0;
      for (uint32_t variant_idx = block_start; variant_idx != block_end; ++variant_idx) {
        const uint32_t variant_uidx = new_variant_idx_to_old[variant_idx];
        uidx_min = MINV(uidx_min, variant_uidx);
        uidx_max = MAXV(uidx_max, variant_uidx);
      }
      if (PopcountBitRange(variant_include, uidx_min, uidx_max + 1) > 4 * S_CAST(uint64_t, block_end - block_start)) {
        return 1;
      }
    }
    const uint64_t byte_ct = GetPgfiFpos(pgfip, uidx_max + 1) - GetPgfiLdbaseFpos(pgfip, uidx_min);
    if (byte_ct > max_byte_ct) {
      max_byte_ct = byte_ct;
    }
  }
  *max_byte_ct_ptr = max_byte_ct;
  return 0;
}

// Allocates MakePgenThread()'s per-thread buffers for thread_ct threads.
static BoolErr MakePgenAllocThreadBufs(uint32_t thread_ct, uint32_t raw_sample_ct, uint32_t sample_ct, uint32_t write_genovecs_needed, uint32_t erase_maps_needed, uint32_t set_me_missing, uint32_t write_mhc_needed, uint32_t wide_codes_needed, uint32_t ac_remap_needed, uint32_t duo_exists, uint32_t max_read_allele_ct, uint32_t read_or_write_phase_present, uint32_t read_phase_present, uint32_t read_or_write_dosage_present, uint32_t read_or_write_dphase_present, uint32_t max_md_allele_ct, MakePgenCtx* ctx) {
  const uint32_t raw_sample_ctl = BitCtToWordCt(raw_sample_ct);
  const uint32_t sample_ctl2 = NypCtToWordCt(sample_ct);
  const uint32_t sample_ctl = BitCtToWordCt(sample_ct);
  ctx->thread_write_genovecs = nullptr;
  if (write_genovecs_needed) {
    if (unlikely(bigstack_alloc_wp(thread_ct, &ctx->thread_write_genovecs))) {
      return 1;
    }
    for (uint32_t tidx = 0; tidx != thread_ct; ++tidx) {
      if (unlikely(bigstack_alloc_w(sample_ctl2, &(ctx->thread_write_genovecs[tidx])))) {
        return 1;
      }
    }
  }
  ctx->thread_erase_maps = nullptr;
  ctx->thread_genovec_bufs = nullptr;
  ctx->thread_mendel_error_cts = nullptr;
  if (erase_maps_needed) {
    if (unlikely(bigstack_alloc_wp(thread_ct, &ctx->thread_erase_maps))) {
      return 1;
    }
    for (uint32_t tidx = 0; tidx != thread_ct; ++tidx) {
      if (unlikely(bigstack_alloc_w(sample_ctl, &(ctx->thread_erase_maps[tidx])))) {
        return 1;
      }
    }
    if (set_me_missing) {
      if (unlikely(bigstack_calloc_u64(thread_ct, &ctx->thread_mendel_error_cts) ||
                   bigstack_alloc_wp(thread_ct, &ctx->thread_genovec_bufs))) {
        return 1;
      }
      for (uint32_t tidx = 0; tidx != thread_ct; ++tidx) {
        if (unlikely(bigstack_alloc_w(sample_ctl2, &(ctx->thread_genovec_bufs[tidx])))) {
          return 1;
        }
      }
    }
  }
  ctx->thread_write_mhc = nullptr;
  ctx->thread_ac_remap = nullptr;
  ctx->thread_wide_codes = nullptr;
  ctx->thread_ac_flipped = nullptr;
  if (write_mhc_needed) {
    const uintptr_t mhcwrite_word_ct = GetMhcWordCt(sample_ct);
    if (unlikely(bigstack_alloc_wp(thread_ct, &ctx->thread_write_mhc))) {
      return 1;
    }
    for (uint32_t tidx = 0; tidx != thread_ct; ++tidx) {
      if (unlikely(bigstack_alloc_w(mhcwrite_word_ct, &(ctx->thread_write_mhc[tidx])))) {
        return 1;
      }
    }
    if (wide_codes_needed) {
      if (unlikely(bigstack_alloc_acp(thread_ct, &ctx->thread_wide_codes))) {
        return 1;
      }
      for (uint32_t tidx = 0; tidx != thread_ct; ++tidx) {
        if (unlikely(bigstack_alloc_ac(2 * (sample_ct + duo_exists), &(ctx->thread_wide_codes[tidx])))) {
          return 1;
        }
      }
      if (ac_remap_needed) {
        if (unlikely(bigstack_alloc_acp(thread_ct, &ctx->thread_ac_remap) ||
                     bigstack_alloc_wp(thread_ct, &ctx->thread_ac_flipped))) {
          return 1;
        }
        for (uint32_t tidx = 0; tidx != thread_ct; ++tidx) {
          if (unlikely(bigstack_alloc_ac(max_read_allele_ct, &(ctx->thread_ac_remap[tidx])) ||
                       bigstack_alloc_w(sample_ctl, &(ctx->thread_ac_flipped[tidx])))) {
            return 1;
          }
        }
      }
    }
  }
  ctx->thread_write_phasepresents = nullptr;
  ctx->thread_all_hets = nullptr;
  if (read_or_write_phase_present) {
    if (unlikely(bigstack_alloc_wp(thread_ct, &ctx->thread_write_phasepresents) ||
                 bigstack_alloc_wp(thread_ct, &ctx->thread_write_phaseinfos))) {
      return 1;
    }
    for (uint32_t tidx = 0; tidx != thread_ct; ++tidx) {
      if (unlikely(bigstack_alloc_w(sample_ctl, &(ctx->thread_write_phasepresents[tidx])) ||
                   bigstack_alloc_w(sample_ctl, &(ctx->thread_write_phaseinfos[tidx])))) {
        return 1;
      }
    }
    if (read_phase_present) {
      if (unlikely(bigstack_alloc_wp(thread_ct, &ctx->thread_all_hets))) {
        return 1;
      }
      for (uint32_t tidx = 0; tidx != thread_ct; ++tidx) {
        if (unlikely(bigstack_alloc_w(raw_sample_ctl, &(ctx->thread_all_hets[tidx])))) {
          return 1;
        }
      }
    }
  }
  ctx->thread_write_dosagepresents = nullptr;
  ctx->thread_write_dphasepresents = nullptr;
  if (read_or_write_dosage_present) {
    if (unlikely(bigstack_alloc_wp(thread_ct, &ctx->thread_write_dosagepresents) ||
                 bigstack_alloc_dosagep(thread_ct, &ctx->thread_write_dosagevals))) {
      return 1;
    }
    for (uint32_t tidx = 0; tidx != thread_ct; ++tidx) {
      if (unlikely(bigstack_alloc_w(sample_ctl, &(ctx->thread_write_dosagepresents[tidx])) ||
                   bigstack_alloc_dosage(sample_ct, &(ctx->thread_write_dosagevals[tidx])))) {
        return 1;
      }
    }
    if (read_or_write_dphase_present) {
      if (unlikely(bigstack_alloc_wp(thread_ct, &ctx->thread_write_dphasepresents) ||
                   bigstack_alloc_dphasep(thread_ct, &ctx->thread_write_dphasedeltas))) {
        return 1;
      }
      for (uint32_t tidx = 0; tidx != thread_ct; ++tidx) {
        if (unlikely(bigstack_alloc_w(sample_ctl, &(ctx->thread_write_dphasepresents[tidx])) ||
                     bigstack_alloc_dphase(sample_ct + RoundUpPow2(sample_ct, kCacheline / 2), &(ctx->thread_write_dphasedeltas[tidx])))) {
          return 1;
        }
      }
    }
  }
  ctx->thread_md_bufs = nullptr;
  if (max_md_allele_ct) {
    if (unlikely(BIGSTACK_ALLOC_X(MakeMultidosageBufs, thread_ct, &ctx->thread_md_bufs))) {
      return 1;
    }
    const uintptr_t md_byte_ct = MakeMultidosageBufsCachelineCt(sample_ct, max_md_allele_ct, read_or_write_dphase_present) * kCacheline;
    for (uint32_t tidx = 0; tidx != thread_ct; ++tidx) {
      if (unlikely(bigstack_left() < md_byte_ct)) {
        return 1;
      }
      AllocMakeMultidosageBufs(sample_ct, max_md_allele_ct, read_or_write_dphase_present, &(ctx->thread_md_bufs[tidx]));
    }
  }
  return 0;
}

// Single-output-thread implementation.  Allows variants to be unsorted.
// (Note that MakePlink2NoVsort() currently requires enough memory for 64k * 2
// variants per output thread, due to LD compression.  This is faster in the
// common case, but once you have 150k+ samples with dosage data...)
//
// initialized mcp fields: cip, fip, sex_male_collapsed,
// sex_male_collapsed_interleaved, sex_female_collapsed_interleaved,
// write_allele_permute, flip_subset_*, raw_sample_ct, sample_ct,
// plink2_write_flags
PglErr MakePgenRobust(const uintptr_t* sample_include, const uint32_t* new_sample_idx_to_old, const uintptr_t* variant_include, const uintptr_t* allele_idx_offsets, const uintptr_t* write_allele_idx_offsets, const char* const* allele_storage, const uint32_t* new_variant_idx_to_old, const uintptr_t* sex_female_collapsed, const char* writer_ver, uint32_t raw_variant_ct, uint32_t variant_ct, uint32_t write_variant_ct, uint32_t max_read_allele_ct, uint32_t hard_call_thresh, uint32_t dosage_erase_thresh, uint32_t max_thread_ct, MakePlink2Flags make_plink2_flags, MakeCommon* mcp, PgenFileInfo* pgfip, PgenReader* simple_pgrp, char* outname, char* outname_end) {
  // variant_uidx_new_to_old[] can be nullptr

  unsigned char* bigstack_mark = g_bigstack_base;
  PglErr reterr = kPglRetSuccess;
  ThreadGroup tg;
  PreinitThreads(&tg);
  STPgenWriter spgw;
  PreinitSpgw(&spgw);
  PgenExtensionLl ext_slot; // shouldn't have shorter lifetime than spgw
  MakePgenCtx ctx;
  {
    // plink2_write_flags assumed to be initialized w.r.t. --set-hh-missing,
    //   --set-mixed-mt-missing, --set-me-missing, and --fill-missing-with-ref
    // sex_{fe}male_collapsed_interleaved assumed to be initialized if
    //   necessary

    const uint32_t raw_sample_ct = mcp->raw_sample_ct;
    const uint32_t sample_ct = mcp->sample_ct;
    const uint32_t subsetting_required = (sample_ct != raw_sample_ct);
    const uint32_t raw_sample_ctl = BitCtToWordCt(raw_sample_ct);
    mcp->sample_include = subsetting_required? sample_include : nullptr;
    ctx.sex_female_collapsed = sex_female_collapsed;
    ctx.err_info = (~0LLU) << 32;
    if ((make_plink2_flags & kfMakeBed) || ((make_plink2_flags & (kfMakePgen | (kfMakePgenFormatBase * 3))) == (kfMakePgen | kfMakePgenFormatBase))) {
      logerrputs("Error: Fixed-width .bed/.pgen output doesn't support sorting yet.  Generate a\nregular sorted .pgen first, and then reformat it.\n");
      reterr = kPglRetNotYetSupported;
      goto MakePgenRobust_ret_1;
    } else {
      const uint32_t input_biallelic = (!allele_idx_offsets);
      // output_biallelic: test write_allele_idx_offsets equality to null
      ctx.write_allele_idx_offsets = write_allele_idx_offsets;
      if ((variant_ct == raw_variant_ct) || new_variant_idx_to_old) {
        ctx.write_chr_fo_vidx_start = mcp->cip->chr_fo_vidx_start;
      } else {
        if (unlikely(AllocAndFillSubsetChrFoVidxStart(variant_include, mcp->cip, &ctx.write_chr_fo_vidx_start))) {
          goto MakePgenRobust_ret_NOMEM;
        }
      }
      PgenGlobalFlags read_gflags = PgrGetGflags(simple_pgrp) & (kfPgenGlobalHardcallPhasePresent | kfPgenGlobalDosagePresent | kfPgenGlobalDosagePhasePresent);
      if (make_plink2_flags & kfMakePlink2MJoin) {
        logerrputs("Error: multiallelic-join is under development.\n");
        reterr = kPglRetNotYetSupported;
        goto MakePgenRobust_ret_1;
      }
      if (make_plink2_flags & kfMakePgenErasePhase) {
        read_gflags &= ~(kfPgenGlobalHardcallPhasePresent | kfPgenGlobalDosagePhasePresent);
      }
      const uint32_t fill_missing_from_dosage = (make_plink2_flags & kfMakePgenFillMissingFromDosage) && (read_gflags & kfPgenGlobalDosagePresent);
      if (fill_missing_from_dosage) {
        mcp->plink2_write_flags |= kfPlink2WriteFillMissingFromDosage;
      }
      if (make_plink2_flags & kfMakePgenEraseDosage) {
        if ((hard_call_thresh == UINT32_MAX) && (!fill_missing_from_dosage)) {
          read_gflags &= ~(kfPgenGlobalDosagePresent | kfPgenGlobalDosagePhasePresent);
        } else {
          // bugfix (11 Apr 2018): this was in the wrong branch
          mcp->plink2_write_flags |= kfPlink2WriteLateDosageErase;
        }
      }
      if (read_gflags && (variant_ct < raw_variant_ct)) {
        read_gflags &= GflagsVfilter(variant_include, PgrGetVrtypes(simple_pgrp), raw_variant_ct, PgrGetGflags(simple_pgrp));
      }
      if (!input_biallelic) {
        // todo: conditional erase-alt2+ exception
        read_gflags |= kfPgenGlobalMultiallelicHardcallFound;
      }
      const uint32_t read_dosage_present = (read_gflags / kfPgenGlobalDosagePresent) & 1;
      // bugfix (25 Jul 2018): left expression needs ||, not &&
      mcp->hard_call_halfdist = ((hard_call_thresh == UINT32_MAX) || (!read_dosage_present))? 0 : (kDosage4th - hard_call_thresh);
      ctx.dosage_erase_halfdist = kDosage4th - dosage_erase_thresh;
      // bugfix/simplification (10 Mar 2020): it is possible for dosage-phase
      // to be present in the input without hardcall-phase.  Don't try to treat
      // that differently than the usual scenario where hardcall-phase is
      // present.
      const uint32_t read_phase_present = !!(read_gflags & (kfPgenGlobalHardcallPhasePresent | kfPgenGlobalDosagePhasePresent));
      const uint32_t read_dphase_present = (read_gflags / kfPgenGlobalDosagePhasePresent) & 1;
      PgenGlobalFlags write_gflags = read_gflags;
      // When --hard-call-threshold is specified, if either hphase or dphase
      // values exist, the other can be generated.
      uint32_t read_or_write_phase_present = read_phase_present;
      uint32_t read_or_write_dphase_present = read_dphase_present;
      if ((mcp->hard_call_halfdist || fill_missing_from_dosage) && (read_phase_present || read_or_write_dphase_present)) {
        read_or_write_phase_present = 1;
        read_or_write_dphase_present = 1;
        write_gflags |= kfPgenGlobalHardcallPhasePresent | kfPgenGlobalDosagePhasePresent;
      } else if (dosage_erase_thresh && read_dosage_present) {
        // need write_phasepresent, pretty harmless to allocate write_phaseinfo
        read_or_write_phase_present = 1;
      }
      uint32_t read_or_write_dosage_present = read_dosage_present;
      if (mcp->plink2_write_flags & kfPlink2WriteLateDosageErase) {
        write_gflags &= ~(kfPgenGlobalDosagePresent | kfPgenGlobalDosagePhasePresent);
      } else if (mcp->plink2_write_flags & (kfPlink2WriteSetInvalidHaploidMissingKeepDosage | kfPlink2WriteSetMixedMtMissingKeepDosage)) {
        // bugfix (25 Jul 2018): this needs to check plink2_write_flags, not
        // make_plink2_flags

        // command-line parser guarantees erase-dosage and
        // --set-hh-missing/--set-mixed-mt-missing keep-dosage aren't used
        // together
        read_or_write_dosage_present = 1;

        // could verify at least one het haploid is present before setting this
        // flag...
        write_gflags |= kfPgenGlobalDosagePresent;
      }
      uint32_t max_md_allele_ct;
      uintptr_t max_md_variant_raw_word_ct;
      uint64_t max_md_vblock_raw_word_ct;
      reterr = PrepareMakePgenMultidosage(variant_include, new_variant_idx_to_old, allele_idx_offsets, write_allele_idx_offsets, PgrGetVrtypes(simple_pgrp), raw_sample_ct, variant_ct, write_variant_ct, mcp, &read_gflags, &write_gflags, &max_md_allele_ct, &max_md_variant_raw_word_ct, &max_md_vblock_raw_word_ct);
      if (unlikely(reterr)) {
        goto MakePgenRobust_ret_1;
      }
      // bugfix: the writer takes only the phase/dosage flags; any other
      // nonzero flag made it store 8-bit vrtypes, so multiallelic
      // hardcall-only output was larger than (and not byte-identical to)
      // MakePlink2NoVsort()'s.
      write_gflags &= ~kfPgenGlobalMultiallelicHardcallFound;

      uint32_t nonref_flags_storage = 3;
      uintptr_t* nonref_flags_write = PgrGetNonrefFlags(simple_pgrp);
      if (!nonref_flags_write) {
        nonref_flags_storage = (PgrGetGflags(simple_pgrp) & kfPgenGlobalAllNonref)? 2 : 1;
      } else if ((variant_ct < raw_variant_ct) || (variant_ct != write_variant_ct) || new_variant_idx_to_old) {
        // bugfix (9 Jun 2024): nonref_flags reorder may be necessary when
        // variant_ct == raw_variant_ct
        // bugfix (10 Jan 2026): forgot variant_ct != write_variant_ct
        const uint32_t write_variant_ctl = BitCtToWordCt(write_variant_ct);
        uintptr_t* old_nonref_flags = nonref_flags_write;
        if (bigstack_alloc_w(write_variant_ctl, &nonref_flags_write)) {
          goto MakePgenRobust_ret_NOMEM;
        }
        if ((variant_ct == write_variant_ct) && (!new_variant_idx_to_old)) {
          CopyBitarrSubset(old_nonref_flags, variant_include, variant_ct, nonref_flags_write);
        } else {
          // variant_ct != write_variant_ct and/or variants reordered
          ZeroWArr(write_variant_ctl, nonref_flags_write);
          if (variant_ct == write_variant_ct) {
            for (uint32_t variant_idx = 0; variant_idx != variant_ct; ++variant_idx) {
              const uintptr_t variant_uidx = new_variant_idx_to_old[variant_idx];
              if (IsSet(old_nonref_flags, variant_uidx)) {
                SetBit(variant_idx, nonref_flags_write);
              }
            }
          } else {
            // Variant-join is handled by MakePgenJoin().
            assert((!new_variant_idx_to_old) && (!input_biallelic));  // not implemented in MakePlink2Vsort() yet
            SplitNonrefFlags(old_nonref_flags, variant_include, allele_idx_offsets, allele_storage, variant_ct, ((make_plink2_flags & kfMakePlink2MMask) == kfMakePlink2MSplitSnps), nonref_flags_write);
          }
        }
        if (nonref_flags_write[0] & 1) {
          if (AllBitsAreOne(nonref_flags_write, write_variant_ct)) {
            BigstackReset(nonref_flags_write);
            nonref_flags_write = nullptr;
            nonref_flags_storage = 2;
          }
        } else if (AllWordsAreZero(nonref_flags_write, write_variant_ctl)) {
          BigstackReset(nonref_flags_write);
          nonref_flags_write = nullptr;
          nonref_flags_storage = 1;
        }
      } else {
        if (nonref_flags_write[0] & 1) {
          if (AllBitsAreOne(nonref_flags_write, raw_variant_ct)) {
            nonref_flags_write = nullptr;
            nonref_flags_storage = 2;
          }
        } else if (AllWordsAreZero(nonref_flags_write, BitCtToWordCt(raw_variant_ct))) {
          nonref_flags_write = nullptr;
          nonref_flags_storage = 1;
        }
      }
      snprintf(outname_end, kMaxOutfnameExtBlen, ".pgen");
      PgenExtensionLl* header_exts = nullptr;
      if (writer_ver) {
        ext_slot.next = nullptr;
        ext_slot.size = strlen(writer_ver);
        ext_slot.contents = R_CAST(unsigned char*, K_CAST(char*, writer_ver));
        ext_slot.type_idx = 1;
        header_exts = &ext_slot;
      }
      uintptr_t spgw_alloc_cacheline_ct;
      uint32_t max_vrec_len;
      reterr = SpgwInitPhase1Ex(outname, write_allele_idx_offsets, nonref_flags_write, header_exts, nullptr, write_variant_ct, sample_ct, 0, kPgenWriteBackwardSeek, write_gflags, nonref_flags_storage, &spgw, &spgw_alloc_cacheline_ct, &max_vrec_len);
      if (unlikely(reterr)) {
        if (reterr == kPglRetOpenFail) {
          logerrprintfww(kErrprintfFopen, outname, strerror(errno));
        }
        goto MakePgenRobust_ret_1;
      }
      unsigned char* spgw_alloc;
      if (unlikely(bigstack_alloc_uc(spgw_alloc_cacheline_ct * kCacheline, &spgw_alloc))) {
        goto MakePgenRobust_ret_NOMEM;
      }
      SpgwInitPhase2(max_vrec_len, &spgw, spgw_alloc);

      ctx.old_sample_uidx_to_new = nullptr;
      ctx.sample_include_interleaved_vec = nullptr;
      const AlleleCode* write_allele_permute = mcp->write_allele_permute;
      const uint32_t set_me_missing = (make_plink2_flags / kfMakePlink2SetMeMissing) & 1;
      const uint32_t wide_codes_needed = (!input_biallelic) && (set_me_missing || write_allele_permute || mcp->flip_subset_samples_interleaved);
      uint32_t write_mhc_needed = wide_codes_needed;
      const uint32_t write_genovecs_needed = new_sample_idx_to_old || subsetting_required;
      if (write_genovecs_needed) {
        if (new_sample_idx_to_old) {
          if (unlikely(bigstack_alloc_u32(raw_sample_ct, &ctx.old_sample_uidx_to_new))) {
            goto MakePgenRobust_ret_NOMEM;
          }
          if (subsetting_required) {
            const uint32_t raw_sample_ctv = BitCtToVecCt(raw_sample_ct);
            if (unlikely(bigstack_alloc_w(raw_sample_ctv * kWordsPerVec, &ctx.sample_include_interleaved_vec))) {
              goto MakePgenRobust_ret_NOMEM;
            }
            FillInterleavedMaskVec(sample_include, raw_sample_ctv, ctx.sample_include_interleaved_vec);
          }
          for (uint32_t new_sample_idx = 0; new_sample_idx != sample_ct; ++new_sample_idx) {
            ctx.old_sample_uidx_to_new[new_sample_idx_to_old[new_sample_idx]] = new_sample_idx;
          }
        }
        if (!input_biallelic) {
          write_mhc_needed = 1;
        }
      }
      const uint32_t erase_maps_needed = set_me_missing || mcp->zero_cluster_entry_ct;
      ctx.mcp = mcp;
      // Multiallelic split state for the main thread (when it synthesizes the
      // split variants' raw records itself).
      MakeSplitState main_split_state;
      const uint32_t is_split = (make_plink2_flags / kfMakePlink2MSplitBase) & 7;
      if (is_split) {
        // (variant-join is handled by MakePgenJoin())
        if (unlikely(AllocMakeSplitState(raw_sample_ct, max_read_allele_ct, read_phase_present, read_dosage_present, read_dphase_present, &main_split_state))) {
          goto MakePgenRobust_ret_NOMEM;
        }
      }

      const uint32_t raw_sample_ctv2 = NypCtToVecCt(raw_sample_ct);
      uintptr_t load_variant_vec_ct = raw_sample_ctv2;
      // bugfix (8 Jun 2021): forgot to include multiallelic track in
      // load_variant_vec_ct computation
      uint32_t loaded_vrtypes_needed = 0;
      uint32_t loaded_allele_cts_needed = 0;
      if (read_gflags & kfPgenGlobalMultiallelicHardcallFound) {
        loaded_vrtypes_needed = 1;
        // raw format:
        //   rare01_ct, padded out to a word
        //   rare10_ct, padded out to a word
        //   [round up to vector boundary, for patch_01_set]
        //   aux1a, if not mode 15:
        //     patch_01_set as bitarray, raw_sample_ctl words
        //     patch_01_vals (raw_sample_ct * sizeof(AlleleCode)), round up to
        //       word boundary
        //     [round up to vector boundary, for patch_10_set]
        //   aux1b, if not mode 15:
        //     patch_10_set as bitarray, raw_sample_ctl words
        //     patch_10_vals (raw_sample_ct * 2 * sizeof(AlleleCode)), round up
        //       to word boundary
        const uintptr_t multiallelic_raw_vec_ct = WordCtToVecCt(2) + WordCtToVecCt(raw_sample_ctl + DivUp(raw_sample_ct * sizeof(AlleleCode), kBytesPerWord)) + WordCtToVecCt(raw_sample_ctl + DivUp(raw_sample_ct * 2 * sizeof(AlleleCode), kBytesPerWord));
        // bugfix: this was passed through WordCtToVecCt() again, undercounting
        // dense multiallelic records
        load_variant_vec_ct += multiallelic_raw_vec_ct;
      }
      if (read_phase_present || read_dosage_present) {
        loaded_vrtypes_needed = 1;
        if (read_phase_present) {
          // phaseraw has three parts:
          // 1. het_ct as uint32_t, and explicit_phasepresent_ct as uint32_t.
          // 2. vec-aligned bitarray of up to (raw_sample_ct + 1) bits.  first
          //    bit is set iff phasepresent is explicitly stored at all (if
          //    not, all hets are assumed to be phased), if yes the remaining
          //    bits store packed phasepresent values for all hets, if no the
          //    remaining bits store packed phaseinfo values for all hets.
          // 3. word-aligned bitarray of up to raw_sample_ct bits, storing
          //    phaseinfo values.  (end of this array is vec-aligned.)
          const uintptr_t phaseraw_word_ct = (8 / kBytesPerWord) + kWordsPerVec + RoundDownPow2(raw_sample_ct / kBitsPerWordD2, kWordsPerVec);
          load_variant_vec_ct += WordCtToVecCt(phaseraw_word_ct);
        }
        if (read_dosage_present) {
          // biallelic dosageraw has two parts:
          // 1. vec-aligned bitarray of up to raw_sample_ct bits, storing which
          //    samples have dosages.
          // 2. word-aligned array of uint16s with 0..32768 fixed-point
          //    dosages.
          // dphaseraw has the same structure, with the uint16s replaced with
          // an int16 array of (left - right) values.
          const uintptr_t dosageraw_word_ct = kWordsPerVec * (BitCtToVecCt(raw_sample_ct) + DivUp(raw_sample_ct, (kBytesPerVec / sizeof(Dosage))));
          load_variant_vec_ct += WordCtToVecCt(dosageraw_word_ct) * (1 + read_dphase_present);
          // rare-alt lists of multiallelic dosage records
          load_variant_vec_ct += WordCtToVecCt(max_md_variant_raw_word_ct);
        }
      }

      // Parallel mode: worker_ct threads transform seg_size-variant segments
      // of each block and record their output (see plink2_pgen_emit.h),
      // while this thread loads the next block's raw records and replays the
      // previous block's output through the writer.  If that doesn't fit in
      // memory, we fall back on a single thread which owns the writer.
      const PgenGlobalFlags phase_dosage_gflags = GET_PRIVATE(spgw, pwc).phase_dosage_gflags;
      uint32_t write_max_allele_ct = 2;
      if (write_allele_idx_offsets) {
        for (uint32_t write_variant_idx = 0; write_variant_idx != write_variant_ct; ++write_variant_idx) {
          const uint32_t cur_allele_ct = write_allele_idx_offsets[write_variant_idx + 1] - write_allele_idx_offsets[write_variant_idx];
          if (cur_allele_ct > write_max_allele_ct) {
            write_max_allele_ct = cur_allele_ct;
          }
        }
      }
      uint32_t worker_ct = max_thread_ct - 1;
      // Without per-sample work (subsetting, reordering, or splitting), the
      // main thread's raw loading and serial encoding saturate at about
      // this many workers, and more of them just slow it down.
      if ((!subsetting_required) && (!new_sample_idx_to_old) && (!is_split) && (worker_ct > kMakePgenRobustLightMaxWorkerCt)) {
        worker_ct = kMakePgenRobustLightMaxWorkerCt;
      }
      if (worker_ct > write_variant_ct) {
        worker_ct = write_variant_ct;
      }
      if (worker_ct < 2) {
        // (with one worker, the old two-thread division of labor is better)
        worker_ct = 0;
      }
      const uintptr_t raw_variant_byte_ct = kBytesPerVec * load_variant_vec_ct + loaded_vrtypes_needed + loaded_allele_cts_needed * sizeof(AlleleCode);
      // Worker-side raw loading: see MakePgenCtx.worker_pgrs.
      uint32_t worker_raw_load = (worker_ct != 0) && (!loaded_allele_cts_needed);
      unsigned char* alloc_retry_mark = g_bigstack_base;
      uint32_t debug_alloc_fail_ct = 0;
      uint32_t write_block_size;
      uintptr_t* main_loadbufs[2];
      PgenReader** worker_pgr_ptrs = nullptr;
      unsigned char* raw_blocks[2];
      uint64_t block_offsets[2];
      while (1) {
        {
          BigstackReset(alloc_retry_mark);
          const uint32_t thread_ct = worker_ct? worker_ct : 1;
          if (unlikely(MakePgenAllocThreadBufs(thread_ct, raw_sample_ct, sample_ct, write_genovecs_needed, erase_maps_needed, set_me_missing, write_mhc_needed, wide_codes_needed, (write_allele_permute != nullptr), mcp->family_info.duo_exists, max_read_allele_ct, read_or_write_phase_present, read_phase_present, read_or_write_dosage_present, read_or_write_dphase_present, max_md_allele_ct, &ctx))) {
            goto MakePgenRobust_alloc_fail;
          }
          ctx.spgwp = &spgw;
          ctx.pwcs = nullptr;
          ctx.emitters = nullptr;
          ctx.emits[0] = nullptr;
          ctx.emits[1] = nullptr;
          ctx.emit_arenas[0] = nullptr;
          ctx.emit_arenas[1] = nullptr;
          ctx.emit_max_byte_ct = 0;
          ctx.worker_pgrs = nullptr;
          ctx.read_uidxs[0] = nullptr;
          ctx.read_uidxs[1] = nullptr;
          ctx.read_gflags = read_gflags;
          ctx.worker_split_states = nullptr;
          ctx.split_aidxs[0] = nullptr;
          ctx.split_aidxs[1] = nullptr;
          ctx.allele_idx_offsets = allele_idx_offsets;
          // (with worker-side raw loading, the main thread doesn't write to
          // the loadbuf, so one suffices)
          // (the 2 * sizeof(intptr_t) is for loadbuf_thread_starts[])
          uintptr_t per_variant_byte_ct = (2 - worker_raw_load) * raw_variant_byte_ct + 2 * sizeof(intptr_t);
          if (worker_raw_load) {
            const uintptr_t pgr_alloc_byte_ct = CountPgrAllocCachelinesRequired(raw_sample_ct, pgfip->gflags, pgfip->max_allele_ct, 0) * kCacheline;
            if (unlikely(BIGSTACK_ALLOC_X(PgenReader, worker_ct, &ctx.worker_pgrs) ||
                         BIGSTACK_ALLOC_X(PgenReader*, worker_ct, &worker_pgr_ptrs))) {
              goto MakePgenRobust_alloc_fail;
            }
            for (uint32_t tidx = 0; tidx != worker_ct; ++tidx) {
              unsigned char* pgr_alloc;
              if (unlikely(bigstack_alloc_uc(pgr_alloc_byte_ct, &pgr_alloc))) {
                goto MakePgenRobust_alloc_fail;
              }
              PgenReader* pgrp = &(ctx.worker_pgrs[tidx]);
              worker_pgr_ptrs[tidx] = pgrp;
              PreinitPgr(pgrp);
              // PgrInit() branches on block_base being non-null.
              pgfip->block_base = pgr_alloc;
              const PglErr init_err = PgrInit(nullptr, 0, pgfip, pgrp, pgr_alloc);
              pgfip->block_base = nullptr;
              if (unlikely(init_err)) {
                goto MakePgenRobust_alloc_fail;
              }
            }
            per_variant_byte_ct += 2 * sizeof(int32_t);
            if (is_split) {
              if (unlikely(BIGSTACK_ALLOC_X(MakeSplitState, worker_ct, &ctx.worker_split_states))) {
                goto MakePgenRobust_alloc_fail;
              }
              for (uint32_t tidx = 0; tidx != worker_ct; ++tidx) {
                if (unlikely(AllocMakeSplitState(raw_sample_ct, max_read_allele_ct, read_phase_present, read_dosage_present, read_dphase_present, &(ctx.worker_split_states[tidx])))) {
                  goto MakePgenRobust_alloc_fail;
                }
              }
              per_variant_byte_ct += 2 * sizeof(int32_t);
            }
          }
          if (worker_ct) {
            ctx.spgwp = nullptr;
            if (unlikely(BIGSTACK_ALLOC_X(PgenEmitter, worker_ct, &ctx.emitters))) {
              goto MakePgenRobust_alloc_fail;
            }
            for (uint32_t tidx = 0; tidx != worker_ct; ++tidx) {
              if (unlikely(PgenEmitterInit(sample_ct, phase_dosage_gflags, &(ctx.emitters[tidx])))) {
                goto MakePgenRobust_alloc_fail;
              }
            }
            ctx.emit_max_byte_ct = PgenEmitMaxByteCt(sample_ct, write_max_allele_ct, phase_dosage_gflags, max_vrec_len, 0);
            per_variant_byte_ct += 2 * (ctx.emit_max_byte_ct + sizeof(PgenEmit));
          }
          uintptr_t bytes_left = bigstack_left();
          // defend against adverse rounding
          if (bytes_left < 15 * kCacheline) {
            goto MakePgenRobust_alloc_fail;
          }
          bytes_left -= 15 * kCacheline;
          uintptr_t ulii = bytes_left / per_variant_byte_ct;
          if (worker_ct) {
            uint32_t seg_size = MINV(ulii / worker_ct, kMakePgenRobustMaxSegSize);
            if (!seg_size) {
              goto MakePgenRobust_alloc_fail;
            }
            if (seg_size * S_CAST(uint64_t, worker_ct) > write_variant_ct) {
              seg_size = DivUp(write_variant_ct, worker_ct);
            }
            uint64_t block_byte_ct = 0;
            if (worker_raw_load) {
              // Shrink the blocks until the two raw-block buffers fit too.
              while (1) {
                write_block_size = seg_size * worker_ct;
                if (MakePgenRobustBlockSpans(variant_include, new_variant_idx_to_old, allele_idx_offsets, write_allele_idx_offsets, pgfip, variant_ct, write_variant_ct, write_block_size, &block_byte_ct)) {
                  goto MakePgenRobust_alloc_fail;
                }
                block_byte_ct = RoundUpPow2U64(block_byte_ct, kCacheline);
                if (2 * block_byte_ct + S_CAST(uint64_t, write_block_size) * per_variant_byte_ct <= bytes_left) {
                  break;
                }
                seg_size /= 2;
                if (!seg_size) {
                  goto MakePgenRobust_alloc_fail;
                }
              }
            }
            write_block_size = seg_size * worker_ct;
            // Claimed segments: about four per worker per block.
            ctx.seg_size = DivUp(write_block_size, 4 * worker_ct);
            if (worker_raw_load) {
              raw_blocks[0] = S_CAST(unsigned char*, bigstack_alloc_raw(block_byte_ct));
              raw_blocks[1] = S_CAST(unsigned char*, bigstack_alloc_raw(block_byte_ct));
              ctx.read_uidxs[0] = S_CAST(uint32_t*, bigstack_alloc_raw_rd(write_block_size * sizeof(int32_t)));
              ctx.read_uidxs[1] = S_CAST(uint32_t*, bigstack_alloc_raw_rd(write_block_size * sizeof(int32_t)));
              if (is_split) {
                ctx.split_aidxs[0] = S_CAST(uint32_t*, bigstack_alloc_raw_rd(write_block_size * sizeof(int32_t)));
                ctx.split_aidxs[1] = S_CAST(uint32_t*, bigstack_alloc_raw_rd(write_block_size * sizeof(int32_t)));
              }
            }
          } else {
            if (!ulii) {
              goto MakePgenRobust_alloc_fail;
            }
            if (ulii > MINV(kPglVblockSize, write_variant_ct)) {
              ulii = MINV(kPglVblockSize, write_variant_ct);
            }
            write_block_size = ulii;
            ctx.seg_size = write_block_size;
          }
          {
            const uint32_t seg_ct = DivUp(write_block_size, ctx.seg_size);
            ctx.loadbuf_thread_starts[0] = S_CAST(uintptr_t**, bigstack_alloc_raw_rd(seg_ct * sizeof(intptr_t)));
            ctx.loadbuf_thread_starts[1] = S_CAST(uintptr_t**, bigstack_alloc_raw_rd(seg_ct * sizeof(intptr_t)));
          }
          main_loadbufs[0] = S_CAST(uintptr_t*, bigstack_alloc_raw_rd(load_variant_vec_ct * kBytesPerVec * write_block_size));
          if (worker_raw_load) {
            main_loadbufs[1] = main_loadbufs[0];
          } else {
            main_loadbufs[1] = S_CAST(uintptr_t*, bigstack_alloc_raw_rd(load_variant_vec_ct * kBytesPerVec * write_block_size));
          }

          // todo: multiallelic trim-alts support

          if (loaded_vrtypes_needed) {
            ctx.loaded_vrtypes[0] = S_CAST(unsigned char*, bigstack_alloc_raw_rd(write_block_size));
            ctx.loaded_vrtypes[1] = S_CAST(unsigned char*, bigstack_alloc_raw_rd(write_block_size));
          } else {
            ctx.loaded_vrtypes[0] = nullptr;
            ctx.loaded_vrtypes[1] = nullptr;
          }
          if (loaded_allele_cts_needed) {
            ctx.loaded_allele_cts[0] = S_CAST(AlleleCode*, bigstack_alloc_raw_rd(write_block_size * sizeof(AlleleCode)));
            ctx.loaded_allele_cts[1] = S_CAST(AlleleCode*, bigstack_alloc_raw_rd(write_block_size * sizeof(AlleleCode)));
          } else {
            ctx.loaded_allele_cts[0] = nullptr;
            ctx.loaded_allele_cts[1] = nullptr;
          }
          if (worker_ct) {
            for (uint32_t parity = 0; parity != 2; ++parity) {
              ctx.emits[parity] = S_CAST(PgenEmit*, bigstack_alloc_raw_rd(write_block_size * sizeof(PgenEmit)));
              ctx.emit_arenas[parity] = S_CAST(unsigned char*, bigstack_alloc_raw_rd(write_block_size * ctx.emit_max_byte_ct));
            }
          }
          if (unlikely(SetThreadCt(thread_ct, &tg))) {
            goto MakePgenRobust_alloc_fail;
          }
          if (debug_alloc_fail_ct < g_debug_make_pgen_alloc_fail_ct) {
            ++debug_alloc_fail_ct;
            goto MakePgenRobust_alloc_fail;
          }
          break;
        }
      MakePgenRobust_alloc_fail:
        if (worker_raw_load) {
          worker_raw_load = 0;
        } else if (worker_ct) {
          worker_ct = 0;
        } else {
          goto MakePgenRobust_ret_NOMEM;
        }
      }
      SetThreadFuncAndData(MakePgenThread, &ctx, &tg);

      logprintfww5("Writing %s ... ", outname);
      fputs("0%", stdout);
      fflush(stdout);

      // Main workflow:
      // 1. Set n=0, load first write_block_size post-filtering variants
      //
      // 2. Spawn single thread processing batch n
      // 3. Load batch (n+1) unless eof
      // 4. Join thread
      // 5. Increment n by 1
      // 6. Goto step 2 unless eof
      const uint32_t* new_variant_idx_to_old_iter = new_variant_idx_to_old;
      const uintptr_t* cur_write_allele_idx_offsets = nullptr;
      const uint32_t batch_ct_m1 = (write_variant_ct - 1) / write_block_size;
      uint32_t pct = 0;
      uint32_t parity = 0;
      uint32_t cur_batch_size = write_block_size;
      uint32_t prev_batch_size = 0;
      uint32_t replayed_variant_ct = 0;
      uint32_t next_print_write_variant_idx = (write_variant_ct + 99) / 100;
      uint32_t cur_read_allele_ct = 2;
      uint32_t cur_write_allele_ct = 2;
      uintptr_t read_variant_uidx_base = 0;

      // now need to retain these across loop iterations in case a split is
      // interrupted by batch-end
      uint32_t read_variant_uidx = 0;
      uint32_t write_aidx = 1;

      uintptr_t cur_bits = variant_include[0];
      PgrSampleSubsetIndex null_pssi;
      PgrClearSampleSubsetIndex(simple_pgrp, &null_pssi);
      for (uint32_t read_batch_idx = 0; ; ++read_batch_idx) {
        if (!IsLastBlock(&tg)) {
          if (read_batch_idx == batch_ct_m1) {
            cur_batch_size = write_variant_ct - (read_batch_idx * write_block_size);
          }
          uintptr_t* cur_loadbuf = main_loadbufs[parity];
          uintptr_t* loadbuf_iter = cur_loadbuf;
          unsigned char* cur_loaded_vrtypes = ctx.loaded_vrtypes[parity];
          AlleleCode* cur_loaded_allele_cts = ctx.loaded_allele_cts[parity];
          if (write_allele_idx_offsets) {
            cur_write_allele_idx_offsets = &(write_allele_idx_offsets[read_batch_idx * write_block_size]);
          }
          uintptr_t** cur_seg_starts = ctx.loadbuf_thread_starts[parity];
          const uint32_t seg_size = ctx.seg_size;
          uint32_t* cur_read_uidxs = ctx.read_uidxs[parity];
          uint32_t* cur_split_aidxs = ctx.split_aidxs[parity];
          uint32_t batch_uidx_min = UINT32_MAX;
          uint32_t batch_uidx_max = 0;
          for (uint32_t block_widx = 0; block_widx != cur_batch_size; ) {
            if (write_aidx == 1) {
              if (!new_variant_idx_to_old_iter) {
                read_variant_uidx = BitIter1(variant_include, &read_variant_uidx_base, &cur_bits);
              } else {
                read_variant_uidx = *new_variant_idx_to_old_iter++;
              }
              // todo: multiallelic merge
              // split: load to buffer instead of loadbuf_iter, have function
              //        for writing to loadbuf_iter given buffer contents, this
              //        should work if split is 'interrupted' by batch boundary
              //        in middle
              // merge: track loadbuf_iter location at beginning of
              //        same-position block... (finish writing this later)
              if (allele_idx_offsets) {
                cur_read_allele_ct = allele_idx_offsets[read_variant_uidx + 1] - allele_idx_offsets[read_variant_uidx];
                if (cur_loaded_allele_cts) {
                  // trim-alts
                  cur_loaded_allele_cts[block_widx] = cur_read_allele_ct;
                }
              }
            }
            if (cur_write_allele_idx_offsets) {
              cur_write_allele_ct = cur_write_allele_idx_offsets[block_widx + 1] - cur_write_allele_idx_offsets[block_widx];
            }
            if ((cur_read_allele_ct == cur_write_allele_ct) || cur_loaded_allele_cts) {
              if (worker_raw_load) {
                cur_read_uidxs[block_widx] = read_variant_uidx;
                if (cur_split_aidxs) {
                  cur_split_aidxs[block_widx] = 0;
                }
                batch_uidx_min = MINV(batch_uidx_min, read_variant_uidx);
                batch_uidx_max = MAXV(batch_uidx_max, read_variant_uidx);
                ++block_widx;
                continue;
              }
              if (!(block_widx % seg_size)) {
                cur_seg_starts[block_widx / seg_size] = loadbuf_iter;
              }
              reterr = PgrGetRaw(read_variant_uidx, read_gflags, simple_pgrp, &loadbuf_iter, cur_loaded_vrtypes? (&(cur_loaded_vrtypes[block_widx])) : nullptr);
              if (unlikely(reterr)) {
                PgenErrPrintNV(reterr, read_variant_uidx);
                goto MakePgenRobust_ret_1;
              }
              ++block_widx;
              continue;
            } else if (cur_write_allele_ct == 2) {
              // split
              if ((write_aidx == 1) && (!worker_raw_load)) {
                reterr = MakeSplitLoad(read_variant_uidx, cur_read_allele_ct, simple_pgrp, &main_split_state);
                if (unlikely(reterr)) {
                  PgenErrPrintNV(reterr, read_variant_uidx);
                  goto MakePgenRobust_ret_1;
                }
              }
              // bugfix: this assumed write_aidx == 1, so a split resumed from
              // the previous batch filled only part of this one when the rest
              // didn't fit.
              const uint32_t split_stop = MINV(write_aidx + cur_batch_size - block_widx, cur_read_allele_ct);
              if (worker_raw_load) {
                // the workers synthesize these records
                for (; write_aidx != split_stop; ++write_aidx, ++block_widx) {
                  cur_read_uidxs[block_widx] = read_variant_uidx;
                  cur_split_aidxs[block_widx] = write_aidx;
                }
                batch_uidx_min = MINV(batch_uidx_min, read_variant_uidx);
                batch_uidx_max = MAXV(batch_uidx_max, read_variant_uidx);
              }
              for (; write_aidx != split_stop; ++write_aidx, ++block_widx) {
                if (!(block_widx % seg_size)) {
                  cur_seg_starts[block_widx / seg_size] = loadbuf_iter;
                }
                MakeSplitAppendRaw(write_aidx, &main_split_state, &loadbuf_iter, cur_loaded_vrtypes? (&(cur_loaded_vrtypes[block_widx])) : nullptr);
              }
              if (split_stop != cur_read_allele_ct) {
                break;
              }
              write_aidx = 1;
            } else {
              // merge; todo
              logerrputs("\nnot implemented yet\n");
              exit(1);
            }
          }
          if (worker_raw_load) {
            const uint32_t seg_ct = DivUp(cur_batch_size, seg_size);
            for (uint32_t seg_idx = 0; seg_idx != seg_ct; ++seg_idx) {
              cur_seg_starts[seg_idx] = &(cur_loadbuf[seg_idx * seg_size * load_variant_vec_ct * kWordsPerVec]);
            }
            // (with sorting or splitting, the block's input variants aren't
            // just cur_batch_size consecutive variant_include ones)
            const uint32_t load_variant_ct = (new_variant_idx_to_old || is_split)? PopcountBitRange(variant_include, batch_uidx_min, batch_uidx_max + 1) : cur_batch_size;
            pgfip->block_base = raw_blocks[parity];
            reterr = PgfiMultiread(variant_include, batch_uidx_min, batch_uidx_max + 1, load_variant_ct, pgfip);
            block_offsets[parity] = pgfip->block_offset;
            pgfip->block_base = nullptr;
            if (unlikely(reterr)) {
              logputs("\n");
              logerrprintfww(kErrprintfFread, ".pgen file", rstrerror(errno));
              goto MakePgenRobust_ret_1;
            }
          }
        }
        // Parallel mode: the previous block's output, still to be replayed.
        const PgenEmit* replay_emits = nullptr;
        uint32_t replay_ct = 0;
        if (read_batch_idx) {
          JoinThreads(&tg);
          if (worker_ct) {
            replay_emits = ctx.emits[1 - parity];
            replay_ct = prev_batch_size;
          }
          const uint32_t err_low = S_CAST(uint32_t, ctx.err_info);
          reterr = S_CAST(PglErr, err_low & (~kMakePgenRawErrFlag));
          if (unlikely(reterr)) {
            if (worker_ct) {
              // Replay the variants before the failing one's segment first,
              // since they could fail too, and the serial version reports
              // the first error in variant order.  (The failing segment's
              // earlier variants may not have been recorded: a worker loads
              // a whole segment's raw records before transforming any of
              // them.  Every earlier segment was finished, though, since
              // segments are claimed in order and an error in one of them
              // would have been reported instead.)
              const uint32_t err_block_idx = S_CAST(uint32_t, ctx.err_info >> 32) - replayed_variant_ct;
              const PglErr replay_reterr = MakePgenRobustReplay(replay_emits, err_block_idx - (err_block_idx % ctx.seg_size), &spgw);
              if (replay_reterr) {
                reterr = replay_reterr;
                goto MakePgenRobust_ret_1;
              }
            }
            if (err_low & kMakePgenRawErrFlag) {
              // PgrGetRaw() or split-load failure
              PgenErrPrintNV(reterr, ctx.read_uidxs[1 - parity][S_CAST(uint32_t, ctx.err_info >> 32) - replayed_variant_ct]);
            } else if (reterr == kPglRetWriteFail) {
              errno = ctx.write_errno;
            } else if (reterr == kPglRetInconsistentInput) {
              logputs("\n");
              logerrprintfww("Error: --flip-subset: Cannot flip (0-based) output variant #%u.\n", S_CAST(uint32_t, ctx.err_info >> 32));
            }
            goto MakePgenRobust_ret_1;
          }
        }
        if (!IsLastBlock(&tg)) {
          ctx.cur_block_write_ct = cur_batch_size;
          ctx.next_seg_idx = 0;
          if (worker_raw_load) {
            pgfip->block_base = raw_blocks[parity];
            pgfip->block_offset = block_offsets[parity];
            PgrCopyBaseAndOffset(pgfip, worker_ct, worker_pgr_ptrs);
            pgfip->block_base = nullptr;
          }
          if (read_batch_idx == batch_ct_m1) {
            DeclareLastThreadBlock(&tg);
          }
          if (unlikely(SpawnThreads(&tg))) {
            goto MakePgenRobust_ret_THREAD_CREATE_FAIL;
          }
        }
        if (replay_ct) {
          reterr = MakePgenRobustReplay(replay_emits, replay_ct, &spgw);
          if (unlikely(reterr)) {
            goto MakePgenRobust_ret_1;
          }
          replayed_variant_ct += replay_ct;
        }
        prev_batch_size = cur_batch_size;
        parity = 1 - parity;
        if (read_batch_idx) {
          if (read_batch_idx > batch_ct_m1) {
            break;
          }
          const uint32_t write_idx_end = read_batch_idx * write_block_size;
          if (write_idx_end >= next_print_write_variant_idx) {
            if (pct > 10) {
              putc_unlocked('\b', stdout);
            }
            pct = (write_idx_end * 100LLU) / write_variant_ct;
            printf("\b\b%u%%", pct++);
            fflush(stdout);
            next_print_write_variant_idx = (pct * S_CAST(uint64_t, write_variant_ct) + 99) / 100;
          }
        }
      }
      reterr = SpgwFinish(&spgw);
      if (unlikely(reterr)) {
        goto MakePgenRobust_ret_1;
      }
      if (pct > 10) {
        putc_unlocked('\b', stdout);
      }
      fputs("\b\b", stdout);
      logputs("done.\n");
      if (ctx.thread_mendel_error_cts) {
        const uint32_t thread_ct = worker_ct? worker_ct : 1;
        uint64_t mendel_error_ct = 0;
        for (uint32_t tidx = 0; tidx != thread_ct; ++tidx) {
          mendel_error_ct += ctx.thread_mendel_error_cts[tidx];
        }
        logprintf("--set-me-missing: %" PRIu64 " Mendel error%s addressed.\n", mendel_error_ct, (mendel_error_ct == 1)? "" : "s");
      }
    }
  }
  while (0) {
  MakePgenRobust_ret_NOMEM:
    reterr = kPglRetNomem;
    break;
  MakePgenRobust_ret_THREAD_CREATE_FAIL:
    reterr = kPglRetThreadCreateFail;
    break;
  }
 MakePgenRobust_ret_1:
  CleanupThreads(&tg);
  CleanupSpgw(&spgw, &reterr);
  BigstackReset(bigstack_mark);
  return reterr;
}

// Sets bit i of nonref_flags_write iff every member of the i-th join group has
// a provisional REF allele.
PglErr JoinNonrefFlags(const uintptr_t* old_nonref_flags, const uintptr_t* variant_include, const ChrInfo* cip, const uint32_t* variant_bps, const uintptr_t* allele_idx_offsets, const char* const* allele_storage, uint32_t variant_ct, uint32_t write_variant_ct, MakePlink2Flags join_mode, uintptr_t* nonref_flags_write) {
  unsigned char* bigstack_mark = g_bigstack_base;
  PglErr reterr = kPglRetSuccess;
  {
    const uint32_t max_block_size = JoinMaxBlockSize(variant_include, cip, variant_bps, variant_ct);
    uint32_t* block_uidxs;
    uint32_t* rec_classes;
    uint32_t* rec_groups;
    uint32_t* group_reps;
    uint32_t* group_members;
    uint32_t* group_starts;
    if (unlikely(bigstack_alloc_u32(max_block_size, &block_uidxs) ||
                 bigstack_alloc_u32(max_block_size, &rec_classes) ||
                 bigstack_alloc_u32(max_block_size, &rec_groups) ||
                 bigstack_alloc_u32(max_block_size, &group_reps) ||
                 bigstack_alloc_u32(max_block_size, &group_members) ||
                 bigstack_alloc_u32(max_block_size + 1, &group_starts))) {
      reterr = kPglRetNomem;
      goto JoinNonrefFlags_ret_1;
    }
    ZeroWArr(BitCtToWordCt(write_variant_ct), nonref_flags_write);
    JoinBlockIter jbi;
    JoinBlockIterInit(variant_include, cip, variant_bps, variant_ct, &jbi);
    uint32_t write_variant_idx = 0;
    while (1) {
      const uint32_t block_size = JoinNextBlock(&jbi, block_uidxs);
      if (!block_size) {
        break;
      }
      uint32_t group_ct = 1;
      group_members[0] = 0;
      group_starts[0] = 0;
      group_starts[1] = 1;
      if (block_size > 1) {
        group_ct = JoinGroupBlock(block_uidxs, allele_idx_offsets, allele_storage, join_mode, block_size, rec_classes, rec_groups, group_reps, group_members, group_starts);
      }
      for (uint32_t group_idx = 0; group_idx != group_ct; ++group_idx, ++write_variant_idx) {
        uint32_t member_pos = group_starts[group_idx];
        const uint32_t member_end = group_starts[group_idx + 1];
        for (; member_pos != member_end; ++member_pos) {
          if (!IsSet(old_nonref_flags, block_uidxs[group_members[member_pos]])) {
            break;
          }
        }
        if (member_pos == member_end) {
          SetBit(write_variant_idx, nonref_flags_write);
        }
      }
    }
    assert(write_variant_idx == write_variant_ct);
  }
 JoinNonrefFlags_ret_1:
  BigstackReset(bigstack_mark);
  return reterr;
}

// Per-sample variant-join state bits.
// Bits 0-1: number of non-REF alleles seen so far; 3 means too many.
CONSTI32(kJoinSampleAltCtMask, 3);
CONSTI32(kJoinSampleMissing, 4);
// Set by an unphased het, or by two hets with their ALT alleles on the same
// haplotype.
CONSTI32(kJoinSampleUnphased, 8);
// Bits 4-5: whether the allele in slot 0/1 came from a phased het.
CONSTI32(kJoinSamplePhased0, 16);
// Bits 6-7: whether the allele in slot 0/1 is on the first haplotype.
CONSTI32(kJoinSampleHap0, 64);

HEADER_INLINE void JoinSampleAddAllele(AlleleCode ac, uint32_t is_phased, uint32_t hap, unsigned char* statep, AlleleCode* slots) {
  uint32_t state = *statep;
  const uint32_t alt_ct = state & kJoinSampleAltCtMask;
  if (alt_ct == 2) {
    *statep = state | kJoinSampleAltCtMask;
    return;
  }
  if (alt_ct == 3) {
    return;
  }
  slots[alt_ct] = ac;
  state += 1;
  if (is_phased) {
    state |= kJoinSamplePhased0 << alt_ct;
    state |= (hap * kJoinSampleHap0) << alt_ct;
  }
  *statep = state;
}

// Per-sample variant-join dosage state bits.
// Some source variant has an explicit dosage for the sample.
CONSTI32(kJoinDosagePresent, 1);
// Some source variant has neither a dosage nor a hardcall.
CONSTI32(kJoinDosageMissing, 2);
// Some source variant doesn't determine how the sample's dosages are split
// between the haplotypes.
CONSTI32(kJoinDphaseUnknown, 4);
// Some source variant has an explicit dosage-phase value.
CONSTI32(kJoinDphaseExplicit, 8);

// A total-ALT dosage of up to 2.02 (or a haplotype ALT dosage of up to 1.01,
// on the doubled scale used below) is rescaled to 2 (resp. 1).
CONSTI32(kJoinDosageOverflowMax, (kDosageMax * 101) / 100);

// Adds one source variant's contribution to each sample's per-allele dosages
// (join_u, kDosageMid = one copy) and dosage-phase deltas (join_d,
// left-haplotype dosage minus right-haplotype dosage, same scale), indexed
// by output allele.  An explicit dosage is used when present, otherwise the
// hardcall.
static void JoinAddMemberDosages(const PgenVariant* pgvp, const AlleleCode* wide_codes, const AlleleCode* remap, uint32_t sample_ct, uint32_t read_allele_ct, uint32_t write_allele_ct, unsigned char* dosage_states, int32_t* join_u, int32_t* join_d) {
  RareAltList md_list;
  RareAltList mdp_list;
  md_list.present = pgvp->multidosage_present;
  md_list.cts = pgvp->multidosage_cts;
  md_list.codes = pgvp->multidosage_codes;
  md_list.vals = pgvp->multidosage_vals;
  md_list.sample_ct = ((read_allele_ct > 2) && pgvp->dosage_ct)? pgvp->multidosage_sample_ct : 0;
  mdp_list.present = pgvp->multidphase_present;
  mdp_list.cts = pgvp->multidphase_cts;
  mdp_list.codes = pgvp->multidphase_codes;
  mdp_list.vals = R_CAST(uint16_t*, pgvp->multidphase_delta);
  mdp_list.sample_ct = ((read_allele_ct > 2) && pgvp->dphase_ct)? pgvp->multidphase_sample_ct : 0;
  RareAltCursor md_cursor;
  RareAltCursor mdp_cursor;
  RareAltCursorInit(&md_list, &md_cursor);
  RareAltCursorInit(&mdp_list, &mdp_cursor);
  const uintptr_t* dosage_present = pgvp->dosage_present;
  const uintptr_t* dphase_present = pgvp->dphase_present;
  const uintptr_t* phasepresent = pgvp->phasepresent;
  const uintptr_t* phaseinfo = pgvp->phaseinfo;
  const uint32_t dosage_ct = pgvp->dosage_ct;
  const uint32_t dphase_ct = pgvp->dphase_ct;
  const uint32_t phasepresent_ct = pgvp->phasepresent_ct;
  uint32_t dosage_idx = 0;
  uint32_t dphase_idx = 0;
  for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
    int32_t* cur_u = &(join_u[sample_idx * write_allele_ct]);
    int32_t* cur_d = &(join_d[sample_idx * write_allele_ct]);
    const AlleleCode ac0 = wide_codes[2 * sample_idx];
    const AlleleCode ac1 = wide_codes[2 * sample_idx + 1];
    const uint32_t is_phased_het = (ac0 != ac1) && (ac0 != kMissingAlleleCode) && phasepresent_ct && IsSet(phasepresent, sample_idx);
    uint32_t state = dosage_states[sample_idx];
    if (dosage_ct && IsSet(dosage_present, sample_idx)) {
      state |= kJoinDosagePresent;
      const AlleleCode* rare_codes;
      const uint16_t* rare_vals;
      uint32_t rare_ct = RareAltCursorGet(sample_idx, &md_cursor, &rare_codes, &rare_vals);
      const int32_t alt_dosage = pgvp->dosage_main[dosage_idx++];
      int32_t alt1_dosage = alt_dosage;
      for (uint32_t uii = 0; uii != rare_ct; ++uii) {
        cur_u[remap[rare_codes[uii]]] += rare_vals[uii];
        alt1_dosage -= rare_vals[uii];
      }
      cur_u[remap[1]] += alt1_dosage;
      if (dphase_ct && IsSet(dphase_present, sample_idx)) {
        state |= kJoinDphaseExplicit;
        rare_ct = RareAltCursorGet(sample_idx, &mdp_cursor, &rare_codes, &rare_vals);
        int32_t alt1_delta = pgvp->dphase_delta[dphase_idx++];
        for (uint32_t uii = 0; uii != rare_ct; ++uii) {
          const int32_t cur_delta = S_CAST(int16_t, rare_vals[uii]);
          cur_d[remap[rare_codes[uii]]] += cur_delta;
          alt1_delta -= cur_delta;
        }
        cur_d[remap[1]] += alt1_delta;
      } else if ((read_allele_ct == 2) && is_phased_het) {
        // Implicit dosage-phase: one haplotype component is an integer, and
        // the ALT allele leans toward the phased hardcall's ALT haplotype.
        const int32_t abs_delta = kDosageMid - abs_i32(kDosageMid - alt_dosage);
        cur_d[remap[1]] += IsSet(phaseinfo, sample_idx)? abs_delta : (-abs_delta);
      } else {
        state |= kJoinDphaseUnknown;
      }
    } else if (ac0 == kMissingAlleleCode) {
      state |= kJoinDosageMissing;
    } else {
      if (ac0) {
        cur_u[remap[ac0]] += kDosageMid;
      }
      if (ac1) {
        cur_u[remap[ac1]] += kDosageMid;
      }
      if (ac0 != ac1) {
        if (is_phased_het) {
          // phaseinfo bit set: higher allele on the left haplotype
          const uint32_t left_is_ac1 = IsSet(phaseinfo, sample_idx);
          const AlleleCode left_ac = left_is_ac1? ac1 : ac0;
          const AlleleCode right_ac = left_is_ac1? ac0 : ac1;
          if (left_ac) {
            cur_d[remap[left_ac]] += kDosageMid;
          }
          if (right_ac) {
            cur_d[remap[right_ac]] -= kDosageMid;
          }
        } else {
          state |= kJoinDphaseUnknown;
        }
      }
    }
    dosage_states[sample_idx] = state;
  }
}

// Scales the nonnegative vals[] (which sum to more than target) down to sum
// to exactly target: each value is rounded down, and the remaining units go
// to the largest remainders (ties to lower indexes).
static void JoinRescale(uint32_t ct, int32_t target, int32_t* vals, int64_t* remainders) {
  int64_t total = 0;
  for (uint32_t uii = 0; uii != ct; ++uii) {
    total += vals[uii];
  }
  int32_t assigned = 0;
  for (uint32_t uii = 0; uii != ct; ++uii) {
    const int64_t scaled = S_CAST(int64_t, vals[uii]) * target;
    vals[uii] = scaled / total;
    remainders[uii] = scaled % total;
    assigned += vals[uii];
  }
  for (; assigned != target; ++assigned) {
    uint32_t best_idx = 0;
    for (uint32_t uii = 1; uii != ct; ++uii) {
      if (remainders[uii] > remainders[best_idx]) {
        best_idx = uii;
      }
    }
    vals[best_idx] += 1;
    remainders[best_idx] = -1;
  }
}

// Applies the total-ALT-dosage <= 2 constraint (and, if phase_known, the
// per-haplotype ALT dosage <= 1 constraints) to one sample's joined ALT
// dosages and deltas (indexes 1..write_allele_ct-1).  Returns 1 if a
// constraint is violated by more than 1%.
static BoolErr JoinFinalizeDosage(uint32_t write_allele_ct, uint32_t phase_known, int32_t* cur_u, int32_t* cur_d, int32_t* hap_bufs, int64_t* remainders) {
  const uint32_t alt_ct = write_allele_ct - 1;
  int32_t* alt_u = &(cur_u[1]);
  int32_t* alt_d = &(cur_d[1]);
  if (phase_known) {
    // haplotype ALT dosages, kDosageMax = one copy
    int32_t* hap1 = hap_bufs;
    int32_t* hap2 = &(hap_bufs[alt_ct]);
    int64_t hap1_sum = 0;
    int64_t hap2_sum = 0;
    for (uint32_t uii = 0; uii != alt_ct; ++uii) {
      hap1[uii] = alt_u[uii] + alt_d[uii];
      hap2[uii] = alt_u[uii] - alt_d[uii];
      hap1_sum += hap1[uii];
      hap2_sum += hap2[uii];
    }
    if ((hap1_sum <= kDosageMax) && (hap2_sum <= kDosageMax)) {
      return 0;
    }
    if ((hap1_sum > kJoinDosageOverflowMax) || (hap2_sum > kJoinDosageOverflowMax)) {
      return 1;
    }
    if (hap1_sum > kDosageMax) {
      JoinRescale(alt_ct, kDosageMax, hap1, remainders);
    }
    if (hap2_sum > kDosageMax) {
      JoinRescale(alt_ct, kDosageMax, hap2, remainders);
    }
    for (uint32_t uii = 0; uii != alt_ct; ++uii) {
      alt_u[uii] = (hap1[uii] + hap2[uii]) / 2;
      alt_d[uii] = (hap1[uii] - hap2[uii]) / 2;
    }
    return 0;
  }
  int64_t alt_sum = 0;
  for (uint32_t uii = 0; uii != alt_ct; ++uii) {
    alt_sum += alt_u[uii];
  }
  if (alt_sum <= kDosageMax) {
    return 0;
  }
  if (alt_sum > kJoinDosageOverflowMax) {
    return 1;
  }
  JoinRescale(alt_ct, kDosageMax, alt_u, remainders);
  return 0;
}

// Single-output-thread genotype writer for variant-join.
PglErr MakePgenJoin(const uintptr_t* sample_include, const uint32_t* new_sample_idx_to_old, const uintptr_t* variant_include, const ChrInfo* cip, const uint32_t* variant_bps, const uintptr_t* allele_idx_offsets, const char* const* allele_storage, const double* allele_freqs, const uintptr_t* write_allele_idx_offsets, const char* writer_ver, uint32_t raw_sample_ct, uint32_t sample_ct, uint32_t raw_variant_ct, uint32_t variant_ct, uint32_t write_variant_ct, uint32_t max_read_allele_ct, uint32_t max_write_allele_ct, uint32_t hard_call_thresh, uint32_t dosage_erase_thresh, MakePlink2Flags make_plink2_flags, PgenReader* simple_pgrp, char* outname, char* outname_end) {
  unsigned char* bigstack_mark = g_bigstack_base;
  PglErr reterr = kPglRetSuccess;
  STPgenWriter spgw;
  PreinitSpgw(&spgw);
  PgenExtensionLl ext_slot; // shouldn't have shorter lifetime than spgw
  {
    const MakePlink2Flags join_mode = make_plink2_flags & kfMakePlink2MMask;
    PgenGlobalFlags read_gflags = PgrGetGflags(simple_pgrp) & (kfPgenGlobalHardcallPhasePresent | kfPgenGlobalDosagePresent | kfPgenGlobalDosagePhasePresent);
    if (make_plink2_flags & kfMakePgenErasePhase) {
      read_gflags &= ~(kfPgenGlobalHardcallPhasePresent | kfPgenGlobalDosagePhasePresent);
    }
    const uint32_t fill_missing_from_dosage = (make_plink2_flags & kfMakePgenFillMissingFromDosage) && (read_gflags & kfPgenGlobalDosagePresent);
    // erase-dosage + --hard-call-threshold/'fill-missing-from-dosage': the
    // dosages are read, joined, and used to call hardcalls, then thrown away.
    uint32_t late_dosage_erase = 0;
    if (make_plink2_flags & kfMakePgenEraseDosage) {
      if ((hard_call_thresh == UINT32_MAX) && (!fill_missing_from_dosage)) {
        read_gflags &= ~(kfPgenGlobalDosagePresent | kfPgenGlobalDosagePhasePresent);
      } else {
        late_dosage_erase = 1;
      }
    }
    if (read_gflags && (variant_ct < raw_variant_ct)) {
      read_gflags &= GflagsVfilter(variant_include, PgrGetVrtypes(simple_pgrp), raw_variant_ct, PgrGetGflags(simple_pgrp));
    }
    // As in MakePgenRobust(), dosage-phase without hardcall-phase is treated
    // like the usual case.
    const uint32_t read_phase_present = !!(read_gflags & (kfPgenGlobalHardcallPhasePresent | kfPgenGlobalDosagePhasePresent));
    const uint32_t read_dosage_present = (read_gflags / kfPgenGlobalDosagePresent) & 1;
    const uint32_t read_dphase_present = (read_gflags / kfPgenGlobalDosagePhasePresent) & 1;
    // --hard-call-threshold, 'fill-missing-from-dosage', and
    // --dosage-erase-threshold are applied to each joined variant, as if it
    // had been read that way.
    const uint32_t hard_call_halfdist = ((hard_call_thresh == UINT32_MAX) || (!read_dosage_present))? 0 : (kDosage4th - hard_call_thresh);
    const uint32_t dosage_erase_halfdist = (late_dosage_erase || (!read_dosage_present))? kDosage4th : (kDosage4th - dosage_erase_thresh);
    const uint32_t call_ops = hard_call_halfdist || fill_missing_from_dosage || (dosage_erase_halfdist < kDosage4th);
    PgenGlobalFlags write_gflags = read_gflags;
    if (read_dosage_present) {
      // Joined dosage-phase values can come from phased hardcalls and
      // implicit dosage-phase.
      if (read_phase_present) {
        write_gflags |= kfPgenGlobalDosagePhasePresent;
        if (hard_call_halfdist || fill_missing_from_dosage) {
          // new phased hardcalls can come from dosage-phase values
          write_gflags |= kfPgenGlobalHardcallPhasePresent;
        }
      }
      if (late_dosage_erase) {
        write_gflags &= ~(kfPgenGlobalDosagePresent | kfPgenGlobalDosagePhasePresent);
      } else if (max_write_allele_ct > 2) {
        write_gflags |= kfPgenGlobalMultiallelicDosagePresent;
      }
    }

    uint32_t nonref_flags_storage = 3;
    uintptr_t* nonref_flags_write = nullptr;
    const uintptr_t* old_nonref_flags = PgrGetNonrefFlags(simple_pgrp);
    if (!old_nonref_flags) {
      nonref_flags_storage = (PgrGetGflags(simple_pgrp) & kfPgenGlobalAllNonref)? 2 : 1;
    } else {
      const uint32_t write_variant_ctl = BitCtToWordCt(write_variant_ct);
      if (unlikely(bigstack_alloc_w(write_variant_ctl, &nonref_flags_write))) {
        goto MakePgenJoin_ret_NOMEM;
      }
      reterr = JoinNonrefFlags(old_nonref_flags, variant_include, cip, variant_bps, allele_idx_offsets, allele_storage, variant_ct, write_variant_ct, join_mode, nonref_flags_write);
      if (unlikely(reterr)) {
        goto MakePgenJoin_ret_1;
      }
      if (AllBitsAreOne(nonref_flags_write, write_variant_ct)) {
        BigstackReset(nonref_flags_write);
        nonref_flags_write = nullptr;
        nonref_flags_storage = 2;
      } else if (AllWordsAreZero(nonref_flags_write, write_variant_ctl)) {
        BigstackReset(nonref_flags_write);
        nonref_flags_write = nullptr;
        nonref_flags_storage = 1;
      }
    }
    snprintf(outname_end, kMaxOutfnameExtBlen, ".pgen");
    PgenExtensionLl* header_exts = nullptr;
    if (writer_ver) {
      ext_slot.next = nullptr;
      ext_slot.size = strlen(writer_ver);
      ext_slot.contents = R_CAST(unsigned char*, K_CAST(char*, writer_ver));
      ext_slot.type_idx = 1;
      header_exts = &ext_slot;
    }
    uintptr_t spgw_alloc_cacheline_ct;
    uint32_t max_vrec_len;
    reterr = SpgwInitPhase1Ex(outname, write_allele_idx_offsets, nonref_flags_write, header_exts, nullptr, write_variant_ct, sample_ct, max_write_allele_ct, kPgenWriteBackwardSeek, write_gflags, nonref_flags_storage, &spgw, &spgw_alloc_cacheline_ct, &max_vrec_len);
    if (unlikely(reterr)) {
      if (reterr == kPglRetOpenFail) {
        logerrprintfww(kErrprintfFopen, outname, strerror(errno));
      }
      goto MakePgenJoin_ret_1;
    }
    unsigned char* spgw_alloc;
    if (unlikely(bigstack_alloc_uc(spgw_alloc_cacheline_ct * kCacheline, &spgw_alloc))) {
      goto MakePgenJoin_ret_NOMEM;
    }
    SpgwInitPhase2(max_vrec_len, &spgw, spgw_alloc);

    const uint32_t sample_ctl = BitCtToWordCt(sample_ct);
    const uint32_t sample_ctl2 = NypCtToWordCt(sample_ct);
    const uint32_t max_block_size = JoinMaxBlockSize(variant_include, cip, variant_bps, variant_ct);
    uint32_t* block_uidxs;
    uint32_t* rec_classes;
    uint32_t* rec_groups;
    uint32_t* group_reps;
    uint32_t* group_members;
    uint32_t* group_starts;
    JoinAlt* alt_buf;
    const char** write_alleles;
    AlleleCode* allele_remap;
    AlleleCode* wide_codes;
    AlleleCode* slots;
    unsigned char* sample_states;
    uintptr_t* write_genovec;
    uintptr_t* write_patch_01_set;
    AlleleCode* write_patch_01_vals;
    uintptr_t* write_patch_10_set;
    AlleleCode* write_patch_10_vals;
    uintptr_t* write_phasepresent;
    uintptr_t* write_phaseinfo;
    PgenVariant pgv;
    PreinitPgv(&pgv);
    if (unlikely(bigstack_alloc_u32(max_block_size, &block_uidxs) ||
                 bigstack_alloc_u32(max_block_size, &rec_classes) ||
                 bigstack_alloc_u32(max_block_size, &rec_groups) ||
                 bigstack_alloc_u32(max_block_size, &group_reps) ||
                 bigstack_alloc_u32(max_block_size, &group_members) ||
                 bigstack_alloc_u32(max_block_size + 1, &group_starts) ||
                 BIGSTACK_ALLOC_X(JoinAlt, MAXV(max_block_size, kPglMaxAlleleCt), &alt_buf) ||
                 bigstack_alloc_kcp(kPglMaxAlleleCt, &write_alleles) ||
                 bigstack_alloc_ac(2 * max_block_size + kPglMaxAlleleCt, &allele_remap) ||
                 bigstack_alloc_ac(2 * sample_ct, &wide_codes) ||
                 bigstack_alloc_ac(2 * sample_ct, &slots) ||
                 bigstack_alloc_uc(sample_ct, &sample_states) ||
                 bigstack_alloc_w(sample_ctl2, &pgv.genovec) ||
                 bigstack_alloc_w(sample_ctl, &pgv.patch_01_set) ||
                 bigstack_alloc_ac(sample_ct, &pgv.patch_01_vals) ||
                 bigstack_alloc_w(sample_ctl, &pgv.patch_10_set) ||
                 bigstack_alloc_ac(2 * sample_ct, &pgv.patch_10_vals) ||
                 bigstack_alloc_w(sample_ctl2, &write_genovec) ||
                 bigstack_alloc_w(sample_ctl, &write_patch_01_set) ||
                 bigstack_alloc_ac(sample_ct, &write_patch_01_vals) ||
                 bigstack_alloc_w(sample_ctl, &write_patch_10_set) ||
                 bigstack_alloc_ac(2 * sample_ct, &write_patch_10_vals))) {
      goto MakePgenJoin_ret_NOMEM;
    }
    write_phasepresent = nullptr;
    write_phaseinfo = nullptr;
    if (read_phase_present) {
      if (unlikely(bigstack_alloc_w(sample_ctl, &pgv.phasepresent) ||
                   bigstack_alloc_w(sample_ctl, &pgv.phaseinfo) ||
                   bigstack_alloc_w(sample_ctl, &write_phasepresent) ||
                   bigstack_alloc_w(sample_ctl, &write_phaseinfo))) {
        goto MakePgenJoin_ret_NOMEM;
      }
    }
    const unsigned char* read_vrtypes = PgrGetVrtypes(simple_pgrp);
    int32_t* join_u = nullptr;
    int32_t* join_d = nullptr;
    int32_t* hap_bufs = nullptr;
    int64_t* remainders = nullptr;
    unsigned char* dosage_states = nullptr;
    uintptr_t* write_dosage_present = nullptr;
    Dosage* write_dosage_main = nullptr;
    uintptr_t* write_dphase_present = nullptr;
    SDosage* write_dphase_delta = nullptr;
    RareAltList write_md;
    RareAltList write_mdp;
    memset(&write_md, 0, sizeof(RareAltList));
    memset(&write_mdp, 0, sizeof(RareAltList));
    if (read_dosage_present) {
      const uintptr_t max_read_entry_ct = S_CAST(uintptr_t, sample_ct) * MINV(MAXV(max_read_allele_ct, 3) - 2, 255);
      const uintptr_t max_write_entry_ct = S_CAST(uintptr_t, sample_ct) * MINV(MAXV(max_write_allele_ct, 3) - 2, 255);
      if (unlikely(bigstack_alloc_w(sample_ctl, &pgv.dosage_present) ||
                   bigstack_alloc_dosage(sample_ct, &pgv.dosage_main) ||
                   bigstack_alloc_w(sample_ctl, &pgv.multidosage_present) ||
                   bigstack_alloc_uc(sample_ct, &pgv.multidosage_cts) ||
                   bigstack_alloc_ac(max_read_entry_ct, &pgv.multidosage_codes) ||
                   bigstack_alloc_u16(max_read_entry_ct, &pgv.multidosage_vals) ||
                   bigstack_alloc_i32(S_CAST(uintptr_t, sample_ct) * max_write_allele_ct, &join_u) ||
                   bigstack_alloc_i32(S_CAST(uintptr_t, sample_ct) * max_write_allele_ct, &join_d) ||
                   bigstack_alloc_i32(2 * max_write_allele_ct, &hap_bufs) ||
                   BIGSTACK_ALLOC_X(int64_t, max_write_allele_ct, &remainders) ||
                   bigstack_alloc_uc(sample_ct, &dosage_states) ||
                   bigstack_alloc_w(sample_ctl, &write_dosage_present) ||
                   bigstack_alloc_dosage(sample_ct, &write_dosage_main) ||
                   bigstack_alloc_w(sample_ctl, &write_dphase_present) ||
                   bigstack_alloc_dphase(sample_ct, &write_dphase_delta) ||
                   bigstack_alloc_w(sample_ctl, &write_md.present) ||
                   bigstack_alloc_uc(sample_ct, &write_md.cts) ||
                   bigstack_alloc_ac(max_write_entry_ct, &write_md.codes) ||
                   bigstack_alloc_u16(max_write_entry_ct, &write_md.vals) ||
                   bigstack_alloc_w(sample_ctl, &write_mdp.present) ||
                   bigstack_alloc_uc(sample_ct, &write_mdp.cts) ||
                   bigstack_alloc_ac(max_write_entry_ct, &write_mdp.codes) ||
                   bigstack_alloc_u16(max_write_entry_ct, &write_mdp.vals))) {
        goto MakePgenJoin_ret_NOMEM;
      }
      if (read_dphase_present) {
        if (unlikely(bigstack_alloc_w(sample_ctl, &pgv.dphase_present) ||
                     bigstack_alloc_dphase(sample_ct, &pgv.dphase_delta) ||
                     bigstack_alloc_w(sample_ctl, &pgv.multidphase_present) ||
                     bigstack_alloc_uc(sample_ct, &pgv.multidphase_cts) ||
                     bigstack_alloc_ac(max_read_entry_ct, &pgv.multidphase_codes) ||
                     bigstack_alloc_i16(max_read_entry_ct, &pgv.multidphase_delta))) {
          goto MakePgenJoin_ret_NOMEM;
        }
      }
      if (!write_phasepresent) {
        // The dosage writers need a (zeroed) phasepresent.
        if (unlikely(bigstack_alloc_w(sample_ctl, &write_phasepresent) ||
                     bigstack_alloc_w(sample_ctl, &write_phaseinfo))) {
          goto MakePgenJoin_ret_NOMEM;
        }
      }
    }
    // --hard-call-threshold/--dosage-erase-threshold workspace
    MakeMultidosageBufs call_ops_bufs;
    SDosage* tmp_dphase_delta = nullptr;
    if (call_ops) {
      memset(&call_ops_bufs, 0, sizeof(MakeMultidosageBufs));
      if (unlikely(bigstack_alloc_ac(2 * sample_ct + 8, &call_ops_bufs.wide_codes) ||
                   bigstack_alloc_w(sample_ctl, &call_ops_bufs.bitvec_tmp) ||
                   bigstack_alloc_dphase(sample_ct, &tmp_dphase_delta))) {
        goto MakePgenJoin_ret_NOMEM;
      }
      // ApplyMultiallelicDosageCallOps() reads the patch arrays before writing
      // them, so they can be shared.
      call_ops_bufs.patch_01_set = write_patch_01_set;
      call_ops_bufs.patch_01_vals = write_patch_01_vals;
      call_ops_bufs.patch_10_set = write_patch_10_set;
      call_ops_bufs.patch_10_vals = write_patch_10_vals;
    }
    const uintptr_t* read_sample_include = nullptr;
    uint32_t* sample_include_cumulative_popcounts = nullptr;
    PgrSampleSubsetIndex pssi;
    PgrClearSampleSubsetIndex(simple_pgrp, &pssi);
    if (sample_ct != raw_sample_ct) {
      if (unlikely(bigstack_alloc_u32(BitCtToWordCt(raw_sample_ct), &sample_include_cumulative_popcounts))) {
        goto MakePgenJoin_ret_NOMEM;
      }
      FillCumulativePopcounts(sample_include, BitCtToWordCt(raw_sample_ct), sample_include_cumulative_popcounts);
      PgrSetSampleSubsetIndex(sample_include_cumulative_popcounts, simple_pgrp, &pssi);
      read_sample_include = sample_include;
    }
    // Maps each output sample index to its index in the subsetted input.
    uint32_t* write_to_read_sample_idx = nullptr;
    if (new_sample_idx_to_old) {
      if (unlikely(bigstack_alloc_u32(sample_ct, &write_to_read_sample_idx))) {
        goto MakePgenJoin_ret_NOMEM;
      }
      for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
        const uint32_t sample_uidx = new_sample_idx_to_old[sample_idx];
        write_to_read_sample_idx[sample_idx] = read_sample_include? RawToSubsettedPos(sample_include, sample_include_cumulative_popcounts, sample_uidx) : sample_uidx;
      }
    }

    logprintfww5("Writing %s ... ", outname);
    fputs("0%", stdout);
    fflush(stdout);
    uintptr_t conflict_ct = 0;
    uintptr_t dosage_conflict_ct = 0;
    uintptr_t inconsistent_hardcall_ct = 0;
    uint32_t write_variant_idx = 0;
    uint32_t pct = 0;
    uint32_t next_print_write_variant_idx = (write_variant_ct + 99) / 100;
    JoinBlockIter jbi;
    JoinBlockIterInit(variant_include, cip, variant_bps, variant_ct, &jbi);
    while (1) {
      const uint32_t block_size = JoinNextBlock(&jbi, block_uidxs);
      if (!block_size) {
        break;
      }
      if (write_variant_idx >= next_print_write_variant_idx) {
        if (pct > 10) {
          putc_unlocked('\b', stdout);
        }
        pct = (write_variant_idx * 100LLU) / write_variant_ct;
        printf("\b\b%u%%", pct++);
        fflush(stdout);
        next_print_write_variant_idx = (pct * S_CAST(uint64_t, write_variant_ct) + 99) / 100;
      }
      uint32_t group_ct = 1;
      group_members[0] = 0;
      group_starts[0] = 0;
      group_starts[1] = 1;
      if (block_size > 1) {
        group_ct = JoinGroupBlock(block_uidxs, allele_idx_offsets, allele_storage, join_mode, block_size, rec_classes, rec_groups, group_reps, group_members, group_starts);
      }
      for (uint32_t group_idx = 0; group_idx != group_ct; ++group_idx, ++write_variant_idx) {
        const uint32_t* members = &(group_members[group_starts[group_idx]]);
        const uint32_t member_ct = group_starts[group_idx + 1] - group_starts[group_idx];
        uint32_t write_allele_ct;
        if (member_ct == 1) {
          GetVariantAlleles(allele_idx_offsets, allele_storage, block_uidxs[members[0]], &write_allele_ct);
          for (uint32_t allele_idx = 0; allele_idx != write_allele_ct; ++allele_idx) {
            allele_remap[allele_idx] = allele_idx;
          }
        } else {
          write_allele_ct = JoinGroupAlleles(block_uidxs, members, allele_idx_offsets, allele_storage, allele_freqs, member_ct, alt_buf, write_alleles, allele_remap);
        }
        memset(sample_states, 0, sample_ct);
        // Only bother with dosages when some source variant has them.
        uint32_t group_has_dosage = 0;
        if (read_dosage_present) {
          for (uint32_t member_idx = 0; member_idx != member_ct; ++member_idx) {
            // vrtypes == nullptr for fixed-width storage, where every record
            // has dosages if any does.
            if ((!read_vrtypes) || (read_vrtypes[block_uidxs[members[member_idx]]] & 0x60)) {
              group_has_dosage = 1;
              break;
            }
          }
          if (group_has_dosage) {
            memset(dosage_states, 0, sample_ct);
            memset(join_u, 0, S_CAST(uintptr_t, sample_ct) * write_allele_ct * sizeof(int32_t));
            memset(join_d, 0, S_CAST(uintptr_t, sample_ct) * write_allele_ct * sizeof(int32_t));
          }
        }
        const AlleleCode* cur_remap = allele_remap;
        for (uint32_t member_idx = 0; member_idx != member_ct; ++member_idx) {
          const uint32_t read_variant_uidx = block_uidxs[members[member_idx]];
          uint32_t read_allele_ct;
          GetVariantAlleles(allele_idx_offsets, allele_storage, read_variant_uidx, &read_allele_ct);
          if (!read_dosage_present) {
            // bugfix (28 Nov 2026): this used PgrGetMD[p]() even under
            // erase-dosage, where the dosage buffers aren't allocated
            if (read_phase_present) {
              reterr = PgrGetMP(read_sample_include, pssi, sample_ct, read_variant_uidx, simple_pgrp, &pgv);
            } else {
              reterr = PgrGetM(read_sample_include, pssi, sample_ct, read_variant_uidx, simple_pgrp, &pgv);
              pgv.phasepresent_ct = 0;
            }
            pgv.dosage_ct = 0;
            pgv.dphase_ct = 0;
          } else if (read_phase_present) {
            reterr = PgrGetMDp(read_sample_include, pssi, sample_ct, read_variant_uidx, simple_pgrp, &pgv);
          } else {
            reterr = PgrGetMD(read_sample_include, pssi, sample_ct, read_variant_uidx, simple_pgrp, &pgv);
            pgv.phasepresent_ct = 0;
            pgv.dphase_ct = 0;
          }
          if (unlikely(reterr)) {
            PgenErrPrintNV(reterr, read_variant_uidx);
            goto MakePgenJoin_ret_1;
          }
          PglMultiallelicSparseToDenseMiss(&pgv, sample_ct, wide_codes);
          for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
            const AlleleCode ac0 = wide_codes[2 * sample_idx];
            const AlleleCode ac1 = wide_codes[2 * sample_idx + 1];
            if (!ac1) {
              continue;
            }
            unsigned char* statep = &(sample_states[sample_idx]);
            AlleleCode* cur_slots = &(slots[2 * sample_idx]);
            if (ac0 == kMissingAlleleCode) {
              *statep |= kJoinSampleMissing;
              continue;
            }
            if (ac0 == ac1) {
              // Homozygous: no phase.
              JoinSampleAddAllele(cur_remap[ac1], 0, 0, statep, cur_slots);
              JoinSampleAddAllele(cur_remap[ac1], 0, 0, statep, cur_slots);
              continue;
            }
            // Heterozygous.  The phaseinfo bit says whether the higher allele
            // is on the first haplotype.
            uint32_t is_phased = 0;
            uint32_t hap1 = 0;
            if (pgv.phasepresent_ct && IsSet(pgv.phasepresent, sample_idx)) {
              is_phased = 1;
              hap1 = IsSet(pgv.phaseinfo, sample_idx);
            } else {
              *statep |= kJoinSampleUnphased;
            }
            if (ac0) {
              JoinSampleAddAllele(cur_remap[ac0], is_phased, 1 - hap1, statep, cur_slots);
            }
            JoinSampleAddAllele(cur_remap[ac1], is_phased, hap1, statep, cur_slots);
          }
          if (group_has_dosage) {
            JoinAddMemberDosages(&pgv, wide_codes, cur_remap, sample_ct, read_allele_ct, write_allele_ct, dosage_states, join_u, join_d);
          }
          cur_remap = &(cur_remap[read_allele_ct]);
        }
        // Resolve each sample's call.
        if (write_phasepresent) {
          ZeroWArr(sample_ctl, write_phasepresent);
          ZeroWArr(sample_ctl, write_phaseinfo);
        }
        uint32_t phased_het_found = 0;
        for (uint32_t write_sample_idx = 0; write_sample_idx != sample_ct; ++write_sample_idx) {
          const uint32_t read_sample_idx = write_to_read_sample_idx? write_to_read_sample_idx[write_sample_idx] : write_sample_idx;
          const uint32_t state = sample_states[read_sample_idx];
          AlleleCode* cur_write_codes = &(wide_codes[2 * write_sample_idx]);
          if (state & kJoinSampleMissing) {
            cur_write_codes[0] = kMissingAlleleCode;
            cur_write_codes[1] = kMissingAlleleCode;
            continue;
          }
          const uint32_t alt_ct = state & kJoinSampleAltCtMask;
          if (alt_ct == 3) {
            cur_write_codes[0] = kMissingAlleleCode;
            cur_write_codes[1] = kMissingAlleleCode;
            ++conflict_ct;
            continue;
          }
          const AlleleCode* cur_slots = &(slots[2 * read_sample_idx]);
          if (!alt_ct) {
            cur_write_codes[0] = 0;
            cur_write_codes[1] = 0;
            continue;
          }
          if (alt_ct == 1) {
            cur_write_codes[0] = 0;
            cur_write_codes[1] = cur_slots[0];
            if ((state & (kJoinSampleUnphased | kJoinSamplePhased0)) == kJoinSamplePhased0) {
              SetBit(write_sample_idx, write_phasepresent);
              if (state & kJoinSampleHap0) {
                SetBit(write_sample_idx, write_phaseinfo);
              }
              phased_het_found = 1;
            }
            continue;
          }
          const AlleleCode slot0 = cur_slots[0];
          const AlleleCode slot1 = cur_slots[1];
          const uint32_t slot1_higher = (slot1 > slot0);
          cur_write_codes[0] = slot1_higher? slot0 : slot1;
          cur_write_codes[1] = slot1_higher? slot1 : slot0;
          if (slot0 != slot1) {
            const uint32_t both_phased = kJoinSamplePhased0 * 3;
            if ((state & (kJoinSampleUnphased | both_phased)) == both_phased) {
              const uint32_t hap0 = (state / kJoinSampleHap0) & 1;
              const uint32_t hap1 = (state / (kJoinSampleHap0 * 2)) & 1;
              if (hap0 != hap1) {
                SetBit(write_sample_idx, write_phasepresent);
                if (slot1_higher? hap1 : hap0) {
                  SetBit(write_sample_idx, write_phaseinfo);
                }
                phased_het_found = 1;
              }
            }
          }
        }
        uint32_t write_dosage_ct = 0;
        uint32_t write_dphase_ct = 0;
        if (group_has_dosage) {
          // A sample has a joined dosage iff some source variant has an
          // explicit dosage for it, and none has neither a dosage nor a
          // hardcall.  The joined dosage-phase value is known iff every
          // source variant determines the haplotype split.
          ZeroWArr(sample_ctl, write_dosage_present);
          ZeroWArr(sample_ctl, write_dphase_present);
          ZeroWArr(sample_ctl, write_md.present);
          ZeroWArr(sample_ctl, write_mdp.present);
          write_md.sample_ct = 0;
          write_md.entry_ct = 0;
          write_mdp.sample_ct = 0;
          write_mdp.entry_ct = 0;
          for (uint32_t write_sample_idx = 0; write_sample_idx != sample_ct; ++write_sample_idx) {
            const uint32_t read_sample_idx = write_to_read_sample_idx? write_to_read_sample_idx[write_sample_idx] : write_sample_idx;
            const uint32_t state = dosage_states[read_sample_idx];
            if ((state & (kJoinDosagePresent | kJoinDosageMissing)) != kJoinDosagePresent) {
              continue;
            }
            int32_t* cur_u = &(join_u[read_sample_idx * S_CAST(uintptr_t, write_allele_ct)]);
            int32_t* cur_d = &(join_d[read_sample_idx * S_CAST(uintptr_t, write_allele_ct)]);
            const uint32_t phase_known = !(state & kJoinDphaseUnknown);
            AlleleCode* cur_write_codes = &(wide_codes[2 * write_sample_idx]);
            if (JoinFinalizeDosage(write_allele_ct, phase_known, cur_u, cur_d, hap_bufs, remainders)) {
              cur_write_codes[0] = kMissingAlleleCode;
              cur_write_codes[1] = kMissingAlleleCode;
              ClearBit(write_sample_idx, write_phasepresent);
              ++dosage_conflict_ct;
              continue;
            }
            int32_t alt_sum = 0;
            for (uint32_t allele_idx = 1; allele_idx != write_allele_ct; ++allele_idx) {
              alt_sum += cur_u[allele_idx];
            }
            cur_u[0] = kDosageMax - alt_sum;
            if (cur_write_codes[0] != kMissingAlleleCode) {
              // The hardcall must be consistent with the dosage.
              uint32_t l1_dist = 0;
              for (uint32_t allele_idx = 0; allele_idx != write_allele_ct; ++allele_idx) {
                const int32_t hardcall_val = kDosageMid * ((cur_write_codes[0] == allele_idx) + (cur_write_codes[1] == allele_idx));
                l1_dist += abs_i32(hardcall_val - cur_u[allele_idx]);
              }
              if (l1_dist > kDosageMid) {
                cur_write_codes[0] = kMissingAlleleCode;
                cur_write_codes[1] = kMissingAlleleCode;
                ClearBit(write_sample_idx, write_phasepresent);
                ++inconsistent_hardcall_ct;
              }
            }
            if (!phase_known) {
              // A phased het with a dosage needs a dosage-phase value.
              ClearBit(write_sample_idx, write_phasepresent);
            }
            SetBit(write_sample_idx, write_dosage_present);
            write_dosage_main[write_dosage_ct++] = alt_sum;
            uint32_t entry_codes[kPglMaxAlleleCt];
            int32_t entry_vals[kPglMaxAlleleCt];
            uint32_t entry_ct = 0;
            for (uint32_t allele_idx = 2; allele_idx < write_allele_ct; ++allele_idx) {
              if (cur_u[allele_idx]) {
                entry_codes[entry_ct] = allele_idx;
                entry_vals[entry_ct++] = cur_u[allele_idx];
              }
            }
            RareAltAppend(write_sample_idx, entry_codes, entry_vals, entry_ct, &write_md);
            // Keep a lone biallelic source's dosage-phase representation
            // (possibly implicit) unchanged.
            const uint32_t write_dphase = (write_allele_ct > 2) || (member_ct > 1)? phase_known : (state & kJoinDphaseExplicit);
            if (write_dphase) {
              int32_t alt_delta = 0;
              entry_ct = 0;
              for (uint32_t allele_idx = 1; allele_idx != write_allele_ct; ++allele_idx) {
                alt_delta += cur_d[allele_idx];
                if ((allele_idx >= 2) && cur_d[allele_idx]) {
                  entry_codes[entry_ct] = allele_idx;
                  entry_vals[entry_ct++] = cur_d[allele_idx];
                }
              }
              SetBit(write_sample_idx, write_dphase_present);
              write_dphase_delta[write_dphase_ct++] = alt_delta;
              RareAltAppend(write_sample_idx, entry_codes, entry_vals, entry_ct, &write_mdp);
            }
          }
          if (write_phasepresent) {
            phased_het_found = !AllWordsAreZero(write_phasepresent, sample_ctl);
          }
        }
        uint32_t patch_01_ct;
        uint32_t patch_10_ct;
        PglMultiallelicDenseToSparse(wide_codes, sample_ct, write_genovec, write_patch_01_set, write_patch_01_vals, write_patch_10_set, write_patch_10_vals, &patch_01_ct, &patch_10_ct);
        if (write_dosage_ct && call_ops) {
          // write_phasepresent is the exact phased-het set here.
          if (write_allele_ct > 2) {
            uintptr_t* cur_patch_01_set = write_patch_01_set;
            AlleleCode* cur_patch_01_vals = write_patch_01_vals;
            uintptr_t* cur_patch_10_set = write_patch_10_set;
            AlleleCode* cur_patch_10_vals = write_patch_10_vals;
            RareAltList empty_list;
            memset(&empty_list, 0, sizeof(RareAltList));
            ApplyMultiallelicDosageCallOps(&write_md, write_dphase_ct? (&write_mdp) : (&empty_list), sample_ct, hard_call_halfdist? hard_call_thresh : UINT32_MAX, fill_missing_from_dosage, (dosage_erase_halfdist < kDosage4th)? dosage_erase_thresh : UINT32_MAX, &call_ops_bufs, write_genovec, &cur_patch_01_set, &cur_patch_01_vals, &cur_patch_10_set, &cur_patch_10_vals, &patch_01_ct, &patch_10_ct, write_phasepresent, write_phaseinfo, write_dosage_present, write_dosage_main, &write_dosage_ct, write_dphase_present, write_dphase_delta, &write_dphase_ct);
            // drop the rare-alt entries of samples whose dosage (or
            // dosage-phase value) was erased
            FilterRareAlt(write_dosage_present, sample_ct, &write_md);
            FilterRareAlt(write_dphase_ct? write_dphase_present : nullptr, sample_ct, &write_mdp);
          } else {
            uint32_t is_hphase = phased_het_found;
            ApplyBiallelicDosageCallOps(sample_ct, hard_call_halfdist, fill_missing_from_dosage, dosage_erase_halfdist, write_genovec, write_phasepresent, write_phaseinfo, write_dosage_present, write_dosage_main, write_dphase_present, write_dphase_delta, tmp_dphase_delta, &is_hphase, &write_dosage_ct, &write_dphase_ct);
          }
          phased_het_found = !AllWordsAreZero(write_phasepresent, sample_ctl);
          if (late_dosage_erase) {
            write_dosage_ct = 0;
            write_dphase_ct = 0;
          }
        }
        if (write_dosage_ct) {
          if (write_allele_ct == 2) {
            if (!phased_het_found) {
              ZeroWArr(sample_ctl, write_phasepresent);
            }
            reterr = SpgwAppendBiallelicGenovecDphase16(write_genovec, write_phasepresent, write_phaseinfo, write_dosage_present, write_dphase_present, write_dosage_main, write_dphase_delta, write_dosage_ct, write_dphase_ct, &spgw);
          } else {
            PgenVariant write_pgv;
            memset(&write_pgv, 0, sizeof(PgenVariant));
            write_pgv.genovec = write_genovec;
            write_pgv.patch_01_set = write_patch_01_set;
            write_pgv.patch_01_vals = write_patch_01_vals;
            write_pgv.patch_10_set = write_patch_10_set;
            write_pgv.patch_10_vals = write_patch_10_vals;
            write_pgv.patch_01_ct = patch_01_ct;
            write_pgv.patch_10_ct = patch_10_ct;
            if (phased_het_found) {
              write_pgv.phasepresent = write_phasepresent;
              write_pgv.phaseinfo = write_phaseinfo;
              write_pgv.phasepresent_ct = PopcountWords(write_phasepresent, sample_ctl);
            }
            write_pgv.dosage_present = write_dosage_present;
            write_pgv.dosage_main = write_dosage_main;
            write_pgv.dosage_ct = write_dosage_ct;
            write_pgv.multidosage_present = write_md.present;
            write_pgv.multidosage_cts = write_md.cts;
            write_pgv.multidosage_codes = write_md.codes;
            write_pgv.multidosage_vals = write_md.vals;
            write_pgv.multidosage_sample_ct = write_md.sample_ct;
            if (write_dphase_ct) {
              write_pgv.dphase_present = write_dphase_present;
              write_pgv.dphase_delta = write_dphase_delta;
              write_pgv.dphase_ct = write_dphase_ct;
              write_pgv.multidphase_present = write_mdp.present;
              write_pgv.multidphase_cts = write_mdp.cts;
              write_pgv.multidphase_codes = write_mdp.codes;
              write_pgv.multidphase_delta = R_CAST(int16_t*, write_mdp.vals);
              write_pgv.multidphase_sample_ct = write_mdp.sample_ct;
            }
            reterr = SpgwAppendMultiallelicGenovecDphase16(&write_pgv, write_allele_ct, &spgw);
          }
        } else if (write_allele_ct == 2) {
          if (phased_het_found) {
            reterr = SpgwAppendBiallelicGenovecHphase(write_genovec, write_phasepresent, write_phaseinfo, &spgw);
          } else {
            reterr = SpgwAppendBiallelicGenovec(write_genovec, &spgw);
          }
        } else if (phased_het_found) {
          reterr = SpgwAppendMultiallelicGenovecHphase(write_genovec, write_patch_01_set, write_patch_01_vals, write_patch_10_set, write_patch_10_vals, write_phasepresent, write_phaseinfo, write_allele_ct, patch_01_ct, patch_10_ct, &spgw);
        } else {
          reterr = SpgwAppendMultiallelicSparse(write_genovec, write_patch_01_set, write_patch_01_vals, write_patch_10_set, write_patch_10_vals, write_allele_ct, patch_01_ct, patch_10_ct, &spgw);
        }
        if (unlikely(reterr)) {
          if (reterr == kPglRetMalformedInput) {
            // The multiallelic dosage writer rejected the record.
            logputs("\n");
            logerrprintfww("Error: Internal error: variant-join generated an invalid record for (0-based) output variant #%u.  Please report this to the developers.\n", write_variant_idx);
            reterr = kPglRetInternalError;
          }
          goto MakePgenJoin_ret_1;
        }
      }
    }
    assert(write_variant_idx == write_variant_ct);
    reterr = SpgwFinish(&spgw);
    if (unlikely(reterr)) {
      goto MakePgenJoin_ret_1;
    }
    if (pct > 10) {
      putc_unlocked('\b', stdout);
    }
    fputs("\b\b", stdout);
    logputs("done.\n");
    if (conflict_ct) {
      logerrprintfww("Warning: %" PRIuPTR " genotype call%s set to missing during variant-join, since the variants being joined had conflicting calls for the sample.\n", conflict_ct, (conflict_ct == 1)? " was" : "s were");
    }
    if (dosage_conflict_ct) {
      logerrprintfww("Warning: %" PRIuPTR " genotype%s (hardcall and dosage) set to missing during variant-join, since the joined ALT allele dosages added up to more than 2 (or more than 1 on a haplotype) by over 1%%.\n", dosage_conflict_ct, (dosage_conflict_ct == 1)? " was" : "s were");
    }
    if (inconsistent_hardcall_ct) {
      logerrprintfww("Warning: %" PRIuPTR " hardcall%s set to missing during variant-join, since %s inconsistent with the joined dosage%s.\n", inconsistent_hardcall_ct, (inconsistent_hardcall_ct == 1)? " was" : "s were", (inconsistent_hardcall_ct == 1)? "it was" : "they were", (inconsistent_hardcall_ct == 1)? "" : "s");
    }
  }
  while (0) {
  MakePgenJoin_ret_NOMEM:
    reterr = kPglRetNomem;
    break;
  }
 MakePgenJoin_ret_1:
  CleanupSpgw(&spgw, &reterr);
  BigstackReset(bigstack_mark);
  return reterr;
}

PglErr MakePlink2NoVsort(const uintptr_t* sample_include, const PedigreeIdInfo* piip, const uintptr_t* founder_info, const uintptr_t* sex_nm, const uintptr_t* sex_male, const PhenoCol* pheno_cols, const char* pheno_names, const uint32_t* new_sample_idx_to_old, const uintptr_t* variant_include, const ChrInfo* cip, const uint32_t* variant_bps, const char* const* variant_ids, const uintptr_t* allele_idx_offsets, const char* const* allele_storage, const AlleleCode* allele_permute, const double* allele_freqs, const uintptr_t* pvar_qual_present, const float* pvar_quals, const uintptr_t* pvar_filter_present, const uintptr_t* pvar_filter_npass, const char* const* pvar_filter_storage, const char* pvar_info_reload, const double* variant_cms, const char* varid_template_str, const char* varid_multi_template_str, const char* varid_multi_nonsnp_template_str, const char* missing_varid_match, const char* output_missing_pheno, const char* legacy_output_missing_pheno, const uint32_t* contig_lens, const char* writer_ver, const char* zero_cluster_fname, const char* zero_cluster_phenoname, const FlipInfo* flip_info_ptr, const InfoFromCols* ifcp, uintptr_t xheader_blen, InfoFlags info_flags, uint32_t raw_sample_ct, uint32_t sample_ct, uint32_t male_ct, uint32_t nosex_ct, uint32_t pheno_ct, uintptr_t max_pheno_name_blen, uint32_t raw_variant_ct, uint32_t variant_ct, uint32_t max_allele_ct, uint32_t max_variant_id_slen, uint32_t max_allele_slen, uint32_t max_filter_slen, uint32_t info_reload_slen, char output_missing_geno_char, uint32_t max_thread_ct, uint32_t hard_call_thresh, uint32_t dosage_erase_thresh, uint32_t new_variant_id_max_allele_slen, MiscFlags misc_flags, MakePlink2Flags make_plink2_flags, PvarPsamFlags pvar_psam_flags, MergeQualMode merge_qual_mode, MergeFilterMode merge_filter_mode, MergeInfoCmMode merge_info_mode, MergeInfoCmMode merge_cm_mode, uint32_t mendel_duos, uintptr_t pgr_alloc_cacheline_ct, char* xheader, PgenFileInfo* pgfip, PgenReader* simple_pgrp, char* outname, char* outname_end) {
  unsigned char* bigstack_mark = g_bigstack_base;
  unsigned char* bigstack_end_mark = g_bigstack_end;
  FILE* outfile = nullptr;
  PglErr reterr = kPglRetSuccess;
  ThreadGroup tg;
  PreinitThreads(&tg);
  MTPgenWriter* mpgwp = nullptr;
  PgenExtensionLl ext_slot; // shouldn't have shorter lifetime than mpgwp
  MakePgenCtx ctx;
  {
    if (make_plink2_flags & kfMakeFam) {
      snprintf(outname_end, kMaxOutfnameExtBlen, ".fam");
      logprintfww5("Writing %s ... ", outname);
      fflush(stdout);
      reterr = WriteFam(outname, sample_include, piip, sex_nm, sex_male, pheno_cols, new_sample_idx_to_old, legacy_output_missing_pheno, sample_ct, pheno_ct, '\t');
      if (unlikely(reterr)) {
        goto MakePlink2NoVsort_ret_1;
      }
      logputs("done.\n");
    }
    if (make_plink2_flags & kfMakePsam) {
      snprintf(outname_end, kMaxOutfnameExtBlen, ".psam");
      logprintfww5("Writing %s ... ", outname);
      fflush(stdout);
      reterr = WritePsam(outname, sample_include, &(piip->sii), &(piip->parental_id_info), sex_nm, sex_male, pheno_cols, pheno_names, new_sample_idx_to_old, output_missing_pheno, sample_ct, pheno_ct, max_pheno_name_blen, pvar_psam_flags, 0);
      if (unlikely(reterr)) {
        goto MakePlink2NoVsort_ret_1;
      }
      logputs("done.\n");
    }
    const uint32_t input_biallelic = (!allele_idx_offsets);
    // output_biallelic: test write_allele_idx_offsets equality to null
    PgenGlobalFlags read_gflags = pgfip->gflags & (kfPgenGlobalHardcallPhasePresent | kfPgenGlobalDosagePresent | kfPgenGlobalDosagePhasePresent);
    if (!input_biallelic) {
      // Can only skip this when there are actually zero copies of alt2+.
      // Otherwise, even with erase-alt2+, we still need to distinguish alt1
      // from alt2 so we can set calls involving the latter to missing.
      read_gflags |= kfPgenGlobalMultiallelicHardcallFound;
    }
    const uint32_t trim_alts = (make_plink2_flags / kfMakePlink2TrimAlts) & 1;
    const uintptr_t* write_allele_idx_offsets = nullptr;
    uint32_t write_variant_ct = variant_ct;
    uint32_t max_write_allele_ct = max_allele_ct;
    if (make_plink2_flags & kfMakePlink2MJoin) {
      // Enforced by command-line parser.
      assert(!allele_permute);
      unsigned char* bigstack_mark_join = g_bigstack_base;
      reterr = PlanMultiallelicJoin(variant_include, cip, variant_bps, variant_ids, allele_idx_offsets, allele_storage, make_plink2_flags, &write_variant_ct, &write_allele_idx_offsets, &max_write_allele_ct);
      if (unlikely(reterr)) {
        goto MakePlink2NoVsort_ret_1;
      }
      if (write_variant_ct == variant_ct) {
        // Every variant is written unchanged.
        logputs("Note: No variants to join.\n");
        BigstackReset(bigstack_mark_join);
        write_allele_idx_offsets = nullptr;
        max_write_allele_ct = max_allele_ct;
        make_plink2_flags &= ~kfMakePlink2MMask;
      }
    }
    if (make_plink2_flags & kfMakePlink2MMask) {
      if (!(make_plink2_flags & kfMakePlink2MJoin)) {
        // Enforced by command-line parser.
        assert(!allele_permute);
        if (!allele_idx_offsets) {
          // no splitting to do
          logputs("Note: All variants are biallelic; nothing to split.\n");
        } else {
          reterr = PlanMultiallelicSplit(variant_include, allele_idx_offsets, allele_storage, max_allele_ct, make_plink2_flags, &write_variant_ct, &write_allele_idx_offsets);
          if (unlikely(reterr)) {
            goto MakePlink2NoVsort_ret_1;
          }
        }
      }
    } else if (allele_idx_offsets) {
      if ((variant_ct < raw_variant_ct) || trim_alts) {
        uintptr_t* new_allele_idx_offsets;
        if (bigstack_alloc_w(variant_ct + 1, &new_allele_idx_offsets)) {
          goto MakePlink2NoVsort_ret_NOMEM;
        }
        const uintptr_t final_offset = InitWriteAlleleIdxOffsets(variant_include, allele_idx_offsets, trim_alts? allele_permute : nullptr, nullptr, variant_ct, new_allele_idx_offsets);
        if (final_offset != 2 * variant_ct) {
          new_allele_idx_offsets[variant_ct] = final_offset;
          write_allele_idx_offsets = new_allele_idx_offsets;
        } else {
          BigstackReset(new_allele_idx_offsets);
        }
      } else {
        write_allele_idx_offsets = allele_idx_offsets;
      }
    }
    if (make_plink2_flags & kfMakeBim) {
      const uint32_t bim_zst = (make_plink2_flags / kfMakeBimZs) & 1;
      OutnameZstSet(".bim", bim_zst, outname_end);
      logprintfww5("Writing %s ... ", outname);
      fflush(stdout);
      if (unlikely(write_allele_idx_offsets)) {
        logputs("\n");
        logerrprintf("Error: %s cannot contain multiallelic variants.\n", outname);
        goto MakePlink2NoVsort_ret_INCONSISTENT_INPUT;
      }
      if (write_variant_ct == variant_ct) {
        reterr = WriteMapOrBim(outname, variant_include, cip, variant_bps, variant_ids, allele_idx_offsets, allele_storage, allele_permute, variant_cms, variant_ct, max_allele_slen, '\t', output_missing_geno_char, bim_zst, max_thread_ct);
      } else {
        assert(write_variant_ct > variant_ct);
        reterr = WriteBimSplit(outname, variant_include, cip, variant_bps, variant_ids, allele_idx_offsets, allele_storage, variant_cms, varid_template_str, missing_varid_match, variant_ct, max_allele_slen, new_variant_id_max_allele_slen, (make_plink2_flags / kfMakePlink2VaridSemicolon) & 1, (make_plink2_flags / kfMakePlink2VaridDup) & 1, misc_flags, output_missing_geno_char, bim_zst, max_thread_ct);
      }
      if (unlikely(reterr)) {
        goto MakePlink2NoVsort_ret_1;
      }
      logputs("done.\n");
    }
    if (make_plink2_flags & kfMakePvar) {
      uint32_t nonref_flags_storage = 3;
      if (!pgfip->nonref_flags) {
        nonref_flags_storage = (pgfip->gflags & kfPgenGlobalAllNonref)? 2 : 1;
      }
      uint32_t write_info;
      uint32_t write_info_pr;
      if (unlikely(PvarInfoWriteStatus(variant_include, pgfip->nonref_flags, raw_variant_ct, info_flags, nonref_flags_storage, pvar_psam_flags, ifcp != nullptr, &pvar_info_reload, &write_info, &write_info_pr))) {
        logerrputs("Error: Conflicting INFO/PR definitions.  Either fix all REF alleles so that the\n\"provisional reference\" flag is no longer needed, or remove/rename the other\nuse of the INFO/PR key.\n");
        goto MakePlink2NoVsort_ret_INCONSISTENT_INPUT;
      }

      uint32_t info_has_g_key = 0;
      const char* const* info_keys = nullptr;
      uint32_t info_key_ct = 0;
      uint32_t* info_keys_htable = nullptr;
      uint32_t info_keys_htable_size = 0;
      if (pvar_info_reload) {
        reterr = ParseInfoHeader(xheader, xheader_blen, &info_has_g_key, &info_keys, &info_key_ct, &info_keys_htable, &info_keys_htable_size);
        if (reterr) {
          goto MakePlink2NoVsort_ret_1;
        }
        if (info_has_g_key && (allele_permute || (write_variant_ct != variant_ct))) {
          logerrputs("Warning: INFO key(s) with Number=G present; " PROG_NAME_STR " does not try to update the\ncorresponding value(s) when alleles are permuted, or variants are split or\njoined.  You may want to remove or redo these annotations.\n");
        }
      }
      OutnameZstSet(".pvar", pvar_psam_flags & kfPvarZs, outname_end);
      logprintfww5("Writing %s ... ", outname);
      fflush(stdout);
      if (write_variant_ct == variant_ct) {
        reterr = WritePvar(outname, variant_include, cip, variant_bps, variant_ids, allele_idx_offsets, allele_storage, allele_permute, pvar_qual_present, pvar_quals, pvar_filter_present, pvar_filter_npass, pvar_filter_storage, pgfip->nonref_flags, pvar_info_reload, variant_cms, contig_lens, info_keys, info_keys_htable, ifcp, raw_variant_ct, variant_ct, max_allele_ct, max_allele_slen, xheader_blen, info_flags, nonref_flags_storage, max_filter_slen, info_reload_slen, info_keys_htable_size, pvar_psam_flags, output_missing_geno_char, write_info, write_info_pr, max_thread_ct, xheader);
      } else {
        // --info-from-cols is rejected with variant split/join at the command
        // line.
        assert(!ifcp);
        if (write_variant_ct > variant_ct) {
          reterr = WritePvarSplit(outname, variant_include, cip, variant_bps, variant_ids, allele_idx_offsets, allele_storage, pvar_qual_present, pvar_quals, pvar_filter_present, pvar_filter_npass, pvar_filter_storage, pgfip->nonref_flags, pvar_info_reload, variant_cms, contig_lens, varid_template_str, missing_varid_match, info_keys, info_keys_htable, raw_variant_ct, variant_ct, max_allele_ct, max_allele_slen, new_variant_id_max_allele_slen, xheader_blen, info_flags, nonref_flags_storage, max_filter_slen, info_reload_slen, info_key_ct, info_keys_htable_size, misc_flags, make_plink2_flags, pvar_psam_flags, output_missing_geno_char, write_info, write_info_pr, max_thread_ct, xheader);
        } else {
          reterr = WritePvarJoin(outname, variant_include, cip, variant_bps, variant_ids, allele_idx_offsets, allele_storage, allele_freqs, pvar_qual_present, pvar_quals, pvar_filter_present, pvar_filter_npass, pvar_filter_storage, pgfip->nonref_flags, pvar_info_reload, variant_cms, contig_lens, varid_template_str, varid_multi_template_str, varid_multi_nonsnp_template_str, missing_varid_match, info_keys, info_keys_htable, raw_variant_ct, variant_ct, max_allele_slen, new_variant_id_max_allele_slen, xheader_blen, info_flags, nonref_flags_storage, max_filter_slen, info_reload_slen, info_key_ct, info_keys_htable_size, misc_flags, make_plink2_flags, pvar_psam_flags, output_missing_geno_char, merge_qual_mode, merge_filter_mode, merge_info_mode, merge_cm_mode, write_info, write_info_pr, max_thread_ct, xheader);
        }
      }
      if (unlikely(reterr)) {
        goto MakePlink2NoVsort_ret_1;
      }
      logputs("done.\n");
    }
    MakeCommon mc;
    mc.plink2_write_flags = kfPlink2Write0;
    PreinitFamilyInfo(&mc.family_info);
    const uint32_t sample_ctl = BitCtToWordCt(sample_ct);
    const uint32_t is_fixed_width = (make_plink2_flags & kfMakeBed) || ((make_plink2_flags & (kfMakePgen | (kfMakePgenFormatBase * 3))) == (kfMakePgen | kfMakePgenFormatBase));
    if (make_plink2_flags & (kfMakePlink2SetInvalidHaploidMissing | kfMakePlink2SetMeMissing | kfMakePlink2FillMissingWithRef)) {
      const uint32_t sample_ctv = BitCtToVecCt(sample_ct);
      uintptr_t* new_sex_female;
      if (unlikely(bigstack_alloc_w(sample_ctv * kWordsPerVec, &new_sex_female) ||
                   bigstack_alloc_w(sample_ctv * kWordsPerVec, &mc.sex_female_collapsed_interleaved) ||
                   bigstack_alloc_w(sample_ctv * kWordsPerVec, &mc.sex_male_collapsed) ||
                   bigstack_alloc_w(sample_ctv * kWordsPerVec, &mc.sex_male_collapsed_interleaved))) {
        goto MakePlink2NoVsort_ret_NOMEM;
      }
      CopyBitarrSubset(sex_male, sample_include, sample_ct, mc.sex_male_collapsed);
      ZeroTrailingWords(sample_ctl, mc.sex_male_collapsed);

      CopyBitarrSubset(sex_nm, sample_include, sample_ct, new_sex_female);
      BitvecInvmask(mc.sex_male_collapsed, sample_ctl, new_sex_female);
      ZeroTrailingWords(sample_ctl, new_sex_female);
      if (new_sample_idx_to_old && (!is_fixed_width)) {
        // the sex masks are applied after the sample permutation here, so
        // they must be in output order
        ZeroWArr(sample_ctl, mc.sex_male_collapsed);
        ZeroWArr(sample_ctl, new_sex_female);
        for (uint32_t new_sample_idx = 0; new_sample_idx != sample_ct; ++new_sample_idx) {
          const uint32_t old_sample_uidx = new_sample_idx_to_old[new_sample_idx];
          if (IsSet(sex_male, old_sample_uidx)) {
            SetBit(new_sample_idx, mc.sex_male_collapsed);
          } else if (IsSet(sex_nm, old_sample_uidx)) {
            SetBit(new_sample_idx, new_sex_female);
          }
        }
      }
      ctx.sex_female_collapsed = new_sex_female;
      FillInterleavedMaskVec(ctx.sex_female_collapsed, sample_ctv, mc.sex_female_collapsed_interleaved);

      if (make_plink2_flags & (kfMakePlink2SetInvalidHaploidMissing | kfMakePlink2SetMeMissing)) {
        FillInterleavedMaskVec(mc.sex_male_collapsed, sample_ctv, mc.sex_male_collapsed_interleaved);

        if (make_plink2_flags & kfMakePlink2SetInvalidHaploidMissing) {
          mc.plink2_write_flags |= kfPlink2WriteSetInvalidHaploidMissing;
          if (make_plink2_flags & kfMakePlink2SetInvalidHaploidMissingKeepDosage) {
            mc.plink2_write_flags |= kfPlink2WriteSetInvalidHaploidMissingKeepDosage;
          }
        } else {
          assert(make_plink2_flags & kfMakePlink2SetMeMissing);
          mc.plink2_write_flags |= kfPlink2WriteSetMeMissing;
          if (new_sample_idx_to_old) {
            logerrputs("Error: --indiv-sort + --set-me-missing is not implemented yet; split this\nacross two runs for now.\n");
            reterr = kPglRetNotYetSupported;
            goto MakePlink2NoVsort_ret_1;
          }
          reterr = GetTriosAndFamilies(sample_include, piip, founder_info, sex_nm, sex_male, raw_sample_ct, mendel_duos? kfTrioDuos : kfTrio0, &sample_ct, nullptr, &mc.family_info);
          if (unlikely(reterr)) {
            goto MakePlink2NoVsort_ret_1;
          }
        }
      } else {
        BigstackReset(mc.sex_male_collapsed);
        mc.sex_male_collapsed = nullptr;
        mc.sex_male_collapsed_interleaved = nullptr;
      }
    } else {
      // defensive
      mc.sex_male_collapsed = nullptr;
      mc.sex_male_collapsed_interleaved = nullptr;
      ctx.sex_female_collapsed = nullptr;
      mc.sex_female_collapsed_interleaved = nullptr;
    }
    mc.write_allele_permute = allele_permute;
    if (allele_permute && ((variant_ct < raw_variant_ct) || trim_alts)) {
      // might want inner loop to map variant uidx -> idx instead
      const uintptr_t write_total_allele_ct = write_allele_idx_offsets? write_allele_idx_offsets[write_variant_ct] : (2 * write_variant_ct);
      AlleleCode* write_allele_permute;
      if (bigstack_alloc_ac(write_total_allele_ct, &write_allele_permute)) {
        goto MakePlink2NoVsort_ret_NOMEM;
      }
      FillAllelePermuteSubset(allele_permute, variant_include, allele_idx_offsets, write_allele_idx_offsets, nullptr, variant_ct, write_allele_permute);
      mc.write_allele_permute = write_allele_permute;
    }
    if (make_plink2_flags & kfMakePlink2SetMixedMtMissing) {
      mc.plink2_write_flags |= kfPlink2WriteSetMixedMtMissing;
      if (make_plink2_flags & kfMakePlink2SetMixedMtMissingKeepDosage) {
        mc.plink2_write_flags |= kfPlink2WriteSetMixedMtMissingKeepDosage;
      }
    }
    if (flip_info_ptr->subset_fname) {
      // ugh, sample-permute happens before --flip-subset/--zero-cluster in
      // regular .pgen case, but after in fixed-width case
      reterr = FlipSubsetInit(sample_include, is_fixed_width? nullptr : new_sample_idx_to_old, &(piip->sii), variant_include, nullptr, variant_ids, allele_permute, allele_idx_offsets, write_allele_idx_offsets, allele_storage, flip_info_ptr, raw_sample_ct, sample_ct, raw_variant_ct, variant_ct, max_variant_id_slen, max_thread_ct, &mc.flip_subset_samples_interleaved, &mc.flip_subset_samples, &mc.flip_subset_variants, &mc.flip_subset_permute);
      if (unlikely(reterr)) {
        goto MakePlink2NoVsort_ret_1;
      }
    } else {
      mc.flip_subset_samples = nullptr;
      mc.flip_subset_samples_interleaved = nullptr;
      mc.flip_subset_variants = nullptr;
      mc.flip_subset_permute = nullptr;
    }
    if (make_plink2_flags & kfMakePlink2FillMissingWithRef) {
      mc.plink2_write_flags |= kfPlink2WriteFillMissingWithRef;
    }
    mc.cip = cip;
    mc.raw_sample_ct = raw_sample_ct;
    mc.sample_ct = sample_ct;
    mc.male_ct = male_ct;
    mc.female_ct = sample_ct - male_ct - nosex_ct;
    if (zero_cluster_fname) {
      reterr = ZeroClusterInit(sample_include, is_fixed_width? nullptr : new_sample_idx_to_old, pheno_cols, pheno_names, variant_include, nullptr, variant_ids, zero_cluster_fname, zero_cluster_phenoname, raw_sample_ct, sample_ct, pheno_ct, max_pheno_name_blen, raw_variant_ct, variant_ct, max_variant_id_slen, max_thread_ct, &mc.zero_cluster_entries, &mc.zero_cluster_interleaved_masks, &mc.zero_cluster_bitmasks, &mc.zero_cluster_entry_ct);
      if (unlikely(reterr)) {
        goto MakePlink2NoVsort_ret_1;
      }
    } else {
      mc.zero_cluster_entries = nullptr;
      mc.zero_cluster_interleaved_masks = nullptr;
      mc.zero_cluster_bitmasks = nullptr;
      mc.zero_cluster_entry_ct = 0;
    }
    unsigned char* bigstack_mark2 = g_bigstack_base;
    const uint32_t make_pgen = make_plink2_flags & kfMakePgen;
    // todo: prohibit .pgen + .bim write when data is multiallelic without
    //   either multiallelic split or erase-alt2+ specified
    //   (--make-bed = automatic erase-alt2+?)
    if (is_fixed_width) {
      reterr = MakeBedlikeMain(sample_include, new_sample_idx_to_old, variant_include, raw_variant_ct, variant_ct, max_thread_ct, hard_call_thresh, make_plink2_flags, pgr_alloc_cacheline_ct, pgfip, &mc, outname, outname_end);
    } else if (make_pgen) {
      assert(variant_ct);
      assert(sample_ct);
      if (make_plink2_flags & (kfMakePlink2MSplitBase * 7)) {
        // don't duplicate complicated multiallelic split/merge/trim-alts logic
        // here for now.
        goto MakePlink2NoVsort_fallback;
      }
      ctx.write_allele_idx_offsets = write_allele_idx_offsets;
      if (variant_ct == raw_variant_ct) {
        ctx.write_chr_fo_vidx_start = cip->chr_fo_vidx_start;
      } else {
        if (AllocAndFillSubsetChrFoVidxStart(variant_include, cip, &ctx.write_chr_fo_vidx_start)) {
          goto MakePlink2NoVsort_fallback;
        }
      }
      if (make_plink2_flags & kfMakePgenErasePhase) {
        read_gflags &= ~(kfPgenGlobalHardcallPhasePresent | kfPgenGlobalDosagePhasePresent);
      }
      const uint32_t fill_missing_from_dosage = (make_plink2_flags & kfMakePgenFillMissingFromDosage) && (read_gflags & kfPgenGlobalDosagePresent);
      if (fill_missing_from_dosage) {
        mc.plink2_write_flags |= kfPlink2WriteFillMissingFromDosage;
      }
      if (make_plink2_flags & kfMakePgenEraseDosage) {
        if ((hard_call_thresh == UINT32_MAX) && (!fill_missing_from_dosage)) {
          read_gflags &= ~(kfPgenGlobalDosagePresent | kfPgenGlobalDosagePhasePresent);
        } else {
          // erase-dosage + --hard-call-threshold currently requires dosages to
          // be read, and only thrown away at the last minute
          // (alternatively, we could build --hard-call-threshold directly into
          // pgr_read_raw?)
          mc.plink2_write_flags |= kfPlink2WriteLateDosageErase;
        }
      }
      if (read_gflags && (variant_ct < raw_variant_ct)) {
        // did we e.g. filter out all the phased variants?
        // do not check for multiallelic-hc here for now
        // (write_allele_idx_offsets check above serves the same purpose)
        read_gflags &= kfPgenGlobalMultiallelicHardcallFound | GflagsVfilter(variant_include, pgfip->vrtypes, raw_variant_ct, pgfip->gflags);
      }
      // could check if all the phased samples were also filtered out, but
      // that's already caught by running --make-pgen twice, so not a big deal

      const uint32_t read_dosage_present = (read_gflags / kfPgenGlobalDosagePresent) & 1;
      mc.hard_call_halfdist = ((hard_call_thresh == UINT32_MAX) || (!read_dosage_present))? 0 : (kDosage4th - hard_call_thresh);
      ctx.dosage_erase_halfdist = kDosage4th - dosage_erase_thresh;
      const uint32_t read_phase_present = !!(read_gflags & (kfPgenGlobalHardcallPhasePresent | kfPgenGlobalDosagePhasePresent));
      const uint32_t read_dphase_present = (read_gflags / kfPgenGlobalDosagePhasePresent) & 1;
      PgenGlobalFlags write_gflags = read_gflags;
      uint32_t read_or_write_phase_present = read_phase_present;
      uint32_t read_or_write_dphase_present = read_dphase_present;
      if ((mc.hard_call_halfdist || fill_missing_from_dosage) && (read_phase_present || read_or_write_dphase_present)) {
        read_or_write_phase_present = 1;
        read_or_write_dphase_present = 1;
        write_gflags |= kfPgenGlobalHardcallPhasePresent | kfPgenGlobalDosagePhasePresent;
      } else if (dosage_erase_thresh && read_dosage_present) {
        read_or_write_phase_present = 1;
      }
      uint32_t read_or_write_dosage_present = read_dosage_present;
      if (mc.plink2_write_flags & kfPlink2WriteLateDosageErase) {
        write_gflags &= ~(kfPgenGlobalDosagePresent | kfPgenGlobalDosagePhasePresent);
      } else if (mc.plink2_write_flags & (kfPlink2WriteSetInvalidHaploidMissingKeepDosage | kfPlink2WriteSetMixedMtMissingKeepDosage)) {
        read_or_write_dosage_present = 1;
        write_gflags |= kfPgenGlobalDosagePresent;
      }
      uint32_t max_md_allele_ct;
      uintptr_t max_md_variant_raw_word_ct;
      uint64_t max_md_vblock_raw_word_ct;
      reterr = PrepareMakePgenMultidosage(variant_include, nullptr, allele_idx_offsets, write_allele_idx_offsets, pgfip->vrtypes, raw_sample_ct, variant_ct, write_variant_ct, &mc, &read_gflags, &write_gflags, &max_md_allele_ct, &max_md_variant_raw_word_ct, &max_md_vblock_raw_word_ct);
      if (unlikely(reterr)) {
        goto MakePlink2NoVsort_ret_1;
      }
      write_gflags &= ~kfPgenGlobalMultiallelicHardcallFound;
      // With 3+ threads, MakePgenRobust() is faster (often 2-3x) unless the
      // output is hardcall-only, there are enough variants for at least 3
      // vblock threads, and the samples aren't reordered.  (Phase/dosage
      // tracks are pre-encoded in parallel there, and the writer's
      // per-thread buffers limit the thread count here; with fewer vblocks,
      // so do they.)  The output is the same either way.
      // (MakePgenRobust() doesn't support trim-alts yet.)
      if ((max_thread_ct > 2) && (!trim_alts) && ((write_gflags & (kfPgenGlobalHardcallPhasePresent | kfPgenGlobalDosagePresent | kfPgenGlobalDosagePhasePresent)) || (variant_ct < 3 * kPglVblockSize) || new_sample_idx_to_old)) {
        goto MakePlink2NoVsort_fallback;
      }
      uintptr_t alloc_base_cacheline_ct;
      uint64_t mpgw_per_thread_cacheline_ct;
      uint32_t vrec_len_byte_ct;
      uint64_t vblock_cacheline_ct;
      // may want to have a load_sample_ct which is raw_sample_ct when e.g.
      // sample_ct > 0.1 * raw_sample_ct, and sample_ct otherwise.
      MpgwInitPhase1(write_allele_idx_offsets, variant_ct, sample_ct, write_gflags, &alloc_base_cacheline_ct, &mpgw_per_thread_cacheline_ct, &vrec_len_byte_ct, &vblock_cacheline_ct);

      // bugfix: each variant currently needs to be vector-aligned
      // bugfix?: need to use raw_sample_ct here, not sample_ct
      const uint32_t raw_sample_ctv2 = NypCtToVecCt(raw_sample_ct);
      const uint32_t max_vblock_size = MINV(kPglVblockSize, variant_ct);
      uint64_t load_vblock_cacheline_ct = VecCtToCachelineCtU64(S_CAST(uint64_t, raw_sample_ctv2) * max_vblock_size);

      if (read_gflags & kfPgenGlobalMultiallelicHardcallFound) {
        // raw multiallelic hardcall track has three parts:
        // 1. two words with rare01_ct and rare10_ct.
        // 2. (vector-aligned) patch_01_set and patch_01_vals.
        // 3. (vector-aligned) patch_10_set and patch_10_vals.
        const uintptr_t mhcraw_word_ct = RoundUpPow2(2, kWordsPerVec) + GetMhcWordCt(raw_sample_ct);
        load_vblock_cacheline_ct += WordCtToCachelineCtU64(S_CAST(uint64_t, mhcraw_word_ct) * max_vblock_size);
      }
      if (read_phase_present) {
        // could make this bound tighter when lots of unphased variants are
        // mixed in among the phased variants, but this isn't nearly as
        // important as the analogous multiallelic optimization

        // phaseraw has three parts:
        // 1. het_ct as uint32_t, and explicit_phasepresent_ct as uint32_t.
        // 2. vec-aligned bitarray of up to (raw_sample_ct + 1) bits.  first
        //    bit is set iff phasepresent is explicitly stored at all (if not,
        //    all hets are assumed to be phased), if yes the remaining bits
        //    store packed phasepresent values for all hets, if no the
        //    remaining bits store packed phaseinfo values for all hets.
        // 3. word-aligned bitarray of up to raw_sample_ct bits, storing
        //    phaseinfo values.  (end of this array is vec-aligned.)
        const uintptr_t phaseraw_word_ct = (8 / kBytesPerWord) + kWordsPerVec + RoundDownPow2(raw_sample_ct / kBitsPerWordD2, kWordsPerVec);
        load_vblock_cacheline_ct += WordCtToCachelineCtU64(S_CAST(uint64_t, phaseraw_word_ct) * max_vblock_size);
      }
      if (read_dosage_present) {
        // biallelic dosageraw has two parts:
        // 1. vec-aligned bitarray of up to raw_sample_ct bits, storing which
        //    samples have dosages.
        // 2. word-aligned array of uint16s with 0..32768 fixed-point dosages.
        // dphaseraw has the same structure, with the uint16s replaced with an
        // int16 array of (left - right) values.
        const uintptr_t dosageraw_word_ct = kWordsPerVec * (BitCtToVecCt(raw_sample_ct) + DivUp(raw_sample_ct, kBytesPerVec / sizeof(Dosage)));
        load_vblock_cacheline_ct += WordCtToCachelineCtU64(dosageraw_word_ct * S_CAST(uint64_t, max_vblock_size)) * (1 + read_dphase_present);
        // rare-alt lists of multiallelic dosage records
        load_vblock_cacheline_ct += WordCtToCachelineCtU64(max_md_vblock_raw_word_ct);
      }

#ifndef __LP64__
      if ((mpgw_per_thread_cacheline_ct > (0x7fffffff / kCacheline)) || (load_vblock_cacheline_ct > (0x7fffffff / kCacheline))) {
        goto MakePlink2NoVsort_fallback;
      }
#endif
      uint32_t calc_thread_ct = DivUp(variant_ct, kPglVblockSize);
      if (calc_thread_ct >= max_thread_ct) {
        calc_thread_ct = (max_thread_ct > 2)? (max_thread_ct - 1) : max_thread_ct;
      }
      const uint32_t subsetting_required = (sample_ct != raw_sample_ct);
      if (!new_sample_idx_to_old) {
        // hphase doesn't seem to affect read:write ratio much
#ifdef USE_AVX2
        const uint32_t max_calc_thread_ct = 3;
#else
        const uint32_t max_calc_thread_ct = 3 + subsetting_required;
#endif
        if (calc_thread_ct > max_calc_thread_ct) {
          calc_thread_ct = max_calc_thread_ct;
        }
      }
      // this is frequently I/O-bound even when resorting, but I'll postpone
      // tuning thread count there
      const uint32_t set_me_missing = (make_plink2_flags / kfMakePlink2SetMeMissing) & 1;
      const uint32_t wide_codes_needed = (!input_biallelic) && (set_me_missing || allele_permute || mc.flip_subset_samples_interleaved);
      uint32_t write_mhc_needed = wide_codes_needed;
      mpgwp = S_CAST(MTPgenWriter*, bigstack_alloc((calc_thread_ct + DivUp(sizeof(MTPgenWriter), kBytesPerWord)) * sizeof(intptr_t)));
      if (!mpgwp) {
        goto MakePlink2NoVsort_fallback;
      }
      PreinitMpgw(mpgwp);
      if (bigstack_alloc_wp(calc_thread_ct, &(ctx.loadbuf_thread_starts[0])) ||
          bigstack_alloc_wp(calc_thread_ct, &(ctx.loadbuf_thread_starts[1]))) {
        goto MakePlink2NoVsort_fallback;
      }
      uint32_t nonref_flags_storage = 3;
      uintptr_t* nonref_flags_write = pgfip->nonref_flags;
      if (!nonref_flags_write) {
        nonref_flags_storage = (pgfip->gflags & kfPgenGlobalAllNonref)? 2 : 1;
      } else if (variant_ct < raw_variant_ct) {
        const uint32_t write_variant_ctl = BitCtToWordCt(write_variant_ct);
        uintptr_t* old_nonref_flags = nonref_flags_write;
        if (bigstack_alloc_w(write_variant_ctl, &nonref_flags_write)) {
          goto MakePlink2NoVsort_fallback;
        }
        assert(variant_ct == write_variant_ct);
        CopyBitarrSubset(old_nonref_flags, variant_include, variant_ct, nonref_flags_write);
        if (nonref_flags_write[0] & 1) {
          if (AllBitsAreOne(nonref_flags_write, write_variant_ct)) {
            BigstackReset(nonref_flags_write);
            nonref_flags_write = nullptr;
            nonref_flags_storage = 2;
          }
        } else if (AllWordsAreZero(nonref_flags_write, write_variant_ctl)) {
          BigstackReset(nonref_flags_write);
          nonref_flags_write = nullptr;
          nonref_flags_storage = 1;
        }
      } else {
        if (nonref_flags_write[0] & 1) {
          if (AllBitsAreOne(nonref_flags_write, raw_variant_ct)) {
            nonref_flags_write = nullptr;
            nonref_flags_storage = 2;
          }
        } else if (AllWordsAreZero(nonref_flags_write, BitCtToWordCt(raw_variant_ct))) {
          nonref_flags_write = nullptr;
          nonref_flags_storage = 1;
        }
      }
      ctx.pwcs = &(mpgwp->pwcs[0]);
      ctx.thread_write_genovecs = nullptr;
      ctx.thread_write_mhc = nullptr;

      // Each worker thread handles with 64k loaded variants at a time, while
      // the I/O thread loads the next (64k * thread_ct).
      uintptr_t other_per_thread_cacheline_ct = 2 * load_vblock_cacheline_ct;

      ctx.old_sample_uidx_to_new = nullptr;
      ctx.sample_include_interleaved_vec = nullptr;

      if (new_sample_idx_to_old || subsetting_required) {
        if (bigstack_alloc_wp(calc_thread_ct, &ctx.thread_write_genovecs)) {
          goto MakePlink2NoVsort_fallback;
        }
        if (new_sample_idx_to_old) {
          if (unlikely(bigstack_alloc_u32(raw_sample_ct, &ctx.old_sample_uidx_to_new))) {
            goto MakePlink2NoVsort_fallback;
          }
          if (subsetting_required) {
            const uint32_t raw_sample_ctv = BitCtToVecCt(raw_sample_ct);
            if (unlikely(bigstack_alloc_w(raw_sample_ctv * kWordsPerVec, &ctx.sample_include_interleaved_vec))) {
              goto MakePlink2NoVsort_fallback;
            }
            FillInterleavedMaskVec(sample_include, raw_sample_ctv, ctx.sample_include_interleaved_vec);
          }
          for (uint32_t new_sample_idx = 0; new_sample_idx != sample_ct; ++new_sample_idx) {
            ctx.old_sample_uidx_to_new[new_sample_idx_to_old[new_sample_idx]] = new_sample_idx;
          }
        }
        // ctx.thread_write_genovecs
        other_per_thread_cacheline_ct += NypCtToCachelineCt(sample_ct);

        if (!input_biallelic) {
          write_mhc_needed = 1;
        }
      }
      ctx.thread_erase_maps = nullptr;
      ctx.thread_genovec_bufs = nullptr;
      ctx.thread_mendel_error_cts = nullptr;
      const uint32_t erase_maps_needed = set_me_missing || mc.zero_cluster_entry_ct;
      if (erase_maps_needed) {
        if (bigstack_alloc_wp(calc_thread_ct, &ctx.thread_erase_maps)) {
          goto MakePlink2NoVsort_fallback;
        }
        other_per_thread_cacheline_ct += BitCtToCachelineCt(sample_ct);
        if (set_me_missing) {
          if (bigstack_alloc_u64(calc_thread_ct, &ctx.thread_mendel_error_cts) ||
              bigstack_alloc_wp(calc_thread_ct, &ctx.thread_genovec_bufs)) {
            goto MakePlink2NoVsort_fallback;
          }
          other_per_thread_cacheline_ct += NypCtToCachelineCt(sample_ct + mc.family_info.duo_exists);
        }
      }
      ctx.thread_ac_remap = nullptr;
      ctx.thread_wide_codes = nullptr;
      ctx.thread_ac_flipped = nullptr;
      uintptr_t write_mhcraw_cacheline_ct = 0;
      uintptr_t write_ac_remap_cacheline_ct = 0;
      uintptr_t write_wide_codes_cacheline_ct = 0;
      uintptr_t write_ac_flipped_cacheline_ct = 0;
      if (write_mhc_needed) {
        if (bigstack_alloc_wp(calc_thread_ct, &ctx.thread_write_mhc)) {
          goto MakePlink2NoVsort_fallback;
        }
        const uintptr_t mhcwrite_word_ct = GetMhcWordCt(sample_ct);
        write_mhcraw_cacheline_ct = DivUp(mhcwrite_word_ct, kWordsPerCacheline);
        other_per_thread_cacheline_ct += write_mhcraw_cacheline_ct;
        if (wide_codes_needed) {
          if (bigstack_alloc_acp(calc_thread_ct, &ctx.thread_wide_codes)) {
            goto MakePlink2NoVsort_fallback;
          }
          write_wide_codes_cacheline_ct = DivUp(sample_ct + mc.family_info.duo_exists, kCacheline / (2 * sizeof(AlleleCode)));
          other_per_thread_cacheline_ct += write_wide_codes_cacheline_ct;
          if (allele_permute) {
            if (bigstack_alloc_acp(calc_thread_ct, &ctx.thread_ac_remap) ||
                bigstack_alloc_wp(calc_thread_ct, &ctx.thread_ac_flipped)) {
              goto MakePlink2NoVsort_fallback;
            }
            write_ac_remap_cacheline_ct = DivUp(max_allele_ct, kCacheline / sizeof(AlleleCode));
            write_ac_flipped_cacheline_ct = BitCtToCachelineCt(sample_ct);
            other_per_thread_cacheline_ct += write_ac_remap_cacheline_ct + write_ac_flipped_cacheline_ct;
          }
        }
      }
      ctx.thread_write_phasepresents = nullptr;
      ctx.thread_all_hets = nullptr;
      ctx.thread_write_dosagepresents = nullptr;
      ctx.thread_write_dphasepresents = nullptr;
      if (read_or_write_phase_present || read_or_write_dosage_present) {
        if (read_or_write_phase_present) {
          if (bigstack_alloc_wp(calc_thread_ct, &ctx.thread_write_phasepresents) ||
              bigstack_alloc_wp(calc_thread_ct, &ctx.thread_write_phaseinfos)) {
            goto MakePlink2NoVsort_fallback;
          }
          if (read_phase_present) {
            if (bigstack_alloc_wp(calc_thread_ct, &ctx.thread_all_hets)) {
              goto MakePlink2NoVsort_fallback;
            }
            other_per_thread_cacheline_ct += BitCtToCachelineCt(raw_sample_ct);
          }
          // phasepresent, phaseinfo
          other_per_thread_cacheline_ct += 2 * BitCtToCachelineCt(sample_ct);
        }
        if (read_or_write_dosage_present) {
          if (bigstack_alloc_wp(calc_thread_ct, &ctx.thread_write_dosagepresents) ||
              bigstack_alloc_dosagep(calc_thread_ct, &ctx.thread_write_dosagevals)) {
            goto MakePlink2NoVsort_fallback;
          }
          if (read_or_write_dphase_present) {
            if (bigstack_alloc_wp(calc_thread_ct, &ctx.thread_write_dphasepresents) ||
                bigstack_alloc_dphasep(calc_thread_ct, &ctx.thread_write_dphasedeltas)) {
              goto MakePlink2NoVsort_fallback;
            }
          }
          // dosage_present, dphase_present
          other_per_thread_cacheline_ct += BitCtToCachelineCt(sample_ct) * (1 + read_or_write_dphase_present);

          // dosage_main, dphase_delta
          other_per_thread_cacheline_ct += DivUp(sample_ct, (kCacheline / sizeof(Dosage))) * (1 + 2 * read_or_write_dphase_present);
        }
      }
      ctx.thread_md_bufs = nullptr;
      if (max_md_allele_ct) {
        if (BIGSTACK_ALLOC_X(MakeMultidosageBufs, calc_thread_ct, &ctx.thread_md_bufs)) {
          goto MakePlink2NoVsort_fallback;
        }
        other_per_thread_cacheline_ct += MakeMultidosageBufsCachelineCt(sample_ct, max_md_allele_ct, read_or_write_dphase_present);
      }
      if (read_or_write_phase_present || read_dosage_present || (read_gflags & kfPgenGlobalMultiallelicHardcallFound)) {
        // ctx.loaded_vrtypes
        other_per_thread_cacheline_ct += 2 * (kPglVblockSize / kCacheline);
      }
      if (trim_alts && allele_idx_offsets) {
        // ctx.loaded_allele_cts
        other_per_thread_cacheline_ct += 2 * sizeof(AlleleCode) * (kPglVblockSize / kCacheline);
      }
      const uintptr_t cachelines_avail = bigstack_left() / kCacheline;
      if (cachelines_avail < alloc_base_cacheline_ct + (mpgw_per_thread_cacheline_ct + other_per_thread_cacheline_ct) * calc_thread_ct) {
        if (cachelines_avail < alloc_base_cacheline_ct + mpgw_per_thread_cacheline_ct + other_per_thread_cacheline_ct) {
          goto MakePlink2NoVsort_fallback;
        }
        calc_thread_ct = (cachelines_avail - alloc_base_cacheline_ct) / (mpgw_per_thread_cacheline_ct + other_per_thread_cacheline_ct);
      }
      unsigned char* cur_alloc_end_expected = &(g_bigstack_base[kCacheline * (alloc_base_cacheline_ct + calc_thread_ct * (mpgw_per_thread_cacheline_ct + other_per_thread_cacheline_ct))]);
      uintptr_t* main_loadbufs[2];
      main_loadbufs[0] = S_CAST(uintptr_t*, bigstack_alloc_raw(load_vblock_cacheline_ct * calc_thread_ct * kCacheline));
      main_loadbufs[1] = S_CAST(uintptr_t*, bigstack_alloc_raw(load_vblock_cacheline_ct * calc_thread_ct * kCacheline));
      ctx.loaded_vrtypes[0] = nullptr;
      ctx.loaded_vrtypes[1] = nullptr;
      ctx.loaded_allele_cts[0] = nullptr;
      ctx.loaded_allele_cts[1] = nullptr;
      if (read_or_write_phase_present || read_dosage_present || (read_gflags & kfPgenGlobalMultiallelicHardcallFound)) {
        ctx.loaded_vrtypes[0] = S_CAST(unsigned char*, bigstack_alloc_raw(kPglVblockSize * calc_thread_ct));
        ctx.loaded_vrtypes[1] = S_CAST(unsigned char*, bigstack_alloc_raw(kPglVblockSize * calc_thread_ct));
      }
      if (trim_alts && allele_idx_offsets) {
        ctx.loaded_allele_cts[0] = S_CAST(AlleleCode*, bigstack_alloc_raw(kPglVblockSize * sizeof(AlleleCode) * calc_thread_ct));
        ctx.loaded_allele_cts[1] = S_CAST(AlleleCode*, bigstack_alloc_raw(kPglVblockSize * sizeof(AlleleCode) * calc_thread_ct));
      }
      if (read_or_write_phase_present || read_or_write_dosage_present) {
        const uint32_t bitvec_writebuf_byte_ct = BitCtToCachelineCt(sample_ct) * kCacheline;
        const uintptr_t dosagevals_writebuf_byte_ct = DivUp(sample_ct, (kCacheline / 2)) * kCacheline;
        for (uint32_t tidx = 0; tidx != calc_thread_ct; ++tidx) {
          if (read_or_write_phase_present) {
            ctx.thread_write_phasepresents[tidx] = S_CAST(uintptr_t*, bigstack_alloc_raw(bitvec_writebuf_byte_ct));
            ctx.thread_write_phaseinfos[tidx] = S_CAST(uintptr_t*, bigstack_alloc_raw(bitvec_writebuf_byte_ct));

            if (read_phase_present) {
              ctx.thread_all_hets[tidx] = S_CAST(uintptr_t*, bigstack_alloc_raw(BitCtToCachelineCt(raw_sample_ct) * kCacheline));
            }
          }
          if (read_or_write_dosage_present) {
            ctx.thread_write_dosagepresents[tidx] = S_CAST(uintptr_t*, bigstack_alloc_raw(bitvec_writebuf_byte_ct));
            ctx.thread_write_dosagevals[tidx] = S_CAST(Dosage*, bigstack_alloc_raw(dosagevals_writebuf_byte_ct));
            if (read_or_write_dphase_present) {
              ctx.thread_write_dphasepresents[tidx] = S_CAST(uintptr_t*, bigstack_alloc_raw(bitvec_writebuf_byte_ct));
              ctx.thread_write_dphasedeltas[tidx] = S_CAST(SDosage*, bigstack_alloc_raw(2 * dosagevals_writebuf_byte_ct));
            }
          }
        }
      }
      if (new_sample_idx_to_old || subsetting_required) {
        const uintptr_t writebuf_byte_ct = RoundUpPow2(NypCtToByteCt(sample_ct), kCacheline);
        for (uint32_t tidx = 0; tidx != calc_thread_ct; ++tidx) {
          ctx.thread_write_genovecs[tidx] = S_CAST(uintptr_t*, bigstack_alloc_raw(writebuf_byte_ct));
        }
      }
      if (max_md_allele_ct) {
        for (uint32_t tidx = 0; tidx != calc_thread_ct; ++tidx) {
          AllocMakeMultidosageBufs(sample_ct, max_md_allele_ct, read_or_write_dphase_present, &(ctx.thread_md_bufs[tidx]));
        }
      }
      if (erase_maps_needed) {
        const uintptr_t erasemap_byte_ct = BitCtToCachelineCt(sample_ct) * kCacheline;
        const uintptr_t genovec_byte_ct = RoundUpPow2(NypCtToByteCt(sample_ct + mc.family_info.duo_exists), kCacheline);
        for (uint32_t tidx = 0; tidx != calc_thread_ct; ++tidx) {
          ctx.thread_erase_maps[tidx] = S_CAST(uintptr_t*, bigstack_alloc_raw(erasemap_byte_ct));
          if (ctx.thread_genovec_bufs) {
            ctx.thread_genovec_bufs[tidx] = S_CAST(uintptr_t*, bigstack_alloc_raw(genovec_byte_ct));
          }
        }
      }
      if (write_mhc_needed) {
        const uintptr_t ac_remap_byte_ct = write_ac_remap_cacheline_ct * kCacheline;
        const uintptr_t wide_codes_byte_ct = write_wide_codes_cacheline_ct * kCacheline;
        const uintptr_t ac_flipped_byte_ct = write_ac_flipped_cacheline_ct * kCacheline;
        for (uint32_t tidx = 0; tidx != calc_thread_ct; ++tidx) {
          ctx.thread_write_mhc[tidx] = S_CAST(uintptr_t*, bigstack_alloc_raw(write_mhcraw_cacheline_ct * kCacheline));
          if (wide_codes_needed) {
            ctx.thread_wide_codes[tidx] = S_CAST(AlleleCode*, bigstack_alloc_raw(wide_codes_byte_ct));
            if (allele_permute) {
              ctx.thread_ac_remap[tidx] = S_CAST(AlleleCode*, bigstack_alloc_raw(ac_remap_byte_ct));
              ctx.thread_ac_flipped[tidx] = S_CAST(uintptr_t*, bigstack_alloc_raw(ac_flipped_byte_ct));
            }
          }
        }
      }
      snprintf(outname_end, kMaxOutfnameExtBlen, ".pgen");
      logprintfww5("Writing %s ... ", outname);
      fputs("0%", stdout);
      fflush(stdout);
      unsigned char* mpgw_alloc = S_CAST(unsigned char*, bigstack_alloc_raw((alloc_base_cacheline_ct + mpgw_per_thread_cacheline_ct * calc_thread_ct) * kCacheline));
      if (unlikely(g_bigstack_base != cur_alloc_end_expected)) {
        logputs("\n");
        logerrprintf("Error: MakePlink2NoVsort(): memory miscalculation. This is a plink2 bug; if you\nreport the error on GitHub or the plink2-users Google group (make sure to\ninclude the full .log file in your report), we'll try to address it.\n");
        reterr = kPglRetInternalError;
        goto MakePlink2NoVsort_ret_1;
      }
      assert(g_bigstack_base <= g_bigstack_end);
      PgenExtensionLl* header_exts = nullptr;
      if (writer_ver) {
        ext_slot.next = nullptr;
        ext_slot.size = strlen(writer_ver);
        ext_slot.contents = R_CAST(unsigned char*, K_CAST(char*, writer_ver));
        ext_slot.type_idx = 1;
        header_exts = &ext_slot;
      }
      reterr = MpgwInitPhase2Ex(outname, nonref_flags_write, header_exts, nullptr, variant_ct, sample_ct, kPgenWriteBackwardSeek, write_gflags, nonref_flags_storage, vrec_len_byte_ct, vblock_cacheline_ct, calc_thread_ct, mpgw_alloc, mpgwp);
      if (unlikely(reterr)) {
        if (reterr == kPglRetOpenFail) {
          logputs("\n");
          logerrprintfww(kErrprintfFopen, outname, strerror(errno));
        }
        goto MakePlink2NoVsort_ret_1;
      }
      if (unlikely(SetThreadCt(calc_thread_ct, &tg))) {
        goto MakePlink2NoVsort_ret_NOMEM;
      }
      mc.sample_include = subsetting_required? sample_include : nullptr;
      ctx.mcp = &mc;
      ctx.spgwp = nullptr;
      ctx.emitters = nullptr;
      ctx.worker_pgrs = nullptr;
      ctx.worker_split_states = nullptr;
      ctx.split_aidxs[0] = nullptr;
      ctx.split_aidxs[1] = nullptr;
      ctx.seg_size = kPglVblockSize;
      ctx.err_info = (~0LLU) << 32;
      SetThreadFuncAndData(MakePgenThread, &ctx, &tg);

      // Main workflow:
      // 1. Set n=0, load first calc_thread_ct * kPglVblockSize
      //    *post-filtering* variants.
      //    This doesn't play well with blockload when any variants are
      //    filtered out, so we don't use it.  (todo: look into special-casing
      //    variant_ct == raw_variant_ct.)
      //
      // 2. Spawn threads processing batch n
      // 3. Load batch (n+1) unless eof
      // 4. Join threads
      // 5. Flush results for batch n (must happen here since we aren't using
      //    two output buffers.  this may be a mistake, revisit this choice...)
      // 6. Increment n by 1
      // 7. Goto step 2 unless eof
      const uint32_t batch_ct_m1 = (variant_ct - 1) / (kPglVblockSize * calc_thread_ct);
      uint32_t pct = 0;
      uint32_t parity = 0;
      uint32_t read_batch_idx = 0;
      uint32_t cur_batch_size = kPglVblockSize * calc_thread_ct;
      uint32_t next_print_variant_idx = (variant_ct + 99) / 100;
      uintptr_t read_variant_uidx_base = 0;
      uintptr_t cur_bits = variant_include[0];
      PgrClearLdCache(simple_pgrp);
      for (uint32_t write_idx_end = 0; ; ++read_batch_idx, write_idx_end += cur_batch_size) {
        if (read_batch_idx) {
          ctx.cur_block_write_ct = cur_batch_size;
          if (write_idx_end == variant_ct) {
            DeclareLastThreadBlock(&tg);
          }
          if (unlikely(SpawnThreads(&tg))) {
            goto MakePlink2NoVsort_ret_THREAD_CREATE_FAIL;
          }
        }
        if (!IsLastBlock(&tg)) {
          if (read_batch_idx == batch_ct_m1) {
            cur_batch_size = variant_ct - (read_batch_idx * kPglVblockSize * calc_thread_ct);
          }
          uintptr_t* cur_loadbuf = main_loadbufs[parity];
          uintptr_t* loadbuf_iter = cur_loadbuf;
          unsigned char* cur_loaded_vrtypes = ctx.loaded_vrtypes[parity];
          AlleleCode* cur_loaded_allele_cts = ctx.loaded_allele_cts[parity];
          for (uint32_t uii = 0; uii != cur_batch_size; ++uii) {
            if (!(uii % kPglVblockSize)) {
              ctx.loadbuf_thread_starts[parity][uii / kPglVblockSize] = loadbuf_iter;
            }
            const uintptr_t read_variant_uidx = BitIter1(variant_include, &read_variant_uidx_base, &cur_bits);
            reterr = PgrGetRaw(read_variant_uidx, read_gflags, simple_pgrp, &loadbuf_iter, cur_loaded_vrtypes? (&(cur_loaded_vrtypes[uii])) : nullptr);
            if (unlikely(reterr)) {
              PgenErrPrintNV(reterr, read_variant_uidx);
              goto MakePlink2NoVsort_ret_1;
            }
            if (cur_loaded_allele_cts) {
              cur_loaded_allele_cts[uii] = allele_idx_offsets[read_variant_uidx + 1] - allele_idx_offsets[read_variant_uidx];
            }
          }
        }
        if (read_batch_idx) {
          JoinThreads(&tg);
          reterr = S_CAST(PglErr, ctx.err_info);
          if (unlikely(reterr)) {
            if (reterr == kPglRetInconsistentInput) {
              logputs("\n");
              logerrprintfww("Error: --flip-subset: Cannot flip (0-based) output variant #%u.\n", S_CAST(uint32_t, ctx.err_info >> 32));
            } else {
              assert(reterr == kPglRetVarRecordTooLarge);
            }
            goto MakePlink2NoVsort_ret_1;
          }
        }
        parity = 1 - parity;
        if (write_idx_end) {
          reterr = MpgwFlush(mpgwp);
          if (unlikely(reterr)) {
            goto MakePlink2NoVsort_ret_WRITE_FAIL;
          }
          if (write_idx_end == variant_ct) {
            mpgwp = nullptr;
            break;
          }
          if (write_idx_end >= next_print_variant_idx) {
            if (pct > 10) {
              putc_unlocked('\b', stdout);
            }
            pct = (write_idx_end * 100LLU) / variant_ct;
            printf("\b\b%u%%", pct++);
            fflush(stdout);
            next_print_variant_idx = (pct * S_CAST(uint64_t, variant_ct) + 99) / 100;
          }
        }
      }
      if (pct > 10) {
        putc_unlocked('\b', stdout);
      }
      fputs("\b\b", stdout);
      logputs("done.\n");
      if (ctx.thread_mendel_error_cts) {
        uint64_t mendel_error_ct = ctx.thread_mendel_error_cts[0];
        for (uint32_t tidx = 1; tidx != calc_thread_ct; ++tidx) {
          mendel_error_ct += ctx.thread_mendel_error_cts[tidx];
        }
        logprintf("--set-me-missing: %" PRIu64 " Mendel error%s addressed.\n", mendel_error_ct, (mendel_error_ct == 1)? "" : "s");
      }
      // BigstackReset(bigstack_mark);
    } else if (0) {
    MakePlink2NoVsort_fallback:
      g_failed_alloc_attempt_size = 0;
      mpgwp = nullptr;
      BigstackReset(bigstack_mark2);
      if (make_plink2_flags & kfMakePlink2MJoin) {
        reterr = MakePgenJoin(sample_include, new_sample_idx_to_old, variant_include, cip, variant_bps, allele_idx_offsets, allele_storage, allele_freqs, write_allele_idx_offsets, writer_ver, raw_sample_ct, sample_ct, raw_variant_ct, variant_ct, write_variant_ct, max_allele_ct, max_write_allele_ct, hard_call_thresh, dosage_erase_thresh, make_plink2_flags, simple_pgrp, outname, outname_end);
      } else {
        reterr = MakePgenRobust(sample_include, new_sample_idx_to_old, variant_include, allele_idx_offsets, write_allele_idx_offsets, allele_storage, nullptr, ctx.sex_female_collapsed, writer_ver, raw_variant_ct, variant_ct, write_variant_ct, max_allele_ct, hard_call_thresh, dosage_erase_thresh, max_thread_ct, make_plink2_flags, &mc, pgfip, simple_pgrp, outname, outname_end);
      }
      if (unlikely(reterr)) {
        goto MakePlink2NoVsort_ret_1;
      }
      if (variant_ct != write_variant_ct) {
        logprintfww("Multiallelic %s: %u variant%s written.\n", (variant_ct < write_variant_ct)? "split" : "join", write_variant_ct, (write_variant_ct == 1)? "" : "s");
      }
    }
  }
  while (0) {
  MakePlink2NoVsort_ret_NOMEM:
    reterr = kPglRetNomem;
    break;
  MakePlink2NoVsort_ret_WRITE_FAIL:
    reterr = kPglRetWriteFail;
    break;
  MakePlink2NoVsort_ret_INCONSISTENT_INPUT:
    reterr = kPglRetInconsistentInput;
    break;
  MakePlink2NoVsort_ret_THREAD_CREATE_FAIL:
    reterr = kPglRetThreadCreateFail;
    break;
  }
 MakePlink2NoVsort_ret_1:
  CleanupMpgw(mpgwp, &reterr);
  CleanupThreads(&tg);
  fclose_cond(outfile);
  pgfip->block_base = nullptr;
  BigstackDoubleReset(bigstack_mark, bigstack_end_mark);
  return reterr;
}

PglErr UpdateChr(const uintptr_t* variant_include, const char* const* variant_ids, const TwoColParams* params, uint32_t raw_variant_ct, uint32_t variant_ct, uint32_t max_variant_id_slen, uint32_t prohibit_extra_chrs, uint32_t max_thread_ct, ChrInfo* cip, ChrIdx* chr_idxs) {
  // See e.g. UpdateVarBps().
  unsigned char* bigstack_mark = g_bigstack_base;
  uintptr_t line_idx = 0;
  PglErr reterr = kPglRetSuccess;
  TextStream txs;
  PreinitTextStream(&txs);
  {
    // possible todo: if cip->name_ct > 0, try to prune here, so we can handle
    // more new names

    uintptr_t* already_seen;
    if (unlikely(bigstack_calloc_w(BitCtToWordCt(raw_variant_ct), &already_seen))) {
      goto UpdateChr_ret_NOMEM;
    }

    uint32_t* variant_id_htable;
    uint32_t variant_id_htable_size;
    reterr = AllocAndPopulateIdHtableMt(variant_include, variant_ids, variant_ct, bigstack_left() / 8, max_thread_ct, &variant_id_htable, nullptr, &variant_id_htable_size, nullptr);
    if (unlikely(reterr)) {
      goto UpdateChr_ret_1;
    }

    // This could be pointed at a file containing allele codes, so don't limit
    // line length to minimum value.
    reterr = SizeAndInitTextStream(params->fname, bigstack_left(), MAXV(max_thread_ct - 1, 1), &txs);
    if (unlikely(reterr)) {
      goto UpdateChr_ret_TSTREAM_FAIL;
    }
    reterr = TextSkip(params->skip_ct, &txs);
    if (unlikely(reterr)) {
      if (reterr == kPglRetEof) {
        snprintf(g_logbuf, kLogbufSize, "Error: Fewer lines than expected in %s.\n", params->fname);
        goto UpdateChr_ret_INCONSISTENT_INPUT_WW;
      }
      goto UpdateChr_ret_TSTREAM_FAIL;
    }
    line_idx = params->skip_ct;
    const uint32_t colid_first = (params->colid < params->colx);
    uint32_t colmin;
    uint32_t coldiff;
    if (colid_first) {
      colmin = params->colid - 1;
      coldiff = params->colx - params->colid;
    } else {
      colmin = params->colx - 1;
      coldiff = params->colid - params->colx;
    }
    const char skipchar = params->skipchar;
    uintptr_t miss_ct = 0;
    uint32_t hit_ct = 0;
    while (1) {
      ++line_idx;
      char* line_start = TextGet(&txs);
      if (!line_start) {
        if (likely(!TextStreamErrcode2(&txs, &reterr))) {
          break;
        }
        goto UpdateChr_ret_TSTREAM_FAIL;
      }
      char cc = *line_start;
      if (cc == skipchar) {
        continue;
      }
      char* colid_ptr;
      char* colchr_ptr;
      if (colid_first) {
        colid_ptr = NextTokenMult0(line_start, colmin);
        colchr_ptr = NextTokenMult(colid_ptr, coldiff);
        if (unlikely(!colchr_ptr)) {
          goto UpdateChr_ret_MISSING_TOKENS;
        }
      } else {
        colchr_ptr = NextTokenMult0(line_start, colmin);
        colid_ptr = NextTokenMult(colchr_ptr, coldiff);
        if (unlikely(!colid_ptr)) {
          goto UpdateChr_ret_MISSING_TOKENS;
        }
      }
      const uint32_t varid_slen = strlen_se(colid_ptr);
      const uint32_t variant_uidx = VariantIdDupflagHtableFind(colid_ptr, variant_ids, variant_id_htable, varid_slen, variant_id_htable_size, max_variant_id_slen);
      if (variant_uidx >> 31) {
        if (unlikely(variant_uidx != UINT32_MAX)) {
          snprintf(g_logbuf, kLogbufSize, "Error: --update-chr variant ID '%s' appears multiple times in dataset.\n", variant_ids[variant_uidx & 0x7fffffff]);
          goto UpdateChr_ret_INCONSISTENT_INPUT_WW;
        }
        ++miss_ct;
        continue;
      }
      const char* cur_var_id = variant_ids[variant_uidx];
      if (unlikely(IsSet(already_seen, variant_uidx))) {
        snprintf(g_logbuf, kLogbufSize, "Error: Variant ID '%s' appears multiple times in --update-chr file.\n", cur_var_id);
        goto UpdateChr_ret_INCONSISTENT_INPUT_WW;
      }
      SetBit(variant_uidx, already_seen);

      char* chr_code_end = CurTokenEnd(colchr_ptr);
      uint32_t cur_chr_code;
      reterr = GetOrAddChrCodeDestructive("--update-chr file", line_idx, prohibit_extra_chrs, colchr_ptr, chr_code_end, cip, &cur_chr_code);
      if (unlikely(reterr)) {
        goto UpdateChr_ret_1;
      }
      chr_idxs[variant_uidx] = cur_chr_code;
      ++hit_ct;
    }
    if (miss_ct) {
      snprintf(g_logbuf, kLogbufSize, "--update-chr: %u value%s updated, %" PRIuPTR " variant ID%s not present.\n", hit_ct, (hit_ct == 1)? "" : "s", miss_ct, (miss_ct == 1)? "" : "s");
    } else {
      snprintf(g_logbuf, kLogbufSize, "--update-chr: %u value%s updated.\n", hit_ct, (hit_ct == 1)? "" : "s");
    }
    logputsb();
  }
  while (0) {
  UpdateChr_ret_NOMEM:
    reterr = kPglRetNomem;
    break;
  UpdateChr_ret_TSTREAM_FAIL:
    TextStreamErrPrint("--update-map file", &txs);
    break;
  UpdateChr_ret_MISSING_TOKENS:
    snprintf(g_logbuf, kLogbufSize, "Error: Line %" PRIuPTR " of --update-map file has fewer tokens than expected.\n", line_idx);
  UpdateChr_ret_INCONSISTENT_INPUT_WW:
    WordWrapB(0);
    logerrputsb();
    reterr = kPglRetInconsistentInput;
    break;
  }
 UpdateChr_ret_1:
  CleanupTextStream2("--update-chr file", &txs, &reterr);
  BigstackReset(bigstack_mark);
  return reterr;
}

// If chr_idxs is non-null (input had split chromosomes), its per-variant
// codes are updated as well; otherwise only cip's tables are.
// old_to_new_chr_idx must have space for kChrRawEnd entries.
PglErr RenameChrs(const char* rename_chrs_fname, const uintptr_t* variant_include, uint32_t prohibit_extra_chrs, uint32_t variant_ct, ChrInfo* cip, ChrIdx* chr_idxs, uint32_t* old_to_new_chr_idx) {
  unsigned char* bigstack_mark = g_bigstack_base;
  uintptr_t line_idx = 0;
  PglErr reterr = kPglRetSuccess;
  TextStream txs;
  PreinitTextStream(&txs);
  {
    const uint32_t chr_ct = cip->chr_ct;
    const uint32_t chr_wct = BitCtToWordCt(chr_ct);
    uintptr_t* already_seen;  // by file-order
    uint32_t* new_chr_file_order;
    uint32_t* new_chr_idx_to_foidx;
    if (unlikely(bigstack_calloc_w(chr_wct, &already_seen) ||
                 bigstack_alloc_u32(chr_ct, &new_chr_file_order) ||
                 bigstack_alloc_u32(kChrRawEnd, &new_chr_idx_to_foidx))) {
      goto RenameChrs_ret_NOMEM;
    }
    for (uint32_t chr_idx = 0; chr_idx != kChrRawEnd; ++chr_idx) {
      old_to_new_chr_idx[chr_idx] = chr_idx;
    }
    memcpy(new_chr_file_order, cip->chr_file_order, chr_ct * sizeof(int32_t));
    memcpy(new_chr_idx_to_foidx, cip->chr_idx_to_foidx, kChrRawEnd * sizeof(int32_t));

    reterr = InitTextStream(rename_chrs_fname, kTextStreamBlenFast, 1, &txs);
    if (unlikely(reterr)) {
      goto RenameChrs_ret_TSTREAM_FAIL;
    }
    while (1) {
      ++line_idx;
      char* line_start = TextGet(&txs);
      if (!line_start) {
        if (likely(!TextStreamErrcode2(&txs, &reterr))) {
          break;
        }
        goto RenameChrs_ret_TSTREAM_FAIL;
      }
      char* old_chr_str_end = CurTokenEnd(line_start);
      char* new_chr_str = FirstNonTspace(old_chr_str_end);
      if (unlikely(IsEolnKns(*new_chr_str))) {
        goto RenameChrs_ret_MISSING_TOKENS;
      }
      const uint32_t old_chr_idx = GetChrCodeCounted(cip, old_chr_str_end - line_start, line_start);
      if (IsI32Neg(old_chr_idx) || (!IsSet(cip->chr_mask, old_chr_idx))) {
        continue;
      }
      const uint32_t foidx = cip->chr_idx_to_foidx[old_chr_idx];
      if (unlikely(IsSet(already_seen, foidx))) {
        *old_chr_str_end = '\0';
        snprintf(g_logbuf, kLogbufSize, "Error: Duplicate old-chromosome code '%s' in --rename-chrs file.\n", line_start);
        goto RenameChrs_ret_MALFORMED_INPUT_WW;
      }
      SetBit(foidx, already_seen);

      char* new_chr_str_end = CurTokenEnd(new_chr_str);
      uint32_t new_chr_code;
      reterr = GetOrAddChrCodeDestructive("--rename-chrs file", line_idx, prohibit_extra_chrs, new_chr_str, new_chr_str_end, cip, &new_chr_code);
      if (unlikely(reterr)) {
        goto RenameChrs_ret_1;
      }
      new_chr_file_order[foidx] = new_chr_code;
      new_chr_idx_to_foidx[new_chr_code] = foidx;
      old_to_new_chr_idx[old_chr_idx] = new_chr_code;
    }
    if (unlikely(line_idx == 1)) {
      logerrputs("Error: Empty --rename-chrs file.\n");
      goto RenameChrs_ret_MALFORMED_INPUT;
    }
    // Two file-order chromosome blocks can't share a code (e.g. renaming
    // contig A to B while B is also present and not renamed away); this used
    // to leave chr_idx_to_foidx[] inconsistent with chr_file_order[].
    {
      uintptr_t* new_code_seen;
      if (unlikely(bigstack_calloc_w(BitCtToWordCt(kChrRawEnd), &new_code_seen))) {
        goto RenameChrs_ret_NOMEM;
      }
      for (uint32_t chr_fo_idx = 0; chr_fo_idx != chr_ct; ++chr_fo_idx) {
        const uint32_t new_chr_idx = new_chr_file_order[chr_fo_idx];
        if (unlikely(IsSet(new_code_seen, new_chr_idx))) {
          char* write_iter = strcpya_k(g_logbuf, "Error: --rename-chrs would merge two chromosomes into '");
          write_iter = chrtoa(cip, new_chr_idx, write_iter);
          strcpy_k(write_iter, "'; this is not supported.\n");
          goto RenameChrs_ret_MALFORMED_INPUT_WW;
        }
        SetBit(new_chr_idx, new_code_seen);
      }
    }
    const uint32_t update_ct = PopcountWords(already_seen, chr_wct);
    uintptr_t chr_foidx_base = 0;
    uintptr_t cur_bits = already_seen[0];
    for (uint32_t update_idx = 0; update_idx != update_ct; ++update_idx) {
      const uint32_t chr_fo_idx = BitIter1(already_seen, &chr_foidx_base, &cur_bits);
      const uint32_t chr_idx = cip->chr_file_order[chr_fo_idx];
      ClearBit(chr_idx, cip->chr_mask);
    }
    chr_foidx_base = 0;
    cur_bits = already_seen[0];
    for (uint32_t update_idx = 0; update_idx != update_ct; ++update_idx) {
      const uint32_t chr_fo_idx = BitIter1(already_seen, &chr_foidx_base, &cur_bits);
      const uint32_t new_chr_idx = new_chr_file_order[chr_fo_idx];
      SetBit(new_chr_idx, cip->chr_mask);
    }
    memcpy(cip->chr_file_order, new_chr_file_order, chr_ct * sizeof(int32_t));
    memcpy(cip->chr_idx_to_foidx, new_chr_idx_to_foidx, kChrRawEnd * sizeof(int32_t));
    if (chr_idxs) {
      // bugfix: this was previously skipped, so the rename was silently
      // ignored when the input had split chromosomes.
      uintptr_t variant_uidx_base = 0;
      uintptr_t variant_include_bits = variant_include[0];
      for (uint32_t variant_idx = 0; variant_idx != variant_ct; ++variant_idx) {
        const uintptr_t variant_uidx = BitIter1(variant_include, &variant_uidx_base, &variant_include_bits);
        chr_idxs[variant_uidx] = old_to_new_chr_idx[chr_idxs[variant_uidx]];
      }
    }
    logprintf("--rename-chrs: %u chromosome code%s updated.\n", update_ct, (update_ct == 1)? "" : "s");
  }
  while (0) {
  RenameChrs_ret_NOMEM:
    reterr = kPglRetNomem;
    break;
  RenameChrs_ret_TSTREAM_FAIL:
    TextStreamErrPrint("--rename-chrs file", &txs);
    break;
  RenameChrs_ret_MISSING_TOKENS:
    snprintf(g_logbuf, kLogbufSize, "Error: Line %" PRIuPTR " of --rename-chrs file has fewer tokens than expected.\n", line_idx);
  RenameChrs_ret_MALFORMED_INPUT_WW:
    WordWrapB(0);
    logerrputsb();
  RenameChrs_ret_MALFORMED_INPUT:
    reterr = kPglRetMalformedInput;
    break;
  }
 RenameChrs_ret_1:
  CleanupTextStream2("--rename-chrs file", &txs, &reterr);
  BigstackReset(bigstack_mark);
  return reterr;
}

BoolErr SortChr(const ChrInfo* cip, const uint32_t* chr_idx_to_size, uint32_t use_nsort, ChrInfo* write_cip) {
  // Finishes initialization of write_cip.  Assumes chr_fo_vidx_start is
  // allocated and initialized to all-bits-one, chr_file_order/chr_idx_to_foidx
  // are unallocated, and chr_ct is uninitialized.
  const uint32_t max_code = cip->max_code;
  const uint32_t chr_code_end = max_code + 1 + cip->name_ct;
  uint32_t new_chr_ct = 0;
  for (uint32_t chr_idx = 0; chr_idx != chr_code_end; ++chr_idx) {
    const uint32_t cur_chr_size = chr_idx_to_size[chr_idx];
    if (cur_chr_size) {
      ++new_chr_ct;
    }
  }
  // bugfix (25 Nov 2019): must add 1 for chr_fo_vidx_start
  if (bigstack_alloc_u32(new_chr_ct, &(write_cip->chr_file_order)) ||
      bigstack_alloc_u32(new_chr_ct + 1, &(write_cip->chr_fo_vidx_start))) {
    return 1;
  }
  write_cip->chr_ct = new_chr_ct;
  // now for the actual sorting.
  // autosomes and PAR1/X/PAR2/Y/XY/MT come first, then contig names.
  const uint32_t autosome_ct = cip->autosome_ct;
  const uint32_t xymt_ct = max_code - autosome_ct;
  const uint32_t autosome_ct_p1 = autosome_ct + 1;

  STD_ARRAY_KREF(uint32_t, kChrOffsetCt) xymt_codes = cip->xymt_codes;
  const uintptr_t xymt_idx_to_chr_sort_offset[kChrOffsetCt] = {1, 3, 4, 5, 0, 2};

  // chr_sort_idx in high bits, original chr_idx in low
  uint64_t* std_sortbuf;
  uint64_t* std_sortbuf_iter;
  if (bigstack_alloc_u64(max_code + 1, &std_sortbuf)) {
    return 1;
  }
  std_sortbuf_iter = std_sortbuf;
  for (uintptr_t chr_idx = 0; chr_idx <= autosome_ct; ++chr_idx) {
    if (chr_idx_to_size[chr_idx]) {
      *std_sortbuf_iter++ = chr_idx * 0x100000001LLU;
    }
  }
  for (uint32_t xymt_idx = 0; xymt_idx != xymt_ct; ++xymt_idx) {
    const uint32_t xymt_code = xymt_codes[xymt_idx];
    if (!IsI32Neg(xymt_code)) {
      if (chr_idx_to_size[xymt_idx + autosome_ct_p1]) {
        *std_sortbuf_iter++ = (S_CAST(uint64_t, xymt_idx_to_chr_sort_offset[xymt_idx] + autosome_ct_p1) << 32) | (xymt_idx + autosome_ct_p1);
      }
    }
  }
  const uint32_t std_sortbuf_len = std_sortbuf_iter - std_sortbuf;
  STD_SORT(std_sortbuf_len, u64cmp, std_sortbuf);
  uint32_t write_vidx = 0;
  write_cip->chr_fo_vidx_start[0] = 0;
  for (uint32_t new_chr_fo_idx = 0; new_chr_fo_idx != std_sortbuf_len; ++new_chr_fo_idx) {
    const uint64_t cur_entry = std_sortbuf[new_chr_fo_idx];
    const uintptr_t chr_idx = S_CAST(uint32_t, cur_entry);
    const uint32_t chr_size = chr_idx_to_size[chr_idx];
    write_cip->chr_file_order[new_chr_fo_idx] = chr_idx;
    write_vidx += chr_size;
    write_cip->chr_fo_vidx_start[new_chr_fo_idx + 1] = write_vidx;
    write_cip->chr_idx_to_foidx[chr_idx] = new_chr_fo_idx;
  }

  const uint32_t new_nonstd_ct = new_chr_ct - std_sortbuf_len;
  if (new_nonstd_ct) {
    StrSortIndexedDeref* nonstd_sort_buf = S_CAST(StrSortIndexedDeref*, bigstack_alloc(new_nonstd_ct * sizeof(StrSortIndexedDeref)));
    if (!nonstd_sort_buf) {
      return 1;
    }
    const char** nonstd_names = cip->nonstd_names;
    uint32_t str_idx = 0;
    for (uint32_t chr_idx = max_code + 1; chr_idx != chr_code_end; ++chr_idx) {
      if (chr_idx_to_size[chr_idx]) {
        nonstd_sort_buf[str_idx].strptr = nonstd_names[chr_idx];
        nonstd_sort_buf[str_idx].orig_idx = chr_idx;
        ++str_idx;
      }
    }
    assert(str_idx == new_nonstd_ct);
    // nonstd_names are not allocated in main workspace, so can't overread.
    StrptrArrSortMain(new_nonstd_ct, 0, use_nsort, nonstd_sort_buf);
    uint32_t new_chr_fo_idx = std_sortbuf_len;
    for (str_idx = 0; str_idx != new_nonstd_ct; ++str_idx, ++new_chr_fo_idx) {
      const uint32_t chr_idx = nonstd_sort_buf[str_idx].orig_idx;
      const uint32_t chr_size = chr_idx_to_size[chr_idx];
      write_cip->chr_file_order[new_chr_fo_idx] = chr_idx;
      write_vidx += chr_size;
      write_cip->chr_fo_vidx_start[new_chr_fo_idx + 1] = write_vidx;
      write_cip->chr_idx_to_foidx[chr_idx] = new_chr_fo_idx;
    }
  }
  BigstackReset(std_sortbuf);
  return 0;
}

// hybrid of WriteMapOrBim() and write_pvar_resorted()
PglErr WriteBimResorted(const char* outname, const ChrInfo* write_cip, const uint32_t* variant_bps, const char* const* variant_ids, const uintptr_t* allele_idx_offsets, const char* const* allele_storage, const uintptr_t* allele_presents, const AlleleCode* allele_permute, const double* variant_cms, const uint32_t* new_variant_idx_to_old, uint32_t variant_ct, uint32_t max_allele_slen, uint32_t output_zst, char output_missing_geno_char, uint32_t thread_ct) {
  // allele_presents must be nullptr unless we're trimming alt alleles
  unsigned char* bigstack_mark = g_bigstack_base;
  char* cswritep = nullptr;
  CompressStreamState css;
  PglErr reterr = kPglRetSuccess;
  PreinitCstream(&css);
  {
    const uint32_t max_chr_blen = GetMaxChrSlen(write_cip) + 1;
    // includes trailing tab
    char* chr_buf;

    if (unlikely(bigstack_alloc_c(max_chr_blen, &chr_buf))) {
      goto WriteBimResorted_ret_NOMEM;
    }
    const uintptr_t overflow_buf_size = kCompressStreamBlock + max_chr_blen + kMaxIdSlen + 512 + 2 * max_allele_slen;
    reterr = InitCstreamAlloc(outname, 0, output_zst, thread_ct, overflow_buf_size, &css, &cswritep);
    if (unlikely(reterr)) {
      goto WriteBimResorted_ret_1;
    }

    uint32_t chr_fo_idx = UINT32_MAX;
    uint32_t chr_end = 0;
    uint32_t chr_buf_blen = 0;
    uint32_t a1_aidx = 1;
    uint32_t a2_aidx = 0;
    for (uint32_t variant_idx = 0; variant_idx != variant_ct; ++variant_idx) {
      const uint32_t variant_uidx = new_variant_idx_to_old[variant_idx];
      if (variant_idx >= chr_end) {
        do {
          ++chr_fo_idx;
          chr_end = write_cip->chr_fo_vidx_start[chr_fo_idx + 1];
        } while (variant_idx >= chr_end);
        char* chr_name_end = chrtoa(write_cip, write_cip->chr_file_order[chr_fo_idx], chr_buf);
        *chr_name_end = '\t';
        chr_buf_blen = 1 + S_CAST(uintptr_t, chr_name_end - chr_buf);
      }
      cswritep = memcpya(cswritep, chr_buf, chr_buf_blen);
      cswritep = strcpyax(cswritep, variant_ids[variant_uidx], '\t');
      if (!variant_cms) {
        *cswritep++ = '0';
      } else {
        cswritep = dtoa_g_p8(variant_cms[variant_uidx], cswritep);
      }
      *cswritep++ = '\t';
      cswritep = u32toa(variant_bps[variant_uidx], cswritep);
      *cswritep++ = '\t';
      const uintptr_t allele_idx_offset_base = allele_idx_offsets? allele_idx_offsets[variant_uidx] : (variant_uidx * 2);
      const char* const* cur_alleles = &(allele_storage[allele_idx_offset_base]);
      // note that VCF ref allele corresponds to A2, not A1
      // bugfix (16 Mar 2025): forgot to implement --output-missing-genotype
      // for .bim output
      if (allele_permute) {
        const AlleleCode* cur_allele_permute = &(allele_permute[allele_idx_offset_base]);
        a1_aidx = cur_allele_permute[1];
        a2_aidx = cur_allele_permute[0];
      }
      // a1_aidx is kMissingAlleleCode when trim-alts removed the only ALT
      const char* cur_a1 = (a1_aidx == kMissingAlleleCode)? "." : cur_alleles[a1_aidx];
      const uint32_t cur_a1_slen = strlen(cur_a1);
      if ((!strequal_k(cur_a1, ".", cur_a1_slen)) && ((!allele_presents) || IsSet(allele_presents, a1_aidx + allele_idx_offset_base))) {
        cswritep = memcpya(cswritep, cur_a1, cur_a1_slen);
      } else {
        *cswritep++ = output_missing_geno_char;
      }
      *cswritep++ = '\t';
      const char* cur_a2 = cur_alleles[a2_aidx];
      const uint32_t cur_a2_slen = strlen(cur_a2);
      if (!strequal_k(cur_a2, ".", cur_a2_slen)) {
        cswritep = memcpya(cswritep, cur_a2, cur_a2_slen);
      } else {
        *cswritep++ = output_missing_geno_char;
      }
      AppendBinaryEoln(&cswritep);
      if (unlikely(Cswrite(&css, &cswritep))) {
        goto WriteBimResorted_ret_WRITE_FAIL;
      }
    }
    if (unlikely(CswriteCloseNull(&css, cswritep))) {
      goto WriteBimResorted_ret_WRITE_FAIL;
    }
  }
  while (0) {
  WriteBimResorted_ret_NOMEM:
    reterr = kPglRetNomem;
    break;
  WriteBimResorted_ret_WRITE_FAIL:
    reterr = kPglRetWriteFail;
    break;
  }
 WriteBimResorted_ret_1:
  CswriteCloseCond(&css, cswritep);
  BigstackReset(bigstack_mark);
  return reterr;
}

PglErr PvarInfoLoadAll(const uint32_t* old_variant_uidx_to_new, uint32_t variant_ct, TextStream* pvar_reload_txsp, char** pvar_info_strs) {
  // We assume no more dynamic allocations are needed after this; otherwise,
  // str_store_iter should be returned.
  PglErr reterr = TextRewind(pvar_reload_txsp);
  if (unlikely(reterr)) {
    return reterr;
  }
  char* str_store_iter = R_CAST(char*, g_bigstack_base);
  char* line_iter;
  uint32_t info_col_idx;
  reterr = PvarInfoReloadHeader(pvar_reload_txsp, &line_iter, &info_col_idx);
  if (unlikely(reterr)) {
    return reterr;
  }
  uint32_t old_variant_idx = 0;
  for (uint32_t variant_uidx = 0; ; ++variant_uidx) {
    reterr = TextNextLineLstrip(pvar_reload_txsp, &line_iter);
    if (unlikely(reterr)) {
      return reterr;
    }
    const uint32_t new_variant_idx_offset = old_variant_uidx_to_new[variant_uidx];
    // exploit wraparound, UINT32_MAX null value
    if (new_variant_idx_offset >= variant_ct) {
      continue;
    }
    line_iter = NextTokenMultFar(line_iter, info_col_idx);
    if (!line_iter) {
      return kPglRetRewindFail;
    }
    char* info_end = CurTokenEndFar(line_iter);
    const uint32_t info_slen = info_end - line_iter;
    pvar_info_strs[new_variant_idx_offset] = str_store_iter;
    str_store_iter = memcpyax(str_store_iter, line_iter, info_slen, '\0');
    line_iter = info_end;
    if (++old_variant_idx == variant_ct) {
      break;
    }
  }
  assert(str_store_iter <= R_CAST(char*, g_bigstack_end));
  return kPglRetSuccess;
}

typedef struct InfoWriteTmpStruct {
  char* cswritep;
  CompressStreamState css;
} InfoWriteTmp;

CONSTI32(kMaxPvarInfoTmp, kMaxOpenFiles - 12);

uint32_t g_debug_sort_vars_info_batch_size = 0;
uint32_t g_debug_make_pgen_alloc_fail_ct = 0;

PglErr PvarInfoSplitTmp(const uint32_t* old_variant_uidx_to_new, uint32_t variant_ct, uint32_t batch_size, uint32_t batch_ct, uint32_t info_reload_blen, TextStream* pvar_reload_txsp, char* outname, char* outname_end) {
  InfoWriteTmp* info_write_tmps = nullptr;
  uint32_t outfile_ct = 0;
  PglErr reterr = kPglRetSuccess;
  {
    char* line_iter;
    uint32_t info_col_idx;
    reterr = PvarInfoReloadHeader(pvar_reload_txsp, &line_iter, &info_col_idx);
    if (unlikely(reterr)) {
      return reterr;
    }
    // fast division by batch_size
    uint64_t mult;
    uint32_t pre_shift;
    uint32_t post_shift;
    uint32_t incr;
    DivisionMagicNums(batch_size, &mult, &pre_shift, &post_shift, &incr);

    outfile_ct = MINV(batch_ct, kMaxPvarInfoTmp);
    uint32_t* batch_offset_to_outfile_idx;
    if (unlikely(BIGSTACK_ALLOC_X(InfoWriteTmp, outfile_ct, &info_write_tmps) ||
                 bigstack_alloc_u32(batch_ct, &batch_offset_to_outfile_idx))) {
      goto PvarInfoSplitTmp_ret_NOMEM;
    }
    for (uint32_t batch_idx = 0; batch_idx != batch_ct; ++batch_idx) {
      batch_offset_to_outfile_idx[batch_idx] = (batch_idx * S_CAST(uint64_t, outfile_ct)) / batch_ct;
    }
    for (uint32_t outfile_idx = 0; outfile_idx != outfile_ct; ++outfile_idx) {
      PreinitCstream(&(info_write_tmps[outfile_idx].css));
      info_write_tmps[outfile_idx].cswritep = nullptr;
    }
    const uintptr_t overflow_buf_size = kCompressStreamBlock + info_reload_blen;
    char* outname_continued = strcpya(outname_end, ".info.tmp.");
    uint32_t prev_batch_idx_end = 0;
    for (uintptr_t outfile_idx = 0; outfile_idx != outfile_ct; ++outfile_idx) {
      const uint32_t batch_idx_end = (S_CAST(uint64_t, outfile_idx + 1) * batch_ct) / outfile_ct;
      for (uint32_t batch_idx = prev_batch_idx_end; batch_idx != batch_idx_end; ++batch_idx) {
        batch_offset_to_outfile_idx[batch_idx] = outfile_idx;
      }
      char* outname_iter = u32toa(prev_batch_idx_end, outname_continued);
      if (prev_batch_idx_end + 1 < batch_idx_end) {
        *outname_iter++ = '-';
        outname_iter = u32toa(batch_idx_end - 1, outname_iter);
      }
      strcpy_k(outname_iter, ".zst");
      reterr = InitCstreamAlloc(outname, 0, 1, 1, overflow_buf_size, &(info_write_tmps[outfile_idx].css), &(info_write_tmps[outfile_idx].cswritep));
      if (unlikely(reterr)) {
        goto PvarInfoSplitTmp_ret_1;
      }
      prev_batch_idx_end = batch_idx_end;
    }

    uint32_t old_variant_idx = 0;
    for (uint32_t variant_uidx = 0; ; ++variant_uidx) {
      reterr = TextNextLineLstrip(pvar_reload_txsp, &line_iter);
      if (unlikely(reterr)) {
        return reterr;
      }
      const uint32_t new_variant_idx = old_variant_uidx_to_new[variant_uidx];
      // UINT32_MAX serves as null value
      if (new_variant_idx >= variant_ct) {
        continue;
      }
      line_iter = NextTokenMultFar(line_iter, info_col_idx);
      if (!line_iter) {
        return kPglRetRewindFail;
      }
      char* info_end = CurTokenEndFar(line_iter);
      const uint32_t info_slen = info_end - line_iter;
      const uint32_t batch_idx = (mult * ((new_variant_idx >> pre_shift) + incr)) >> post_shift;
      const uint32_t outfile_idx = batch_offset_to_outfile_idx[batch_idx];
      // these are temporary files, so don't bother writing \r\n on Windows
      info_write_tmps[outfile_idx].cswritep = memcpyax(info_write_tmps[outfile_idx].cswritep, line_iter, info_slen, '\n');
      if (unlikely(Cswrite(&(info_write_tmps[outfile_idx].css), &(info_write_tmps[outfile_idx].cswritep)))) {
        goto PvarInfoSplitTmp_ret_WRITE_FAIL;
      }
      line_iter = info_end;
      if (++old_variant_idx == variant_ct) {
        break;
      }
    }
    for (uint32_t outfile_idx = 0; outfile_idx != outfile_ct; ++outfile_idx) {
      if (unlikely(CswriteCloseNull(&(info_write_tmps[outfile_idx].css), info_write_tmps[outfile_idx].cswritep))) {
        goto PvarInfoSplitTmp_ret_WRITE_FAIL;
      }
    }
  }
  while (0) {
  PvarInfoSplitTmp_ret_NOMEM:
    reterr = kPglRetNomem;
    break;
  PvarInfoSplitTmp_ret_WRITE_FAIL:
    reterr = kPglRetWriteFail;
    break;
  }
 PvarInfoSplitTmp_ret_1:
  if (info_write_tmps) {
    for (uint32_t outfile_idx = 0; outfile_idx != outfile_ct; ++outfile_idx) {
      CswriteCloseCond(&(info_write_tmps[outfile_idx].css), info_write_tmps[outfile_idx].cswritep);
    }
  }
  // caller expected to reset wkspace
  return reterr;
}

PglErr PvarInfoResplitTmp(const uint32_t* new_variant_idx_to_old, uint32_t variant_ct, uint32_t batch_size, uint32_t batch_ct, uint32_t info_reload_blen, TextStream* pvar_reload_txsp, char* outname, char* outname_end) {
  unsigned char* bigstack_mark = g_bigstack_base;
  InfoWriteTmp* info_write_tmps = nullptr;
  uint32_t max_outfile_ct = 0;
  PglErr reterr = kPglRetSuccess;
  {
    max_outfile_ct = 1 + (batch_ct - 1) / kMaxPvarInfoTmp;
    // could implement recursion below this level, but I don't expect batch_ct
    // > 57600 to actually come up.
    if (max_outfile_ct > kMaxPvarInfoTmp) {
      logputs("\n");
      logerrputs("Error: INFO column is too large for current --sort-vars implementation and\nworkspace size.\n");
      reterr = kPglRetNotYetSupported;
      goto PvarInfoResplitTmp_ret_1;
    }

    uint64_t* old_variant_idx_map = nullptr;
    unsigned char* bigstack_mark2 = nullptr;
    char* outname_continued = strcpya(outname_end, ".info.tmp.");
    char* prev_inname = g_textbuf;
    char* prev_inname_continued = memcpya(prev_inname, outname, outname_continued - outname);
    // bugfix: TextRetarget() only saves the filename pointer (the reader
    // thread opens the file later), so the current input filename needs a
    // buffer of its own: outname is overwritten with the output filenames
    // right away.
    char cur_inname[kPglFnamesize];
    char* cur_inname_continued = memcpya(cur_inname, outname, outname_continued - outname);
    const uintptr_t overflow_buf_size = kCompressStreamBlock + info_reload_blen;
    uint32_t prev_batch_idx_end = 0;
    for (uint32_t outer_outfile_idx = 0; outer_outfile_idx != kMaxPvarInfoTmp; ++outer_outfile_idx) {
      const uint32_t batch_idx_end = (S_CAST(uint64_t, outer_outfile_idx + 1) * batch_ct) / kMaxPvarInfoTmp;
      const uint32_t cur_outfile_ct = batch_idx_end - prev_batch_idx_end;
      if (cur_outfile_ct > 1) {
        char* inname_iter = u32toa_x(prev_batch_idx_end, '-', cur_inname_continued);
        inname_iter = u32toa(batch_idx_end - 1, inname_iter);
        inname_iter = memcpya(inname_iter, ".zst", strlen(".zst") + 1);
        if (!info_write_tmps) {
          // pvar_reload_txs, info_write_tmps uninitialized.
          // We wait until this point so we can initialize pvar_reload_txs to
          // the first temporary file we need to resplit, and then make
          // temporary allocations on top of it.
          reterr = InitTextStream(cur_inname, MAXV(info_reload_blen, kTextStreamBlenFast), 1, pvar_reload_txsp);
          if (unlikely(reterr)) {
            goto PvarInfoResplitTmp_ret_TSTREAM_FAIL;
          }
          bigstack_mark = g_bigstack_base;
          if (unlikely(bigstack_alloc_u64(max_outfile_ct * batch_size, &old_variant_idx_map) ||
                       BIGSTACK_ALLOC_X(InfoWriteTmp, max_outfile_ct, &info_write_tmps))) {
            goto PvarInfoResplitTmp_ret_NOMEM;
          }
          bigstack_mark2 = g_bigstack_base;
          for (uint32_t outfile_idx = 0; outfile_idx != max_outfile_ct; ++outfile_idx) {
            PreinitCstream(&(info_write_tmps[outfile_idx].css));
            info_write_tmps[outfile_idx].cswritep = nullptr;
          }
        } else {
          BigstackReset(bigstack_mark2);
          reterr = TextRetarget(cur_inname, pvar_reload_txsp);
          if (unlikely(reterr)) {
            goto PvarInfoResplitTmp_ret_TSTREAM_FAIL;
          }
          if (unlikely(unlink(prev_inname))) {
            logputs("\n");
            logerrprintfww("Error: Failed to delete %s : %s.\n", prev_inname, strerror(errno));
            goto PvarInfoResplitTmp_ret_WRITE_FAIL;
          }
        }
        // Save filename so we can unlink it later.
        memcpy(prev_inname_continued, cur_inname_continued, inname_iter - cur_inname_continued);
        for (uint32_t outfile_idx = 0; outfile_idx != cur_outfile_ct; ++outfile_idx) {
          char* outname_iter = u32toa(outfile_idx + prev_batch_idx_end, outname_continued);
          strcpy_k(outname_iter, ".zst");
          reterr = InitCstreamAlloc(outname, 0, 1, 1, overflow_buf_size, &(info_write_tmps[outfile_idx].css), &(info_write_tmps[outfile_idx].cswritep));
          if (unlikely(reterr)) {
            goto PvarInfoResplitTmp_ret_1;
          }
        }
        // Determine ordering of variants in the temporary input file.
        const uint32_t variant_idx_start = prev_batch_idx_end * batch_size;
        uint32_t variant_idx_end = MINV(batch_idx_end * batch_size, variant_ct);
        const uintptr_t shard_variant_ct = variant_idx_end - variant_idx_start;
        const uint32_t* shard_new_variant_idx_to_old = &(new_variant_idx_to_old[variant_idx_start]);
        uint32_t shard_variant_idx = 0;
        for (uintptr_t outfile_idx = 0; outfile_idx != cur_outfile_ct; ++outfile_idx) {
          const uint32_t shard_variant_idx_stop = MINV(shard_variant_idx + batch_size, shard_variant_ct);
          for (; shard_variant_idx != shard_variant_idx_stop; ++shard_variant_idx) {
            const uint64_t old_variant_uidx = shard_new_variant_idx_to_old[shard_variant_idx];
            old_variant_idx_map[shard_variant_idx] = (old_variant_uidx << 32) | outfile_idx;
          }
        }
        STD_SORT_PAR_UNSEQ(shard_variant_ct, u64cmp, old_variant_idx_map);

        // Now we know how to split them.
        char* line_iter = nullptr;  // gcc 14 warning
        for (uintptr_t shard_old_variant_idx = 0; shard_old_variant_idx != shard_variant_ct; ++shard_old_variant_idx) {
          reterr = TextNextLine(pvar_reload_txsp, &line_iter);
          if (unlikely(reterr)) {
            goto PvarInfoResplitTmp_ret_TSTREAM_FAIL;
          }
          char* line_end = TextLineEnd(pvar_reload_txsp);
          const uint32_t info_slen = line_end - line_iter;
          const uint32_t outfile_idx = S_CAST(uint32_t, old_variant_idx_map[shard_old_variant_idx]);
          info_write_tmps[outfile_idx].cswritep = memcpya(info_write_tmps[outfile_idx].cswritep, line_iter, info_slen);
          if (unlikely(Cswrite(&(info_write_tmps[outfile_idx].css), &(info_write_tmps[outfile_idx].cswritep)))) {
            goto PvarInfoResplitTmp_ret_WRITE_FAIL;
          }
        }

        for (uint32_t outfile_idx = 0; outfile_idx != cur_outfile_ct; ++outfile_idx) {
          if (unlikely(CswriteCloseNull(&(info_write_tmps[outfile_idx].css), info_write_tmps[outfile_idx].cswritep))) {
            goto PvarInfoResplitTmp_ret_WRITE_FAIL;
          }
        }
      }
      prev_batch_idx_end = batch_idx_end;
    }
  }
  while (0) {
  PvarInfoResplitTmp_ret_NOMEM:
    reterr = kPglRetNomem;
    break;
  PvarInfoResplitTmp_ret_WRITE_FAIL:
    reterr = kPglRetWriteFail;
    break;
  PvarInfoResplitTmp_ret_TSTREAM_FAIL:
    logputs("\n");
    TextStreamErrPrint("--sort-vars temporary INFO file", pvar_reload_txsp);
    break;
  }
 PvarInfoResplitTmp_ret_1:
  if (info_write_tmps) {
    for (uint32_t outfile_idx = 0; outfile_idx != max_outfile_ct; ++outfile_idx) {
      CswriteCloseCond(&(info_write_tmps[outfile_idx].css), info_write_tmps[outfile_idx].cswritep);
    }
  }
  BigstackReset(bigstack_mark);
  return reterr;
}

PglErr PvarInfoReloadInterval(const uint32_t* new_variant_idx_to_old, uint32_t variant_idx_start, uint32_t variant_idx_end, TextStream* pvar_reload_txsp, char** pvar_info_strs, uint32_t* variant_order_in_shard) {
  // We assume the batch size was chosen such that there's no risk of
  // scribbling past g_bigstack_end (barring pathological cases like another
  // process modifying the temporary file).
  // We assume no more dynamic allocations are needed after this; otherwise,
  // str_store_iter should be returned.
  uint64_t* old_variant_idx_map = R_CAST(uint64_t*, g_bigstack_base);
  const uintptr_t shard_variant_ct = variant_idx_end - variant_idx_start;
  const uint32_t* shard_new_variant_idx_to_old = &(new_variant_idx_to_old[variant_idx_start]);
  for (uintptr_t shard_new_variant_idx = 0; shard_new_variant_idx != shard_variant_ct; ++shard_new_variant_idx) {
    const uint64_t old_variant_uidx = shard_new_variant_idx_to_old[shard_new_variant_idx];
    old_variant_idx_map[shard_new_variant_idx] = (old_variant_uidx << 32) | shard_new_variant_idx;
  }

  STD_SORT_PAR_UNSEQ(shard_variant_ct, u64cmp, old_variant_idx_map);
  for (uintptr_t shard_old_variant_idx = 0; shard_old_variant_idx != shard_variant_ct; ++shard_old_variant_idx) {
    variant_order_in_shard[shard_old_variant_idx] = S_CAST(uint32_t, old_variant_idx_map[shard_old_variant_idx]);
  }
  // now we can scribble over old_variant_idx_map
  char* str_store_iter = R_CAST(char*, g_bigstack_base);
  char* line_iter;
  for (uintptr_t shard_old_variant_idx = 0; shard_old_variant_idx != shard_variant_ct; ++shard_old_variant_idx) {
    PglErr reterr = TextNextLine(pvar_reload_txsp, &line_iter);
    if (unlikely(reterr)) {
      return reterr;
    }
    char* line_end = TextLineEnd(pvar_reload_txsp);
    pvar_info_strs[variant_order_in_shard[shard_old_variant_idx]] = str_store_iter;
    str_store_iter = memcpya(str_store_iter, line_iter, line_end - line_iter);
  }
  return kPglRetSuccess;
}

PglErr WritePvarResortedInterval(const ChrInfo* write_cip, const uint32_t* variant_bps, const char* const* variant_ids, const uintptr_t* allele_idx_offsets, const char* const* allele_storage, const uintptr_t* allele_presents, const AlleleCode* allele_permute, const uintptr_t* qual_present, const float* quals, const uintptr_t* filter_present, const uintptr_t* filter_npass, const char* const* filter_storage, const uintptr_t* nonref_flags, const double* variant_cms, const uint32_t* new_variant_idx_to_old, const char* const* info_keys, const uint32_t* info_keys_htable, const InfoFromCols* ifcp, uint32_t variant_idx_start, uint32_t variant_idx_end, uint32_t info_pr_flag_present, uint32_t write_qual, uint32_t write_filter, uint32_t write_info, uint32_t all_nonref, uint32_t write_cm, uint32_t info_keys_htable_size, char output_missing_geno_char, char** pvar_info_strs, CompressStreamState* cssp, char** cswritepp, uint32_t* chr_fo_idxp, uint32_t* chr_endp, uint32_t* chr_buf_blenp, char* chr_buf, const char** info_allele_val_starts, uint32_t* info_allele_val_slens) {
  char* cswritep = *cswritepp;
  uint32_t chr_fo_idx = *chr_fo_idxp;
  uint32_t chr_end = *chr_endp;
  uint32_t chr_buf_blen = *chr_buf_blenp;
  PglErr reterr = kPglRetSuccess;
  {
    const AlleleCode* cur_allele_permute = nullptr;
    uint32_t ref_allele_idx = 0;
    uint32_t alt1_allele_idx = 1;
    uint32_t cur_allele_ct = 2;
    uint32_t alleles_permuted = 0;
    for (uint32_t variant_idx = variant_idx_start; variant_idx != variant_idx_end; ++variant_idx) {
      const uint32_t variant_uidx = new_variant_idx_to_old[variant_idx];
      if (variant_idx == chr_end) {
        ++chr_fo_idx;
        chr_end = write_cip->chr_fo_vidx_start[chr_fo_idx + 1];
        assert(variant_idx < chr_end);
        char* chr_name_end = chrtoa(write_cip, write_cip->chr_file_order[chr_fo_idx], chr_buf);
        *chr_name_end = '\t';
        chr_buf_blen = 1 + S_CAST(uintptr_t, chr_name_end - chr_buf);
      }
      cswritep = memcpya(cswritep, chr_buf, chr_buf_blen);
      cswritep = u32toa_x(variant_bps[variant_uidx], '\t', cswritep);
      const char* variant_id = variant_ids[variant_uidx];
      cswritep = strcpyax(cswritep, variant_id, '\t');
      uintptr_t allele_idx_offset_base;
      if (!allele_idx_offsets) {
        allele_idx_offset_base = variant_uidx * 2;
      } else {
        allele_idx_offset_base = allele_idx_offsets[variant_uidx];
        cur_allele_ct = allele_idx_offsets[variant_uidx + 1] - allele_idx_offset_base;
      }
      const char* const* cur_alleles = &(allele_storage[allele_idx_offset_base]);
      if (allele_permute) {
        cur_allele_permute = &(allele_permute[allele_idx_offset_base]);
        ref_allele_idx = cur_allele_permute[0];
        alt1_allele_idx = cur_allele_permute[1];
      }
      if (!strequal_k_unsafe(cur_alleles[ref_allele_idx], ".")) {
        cswritep = strcpya(cswritep, cur_alleles[ref_allele_idx]);
      } else {
        *cswritep++ = output_missing_geno_char;
      }
      *cswritep++ = '\t';
      uint32_t alt_allele_written = 0;
      // alt1_allele_idx is kMissingAlleleCode when trim-alts removed all ALTs
      if ((alt1_allele_idx != kMissingAlleleCode) && ((!allele_presents) || IsSet(allele_presents, allele_idx_offset_base + alt1_allele_idx))) {
        if (!strequal_k_unsafe(cur_alleles[alt1_allele_idx], ".")) {
          cswritep = strcpya(cswritep, cur_alleles[alt1_allele_idx]);
        } else {
          *cswritep++ = output_missing_geno_char;
        }
        alt_allele_written = 1;
      }
      if (unlikely(Cswrite(cssp, &cswritep))) {
        goto WritePvarResortedInterval_ret_WRITE_FAIL;
      }
      for (uint32_t aidx = 2; aidx != cur_allele_ct; ++aidx) {
        const uint32_t write_aidx = cur_allele_permute? cur_allele_permute[aidx] : aidx;
        if (write_aidx == kMissingAlleleCode) {
          break;
        }
        if (allele_presents && (!IsSet(allele_presents, allele_idx_offset_base + write_aidx))) {
          continue;
        }
        if (alt_allele_written) {
          *cswritep++ = ',';
        }
        alt_allele_written = 1;
        cswritep = strcpya(cswritep, cur_alleles[write_aidx]);
        if (unlikely(Cswrite(cssp, &cswritep))) {
          goto WritePvarResortedInterval_ret_WRITE_FAIL;
        }
      }
      if (!alt_allele_written) {
        *cswritep++ = output_missing_geno_char;
      }

      if (write_qual) {
        *cswritep++ = '\t';
        if ((!qual_present) || (!IsSet(qual_present, variant_uidx))) {
          *cswritep++ = '.';
        } else {
          cswritep = ftoa_g(quals[variant_uidx], cswritep);
        }
      }

      if (write_filter) {
        *cswritep++ = '\t';
        if ((!filter_present) || (!IsSet(filter_present, variant_uidx))) {
          *cswritep++ = '.';
        } else if (!IsSet(filter_npass, variant_uidx)) {
          cswritep = strcpya_k(cswritep, "PASS");
        } else {
          cswritep = strcpya(cswritep, filter_storage[variant_uidx]);
        }
      }

      if (write_info) {
        *cswritep++ = '\t';
        char* info_start = cswritep;
        const uint32_t is_pr = all_nonref || (nonref_flags && IsSet(nonref_flags, variant_uidx));
        if (pvar_info_strs) {
          if (cur_allele_permute) {
            alleles_permuted = 0;
            for (uint32_t aidx = 0; aidx != cur_allele_ct; ++aidx) {
              if (cur_allele_permute[aidx] != aidx) {
                alleles_permuted = 1;
                break;
              }
            }
          }
          if (!alleles_permuted) {
            PvarInfoWrite(info_pr_flag_present, is_pr, pvar_info_strs[variant_idx - variant_idx_start], &cswritep);
          } else {
            reterr = PvarInfoPermuteWrite(cur_allele_permute, info_keys, info_keys_htable, variant_id, pvar_info_strs[variant_idx - variant_idx_start], info_keys_htable_size, cur_allele_ct, is_pr, &cswritep, info_allele_val_starts, info_allele_val_slens);
            if (unlikely(reterr)) {
              goto WritePvarResortedInterval_ret_1;
            }
          }
        } else {
          if (is_pr) {
            cswritep = strcpya_k(cswritep, "PR");
          } else {
            *cswritep++ = '.';
          }
        }
        if (ifcp) {
          InfoFromColsApply(ifcp, cur_allele_permute, variant_uidx, cur_allele_ct, info_start, &cswritep, info_allele_val_starts, info_allele_val_slens);
        }
      }

      if (write_cm) {
        *cswritep++ = '\t';
        if (!variant_cms) {
          *cswritep++ = '0';
        } else {
          cswritep = dtoa_g_p8(variant_cms[variant_uidx], cswritep);
        }
      }
      AppendBinaryEoln(&cswritep);
    }

  }
  while (0) {
  WritePvarResortedInterval_ret_WRITE_FAIL:
    reterr = kPglRetWriteFail;
    break;
  }
 WritePvarResortedInterval_ret_1:
  *cswritepp = cswritep;
  *chr_fo_idxp = chr_fo_idx;
  *chr_endp = chr_end;
  *chr_buf_blenp = chr_buf_blen;
  return reterr;
}

// allele_presents must be nullptr unless we're trimming alt alleles.
//
// The annoying part of this is handling a sequence of INFO strings that don't
// fit in memory; we use a multipass approach for that.  File creation,
// allocation of buffers, and generating the header line occurs directly in
// this function, while loading the next pvar_info_strs batch and writing the
// next .pvar line batch are one level down.
PglErr WritePvarResorted(const uintptr_t* variant_include, const ChrInfo* write_cip, const uint32_t* variant_bps, const char* const* variant_ids, const uintptr_t* allele_idx_offsets, const char* const* allele_storage, const uintptr_t* allele_presents, const AlleleCode* allele_permute, const uintptr_t* qual_present, const float* quals, const uintptr_t* filter_present, const uintptr_t* filter_npass, const char* const* filter_storage, const uintptr_t* nonref_flags, const char* pvar_info_reload, const double* variant_cms, const uint32_t* new_variant_idx_to_old, const char* const* info_keys, const uint32_t* info_keys_htable, const InfoFromCols* ifcp, const uint32_t* contig_lens, const uint32_t* chr_remap, uint32_t raw_variant_ct, uint32_t variant_ct, uint32_t max_allele_ct, uint32_t max_allele_slen, uintptr_t xheader_blen, InfoFlags info_flags, uint32_t nonref_flags_storage, uint32_t max_filter_slen, uint32_t info_reload_slen, uint32_t info_keys_htable_size, PvarPsamFlags pvar_psam_flags, char output_missing_geno_char, uint32_t write_info, uint32_t write_info_pr, uint32_t thread_ct, char* xheader, char* outname, char* outname_end) {
  unsigned char* bigstack_mark = g_bigstack_base;
  char* cswritep = nullptr;
  PglErr reterr = kPglRetSuccess;
  CompressStreamState css;
  TextStream pvar_reload_txs;
  PreinitCstream(&css);
  PreinitTextStream(&pvar_reload_txs);
  {
    const uint32_t max_chr_blen = GetMaxChrSlen(write_cip) + 1;
    // includes trailing tab
    char* chr_buf;

    if (unlikely(bigstack_alloc_c(max_chr_blen, &chr_buf))) {
      goto WritePvarResorted_ret_NOMEM;
    }
    const char** info_allele_val_starts = nullptr;
    uint32_t* info_allele_val_slens = nullptr;
    if (allele_permute && write_info) {
      if (unlikely(bigstack_alloc_kcp(max_allele_ct, &info_allele_val_starts) ||
                   bigstack_alloc_u32(max_allele_ct, &info_allele_val_slens))) {
        goto WritePvarResorted_ret_NOMEM;
      }
    }
    uintptr_t overflow_buf_size = kCompressStreamBlock + max_chr_blen + kMaxIdSlen + 512 + 2 * max_allele_slen + max_filter_slen + info_reload_slen;
    if (ifcp) {
      overflow_buf_size += ifcp->max_slen + 1;
    }
    if (overflow_buf_size < 2 * kCompressStreamBlock) {
      overflow_buf_size = 2 * kCompressStreamBlock;
    }
    const uint32_t output_zst = (pvar_psam_flags / kfPvarZs) & 1;
    reterr = InitCstreamAlloc(outname, 0, output_zst, thread_ct, overflow_buf_size, &css, &cswritep);
    if (unlikely(reterr)) {
      goto WritePvarResorted_ret_1;
    }
    const uint32_t raw_variant_ctl = BitCtToWordCt(raw_variant_ct);
    const uint32_t all_nonref = (nonref_flags_storage == 2);

    uint32_t write_filter = 0;
    if (pvar_psam_flags & kfPvarColFilter) {
      write_filter = 1;
    } else if ((pvar_psam_flags & kfPvarColMaybefilter) && filter_present) {
      write_filter = !IntersectionIsEmpty(variant_include, filter_present, raw_variant_ctl);
    }
    const uint32_t info_pr_flag_present = (info_flags / kfInfoPrFlagPresent) & 1;
    if (pvar_psam_flags & (kfPvarColXheader | kfPvarColVcfheader)) {
      reterr = PvarXheaderWrite(nullptr, write_cip, contig_lens, chr_remap, xheader_blen, (pvar_psam_flags / kfPvarColVcfheader) & 1, write_filter, write_info, write_info_pr && (!info_pr_flag_present), xheader, &css, &cswritep);
      if (unlikely(reterr)) {
        goto WritePvarResorted_ret_1;
      }
    }
    if (write_cip->chrset_source) {
      AppendChrsetLine(write_cip, &cswritep);
    }
    cswritep = strcpya_k(cswritep, "#CHROM\tPOS\tID\tREF\tALT");

    uint32_t write_qual = 0;
    if (pvar_psam_flags & kfPvarColQual) {
      write_qual = 1;
    } else if ((pvar_psam_flags & kfPvarColMaybequal) && qual_present) {
      write_qual = !IntersectionIsEmpty(variant_include, qual_present, raw_variant_ctl);
    }
    if (write_qual) {
      cswritep = strcpya_k(cswritep, "\tQUAL");
    }

    if (write_filter) {
      cswritep = strcpya_k(cswritep, "\tFILTER");
    }

    if (write_info) {
      cswritep = strcpya_k(cswritep, "\tINFO");
    }

    uint32_t write_cm = 0;
    if (pvar_psam_flags & kfPvarColCm) {
      write_cm = 1;
    } else if ((pvar_psam_flags & kfPvarColMaybecm) && variant_cms) {
      if (raw_variant_ct == variant_ct) {
        // nonzero_cm_present check was performed
        write_cm = 1;
      } else {
        uintptr_t variant_uidx_base = 0;
        uintptr_t cur_bits = variant_include[0];
        for (uint32_t variant_idx = 0; variant_idx != variant_ct; ++variant_idx) {
          const uintptr_t variant_uidx = BitIter1(variant_include, &variant_uidx_base, &cur_bits);
          if (variant_cms[variant_uidx] != 0.0) {
            write_cm = 1;
            break;
          }
        }
      }
    }
    if (write_cm) {
      cswritep = strcpya_k(cswritep, "\tCM");
    }
    AppendBinaryEoln(&cswritep);

    char** pvar_info_strs = nullptr;
    uint32_t* variant_order_in_shard = nullptr;
    const uint32_t info_reload_blen = info_reload_slen + 1;
    uint32_t batch_size = variant_ct;
    uint32_t batch_ct = 1;
    // Original algorithm for handling an INFO column too large to fit in
    // memory was to re-iterate through the .pvar/VCF many times, scraping only
    // the INFO entries needed for the current batch each time.
    // This was done because it reused existing INFO-reloading code, but
    // unfortunately it has a quadratic cost, and this matters since huge INFO
    // columns are pretty common (see e.g. gnomAD).  So it's time to rework
    // this.
    // New approach:
    // - If, knowing info_reload_slen, we know all relevant INFO strings will
    //   fit in 3/4 of remaining memory, fill pvar_info_strs upfront.
    // - Otherwise, scrape the INFO strings in order and append them to
    //   compressed temporary files, each sized to fit in remaining memory
    //   after decompression.  (If more than 240 shards are required, then we
    //   shard recursively to avoid having too many files open at once.)  Then
    //   process the shards in order.
    if (pvar_info_reload) {
      uintptr_t bytes_left = bigstack_left();
      // 1. array of uint64s, old_uidx in high bits, new_idx in low
      // 2. sort this
      // 3. extract new_idx sequence

      uint32_t decompress_thread_ct = 1;
      if (!output_zst) {
        decompress_thread_ct = thread_ct - 1;
        if (!decompress_thread_ct) {
          decompress_thread_ct = 1;
        }
      }
      unsigned char* bigstack_mark2 = g_bigstack_base;
      // Long line-length limit, because with e.g. "plink2 --vcf <filename>
      // --make-just-pvar", the VCF is simply reinterpreted as a .pvar even if
      // it's multisample.
      reterr = SizeAndInitTextStream(pvar_info_reload, bytes_left / 4, decompress_thread_ct, &pvar_reload_txs);
      if (unlikely(reterr)) {
        goto WritePvarResorted_ret_TSTREAM_FAIL;
      }

      uint32_t* old_variant_uidx_to_new = S_CAST(uint32_t*, bigstack_alloc_raw_rd(raw_variant_ct * sizeof(int32_t)));
      InvertU32Arr(new_variant_idx_to_old, raw_variant_ct, variant_ct, thread_ct, old_variant_uidx_to_new);

      const uintptr_t no_reload_bytes_left = bigstack_left();
      uint32_t single_variant_byte_ct = info_reload_blen + sizeof(intptr_t);
      // bugfix (2 Oct 2023): left term needs to be uintptr_t, not uint32_t
      if ((!g_debug_sort_vars_info_batch_size) && (S_CAST(uintptr_t, variant_ct) * single_variant_byte_ct + kCacheline <= no_reload_bytes_left)) {
        pvar_info_strs = S_CAST(char**, bigstack_alloc_raw_rd(batch_size * sizeof(intptr_t)));
        reterr = PvarInfoLoadAll(old_variant_uidx_to_new, variant_ct, &pvar_reload_txs, pvar_info_strs);
        if (unlikely(reterr)) {
          goto WritePvarResorted_ret_TSTREAM_FAIL;
        }
      } else {
        // bugfix: variant_order_in_shard wasn't accounted for, so each batch
        // overran the workspace (e.g. clobbering variant IDs).  Per variant,
        // PvarInfoReloadInterval() needs an old_variant_idx_map entry, later
        // overwritten by the INFO string, plus variant_order_in_shard and
        // pvar_info_strs entries.
        single_variant_byte_ct = MAXV(info_reload_blen, sizeof(int64_t)) + sizeof(int32_t) + sizeof(intptr_t);
        const uintptr_t expected_text_stream_alloc = MAXV(RoundUpPow2(info_reload_blen + kDecompressChunkSize, kCacheline), kTextStreamBlenFast + kDecompressChunkSize);
        if (unlikely(bytes_left < expected_text_stream_alloc + 2 * kCacheline + single_variant_byte_ct)) {
          goto WritePvarResorted_ret_NOMEM;
        }
        bytes_left -= expected_text_stream_alloc + 2 * kCacheline;
        if (S_CAST(uintptr_t, variant_ct) * single_variant_byte_ct > bytes_left) {
          batch_size = bytes_left / single_variant_byte_ct;
        }
        if (g_debug_sort_vars_info_batch_size && (g_debug_sort_vars_info_batch_size < batch_size)) {
          batch_size = g_debug_sort_vars_info_batch_size;
        }
        batch_ct = 1 + (variant_ct - 1) / batch_size;
        const uint32_t usual_zst_level = g_zst_level;
        g_zst_level = 1;
        reterr = PvarInfoSplitTmp(old_variant_uidx_to_new, variant_ct, batch_size, batch_ct, info_reload_blen, &pvar_reload_txs, outname, outname_end);
        if (unlikely(reterr)) {
          goto WritePvarResorted_ret_1;
        }
        g_zst_level = usual_zst_level;
      }
      if (unlikely(CleanupTextStream2(pvar_info_reload, &pvar_reload_txs, &reterr))) {
        goto WritePvarResorted_ret_1;
      }
      BigstackReset(bigstack_mark2);
      if (!pvar_info_strs) {
        if (batch_ct > kMaxPvarInfoTmp) {
          reterr = PvarInfoResplitTmp(new_variant_idx_to_old, variant_ct, batch_size, batch_ct, info_reload_blen, &pvar_reload_txs, outname, outname_end);
          if (unlikely(reterr)) {
            goto WritePvarResorted_ret_1;
          }
        }
        snprintf(outname_end, kMaxOutfnameExtBlen, ".info.tmp.0.zst");
        if (batch_ct <= kMaxPvarInfoTmp) {
          reterr = InitTextStream(outname, MAXV(info_reload_blen, kTextStreamBlenFast), 1, &pvar_reload_txs);
          if (unlikely(reterr)) {
            goto WritePvarResorted_ret_TSTREAM_FAIL_2;
          }
        } else {
          reterr = TextRetarget(outname, &pvar_reload_txs);
          if (unlikely(reterr)) {
            goto WritePvarResorted_ret_TSTREAM_FAIL_2;
          }
          if (unlikely(unlink(g_textbuf))) {
            logputs("\n");
            logerrprintfww("Error: Failed to delete %s : %s.\n", g_textbuf, strerror(errno));
            goto WritePvarResorted_ret_WRITE_FAIL;
          }
        }
        variant_order_in_shard = S_CAST(uint32_t*, bigstack_alloc_raw_rd(batch_size * sizeof(int32_t)));
        pvar_info_strs = S_CAST(char**, bigstack_alloc_raw_rd(batch_size * sizeof(intptr_t)));
      }
    }

    uint32_t variant_idx_start = 0;
    uint32_t chr_fo_idx = UINT32_MAX;
    uint32_t chr_end = 0;
    uint32_t chr_buf_blen = 0;
    uint32_t pct = 0;
    uint32_t next_print_variant_idx = (variant_ct + 99) / 100;
    fputs("0%", stdout);
    fflush(stdout);
    for (uint32_t batch_idx = 0; batch_idx != batch_ct; ++batch_idx) {
      if (variant_idx_start >= next_print_variant_idx) {
        if (pct > 10) {
          putc_unlocked('\b', stdout);
        }
        pct = (variant_idx_start * 100LLU) / variant_ct;
        printf("\b\b%u%%", pct++);
        fflush(stdout);
        next_print_variant_idx = (pct * S_CAST(uint64_t, variant_ct) + 99) / 100;
      }
      uint32_t variant_idx_end = MINV(variant_idx_start + batch_size, variant_ct);
      if (pvar_info_reload && variant_order_in_shard) {
        reterr = PvarInfoReloadInterval(new_variant_idx_to_old, variant_idx_start, variant_idx_end, &pvar_reload_txs, pvar_info_strs, variant_order_in_shard);
        if (unlikely(reterr)) {
          goto WritePvarResorted_ret_TSTREAM_FAIL;
        }
        const uint32_t fname_slen = S_CAST(uintptr_t, outname_end - outname) + strlen(outname_end);
        memcpy(g_textbuf, outname, fname_slen + 1);
        if (batch_idx + 1 < batch_ct) {
          char* write_iter = strcpya(outname_end, ".info.tmp.");
          write_iter = u32toa(batch_idx + 1, write_iter);
          strcpy_k(write_iter, ".zst");
          reterr = TextRetarget(outname, &pvar_reload_txs);
          if (unlikely(reterr)) {
            goto WritePvarResorted_ret_TSTREAM_FAIL_2;
          }
        }
        if (unlikely(unlink(g_textbuf))) {
          logputs("\n");
          logerrprintfww("Error: Failed to delete %s : %s.\n", g_textbuf, strerror(errno));
          goto WritePvarResorted_ret_WRITE_FAIL;
        }
      }
      reterr = WritePvarResortedInterval(write_cip, variant_bps, variant_ids, allele_idx_offsets, allele_storage, allele_presents, allele_permute, qual_present, quals, filter_present, filter_npass, filter_storage, nonref_flags, variant_cms, new_variant_idx_to_old, info_keys, info_keys_htable, ifcp, variant_idx_start, variant_idx_end, info_pr_flag_present, write_qual, write_filter, write_info, all_nonref, write_cm, info_keys_htable_size, output_missing_geno_char, pvar_info_strs, &css, &cswritep, &chr_fo_idx, &chr_end, &chr_buf_blen, chr_buf, info_allele_val_starts, info_allele_val_slens);
      if (unlikely(reterr)) {
        goto WritePvarResorted_ret_1;
      }
      variant_idx_start = variant_idx_end;
    }

    if (unlikely(CswriteCloseNull(&css, cswritep))) {
      goto WritePvarResorted_ret_WRITE_FAIL;
    }
    if (pct > 10) {
      putc_unlocked('\b', stdout);
    }
    fputs("\b\b", stdout);
  }
  while (0) {
  WritePvarResorted_ret_NOMEM:
    reterr = kPglRetNomem;
    break;
  WritePvarResorted_ret_TSTREAM_FAIL:
    logputs("\n");
    TextStreamErrPrint(pvar_info_reload, &pvar_reload_txs);
    break;
  WritePvarResorted_ret_TSTREAM_FAIL_2:
    logputs("\n");
    TextStreamErrPrint(outname, &pvar_reload_txs);
    break;
  WritePvarResorted_ret_WRITE_FAIL:
    reterr = kPglRetWriteFail;
    break;
  }
 WritePvarResorted_ret_1:
  CswriteCloseCond(&css, cswritep);
  CleanupTextStream2(pvar_info_reload, &pvar_reload_txs, &reterr);
  BigstackReset(bigstack_mark);
  return reterr;
}

PglErr MakePlink2Vsort(const uintptr_t* sample_include, const PedigreeIdInfo* piip, const uintptr_t* founder_info, const uintptr_t* sex_nm, const uintptr_t* sex_male, const PhenoCol* pheno_cols, const char* pheno_names, const uint32_t* new_sample_idx_to_old, const uintptr_t* variant_include, const uint32_t* variant_bps, const char* const* variant_ids, const uintptr_t* allele_idx_offsets, const char* const* allele_storage, const uintptr_t* allele_presents, const AlleleCode* allele_permute, const uintptr_t* pvar_qual_present, const float* pvar_quals, const uintptr_t* pvar_filter_present, const uintptr_t* pvar_filter_npass, const char* const* pvar_filter_storage, const char* pvar_info_reload, const double* variant_cms, const char* output_missing_pheno, const char* legacy_output_missing_pheno, const uint32_t* contig_lens, const char* rename_chrs_fname, const TwoColParams* update_chr_flag, const char* writer_ver, const char* zero_cluster_fname, const char* zero_cluster_phenoname, const FlipInfo* flip_info_ptr, const InfoFromCols* ifcp, uintptr_t xheader_blen, InfoFlags info_flags, uint32_t raw_sample_ct, uint32_t sample_ct, uint32_t male_ct, uint32_t nosex_ct, uint32_t pheno_ct, uintptr_t max_pheno_name_blen, uint32_t raw_variant_ct, uint32_t variant_ct, uint32_t max_allele_ct, uint32_t max_variant_id_slen, uint32_t max_allele_slen, uint32_t max_filter_slen, uint32_t info_reload_slen, char output_missing_geno_char, uint32_t max_thread_ct, uint32_t hard_call_thresh, uint32_t dosage_erase_thresh, MiscFlags misc_flags, MakePlink2Flags make_plink2_flags, uint32_t use_nsort, PvarPsamFlags pvar_psam_flags, uint32_t mendel_duos, ChrInfo* cip, char* xheader, ChrIdx* chr_idxs, PgenFileInfo* pgfip, PgenReader* simple_pgrp, char* outname, char* outname_end) {
  unsigned char* bigstack_mark = g_bigstack_base;
  uint32_t* chr_remap = nullptr;
  unsigned char* bigstack_end_mark = g_bigstack_end;
  PglErr reterr = kPglRetSuccess;
  {
    // Resort the variants.
    // 1. Apply --update-chr if necessary.
    // 2. Count number of remaining variants in each chromosome, then sort the
    //    chromosomes.
    // 3. Within each chromosome, sort by position.  Could add 0.5 for
    //    non-SNPs (not currently implemented)?  Could multithread this by
    //    chromosome, and/or use C++17 multithreaded sort, but INFO-reload is a
    //    much bigger bottleneck in practice.
    // 4. Scan for position ties, sort on ID (according to --sort-vars setting,
    //    defaults to natural-sort but can be ASCII).
    // 5. Fill new_variant_idx_to_old, free sort buffers.

    if (update_chr_flag) {
      if (!chr_idxs) {
        if (unlikely(BIGSTACK_ALLOC_X(ChrIdx, raw_variant_ct, &chr_idxs))) {
          goto MakePlink2Vsort_ret_NOMEM;
        }
        const uint32_t chr_ct = cip->chr_ct;
        uint32_t prev_end_vidx = 0;
        for (uint32_t chr_fo_idx = 0; chr_fo_idx != chr_ct; ++chr_fo_idx) {
          const uint32_t cur_end_vidx = cip->chr_fo_vidx_start[chr_fo_idx + 1];
          ChrIdx* chr_idxs_write_base = &(chr_idxs[prev_end_vidx]);
          const uint32_t vidx_ct = cur_end_vidx - prev_end_vidx;
          const ChrIdx cur_chr_idx = cip->chr_file_order[chr_fo_idx];
          for (uint32_t uii = 0; uii != vidx_ct; ++uii) {
            chr_idxs_write_base[uii] = cur_chr_idx;
          }
          prev_end_vidx = cur_end_vidx;
        }
      }
      reterr = UpdateChr(variant_include, variant_ids, update_chr_flag, raw_variant_ct, variant_ct, max_variant_id_slen, (misc_flags / kfMiscProhibitExtraChr) & 1, max_thread_ct, cip, chr_idxs);
      if (unlikely(reterr)) {
        goto MakePlink2Vsort_ret_1;
      }
    } else if (rename_chrs_fname) {
      if (unlikely(bigstack_alloc_u32(kChrRawEnd, &chr_remap))) {
        goto MakePlink2Vsort_ret_NOMEM;
      }
      const uint32_t orig_chr_code_end = cip->max_code + 1 + cip->name_ct;
      reterr = RenameChrs(rename_chrs_fname, variant_include, (misc_flags / kfMiscProhibitExtraChr & 1), variant_ct, cip, chr_idxs, chr_remap);
      if (unlikely(reterr)) {
        goto MakePlink2Vsort_ret_1;
      }
      if (contig_lens) {
        // --fa lengths are indexed by the original chromosome codes.
        uint32_t* new_contig_lens;
        if (unlikely(bigstack_calloc_u32(kChrRawEnd, &new_contig_lens))) {
          goto MakePlink2Vsort_ret_NOMEM;
        }
        for (uint32_t chr_idx = 0; chr_idx != orig_chr_code_end; ++chr_idx) {
          if (chr_remap[chr_idx] == chr_idx) {
            new_contig_lens[chr_idx] = contig_lens[chr_idx];
          }
        }
        // Renamed entries go second, since a rename target's old length is
        // stale.
        for (uint32_t chr_idx = 0; chr_idx != orig_chr_code_end; ++chr_idx) {
          if (chr_remap[chr_idx] != chr_idx) {
            new_contig_lens[chr_remap[chr_idx]] = contig_lens[chr_idx];
          }
        }
        contig_lens = new_contig_lens;
      }
    }

    // possible todo: put this in a "copy constructor" function
    ChrInfo write_chr_info;

    write_chr_info.haploid_mask = K_CAST(uintptr_t*, cip->haploid_mask);
    write_chr_info.nonstd_names = K_CAST(const char**, cip->nonstd_names);
    write_chr_info.nonstd_id_htable = K_CAST(uint32_t*, cip->nonstd_id_htable);
    write_chr_info.chrset_source = cip->chrset_source;
    memcpy(write_chr_info.chr_exclude, cip->chr_exclude, kChrExcludeWords * sizeof(intptr_t));
    STD_ARRAY_COPY(cip->xymt_codes, kChrOffsetCt, write_chr_info.xymt_codes);
    write_chr_info.max_numeric_code = cip->max_numeric_code;
    write_chr_info.max_code = cip->max_code;
    write_chr_info.autosome_ct = cip->autosome_ct;
    write_chr_info.zero_extra_chrs = cip->zero_extra_chrs;
    write_chr_info.name_ct = cip->name_ct;
    write_chr_info.incl_excl_name_stack = K_CAST(LlStr*, cip->incl_excl_name_stack);
    write_chr_info.is_include_stack = cip->is_include_stack;
    write_chr_info.output_encoding = cip->output_encoding;
    write_chr_info.output_infer = cip->output_infer;

    const uint32_t chr_code_end = cip->max_code + 1 + cip->name_ct;
    uint32_t* chr_idx_to_size;
    if (unlikely(bigstack_calloc_w(kChrMaskWords, &write_chr_info.chr_mask) ||
                 bigstack_alloc_u32(chr_code_end, &write_chr_info.chr_idx_to_foidx) ||
                 bigstack_end_calloc_u32(chr_code_end, &chr_idx_to_size))) {
      goto MakePlink2Vsort_ret_NOMEM;
    }
    SetAllU32Arr(chr_code_end, write_chr_info.chr_idx_to_foidx);
    if (chr_idxs) {
      uintptr_t variant_uidx_base = 0;
      uintptr_t cur_base = variant_include[0];
      for (uint32_t variant_idx = 0; variant_idx != variant_ct; ++variant_idx) {
        const uintptr_t variant_uidx = BitIter1(variant_include, &variant_uidx_base, &cur_base);
        chr_idx_to_size[chr_idxs[variant_uidx]] += 1;
      }
      for (uint32_t chr_idx = 0; chr_idx != chr_code_end; ++chr_idx) {
        if (chr_idx_to_size[chr_idx]) {
          SetBit(chr_idx, write_chr_info.chr_mask);
        }
      }
      // bugfix: chr_file_order is invalid
    } else {
      const uint32_t* chr_fo_vidx_start = cip->chr_fo_vidx_start;
      const uint32_t orig_chr_ct = cip->chr_ct;
      uint32_t vidx_start = 0;
      for (uint32_t chr_fo_idx = 0; chr_fo_idx != orig_chr_ct; ++chr_fo_idx) {
        const uint32_t vidx_end = chr_fo_vidx_start[chr_fo_idx + 1];
        const uint32_t chr_idx = cip->chr_file_order[chr_fo_idx];
        chr_idx_to_size[chr_idx] = PopcountBitRange(variant_include, vidx_start, vidx_end);
        if (chr_idx_to_size[chr_idx]) {
          SetBit(chr_idx, write_chr_info.chr_mask);
        }
        vidx_start = vidx_end;
      }
    }
    if (unlikely(SortChr(cip, chr_idx_to_size, use_nsort, &write_chr_info))) {
      goto MakePlink2Vsort_ret_NOMEM;
    }

    uint32_t* new_variant_idx_to_old;

    // pos_vidx_sort_buf has variant_bp in high bits, variant_uidx in low
    uint64_t* pos_vidx_sort_buf;
    if (unlikely(bigstack_alloc_u32(variant_ct, &new_variant_idx_to_old) ||
                 bigstack_alloc_u64(variant_ct + 1, &pos_vidx_sort_buf))) {
      goto MakePlink2Vsort_ret_NOMEM;
    }
    pos_vidx_sort_buf[variant_ct] = ~0LLU;
    const uint32_t new_chr_ct = write_chr_info.chr_ct;
    if (chr_idxs) {
      uint32_t* next_write_vidxs;
      if (unlikely(bigstack_alloc_u32(chr_code_end, &next_write_vidxs))) {
        goto MakePlink2Vsort_ret_NOMEM;
      }
      for (uint32_t new_chr_fo_idx = 0; new_chr_fo_idx != new_chr_ct; ++new_chr_fo_idx) {
        const uint32_t chr_idx = write_chr_info.chr_file_order[new_chr_fo_idx];
        next_write_vidxs[chr_idx] = write_chr_info.chr_fo_vidx_start[new_chr_fo_idx];
      }
      uintptr_t variant_uidx_base = 0;
      uintptr_t cur_bits = variant_include[0];
      for (uint32_t variant_idx = 0; variant_idx != variant_ct; ++variant_idx) {
        const uintptr_t variant_uidx = BitIter1(variant_include, &variant_uidx_base, &cur_bits);
        const uint32_t chr_idx = chr_idxs[variant_uidx];
        const uint32_t write_vidx = next_write_vidxs[chr_idx];
        pos_vidx_sort_buf[write_vidx] = (S_CAST(uint64_t, variant_bps[variant_uidx]) << 32) | variant_uidx;
        next_write_vidxs[chr_idx] += 1;
      }
      BigstackReset(next_write_vidxs);
    } else {
      uint32_t old_chr_fo_idx = UINT32_MAX;
      uint32_t chr_end = 0;
      uintptr_t variant_uidx_base = 0;
      uintptr_t cur_bits = variant_include[0];
      uint32_t chr_idx = 0;
      uint32_t write_vidx = 0;
      for (uint32_t variant_idx = 0; variant_idx != variant_ct; ++variant_idx, ++write_vidx) {
        const uint32_t variant_uidx = BitIter1(variant_include, &variant_uidx_base, &cur_bits);
        if (variant_uidx >= chr_end) {
          do {
            ++old_chr_fo_idx;
            chr_end = cip->chr_fo_vidx_start[old_chr_fo_idx + 1];
          } while (variant_uidx >= chr_end);
          chr_idx = cip->chr_file_order[old_chr_fo_idx];
          // bugfix (8 Sep 2018): write_vidx was set to the wrong value here
          const uint32_t new_chr_fo_idx = write_chr_info.chr_idx_to_foidx[chr_idx];
          write_vidx = write_chr_info.chr_fo_vidx_start[new_chr_fo_idx];
        }
        pos_vidx_sort_buf[write_vidx] = (S_CAST(uint64_t, variant_bps[variant_uidx]) << 32) | variant_uidx;
      }
    }

    StrSortIndexedDeref* same_pos_sort_buf = R_CAST(StrSortIndexedDeref*, g_bigstack_base);
    const uintptr_t same_pos_sort_buf_size = bigstack_left() / sizeof(StrSortIndexedDeref);

    uint32_t vidx_start = 0;
    uint32_t* new_variant_idx_to_old_iter = new_variant_idx_to_old;
    for (uint32_t new_chr_fo_idx = 0; new_chr_fo_idx != new_chr_ct; ++new_chr_fo_idx) {
      const uint32_t vidx_end = write_chr_info.chr_fo_vidx_start[new_chr_fo_idx + 1];
      const uint32_t chr_size = vidx_end - vidx_start;
      const uint64_t post_entry = pos_vidx_sort_buf[vidx_end];
      pos_vidx_sort_buf[vidx_end] = ~0LLU;  // simplify end-of-chromosome logic
      uint64_t* pos_vidx_sort_chr = &(pos_vidx_sort_buf[vidx_start]);
      STD_SORT_PAR_UNSEQ(chr_size, u64cmp, pos_vidx_sort_chr);
      uint32_t prev_pos = pos_vidx_sort_chr[0] >> 32;
      uint32_t prev_variant_uidx = S_CAST(uint32_t, pos_vidx_sort_chr[0]);
      uint32_t prev_cidx = 0;
      uint32_t cidx = 1;
      // is chr_size == 0 possible here?  document if this code is revisited.
      for (; cidx < chr_size; ++cidx) {
        uint64_t cur_entry = pos_vidx_sort_chr[cidx];
        uint32_t cur_pos = cur_entry >> 32;
        if (cur_pos == prev_pos) {
          same_pos_sort_buf[0].strptr = variant_ids[prev_variant_uidx];
          same_pos_sort_buf[0].orig_idx = prev_variant_uidx;
          uint32_t equal_pos_ct = 1;
          const uint64_t* pos_vidx_sort_chr2 = &(pos_vidx_sort_chr[prev_cidx]);
          do {
            if (unlikely(equal_pos_ct >= same_pos_sort_buf_size)) {
              goto MakePlink2Vsort_ret_NOMEM;
            }
            const uint32_t variant_uidx = S_CAST(uint32_t, cur_entry);
            same_pos_sort_buf[equal_pos_ct].strptr = variant_ids[variant_uidx];
            same_pos_sort_buf[equal_pos_ct].orig_idx = variant_uidx;
            cur_entry = pos_vidx_sort_chr2[++equal_pos_ct];
            cur_pos = cur_entry >> 32;
          } while (cur_pos == prev_pos);
          StrptrArrSortMain(equal_pos_ct, 1, use_nsort, same_pos_sort_buf);
          for (uint32_t equal_pos_idx = 0; equal_pos_idx != equal_pos_ct; ++equal_pos_idx) {
            *new_variant_idx_to_old_iter++ = same_pos_sort_buf[equal_pos_idx].orig_idx;
          }
          cidx += equal_pos_ct - 1;
        } else {
          *new_variant_idx_to_old_iter++ = prev_variant_uidx;
        }
        prev_pos = cur_pos;
        prev_cidx = cidx;
        prev_variant_uidx = S_CAST(uint32_t, cur_entry);
      }
      if (cidx == chr_size) {
        // if [cidx - 1] is part of an identical-bp batch, cidx will actually
        // be chr_size + 1 after loop exit.  It's equal to chr_size iff we
        // haven't written the last entry to new_variant_idx_to_old[].
        *new_variant_idx_to_old_iter++ = prev_variant_uidx;
      }
      vidx_start = vidx_end;
      pos_vidx_sort_buf[vidx_end] = post_entry;
    }
    BigstackReset(pos_vidx_sort_buf);

    if (make_plink2_flags & kfMakeBim) {
      const uint32_t bim_zst = (make_plink2_flags / kfMakeBimZs) & 1;
      OutnameZstSet(".bim", bim_zst, outname_end);
      logprintfww5("Writing %s ... ", outname);
      fflush(stdout);

      reterr = WriteBimResorted(outname, &write_chr_info, variant_bps, variant_ids, allele_idx_offsets, allele_storage, allele_presents, allele_permute, variant_cms, new_variant_idx_to_old, variant_ct, max_allele_slen, bim_zst, output_missing_geno_char, max_thread_ct);
      if (unlikely(reterr)) {
        goto MakePlink2Vsort_ret_1;
      }
      logputs("done.\n");
    }
    if (make_plink2_flags & kfMakePvar) {
      uintptr_t* nonref_flags = PgrGetNonrefFlags(simple_pgrp);
      uint32_t nonref_flags_storage = 3;
      if (!nonref_flags) {
        nonref_flags_storage = (PgrGetGflags(simple_pgrp) & kfPgenGlobalAllNonref)? 2 : 1;
      }
      uint32_t write_info;
      uint32_t write_info_pr;
      if (unlikely(PvarInfoWriteStatus(variant_include, nonref_flags, raw_variant_ct, info_flags, nonref_flags_storage, pvar_psam_flags, ifcp != nullptr, &pvar_info_reload, &write_info, &write_info_pr))) {
        logerrputs("Error: Conflicting INFO/PR definitions.  Either fix all REF alleles so that the\n\"provisional reference\" flag is no longer needed, or remove/rename the other\nuse of the INFO/PR key.\n");
        goto MakePlink2Vsort_ret_INCONSISTENT_INPUT;
      }

      uint32_t info_has_g_key = 0;
      const char* const* info_keys = nullptr;
      uint32_t info_key_ct = 0;
      uint32_t* info_keys_htable = nullptr;
      uint32_t info_keys_htable_size = 0;
      if (pvar_info_reload) {
        reterr = ParseInfoHeader(xheader, xheader_blen, &info_has_g_key, &info_keys, &info_key_ct, &info_keys_htable, &info_keys_htable_size);
        if (reterr) {
          goto MakePlink2Vsort_ret_1;
        }
        if (info_has_g_key && allele_permute) {
          logerrputs("Warning: INFO key(s) with Number=G present; " PROG_NAME_STR " does not try to update the\ncorresponding value(s) when alleles are permuted, or variants are split or\njoined.  You may want to remove or redo these annotations.\n");
        }
      }
      OutnameZstSet(".pvar", pvar_psam_flags & kfPvarZs, outname_end);
      logprintfww5("Writing %s ... ", outname);
      fflush(stdout);
      reterr = WritePvarResorted(variant_include, &write_chr_info, variant_bps, variant_ids, allele_idx_offsets, allele_storage, allele_presents, allele_permute, pvar_qual_present, pvar_quals, pvar_filter_present, pvar_filter_npass, pvar_filter_storage, PgrGetNonrefFlags(simple_pgrp), pvar_info_reload, variant_cms, new_variant_idx_to_old, info_keys, info_keys_htable, ifcp, contig_lens, chr_remap, raw_variant_ct, variant_ct, max_allele_ct, max_allele_slen, xheader_blen, info_flags, nonref_flags_storage, max_filter_slen, info_reload_slen, info_keys_htable_size, pvar_psam_flags, output_missing_geno_char, write_info, write_info_pr, max_thread_ct, xheader, outname, outname_end);
      if (unlikely(reterr)) {
        goto MakePlink2Vsort_ret_1;
      }
      logputs("done.\n");
    }
    if (make_plink2_flags & kfMakeFam) {
      snprintf(outname_end, kMaxOutfnameExtBlen, ".fam");
      logprintfww5("Writing %s ... ", outname);
      fflush(stdout);
      reterr = WriteFam(outname, sample_include, piip, sex_nm, sex_male, pheno_cols, new_sample_idx_to_old, legacy_output_missing_pheno, sample_ct, pheno_ct, '\t');
      if (unlikely(reterr)) {
        goto MakePlink2Vsort_ret_1;
      }
      logputs("done.\n");
    }
    if (make_plink2_flags & kfMakePsam) {
      snprintf(outname_end, kMaxOutfnameExtBlen, ".psam");
      logprintfww5("Writing %s ... ", outname);
      fflush(stdout);
      reterr = WritePsam(outname, sample_include, &(piip->sii), &(piip->parental_id_info), sex_nm, sex_male, pheno_cols, pheno_names, new_sample_idx_to_old, output_missing_pheno, sample_ct, pheno_ct, max_pheno_name_blen, pvar_psam_flags, 0);
      if (unlikely(reterr)) {
        goto MakePlink2Vsort_ret_1;
      }
      logputs("done.\n");
    }
    if (make_plink2_flags & (kfMakeBed | kfMakePgen)) {
      // boilerplate from start of MakePlink2NoVsort()
      if (make_plink2_flags & kfMakePlink2MMask) {
        logerrputs("Error: --make-bed/--make-[b]pgen multiallelics= is currently under development.\n");
        reterr = kPglRetNotYetSupported;
        goto MakePlink2Vsort_ret_1;
      }
      MakeCommon mc;
      mc.plink2_write_flags = kfPlink2Write0;
      mc.raw_sample_ct = raw_sample_ct;
      mc.sample_ct = sample_ct;
      mc.male_ct = male_ct;
      mc.female_ct = sample_ct - male_ct - nosex_ct;
      PreinitFamilyInfo(&mc.family_info);
      uintptr_t* sex_female_collapsed = nullptr;
      if (make_plink2_flags & (kfMakePlink2SetInvalidHaploidMissing | kfMakePlink2SetMeMissing | kfMakePlink2FillMissingWithRef)) {
        const uint32_t sample_ctv = BitCtToVecCt(sample_ct);
        const uint32_t sample_ctl = BitCtToWordCt(sample_ct);
        if (unlikely(bigstack_alloc_w(sample_ctv * kWordsPerVec, &sex_female_collapsed) ||
                     bigstack_alloc_w(sample_ctv * kWordsPerVec, &mc.sex_female_collapsed_interleaved) ||
                     bigstack_alloc_w(sample_ctv * kWordsPerVec, &mc.sex_male_collapsed) ||
                     bigstack_alloc_w(sample_ctv * kWordsPerVec, &mc.sex_male_collapsed_interleaved))) {
          goto MakePlink2Vsort_ret_NOMEM;
        }
        CopyBitarrSubset(sex_male, sample_include, sample_ct, mc.sex_male_collapsed);
        ZeroTrailingWords(sample_ctl, mc.sex_male_collapsed);

        CopyBitarrSubset(sex_nm, sample_include, sample_ct, sex_female_collapsed);
        BitvecInvmask(mc.sex_male_collapsed, sample_ctl, sex_female_collapsed);
        ZeroTrailingWords(sample_ctl, sex_female_collapsed);
        if (new_sample_idx_to_old) {
          // the sex masks are applied after the sample permutation, so they
          // must be in output order
          ZeroWArr(sample_ctl, mc.sex_male_collapsed);
          ZeroWArr(sample_ctl, sex_female_collapsed);
          for (uint32_t new_sample_idx = 0; new_sample_idx != sample_ct; ++new_sample_idx) {
            const uint32_t old_sample_uidx = new_sample_idx_to_old[new_sample_idx];
            if (IsSet(sex_male, old_sample_uidx)) {
              SetBit(new_sample_idx, mc.sex_male_collapsed);
            } else if (IsSet(sex_nm, old_sample_uidx)) {
              SetBit(new_sample_idx, sex_female_collapsed);
            }
          }
        }
        FillInterleavedMaskVec(sex_female_collapsed, sample_ctv, mc.sex_female_collapsed_interleaved);

        if (make_plink2_flags & (kfMakePlink2SetInvalidHaploidMissing | kfMakePlink2SetMeMissing)) {
          FillInterleavedMaskVec(mc.sex_male_collapsed, sample_ctv, mc.sex_male_collapsed_interleaved);
          if (make_plink2_flags & kfMakePlink2SetInvalidHaploidMissing) {
            mc.plink2_write_flags |= kfPlink2WriteSetInvalidHaploidMissing;
          } else {
            assert(make_plink2_flags & kfMakePlink2SetMeMissing);
            mc.plink2_write_flags |= kfPlink2WriteSetMeMissing;
            if (new_sample_idx_to_old) {
              logerrputs("Error: --indiv-sort + --set-me-missing is not implemented yet; split this\nacross two runs for now.\n");
              reterr = kPglRetNotYetSupported;
              goto MakePlink2Vsort_ret_1;
            }
            reterr = GetTriosAndFamilies(sample_include, piip, founder_info, sex_nm, sex_male, raw_sample_ct, mendel_duos? kfTrioDuos : kfTrio0, &sample_ct, nullptr, &mc.family_info);
            if (unlikely(reterr)) {
              goto MakePlink2Vsort_ret_1;
            }
          }
        } else {
          BigstackReset(mc.sex_male_collapsed);
          mc.sex_male_collapsed = nullptr;
          mc.sex_male_collapsed_interleaved = nullptr;
        }
      } else {
        // defensive
        mc.sex_male_collapsed = nullptr;
        mc.sex_male_collapsed_interleaved = nullptr;
        mc.sex_female_collapsed_interleaved = nullptr;
      }
      if (make_plink2_flags & kfMakePlink2SetMixedMtMissing) {
        mc.plink2_write_flags |= kfPlink2WriteSetMixedMtMissing;
      }
      if (make_plink2_flags & kfMakePlink2FillMissingWithRef) {
        mc.plink2_write_flags |= kfPlink2WriteFillMissingWithRef;
      }
      mc.cip = &write_chr_info;
      const uint32_t trim_alts = (make_plink2_flags / kfMakePlink2TrimAlts) & 1;
      const uintptr_t* write_allele_idx_offsets = nullptr;
      if (allele_idx_offsets) {
        if ((variant_ct < raw_variant_ct) || new_variant_idx_to_old || trim_alts) {
          uintptr_t* new_allele_idx_offsets;
          if (unlikely(bigstack_alloc_w(variant_ct + 1, &new_allele_idx_offsets))) {
            goto MakePlink2Vsort_ret_NOMEM;
          }
          const uintptr_t final_offset = InitWriteAlleleIdxOffsets(variant_include, allele_idx_offsets, trim_alts? allele_permute : nullptr, new_variant_idx_to_old, variant_ct, new_allele_idx_offsets);
          if (final_offset != 2 * variant_ct) {
            new_allele_idx_offsets[variant_ct] = final_offset;
            write_allele_idx_offsets = new_allele_idx_offsets;
          } else {
            BigstackReset(new_allele_idx_offsets);
          }
        } else {
          write_allele_idx_offsets = allele_idx_offsets;
        }
      }
      mc.write_allele_permute = allele_permute;
      if (allele_permute) {
        // multiallelic split/join prohibited during command-line parsing
        if (new_variant_idx_to_old || (variant_ct < raw_variant_ct) || trim_alts) {
          // might want inner loop to map variant uidx -> idx instead
          const uintptr_t write_total_allele_ct = write_allele_idx_offsets? write_allele_idx_offsets[variant_ct] : (variant_ct * 2);
          AlleleCode* write_allele_permute;
          if (unlikely(bigstack_alloc_ac(write_total_allele_ct, &write_allele_permute))) {
            goto MakePlink2Vsort_ret_NOMEM;
          }
          FillAllelePermuteSubset(allele_permute, variant_include, allele_idx_offsets, write_allele_idx_offsets, new_variant_idx_to_old, variant_ct, write_allele_permute);
          mc.write_allele_permute = write_allele_permute;
        }
      }
      if (flip_info_ptr->subset_fname) {
        reterr = FlipSubsetInit(sample_include, new_sample_idx_to_old, &(piip->sii), variant_include, new_variant_idx_to_old, variant_ids, allele_permute, allele_idx_offsets, write_allele_idx_offsets, allele_storage, flip_info_ptr, raw_sample_ct, sample_ct, raw_variant_ct, variant_ct, max_variant_id_slen, max_thread_ct, &mc.flip_subset_samples_interleaved, &mc.flip_subset_samples, &mc.flip_subset_variants, &mc.flip_subset_permute);
        if (unlikely(reterr)) {
          goto MakePlink2Vsort_ret_1;
        }
      } else {
        mc.flip_subset_samples = nullptr;
        mc.flip_subset_samples_interleaved = nullptr;
        mc.flip_subset_variants = nullptr;
        mc.flip_subset_permute = nullptr;
      }
      if (zero_cluster_fname) {
        reterr = ZeroClusterInit(sample_include, new_sample_idx_to_old, pheno_cols, pheno_names, variant_include, new_variant_idx_to_old, variant_ids, zero_cluster_fname, zero_cluster_phenoname, raw_sample_ct, sample_ct, pheno_ct, max_pheno_name_blen, raw_variant_ct, variant_ct, max_variant_id_slen, max_thread_ct, &mc.zero_cluster_entries, &mc.zero_cluster_interleaved_masks, &mc.zero_cluster_bitmasks, &mc.zero_cluster_entry_ct);
        if (unlikely(reterr)) {
          goto MakePlink2Vsort_ret_1;
        }
      } else {
        mc.zero_cluster_entries = nullptr;
        mc.zero_cluster_interleaved_masks = nullptr;
        mc.zero_cluster_bitmasks = nullptr;
        mc.zero_cluster_entry_ct = 0;
      }
      reterr = MakePgenRobust(sample_include, new_sample_idx_to_old, variant_include, allele_idx_offsets, write_allele_idx_offsets, allele_storage, new_variant_idx_to_old, sex_female_collapsed, writer_ver, raw_variant_ct, variant_ct, variant_ct, max_allele_ct, hard_call_thresh, dosage_erase_thresh, max_thread_ct, make_plink2_flags, &mc, pgfip, simple_pgrp, outname, outname_end);
      if (unlikely(reterr)) {
        goto MakePlink2Vsort_ret_1;
      }
    }
  }
  while (0) {
  MakePlink2Vsort_ret_NOMEM:
    reterr = kPglRetNomem;
    break;
  MakePlink2Vsort_ret_INCONSISTENT_INPUT:
    reterr = kPglRetInconsistentInput;
    break;
  }
 MakePlink2Vsort_ret_1:
  BigstackDoubleReset(bigstack_mark, bigstack_end_mark);
  return reterr;
}

PglErr SampleSortFileMap(const uintptr_t* sample_include, const SampleIdInfo* siip, const char* sample_sort_fname, uint32_t raw_sample_ct, uint32_t sample_ct, uint32_t** new_sample_idx_to_old_ptr) {
  // assumes sample_ct >= 2 (enforced by caller)
  // return strbox is not collapsed
  unsigned char* bigstack_mark = g_bigstack_base;
  uintptr_t line_idx = 0;
  PglErr reterr = kPglRetSuccess;
  TextStream txs;
  PreinitTextStream(&txs);
  {
    char* idbuf;
    uintptr_t* already_seen;
    if (unlikely(bigstack_alloc_u32(raw_sample_ct, new_sample_idx_to_old_ptr) ||
                 bigstack_alloc_c(siip->max_sample_id_blen + siip->max_sid_blen, &idbuf) ||
                 bigstack_calloc_w(BitCtToWordCt(raw_sample_ct), &already_seen))) {
      goto SampleSortFileMap_ret_NOMEM;
    }

    uint32_t max_line_blen;
    if (unlikely(StandardizeMaxLineBlen(bigstack_left() - (bigstack_left() / 4), &max_line_blen))) {
      goto SampleSortFileMap_ret_NOMEM;
    }
    char* line_start;
    XidMode xid_mode;
    reterr = OpenAndLoadXidHeader(sample_sort_fname, "indiv-sort", (siip->sids || (siip->flags & kfSampleIdStrictSid0))? kfXidHeader0 : kfXidHeaderIgnoreSid, max_line_blen, &txs, &xid_mode, &line_idx, &line_start);
    if (unlikely(reterr)) {
      if (reterr == kPglRetEof) {
        logerrputs("Error: --indiv-sort file is empty.\n");
        goto SampleSortFileMap_ret_MALFORMED_INPUT;
      }
      goto SampleSortFileMap_ret_TSTREAM_XID_FAIL;
    }
    uint32_t* xid_map;
    char* sorted_xidbox;
    uintptr_t max_xid_blen;
    reterr = SortedXidboxInitAlloc(sample_include, siip, sample_ct, xid_mode, 0, &sorted_xidbox, &xid_map, &max_xid_blen);
    if (unlikely(reterr)) {
      goto SampleSortFileMap_ret_1;
    }
    uint32_t* new_sample_idx_to_old_iter = *new_sample_idx_to_old_ptr;
    if (*line_start == '#') {
      ++line_idx;
      line_start = TextGet(&txs);
    }
    for (; line_start; ++line_idx, line_start = TextGet(&txs)) {
      if (unlikely(line_start[0] == '#')) {
        snprintf(g_logbuf, kLogbufSize, "Error: Line %" PRIuPTR " of --indiv-sort file starts with a '#'. (This is only permitted before the first nonheader line, and if a #FID/IID header line is present it must denote the end of the header block.)\n", line_idx);
        goto SampleSortFileMap_ret_MALFORMED_INPUT_WW;
      }
      const char* linebuf_iter = line_start;
      uint32_t sample_uidx;
      if (!SortedXidboxReadFind(sorted_xidbox, xid_map, max_xid_blen, sample_ct, 0, xid_mode, &linebuf_iter, &sample_uidx, idbuf)) {
        if (unlikely(IsSet(already_seen, sample_uidx))) {
          TabsToSpaces(idbuf);
          snprintf(g_logbuf, kLogbufSize, "Error: Duplicate sample ID \"%s\" in --indiv-sort file.\n", idbuf);
          goto SampleSortFileMap_ret_MALFORMED_INPUT_WW;
        }
        SetBit(sample_uidx, already_seen);
        *new_sample_idx_to_old_iter++ = sample_uidx;
      } else if (unlikely(!linebuf_iter)) {
        goto SampleSortFileMap_ret_MISSING_TOKENS;
      }
    }
    if (unlikely(TextStreamErrcode2(&txs, &reterr))) {
      goto SampleSortFileMap_ret_TSTREAM_FAIL;
    }
    if (unlikely(S_CAST(uintptr_t, new_sample_idx_to_old_iter - (*new_sample_idx_to_old_ptr)) != sample_ct)) {
      logerrputs("Error: --indiv-sort file does not contain all loaded sample IDs.\n");
      goto SampleSortFileMap_ret_INCONSISTENT_INPUT;
    }
    bigstack_mark = R_CAST(unsigned char*, idbuf);
  }
  while (0) {
  SampleSortFileMap_ret_NOMEM:
    reterr = kPglRetNomem;
    break;
  SampleSortFileMap_ret_MALFORMED_INPUT_WW:
    WordWrapB(0);
    logerrputsb();
  SampleSortFileMap_ret_MALFORMED_INPUT:
    reterr = kPglRetMalformedInput;
    break;
  SampleSortFileMap_ret_TSTREAM_XID_FAIL:
    if (!TextStreamErrcode(&txs)) {
      break;
    }
  SampleSortFileMap_ret_TSTREAM_FAIL:
    TextStreamErrPrint("--indiv-sort file", &txs);
    break;
  SampleSortFileMap_ret_MISSING_TOKENS:
    logerrprintf("Error: Line %" PRIuPTR " of --indiv-sort file has fewer tokens than expected.\n", line_idx);
  SampleSortFileMap_ret_INCONSISTENT_INPUT:
    reterr = kPglRetInconsistentInput;
    break;
  }
 SampleSortFileMap_ret_1:
  CleanupTextStream2("--indiv-sort file", &txs, &reterr);
  BigstackReset(bigstack_mark);
  return reterr;
}

typedef struct LoadSampleMissingCtsCtxStruct {
  const uintptr_t* variant_include;
  const ChrInfo* cip;
  const uintptr_t* sex_male;
  const uintptr_t* y_include;
  uint32_t raw_sample_ct;

  PgenReader** pgr_ptrs;
  uintptr_t** genovecs;
  uint32_t* read_variant_uidx_starts;
  uint32_t cur_block_size;

  uintptr_t** missing_hc_acc1;
  uintptr_t** missing_dosage_acc1;
  uintptr_t** hethap_acc1;

  // raregenos and difflist_sample_id_bufs are non-null iff sparse records on
  // diploid chromosomes are read as difflists, which is only done when
  // dosage-missingness is not needed.  See DifflistMissingIncr().
  uint32_t max_difflist_len;
  uintptr_t** raregenos;
  uint32_t** difflist_sample_id_bufs;
  uint32_t** sparse_missing_cts;

  uint64_t err_info;
} LoadSampleMissingCtsCtx;

THREAD_FUNC_DECL LoadSampleMissingCtsThread(void* raw_arg) {
  ThreadGroupFuncArg* arg = S_CAST(ThreadGroupFuncArg*, raw_arg);
  const uintptr_t tidx = arg->tidx;
  LoadSampleMissingCtsCtx* ctx = S_CAST(LoadSampleMissingCtsCtx*, arg->sharedp->context);

  const uintptr_t* variant_include = ctx->variant_include;
  const ChrInfo* cip = ctx->cip;
  const uintptr_t* sex_male = ctx->sex_male;
  const uintptr_t* y_include = ctx->y_include;
  const uint32_t raw_sample_ct = ctx->raw_sample_ct;
  const uint32_t raw_sample_ctaw = BitCtToAlignedWordCt(raw_sample_ct);
  const uint32_t acc1_vec_ct = BitCtToVecCt(raw_sample_ct);
  const uint32_t acc4_vec_ct = acc1_vec_ct * 4;
  const uint32_t acc8_vec_ct = acc1_vec_ct * 8;
  const uint32_t calc_thread_ct = GetThreadCt(arg->sharedp);
  const uint32_t x_code = cip->xymt_codes[kChrOffsetX];
  const uint32_t y_code = cip->xymt_codes[kChrOffsetY];
  uintptr_t* genovec_buf = ctx->genovecs[tidx];
  uintptr_t* missing_hc_acc1 = ctx->missing_hc_acc1[tidx];
  ZeroWArr(acc1_vec_ct * kWordsPerVec * 45, missing_hc_acc1);
  VecW* missing_hc_acc4 = &(R_CAST(VecW*, missing_hc_acc1)[acc1_vec_ct]);
  VecW* missing_hc_acc8 = &(missing_hc_acc4[acc4_vec_ct]);
  VecW* missing_hc_acc32 = &(missing_hc_acc8[acc8_vec_ct]);
  uintptr_t* missing_dosage_acc1 = nullptr;
  VecW* missing_dosage_acc4 = nullptr;
  VecW* missing_dosage_acc8 = nullptr;
  VecW* missing_dosage_acc32 = nullptr;
  if (ctx->missing_dosage_acc1) {
    missing_dosage_acc1 = ctx->missing_dosage_acc1[tidx];
    ZeroWArr(acc1_vec_ct * kWordsPerVec * 45, missing_dosage_acc1);
    missing_dosage_acc4 = &(R_CAST(VecW*, missing_dosage_acc1)[acc1_vec_ct]);
    missing_dosage_acc8 = &(missing_dosage_acc4[acc4_vec_ct]);
    missing_dosage_acc32 = &(missing_dosage_acc8[acc8_vec_ct]);
  }
  // could make this optional
  // (could technically make missing_hc optional too...)
  uintptr_t* hethap_acc1 = ctx->hethap_acc1[tidx];
  ZeroWArr(acc1_vec_ct * kWordsPerVec * 45, hethap_acc1);
  VecW* hethap_acc4 = &(R_CAST(VecW*, hethap_acc1)[acc1_vec_ct]);
  VecW* hethap_acc8 = &(hethap_acc4[acc4_vec_ct]);
  VecW* hethap_acc32 = &(hethap_acc8[acc8_vec_ct]);
  uint32_t all_ct_rem15 = 15;
  uint32_t all_ct_rem255d15 = 17;
  uint32_t hap_ct_rem15 = 15;
  uint32_t hap_ct_rem255d15 = 17;
  const uint32_t difflist_ok = (ctx->raregenos != nullptr);
  const uint32_t max_difflist_len = ctx->max_difflist_len;
  uintptr_t* raregeno = nullptr;
  uint32_t* difflist_sample_ids = nullptr;
  uint32_t* sparse_missing_cts = nullptr;
  if (difflist_ok) {
    raregeno = ctx->raregenos[tidx];
    difflist_sample_ids = ctx->difflist_sample_id_bufs[tidx];
    sparse_missing_cts = ctx->sparse_missing_cts[tidx];
    ZeroU32Arr(raw_sample_ct, sparse_missing_cts);
  }
  uint64_t new_err_info = 0;
  do {
    PgenReader* pgrp = ctx->pgr_ptrs[tidx];
    PgrSampleSubsetIndex null_pssi;
    PgrClearSampleSubsetIndex(pgrp, &null_pssi);
    const uint32_t cur_block_size = ctx->cur_block_size;
    const uint32_t cur_idx_ct = (((tidx + 1) * cur_block_size) / calc_thread_ct) - ((tidx * cur_block_size) / calc_thread_ct);
    uintptr_t variant_uidx_base;
    uintptr_t cur_bits;
    BitIter1Start(variant_include, ctx->read_variant_uidx_starts[tidx], &variant_uidx_base, &cur_bits);
    uint32_t chr_end = 0;
    uintptr_t* cur_hets = nullptr;
    uint32_t is_diploid_x = 0;
    uint32_t is_y = 0;
    for (uint32_t cur_idx = 0; cur_idx != cur_idx_ct; ++cur_idx) {
      const uint32_t variant_uidx = BitIter1(variant_include, &variant_uidx_base, &cur_bits);
      if (variant_uidx >= chr_end) {
        const uint32_t chr_fo_idx = GetVariantChrFoIdx(cip, variant_uidx);
        const uint32_t chr_idx = cip->chr_file_order[chr_fo_idx];
        chr_end = cip->chr_fo_vidx_start[chr_fo_idx + 1];
        cur_hets = hethap_acc1;
        is_diploid_x = 0;
        is_y = 0;
        if (chr_idx == x_code) {
          is_diploid_x = !IsSet(cip->haploid_mask, 0);
        } else if (chr_idx == y_code) {
          is_y = 1;
        } else {
          if (!IsSet(cip->haploid_mask, chr_idx)) {
            cur_hets = nullptr;
          }
        }
      }
      if (difflist_ok && (!cur_hets)) {
        // Diploid chromosome, hardcall missingness only.
        uint32_t difflist_common_geno;
        uint32_t difflist_len;
        PglErr reterr = PgrGetDifflistOrGenovec(nullptr, null_pssi, raw_sample_ct, MissingDifflistLimit(pgrp, variant_uidx, max_difflist_len), variant_uidx, pgrp, genovec_buf, &difflist_common_geno, raregeno, difflist_sample_ids, &difflist_len);
        if (unlikely(reterr)) {
          new_err_info = (S_CAST(uint64_t, variant_uidx) << 32) | S_CAST(uint32_t, reterr);
          goto LoadSampleMissingCtsThread_err;
        }
        if (difflist_common_geno < 3) {
          DifflistMissingIncr(difflist_len, difflist_sample_ids, raregeno, sparse_missing_cts);
          continue;
        }
        if (difflist_common_geno == 3) {
          PgrDifflistToGenovecUnsafe(raregeno, difflist_sample_ids, 3, raw_sample_ct, difflist_len, genovec_buf);
        }
        ZeroTrailingNyps(raw_sample_ct, genovec_buf);
        GenoarrToMissingnessUnsafe(genovec_buf, raw_sample_ct, missing_hc_acc1);
      } else {
        // could instead have missing_hc and (missing_hc - missing_dosage);
        // that has the advantage of letting you skip one of the two increment
        // operations when the variant is all hardcalls.
        PglErr reterr = PgrGetMissingnessD(nullptr, null_pssi, raw_sample_ct, variant_uidx, pgrp, missing_hc_acc1, missing_dosage_acc1, cur_hets, genovec_buf);
        if (unlikely(reterr)) {
          new_err_info = (S_CAST(uint64_t, variant_uidx) << 32) | S_CAST(uint32_t, reterr);
          goto LoadSampleMissingCtsThread_err;
        }
      }
      if (is_y) {
        BitvecAnd(y_include, raw_sample_ctaw, missing_hc_acc1);
        if (missing_dosage_acc1) {
          BitvecAnd(y_include, raw_sample_ctaw, missing_dosage_acc1);
        }
      }
      VcountIncr1To4(missing_hc_acc1, acc1_vec_ct, missing_hc_acc4);
      if (missing_dosage_acc1) {
        VcountIncr1To4(missing_dosage_acc1, acc1_vec_ct, missing_dosage_acc4);
      }
      if (!(--all_ct_rem15)) {
        Vcount0Incr4To8(acc4_vec_ct, missing_hc_acc4, missing_hc_acc8);
        if (missing_dosage_acc1) {
          Vcount0Incr4To8(acc4_vec_ct, missing_dosage_acc4, missing_dosage_acc8);
        }
        all_ct_rem15 = 15;
        if (!(--all_ct_rem255d15)) {
          Vcount0Incr8To32(acc8_vec_ct, missing_hc_acc8, missing_hc_acc32);
          if (missing_dosage_acc1) {
            Vcount0Incr8To32(acc8_vec_ct, missing_dosage_acc8, missing_dosage_acc32);
          }
          all_ct_rem255d15 = 17;
        }
      }
      if (cur_hets) {
        if (is_diploid_x) {
          BitvecAnd(sex_male, raw_sample_ctaw, cur_hets);
        }
        VcountIncr1To4(cur_hets, acc1_vec_ct, hethap_acc4);
        if (!(--hap_ct_rem15)) {
          Vcount0Incr4To8(acc4_vec_ct, hethap_acc4, hethap_acc8);
          hap_ct_rem15 = 15;
          if (!(--hap_ct_rem255d15)) {
            Vcount0Incr8To32(acc8_vec_ct, hethap_acc8, hethap_acc32);
            hap_ct_rem255d15 = 17;
          }
        }
      }
    }
  } while (!THREAD_BLOCK_FINISH(arg));
  {
    VcountIncr4To8(missing_hc_acc4, acc4_vec_ct, missing_hc_acc8);
    VcountIncr8To32(missing_hc_acc8, acc8_vec_ct, missing_hc_acc32);
    if (missing_dosage_acc1) {
      VcountIncr4To8(missing_dosage_acc4, acc4_vec_ct, missing_dosage_acc8);
      VcountIncr8To32(missing_dosage_acc8, acc8_vec_ct, missing_dosage_acc32);
    }
    VcountIncr4To8(hethap_acc4, acc4_vec_ct, hethap_acc8);
    VcountIncr8To32(hethap_acc8, acc8_vec_ct, hethap_acc32);
  }
  while (0) {
  LoadSampleMissingCtsThread_err:
    UpdateU64IfSmaller(new_err_info, &ctx->err_info);
    THREAD_BLOCK_FINISH(arg);
    break;
  }
  THREAD_RETURN;
}

PglErr LoadSampleMissingCts(const uintptr_t* sample_include, const uintptr_t* sex_nm, const uintptr_t* sex_male, const uintptr_t* variant_include, const ChrInfo* cip, const char* calc_descrip_str, uint32_t raw_variant_ct, uint32_t variant_ct, uint32_t raw_sample_ct, uint32_t y_nosex_missing_stats, uint32_t max_thread_ct, uintptr_t pgr_alloc_cacheline_ct, PgenFileInfo* pgfip, uint32_t* sample_missing_hc_cts, uint32_t* sample_missing_dosage_cts, uint32_t* sample_hethap_cts) {
  assert(sample_missing_hc_cts || sample_missing_dosage_cts);
  unsigned char* bigstack_mark = g_bigstack_base;
  PglErr reterr = kPglRetSuccess;
  ThreadGroup tg;
  PreinitThreads(&tg);
  LoadSampleMissingCtsCtx ctx;
  {
    if (!variant_ct) {
      ZeroU32Arr(raw_sample_ct, sample_missing_hc_cts);
      if (sample_missing_dosage_cts) {
        ZeroU32Arr(raw_sample_ct, sample_missing_dosage_cts);
      }
      ZeroU32Arr(raw_sample_ct, sample_hethap_cts);
      goto LoadSampleMissingCts_ret_1;
    }
    // this doesn't seem to saturate below 35 threads
    uint32_t calc_thread_ct = (max_thread_ct > 2)? (max_thread_ct - 1) : max_thread_ct;
    const uint32_t acc1_vec_ct = BitCtToVecCt(raw_sample_ct);
    const uintptr_t acc1_alloc_cacheline_ct = DivUp(acc1_vec_ct * (45 * k1LU * kBytesPerVec), kCacheline);
    ctx.sex_male = sex_male;
    uintptr_t thread_alloc_cacheline_ct = 2 * acc1_alloc_cacheline_ct;
    ctx.missing_dosage_acc1 = nullptr;
    if (sample_missing_dosage_cts) {
      if (unlikely(bigstack_alloc_wp(calc_thread_ct, &ctx.missing_dosage_acc1))) {
        goto LoadSampleMissingCts_ret_NOMEM;
      }
      thread_alloc_cacheline_ct += acc1_alloc_cacheline_ct;
    }
    const uint32_t raw_sample_ctl = BitCtToWordCt(raw_sample_ct);
    if (unlikely(bigstack_alloc_wp(calc_thread_ct, &ctx.missing_hc_acc1) ||
                 bigstack_alloc_wp(calc_thread_ct, &ctx.hethap_acc1))) {
      goto LoadSampleMissingCts_ret_NOMEM;
    }
    if (!y_nosex_missing_stats) {
      ctx.y_include = sex_male;
    } else {
      uintptr_t* y_include;
      if (unlikely(bigstack_alloc_w(raw_sample_ctl, &y_include))) {
        goto LoadSampleMissingCts_ret_NOMEM;
      }
      BitvecXor3Copy(sample_include, sex_male, sex_nm, raw_sample_ctl, y_include);
      ctx.y_include = y_include;
    }
    const uint32_t max_difflist_len = raw_sample_ct / kPglMaxDifflistLenDivisor;
    ctx.max_difflist_len = max_difflist_len;
    ctx.raregenos = nullptr;
    ctx.difflist_sample_id_bufs = nullptr;
    ctx.sparse_missing_cts = nullptr;
    if (!sample_missing_dosage_cts) {
      if (unlikely(bigstack_alloc_wp(calc_thread_ct, &ctx.raregenos) ||
                   bigstack_alloc_u32p(calc_thread_ct, &ctx.difflist_sample_id_bufs) ||
                   bigstack_alloc_u32p(calc_thread_ct, &ctx.sparse_missing_cts))) {
        goto LoadSampleMissingCts_ret_NOMEM;
      }
      thread_alloc_cacheline_ct += DivUp(max_difflist_len, kNypsPerCacheline) + DivUp(max_difflist_len, kInt32PerCacheline) + DivUp(raw_sample_ct, kInt32PerCacheline);
    }
    STD_ARRAY_DECL(unsigned char*, 2, main_loadbufs);
    uint32_t read_block_size;
    if (unlikely(PgenMtLoadInit(variant_include, raw_sample_ct, raw_variant_ct, bigstack_left(), pgr_alloc_cacheline_ct, thread_alloc_cacheline_ct, 0, 0, pgfip, &calc_thread_ct, &ctx.genovecs, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, &read_block_size, nullptr, main_loadbufs, &ctx.pgr_ptrs, &ctx.read_variant_uidx_starts))) {
      goto LoadSampleMissingCts_ret_NOMEM;
    }
    const uintptr_t acc1_alloc = acc1_alloc_cacheline_ct * kCacheline;
    for (uint32_t tidx = 0; tidx != calc_thread_ct; ++tidx) {
      ctx.missing_hc_acc1[tidx] = S_CAST(uintptr_t*, bigstack_alloc_raw(acc1_alloc));
      if (ctx.missing_dosage_acc1) {
        ctx.missing_dosage_acc1[tidx] = S_CAST(uintptr_t*, bigstack_alloc_raw(acc1_alloc));
      }
      ctx.hethap_acc1[tidx] = S_CAST(uintptr_t*, bigstack_alloc_raw(acc1_alloc));
      if (ctx.raregenos) {
        ctx.raregenos[tidx] = S_CAST(uintptr_t*, bigstack_alloc_raw(DivUp(max_difflist_len, kNypsPerCacheline) * kCacheline));
        ctx.difflist_sample_id_bufs[tidx] = S_CAST(uint32_t*, bigstack_alloc_raw(DivUp(max_difflist_len, kInt32PerCacheline) * kCacheline));
        ctx.sparse_missing_cts[tidx] = S_CAST(uint32_t*, bigstack_alloc_raw(DivUp(raw_sample_ct, kInt32PerCacheline) * kCacheline));
      }
    }
    ctx.variant_include = variant_include;
    ctx.cip = cip;
    ctx.raw_sample_ct = raw_sample_ct;
    ctx.err_info = (~0LLU) << 32;
    if (unlikely(SetThreadCt(calc_thread_ct, &tg))) {
      goto LoadSampleMissingCts_ret_NOMEM;
    }
    SetThreadFuncAndData(LoadSampleMissingCtsThread, &ctx, &tg);

    // nearly identical to LoadAlleleAndGenoCounts()
    logprintf("Calculating %s rates... ", calc_descrip_str);
    fputs("0%", stdout);
    fflush(stdout);
    uint32_t pct = 0;

    uint32_t parity = 0;
    uint32_t read_block_idx = 0;
    uint32_t next_print_variant_idx = (variant_ct + 99) / 100;
    for (uint32_t variant_idx = 0; ; ) {
      const uint32_t cur_loaded_variant_ct = MultireadNonempty(variant_include, &tg, raw_variant_ct, read_block_size, pgfip, &read_block_idx, &reterr);
      if (unlikely(reterr)) {
        goto LoadSampleMissingCts_ret_PGR_FAIL;
      }
      if (variant_idx) {
        JoinThreads(&tg);
        reterr = S_CAST(PglErr, ctx.err_info);
        if (unlikely(reterr)) {
          PgenErrPrintNV(reterr, ctx.err_info >> 32);
          goto LoadSampleMissingCts_ret_1;
        }
      }
      if (!IsLastBlock(&tg)) {
        ctx.cur_block_size = cur_loaded_variant_ct;
        ComputeUidxStartPartition(variant_include, cur_loaded_variant_ct, calc_thread_ct, read_block_idx * read_block_size, ctx.read_variant_uidx_starts);
        PgrCopyBaseAndOffset(pgfip, calc_thread_ct, ctx.pgr_ptrs);
        if (variant_idx + cur_loaded_variant_ct == variant_ct) {
          DeclareLastThreadBlock(&tg);
        }
        if (unlikely(SpawnThreads(&tg))) {
          goto LoadSampleMissingCts_ret_THREAD_CREATE_FAIL;
        }
      }

      parity = 1 - parity;
      if (variant_idx == variant_ct) {
        break;
      }
      if (variant_idx >= next_print_variant_idx) {
        if (pct > 10) {
          putc_unlocked('\b', stdout);
        }
        pct = (variant_idx * 100LLU) / variant_ct;
        printf("\b\b%u%%", pct++);
        fflush(stdout);
        next_print_variant_idx = (pct * S_CAST(uint64_t, variant_ct) + 99) / 100;
      }

      ++read_block_idx;
      variant_idx += cur_loaded_variant_ct;
      // crucially, this is independent of the PgenReader block_base
      // pointers
      pgfip->block_base = main_loadbufs[parity];
    }
    const uint32_t sample_ctv = acc1_vec_ct * kBitsPerVec;
    const uintptr_t acc32_offset = acc1_vec_ct * (13 * k1LU * kWordsPerVec);
    uint32_t* scrambled_missing_hc_cts = nullptr;
    uint32_t* scrambled_missing_dosage_cts = nullptr;
    uint32_t* scrambled_hethap_cts = nullptr;
    scrambled_missing_hc_cts = R_CAST(uint32_t*, &(ctx.missing_hc_acc1[0][acc32_offset]));
    if (ctx.missing_dosage_acc1) {
      scrambled_missing_dosage_cts = R_CAST(uint32_t*, &(ctx.missing_dosage_acc1[0][acc32_offset]));
    }
    scrambled_hethap_cts = R_CAST(uint32_t*, &(ctx.hethap_acc1[0][acc32_offset]));
    for (uint32_t tidx = 1; tidx != calc_thread_ct; ++tidx) {
      uint32_t* thread_scrambled_missing_hc_cts = R_CAST(uint32_t*, &(ctx.missing_hc_acc1[tidx][acc32_offset]));
      for (uint32_t uii = 0; uii != sample_ctv; ++uii) {
        scrambled_missing_hc_cts[uii] += thread_scrambled_missing_hc_cts[uii];
      }
      if (scrambled_missing_dosage_cts) {
        uint32_t* thread_scrambled_missing_dosage_cts = R_CAST(uint32_t*, &(ctx.missing_dosage_acc1[tidx][acc32_offset]));
        for (uint32_t uii = 0; uii != sample_ctv; ++uii) {
          scrambled_missing_dosage_cts[uii] += thread_scrambled_missing_dosage_cts[uii];
        }
      }
      uint32_t* thread_scrambled_hethap_cts = R_CAST(uint32_t*, &(ctx.hethap_acc1[tidx][acc32_offset]));
      for (uint32_t uii = 0; uii != sample_ctv; ++uii) {
        scrambled_hethap_cts[uii] += thread_scrambled_hethap_cts[uii];
      }
    }
    for (uint32_t sample_uidx = 0; sample_uidx != raw_sample_ct; ++sample_uidx) {
      const uint32_t scrambled_idx = VcountScramble1(sample_uidx);
      sample_missing_hc_cts[sample_uidx] = scrambled_missing_hc_cts[scrambled_idx];
      if (sample_missing_dosage_cts) {
        sample_missing_dosage_cts[sample_uidx] = scrambled_missing_dosage_cts[scrambled_idx];
      }
      sample_hethap_cts[sample_uidx] = scrambled_hethap_cts[scrambled_idx];
    }
    if (ctx.sparse_missing_cts) {
      for (uint32_t tidx = 0; tidx != calc_thread_ct; ++tidx) {
        const uint32_t* thread_sparse_missing_cts = ctx.sparse_missing_cts[tidx];
        for (uint32_t sample_uidx = 0; sample_uidx != raw_sample_ct; ++sample_uidx) {
          sample_missing_hc_cts[sample_uidx] += thread_sparse_missing_cts[sample_uidx];
        }
      }
    }
    if (pct > 10) {
      putc_unlocked('\b', stdout);
    }
    fputs("\b\b", stdout);
    logputs("done.\n");
  }
  while (0) {
  LoadSampleMissingCts_ret_NOMEM:
    reterr = kPglRetNomem;
    break;
  LoadSampleMissingCts_ret_PGR_FAIL:
    PgenErrPrintN(reterr);
    break;
  LoadSampleMissingCts_ret_THREAD_CREATE_FAIL:
    reterr = kPglRetThreadCreateFail;
    break;
  }
 LoadSampleMissingCts_ret_1:
  CleanupThreads(&tg);
  pgfip->block_base = nullptr;
  BigstackReset(bigstack_mark);
  return reterr;
}

#ifdef __cplusplus
}  // namespace plink2
#endif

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

#include "plink2_adjust.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "include/plink2_bits.h"
#include "plink2_cmdline.h"
#include "plink2_compress_stream.h"
#include "plink2_decompress.h"
#include "include/plink2_float.h"
#include "include/plink2_highprec.h"
#include "include/plink2_simd.h"
#include "include/plink2_stats.h"
#include "include/plink2_string.h"
#include "include/plink2_text.h"

#ifdef __cplusplus
namespace plink2 {
#endif

void InitAdjust(AdjustInfo* adjust_info_ptr, AdjustFileInfo* adjust_file_info_ptr) {
  adjust_info_ptr->flags = kfAdjust0;
  adjust_info_ptr->lambda = 0.0;
  adjust_file_info_ptr->base.flags = kfAdjust0;
  adjust_file_info_ptr->base.lambda = 0.0;
  adjust_file_info_ptr->fname = nullptr;
  adjust_file_info_ptr->test_name = nullptr;
  adjust_file_info_ptr->chr_field = nullptr;
  adjust_file_info_ptr->pos_field = nullptr;
  adjust_file_info_ptr->id_field = nullptr;
  adjust_file_info_ptr->ref_field = nullptr;
  adjust_file_info_ptr->alt_field = nullptr;
  adjust_file_info_ptr->provref_field = nullptr;
  adjust_file_info_ptr->a1_field = nullptr;
  adjust_file_info_ptr->test_field = nullptr;
  adjust_file_info_ptr->p_field = nullptr;
}

void CleanupAdjust(AdjustFileInfo* adjust_file_info_ptr) {
  free_cond(adjust_file_info_ptr->test_name);
  free_cond(adjust_file_info_ptr->a1_field);
  free_cond(adjust_file_info_ptr->alt_field);
  free_cond(adjust_file_info_ptr->chr_field);
  if (adjust_file_info_ptr->fname) {
    free(adjust_file_info_ptr->fname);
    free_cond(adjust_file_info_ptr->pos_field);
    free_cond(adjust_file_info_ptr->id_field);
    free_cond(adjust_file_info_ptr->ref_field);
    free_cond(adjust_file_info_ptr->provref_field);
    free_cond(adjust_file_info_ptr->test_field);
    free_cond(adjust_file_info_ptr->p_field);
  }
}

typedef struct AdjAssocResultStruct {
  double ln_pval;
  double chisq;  // do we really need this?...
  uint32_t variant_uidx;
  uint32_t allele_idx;
#ifdef __cplusplus
  bool operator<(const struct AdjAssocResultStruct& rhs) const {
    if (ln_pval != rhs.ln_pval) {
      return ln_pval < rhs.ln_pval;
    }
    // update (11 Mar 2026): make pval tie-handling deterministic
    if (variant_uidx != rhs.variant_uidx) {
      return variant_uidx < rhs.variant_uidx;
    }
    return allele_idx < rhs.allele_idx;
  }
#endif
} AdjAssocResult;

#ifndef __cplusplus
int32_t AdjAssocCmp(const void* aa, const void* bb) {
  const AdjAssocResult* aar1 = S_CAST(const AdjAssocResult*, aa);
  const AdjAssocResult* aar2 = S_CAST(const AdjAssocResult*, bb);
  const double ln_pval1 = aar1->ln_pval;
  const double ln_pval2 = aar2->ln_pval;
  if (ln_pval1 != ln_pval2) {
    return (ln_pval1 < ln_pval2)? -1 : 1;
  }
  const uint32_t variant_uidx1 = aar1->variant_uidx;
  const uint32_t variant_uidx2 = aar2->variant_uidx;
  if (variant_uidx1 != variant_uidx2) {
    return (variant_uidx1 < variant_uidx2)? -1 : 1;
  }
  return S_CAST(int32_t, aar1->allele_idx) - S_CAST(int32_t, aar2->allele_idx);
}
#endif

static inline void adjust_print_ln(const char* output_min_p_str, double ln_pval, double output_min_ln, uint32_t output_min_p_slen, uint32_t is_neglog10, char** bufpp) {
  **bufpp = '\t';
  *bufpp += 1;
  if (ln_pval <= (is_neglog10? -DBL_MAX : output_min_ln)) {
    // (-log10(p) output ignores --output-min-p; only the sentinel remains.)
    *bufpp = memcpya(*bufpp, output_min_p_str, output_min_p_slen);
  } else {
    if (!is_neglog10) {
      *bufpp = lntoa_g(ln_pval, *bufpp);
    } else {
      *bufpp = dtoa_g(ln_pval * (-1.0 / kLn10), *bufpp);
    }
  }
}

// Now based around ln_pvals, to allow useful comparisons < 2.23e-308.
PglErr Multcomp(const uintptr_t* variant_include, const ChrInfo* cip, const char* const* chr_ids, const uint32_t* variant_bps, const char* const* variant_ids, const uintptr_t* allele_include, const uintptr_t* allele_idx_offsets, const char* const* allele_storage, const uintptr_t* nonref_flags, const char* const* loaded_a1, const AdjustInfo* adjust_info_ptr, const double* ln_pvals, const double* chisqs, uint32_t raw_variant_ct, uintptr_t orig_allele_ct, uint32_t max_allele_slen, PgenGlobalFlags gflags, double ln_pfilter, double output_min_ln, uint32_t skip_gc, uint32_t max_thread_ct, char* outname, char* outname_end) {
  unsigned char* bigstack_mark = g_bigstack_base;
  char* cswritep = nullptr;
  CompressStreamState css;
  PglErr reterr = kPglRetSuccess;
  PreinitCstream(&css);
  {
    AdjAssocResult* sortbuf;
    if (unlikely(BIGSTACK_ALLOC_X(AdjAssocResult, orig_allele_ct, &sortbuf))) {
      goto Multcomp_ret_NOMEM;
    }
    uintptr_t valid_allele_ct = 0;
    uintptr_t allele_uidx_base = 0;
    uintptr_t allele_include_bits = allele_include[0];
    if (!allele_idx_offsets) {
      if (chisqs) {
        if (ln_pvals) {
          for (uintptr_t aidx = 0; aidx != orig_allele_ct; ++aidx) {
            const uintptr_t allele_uidx = BitIter1(allele_include, &allele_uidx_base, &allele_include_bits);
            const double cur_chisq = chisqs[aidx];
            if (cur_chisq >= 0.0) {
              sortbuf[valid_allele_ct].chisq = cur_chisq;
              sortbuf[valid_allele_ct].ln_pval = ln_pvals[aidx];
              sortbuf[valid_allele_ct].variant_uidx = allele_uidx / 2;
              sortbuf[valid_allele_ct].allele_idx = allele_uidx % 2;
              ++valid_allele_ct;
            }
          }
        } else {
          for (uintptr_t aidx = 0; aidx != orig_allele_ct; ++aidx) {
            const uintptr_t allele_uidx = BitIter1(allele_include, &allele_uidx_base, &allele_include_bits);
            const double cur_chisq = chisqs[aidx];
            if (cur_chisq >= 0.0) {
              sortbuf[valid_allele_ct].chisq = cur_chisq;
              sortbuf[valid_allele_ct].ln_pval = ChisqToLnP(cur_chisq, 1);
              sortbuf[valid_allele_ct].variant_uidx = allele_uidx / 2;
              sortbuf[valid_allele_ct].allele_idx = allele_uidx % 2;
              ++valid_allele_ct;
            }
          }
        }
      } else {
        for (uintptr_t aidx = 0; aidx != orig_allele_ct; ++aidx) {
          const uintptr_t allele_uidx = BitIter1(allele_include, &allele_uidx_base, &allele_include_bits);
          const double cur_ln_pval = ln_pvals[aidx];
          // In --adjust-file case, possible for cur_ln_pval == kLnPvalError
          // (which is intentionally positive) when allele_include bit set.
          // (Don't think there are any other cases yet where valid_allele_ct
          // can be less than orig_allele_ct?)
          if (cur_ln_pval <= 0.0) {
            // p = 0 (e.g. an exact linear fit): LnPToChisq() would overflow.
            // Its chisq is infinite; see the GC calculation below.
            sortbuf[valid_allele_ct].chisq = (cur_ln_pval <= -DBL_MAX)? INFINITY : LnPToChisq(cur_ln_pval, 1);
            sortbuf[valid_allele_ct].ln_pval = cur_ln_pval;
            sortbuf[valid_allele_ct].variant_uidx = allele_uidx / 2;
            sortbuf[valid_allele_ct].allele_idx = allele_uidx % 2;
            ++valid_allele_ct;
          }
        }
      }
    } else {
      uintptr_t variant_uidx_base = 0;
      uintptr_t variant_include_bits = variant_include[0];
      uintptr_t variant_uidx = BitIter1(variant_include, &variant_uidx_base, &variant_include_bits);
      uintptr_t allele_idx_offset_start = allele_idx_offsets[variant_uidx];
      uintptr_t allele_idx_offset_end = allele_idx_offsets[variant_uidx + 1];
      if (chisqs) {
        if (ln_pvals) {
          for (uintptr_t aidx = 0; aidx != orig_allele_ct; ++aidx) {
            const uintptr_t allele_uidx = BitIter1(allele_include, &allele_uidx_base, &allele_include_bits);
            if (allele_uidx >= allele_idx_offset_end) {
              variant_uidx = BitIter1(variant_include, &variant_uidx_base, &variant_include_bits);
              allele_idx_offset_start = allele_idx_offsets[variant_uidx];
              allele_idx_offset_end = allele_idx_offsets[variant_uidx + 1];
            }
            const double cur_chisq = chisqs[aidx];
            if (cur_chisq >= 0.0) {
              sortbuf[valid_allele_ct].chisq = cur_chisq;
              sortbuf[valid_allele_ct].ln_pval = ln_pvals[aidx];
              sortbuf[valid_allele_ct].variant_uidx = variant_uidx;
              sortbuf[valid_allele_ct].allele_idx = allele_uidx - allele_idx_offset_start;
              ++valid_allele_ct;
            }
          }
        } else {
          for (uintptr_t aidx = 0; aidx != orig_allele_ct; ++aidx) {
            const uintptr_t allele_uidx = BitIter1(allele_include, &allele_uidx_base, &allele_include_bits);
            if (allele_uidx >= allele_idx_offset_end) {
              variant_uidx = BitIter1(variant_include, &variant_uidx_base, &variant_include_bits);
              allele_idx_offset_start = allele_idx_offsets[variant_uidx];
              allele_idx_offset_end = allele_idx_offsets[variant_uidx + 1];
            }
            const double cur_chisq = chisqs[aidx];
            if (cur_chisq >= 0.0) {
              sortbuf[valid_allele_ct].chisq = cur_chisq;
              sortbuf[valid_allele_ct].ln_pval = ChisqToLnP(cur_chisq, 1);
              sortbuf[valid_allele_ct].variant_uidx = variant_uidx;
              sortbuf[valid_allele_ct].allele_idx = allele_uidx - allele_idx_offset_start;
              ++valid_allele_ct;
            }
          }
        }
      } else {
        for (uintptr_t aidx = 0; aidx != orig_allele_ct; ++aidx) {
          const uintptr_t allele_uidx = BitIter1(allele_include, &allele_uidx_base, &allele_include_bits);
          if (allele_uidx >= allele_idx_offset_end) {
            variant_uidx = BitIter1(variant_include, &variant_uidx_base, &variant_include_bits);
            allele_idx_offset_start = allele_idx_offsets[variant_uidx];
            allele_idx_offset_end = allele_idx_offsets[variant_uidx + 1];
          }
          const double cur_ln_pval = ln_pvals[aidx];
          if (cur_ln_pval <= 0.0) {
            // p = 0 (e.g. an exact linear fit): LnPToChisq() would overflow.
            // Its chisq is infinite; see the GC calculation below.
            sortbuf[valid_allele_ct].chisq = (cur_ln_pval <= -DBL_MAX)? INFINITY : LnPToChisq(cur_ln_pval, 1);
            sortbuf[valid_allele_ct].ln_pval = cur_ln_pval;
            sortbuf[valid_allele_ct].variant_uidx = variant_uidx;
            sortbuf[valid_allele_ct].allele_idx = allele_uidx - allele_idx_offset_start;
            ++valid_allele_ct;
          }
        }
      }
    }
    if (!valid_allele_ct) {
      logputs("Zero valid tests; --adjust skipped.\n");
      goto Multcomp_ret_1;
    }
    BigstackShrinkTop(sortbuf, valid_allele_ct * sizeof(AdjAssocResult));

    const uintptr_t overflow_buf_size = kCompressStreamBlock + 2 * kMaxIdSlen + 512 + 2 * max_allele_slen;
    const AdjustFlags flags = adjust_info_ptr->flags;
    const uint32_t output_zst = flags & kfAdjustZs;
    OutnameZstSet(".adjusted", output_zst, outname_end);
    reterr = InitCstreamAlloc(outname, 0, output_zst, max_thread_ct, overflow_buf_size, &css, &cswritep);
    if (unlikely(reterr)) {
      goto Multcomp_ret_1;
    }
    *cswritep++ = '#';
    const uint32_t chr_col = flags & kfAdjustColChrom;
    if (chr_col) {
      cswritep = strcpya_k(cswritep, "CHROM\t");
    }
    if (flags & kfAdjustColPos) {
      cswritep = strcpya_k(cswritep, "POS\t");
    } else {
      variant_bps = nullptr;
    }
    cswritep = strcpya_k(cswritep, "ID\t");
    const uint32_t ref_col = flags & kfAdjustColRef;
    if (ref_col) {
      cswritep = strcpya_k(cswritep, "REF\t");
    }
    const uint32_t alt1_col = flags & kfAdjustColAlt1;
    if (alt1_col) {
      cswritep = strcpya_k(cswritep, "ALT1\t");
    }
    const uint32_t alt_col = flags & kfAdjustColAlt;
    if (alt_col) {
      cswritep = strcpya_k(cswritep, "ALT\t");
    }
    const uint32_t all_nonref = (gflags & kfPgenGlobalAllNonref) && (!nonref_flags);
    const uint32_t provref_col = ref_col && ProvrefCol(variant_include, nonref_flags, flags / kfAdjustColMaybeprovref, raw_variant_ct, all_nonref);
    if (provref_col) {
      cswritep = strcpya_k(cswritep, "PROVISIONAL_REF?\t");
    }
    const uint32_t a1_col = (flags & kfAdjustColA1) && (loaded_a1 || cip);
    if (a1_col) {
      cswritep = strcpya_k(cswritep, "A1\t");
    }
    const uint32_t is_neglog10 = flags & kfAdjustLog10;
    const uint32_t unadj_col = flags & kfAdjustColUnadj;
    if (unadj_col) {
      if (is_neglog10) {
        cswritep = strcpya_k(cswritep, "NEG_LOG10_");
      }
      cswritep = strcpya_k(cswritep, "UNADJ\t");
    }
    const uint32_t gc_col = (flags & kfAdjustColGc) && (!skip_gc);
    if (gc_col) {
      if (is_neglog10) {
        cswritep = strcpya_k(cswritep, "NEG_LOG10_");
      }
      cswritep = strcpya_k(cswritep, "GC\t");
    }
    const uint32_t qq_col = flags & kfAdjustColQq;
    if (qq_col) {
      cswritep = strcpya_k(cswritep, "QQ\t");
    }
    const uint32_t bonf_col = flags & kfAdjustColBonf;
    if (bonf_col) {
      if (is_neglog10) {
        cswritep = strcpya_k(cswritep, "NEG_LOG10_");
      }
      cswritep = strcpya_k(cswritep, "BONF\t");
    }
    const uint32_t holm_col = flags & kfAdjustColHolm;
    if (holm_col) {
      if (is_neglog10) {
        cswritep = strcpya_k(cswritep, "NEG_LOG10_");
      }
      cswritep = strcpya_k(cswritep, "HOLM\t");
    }
    const uint32_t sidakss_col = flags & kfAdjustColSidakss;
    if (sidakss_col) {
      if (is_neglog10) {
        cswritep = strcpya_k(cswritep, "NEG_LOG10_");
      }
      cswritep = strcpya_k(cswritep, "SIDAK_SS\t");
    }
    const uint32_t sidaksd_col = flags & kfAdjustColSidaksd;
    if (sidaksd_col) {
      if (is_neglog10) {
        cswritep = strcpya_k(cswritep, "NEG_LOG10_");
      }
      cswritep = strcpya_k(cswritep, "SIDAK_SD\t");
    }
    const uint32_t fdrbh_col = flags & kfAdjustColFdrbh;
    if (fdrbh_col) {
      if (is_neglog10) {
        cswritep = strcpya_k(cswritep, "NEG_LOG10_");
      }
      cswritep = strcpya_k(cswritep, "FDR_BH\t");
    }
    double* ln_pv_by = nullptr;
    if (flags & kfAdjustColFdrby) {
      if (unlikely(bigstack_alloc_d(valid_allele_ct, &ln_pv_by))) {
        goto Multcomp_ret_NOMEM;
      }
      if (is_neglog10) {
        cswritep = strcpya_k(cswritep, "NEG_LOG10_");
      }
      cswritep = strcpya_k(cswritep, "FDR_BY\t");
    }
    DecrAppendBinaryEoln(&cswritep);

    // reverse-order calculations
    double* ln_pv_bh;
    double* ln_pv_gc;
    double* unadj_sorted_ln_pvals;
    if (unlikely(bigstack_alloc_d(valid_allele_ct, &ln_pv_bh) ||
                 bigstack_alloc_d(valid_allele_ct, &ln_pv_gc) ||
                 bigstack_alloc_d(valid_allele_ct, &unadj_sorted_ln_pvals))) {
      goto Multcomp_ret_NOMEM;
    }

    STD_SORT_PAR_UNSEQ(valid_allele_ct, AdjAssocCmp, sortbuf);

    double lambda_recip = 1.0;
    if (!skip_gc) {
      if (adjust_info_ptr->lambda != 0.0) {
        lambda_recip = 1.0 / adjust_info_ptr->lambda;
      } else {
        const uintptr_t valid_allele_ct_d2 = valid_allele_ct / 2;
        double lambda = sortbuf[valid_allele_ct_d2].chisq;
        if (!(valid_allele_ct % 2)) {
          lambda = (lambda + sortbuf[valid_allele_ct_d2 - 1].chisq) * 0.5;
        }
        lambda = lambda / 0.456;
        logprintf("--adjust: Genomic inflation est. lambda (based on median chisq) = %g.\n", lambda);
        if (lambda == INFINITY) {
          // The median chisq is infinite (p = 0, e.g. exact linear fits).
          // GC-corrected p-values are then 1, except that p = 0 stays 0
          // (below).
          logprintf("(The median chisq is infinite, so GC-corrected p-values are 1 except where the\nuncorrected p-value is 0.)\n");
        }
        if (lambda < 1.0) {
          logprintf("(Treating lambda as 1 in GC-corrected p-value calculation.)\n");
          lambda = 1.0;
        }
        lambda_recip = 1.0 / lambda;
      }
    }
    double* sorted_ln_pvals = unadj_sorted_ln_pvals;
    for (uintptr_t aidx = 0; aidx != valid_allele_ct; ++aidx) {
      // p = 0 stays 0 (infinite chisq; lambda_recip may be 0), so the GC
      // ordering matches the uncorrected one.
      const double cur_chisq = sortbuf[aidx].chisq;
      ln_pv_gc[aidx] = (cur_chisq == INFINITY)? -DBL_MAX : ChisqToLnP(cur_chisq * lambda_recip, 1);
      unadj_sorted_ln_pvals[aidx] = sortbuf[aidx].ln_pval;
    }
    if ((flags & kfAdjustGc) && (!skip_gc)) {
      sorted_ln_pvals = ln_pv_gc;
    }

    const uint32_t valid_allele_ct_m1 = valid_allele_ct - 1;
    const double valid_allele_ctd = swtod(valid_allele_ct);
    const double ln_valid_allele_ct = log(valid_allele_ctd);
    double bh_ln_pval_min = sorted_ln_pvals[valid_allele_ct_m1];
    ln_pv_bh[valid_allele_ct_m1] = bh_ln_pval_min;
    double harmonic_sum = 1.0;
    for (uint32_t aidx = valid_allele_ct_m1; aidx; --aidx) {
      const double harmonic_term = valid_allele_ctd / u31tod(aidx);
      harmonic_sum += harmonic_term;
      const double bh_ln_pval = sorted_ln_pvals[aidx - 1] + log(harmonic_term);
      if (bh_ln_pval_min > bh_ln_pval) {
        bh_ln_pval_min = bh_ln_pval;
      }
      ln_pv_bh[aidx - 1] = bh_ln_pval_min;
    }

    if (ln_pv_by) {
      const double ln_harmonic_sum = log(harmonic_sum);
      double by_ln_pval_min = sorted_ln_pvals[valid_allele_ct_m1] - ln_valid_allele_ct + ln_harmonic_sum;
      if (by_ln_pval_min > 0.0) {
        by_ln_pval_min = 0.0;
      }
      ln_pv_by[valid_allele_ct_m1] = by_ln_pval_min;
      for (uint32_t aidx = valid_allele_ct_m1; aidx; --aidx) {
        const double by_ln_pval = sorted_ln_pvals[aidx - 1] - log(u31tod(aidx)) + ln_harmonic_sum;
        if (by_ln_pval_min > by_ln_pval) {
          by_ln_pval_min = by_ln_pval;
        }
        ln_pv_by[aidx - 1] = by_ln_pval_min;
      }
    }

    char output_min_p_buf[24];
    uint32_t output_min_p_slen;
    if (!is_neglog10) {
      char* str_end = lntoa_g(output_min_ln, output_min_p_buf);
      output_min_p_slen = str_end - output_min_p_buf;
    } else {
      // -log10(p) output ignores --output-min-p now.
      // instead, set to maximum int32 to distinguish from plink 1.x's
      // much-less-extreme 'inf'.
      strcpy_k(output_min_p_buf, "2147483647");
      output_min_p_slen = 10;
    }
    const double valid_allele_ct_recip = 1.0 / valid_allele_ctd;
    double ln_pv_sidak_sd = -DBL_MAX;
    double ln_pv_holm = -DBL_MAX;
    uint32_t cur_allele_ct = 2;
    uintptr_t aidx = 0;
    for (; aidx < valid_allele_ct; ++aidx) {
      double ln_pval = sorted_ln_pvals[aidx];
      if (ln_pval > ln_pfilter) {
        break;
      }
      const uint32_t variant_uidx = sortbuf[aidx].variant_uidx;
      if (chr_col) {
        if (cip) {
          cswritep = chrtoa(cip, GetVariantChr(cip, variant_uidx), cswritep);
        } else {
          cswritep = strcpya(cswritep, chr_ids[variant_uidx]);
        }
        *cswritep++ = '\t';
      }
      if (variant_bps) {
        cswritep = u32toa_x(variant_bps[variant_uidx], '\t', cswritep);
      }
      cswritep = strcpya(cswritep, variant_ids[variant_uidx]);
      uintptr_t allele_idx_offset_base = variant_uidx * 2;
      if (allele_idx_offsets) {
        allele_idx_offset_base = allele_idx_offsets[variant_uidx];
        cur_allele_ct = allele_idx_offsets[variant_uidx + 1] - allele_idx_offset_base;
      }
      // allele_storage is null in the --adjust-file case where no allele
      // columns were requested; avoid pointer arithmetic on it.
      const char* const* cur_alleles = allele_storage? &(allele_storage[allele_idx_offset_base]) : nullptr;
      if (ref_col) {
        *cswritep++ = '\t';
        cswritep = strcpya(cswritep, cur_alleles[0]);
      }
      if (alt1_col) {
        *cswritep++ = '\t';
        cswritep = strcpya(cswritep, cur_alleles[1]);
      }
      if (alt_col) {
        *cswritep++ = '\t';
        for (uint32_t allele_idx = 1; allele_idx != cur_allele_ct; ++allele_idx) {
          if (unlikely(Cswrite(&css, &cswritep))) {
            goto Multcomp_ret_WRITE_FAIL;
          }
          cswritep = strcpyax(cswritep, cur_alleles[allele_idx], ',');
        }
        --cswritep;
      }
      if (provref_col) {
        *cswritep++ = '\t';
        *cswritep++ = (all_nonref || (nonref_flags && IsSet(nonref_flags, variant_uidx)))? 'Y' : 'N';
      }
      if (a1_col) {
        // The overflow buffer has room for two alleles beyond the ID; REF and
        // ALT1 may already be pending.
        if (unlikely(Cswrite(&css, &cswritep))) {
          goto Multcomp_ret_WRITE_FAIL;
        }
        *cswritep++ = '\t';
        const char* cur_allele;
        if (loaded_a1) {
          // --adjust-file hack
          cur_allele = loaded_a1[variant_uidx];
        } else {
          cur_allele = cur_alleles[sortbuf[aidx].allele_idx];
        }
        cswritep = strcpya(cswritep, cur_allele);
      }
      if (unadj_col) {
        adjust_print_ln(output_min_p_buf, unadj_sorted_ln_pvals[aidx], output_min_ln, output_min_p_slen, is_neglog10, &cswritep);
      }
      if (gc_col) {
        adjust_print_ln(output_min_p_buf, ln_pv_gc[aidx], output_min_ln, output_min_p_slen, is_neglog10, &cswritep);
      }
      const double aidx_d = swtod(aidx);
      if (qq_col) {
        *cswritep++ = '\t';
        double qq_val = (aidx_d + 0.5) * valid_allele_ct_recip;
        cswritep = dtoa_g(qq_val, cswritep);
      }
      if (bonf_col) {
        double bonf_ln_pval = ln_pval + ln_valid_allele_ct;
        if (bonf_ln_pval > 0.0) {
          bonf_ln_pval = 0.0;
        }
        adjust_print_ln(output_min_p_buf, bonf_ln_pval, output_min_ln, output_min_p_slen, is_neglog10, &cswritep);
      }
      if (holm_col) {
        if (ln_pv_holm < 0.0) {
          const double ln_pv_holm_new = ln_pval + log(u31tod(valid_allele_ct - aidx));
          if (ln_pv_holm_new > 0.0) {
            ln_pv_holm = 0.0;
          } else if (ln_pv_holm < ln_pv_holm_new) {
            ln_pv_holm = ln_pv_holm_new;
          }
        }
        adjust_print_ln(output_min_p_buf, ln_pv_holm, output_min_ln, output_min_p_slen, is_neglog10, &cswritep);
      }
      if (sidakss_col) {
        // avoid catastrophic cancellation for small p-values
        // 1 - (1-p)^c = 1 - e^{c log(1-p)} = -expm1(c log(1-p))
        // 2^{-7} threshold is arbitrary
        // 2^{-90} corresponds to cp + (cp)^2/2! == cp in double-precision
        // arithmetic, with several bits to spare
        double ln_pv_sidak_ss;
        if (ln_pval > -90 * kLn2) {
          const double pval = exp(ln_pval);
          double pv_sidak_ss;
          if (ln_pval >= -7 * kLn2) {
            pv_sidak_ss = 1 - pow(1 - pval, valid_allele_ctd);
          } else {
            pv_sidak_ss = -expm1(valid_allele_ctd * log1p(-pval));
          }
          ln_pv_sidak_ss = log(pv_sidak_ss);
        } else {
          // log(1-x) = -x - x^2/2 - x^3/3 + ...
          // 1 - exp(x) = -x - x^2/2! - x^3/3! - ...
          // if p <= 2^{-90},
          //   log(1-p) is -p
          //   1 - e^{-cp} is cp
          ln_pv_sidak_ss = ln_pval + ln_valid_allele_ct;
        }
        adjust_print_ln(output_min_p_buf, ln_pv_sidak_ss, output_min_ln, output_min_p_slen, is_neglog10, &cswritep);
      }
      if (sidaksd_col) {
        double ln_pv_sidak_sd_new;
        if (ln_pval > -90 * kLn2) {
          const double pval = exp(ln_pval);
          double pv_sidak_sd_new;
          if (ln_pval >= -7 * kLn2) {
            pv_sidak_sd_new = 1 - pow(1 - pval, valid_allele_ctd - aidx_d);
          } else {
            const double cur_exp = valid_allele_ctd - aidx_d;
            pv_sidak_sd_new = -expm1(cur_exp * log1p(-pval));
          }
          ln_pv_sidak_sd_new = log(pv_sidak_sd_new);
        } else {
          ln_pv_sidak_sd_new = ln_pval + log(valid_allele_ctd - aidx_d);
        }
        if (ln_pv_sidak_sd < ln_pv_sidak_sd_new) {
          ln_pv_sidak_sd = ln_pv_sidak_sd_new;
        }
        adjust_print_ln(output_min_p_buf, ln_pv_sidak_sd, output_min_ln, output_min_p_slen, is_neglog10, &cswritep);
      }
      if (fdrbh_col) {
        adjust_print_ln(output_min_p_buf, ln_pv_bh[aidx], output_min_ln, output_min_p_slen, is_neglog10, &cswritep);
      }
      if (ln_pv_by) {
        adjust_print_ln(output_min_p_buf, ln_pv_by[aidx], output_min_ln, output_min_p_slen, is_neglog10, &cswritep);
      }
      AppendBinaryEoln(&cswritep);
      if (unlikely(Cswrite(&css, &cswritep))) {
        goto Multcomp_ret_WRITE_FAIL;
      }
    }
    if (unlikely(CswriteCloseNull(&css, cswritep))) {
      goto Multcomp_ret_WRITE_FAIL;
    }
    if (aidx == valid_allele_ct) {
      logprintfww("--adjust%s values (%" PRIuPTR " test%s) written to %s .\n", cip? "" : "-file", aidx, (aidx == 1)? "" : "s", outname);
    } else {
      logprintfww("%" PRIuPTR " --adjust%s record%s (%" PRIuPTR " test%s, %" PRIuPTR " excluded by --pfilter) written to %s .\n", aidx, cip? "" : "-file", (aidx == 1)? "" : "s", valid_allele_ct, (valid_allele_ct == 1)? "" : "s", valid_allele_ct - aidx, outname);
    }
  }
  while (0) {
  Multcomp_ret_NOMEM:
    reterr = kPglRetNomem;
    break;
  Multcomp_ret_WRITE_FAIL:
    reterr = kPglRetWriteFail;
    break;
  }
 Multcomp_ret_1:
  CswriteCloseCond(&css, cswritep);
  BigstackReset(bigstack_mark);
  return reterr;
}

void InitMeta(MetaInfo* mip) {
  mip->fnames = nullptr;
  mip->chr_field = nullptr;
  mip->snp_field = nullptr;
  mip->bp_field = nullptr;
  mip->a1_field = nullptr;
  mip->a2_field = nullptr;
  mip->p_field = nullptr;
  mip->se_field = nullptr;
  mip->ess_field = nullptr;
  mip->flags = kfMeta0;
}

void CleanupMeta(MetaInfo* mip) {
  free_cond(mip->fnames);
  free_cond(mip->chr_field);
  free_cond(mip->snp_field);
  free_cond(mip->bp_field);
  free_cond(mip->a1_field);
  free_cond(mip->a2_field);
  free_cond(mip->p_field);
  free_cond(mip->se_field);
  free_cond(mip->ess_field);
}

// --meta-analysis: inverse-variance meta-analysis over several variant-based
// association reports.  As in PLINK 1.07, rows are matched by chromosome,
// position and variant ID (just ID with 'no-map'), and a row only joins its
// variant when its alleles are compatible with those of the variant's first
// row; within a file, only the first such row counts.
//
// Each file is read twice, once to size the record array and string arena
// exactly and once to fill them.  Growing either at an unknown rate is what
// the bigstack allocator has no good answer for.

// Chromosome names are normalized as under the default human chromosome set,
// which is what PLINK 1.07 matched on: "chr1" is "1", and "23" is "X".  Names
// that aren't recognized come back as UINT32_MAX (or UINT32_MAXM1 for large
// numbers), and are then compared as strings.
static uint32_t MetaChrCode(const char* chr) {
  const uint32_t code = GetChrCodeRaw(chr);
  switch (code) {
  case 23:
    return kChrRawX;
  case 24:
    return kChrRawY;
  case 25:
    return kChrRawXY;
  case 26:
    return kChrRawMT;
  }
  return code;
}

// Orders chromosome names that MetaChrCode() couldn't map.  Numeric names
// are compared numerically when both sides are numeric.
static int32_t MetaChrCmp(const char* chr1, const char* chr2) {
  if ((!chr1) || (!chr2)) {
    return 0;
  }
  uint32_t val1;
  uint32_t val2;
  const uint32_t numeric1 = !ScanUintDefcapx(chr1, &val1);
  const uint32_t numeric2 = !ScanUintDefcapx(chr2, &val2);
  if (numeric1 && numeric2) {
    if (val1 != val2) {
      return (val1 < val2)? -1 : 1;
    }
    return 0;
  }
  if (numeric1 != numeric2) {
    return numeric1? -1 : 1;
  }
  return strcmp(chr1, chr2);
}

// Compares (chromosome, position), with chromosomes in the usual 1..22, X, Y,
// XY, MT order and unrecognized names after those.
static int32_t MetaPosCmp(uint32_t chr_code1, const char* chr1, uint32_t bp1, uint32_t chr_code2, const char* chr2, uint32_t bp2) {
  if (chr_code1 != chr_code2) {
    return (chr_code1 < chr_code2)? -1 : 1;
  }
  if (chr_code1 >= UINT32_MAXM1) {
    const int32_t chr_cmp = MetaChrCmp(chr1, chr2);
    if (chr_cmp) {
      return chr_cmp;
    }
  }
  if (bp1 != bp2) {
    return (bp1 < bp2)? -1 : 1;
  }
  return 0;
}

typedef struct MetaRecordStruct {
  double beta;
  double se;
  double ln_pval;   // only filled for 'weighted-z'
  double ess;       // effective sample size, ditto
  const char* id;
  const char* a1;  // nullptr when alleles are unused
  const char* a2;  // nullptr when the file has no A2 column
  const char* chr;  // nullptr when 'no-map'
  uint32_t chr_code;  // MetaChrCode(chr); 0 when 'no-map'
  uint32_t bp;
  uint32_t file_idx;
} MetaRecord;

// Zero iff the two records belong to the same variant.
static int32_t MetaKeyCmp(const MetaRecord* mr1, const MetaRecord* mr2) {
  const int32_t id_cmp = strcmp(mr1->id, mr2->id);
  if (id_cmp) {
    return id_cmp;
  }
  return MetaPosCmp(mr1->chr_code, mr1->chr, mr1->bp, mr2->chr_code, mr2->chr, mr2->bp);
}

// Variant-major, so a variant's rows are adjacent.  The string arena is
// filled in input order, so comparing ID pointers then orders a variant's
// rows by file and then by line.
#ifdef __cplusplus
static inline bool operator<(const MetaRecord& lhs, const MetaRecord& rhs) {
  const int32_t key_cmp = MetaKeyCmp(&lhs, &rhs);
  if (key_cmp) {
    return (key_cmp < 0);
  }
  return (lhs.id < rhs.id);
}
#else
int32_t MetaRecordCmp(const void* aa, const void* bb) {
  const MetaRecord* mr1 = S_CAST(const MetaRecord*, aa);
  const MetaRecord* mr2 = S_CAST(const MetaRecord*, bb);
  const int32_t key_cmp = MetaKeyCmp(mr1, mr2);
  if (key_cmp) {
    return key_cmp;
  }
  return (mr1->id > mr2->id) - (mr1->id < mr2->id);
}
#endif

// Compares a record's alleles against its variant's reference orientation, as
// PLINK 1.07 does: a file with no A2 column has an empty A2, so the allele
// pairs must agree on whether A2 is known.  Returns 1 on a same-orientation
// match, -1 on an A1/A2 swap, 0 if the two are incompatible.
static int32_t MetaAlleleMatch(const MetaRecord* cur_rec, const char* ref_a1, const char* ref_a2) {
  const uint32_t a1_match = !strcmp(cur_rec->a1, ref_a1);
  if (ref_a2 && cur_rec->a2) {
    if (a1_match) {
      return !strcmp(cur_rec->a2, ref_a2);
    }
    return ((!strcmp(cur_rec->a1, ref_a2)) && (!strcmp(cur_rec->a2, ref_a1)))? -1 : 0;
  }
  if (ref_a2 || cur_rec->a2) {
    return 0;
  }
  return a1_match;
}

typedef struct MetaGroupStruct {
  const char* chr;
  uint32_t chr_code;
  uint32_t bp;
  uint32_t first_rec;
  uint32_t rec_ct;
} MetaGroup;

// Genomic order, then input order.
#ifdef __cplusplus
static inline bool operator<(const MetaGroup& lhs, const MetaGroup& rhs) {
  const int32_t pos_cmp = MetaPosCmp(lhs.chr_code, lhs.chr, lhs.bp, rhs.chr_code, rhs.chr, rhs.bp);
  if (pos_cmp) {
    return (pos_cmp < 0);
  }
  return (lhs.first_rec < rhs.first_rec);
}
#else
int32_t MetaGroupCmp(const void* aa, const void* bb) {
  const MetaGroup* mg1 = S_CAST(const MetaGroup*, aa);
  const MetaGroup* mg2 = S_CAST(const MetaGroup*, bb);
  const int32_t pos_cmp = MetaPosCmp(mg1->chr_code, mg1->chr, mg1->bp, mg2->chr_code, mg2->chr, mg2->bp);
  if (pos_cmp) {
    return pos_cmp;
  }
  return S_CAST(int32_t, mg1->first_rec) - S_CAST(int32_t, mg2->first_rec);
}
#endif

// Fills col_skips/col_types for one input file; shared by both passes so the
// two cannot disagree about which columns they are reading.
static PglErr MetaSetupCols(const MetaInfo* mip, const char* header_start, const char* fname, uint32_t no_map, uint32_t no_allele, uint32_t input_is_beta, uint32_t weighted_z, uint32_t* col_skips, uint32_t* col_types, uint32_t* relevant_col_ct_ptr, uint32_t* has_a2_ptr) {
  // [0] CHROM/CHR, [1] ID/SNP, [2] POS/BP, [3] A1, [4] A2, [5] effect, [6] SE,
  // [7] P, [8] effective sample size
  const char* col_search_order[9];
  col_search_order[0] = no_map? "" : (mip->chr_field? mip->chr_field : "CHROM\0CHR\0");
  col_search_order[1] = mip->snp_field? mip->snp_field : "ID\0SNP\0";
  col_search_order[2] = no_map? "" : (mip->bp_field? mip->bp_field : "POS\0BP\0");
  col_search_order[3] = no_allele? "" : (mip->a1_field? mip->a1_field : "A1\0");
  col_search_order[4] = no_allele? "" : (mip->a2_field? mip->a2_field : "A2\0");
  col_search_order[5] = input_is_beta? "BETA\0" : "OR\0";
  col_search_order[6] = mip->se_field? mip->se_field : "SE\0";
  col_search_order[7] = weighted_z? (mip->p_field? mip->p_field : "P\0") : "";
  col_search_order[8] = weighted_z? (mip->ess_field? mip->ess_field : "OBS_CT\0NMISS\0") : "";
  uint32_t found_type_bitset;
  PglErr reterr = SearchHeaderLine(header_start, col_search_order, "--meta-analysis", 9, relevant_col_ct_ptr, &found_type_bitset, col_skips, col_types);
  if (unlikely(reterr)) {
    return reterr;
  }
  if (unlikely(!(found_type_bitset & 0x2))) {
    snprintf(g_logbuf, kLogbufSize, "Error: No variant ID field found in %s.\n", fname);
    return kPglRetInconsistentInput;
  }
  if (unlikely(!(found_type_bitset & 0x20))) {
    snprintf(g_logbuf, kLogbufSize, "Error: No %s field found in %s.\n", input_is_beta? "BETA" : "OR", fname);
    return kPglRetInconsistentInput;
  }
  if (unlikely(!(found_type_bitset & 0x40))) {
    snprintf(g_logbuf, kLogbufSize, "Error: No SE field found in %s.\n", fname);
    return kPglRetInconsistentInput;
  }
  if (unlikely((!no_map) && ((found_type_bitset & 0x5) != 0x5))) {
    snprintf(g_logbuf, kLogbufSize, "Error: No chromosome and/or position field found in %s.  ('no-map' ignores them.)\n", fname);
    return kPglRetInconsistentInput;
  }
  if (unlikely((!no_allele) && (!(found_type_bitset & 0x8)))) {
    snprintf(g_logbuf, kLogbufSize, "Error: No A1 field found in %s.  ('no-allele' ignores it.)\n", fname);
    return kPglRetInconsistentInput;
  }
  if (unlikely(weighted_z && ((found_type_bitset & 0x180) != 0x180))) {
    snprintf(g_logbuf, kLogbufSize, "Error: 'weighted-z' requires p-value and effective sample size fields, and %s is\nmissing at least one.\n", fname);
    return kPglRetInconsistentInput;
  }
  *has_a2_ptr = (found_type_bitset >> 4) & 1;
  return kPglRetSuccess;
}

// Returns log-likelihood for the given tau^2, maximized over the mean effect.
static double MetaMlLoglik(const double* betas, const double* vars, uint32_t study_ct, double min_var, double tau2) {
  double sum_w = 0.0;
  double sum_wbeta = 0.0;
  for (uint32_t sidx = 0; sidx != study_ct; ++sidx) {
    const double ww = (min_var + tau2) / (vars[sidx] + tau2);
    sum_w += ww;
    sum_wbeta += ww * betas[sidx];
  }
  const double mu = sum_wbeta / sum_w;
  double loglik = 0.0;
  for (uint32_t sidx = 0; sidx != study_ct; ++sidx) {
    const double ss = vars[sidx] + tau2;
    const double dxx = betas[sidx] - mu;
    loglik -= 0.5 * log(2 * kPi * ss) + dxx * dxx / (2 * ss);
  }
  return loglik;
}

// The log-likelihood is analyzed as a function of
//   x := log(min_var + tau^2)
// because the weights w_i := 1 / (var_i + tau^2) are well-behaved then.  Let
//   r_i := w_i / max(w), so 0 < r_i <= 1
//   mu := weighted mean of the effects
//   z_i := (beta_i - mu) * sqrt(max(w))
//   R_k := sum_i r_i^k, B_k := sum_i r_i^k * z_i^2, S := sum_i r_i^2 * z_i
// The log-likelihood's derivative with respect to x is g / 2, where
//   g = B_2 - R_1
// Using dr_i/dx = r_i * (1 - r_i) and dz_i/dx = S / R_1 - z_i / 2, we have
//   g' = B_2 - 2 * B_3 + 2 * S^2 / R_1 - R_1 + R_2
// and the following bounds:
//   |B_2'| <= B_2, since B_2' = B_2 - 2 * B_3 + 2 * S^2 / R_1, and
//     S^2 <= R_1 * B_3 (Cauchy-Schwarz).
//   |g''| <= B_2 + 0.0963 * (study_ct - 1).  Defining a_i := r_i * z_i and
//     c := S / R_1, g'' is the sum of
//       B_2 - 6 * sum_i r_i * (1 - r_i) * (a_i - c)^2
//     which is in [-B_2 / 2, B_2], and
//       -sum_i r_i * (1 - r_i) * (1 - 2 * r_i)
//     where each term's absolute value is at most sqrt(3) / 18, and the most
//     precise study's term is zero.
//   R_1 is nondecreasing, and is never larger than study_ct.
//   B_1 (Cochran's Q) is nonincreasing, and is never smaller than B_2.
typedef struct MetaMlStateStruct {
  double g;
  double g_deriv;
  double b1;
  double b2;
  double r1;
} MetaMlState;

static void MetaMlEval(const double* betas, const double* vars, uint32_t study_ct, double min_var, double tau2, MetaMlState* statep) {
  const double hh = min_var + tau2;
  const double sqrt_h = sqrt(hh);
  double r1 = 0.0;
  double r_beta_sum = 0.0;
  for (uint32_t sidx = 0; sidx != study_ct; ++sidx) {
    const double rr = hh / (vars[sidx] + tau2);
    r1 += rr;
    r_beta_sum += rr * betas[sidx];
  }
  const double mu = r_beta_sum / r1;
  double r2 = 0.0;
  double b1 = 0.0;
  double b2 = 0.0;
  double b3 = 0.0;
  double ss = 0.0;
  for (uint32_t sidx = 0; sidx != study_ct; ++sidx) {
    const double cur_w = 1.0 / (vars[sidx] + tau2);
    const double rr = hh * cur_w;
    const double dxx = betas[sidx] - mu;
    // r_i * z_i, computed in a way that doesn't lose the contribution of a
    // study with a huge effect when r_i underflows.
    const double rz = (dxx * sqrt_h) * cur_w;
    const double r2z2 = rz * rz;
    r2 += rr * rr;
    b1 += dxx * dxx * cur_w;
    b2 += r2z2;
    b3 += rr * r2z2;
    ss += rr * rz;
  }
  // B_2 <= B_1, but this may not be true after rounding.  Enforce it here, so
  // that g is never positive when B_1 <= R_1; otherwise, a maximum at the point
  // where the scan ends could be missed.
  statep->g = MINV(b1, b2) - r1;
  statep->g_deriv = b2 - 2 * b3 + 2 * ss * ss / r1 - r1 + r2;
  statep->b1 = b1;
  statep->b2 = b2;
  statep->r1 = r1;
}

// Returns exp(distance from x to the next point to check) - 1: either g has the same
// sign on the entire interval, g is monotonic on it, or it's so short that a
// skipped maximum can't matter.
static double MetaMlStep(const MetaMlState* statep, uint32_t study_ct) {
  const double b2 = statep->b2;
  const double study_ct_d = u31tod(study_ct);
  // 1. Use the bound on |B_2'|.
  if (!(b2 < 1e280)) {
    return 1e280 / study_ct_d - 1.0;
  }
  const double b2_ratio = (statep->g > 0.0)? (b2 / study_ct_d) : (statep->r1 / MAXV(b2, 1e-280));
  if (b2_ratio >= 1.6488) {
    return b2_ratio - 1.0;
  }
  // 2. Use the bound on |g''|.  B_2 can't increase by more than a factor of
  //    exp(0.5) if the step size is limited to 0.5; and it can never exceed the
  //    current B_1.
  double max_step = 0.5;
  double max_b2 = 1.6488 * b2;
  if (statep->b1 <= max_b2) {
    max_step = DBL_MAX;
    max_b2 = statep->b1;
  }
  const double g2_bound = max_b2 + 0.0963 * (study_ct_d - 1);
  const double abs_g = fabs(statep->g);
  const double abs_g_deriv = fabs(statep->g_deriv);
  const double root_term = sqrt(abs_g_deriv * abs_g_deriv + 2 * g2_bound * abs_g);
  double step;
  if ((statep->g > 0.0) == (statep->g_deriv > 0.0)) {
    // g is moving away from zero, and can't return to it before this.
    step = (root_term + abs_g_deriv) / g2_bound;
  } else {
    // g can't reach zero before the first value, and is monotonic up to the
    // second.
    step = MAXV(root_term - abs_g_deriv, abs_g_deriv) / g2_bound;
  }
  step = MINV(step, max_step);
  // If this minimum is reached, |g| is O(g2_bound * 10^-6) on the interval, and
  // the log-likelihood can't vary by more than O(g2_bound * 10^-9).
  step = MAXV(step, 0.001);
  // This is smaller than exp(step) - 1.
  return step * (1.0 + 0.5 * step);
}

// Han & Eskin (2011) RE2, the random-effects test their paper proposes for
// genome-wide meta-analysis.  DerSimonian-Laird, which is what PLINK 1.x
// reports, assumes heterogeneity under the null and is badly underpowered
// here; RE2 instead tests (mu = 0, tau^2 = 0) jointly against both free, so a
// variant with a real effect in only some studies still registers.
//
// Fits the random-effects model by maximum likelihood, and returns the maximized
// log-likelihood.  tau^2 is truncated at zero, which is what puts it on the
// boundary of its parameter space.
//
// The likelihood may have multiple local maxima (including tau^2 = 0) when
// variances differ, so we scan for all of them, instead of using the usual
// fixed-point iteration.  Each step is small enough that no maximum can be
// skipped, except possibly for one which is higher than an endpoint by a
// negligible amount.
double MetaRandomEffectsMl(const double* betas, const double* vars, uint32_t study_ct, double* tau2_ptr) {
  double min_var = vars[0];
  for (uint32_t sidx = 1; sidx != study_ct; ++sidx) {
    min_var = MINV(min_var, vars[sidx]);
  }
  double best_tau2 = 0.0;
  double best_loglik = MetaMlLoglik(betas, vars, study_ct, min_var, 0.0);
  double prev_tau2 = 0.0;
  MetaMlState state;
  MetaMlEval(betas, vars, study_ct, min_var, 0.0, &state);
  // Since B_2 <= B_1, and B_1 - R_1 is nonincreasing, g can't be positive
  // anymore once B_1 <= R_1.
  while (state.b1 > state.r1) {
    const double prev_g = state.g;
    const double cur_tau2 = prev_tau2 + (min_var + prev_tau2) * MetaMlStep(&state, study_ct);
    if (cur_tau2 > DBL_MAX) {
      break;
    }
    MetaMlEval(betas, vars, study_ct, min_var, cur_tau2, &state);
    if ((prev_g > 0.0) && (state.g <= 0.0)) {
      // Local maximum in (prev_tau2, cur_tau2].  Use the Illinois variant of
      // regula falsi to locate it.
      double lo = prev_tau2;
      double lo_g = prev_g;
      double hi = cur_tau2;
      double hi_g = state.g;
      double root = hi;
      int32_t last_side = 0;
      for (uint32_t iter = 0; iter != 100; ++iter) {
        const double prev_root = root;
        root = lo + (hi - lo) * (lo_g / (lo_g - hi_g));
        if (fabs(root - prev_root) < 1e-10 * (min_var + root)) {
          break;
        }
        MetaMlState root_state;
        MetaMlEval(betas, vars, study_ct, min_var, root, &root_state);
        if (root_state.g > 0.0) {
          lo = root;
          lo_g = root_state.g;
          if (last_side == 1) {
            hi_g *= 0.5;
          }
          last_side = 1;
        } else {
          hi = root;
          hi_g = root_state.g;
          if (last_side == -1) {
            lo_g *= 0.5;
          }
          last_side = -1;
        }
      }
      const double cur_loglik = MetaMlLoglik(betas, vars, study_ct, min_var, root);
      if (cur_loglik > best_loglik) {
        best_loglik = cur_loglik;
        best_tau2 = root;
      }
    }
    prev_tau2 = cur_tau2;
  }
  *tau2_ptr = best_tau2;
  return best_loglik;
}

// Returns ln(p) for the RE2 statistic.  Its asymptotic null is a 50:50 mixture
// of chi-square with 1 and 2 degrees of freedom, so the two tails are combined
// in log space to stay accurate far out.
double MetaRe2LnP(double stat) {
  // ChisqToLnP() returns -inf when stat > ~1e154, and the subtractions below
  // would then yield NaN.  The p-value is reported as 0 far before this cap.
  if (!(stat < 1e150)) {
    stat = 1e150;
  }
  const double ln_p1 = ChisqToLnP(stat, 1);
  const double ln_p2 = ChisqToLnP(stat, 2);
  const double ln_max = MAXV(ln_p1, ln_p2);
  return ln_max + log(0.5) + log(exp(ln_p1 - ln_max) + exp(ln_p2 - ln_max));
}

// Adds xx to an exact sum, represented as nonoverlapping doubles in increasing
// order of magnitude (Shewchuk's algorithm).  These can't occupy more than ~40
// array elements.
static void MetaExactAdd(double xx, double* partials, uint32_t* partial_ctp) {
  const uint32_t partial_ct = *partial_ctp;
  uint32_t new_ct = 0;
  for (uint32_t uii = 0; uii != partial_ct; ++uii) {
    double err;
    xx = qd_two_sum(xx, partials[uii], &err);
    if (err != 0.0) {
      partials[new_ct++] = err;
    }
  }
  partials[new_ct++] = xx;
  *partial_ctp = new_ct;
}

static void MetaExactAddProduct(double xx, double yy, double* partials, uint32_t* partial_ctp) {
  double err;
  const double prod = qd_two_prod(xx, yy, &err);
  MetaExactAdd(err, partials, partial_ctp);
  MetaExactAdd(prod, partials, partial_ctp);
}

// Returns sum of (min_se / se)^2 * beta.
// min_se / se is represented as a sum of up to term_ct doubles, where each term
// is ~2^-53 times as large as the previous one.  term_ct is increased until
// rounding error is known to be negligible.  It's sufficient unless effects
// cancel to within a factor of ~2^-800; then 0 is returned.
static double MetaPreciseNumer(const MetaRecord* recs, uint32_t study_ct, double min_se) {
  int32_t min_se_exp;
  const double min_se_frac = frexp(min_se, &min_se_exp);
  for (uint32_t term_ct = 2; term_ct <= 16; term_ct *= 2) {
    double partials[64];
    uint32_t partial_ct = 0;
    double err_bound = 0.0;
    for (uint32_t sidx = 0; sidx != study_ct; ++sidx) {
      int32_t se_exp;
      const double se_frac = frexp(recs[sidx].se, &se_exp);
      // Long division.  Each remainder is exactly representable.
      double quotients[16];
      double remainder = min_se_frac;
      uint32_t quotient_ct = 0;
      do {
        const double cur_quotient = remainder / se_frac;
        double prod_lo;
        const double prod = qd_two_prod(cur_quotient, se_frac, &prod_lo);
        remainder = (remainder - prod) - prod_lo;
        quotients[quotient_ct++] = cur_quotient;
      } while ((remainder != 0.0) && (quotient_ct != term_ct));
      // Square it, and multiply by beta.
      const double scaled_beta = ldexp(recs[sidx].beta, 2 * (min_se_exp - se_exp));
      for (uint32_t uii = 0; uii != quotient_ct; ++uii) {
        double prod_lo;
        const double prod = qd_two_prod(quotients[uii], scaled_beta, &prod_lo);
        const uint32_t ujj_stop = MINV(quotient_ct, term_ct - uii);
        for (uint32_t ujj = 0; ujj != ujj_stop; ++ujj) {
          MetaExactAddProduct(prod_lo, quotients[ujj], partials, &partial_ct);
          MetaExactAddProduct(prod, quotients[ujj], partials, &partial_ct);
        }
      }
      if ((remainder != 0.0) || (2 * quotient_ct > term_ct + 1)) {
        // Omitted terms are smaller than this.
        err_bound += ldexp(fabs(scaled_beta), 10 - 53 * S_CAST(int32_t, term_ct));
      }
    }
    double numer = 0.0;
    for (uint32_t uii = 0; uii != partial_ct; ++uii) {
      numer += partials[uii];
    }
    // 2^20
    if (fabs(numer) >= err_bound * 1048576) {
      return numer;
    }
  }
  return 0.0;
}

// Same as ScantokDouble(), except that *valp is correctly rounded.
// (ScantokDouble() may be off in the last few bits, which matters when effects
// cancel.)
static BoolErr MetaScanDouble(const char* token, double* valp) {
  static const double kPow10[] = {1, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9, 1e10, 1e11, 1e12, 1e13, 1e14, 1e15, 1e16, 1e17, 1e18, 1e19, 1e20, 1e21, 1e22};
  const char* str_iter = token;
  const uint32_t is_negative = (*str_iter == '-');
  if (is_negative || (*str_iter == '+')) {
    ++str_iter;
  }
  // Fast path: when the digits and the power of 10 are exactly representable,
  // there's a single rounding step.
  const char* digits_start = str_iter;
  uint64_t digits = 0;  // may wrap around in slow case
  int32_t e10 = 0;
  uint32_t cur_digit = ctou32(*str_iter) - 48;
  while (cur_digit < 10) {
    digits = digits * 10 + cur_digit;
    cur_digit = ctou32(*(++str_iter)) - 48;
  }
  uintptr_t digit_ct = str_iter - digits_start;
  if (*str_iter == '.') {
    const char* decimals_start = &(str_iter[1]);
    cur_digit = ctou32(*(++str_iter)) - 48;
    while (cur_digit < 10) {
      digits = digits * 10 + cur_digit;
      cur_digit = ctou32(*(++str_iter)) - 48;
    }
    e10 = -S_CAST(int32_t, str_iter - decimals_start);
    digit_ct += str_iter - decimals_start;
  }
  if ((!digit_ct) || (digit_ct > 15)) {
    goto MetaScanDouble_slow;
  }
  if ((*str_iter == 'e') || (*str_iter == 'E')) {
    ++str_iter;
    const uint32_t exp_is_negative = (*str_iter == '-');
    if (exp_is_negative || (*str_iter == '+')) {
      ++str_iter;
    }
    // 1-2 digits
    int32_t cur_exp = ctou32(*str_iter) - 48;
    if (S_CAST(uint32_t, cur_exp) >= 10) {
      goto MetaScanDouble_slow;
    }
    cur_digit = ctou32(*(++str_iter)) - 48;
    if (cur_digit < 10) {
      cur_exp = cur_exp * 10 + cur_digit;
      ++str_iter;
    }
    e10 += exp_is_negative? (-cur_exp) : cur_exp;
  }
  if (IsSpaceOrEoln(*str_iter) && (e10 >= -22) && (e10 <= 22)) {
    double dxx = S_CAST(double, S_CAST(int64_t, digits));
    if (e10 < 0) {
      dxx /= kPow10[-e10];
    } else {
      dxx *= kPow10[e10];
    }
    *valp = is_negative? (-dxx) : dxx;
    return 0;
  }
 MetaScanDouble_slow:
  if (!ScantokDouble(token, valp)) {
    return 1;
  }
  *valp = strtod(token, nullptr);
  return 0;
}

// Returns inverse-variance-weighted mean effect when between-study variance is
// tau^2, and sets *zz_ptr to its z-score.
double MetaPooledEffect(const MetaRecord* recs, uint32_t study_ct, double min_se, double tau, double* zz_ptr) {
  // Largest weight is 0.5..1.
  const double scale = MAXV(min_se, tau);
  const double scaled_tau = tau / scale;
  const double scaled_tau2 = scaled_tau * scaled_tau;
  double sum_w = 0.0;
  double sum_wbeta = 0.0;
  double sum_abs_wbeta = 0.0;
  double max_se = 0.0;
  for (uint32_t sidx = 0; sidx != study_ct; ++sidx) {
    const double cur_beta = recs[sidx].beta;
    max_se = MAXV(max_se, recs[sidx].se);
    const double scaled_se = recs[sidx].se / scale;
    double wbeta;
    if (scaled_se < 1e150) {
      const double ww = 1.0 / (scaled_se * scaled_se + scaled_tau2);
      wbeta = ww * cur_beta;
      sum_w += ww;
    } else {
      // Square may overflow, but a huge effect can still matter.  scaled_tau2
      // is negligible here, as is this study's contribution to sum_w.
      wbeta = (cur_beta / scaled_se) / scaled_se;
    }
    sum_wbeta += wbeta;
    sum_abs_wbeta += fabs(wbeta);
  }
  // When effects cancel, rounding error in sum_wbeta may be many times larger
  // than a tiny SE.
  if (fabs(sum_wbeta) < sum_abs_wbeta * 1e-6) {
    if ((tau == 0.0) || (max_se == min_se)) {
      sum_wbeta = MetaPreciseNumer(recs, study_ct, min_se);
      if (tau != 0.0) {
        // All weights are equal.
        sum_wbeta *= sum_w / u31tod(study_ct);
      }
    } else if (fabs(sum_wbeta) <= sum_abs_wbeta * u31tod(study_ct + 8) * k2m52) {
      // Rounding error in tau has a comparable effect, so a precise sum
      // wouldn't help.  This is tiny compared to tau, so the p-value isn't
      // affected; just avoid reporting rounding error as a nonzero effect.
      sum_wbeta = 0.0;
    }
  }
  const double pooled_beta = sum_wbeta / sum_w;
  *zz_ptr = (pooled_beta / scale) * sqrt(sum_w);
  return pooled_beta;
}

static double MetaZscoreToLnP(double zz) {
  // Square must not overflow.  P-value is reported as 0 far before this cap.
  return ZscoreToLnP(MINV(fabs(zz), 1e75));
}

// Returns ln(p) for the RE2 test, and sets *tau2_ptr to the maximum-likelihood
// between-study variance.  betas and vars are workspaces.
static double MetaRe2(const MetaRecord* recs, uint32_t study_ct, uint32_t ref_rec_idx, double* betas, double* vars, double* tau2_ptr) {
  // Change the effects' unit so that squares can't overflow or underflow.
  // Since the unit is a power of 2, this doesn't add rounding error.
  double max_val = 0.0;
  for (uint32_t sidx = 0; sidx != study_ct; ++sidx) {
    const double cur_max = MAXV(fabs(recs[sidx].beta), recs[sidx].se);
    max_val = MAXV(max_val, cur_max);
  }
  int32_t min_exp;
  int32_t max_exp;
  frexp(recs[ref_rec_idx].se, &min_exp);
  frexp(max_val, &max_exp);
  // Scaled SEs are at least 2^-480, so that squares are far from the denormal
  // range (denormals are flushed to zero).
  const double unit = ldexp(1.0, MINV((min_exp + max_exp) / 2, min_exp + 480));
  const double min_se = recs[ref_rec_idx].se / unit;
  double loglik_null = 0.0;
  for (uint32_t sidx = 0; sidx != study_ct; ++sidx) {
    double cur_beta = recs[sidx].beta / unit;
    double cur_se = recs[sidx].se / unit;
    const double cur_max = MAXV(fabs(cur_beta), cur_se);
    if (cur_max > 1e152) {
      // More than ~290 orders of magnitude between this and the smallest SE.
      // Preserve this study's z-score, unless it's astronomically large.
      cur_beta *= 1e152 / cur_max;
      cur_se = MAXV(cur_se * (1e152 / cur_max), min_se);
    }
    const double cur_var = cur_se * cur_se;
    betas[sidx] = cur_beta;
    vars[sidx] = cur_var;
    loglik_null -= 0.5 * log(2 * kPi * cur_var) + cur_beta * cur_beta / (2 * cur_var);
  }
  // The maximized likelihood doesn't depend on the effects' origin; centering
  // prevents rounding error in mu from exceeding tiny SEs.
  const double ref_beta = betas[ref_rec_idx];
  for (uint32_t sidx = 0; sidx != study_ct; ++sidx) {
    betas[sidx] -= ref_beta;
  }
  double tau2;
  const double loglik_alt = MetaRandomEffectsMl(betas, vars, study_ct, &tau2);
  *tau2_ptr = tau2 * unit * unit;
  // Difference can only be negative through roundoff; the alternative contains
  // the null.
  const double stat = 2 * (loglik_alt - loglik_null);
  return MetaRe2LnP((stat < 0.0)? 0.0 : stat);
}

PglErr MetaAnalysis(const MetaInfo* mip, uint32_t max_thread_ct, char* outname, char* outname_end) {
  unsigned char* bigstack_mark = g_bigstack_base;
  char* cswritep = nullptr;
  CompressStreamState css;
  PreinitCstream(&css);
  TextStream txs;
  PreinitTextStream(&txs);
  uintptr_t line_idx = 0;
  const char* cur_fname = nullptr;
  PglErr reterr = kPglRetSuccess;
  {
    const MetaFlags flags = mip->flags;
    const uint32_t qt_mode = (flags / kfMetaQt) & 1;
    const uint32_t no_map = (flags / kfMetaNoMap) & 1;
    const uint32_t no_allele = no_map || ((flags / kfMetaNoAllele) & 1);
    const uint32_t study_col = (flags / kfMetaStudy) & 1;
    const uint32_t report_all = (flags / kfMetaReportAll) & 1;
    const uint32_t output_zst = (flags / kfMetaZs) & 1;
    const uint32_t weighted_z = (flags / kfMetaWeightedZ) & 1;
    const uint32_t re2 = (flags / kfMetaRe2) & 1;
    // Effect sizes are betas internally; an OR column is logged on the way in.
    const uint32_t input_is_beta = ((flags / kfMetaLogscale) & 1) || qt_mode;

    uint32_t file_ct = 0;
    {
      const char* fname_iter = mip->fnames;
      while (*fname_iter) {
        ++file_ct;
        fname_iter = strnul(fname_iter);
        ++fname_iter;
      }
    }
    if (unlikely(file_ct < 2)) {
      logerrputs("Error: --meta-analysis requires at least two files.\n");
      goto MetaAnalysis_ret_INCONSISTENT_INPUT;
    }

    uintptr_t record_ct = 0;
    uintptr_t str_byte_ct = 0;
    // longest CHR/A1/A2 token, which sizes the output buffer
    uint32_t max_other_slen = 0;
    uint64_t p_underflow_ct = 0;
    MetaRecord* records = nullptr;
    char* str_arena = nullptr;
    char* str_iter = nullptr;
    for (uint32_t pass_idx = 0; pass_idx != 2; ++pass_idx) {
      if (pass_idx == 1) {
        if (unlikely(!record_ct)) {
          logerrputs("Error: --meta-analysis: No usable rows.\n");
          goto MetaAnalysis_ret_INCONSISTENT_INPUT;
        }
        if (unlikely(BIGSTACK_ALLOC_X(MetaRecord, record_ct, &records) ||
                     bigstack_alloc_c(str_byte_ct, &str_arena))) {
          goto MetaAnalysis_ret_NOMEM;
        }
        str_iter = str_arena;
        record_ct = 0;
      }
      const char* fname_iter = mip->fnames;
      for (uint32_t file_idx = 0; file_idx != file_ct; ++file_idx) {
        cur_fname = fname_iter;
        line_idx = 0;
        reterr = SizeAndInitTextStream(cur_fname, bigstack_left() / 8, max_thread_ct, &txs);
        if (unlikely(reterr)) {
          goto MetaAnalysis_ret_TSTREAM_FAIL;
        }
        const char* header_start;
        do {
          ++line_idx;
          header_start = TextGet(&txs);
          if (unlikely(!header_start)) {
            reterr = TextStreamRawErrcode(&txs);
            if (reterr == kPglRetEof) {
              snprintf(g_logbuf, kLogbufSize, "Error: %s is empty.\n", cur_fname);
              goto MetaAnalysis_ret_MALFORMED_INPUT_WW;
            }
            goto MetaAnalysis_ret_TSTREAM_FAIL;
          }
        } while (strequal_k_unsafe(header_start, "##"));
        if (*header_start == '#') {
          ++header_start;
        }
        uint32_t col_skips[9];
        uint32_t col_types[9];
        uint32_t relevant_col_ct;
        uint32_t has_a2 = 0;  // spurious gcc warning
        reterr = MetaSetupCols(mip, header_start, cur_fname, no_map, no_allele, input_is_beta, weighted_z, col_skips, col_types, &relevant_col_ct, &has_a2);
        if (unlikely(reterr)) {
          if (reterr == kPglRetInconsistentInput) {
            goto MetaAnalysis_ret_INCONSISTENT_INPUT_WW;
          }
          goto MetaAnalysis_ret_1;
        }
        while (1) {
          ++line_idx;
          const char* line_start = TextGet(&txs);
          if (!line_start) {
            break;
          }
          const char* token_ptrs[9];
          uint32_t token_slens[9];
          if (unlikely(!TokenLexK0(line_start, col_types, col_skips, relevant_col_ct, token_ptrs, token_slens))) {
            goto MetaAnalysis_ret_MISSING_TOKENS;
          }
          double effect;
          if (MetaScanDouble(token_ptrs[5], &effect)) {
            continue;  // NA rows are skipped, as in PLINK 1.x
          }
          double se;
          if (MetaScanDouble(token_ptrs[6], &se) || (se <= 0.0)) {
            continue;
          }
          {
            // The inverse-variance weight 1/se^2, and its square, must be
            // finite; otherwise the fixed-effect estimate is NaN.
            const double cur_w = 1.0 / (se * se);
            if (!(cur_w * cur_w <= DBL_MAX)) {
              continue;
            }
          }
          double cur_ln_pval = 0.0;
          double cur_ess = 0.0;
          if (weighted_z) {
            if ((!ScantokLn(token_ptrs[7], &cur_ln_pval)) || (cur_ln_pval > 0.0)) {
              continue;
            }
            if (cur_ln_pval == -DBL_MAX) {
              // truncate to log(DBL_MIN)
              p_underflow_ct += pass_idx;
              cur_ln_pval = -708.3964185322641;
            }
            if ((!ScantokDouble(token_ptrs[8], &cur_ess)) || (cur_ess <= 0.0)) {
              continue;
            }
          }
          if (!input_is_beta) {
            if (effect <= 0.0) {
              continue;
            }
            effect = log(effect);
          }
          if (!(fabs(effect) <= DBL_MAX)) {
            continue;
          }
          uint32_t bp = 0;
          if (!no_map) {
            if (ScanUintDefcapx(token_ptrs[2], &bp)) {
              continue;
            }
          }
          const uint32_t id_slen = token_slens[1];
          if (unlikely(id_slen > kMaxIdSlen)) {
            snprintf(g_logbuf, kLogbufSize, "Error: Variant ID on line %" PRIuPTR " of %s is longer than " MAX_ID_SLEN_STR " characters.\n", line_idx, cur_fname);
            goto MetaAnalysis_ret_MALFORMED_INPUT_WW;
          }
          uintptr_t cur_str_bytes = id_slen + 1;
          if (!no_map) {
            cur_str_bytes += token_slens[0] + 1;
          }
          if (!no_allele) {
            cur_str_bytes += token_slens[3] + 1;
            if (has_a2) {
              cur_str_bytes += token_slens[4] + 1;
            }
          }
          if (!pass_idx) {
            if ((!no_map) && (token_slens[0] > max_other_slen)) {
              max_other_slen = token_slens[0];
            }
            if (!no_allele) {
              if (token_slens[3] > max_other_slen) {
                max_other_slen = token_slens[3];
              }
              if (has_a2 && (token_slens[4] > max_other_slen)) {
                max_other_slen = token_slens[4];
              }
            }
            str_byte_ct += cur_str_bytes;
          } else {
            MetaRecord* cur_rec = &(records[record_ct]);
            cur_rec->beta = effect;
            cur_rec->se = se;
            cur_rec->ln_pval = cur_ln_pval;
            cur_rec->ess = cur_ess;
            cur_rec->bp = bp;
            cur_rec->file_idx = file_idx;
            cur_rec->id = str_iter;
            str_iter = memcpyax(str_iter, token_ptrs[1], id_slen, '\0');
            if (no_map) {
              cur_rec->chr = nullptr;
              cur_rec->chr_code = 0;
            } else {
              cur_rec->chr = str_iter;
              str_iter = memcpyax(str_iter, token_ptrs[0], token_slens[0], '\0');
              cur_rec->chr_code = MetaChrCode(cur_rec->chr);
            }
            if (no_allele) {
              cur_rec->a1 = nullptr;
              cur_rec->a2 = nullptr;
            } else {
              cur_rec->a1 = str_iter;
              str_iter = memcpyax(str_iter, token_ptrs[3], token_slens[3], '\0');
              if (has_a2) {
                cur_rec->a2 = str_iter;
                str_iter = memcpyax(str_iter, token_ptrs[4], token_slens[4], '\0');
              } else {
                cur_rec->a2 = nullptr;
              }
            }
          }
          ++record_ct;
        }
        if (unlikely(TextStreamErrcode2(&txs, &reterr))) {
          goto MetaAnalysis_ret_TSTREAM_FAIL;
        }
        if (unlikely(CleanupTextStream2(cur_fname, &txs, &reterr))) {
          goto MetaAnalysis_ret_1;
        }
        fname_iter = strnul(fname_iter);
        ++fname_iter;
      }
    }
    cur_fname = nullptr;

    STD_SORT(record_ct, MetaRecordCmp, records);

    // Group by variant, then order the groups genomically.
    uintptr_t group_ct = 0;
    for (uintptr_t rec_idx = 0; rec_idx != record_ct; ) {
      uintptr_t rec_idx_end = rec_idx + 1;
      while ((rec_idx_end != record_ct) && (!MetaKeyCmp(&(records[rec_idx_end]), &(records[rec_idx])))) {
        ++rec_idx_end;
      }
      ++group_ct;
      rec_idx = rec_idx_end;
    }
    MetaGroup* groups;
    if (unlikely(BIGSTACK_ALLOC_X(MetaGroup, group_ct, &groups))) {
      goto MetaAnalysis_ret_NOMEM;
    }
    {
      uintptr_t group_idx = 0;
      for (uintptr_t rec_idx = 0; rec_idx != record_ct; ) {
        uintptr_t rec_idx_end = rec_idx + 1;
        while ((rec_idx_end != record_ct) && (!MetaKeyCmp(&(records[rec_idx_end]), &(records[rec_idx])))) {
          ++rec_idx_end;
        }
        groups[group_idx].chr = records[rec_idx].chr;
        groups[group_idx].chr_code = records[rec_idx].chr_code;
        groups[group_idx].bp = records[rec_idx].bp;
        groups[group_idx].first_rec = rec_idx;
        groups[group_idx].rec_ct = rec_idx_end - rec_idx;
        ++group_idx;
        rec_idx = rec_idx_end;
      }
    }
    STD_SORT(group_ct, MetaGroupCmp, groups);

    const uintptr_t overflow_buf_size = kCompressStreamBlock + kMaxIdSlen + 3 * S_CAST(uintptr_t, max_other_slen) + 256 + file_ct * 32;
    OutnameZstSet(".meta", output_zst, outname_end);
    reterr = InitCstreamAlloc(outname, 0, output_zst, max_thread_ct, overflow_buf_size, &css, &cswritep);
    if (unlikely(reterr)) {
      goto MetaAnalysis_ret_1;
    }
    *cswritep++ = '#';
    if (!no_map) {
      cswritep = strcpya_k(cswritep, "CHROM\tPOS\t");
    }
    cswritep = strcpya_k(cswritep, "ID");
    if (!no_allele) {
      cswritep = strcpya_k(cswritep, "\tA1\tA2");
    }
    cswritep = strcpya_k(cswritep, "\tN\tP\tP_R\t");
    cswritep = strcpya(cswritep, qt_mode? "BETA\tBETA_R" : "OR\tOR_R");
    cswritep = strcpya_k(cswritep, "\tQ\tI2");
    if (re2) {
      cswritep = strcpya_k(cswritep, "\tTAU2\tP_RE2");
    }
    if (weighted_z) {
      cswritep = strcpya_k(cswritep, "\tWEIGHTED_Z\tP_WZ");
    }
    if (study_col) {
      for (uint32_t file_idx = 0; file_idx != file_ct; ++file_idx) {
        cswritep = strcpya_k(cswritep, "\tF");
        cswritep = u32toa(file_idx, cswritep);
      }
    }
    AppendBinaryEoln(&cswritep);

    double* study_betas = nullptr;
    if (study_col) {
      if (unlikely(bigstack_alloc_d(file_ct, &study_betas))) {
        goto MetaAnalysis_ret_NOMEM;
      }
    }
    // Workspaces for MetaRe2().  At most one record per file is used for each
    // variant.
    double* re2_betas = nullptr;
    double* re2_vars = nullptr;
    if (re2) {
      if (unlikely(bigstack_alloc_d(file_ct, &re2_betas) ||
                   bigstack_alloc_d(file_ct, &re2_vars))) {
        goto MetaAnalysis_ret_NOMEM;
      }
    }
    uintptr_t written_ct = 0;
    uintptr_t flip_discard_ct = 0;
    uintptr_t dup_ct = 0;
    for (uintptr_t group_idx = 0; group_idx != group_ct; ++group_idx) {
      const MetaGroup* cur_group = &(groups[group_idx]);
      MetaRecord* group_recs = &(records[cur_group->first_rec]);
      const uint32_t group_rec_ct = cur_group->rec_ct;
      // The first record fixes the reference orientation; later ones either
      // agree, flip, or are dropped.  Then, as in PLINK 1.07, only the first
      // surviving record from each file is used: repeats are not independent
      // observations.  The survivors are compacted to the front of the group,
      // with flipped effects already negated.  (Record 0 always survives, so
      // the reference alleles stay put.)
      const char* ref_a1 = group_recs[0].a1;
      const char* ref_a2 = group_recs[0].a2;
      uint32_t used_ct = 0;
      {
        uint32_t prev_file_idx = UINT32_MAX;
        for (uint32_t rec_idx = 0; rec_idx != group_rec_ct; ++rec_idx) {
          const MetaRecord* cur_rec = &(group_recs[rec_idx]);
          double cur_beta = cur_rec->beta;
          if (!no_allele) {
            const int32_t allele_match = MetaAlleleMatch(cur_rec, ref_a1, ref_a2);
            if (!allele_match) {
              ++flip_discard_ct;
              continue;
            }
            if (allele_match < 0) {
              cur_beta = -cur_beta;
            }
          }
          // records are in file order within a group
          if (cur_rec->file_idx == prev_file_idx) {
            ++dup_ct;
            continue;
          }
          prev_file_idx = cur_rec->file_idx;
          if (used_ct != rec_idx) {
            group_recs[used_ct] = *cur_rec;
          }
          group_recs[used_ct].beta = cur_beta;
          ++used_ct;
        }
      }
      // To avoid catastrophic cancellation and overflow when standard errors
      // are tiny and/or very different, effects are measured relative to the
      // most precise study's ("reference"), and the other studies' weights are
      // scaled by the square of the second-smallest SE.
      uint32_t ref_rec_idx = 0;
      double min_se = DBL_MAX;
      double min_se2 = DBL_MAX;
      // METAL's weighted Z: each study's signed Z, weighted by the square root
      // of its effective sample size.
      double sum_wz = 0.0;
      double sum_wz_w2 = 0.0;
      if (study_col) {
        for (uint32_t file_idx = 0; file_idx != file_ct; ++file_idx) {
          study_betas[file_idx] = 0.0 / 0.0;
        }
      }
      for (uint32_t rec_idx = 0; rec_idx != used_ct; ++rec_idx) {
        const MetaRecord* cur_rec = &(group_recs[rec_idx]);
        const double cur_beta = cur_rec->beta;
        const double cur_se = cur_rec->se;
        if (cur_se < min_se) {
          min_se2 = min_se;
          min_se = cur_se;
          ref_rec_idx = rec_idx;
        } else if (cur_se < min_se2) {
          min_se2 = cur_se;
        }
        if (weighted_z) {
          const double cur_ln_pval = cur_rec->ln_pval;
          // For ln(p) this extreme, chisq (~ -2 ln p) could overflow, and
          // signed z-scores would then sum to inf - inf = NaN.  Take
          // sqrt(-2 ln p) directly (square roots first, so nothing
          // overflows); the asymptotic correction is far below double
          // precision here.
          const double abs_z = (cur_ln_pval < -0.25 * DBL_MAX)? (sqrt(-cur_ln_pval) * kSqrt2) : sqrt(LnPToChisq(cur_ln_pval, 1));
          const double cur_z = (cur_beta > 0.0)? abs_z : (-abs_z);
          const double cur_wz_w = sqrt(cur_rec->ess);
          sum_wz += cur_wz_w * cur_z;
          sum_wz_w2 += cur_rec->ess;
        }
        if (study_col) {
          study_betas[cur_rec->file_idx] = cur_beta;
        }
      }
      if (!used_ct) {
        continue;
      }
      if ((used_ct == 1) && (!report_all)) {
        continue;
      }
      // Prevent sums of effects from overflowing.  (SEs are never tiny enough
      // for this to cause underflow.)
      const double unit = 4294967296.0;
      for (uint32_t rec_idx = 0; rec_idx != used_ct; ++rec_idx) {
        group_recs[rec_idx].beta *= 1.0 / unit;
        group_recs[rec_idx].se *= 1.0 / unit;
      }
      min_se *= 1.0 / unit;
      min_se2 *= 1.0 / unit;
      const double ref_beta = group_recs[ref_rec_idx].beta;
      const double se_ratio = min_se / min_se2;
      // These exclude the reference study.
      double sum_w = 0.0;
      double sum_wbeta = 0.0;
      double sum_ww = 0.0;  // w_i * w_j over all i < j
      for (uint32_t rec_idx = 0; rec_idx != used_ct; ++rec_idx) {
        if (rec_idx == ref_rec_idx) {
          continue;
        }
        const MetaRecord* cur_rec = &(group_recs[rec_idx]);
        const double sqrt_w = min_se2 / cur_rec->se;
        const double cur_w = sqrt_w * sqrt_w;
        sum_ww += cur_w * sum_w;
        sum_w += cur_w;
        sum_wbeta += sqrt_w * (sqrt_w * (cur_rec->beta - ref_beta));
      }
      // Total weight, multiplied by min_se^2.
      const double total_w = 1.0 + se_ratio * se_ratio * sum_w;
      // Pooled effect, minus ref_beta.
      const double beta_fe_delta = se_ratio * (se_ratio * sum_wbeta) / total_w;
      double z_fe;
      const double beta_fe = MetaPooledEffect(group_recs, used_ct, min_se, 0.0, &z_fe);
      const double ln_p_fe = MetaZscoreToLnP(z_fe);
      // Cochran's Q, and the DerSimonian-Laird random-effects estimate built
      // from it.
      const double ref_dev = se_ratio * sum_wbeta / total_w;
      double qq = 0.0;
      for (uint32_t rec_idx = 0; rec_idx != used_ct; ++rec_idx) {
        const MetaRecord* cur_rec = &(group_recs[rec_idx]);
        // Deviation from pooled effect, divided by SE.
        double dxx;
        if (rec_idx == ref_rec_idx) {
          dxx = ref_dev / min_se2;
        } else {
          dxx = ((cur_rec->beta - ref_beta) - beta_fe_delta) / cur_rec->se;
        }
        qq += dxx * dxx;
      }
      double beta_re = beta_fe;
      double z_re = z_fe;
      double i2 = 0.0;
      if (used_ct > 1) {
        const double df = u31tod(used_ct - 1);
        if (qq > df) {
          // The usual denominator, W - (sum of squared weights) / W, is equal
          // to 2 * (sum of pairwise weight products) / W.
          const double tau2_mult = total_w / (2 * (sum_w + se_ratio * se_ratio * sum_ww));
          double tau = 0.0;
          if (qq < 1e150) {
            tau = min_se2 * sqrt((qq - df) * tau2_mult);
          } else {
            // Recalculate without overflow; df is negligible.
            double max_dev = 0.0;
            for (uint32_t pass_idx = 0; pass_idx != 2; ++pass_idx) {
              double sum_sq = 0.0;
              for (uint32_t rec_idx = 0; rec_idx != used_ct; ++rec_idx) {
                const MetaRecord* cur_rec = &(group_recs[rec_idx]);
                double dxx;
                if (rec_idx == ref_rec_idx) {
                  dxx = (ref_dev * 1e-100) / min_se2;
                } else {
                  dxx = (((cur_rec->beta - ref_beta) - beta_fe_delta) * 1e-100) / cur_rec->se;
                }
                if (!pass_idx) {
                  max_dev = MAXV(max_dev, fabs(dxx));
                } else {
                  dxx /= max_dev;
                  sum_sq += dxx * dxx;
                }
              }
              tau = min_se2 * max_dev * 1e100 * sqrt(sum_sq * tau2_mult);
            }
            // P-value is reported as 0 far before this cap.
            qq = 1e150;
          }
          i2 = 100.0 * (qq - df) / qq;
          if (tau > 0.0) {
            beta_re = MetaPooledEffect(group_recs, used_ct, min_se, tau, &z_re);
          }
        }
      }
      const double ln_p_re = MetaZscoreToLnP(z_re);

      if (!no_map) {
        cswritep = strcpyax(cswritep, cur_group->chr, '\t');
        cswritep = u32toa_x(cur_group->bp, '\t', cswritep);
      }
      cswritep = strcpya(cswritep, group_recs[0].id);
      if (!no_allele) {
        *cswritep++ = '\t';
        cswritep = strcpya(cswritep, ref_a1);
        *cswritep++ = '\t';
        if (ref_a2) {
          cswritep = strcpya(cswritep, ref_a2);
        } else {
          *cswritep++ = '.';
        }
      }
      *cswritep++ = '\t';
      cswritep = u32toa_x(used_ct, '\t', cswritep);
      cswritep = lntoa_g(ln_p_fe, cswritep);
      *cswritep++ = '\t';
      cswritep = lntoa_g(ln_p_re, cswritep);
      *cswritep++ = '\t';
      cswritep = dtoa_g(qt_mode? (beta_fe * unit) : exp(beta_fe * unit), cswritep);
      *cswritep++ = '\t';
      cswritep = dtoa_g(qt_mode? (beta_re * unit) : exp(beta_re * unit), cswritep);
      *cswritep++ = '\t';
      if (used_ct > 1) {
        // PLINK 1.x's Q column is the heterogeneity test's p-value, not the
        // statistic itself.
        cswritep = lntoa_g(ChisqToLnP(qq, used_ct - 1), cswritep);
        *cswritep++ = '\t';
        cswritep = dtoa_g(i2, cswritep);
      } else {
        cswritep = strcpya_k(cswritep, "NA\tNA");
      }
      if (re2) {
        *cswritep++ = '\t';
        if (used_ct > 1) {
          double tau2;
          const double ln_p_re2 = MetaRe2(group_recs, used_ct, ref_rec_idx, re2_betas, re2_vars, &tau2);
          cswritep = dtoa_g(tau2 * unit * unit, cswritep);
          *cswritep++ = '\t';
          cswritep = lntoa_g(ln_p_re2, cswritep);
        } else {
          cswritep = strcpya_k(cswritep, "NA\tNA");
        }
      }
      if (weighted_z) {
        const double wz = sum_wz / sqrt(sum_wz_w2);
        *cswritep++ = '\t';
        cswritep = dtoa_g(wz, cswritep);
        *cswritep++ = '\t';
        cswritep = lntoa_g(ZscoreToLnP(wz), cswritep);
      }
      if (study_col) {
        for (uint32_t file_idx = 0; file_idx != file_ct; ++file_idx) {
          *cswritep++ = '\t';
          const double cur_beta = study_betas[file_idx];
          if (cur_beta != cur_beta) {
            cswritep = strcpya_k(cswritep, "NA");
          } else {
            cswritep = dtoa_g(qt_mode? cur_beta : exp(cur_beta), cswritep);
          }
        }
      }
      AppendBinaryEoln(&cswritep);
      if (unlikely(Cswrite(&css, &cswritep))) {
        goto MetaAnalysis_ret_WRITE_FAIL;
      }
      ++written_ct;
    }
    if (unlikely(CswriteCloseNull(&css, cswritep))) {
      goto MetaAnalysis_ret_WRITE_FAIL;
    }
    logprintfww("--meta-analysis: %" PRIuPTR " variant%s written to %s .\n", written_ct, (written_ct == 1)? "" : "s", outname);
    if (dup_ct) {
      logerrprintfww("Warning: %" PRIuPTR " duplicate row%s ignored (only the first usable row for a variant in each file is used).\n", dup_ct, (dup_ct == 1)? "" : "s");
    }
    if (flip_discard_ct) {
      logerrprintf("Warning: %" PRIuPTR " row%s discarded due to an unresolvable allele mismatch.\n", flip_discard_ct, (flip_discard_ct == 1)? "" : "s");
    }
    if (p_underflow_ct) {
      logerrprintf("Warning: %" PRIu64 " p-value%s underflowed, treated as 2.22507e-308.\n", p_underflow_ct, (p_underflow_ct == 1)? "" : "s");
    }
  }
  while (0) {
  MetaAnalysis_ret_NOMEM:
    reterr = kPglRetNomem;
    break;
  MetaAnalysis_ret_TSTREAM_FAIL:
    TextStreamErrPrint(cur_fname, &txs);
    break;
  MetaAnalysis_ret_WRITE_FAIL:
    reterr = kPglRetWriteFail;
    break;
  MetaAnalysis_ret_MISSING_TOKENS:
    snprintf(g_logbuf, kLogbufSize, "Error: Line %" PRIuPTR " of %s has fewer tokens than expected.\n", line_idx, cur_fname);
  MetaAnalysis_ret_INCONSISTENT_INPUT_WW:
    WordWrapB(0);
    logerrputsb();
    reterr = kPglRetInconsistentInput;
    break;
  MetaAnalysis_ret_MALFORMED_INPUT_WW:
    WordWrapB(0);
    logerrputsb();
    reterr = kPglRetMalformedInput;
    break;
  MetaAnalysis_ret_INCONSISTENT_INPUT:
    reterr = kPglRetInconsistentInput;
    break;
  }
 MetaAnalysis_ret_1:
  CswriteCloseCond(&css, cswritep);
  if (cur_fname) {
    CleanupTextStream2(cur_fname, &txs, &reterr);
  }
  BigstackReset(bigstack_mark);
  return reterr;
}

PglErr AdjustFile(const AdjustFileInfo* afip, double ln_pfilter, double output_min_ln, uint32_t max_thread_ct, char* outname, char* outname_end) {
  unsigned char* bigstack_mark = g_bigstack_base;
  unsigned char* bigstack_end_mark = g_bigstack_end;
  const char* in_fname = afip->fname;
  uintptr_t line_idx = 0;
  PglErr reterr = kPglRetSuccess;
  TextStream adjust_txs;
  PreinitTextStream(&adjust_txs);
  {
    // Two-pass load.
    // 1. Parse header line, count # of variants.
    // intermission. Allocate top-level arrays.
    // 2. Rewind and fill arrays.
    // (some overlap with LoadPvar(), though that's one-pass.)
    reterr = SizeAndInitTextStream(in_fname, bigstack_left() / 4, max_thread_ct, &adjust_txs);
    if (unlikely(reterr)) {
      goto AdjustFile_ret_TSTREAM_FAIL;
    }

    const char* header_start;
    do {
      ++line_idx;
      header_start = TextGet(&adjust_txs);
      if (unlikely(!header_start)) {
        reterr = TextStreamRawErrcode(&adjust_txs);
        if (reterr == kPglRetEof) {
          snprintf(g_logbuf, kLogbufSize, "Error: %s is empty.\n", in_fname);
          goto AdjustFile_ret_MALFORMED_INPUT_WW;
        }
        goto AdjustFile_ret_TSTREAM_FAIL;
      }
    } while (strequal_k_unsafe(header_start, "##"));
    if (*header_start == '#') {
      ++header_start;
    }

    const AdjustFlags flags = afip->base.flags;
    // [0] = CHROM
    // [1] = POS
    // [2] = ID (required)
    // [3] = REF
    // [4] = ALT
    // [5] = PROVISIONAL_REF?
    // [6] = A1
    // [7] = TEST (always scan)
    // [8] = P (required)
    const char* col_search_order[9];
    const uint32_t need_chr = (flags & kfAdjustColChrom);
    const uint32_t need_pos = (flags & kfAdjustColPos);
    const uint32_t need_ref = (flags & kfAdjustColRef);
    const uint32_t need_alt = (flags & (kfAdjustColAlt1 | kfAdjustColAlt));
    uint32_t need_provref = (flags & (kfAdjustColMaybeprovref | kfAdjustColProvref));
    uint32_t check_a1 = (flags & kfAdjustColA1);
    const uint32_t alt_comma_truncate = (need_alt == kfAdjustColAlt1);
    if (unlikely(need_alt == (kfAdjustColAlt1 | kfAdjustColAlt))) {
      // Could theoretically support this later (allocate allele_idx_offsets
      // and count # of multiallelic variants in first pass, etc.), but
      // unlikely to be relevant.
      // (For now, we abuse allele_storage by storing all comma-separated alt
      // alleles in a single string, since Multcomp() is ok with that.)
      logerrputs("Error: --adjust-file does not currently support simultaneous alt1 and alt\ncolumn output.\n");
      goto AdjustFile_ret_INVALID_CMDLINE;
    }
    col_search_order[0] = need_chr? (afip->chr_field? afip->chr_field : "CHROM\0CHR\0") : "";
    col_search_order[1] = need_pos? (afip->pos_field? afip->pos_field : "POS\0BP\0") : "";
    col_search_order[2] = afip->id_field? afip->id_field : "ID\0SNP\0";
    col_search_order[3] = need_ref? (afip->ref_field? afip->ref_field : "REF\0A2\0") : "";
    col_search_order[4] = need_alt? (afip->alt_field? afip->alt_field : "ALT\0ALT1\0") : "";
    col_search_order[5] = need_provref? (afip->provref_field? afip->provref_field : "PROVISIONAL_REF?\0") : "";
    col_search_order[6] = check_a1? (afip->a1_field? afip->a1_field : "A1\0") : "";
    col_search_order[7] = afip->test_field? afip->test_field : "TEST\0";
    const uint32_t input_log10 = (flags & kfAdjustInputLog10);
    col_search_order[8] = afip->p_field? afip->p_field : (input_log10? "LOG10_P\0NEG_LOG10_P\0LOG10_UNADJ\0NEG_LOG10_UNADJ\0P\0UNADJ\0" : "P\0UNADJ\0");

    uint32_t col_skips[9];
    uint32_t col_types[9];
    uint32_t relevant_col_ct;
    uint32_t found_type_bitset;
    reterr = SearchHeaderLine(header_start, col_search_order, "adjust-file", 9, &relevant_col_ct, &found_type_bitset, col_skips, col_types);
    if (unlikely(reterr)) {
      goto AdjustFile_ret_1;
    }
    if (unlikely((found_type_bitset & 0x104) != 0x104)) {
      logerrputs("Error: --adjust-file requires ID and P columns.\n");
      goto AdjustFile_ret_INCONSISTENT_INPUT;
    }
    const char* test_name = afip->test_name;
    uint32_t test_name_slen = 0;
    uint32_t test_col_idx = 0;
    if (test_name) {
      if (unlikely(!(found_type_bitset & 0x80))) {
        snprintf(g_logbuf, kLogbufSize, "Error: --adjust-file test= parameter provided, but %s has no TEST column.\n", in_fname);
        goto AdjustFile_ret_INCONSISTENT_INPUT_WW;
      }
      test_name_slen = strlen(test_name);
      // this duplicates a bit of work done in SearchHeaderLine(), but not a
      // big deal
      for (uint32_t relevant_col_idx = 0; ; ++relevant_col_idx) {
        test_col_idx += col_skips[relevant_col_idx];
        if (col_types[relevant_col_idx] == 7) {
          break;
        }
      }
    } else if (unlikely(found_type_bitset & 0x80)) {
      snprintf(g_logbuf, kLogbufSize, "Error: TEST column present in %s, but no test= parameter was provided to --adjust-file.\n", in_fname);
      goto AdjustFile_ret_INCONSISTENT_INPUT_WW;
    }
    if (unlikely(need_chr && (!(found_type_bitset & 0x1)))) {
      snprintf(g_logbuf, kLogbufSize, "Error: No chromosome column in %s.\n", in_fname);
      goto AdjustFile_ret_INCONSISTENT_INPUT_WW;
    }
    if (unlikely(need_pos && (!(found_type_bitset & 0x2)))) {
      snprintf(g_logbuf, kLogbufSize, "Error: No bp coordinate column in %s.\n", in_fname);
      goto AdjustFile_ret_INCONSISTENT_INPUT_WW;
    }
    if (unlikely(need_ref && (!(found_type_bitset & 0x8)))) {
      snprintf(g_logbuf, kLogbufSize, "Error: No REF column in %s.\n", in_fname);
      goto AdjustFile_ret_INCONSISTENT_INPUT_WW;
    }
    if (unlikely(need_alt && (!(found_type_bitset & 0x10)))) {
      snprintf(g_logbuf, kLogbufSize, "Error: No ALT column in %s.\n", in_fname);
      goto AdjustFile_ret_INCONSISTENT_INPUT_WW;
    }
    if (need_provref && (!(found_type_bitset & 0x20))) {
      // bugfix (22 Sep 2026): 'maybeprovref', which is in the default column
      // set, must not require the column.
      if (unlikely(flags & kfAdjustColProvref)) {
        snprintf(g_logbuf, kLogbufSize, "Error: No PROVISIONAL_REF? column in %s.\n", in_fname);
        goto AdjustFile_ret_INCONSISTENT_INPUT_WW;
      }
      need_provref = 0;
    }
    if (check_a1 && (!(found_type_bitset & 0x40))) {
      snprintf(g_logbuf, kLogbufSize, "Warning: No A1 column in %s. Omitting from output.\n", in_fname);
      WordWrapB(0);
      logerrputsb();
      check_a1 = 0;
    }

    uintptr_t entry_ct = 0;
    while (1) {
      ++line_idx;
      const char* line_start = TextGet(&adjust_txs);
      if (!line_start) {
        if (likely(!TextStreamErrcode2(&adjust_txs, &reterr))) {
          break;
        }
        goto AdjustFile_ret_TSTREAM_FAIL;
      }
      if (test_name) {
        // Don't count different-test entries.
        const char* test_name_start = NextTokenMult0(line_start, test_col_idx);
        if (unlikely(!test_name_start)) {
          goto AdjustFile_ret_MISSING_TOKENS;
        }
        const uint32_t cur_test_slen = strlen_se(test_name_start);
        if ((cur_test_slen != test_name_slen) || (!memequal(test_name_start, test_name, test_name_slen))) {
          continue;
        }
      }
      ++entry_ct;
    }
#ifdef __LP64__
    // probably want to permit this soon
    if (entry_ct > 0xffffffffU) {
      logerrputs("Error: Too many entries for --adjust-file.\n");
      reterr = kPglRetNotYetSupported;
      goto AdjustFile_ret_1;
    }
#endif

    reterr = TextRewind(&adjust_txs);
    if (unlikely(reterr)) {
      goto AdjustFile_ret_TSTREAM_FAIL;
    }
    const uintptr_t line_ct = line_idx - 1;
    line_idx = 0;
    do {
      ++line_idx;
      reterr = TextNextLineLstripK(&adjust_txs, &header_start);
      if (unlikely(reterr)) {
        goto AdjustFile_ret_TSTREAM_REWIND_FAIL;
      }
    } while (strequal_k_unsafe(header_start, "##"));

    const uintptr_t entry_ctl = BitCtToWordCt(entry_ct);
    const uintptr_t entry_ctl2 = NypCtToWordCt(entry_ct);
    uintptr_t* variant_include_dummy;
    uintptr_t* allele_include_dummy;
    if (unlikely(bigstack_alloc_w(entry_ctl, &variant_include_dummy) ||
                 bigstack_alloc_w(entry_ctl2, &allele_include_dummy))) {
      goto AdjustFile_ret_NOMEM;
    }
    SetAllBits(entry_ct, variant_include_dummy);
    for (uintptr_t ulii = 0; ulii != entry_ct / kBitsPerWordD2; ++ulii) {
      allele_include_dummy[ulii] = kMaskAAAA;
    }
    const uint32_t remainder = entry_ct % kBitsPerWordD2;
    if (remainder) {
      allele_include_dummy[entry_ct / kBitsPerWordD2] = kMaskAAAA >> (2 * (kBitsPerWordD2 - remainder));
    }
    char** chr_ids;
    if (need_chr) {
      if (unlikely(bigstack_alloc_cp(entry_ct, &chr_ids))) {
        goto AdjustFile_ret_NOMEM;
      }
    } else {
      chr_ids = nullptr;
    }
    uint32_t* variant_bps;
    if (need_pos) {
      if (unlikely(bigstack_alloc_u32(entry_ct, &variant_bps))) {
        goto AdjustFile_ret_NOMEM;
      }
    } else {
      variant_bps = nullptr;
    }
    char** variant_ids;
    double* ln_pvals;
    if (unlikely(bigstack_alloc_cp(entry_ct, &variant_ids) ||
                 bigstack_alloc_d(entry_ct, &ln_pvals))) {
      goto AdjustFile_ret_NOMEM;
    }
    char** allele_storage;
    if (need_ref || need_alt) {
      if (unlikely(bigstack_alloc_cp(entry_ct * 2, &allele_storage))) {
        goto AdjustFile_ret_NOMEM;
      }
    } else {
      allele_storage = nullptr;
    }
    uintptr_t* nonref_flags = nullptr;
    if (need_provref) {
      if (unlikely(bigstack_calloc_w(entry_ctl, &nonref_flags))) {
        goto AdjustFile_ret_NOMEM;
      }
    }
    char** a1_storage;
    if (check_a1) {
      if (unlikely(bigstack_alloc_cp(entry_ct, &a1_storage))) {
        goto AdjustFile_ret_NOMEM;
      }
    } else {
      a1_storage = nullptr;
    }
    unsigned char* tmp_alloc_base = g_bigstack_base;
    unsigned char* tmp_alloc_end = BigstackEndRoundedDown();
    uint32_t max_allele_slen = 1;
    uintptr_t variant_idx = 0;
    while (line_idx < line_ct) {
      ++line_idx;
      const char* line_start = nullptr;  // gcc 14 warning
      reterr = TextNextLineLstripK(&adjust_txs, &line_start);
      if (unlikely(reterr)) {
        goto AdjustFile_ret_TSTREAM_REWIND_FAIL;
      }
      const char* token_ptrs[9];
      uint32_t token_slens[9];
      if (unlikely(!TokenLexK0(line_start, col_types, col_skips, relevant_col_ct, token_ptrs, token_slens))) {
        goto AdjustFile_ret_MISSING_TOKENS;
      }
      if (test_name) {
        if ((token_slens[7] != test_name_slen) || (!memequal(token_ptrs[7], test_name, test_name_slen))) {
          continue;
        }
      }
      // Multcomp()'s write buffer assumes these limits.
      if (unlikely((token_slens[2] > kMaxIdSlen) || (chr_ids && (token_slens[0] > kMaxIdSlen)))) {
        snprintf(g_logbuf, kLogbufSize, "Error: Line %" PRIuPTR " of %s has a variant ID or chromosome code longer than " MAX_ID_SLEN_STR " characters.\n", line_idx, in_fname);
        goto AdjustFile_ret_MALFORMED_INPUT_WW;
      }
      if (chr_ids) {
        const uint32_t cur_slen = token_slens[0];
        if (StoreStringAtBase(tmp_alloc_end, token_ptrs[0], cur_slen, &tmp_alloc_base, &(chr_ids[variant_idx]))) {
          goto AdjustFile_ret_NOMEM;
        }
      }
      if (variant_bps) {
        if (unlikely(ScanUintDefcap(token_ptrs[1], &(variant_bps[variant_idx])))) {
          snprintf(g_logbuf, kLogbufSize, "Error: Invalid bp coordinate on line %" PRIuPTR " of %s.\n", line_idx, in_fname);
          goto AdjustFile_ret_INCONSISTENT_INPUT_WW;
        }
      }
      const uint32_t id_slen = token_slens[2];
      if (StoreStringAtBase(tmp_alloc_end, token_ptrs[2], id_slen, &tmp_alloc_base, &(variant_ids[variant_idx]))) {
        goto AdjustFile_ret_NOMEM;
      }
      if (need_ref) {
        const uint32_t cur_slen = token_slens[3];
        if (cur_slen > max_allele_slen) {
          max_allele_slen = cur_slen;
        }
        if (StoreStringAtBase(tmp_alloc_end, token_ptrs[3], cur_slen, &tmp_alloc_base, &(allele_storage[2 * variant_idx]))) {
          goto AdjustFile_ret_NOMEM;
        }
      }
      if (need_alt) {
        const char* alt_str = token_ptrs[4];
        uint32_t cur_slen = token_slens[4];
        if (alt_comma_truncate) {
          const char* alt_comma = S_CAST(const char*, memchr(alt_str, ',', cur_slen));
          if (alt_comma) {
            cur_slen = alt_comma - alt_str;
          }
        }
        if (cur_slen > max_allele_slen) {
          max_allele_slen = cur_slen;
        }
        if (StoreStringAtBase(tmp_alloc_end, alt_str, cur_slen, &tmp_alloc_base, &(allele_storage[2 * variant_idx + 1]))) {
          goto AdjustFile_ret_NOMEM;
        }
      }
      if (nonref_flags) {
        const char provref_char = token_ptrs[5][0];
        const uint32_t cur_slen = token_slens[5];
        if ((provref_char == 'Y') && (cur_slen == 1)) {
          SetBit(variant_idx, nonref_flags);
        } else if (unlikely((provref_char != 'N') || (cur_slen != 1))) {
          snprintf(g_logbuf, kLogbufSize, "Error: Invalid provref entry on line %" PRIuPTR " of %s.\n", line_idx, in_fname);
          goto AdjustFile_ret_INCONSISTENT_INPUT_WW;
        }
      }
      if (check_a1) {
        const uint32_t cur_slen = token_slens[6];
        if (cur_slen > max_allele_slen) {
          max_allele_slen = cur_slen;
        }
        if (StoreStringAtBase(tmp_alloc_end, token_ptrs[6], cur_slen, &tmp_alloc_base, &(a1_storage[variant_idx]))) {
          goto AdjustFile_ret_NOMEM;
        }
      }
      const char* pval_str = token_ptrs[8];
      double ln_pval;
      if (!input_log10) {
        if (!ScantokLn(pval_str, &ln_pval)) {
          uint32_t cur_slen;
        AdjustFile_alphabetic_pval:
          cur_slen = token_slens[8];
          if (IsNanStr(pval_str, cur_slen)) {
            ln_pval = kLnPvalError;
          } else if (likely(strequal_k(pval_str, "INF", cur_slen) ||
                            (input_log10 && strequal_k(pval_str, "inf", cur_slen)))) {
            // From plink 1.x, could be anything smaller than log(5e-324).
            // Just fill with log(2.23e-308) for now.
            ln_pval = kLnNormalMin;
          } else {
            goto AdjustFile_ret_INVALID_PVAL;
          }
        } else if (unlikely(ln_pval > 0.0)) {
          // p > 1: Multcomp() would silently leave it out of the test count
          goto AdjustFile_ret_INVALID_PVAL;
        }
      } else {
        double neglog10_pval;
        if (!ScantokDouble(pval_str, &neglog10_pval)) {
          goto AdjustFile_alphabetic_pval;
        }
        if ((neglog10_pval >= 7.80728e307) || ((neglog10_pval == 2147483647.0) && strequal_k(pval_str, "2147483647", token_slens[8]))) {
          // p = 0, as written by --glm (-log10 of ln(p) = -DBL_MAX, to six
          // significant digits) or by --adjust (its 2147483647 sentinel).
          ln_pval = -DBL_MAX;
        } else {
          ln_pval = neglog10_pval * (-kLn10);
          if (unlikely(ln_pval > 0.0)) {
            goto AdjustFile_ret_INVALID_PVAL;
          }
        }
      }
      if (ln_pval <= -DBL_MAX) {
        // p = 0 (ScantokLn returns -DBL_MAX only for a zero mantissa, or a
        // negative exponent beyond ~7.8e307), the 2147483647 sentinel, or a
        // -log10(p) too large for ln(p) to be finite.  Multcomp() treats -DBL_MAX as p = 0 (infinite
        // chisq, GC-corrected p stays 0), as for --adjust's own p = 0.
        ln_pval = -DBL_MAX;
      }
      ln_pvals[variant_idx] = ln_pval;
      ++variant_idx;
    }
    BigstackEndReset(bigstack_end_mark);
    BigstackBaseSet(tmp_alloc_base);
    reterr = Multcomp(variant_include_dummy, nullptr, TO_CONSTCPCONSTP(chr_ids), variant_bps, TO_CONSTCPCONSTP(variant_ids), allele_include_dummy, nullptr, TO_CONSTCPCONSTP(allele_storage), nonref_flags, TO_CONSTCPCONSTP(a1_storage), &(afip->base), ln_pvals, nullptr, entry_ct, entry_ct, max_allele_slen, kfPgenGlobal0, ln_pfilter, output_min_ln, 0, max_thread_ct, outname, outname_end);
    if (unlikely(reterr)) {
      goto AdjustFile_ret_1;
    }
  }
  while (0) {
  AdjustFile_ret_NOMEM:
    reterr = kPglRetNomem;
    break;
  AdjustFile_ret_TSTREAM_FAIL:
    TextStreamErrPrint(in_fname, &adjust_txs);
    break;
  AdjustFile_ret_TSTREAM_REWIND_FAIL:
    TextStreamErrPrintRewind(in_fname, &adjust_txs, &reterr);
    break;
  AdjustFile_ret_INVALID_CMDLINE:
    reterr = kPglRetInvalidCmdline;
    break;
  AdjustFile_ret_MALFORMED_INPUT_WW:
    WordWrapB(0);
    logerrputsb();
    reterr = kPglRetMalformedInput;
    break;
  AdjustFile_ret_MISSING_TOKENS:
    snprintf(g_logbuf, kLogbufSize, "Error: Line %" PRIuPTR " of %s has fewer tokens than expected.\n", line_idx, in_fname);
  AdjustFile_ret_INCONSISTENT_INPUT_WW:
    WordWrapB(0);
    logerrputsb();
  AdjustFile_ret_INCONSISTENT_INPUT:
    reterr = kPglRetInconsistentInput;
    break;
  AdjustFile_ret_INVALID_PVAL:
    logerrprintfww("Error: Invalid p-value on line %" PRIuPTR " of %s.\n", line_idx, in_fname);
    reterr = kPglRetInconsistentInput;
    break;
  }
 AdjustFile_ret_1:
  CleanupTextStream2(in_fname, &adjust_txs, &reterr);
  BigstackDoubleReset(bigstack_mark, bigstack_end_mark);
  return reterr;
}

#ifdef __cplusplus
}  // namespace plink2
#endif

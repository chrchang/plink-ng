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

#include "plink2_glm_logistic.h"

#include <assert.h>
#include <math.h>
#include <string.h>

#include "include/pgenlib_misc.h"
#include "include/plink2_bits.h"
#include "include/plink2_float.h"
#include "include/plink2_fmath.h"
#include "include/plink2_simd.h"
#include "include/plink2_stats.h"
#include "include/plink2_string.h"
#include "include/plink2_thread.h"
#include "plink2_compress_stream.h"
#include "plink2_decompress.h"
#include "plink2_matrix.h"
#include "plink2_perm.h"

#ifdef __cplusplus
namespace plink2 {
#endif

// refugee from plink2_stats.h; important to remove its plink2_matrix.h
// dependency

// outer_buf = constraint_ct
// inner_buf = constraint_ct x constraint_ct
// tmphxs_buf and h_transpose_buf are constraint_ct x predictor_ct
// mi_buf only needs to be of length 2 * constraint_ct
BoolErr LinearHypothesisChisqF(const float* coef, const float* constraints_con_major, const float* cov_matrix, uint32_t constraint_ct, uint32_t predictor_ct, uint32_t cov_stride, double* chisq_ptr, float* tmphxs_buf, float* h_transpose_buf, float* inner_buf, double* half_inverted_buf, MatrixInvertBuf1* mi_buf, double* dbl_2d_buf, float* outer_buf) {
  ColMajorFvectorMatrixMultiplyStrided(coef, constraints_con_major, predictor_ct, predictor_ct, constraint_ct, outer_buf);
  // h-transpose does not have a special stride
  FmatrixTransposeCopy(constraints_con_major, constraint_ct, predictor_ct, predictor_ct, h_transpose_buf);
  ColMajorFmatrixMultiplyStrided(h_transpose_buf, cov_matrix, constraint_ct, constraint_ct, predictor_ct, cov_stride, predictor_ct, constraint_ct, tmphxs_buf);
  // tmp[][] is now predictor-major
  ColMajorFmatrixMultiplyStrided(tmphxs_buf, constraints_con_major, constraint_ct, constraint_ct, constraint_ct, predictor_ct, predictor_ct, constraint_ct, inner_buf);

  if (InvertFmatrixFirstHalf(constraint_ct, constraint_ct, inner_buf, half_inverted_buf, mi_buf, dbl_2d_buf)) {
    return 1;
  }
  InvertFmatrixSecondHalf(constraint_ct, constraint_ct, half_inverted_buf, inner_buf, mi_buf, dbl_2d_buf);
  double result = 0.0;
  const float* inner_iter = inner_buf;
  if (constraint_ct > kDotprodFThresh) {
    for (uint32_t constraint_idx = 0; constraint_idx != constraint_ct; ++constraint_idx) {
      result = prefer_fma(S_CAST(double, DotprodF(inner_iter, outer_buf, constraint_ct)), S_CAST(double, outer_buf[constraint_idx]), result);
      inner_iter = &(inner_iter[constraint_ct]);
    }
  } else {
    for (uint32_t constraint_idx = 0; constraint_idx != constraint_ct; ++constraint_idx) {
      result = prefer_fma(S_CAST(double, DotprodFShort(inner_iter, outer_buf, constraint_ct)), S_CAST(double, outer_buf[constraint_idx]), result);
      inner_iter = &(inner_iter[constraint_ct]);
    }
  }
  if (result < 0.0) {
    // guard against floating point error
    result = 0.0;
  }
  *chisq_ptr = result;
  return 0;
}

// Only called by GlmLogisticThreadF(), so there are the following differences
// from CheckMaxCorrAndVif():
// * predictor_dotprods is not precomputed; we start with predictors_pmaj
//   instead.
// * predictors_pmaj already has the intercept stripped off, so we don't need
//   relevant_predictor_ct := predictor_ct - 1, etc.
// * sample_stride parameter added, since predictors_pmaj has vector-aligned
//   rather than packed rows.
// * dbl_2d_buf not assumed to be filled with row sums, we compute them here.
//   (probably want to modify CheckMaxCorrAndVif() to do the same.)
// This now uses double-precision arithmetic since matrix inversion is too
// inconsistent if we stick to single-precision.
GlmErr CheckMaxCorrAndVifF(const float* predictors_pmaj, uint32_t predictor_ct, uint32_t sample_ct, uint32_t sample_stride, double max_corr, double vif_thresh, float* predictor_dotprod_buf, double* dbl_2d_buf, double* inverse_corr_buf, MatrixInvertBuf1* inv_1d_buf) {
  MultiplySelfTransposeStridedF(predictors_pmaj, predictor_ct, sample_ct, sample_stride, predictor_dotprod_buf);
  for (uintptr_t pred_idx = 0; pred_idx != predictor_ct; ++pred_idx) {
    const float* predictor_row = &(predictors_pmaj[pred_idx * sample_stride]);
    double row_sum = 0.0;
    for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
      row_sum += S_CAST(double, predictor_row[sample_idx]);
    }
    dbl_2d_buf[pred_idx] = row_sum;
  }
  const uint32_t predictor_ct_p1 = predictor_ct + 1;
  const double neg_sample_ct_recip = -1.0 / u31tod(sample_ct);
  const double sample_ct_m1_d = u31tod(sample_ct - 1);
  const double sample_ct_m1_recip = 1.0 / sample_ct_m1_d;
  for (uint32_t pred_idx1 = 0; pred_idx1 != predictor_ct; ++pred_idx1) {
    double* sample_cov_row = &(inverse_corr_buf[pred_idx1 * predictor_ct]);
    const float* predictor_dotprod_row = &(predictor_dotprod_buf[pred_idx1 * predictor_ct]);
    const double neg_pred1_mean_adj = dbl_2d_buf[pred_idx1] * neg_sample_ct_recip;
    for (uint32_t pred_idx2 = 0; pred_idx2 <= pred_idx1; ++pred_idx2) {
      sample_cov_row[pred_idx2] = prefer_fma(neg_pred1_mean_adj, dbl_2d_buf[pred_idx2], S_CAST(double, predictor_dotprod_row[pred_idx2])) * sample_ct_m1_recip;
    }
  }
  // now use dbl_2d_buf to store inverse-sqrts, to get to correlation matrix
  for (uint32_t pred_idx = 0; pred_idx != predictor_ct; ++pred_idx) {
    dbl_2d_buf[pred_idx] = 1.0 / sqrt(inverse_corr_buf[pred_idx * predictor_ct_p1]);
  }
  // invert_symmdef_matrix only cares about bottom left of inverse_corr_buf[]
  for (uint32_t pred_idx1 = 1; pred_idx1 != predictor_ct; ++pred_idx1) {
    const double inverse_stdev1 = dbl_2d_buf[pred_idx1];
    // convert from covariances to correlations here
    double* corr_row_iter = &(inverse_corr_buf[pred_idx1 * predictor_ct]);
    const double* inverse_stdev2_iter = dbl_2d_buf;
    for (uintptr_t pred_idx2 = 0; pred_idx2 != pred_idx1; ++pred_idx2) {
      const double cur_corr = (*corr_row_iter) * inverse_stdev1 * (*inverse_stdev2_iter++);
      if (fabs(cur_corr) > max_corr) {
        return SetGlmErr2(kGlmErrcodeCorrTooHigh, pred_idx2, pred_idx1);
      }
      *corr_row_iter++ = cur_corr;
    }
  }
  for (uint32_t pred_idx = 0; pred_idx != predictor_ct; ++pred_idx) {
    inverse_corr_buf[pred_idx * predictor_ct_p1] = 1.0;
  }
  if (InvertSymmdefMatrixChecked(predictor_ct, inverse_corr_buf, inv_1d_buf, dbl_2d_buf)) {
    return SetGlmErr0(kGlmErrcodeVifInfinite);
  }

  // VIFs = diagonal elements of inverse correlation matrix
  for (uint32_t pred_idx = 0; pred_idx != predictor_ct; ++pred_idx) {
    if (inverse_corr_buf[pred_idx * predictor_ct_p1] > vif_thresh) {
      return SetGlmErr1(kGlmErrcodeVifTooHigh, pred_idx);
    }
  }
  return 0;
}

static const float kSmallFloatPairs[32] = PAIR_TABLE16(0.0, 1.0, 2.0, 3.0);

static const float kSmallInvFloatPairs[32] = PAIR_TABLE16(2.0, 1.0, 0.0, 3.0);

static const float kSmallInvFloats[4] = {2.0, 1.0, 0.0, 3.0};

uint32_t GenoarrToFloatsRemoveMissing(const uintptr_t* genoarr, const float* __restrict table, uint32_t sample_ct, float* __restrict dst) {
  assert(sample_ct);
  const uint32_t sample_ctl2m1 = (sample_ct - 1) / kBitsPerWordD2;
  uint32_t subgroup_len = kBitsPerWordD2;
  float* dst_iter = dst;
  for (uint32_t widx = 0; ; ++widx) {
    if (widx >= sample_ctl2m1) {
      if (widx > sample_ctl2m1) {
        return S_CAST(uint32_t, dst_iter - dst);
      }
      subgroup_len = ModNz(sample_ct, kBitsPerWordD2);
    }
    uintptr_t geno_word = genoarr[widx];
    for (uint32_t uii = 0; uii != subgroup_len; ++uii) {
      const uintptr_t cur_geno = geno_word & 3;
      if (cur_geno < 3) {
        *dst_iter++ = table[cur_geno];
      }
      geno_word >>= 2;
    }
  }
}

// #####
// The following code is based on the winning submission of Pascal Pons in the
// "GWASSpeedup" contest run in April 2013 by Babbage Analytics & Innovation
// and TopCoder, who have donated the results to be used in PLINK.  See:
//   Hill A, Loh PR, Bharadwaj RB, Pons P, Shang J, Guinan E, Lakhani K,
//   Kilty I, Jelinsky SA (2017) Stepwise Distributed Open Innovation Contests
//   for Software Development - Acceleration of Genome-Wide Association
//   Analysis.  Gigascience, 6.
// #####

#ifdef __LP64__
// For equivalent "normal" C/C++ code, see the non-__LP64__ versions of these
// functions.

// N.B. This requires all mm[] rows to be zero-padded at the end, and there
// can't be nan values at the end of vect[].  (The other way around works too.)
//
// This is currently a bit faster than sgemm and sgemv on my Mac, so it isn't
// appropriate to throw out this code yet.
#  ifdef FVEC_32
static inline void MultMatrixDxnVectNF(const float* mm, const float* vect, uint32_t col_ct, uint32_t row_ct, float* __restrict dest) {
  const uintptr_t col_ctav = RoundUpPow2(col_ct, kFloatPerFVec);
  uint32_t row_idx = 0;
  __m256 s1;
  __m256 s2;
  __m256 s3;
  if (row_ct > 3) {
    const uint32_t row_ctm3 = row_ct - 3;
    // Handle 4 rows at a time in this loop, regardless of vector size.
    for (; row_idx < row_ctm3; row_idx += 4) {
      s1 = _mm256_setzero_ps();
      s2 = _mm256_setzero_ps();
      s3 = _mm256_setzero_ps();
      __m256 s4 = _mm256_setzero_ps();
      for (uint32_t col_idx = 0; col_idx < col_ct; col_idx += kFloatPerFVec) {
        const float* mm_ptr = &(mm[row_idx * col_ctav + col_idx]);
        const __m256 vv = _mm256_load_ps(&(vect[col_idx]));
        __m256 a1 = _mm256_load_ps(mm_ptr);
        __m256 a2 = _mm256_load_ps(&(mm_ptr[col_ctav]));
        __m256 a3 = _mm256_load_ps(&(mm_ptr[2 * col_ctav]));
        __m256 a4 = _mm256_load_ps(&(mm_ptr[3 * col_ctav]));
        s1 = _mm256_fmadd_ps(a1, vv, s1);
        s2 = _mm256_fmadd_ps(a2, vv, s2);
        s3 = _mm256_fmadd_ps(a3, vv, s3);
        s4 = _mm256_fmadd_ps(a4, vv, s4);
      }
      *dest++ = VecFHsum(R_CAST(VecF, s1));
      *dest++ = VecFHsum(R_CAST(VecF, s2));
      *dest++ = VecFHsum(R_CAST(VecF, s3));
      *dest++ = VecFHsum(R_CAST(VecF, s4));
    }
  }
  s1 = _mm256_setzero_ps();
  s2 = _mm256_setzero_ps();
  s3 = _mm256_setzero_ps();
  switch (row_ct % 4) {
  case 3:
    for (uint32_t col_idx = 0; col_idx < col_ct; col_idx += kFloatPerFVec) {
      const float* mm_ptr = &(mm[row_idx * col_ctav + col_idx]);
      const __m256 vv = _mm256_load_ps(&(vect[col_idx]));
      __m256 a1 = _mm256_load_ps(mm_ptr);
      __m256 a2 = _mm256_load_ps(&(mm_ptr[col_ctav]));
      __m256 a3 = _mm256_load_ps(&(mm_ptr[2 * col_ctav]));
      s1 = _mm256_fmadd_ps(a1, vv, s1);
      s2 = _mm256_fmadd_ps(a2, vv, s2);
      s3 = _mm256_fmadd_ps(a3, vv, s3);
    }
    *dest++ = VecFHsum(R_CAST(VecF, s1));
    *dest++ = VecFHsum(R_CAST(VecF, s2));
    *dest = VecFHsum(R_CAST(VecF, s3));
    break;
  case 2:
    for (uint32_t col_idx = 0; col_idx < col_ct; col_idx += kFloatPerFVec) {
      const float* mm_ptr = &(mm[row_idx * col_ctav + col_idx]);
      const __m256 vv = _mm256_load_ps(&(vect[col_idx]));
      __m256 a1 = _mm256_load_ps(mm_ptr);
      __m256 a2 = _mm256_load_ps(&(mm_ptr[col_ctav]));
      s1 = _mm256_fmadd_ps(a1, vv, s1);
      s2 = _mm256_fmadd_ps(a2, vv, s2);
    }
    *dest++ = VecFHsum(R_CAST(VecF, s1));
    *dest = VecFHsum(R_CAST(VecF, s2));
    break;
  case 1:
    for (uint32_t col_idx = 0; col_idx < col_ct; col_idx += kFloatPerFVec) {
      const __m256 vv = _mm256_load_ps(&(vect[col_idx]));
      __m256 a1 = _mm256_load_ps(&(mm[row_idx * col_ctav + col_idx]));
      s1 = _mm256_fmadd_ps(a1, vv, s1);
    }
    *dest = VecFHsum(R_CAST(VecF, s1));
    break;
  }
}

#  else  // !FVEC_32
static inline void MultMatrixDxnVectNF(const float* mm, const float* vect, uint32_t col_ct, uint32_t row_ct, float* __restrict dest) {
  const uint32_t col_ctav = RoundUpPow2(col_ct, kFloatPerFVec);
  ColMajorFvectorMatrixMultiplyStrided(vect, mm, col_ct, col_ctav, row_ct, dest);
}

#  endif  // !FVEC_32
// !__LP64__

static inline void LogisticSseF(uint32_t nn, float* vect) {
  const VecF zero = vecf_setzero();
  const VecF one = VCONST_F(1.0);
  for (uint32_t uii = 0; uii < nn; uii += kFloatPerFVec) {
    VecF aa = *R_CAST(VecF*, &(vect[uii]));
    aa = zero - aa;
    // tried substituting in vexpf() here on OS X; it was slower without being
    // significantly more accurate.
    aa = fmath_exp_ps(aa);
    aa = aa + one;
    aa = one / aa;
    *R_CAST(VecF*, &(vect[uii])) = aa;
  }
}

static inline void ComputeVAndPMinusYF(const float* yy, uint32_t nn, float* __restrict pp, float* __restrict vv) {
  const VecF one = VCONST_F(1.0);
  for (uint32_t uii = 0; uii < nn; uii += kFloatPerFVec) {
    VecF ptmp = *R_CAST(VecF*, &(pp[uii]));
    VecF one_minus_ptmp = one - ptmp;
    *R_CAST(VecF*, &(vv[uii])) = ptmp * one_minus_ptmp;
    VecF ytmp = *R_CAST(const VecF*, &(yy[uii]));
    *R_CAST(VecF*, &(pp[uii])) = ptmp - ytmp;
  }
}

static inline void ComputeVF(const float* pp, uint32_t nn, float* __restrict vv) {
  const VecF one = VCONST_F(1.0);
  for (uint32_t uii = 0; uii < nn; uii += kFloatPerFVec) {
    VecF ptmp = *R_CAST(const VecF*, &(pp[uii]));
    VecF one_minus_ptmp = one - ptmp;
    *R_CAST(VecF*, &(vv[uii])) = ptmp * one_minus_ptmp;
  }
}

static inline float TripleProductF(const float* v1, const float* v2, const float* v3, uint32_t nn) {
  VecF sum = vecf_setzero();
  for (uint32_t uii = 0; uii < nn; uii += kFloatPerFVec) {
    VecF aa = *R_CAST(const VecF*, &(v1[uii]));
    VecF bb = *R_CAST(const VecF*, &(v2[uii]));
    VecF cc = *R_CAST(const VecF*, &(v3[uii]));
    sum = sum + aa * bb * cc;
  }
  return VecFHsum(sum);
}

static inline void ComputeTwoDiagTripleProductF(const float* aa, const float* bb, const float* vv, uint32_t nn, float* __restrict raa_ptr, float* __restrict rab_ptr, float* __restrict rbb_ptr) {
  VecF saa = vecf_setzero();
  VecF sab = vecf_setzero();
  VecF sbb = vecf_setzero();
  for (uint32_t uii = 0; uii < nn; uii += kFloatPerFVec) {
    const VecF vtmp = *R_CAST(const VecF*, &(vv[uii]));
    const VecF atmp = *R_CAST(const VecF*, &(aa[uii]));
    const VecF btmp = *R_CAST(const VecF*, &(bb[uii]));
    const VecF av = atmp * vtmp;
    const VecF bv = btmp * vtmp;
    saa = saa + atmp * av;
    sab = sab + atmp * bv;
    sbb = sbb + btmp * bv;
  }
  *raa_ptr = VecFHsum(saa);
  *rab_ptr = VecFHsum(sab);
  *rbb_ptr = VecFHsum(sbb);
}

static inline void ComputeThreeTripleProductF(const float* bb, const float* a1, const float* a2, const float* a3, const float* vv, uint32_t nn, float* __restrict r1_ptr, float* __restrict r2_ptr, float* __restrict r3_ptr) {
  VecF s1 = vecf_setzero();
  VecF s2 = vecf_setzero();
  VecF s3 = vecf_setzero();
  for (uint32_t uii = 0; uii < nn; uii += kFloatPerFVec) {
    const VecF a1tmp = *R_CAST(const VecF*, &(a1[uii]));
    const VecF a2tmp = *R_CAST(const VecF*, &(a2[uii]));
    const VecF a3tmp = *R_CAST(const VecF*, &(a3[uii]));
    const VecF vtmp = *R_CAST(const VecF*, &(vv[uii]));
    VecF btmp = *R_CAST(const VecF*, &(bb[uii]));
    btmp = btmp * vtmp;
    s1 = s1 + a1tmp * btmp;
    s2 = s2 + a2tmp * btmp;
    s3 = s3 + a3tmp * btmp;
  }
  *r1_ptr = VecFHsum(s1);
  *r2_ptr = VecFHsum(s2);
  *r3_ptr = VecFHsum(s3);
}

static inline void ComputeTwoPlusOneTripleProductF(const float* bb, const float* a1, const float* a2, const float* vv, uint32_t nn, float* __restrict r1_ptr, float* __restrict r2_ptr, float* __restrict r3_ptr) {
  VecF s1 = vecf_setzero();
  VecF s2 = vecf_setzero();
  VecF s3 = vecf_setzero();
  for (uint32_t uii = 0; uii < nn; uii += kFloatPerFVec) {
    const VecF a1tmp = *R_CAST(const VecF*, &(a1[uii]));
    const VecF a2tmp = *R_CAST(const VecF*, &(a2[uii]));
    const VecF btmp = *R_CAST(const VecF*, &(bb[uii]));
    const VecF vtmp = *R_CAST(const VecF*, &(vv[uii]));
    const VecF bv = btmp * vtmp;
    s1 = s1 + btmp * bv;
    s2 = s2 + a1tmp * bv;
    s3 = s3 + a2tmp * bv;
  }
  *r1_ptr = VecFHsum(s1);
  *r2_ptr = VecFHsum(s2);
  *r3_ptr = VecFHsum(s3);
}
#else  // no __LP64__ (and hence, unsafe to assume presence of SSE2)
static inline void LogisticSseF(uint32_t nn, float* vect) {
  // We use explicit static_cast<float> instead of e.g. 1.0f because
  // handling of the latter is actually implementation-specific; see
  //   http://nullprogram.com/blog/2018/05/01/
  // In particular, that blog post claims that
  //   int float_compare() {
  //     float x = 1.3f;
  //     return x == 1.3f;
  //   }
  // returns 0 under gcc and 1 under clang (with -std=c99 -m32, which is one of
  // plink2's compilation settings)????!!!!!!!
  // Unless the author is outright mistaken, this suggests that use of the f
  // suffix should be considered a bug ~100% of the time.
  for (uint32_t uii = 0; uii != nn; ++uii) {
    vect[uii] = S_CAST(float, 1.0) / (1 + expf(-vect[uii]));
  }
}

static inline void ComputeVAndPMinusYF(const float* yy, uint32_t nn, float* __restrict pp, float* __restrict vv) {
  for (uint32_t uii = 0; uii != nn; ++uii) {
    vv[uii] = pp[uii] * (S_CAST(float, 1.0) - pp[uii]);
    pp[uii] -= yy[uii];
  }
}

static inline void ComputeVF(const float* pp, uint32_t nn, float* __restrict vv) {
  for (uint32_t uii = 0; uii != nn; ++uii) {
    vv[uii] = pp[uii] * (S_CAST(float, 1.0) - pp[uii]);
  }
}

static inline void MultMatrixDxnVectNF(const float* mm, const float* vect, uint32_t col_ct, uint32_t row_ct, float* __restrict dest) {
  const uint32_t col_ctav = RoundUpPow2(col_ct, kFloatPerFVec);
  ColMajorFvectorMatrixMultiplyStrided(vect, mm, col_ct, col_ctav, row_ct, dest);
}

static inline float TripleProductF(const float* v1, const float* v2, const float* v3, uint32_t nn) {
  float fxx = 0.0;
  for (uint32_t uii = 0; uii != nn; ++uii) {
    fxx += v1[uii] * v2[uii] * v3[uii];
  }
  return fxx;
}

static inline void ComputeTwoDiagTripleProductF(const float* aa, const float* bb, const float* vv, uint32_t nn, float* __restrict raa_ptr, float* __restrict rab_ptr, float* __restrict rbb_ptr) {
  float raa = 0.0;
  float rab = 0.0;
  float rbb = 0.0;
  for (uint32_t uii = 0; uii != nn; ++uii) {
    const float fxx = aa[uii];
    const float fyy = bb[uii];
    float fzz = vv[uii];
    raa += fxx * fxx * fzz;
    fzz *= fyy;
    rab += fxx * fzz;
    rbb += fyy * fzz;
  }
  *raa_ptr = raa;
  *rab_ptr = rab;
  *rbb_ptr = rbb;
}

static inline void ComputeThreeTripleProductF(const float* bb, const float* a1, const float* a2, const float* a3, const float* vv, uint32_t nn, float* __restrict r1_ptr, float* __restrict r2_ptr, float* __restrict r3_ptr) {
  float r1 = 0.0;
  float r2 = 0.0;
  float r3 = 0.0;
  for (uint32_t uii = 0; uii != nn; ++uii) {
    const float fxx = bb[uii] * vv[uii];
    r1 += a1[uii] * fxx;
    r2 += a2[uii] * fxx;
    r3 += a3[uii] * fxx;
  }
  *r1_ptr = r1;
  *r2_ptr = r2;
  *r3_ptr = r3;
}

static inline void ComputeTwoPlusOneTripleProductF(const float* bb, const float* a1, const float* a2, const float* vv, uint32_t nn, float* __restrict r1_ptr, float* __restrict r2_ptr, float* __restrict r3_ptr) {
  float r1 = 0.0;
  float r2 = 0.0;
  float r3 = 0.0;
  for (uint32_t uii = 0; uii != nn; ++uii) {
    const float fxx = bb[uii];
    const float fyy = fxx * vv[uii];
    r1 += fxx * fyy;
    r2 += a1[uii] * fyy;
    r3 += a2[uii] * fyy;
  }
  *r1_ptr = r1;
  *r2_ptr = r2;
  *r3_ptr = r3;
}
#endif
BoolErr ComputeLoglikCheckedF(const float* yy, const float* pp, uint32_t sample_ct, double* loglik_ptr) {
  // See 1 Nov 2026 update to ComputeLoglikD().
  const uint64_t kMantMask = (1LLU << 52) - 1;
  const uint64_t kOneBits = 0x3ff0000000000000LLU;
  double accs[4] = {1.0, 1.0, 1.0, 1.0};
  uint64_t biased_expo_sums[4] = {0, 0, 0, 0};
  for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
    const double new_pi = S_CAST(double, pp[sample_idx]);
    const uint32_t is_case = (yy[sample_idx] != S_CAST(float, 0.0));
    const uint64_t pi_bits = float64bits(new_pi);
    const uint64_t ctrl_bits = float64bits(1.0 - new_pi);
    const uint64_t case_mask = -S_CAST(uint64_t, is_case);
    const uint64_t qbits = (pi_bits & case_mask) | (ctrl_bits & (~case_mask));
    const uint64_t biased_expo = qbits >> 52;
    if ((!biased_expo) || (biased_expo >= 1023)) {
      // This checks for (new_pi == 0.0) || (new_pi == 1.0).
      return 1;
    }
    const uint32_t acc_idx = sample_idx & 3;
    const double qterm = float64frombits(qbits);
    const uint64_t prod_bits = float64bits(accs[acc_idx] * qterm);
    biased_expo_sums[acc_idx] += prod_bits >> 52;
    accs[acc_idx] = float64frombits((prod_bits & kMantMask) | kOneBits);
  }
  const int64_t expo_sum = S_CAST(int64_t, biased_expo_sums[0] + biased_expo_sums[1] + biased_expo_sums[2] + biased_expo_sums[3]) - 1023LL * sample_ct;
  *loglik_ptr = log((accs[0] * accs[1]) * (accs[2] * accs[3])) + S_CAST(double, expo_sum) * kLn2;
  return 0;
}

// M V M^T
// This is the biggest logistic/Firth regression bottleneck.
// Tried to replace this with sqrt(v) followed by ssyrk, but that was slower.
// Also tried to take advantage of the first row of M being constant-1, and
// managed to fail.
void ComputeHessianF(const float* mm, const float* vv, uint32_t col_ct, uint32_t row_ct, float* __restrict dest) {
  const uintptr_t col_ctav = RoundUpPow2(col_ct, kFloatPerFVec);
  const uintptr_t row_ctav = RoundUpPow2(row_ct, kFloatPerFVec);
  const uintptr_t row_ctavp1 = row_ctav + 1;
  if (row_ct > 3) {
    const uint32_t row_ctm3 = row_ct - 3;
    for (uint32_t row_idx = 0; row_idx < row_ctm3; row_idx += 3) {
      const float* mm_cur = &(mm[row_idx * col_ctav]);
      ComputeTwoDiagTripleProductF(mm_cur, &(mm_cur[col_ctav]), vv, col_ct, &(dest[row_idx * row_ctavp1]), &(dest[(row_idx + 1) * row_ctavp1 - 1]), &(dest[(row_idx + 1) * row_ctavp1]));
      ComputeTwoPlusOneTripleProductF(&(mm_cur[2 * col_ctav]), &(mm_cur[col_ctav]), mm_cur, vv, col_ct, &(dest[(row_idx + 2) * row_ctavp1]), &(dest[(row_idx + 2) * row_ctavp1 - 1]), &(dest[(row_idx + 2) * row_ctavp1 - 2]));
      for (uint32_t row_idx2 = row_idx + 3; row_idx2 != row_ct; ++row_idx2) {
        ComputeThreeTripleProductF(&(mm[row_idx2 * col_ctav]), mm_cur, &(mm_cur[col_ctav]), &(mm_cur[2 * col_ctav]), vv, col_ct, &(dest[row_idx2 * row_ctav + row_idx]), &(dest[row_idx2 * row_ctav + row_idx + 1]), &(dest[row_idx2 * row_ctav + row_idx + 2]));
      }
    }
  }
  switch (row_ct % 3) {
  case 0:
    ComputeTwoPlusOneTripleProductF(&(mm[(row_ct - 3) * col_ctav]), &(mm[(row_ct - 2) * col_ctav]), &(mm[(row_ct - 1) * col_ctav]), vv, col_ct, &(dest[(row_ct - 3) * row_ctavp1]), &(dest[(row_ct - 2) * row_ctavp1 - 1]), &(dest[(row_ct - 1) * row_ctavp1 - 2]));
    // fall through
  case 2:
    ComputeTwoDiagTripleProductF(&(mm[(row_ct - 2) * col_ctav]), &(mm[(row_ct - 1) * col_ctav]), vv, col_ct, &(dest[(row_ct - 2) * row_ctavp1]), &(dest[(row_ct - 1) * row_ctavp1 - 1]), &(dest[(row_ct - 1) * row_ctavp1]));
    break;
  case 1:
    dest[(row_ct - 1) * row_ctavp1] = TripleProductF(&(mm[(row_ct - 1) * col_ctav]), &(mm[(row_ct - 1) * col_ctav]), vv, col_ct);
  }
}

void CholeskyDecompositionF(const float* aa, uint32_t predictor_ct, float* __restrict ll) {
  const uintptr_t predictor_ctav = RoundUpPow2(predictor_ct, kFloatPerFVec);
  const uintptr_t predictor_ctavp1 = predictor_ctav + 1;
  const float* aa_diag_elem_ptr = aa;
  float* cur_ll_row = ll;
  for (uint32_t row_idx = 0; row_idx != predictor_ct; ++row_idx) {
    float fxx = *aa_diag_elem_ptr;
    for (uint32_t col_idx = 0; col_idx != row_idx; ++col_idx) {
      const float fyy = cur_ll_row[col_idx];
      fxx -= fyy * fyy;
    }
    float fyy;
    if (fxx >= S_CAST(float, 0.0)) {
      fyy = sqrtf(fxx);
    } else {
      fyy = S_CAST(float, 1e-6);
    }
    cur_ll_row[row_idx] = fyy;
    fyy = S_CAST(float, 1.0) / fyy;  // now 1.0 / L[j][j]
    const float* aa_col_iter = aa_diag_elem_ptr;
    float* cur_ll_row2 = cur_ll_row;
    for (uint32_t row_idx2 = row_idx + 1; row_idx2 != predictor_ct; ++row_idx2) {
      aa_col_iter = &(aa_col_iter[predictor_ctav]);
      float fxx2 = *aa_col_iter;
      cur_ll_row2 = &(cur_ll_row2[predictor_ctav]);
      for (uint32_t col_idx = 0; col_idx != row_idx; ++col_idx) {
        fxx2 -= cur_ll_row[col_idx] * cur_ll_row2[col_idx];
      }
      cur_ll_row2[row_idx] = fxx2 * fyy;
    }
    aa_diag_elem_ptr = &(aa_diag_elem_ptr[predictor_ctavp1]);
    cur_ll_row = &(cur_ll_row[predictor_ctav]);
  }
}

void SolveLinearSystemF(const float* ll, const float* yy, uint32_t predictor_ct, float* __restrict xx) {
  // Finds x such that y = L(L^T)x, via forward and backward substitution
  //
  // might want to use this in NOLAPACK case only, since we can now produce
  // 32-bit Linux builds with statically linked LAPACK
  const uintptr_t predictor_ctav = RoundUpPow2(predictor_ct, kFloatPerFVec);
  {
    const float* cur_ll_row = ll;
    for (uint32_t row_idx = 0; row_idx != predictor_ct; ++row_idx) {
      float fxx = yy[row_idx];
      for (uint32_t col_idx = 0; col_idx != row_idx; ++col_idx) {
        // Note that it doesn't matter what xx starts with.  First iteration of
        // outer loop reads no values of xx and sets xx[0], second iteration
        // reads xx[0] and sets xx[1], etc.
        fxx -= cur_ll_row[col_idx] * xx[col_idx];
      }
      xx[row_idx] = fxx / cur_ll_row[row_idx];
      cur_ll_row = &(cur_ll_row[predictor_ctav]);
    }
  }
  for (uint32_t col_idx = predictor_ct; col_idx; ) {
    float* xx_stop = &(xx[--col_idx]);
    float fxx = *xx_stop;
    const float* ll_col_iter = &(ll[(predictor_ct - 1) * predictor_ctav + col_idx]);
    for (float* xx_iter = &(xx[predictor_ct - 1]); xx_iter != xx_stop; --xx_iter) {
      fxx -= (*ll_col_iter) * (*xx_iter);
      ll_col_iter -= predictor_ctav;
    }
    *xx_stop = fxx / (*ll_col_iter);
  }
}

// Categorical-covariate structure; see the "categorical-covariate structure"
// section below.
typedef struct CatPredLayoutStruct {
  uint32_t family_ct;
  const uint32_t* pred_starts;  // predictor index of each family's first dummy
  const uint32_t* dummy_cts;
  const uint32_t* levels;  // family-major, row stride level_stride
  uintptr_t level_stride;
  const double* val0s;  // per dummy, family-major
  const double* val1s;
  double* scratch;  // CatScratchDoubleCt() elements
} CatPredLayout;

typedef struct CatWorkStruct {
  uint32_t dense_ct;
  uint32_t dense_ctav;
  uint32_t* dense_idxs;
  double* dense_xx;  // gathered dense predictor rows, stride sample_ctav
  double* dense_hh;  // dense_ct x dense_ctav
  double* dense_vec;  // dense_ctav
  double* level_sums;  // per family: (dense_ct + 2) x (dummy_ct + 1)
  double* joint_sums;  // per family pair (f < g): (L_f + 1) x (L_g + 1)
  // Extra buffers for Firth regression and the single-precision wrappers.
  double* nbufs[5];  // sample_ctav each
  double* kk_buf;  // predictor_ct x RoundUpPow2(predictor_ct, kDoublePerDVec)
  double* kvecs[2];  // RoundUpPow2(predictor_ct, kDoublePerDVec) each
  double* nk_buf;  // dense_ct x sample_ctav
} CatWork;

// A sample set's categorical structure after --parameters.  Dummies excluded
// by --parameters are treated like the omitted category (a family's
// remaining dummies are still mutually exclusive), and families with no
// remaining dummies are dropped.
typedef struct CatSetStruct {
  uint32_t family_ct;  // remaining families
  // Set when the per-sample levels can't be used as-is (remapping, or
  // dropped families).
  uint32_t copy_needed;
  uint32_t* orig_family_idxs;
  uint32_t* pred_starts;
  uint32_t* dummy_cts;
  uint32_t* remap_offsets;
  uint32_t* remaps;  // per remaining family: original level -> new level
  uint32_t* level_buf;  // family_ct * sample_ct
  double* val0s;
  double* val1s;
} CatSet;

// CatSet's val0s/val1s live at the end of the CatScratchDoubleCt() buffer.
static inline double* CatSetDoubles(const CatCovarLayout* cl, double* cat_scratch, uintptr_t cat_scratch_dbl_ct) {
  return &(cat_scratch[cat_scratch_dbl_ct - 2 * S_CAST(uintptr_t, cl->dummy_ct)]);
}

uint32_t CatKeptDummyCt(const CatCovarLayout* cl, const uintptr_t* parameter_subset, uint32_t domdev_third);
uintptr_t CatScratchDoubleCt(const CatCovarLayout* cl, uint32_t max_predictor_ct, uint32_t kept_dummy_ct, uint32_t sample_ct);
uintptr_t CatU32Ct(const CatCovarLayout* cl, uint32_t sample_ct);
static void CatSetInit(const CatCovarLayout* cl, const uintptr_t* parameter_subset, uint32_t covar_param_start, uint32_t pred_base, uint32_t round_to_float, double* dbl_buf, uint32_t* u32_buf, CatSet* cs);
static void CatSetVariantLayout(const CatCovarLayout* cl, const CatSet* cs, const uintptr_t* sample_nm, uint32_t sample_ct, uint32_t missing_ct, double* scratch, CatPredLayout* cat_pl);
static void CatWorkInitFromF(const CatPredLayout* cat, const float* xx, uint32_t sample_ct, uint32_t predictor_ct, CatWork* cw);
static void CatHessianF(const CatPredLayout* cat, CatWork* cw, const float* ww, uint32_t sample_ct, uint32_t predictor_ct, float* hh);
static void CatGradF(const CatPredLayout* cat, CatWork* cw, const float* rr, uint32_t sample_ct, uint32_t predictor_ct, float* grad);
static void CatEtaF(const CatPredLayout* cat, CatWork* cw, const float* coef, uint32_t sample_ct, uint32_t predictor_ct, float* eta);
static void CatFirthHdiagWeightsF(const CatPredLayout* cat, CatWork* cw, const float* mm, const float* yy, const float* pp, const float* vv, uint32_t sample_ct, uint32_t predictor_ct, float* hdiag, float* ww);

BoolErr LogisticRegressionCatF(const float* yy, const float* xx, const float* sample_offsets, const CatPredLayout* cat, uint32_t sample_ct, uint32_t predictor_ct, float* __restrict coef, uint32_t* is_unfinished_ptr, float* __restrict ll, float* __restrict pp, float* __restrict vv, float* __restrict hh, float* __restrict grad, float* __restrict dcoef) {
  // cat: if non-null, categorical-covariate structure of xx; see CatPredLayout.
  CatWork cw;
  if (cat) {
    CatWorkInitFromF(cat, xx, sample_ct, predictor_ct, &cw);
  }
  // Similar to first part of logistic.cpp fitLM(), but incorporates changes
  // from Pascal Pons et al.'s TopCoder code.
  //
  // Preallocated buffers (initial contents irrelevant):
  // vv    = sample variance buffer
  // hh    = hessian matrix buffer, predictor_ct^2, rows vector-aligned
  // grad  = gradient buffer Y[] (length predictor_ct)
  // dcoef = current coefficient change buffer (length predictor_ct)
  //
  // Inputs:
  // xx    = covariate (and usually genotype) matrix, covariate-major, rows are
  //         vector-aligned, trailing row elements must be zeroed out
  // yy    = case/control phenotype; trailing elements must be zeroed out
  //
  // Input/output:
  // coef  = starting point, overwritten with logistic regression betas.
  //
  // Outputs:
  // ll    = cholesky decomposition matrix, predictor_ct^2, rows vector-aligned
  // pp    = final likelihoods minus Y[] (not currently used by callers)
  //
  // Returns 1 on convergence failure, 0 otherwise.
  // is_unfinished assumed to be initialized to 0, and is set to 1 if we hit
  // the iteration limit without satisfying other convergence criteria; the
  // main return value is 0 in this case.
  const uintptr_t sample_ctav = RoundUpPow2(sample_ct, kFloatPerFVec);
  const uintptr_t predictor_ctav = RoundUpPow2(predictor_ct, kFloatPerFVec);
  float min_delta_coef = 1e9;

  ZeroFArr(predictor_ct * predictor_ctav, ll);
  // quasi-bugfix (9 Oct 2024)
  // technically wasn't needed because LogisticSseF() implementation mapped nan
  // to not-nan, but we don't want to depend on that
  ZeroFArr(sample_ctav - sample_ct, &(pp[sample_ct]));
  ZeroFArr(sample_ctav - sample_ct, &(vv[sample_ct]));
  for (uint32_t iteration = 0; ; ++iteration) {
    // P[i] = \sum_j X[i][j] * coef[j];
    if (!cat) {
      ColMajorFmatrixVectorMultiplyStrided(xx, coef, sample_ct, sample_ctav, predictor_ct, pp);
    } else {
      CatEtaF(cat, &cw, coef, sample_ct, predictor_ct, pp);
    }
    if (sample_offsets) {
      AddFVec(sample_offsets, sample_ctav, pp);
    }
    // Possible future optimization: suppose categorical covariates are
    // represented as categorical-covariate-major uint16_t* kk, indicating for
    // each sample which raw covariate index is 1 (with one "fallow" covariate
    // index at the end).
    // Then the above expression becomes
    // P[i] = \sum_j^{regular} X[i][j] * coef[j] +
    //        \sum_j^{cats} coef[K[i][j]]

    // P[i] = 1 / (1 + exp(-P[i]));
    LogisticSseF(sample_ct, pp);

    // V[i] = P[i] * (1 - P[i]);
    // P[i] -= Y[i];
    ComputeVAndPMinusYF(yy, sample_ct, pp, vv);

    // Possible categorical optimizations:
    // 1. skip terms between different categories of the same covariate
    // 2. all same-category terms within the same covariate can be handled with
    //    a single loop over the samples
    // 3. terms involving a regular covariate and a categorical covariate can
    //    be handled with one loop over the samples; covers all categories
    // 4. similarly, one loop over the samples is enough to update all category
    //    pairs between two categorical covariates
    if (!cat) {
      ComputeHessianF(xx, vv, sample_ct, predictor_ct, hh);
    } else {
      CatHessianF(cat, &cw, vv, sample_ct, predictor_ct, hh);
    }

    // grad = X^T P
    // Separate categorical loop also possible here
    if (!cat) {
      MultMatrixDxnVectNF(xx, pp, sample_ct, predictor_ct, grad);
    } else {
      CatGradF(cat, &cw, pp, sample_ct, predictor_ct, grad);
    }

    CholeskyDecompositionF(hh, predictor_ct, ll);

    SolveLinearSystemF(ll, grad, predictor_ct, dcoef);

    float delta_coef = 0.0;
    for (uint32_t pred_idx = 0; pred_idx != predictor_ct; ++pred_idx) {
      const float cur_dcoef = dcoef[pred_idx];
      delta_coef += fabsf(cur_dcoef);
      coef[pred_idx] -= cur_dcoef;
    }
    if (delta_coef < min_delta_coef) {
      min_delta_coef = delta_coef;
    }
    if (delta_coef != delta_coef) {
      return 1;
    }
    if (iteration > 3) {
      if (((delta_coef > S_CAST(float, 20.0)) && (delta_coef > 2 * min_delta_coef)) || ((iteration > 6) && (fabsf(S_CAST(float, 1.0) - delta_coef) < S_CAST(float, 1e-3)))) {
        return 1;
      }
      if (iteration > 13) {
        // If fabsf(any coefficient) > 8e3, this is almost certainly a form of
        // convergence failure that didn't get caught by the
        // (delta_coef > 20.0) check due to a precision quirk.  (8e3 threshold
        // ~= 1e-4 * 2^23, since floats have 23 bits of precision)
        for (uint32_t pred_idx = 0; pred_idx != predictor_ct; ++pred_idx) {
          if (fabsf(coef[pred_idx]) > S_CAST(float, 8e3)) {
            return 1;
          }
        }
        *is_unfinished_ptr = 1;
        return 0;
      }
    }
    // Pons reported that 1.1e-3 was dangerous, so I agree with the decision to
    // tighten this threshold from 1e-3 to 1e-4.
    if (delta_coef < S_CAST(float, 1e-4)) {
      // Be more conservative in throwing out results when we don't hit the
      // iteration limit.
      for (uint32_t pred_idx = 0; pred_idx != predictor_ct; ++pred_idx) {
        if (fabsf(coef[pred_idx]) > S_CAST(float, 6e4)) {
          return 1;
        }
      }
      return 0;
    }
  }
}

BoolErr LogisticRegressionF(const float* yy, const float* xx, const float* sample_offsets, uint32_t sample_ct, uint32_t predictor_ct, float* __restrict coef, uint32_t* is_unfinished_ptr, float* __restrict ll, float* __restrict pp, float* __restrict vv, float* __restrict hh, float* __restrict grad, float* __restrict dcoef) {
  return LogisticRegressionCatF(yy, xx, sample_offsets, nullptr, sample_ct, predictor_ct, coef, is_unfinished_ptr, ll, pp, vv, hh, grad, dcoef);
}

// Returns 1 if the Newton step dcoef (to be *subtracted* from the coefficients)
// increases some samples' log-odds in the direction of their phenotype by a
// nontrivial amount, without moving any sample in the wrong direction by a
// comparable amount.
//
// eta_buf must have space for sample_ct elements, rounded up to a vector
// boundary.
static uint32_t IsSeparatingStepF(const float* yy, const float* xx, const float* dcoef, uint32_t sample_ct, uint32_t predictor_ct, float* eta_buf) {
  const uintptr_t sample_ctav = RoundUpPow2(sample_ct, kFloatPerFVec);
  ColMajorFmatrixVectorMultiplyStrided(xx, dcoef, sample_ct, sample_ctav, predictor_ct, eta_buf);
  float max_toward = S_CAST(float, 0.0);
  float max_away = S_CAST(float, 0.0);
  for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
    const float toward = (yy[sample_idx] != S_CAST(float, 0.0))? (-eta_buf[sample_idx]) : eta_buf[sample_idx];
    if (toward > max_toward) {
      max_toward = toward;
    } else if (-toward > max_away) {
      max_away = -toward;
    }
  }
  return (max_toward > S_CAST(float, 0.5)) && (max_away < S_CAST(float, 0.1) * max_toward);
}

// The rest of the separation-detection code is always double-precision, and
// supports both predictor matrix types.
typedef struct SeparationInputStruct {
  // Exactly one of {yy_f, xx_f} and {yy_d, xx_d} is non-null.
  const float* yy_f;
  const float* xx_f;
  const double* yy_d;
  const double* xx_d;
  uintptr_t sample_ctav;
  uint32_t sample_ct;
  uint32_t predictor_ct;
} SeparationInput;

// Returns 1 for cases, 0 for controls.
static inline uint32_t SeparationLoadSample(const SeparationInput* sip, uint32_t sample_idx, double* xx_row) {
  const uintptr_t sample_ctav = sip->sample_ctav;
  const uint32_t predictor_ct = sip->predictor_ct;
  if (sip->xx_d) {
    const double* xx_iter = &(sip->xx_d[sample_idx]);
    for (uint32_t pred_idx = 0; pred_idx != predictor_ct; ++pred_idx) {
      xx_row[pred_idx] = xx_iter[pred_idx * sample_ctav];
    }
    return (sip->yy_d[sample_idx] != 0.0);
  }
  const float* xx_iter = &(sip->xx_f[sample_idx]);
  for (uint32_t pred_idx = 0; pred_idx != predictor_ct; ++pred_idx) {
    xx_row[pred_idx] = S_CAST(double, xx_iter[pred_idx * sample_ctav]);
  }
  return (sip->yy_f[sample_idx] != S_CAST(float, 0.0));
}

static inline double SeparationDotprod(const double* aa, const double* bb, uint32_t ct) {
  double result = 0.0;
  for (uint32_t uii = 0; uii != ct; ++uii) {
    result += aa[uii] * bb[uii];
  }
  return result;
}

// Kahan summation.  Without this, the rounding error in a sum over all samples
// tends to grow with the sample count.
static inline void SeparationAdd(double term, double* sum_ptr, double* comp_ptr) {
  const double adj_term = term - (*comp_ptr);
  const double prev_sum = *sum_ptr;
  const double new_sum = prev_sum + adj_term;
  *comp_ptr = (new_sum - prev_sum) - adj_term;
  *sum_ptr = new_sum;
}

// Tries to prove (quasi-)complete separation, by finding a linear combination
// of the predictors which is zero for some samples, positive for the other
// cases, and negative for the other controls.  Returns 1 on success.  0 does
// not imply that there's no separation.
//
// step is a Newton step, to be subtracted from the coefficients.  Under
// separation, Newton steps approach such a linear combination: some samples'
// log-odds keep moving toward their phenotype by ~1, while the other samples'
// log-odds settle.  So we guess the zero set from that, solve for linear
// combinations which are actually zero on it, and check the result against
// every sample.
//
// gram must have space for predictor_ct^2 elements, and buf 4 * predictor_ct.
static uint32_t SeparationIsProven(const SeparationInput* sip, const double* step, double* gram, double* buf) {
  const uint32_t sample_ct = sip->sample_ct;
  const uint32_t predictor_ct = sip->predictor_ct;
  double* xx_row = buf;
  double* means = &(buf[predictor_ct]);
  double* dir = &(buf[2 * predictor_ct]);
  double* corrections = &(buf[3 * predictor_ct]);
  const double kMinToward = 0.1;

  ZeroDArr(predictor_ct, means);
  uint32_t zero_ct = 0;
  for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
    const uint32_t is_case = SeparationLoadSample(sip, sample_idx, xx_row);
    const double eta_change = -SeparationDotprod(xx_row, step, predictor_ct);
    if ((is_case? eta_change : (-eta_change)) > kMinToward) {
      continue;
    }
    ++zero_ct;
    for (uint32_t pred_idx = 1; pred_idx != predictor_ct; ++pred_idx) {
      means[pred_idx] += xx_row[pred_idx];
    }
  }
  if (!zero_ct) {
    // Complete separation.
    return 1;
  }
  if (zero_ct == sample_ct) {
    return 0;
  }
  const double zero_ct_recip = 1.0 / u31tod(zero_ct);
  for (uint32_t pred_idx = 1; pred_idx != predictor_ct; ++pred_idx) {
    means[pred_idx] *= zero_ct_recip;
  }

  // Centering on the zero set takes care of the intercept.
  ZeroDArr(predictor_ct * predictor_ct, gram);
  for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
    const uint32_t is_case = SeparationLoadSample(sip, sample_idx, xx_row);
    const double eta_change = -SeparationDotprod(xx_row, step, predictor_ct);
    if ((is_case? eta_change : (-eta_change)) > kMinToward) {
      continue;
    }
    for (uint32_t pred_idx = 1; pred_idx != predictor_ct; ++pred_idx) {
      const double cur_x = xx_row[pred_idx] - means[pred_idx];
      xx_row[pred_idx] = cur_x;
      double* gram_row = &(gram[pred_idx * predictor_ct]);
      for (uint32_t pred_idx2 = 1; pred_idx2 <= pred_idx; ++pred_idx2) {
        gram_row[pred_idx2] += cur_x * xx_row[pred_idx2];
      }
    }
  }

  // Cholesky decomposition, skipping predictors which are linear combinations
  // of the previous ones on the zero set.  A misjudgment here can't cause a
  // false positive, since we check the final result; so the tolerance is loose
  // enough to cover rounding error in the sums above.
  // Each skipped predictor corresponds to a null vector where its own
  // coefficient is nonzero, and the other skipped predictors' coefficients are
  // zero.
  const double rel_tol = 1e-10 + u31tod(zero_ct) * k2m52;
  uint32_t skip_ct = 0;
  ZeroDArr(predictor_ct, dir);
  for (uint32_t row_idx = 1; row_idx != predictor_ct; ++row_idx) {
    double* cur_row = &(gram[row_idx * predictor_ct]);
    double diag = cur_row[row_idx];
    const double mean_err = 16 * k2m52 * means[row_idx];
    const double min_diag = rel_tol * diag + u31tod(zero_ct) * mean_err * mean_err;
    for (uint32_t col_idx = 1; col_idx != row_idx; ++col_idx) {
      const double* col_row = &(gram[col_idx * predictor_ct]);
      if (col_row[col_idx] == 0.0) {
        cur_row[col_idx] = 0.0;
        continue;
      }
      const double dxx = (cur_row[col_idx] - SeparationDotprod(&(cur_row[1]), &(col_row[1]), col_idx - 1)) / col_row[col_idx];
      cur_row[col_idx] = dxx;
      diag -= dxx * dxx;
    }
    if (diag > min_diag) {
      cur_row[row_idx] = sqrt(diag);
      continue;
    }
    cur_row[row_idx] = 0.0;
    ++skip_ct;
    const double cur_coef = -step[row_idx];
    for (uint32_t col_idx = 1; col_idx != row_idx; ++col_idx) {
      // Coefficients of skipped predictors are final, and have
      // cur_row[col_idx] == 0.
      dir[col_idx] -= cur_coef * cur_row[col_idx];
    }
    dir[row_idx] = cur_coef;
  }
  if (!skip_ct) {
    return 0;
  }
  for (uint32_t row_idx = predictor_ct - 1; row_idx; --row_idx) {
    const double* cur_row = &(gram[row_idx * predictor_ct]);
    if (cur_row[row_idx] == 0.0) {
      continue;
    }
    const double dxx = dir[row_idx] / cur_row[row_idx];
    dir[row_idx] = dxx;
    for (uint32_t col_idx = 1; col_idx != row_idx; ++col_idx) {
      if (gram[col_idx * (predictor_ct + 1)] != 0.0) {
        dir[col_idx] -= dxx * cur_row[col_idx];
      }
    }
  }

  // One round of iterative refinement: regress dir's (ideally zero) values on
  // the zero set on the non-skipped predictors, and subtract the result.
  ZeroDArr(predictor_ct, corrections);
  double intercept = 0.0;
  for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
    const uint32_t is_case = SeparationLoadSample(sip, sample_idx, xx_row);
    const double eta_change = -SeparationDotprod(xx_row, step, predictor_ct);
    if ((is_case? eta_change : (-eta_change)) > kMinToward) {
      continue;
    }
    double cur_err = 0.0;
    for (uint32_t pred_idx = 1; pred_idx != predictor_ct; ++pred_idx) {
      const double cur_x = xx_row[pred_idx] - means[pred_idx];
      xx_row[pred_idx] = cur_x;
      cur_err += cur_x * dir[pred_idx];
    }
    intercept -= cur_err;
    for (uint32_t pred_idx = 1; pred_idx != predictor_ct; ++pred_idx) {
      corrections[pred_idx] += cur_err * xx_row[pred_idx];
    }
  }
  intercept *= zero_ct_recip;
  for (uint32_t row_idx = 1; row_idx != predictor_ct; ++row_idx) {
    const double* cur_row = &(gram[row_idx * predictor_ct]);
    if (cur_row[row_idx] == 0.0) {
      corrections[row_idx] = 0.0;
      continue;
    }
    corrections[row_idx] = (corrections[row_idx] - SeparationDotprod(&(cur_row[1]), &(corrections[1]), row_idx - 1)) / cur_row[row_idx];
  }
  for (uint32_t row_idx = predictor_ct - 1; row_idx; --row_idx) {
    const double* cur_row = &(gram[row_idx * predictor_ct]);
    if (cur_row[row_idx] == 0.0) {
      continue;
    }
    const double dxx = corrections[row_idx] / cur_row[row_idx];
    dir[row_idx] -= dxx;
    for (uint32_t col_idx = 1; col_idx != row_idx; ++col_idx) {
      if (gram[col_idx * (predictor_ct + 1)] != 0.0) {
        corrections[col_idx] -= dxx * cur_row[col_idx];
      }
    }
  }

  // The tolerances only need to cover rounding error, and must be relative to
  // the individual sample's values: a tiny value in the wrong direction rules
  // out separation.
  double mean_tol = 0.0;
  for (uint32_t pred_idx = 1; pred_idx != predictor_ct; ++pred_idx) {
    mean_tol += fabs(means[pred_idx] * dir[pred_idx]);
  }
  mean_tol *= 16 * k2m52;
  double max_toward = 0.0;
  for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
    const uint32_t is_case = SeparationLoadSample(sip, sample_idx, xx_row);
    double eta_change = intercept;
    double tol = 0.0;
    for (uint32_t pred_idx = 1; pred_idx != predictor_ct; ++pred_idx) {
      const double term = (xx_row[pred_idx] - means[pred_idx]) * dir[pred_idx];
      eta_change += term;
      tol += fabs(term);
    }
    const double toward = is_case? eta_change : (-eta_change);
    if (toward < -(1e-11 * tol + mean_tol)) {
      return 0;
    }
    if (toward > max_toward) {
      max_toward = toward;
    }
  }
  return (max_toward > 0.5 * kMinToward);
}

CONSTI32(kSeparationMaxit, 50);

// Determines whether a logistic regression is diverging due to (quasi-)complete
// separation, or it just hasn't reached the actual estimate yet.
//
// We first try to prove separation.  If that fails, we perform additional
// Newton iterations until the coefficients settle.  If they don't within
// kSeparationMaxit iterations, or the hessian becomes numerically singular,
// that's also treated as separation.  (Under separation, or
// when a sample is extremely close to the boundary, a Newton step changes some
// samples' log-odds by ~1.)
//
// Predictor 0 must be the intercept.  Its row in the Cholesky decomposition is
// handled separately, by centering the other predictors on their weighted means;
// otherwise, results would be sensitive to addition of a constant to a
// covariate.
//
// coef[] is updated.  When 0 is returned, ll contains the lower-triangular
// Cholesky decomposition of the hessian at the final coef[].
//
// first_step is the last step performed by the caller.
// ll must have space for predictor_ct^2 elements, and buf 5 * predictor_ct.
static uint32_t SeparationResolve(const SeparationInput* sip, const double* first_step, double* coef, double* ll, double* buf) {
  const uint32_t sample_ct = sip->sample_ct;
  const uint32_t predictor_ct = sip->predictor_ct;
  // proof_buf overlaps xx_row, comps, and means, since they aren't needed at the
  // same time as SeparationIsProven().
  double* proof_buf = buf;
  double* xx_row = buf;
  double* comps = &(buf[predictor_ct]);
  double* means = &(buf[2 * predictor_ct]);
  double* step = &(buf[4 * predictor_ct]);
  if (SeparationIsProven(sip, first_step, ll, proof_buf)) {
    return 1;
  }
  uint32_t is_settled = 0;
  for (uint32_t iteration = 0; iteration != kSeparationMaxit; ++iteration) {
    // Weighted means.
    ZeroDArr(predictor_ct, means);
    ZeroDArr(predictor_ct, comps);
    double weight_sum = 0.0;
    double weight_comp = 0.0;
    double resid_sum = 0.0;
    double resid_comp = 0.0;
    for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
      const uint32_t is_case = SeparationLoadSample(sip, sample_idx, xx_row);
      const double eta = SeparationDotprod(xx_row, coef, predictor_ct);
      const double pp = 1.0 / (1.0 + exp(-eta));
      const double one_minus_pp = 1.0 / (1.0 + exp(eta));
      const double weight = pp * one_minus_pp;
      SeparationAdd(weight, &weight_sum, &weight_comp);
      // Avoid 1 - p cancellation.
      SeparationAdd(is_case? (-one_minus_pp) : pp, &resid_sum, &resid_comp);
      for (uint32_t pred_idx = 1; pred_idx != predictor_ct; ++pred_idx) {
        SeparationAdd(weight * xx_row[pred_idx], &(means[pred_idx]), &(comps[pred_idx]));
      }
    }
    if (!(weight_sum > 0.0)) {
      return 1;
    }
    const double weight_sum_recip = 1.0 / weight_sum;
    for (uint32_t pred_idx = 1; pred_idx != predictor_ct; ++pred_idx) {
      means[pred_idx] *= weight_sum_recip;
    }

    // step[] := centered gradient, ll := centered hessian
    // Only the lower triangle of the hessian is needed, and row and column 0
    // aren't.  So the Kahan compensation term for element (i, j) is stored in
    // element (j, i) when i > j, and (0, i) when i == j.
    ZeroDArr(predictor_ct, step);
    ZeroDArr(predictor_ct, comps);
    ZeroDArr(predictor_ct * predictor_ct, ll);
    for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
      const uint32_t is_case = SeparationLoadSample(sip, sample_idx, xx_row);
      const double eta = SeparationDotprod(xx_row, coef, predictor_ct);
      const double pp = 1.0 / (1.0 + exp(-eta));
      const double one_minus_pp = 1.0 / (1.0 + exp(eta));
      const double weight = pp * one_minus_pp;
      const double resid = is_case? (-one_minus_pp) : pp;
      for (uint32_t pred_idx = 1; pred_idx != predictor_ct; ++pred_idx) {
        const double cur_x = xx_row[pred_idx] - means[pred_idx];
        xx_row[pred_idx] = cur_x;
        SeparationAdd(cur_x * resid, &(step[pred_idx]), &(comps[pred_idx]));
        const double cur_xw = cur_x * weight;
        double* ll_row = &(ll[pred_idx * predictor_ct]);
        for (uint32_t pred_idx2 = 1; pred_idx2 != pred_idx; ++pred_idx2) {
          SeparationAdd(cur_xw * xx_row[pred_idx2], &(ll_row[pred_idx2]), &(ll[pred_idx2 * predictor_ct + pred_idx]));
        }
        SeparationAdd(cur_xw * cur_x, &(ll_row[pred_idx]), &(ll[pred_idx]));
      }
    }

    // In-place Cholesky decomposition and forward-substitution.
    // decrement is the squared length of the step, in standard-error units.
    double decrement = resid_sum * resid_sum * weight_sum_recip;
    for (uint32_t row_idx = 1; row_idx != predictor_ct; ++row_idx) {
      double* cur_row = &(ll[row_idx * predictor_ct]);
      double diag = cur_row[row_idx];
      // If a pivot is smaller than this, it's likely to be dominated by
      // rounding error.
      const double min_diag = 1e-13 * diag;
      for (uint32_t col_idx = 1; col_idx != row_idx; ++col_idx) {
        const double* col_row = &(ll[col_idx * predictor_ct]);
        const double dxx = (cur_row[col_idx] - SeparationDotprod(&(cur_row[1]), &(col_row[1]), col_idx - 1)) / col_row[col_idx];
        cur_row[col_idx] = dxx;
        diag -= dxx * dxx;
      }
      if (!(diag > min_diag)) {
        return 1;
      }
      diag = sqrt(diag);
      cur_row[row_idx] = diag;
      const double dxx = (step[row_idx] - SeparationDotprod(&(cur_row[1]), &(step[1]), row_idx - 1)) / diag;
      step[row_idx] = dxx;
      decrement += dxx * dxx;
    }
    if (is_settled) {
      // Fill in the intercept's column, to get the decomposition of the
      // uncentered hessian.
      const double weight_sum_sqrt = sqrt(weight_sum);
      ll[0] = weight_sum_sqrt;
      for (uint32_t row_idx = 1; row_idx != predictor_ct; ++row_idx) {
        ll[row_idx * predictor_ct] = means[row_idx] * weight_sum_sqrt;
      }
      return 0;
    }

    // Back-substitution.
    for (uint32_t row_idx = predictor_ct - 1; row_idx; --row_idx) {
      const double* cur_row = &(ll[row_idx * predictor_ct]);
      const double dxx = step[row_idx] / cur_row[row_idx];
      step[row_idx] = dxx;
      for (uint32_t col_idx = 1; col_idx != row_idx; ++col_idx) {
        step[col_idx] -= dxx * cur_row[col_idx];
      }
    }
    const double mean_step = resid_sum * weight_sum_recip;
    step[0] = mean_step - SeparationDotprod(&(means[1]), &(step[1]), predictor_ct - 1);
    for (uint32_t pred_idx = 0; pred_idx != predictor_ct; ++pred_idx) {
      coef[pred_idx] -= step[pred_idx];
    }

    // The coefficients have settled when
    // 1. the last step is tiny relative to the standard errors, and
    // 2. it changes each sample's log-odds by a tiny amount, relative to the
    //    log-odds.
    // Under separation, the first condition can be satisfied, but the second
    // can't be.  Conversely, when a covariate has an extreme outlier, rounding
    // error may prevent that sample's log-odds from settling in absolute terms.
    // (No matter how small the decrement is, it isn't enough to establish
    // separation: a step which changes an outlier's log-odds by ~1 may have a
    // negligible effect on all other samples, until the outlier's log-odds are
    // large enough.)
    if (decrement < 1e-8) {
      uint32_t sample_idx = 0;
      for (; sample_idx != sample_ct; ++sample_idx) {
        SeparationLoadSample(sip, sample_idx, xx_row);
        double eta_change = mean_step;
        for (uint32_t pred_idx = 1; pred_idx != predictor_ct; ++pred_idx) {
          eta_change += (xx_row[pred_idx] - means[pred_idx]) * step[pred_idx];
        }
        const double eta = SeparationDotprod(xx_row, coef, predictor_ct);
        if (!(fabs(eta_change) <= 1e-4 * MAXV(fabs(eta), 1.0))) {
          break;
        }
      }
      if (sample_idx == sample_ct) {
        is_settled = 1;
        continue;
      }
    }
    if ((iteration % 8 == 7) && SeparationIsProven(sip, step, ll, proof_buf)) {
      return 1;
    }
  }
  return 1;
}

// Returns 1 if a logistic regression which didn't report failure is actually
// diverging due to (quasi-)complete separation.  The log-likelihood approaches
// a finite limit in that case, so it can satisfy the convergence criterion
// even though the coefficients are headed to infinity and the standard errors
// are meaningless.
//
// dcoef must be the final Newton step.  Under separation, it satisfies
// IsSeparatingStepF().  Otherwise, it usually doesn't, but it can when e.g. a
// covariate has an extreme outlier: a small coefficient change has a large
// effect on that sample's log-odds, and the regression may have even stopped
// long before reaching the actual estimate.  See SeparationResolve() for how
// this is handled.  If the coefficients settle, coef and ll are updated,
// *is_unfinished_ptr is set to 0, and 0 is returned.
//
// Known issue: this is less reliable than the double-precision version, since
// the regression itself can go wrong when part of the hessian is tiny, making
// the coefficients appear to settle.  This has been observed with
//   --glm genotypic single-prec-cc allow-no-covars
// when there are 100 cases and 100 controls with A1 dosage 0, 1000 cases and
// 1000 controls with A1 dosage 1, and 1 case with A1 dosage 2.
//
// eta_buf must have space for sample_ct elements, rounded up to a vector
// boundary; dbl_2d_buf predictor_ct^2 elements; and dbl_1d_buf 7 *
// predictor_ct elements.
static uint32_t LogisticIsSeparatedF(const float* yy, const float* xx, const float* dcoef, uint32_t sample_ct, uint32_t predictor_ct, float* coef, uint32_t* is_unfinished_ptr, float* ll, float* eta_buf, double* dbl_2d_buf, double* dbl_1d_buf) {
  // Skip the matrix-vector multiply in the usual case where the coefficients
  // have settled.
  uint32_t pred_idx = 0;
  for (; pred_idx != predictor_ct; ++pred_idx) {
    if (fabsf(dcoef[pred_idx]) > S_CAST(float, 1e-3) * fabsf(coef[pred_idx])) {
      break;
    }
  }
  if ((pred_idx == predictor_ct) || (!IsSeparatingStepF(yy, xx, dcoef, sample_ct, predictor_ct, eta_buf))) {
    return 0;
  }
  double* coef_d = dbl_1d_buf;
  double* first_step = &(dbl_1d_buf[6 * predictor_ct]);
  for (pred_idx = 0; pred_idx != predictor_ct; ++pred_idx) {
    coef_d[pred_idx] = S_CAST(double, coef[pred_idx]);
    first_step[pred_idx] = S_CAST(double, dcoef[pred_idx]);
  }
  SeparationInput si;
  si.yy_f = yy;
  si.xx_f = xx;
  si.yy_d = nullptr;
  si.xx_d = nullptr;
  si.sample_ctav = RoundUpPow2(sample_ct, kFloatPerFVec);
  si.sample_ct = sample_ct;
  si.predictor_ct = predictor_ct;
  if (SeparationResolve(&si, first_step, coef_d, dbl_2d_buf, &(dbl_1d_buf[predictor_ct]))) {
    return 1;
  }
  const uintptr_t predictor_ctav = RoundUpPow2(predictor_ct, kFloatPerFVec);
  for (uint32_t row_idx = 0; row_idx != predictor_ct; ++row_idx) {
    coef[row_idx] = S_CAST(float, coef_d[row_idx]);
    for (uint32_t col_idx = 0; col_idx <= row_idx; ++col_idx) {
      ll[row_idx * predictor_ctav + col_idx] = S_CAST(float, dbl_2d_buf[row_idx * predictor_ct + col_idx]);
    }
  }
  *is_unfinished_ptr = 0;
  return 0;
}

#ifdef __LP64__
void CopyAndMeanCenterF(const float* src, uintptr_t ct, float* __restrict dst) {
  const uintptr_t fullvec_ct = ct / kFloatPerFVec;
  const VecF* src_alias = R_CAST(const VecF*, src);
  VecF vsum = vecf_setzero();
  for (uintptr_t vidx = 0; vidx != fullvec_ct; ++vidx) {
    vsum += src_alias[vidx];
  }
  float sum = VecFHsum(vsum);
  const uintptr_t trailing_start_idx = fullvec_ct * kFloatPerFVec;
  for (uintptr_t ulii = trailing_start_idx; ulii != ct; ++ulii) {
    sum += src[ulii];
  }

  const float neg_mean = -sum / S_CAST(float, ct);
  const VecF neg_vmean = VCONST_F(neg_mean);
  VecF* dst_alias = R_CAST(VecF*, dst);
  for (uintptr_t vidx = 0; vidx != fullvec_ct; ++vidx) {
    dst_alias[vidx] = src_alias[vidx] + neg_vmean;
  }
  if (trailing_start_idx != ct) {
    for (uintptr_t ulii = trailing_start_idx; ulii != ct; ++ulii) {
      dst[ulii] = src[ulii] + neg_mean;
    }
    const uintptr_t trailing_stop_idx = trailing_start_idx + kFloatPerFVec;
    for (uintptr_t ulii = ct; ulii != trailing_stop_idx; ++ulii) {
      dst[ulii] = S_CAST(float, 0.0);
    }
  }
}
#else
void CopyAndMeanCenterF(const float* src, uintptr_t ct, float* __restrict dst) {
  float sum = 0.0;
  for (uintptr_t ulii = 0; ulii != ct; ++ulii) {
    sum += src[ulii];
  }
  const float mean = sum / u31tof(ct);
  for (uintptr_t ulii = 0; ulii != ct; ++ulii) {
    dst[ulii] = src[ulii] - mean;
  }
}
#endif

BoolErr LogisticRegressionResidualizedF(const float* yy, const float* xx, const uintptr_t* sample_nm, const CcResidualizeCtx* cc_residualize, uint32_t nm_sample_ct, uint32_t orig_predictor_ct, float* coef, uint32_t* is_unfinished_ptr, float* ll, float* pp, float* vv, float* hh, float* grad, float* dcoef, float* mean_centered_pmaj_buf, float* sample_offsets_buf) {
  if (!cc_residualize->logistic_nm_sample_offsets_f) {
    return 1;
  }
  const uintptr_t nm_sample_ctav = RoundUpPow2(nm_sample_ct, kFloatPerFVec);
  const uint32_t domdev_third_p1 = cc_residualize->domdev_third_p1;
  for (uint32_t geno_idx = 0; geno_idx != domdev_third_p1; ++geno_idx) {
    CopyAndMeanCenterF(&(xx[(geno_idx + 1) * nm_sample_ctav]), nm_sample_ct, &(mean_centered_pmaj_buf[geno_idx * nm_sample_ctav]));
  }
  const uint32_t prefitted_pred_ct = cc_residualize->prefitted_pred_ct;
  const uint32_t orig_biallelic_predictor_ct = domdev_third_p1 + prefitted_pred_ct;
  const uint32_t extra_allele_ct = orig_predictor_ct - orig_biallelic_predictor_ct;
  for (uint32_t extra_allele_idx = 0; extra_allele_idx != extra_allele_ct; ++extra_allele_idx) {
    CopyAndMeanCenterF(&(xx[(extra_allele_idx + orig_biallelic_predictor_ct) * nm_sample_ctav]), nm_sample_ct, &(mean_centered_pmaj_buf[(extra_allele_idx + domdev_third_p1) * nm_sample_ctav]));
  }
  const float* sample_offsets = cc_residualize->logistic_nm_sample_offsets_f;
  if (nm_sample_ct != cc_residualize->sample_ct) {
    uintptr_t sample_idx_base = 0;
    uintptr_t sample_nm_bits = sample_nm[0];
    for (uint32_t uii = 0; uii != nm_sample_ct; ++uii) {
      const uintptr_t sample_idx = BitIter1(sample_nm, &sample_idx_base, &sample_nm_bits);
      sample_offsets_buf[uii] = sample_offsets[sample_idx];
    }
    // todo: check if this is actually needed
    const uint32_t remainder = (-nm_sample_ct) & (kFloatPerFVec - 1);
    ZeroFArr(remainder, &(sample_offsets_buf[nm_sample_ct]));
    sample_offsets = sample_offsets_buf;
  }
  // genotype, domdev?, other alleles
  const uint32_t regressed_predictor_ct = domdev_third_p1 + extra_allele_ct;
  const uint32_t regressed_predictor_ctav = RoundUpPow2(regressed_predictor_ct, kFloatPerFVec);
  if (LogisticRegressionF(yy, mean_centered_pmaj_buf, sample_offsets, nm_sample_ct, regressed_predictor_ct, &(coef[1]), is_unfinished_ptr, ll, pp, vv, hh, grad, dcoef)) {
    return 1;
  }
  // hh and ll are shifted up and to the left from what the caller expects, due
  // to the missing intercept.  Correct that here.
  // bugfix (4 Sep 2021): Initially thought only bottom-left triangle mattered,
  // but that's not true for genotypic/hethom case.  Also, wider stride
  // expected when regressed_predictor_ct is an exact multiple of
  // kFloatPerFVec.
  const uint32_t expected_predictor_ctav = RoundUpPow2(regressed_predictor_ct + 1, kFloatPerFVec);
  for (uint32_t write_row_idx = regressed_predictor_ct; write_row_idx; --write_row_idx) {
    memcpy(&(hh[write_row_idx * expected_predictor_ctav + 1]), &(hh[(write_row_idx - 1) * regressed_predictor_ctav]), regressed_predictor_ct * sizeof(float));
  }
  for (uint32_t write_row_idx = regressed_predictor_ct; write_row_idx; --write_row_idx) {
    memcpy(&(ll[write_row_idx * expected_predictor_ctav + 1]), &(ll[(write_row_idx - 1) * regressed_predictor_ctav]), regressed_predictor_ct * sizeof(float));
  }
  return 0;
}

// tmpNxK, interpreted as column-major, is sample_ct x predictor_ct
// X, interpreted as column-major, is also sample_ct x predictor_ct
// Hdiag[i] = V[i] (\sum_j tmpNxK[i][j] X[i][j])
void FirthComputeHdiagWeightsF(const float* yy, const float* xx, const float* pp, const float* hh, const float* vv, uint32_t predictor_ct, uint32_t predictor_ctav, uint32_t sample_ct, uint32_t sample_ctav, float* hdiag, float* ww, float* tmpnxk_buf) {
  ColMajorFmatrixMultiplyStrided(xx, hh, sample_ct, sample_ctav, predictor_ct, predictor_ctav, predictor_ct, sample_ctav, tmpnxk_buf);
#ifdef __LP64__
  const VecF half = VCONST_F(0.5);
  for (uint32_t sample_offset = 0; sample_offset < sample_ctav; sample_offset += kFloatPerFVec) {
    VecF dotprods = vecf_setzero();
    const float* xx_row = &(xx[sample_offset]);
    const float* tmpnxk_row = &(tmpnxk_buf[sample_offset]);
    for (uint32_t pred_uidx = 0; pred_uidx != predictor_ct; ++pred_uidx) {
      const VecF cur_xx = *R_CAST(const VecF*, &(xx_row[pred_uidx * sample_ctav]));
      const VecF cur_tmpnxk = *R_CAST(const VecF*, &(tmpnxk_row[pred_uidx * sample_ctav]));
      dotprods = dotprods + cur_xx * cur_tmpnxk;
    }
    // Can handle categorical covariates in a separate loop here, and load the
    // dotprods increment into a union, etc.
    const VecF cur_vv = *R_CAST(const VecF*, &(vv[sample_offset]));
    const VecF cur_pi = *R_CAST(const VecF*, &(pp[sample_offset]));
    const VecF cur_yy = *R_CAST(const VecF*, &(yy[sample_offset]));
    const VecF cur_hdiag = cur_vv * dotprods;
    *R_CAST(VecF*, &(hdiag[sample_offset])) = cur_hdiag;
    const VecF half_minus_cur_pis = half - cur_pi;
    const VecF yy_minus_cur_pis = cur_yy - cur_pi;
    *R_CAST(VecF*, &(ww[sample_offset])) = yy_minus_cur_pis + cur_hdiag * half_minus_cur_pis;
  }
#else
  for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
    float dotprod = 0.0;
    const float* xx_row = &(xx[sample_idx]);
    const float* tmpnxk_row = &(tmpnxk_buf[sample_idx]);
    for (uint32_t pred_uidx = 0; pred_uidx != predictor_ct; ++pred_uidx) {
      dotprod += xx_row[pred_uidx * sample_ctav] * tmpnxk_row[pred_uidx * sample_ctav];
    }
    const float cur_hdiag = vv[sample_idx] * dotprod;
    hdiag[sample_idx] = cur_hdiag;
    const float cur_pi = pp[sample_idx];
    ww[sample_idx] = (yy[sample_idx] - cur_pi) + cur_hdiag * (S_CAST(float, 0.5) - cur_pi);
  }
#endif
}

void FirthComputeSecondWeightsF(const float* hdiag, const float* vv, __maybe_unused uint32_t sample_ct, __maybe_unused uint32_t sample_ctav, float* ww) {
#ifdef __LP64__
  const VecF one = VCONST_F(1.0);
  for (uint32_t sample_offset = 0; sample_offset < sample_ctav; sample_offset += kFloatPerFVec) {
    const VecF cur_hdiag = *R_CAST(const VecF*, &(hdiag[sample_offset]));
    const VecF cur_vv = *R_CAST(const VecF*, &(vv[sample_offset]));
    *R_CAST(VecF*, &(ww[sample_offset])) = (one + cur_hdiag) * cur_vv;
  }
#else
  for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
    ww[sample_idx] = (S_CAST(float, 1.0) + hdiag[sample_idx]) * vv[sample_idx];
  }
#endif
}

BoolErr FirthRegressionCatF(const float* yy, const float* xx, const float* sample_offsets, const CatPredLayout* cat, uint32_t sample_ct, uint32_t predictor_ct, float* beta, uint32_t* is_unfinished_ptr, float* hh, double* half_inverted_buf, MatrixInvertBuf1* inv_1d_buf, double* dbl_2d_buf, float* pp, float* vv, float* ustar, float* delta, float* hdiag, float* ww, float* hh0, float* tmpnxk_buf) {
  // cat: if non-null, categorical-covariate structure of xx; see CatPredLayout.
  CatWork cw;
  if (cat) {
    CatWorkInitFromF(cat, xx, sample_ct, predictor_ct, &cw);
  }
  // This is a port of Georg Heinze's logistf 1.24.1 R function (called with
  // pl=FALSE), adapted to use many of plink 1.9's optimizations; see
  //   https://github.com/georgheinze/logistf
  // (Before 30 Dec 2022, this function was based on an earlier version of
  // logistf.)
  // Re-verified against logistf 1.26.1 in Nov 2026; see
  // FirthRegressionConstrainedD() for details.  The only intentional
  // difference here is the looser convergence tolerances, since single
  // precision can't reliably reach logistf's 1e-5.
  //
  // Preallocated buffers (initial contents irrelevant):
  // half_inverted_buf, inv_1d_buf, dbl_2d_buf = for matrix inversion
  // pp    = likelihoods minus Y[] (not currently used by callers)
  // vv    = sample variance buffer
  // ustar = gradient buffer (length predictor_ct)
  // delta = current coefficient change buffer (length predictor_ct)
  // hdiag = intermediate multiplier for weights (length sample_ct)
  // ww    = weight buffer (length sample_ct)
  // hh0   = just like hh below, but not returned
  //
  // Inputs:
  // xx    = covariate (and usually genotype) matrix, covariate-major, rows are
  //         vector-aligned, trailing row elements must be zeroed out
  // yy    = case/control phenotype
  // sample_offsets = in residualized mode, product of pre-fitted covariate
  //                  beta vector with covariate matrix.  otherwise, nullptr.
  //
  // Input/output:
  // beta  = starting point, overwritten with regression betas.
  //
  // Outputs:
  // hh    = variance-covariance matrix buffer, predictor_ct^2, rows
  //         vector-aligned.  (spends some time as pre-inversion Hessian matrix
  //         too)
  //
  // Returns 1 on convergence failure, 0 otherwise.
  // is_unfinished assumed to be initialized to 0, and is set to 1 if we hit
  // the iteration limit without satisfying other convergence criteria; the
  // main return value is 0 in this case.
  const uintptr_t predictor_ctav = RoundUpPow2(predictor_ct, kFloatPerFVec);
  const uintptr_t sample_ctav = RoundUpPow2(sample_ct, kFloatPerFVec);

  // bugfix (4 Nov 2017): ustar[] trailing elements must be zeroed out
  ZeroFArr(predictor_ctav - predictor_ct, &(ustar[predictor_ct]));

  const uint32_t trailing_sample_ct = sample_ctav - sample_ct;
  if (trailing_sample_ct) {
    // bunch of other trailing elements must also be zeroed out
    ZeroFArr(trailing_sample_ct, &(pp[sample_ct]));
    ZeroFArr(trailing_sample_ct, &(vv[sample_ct]));
    for (uint32_t pred_idx = 0; pred_idx != predictor_ct; ++pred_idx) {
      ZeroFArr(trailing_sample_ct, &(tmpnxk_buf[sample_ct + pred_idx * sample_ctav]));
    }
  }

  // start with 80% of most logistf convergence defaults (some reduction is
  // appropriate to be consistent with single-precision arithmetic).  (Update,
  // 9 Apr 2020: max_iter now matches logistf default since we've been shown a
  // concrete example where it matters in a way that isn't masked by the
  // single- vs. double-precision difference.)
  const uint32_t max_iter = 25;
  const float gconv = S_CAST(float, 0.0001);
  const float xconv = S_CAST(float, 0.0001);
  const double lconv = 0.0001;
  float delta_max = 0.0;
  double loglik_old = 0.0;
  for (uint32_t iter_idx = 0; ; ++iter_idx) {
    // P[i] = \sum_j beta[j] * X[i][j];
    // categorical optimization possible here
    if (!cat) {
      ColMajorFmatrixVectorMultiplyStrided(xx, beta, sample_ct, sample_ctav, predictor_ct, pp);
    } else {
      CatEtaF(cat, &cw, beta, sample_ct, predictor_ct, pp);
    }
    if (sample_offsets) {
      AddFVec(sample_offsets, sample_ctav, pp);
    }
    // P[i] = 1 / (1 + exp(-P[i]));
    LogisticSseF(sample_ct, pp);
    double loglik;
    if (ComputeLoglikCheckedF(yy, pp, sample_ct, &loglik)) {
      return 1;
    }
    // V[i] = P[i] * (1 - P[i]);
    ComputeVF(pp, sample_ct, vv);
    // P[i] -= Y[i] NOT done here

    // hessian = X diag(V) X'
    // note that only lower triangle is filled here
    if (!cat) {
      ComputeHessianF(xx, vv, sample_ct, predictor_ct, hh0);
    } else {
      CatHessianF(cat, &cw, vv, sample_ct, predictor_ct, hh0);
    }

    // we shouldn't need to compute the log directly, since underflow <->
    // regression failure, right?  check this.
    if (InvertSymmdefFmatrixFirstHalf(predictor_ct, predictor_ctav, hh0, half_inverted_buf, inv_1d_buf, dbl_2d_buf)) {
      return 1;
    }
    double dethh = HalfSymmInvertedDet(half_inverted_buf, inv_1d_buf, predictor_ct, predictor_ct);
    loglik += 0.5 * log(dethh);

    InvertSymmdefFmatrixSecondHalf(predictor_ct, predictor_ctav, half_inverted_buf, hh0, inv_1d_buf, dbl_2d_buf);

    // bugfix (13 Oct 2017): trailing elements of hh0[] rows can't be arbitrary
    // for later MultMatrixDxnVectNF() call
    ReflectFmatrix0(predictor_ct, predictor_ctav, hh0);

    if (!cat) {
      FirthComputeHdiagWeightsF(yy, xx, pp, hh0, vv, predictor_ct, predictor_ctav, sample_ct, sample_ctav, hdiag, ww, tmpnxk_buf);
    } else {
      CatFirthHdiagWeightsF(cat, &cw, hh0, yy, pp, vv, sample_ct, predictor_ct, hdiag, ww);
    }

    // gradient = X' W
    // categorical optimization possible here
    if (!cat) {
      MultMatrixDxnVectNF(xx, ww, sample_ct, predictor_ct, ustar);
    } else {
      CatGradF(cat, &cw, ww, sample_ct, predictor_ct, ustar);
    }
    if (iter_idx) {
      float ustar_max = 0.0;
      for (uint32_t pred_uidx = 0; pred_uidx != predictor_ct; ++pred_uidx) {
        const float abs_ustar_cur = fabsf(ustar[pred_uidx]);
        if (abs_ustar_cur > ustar_max) {
          ustar_max = abs_ustar_cur;
        }
      }
      const double loglik_change = loglik - loglik_old;
      if ((delta_max <= xconv) && (ustar_max < gconv) && (loglik_change < lconv)) {
        return 0;
      }
      if (iter_idx > max_iter) {
        *is_unfinished_ptr = 1;
        return 0;
      }
    }
    loglik_old = loglik;

    FirthComputeSecondWeightsF(hdiag, vv, sample_ct, sample_ctav, ww);
    if (!cat) {
      ComputeHessianF(xx, ww, sample_ct, predictor_ct, hh);
    } else {
      CatHessianF(cat, &cw, ww, sample_ct, predictor_ct, hh);
    }
    if (InvertSymmdefFmatrixFirstHalf(predictor_ct, predictor_ctav, hh, half_inverted_buf, inv_1d_buf, dbl_2d_buf)) {
      return 1;
    }
    InvertSymmdefFmatrixSecondHalf(predictor_ct, predictor_ctav, half_inverted_buf, hh, inv_1d_buf, dbl_2d_buf);
    ReflectFmatrix0(predictor_ct, predictor_ctav, hh);

    // delta := hh * ustar (note that hh is inverted already)
    MultMatrixDxnVectNF(hh, ustar, predictor_ct, predictor_ct, delta);

    delta_max = 0.0;
    for (uint32_t pred_uidx = 0; pred_uidx != predictor_ct; ++pred_uidx) {
      const float abs_delta_cur = fabsf(delta[pred_uidx]);
      if (abs_delta_cur > delta_max) {
        delta_max = abs_delta_cur;
      }
    }
    const float maxstep = 5.0;
    if (delta_max > maxstep) {
      const float scaling_factor = maxstep / delta_max;
      for (uint32_t pred_uidx = 0; pred_uidx != predictor_ct; ++pred_uidx) {
        delta[pred_uidx] *= scaling_factor;
      }
      delta_max = maxstep;
    }
    for (uint32_t pred_uidx = 0; pred_uidx != predictor_ct; ++pred_uidx) {
      beta[pred_uidx] += delta[pred_uidx];
    }
  }
}

BoolErr FirthRegressionF(const float* yy, const float* xx, const float* sample_offsets, uint32_t sample_ct, uint32_t predictor_ct, float* beta, uint32_t* is_unfinished_ptr, float* hh, double* half_inverted_buf, MatrixInvertBuf1* inv_1d_buf, double* dbl_2d_buf, float* pp, float* vv, float* ustar, float* delta, float* hdiag, float* ww, float* hh0, float* tmpnxk_buf) {
  return FirthRegressionCatF(yy, xx, sample_offsets, nullptr, sample_ct, predictor_ct, beta, is_unfinished_ptr, hh, half_inverted_buf, inv_1d_buf, dbl_2d_buf, pp, vv, ustar, delta, hdiag, ww, hh0, tmpnxk_buf);
}

BoolErr FirthRegressionResidualizedF(const float* yy, const float* xx, const uintptr_t* sample_nm, const CcResidualizeCtx* cc_residualize, uint32_t nm_sample_ct, uint32_t orig_predictor_ct, float* beta, uint32_t* is_unfinished_ptr, float* hh, double* half_inverted_buf, MatrixInvertBuf1* inv_1d_buf, double* dbl_2d_buf, float* pp, float* vv, float* ustar, float* delta, float* hdiag, float* ww, float* hh0_buf, float* tmpnxk_buf, float* mean_centered_pmaj_buf, float* sample_offsets_buf) {
  // todo: deduplicate with LogisticRegressionResidualizedF()
  const uintptr_t nm_sample_ctav = RoundUpPow2(nm_sample_ct, kFloatPerFVec);
  const uint32_t domdev_third_p1 = cc_residualize->domdev_third_p1;
  for (uint32_t geno_idx = 0; geno_idx != domdev_third_p1; ++geno_idx) {
    CopyAndMeanCenterF(&(xx[(geno_idx + 1) * nm_sample_ctav]), nm_sample_ct, &(mean_centered_pmaj_buf[geno_idx * nm_sample_ctav]));
  }
  const uint32_t prefitted_pred_ct = cc_residualize->prefitted_pred_ct;
  const uint32_t orig_biallelic_predictor_ct = domdev_third_p1 + prefitted_pred_ct;
  const uint32_t extra_allele_ct = orig_predictor_ct - orig_biallelic_predictor_ct;
  for (uint32_t extra_allele_idx = 0; extra_allele_idx != extra_allele_ct; ++extra_allele_idx) {
    CopyAndMeanCenterF(&(xx[(extra_allele_idx + orig_biallelic_predictor_ct) * nm_sample_ctav]), nm_sample_ct, &(mean_centered_pmaj_buf[(extra_allele_idx + domdev_third_p1) * nm_sample_ctav]));
  }
  const float* sample_offsets = cc_residualize->firth_nm_sample_offsets_f;
  if (nm_sample_ct != cc_residualize->sample_ct) {
    uintptr_t sample_idx_base = 0;
    uintptr_t sample_nm_bits = sample_nm[0];
    for (uint32_t uii = 0; uii != nm_sample_ct; ++uii) {
      const uintptr_t sample_idx = BitIter1(sample_nm, &sample_idx_base, &sample_nm_bits);
      sample_offsets_buf[uii] = sample_offsets[sample_idx];
    }
    const uint32_t remainder = (-nm_sample_ct) & (kFloatPerFVec - 1);
    ZeroFArr(remainder, &(sample_offsets_buf[nm_sample_ct]));
    sample_offsets = sample_offsets_buf;
  }
  const uint32_t regressed_predictor_ct = domdev_third_p1 + extra_allele_ct;
  const uint32_t regressed_predictor_ctav = RoundUpPow2(regressed_predictor_ct, kFloatPerFVec);
  if (FirthRegressionF(yy, mean_centered_pmaj_buf, sample_offsets, nm_sample_ct, regressed_predictor_ct, &(beta[1]), is_unfinished_ptr, hh, half_inverted_buf, inv_1d_buf, dbl_2d_buf, pp, vv, ustar, delta, hdiag, ww, hh0_buf, tmpnxk_buf)) {
    return 1;
  }
  // hh is shifted up and to the left from what the caller expects, due to the
  // missing intercept.  Correct that here.
  // bugfix (4 Sep 2021): Initially thought only bottom-left triangle mattered,
  // but that's not true for genotypic/hethom case.  Also, wider stride
  // expected when regressed_predictor_ct is an exact multiple of
  // kFloatPerFVec.
  const uint32_t expected_predictor_ctav = RoundUpPow2(regressed_predictor_ct + 1, kFloatPerFVec);
  for (uint32_t write_row_idx = regressed_predictor_ct; write_row_idx; --write_row_idx) {
    memcpy(&(hh[write_row_idx * expected_predictor_ctav + 1]), &(hh[(write_row_idx - 1) * regressed_predictor_ctav]), regressed_predictor_ct * sizeof(float));
  }
  return 0;
}

uintptr_t GetLogisticWorkspaceSizeF(uint32_t sample_ct, uint32_t biallelic_predictor_ct, uint32_t domdev_third_p1, uint32_t max_extra_allele_ct, uint32_t constraint_ct, uint32_t xmain_ct, uint32_t gcount_cc, uint32_t is_sometimes_firth, uint32_t is_cc_residualize) {
  // sample_ctav * max_predictor_ct < 2^31, and sample_ct >=
  // biallelic_predictor_ct, so no overflows?
  // could round everything up to multiples of 16 instead of 64
  const uint32_t max_predictor_ct = biallelic_predictor_ct + max_extra_allele_ct;
  const uint32_t sample_ctav = RoundUpPow2(sample_ct, kFloatPerFVec);
  const uint32_t max_predictor_ctav = RoundUpPow2(max_predictor_ct, kFloatPerFVec);
  // sample_nm, pheno_cc_nm, tmp_nm = sample_ctl words
  uintptr_t workspace_size = 3 * RoundUpPow2(BitCtToWordCt(sample_ct) * sizeof(intptr_t), kCacheline);

  // yy = sample_ctav floats
  workspace_size += RoundUpPow2(sample_ctav * sizeof(float), kCacheline);

  // xx = (max_predictor_ct + main_mutated + main_omitted) * sample_ctav floats
  workspace_size += RoundUpPow2((max_predictor_ct + xmain_ct) * sample_ctav * sizeof(float), kCacheline);

  // hh = max_predictor_ct * max_predictor_ctav floats
  workspace_size += RoundUpPow2(max_predictor_ct * max_predictor_ctav * sizeof(float), kCacheline);

  // pp, vv = sample_ctav floats
  workspace_size += 2 * RoundUpPow2(sample_ctav * sizeof(float), kCacheline);

  // coef, grad, dcoef = max_predictor_ctav floats
  workspace_size += 3 * RoundUpPow2(max_predictor_ctav * sizeof(float), kCacheline);

  // ll = max_predictor_ct * max_predictor_ctav floats
  // (technically not needed in pure-Firth case)
  workspace_size += RoundUpPow2(max_predictor_ct * max_predictor_ctav * sizeof(float), kCacheline);

  // semicomputed_biallelic_xtx
  workspace_size += RoundUpPow2(biallelic_predictor_ct * biallelic_predictor_ct * sizeof(double), kCacheline);

  // semicomputed_biallelic_corr_matrix
  workspace_size += RoundUpPow2((biallelic_predictor_ct - 1) * (biallelic_predictor_ct - 1) * sizeof(double), kCacheline);

  // semicomputed_biallelic_inv_corr_sqrts
  workspace_size += RoundUpPow2(biallelic_predictor_ct * sizeof(double), kCacheline);

  // inv_1d_buf
  workspace_size += RoundUpPow2(max_predictor_ct * kMatrixInvertBuf1CheckedAlloc, kCacheline);

  // dbl_2d_buf = max_predictor_ct * max_predictor_ct floats, or VIF/Firth
  //              (which can be max_predictor_ct * 7 floats).
  workspace_size += RoundUpPow2(max_predictor_ct * MAXV(max_predictor_ct, 7) * sizeof(double), kCacheline);

  // a1_dosages, a1_case_dosages
  workspace_size += RoundUpPow2((2 + max_extra_allele_ct) * sizeof(double) * 2, kCacheline);

  // machr2_dosage_sums, machr2_dosage_ssqs
  workspace_size += RoundUpPow2((2 + max_extra_allele_ct) * sizeof(uint64_t) * 2, kCacheline);

  if (gcount_cc && max_extra_allele_ct) {
    // case_one_cts, case_two_cts
    workspace_size += RoundUpPow2((2 + max_extra_allele_ct) * sizeof(int32_t) * 2, kCacheline);
  }

  // predictor_dotprod_buf
  workspace_size += RoundUpPow2(max_predictor_ct * max_predictor_ct * sizeof(float), kCacheline);

  const uintptr_t other_2d_byte_ct = max_predictor_ct * MAXV(max_predictor_ct, 3) * sizeof(double);
  // inverse_corr_buf/half_inverted_buf
  workspace_size += RoundUpPow2(other_2d_byte_ct, kCacheline);

  if (is_sometimes_firth) {
    // hdiag, ww = sample_ctav floats
    workspace_size += 2 * RoundUpPow2(sample_ctav * sizeof(float), kCacheline);

    // hh0 = max_predictor_ct * max_predictor_ctav floats
    workspace_size += RoundUpPow2(max_predictor_ct * max_predictor_ctav * sizeof(float), kCacheline);

    // tmpnxk_buf = max_predictor_ct * sample_ctav floats
    workspace_size += RoundUpPow2(max_predictor_ct * sample_ctav * sizeof(float), kCacheline);
  }
  if (is_cc_residualize) {
    // mean_centered_pmaj_buf = (domdev_third_p1 + max_extra_allele_ct) *
    //   sample_ctav floats
    workspace_size += RoundUpPow2((domdev_third_p1 + max_extra_allele_ct) * sample_ctav * sizeof(float), kCacheline);

    // sample_offsets_buf
    workspace_size += RoundUpPow2(sample_ctav * sizeof(float), kCacheline);
  }
  if (constraint_ct) {
    // tmphxs_buf, h_transpose_buf = constraint_ct * max_predictor_ctav floats
    workspace_size += 2 * RoundUpPow2(constraint_ct * max_predictor_ctav * sizeof(float), kCacheline);

    // inner_buf = constraint_ct * constraint_ct
    workspace_size += RoundUpPow2(constraint_ct * constraint_ct * sizeof(float), kCacheline);

    // outer_buf = constraint_ct
    workspace_size += RoundUpPow2(constraint_ct * sizeof(float), kCacheline);

    // constraints_con_major = constraint_ct * max_predictor_ct
    workspace_size += RoundUpPow2(constraint_ct * max_predictor_ct * sizeof(float), kCacheline);
  }
  return workspace_size;
}

static const double kLogisticStartMaxStep = 1.0;

// Permutation tests, variants with missing genotypes: *start can't be used
// directly, since it depends on the phenotypes of the samples with missing
// genotypes.  Two permutations which only differ there yield the same
// regression, so they must have the same starting point or the tie won't be
// recognized.  Instead, we recompute the linear regression from the nonmissing
// samples, except that (X'X)^{-1} (which doesn't depend on the phenotype) is
// approximated by rescaling the all-sample matrix.
//
// xtg[] and xty[] are the dot products of {intercept, genotype, covariates...}
// with the genotype column and the mean-centered phenotype, respectively.
// ab_buf must have space for 2 * start->pred_ct doubles.
static uint32_t LogisticStartLinearNm(const LogisticStart* start, const double* xtg, const double* xty, uint32_t nm_sample_ct, double pbar, double* ab_buf, double* coef) {
  const uint32_t null_pred_ct = start->pred_ct;
  const double vbar = pbar * (1.0 - pbar);
  if (!(vbar > 0.0)) {
    return 0;
  }
  // bb := (X'X)^{-1} X'g, cc := (X'X)^{-1} X'y
  double* bb = ab_buf;
  double* cc = &(ab_buf[null_pred_ct]);
  const double inv_mult = u31tod(start->sample_ct) / u31tod(nm_sample_ct);
  const double* inv_row = start->inv_info;
  const double gg = xtg[1];
  double schur = gg;
  double score = xty[1];
  for (uint32_t row_idx = 0; row_idx != null_pred_ct; ++row_idx) {
    double cur_bb = inv_row[0] * xtg[0];
    double cur_cc = inv_row[0] * xty[0];
    for (uint32_t col_idx = 1; col_idx != null_pred_ct; ++col_idx) {
      cur_bb += inv_row[col_idx] * xtg[col_idx + 1];
      cur_cc += inv_row[col_idx] * xty[col_idx + 1];
    }
    bb[row_idx] = cur_bb * inv_mult;
    cc[row_idx] = cur_cc * inv_mult;
    const double cur_xtg = xtg[row_idx + (row_idx != 0)];
    schur -= bb[row_idx] * cur_xtg;
    score -= cc[row_idx] * cur_xtg;
    inv_row = &(inv_row[null_pred_ct]);
  }
  // Same criteria as LogisticStartStep{F,D}().
  if (!((schur > 1e-4 * gg) && (schur * vbar > 1.0))) {
    return 0;
  }
  const double linear_beta = score / schur;
  const double vbar_recip = 1.0 / vbar;
  if (!(fabs(linear_beta * vbar_recip) < kLogisticStartMaxStep)) {
    return 0;
  }
  coef[0] = log(pbar / (1.0 - pbar)) + (cc[0] - linear_beta * bb[0]) * vbar_recip;
  coef[1] = linear_beta * vbar_recip;
  for (uint32_t pred_idx = 1; pred_idx != null_pred_ct; ++pred_idx) {
    coef[pred_idx + 1] = (cc[pred_idx] - linear_beta * bb[pred_idx]) * vbar_recip;
  }
  return 1;
}

// Fills coef[] with a starting point for the regression on
// nm_predictors_pmaj, and returns 1; or returns 0 with coef[] zeroed out if
// the usual cold start should be used.
// The starting point is one Newton step away from the covariate-only model in
// *start, computed in O(sample_ct * predictor_ct) time since the
// covariate-only information matrix has already been inverted.  With missing
// genotypes, that matrix is slightly off, but we only need an approximation.
//
// With unbalanced case/control counts, a full Newton step from the null model
// can drastically overshoot: if p ~= 0.01 and all carriers are cases, the step
// is ~100 when the log-odds ratio estimate should be ~5-10.  Iterating from
// zero (p = 0.5) doesn't have this problem, so we leave variants with large
// or very uncertain steps to the cold start.
//
// vg_buf must have space for sample_ct elements, and ab_buf must have space
// for 5 * predictor_ct doubles.
static uint32_t LogisticStartStepF(const LogisticStart* start, const float* nm_predictors_pmaj, const float* nm_pheno, const uintptr_t* sample_nm, uint32_t nm_sample_ct, uint32_t missing_ct, uint32_t predictor_ct, float* vg_buf, float* dot_buf, double* ab_buf, float* coef) {
  ZeroFArr(RoundUpPow2(predictor_ct, kFloatPerFVec), coef);
  const uint32_t null_pred_ct = start->pred_ct;
  if ((!start->is_ok) || (predictor_ct != null_pred_ct + 1)) {
    return 0;
  }
  const uintptr_t nm_sample_ctav = RoundUpPow2(nm_sample_ct, kFloatPerFVec);
  const float* geno_col = &(nm_predictors_pmaj[nm_sample_ctav]);
  const float* resid = start->resid_f;
  const float* vv = start->vv_f;
  if (missing_ct && start->is_linear) {
    double case_ct = 0.0;
    for (uint32_t sample_idx = 0; sample_idx != nm_sample_ct; ++sample_idx) {
      case_ct += S_CAST(double, nm_pheno[sample_idx]);
    }
    const double pbar = case_ct / u31tod(nm_sample_ct);
    const float pbar_f = S_CAST(float, pbar);
    for (uint32_t sample_idx = 0; sample_idx != nm_sample_ct; ++sample_idx) {
      vg_buf[sample_idx] = nm_pheno[sample_idx] - pbar_f;
    }
    ZeroFArr(nm_sample_ctav - nm_sample_ct, &(vg_buf[nm_sample_ct]));
    double* xtg = ab_buf;
    double* xty = &(ab_buf[predictor_ct]);
    double* coef_d = &(ab_buf[2 * predictor_ct]);
    ColMajorFvectorMatrixMultiplyStrided(geno_col, nm_predictors_pmaj, nm_sample_ct, nm_sample_ctav, predictor_ct, dot_buf);
    for (uint32_t pred_idx = 0; pred_idx != predictor_ct; ++pred_idx) {
      xtg[pred_idx] = S_CAST(double, dot_buf[pred_idx]);
    }
    ColMajorFvectorMatrixMultiplyStrided(vg_buf, nm_predictors_pmaj, nm_sample_ct, nm_sample_ctav, predictor_ct, dot_buf);
    for (uint32_t pred_idx = 0; pred_idx != predictor_ct; ++pred_idx) {
      xty[pred_idx] = S_CAST(double, dot_buf[pred_idx]);
    }
    if (!LogisticStartLinearNm(start, xtg, xty, nm_sample_ct, pbar, &(ab_buf[3 * predictor_ct]), coef_d)) {
      return 0;
    }
    for (uint32_t pred_idx = 0; pred_idx != predictor_ct; ++pred_idx) {
      coef[pred_idx] = S_CAST(float, coef_d[pred_idx]);
    }
    return 1;
  }
  double score = 0.0;
  double gvg = 0.0;
  double vg_sum = 0.0;
  if (!missing_ct) {
    for (uint32_t sample_idx = 0; sample_idx != nm_sample_ct; ++sample_idx) {
      vg_buf[sample_idx] = vv[sample_idx] * geno_col[sample_idx];
    }
    ZeroFArr(nm_sample_ctav - nm_sample_ct, &(vg_buf[nm_sample_ct]));
    score = S_CAST(double, DotprodF(resid, geno_col, nm_sample_ct));
  } else {
    uintptr_t sample_midx_base = 0;
    uintptr_t sample_nm_bits = sample_nm[0];
    for (uint32_t sample_idx = 0; sample_idx != nm_sample_ct; ++sample_idx) {
      const uintptr_t sample_midx = BitIter1(sample_nm, &sample_midx_base, &sample_nm_bits);
      const float cur_geno = geno_col[sample_idx];
      vg_buf[sample_idx] = vv[sample_midx] * cur_geno;
      score += S_CAST(double, resid[sample_midx] * cur_geno);
    }
    ZeroFArr(nm_sample_ctav - nm_sample_ct, &(vg_buf[nm_sample_ct]));
  }
  // dot_buf[0] = intercept . Vg, dot_buf[1] = g . Vg, dot_buf[2..] =
  // covariates . Vg
  ColMajorFvectorMatrixMultiplyStrided(vg_buf, nm_predictors_pmaj, nm_sample_ct, nm_sample_ctav, predictor_ct, dot_buf);
  vg_sum = S_CAST(double, dot_buf[0]);
  gvg = S_CAST(double, dot_buf[1]);
  double* aa = ab_buf;
  double* bb = &(ab_buf[null_pred_ct]);
  aa[0] = vg_sum;
  for (uint32_t pred_idx = 1; pred_idx != null_pred_ct; ++pred_idx) {
    aa[pred_idx] = S_CAST(double, dot_buf[pred_idx + 1]);
  }
  const double* inv_row = start->inv_info;
  const double inv_mult = start->inv_mult;
  double explained = 0.0;
  for (uint32_t row_idx = 0; row_idx != null_pred_ct; ++row_idx) {
    double dxx = 0.0;
    for (uint32_t col_idx = 0; col_idx != null_pred_ct; ++col_idx) {
      dxx += inv_row[col_idx] * aa[col_idx];
    }
    bb[row_idx] = dxx * inv_mult;
    explained += bb[row_idx] * aa[row_idx];
    inv_row = &(inv_row[null_pred_ct]);
  }
  const double schur = gvg - explained;
  // (schur < 1) corresponds to a standard error greater than 1; that's e.g. a
  // handful of carriers who are all expected to be controls.  One-step
  // estimates are useless there, and Firth regression, which doesn't perform
  // step-halving, may even enter a cycle.
  if (!((schur > 1e-4 * gvg) && (schur > 1.0))) {
    return 0;
  }
  const double beta = score / schur;
  if (!(fabs(beta) < kLogisticStartMaxStep)) {
    return 0;
  }
  const double* null_coefs = start->coefs;
  coef[0] = S_CAST(float, null_coefs[0] - beta * bb[0]);
  coef[1] = S_CAST(float, beta);
  for (uint32_t pred_idx = 1; pred_idx != null_pred_ct; ++pred_idx) {
    coef[pred_idx + 1] = S_CAST(float, null_coefs[pred_idx] - beta * bb[pred_idx]);
  }
  return 1;
}

static const float kSmallFloats[4] = {0.0, 1.0, 2.0, 3.0};

THREAD_FUNC_DECL GlmLogisticThreadF(void* raw_arg) {
  ThreadGroupFuncArg* arg = S_CAST(ThreadGroupFuncArg*, raw_arg);
  const uintptr_t tidx = arg->tidx;
  GlmLogisticCtx* ctx = S_CAST(GlmLogisticCtx*, arg->sharedp->context);
  GlmCtx* common = ctx->common;

  PgenReader* pgrp = common->pgr_ptrs[tidx];
  PgenVariant pgv;
  pgv.genovec = common->genovecs[tidx];
  pgv.dosage_present = nullptr;
  pgv.dosage_main = nullptr;
  if (common->dosage_presents) {
    pgv.dosage_present = common->dosage_presents[tidx];
    pgv.dosage_main = common->dosage_mains[tidx];
  }
  unsigned char* workspace_buf = common->workspace_bufs[tidx];
  uint32_t* md_u;
  int32_t* md_d;
  uint32_t* md_hc_cts;
  GlmInitThreadMultidosage(common, workspace_buf, &pgv, &md_u, &md_d, &md_hc_cts);
  const uintptr_t* variant_include = common->variant_include;
  const uintptr_t* allele_idx_offsets = common->allele_idx_offsets;
  const AlleleCode* omitted_alleles = common->omitted_alleles;
  const uintptr_t* sex_male_collapsed = common->sex_male_collapsed;
  const ChrInfo* cip = common->cip;
  const uint32_t* subset_chr_fo_vidx_start = common->subset_chr_fo_vidx_start;
  const uint32_t calc_thread_ct = GetThreadCt(arg->sharedp);
  const GlmFlags glm_flags = common->glm_flags;
  const uint32_t add_interactions = (glm_flags / kfGlmInteraction) & 1;
  const uint32_t hide_covar = (glm_flags / kfGlmHideCovar) & 1;
  const uint32_t include_intercept = (glm_flags / kfGlmIntercept) & 1;
  const uint32_t is_sometimes_firth = !(glm_flags & kfGlmNoFirth);
  const uint32_t is_always_firth = (glm_flags / kfGlmFirth) & 1;
  const uint32_t model_dominant = (glm_flags / kfGlmDominant) & 1;
  const uint32_t model_recessive = (glm_flags / kfGlmRecessive) & 1;
  const uint32_t model_hetonly = (glm_flags / kfGlmHetonly) & 1;
  const uint32_t model_hethom = (glm_flags / kfGlmHethom) & 1;
  const double max_corr = common->max_corr;
  const double vif_thresh = common->vif_thresh;
  const uint32_t domdev_third = model_hethom || (glm_flags & kfGlmGenotypic);
  const uint32_t domdev_third_p1 = domdev_third + 1;
  const uint32_t reported_pred_uidx_start = 1 - include_intercept;
  const uint32_t x_code = cip->xymt_codes[kChrOffsetX];
  const uint32_t y_code = cip->xymt_codes[kChrOffsetY];
  const uint32_t is_xchr_model_1 = common->is_xchr_model_1;
  const uintptr_t max_reported_test_ct = common->max_reported_test_ct;
  const uintptr_t local_covar_ct = common->local_covar_ct;
  const uint32_t max_extra_allele_ct = common->max_extra_allele_ct;
  // bugfix (20 Mar 2020): Also need to exclude dominant/recessive.
  const uint32_t beta_se_multiallelic_fused = (!domdev_third) && (!model_dominant) && (!model_recessive) && (!model_hetonly) && (!common->tests_flag) && (!add_interactions);
  uintptr_t max_sample_ct = MAXV(common->sample_ct, common->sample_ct_x);
  if (max_sample_ct < common->sample_ct_y) {
    max_sample_ct = common->sample_ct_y;
  }
  SetPgvThreadMhcNull(max_sample_ct, tidx, common->thread_mhc, &pgv);
  pgv.patch_01_ct = 0;
  pgv.patch_10_ct = 0;
  pgv.multidosage_sample_ct = 0;
  uint32_t variant_idx_offset = 0;
  uint32_t allele_ct = 2;
  uint32_t omitted_allele_idx = 0;
  uint32_t extra_regression_ct = 0;
  double main_dosage_sum = 0.0;
  double main_dosage_ssq = 0.0;
  uint32_t parity = 0;
  uint64_t new_err_info = 0;
  do {
    const uintptr_t cur_block_variant_ct = common->cur_block_variant_ct;
    uint32_t variant_bidx = (tidx * cur_block_variant_ct) / calc_thread_ct;
    const uint32_t variant_bidx_end = ((tidx + 1) * cur_block_variant_ct) / calc_thread_ct;
    uintptr_t variant_uidx_base;
    uintptr_t variant_include_bits;
    BitIter1Start(variant_include, common->read_variant_uidx_starts[tidx], &variant_uidx_base, &variant_include_bits);

    double* beta_se_iter = common->block_beta_se;
    uintptr_t allele_bidx = variant_bidx;
    if (max_extra_allele_ct) {
      allele_bidx = variant_bidx + CountExtraAlleles(variant_include, allele_idx_offsets, common->read_variant_uidx_starts[0], common->read_variant_uidx_starts[tidx], 0);
    }
    if (beta_se_multiallelic_fused) {
      beta_se_iter = &(beta_se_iter[2 * max_reported_test_ct * variant_bidx]);
    } else {
      beta_se_iter = &(beta_se_iter[2 * max_reported_test_ct * allele_bidx]);
    }

    LogisticAuxResult* block_aux_iter = &(ctx->block_aux[allele_bidx]);
    const float* local_covars_iter = nullptr;
    if (local_covar_ct) {
      // &(nullptr[0]) is okay in C++, but undefined in C
      local_covars_iter = &(ctx->local_covars_vcmaj_f[parity][variant_bidx * max_sample_ct * local_covar_ct]);
    }
    while (variant_bidx < variant_bidx_end) {
      const uint32_t variant_idx = variant_bidx + variant_idx_offset;
      const uint32_t chr_fo_idx = LastLeqU32(subset_chr_fo_vidx_start, 0, cip->chr_ct, variant_idx);
      // const uint32_t chr_fo_idx = LowerBoundNonemptyU32(&(subset_chr_fo_vidx_start[1]), cip->chr_ct, variant_idx + 1);
      const uint32_t chr_idx = cip->chr_file_order[chr_fo_idx];
      uint32_t cur_variant_bidx_end = subset_chr_fo_vidx_start[chr_fo_idx + 1] - variant_idx_offset;
      if (cur_variant_bidx_end > variant_bidx_end) {
        cur_variant_bidx_end = variant_bidx_end;
      }
      // "regular" = not all-female special case.
      const uint32_t is_haploid = IsSet(cip->haploid_mask, chr_idx);
      const uint32_t is_regular_x = is_haploid && (chr_idx == x_code);
      const uint32_t is_y = (chr_idx == y_code);
      const uint32_t is_nonx_haploid = is_haploid && (!is_regular_x);
      const uintptr_t* cur_sample_include;
      const uint32_t* cur_sample_include_cumulative_popcounts;
      const uintptr_t* cur_pheno_cc;
      const uintptr_t* cur_gcount_case_interleaved_vec;
      const float* cur_pheno;
      const RegressionNmPrecomp* nm_precomp;
      const float* cur_covars_cmaj;
      const uintptr_t* cur_parameter_subset;
      const uintptr_t* cur_joint_test_params;
      const CcResidualizeCtx* cur_cc_residualize;
      const LogisticStart* start_info;
      uint32_t cur_sample_ct;
      uint32_t cur_covar_ct;
      uint32_t cur_constraint_ct;
      uint32_t cur_is_always_firth;
      if (is_y && common->sample_include_y) {
        cur_sample_include = common->sample_include_y;
        cur_sample_include_cumulative_popcounts = common->sample_include_y_cumulative_popcounts;
        cur_pheno_cc = ctx->pheno_y_cc;
        cur_gcount_case_interleaved_vec = ctx->gcount_case_interleaved_vec_y;
        cur_pheno = ctx->pheno_y_f;
        nm_precomp = common->nm_precomp_y;
        cur_covars_cmaj = ctx->covars_cmaj_y_f;
        cur_parameter_subset = common->parameter_subset_y;
        cur_joint_test_params = common->joint_test_params_y;
        cur_cc_residualize = ctx->cc_residualize_y;
        start_info = &(ctx->start_y);
        cur_sample_ct = common->sample_ct_y;
        cur_covar_ct = common->covar_ct_y;
        cur_constraint_ct = common->constraint_ct_y;
        cur_is_always_firth = is_always_firth || ctx->separation_found_y;
      } else if (is_regular_x && common->sample_include_x) {
        cur_sample_include = common->sample_include_x;
        cur_sample_include_cumulative_popcounts = common->sample_include_x_cumulative_popcounts;
        cur_pheno_cc = ctx->pheno_x_cc;
        cur_gcount_case_interleaved_vec = ctx->gcount_case_interleaved_vec_x;
        cur_pheno = ctx->pheno_x_f;
        nm_precomp = common->nm_precomp_x;
        cur_covars_cmaj = ctx->covars_cmaj_x_f;
        cur_parameter_subset = common->parameter_subset_x;
        cur_joint_test_params = common->joint_test_params_x;
        cur_cc_residualize = ctx->cc_residualize_x;
        start_info = &(ctx->start_x);
        cur_sample_ct = common->sample_ct_x;
        cur_covar_ct = common->covar_ct_x;
        cur_constraint_ct = common->constraint_ct_x;
        cur_is_always_firth = is_always_firth || ctx->separation_found_x;
      } else {
        cur_sample_include = common->sample_include;
        cur_sample_include_cumulative_popcounts = common->sample_include_cumulative_popcounts;
        cur_pheno_cc = ctx->pheno_cc;
        cur_gcount_case_interleaved_vec = ctx->gcount_case_interleaved_vec;
        cur_pheno = ctx->pheno_f;
        nm_precomp = common->nm_precomp;
        cur_covars_cmaj = ctx->covars_cmaj_f;
        cur_parameter_subset = common->parameter_subset;
        cur_joint_test_params = common->joint_test_params;
        cur_cc_residualize = ctx->cc_residualize;
        start_info = &(ctx->start);
        cur_sample_ct = common->sample_ct;
        cur_covar_ct = common->covar_ct;
        cur_constraint_ct = common->constraint_ct;
        cur_is_always_firth = is_always_firth || ctx->separation_found;
      }
      const uint32_t sample_ctl = BitCtToWordCt(cur_sample_ct);
      const uint32_t sample_ctav = RoundUpPow2(cur_sample_ct, kFloatPerFVec);
      const uint32_t cur_case_ct = PopcountWords(cur_pheno_cc, sample_ctl);
      const uint32_t cur_biallelic_predictor_ct_base = 2 + domdev_third + cur_covar_ct * (1 + add_interactions * domdev_third_p1);
      uint32_t cur_biallelic_predictor_ct = cur_biallelic_predictor_ct_base;
      uint32_t literal_covar_ct = cur_covar_ct;
      if (cur_parameter_subset) {
        cur_biallelic_predictor_ct = PopcountWords(cur_parameter_subset, BitCtToWordCt(cur_biallelic_predictor_ct_base));
        literal_covar_ct = PopcountBitRange(cur_parameter_subset, 2 + domdev_third, 2 + domdev_third + cur_covar_ct);
      }
      const uint32_t max_predictor_ct = cur_biallelic_predictor_ct + max_extra_allele_ct;
      const uint32_t max_predictor_ctav = RoundUpPow2(max_predictor_ct, kFloatPerFVec);
      uint32_t reported_pred_uidx_biallelic_end;
      if (hide_covar) {
        if (!cur_parameter_subset) {
          reported_pred_uidx_biallelic_end = 2 + domdev_third;
        } else {
          reported_pred_uidx_biallelic_end = 1 + IsSet(cur_parameter_subset, 1) + domdev_third;
        }
      } else {
        reported_pred_uidx_biallelic_end = cur_biallelic_predictor_ct;
      }
      // nm_predictors_pmaj_buf may require up to two extra columns omitted
      // from the main regression.
      // 1. In the multiallelic dominant/recessive/hetonly/hethom cases, the
      //    original genotype column does not appear in the regression, and
      //    we'd rather not reconstruct it from genovec, etc. when we need to
      //    swap it out for another allele, so we keep the original genotype in
      //    an extra column.
      //    To reduce code bloat, we now handle the biallelic cases in the same
      //    way; this is one of the more peripheral code paths so adding more
      //    complexity to speed it up is less justifiable.
      // 2. If --parameters excludes the main (possibly
      //    dominant/recessive/hetonly) genotype column but does care about an
      //    interaction, we want a copy of what the main genotype column's
      //    contents would have been to refer to.
      const uint32_t main_omitted = cur_parameter_subset && (!IsSet(cur_parameter_subset, 1));
      const uint32_t main_mutated = model_dominant || model_recessive || model_hetonly || model_hethom;
      unsigned char* workspace_iter = workspace_buf;
      uintptr_t* sample_nm = S_CAST(uintptr_t*, arena_alloc_raw_rd(sample_ctl * sizeof(intptr_t), &workspace_iter));
      uintptr_t* pheno_cc_nm = S_CAST(uintptr_t*, arena_alloc_raw_rd(sample_ctl * sizeof(intptr_t), &workspace_iter));
      uintptr_t* tmp_nm = S_CAST(uintptr_t*, arena_alloc_raw_rd(sample_ctl * sizeof(intptr_t), &workspace_iter));
      float* nm_pheno_buf = S_CAST(float*, arena_alloc_raw_rd(sample_ctav * sizeof(float), &workspace_iter));
      float* nm_predictors_pmaj_buf = S_CAST(float*, arena_alloc_raw_rd((max_predictor_ct + main_mutated + main_omitted) * sample_ctav * sizeof(float), &workspace_iter));
      float* coef_return = S_CAST(float*, arena_alloc_raw_rd(max_predictor_ctav * sizeof(float), &workspace_iter));
      float* hh_return = S_CAST(float*, arena_alloc_raw_rd(max_predictor_ct * max_predictor_ctav * sizeof(float), &workspace_iter));
      float* pp_buf = S_CAST(float*, arena_alloc_raw_rd(sample_ctav * sizeof(float), &workspace_iter));
      float* sample_variance_buf = S_CAST(float*, arena_alloc_raw_rd(sample_ctav * sizeof(float), &workspace_iter));
      float* gradient_buf = S_CAST(float*, arena_alloc_raw_rd(max_predictor_ctav * sizeof(float), &workspace_iter));
      float* dcoef_buf = S_CAST(float*, arena_alloc_raw_rd(max_predictor_ctav * sizeof(float), &workspace_iter));
      float* cholesky_decomp_return = S_CAST(float*, arena_alloc_raw_rd(max_predictor_ct * max_predictor_ctav * sizeof(float), &workspace_iter));

      double* semicomputed_biallelic_xtx = S_CAST(double*, arena_alloc_raw_rd(cur_biallelic_predictor_ct * cur_biallelic_predictor_ct * sizeof(double), &workspace_iter));
      // currently overallocates
      double* semicomputed_biallelic_corr_matrix = S_CAST(double*, arena_alloc_raw_rd((cur_biallelic_predictor_ct - 1) * (cur_biallelic_predictor_ct - 1) * sizeof(double), &workspace_iter));
      double* semicomputed_biallelic_inv_corr_sqrts = S_CAST(double*, arena_alloc_raw_rd(cur_biallelic_predictor_ct * sizeof(double), &workspace_iter));

      MatrixInvertBuf1* inv_1d_buf = S_CAST(MatrixInvertBuf1*, arena_alloc_raw_rd(max_predictor_ct * kMatrixInvertBuf1CheckedAlloc, &workspace_iter));
      const uintptr_t dbl_2d_byte_ct = RoundUpPow2(max_predictor_ct * MAXV(max_predictor_ct, 7) * sizeof(double), kCacheline);
      double* dbl_2d_buf = S_CAST(double*, arena_alloc_raw(dbl_2d_byte_ct, &workspace_iter));
      double* a1_dosages = S_CAST(double*, arena_alloc_raw_rd((max_extra_allele_ct + 2) * sizeof(double) * 2, &workspace_iter));
      double* a1_case_dosages = &(a1_dosages[max_extra_allele_ct + 2]);
      uint64_t* machr2_dosage_sums = S_CAST(uint64_t*, arena_alloc_raw_rd((max_extra_allele_ct + 2) * sizeof(uint64_t) * 2, &workspace_iter));
      uint64_t* machr2_dosage_ssqs = &(machr2_dosage_sums[max_extra_allele_ct + 2]);
      uint32_t* case_one_cts = nullptr;
      uint32_t* case_two_cts = nullptr;
      if (cur_gcount_case_interleaved_vec && max_extra_allele_ct) {
        case_one_cts = S_CAST(uint32_t*, arena_alloc_raw_rd((max_extra_allele_ct + 2) * sizeof(int32_t) * 2, &workspace_iter));
        case_two_cts = &(case_one_cts[max_extra_allele_ct + 2]);
      }
      float* predictor_dotprod_buf = S_CAST(float*, arena_alloc_raw_rd(max_predictor_ct * max_predictor_ct * sizeof(float), &workspace_iter));
      const uintptr_t other_2d_byte_ct = RoundUpPow2(max_predictor_ct * MAXV(max_predictor_ct, 3) * sizeof(double), kCacheline);
      double* inverse_corr_buf = S_CAST(double*, arena_alloc_raw(other_2d_byte_ct, &workspace_iter));

      // these could use the same memory, but not a big deal, use the less
      // bug-prone approach for now
      // Firth-only
      float* hdiag_buf = nullptr;
      float* score_buf = nullptr;
      float* hh0_buf = nullptr;
      float* tmpnxk_buf = nullptr;
      if (is_sometimes_firth) {
        hdiag_buf = S_CAST(float*, arena_alloc_raw_rd(sample_ctav * sizeof(float), &workspace_iter));
        score_buf = S_CAST(float*, arena_alloc_raw_rd(sample_ctav * sizeof(float), &workspace_iter));
        hh0_buf = S_CAST(float*, arena_alloc_raw_rd(max_predictor_ct * max_predictor_ctav * sizeof(float), &workspace_iter));
        tmpnxk_buf = S_CAST(float*, arena_alloc_raw_rd(max_predictor_ct * sample_ctav * sizeof(float), &workspace_iter));
      }
      float* mean_centered_pmaj_buf = nullptr;
      float* sample_offsets_buf = nullptr;
      if (cur_cc_residualize) {
        mean_centered_pmaj_buf = S_CAST(float*, arena_alloc_raw_rd(sample_ctav * sizeof(float) * (domdev_third_p1 + max_extra_allele_ct), &workspace_iter));
        sample_offsets_buf = S_CAST(float*, arena_alloc_raw_rd(sample_ctav * sizeof(float), &workspace_iter));
      }

      // joint test only
      float* tmphxs_buf = nullptr;
      float* h_transpose_buf = nullptr;
      float* inner_buf = nullptr;
      float* outer_buf = nullptr;
      float* cur_constraints_con_major = nullptr;
      if (cur_constraint_ct) {
        tmphxs_buf = S_CAST(float*, arena_alloc_raw_rd(cur_constraint_ct * max_predictor_ctav * sizeof(float), &workspace_iter));
        h_transpose_buf = S_CAST(float*, arena_alloc_raw_rd(cur_constraint_ct * max_predictor_ctav * sizeof(float), &workspace_iter));
        inner_buf = S_CAST(float*, arena_alloc_raw_rd(cur_constraint_ct * cur_constraint_ct * sizeof(float), &workspace_iter));
        outer_buf = S_CAST(float*, arena_alloc_raw_rd(cur_constraint_ct * sizeof(float), &workspace_iter));
        // bugfix (27 Jan 2019): forgot sizeof(float) here
        cur_constraints_con_major = S_CAST(float*, arena_alloc_raw_rd(cur_constraint_ct * max_predictor_ct * sizeof(float), &workspace_iter));
        ZeroFArr(cur_constraint_ct * max_predictor_ct, cur_constraints_con_major);
        const uint32_t first_joint_test_idx = AdvTo1Bit(cur_joint_test_params, 0);
        cur_constraints_con_major[first_joint_test_idx] = 1.0;
        // Rest of this matrix must be updated later, since cur_predictor_ct
        // changes at multiallelic variants.
      }
      assert(S_CAST(uintptr_t, workspace_iter - workspace_buf) == GetLogisticWorkspaceSizeF(cur_sample_ct, cur_biallelic_predictor_ct, domdev_third_p1, max_extra_allele_ct, cur_constraint_ct, main_mutated + main_omitted, cur_gcount_case_interleaved_vec != nullptr, is_sometimes_firth, cur_cc_residualize != nullptr));
      // Fast path for categorical covariates and mutually exclusive indicator
      // groups (no local covariates); see GlmLogisticThreadD().
      const CatCovarLayout* cat_layout;
      if (is_y && common->sample_include_y) {
        cat_layout = &(ctx->cat_layout_y);
      } else if (is_regular_x && common->sample_include_x) {
        cat_layout = &(ctx->cat_layout_x);
      } else {
        cat_layout = &(ctx->cat_layout);
      }
      uint32_t cat_ok = ctx->cat_enabled && cat_layout->family_ct && (!local_covar_ct);
      double* cat_scratch = nullptr;
      CatSet cat_set;
      if (cat_ok) {
        assert(cat_layout->sample_ct == cur_sample_ct);
        const uint32_t kept_dummy_ct = CatKeptDummyCt(cat_layout, cur_parameter_subset, domdev_third);
        const uintptr_t cat_scratch_dbl_ct = CatScratchDoubleCt(cat_layout, max_predictor_ct, kept_dummy_ct, cur_sample_ct);
        cat_scratch = S_CAST(double*, arena_alloc_raw_rd(cat_scratch_dbl_ct * sizeof(double), &workspace_iter));
        uint32_t* cat_u32_buf = S_CAST(uint32_t*, arena_alloc_raw_rd(CatU32Ct(cat_layout, cur_sample_ct) * sizeof(int32_t), &workspace_iter));
        CatSetInit(cat_layout, cur_parameter_subset, 2 + domdev_third, 2 + domdev_third - main_omitted, 1, CatSetDoubles(cat_layout, cat_scratch, cat_scratch_dbl_ct), cat_u32_buf, &cat_set);
        cat_ok = (cat_set.family_ct != 0);
      }
      const double cur_sample_ct_recip = 1.0 / u31tod(cur_sample_ct);
      const double cur_sample_ct_m1_recip = 1.0 / u31tod(cur_sample_ct - 1);
      const double* corr_inv = nullptr;
      if (nm_precomp) {
        memcpy(semicomputed_biallelic_xtx, nm_precomp->xtx_image, cur_biallelic_predictor_ct * cur_biallelic_predictor_ct * sizeof(double));
        corr_inv = nm_precomp->corr_inv;
        const uintptr_t nongeno_pred_ct = cur_biallelic_predictor_ct - domdev_third - 2;
        const uintptr_t nonintercept_biallelic_pred_ct = cur_biallelic_predictor_ct - 1;
        memcpy(semicomputed_biallelic_corr_matrix, nm_precomp->corr_image, nonintercept_biallelic_pred_ct * nonintercept_biallelic_pred_ct * sizeof(double));
        memcpy(&(semicomputed_biallelic_inv_corr_sqrts[domdev_third_p1]), nm_precomp->corr_inv_sqrts, nongeno_pred_ct * sizeof(double));
      }
      PgrSampleSubsetIndex pssi;
      PgrSetSampleSubsetIndex(cur_sample_include_cumulative_popcounts, pgrp, &pssi);
      // when this is set, the last fully-processed variant had no missing
      // genotypes, and if the current variant also has no missing genotypes we
      // may be able to skip reinitialization of most of
      // nm_predictors_pmaj_buf.
      // (todo: do we want to track prev_biallelic_nm?)
      uint32_t prev_nm = 0;

      STD_ARRAY_DECL(uint32_t, 4, genocounts);
      for (; variant_bidx != cur_variant_bidx_end; ++variant_bidx) {
        const uintptr_t variant_uidx = BitIter1(variant_include, &variant_uidx_base, &variant_include_bits);
        if (allele_idx_offsets) {
          allele_ct = allele_idx_offsets[variant_uidx + 1] - allele_idx_offsets[variant_uidx];
          if (!beta_se_multiallelic_fused) {
            extra_regression_ct = allele_ct - 2;
          }
        }
        const uint32_t allele_ct_m2 = allele_ct - 2;
        const uint32_t expected_predictor_ct = cur_biallelic_predictor_ct + allele_ct_m2;
        PglErr reterr;
        if (!allele_ct_m2) {
          reterr = PgrGetD(cur_sample_include, pssi, cur_sample_ct, variant_uidx, pgrp, pgv.genovec, pgv.dosage_present, pgv.dosage_main, &(pgv.dosage_ct));
        } else {
          reterr = PgrGetMD(cur_sample_include, pssi, cur_sample_ct, variant_uidx, pgrp, &pgv);
        }
        if (unlikely(reterr)) {
          new_err_info = (S_CAST(uint64_t, variant_uidx) << 32) | S_CAST(uint32_t, reterr);
          goto GlmLogisticThreadF_err;
        }
        ZeroTrailingNyps(cur_sample_ct, pgv.genovec);
        GenoarrCountFreqsUnsafe(pgv.genovec, cur_sample_ct, genocounts);
        uint32_t missing_ct = genocounts[3];
        if (!missing_ct) {
          SetAllBits(cur_sample_ct, sample_nm);
        } else {
          GenoarrToNonmissing(pgv.genovec, cur_sample_ct, sample_nm);
          if (pgv.dosage_ct) {
            BitvecOr(pgv.dosage_present, sample_ctl, sample_nm);
            missing_ct = cur_sample_ct - PopcountWords(sample_nm, sample_ctl);
          }
        }
        if (omitted_alleles) {
          omitted_allele_idx = omitted_alleles[variant_uidx];
        }
        // Once sizeof(AlleleCode) > 1, we probably want to allocate this from
        // g_bigstack instead of the thread stack.
        uintptr_t const_alleles[DivUp(kPglMaxAlleleCt, kBitsPerWord)];
        const uint32_t allele_ctl = DivUp(allele_ct, kBitsPerWord);
        ZeroWArr(allele_ctl, const_alleles);
        const uint32_t nm_sample_ct = cur_sample_ct - missing_ct;
        const uint32_t nm_sample_ctl = BitCtToWordCt(nm_sample_ct);
        const uint32_t nm_sample_ctav = RoundUpPow2(nm_sample_ct, kFloatPerFVec);
        const uint32_t nm_sample_ct_rem = nm_sample_ctav - nm_sample_ct;
        // first predictor column: intercept
        // bugfix (22 Sep 2026): when prev_nm is set but this variant has
        // missing calls, the column is shorter, and its trailing elements
        // (which must be zero) still hold 1s from the previous variant.
        if (!prev_nm) {
          FillFVec(nm_sample_ct, S_CAST(float, 1.0), nm_predictors_pmaj_buf);
        } else if (missing_ct) {
          ZeroFArr(nm_sample_ct_rem, &(nm_predictors_pmaj_buf[nm_sample_ct]));
        }
        // second predictor column: genotype
        float* genotype_vals = &(nm_predictors_pmaj_buf[nm_sample_ctav]);
        if (main_mutated || main_omitted) {
          // bugfix (9 Oct 2024)
          ZeroFArr(nm_sample_ct_rem, &(genotype_vals[nm_sample_ct]));
          genotype_vals = &(nm_predictors_pmaj_buf[expected_predictor_ct * nm_sample_ctav]);
        }
        CopyBitarrSubset(cur_pheno_cc, sample_nm, nm_sample_ct, pheno_cc_nm);
        const uint32_t nm_case_ct = PopcountWords(pheno_cc_nm, nm_sample_ctl);
        float* multi_start = nullptr;
        if (!allele_ct_m2) {
          if (omitted_allele_idx) {
            GenovecInvertUnsafe(cur_sample_ct, pgv.genovec);
            // ZeroTrailingNyps(cur_sample_ct, pgv.genovec);
            if (pgv.dosage_ct) {
              BiallelicDosage16Invert(pgv.dosage_ct, pgv.dosage_main);
            }
            const uint32_t uii = genocounts[0];
            genocounts[0] = genocounts[2];
            genocounts[2] = uii;
          }
          uint64_t dosage_sum = (genocounts[1] + 2 * genocounts[2]) * 0x4000LLU;
          uint64_t dosage_ssq = (genocounts[1] + 4LLU * genocounts[2]) * 0x10000000LLU;
          if (!missing_ct) {
            GenoarrLookup16x4bx2(pgv.genovec, kSmallFloatPairs, nm_sample_ct, genotype_vals);
            if (pgv.dosage_ct) {
              uintptr_t sample_idx_base = 0;
              uintptr_t dosage_present_bits = pgv.dosage_present[0];
              for (uint32_t dosage_idx = 0; dosage_idx != pgv.dosage_ct; ++dosage_idx) {
                const uintptr_t sample_idx = BitIter1(pgv.dosage_present, &sample_idx_base, &dosage_present_bits);
                const uint32_t dosage_val = pgv.dosage_main[dosage_idx];
                // 32768 -> 2, 16384 -> 1, 0 -> 0
                genotype_vals[sample_idx] = kRecipDosageMidf * u31tof(dosage_val);
                dosage_sum += dosage_val;
                dosage_ssq += dosage_val * dosage_val;
                const uintptr_t cur_geno = GetNyparrEntry(pgv.genovec, sample_idx);
                if (cur_geno && (cur_geno != 3)) {
                  const uintptr_t prev_val = cur_geno * kDosageMid;
                  dosage_sum -= prev_val;
                  dosage_ssq -= prev_val * prev_val;
                }
              }
            }
          } else {
            if (!pgv.dosage_ct) {
              GenoarrToFloatsRemoveMissing(pgv.genovec, kSmallFloats, cur_sample_ct, genotype_vals);
            } else {
              uintptr_t sample_midx_base = 0;
              uintptr_t sample_nm_bits = sample_nm[0];
              uint32_t dosage_idx = 0;
              for (uint32_t sample_idx = 0; sample_idx != nm_sample_ct; ++sample_idx) {
                const uintptr_t sample_midx = BitIter1(sample_nm, &sample_midx_base, &sample_nm_bits);
                const uintptr_t cur_geno = GetNyparrEntry(pgv.genovec, sample_midx);
                float cur_val;
                if (IsSet(pgv.dosage_present, sample_midx)) {
                  const uint32_t dosage_val = pgv.dosage_main[dosage_idx++];
                  cur_val = kRecipDosageMidf * u31tof(dosage_val);
                  dosage_sum += dosage_val;
                  dosage_ssq += dosage_val * dosage_val;
                  if (cur_geno && (cur_geno != 3)) {
                    const uintptr_t prev_val = cur_geno * kDosageMid;
                    dosage_sum -= prev_val;
                    dosage_ssq -= prev_val * prev_val;
                  }
                } else {
                  // cur_geno != 3 guaranteed
                  cur_val = kSmallFloats[cur_geno];
                }
                genotype_vals[sample_idx] = cur_val;
              }
            }
          }
          // Check for constant genotype column.
          // (Technically, we should recheck later in the chrX no-sex-covariate
          // --xchr-model 1 corner case.)
          if (!pgv.dosage_ct) {
            if ((genocounts[0] == nm_sample_ct) || (genocounts[1] == nm_sample_ct) || (genocounts[2] == nm_sample_ct)) {
              // bugfix (28 Mar 2020): didn't set the bit that actually
              // mattered last week...
              const_alleles[0] = 3;
            }
          } else if (pgv.dosage_ct == nm_sample_ct) {
            if (DosageIsConstant(dosage_sum, dosage_ssq, nm_sample_ct)) {
              const_alleles[0] = 3;
            }
          }
          machr2_dosage_sums[1 - omitted_allele_idx] = dosage_sum;
          machr2_dosage_ssqs[1 - omitted_allele_idx] = dosage_ssq;
          machr2_dosage_sums[omitted_allele_idx] = kDosageMax * S_CAST(uint64_t, nm_sample_ct) - dosage_sum;
          machr2_dosage_ssqs[omitted_allele_idx] = kDosageMax * (kDosageMax * S_CAST(uint64_t, nm_sample_ct) - 2 * dosage_sum) + dosage_ssq;
          if (cur_gcount_case_interleaved_vec) {
            // gcountcc
            STD_ARRAY_REF(uint32_t, 6) cur_geno_hardcall_cts = block_aux_iter->geno_hardcall_cts;
            GenoarrCountSubsetFreqs(pgv.genovec, cur_gcount_case_interleaved_vec, cur_sample_ct, cur_case_ct, R_CAST(STD_ARRAY_REF(uint32_t, 4), cur_geno_hardcall_cts));
            for (uint32_t geno_hardcall_idx = 0; geno_hardcall_idx != 3; ++geno_hardcall_idx) {
              cur_geno_hardcall_cts[3 + geno_hardcall_idx] = genocounts[geno_hardcall_idx] - cur_geno_hardcall_cts[geno_hardcall_idx];
            }
          }
        } else if (pgv.dosage_ct) {
          // multiallelic, with dosages: same column layout as the hardcall
          // case below (see the geno_col computation further down)
          multi_start = &(nm_predictors_pmaj_buf[(expected_predictor_ct - allele_ct_m2) * nm_sample_ctav]);
          float* allele_cols[kPglMaxAlleleCt];
          for (uint32_t allele_idx = 0; allele_idx != allele_ct; ++allele_idx) {
            if (allele_idx == omitted_allele_idx) {
              allele_cols[allele_idx] = nullptr;
            } else if (allele_idx > (!omitted_allele_idx)) {
              allele_cols[allele_idx] = &(nm_predictors_pmaj_buf[(expected_predictor_ct - (allele_ct - allele_idx) + (allele_idx < omitted_allele_idx)) * nm_sample_ctav]);
            } else {
              allele_cols[allele_idx] = genotype_vals;
            }
          }
          uint32_t* hc_cts = cur_gcount_case_interleaved_vec? md_hc_cts : nullptr;
          if (unlikely(GlmFillMultiallelicDosageColsF(&pgv, sample_nm, cur_pheno_cc, cur_sample_ct, nm_sample_ct, allele_ct, nm_sample_ctav, allele_cols, machr2_dosage_sums, machr2_dosage_ssqs, const_alleles, hc_cts, md_u, md_d))) {
            new_err_info = (S_CAST(uint64_t, variant_uidx) << 32) | S_CAST(uint32_t, kPglRetMalformedInput);
            goto GlmLogisticThreadF_err;
          }
          if (hc_cts) {
            uint32_t nonomitted_allele_idx = 0;
            for (uint32_t allele_idx = 0; allele_idx != allele_ct; ++allele_idx) {
              if (allele_idx == omitted_allele_idx) {
                continue;
              }
              memcpy(&(block_aux_iter[nonomitted_allele_idx].geno_hardcall_cts[0]), &(hc_cts[6 * allele_idx]), 6 * sizeof(int32_t));
              ++nonomitted_allele_idx;
            }
          }
        } else {
          // multiallelic, hardcalls only.
          // Update (18 Mar 2020): If some but not all alleles have constant
          // dosages, we remove just those alleles from the regressions;
          // trim-alts is not necessary to see what's going on with the other
          // alleles.  To reduce parsing complexity, the number of output lines
          // is not affected by this; the ones corresponding to the constant
          // alleles have NA values.

          multi_start = &(nm_predictors_pmaj_buf[(expected_predictor_ct - allele_ct_m2) * nm_sample_ctav]);
          ZeroU64Arr(allele_ct, machr2_dosage_sums);
          ZeroU64Arr(allele_ct, machr2_dosage_ssqs);
          // hardcall one/two counts for now; converted to dosage sums below
          // Use sums as ones[] and ssqs as twos[] for rarealts; transform to
          // actual sums/ssqs later.
          machr2_dosage_sums[0] = genocounts[1];
          machr2_dosage_ssqs[0] = genocounts[0];
          if (omitted_allele_idx) {
            // Main genotype column starts as REF.
            if (!missing_ct) {
              GenoarrLookup16x4bx2(pgv.genovec, kSmallInvFloatPairs, nm_sample_ct, genotype_vals);
            } else {
              GenoarrToFloatsRemoveMissing(pgv.genovec, kSmallInvFloats, cur_sample_ct, genotype_vals);
            }
          }
          uint32_t rare_allele_ct = allele_ct_m2;
          float* alt1_start = nullptr;
          float* rarealt_start = multi_start;
          if (omitted_allele_idx != 1) {
            if (omitted_allele_idx) {
              alt1_start = multi_start;
              ZeroFArr(nm_sample_ct_rem, &(alt1_start[nm_sample_ct]));
              rarealt_start = &(rarealt_start[nm_sample_ctav]);
              --rare_allele_ct;
            } else {
              alt1_start = genotype_vals;
            }
            if (!missing_ct) {
              GenoarrLookup16x4bx2(pgv.genovec, kSmallFloatPairs, nm_sample_ct, alt1_start);
            } else {
              GenoarrToFloatsRemoveMissing(pgv.genovec, kSmallFloats, cur_sample_ct, alt1_start);
            }
          }
          ZeroFArr(rare_allele_ct * nm_sample_ctav, rarealt_start);
          if (pgv.patch_01_ct) {
            const uintptr_t* patch_set_nm = pgv.patch_01_set;
            if (missing_ct) {
              CopyBitarrSubset(pgv.patch_01_set, sample_nm, nm_sample_ct, tmp_nm);
              patch_set_nm = tmp_nm;
            }
            uintptr_t sample_idx_base = 0;
            uintptr_t cur_bits = patch_set_nm[0];
            if (!omitted_allele_idx) {
              for (uint32_t uii = 0; uii != pgv.patch_01_ct; ++uii) {
                const uintptr_t sample_idx = BitIter1(patch_set_nm, &sample_idx_base, &cur_bits);
                const uint32_t allele_code = pgv.patch_01_vals[uii];
                rarealt_start[(allele_code - 2) * nm_sample_ctav + sample_idx] = 1.0;
                alt1_start[sample_idx] = 0.0;
                machr2_dosage_sums[allele_code] += 1;
              }
            } else if (omitted_allele_idx == 1) {
              for (uint32_t uii = 0; uii != pgv.patch_01_ct; ++uii) {
                const uintptr_t sample_idx = BitIter1(patch_set_nm, &sample_idx_base, &cur_bits);
                const uint32_t allele_code = pgv.patch_01_vals[uii];
                rarealt_start[(allele_code - 2) * nm_sample_ctav + sample_idx] = 1.0;
                machr2_dosage_sums[allele_code] += 1;
              }
            } else {
              for (uint32_t uii = 0; uii != pgv.patch_01_ct; ++uii) {
                const uintptr_t sample_idx = BitIter1(patch_set_nm, &sample_idx_base, &cur_bits);
                alt1_start[sample_idx] = 0.0;
                const uint32_t allele_code = pgv.patch_01_vals[uii];
                machr2_dosage_sums[allele_code] += 1;
                if (allele_code == omitted_allele_idx) {
                  continue;
                }
                const uint32_t cur_col = allele_code - 2 - (allele_code > omitted_allele_idx);
                rarealt_start[cur_col * nm_sample_ctav + sample_idx] = 1.0;
              }
            }
          }
          uintptr_t alt1_het_ct = genocounts[1] - pgv.patch_01_ct;
          if (pgv.patch_10_ct) {
            const uintptr_t* patch_set_nm = pgv.patch_10_set;
            if (missing_ct) {
              CopyBitarrSubset(pgv.patch_10_set, sample_nm, nm_sample_ct, tmp_nm);
              patch_set_nm = tmp_nm;
            }
            uintptr_t sample_idx_base = 0;
            uintptr_t cur_bits = patch_set_nm[0];
            if (!omitted_allele_idx) {
              for (uint32_t uii = 0; uii != pgv.patch_10_ct; ++uii) {
                const uintptr_t sample_idx = BitIter1(patch_set_nm, &sample_idx_base, &cur_bits);
                const AlleleCode ac0 = pgv.patch_10_vals[2 * uii];
                const AlleleCode ac1 = pgv.patch_10_vals[2 * uii + 1];
                if (ac0 == ac1) {
                  rarealt_start[(ac0 - 2) * nm_sample_ctav + sample_idx] = 2.0;
                  alt1_start[sample_idx] = 0.0;
                  machr2_dosage_ssqs[ac0] += 1;
                } else {
                  rarealt_start[(ac1 - 2) * nm_sample_ctav + sample_idx] = 1.0;
                  machr2_dosage_sums[ac1] += 1;
                  if (ac0 == 1) {
                    ++alt1_het_ct;
                    alt1_start[sample_idx] = 1.0;
                  } else {
                    rarealt_start[(ac0 - 2) * nm_sample_ctav + sample_idx] += S_CAST(float, 1.0);
                    alt1_start[sample_idx] = 0.0;
                    machr2_dosage_sums[ac0] += 1;
                  }
                }
              }
            } else if (omitted_allele_idx == 1) {
              for (uint32_t uii = 0; uii != pgv.patch_10_ct; ++uii) {
                const uintptr_t sample_idx = BitIter1(patch_set_nm, &sample_idx_base, &cur_bits);
                const AlleleCode ac0 = pgv.patch_10_vals[2 * uii];
                const AlleleCode ac1 = pgv.patch_10_vals[2 * uii + 1];
                if (ac0 == ac1) {
                  rarealt_start[(ac0 - 2) * nm_sample_ctav + sample_idx] = 2.0;
                  machr2_dosage_ssqs[ac0] += 1;
                } else {
                  rarealt_start[(ac1 - 2) * nm_sample_ctav + sample_idx] = 1.0;
                  machr2_dosage_sums[ac1] += 1;
                  if (ac0 == 1) {
                    ++alt1_het_ct;
                  } else {
                    rarealt_start[(ac0 - 2) * nm_sample_ctav + sample_idx] += S_CAST(float, 1.0);
                    machr2_dosage_sums[ac0] += 1;
                  }
                }
              }
            } else {
              for (uint32_t uii = 0; uii != pgv.patch_10_ct; ++uii) {
                const uintptr_t sample_idx = BitIter1(patch_set_nm, &sample_idx_base, &cur_bits);
                const uint32_t ac0 = pgv.patch_10_vals[2 * uii];
                const uint32_t ac1 = pgv.patch_10_vals[2 * uii + 1];
                if (ac0 == ac1) {
                  machr2_dosage_ssqs[ac0] += 1;
                  alt1_start[sample_idx] = 0.0;
                  if (ac0 != omitted_allele_idx) {
                    const uint32_t ac0_col = ac0 - 2 - (ac0 > omitted_allele_idx);
                    rarealt_start[ac0_col * nm_sample_ctav + sample_idx] = 2.0;
                  }
                } else {
                  machr2_dosage_sums[ac1] += 1;
                  if (ac1 != omitted_allele_idx) {
                    const uint32_t ac1_col = ac1 - 2 - (ac1 > omitted_allele_idx);
                    rarealt_start[ac1_col * nm_sample_ctav + sample_idx] = 1.0;
                  }
                  if (ac0 == 1) {
                    ++alt1_het_ct;
                    alt1_start[sample_idx] = 1.0;
                  } else {
                    machr2_dosage_sums[ac0] += 1;
                    alt1_start[sample_idx] = 0.0;
                    if (ac0 != omitted_allele_idx) {
                      const uint32_t ac0_col = ac0 - 2 - (ac0 > omitted_allele_idx);
                      rarealt_start[ac0_col * nm_sample_ctav + sample_idx] += S_CAST(float, 1.0);
                    }
                  }
                }
              }
            }
          }
          machr2_dosage_sums[1] = alt1_het_ct;
          machr2_dosage_ssqs[1] = genocounts[2] - pgv.patch_10_ct;
          if (cur_gcount_case_interleaved_vec) {
            // gcountcc.  Need case-specific one_cts and two_cts for each
            // allele.
            STD_ARRAY_DECL(uint32_t, 4, case_hardcall_cts);
            GenoarrCountSubsetFreqs(pgv.genovec, cur_gcount_case_interleaved_vec, cur_sample_ct, cur_case_ct, case_hardcall_cts);
            ZeroU32Arr(allele_ct, case_one_cts);
            ZeroU32Arr(allele_ct, case_two_cts);
            uint32_t case_alt1_het_ct = case_hardcall_cts[1];
            case_one_cts[0] = case_alt1_het_ct;
            case_two_cts[0] = case_hardcall_cts[0];
            if (pgv.patch_01_ct) {
              uintptr_t sample_widx = 0;
              uintptr_t cur_bits = pgv.patch_01_set[0];
              for (uint32_t uii = 0; uii != pgv.patch_01_ct; ++uii) {
                const uintptr_t lowbit = BitIter1y(pgv.patch_01_set, &sample_widx, &cur_bits);
                if (cur_pheno_cc[sample_widx] & lowbit) {
                  const uint32_t allele_code = pgv.patch_01_vals[uii];
                  case_one_cts[allele_code] += 1;
                }
              }
              for (uint32_t allele_idx = 2; allele_idx != allele_ct; ++allele_idx) {
                case_alt1_het_ct -= case_one_cts[allele_idx];
              }
            }
            uint32_t case_alt1_hom_ct = case_hardcall_cts[2];
            if (pgv.patch_10_ct) {
              uintptr_t sample_widx = 0;
              uintptr_t cur_bits = pgv.patch_10_set[0];
              for (uint32_t uii = 0; uii != pgv.patch_10_ct; ++uii) {
                const uintptr_t lowbit = BitIter1y(pgv.patch_10_set, &sample_widx, &cur_bits);
                if (cur_pheno_cc[sample_widx] & lowbit) {
                  const uint32_t ac0 = pgv.patch_10_vals[2 * uii];
                  const uint32_t ac1 = pgv.patch_10_vals[2 * uii + 1];
                  --case_alt1_hom_ct;
                  if (ac0 == ac1) {
                    case_two_cts[ac0] += 1;
                  } else {
                    case_one_cts[ac1] += 1;
                    if (ac0 == 1) {
                      ++case_alt1_het_ct;
                    } else {
                      case_one_cts[ac0] += 1;
                    }
                  }
                }
              }
            }
            case_one_cts[1] = case_alt1_het_ct;
            case_two_cts[1] = case_alt1_hom_ct;
            uint32_t nonomitted_allele_idx = 0;
            for (uint32_t allele_idx = 0; allele_idx != allele_ct; ++allele_idx) {
              if (allele_idx == omitted_allele_idx) {
                continue;
              }
              const uint32_t one_ct = machr2_dosage_sums[allele_idx];
              const uint32_t two_ct = machr2_dosage_ssqs[allele_idx];
              const uint32_t case_one_ct = case_one_cts[allele_idx];
              const uint32_t case_two_ct = case_two_cts[allele_idx];
              STD_ARRAY_REF(uint32_t, 6) dst = block_aux_iter[nonomitted_allele_idx].geno_hardcall_cts;
              dst[0] = nm_case_ct - case_one_ct - case_two_ct;
              dst[1] = case_one_ct;
              dst[2] = case_two_ct;
              dst[3] = nm_sample_ct - one_ct - two_ct - dst[0];
              dst[4] = one_ct - case_one_ct;
              dst[5] = two_ct - case_two_ct;
              ++nonomitted_allele_idx;
            }
          }
          for (uint32_t allele_idx = 0; allele_idx != allele_ct; ++allele_idx) {
            const uintptr_t one_ct = machr2_dosage_sums[allele_idx];
            const uintptr_t two_ct = machr2_dosage_ssqs[allele_idx];
            machr2_dosage_sums[allele_idx] = (one_ct + 2 * two_ct) * 0x4000LLU;
            machr2_dosage_ssqs[allele_idx] = (one_ct + 4LLU * two_ct) * 0x10000000LLU;
            if ((one_ct == nm_sample_ct) || (two_ct == nm_sample_ct) || ((!one_ct) && (!two_ct))) {
              SetBit(allele_idx, const_alleles);
            }
          }
        }
        ZeroFArr(nm_sample_ct_rem, &(genotype_vals[nm_sample_ct]));
        // usually need to save some of {sample_obs_ct, allele_obs_ct,
        // a1_dosage, case_allele_obs_ct, a1_case_dosage, mach_r2 even for
        // skipped variants
        // compute them all for now, could conditionally skip later
        uint32_t allele_obs_ct = nm_sample_ct * 2;
        uint32_t case_allele_obs_ct = nm_case_ct * 2;
        if (!is_regular_x) {
          if (is_nonx_haploid) {
            allele_obs_ct = nm_sample_ct;
            case_allele_obs_ct = nm_case_ct;
            // everything is on 0..1 scale, not 0..2
            for (uint32_t sample_idx = 0; sample_idx != nm_sample_ct; ++sample_idx) {
              genotype_vals[sample_idx] *= S_CAST(float, 0.5);
            }
            const uint32_t high_ct = nm_sample_ctav * allele_ct_m2;
            for (uint32_t uii = 0; uii != high_ct; ++uii) {
              multi_start[uii] *= S_CAST(float, 0.5);
            }
          }
        } else {
          CopyBitarrSubset(sex_male_collapsed, sample_nm, nm_sample_ct, tmp_nm);
          const uintptr_t* male_nm = tmp_nm;
          const uint32_t nm_male_ct = PopcountWords(male_nm, nm_sample_ctl);
          if (is_xchr_model_1) {
            // special case: multiply male values by 0.5
            uintptr_t sample_idx_base = 0;
            uintptr_t male_nm_bits = male_nm[0];
            for (uint32_t male_idx = 0; male_idx != nm_male_ct; ++male_idx) {
              const uintptr_t sample_idx = BitIter1(male_nm, &sample_idx_base, &male_nm_bits);
              genotype_vals[sample_idx] *= S_CAST(float, 0.5);
              // could insert multiallelic loop here isntead, but I'm guessing
              // that's worse due to locality of writes?
            }
            for (uint32_t extra_allele_idx = 0; extra_allele_idx != allele_ct_m2; ++extra_allele_idx) {
              float* cur_start = &(multi_start[extra_allele_idx * nm_sample_ctav]);
              sample_idx_base = 0;
              male_nm_bits = male_nm[0];
              for (uint32_t male_idx = 0; male_idx != nm_male_ct; ++male_idx) {
                const uintptr_t sample_idx = BitIter1(male_nm, &sample_idx_base, &male_nm_bits);
                cur_start[sample_idx] *= S_CAST(float, 0.5);
              }
            }
            allele_obs_ct -= nm_male_ct;
            case_allele_obs_ct -= PopcountWordsIntersect(pheno_cc_nm, male_nm, nm_sample_ctl);
          }
        }
        const double mach_r2 = MultiallelicDiploidMachR2(machr2_dosage_sums, machr2_dosage_ssqs, nm_sample_ct, allele_ct);
        uint32_t nonomitted_allele_idx = 0;
        for (uint32_t allele_idx = 0; allele_idx != allele_ct; ++allele_idx) {
          if (allele_idx == omitted_allele_idx) {
            continue;
          }

          float* geno_col = genotype_vals;
          if (allele_idx > (!omitted_allele_idx)) {
            geno_col = &(nm_predictors_pmaj_buf[(expected_predictor_ct - (allele_ct - allele_idx) + (allele_idx < omitted_allele_idx)) * nm_sample_ctav]);
          }
          double a1_dosage = u63tod(machr2_dosage_sums[allele_idx]) * kRecipDosageMid;
          if (is_xchr_model_1) {
            // ugh.
            double incr1 = 0.0;
            double incr2 = 0.0;
            for (uint32_t sample_idx = 1; sample_idx < nm_sample_ct; sample_idx += 2) {
              incr1 += S_CAST(double, geno_col[sample_idx - 1]);
              incr2 += S_CAST(double, geno_col[sample_idx]);
            }
            if (nm_sample_ct % 2) {
              incr1 += S_CAST(double, geno_col[nm_sample_ct - 1]);
            }
            a1_dosage = incr1 + incr2;
          } else {
            if (is_nonx_haploid) {
              a1_dosage *= 0.5;
            }
          }
          a1_dosages[allele_idx] = a1_dosage;

          // todo: shortcut if gcountcc computed and no dosages
          double a1_case_dosage = 0.0;
          uintptr_t sample_idx_base = 0;
          uintptr_t pheno_cc_nm_bits = pheno_cc_nm[0];
          for (uint32_t uii = 0; uii != nm_case_ct; ++uii) {
            const uintptr_t sample_idx = BitIter1(pheno_cc_nm, &sample_idx_base, &pheno_cc_nm_bits);
            a1_case_dosage += S_CAST(double, geno_col[sample_idx]);
          }
          a1_case_dosages[allele_idx] = a1_case_dosage;
          block_aux_iter[nonomitted_allele_idx].sample_obs_ct = nm_sample_ct;
          block_aux_iter[nonomitted_allele_idx].allele_obs_ct = allele_obs_ct;
          if (!allele_ct_m2) {
            // Need main_dosage_sum and main_dosage_ssq for now (probably move
            // this computation in-place later).
            if (is_xchr_model_1) {
              main_dosage_sum = a1_dosage;
              main_dosage_ssq = DotprodFD(geno_col, geno_col, nm_sample_ct);
            } else {
              main_dosage_sum = a1_dosage;
              main_dosage_ssq = u63tod(machr2_dosage_ssqs[allele_idx]) * kRecipDosageMidSq;
              if (is_nonx_haploid) {
                main_dosage_ssq *= 0.25;
              }
            }
          }
          block_aux_iter[nonomitted_allele_idx].a1_dosage = a1_dosage;

          // bugfix (4 Sep 2018): forgot to save this
          block_aux_iter[nonomitted_allele_idx].case_allele_obs_ct = case_allele_obs_ct;

          block_aux_iter[nonomitted_allele_idx].a1_case_dosage = a1_case_dosage;
          block_aux_iter[nonomitted_allele_idx].firth_fallback = 0;
          block_aux_iter[nonomitted_allele_idx].is_unfinished = 0;
          block_aux_iter[nonomitted_allele_idx].mach_r2 = mach_r2;
          ++nonomitted_allele_idx;
        }
        // Now free to skip the actual regression if there are too few samples,
        // or omitted allele corresponds to a zero-variance genotype column.
        // If another allele has zero variance but the omitted allele does not,
        // we now salvage as many alleles as we can.
        GlmErr glm_err = 0;
        if (nm_sample_ct <= expected_predictor_ct) {
          // reasonable for this to override CONST_ALLELE
          glm_err = SetGlmErr0(kGlmErrcodeSampleCtLtePredictorCt);
        } else if (IsSet(const_alleles, omitted_allele_idx)) {
          glm_err = SetGlmErr0(kGlmErrcodeConstOmittedAllele);
        }
        if (glm_err) {
          if (missing_ct) {
            // covariates have not been copied yet, so we can't usually change
            // prev_nm from 0 to 1 when missing_ct == 0 (and there's little
            // reason to optimize the zero-covariate case)
            prev_nm = 0;
          }
          uint32_t reported_ct = reported_pred_uidx_biallelic_end + (cur_constraint_ct != 0) - reported_pred_uidx_start;
          if (allele_ct_m2 && (beta_se_multiallelic_fused || (!hide_covar))) {
            reported_ct += allele_ct_m2;
          }
          for (uint32_t extra_regression_idx = 0; extra_regression_idx <= extra_regression_ct; ++extra_regression_idx) {
            for (uint32_t uii = 0; uii != reported_ct; ++uii) {
              memcpy(&(beta_se_iter[uii * 2]), &glm_err, 8);
              beta_se_iter[uii * 2 + 1] = -9.0;
            }
            beta_se_iter = &(beta_se_iter[2 * max_reported_test_ct]);
          }
        } else {
          {
            double omitted_dosage = u63tod(allele_obs_ct);
            double omitted_case_dosage = u63tod(case_allele_obs_ct);
            for (uint32_t allele_idx = 0; allele_idx != allele_ct; ++allele_idx) {
              if (allele_idx == omitted_allele_idx) {
                continue;
              }
              omitted_dosage -= a1_dosages[allele_idx];
              omitted_case_dosage -= a1_case_dosages[allele_idx];
            }
            a1_dosages[omitted_allele_idx] = omitted_dosage;
            a1_case_dosages[omitted_allele_idx] = omitted_case_dosage;
          }
          uint32_t parameter_uidx = 2 + domdev_third;
          float* nm_predictors_pmaj_istart = nullptr;
          // only need to do this part once per variant in multiallelic case
          float* nm_predictors_pmaj_iter = &(nm_predictors_pmaj_buf[nm_sample_ctav * (parameter_uidx - main_omitted)]);
          if (missing_ct || (!prev_nm)) {
            // fill phenotype
            uintptr_t sample_midx_base = 0;
            uintptr_t sample_nm_bits = sample_nm[0];
            for (uint32_t sample_idx = 0; sample_idx != nm_sample_ct; ++sample_idx) {
              const uintptr_t sample_midx = BitIter1(sample_nm, &sample_midx_base, &sample_nm_bits);
              nm_pheno_buf[sample_idx] = cur_pheno[sample_midx];
            }
            // bugfix (13 Oct 2017): must guarantee trailing phenotype values
            // are valid (exact contents don't matter since they are multiplied
            // by zero, but they can't be nan)
            ZeroFArr(nm_sample_ct_rem, &(nm_pheno_buf[nm_sample_ct]));

            // fill covariates
            for (uint32_t covar_idx = 0; covar_idx != cur_covar_ct; ++covar_idx, ++parameter_uidx) {
              // strictly speaking, we don't need cur_covars_cmaj to be
              // vector-aligned
              if (cur_parameter_subset && (!IsSet(cur_parameter_subset, parameter_uidx))) {
                continue;
              }
              const float* cur_covar_col;
              if (covar_idx < local_covar_ct) {
                cur_covar_col = &(local_covars_iter[covar_idx * max_sample_ct]);
              } else {
                cur_covar_col = &(cur_covars_cmaj[(covar_idx - local_covar_ct) * sample_ctav]);
              }
              sample_midx_base = 0;
              sample_nm_bits = sample_nm[0];
              for (uint32_t sample_idx = 0; sample_idx != nm_sample_ct; ++sample_idx) {
                const uintptr_t sample_midx = BitIter1(sample_nm, &sample_midx_base, &sample_nm_bits);
                *nm_predictors_pmaj_iter++ = cur_covar_col[sample_midx];
              }
              ZeromovFArr(nm_sample_ct_rem, &nm_predictors_pmaj_iter);
            }
            nm_predictors_pmaj_istart = nm_predictors_pmaj_iter;
            // bugfix (13 Apr 2021): if local covariates are present, we can't
            // optimize as aggressively
            prev_nm = !(missing_ct || local_covar_ct);
          } else {
            // bugfix (15 Aug 2018): this was not handling --parameters
            // correctly when a covariate was only needed as part of an
            // interaction
            parameter_uidx += cur_covar_ct;
            nm_predictors_pmaj_istart = &(nm_predictors_pmaj_iter[literal_covar_ct * nm_sample_ctav]);
          }
          const uint32_t const_allele_ct = PopcountWords(const_alleles, allele_ctl);
          if (const_allele_ct) {
            // Must delete constant-allele columns from nm_predictors_pmaj, and
            // shift later columns back.
            float* read_iter = genotype_vals;
            float* write_iter = genotype_vals;
            for (uint32_t read_allele_idx = 0; read_allele_idx != allele_ct; ++read_allele_idx) {
              if (read_allele_idx == omitted_allele_idx) {
                continue;
              }
              if (!IsSet(const_alleles, read_allele_idx)) {
                if (write_iter != read_iter) {
                  memcpy(write_iter, read_iter, nm_sample_ctav * sizeof(float));
                }
                if (write_iter == genotype_vals) {
                  write_iter = multi_start;
                } else {
                  write_iter = &(write_iter[nm_sample_ctav]);
                }
              }
              if (read_iter == genotype_vals) {
                read_iter = multi_start;
              } else {
                read_iter = &(read_iter[nm_sample_ctav]);
              }
            }
          }
          const uint32_t cur_predictor_ct = expected_predictor_ct - const_allele_ct;
          const uint32_t cur_predictor_ctav = RoundUpPow2(cur_predictor_ct, kFloatPerFVec);
          const uint32_t cur_predictor_ctavp1 = cur_predictor_ctav + 1;
          uint32_t nonconst_extra_regression_idx = UINT32_MAX;  // deliberate overflow
          for (uint32_t extra_regression_idx = 0; extra_regression_idx <= extra_regression_ct; ++extra_regression_idx) {
            float* main_vals = &(nm_predictors_pmaj_buf[nm_sample_ctav]);
            float* domdev_vals = nullptr;
            uint32_t is_unfinished = 0;
            uint32_t warm_start = 0;
            uint32_t is_residualized = 0;
            // _stop instead of _ct since, in the residualized case, the
            // intercept (predictor index 0) is not included; we iterate over
            // the predictor indices in [1, _stop).
            uint32_t cur_regressed_predictor_stop = cur_predictor_ct;
            uint32_t cur_regressed_predictor_ctav = cur_predictor_ctav;
            uint32_t cur_regressed_predictor_ctavp1 = cur_predictor_ctavp1;
            uint32_t cur_biallelic_regressed_predictor_stop = cur_biallelic_predictor_ct;
            if (extra_regression_ct) {
              if (IsSet(const_alleles, extra_regression_idx + (extra_regression_idx >= omitted_allele_idx))) {
                glm_err = SetGlmErr0(kGlmErrcodeConstAllele);
                goto GlmLogisticThreadF_skip_regression;
              }
              ++nonconst_extra_regression_idx;
              if (nonconst_extra_regression_idx) {
                float* swap_target = &(multi_start[(nonconst_extra_regression_idx - 1) * nm_sample_ctav]);
                for (uint32_t uii = 0; uii != nm_sample_ct; ++uii) {
                  swap_f32(&(genotype_vals[uii]), &(swap_target[uii]));
                }
              }
            }
            if (main_omitted) {
              // if main_mutated, this will be filled below
              // if not, this aliases genotype_vals
              main_vals = &(nm_predictors_pmaj_buf[(expected_predictor_ct + main_mutated) * nm_sample_ctav]);
            } else if (domdev_third) {
              // in hethom case, do this before clobbering genotype data
              domdev_vals = &(main_vals[nm_sample_ctav]);
              for (uint32_t sample_idx = 0; sample_idx != nm_sample_ct; ++sample_idx) {
                float cur_genotype_val = genotype_vals[sample_idx];
                if (cur_genotype_val > S_CAST(float, 1.0)) {
                  cur_genotype_val = S_CAST(float, 2.0) - cur_genotype_val;
                }
                domdev_vals[sample_idx] = cur_genotype_val;
              }
              ZeroFArr(nm_sample_ct_rem, &(domdev_vals[nm_sample_ct]));
            }
            if (model_dominant) {
              for (uint32_t sample_idx = 0; sample_idx != nm_sample_ct; ++sample_idx) {
                float cur_genotype_val = genotype_vals[sample_idx];
                // 0..1..1
                if (cur_genotype_val > S_CAST(float, 1.0)) {
                  cur_genotype_val = 1.0;
                }
                main_vals[sample_idx] = cur_genotype_val;
              }
            } else if (model_recessive || model_hethom) {
              for (uint32_t sample_idx = 0; sample_idx != nm_sample_ct; ++sample_idx) {
                float cur_genotype_val = genotype_vals[sample_idx];
                // 0..0..1
                if (cur_genotype_val < S_CAST(float, 1.0)) {
                  cur_genotype_val = 0.0;
                } else {
                  cur_genotype_val -= S_CAST(float, 1.0);
                }
                main_vals[sample_idx] = cur_genotype_val;
              }
            } else if (model_hetonly) {
              for (uint32_t sample_idx = 0; sample_idx != nm_sample_ct; ++sample_idx) {
                float cur_genotype_val = genotype_vals[sample_idx];
                // 0..1..0
                if (cur_genotype_val > S_CAST(float, 1.0)) {
                  cur_genotype_val = S_CAST(float, 2.0) - cur_genotype_val;
                }
                main_vals[sample_idx] = cur_genotype_val;
              }
            }

            // fill interaction terms
            if (add_interactions) {
              nm_predictors_pmaj_iter = nm_predictors_pmaj_istart;
              for (uint32_t covar_idx = 0; covar_idx != cur_covar_ct; ++covar_idx) {
                const float* cur_covar_col;
                if (covar_idx < local_covar_ct) {
                  cur_covar_col = &(local_covars_iter[covar_idx * max_sample_ct]);
                } else {
                  cur_covar_col = &(cur_covars_cmaj[(covar_idx - local_covar_ct) * sample_ctav]);
                }
                if ((!cur_parameter_subset) || IsSet(cur_parameter_subset, parameter_uidx)) {
                  uintptr_t sample_midx_base = 0;
                  uintptr_t sample_nm_bits = sample_nm[0];
                  for (uint32_t sample_idx = 0; sample_idx != nm_sample_ct; ++sample_idx) {
                    const uintptr_t sample_midx = BitIter1(sample_nm, &sample_midx_base, &sample_nm_bits);
                    *nm_predictors_pmaj_iter++ = main_vals[sample_idx] * cur_covar_col[sample_midx];
                  }
                  ZeromovFArr(nm_sample_ct_rem, &nm_predictors_pmaj_iter);
                }
                ++parameter_uidx;
                if (domdev_third) {
                  if ((!cur_parameter_subset) || IsSet(cur_parameter_subset, parameter_uidx)) {
                    uintptr_t sample_midx_base = 0;
                    uintptr_t sample_nm_bits = sample_nm[0];
                    for (uint32_t sample_idx = 0; sample_idx != nm_sample_ct; ++sample_idx) {
                      const uintptr_t sample_midx = BitIter1(sample_nm, &sample_midx_base, &sample_nm_bits);
                      *nm_predictors_pmaj_iter++ = domdev_vals[sample_idx] * cur_covar_col[sample_midx];
                    }
                    ZeromovFArr(nm_sample_ct_rem, &nm_predictors_pmaj_iter);
                  }
                  ++parameter_uidx;
                }
              }
            }
            if (corr_inv && prev_nm && (!allele_ct_m2)) {
              uintptr_t start_pred_idx = 0;
              if (!(model_dominant || model_recessive || model_hetonly || model_hethom)) {
                start_pred_idx = domdev_third + 2;
                semicomputed_biallelic_xtx[cur_predictor_ct] = main_dosage_sum;
                semicomputed_biallelic_xtx[cur_predictor_ct + 1] = main_dosage_ssq;
              }
              if (cur_predictor_ct > start_pred_idx) {
                ColMajorFvectorMatrixMultiplyStrided(&(nm_predictors_pmaj_buf[nm_sample_ctav]), &(nm_predictors_pmaj_buf[start_pred_idx * nm_sample_ctav]), nm_sample_ct, nm_sample_ctav, cur_predictor_ct - start_pred_idx, &(predictor_dotprod_buf[start_pred_idx]));
                for (uint32_t uii = start_pred_idx; uii != cur_predictor_ct; ++uii) {
                  semicomputed_biallelic_xtx[cur_predictor_ct + uii] = S_CAST(double, predictor_dotprod_buf[uii]);
                }
              }
              if (domdev_third) {
                ColMajorFvectorMatrixMultiplyStrided(&(nm_predictors_pmaj_buf[2 * nm_sample_ctav]), nm_predictors_pmaj_buf, nm_sample_ct, nm_sample_ctav, cur_predictor_ct, predictor_dotprod_buf);
                for (uint32_t uii = 0; uii != cur_predictor_ct; ++uii) {
                  semicomputed_biallelic_xtx[2 * cur_predictor_ct + uii] = S_CAST(double, predictor_dotprod_buf[uii]);
                }
                semicomputed_biallelic_xtx[cur_predictor_ct + 2] = semicomputed_biallelic_xtx[2 * cur_predictor_ct + 1];
              }
              glm_err = CheckMaxCorrAndVifNm(semicomputed_biallelic_xtx, corr_inv, cur_predictor_ct, domdev_third_p1, cur_sample_ct_recip, cur_sample_ct_m1_recip, max_corr, vif_thresh, semicomputed_biallelic_corr_matrix, semicomputed_biallelic_inv_corr_sqrts, dbl_2d_buf, &(dbl_2d_buf[2 * cur_predictor_ct]), &(dbl_2d_buf[3 * cur_predictor_ct]));
              if (glm_err) {
                goto GlmLogisticThreadF_skip_regression;
              }
            } else {
              glm_err = CheckMaxCorrAndVifF(&(nm_predictors_pmaj_buf[nm_sample_ctav]), cur_predictor_ct - 1, nm_sample_ct, nm_sample_ctav, max_corr, vif_thresh, predictor_dotprod_buf, dbl_2d_buf, inverse_corr_buf, inv_1d_buf);
              if (glm_err) {
                goto GlmLogisticThreadF_skip_regression;
              }
            }
            warm_start = LogisticStartStepF(start_info, nm_predictors_pmaj_buf, nm_pheno_buf, sample_nm, nm_sample_ct, missing_ct, cur_predictor_ct, sample_variance_buf, gradient_buf, dbl_2d_buf, coef_return);
            if (!cur_is_always_firth) {
              // Does any genotype column have zero case or zero control
              // dosage?  If yes, faster to skip logistic regression than
              // wait for convergence failure.
              for (uint32_t allele_idx = 0; allele_idx != allele_ct; ++allele_idx) {
                if (IsSet(const_alleles, allele_idx)) {
                  continue;
                }
                const double tot_dosage = a1_dosages[allele_idx];
                const double case_dosage = a1_case_dosages[allele_idx];
                if ((case_dosage == 0.0) || (case_dosage == tot_dosage)) {
                  if (is_sometimes_firth) {
                    goto GlmLogisticThreadF_firth_fallback;
                  }
                  glm_err = SetGlmErr1(kGlmErrcodeSeparation, allele_idx);
                  goto GlmLogisticThreadF_skip_regression;
                }
              }
              if (!cur_cc_residualize) {
                CatPredLayout cat_pl;
                const CatPredLayout* cur_cat = nullptr;
                if (cat_ok) {
                  CatSetVariantLayout(cat_layout, &cat_set, sample_nm, cur_sample_ct, missing_ct, cat_scratch, &cat_pl);
                  cur_cat = &cat_pl;
                }
                BoolErr fit_fail = LogisticRegressionCatF(nm_pheno_buf, nm_predictors_pmaj_buf, nullptr, cur_cat, nm_sample_ct, cur_predictor_ct, coef_return, &is_unfinished, cholesky_decomp_return, pp_buf, sample_variance_buf, hh_return, gradient_buf, dcoef_buf);
                // is_unfinished is not grounds for a retry here: on large
                // datasets, it usually means that single precision isn't
                // enough to satisfy the convergence criteria, and the cold
                // start has the same problem.
                if (warm_start && fit_fail) {
                  // Don't let the warm start introduce new failures.
                  ZeroFArr(cur_predictor_ctav, coef_return);
                  warm_start = 0;
                  is_unfinished = 0;
                  fit_fail = LogisticRegressionCatF(nm_pheno_buf, nm_predictors_pmaj_buf, nullptr, cur_cat, nm_sample_ct, cur_predictor_ct, coef_return, &is_unfinished, cholesky_decomp_return, pp_buf, sample_variance_buf, hh_return, gradient_buf, dcoef_buf);
                }
                if ((!fit_fail) && LogisticIsSeparatedF(nm_pheno_buf, nm_predictors_pmaj_buf, dcoef_buf, nm_sample_ct, cur_predictor_ct, coef_return, &is_unfinished, cholesky_decomp_return, pp_buf, inverse_corr_buf, dbl_2d_buf)) {
                  fit_fail = 1;
                  is_unfinished = 0;
                }
                if (fit_fail) {
                  if (is_sometimes_firth) {
                    ZeroFArr(cur_predictor_ctav, coef_return);
                    goto GlmLogisticThreadF_firth_fallback;
                  }
                  glm_err = SetGlmErr0(kGlmErrcodeLogisticConvergeFail);
                  goto GlmLogisticThreadF_skip_regression;
                }
              } else {
                if (LogisticRegressionResidualizedF(nm_pheno_buf, nm_predictors_pmaj_buf, sample_nm, cur_cc_residualize, nm_sample_ct, cur_predictor_ct, coef_return, &is_unfinished, cholesky_decomp_return, pp_buf, sample_variance_buf, hh_return, gradient_buf, dcoef_buf, mean_centered_pmaj_buf, sample_offsets_buf)) {
                  if (is_sometimes_firth) {
                    ZeroFArr(cur_predictor_ctav, coef_return);
                    goto GlmLogisticThreadF_firth_fallback;
                  }
                  glm_err = SetGlmErr0(kGlmErrcodeLogisticConvergeFail);
                  goto GlmLogisticThreadF_skip_regression;
                }
                is_residualized = 1;
                cur_regressed_predictor_stop = domdev_third + allele_ct - const_allele_ct;
                cur_regressed_predictor_ctav = RoundUpPow2(cur_regressed_predictor_stop, kFloatPerFVec);
                cur_regressed_predictor_ctavp1 = cur_regressed_predictor_ctav + 1;
                cur_biallelic_regressed_predictor_stop = domdev_third + 2;
              }
              // unlike FirthRegressionF(), hh_return isn't inverted yet, do
              // that here
              for (uint32_t pred_uidx = is_residualized; pred_uidx != cur_regressed_predictor_stop; ++pred_uidx) {
                float* hh_inv_row = &(hh_return[pred_uidx * cur_regressed_predictor_ctav]);
                // ZeroFArr(cur_regressed_predictor_stop, gradient_buf);
                // gradient_buf[pred_uidx] = 1.0;
                // (y is gradient_buf, x is dcoef_buf)
                // SolveLinearSystemF(cholesky_decomp_return, &(gradient_buf[is_residualized]), cur_regressed_predictor_stop - is_residualized, &(hh_inv_row[is_residualized]));
                // that works, but doesn't exploit the sparsity of y

                // hh_return does now have vector-aligned rows
                ZeroFArr(pred_uidx, hh_inv_row);

                float fxx = 1.0;
                for (uint32_t row_idx = pred_uidx; row_idx != cur_regressed_predictor_stop; ++row_idx) {
                  const float* ll_row = &(cholesky_decomp_return[row_idx * cur_regressed_predictor_ctav]);
                  for (uint32_t col_idx = pred_uidx; col_idx != row_idx; ++col_idx) {
                    fxx -= ll_row[col_idx] * hh_inv_row[col_idx];
                  }
                  hh_inv_row[row_idx] = fxx / ll_row[row_idx];
                  fxx = 0.0;
                }
                for (uint32_t col_idx = cur_regressed_predictor_stop; col_idx > is_residualized; ) {
                  fxx = hh_inv_row[--col_idx];
                  float* hh_inv_row_iter = &(hh_inv_row[cur_regressed_predictor_stop - 1]);
                  for (uint32_t row_idx = cur_regressed_predictor_stop - 1; row_idx > col_idx; --row_idx) {
                    fxx -= cholesky_decomp_return[row_idx * cur_regressed_predictor_ctav + col_idx] * (*hh_inv_row_iter--);
                  }
                  *hh_inv_row_iter = fxx / cholesky_decomp_return[col_idx * cur_regressed_predictor_ctavp1];
                }
              }
            } else {
              if (!is_always_firth) {
              GlmLogisticThreadF_firth_fallback:
                block_aux_iter[extra_regression_idx].firth_fallback = 1;
                if (allele_ct_m2 && beta_se_multiallelic_fused) {
                  for (uint32_t uii = 1; uii != allele_ct - 1; ++uii) {
                    block_aux_iter[uii].firth_fallback = 1;
                  }
                }
              }
              if (!cur_cc_residualize) {
                CatPredLayout firth_cat_pl;
                const CatPredLayout* firth_cat = nullptr;
                if (cat_ok) {
                  CatSetVariantLayout(cat_layout, &cat_set, sample_nm, cur_sample_ct, missing_ct, cat_scratch, &firth_cat_pl);
                  firth_cat = &firth_cat_pl;
                }
                BoolErr fit_fail = FirthRegressionCatF(nm_pheno_buf, nm_predictors_pmaj_buf, nullptr, firth_cat, nm_sample_ct, cur_predictor_ct, coef_return, &is_unfinished, hh_return, inverse_corr_buf, inv_1d_buf, dbl_2d_buf, pp_buf, sample_variance_buf, gradient_buf, dcoef_buf, hdiag_buf, score_buf, hh0_buf, tmpnxk_buf);
                if (warm_start && is_unfinished) {
                  // If the last step (still in dcoef_buf) was larger than
                  // FirthRegressionCatF()'s xconv, we're in a cycle or close
                  // to one, and a retry is warranted.  Otherwise, single
                  // precision just isn't enough to satisfy the gradient
                  // criterion, and a retry would be a waste of time.
                  for (uint32_t pred_idx = 0; pred_idx != cur_predictor_ct; ++pred_idx) {
                    if (fabsf(dcoef_buf[pred_idx]) > S_CAST(float, 0.0001)) {
                      fit_fail = 1;
                      break;
                    }
                  }
                }
                if (warm_start && fit_fail) {
                  ZeroFArr(cur_predictor_ctav, coef_return);
                  is_unfinished = 0;
                  fit_fail = FirthRegressionCatF(nm_pheno_buf, nm_predictors_pmaj_buf, nullptr, firth_cat, nm_sample_ct, cur_predictor_ct, coef_return, &is_unfinished, hh_return, inverse_corr_buf, inv_1d_buf, dbl_2d_buf, pp_buf, sample_variance_buf, gradient_buf, dcoef_buf, hdiag_buf, score_buf, hh0_buf, tmpnxk_buf);
                }
                if (fit_fail) {
                  glm_err = SetGlmErr0(kGlmErrcodeFirthConvergeFail);
                  goto GlmLogisticThreadF_skip_regression;
                }
              } else {
                if (FirthRegressionResidualizedF(nm_pheno_buf, nm_predictors_pmaj_buf, sample_nm, cur_cc_residualize, nm_sample_ct, cur_predictor_ct, coef_return, &is_unfinished, hh_return, inverse_corr_buf, inv_1d_buf, dbl_2d_buf, pp_buf, sample_variance_buf, gradient_buf, dcoef_buf, hdiag_buf, score_buf, hh0_buf, tmpnxk_buf, mean_centered_pmaj_buf, sample_offsets_buf)) {
                  glm_err = SetGlmErr0(kGlmErrcodeFirthConvergeFail);
                  goto GlmLogisticThreadF_skip_regression;
                }
                is_residualized = 1;
                cur_regressed_predictor_stop = domdev_third + allele_ct - const_allele_ct;
                cur_regressed_predictor_ctav = RoundUpPow2(cur_regressed_predictor_stop, kFloatPerFVec);
                cur_regressed_predictor_ctavp1 = cur_regressed_predictor_ctav + 1;
                cur_biallelic_regressed_predictor_stop = domdev_third + 2;
              }
            }
            // validParameters() check
            for (uint32_t pred_uidx = 1; pred_uidx != cur_regressed_predictor_stop; ++pred_uidx) {
              const float hh_inv_diag_element = hh_return[pred_uidx * cur_regressed_predictor_ctavp1];
              if ((hh_inv_diag_element < S_CAST(float, 1e-20)) || (!isfinite_f(hh_inv_diag_element))) {
                glm_err = SetGlmErr0(kGlmErrcodeInvalidResult);
                goto GlmLogisticThreadF_skip_regression;
              }
              // use sample_variance_buf[] to store diagonal square roots
              sample_variance_buf[pred_uidx] = sqrtf(hh_inv_diag_element);
            }
            if (!is_residualized) {
              sample_variance_buf[0] = sqrtf(hh_return[0]);
            }
            // intercept is exempt, see LinearCoefCorrTooHigh()
            for (uint32_t pred_uidx = 2; pred_uidx < cur_regressed_predictor_stop; ++pred_uidx) {
              const float cur_hh_inv_diag_sqrt = S_CAST(float, 0.99999) * sample_variance_buf[pred_uidx];
              const float* hh_inv_row_iter = &(hh_return[pred_uidx * cur_regressed_predictor_ctav + 1]);
              const float* hh_inv_diag_sqrts_iter = &(sample_variance_buf[1]);
              for (uint32_t pred_uidx2 = 1; pred_uidx2 != pred_uidx; ++pred_uidx2) {
                if ((*hh_inv_row_iter++) > cur_hh_inv_diag_sqrt * (*hh_inv_diag_sqrts_iter++)) {
                  glm_err = SetGlmErr0(kGlmErrcodeInvalidResult);
                  goto GlmLogisticThreadF_skip_regression;
                }
              }
            }
            if (is_unfinished) {
              block_aux_iter[extra_regression_idx].is_unfinished = 1;
              if (allele_ct_m2 && beta_se_multiallelic_fused) {
                for (uint32_t uii = 1; uii != allele_ct - 1; ++uii) {
                  block_aux_iter[uii].is_unfinished = 1;
                }
              }
            }
            {
              double* beta_se_iter2 = beta_se_iter;
              for (uint32_t pred_uidx = reported_pred_uidx_start; pred_uidx != reported_pred_uidx_biallelic_end; ++pred_uidx) {
                // In the multiallelic-fused case, if the first allele is
                // constant, this writes the beta/se values for the first
                // nonconstant, non-omitted allele where the results for the
                // first allele belong.  We correct that at the end of this
                // block.
                *beta_se_iter2++ = S_CAST(double, coef_return[pred_uidx]);
                *beta_se_iter2++ = S_CAST(double, sample_variance_buf[pred_uidx]);
              }
              if (cur_constraint_ct) {
                // bugfix (4 Sep 2021): forgot to update this for residualize
                // case
                *beta_se_iter2++ = 0.0;

                uint32_t joint_test_idx = AdvTo1Bit(cur_joint_test_params, 0);
                for (uint32_t uii = 1; uii != cur_constraint_ct; ++uii) {
                  joint_test_idx = AdvTo1Bit(cur_joint_test_params, joint_test_idx + 1);
                  cur_constraints_con_major[uii * cur_regressed_predictor_stop + joint_test_idx] = 1.0;
                }
                double chisq;
                if (!LinearHypothesisChisqF(coef_return, cur_constraints_con_major, hh_return, cur_constraint_ct, cur_regressed_predictor_stop, cur_regressed_predictor_ctav, &chisq, tmphxs_buf, h_transpose_buf, inner_buf, inverse_corr_buf, inv_1d_buf, dbl_2d_buf, outer_buf)) {
                  *beta_se_iter2++ = chisq;
                } else {
                  const GlmErr glm_err2 = SetGlmErr0(kGlmErrcodeRankDeficient);
                  memcpy(&(beta_se_iter2[-1]), &glm_err2, 8);
                  *beta_se_iter2++ = -9.0;
                }
                // next test may have different alt allele count
                joint_test_idx = AdvTo1Bit(cur_joint_test_params, 0);
                for (uint32_t uii = 1; uii != cur_constraint_ct; ++uii) {
                  joint_test_idx = AdvTo1Bit(cur_joint_test_params, joint_test_idx + 1);
                  cur_constraints_con_major[uii * cur_regressed_predictor_stop + joint_test_idx] = 0.0;
                }
              }
              if (!const_allele_ct) {
                if (beta_se_multiallelic_fused || (!hide_covar)) {
                  for (uint32_t extra_allele_idx = 0; extra_allele_idx != allele_ct_m2; ++extra_allele_idx) {
                    *beta_se_iter2++ = S_CAST(double, coef_return[cur_biallelic_regressed_predictor_stop + extra_allele_idx]);
                    *beta_se_iter2++ = S_CAST(double, sample_variance_buf[cur_biallelic_regressed_predictor_stop + extra_allele_idx]);
                  }
                }
              } else if (!beta_se_multiallelic_fused) {
                if (!hide_covar) {
                  // Need to insert some {CONST_ALLELE, -9} entries.
                  const GlmErr glm_err2 = SetGlmErr0(kGlmErrcodeConstAllele);
                  const uint32_t cur_raw_allele_idx = extra_regression_idx + (extra_regression_idx >= omitted_allele_idx);
                  uint32_t extra_read_allele_idx = 0;
                  for (uint32_t allele_idx = 0; allele_idx != allele_ct; ++allele_idx) {
                    if ((allele_idx == omitted_allele_idx) || (allele_idx == cur_raw_allele_idx)) {
                      continue;
                    }
                    if (IsSet(const_alleles, allele_idx)) {
                      memcpy(beta_se_iter2, &glm_err2, 8);
                      beta_se_iter2[1] = -9.0;
                      beta_se_iter2 = &(beta_se_iter2[2]);
                    } else {
                      *beta_se_iter2++ = S_CAST(double, coef_return[cur_biallelic_regressed_predictor_stop + extra_read_allele_idx]);
                      *beta_se_iter2++ = S_CAST(double, sample_variance_buf[cur_biallelic_regressed_predictor_stop + extra_read_allele_idx]);
                      ++extra_read_allele_idx;
                    }
                  }
                }
              } else {
                const GlmErr glm_err2 = SetGlmErr0(kGlmErrcodeConstAllele);
                // Special-case first nonconst allele since it's positioned
                // discontinuously, and its BETA/SE may already be correctly
                // filled.
                uint32_t allele_idx = omitted_allele_idx? 0 : 1;
                if (IsSet(const_alleles, allele_idx)) {
                  memcpy(&(beta_se_iter[2 * include_intercept]), &glm_err2, 8);
                  beta_se_iter[2 * include_intercept + 1] = -9.0;
                  allele_idx = AdvTo0Bit(const_alleles, 1);
                  if (allele_idx == omitted_allele_idx) {
                    allele_idx = AdvTo0Bit(const_alleles, omitted_allele_idx + 1);
                  }
                  const uint32_t skip_ct = allele_idx - 1 - (allele_idx > omitted_allele_idx);
                  for (uint32_t uii = 0; uii != skip_ct; ++uii) {
                    memcpy(beta_se_iter2, &glm_err2, 8);
                    beta_se_iter2[1] = -9.0;
                    beta_se_iter2 = &(beta_se_iter2[2]);
                  }
                  *beta_se_iter2++ = S_CAST(double, coef_return[1]);
                  *beta_se_iter2++ = S_CAST(double, sample_variance_buf[1]);
                }
                ++allele_idx;
                uint32_t nonconst_allele_idx_m1 = 0;
                for (; allele_idx != allele_ct; ++allele_idx) {
                  if (allele_idx == omitted_allele_idx) {
                    continue;
                  }
                  if (!IsSet(const_alleles, allele_idx)) {
                    *beta_se_iter2++ = S_CAST(double, coef_return[cur_biallelic_regressed_predictor_stop + nonconst_allele_idx_m1]);
                    *beta_se_iter2++ = S_CAST(double, sample_variance_buf[cur_biallelic_regressed_predictor_stop + nonconst_allele_idx_m1]);
                    ++nonconst_allele_idx_m1;
                  } else {
                    memcpy(beta_se_iter2, &glm_err2, 8);
                    beta_se_iter2[1] = -9.0;
                    beta_se_iter2 = &(beta_se_iter2[2]);
                  }
                }
              }
            }
            while (0) {
            GlmLogisticThreadF_skip_regression:
              {
                uint32_t reported_ct = reported_pred_uidx_biallelic_end + (cur_constraint_ct != 0) - reported_pred_uidx_start;
                if (allele_ct_m2 && (beta_se_multiallelic_fused || (!hide_covar))) {
                  reported_ct += allele_ct_m2;
                }
                for (uint32_t uii = 0; uii != reported_ct; ++uii) {
                  memcpy(&(beta_se_iter[uii * 2]), &glm_err, 8);
                  beta_se_iter[uii * 2 + 1] = -9.0;
                }
              }
            }
            beta_se_iter = &(beta_se_iter[2 * max_reported_test_ct]);
          }
        }
        block_aux_iter = &(block_aux_iter[allele_ct - 1]);
        if (local_covars_iter) {
          local_covars_iter = &(local_covars_iter[local_covar_ct * max_sample_ct]);
        }
      }
    }
    parity = 1 - parity;
    variant_idx_offset += cur_block_variant_ct;
    while (0) {
    GlmLogisticThreadF_err:
      UpdateU64IfSmaller(new_err_info, &common->err_info);
    }
  } while (!THREAD_BLOCK_FINISH(arg));
  THREAD_RETURN;
}

// LogisticSseD doesn't exist since logistic_v_unsafe is used instead

static inline void MultMatrixDxnVectND(const double* mm, const double* vect, uint32_t col_ct, uint32_t row_ct, double* __restrict dest) {
  const uint32_t col_ctav = RoundUpPow2(col_ct, kDoublePerDVec);
  ColMajorVectorMatrixMultiplyStrided(vect, mm, col_ct, col_ctav, row_ct, dest);
}

#ifdef __LP64__
static inline void ComputeVD(const double* pp, uint32_t nn, double* __restrict vv) {
  const VecD one = VCONST_D(1.0);
  for (uint32_t uii = 0; uii < nn; uii += kDoublePerDVec) {
    const VecD cur_pp = *R_CAST(const VecD*, &(pp[uii]));
    *R_CAST(VecD*, &(vv[uii])) = cur_pp * (one - cur_pp);
  }
}

static inline void ComputeVAndPMinusYD(const double* yy, uint32_t nn, double* pp, double* __restrict vv) {
  const VecD one = VCONST_D(1.0);
  for (uint32_t uii = 0; uii < nn; uii += kDoublePerDVec) {
    VecD ptmp = *R_CAST(VecD*, &(pp[uii]));
    VecD one_minus_ptmp = one - ptmp;
    *R_CAST(VecD*, &(vv[uii])) = ptmp * one_minus_ptmp;
    VecD ytmp = *R_CAST(const VecD*, &(yy[uii]));
    *R_CAST(VecD*, &(pp[uii])) = ptmp - ytmp;
  }
}

static inline double TripleProductD(const double* v1, const double* v2, const double* v3, uint32_t nn) {
  VecD sum = vecd_setzero();
  for (uint32_t uii = 0; uii < nn; uii += kDoublePerDVec) {
    VecD aa = *R_CAST(const VecD*, &(v1[uii]));
    VecD bb = *R_CAST(const VecD*, &(v2[uii]));
    VecD cc = *R_CAST(const VecD*, &(v3[uii]));
    sum = sum + aa * bb * cc;
  }
  return VecDHsum(sum);
}

static inline void ComputeTwoDiagTripleProductD(const double* aa, const double* bb, const double* vv, uint32_t nn, double* __restrict raa_ptr, double* __restrict rab_ptr, double* __restrict rbb_ptr) {
  VecD saa = vecd_setzero();
  VecD sab = vecd_setzero();
  VecD sbb = vecd_setzero();
  for (uint32_t uii = 0; uii < nn; uii += kDoublePerDVec) {
    const VecD vtmp = *R_CAST(const VecD*, &(vv[uii]));
    const VecD atmp = *R_CAST(const VecD*, &(aa[uii]));
    const VecD btmp = *R_CAST(const VecD*, &(bb[uii]));
    const VecD av = atmp * vtmp;
    const VecD bv = btmp * vtmp;
    saa = saa + atmp * av;
    sab = sab + atmp * bv;
    sbb = sbb + btmp * bv;
  }
  *raa_ptr = VecDHsum(saa);
  *rab_ptr = VecDHsum(sab);
  *rbb_ptr = VecDHsum(sbb);
}

static inline void ComputeThreeTripleProductD(const double* bb, const double* a1, const double* a2, const double* a3, const double* vv, uint32_t nn, double* __restrict r1_ptr, double* __restrict r2_ptr, double* __restrict r3_ptr) {
  VecD s1 = vecd_setzero();
  VecD s2 = vecd_setzero();
  VecD s3 = vecd_setzero();
  for (uint32_t uii = 0; uii < nn; uii += kDoublePerDVec) {
    const VecD a1tmp = *R_CAST(const VecD*, &(a1[uii]));
    const VecD a2tmp = *R_CAST(const VecD*, &(a2[uii]));
    const VecD a3tmp = *R_CAST(const VecD*, &(a3[uii]));
    const VecD vtmp = *R_CAST(const VecD*, &(vv[uii]));
    VecD btmp = *R_CAST(const VecD*, &(bb[uii]));
    btmp = btmp * vtmp;
    s1 = s1 + a1tmp * btmp;
    s2 = s2 + a2tmp * btmp;
    s3 = s3 + a3tmp * btmp;
  }
  *r1_ptr = VecDHsum(s1);
  *r2_ptr = VecDHsum(s2);
  *r3_ptr = VecDHsum(s3);
}

static inline void ComputeTwoPlusOneTripleProductD(const double* bb, const double* a1, const double* a2, const double* vv, uint32_t nn, double* __restrict r1_ptr, double* __restrict r2_ptr, double* __restrict r3_ptr) {
  VecD s1 = vecd_setzero();
  VecD s2 = vecd_setzero();
  VecD s3 = vecd_setzero();
  for (uint32_t uii = 0; uii < nn; uii += kDoublePerDVec) {
    const VecD a1tmp = *R_CAST(const VecD*, &(a1[uii]));
    const VecD a2tmp = *R_CAST(const VecD*, &(a2[uii]));
    const VecD btmp = *R_CAST(const VecD*, &(bb[uii]));
    const VecD vtmp = *R_CAST(const VecD*, &(vv[uii]));
    const VecD bv = btmp * vtmp;
    s1 = s1 + btmp * bv;
    s2 = s2 + a1tmp * bv;
    s3 = s3 + a2tmp * bv;
  }
  *r1_ptr = VecDHsum(s1);
  *r2_ptr = VecDHsum(s2);
  *r3_ptr = VecDHsum(s3);
}
#else  // !__LP64__
static inline void ComputeVD(const double* pp, uint32_t nn, double* __restrict vv) {
  for (uint32_t uii = 0; uii != nn; ++uii) {
    const double cur_pp = pp[uii];
    vv[uii] = cur_pp * (1.0 - cur_pp);
  }
}

static inline void ComputeVAndPMinusYD(const double* yy, uint32_t nn, double* __restrict pp, double* __restrict vv) {
  for (uint32_t uii = 0; uii != nn; ++uii) {
    vv[uii] = pp[uii] * (1.0 - pp[uii]);
    pp[uii] -= yy[uii];
  }
}

static inline double TripleProductD(const double* v1, const double* v2, const double* v3, uint32_t nn) {
  double dxx = 0.0;
  for (uint32_t uii = 0; uii != nn; ++uii) {
    dxx += v1[uii] * v2[uii] * v3[uii];
  }
  return dxx;
}

static inline void ComputeTwoDiagTripleProductD(const double* aa, const double* bb, const double* vv, uint32_t nn, double* __restrict raa_ptr, double* __restrict rab_ptr, double* __restrict rbb_ptr) {
  double raa = 0.0;
  double rab = 0.0;
  double rbb = 0.0;
  for (uint32_t uii = 0; uii != nn; ++uii) {
    const double dxx = aa[uii];
    const double dyy = bb[uii];
    double dzz = vv[uii];
    raa += dxx * dxx * dzz;
    dzz *= dyy;
    rab += dxx * dzz;
    rbb += dyy * dzz;
  }
  *raa_ptr = raa;
  *rab_ptr = rab;
  *rbb_ptr = rbb;
}

static inline void ComputeThreeTripleProductD(const double* bb, const double* a1, const double* a2, const double* a3, const double* vv, uint32_t nn, double* __restrict r1_ptr, double* __restrict r2_ptr, double* __restrict r3_ptr) {
  double r1 = 0.0;
  double r2 = 0.0;
  double r3 = 0.0;
  for (uint32_t uii = 0; uii != nn; ++uii) {
    const double dxx = bb[uii] * vv[uii];
    r1 += a1[uii] * dxx;
    r2 += a2[uii] * dxx;
    r3 += a3[uii] * dxx;
  }
  *r1_ptr = r1;
  *r2_ptr = r2;
  *r3_ptr = r3;
}

static inline void ComputeTwoPlusOneTripleProductD(const double* bb, const double* a1, const double* a2, const double* vv, uint32_t nn, double* __restrict r1_ptr, double* __restrict r2_ptr, double* __restrict r3_ptr) {
  double r1 = 0.0;
  double r2 = 0.0;
  double r3 = 0.0;
  for (uint32_t uii = 0; uii != nn; ++uii) {
    const double dxx = bb[uii];
    const double dyy = dxx * vv[uii];
    r1 += dxx * dyy;
    r2 += a1[uii] * dyy;
    r3 += a2[uii] * dyy;
  }
  *r1_ptr = r1;
  *r2_ptr = r2;
  *r3_ptr = r3;
}
#endif

// Product of the likelihoods with exponents tracked separately, then one log.
double ComputeLoglikD(const double* yy, const double* pp, uint32_t sample_ct) {
  const uint64_t kMantMask = (1LLU << 52) - 1;
  const uint64_t kOneBits = 0x3ff0000000000000LLU;
  double accs[4] = {1.0, 1.0, 1.0, 1.0};
  uint64_t biased_expo_sums[4] = {0, 0, 0, 0};
  for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
    const double new_pi = pp[sample_idx];
    const uint32_t is_case = (yy[sample_idx] != 0.0);
    const uint64_t pi_bits = float64bits(new_pi);
    const uint64_t ctrl_bits = float64bits(1.0 - new_pi);
    // Bitwise select, as gcc turns a ternary here into an unpredictable branch
    const uint64_t case_mask = -S_CAST(uint64_t, is_case);
    const uint64_t qbits = (pi_bits & case_mask) | (ctrl_bits & (~case_mask));
    const uint64_t biased_expo = qbits >> 52;
    if (!biased_expo) {
      // plink2 application code is allowed to treat denormals as zero (see
      // flush_denormals()).
      return -INFINITY_D;
    }
    const uint32_t acc_idx = sample_idx & 3;
    const double qterm = float64frombits(qbits);
    // accs[acc_idx] is in [1, 2) and qterm is in (0, 1].  So it's safe to take
    // this product without manipulating qterm's exponent, as long as we then
    // update the product's exponent.
    const uint64_t prod_bits = float64bits(accs[acc_idx] * qterm);
    biased_expo_sums[acc_idx] += prod_bits >> 52;
    accs[acc_idx] = float64frombits((prod_bits & kMantMask) | kOneBits);
  }
  const int64_t expo_sum = S_CAST(int64_t, biased_expo_sums[0] + biased_expo_sums[1] + biased_expo_sums[2] + biased_expo_sums[3]) - 1023LL * sample_ct;
  return log((accs[0] * accs[1]) * (accs[2] * accs[3])) + S_CAST(double, expo_sum) * kLn2;
}

BoolErr ComputeLoglikCheckedD(const double* yy, const double* pp, uint32_t sample_ct, double* loglik_ptr) {
  for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
    const double new_pi = pp[sample_idx];
    // Imitate logistf stopping condition.
    if ((new_pi == 0.0) || (new_pi == 1.0)) {
      return 1;
    }
  }
  *loglik_ptr = ComputeLoglikD(yy, pp, sample_ct);
  return 0;
}

void ComputeHessianD(const double* mm, const double* vv, uint32_t col_ct, uint32_t row_ct, double* __restrict dest) {
  const uintptr_t col_ctav = RoundUpPow2(col_ct, kDoublePerDVec);
  const uintptr_t row_ctav = RoundUpPow2(row_ct, kDoublePerDVec);
  const uintptr_t row_ctavp1 = row_ctav + 1;
  if (row_ct > 3) {
    const uint32_t row_ctm3 = row_ct - 3;
    for (uint32_t row_idx = 0; row_idx < row_ctm3; row_idx += 3) {
      const double* mm_cur = &(mm[row_idx * col_ctav]);
      ComputeTwoDiagTripleProductD(mm_cur, &(mm_cur[col_ctav]), vv, col_ct, &(dest[row_idx * row_ctavp1]), &(dest[(row_idx + 1) * row_ctavp1 - 1]), &(dest[(row_idx + 1) * row_ctavp1]));
      ComputeTwoPlusOneTripleProductD(&(mm_cur[2 * col_ctav]), &(mm_cur[col_ctav]), mm_cur, vv, col_ct, &(dest[(row_idx + 2) * row_ctavp1]), &(dest[(row_idx + 2) * row_ctavp1 - 1]), &(dest[(row_idx + 2) * row_ctavp1 - 2]));
      for (uint32_t row_idx2 = row_idx + 3; row_idx2 != row_ct; ++row_idx2) {
        ComputeThreeTripleProductD(&(mm[row_idx2 * col_ctav]), mm_cur, &(mm_cur[col_ctav]), &(mm_cur[2 * col_ctav]), vv, col_ct, &(dest[row_idx2 * row_ctav + row_idx]), &(dest[row_idx2 * row_ctav + row_idx + 1]), &(dest[row_idx2 * row_ctav + row_idx + 2]));
      }
    }
  }
  switch (row_ct % 3) {
  case 0:
    ComputeTwoPlusOneTripleProductD(&(mm[(row_ct - 3) * col_ctav]), &(mm[(row_ct - 2) * col_ctav]), &(mm[(row_ct - 1) * col_ctav]), vv, col_ct, &(dest[(row_ct - 3) * row_ctavp1]), &(dest[(row_ct - 2) * row_ctavp1 - 1]), &(dest[(row_ct - 1) * row_ctavp1 - 2]));
    // fall through
  case 2:
    ComputeTwoDiagTripleProductD(&(mm[(row_ct - 2) * col_ctav]), &(mm[(row_ct - 1) * col_ctav]), vv, col_ct, &(dest[(row_ct - 2) * row_ctavp1]), &(dest[(row_ct - 1) * row_ctavp1 - 1]), &(dest[(row_ct - 1) * row_ctavp1]));
    break;
  case 1:
    dest[(row_ct - 1) * row_ctavp1] = TripleProductD(&(mm[(row_ct - 1) * col_ctav]), &(mm[(row_ct - 1) * col_ctav]), vv, col_ct);
  }
}

void CholeskyDecompositionD(const double* aa, uint32_t predictor_ct, double* __restrict ll) {
  const uintptr_t predictor_ctav = RoundUpPow2(predictor_ct, kDoublePerDVec);
  const uintptr_t predictor_ctavp1 = predictor_ctav + 1;
  const double* aa_diag_elem_ptr = aa;
  double* cur_ll_row = ll;
  for (uint32_t row_idx = 0; row_idx != predictor_ct; ++row_idx) {
    double dxx = *aa_diag_elem_ptr;
    for (uint32_t col_idx = 0; col_idx != row_idx; ++col_idx) {
      const double dyy = cur_ll_row[col_idx];
      dxx -= dyy * dyy;
    }
    double dyy;
    if (dxx >= 0.0) {
      dyy = sqrt(dxx);
    } else {
      dyy = 1e-14;
    }
    cur_ll_row[row_idx] = dyy;
    dyy = 1.0 / dyy;  // now 1.0 / L[j][j]
    const double* aa_col_iter = aa_diag_elem_ptr;
    double* cur_ll_row2 = cur_ll_row;
    for (uint32_t row_idx2 = row_idx + 1; row_idx2 != predictor_ct; ++row_idx2) {
      aa_col_iter = &(aa_col_iter[predictor_ctav]);
      double dxx2 = *aa_col_iter;
      cur_ll_row2 = &(cur_ll_row2[predictor_ctav]);
      for (uint32_t col_idx = 0; col_idx != row_idx; ++col_idx) {
        dxx2 -= cur_ll_row[col_idx] * cur_ll_row2[col_idx];
      }
      cur_ll_row2[row_idx] = dxx2 * dyy;
    }
    aa_diag_elem_ptr = &(aa_diag_elem_ptr[predictor_ctavp1]);
    cur_ll_row = &(cur_ll_row[predictor_ctav]);
  }
}

void SolveLinearSystemD(const double* ll, const double* yy, uint32_t predictor_ct, double* __restrict xx) {
  const uintptr_t predictor_ctav = RoundUpPow2(predictor_ct, kDoublePerDVec);
  {
    const double* cur_ll_row = ll;
    for (uint32_t row_idx = 0; row_idx != predictor_ct; ++row_idx) {
      double dxx = yy[row_idx];
      for (uint32_t col_idx = 0; col_idx != row_idx; ++col_idx) {
        dxx -= cur_ll_row[col_idx] * xx[col_idx];
      }
      xx[row_idx] = dxx / cur_ll_row[row_idx];
      cur_ll_row = &(cur_ll_row[predictor_ctav]);
    }
  }
  for (uint32_t col_idx = predictor_ct; col_idx; ) {
    double* xx_stop = &(xx[--col_idx]);
    double dxx = *xx_stop;
    const double* ll_col_iter = &(ll[(predictor_ct - 1) * predictor_ctav + col_idx]);
    for (double* xx_iter = &(xx[predictor_ct - 1]); xx_iter != xx_stop; --xx_iter) {
      dxx -= (*ll_col_iter) * (*xx_iter);
      ll_col_iter -= predictor_ctav;
    }
    *xx_stop = dxx / (*ll_col_iter);
  }
}

// ---- categorical-covariate structure ----
//
// A categorical covariate with L dummy columns has, for each sample, at most
// one dummy "on".  After rescaling, dummy d's column is
//   x_d[i] = b_d + a_d * [level[i] == d + 1],
// with b_d = val0 and a_d = val1 - val0.  So every Hessian/gradient entry
// involving dummy columns can be computed from per-level sums gathered in one
// pass over the samples, instead of one pass per dummy (or per dummy pair):
//   sum_i w_i x_d[i] y[i] = b_d * sum_i w_i y[i] + a_d * sum_{i in level d+1} w_i y[i].



// Number of a sample set's dummy columns that survive --parameters (whose
// covariate parameters start at index 2 + domdev_third).  Assumes no local
// covariates.
uint32_t CatKeptDummyCt(const CatCovarLayout* cl, const uintptr_t* parameter_subset, uint32_t domdev_third) {
  if (!parameter_subset) {
    return cl->dummy_ct;
  }
  uint32_t kept_ct = 0;
  for (uint32_t family_idx = 0; family_idx != cl->family_ct; ++family_idx) {
    const uint32_t param_start = 2 + domdev_third + cl->first_covar_idxs[family_idx];
    kept_ct += PopcountBitRange(parameter_subset, param_start, param_start + cl->dummy_cts[family_idx]);
  }
  return kept_ct;
}

// Doubles needed by CatWorkInit() etc., followed by CatSet's val0s/val1s
// (see CatSetDoubles()).
uintptr_t CatScratchDoubleCt(const CatCovarLayout* cl, uint32_t max_predictor_ct, uint32_t kept_dummy_ct, uint32_t sample_ct) {
  const uintptr_t sample_ctav = RoundUpPow2(sample_ct, kDoublePerDVec);
  const uintptr_t max_dense_ct = max_predictor_ct - kept_dummy_ct;
  const uintptr_t max_dense_ctav = RoundUpPow2(max_dense_ct, kDoublePerDVec);
  uintptr_t ct = (max_predictor_ct + 1) / 2;  // dense_idxs
  ct += max_dense_ct * sample_ctav + kDoublePerDVec;  // + alignment slack
  ct += max_dense_ct * max_dense_ctav;
  ct += max_dense_ctav;
  // (upper bounds; --parameters may shrink the families)
  for (uint32_t family_idx = 0; family_idx != cl->family_ct; ++family_idx) {
    const uintptr_t lp1 = cl->dummy_cts[family_idx] + 1;
    ct += (max_dense_ct + 2) * lp1;
    for (uint32_t family_idx2 = family_idx + 1; family_idx2 != cl->family_ct; ++family_idx2) {
      ct += lp1 * (cl->dummy_cts[family_idx2] + 1);
    }
  }
  // CatWork extra buffers
  const uintptr_t max_predictor_ctav = RoundUpPow2(max_predictor_ct, kDoublePerDVec);
  ct += 5 * sample_ctav + max_predictor_ct * max_predictor_ctav + 2 * max_predictor_ctav + max_dense_ct * sample_ctav + 4 * kDoublePerDVec;
  return ct + 2 * S_CAST(uintptr_t, cl->dummy_ct);
}


// CatSet uint32s: 5 * family_ct + dummy_ct, plus family_ct * sample_ct levels.
uintptr_t CatU32Ct(const CatCovarLayout* cl, uint32_t sample_ct) {
  return 5 * S_CAST(uintptr_t, cl->family_ct) + cl->dummy_ct + S_CAST(uintptr_t, cl->family_ct) * sample_ct;
}

// Extra per-thread workspace for GlmLogisticThreadD()'s categorical path, for
// one sample set.
uintptr_t CatWorkspaceBytes(const CatCovarLayout* cl, const uintptr_t* parameter_subset, uint32_t domdev_third, uint32_t max_predictor_ct, uint32_t sample_ct) {
  if ((!cl) || (!cl->family_ct)) {
    return 0;
  }
  const uint32_t kept_dummy_ct = CatKeptDummyCt(cl, parameter_subset, domdev_third);
  return RoundUpPow2(CatScratchDoubleCt(cl, max_predictor_ct, kept_dummy_ct, sample_ct) * sizeof(double), kCacheline) + RoundUpPow2(CatU32Ct(cl, sample_ct) * sizeof(int32_t), kCacheline);
}


// covar_param_start: --parameters index of the first covariate (2 +
// domdev_third).  pred_base: predictor row of the first covariate (2 +
// domdev_third - main_omitted).  This mirrors how the logistic threads fill
// the covariate rows.  round_to_float should be set for single precision.
static void CatSetInit(const CatCovarLayout* cl, const uintptr_t* parameter_subset, uint32_t covar_param_start, uint32_t pred_base, uint32_t round_to_float, double* dbl_buf, uint32_t* u32_buf, CatSet* cs) {
  const uint32_t orig_family_ct = cl->family_ct;
  cs->orig_family_idxs = u32_buf;
  cs->pred_starts = &(u32_buf[orig_family_ct]);
  cs->dummy_cts = &(u32_buf[2 * orig_family_ct]);
  cs->remap_offsets = &(u32_buf[3 * orig_family_ct]);
  cs->remaps = &(u32_buf[4 * orig_family_ct]);
  cs->level_buf = &(u32_buf[5 * orig_family_ct + cl->dummy_ct]);
  cs->val0s = dbl_buf;
  cs->val1s = &(dbl_buf[cl->dummy_ct]);
  uint32_t copy_needed = 0;
  uint32_t row = pred_base;
  uint32_t covar_idx = 0;
  uint32_t family_ct = 0;
  uint32_t orig_dummy_base = 0;
  uint32_t kept_dummy_base = 0;
  uint32_t remap_offset = 0;
  for (uint32_t orig_family_idx = 0; orig_family_idx != orig_family_ct; ++orig_family_idx) {
    const uint32_t first_covar_idx = cl->first_covar_idxs[orig_family_idx];
    for (; covar_idx != first_covar_idx; ++covar_idx) {
      row += (!parameter_subset) || IsSet(parameter_subset, covar_param_start + covar_idx);
    }
    const uint32_t orig_dummy_ct = cl->dummy_cts[orig_family_idx];
    uint32_t* remap = &(cs->remaps[remap_offset]);
    remap[0] = 0;
    const uint32_t pred_start = row;
    uint32_t kept_ct = 0;
    for (uint32_t dummy_idx = 0; dummy_idx != orig_dummy_ct; ++dummy_idx) {
      if ((!parameter_subset) || IsSet(parameter_subset, covar_param_start + first_covar_idx + dummy_idx)) {
        double val0 = cl->val0s[orig_dummy_base + dummy_idx];
        double val1 = cl->val1s[orig_dummy_base + dummy_idx];
        if (round_to_float) {
          // match the single-precision covariate matrix exactly
          val0 = S_CAST(double, S_CAST(float, val0));
          val1 = S_CAST(double, S_CAST(float, val1));
        }
        cs->val0s[kept_dummy_base + kept_ct] = val0;
        cs->val1s[kept_dummy_base + kept_ct] = val1;
        ++kept_ct;
        remap[dummy_idx + 1] = kept_ct;
        ++row;
      } else {
        remap[dummy_idx + 1] = 0;
      }
    }
    covar_idx = first_covar_idx + orig_dummy_ct;
    orig_dummy_base += orig_dummy_ct;
    if (kept_ct != orig_dummy_ct) {
      copy_needed = 1;
    }
    if (!kept_ct) {
      continue;
    }
    cs->orig_family_idxs[family_ct] = orig_family_idx;
    cs->pred_starts[family_ct] = pred_start;
    cs->dummy_cts[family_ct] = kept_ct;
    cs->remap_offsets[family_ct] = remap_offset;
    remap_offset += orig_dummy_ct + 1;
    kept_dummy_base += kept_ct;
    ++family_ct;
  }
  cs->family_ct = family_ct;
  cs->copy_needed = copy_needed;
}

// Fills *cat_pl for one regression on the samples in sample_nm (the sample
// set minus missing_ct samples).
static void CatSetVariantLayout(const CatCovarLayout* cl, const CatSet* cs, const uintptr_t* sample_nm, uint32_t sample_ct, uint32_t missing_ct, double* scratch, CatPredLayout* cat_pl) {
  const uint32_t nm_sample_ct = sample_ct - missing_ct;
  if (missing_ct || cs->copy_needed) {
    for (uint32_t family_idx = 0; family_idx != cs->family_ct; ++family_idx) {
      const uint32_t* src = &(cl->levels[cs->orig_family_idxs[family_idx] * S_CAST(uintptr_t, sample_ct)]);
      const uint32_t* remap = &(cs->remaps[cs->remap_offsets[family_idx]]);
      uint32_t* dst = &(cs->level_buf[family_idx * S_CAST(uintptr_t, nm_sample_ct)]);
      if (missing_ct) {
        uintptr_t sample_midx_base = 0;
        uintptr_t sample_nm_bits = sample_nm[0];
        for (uint32_t sample_idx = 0; sample_idx != nm_sample_ct; ++sample_idx) {
          const uintptr_t sample_midx = BitIter1(sample_nm, &sample_midx_base, &sample_nm_bits);
          dst[sample_idx] = remap[src[sample_midx]];
        }
      } else {
        for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
          dst[sample_idx] = remap[src[sample_idx]];
        }
      }
    }
    cat_pl->levels = cs->level_buf;
    cat_pl->level_stride = nm_sample_ct;
  } else {
    cat_pl->levels = cl->levels;
    cat_pl->level_stride = sample_ct;
  }
  cat_pl->family_ct = cs->family_ct;
  cat_pl->pred_starts = cs->pred_starts;
  cat_pl->dummy_cts = cs->dummy_cts;
  cat_pl->val0s = cs->val0s;
  cat_pl->val1s = cs->val1s;
  cat_pl->scratch = scratch;
}

static void CatWorkInit(const CatPredLayout* cat, const double* xx, uint32_t sample_ct, uint32_t predictor_ct, CatWork* cw) {
  const uintptr_t sample_ctav = RoundUpPow2(sample_ct, kDoublePerDVec);
  double* scratch = cat->scratch;
  cw->dense_idxs = R_CAST(uint32_t*, scratch);
  scratch = &(scratch[(predictor_ct + 1) / 2]);
  // mark dummy predictors
  uint32_t dense_ct = 0;
  {
    uint32_t family_idx = 0;
    for (uint32_t pred_idx = 0; pred_idx != predictor_ct; ) {
      if ((family_idx != cat->family_ct) && (pred_idx == cat->pred_starts[family_idx])) {
        pred_idx += cat->dummy_cts[family_idx];
        ++family_idx;
        continue;
      }
      cw->dense_idxs[dense_ct++] = pred_idx;
      ++pred_idx;
    }
  }
  const uint32_t dense_ctav = RoundUpPow2(dense_ct, kDoublePerDVec);
  cw->dense_ct = dense_ct;
  cw->dense_ctav = dense_ctav;
  // keep the gathered rows vector-aligned
  scratch = R_CAST(double*, RoundUpPow2(R_CAST(uintptr_t, scratch), kBytesPerDVec));
  cw->dense_xx = scratch;
  scratch = &(scratch[dense_ct * sample_ctav]);
  cw->dense_hh = scratch;
  scratch = &(scratch[dense_ct * dense_ctav]);
  cw->dense_vec = scratch;
  scratch = &(scratch[dense_ctav]);
  cw->level_sums = scratch;
  for (uint32_t family_idx = 0; family_idx != cat->family_ct; ++family_idx) {
    scratch = &(scratch[(dense_ct + 2) * (cat->dummy_cts[family_idx] + 1)]);
  }
  cw->joint_sums = scratch;
  for (uint32_t family_idx = 0; family_idx != cat->family_ct; ++family_idx) {
    const uintptr_t lp1 = cat->dummy_cts[family_idx] + 1;
    for (uint32_t family_idx2 = family_idx + 1; family_idx2 != cat->family_ct; ++family_idx2) {
      scratch = &(scratch[lp1 * (cat->dummy_cts[family_idx2] + 1)]);
    }
  }
  scratch = R_CAST(double*, RoundUpPow2(R_CAST(uintptr_t, scratch), kBytesPerDVec));
  for (uint32_t uii = 0; uii != 5; ++uii) {
    cw->nbufs[uii] = scratch;
    scratch = &(scratch[sample_ctav]);
  }
  const uintptr_t predictor_ctav = RoundUpPow2(predictor_ct, kDoublePerDVec);
  cw->kk_buf = scratch;
  scratch = &(scratch[predictor_ct * predictor_ctav]);
  cw->kvecs[0] = scratch;
  scratch = &(scratch[predictor_ctav]);
  cw->kvecs[1] = scratch;
  scratch = &(scratch[predictor_ctav]);
  cw->nk_buf = scratch;
  if (xx) {
    for (uint32_t dense_idx = 0; dense_idx != dense_ct; ++dense_idx) {
      memcpy(&(cw->dense_xx[dense_idx * sample_ctav]), &(xx[cw->dense_idxs[dense_idx] * sample_ctav]), sample_ctav * sizeof(double));
    }
  }
}

// Single-precision version: the dense predictor rows are gathered into double
// precision, and the per-iteration computations below are done in double
// precision.
static void CatWorkInitFromF(const CatPredLayout* cat, const float* xx, uint32_t sample_ct, uint32_t predictor_ct, CatWork* cw) {
  CatWorkInit(cat, nullptr, sample_ct, predictor_ct, cw);
  const uintptr_t sample_ctav = RoundUpPow2(sample_ct, kDoublePerDVec);
  const uintptr_t sample_ctavf = RoundUpPow2(sample_ct, kFloatPerFVec);
  for (uint32_t dense_idx = 0; dense_idx != cw->dense_ct; ++dense_idx) {
    const float* src = &(xx[cw->dense_idxs[dense_idx] * sample_ctavf]);
    double* dst = &(cw->dense_xx[dense_idx * sample_ctav]);
    for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
      dst[sample_idx] = S_CAST(double, src[sample_idx]);
    }
    ZeroDArr(sample_ctav - sample_ct, &(dst[sample_ct]));
  }
}

static inline void CatSetLower(uintptr_t stride, uint32_t pred_idx1, uint32_t pred_idx2, double val, double* hh) {
  if (pred_idx1 < pred_idx2) {
    const uint32_t tmp = pred_idx1;
    pred_idx1 = pred_idx2;
    pred_idx2 = tmp;
  }
  hh[pred_idx1 * stride + pred_idx2] = val;
}

// Fills the lower triangle of hh = X^T diag(ww) X (row stride
// RoundUpPow2(predictor_ct, kDoublePerDVec)), like ComputeHessianD().
static void CatHessian(const CatPredLayout* cat, CatWork* cw, const double* ww, uint32_t sample_ct, uint32_t predictor_ct, double* hh) {
  const uintptr_t sample_ctav = RoundUpPow2(sample_ct, kDoublePerDVec);
  const uintptr_t stride = RoundUpPow2(predictor_ct, kDoublePerDVec);
  const uint32_t dense_ct = cw->dense_ct;
  const uint32_t dense_ctav = cw->dense_ctav;
  const uint32_t* dense_idxs = cw->dense_idxs;
  const double* dense_xx = cw->dense_xx;
  ComputeHessianD(dense_xx, ww, sample_ct, dense_ct, cw->dense_hh);
  for (uint32_t dense_idx1 = 0; dense_idx1 != dense_ct; ++dense_idx1) {
    const double* hh_row = &(cw->dense_hh[dense_idx1 * dense_ctav]);
    for (uint32_t dense_idx2 = 0; dense_idx2 <= dense_idx1; ++dense_idx2) {
      CatSetLower(stride, dense_idxs[dense_idx1], dense_idxs[dense_idx2], hh_row[dense_idx2], hh);
    }
  }
  double wsum = 0.0;
  for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
    wsum += ww[sample_idx];
  }
  // Per family: rows 0..dense_ct-1 of level_sums are sum_{level} w*x_dense,
  // row dense_ct is sum_{level} w.
  double* level_sums_iter = cw->level_sums;
  const double* val0s = cat->val0s;
  const double* val1s = cat->val1s;
  for (uint32_t family_idx = 0; family_idx != cat->family_ct; ++family_idx) {
    const uint32_t dummy_ct = cat->dummy_cts[family_idx];
    const uint32_t lp1 = dummy_ct + 1;
    const uint32_t pred_start = cat->pred_starts[family_idx];
    const uint32_t* levels = &(cat->levels[family_idx * cat->level_stride]);
    double* sums = level_sums_iter;
    ZeroDArr((dense_ct + 1) * lp1, sums);
    double* wsums = &(sums[dense_ct * lp1]);
    for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
      const uint32_t level = levels[sample_idx];
      const double cur_w = ww[sample_idx];
      wsums[level] += cur_w;
      const double* xx_col = &(dense_xx[sample_idx]);
      double* sums_col = &(sums[level]);
      for (uint32_t dense_idx = 0; dense_idx != dense_ct; ++dense_idx) {
        sums_col[dense_idx * lp1] += cur_w * xx_col[dense_idx * sample_ctav];
      }
    }
    // dense x dummy
    for (uint32_t dense_idx = 0; dense_idx != dense_ct; ++dense_idx) {
      const double* cur_sums = &(sums[dense_idx * lp1]);
      double tot = 0.0;
      for (uint32_t level = 0; level != lp1; ++level) {
        tot += cur_sums[level];
      }
      for (uint32_t dummy_idx = 0; dummy_idx != dummy_ct; ++dummy_idx) {
        const double bb = val0s[dummy_idx];
        const double aa = val1s[dummy_idx] - bb;
        CatSetLower(stride, pred_start + dummy_idx, dense_idxs[dense_idx], bb * tot + aa * cur_sums[dummy_idx + 1], hh);
      }
    }
    // dummy x dummy, same family
    for (uint32_t dummy_idx1 = 0; dummy_idx1 != dummy_ct; ++dummy_idx1) {
      const double bb1 = val0s[dummy_idx1];
      const double aa1 = val1s[dummy_idx1] - bb1;
      const double w1 = wsums[dummy_idx1 + 1];
      double* hh_row = &(hh[(pred_start + dummy_idx1) * stride + pred_start]);
      for (uint32_t dummy_idx2 = 0; dummy_idx2 < dummy_idx1; ++dummy_idx2) {
        const double bb2 = val0s[dummy_idx2];
        const double aa2 = val1s[dummy_idx2] - bb2;
        hh_row[dummy_idx2] = bb1 * bb2 * wsum + bb1 * aa2 * wsums[dummy_idx2 + 1] + aa1 * bb2 * w1;
      }
      hh_row[dummy_idx1] = bb1 * bb1 * wsum + (2 * bb1 + aa1) * aa1 * w1;
    }
    level_sums_iter = &(level_sums_iter[(dense_ct + 2) * lp1]);
    val0s = &(val0s[dummy_ct]);
    val1s = &(val1s[dummy_ct]);
  }
  // dummy x dummy, different families
  if (cat->family_ct > 1) {
    double* joint_iter = cw->joint_sums;
    const double* fam_val0s = cat->val0s;
    const double* fam_val1s = cat->val1s;
    const double* fam_sums = cw->level_sums;
    for (uint32_t family_idx1 = 0; family_idx1 != cat->family_ct; ++family_idx1) {
      const uint32_t l1 = cat->dummy_cts[family_idx1];
      const uint32_t lp1_1 = l1 + 1;
      const uint32_t* levels1 = &(cat->levels[family_idx1 * cat->level_stride]);
      const double* wsums1 = &(fam_sums[dense_ct * lp1_1]);
      const double* fam2_val0s = &(fam_val0s[l1]);
      const double* fam2_val1s = &(fam_val1s[l1]);
      const double* fam2_sums = &(fam_sums[(dense_ct + 2) * lp1_1]);
      for (uint32_t family_idx2 = family_idx1 + 1; family_idx2 != cat->family_ct; ++family_idx2) {
        const uint32_t l2 = cat->dummy_cts[family_idx2];
        const uint32_t lp1_2 = l2 + 1;
        const uint32_t* levels2 = &(cat->levels[family_idx2 * cat->level_stride]);
        const double* wsums2 = &(fam2_sums[dense_ct * lp1_2]);
        double* joint = joint_iter;
        ZeroDArr(lp1_1 * lp1_2, joint);
        for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
          joint[levels1[sample_idx] * lp1_2 + levels2[sample_idx]] += ww[sample_idx];
        }
        for (uint32_t dummy_idx1 = 0; dummy_idx1 != l1; ++dummy_idx1) {
          const double bb1 = fam_val0s[dummy_idx1];
          const double aa1 = fam_val1s[dummy_idx1] - bb1;
          const double w1 = wsums1[dummy_idx1 + 1];
          const double* joint_row = &(joint[(dummy_idx1 + 1) * lp1_2 + 1]);
          for (uint32_t dummy_idx2 = 0; dummy_idx2 != l2; ++dummy_idx2) {
            const double bb2 = fam2_val0s[dummy_idx2];
            const double aa2 = fam2_val1s[dummy_idx2] - bb2;
            CatSetLower(stride, cat->pred_starts[family_idx1] + dummy_idx1, cat->pred_starts[family_idx2] + dummy_idx2, bb1 * bb2 * wsum + bb1 * aa2 * wsums2[dummy_idx2 + 1] + aa1 * bb2 * w1 + aa1 * aa2 * joint_row[dummy_idx2], hh);
          }
        }
        joint_iter = &(joint_iter[lp1_1 * lp1_2]);
        fam2_val0s = &(fam2_val0s[l2]);
        fam2_val1s = &(fam2_val1s[l2]);
        fam2_sums = &(fam2_sums[(dense_ct + 2) * lp1_2]);
      }
      fam_val0s = &(fam_val0s[l1]);
      fam_val1s = &(fam_val1s[l1]);
      fam_sums = &(fam_sums[(dense_ct + 2) * lp1_1]);
    }
  }
}

// grad = X^T rr
static void CatGrad(const CatPredLayout* cat, CatWork* cw, const double* rr, uint32_t sample_ct, double* grad) {
  const uintptr_t sample_ctav = RoundUpPow2(sample_ct, kDoublePerDVec);
  const uint32_t dense_ct = cw->dense_ct;
  ColMajorVectorMatrixMultiplyStrided(rr, cw->dense_xx, sample_ct, sample_ctav, dense_ct, cw->dense_vec);
  for (uint32_t dense_idx = 0; dense_idx != dense_ct; ++dense_idx) {
    grad[cw->dense_idxs[dense_idx]] = cw->dense_vec[dense_idx];
  }
  double rsum = 0.0;
  for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
    rsum += rr[sample_idx];
  }
  const double* val0s = cat->val0s;
  const double* val1s = cat->val1s;
  double* rsums = cw->level_sums;  // reuse; CatHessian() repopulates
  for (uint32_t family_idx = 0; family_idx != cat->family_ct; ++family_idx) {
    const uint32_t dummy_ct = cat->dummy_cts[family_idx];
    const uint32_t* levels = &(cat->levels[family_idx * cat->level_stride]);
    ZeroDArr(dummy_ct + 1, rsums);
    for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
      rsums[levels[sample_idx]] += rr[sample_idx];
    }
    const uint32_t pred_start = cat->pred_starts[family_idx];
    for (uint32_t dummy_idx = 0; dummy_idx != dummy_ct; ++dummy_idx) {
      const double bb = val0s[dummy_idx];
      grad[pred_start + dummy_idx] = bb * rsum + (val1s[dummy_idx] - bb) * rsums[dummy_idx + 1];
    }
    val0s = &(val0s[dummy_ct]);
    val1s = &(val1s[dummy_ct]);
  }
}

// eta = X coef.  Trailing elements of eta are left untouched (the caller keeps
// them zeroed).
static void CatEta(const CatPredLayout* cat, CatWork* cw, const double* coef, uint32_t sample_ct, double* eta) {
  const uintptr_t sample_ctav = RoundUpPow2(sample_ct, kDoublePerDVec);
  const uint32_t dense_ct = cw->dense_ct;
  for (uint32_t dense_idx = 0; dense_idx != dense_ct; ++dense_idx) {
    cw->dense_vec[dense_idx] = coef[cw->dense_idxs[dense_idx]];
  }
  ColMajorMatrixVectorMultiplyStrided(cw->dense_xx, cw->dense_vec, sample_ct, sample_ctav, dense_ct, eta);
  const double* val0s = cat->val0s;
  const double* val1s = cat->val1s;
  double* level_effects = cw->level_sums;
  for (uint32_t family_idx = 0; family_idx != cat->family_ct; ++family_idx) {
    const uint32_t dummy_ct = cat->dummy_cts[family_idx];
    const uint32_t pred_start = cat->pred_starts[family_idx];
    const uint32_t* levels = &(cat->levels[family_idx * cat->level_stride]);
    double base = 0.0;
    level_effects[0] = 0.0;
    for (uint32_t dummy_idx = 0; dummy_idx != dummy_ct; ++dummy_idx) {
      const double cur_coef = coef[pred_start + dummy_idx];
      base += val0s[dummy_idx] * cur_coef;
      level_effects[dummy_idx + 1] = (val1s[dummy_idx] - val0s[dummy_idx]) * cur_coef;
    }
    for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
      eta[sample_idx] += base + level_effects[levels[sample_idx]];
    }
    val0s = &(val0s[dummy_ct]);
    val1s = &(val1s[dummy_ct]);
  }
}
// Single-precision wrappers (see CatWorkInitFromF()).  ww/rr/coef/eta use
// float vectors; hh has the usual float layout (row stride
// RoundUpPow2(predictor_ct, kFloatPerFVec), lower triangle filled).
static void CatHessianF(const CatPredLayout* cat, CatWork* cw, const float* ww, uint32_t sample_ct, uint32_t predictor_ct, float* hh) {
  const uintptr_t sample_ctav = RoundUpPow2(sample_ct, kDoublePerDVec);
  double* wd = cw->nbufs[0];
  for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
    wd[sample_idx] = S_CAST(double, ww[sample_idx]);
  }
  ZeroDArr(sample_ctav - sample_ct, &(wd[sample_ct]));
  const uintptr_t stride_d = RoundUpPow2(predictor_ct, kDoublePerDVec);
  const uintptr_t stride_f = RoundUpPow2(predictor_ct, kFloatPerFVec);
  CatHessian(cat, cw, wd, sample_ct, predictor_ct, cw->kk_buf);
  for (uint32_t row_idx = 0; row_idx != predictor_ct; ++row_idx) {
    const double* src = &(cw->kk_buf[row_idx * stride_d]);
    float* dst = &(hh[row_idx * stride_f]);
    for (uint32_t col_idx = 0; col_idx <= row_idx; ++col_idx) {
      dst[col_idx] = S_CAST(float, src[col_idx]);
    }
  }
}

static void CatGradF(const CatPredLayout* cat, CatWork* cw, const float* rr, uint32_t sample_ct, uint32_t predictor_ct, float* grad) {
  const uintptr_t sample_ctav = RoundUpPow2(sample_ct, kDoublePerDVec);
  double* rd = cw->nbufs[0];
  for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
    rd[sample_idx] = S_CAST(double, rr[sample_idx]);
  }
  ZeroDArr(sample_ctav - sample_ct, &(rd[sample_ct]));
  double* gd = cw->kvecs[0];
  CatGrad(cat, cw, rd, sample_ct, gd);
  for (uint32_t pred_idx = 0; pred_idx != predictor_ct; ++pred_idx) {
    grad[pred_idx] = S_CAST(float, gd[pred_idx]);
  }
}

static void CatEtaF(const CatPredLayout* cat, CatWork* cw, const float* coef, uint32_t sample_ct, uint32_t predictor_ct, float* eta) {
  double* cd = cw->kvecs[0];
  for (uint32_t pred_idx = 0; pred_idx != predictor_ct; ++pred_idx) {
    cd[pred_idx] = S_CAST(double, coef[pred_idx]);
  }
  double* ed = cw->nbufs[0];
  CatEta(cat, cw, cd, sample_ct, ed);
  for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
    eta[sample_idx] = S_CAST(float, ed[sample_idx]);
  }
}

// Firth hat-matrix diagonal h[i] = v[i] x_i^T M x_i, with M the inverse
// information matrix (full symmetric, row stride
// RoundUpPow2(predictor_ct, kDoublePerDVec)).  Writing
//   x_i = d_i + c + sum_f a_{f,l} e_{f,l}
// (d_i: dense entries; c: every dummy's val0 at its position; e_{f,l}: unit
// vector at family f's active dummy l, if any, with a = val1 - val0):
//   x_i^T M x_i = d_i^T M d_i + 2 d_i^T (M c) + c^T M c
//                 + 2 sum_f a_{f,l} (M_{(f,l),.} d_i + (M c)_{(f,l)})
//                 + sum_{f,g} a_{f,l} a_{g,m} M_{(f,l),(g,m)}.
// vv, pp, yy are double vectors; fills hdiag and the score weights
// ww[i] = (y[i] - p[i]) + h[i] (0.5 - p[i]) (tau = 0.5).
static void CatFirthHdiagWeights(const CatPredLayout* cat, CatWork* cw, const double* mm, const double* yy, const double* pp, const double* vv, uint32_t sample_ct, uint32_t predictor_ct, double* hdiag, double* ww) {
  const uintptr_t sample_ctav = RoundUpPow2(sample_ct, kDoublePerDVec);
  const uintptr_t stride = RoundUpPow2(predictor_ct, kDoublePerDVec);
  const uint32_t dense_ct = cw->dense_ct;
  const uint32_t dense_ctav = cw->dense_ctav;
  const uint32_t* dense_idxs = cw->dense_idxs;
  const double* dense_xx = cw->dense_xx;
  const uint32_t family_ct = cat->family_ct;
  // M_dd (dense x dense block), reusing dense_hh
  double* mdd = cw->dense_hh;
  for (uint32_t dense_idx1 = 0; dense_idx1 != dense_ct; ++dense_idx1) {
    const double* mm_row = &(mm[dense_idxs[dense_idx1] * stride]);
    double* mdd_row = &(mdd[dense_idx1 * dense_ctav]);
    for (uint32_t dense_idx2 = 0; dense_idx2 != dense_ct; ++dense_idx2) {
      mdd_row[dense_idx2] = mm_row[dense_idxs[dense_idx2]];
    }
    ZeroDArr(dense_ctav - dense_ct, &(mdd_row[dense_ct]));
  }
  // mc = M c, cmc = c^T M c
  double* mc = cw->kvecs[1];
  ZeroDArr(predictor_ct, mc);
  {
    const double* val0s = cat->val0s;
    for (uint32_t family_idx = 0; family_idx != family_ct; ++family_idx) {
      const uint32_t pred_start = cat->pred_starts[family_idx];
      const uint32_t dummy_ct = cat->dummy_cts[family_idx];
      for (uint32_t dummy_idx = 0; dummy_idx != dummy_ct; ++dummy_idx) {
        const double cval = val0s[dummy_idx];
        const double* mm_row = &(mm[(pred_start + dummy_idx) * stride]);
        for (uint32_t pred_idx = 0; pred_idx != predictor_ct; ++pred_idx) {
          mc[pred_idx] += cval * mm_row[pred_idx];
        }
      }
      val0s = &(val0s[dummy_ct]);
    }
  }
  double cmc = 0.0;
  {
    const double* val0s = cat->val0s;
    for (uint32_t family_idx = 0; family_idx != family_ct; ++family_idx) {
      const uint32_t pred_start = cat->pred_starts[family_idx];
      const uint32_t dummy_ct = cat->dummy_cts[family_idx];
      for (uint32_t dummy_idx = 0; dummy_idx != dummy_ct; ++dummy_idx) {
        cmc += val0s[dummy_idx] * mc[pred_start + dummy_idx];
      }
      val0s = &(val0s[dummy_ct]);
    }
  }
  double* mc_dense = cw->dense_vec;
  for (uint32_t dense_idx = 0; dense_idx != dense_ct; ++dense_idx) {
    mc_dense[dense_idx] = 2 * mc[dense_idxs[dense_idx]];
  }
  // dm = d M_dd, sample-major within each column (dense_ct x sample_ctav)
  double* dm = cw->nk_buf;
  ColMajorMatrixMultiplyStrided(dense_xx, mdd, sample_ct, sample_ctav, dense_ct, dense_ctav, dense_ct, sample_ctav, dm);
  // per-sample family info
  double* qq = hdiag;  // accumulate x^T M x here first
  for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
    double dxx = cmc;
    for (uint32_t dense_idx = 0; dense_idx != dense_ct; ++dense_idx) {
      const double dval = dense_xx[dense_idx * sample_ctav + sample_idx];
      dxx += dval * (dm[dense_idx * sample_ctav + sample_idx] + mc_dense[dense_idx]);
    }
    qq[sample_idx] = dxx;
  }
  // family terms
  const double* fam_val0s = cat->val0s;
  const double* fam_val1s = cat->val1s;
  uint32_t* active_idxs = R_CAST(uint32_t*, cw->kvecs[0]);  // family_ct entries
  double* active_as = cw->nbufs[4];  // family_ct entries; nbufs[4] unused here
  // Precompute, for each family's level, the predictor index and a (0 for
  // level 0).
  for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
    double dxx = 0.0;
    uint32_t active_ct = 0;
    fam_val0s = cat->val0s;
    fam_val1s = cat->val1s;
    for (uint32_t family_idx = 0; family_idx != family_ct; ++family_idx) {
      const uint32_t dummy_ct = cat->dummy_cts[family_idx];
      const uint32_t level = cat->levels[family_idx * cat->level_stride + sample_idx];
      if (level) {
        const uint32_t pred_idx = cat->pred_starts[family_idx] + level - 1;
        const double aa = fam_val1s[level - 1] - fam_val0s[level - 1];
        const double* mm_row = &(mm[pred_idx * stride]);
        double rr = mc[pred_idx];
        for (uint32_t dense_idx = 0; dense_idx != dense_ct; ++dense_idx) {
          rr += mm_row[dense_idxs[dense_idx]] * dense_xx[dense_idx * sample_ctav + sample_idx];
        }
        dxx += 2 * aa * rr;
        // pairwise terms with previously seen active dummies, plus diagonal
        for (uint32_t active_idx = 0; active_idx != active_ct; ++active_idx) {
          dxx += 2 * aa * active_as[active_idx] * mm_row[active_idxs[active_idx]];
        }
        dxx += aa * aa * mm_row[pred_idx];
        active_idxs[active_ct] = pred_idx;
        active_as[active_ct] = aa;
        ++active_ct;
      }
      fam_val0s = &(fam_val0s[dummy_ct]);
      fam_val1s = &(fam_val1s[dummy_ct]);
    }
    const double cur_hdiag = vv[sample_idx] * (qq[sample_idx] + dxx);
    hdiag[sample_idx] = cur_hdiag;
    const double cur_pi = pp[sample_idx];
    ww[sample_idx] = (yy[sample_idx] - cur_pi) + cur_hdiag * (0.5 - cur_pi);
  }
  ZeroDArr(sample_ctav - sample_ct, &(hdiag[sample_ct]));
  ZeroDArr(sample_ctav - sample_ct, &(ww[sample_ct]));
}

// Single-precision wrapper.  mm is the float inverse information matrix (full
// symmetric, row stride RoundUpPow2(predictor_ct, kFloatPerFVec)).
static void CatFirthHdiagWeightsF(const CatPredLayout* cat, CatWork* cw, const float* mm, const float* yy, const float* pp, const float* vv, uint32_t sample_ct, uint32_t predictor_ct, float* hdiag, float* ww) {
  const uintptr_t stride_d = RoundUpPow2(predictor_ct, kDoublePerDVec);
  const uintptr_t stride_f = RoundUpPow2(predictor_ct, kFloatPerFVec);
  double* mmd = cw->kk_buf;
  for (uint32_t row_idx = 0; row_idx != predictor_ct; ++row_idx) {
    for (uint32_t col_idx = 0; col_idx != predictor_ct; ++col_idx) {
      mmd[row_idx * stride_d + col_idx] = S_CAST(double, mm[row_idx * stride_f + col_idx]);
    }
  }
  double* yd = cw->nbufs[1];
  double* pd = cw->nbufs[2];
  double* vd = cw->nbufs[3];
  for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
    yd[sample_idx] = S_CAST(double, yy[sample_idx]);
    pd[sample_idx] = S_CAST(double, pp[sample_idx]);
    vd[sample_idx] = S_CAST(double, vv[sample_idx]);
  }
  // hdiag into nbufs[0]; ww written in place over yd (each element is read
  // before it's overwritten)
  double* hd = cw->nbufs[0];
  CatFirthHdiagWeights(cat, cw, mmd, yd, pd, vd, sample_ct, predictor_ct, hd, yd);
  const uintptr_t sample_ctavf = RoundUpPow2(sample_ct, kFloatPerFVec);
  for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
    hdiag[sample_idx] = S_CAST(float, hd[sample_idx]);
    ww[sample_idx] = S_CAST(float, yd[sample_idx]);
  }
  ZeroFArr(sample_ctavf - sample_ct, &(hdiag[sample_ct]));
  ZeroFArr(sample_ctavf - sample_ct, &(ww[sample_ct]));
}

// ---- end categorical-covariate structure ----

BoolErr LogisticRegressionCatD(const double* yy, const double* xx, const double* sample_offsets, const CatPredLayout* cat, uint32_t sample_ct, uint32_t predictor_ct, uint32_t warm_start, uint32_t* is_unfinished_ptr, double* __restrict coef, double* __restrict ll, double* __restrict pp, double* __restrict vv, double* __restrict hh, double* __restrict grad, double* __restrict dcoef, MatrixInvertBuf1* __restrict mi_buf, double* __restrict dbl_2d_buf) {
  // cat: if non-null, categorical-covariate structure of xx; see CatPredLayout.
  CatWork cw;
  if (cat) {
    CatWorkInit(cat, xx, sample_ct, predictor_ct, &cw);
  }
  // This imitates R glm.fit().  Main differences from LogisticRegressionF(),
  // beyond precision:
  // - Initialization is somewhat different.
  // - Convergence criteria are now
  //     maxit = 25
  //     |dev - dev_{old}| / (|dev| + 0.1) < 1e-8, where dev := -2 *
  //       log-likelihood.
  // One deliberate difference from glm.fit: hh and ll are recomputed at the
  // final coefficients before returning.  glm.fit's standard errors come
  // from the weights of the penultimate iterate, which can still be ~1e-3
  // (relative) off when a large effect converges slowly.
  // Support for sample_offsets was added in Mar 2024.  I had thought that
  // cc-residualize without single-prec didn't make sense since single-prec
  // should offer more of a speed boost for less accuracy cost on the initial
  // margin, but it turns out that the current single-precision functions have
  // unreliable convergence on biobank-scale datasets, so cc-residualize on its
  // own is often the fastest mode that still works.
  //
  // Preallocated buffers (initial contents irrelevant):
  // vv    = sample variance buffer
  // grad  = gradient buffer Y[] (length predictor_ct)
  // dcoef = current coefficient change buffer (length predictor_ct)
  // mi_buf, dbl_2d_buf: only for NOLAPACK case
  //
  // Inputs:
  // xx    = covariate (and usually genotype) matrix, covariate-major, rows are
  //         vector-aligned, trailing row elements must be zeroed out
  // yy    = case/control phenotype; trailing elements must be zeroed out
  // warm_start = if nonzero, coef[] contains a starting point, and it's used
  //              instead of glm.fit()'s.
  //
  // Outputs:
  // coef  = main result.
  // ll    = cholesky decomposition matrix, predictor_ct^2, rows vector-aligned
  // hh    = hessian matrix buffer, predictor_ct^2, rows vector-aligned
  //         (both evaluated at the final coef)
  // pp    = final likelihoods minus Y[] (not currently used by callers).
  //
  // Returns 1 on convergence failure, 0 otherwise.
  // is_unfinished assumed to be initialized to 0, and is set to 1 if we hit
  // the iteration limit without satisfying other convergence criteria; the
  // main return value is 0 in this case.
  const uint32_t maxit = 25;

  const uintptr_t sample_ctav = RoundUpPow2(sample_ct, kDoublePerDVec);
  const uintptr_t predictor_ctav = RoundUpPow2(predictor_ct, kDoublePerDVec);
  // some room to optimize this initialization
  double loglik_old;
  if (!warm_start) {
    // Initial loglik_old computation deliberately omitted, since it doesn't
    // correspond to a coef[] setting.  It's very unlikely for R glm.fit to
    // "converge" on the first iteration, but when it does, it doesn't have the
    // same meaning as satisfying the convergence criterion on later
    // iterations.
    double* zz = vv;
    for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
      // 2 * (ln 3 + 4/3)
      zz[sample_idx] = prefer_fma(yy[sample_idx], 4.863891244002886, -0.5 * 4.863891244002886);
    }

    // For the first iteration, we need to initialize coef in the same manner
    // as glm.fit() if we want to generate identical (up to Cholesky rounding)
    // results.
    if (!cat) {
      BoolErr reterr = LinearRegressionDVec(zz, xx, predictor_ct, sample_ct, coef, hh, grad, mi_buf, dbl_2d_buf);
      if (unlikely(reterr)) {
        return 1;
      }
    } else {
      // X^T X via the weighted-Hessian routine with unit weights (pp is free
      // here; zz occupies vv), then solve.
      for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
        pp[sample_idx] = 1.0;
      }
      ZeroDArr(sample_ctav - sample_ct, &(pp[sample_ct]));
      CatHessian(cat, &cw, pp, sample_ct, predictor_ct, hh);
      CatGrad(cat, &cw, zz, sample_ct, grad);
      CholeskyDecompositionD(hh, predictor_ct, ll);
      SolveLinearSystemD(ll, grad, predictor_ct, coef);
    }
  }
  {
    // P[i] = \sum_j X[i][j] * coef[j];
    if (!cat) {
      ColMajorMatrixVectorMultiplyStrided(xx, coef, sample_ct, sample_ctav, predictor_ct, pp);
    } else {
      CatEta(cat, &cw, coef, sample_ct, pp);
    }
    if (sample_offsets) {
      AddDVec(sample_offsets, sample_ctav, pp);
    }

    // P[i] = 1 / (1 + exp(-P[i]));
    logistic_v_unsafe(pp, sample_ctav);

    const double loglik = ComputeLoglikD(yy, pp, sample_ct);
    if (loglik != loglik) {
      return 1;
    }
    loglik_old = loglik;
  }

  ZeroDArr(predictor_ct * predictor_ctav, ll);
  // bugfix (9 Oct 2024): although trailing elements of pp and vv are mostly
  // irrelevant, they cannot be nan
  ZeroDArr(sample_ctav - sample_ct, &(pp[sample_ct]));
  ZeroDArr(sample_ctav - sample_ct, &(vv[sample_ct]));

  // This index is 1 less than 'iter' in glm.R.
  uint32_t iteration = 1;
  for (; iteration != maxit; ++iteration) {
    // V[i] = P[i] * (1 - P[i]);
    // P[i] -= Y[i];
    ComputeVAndPMinusYD(yy, sample_ctav, pp, vv);
    // V and P may both contain trailing garbage.

    if (!cat) {
      ComputeHessianD(xx, vv, sample_ct, predictor_ct, hh);
    } else {
      CatHessian(cat, &cw, vv, sample_ct, predictor_ct, hh);
    }

    // grad = X^T P
    // Separate categorical loop also possible here
    if (!cat) {
      ColMajorVectorMatrixMultiplyStrided(pp, xx, sample_ct, sample_ctav, predictor_ct, grad);
    } else {
      CatGrad(cat, &cw, pp, sample_ct, grad);
    }

    // maybe this should use a QR decomposition instead?
    CholeskyDecompositionD(hh, predictor_ct, ll);

    SolveLinearSystemD(ll, grad, predictor_ct, dcoef);

    // Squared length of this step, in standard-error units.
    double decrement = 0.0;
    for (uint32_t pred_idx = 0; pred_idx != predictor_ct; ++pred_idx) {
      decrement += dcoef[pred_idx] * grad[pred_idx];
      coef[pred_idx] -= dcoef[pred_idx];
    }
    // P[i] = \sum_j X[i][j] * coef[j];
    if (!cat) {
      ColMajorMatrixVectorMultiplyStrided(xx, coef, sample_ct, sample_ctav, predictor_ct, pp);
    } else {
      CatEta(cat, &cw, coef, sample_ct, pp);
    }
    if (sample_offsets) {
      AddDVec(sample_offsets, sample_ctav, pp);
    }

    // P[i] = 1 / (1 + exp(-P[i]));
    logistic_v_unsafe(pp, sample_ctav);
    const double loglik = ComputeLoglikD(yy, pp, sample_ct);
    if (loglik != loglik) {
      return 1;
    }

    // TODO: determine other non-convergence criteria
    // glm.fit()'s criterion is relative to the total log-likelihood, so on a
    // large dataset it can be satisfied by a good starting point before the
    // coefficients have settled.  The cold start is far enough away for this
    // not to matter in practice.
    if ((fabs(loglik - loglik_old) < 1e-8 * (0.05 + fabs(loglik))) && ((!warm_start) || (decrement < 1e-6))) {
      break;
    }
    loglik_old = loglik;
  }
  if (iteration == maxit) {
    *is_unfinished_ptr = 1;
  }
  // pp holds the probabilities at the final coef; evaluate the information
  // matrix there.
  ComputeVAndPMinusYD(yy, sample_ctav, pp, vv);
  if (!cat) {
    ComputeHessianD(xx, vv, sample_ct, predictor_ct, hh);
  } else {
    CatHessian(cat, &cw, vv, sample_ct, predictor_ct, hh);
  }
  CholeskyDecompositionD(hh, predictor_ct, ll);
  return 0;
}

BoolErr LogisticRegressionD(const double* yy, const double* xx, const double* sample_offsets, uint32_t sample_ct, uint32_t predictor_ct, uint32_t* is_unfinished_ptr, double* __restrict coef, double* __restrict ll, double* __restrict pp, double* __restrict vv, double* __restrict hh, double* __restrict grad, double* __restrict dcoef, MatrixInvertBuf1* __restrict mi_buf, double* __restrict dbl_2d_buf) {
  return LogisticRegressionCatD(yy, xx, sample_offsets, nullptr, sample_ct, predictor_ct, 0, is_unfinished_ptr, coef, ll, pp, vv, hh, grad, dcoef, mi_buf, dbl_2d_buf);
}

static uint32_t IsSeparatingStepD(const double* yy, const double* xx, const double* dcoef, uint32_t sample_ct, uint32_t predictor_ct, double* eta_buf) {
  const uintptr_t sample_ctav = RoundUpPow2(sample_ct, kDoublePerDVec);
  ColMajorMatrixVectorMultiplyStrided(xx, dcoef, sample_ct, sample_ctav, predictor_ct, eta_buf);
  double max_toward = 0.0;
  double max_away = 0.0;
  for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
    const double toward = (yy[sample_idx] != 0.0)? (-eta_buf[sample_idx]) : eta_buf[sample_idx];
    if (toward > max_toward) {
      max_toward = toward;
    } else if (-toward > max_away) {
      max_away = -toward;
    }
  }
  return (max_toward > 0.5) && (max_away < 0.1 * max_toward);
}

// See comments on LogisticIsSeparatedF().
static uint32_t LogisticIsSeparatedD(const double* yy, const double* xx, const double* dcoef, uint32_t sample_ct, uint32_t predictor_ct, double* coef, uint32_t* is_unfinished_ptr, double* ll, double* eta_buf, double* dbl_2d_buf, double* dbl_1d_buf) {
  // Skip the matrix-vector multiply in the usual case where the coefficients
  // have settled.
  uint32_t pred_idx = 0;
  for (; pred_idx != predictor_ct; ++pred_idx) {
    if (!(fabs(dcoef[pred_idx]) <= 1e-3 * fabs(coef[pred_idx]))) {
      if (coef[pred_idx] != coef[pred_idx]) {
        // LogisticRegressionCatD() doesn't necessarily report failure in this
        // case.
        return 1;
      }
      break;
    }
  }
  if ((pred_idx == predictor_ct) || (!IsSeparatingStepD(yy, xx, dcoef, sample_ct, predictor_ct, eta_buf))) {
    return 0;
  }
  SeparationInput si;
  si.yy_f = nullptr;
  si.xx_f = nullptr;
  si.yy_d = yy;
  si.xx_d = xx;
  si.sample_ctav = RoundUpPow2(sample_ct, kDoublePerDVec);
  si.sample_ct = sample_ct;
  si.predictor_ct = predictor_ct;
  if (SeparationResolve(&si, dcoef, coef, dbl_2d_buf, dbl_1d_buf)) {
    return 1;
  }
  const uintptr_t predictor_ctav = RoundUpPow2(predictor_ct, kDoublePerDVec);
  for (uint32_t row_idx = 0; row_idx != predictor_ct; ++row_idx) {
    memcpy(&(ll[row_idx * predictor_ctav]), &(dbl_2d_buf[row_idx * predictor_ct]), (row_idx + 1) * sizeof(double));
  }
  *is_unfinished_ptr = 0;
  return 0;
}

#ifdef __LP64__
void CopyAndMeanCenterD(const double* src, uintptr_t ct, double* __restrict dst) {
  const uintptr_t fullvec_ct = ct / kDoublePerDVec;
  const VecD* src_alias = R_CAST(const VecD*, src);
  VecD vsum = vecd_setzero();
  for (uintptr_t vidx = 0; vidx != fullvec_ct; ++vidx) {
    vsum += src_alias[vidx];
  }
  double sum = VecDHsum(vsum);
  const uintptr_t trailing_start_idx = fullvec_ct * kDoublePerDVec;
  for (uintptr_t ulii = trailing_start_idx; ulii != ct; ++ulii) {
    sum += src[ulii];
  }

  const double neg_mean = -sum / u31tod(ct);
  const VecD neg_vmean = VCONST_D(neg_mean);
  VecD* dst_alias = R_CAST(VecD*, dst);
  for (uintptr_t vidx = 0; vidx != fullvec_ct; ++vidx) {
    dst_alias[vidx] = src_alias[vidx] + neg_vmean;
  }
  if (trailing_start_idx != ct) {
    for (uintptr_t ulii = trailing_start_idx; ulii != ct; ++ulii) {
      dst[ulii] = src[ulii] + neg_mean;
    }
    const uintptr_t trailing_stop_idx = trailing_start_idx + kDoublePerDVec;
    for (uintptr_t ulii = ct; ulii != trailing_stop_idx; ++ulii) {
      dst[ulii] = 0.0;
    }
  }
}
#else
void CopyAndMeanCenterD(const double* src, uintptr_t ct, double* __restrict dst) {
  double sum = 0.0;
  for (uintptr_t ulii = 0; ulii != ct; ++ulii) {
    sum += src[ulii];
  }
  const double mean = sum / u31tod(ct);
  for (uintptr_t ulii = 0; ulii != ct; ++ulii) {
    dst[ulii] = src[ulii] - mean;
  }
}
#endif

BoolErr LogisticRegressionResidualizedD(const double* yy, const double* xx, const uintptr_t* sample_nm, const CcResidualizeCtx* cc_residualize, uint32_t nm_sample_ct, uint32_t orig_predictor_ct, uint32_t* is_unfinished_ptr, double* coef, double* ll, MatrixInvertBuf1* inv_1d_buf, double* dbl_2d_buf, double* pp, double* vv, double* hh, double* grad, double* dcoef, double* mean_centered_pmaj_buf, double* sample_offsets_buf) {
  if (!cc_residualize->logistic_nm_sample_offsets_d) {
    return 1;
  }
  const uintptr_t nm_sample_ctav = RoundUpPow2(nm_sample_ct, kDoublePerDVec);
  const uint32_t domdev_third_p1 = cc_residualize->domdev_third_p1;
  for (uint32_t geno_idx = 0; geno_idx != domdev_third_p1; ++geno_idx) {
    CopyAndMeanCenterD(&(xx[(geno_idx + 1) * nm_sample_ctav]), nm_sample_ct, &(mean_centered_pmaj_buf[geno_idx * nm_sample_ctav]));
  }
  const uint32_t prefitted_pred_ct = cc_residualize->prefitted_pred_ct;
  const uint32_t orig_biallelic_predictor_ct = domdev_third_p1 + prefitted_pred_ct;
  const uint32_t extra_allele_ct = orig_predictor_ct - orig_biallelic_predictor_ct;
  for (uint32_t extra_allele_idx = 0; extra_allele_idx != extra_allele_ct; ++extra_allele_idx) {
    CopyAndMeanCenterD(&(xx[(extra_allele_idx + orig_biallelic_predictor_ct) * nm_sample_ctav]), nm_sample_ct, &(mean_centered_pmaj_buf[(extra_allele_idx + domdev_third_p1) * nm_sample_ctav]));
  }
  const double* sample_offsets = cc_residualize->logistic_nm_sample_offsets_d;
  if (nm_sample_ct != cc_residualize->sample_ct) {
    uintptr_t sample_idx_base = 0;
    uintptr_t sample_nm_bits = sample_nm[0];
    for (uint32_t uii = 0; uii != nm_sample_ct; ++uii) {
      const uintptr_t sample_idx = BitIter1(sample_nm, &sample_idx_base, &sample_nm_bits);
      sample_offsets_buf[uii] = sample_offsets[sample_idx];
    }
    // todo: check if this is actually needed
    const uint32_t remainder = (-nm_sample_ct) & (kDoublePerDVec - 1);
    ZeroDArr(remainder, &(sample_offsets_buf[nm_sample_ct]));
    sample_offsets = sample_offsets_buf;
  }
  // genotype, domdev?, other alleles
  const uint32_t regressed_predictor_ct = domdev_third_p1 + extra_allele_ct;
  const uint32_t regressed_predictor_ctav = RoundUpPow2(regressed_predictor_ct, kDoublePerDVec);
  if (LogisticRegressionD(yy, mean_centered_pmaj_buf, sample_offsets, nm_sample_ct, regressed_predictor_ct, is_unfinished_ptr, &(coef[1]), ll, pp, vv, hh, grad, dcoef, inv_1d_buf, dbl_2d_buf)) {
    return 1;
  }
  // hh and ll are shifted up and to the left from what the caller expects, due
  // to the missing intercept.  Correct that here.
  const uint32_t expected_predictor_ctav = RoundUpPow2(regressed_predictor_ct + 1, kDoublePerDVec);
  for (uint32_t write_row_idx = regressed_predictor_ct; write_row_idx; --write_row_idx) {
    memcpy(&(hh[write_row_idx * expected_predictor_ctav + 1]), &(hh[(write_row_idx - 1) * regressed_predictor_ctav]), regressed_predictor_ct * sizeof(double));
  }
  for (uint32_t write_row_idx = regressed_predictor_ct; write_row_idx; --write_row_idx) {
    memcpy(&(ll[write_row_idx * expected_predictor_ctav + 1]), &(ll[(write_row_idx - 1) * regressed_predictor_ctav]), regressed_predictor_ct * sizeof(double));
  }
  return 0;
}

void FirthComputeHdiagWeightsD(const double* yy, const double* xx, const double* pp, const double* hh, const double* vv, uint32_t predictor_ct, uint32_t predictor_ctav, uint32_t sample_ct, uint32_t sample_ctav, double* hdiag, double* ww, double* tmpnxk_buf) {
  ColMajorMatrixMultiplyStrided(xx, hh, sample_ct, sample_ctav, predictor_ct, predictor_ctav, predictor_ct, sample_ctav, tmpnxk_buf);
  // Assumes tau = 0.5.
#ifdef __LP64__
  // * tmpNxK, interpreted as column-major, is sample_ct x predictor_ct, must
  //   have trailing elements of each column zeroed out (otherwise nan may leak
  //   into trailing elements of hdiag, then ww, ...)
  // * X, interpreted as column-major, is also sample_ct x predictor_ct
  // * Hdiag[i] = V[i] (\sum_j tmpNxK[i][j] X[i][j])
  // * W[i] = (Y[i] - P[i]) + Hdiag[i] * (0.5 - P[i])
  const VecD half = VCONST_D(0.5);
  for (uint32_t sample_offset = 0; sample_offset < sample_ctav; sample_offset += kDoublePerDVec) {
    VecD dotprods = vecd_setzero();
    const double* xx_row = &(xx[sample_offset]);
    const double* tmpnxk_row = &(tmpnxk_buf[sample_offset]);
    for (uint32_t pred_uidx = 0; pred_uidx != predictor_ct; ++pred_uidx) {
      const VecD cur_xx = *R_CAST(const VecD*, &(xx_row[pred_uidx * sample_ctav]));
      const VecD cur_tmpnxk = *R_CAST(const VecD*, &(tmpnxk_row[pred_uidx * sample_ctav]));
      dotprods = dotprods + cur_xx * cur_tmpnxk;
    }
    // Can handle categorical covariates in a separate loop here, and load the
    // dotprods increment into a union, etc.
    const VecD cur_vv = *R_CAST(const VecD*, &(vv[sample_offset]));
    const VecD cur_pi = *R_CAST(const VecD*, &(pp[sample_offset]));
    const VecD cur_yy = *R_CAST(const VecD*, &(yy[sample_offset]));
    const VecD cur_hdiag = cur_vv * dotprods;
    *R_CAST(VecD*, &(hdiag[sample_offset])) = cur_hdiag;
    const VecD half_minus_cur_pis = half - cur_pi;
    const VecD yy_minus_cur_pis = cur_yy - cur_pi;
    *R_CAST(VecD*, &(ww[sample_offset])) = yy_minus_cur_pis + cur_hdiag * half_minus_cur_pis;
  }
#else
  for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
    double dotprod = 0.0;
    const double* xx_row = &(xx[sample_idx]);
    const double* tmpnxk_row = &(tmpnxk_buf[sample_idx]);
    for (uint32_t pred_uidx = 0; pred_uidx != predictor_ct; ++pred_uidx) {
      dotprod += xx_row[pred_uidx * sample_ctav] * tmpnxk_row[pred_uidx * sample_ctav];
    }
    const double cur_hdiag = vv[sample_idx] * dotprod;
    hdiag[sample_idx] = cur_hdiag;
    const double cur_pi = pp[sample_idx];
    ww[sample_idx] = (yy[sample_idx] - cur_pi) + cur_hdiag * (0.5 - cur_pi);
  }
#endif
}

void FirthComputeSecondWeightsD(const double* hdiag, const double* vv, __maybe_unused uint32_t sample_ct, __maybe_unused uint32_t sample_ctav, double* ww) {
#ifdef __LP64__
  const VecD one = VCONST_D(1.0);
  for (uint32_t sample_offset = 0; sample_offset < sample_ctav; sample_offset += kDoublePerDVec) {
    const VecD cur_hdiag = *R_CAST(const VecD*, &(hdiag[sample_offset]));
    const VecD cur_vv = *R_CAST(const VecD*, &(vv[sample_offset]));
    *R_CAST(VecD*, &(ww[sample_offset])) = (one + cur_hdiag) * cur_vv;
  }
#else
  for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
    ww[sample_idx] = (1.0 + hdiag[sample_idx]) * vv[sample_idx];
  }
#endif
}

static BoolErr FirthRegressionConstrainedCatD(const double* yy, const double* xx, const double* sample_offsets, const CatPredLayout* cat, uint32_t sample_ct, uint32_t predictor_ct, uint32_t free_predictor_ct, double* beta, uint32_t* is_unfinished_ptr, double* hh, MatrixInvertBuf1* inv_1d_buf, double* dbl_2d_buf, double* pp, double* vv, double* ustar, double* delta, double* hdiag, double* ww, double* hh0, double* tmpnxk_buf) {
  // cat: if non-null, categorical-covariate structure of xx; see
  // CatPredLayout.  Requires free_predictor_ct == predictor_ct.
  CatWork cw;
  if (cat) {
    assert(free_predictor_ct == predictor_ct);
    CatWorkInit(cat, xx, sample_ct, predictor_ct, &cw);
  }
  // This is a port of Georg Heinze's logistf 1.24.1 R function (called with
  // pl=FALSE), adapted to use many of plink 1.9's optimizations; see
  //   https://github.com/georgheinze/logistf
  //
  // Re-verified in Nov 2026 against logistf 1.26.1 (whose fitting now happens
  // in logistffit_revised() in src/logistf.c, the default fit="NR"; 1.26.0
  // and 1.26.1 differ only in LINPACK vs. LAPACK determinant/inverse calls).
  // Score, hat values, step matrix, penalty, default constants (maxit 25,
  // maxstep 5, xconv/gconv/lconv 1e-5, no step-halving), convergence tests,
  // zero starting point, and the maximum number of updates (26) all match.
  // The returned variance-covariance matrix is, as in logistf, the inverse of
  // X^T diag((1 + hdiag) * V) X from the last step, i.e. evaluated at the
  // penultimate iterate.  Minor differences: logistf errors out when
  // log(det(X^T V X)) < -200, rather than only when inversion fails; and
  // logistf's R wrapper warns about the iteration limit whenever the 26th
  // update happens, even if it converged, while we only set *is_unfinished_ptr
  // when it didn't.
  //
  // If free_predictor_ct < predictor_ct, only the first free_predictor_ct
  // coefficients are updated; the rest stay at their starting values (so,
  // zero when beta is zeroed out first), while the Jeffreys penalty is still
  // computed from the whole design.  That is the null fit of a penalized
  // likelihood ratio test of the last predictor_ct - free_predictor_ct
  // coefficients, as in logistf's.  free_predictor_ct == predictor_ct is
  // ordinary Firth regression.
  //
  // Preallocated buffers (initial contents irrelevant):
  // inv_1d_buf, dbl_2d_buf = for matrix inversion
  // pp    = likelihoods minus Y[] (not currently used by callers)
  // vv    = sample variance buffer
  // ustar = gradient buffer (length predictor_ct)
  // delta = current coefficient change buffer (length predictor_ct)
  // hdiag = intermediate multiplier for weights (length sample_ct)
  // ww    = weight buffer (length sample_ct)
  // hh0   = just like hh below, but not returned
  //
  // Inputs:
  // xx    = covariate (and usually genotype) matrix, covariate-major, rows are
  //         vector-aligned, trailing row elements must be zeroed out
  // yy    = case/control phenotype
  // sample_offsets = in residualized mode, product of pre-fitted covariate
  //                  beta vector with covariate matrix.  otherwise, nullptr.
  //
  // Input/output:
  // beta  = starting point, overwritten with logistic regression betas.
  //
  // Outputs:
  // hh    = variance-covariance matrix buffer, predictor_ct^2, rows
  //         vector-aligned.  (spends some time as pre-inversion Hessian matrix
  //         too)
  //
  // Returns 1 on convergence failure, 0 otherwise.
  // is_unfinished assumed to be initialized to 0, and is set to 1 if we hit
  // the iteration limit without satisfying other convergence criteria; the
  // main return value is 0 in this case.
  const uintptr_t predictor_ctav = RoundUpPow2(predictor_ct, kDoublePerDVec);
  const uintptr_t free_predictor_ctav = RoundUpPow2(free_predictor_ct, kDoublePerDVec);
  const uintptr_t sample_ctav = RoundUpPow2(sample_ct, kDoublePerDVec);

  // ustar[] trailing elements must be zeroed out
  ZeroDArr(predictor_ctav - predictor_ct, &(ustar[predictor_ct]));

  const uint32_t trailing_sample_ct = sample_ctav - sample_ct;
  if (trailing_sample_ct) {
    // bunch of other trailing elements must also be zeroed out
    ZeroDArr(trailing_sample_ct, &(pp[sample_ct]));
    ZeroDArr(trailing_sample_ct, &(vv[sample_ct]));
    for (uint32_t pred_idx = 0; pred_idx != predictor_ct; ++pred_idx) {
      ZeroDArr(trailing_sample_ct, &(tmpnxk_buf[sample_ct + pred_idx * sample_ctav]));
    }
  }

  const uint32_t max_iter = 25;
  const double gconv = 0.00001;
  const double xconv = 0.00001;
  const double lconv = 0.00001;
  double delta_max = 0.0;
  double loglik_old = 0.0;
  for (uint32_t iter_idx = 0; ; ++iter_idx) {
    // P[i] = \sum_j beta[j] * X[i][j];
    // categorical optimization possible here
    if (!cat) {
      ColMajorMatrixVectorMultiplyStrided(xx, beta, sample_ct, sample_ctav, predictor_ct, pp);
    } else {
      CatEta(cat, &cw, beta, sample_ct, pp);
    }
    if (sample_offsets) {
      AddDVec(sample_offsets, sample_ctav, pp);
    }
    // P[i] = 1 / (1 + exp(-P[i]));
    logistic_v_unsafe(pp, sample_ct);
    double loglik;
    if (ComputeLoglikCheckedD(yy, pp, sample_ct, &loglik)) {
      return 1;
    }
    // V[i] = P[i] * (1 - P[i]);
    ComputeVD(pp, sample_ct, vv);
    // P[i] -= Y[i] NOT done here

    // hessian = X diag(V) X'
    // note that only lower triangle is filled here
    if (!cat) {
      ComputeHessianD(xx, vv, sample_ct, predictor_ct, hh0);
    } else {
      CatHessian(cat, &cw, vv, sample_ct, predictor_ct, hh0);
    }
    // we shouldn't need to compute the log directly, since underflow <->
    // regression failure, right?  check this.
    if (InvertSymmdefMatrixFirstHalf(predictor_ct, predictor_ctav, hh0, inv_1d_buf, dbl_2d_buf)) {
      return 1;
    }
    const double dethh = HalfSymmInvertedDet(hh0, inv_1d_buf, predictor_ct, predictor_ctav);
    loglik += 0.5 * log(dethh);

    InvertSymmdefMatrixSecondHalf(predictor_ct, predictor_ctav, hh0, inv_1d_buf, dbl_2d_buf);
    // trailing elements of hh0[] rows can't be arbitrary for later
    // MultMatrixDxnVectND() call
    ReflectStridedMatrix0(predictor_ct, predictor_ctav, hh0);

    if (!cat) {
      FirthComputeHdiagWeightsD(yy, xx, pp, hh0, vv, predictor_ct, predictor_ctav, sample_ct, sample_ctav, hdiag, ww, tmpnxk_buf);
    } else {
      CatFirthHdiagWeights(cat, &cw, hh0, yy, pp, vv, sample_ct, predictor_ct, hdiag, ww);
    }

    // gradient = X' W
    // categorical optimization possible here
    if (!cat) {
      MultMatrixDxnVectND(xx, ww, sample_ct, predictor_ct, ustar);
    } else {
      CatGrad(cat, &cw, ww, sample_ct, ustar);
    }
    if (iter_idx) {
      double ustar_max = 0.0;
      for (uint32_t pred_uidx = 0; pred_uidx != free_predictor_ct; ++pred_uidx) {
        const double abs_ustar_cur = fabs(ustar[pred_uidx]);
        if (abs_ustar_cur > ustar_max) {
          ustar_max = abs_ustar_cur;
        }
      }
      const double loglik_change = loglik - loglik_old;
      if ((delta_max <= xconv) && (ustar_max < gconv) && (loglik_change < lconv)) {
        return 0;
      }
      if (iter_idx > max_iter) {
        *is_unfinished_ptr = 1;
        return 0;
      }
    }
    loglik_old = loglik;
    if (free_predictor_ct != predictor_ct) {
      // The gradient of a constrained coefficient plays no role in the step,
      // and the padding of the vector below must be zero.
      ZeroDArr(predictor_ct - free_predictor_ct, &(ustar[free_predictor_ct]));
    }

    FirthComputeSecondWeightsD(hdiag, vv, sample_ct, sample_ctav, ww);
    if (!cat) {
      ComputeHessianD(xx, ww, sample_ct, free_predictor_ct, hh);
    } else {
      CatHessian(cat, &cw, ww, sample_ct, predictor_ct, hh);
    }
    if (InvertSymmdefStridedMatrix(free_predictor_ct, free_predictor_ctav, hh, inv_1d_buf, dbl_2d_buf)) {
      return 1;
    }
    ReflectStridedMatrix0(free_predictor_ct, free_predictor_ctav, hh);

    // delta := hh * ustar (note that hh is inverted already)
    MultMatrixDxnVectND(hh, ustar, free_predictor_ct, free_predictor_ct, delta);

    delta_max = 0.0;
    for (uint32_t pred_uidx = 0; pred_uidx != free_predictor_ct; ++pred_uidx) {
      const double abs_delta_cur = fabs(delta[pred_uidx]);
      if (abs_delta_cur > delta_max) {
        delta_max = abs_delta_cur;
      }
    }
    const double maxstep = 5.0;
    if (delta_max > maxstep) {
      const double scaling_factor = maxstep / delta_max;
      for (uint32_t pred_uidx = 0; pred_uidx != free_predictor_ct; ++pred_uidx) {
        delta[pred_uidx] *= scaling_factor;
      }
      delta_max = maxstep;
    }
    for (uint32_t pred_uidx = 0; pred_uidx != free_predictor_ct; ++pred_uidx) {
      beta[pred_uidx] += delta[pred_uidx];
    }
  }
}

BoolErr FirthRegressionConstrainedD(const double* yy, const double* xx, const double* sample_offsets, uint32_t sample_ct, uint32_t predictor_ct, uint32_t free_predictor_ct, double* beta, uint32_t* is_unfinished_ptr, double* hh, MatrixInvertBuf1* inv_1d_buf, double* dbl_2d_buf, double* pp, double* vv, double* ustar, double* delta, double* hdiag, double* ww, double* hh0, double* tmpnxk_buf) {
  return FirthRegressionConstrainedCatD(yy, xx, sample_offsets, nullptr, sample_ct, predictor_ct, free_predictor_ct, beta, is_unfinished_ptr, hh, inv_1d_buf, dbl_2d_buf, pp, vv, ustar, delta, hdiag, ww, hh0, tmpnxk_buf);
}

static BoolErr FirthRegressionCatD(const double* yy, const double* xx, const double* sample_offsets, const CatPredLayout* cat, uint32_t sample_ct, uint32_t predictor_ct, double* beta, uint32_t* is_unfinished_ptr, double* hh, MatrixInvertBuf1* inv_1d_buf, double* dbl_2d_buf, double* pp, double* vv, double* ustar, double* delta, double* hdiag, double* ww, double* hh0, double* tmpnxk_buf) {
  return FirthRegressionConstrainedCatD(yy, xx, sample_offsets, cat, sample_ct, predictor_ct, predictor_ct, beta, is_unfinished_ptr, hh, inv_1d_buf, dbl_2d_buf, pp, vv, ustar, delta, hdiag, ww, hh0, tmpnxk_buf);
}

BoolErr FirthRegressionD(const double* yy, const double* xx, const double* sample_offsets, uint32_t sample_ct, uint32_t predictor_ct, double* beta, uint32_t* is_unfinished_ptr, double* hh, MatrixInvertBuf1* inv_1d_buf, double* dbl_2d_buf, double* pp, double* vv, double* ustar, double* delta, double* hdiag, double* ww, double* hh0, double* tmpnxk_buf) {
  return FirthRegressionConstrainedD(yy, xx, sample_offsets, sample_ct, predictor_ct, predictor_ct, beta, is_unfinished_ptr, hh, inv_1d_buf, dbl_2d_buf, pp, vv, ustar, delta, hdiag, ww, hh0, tmpnxk_buf);
}

// Penalized log-likelihood, loglik + 0.5 * log(det(X' V X)), of a Firth fit
// at coefficient vector coef, i.e. the quantity FirthRegressionD() maximizes
// (and logistf reports as 'loglik').  Exposed so --epistasis-boost can form
// a penalized likelihood ratio.  The buffers are the same as FirthRegressionD()'s
// (hh0 = predictor_ct^2 with vector-aligned rows, pp and vv = sample_ct, with
// room for vector-alignment padding).  Returns 1 on failure.
BoolErr FirthPenalizedLoglikD(const double* yy, const double* xx, const double* coef, uint32_t sample_ct, uint32_t predictor_ct, double* hh0, MatrixInvertBuf1* inv_1d_buf, double* dbl_2d_buf, double* pp, double* vv, double* loglik_ptr) {
  const uintptr_t predictor_ctav = RoundUpPow2(predictor_ct, kDoublePerDVec);
  const uintptr_t sample_ctav = RoundUpPow2(sample_ct, kDoublePerDVec);
  const uint32_t trailing_sample_ct = sample_ctav - sample_ct;
  if (trailing_sample_ct) {
    ZeroDArr(trailing_sample_ct, &(pp[sample_ct]));
    ZeroDArr(trailing_sample_ct, &(vv[sample_ct]));
  }
  ColMajorMatrixVectorMultiplyStrided(xx, coef, sample_ct, sample_ctav, predictor_ct, pp);
  logistic_v_unsafe(pp, sample_ct);
  double loglik;
  if (ComputeLoglikCheckedD(yy, pp, sample_ct, &loglik)) {
    return 1;
  }
  ComputeVD(pp, sample_ct, vv);
  ComputeHessianD(xx, vv, sample_ct, predictor_ct, hh0);
  if (InvertSymmdefMatrixFirstHalf(predictor_ct, predictor_ctav, hh0, inv_1d_buf, dbl_2d_buf)) {
    return 1;
  }
  const double dethh = HalfSymmInvertedDet(hh0, inv_1d_buf, predictor_ct, predictor_ctav);
  loglik += 0.5 * log(dethh);
  if (!isfinite(loglik)) {
    return 1;
  }
  *loglik_ptr = loglik;
  return 0;
}

BoolErr FirthRegressionResidualizedD(const double* yy, const double* xx, const uintptr_t* sample_nm, const CcResidualizeCtx* cc_residualize, uint32_t nm_sample_ct, uint32_t orig_predictor_ct, double* beta, uint32_t* is_unfinished_ptr, double* hh, MatrixInvertBuf1* inv_1d_buf, double* dbl_2d_buf, double* pp, double* vv, double* ustar, double* delta, double* hdiag, double* ww, double* hh0_buf, double* tmpnxk_buf, double* mean_centered_pmaj_buf, double* sample_offsets_buf) {
  // todo: deduplicate with LogisticRegressionResidualizedD()
  const uintptr_t nm_sample_ctav = RoundUpPow2(nm_sample_ct, kDoublePerDVec);
  const uint32_t domdev_third_p1 = cc_residualize->domdev_third_p1;
  for (uint32_t geno_idx = 0; geno_idx != domdev_third_p1; ++geno_idx) {
    CopyAndMeanCenterD(&(xx[(geno_idx + 1) * nm_sample_ctav]), nm_sample_ct, &(mean_centered_pmaj_buf[geno_idx * nm_sample_ctav]));
  }
  const uint32_t prefitted_pred_ct = cc_residualize->prefitted_pred_ct;
  const uint32_t orig_biallelic_predictor_ct = domdev_third_p1 + prefitted_pred_ct;
  const uint32_t extra_allele_ct = orig_predictor_ct - orig_biallelic_predictor_ct;
  for (uint32_t extra_allele_idx = 0; extra_allele_idx != extra_allele_ct; ++extra_allele_idx) {
    CopyAndMeanCenterD(&(xx[(extra_allele_idx + orig_biallelic_predictor_ct) * nm_sample_ctav]), nm_sample_ct, &(mean_centered_pmaj_buf[(extra_allele_idx + domdev_third_p1) * nm_sample_ctav]));
  }
  const double* sample_offsets = cc_residualize->firth_nm_sample_offsets_d;
  if (nm_sample_ct != cc_residualize->sample_ct) {
    uintptr_t sample_idx_base = 0;
    uintptr_t sample_nm_bits = sample_nm[0];
    for (uint32_t uii = 0; uii != nm_sample_ct; ++uii) {
      const uintptr_t sample_idx = BitIter1(sample_nm, &sample_idx_base, &sample_nm_bits);
      sample_offsets_buf[uii] = sample_offsets[sample_idx];
    }
    const uint32_t remainder = (-nm_sample_ct) & (kDoublePerDVec - 1);
    ZeroDArr(remainder, &(sample_offsets_buf[nm_sample_ct]));
    sample_offsets = sample_offsets_buf;
  }
  const uint32_t regressed_predictor_ct = domdev_third_p1 + extra_allele_ct;
  const uint32_t regressed_predictor_ctav = RoundUpPow2(regressed_predictor_ct, kDoublePerDVec);
  if (FirthRegressionD(yy, mean_centered_pmaj_buf, sample_offsets, nm_sample_ct, regressed_predictor_ct, &(beta[1]), is_unfinished_ptr, hh, inv_1d_buf, dbl_2d_buf, pp, vv, ustar, delta, hdiag, ww, hh0_buf, tmpnxk_buf)) {
    return 1;
  }
  // hh is shifted up and to the left from what the caller expects, due to the
  // missing intercept.  Correct that here.
  const uint32_t expected_predictor_ctav = RoundUpPow2(regressed_predictor_ct + 1, kDoublePerDVec);
  for (uint32_t write_row_idx = regressed_predictor_ct; write_row_idx; --write_row_idx) {
    memcpy(&(hh[write_row_idx * expected_predictor_ctav + 1]), &(hh[(write_row_idx - 1) * regressed_predictor_ctav]), regressed_predictor_ct * sizeof(double));
  }
  return 0;
}

void FillPhenoCc(const uintptr_t* sample_include, const uintptr_t* pheno_cc, uint32_t sample_ct, uintptr_t* pheno_cc_collapsed, float* pheno_f_iter, double* pheno_d_iter) {
  const uint32_t is_single_prec = (pheno_f_iter != nullptr);
  const uintptr_t sample_ctav = is_single_prec? RoundUpPow2(sample_ct, kFloatPerFVec) : RoundUpPow2(sample_ct, kDoublePerDVec);
  CopyBitarrSubset(pheno_cc, sample_include, sample_ct, pheno_cc_collapsed);
  const uint32_t sample_remv = sample_ctav - sample_ct;
  if (is_single_prec) {
    for (uintptr_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
      // can use the bitvector equivalent of GenoarrLookup...(), but this isn't
      // in a critical loop so I'll postpone writing those functions for now
      *pheno_f_iter++ = kSmallFloats[IsSet(pheno_cc_collapsed, sample_idx)];
    }
    ZeroFArr(sample_remv, pheno_f_iter);
  } else {
    for (uintptr_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
      *pheno_d_iter++ = kSmallDoubles[IsSet(pheno_cc_collapsed, sample_idx)];
    }
    ZeroDArr(sample_remv, pheno_d_iter);
  }
}

uintptr_t GetFillSampleOffsetsWorkspaceSizeF(uint32_t sample_ct, uint32_t covar_ct, uint32_t is_sometimes_firth) {
  const uintptr_t sample_ctav = RoundUpPow2(sample_ct, kFloatPerFVec);
  const uintptr_t pred_ct = covar_ct + 1;
  const uintptr_t pred_ctav = RoundUpPow2(pred_ct, kFloatPerFVec);

  // xx
  uintptr_t workspace_size = RoundUpPow2(pred_ct * sample_ctav * sizeof(float), kCacheline);

  // pp, vv
  workspace_size += 2 * RoundUpPow2(sample_ctav * sizeof(float), kCacheline);

  // coefs, grad, dcoef
  workspace_size += 3 * RoundUpPow2(pred_ctav * sizeof(float), kCacheline);

  // hh, [ll or hh0]
  workspace_size += 2 * RoundUpPow2(pred_ct * pred_ctav * sizeof(float), kCacheline);

  // inv_1d_buf
  workspace_size += RoundUpPow2(pred_ct * kMatrixInvertBuf1CheckedAlloc, kCacheline);

  // dbl_2d_buf = max_predictor_ct * max_predictor_ct doubles, or VIF/Firth
  //              (which can be max_predictor_ct * 7 doubles).
  workspace_size += RoundUpPow2(pred_ct * MAXV(pred_ct, 7) * sizeof(double), kCacheline);

  // half_inverted_buf
  workspace_size += RoundUpPow2(pred_ct * MAXV(pred_ct, 3) * sizeof(double), kCacheline);

  if (is_sometimes_firth) {
    // hdiag, ww
    workspace_size += 2 * RoundUpPow2(sample_ctav * sizeof(float), kCacheline);

    // tmpnxk_buf
    workspace_size += RoundUpPow2(pred_ct * sample_ctav * sizeof(float), kCacheline);
  }

  return workspace_size;
}

uintptr_t GetFillSampleOffsetsWorkspaceSizeD(uint32_t sample_ct, uint32_t covar_ct, uint32_t is_sometimes_firth) {
  const uintptr_t sample_ctav = RoundUpPow2(sample_ct, kDoublePerDVec);
  const uintptr_t pred_ct = covar_ct + 1;
  const uintptr_t pred_ctav = RoundUpPow2(pred_ct, kDoublePerDVec);

  // xx
  uintptr_t workspace_size = RoundUpPow2(pred_ct * sample_ctav * sizeof(double), kCacheline);

  // pp, vv
  workspace_size += 2 * RoundUpPow2(sample_ctav * sizeof(double), kCacheline);

  // coefs, grad, dcoef
  workspace_size += 3 * RoundUpPow2(pred_ctav * sizeof(double), kCacheline);

  // hh, [ll or hh0]
  workspace_size += 2 * RoundUpPow2(pred_ct * pred_ctav * sizeof(double), kCacheline);

  // inv_1d_buf
  workspace_size += RoundUpPow2(pred_ct * kMatrixInvertBuf1CheckedAlloc, kCacheline);

  // dbl_2d_buf = max_predictor_ct * max_predictor_ct doubles, or VIF/Firth
  //              (which can be max_predictor_ct * 7 doubles).
  workspace_size += RoundUpPow2(pred_ct * MAXV(pred_ct, 7) * sizeof(double), kCacheline);

  // half_inverted_buf
  workspace_size += RoundUpPow2(pred_ct * MAXV(pred_ct, 3) * sizeof(double), kCacheline);

  if (is_sometimes_firth) {
    // hdiag, ww
    workspace_size += 2 * RoundUpPow2(sample_ctav * sizeof(double), kCacheline);

    // tmpnxk_buf
    workspace_size += RoundUpPow2(pred_ct * sample_ctav * sizeof(double), kCacheline);
  }

  return workspace_size;
}

BoolErr FillSampleOffsetsF(const float* pheno_f, const float* covars_cmaj_f, uintptr_t sample_ct, uintptr_t covar_ct, CcResidualizeCtx* cc_residualize, GlmErr* glm_err_ptr) {
  unsigned char* bigstack_mark = g_bigstack_base;
  const uintptr_t sample_ctav = RoundUpPow2(sample_ct, kFloatPerFVec);
  const uintptr_t pred_ct = covar_ct + 1;
  const uintptr_t pred_ctav = RoundUpPow2(pred_ct, kFloatPerFVec);
  double* dbl_2d_buf;
  float* xx;
  float* coefs;
  float* hh;
  double* half_inverted_buf;
  float* pp;
  float* vv;
  float* grad;
  float* dcoef;
  float* ll_or_hh0_buf;
  MatrixInvertBuf1* inv_1d_buf = S_CAST(MatrixInvertBuf1*, bigstack_alloc(pred_ct * kMatrixInvertBuf1CheckedAlloc));
  if (unlikely((!inv_1d_buf) ||
               bigstack_alloc_f(sample_ctav * pred_ct, &xx) ||
               bigstack_calloc_f(pred_ctav, &coefs) ||
               bigstack_alloc_f(pred_ct * pred_ctav, &hh) ||
               bigstack_alloc_d(pred_ct * MAXV(pred_ct, 3), &half_inverted_buf) ||
               bigstack_alloc_d(pred_ct * MAXV(pred_ct, 7), &dbl_2d_buf) ||
               bigstack_alloc_f(sample_ctav, &pp) ||
               bigstack_alloc_f(sample_ctav, &vv) ||
               bigstack_alloc_f(pred_ctav, &grad) ||
               bigstack_alloc_f(pred_ctav, &dcoef) ||
               bigstack_alloc_f(pred_ct * pred_ctav, &ll_or_hh0_buf))) {
    BigstackReset(bigstack_mark);
    return 1;
  }
  FillFVec(sample_ct, 1.0, xx);
  memcpy(&(xx[sample_ctav]), covars_cmaj_f, sample_ctav * covar_ct * sizeof(float));
  uint32_t is_unfinished = 0;
  float* logistic_nm_sample_offsets_f = cc_residualize->logistic_nm_sample_offsets_f;
  float* firth_nm_sample_offsets_f = cc_residualize->firth_nm_sample_offsets_f;
  if (logistic_nm_sample_offsets_f) {
    if (unlikely(LogisticRegressionF(pheno_f, xx, nullptr, sample_ct, pred_ct, coefs, &is_unfinished, ll_or_hh0_buf, pp, vv, hh, grad, dcoef) || is_unfinished)) {
      if (!firth_nm_sample_offsets_f) {
        *glm_err_ptr = SetGlmErr0(kGlmErrcodeLogisticConvergeFail);
        BigstackReset(bigstack_mark);
        return 0;
      }
      cc_residualize->logistic_nm_sample_offsets_f = nullptr;
    }
    ColMajorFmatrixVectorMultiplyStrided(xx, coefs, sample_ct, sample_ctav, pred_ct, logistic_nm_sample_offsets_f);
    ZeroFArr(sample_ctav - sample_ct, &(logistic_nm_sample_offsets_f[sample_ct]));
    ZeroFArr(pred_ctav, coefs);
  }
  if (firth_nm_sample_offsets_f) {
    float* hdiag;
    float* ww;
    float* tmpnxk_buf;
    if (unlikely(bigstack_alloc_f(sample_ctav, &hdiag) ||
                 bigstack_alloc_f(sample_ctav, &ww) ||
                 bigstack_alloc_f(sample_ctav * pred_ct, &tmpnxk_buf))) {
      BigstackReset(bigstack_mark);
      return 1;
    }
    if (unlikely(FirthRegressionF(pheno_f, xx, nullptr, sample_ct, pred_ct, coefs, &is_unfinished, hh, half_inverted_buf, inv_1d_buf, dbl_2d_buf, pp, vv, grad, dcoef, hdiag, ww, ll_or_hh0_buf, tmpnxk_buf) || is_unfinished)) {
      *glm_err_ptr = SetGlmErr0(kGlmErrcodeFirthConvergeFail);
      BigstackReset(bigstack_mark);
      return 0;
    }
    ColMajorFmatrixVectorMultiplyStrided(xx, coefs, sample_ct, sample_ctav, pred_ct, firth_nm_sample_offsets_f);
    ZeroFArr(sample_ctav - sample_ct, &(firth_nm_sample_offsets_f[sample_ct]));
  }
  BigstackReset(bigstack_mark);
  return 0;
}

BoolErr FillSampleOffsetsD(const double* pheno_d, const double* covars_cmaj_d, uintptr_t sample_ct, uintptr_t covar_ct, CcResidualizeCtx* cc_residualize, GlmErr* glm_err_ptr) {
  unsigned char* bigstack_mark = g_bigstack_base;
  const uintptr_t sample_ctav = RoundUpPow2(sample_ct, kDoublePerDVec);
  const uintptr_t pred_ct = covar_ct + 1;
  const uintptr_t pred_ctav = RoundUpPow2(pred_ct, kDoublePerDVec);
  double* dbl_2d_buf;
  double* xx;
  double* coefs;
  double* hh;
  double* ll;
  double* pp;
  double* vv;
  double* grad;
  double* dcoef;
  double* ll_or_hh0_buf;
  MatrixInvertBuf1* inv_1d_buf = S_CAST(MatrixInvertBuf1*, bigstack_alloc(pred_ct * kMatrixInvertBuf1CheckedAlloc));
  if (unlikely((!inv_1d_buf) ||
               bigstack_alloc_d(sample_ctav * pred_ct, &xx) ||
               bigstack_alloc_d(pred_ctav, &coefs) ||
               bigstack_alloc_d(pred_ct * pred_ctav, &hh) ||
               bigstack_alloc_d(pred_ct * MAXV(pred_ct, 7), &dbl_2d_buf) ||
               bigstack_alloc_d(pred_ct * pred_ctav, &ll) ||
               bigstack_alloc_d(sample_ctav, &pp) ||
               bigstack_alloc_d(sample_ctav, &vv) ||
               bigstack_alloc_d(pred_ctav, &grad) ||
               bigstack_alloc_d(pred_ctav, &dcoef) ||
               bigstack_alloc_d(pred_ct * pred_ctav, &ll_or_hh0_buf))) {
    return 1;
  }
  FillDVec(sample_ct, 1.0, xx);
  for (uintptr_t pred_idx = 1; pred_idx != pred_ct; ++pred_idx) {
    double* write_row_start = &(xx[sample_ctav * pred_idx]);
    memcpy(write_row_start, &(covars_cmaj_d[sample_ct * (pred_idx - 1)]), sample_ct * sizeof(double));
    ZeroDArr(sample_ctav - sample_ct, &(write_row_start[sample_ct]));
  }
  uint32_t is_unfinished = 0;
  double* logistic_nm_sample_offsets_d = cc_residualize->logistic_nm_sample_offsets_d;
  double* firth_nm_sample_offsets_d = cc_residualize->firth_nm_sample_offsets_d;
  if (logistic_nm_sample_offsets_d) {
    if (unlikely(LogisticRegressionD(pheno_d, xx, nullptr, sample_ct, pred_ct, &is_unfinished, coefs, ll_or_hh0_buf, pp, vv, hh, grad, dcoef, inv_1d_buf, dbl_2d_buf) || is_unfinished)) {
      if (!firth_nm_sample_offsets_d) {
        *glm_err_ptr = SetGlmErr0(kGlmErrcodeLogisticConvergeFail);
        return 0;
      }
      cc_residualize->logistic_nm_sample_offsets_d = nullptr;
    }
    ColMajorMatrixVectorMultiplyStrided(xx, coefs, sample_ct, sample_ctav, pred_ct, logistic_nm_sample_offsets_d);
    ZeroDArr(sample_ctav - sample_ct, &(logistic_nm_sample_offsets_d[sample_ct]));
  }
  if (firth_nm_sample_offsets_d) {
    double* hdiag;
    double* ww;
    double* tmpnxk_buf;
    if (unlikely(bigstack_alloc_d(sample_ctav, &hdiag) ||
                 bigstack_alloc_d(sample_ctav, &ww) ||
                 bigstack_alloc_d(sample_ctav * pred_ct, &tmpnxk_buf))) {
      return 1;
    }
    ZeroDArr(pred_ctav, coefs);
    if (unlikely(FirthRegressionD(pheno_d, xx, nullptr, sample_ct, pred_ct, coefs, &is_unfinished, hh, inv_1d_buf, dbl_2d_buf, pp, vv, grad, dcoef, hdiag, ww, ll_or_hh0_buf, tmpnxk_buf) || is_unfinished)) {
      *glm_err_ptr = SetGlmErr0(kGlmErrcodeFirthConvergeFail);
      return 0;
    }
    ColMajorMatrixVectorMultiplyStrided(xx, coefs, sample_ct, sample_ctav, pred_ct, firth_nm_sample_offsets_d);
    ZeroDArr(sample_ctav - sample_ct, &(firth_nm_sample_offsets_d[sample_ct]));
  }
  BigstackReset(bigstack_mark);
  return 0;
}

BoolErr GlmAllocFillAndTestPhenoCovarsCc(const uintptr_t* sample_include, const uintptr_t* pheno_cc, const uintptr_t* covar_include, const PhenoCol* covar_cols, const char* covar_names, uintptr_t sample_ct, uint32_t domdev_third_p1, uintptr_t covar_ct, uint32_t local_covar_ct, uint32_t covar_max_nonnull_cat_ct, uintptr_t extra_cat_ct, uintptr_t max_covar_name_blen, double max_corr, double vif_thresh, uintptr_t xtx_state, GlmFlags glm_flags, uintptr_t** pheno_cc_collapsed_ptr, uintptr_t** gcount_case_interleaved_vec_ptr, float** pheno_f_ptr, double** pheno_d_ptr, RegressionNmPrecomp** nm_precomp_ptr, float** covars_cmaj_f_ptr, double** covars_cmaj_d_ptr, double** covar_beta_mults_ptr, CatCovarLayout* cat_layout, CcResidualizeCtx** cc_residualize_ptr, const char*** cur_covar_names_ptr, GlmErr* glm_err_ptr) {
  const uint32_t is_single_prec = (glm_flags / kfGlmSinglePrecCc) & 1;
  const uintptr_t sample_ctav = is_single_prec? RoundUpPow2(sample_ct, kFloatPerFVec) : RoundUpPow2(sample_ct, kDoublePerDVec);
  const uintptr_t new_covar_ct = covar_ct + extra_cat_ct;
  const uintptr_t new_nonlocal_covar_ct = new_covar_ct - local_covar_ct;
  const uint32_t sample_ctv = BitCtToVecCt(sample_ct);
  const uint32_t is_cc_residualize = !!(glm_flags & (kfGlmFirthResidualize | kfGlmCcResidualize));
  if (unlikely(bigstack_alloc_w(sample_ctv * kWordsPerVec, pheno_cc_collapsed_ptr) ||
               bigstack_alloc_kcp(new_covar_ct, cur_covar_names_ptr))) {
      return 1;
  }
  if (is_single_prec) {
    if (unlikely(bigstack_alloc_f(sample_ctav, pheno_f_ptr) ||
                 bigstack_alloc_f(new_nonlocal_covar_ct * sample_ctav, covars_cmaj_f_ptr))) {
      return 1;
    }
  } else {
    if (unlikely(bigstack_alloc_d(sample_ctav, pheno_d_ptr))) {
      return 1;
    }
  }
  if (is_cc_residualize) {
    assert(!local_covar_ct);
    // Interactions and local covariates prohibited with firth-residualize,
    // so xtx_state guaranteed to be nonzero.
    if (unlikely(BIGSTACK_ALLOC_X(CcResidualizeCtx, 1, cc_residualize_ptr))) {
      return 1;
    }
    (*cc_residualize_ptr)->logistic_nm_sample_offsets_f = nullptr;
    (*cc_residualize_ptr)->firth_nm_sample_offsets_f = nullptr;
    (*cc_residualize_ptr)->logistic_nm_sample_offsets_d = nullptr;
    (*cc_residualize_ptr)->firth_nm_sample_offsets_d = nullptr;
    if ((glm_flags & (kfGlmFirth | kfGlmCcResidualize)) == kfGlmCcResidualize) {
      if (is_single_prec) {
        if (unlikely(bigstack_alloc_f(sample_ctav, &((*cc_residualize_ptr)->logistic_nm_sample_offsets_f)))) {
          return 1;
        }
      } else {
        if (unlikely(bigstack_alloc_d(sample_ctav, &((*cc_residualize_ptr)->logistic_nm_sample_offsets_d)))) {
          return 1;
        }
      }
    }
    if (!(glm_flags & kfGlmNoFirth)) {
      if (is_single_prec) {
        if (unlikely(bigstack_alloc_f(sample_ctav, &((*cc_residualize_ptr)->firth_nm_sample_offsets_f)))) {
          return 1;
        }
      } else {
        if (unlikely(bigstack_alloc_d(sample_ctav, &((*cc_residualize_ptr)->firth_nm_sample_offsets_d)))) {
          return 1;
        }
      }
    }
    (*cc_residualize_ptr)->prefitted_pred_ct = 1 + new_covar_ct;
    (*cc_residualize_ptr)->domdev_third_p1 = domdev_third_p1;
    (*cc_residualize_ptr)->sample_ct = sample_ct;
  }
  double* corr_buf = nullptr;
  unsigned char* bigstack_mark = g_bigstack_base;
  *nm_precomp_ptr = nullptr;
  if (xtx_state) {
    if (unlikely(BIGSTACK_ALLOC_X(RegressionNmPrecomp, 1, nm_precomp_ptr))) {
      return 1;
    }
    (*nm_precomp_ptr)->resid_err_ssqs = nullptr;
    // x^2 + (2*xtx_state + 2)x + (5*xtx_state - 1)
    // 2x^2 + (2*xtx_state + 2)x + (5*xtx_state - 1)
    // 3x^2 + (4*xtx_state + 2)x + (8*xtx_state - 3)
    // 3x^2 + (4*xtx_state + 3)x + (8*xtx_state - 3)
    if (unlikely(bigstack_alloc_d(8 * xtx_state - 3 +
                                  new_covar_ct * (3 + 4 * xtx_state + 3 * new_covar_ct),
                                  &((*nm_precomp_ptr)->xtx_image)) ||
                 bigstack_alloc_d(new_covar_ct * (new_covar_ct + 1), &corr_buf))) {
      return 1;
    }
    (*nm_precomp_ptr)->covarx_dotprod_inv = nullptr;
    (*nm_precomp_ptr)->corr_inv = &((*nm_precomp_ptr)->xtx_image[(new_covar_ct + xtx_state + 1) * (new_covar_ct + xtx_state + 1)]);
    (*nm_precomp_ptr)->corr_image = &((*nm_precomp_ptr)->corr_inv[new_covar_ct * new_covar_ct]);
    (*nm_precomp_ptr)->corr_inv_sqrts = &((*nm_precomp_ptr)->corr_image[(new_covar_ct + xtx_state) * (new_covar_ct + xtx_state)]);
    (*nm_precomp_ptr)->xt_y_image = nullptr;
    bigstack_mark = R_CAST(unsigned char*, corr_buf);
  }

  double* covars_cmaj_d;
  double* covar_dotprod;
  double* inverse_corr_buf;
  if (unlikely(bigstack_alloc_d(new_nonlocal_covar_ct * sample_ct, &covars_cmaj_d) ||
               bigstack_alloc_d(new_nonlocal_covar_ct * new_nonlocal_covar_ct, &covar_dotprod) ||
               bigstack_alloc_d(new_nonlocal_covar_ct * new_nonlocal_covar_ct, &inverse_corr_buf))) {
    return 1;
  }
  if (!is_single_prec) {
    *covars_cmaj_d_ptr = covars_cmaj_d;
    bigstack_mark = R_CAST(unsigned char*, covar_dotprod);
  }
  uintptr_t* pheno_cc_collapsed = *pheno_cc_collapsed_ptr;
  FillPhenoCc(sample_include, pheno_cc, sample_ct, pheno_cc_collapsed, is_single_prec? *pheno_f_ptr : nullptr, is_single_prec? nullptr : *pheno_d_ptr);
  PglErr reterr = GlmFillAndTestCovars(sample_include, covar_include, covar_cols, covar_names, sample_ct, covar_ct, local_covar_ct, covar_max_nonnull_cat_ct, extra_cat_ct, max_covar_name_blen, max_corr, vif_thresh, !(glm_flags & (kfGlmIntercept | kfGlmInteraction)), covar_dotprod, corr_buf, inverse_corr_buf, covars_cmaj_d, covar_beta_mults_ptr, cat_layout, *cur_covar_names_ptr, glm_err_ptr);
  if (unlikely(reterr)) {
    return (reterr == kPglRetNomem);
  }
  if (is_single_prec) {
    const uint32_t sample_remv = sample_ctav - sample_ct;
    double* covar_read_iter = covars_cmaj_d;
    float* covar_write_iter = *covars_cmaj_f_ptr;
    for (uintptr_t covar_idx = 0; covar_idx != new_nonlocal_covar_ct; ++covar_idx) {
      for (uintptr_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
        *covar_write_iter++ = S_CAST(float, *covar_read_iter++);
      }
      ZeroFArr(sample_remv, covar_write_iter);
      covar_write_iter = &(covar_write_iter[sample_remv]);
    }
  }
  BigstackReset(bigstack_mark);
  if (xtx_state) {
    // error-out should be impossible
    InitNmPrecomp(covars_cmaj_d, covar_dotprod, corr_buf, inverse_corr_buf, sample_ct, 0, new_covar_ct, xtx_state, *nm_precomp_ptr);

    if (is_cc_residualize) {
      if (is_single_prec) {
        if (unlikely(FillSampleOffsetsF(*pheno_f_ptr, *covars_cmaj_f_ptr, sample_ct, new_covar_ct, *cc_residualize_ptr, glm_err_ptr))) {
          return 1;
        }
      } else {
        if (unlikely(FillSampleOffsetsD(*pheno_d_ptr, *covars_cmaj_d_ptr, sample_ct, new_covar_ct, *cc_residualize_ptr, glm_err_ptr))) {
          return 1;
        }
      }
      if (unlikely(*glm_err_ptr)) {
        return 0;
      }
      // probable todo: print fitted coefficients and standard errors to log
    }
  }
  if (gcount_case_interleaved_vec_ptr) {
    if (unlikely(bigstack_alloc_w(sample_ctv * kWordsPerVec, gcount_case_interleaved_vec_ptr))) {
      return 1;
    }
    ZeroTrailingWords(BitCtToWordCt(sample_ct), pheno_cc_collapsed);
    FillInterleavedMaskVec(pheno_cc_collapsed, sample_ctv, *gcount_case_interleaved_vec_ptr);
  }
  return 0;
}

uintptr_t GetLogisticWorkspaceSizeD(uint32_t sample_ct, uint32_t biallelic_predictor_ct, uint32_t domdev_third_p1, uint32_t max_extra_allele_ct, uint32_t constraint_ct, uint32_t xmain_ct, uint32_t gcount_cc, uint32_t is_sometimes_firth, uint32_t is_cc_residualize) {
  // sample_ctav * max_predictor_ct < 2^31, and sample_ct >=
  // biallelic_predictor_ct, so no overflows?
  // could round everything up to multiples of 16 instead of 64
  const uint32_t max_predictor_ct = biallelic_predictor_ct + max_extra_allele_ct;
  const uint32_t sample_ctav = RoundUpPow2(sample_ct, kDoublePerDVec);
  const uint32_t max_predictor_ctav = RoundUpPow2(max_predictor_ct, kDoublePerDVec);
  // sample_nm, pheno_cc_nm, tmp_nm = sample_ctl words
  uintptr_t workspace_size = 3 * RoundUpPow2(BitCtToWordCt(sample_ct) * sizeof(intptr_t), kCacheline);

  // yy = sample_ctav doubles
  workspace_size += RoundUpPow2(sample_ctav * sizeof(double), kCacheline);

  // xx = (max_predictor_ct + main_mutated + main_omitted) * sample_ctav
  //      doubles
  workspace_size += RoundUpPow2((max_predictor_ct + xmain_ct) * sample_ctav * sizeof(double), kCacheline);

  // hh = max_predictor_ct * max_predictor_ctav doubles
  workspace_size += RoundUpPow2(max_predictor_ct * max_predictor_ctav * sizeof(double), kCacheline);

  // pp, vv = sample_ctav doubles
  workspace_size += 2 * RoundUpPow2(sample_ctav * sizeof(double), kCacheline);

  // coef, grad, dcoef = max_predictor_ctav doubles
  workspace_size += 3 * RoundUpPow2(max_predictor_ctav * sizeof(double), kCacheline);

  // ll = max_predictor_ct * max_predictor_ctav doubles
  // (technically not needed in pure-Firth case)
  workspace_size += RoundUpPow2(max_predictor_ct * max_predictor_ctav * sizeof(double), kCacheline);

  // semicomputed_biallelic_xtx
  workspace_size += RoundUpPow2(biallelic_predictor_ct * biallelic_predictor_ct * sizeof(double), kCacheline);

  // semicomputed_biallelic_corr_matrix
  workspace_size += RoundUpPow2((biallelic_predictor_ct - 1) * (biallelic_predictor_ct - 1) * sizeof(double), kCacheline);

  // semicomputed_biallelic_inv_corr_sqrts
  workspace_size += RoundUpPow2(biallelic_predictor_ct * sizeof(double), kCacheline);

  // inv_1d_buf
  workspace_size += RoundUpPow2(max_predictor_ct * kMatrixInvertBuf1CheckedAlloc, kCacheline);

  // dbl_2d_buf = max_predictor_ct * max_predictor_ct doubles, or VIF/Firth
  //              (which can be max_predictor_ct * 7 doubles)
  workspace_size += RoundUpPow2(max_predictor_ct * MAXV(max_predictor_ct, 7) * sizeof(double), kCacheline);

  // a1_dosages, a1_case_dosages
  workspace_size += RoundUpPow2((2 + max_extra_allele_ct) * sizeof(double) * 2, kCacheline);

  // machr2_dosage_sums, machr2_dosage_ssqs
  workspace_size += RoundUpPow2((2 + max_extra_allele_ct) * sizeof(uint64_t) * 2, kCacheline);

  if (gcount_cc && max_extra_allele_ct) {
    // case_one_cts, case_two_cts
    workspace_size += RoundUpPow2((2 + max_extra_allele_ct) * sizeof(int32_t) * 2, kCacheline);
  }

  // predictor_dotprod_buf
  workspace_size += RoundUpPow2(max_predictor_ct * max_predictor_ct * sizeof(double), kCacheline);

  const uintptr_t other_2d_byte_ct = max_predictor_ct * MAXV(max_predictor_ct, 3) * sizeof(double);
  // inverse_corr_buf/half_inverted_buf
  workspace_size += RoundUpPow2(other_2d_byte_ct, kCacheline);

  if (is_sometimes_firth) {
    // hdiag, ww = sample_ctav doubles
    workspace_size += 2 * RoundUpPow2(sample_ctav * sizeof(double), kCacheline);

    // hh0 = max_predictor_ct * max_predictor_ctav doubles
    workspace_size += RoundUpPow2(max_predictor_ct * max_predictor_ctav * sizeof(double), kCacheline);

    // tmpnxk_buf = max_predictor_ct * sample_ctav doubles
    workspace_size += RoundUpPow2(max_predictor_ct * sample_ctav * sizeof(double), kCacheline);
  }
  if (is_cc_residualize) {
    // mean_centered_pmaj_buf = (domdev_third_p1 + max_extra_allele_ct) *
    //   sample_ctav doubles
    workspace_size += RoundUpPow2((domdev_third_p1 + max_extra_allele_ct) * sample_ctav * sizeof(double), kCacheline);

    // sample_offsets_buf
    workspace_size += RoundUpPow2(sample_ctav * sizeof(double), kCacheline);
  }
  if (constraint_ct) {
    // tmphxs_buf, h_transpose_buf = constraint_ct * max_predictor_ctav doubles
    workspace_size += 2 * RoundUpPow2(constraint_ct * max_predictor_ctav * sizeof(double), kCacheline);

    // inner_buf = constraint_ct * constraint_ct
    workspace_size += RoundUpPow2(constraint_ct * constraint_ct * sizeof(double), kCacheline);

    // outer_buf = constraint_ct
    workspace_size += RoundUpPow2(constraint_ct * sizeof(double), kCacheline);

    // constraints_con_major = constraint_ct * max_predictor_ct
    workspace_size += RoundUpPow2(constraint_ct * max_predictor_ct * sizeof(double), kCacheline);
  }
  return workspace_size;
}


// Fills coef[] with a starting point for the regression on
// nm_predictors_pmaj, and returns 1; or returns 0 with coef[] zeroed out if
// the usual cold start should be used.
// The starting point is one Newton step away from the covariate-only model in
// *start, computed in O(sample_ct * predictor_ct) time since the
// covariate-only information matrix has already been inverted.  With missing
// genotypes, that matrix is slightly off, but we only need an approximation.
//
// With unbalanced case/control counts, a full Newton step from the null model
// can drastically overshoot: if p ~= 0.01 and all carriers are cases, the step
// is ~100 when the log-odds ratio estimate should be ~5-10.  Iterating from
// zero (p = 0.5) doesn't have this problem, so we leave variants with large
// or very uncertain steps to the cold start.
//
// vg_buf must have space for sample_ct elements, and ab_buf must have space
// for 5 * predictor_ct doubles.
static uint32_t LogisticStartStepD(const LogisticStart* start, const double* nm_predictors_pmaj, const double* nm_pheno, const uintptr_t* sample_nm, uint32_t nm_sample_ct, uint32_t missing_ct, uint32_t predictor_ct, double* vg_buf, double* dot_buf, double* ab_buf, double* coef) {
  ZeroDArr(RoundUpPow2(predictor_ct, kDoublePerDVec), coef);
  const uint32_t null_pred_ct = start->pred_ct;
  if ((!start->is_ok) || (predictor_ct != null_pred_ct + 1)) {
    return 0;
  }
  const uintptr_t nm_sample_ctav = RoundUpPow2(nm_sample_ct, kDoublePerDVec);
  const double* geno_col = &(nm_predictors_pmaj[nm_sample_ctav]);
  const double* resid = start->resid_d;
  const double* vv = start->vv_d;
  if (missing_ct && start->is_linear) {
    double case_ct = 0.0;
    for (uint32_t sample_idx = 0; sample_idx != nm_sample_ct; ++sample_idx) {
      case_ct += nm_pheno[sample_idx];
    }
    const double pbar = case_ct / u31tod(nm_sample_ct);
    for (uint32_t sample_idx = 0; sample_idx != nm_sample_ct; ++sample_idx) {
      vg_buf[sample_idx] = nm_pheno[sample_idx] - pbar;
    }
    ZeroDArr(nm_sample_ctav - nm_sample_ct, &(vg_buf[nm_sample_ct]));
    double* xtg = ab_buf;
    double* xty = &(ab_buf[predictor_ct]);
    ColMajorVectorMatrixMultiplyStrided(geno_col, nm_predictors_pmaj, nm_sample_ct, nm_sample_ctav, predictor_ct, xtg);
    ColMajorVectorMatrixMultiplyStrided(vg_buf, nm_predictors_pmaj, nm_sample_ct, nm_sample_ctav, predictor_ct, xty);
    return LogisticStartLinearNm(start, xtg, xty, nm_sample_ct, pbar, &(ab_buf[2 * predictor_ct]), coef);
  }
  double score = 0.0;
  double gvg = 0.0;
  double vg_sum = 0.0;
  if (!missing_ct) {
    for (uint32_t sample_idx = 0; sample_idx != nm_sample_ct; ++sample_idx) {
      vg_buf[sample_idx] = vv[sample_idx] * geno_col[sample_idx];
    }
    ZeroDArr(nm_sample_ctav - nm_sample_ct, &(vg_buf[nm_sample_ct]));
    score = S_CAST(double, DotprodD(resid, geno_col, nm_sample_ct));
  } else {
    uintptr_t sample_midx_base = 0;
    uintptr_t sample_nm_bits = sample_nm[0];
    for (uint32_t sample_idx = 0; sample_idx != nm_sample_ct; ++sample_idx) {
      const uintptr_t sample_midx = BitIter1(sample_nm, &sample_midx_base, &sample_nm_bits);
      const double cur_geno = geno_col[sample_idx];
      vg_buf[sample_idx] = vv[sample_midx] * cur_geno;
      score += S_CAST(double, resid[sample_midx] * cur_geno);
    }
    ZeroDArr(nm_sample_ctav - nm_sample_ct, &(vg_buf[nm_sample_ct]));
  }
  // dot_buf[0] = intercept . Vg, dot_buf[1] = g . Vg, dot_buf[2..] =
  // covariates . Vg
  ColMajorVectorMatrixMultiplyStrided(vg_buf, nm_predictors_pmaj, nm_sample_ct, nm_sample_ctav, predictor_ct, dot_buf);
  vg_sum = S_CAST(double, dot_buf[0]);
  gvg = S_CAST(double, dot_buf[1]);
  double* aa = ab_buf;
  double* bb = &(ab_buf[null_pred_ct]);
  aa[0] = vg_sum;
  for (uint32_t pred_idx = 1; pred_idx != null_pred_ct; ++pred_idx) {
    aa[pred_idx] = S_CAST(double, dot_buf[pred_idx + 1]);
  }
  const double* inv_row = start->inv_info;
  const double inv_mult = start->inv_mult;
  double explained = 0.0;
  for (uint32_t row_idx = 0; row_idx != null_pred_ct; ++row_idx) {
    double dxx = 0.0;
    for (uint32_t col_idx = 0; col_idx != null_pred_ct; ++col_idx) {
      dxx += inv_row[col_idx] * aa[col_idx];
    }
    bb[row_idx] = dxx * inv_mult;
    explained += bb[row_idx] * aa[row_idx];
    inv_row = &(inv_row[null_pred_ct]);
  }
  const double schur = gvg - explained;
  // (schur < 1) corresponds to a standard error greater than 1; that's e.g. a
  // handful of carriers who are all expected to be controls.  One-step
  // estimates are useless there, and Firth regression, which doesn't perform
  // step-halving, may even enter a cycle.
  if (!((schur > 1e-4 * gvg) && (schur > 1.0))) {
    return 0;
  }
  const double beta = score / schur;
  if (!(fabs(beta) < kLogisticStartMaxStep)) {
    return 0;
  }
  const double* null_coefs = start->coefs;
  coef[0] = S_CAST(double, null_coefs[0] - beta * bb[0]);
  coef[1] = S_CAST(double, beta);
  for (uint32_t pred_idx = 1; pred_idx != null_pred_ct; ++pred_idx) {
    coef[pred_idx + 1] = S_CAST(double, null_coefs[pred_idx] - beta * bb[pred_idx]);
  }
  return 1;
}

THREAD_FUNC_DECL GlmLogisticThreadD(void* raw_arg) {
  ThreadGroupFuncArg* arg = S_CAST(ThreadGroupFuncArg*, raw_arg);
  const uintptr_t tidx = arg->tidx;
  GlmLogisticCtx* ctx = S_CAST(GlmLogisticCtx*, arg->sharedp->context);
  GlmCtx* common = ctx->common;

  PgenReader* pgrp = common->pgr_ptrs[tidx];
  PgenVariant pgv;
  pgv.genovec = common->genovecs[tidx];
  pgv.dosage_present = nullptr;
  pgv.dosage_main = nullptr;
  if (common->dosage_presents) {
    pgv.dosage_present = common->dosage_presents[tidx];
    pgv.dosage_main = common->dosage_mains[tidx];
  }
  unsigned char* workspace_buf = common->workspace_bufs[tidx];
  uint32_t* md_u;
  int32_t* md_d;
  uint32_t* md_hc_cts;
  GlmInitThreadMultidosage(common, workspace_buf, &pgv, &md_u, &md_d, &md_hc_cts);
  const uintptr_t* variant_include = common->variant_include;
  const uintptr_t* allele_idx_offsets = common->allele_idx_offsets;
  const AlleleCode* omitted_alleles = common->omitted_alleles;
  const uintptr_t* sex_male_collapsed = common->sex_male_collapsed;
  const ChrInfo* cip = common->cip;
  const uint32_t* subset_chr_fo_vidx_start = common->subset_chr_fo_vidx_start;
  const uint32_t calc_thread_ct = GetThreadCt(arg->sharedp);
  const GlmFlags glm_flags = common->glm_flags;
  const uint32_t add_interactions = (glm_flags / kfGlmInteraction) & 1;
  const uint32_t hide_covar = (glm_flags / kfGlmHideCovar) & 1;
  const uint32_t include_intercept = (glm_flags / kfGlmIntercept) & 1;
  const uint32_t is_sometimes_firth = !(glm_flags & kfGlmNoFirth);
  const uint32_t is_always_firth = (glm_flags / kfGlmFirth) & 1;
  const uint32_t model_dominant = (glm_flags / kfGlmDominant) & 1;
  const uint32_t model_recessive = (glm_flags / kfGlmRecessive) & 1;
  const uint32_t model_hetonly = (glm_flags / kfGlmHetonly) & 1;
  const uint32_t model_hethom = (glm_flags / kfGlmHethom) & 1;
  const double max_corr = common->max_corr;
  const double vif_thresh = common->vif_thresh;
  const uint32_t domdev_third = model_hethom || (glm_flags & kfGlmGenotypic);
  const uint32_t domdev_third_p1 = domdev_third + 1;
  const uint32_t reported_pred_uidx_start = 1 - include_intercept;
  const uint32_t x_code = cip->xymt_codes[kChrOffsetX];
  const uint32_t y_code = cip->xymt_codes[kChrOffsetY];
  const uint32_t is_xchr_model_1 = common->is_xchr_model_1;
  const uintptr_t max_reported_test_ct = common->max_reported_test_ct;
  const uintptr_t local_covar_ct = common->local_covar_ct;
  const uint32_t max_extra_allele_ct = common->max_extra_allele_ct;
  // bugfix (20 Mar 2020): Also need to exclude dominant/recessive.
  const uint32_t beta_se_multiallelic_fused = (!domdev_third) && (!model_dominant) && (!model_recessive) && (!model_hetonly) && (!common->tests_flag) && (!add_interactions);
  uintptr_t max_sample_ct = MAXV(common->sample_ct, common->sample_ct_x);
  if (max_sample_ct < common->sample_ct_y) {
    max_sample_ct = common->sample_ct_y;
  }
  SetPgvThreadMhcNull(max_sample_ct, tidx, common->thread_mhc, &pgv);
  pgv.patch_01_ct = 0;
  pgv.patch_10_ct = 0;
  pgv.multidosage_sample_ct = 0;
  uint32_t variant_idx_offset = 0;
  uint32_t allele_ct = 2;
  uint32_t omitted_allele_idx = 0;
  uint32_t extra_regression_ct = 0;
  double main_dosage_sum = 0.0;
  double main_dosage_ssq = 0.0;
  uint32_t parity = 0;
  uint64_t new_err_info = 0;
  do {
    const uintptr_t cur_block_variant_ct = common->cur_block_variant_ct;
    uint32_t variant_bidx = (tidx * cur_block_variant_ct) / calc_thread_ct;
    const uint32_t variant_bidx_end = ((tidx + 1) * cur_block_variant_ct) / calc_thread_ct;
    uintptr_t variant_uidx_base;
    uintptr_t variant_include_bits;
    BitIter1Start(variant_include, common->read_variant_uidx_starts[tidx], &variant_uidx_base, &variant_include_bits);

    double* beta_se_iter = common->block_beta_se;
    uintptr_t allele_bidx = variant_bidx;
    if (max_extra_allele_ct) {
      allele_bidx = variant_bidx + CountExtraAlleles(variant_include, allele_idx_offsets, common->read_variant_uidx_starts[0], common->read_variant_uidx_starts[tidx], 0);
    }
    if (beta_se_multiallelic_fused) {
      beta_se_iter = &(beta_se_iter[2 * max_reported_test_ct * variant_bidx]);
    } else {
      beta_se_iter = &(beta_se_iter[2 * max_reported_test_ct * allele_bidx]);
    }

    LogisticAuxResult* block_aux_iter = &(ctx->block_aux[allele_bidx]);
    const double* local_covars_iter = nullptr;
    if (local_covar_ct) {
      local_covars_iter = &(ctx->local_covars_vcmaj_d[parity][variant_bidx * max_sample_ct * local_covar_ct]);
    }
    while (variant_bidx < variant_bidx_end) {
      const uint32_t variant_idx = variant_bidx + variant_idx_offset;
      const uint32_t chr_fo_idx = LastLeqU32(subset_chr_fo_vidx_start, 0, cip->chr_ct, variant_idx);
      // const uint32_t chr_fo_idx = LowerBoundNonemptyU32(&(subset_chr_fo_vidx_start[1]), cip->chr_ct, variant_idx + 1);
      const uint32_t chr_idx = cip->chr_file_order[chr_fo_idx];
      uint32_t cur_variant_bidx_end = subset_chr_fo_vidx_start[chr_fo_idx + 1] - variant_idx_offset;
      if (cur_variant_bidx_end > variant_bidx_end) {
        cur_variant_bidx_end = variant_bidx_end;
      }
      // "regular" = not all-female special case.
      const uint32_t is_haploid = IsSet(cip->haploid_mask, chr_idx);
      const uint32_t is_regular_x = is_haploid && (chr_idx == x_code);
      const uint32_t is_y = (chr_idx == y_code);
      const uint32_t is_nonx_haploid = is_haploid && (!is_regular_x);
      const uintptr_t* cur_sample_include;
      const uint32_t* cur_sample_include_cumulative_popcounts;
      const uintptr_t* cur_pheno_cc;
      const uintptr_t* cur_gcount_case_interleaved_vec;
      const double* cur_pheno;
      const RegressionNmPrecomp* nm_precomp;
      const double* cur_covars_cmaj;
      const uintptr_t* cur_parameter_subset;
      const uintptr_t* cur_joint_test_params;
      const CcResidualizeCtx* cur_cc_residualize;
      const LogisticStart* start_info;
      uint32_t cur_sample_ct;
      uint32_t cur_covar_ct;
      uint32_t cur_constraint_ct;
      uint32_t cur_is_always_firth;
      if (is_y && common->sample_include_y) {
        cur_sample_include = common->sample_include_y;
        cur_sample_include_cumulative_popcounts = common->sample_include_y_cumulative_popcounts;
        cur_pheno_cc = ctx->pheno_y_cc;
        cur_gcount_case_interleaved_vec = ctx->gcount_case_interleaved_vec_y;
        cur_pheno = ctx->pheno_y_d;
        nm_precomp = common->nm_precomp_y;
        cur_covars_cmaj = ctx->covars_cmaj_y_d;
        cur_parameter_subset = common->parameter_subset_y;
        cur_joint_test_params = common->joint_test_params_y;
        cur_cc_residualize = ctx->cc_residualize_y;
        start_info = &(ctx->start_y);
        cur_sample_ct = common->sample_ct_y;
        cur_covar_ct = common->covar_ct_y;
        cur_constraint_ct = common->constraint_ct_y;
        cur_is_always_firth = is_always_firth || ctx->separation_found_y;
      } else if (is_regular_x && common->sample_include_x) {
        cur_sample_include = common->sample_include_x;
        cur_sample_include_cumulative_popcounts = common->sample_include_x_cumulative_popcounts;
        cur_pheno_cc = ctx->pheno_x_cc;
        cur_gcount_case_interleaved_vec = ctx->gcount_case_interleaved_vec_x;
        cur_pheno = ctx->pheno_x_d;
        nm_precomp = common->nm_precomp_x;
        cur_covars_cmaj = ctx->covars_cmaj_x_d;
        cur_parameter_subset = common->parameter_subset_x;
        cur_joint_test_params = common->joint_test_params_x;
        cur_cc_residualize = ctx->cc_residualize_x;
        start_info = &(ctx->start_x);
        cur_sample_ct = common->sample_ct_x;
        cur_covar_ct = common->covar_ct_x;
        cur_constraint_ct = common->constraint_ct_x;
        cur_is_always_firth = is_always_firth || ctx->separation_found_x;
      } else {
        cur_sample_include = common->sample_include;
        cur_sample_include_cumulative_popcounts = common->sample_include_cumulative_popcounts;
        cur_pheno_cc = ctx->pheno_cc;
        cur_gcount_case_interleaved_vec = ctx->gcount_case_interleaved_vec;
        cur_pheno = ctx->pheno_d;
        nm_precomp = common->nm_precomp;
        cur_covars_cmaj = ctx->covars_cmaj_d;
        cur_parameter_subset = common->parameter_subset;
        cur_joint_test_params = common->joint_test_params;
        cur_cc_residualize = ctx->cc_residualize;
        start_info = &(ctx->start);
        cur_sample_ct = common->sample_ct;
        cur_covar_ct = common->covar_ct;
        cur_constraint_ct = common->constraint_ct;
        cur_is_always_firth = is_always_firth || ctx->separation_found;
      }
      const uint32_t sample_ctl = BitCtToWordCt(cur_sample_ct);
      const uint32_t sample_ctav = RoundUpPow2(cur_sample_ct, kDoublePerDVec);
      const uint32_t cur_case_ct = PopcountWords(cur_pheno_cc, sample_ctl);
      const uint32_t cur_biallelic_predictor_ct_base = 2 + domdev_third + cur_covar_ct * (1 + add_interactions * domdev_third_p1);
      uint32_t cur_biallelic_predictor_ct = cur_biallelic_predictor_ct_base;
      uint32_t literal_covar_ct = cur_covar_ct;
      if (cur_parameter_subset) {
        cur_biallelic_predictor_ct = PopcountWords(cur_parameter_subset, BitCtToWordCt(cur_biallelic_predictor_ct_base));
        literal_covar_ct = PopcountBitRange(cur_parameter_subset, 2 + domdev_third, 2 + domdev_third + cur_covar_ct);
      }
      const uint32_t max_predictor_ct = cur_biallelic_predictor_ct + max_extra_allele_ct;
      const uint32_t max_predictor_ctav = RoundUpPow2(max_predictor_ct, kDoublePerDVec);
      uint32_t reported_pred_uidx_biallelic_end;
      if (hide_covar) {
        if (!cur_parameter_subset) {
          reported_pred_uidx_biallelic_end = 2 + domdev_third;
        } else {
          reported_pred_uidx_biallelic_end = 1 + IsSet(cur_parameter_subset, 1) + domdev_third;
        }
      } else {
        reported_pred_uidx_biallelic_end = cur_biallelic_predictor_ct;
      }
      // nm_predictors_pmaj_buf may require up to two extra columns omitted
      // from the main regression.
      // 1. In the multiallelic dominant/recessive/hetonly/hethom cases, the
      //    original genotype column does not appear in the regression, and
      //    we'd rather not reconstruct it from genovec, etc. when we need to
      //    swap it out for another allele, so we keep the original genotype in
      //    an extra column.
      //    To reduce code bloat, we now handle the biallelic cases in the same
      //    way; this is one of the more peripheral code paths so adding more
      //    complexity to speed it up is less justifiable.
      // 2. If --parameters excludes the main (possibly
      //    dominant/recessive/hetonly) genotype column but does care about an
      //    interaction, we want a copy of what the main genotype column's
      //    contents would have been to refer to.
      const uint32_t main_omitted = cur_parameter_subset && (!IsSet(cur_parameter_subset, 1));
      const uint32_t main_mutated = model_dominant || model_recessive || model_hetonly || model_hethom;
      unsigned char* workspace_iter = workspace_buf;
      uintptr_t* sample_nm = S_CAST(uintptr_t*, arena_alloc_raw_rd(sample_ctl * sizeof(intptr_t), &workspace_iter));
      uintptr_t* pheno_cc_nm = S_CAST(uintptr_t*, arena_alloc_raw_rd(sample_ctl * sizeof(intptr_t), &workspace_iter));
      uintptr_t* tmp_nm = S_CAST(uintptr_t*, arena_alloc_raw_rd(sample_ctl * sizeof(intptr_t), &workspace_iter));
      double* nm_pheno_buf = S_CAST(double*, arena_alloc_raw_rd(sample_ctav * sizeof(double), &workspace_iter));
      double* nm_predictors_pmaj_buf = S_CAST(double*, arena_alloc_raw_rd((max_predictor_ct + main_mutated + main_omitted) * sample_ctav * sizeof(double), &workspace_iter));
      double* coef_return = S_CAST(double*, arena_alloc_raw_rd(max_predictor_ctav * sizeof(double), &workspace_iter));
      double* hh_return = S_CAST(double*, arena_alloc_raw_rd(max_predictor_ct * max_predictor_ctav * sizeof(double), &workspace_iter));
      double* pp_buf = S_CAST(double*, arena_alloc_raw_rd(sample_ctav * sizeof(double), &workspace_iter));
      double* sample_variance_buf = S_CAST(double*, arena_alloc_raw_rd(sample_ctav * sizeof(double), &workspace_iter));
      double* gradient_buf = S_CAST(double*, arena_alloc_raw_rd(max_predictor_ctav * sizeof(double), &workspace_iter));
      double* dcoef_buf = S_CAST(double*, arena_alloc_raw_rd(max_predictor_ctav * sizeof(double), &workspace_iter));
      double* cholesky_decomp_return = S_CAST(double*, arena_alloc_raw_rd(max_predictor_ct * max_predictor_ctav * sizeof(double), &workspace_iter));

      double* semicomputed_biallelic_xtx = S_CAST(double*, arena_alloc_raw_rd(cur_biallelic_predictor_ct * cur_biallelic_predictor_ct * sizeof(double), &workspace_iter));
      // currently overallocates
      double* semicomputed_biallelic_corr_matrix = S_CAST(double*, arena_alloc_raw_rd((cur_biallelic_predictor_ct - 1) * (cur_biallelic_predictor_ct - 1) * sizeof(double), &workspace_iter));
      double* semicomputed_biallelic_inv_corr_sqrts = S_CAST(double*, arena_alloc_raw_rd(cur_biallelic_predictor_ct * sizeof(double), &workspace_iter));

      MatrixInvertBuf1* inv_1d_buf = S_CAST(MatrixInvertBuf1*, arena_alloc_raw_rd(max_predictor_ct * kMatrixInvertBuf1CheckedAlloc, &workspace_iter));
      const uintptr_t dbl_2d_byte_ct = RoundUpPow2(max_predictor_ct * MAXV(max_predictor_ct, 7) * sizeof(double), kCacheline);
      double* dbl_2d_buf = S_CAST(double*, arena_alloc_raw(dbl_2d_byte_ct, &workspace_iter));
      double* a1_dosages = S_CAST(double*, arena_alloc_raw_rd((max_extra_allele_ct + 2) * sizeof(double) * 2, &workspace_iter));
      double* a1_case_dosages = &(a1_dosages[max_extra_allele_ct + 2]);
      uint64_t* machr2_dosage_sums = S_CAST(uint64_t*, arena_alloc_raw_rd((max_extra_allele_ct + 2) * sizeof(uint64_t) * 2, &workspace_iter));
      uint64_t* machr2_dosage_ssqs = &(machr2_dosage_sums[max_extra_allele_ct + 2]);
      uint32_t* case_one_cts = nullptr;
      uint32_t* case_two_cts = nullptr;
      if (cur_gcount_case_interleaved_vec && max_extra_allele_ct) {
        case_one_cts = S_CAST(uint32_t*, arena_alloc_raw_rd((max_extra_allele_ct + 2) * sizeof(int32_t) * 2, &workspace_iter));
        case_two_cts = &(case_one_cts[max_extra_allele_ct + 2]);
      }
      double* predictor_dotprod_buf = S_CAST(double*, arena_alloc_raw_rd(max_predictor_ct * max_predictor_ct * sizeof(double), &workspace_iter));
      const uintptr_t other_2d_byte_ct = RoundUpPow2(max_predictor_ct * MAXV(max_predictor_ct, 3) * sizeof(double), kCacheline);
      double* inverse_corr_buf = S_CAST(double*, arena_alloc_raw(other_2d_byte_ct, &workspace_iter));

      // these could use the same memory, but not a big deal, use the less
      // bug-prone approach for now
      // Firth-only
      double* hdiag_buf = nullptr;
      double* score_buf = nullptr;
      double* hh0_buf = nullptr;
      double* tmpnxk_buf = nullptr;
      if (is_sometimes_firth) {
        hdiag_buf = S_CAST(double*, arena_alloc_raw_rd(sample_ctav * sizeof(double), &workspace_iter));
        score_buf = S_CAST(double*, arena_alloc_raw_rd(sample_ctav * sizeof(double), &workspace_iter));
        hh0_buf = S_CAST(double*, arena_alloc_raw_rd(max_predictor_ct * max_predictor_ctav * sizeof(double), &workspace_iter));
        tmpnxk_buf = S_CAST(double*, arena_alloc_raw_rd(max_predictor_ct * sample_ctav * sizeof(double), &workspace_iter));
      }
      double* mean_centered_pmaj_buf = nullptr;
      double* sample_offsets_buf = nullptr;
      if (cur_cc_residualize) {
        mean_centered_pmaj_buf = S_CAST(double*, arena_alloc_raw_rd(sample_ctav * sizeof(double) * (domdev_third_p1 + max_extra_allele_ct), &workspace_iter));
        sample_offsets_buf = S_CAST(double*, arena_alloc_raw_rd(sample_ctav * sizeof(double), &workspace_iter));
      }

      // joint test only
      double* tmphxs_buf = nullptr;
      double* h_transpose_buf = nullptr;
      double* inner_buf = nullptr;
      double* outer_buf = nullptr;
      double* cur_constraints_con_major = nullptr;
      if (cur_constraint_ct) {
        tmphxs_buf = S_CAST(double*, arena_alloc_raw_rd(cur_constraint_ct * max_predictor_ctav * sizeof(double), &workspace_iter));
        h_transpose_buf = S_CAST(double*, arena_alloc_raw_rd(cur_constraint_ct * max_predictor_ctav * sizeof(double), &workspace_iter));
        inner_buf = S_CAST(double*, arena_alloc_raw_rd(cur_constraint_ct * cur_constraint_ct * sizeof(double), &workspace_iter));
        outer_buf = S_CAST(double*, arena_alloc_raw_rd(cur_constraint_ct * sizeof(double), &workspace_iter));
        cur_constraints_con_major = S_CAST(double*, arena_alloc_raw_rd(cur_constraint_ct * max_predictor_ct * sizeof(double), &workspace_iter));
        ZeroDArr(cur_constraint_ct * max_predictor_ct, cur_constraints_con_major);
        const uint32_t first_joint_test_idx = AdvTo1Bit(cur_joint_test_params, 0);
        cur_constraints_con_major[first_joint_test_idx] = 1.0;
        // Rest of this matrix must be updated later, since cur_predictor_ct
        // changes at multiallelic variants.
      }
      assert(S_CAST(uintptr_t, workspace_iter - workspace_buf) == GetLogisticWorkspaceSizeD(cur_sample_ct, cur_biallelic_predictor_ct, domdev_third_p1, max_extra_allele_ct, cur_constraint_ct, main_mutated + main_omitted, cur_gcount_case_interleaved_vec != nullptr, is_sometimes_firth, cur_cc_residualize != nullptr));
      // Fast path for categorical covariates and mutually exclusive 0/1
      // covariate groups (no local covariates).  Its scratch space follows the
      // regular workspace; see CatWorkspaceBytes().
      const CatCovarLayout* cat_layout;
      if (is_y && common->sample_include_y) {
        cat_layout = &(ctx->cat_layout_y);
      } else if (is_regular_x && common->sample_include_x) {
        cat_layout = &(ctx->cat_layout_x);
      } else {
        cat_layout = &(ctx->cat_layout);
      }
      uint32_t cat_ok = ctx->cat_enabled && cat_layout->family_ct && (!local_covar_ct);
      double* cat_scratch = nullptr;
      CatSet cat_set;
      if (cat_ok) {
        assert(cat_layout->sample_ct == cur_sample_ct);
        const uint32_t kept_dummy_ct = CatKeptDummyCt(cat_layout, cur_parameter_subset, domdev_third);
        const uintptr_t cat_scratch_dbl_ct = CatScratchDoubleCt(cat_layout, max_predictor_ct, kept_dummy_ct, cur_sample_ct);
        cat_scratch = S_CAST(double*, arena_alloc_raw_rd(cat_scratch_dbl_ct * sizeof(double), &workspace_iter));
        uint32_t* cat_u32_buf = S_CAST(uint32_t*, arena_alloc_raw_rd(CatU32Ct(cat_layout, cur_sample_ct) * sizeof(int32_t), &workspace_iter));
        CatSetInit(cat_layout, cur_parameter_subset, 2 + domdev_third, 2 + domdev_third - main_omitted, 0, CatSetDoubles(cat_layout, cat_scratch, cat_scratch_dbl_ct), cat_u32_buf, &cat_set);
        cat_ok = (cat_set.family_ct != 0);
      }
      const double cur_sample_ct_recip = 1.0 / u31tod(cur_sample_ct);
      const double cur_sample_ct_m1_recip = 1.0 / u31tod(cur_sample_ct - 1);
      const double* corr_inv = nullptr;
      if (nm_precomp) {
        memcpy(semicomputed_biallelic_xtx, nm_precomp->xtx_image, cur_biallelic_predictor_ct * cur_biallelic_predictor_ct * sizeof(double));
        corr_inv = nm_precomp->corr_inv;
        const uintptr_t nongeno_pred_ct = cur_biallelic_predictor_ct - domdev_third - 2;
        const uintptr_t nonintercept_biallelic_pred_ct = cur_biallelic_predictor_ct - 1;
        memcpy(semicomputed_biallelic_corr_matrix, nm_precomp->corr_image, nonintercept_biallelic_pred_ct * nonintercept_biallelic_pred_ct * sizeof(double));
        memcpy(&(semicomputed_biallelic_inv_corr_sqrts[domdev_third_p1]), nm_precomp->corr_inv_sqrts, nongeno_pred_ct * sizeof(double));
      }
      PgrSampleSubsetIndex pssi;
      PgrSetSampleSubsetIndex(cur_sample_include_cumulative_popcounts, pgrp, &pssi);
      // when this is set, the last fully-processed variant had no missing
      // genotypes, and if the current variant also has no missing genotypes we
      // may be able to skip reinitialization of most of
      // nm_predictors_pmaj_buf.
      // (todo: do we want to track prev_biallelic_nm?)
      uint32_t prev_nm = 0;

      STD_ARRAY_DECL(uint32_t, 4, genocounts);
      for (; variant_bidx != cur_variant_bidx_end; ++variant_bidx) {
        const uintptr_t variant_uidx = BitIter1(variant_include, &variant_uidx_base, &variant_include_bits);
        if (allele_idx_offsets) {
          allele_ct = allele_idx_offsets[variant_uidx + 1] - allele_idx_offsets[variant_uidx];
          if (!beta_se_multiallelic_fused) {
            extra_regression_ct = allele_ct - 2;
          }
        }
        const uint32_t allele_ct_m2 = allele_ct - 2;
        const uint32_t expected_predictor_ct = cur_biallelic_predictor_ct + allele_ct_m2;
        PglErr reterr;
        if (!allele_ct_m2) {
          reterr = PgrGetD(cur_sample_include, pssi, cur_sample_ct, variant_uidx, pgrp, pgv.genovec, pgv.dosage_present, pgv.dosage_main, &(pgv.dosage_ct));
        } else {
          reterr = PgrGetMD(cur_sample_include, pssi, cur_sample_ct, variant_uidx, pgrp, &pgv);
        }
        if (unlikely(reterr)) {
          new_err_info = (S_CAST(uint64_t, variant_uidx) << 32) | S_CAST(uint32_t, reterr);
          goto GlmLogisticThreadD_err;
        }
        ZeroTrailingNyps(cur_sample_ct, pgv.genovec);
        GenoarrCountFreqsUnsafe(pgv.genovec, cur_sample_ct, genocounts);
        uint32_t missing_ct = genocounts[3];
        if (!missing_ct) {
          SetAllBits(cur_sample_ct, sample_nm);
        } else {
          GenoarrToNonmissing(pgv.genovec, cur_sample_ct, sample_nm);
          if (pgv.dosage_ct) {
            BitvecOr(pgv.dosage_present, sample_ctl, sample_nm);
            missing_ct = cur_sample_ct - PopcountWords(sample_nm, sample_ctl);
          }
        }
        if (omitted_alleles) {
          omitted_allele_idx = omitted_alleles[variant_uidx];
        }
        // Once sizeof(AlleleCode) > 1, we probably want to allocate this from
        // g_bigstack instead of the thread stack.
        uintptr_t const_alleles[DivUp(kPglMaxAlleleCt, kBitsPerWord)];
        const uint32_t allele_ctl = DivUp(allele_ct, kBitsPerWord);
        ZeroWArr(allele_ctl, const_alleles);
        const uint32_t nm_sample_ct = cur_sample_ct - missing_ct;
        const uint32_t nm_sample_ctl = BitCtToWordCt(nm_sample_ct);
        const uint32_t nm_sample_ctav = RoundUpPow2(nm_sample_ct, kDoublePerDVec);
        const uint32_t nm_sample_ct_rem = nm_sample_ctav - nm_sample_ct;
        // first predictor column: intercept
        // bugfix (22 Sep 2026): see GlmLogisticThreadF().
        if (!prev_nm) {
          FillDVec(nm_sample_ct, 1.0, nm_predictors_pmaj_buf);
        } else if (missing_ct) {
          ZeroDArr(nm_sample_ct_rem, &(nm_predictors_pmaj_buf[nm_sample_ct]));
        }
        // second predictor column: genotype
        double* genotype_vals = &(nm_predictors_pmaj_buf[nm_sample_ctav]);
        if (main_mutated || main_omitted) {
          // bugfix (9 Oct 2024)
          ZeroDArr(nm_sample_ct_rem, &(genotype_vals[nm_sample_ct]));
          genotype_vals = &(nm_predictors_pmaj_buf[expected_predictor_ct * nm_sample_ctav]);
        }
        CopyBitarrSubset(cur_pheno_cc, sample_nm, nm_sample_ct, pheno_cc_nm);
        const uint32_t nm_case_ct = PopcountWords(pheno_cc_nm, nm_sample_ctl);
        double* multi_start = nullptr;
        if (!allele_ct_m2) {
          if (omitted_allele_idx) {
            GenovecInvertUnsafe(cur_sample_ct, pgv.genovec);
            // ZeroTrailingNyps(cur_sample_ct, pgv.genovec);
            if (pgv.dosage_ct) {
              BiallelicDosage16Invert(pgv.dosage_ct, pgv.dosage_main);
            }
            const uint32_t uii = genocounts[0];
            genocounts[0] = genocounts[2];
            genocounts[2] = uii;
          }
          uint64_t dosage_sum = (genocounts[1] + 2 * genocounts[2]) * 0x4000LLU;
          uint64_t dosage_ssq = (genocounts[1] + 4LLU * genocounts[2]) * 0x10000000LLU;
          if (!missing_ct) {
            GenoarrLookup16x8bx2(pgv.genovec, kSmallDoublePairs, nm_sample_ct, genotype_vals);
            if (pgv.dosage_ct) {
              uintptr_t sample_idx_base = 0;
              uintptr_t dosage_present_bits = pgv.dosage_present[0];
              for (uint32_t dosage_idx = 0; dosage_idx != pgv.dosage_ct; ++dosage_idx) {
                const uintptr_t sample_idx = BitIter1(pgv.dosage_present, &sample_idx_base, &dosage_present_bits);
                const uint32_t dosage_val = pgv.dosage_main[dosage_idx];
                // 32768 -> 2, 16384 -> 1, 0 -> 0
                genotype_vals[sample_idx] = kRecipDosageMid * u31tod(dosage_val);
                dosage_sum += dosage_val;
                dosage_ssq += dosage_val * dosage_val;
                const uintptr_t cur_geno = GetNyparrEntry(pgv.genovec, sample_idx);
                if (cur_geno && (cur_geno != 3)) {
                  const uintptr_t prev_val = cur_geno * kDosageMid;
                  dosage_sum -= prev_val;
                  dosage_ssq -= prev_val * prev_val;
                }
              }
            }
          } else {
            if (!pgv.dosage_ct) {
              GenoarrToDoublesRemoveMissing(pgv.genovec, kSmallDoubles, cur_sample_ct, genotype_vals);
            } else {
              uintptr_t sample_midx_base = 0;
              uintptr_t sample_nm_bits = sample_nm[0];
              uint32_t dosage_idx = 0;
              for (uint32_t sample_idx = 0; sample_idx != nm_sample_ct; ++sample_idx) {
                const uintptr_t sample_midx = BitIter1(sample_nm, &sample_midx_base, &sample_nm_bits);
                const uintptr_t cur_geno = GetNyparrEntry(pgv.genovec, sample_midx);
                double cur_val;
                if (IsSet(pgv.dosage_present, sample_midx)) {
                  const uint32_t dosage_val = pgv.dosage_main[dosage_idx++];
                  cur_val = kRecipDosageMid * u31tod(dosage_val);
                  dosage_sum += dosage_val;
                  dosage_ssq += dosage_val * dosage_val;
                  if (cur_geno && (cur_geno != 3)) {
                    const uintptr_t prev_val = cur_geno * kDosageMid;
                    dosage_sum -= prev_val;
                    dosage_ssq -= prev_val * prev_val;
                  }
                } else {
                  // cur_geno != 3 guaranteed
                  cur_val = kSmallDoubles[cur_geno];
                }
                genotype_vals[sample_idx] = cur_val;
              }
            }
          }
          // Check for constant genotype column.
          // (Technically, we should recheck later in the chrX no-sex-covariate
          // --xchr-model 1 corner case.)
          if (!pgv.dosage_ct) {
            if ((genocounts[0] == nm_sample_ct) || (genocounts[1] == nm_sample_ct) || (genocounts[2] == nm_sample_ct)) {
              const_alleles[0] = 3;
            }
          } else if (pgv.dosage_ct == nm_sample_ct) {
            if (DosageIsConstant(dosage_sum, dosage_ssq, nm_sample_ct)) {
              const_alleles[0] = 3;
            }
          }
          machr2_dosage_sums[1 - omitted_allele_idx] = dosage_sum;
          machr2_dosage_ssqs[1 - omitted_allele_idx] = dosage_ssq;
          machr2_dosage_sums[omitted_allele_idx] = kDosageMax * S_CAST(uint64_t, nm_sample_ct) - dosage_sum;
          machr2_dosage_ssqs[omitted_allele_idx] = kDosageMax * (kDosageMax * S_CAST(uint64_t, nm_sample_ct) - 2 * dosage_sum) + dosage_ssq;
          if (cur_gcount_case_interleaved_vec) {
            // gcountcc
            STD_ARRAY_REF(uint32_t, 6) cur_geno_hardcall_cts = block_aux_iter->geno_hardcall_cts;
            GenoarrCountSubsetFreqs(pgv.genovec, cur_gcount_case_interleaved_vec, cur_sample_ct, cur_case_ct, R_CAST(STD_ARRAY_REF(uint32_t, 4), cur_geno_hardcall_cts));
            for (uint32_t geno_hardcall_idx = 0; geno_hardcall_idx != 3; ++geno_hardcall_idx) {
              cur_geno_hardcall_cts[3 + geno_hardcall_idx] = genocounts[geno_hardcall_idx] - cur_geno_hardcall_cts[geno_hardcall_idx];
            }
          }
        } else if (pgv.dosage_ct) {
          // multiallelic, with dosages: same column layout as the hardcall
          // case below (see the geno_col computation further down)
          multi_start = &(nm_predictors_pmaj_buf[(expected_predictor_ct - allele_ct_m2) * nm_sample_ctav]);
          double* allele_cols[kPglMaxAlleleCt];
          for (uint32_t allele_idx = 0; allele_idx != allele_ct; ++allele_idx) {
            if (allele_idx == omitted_allele_idx) {
              allele_cols[allele_idx] = nullptr;
            } else if (allele_idx > (!omitted_allele_idx)) {
              allele_cols[allele_idx] = &(nm_predictors_pmaj_buf[(expected_predictor_ct - (allele_ct - allele_idx) + (allele_idx < omitted_allele_idx)) * nm_sample_ctav]);
            } else {
              allele_cols[allele_idx] = genotype_vals;
            }
          }
          uint32_t* hc_cts = cur_gcount_case_interleaved_vec? md_hc_cts : nullptr;
          if (unlikely(GlmFillMultiallelicDosageColsD(&pgv, sample_nm, cur_pheno_cc, cur_sample_ct, nm_sample_ct, allele_ct, nm_sample_ctav, allele_cols, machr2_dosage_sums, machr2_dosage_ssqs, const_alleles, hc_cts, md_u, md_d))) {
            new_err_info = (S_CAST(uint64_t, variant_uidx) << 32) | S_CAST(uint32_t, kPglRetMalformedInput);
            goto GlmLogisticThreadD_err;
          }
          if (hc_cts) {
            uint32_t nonomitted_allele_idx = 0;
            for (uint32_t allele_idx = 0; allele_idx != allele_ct; ++allele_idx) {
              if (allele_idx == omitted_allele_idx) {
                continue;
              }
              memcpy(&(block_aux_iter[nonomitted_allele_idx].geno_hardcall_cts[0]), &(hc_cts[6 * allele_idx]), 6 * sizeof(int32_t));
              ++nonomitted_allele_idx;
            }
          }
        } else {
          // multiallelic, hardcalls only.
          // Update (18 Mar 2020): If some but not all alleles have constant
          // dosages, we remove just those alleles from the regressions;
          // trim-alts is not necessary to see what's going on with the other
          // alleles.  To reduce parsing complexity, the number of output lines
          // is not affected by this; the ones corresponding to the constant
          // alleles have NA values.

          multi_start = &(nm_predictors_pmaj_buf[(expected_predictor_ct - allele_ct_m2) * nm_sample_ctav]);
          ZeroU64Arr(allele_ct, machr2_dosage_sums);
          ZeroU64Arr(allele_ct, machr2_dosage_ssqs);
          // hardcall one/two counts for now; converted to dosage sums below
          // Use sums as ones[] and ssqs as twos[] for rarealts; transform to
          // actual sums/ssqs later.
          machr2_dosage_sums[0] = genocounts[1];
          machr2_dosage_ssqs[0] = genocounts[0];
          if (omitted_allele_idx) {
            // Main genotype column starts as REF.
            if (!missing_ct) {
              GenoarrLookup16x8bx2(pgv.genovec, kSmallInvDoublePairs, nm_sample_ct, genotype_vals);
            } else {
              GenoarrToDoublesRemoveMissing(pgv.genovec, kSmallInvDoubles, cur_sample_ct, genotype_vals);
            }
          }
          uint32_t rare_allele_ct = allele_ct_m2;
          double* alt1_start = nullptr;
          double* rarealt_start = multi_start;
          if (omitted_allele_idx != 1) {
            if (omitted_allele_idx) {
              alt1_start = multi_start;
              ZeroDArr(nm_sample_ct_rem, &(alt1_start[nm_sample_ct]));
              rarealt_start = &(rarealt_start[nm_sample_ctav]);
              --rare_allele_ct;
            } else {
              alt1_start = genotype_vals;
            }
            if (!missing_ct) {
              GenoarrLookup16x8bx2(pgv.genovec, kSmallDoublePairs, nm_sample_ct, alt1_start);
            } else {
              GenoarrToDoublesRemoveMissing(pgv.genovec, kSmallDoubles, cur_sample_ct, alt1_start);
            }
          }
          ZeroDArr(rare_allele_ct * nm_sample_ctav, rarealt_start);
          if (pgv.patch_01_ct) {
            const uintptr_t* patch_set_nm = pgv.patch_01_set;
            if (missing_ct) {
              CopyBitarrSubset(pgv.patch_01_set, sample_nm, nm_sample_ct, tmp_nm);
              patch_set_nm = tmp_nm;
            }
            uintptr_t sample_idx_base = 0;
            uintptr_t cur_bits = patch_set_nm[0];
            if (!omitted_allele_idx) {
              for (uint32_t uii = 0; uii != pgv.patch_01_ct; ++uii) {
                const uintptr_t sample_idx = BitIter1(patch_set_nm, &sample_idx_base, &cur_bits);
                const uint32_t allele_code = pgv.patch_01_vals[uii];
                rarealt_start[(allele_code - 2) * nm_sample_ctav + sample_idx] = 1.0;
                alt1_start[sample_idx] = 0.0;
                machr2_dosage_sums[allele_code] += 1;
              }
            } else if (omitted_allele_idx == 1) {
              for (uint32_t uii = 0; uii != pgv.patch_01_ct; ++uii) {
                const uintptr_t sample_idx = BitIter1(patch_set_nm, &sample_idx_base, &cur_bits);
                const uint32_t allele_code = pgv.patch_01_vals[uii];
                rarealt_start[(allele_code - 2) * nm_sample_ctav + sample_idx] = 1.0;
                machr2_dosage_sums[allele_code] += 1;
              }
            } else {
              for (uint32_t uii = 0; uii != pgv.patch_01_ct; ++uii) {
                const uintptr_t sample_idx = BitIter1(patch_set_nm, &sample_idx_base, &cur_bits);
                alt1_start[sample_idx] = 0.0;
                const uint32_t allele_code = pgv.patch_01_vals[uii];
                machr2_dosage_sums[allele_code] += 1;
                if (allele_code == omitted_allele_idx) {
                  continue;
                }
                const uint32_t cur_col = allele_code - 2 - (allele_code > omitted_allele_idx);
                rarealt_start[cur_col * nm_sample_ctav + sample_idx] = 1.0;
              }
            }
          }
          uintptr_t alt1_het_ct = genocounts[1] - pgv.patch_01_ct;
          if (pgv.patch_10_ct) {
            const uintptr_t* patch_set_nm = pgv.patch_10_set;
            if (missing_ct) {
              CopyBitarrSubset(pgv.patch_10_set, sample_nm, nm_sample_ct, tmp_nm);
              patch_set_nm = tmp_nm;
            }
            uintptr_t sample_idx_base = 0;
            uintptr_t cur_bits = patch_set_nm[0];
            if (!omitted_allele_idx) {
              for (uint32_t uii = 0; uii != pgv.patch_10_ct; ++uii) {
                const uintptr_t sample_idx = BitIter1(patch_set_nm, &sample_idx_base, &cur_bits);
                const AlleleCode ac0 = pgv.patch_10_vals[2 * uii];
                const AlleleCode ac1 = pgv.patch_10_vals[2 * uii + 1];
                if (ac0 == ac1) {
                  rarealt_start[(ac0 - 2) * nm_sample_ctav + sample_idx] = 2.0;
                  alt1_start[sample_idx] = 0.0;
                  machr2_dosage_ssqs[ac0] += 1;
                } else {
                  rarealt_start[(ac1 - 2) * nm_sample_ctav + sample_idx] = 1.0;
                  machr2_dosage_sums[ac1] += 1;
                  if (ac0 == 1) {
                    ++alt1_het_ct;
                    alt1_start[sample_idx] = 1.0;
                  } else {
                    rarealt_start[(ac0 - 2) * nm_sample_ctav + sample_idx] += 1.0;
                    alt1_start[sample_idx] = 0.0;
                    machr2_dosage_sums[ac0] += 1;
                  }
                }
              }
            } else if (omitted_allele_idx == 1) {
              for (uint32_t uii = 0; uii != pgv.patch_10_ct; ++uii) {
                const uintptr_t sample_idx = BitIter1(patch_set_nm, &sample_idx_base, &cur_bits);
                const AlleleCode ac0 = pgv.patch_10_vals[2 * uii];
                const AlleleCode ac1 = pgv.patch_10_vals[2 * uii + 1];
                if (ac0 == ac1) {
                  rarealt_start[(ac0 - 2) * nm_sample_ctav + sample_idx] = 2.0;
                  machr2_dosage_ssqs[ac0] += 1;
                } else {
                  rarealt_start[(ac1 - 2) * nm_sample_ctav + sample_idx] = 1.0;
                  machr2_dosage_sums[ac1] += 1;
                  if (ac0 == 1) {
                    ++alt1_het_ct;
                  } else {
                    rarealt_start[(ac0 - 2) * nm_sample_ctav + sample_idx] += 1.0;
                    machr2_dosage_sums[ac0] += 1;
                  }
                }
              }
            } else {
              for (uint32_t uii = 0; uii != pgv.patch_10_ct; ++uii) {
                const uintptr_t sample_idx = BitIter1(patch_set_nm, &sample_idx_base, &cur_bits);
                const uint32_t ac0 = pgv.patch_10_vals[2 * uii];
                const uint32_t ac1 = pgv.patch_10_vals[2 * uii + 1];
                if (ac0 == ac1) {
                  machr2_dosage_ssqs[ac0] += 1;
                  alt1_start[sample_idx] = 0.0;
                  if (ac0 != omitted_allele_idx) {
                    const uint32_t ac0_col = ac0 - 2 - (ac0 > omitted_allele_idx);
                    rarealt_start[ac0_col * nm_sample_ctav + sample_idx] = 2.0;
                  }
                } else {
                  machr2_dosage_sums[ac1] += 1;
                  if (ac1 != omitted_allele_idx) {
                    const uint32_t ac1_col = ac1 - 2 - (ac1 > omitted_allele_idx);
                    rarealt_start[ac1_col * nm_sample_ctav + sample_idx] = 1.0;
                  }
                  if (ac0 == 1) {
                    ++alt1_het_ct;
                    alt1_start[sample_idx] = 1.0;
                  } else {
                    machr2_dosage_sums[ac0] += 1;
                    alt1_start[sample_idx] = 0.0;
                    if (ac0 != omitted_allele_idx) {
                      const uint32_t ac0_col = ac0 - 2 - (ac0 > omitted_allele_idx);
                      rarealt_start[ac0_col * nm_sample_ctav + sample_idx] += 1.0;
                    }
                  }
                }
              }
            }
          }
          machr2_dosage_sums[1] = alt1_het_ct;
          machr2_dosage_ssqs[1] = genocounts[2] - pgv.patch_10_ct;
          if (cur_gcount_case_interleaved_vec) {
            // gcountcc.  Need case-specific one_cts and two_cts for each
            // allele.
            STD_ARRAY_DECL(uint32_t, 4, case_hardcall_cts);
            GenoarrCountSubsetFreqs(pgv.genovec, cur_gcount_case_interleaved_vec, cur_sample_ct, cur_case_ct, case_hardcall_cts);
            ZeroU32Arr(allele_ct, case_one_cts);
            ZeroU32Arr(allele_ct, case_two_cts);
            uint32_t case_alt1_het_ct = case_hardcall_cts[1];
            case_one_cts[0] = case_alt1_het_ct;
            case_two_cts[0] = case_hardcall_cts[0];
            if (pgv.patch_01_ct) {
              uintptr_t sample_widx = 0;
              uintptr_t cur_bits = pgv.patch_01_set[0];
              for (uint32_t uii = 0; uii != pgv.patch_01_ct; ++uii) {
                const uintptr_t lowbit = BitIter1y(pgv.patch_01_set, &sample_widx, &cur_bits);
                if (cur_pheno_cc[sample_widx] & lowbit) {
                  const uint32_t allele_code = pgv.patch_01_vals[uii];
                  case_one_cts[allele_code] += 1;
                }
              }
              for (uint32_t allele_idx = 2; allele_idx != allele_ct; ++allele_idx) {
                case_alt1_het_ct -= case_one_cts[allele_idx];
              }
            }
            uint32_t case_alt1_hom_ct = case_hardcall_cts[2];
            if (pgv.patch_10_ct) {
              uintptr_t sample_widx = 0;
              uintptr_t cur_bits = pgv.patch_10_set[0];
              for (uint32_t uii = 0; uii != pgv.patch_10_ct; ++uii) {
                const uintptr_t lowbit = BitIter1y(pgv.patch_10_set, &sample_widx, &cur_bits);
                if (cur_pheno_cc[sample_widx] & lowbit) {
                  const uint32_t ac0 = pgv.patch_10_vals[2 * uii];
                  const uint32_t ac1 = pgv.patch_10_vals[2 * uii + 1];
                  --case_alt1_hom_ct;
                  if (ac0 == ac1) {
                    case_two_cts[ac0] += 1;
                  } else {
                    case_one_cts[ac1] += 1;
                    if (ac0 == 1) {
                      ++case_alt1_het_ct;
                    } else {
                      case_one_cts[ac0] += 1;
                    }
                  }
                }
              }
            }
            case_one_cts[1] = case_alt1_het_ct;
            case_two_cts[1] = case_alt1_hom_ct;
            uint32_t nonomitted_allele_idx = 0;
            for (uint32_t allele_idx = 0; allele_idx != allele_ct; ++allele_idx) {
              if (allele_idx == omitted_allele_idx) {
                continue;
              }
              const uint32_t one_ct = machr2_dosage_sums[allele_idx];
              const uint32_t two_ct = machr2_dosage_ssqs[allele_idx];
              const uint32_t case_one_ct = case_one_cts[allele_idx];
              const uint32_t case_two_ct = case_two_cts[allele_idx];
              STD_ARRAY_REF(uint32_t, 6) dst = block_aux_iter[nonomitted_allele_idx].geno_hardcall_cts;
              dst[0] = nm_case_ct - case_one_ct - case_two_ct;
              dst[1] = case_one_ct;
              dst[2] = case_two_ct;
              dst[3] = nm_sample_ct - one_ct - two_ct - dst[0];
              dst[4] = one_ct - case_one_ct;
              dst[5] = two_ct - case_two_ct;
              ++nonomitted_allele_idx;
            }
          }
          for (uint32_t allele_idx = 0; allele_idx != allele_ct; ++allele_idx) {
            const uintptr_t one_ct = machr2_dosage_sums[allele_idx];
            const uintptr_t two_ct = machr2_dosage_ssqs[allele_idx];
            machr2_dosage_sums[allele_idx] = (one_ct + 2 * two_ct) * 0x4000LLU;
            machr2_dosage_ssqs[allele_idx] = (one_ct + 4LLU * two_ct) * 0x10000000LLU;
            if ((one_ct == nm_sample_ct) || (two_ct == nm_sample_ct) || ((!one_ct) && (!two_ct))) {
              SetBit(allele_idx, const_alleles);
            }
          }
        }
        ZeroDArr(nm_sample_ct_rem, &(genotype_vals[nm_sample_ct]));
        // usually need to save some of {sample_obs_ct, allele_obs_ct,
        // a1_dosage, case_allele_obs_ct, a1_case_dosage, mach_r2 even for
        // skipped variants
        // compute them all for now, could conditionally skip later
        uint32_t allele_obs_ct = nm_sample_ct * 2;
        uint32_t case_allele_obs_ct = nm_case_ct * 2;
        if (!is_regular_x) {
          if (is_nonx_haploid) {
            allele_obs_ct = nm_sample_ct;
            case_allele_obs_ct = nm_case_ct;
            // everything is on 0..1 scale, not 0..2
            for (uint32_t sample_idx = 0; sample_idx != nm_sample_ct; ++sample_idx) {
              genotype_vals[sample_idx] *= 0.5;
            }
            const uint32_t high_ct = nm_sample_ctav * allele_ct_m2;
            for (uint32_t uii = 0; uii != high_ct; ++uii) {
              multi_start[uii] *= 0.5;
            }
          }
        } else {
          CopyBitarrSubset(sex_male_collapsed, sample_nm, nm_sample_ct, tmp_nm);
          const uintptr_t* male_nm = tmp_nm;
          const uint32_t nm_male_ct = PopcountWords(male_nm, nm_sample_ctl);
          if (is_xchr_model_1) {
            // special case: multiply male values by 0.5
            uintptr_t sample_idx_base = 0;
            uintptr_t male_nm_bits = male_nm[0];
            for (uint32_t male_idx = 0; male_idx != nm_male_ct; ++male_idx) {
              const uintptr_t sample_idx = BitIter1(male_nm, &sample_idx_base, &male_nm_bits);
              genotype_vals[sample_idx] *= 0.5;
              // could insert multiallelic loop here isntead, but I'm guessing
              // that's worse due to locality of writes?
            }
            for (uint32_t extra_allele_idx = 0; extra_allele_idx != allele_ct_m2; ++extra_allele_idx) {
              double* cur_start = &(multi_start[extra_allele_idx * nm_sample_ctav]);
              sample_idx_base = 0;
              male_nm_bits = male_nm[0];
              for (uint32_t male_idx = 0; male_idx != nm_male_ct; ++male_idx) {
                const uintptr_t sample_idx = BitIter1(male_nm, &sample_idx_base, &male_nm_bits);
                cur_start[sample_idx] *= 0.5;
              }
            }
            allele_obs_ct -= nm_male_ct;
            case_allele_obs_ct -= PopcountWordsIntersect(pheno_cc_nm, male_nm, nm_sample_ctl);
          }
        }
        const double mach_r2 = MultiallelicDiploidMachR2(machr2_dosage_sums, machr2_dosage_ssqs, nm_sample_ct, allele_ct);
        uint32_t nonomitted_allele_idx = 0;
        for (uint32_t allele_idx = 0; allele_idx != allele_ct; ++allele_idx) {
          if (allele_idx == omitted_allele_idx) {
            continue;
          }

          double* geno_col = genotype_vals;
          if (allele_idx > (!omitted_allele_idx)) {
            geno_col = &(nm_predictors_pmaj_buf[(expected_predictor_ct - (allele_ct - allele_idx) + (allele_idx < omitted_allele_idx)) * nm_sample_ctav]);
          }
          double a1_dosage = u63tod(machr2_dosage_sums[allele_idx]) * kRecipDosageMid;
          if (is_xchr_model_1) {
            // ugh.
            a1_dosage = 0.0;
            for (uint32_t sample_idx = 0; sample_idx != nm_sample_ct; ++sample_idx) {
              a1_dosage += geno_col[sample_idx];
            }
          } else {
            if (is_nonx_haploid) {
              a1_dosage *= 0.5;
            }
          }
          a1_dosages[allele_idx] = a1_dosage;

          // todo: shortcut if gcountcc computed and no dosages
          double a1_case_dosage = 0.0;
          uintptr_t sample_idx_base = 0;
          uintptr_t pheno_cc_nm_bits = pheno_cc_nm[0];
          for (uint32_t uii = 0; uii != nm_case_ct; ++uii) {
            const uintptr_t sample_idx = BitIter1(pheno_cc_nm, &sample_idx_base, &pheno_cc_nm_bits);
            a1_case_dosage += geno_col[sample_idx];
          }
          a1_case_dosages[allele_idx] = a1_case_dosage;
          block_aux_iter[nonomitted_allele_idx].sample_obs_ct = nm_sample_ct;
          block_aux_iter[nonomitted_allele_idx].allele_obs_ct = allele_obs_ct;
          if (!allele_ct_m2) {
            // Need main_dosage_sum and main_dosage_ssq for now (probably move
            // this computation in-place later).
            if (is_xchr_model_1) {
              main_dosage_sum = a1_dosage;
              main_dosage_ssq = DotprodD(geno_col, geno_col, nm_sample_ct);
            } else {
              main_dosage_sum = a1_dosage;
              main_dosage_ssq = u63tod(machr2_dosage_ssqs[allele_idx]) * kRecipDosageMidSq;
              if (is_nonx_haploid) {
                main_dosage_ssq *= 0.25;
              }
            }
          }
          block_aux_iter[nonomitted_allele_idx].a1_dosage = a1_dosage;

          // bugfix (4 Sep 2018): forgot to save this
          block_aux_iter[nonomitted_allele_idx].case_allele_obs_ct = case_allele_obs_ct;

          block_aux_iter[nonomitted_allele_idx].a1_case_dosage = a1_case_dosage;
          block_aux_iter[nonomitted_allele_idx].firth_fallback = 0;
          block_aux_iter[nonomitted_allele_idx].is_unfinished = 0;
          block_aux_iter[nonomitted_allele_idx].mach_r2 = mach_r2;
          ++nonomitted_allele_idx;
        }
        // Now free to skip the actual regression if there are too few samples,
        // or omitted allele corresponds to a zero-variance genotype column.
        // If another allele has zero variance but the omitted allele does not,
        // we now salvage as many alleles as we can.
        GlmErr glm_err = 0;
        if (nm_sample_ct <= expected_predictor_ct) {
          // reasonable for this to override CONST_ALLELE
          glm_err = SetGlmErr0(kGlmErrcodeSampleCtLtePredictorCt);
        } else if (IsSet(const_alleles, omitted_allele_idx)) {
          glm_err = SetGlmErr0(kGlmErrcodeConstOmittedAllele);
        }
        if (glm_err) {
          if (missing_ct) {
            // covariates have not been copied yet, so we can't usually change
            // prev_nm from 0 to 1 when missing_ct == 0 (and there's little
            // reason to optimize the zero-covariate case)
            prev_nm = 0;
          }
          uint32_t reported_ct = reported_pred_uidx_biallelic_end + (cur_constraint_ct != 0) - reported_pred_uidx_start;
          if (allele_ct_m2 && (beta_se_multiallelic_fused || (!hide_covar))) {
            reported_ct += allele_ct_m2;
          }
          for (uint32_t extra_regression_idx = 0; extra_regression_idx <= extra_regression_ct; ++extra_regression_idx) {
            for (uint32_t uii = 0; uii != reported_ct; ++uii) {
              memcpy(&(beta_se_iter[uii * 2]), &glm_err, 8);
              beta_se_iter[uii * 2 + 1] = -9.0;
            }
            beta_se_iter = &(beta_se_iter[2 * max_reported_test_ct]);
          }
        } else {
          {
            double omitted_dosage = u63tod(allele_obs_ct);
            double omitted_case_dosage = u63tod(case_allele_obs_ct);
            for (uint32_t allele_idx = 0; allele_idx != allele_ct; ++allele_idx) {
              if (allele_idx == omitted_allele_idx) {
                continue;
              }
              omitted_dosage -= a1_dosages[allele_idx];
              omitted_case_dosage -= a1_case_dosages[allele_idx];
            }
            a1_dosages[omitted_allele_idx] = omitted_dosage;
            a1_case_dosages[omitted_allele_idx] = omitted_case_dosage;
          }
          uint32_t parameter_uidx = 2 + domdev_third;
          double* nm_predictors_pmaj_istart = nullptr;
          // only need to do this part once per variant in multiallelic case
          double* nm_predictors_pmaj_iter = &(nm_predictors_pmaj_buf[nm_sample_ctav * (parameter_uidx - main_omitted)]);
          if (missing_ct || (!prev_nm)) {
            // fill phenotype
            uintptr_t sample_midx_base = 0;
            uintptr_t sample_nm_bits = sample_nm[0];
            for (uint32_t sample_idx = 0; sample_idx != nm_sample_ct; ++sample_idx) {
              const uintptr_t sample_midx = BitIter1(sample_nm, &sample_midx_base, &sample_nm_bits);
              nm_pheno_buf[sample_idx] = cur_pheno[sample_midx];
            }
            // bugfix (13 Oct 2017): must guarantee trailing phenotype values
            // are valid (exact contents don't matter since they are multiplied
            // by zero, but they can't be nan)
            ZeroDArr(nm_sample_ct_rem, &(nm_pheno_buf[nm_sample_ct]));

            // fill covariates
            for (uint32_t covar_idx = 0; covar_idx != cur_covar_ct; ++covar_idx, ++parameter_uidx) {
              // unlike the float case, cur_covars_cmaj is NOT vector-aligned
              if (cur_parameter_subset && (!IsSet(cur_parameter_subset, parameter_uidx))) {
                continue;
              }
              const double* cur_covar_col;
              if (covar_idx < local_covar_ct) {
                cur_covar_col = &(local_covars_iter[covar_idx * max_sample_ct]);
              } else {
                cur_covar_col = &(cur_covars_cmaj[(covar_idx - local_covar_ct) * cur_sample_ct]);
              }
              sample_midx_base = 0;
              sample_nm_bits = sample_nm[0];
              for (uint32_t sample_idx = 0; sample_idx != nm_sample_ct; ++sample_idx) {
                const uintptr_t sample_midx = BitIter1(sample_nm, &sample_midx_base, &sample_nm_bits);
                *nm_predictors_pmaj_iter++ = cur_covar_col[sample_midx];
              }
              ZeromovDArr(nm_sample_ct_rem, &nm_predictors_pmaj_iter);
            }
            nm_predictors_pmaj_istart = nm_predictors_pmaj_iter;
            // bugfix (13 Apr 2021): if local covariates are present, we can't
            // optimize as aggressively
            prev_nm = !(missing_ct || local_covar_ct);
          } else {
            // bugfix (15 Aug 2018): this was not handling --parameters
            // correctly when a covariate was only needed as part of an
            // interaction
            parameter_uidx += cur_covar_ct;
            nm_predictors_pmaj_istart = &(nm_predictors_pmaj_iter[literal_covar_ct * nm_sample_ctav]);
          }
          const uint32_t const_allele_ct = PopcountWords(const_alleles, allele_ctl);
          if (const_allele_ct) {
            // Must delete constant-allele columns from nm_predictors_pmaj, and
            // shift later columns back.
            double* read_iter = genotype_vals;
            double* write_iter = genotype_vals;
            for (uint32_t read_allele_idx = 0; read_allele_idx != allele_ct; ++read_allele_idx) {
              if (read_allele_idx == omitted_allele_idx) {
                continue;
              }
              if (!IsSet(const_alleles, read_allele_idx)) {
                if (write_iter != read_iter) {
                  memcpy(write_iter, read_iter, nm_sample_ctav * sizeof(double));
                }
                if (write_iter == genotype_vals) {
                  write_iter = multi_start;
                } else {
                  write_iter = &(write_iter[nm_sample_ctav]);
                }
              }
              if (read_iter == genotype_vals) {
                read_iter = multi_start;
              } else {
                read_iter = &(read_iter[nm_sample_ctav]);
              }
            }
          }
          const uint32_t cur_predictor_ct = expected_predictor_ct - const_allele_ct;
          const uint32_t cur_predictor_ctav = RoundUpPow2(cur_predictor_ct, kDoublePerDVec);
          const uint32_t cur_predictor_ctavp1 = cur_predictor_ctav + 1;
          uint32_t nonconst_extra_regression_idx = UINT32_MAX;  // deliberate overflow
          for (uint32_t extra_regression_idx = 0; extra_regression_idx <= extra_regression_ct; ++extra_regression_idx) {
            double* main_vals = &(nm_predictors_pmaj_buf[nm_sample_ctav]);
            double* domdev_vals = nullptr;
            uint32_t is_unfinished = 0;
            uint32_t warm_start = 0;
            uint32_t is_residualized = 0;
            // _stop instead of _ct since, in the residualized case, the
            // intercept (predictor index 0) is not included; we iterate over
            // the predictor indices in [1, _stop).
            uint32_t cur_regressed_predictor_stop = cur_predictor_ct;
            uint32_t cur_regressed_predictor_ctav = cur_predictor_ctav;
            uint32_t cur_regressed_predictor_ctavp1 = cur_predictor_ctavp1;
            uint32_t cur_biallelic_regressed_predictor_stop = cur_biallelic_predictor_ct;
            if (extra_regression_ct) {
              if (IsSet(const_alleles, extra_regression_idx + (extra_regression_idx >= omitted_allele_idx))) {
                glm_err = SetGlmErr0(kGlmErrcodeConstAllele);
                goto GlmLogisticThreadD_skip_regression;
              }
              ++nonconst_extra_regression_idx;
              if (nonconst_extra_regression_idx) {
                double* swap_target = &(multi_start[(nonconst_extra_regression_idx - 1) * nm_sample_ctav]);
                for (uint32_t uii = 0; uii != nm_sample_ct; ++uii) {
                  swap_f64(&(genotype_vals[uii]), &(swap_target[uii]));
                }
              }
            }
            if (main_omitted) {
              // if main_mutated, this will be filled below
              // if not, this aliases genotype_vals
              main_vals = &(nm_predictors_pmaj_buf[(expected_predictor_ct + main_mutated) * nm_sample_ctav]);
            } else if (domdev_third) {
              // in hethom case, do this before clobbering genotype data
              domdev_vals = &(main_vals[nm_sample_ctav]);
              for (uint32_t sample_idx = 0; sample_idx != nm_sample_ct; ++sample_idx) {
                double cur_genotype_val = genotype_vals[sample_idx];
                if (cur_genotype_val > 1.0) {
                  cur_genotype_val = 2.0 - cur_genotype_val;
                }
                domdev_vals[sample_idx] = cur_genotype_val;
              }
              ZeroDArr(nm_sample_ct_rem, &(domdev_vals[nm_sample_ct]));
            }
            if (model_dominant) {
              for (uint32_t sample_idx = 0; sample_idx != nm_sample_ct; ++sample_idx) {
                double cur_genotype_val = genotype_vals[sample_idx];
                // 0..1..1
                if (cur_genotype_val > 1.0) {
                  cur_genotype_val = 1.0;
                }
                main_vals[sample_idx] = cur_genotype_val;
              }
            } else if (model_recessive || model_hethom) {
              for (uint32_t sample_idx = 0; sample_idx != nm_sample_ct; ++sample_idx) {
                double cur_genotype_val = genotype_vals[sample_idx];
                // 0..0..1
                if (cur_genotype_val < 1.0) {
                  cur_genotype_val = 0.0;
                } else {
                  cur_genotype_val -= 1.0;
                }
                main_vals[sample_idx] = cur_genotype_val;
              }
            } else if (model_hetonly) {
              for (uint32_t sample_idx = 0; sample_idx != nm_sample_ct; ++sample_idx) {
                double cur_genotype_val = genotype_vals[sample_idx];
                // 0..1..0
                if (cur_genotype_val > 1.0) {
                  cur_genotype_val = 2.0 - cur_genotype_val;
                }
                main_vals[sample_idx] = cur_genotype_val;
              }
            }

            // fill interaction terms
            if (add_interactions) {
              nm_predictors_pmaj_iter = nm_predictors_pmaj_istart;
              for (uint32_t covar_idx = 0; covar_idx != cur_covar_ct; ++covar_idx) {
                const double* cur_covar_col;
                if (covar_idx < local_covar_ct) {
                  cur_covar_col = &(local_covars_iter[covar_idx * max_sample_ct]);
                } else {
                  cur_covar_col = &(cur_covars_cmaj[(covar_idx - local_covar_ct) * cur_sample_ct]);
                }
                if ((!cur_parameter_subset) || IsSet(cur_parameter_subset, parameter_uidx)) {
                  uintptr_t sample_midx_base = 0;
                  uintptr_t sample_nm_bits = sample_nm[0];
                  for (uint32_t sample_idx = 0; sample_idx != nm_sample_ct; ++sample_idx) {
                    const uintptr_t sample_midx = BitIter1(sample_nm, &sample_midx_base, &sample_nm_bits);
                    *nm_predictors_pmaj_iter++ = main_vals[sample_idx] * cur_covar_col[sample_midx];
                  }
                  ZeromovDArr(nm_sample_ct_rem, &nm_predictors_pmaj_iter);
                }
                ++parameter_uidx;
                if (domdev_third) {
                  if ((!cur_parameter_subset) || IsSet(cur_parameter_subset, parameter_uidx)) {
                    uintptr_t sample_midx_base = 0;
                    uintptr_t sample_nm_bits = sample_nm[0];
                    for (uint32_t sample_idx = 0; sample_idx != nm_sample_ct; ++sample_idx) {
                      const uintptr_t sample_midx = BitIter1(sample_nm, &sample_midx_base, &sample_nm_bits);
                      *nm_predictors_pmaj_iter++ = domdev_vals[sample_idx] * cur_covar_col[sample_midx];
                    }
                    ZeromovDArr(nm_sample_ct_rem, &nm_predictors_pmaj_iter);
                  }
                  ++parameter_uidx;
                }
              }
            }
            // With missing calls, the max-corr/VIF check needs the dot products
            // over the nonmissing samples.  As in linear --glm, the intercept
            // and covariate ones can come from xtx_image minus the missing
            // samples instead of a full dsyrk; see
            // SubtractMissingFromCovarDotprods().
            uint32_t missing_downdate;
            missing_downdate = corr_inv && missing_ct && (!allele_ct_m2) && (!is_regular_x) && cur_covar_ct && (!cur_parameter_subset) && (missing_ct * 2 < nm_sample_ct) && (!MissingLeavesConstantCovar(sample_nm, cur_covars_cmaj, nm_precomp->xtx_image, cur_sample_ct, nm_sample_ct, missing_ct, cur_covar_ct, domdev_third + 2, cur_predictor_ct));
            if (corr_inv && prev_nm && (!allele_ct_m2)) {
              uintptr_t start_pred_idx = 0;
              if (!(model_dominant || model_recessive || model_hetonly || model_hethom)) {
                start_pred_idx = domdev_third + 2;
                semicomputed_biallelic_xtx[cur_predictor_ct] = main_dosage_sum;
                semicomputed_biallelic_xtx[cur_predictor_ct + 1] = main_dosage_ssq;
              }
              if (cur_predictor_ct > start_pred_idx) {
                ColMajorVectorMatrixMultiplyStrided(&(nm_predictors_pmaj_buf[nm_sample_ctav]), &(nm_predictors_pmaj_buf[start_pred_idx * nm_sample_ctav]), nm_sample_ct, nm_sample_ctav, cur_predictor_ct - start_pred_idx, &(predictor_dotprod_buf[start_pred_idx]));
                for (uint32_t uii = start_pred_idx; uii != cur_predictor_ct; ++uii) {
                  semicomputed_biallelic_xtx[cur_predictor_ct + uii] = predictor_dotprod_buf[uii];
                }
              }
              if (domdev_third) {
                ColMajorVectorMatrixMultiplyStrided(&(nm_predictors_pmaj_buf[2 * nm_sample_ctav]), nm_predictors_pmaj_buf, nm_sample_ct, nm_sample_ctav, cur_predictor_ct, predictor_dotprod_buf);
                for (uint32_t uii = 0; uii != cur_predictor_ct; ++uii) {
                  semicomputed_biallelic_xtx[2 * cur_predictor_ct + uii] = predictor_dotprod_buf[uii];
                }
                semicomputed_biallelic_xtx[cur_predictor_ct + 2] = semicomputed_biallelic_xtx[2 * cur_predictor_ct + 1];
              }
              glm_err = CheckMaxCorrAndVifNm(semicomputed_biallelic_xtx, corr_inv, cur_predictor_ct, domdev_third_p1, cur_sample_ct_recip, cur_sample_ct_m1_recip, max_corr, vif_thresh, semicomputed_biallelic_corr_matrix, semicomputed_biallelic_inv_corr_sqrts, dbl_2d_buf, &(dbl_2d_buf[2 * cur_predictor_ct]), &(dbl_2d_buf[3 * cur_predictor_ct]));
              if (glm_err) {
                goto GlmLogisticThreadD_skip_regression;
              }
            } else if (missing_downdate) {
              // Lower triangle of the nonmissing samples' predictor dot
              // products, intercept included.  inverse_corr_buf is free until
              // CheckMaxCorrAndVif(), so it holds the covariate row.
              double* nm_xtx = predictor_dotprod_buf;
              memcpy(nm_xtx, nm_precomp->xtx_image, cur_predictor_ct * cur_predictor_ct * sizeof(double));
              SubtractMissingFromCovarDotprods(sample_nm, cur_covars_cmaj, nullptr, cur_sample_ct, missing_ct, cur_covar_ct, domdev_third + 2, cur_predictor_ct, 0, inverse_corr_buf, nm_xtx, nullptr);
              nm_xtx[0] = u31tod(nm_sample_ct);
              // Genotype (and domdev) rows: products with every predictor,
              // straight from the compacted predictor buffer.
              for (uint32_t geno_pred_idx = 1; geno_pred_idx != domdev_third + 2; ++geno_pred_idx) {
                ColMajorVectorMatrixMultiplyStrided(&(nm_predictors_pmaj_buf[geno_pred_idx * nm_sample_ctav]), nm_predictors_pmaj_buf, nm_sample_ct, nm_sample_ctav, cur_predictor_ct, dbl_2d_buf);
                for (uint32_t pred_idx = 0; pred_idx != geno_pred_idx; ++pred_idx) {
                  nm_xtx[geno_pred_idx * cur_predictor_ct + pred_idx] = dbl_2d_buf[pred_idx];
                }
                for (uint32_t pred_idx = geno_pred_idx; pred_idx != cur_predictor_ct; ++pred_idx) {
                  nm_xtx[pred_idx * cur_predictor_ct + geno_pred_idx] = dbl_2d_buf[pred_idx];
                }
              }
              for (uint32_t pred_idx = 1; pred_idx != cur_predictor_ct; ++pred_idx) {
                dbl_2d_buf[pred_idx] = nm_xtx[pred_idx * cur_predictor_ct];
              }
              glm_err = CheckMaxCorrAndVif(nm_xtx, 1, cur_predictor_ct, nm_sample_ct, max_corr, vif_thresh, dbl_2d_buf, nullptr, inverse_corr_buf, inv_1d_buf);
              if (glm_err) {
                goto GlmLogisticThreadD_skip_regression;
              }
            } else {
              MultiplySelfTransposeStrided(&(nm_predictors_pmaj_buf[nm_sample_ctav]), cur_predictor_ct - 1, nm_sample_ct, nm_sample_ctav, predictor_dotprod_buf);
              for (uintptr_t pred_idx = 1; pred_idx != cur_predictor_ct; ++pred_idx) {
                const double* predictor_row = &(nm_predictors_pmaj_buf[pred_idx * nm_sample_ctav]);
                double row_sum = 0.0;
                for (uint32_t sample_idx = 0; sample_idx != nm_sample_ct; ++sample_idx) {
                  row_sum += predictor_row[sample_idx];
                }
                dbl_2d_buf[pred_idx - 1] = row_sum;
              }
              glm_err = CheckMaxCorrAndVif(predictor_dotprod_buf, 0, cur_predictor_ct - 1, nm_sample_ct, max_corr, vif_thresh, dbl_2d_buf, nullptr, inverse_corr_buf, inv_1d_buf);
              if (glm_err) {
                goto GlmLogisticThreadD_skip_regression;
              }
            }
            warm_start = LogisticStartStepD(start_info, nm_predictors_pmaj_buf, nm_pheno_buf, sample_nm, nm_sample_ct, missing_ct, cur_predictor_ct, sample_variance_buf, gradient_buf, dbl_2d_buf, coef_return);
            if (!cur_is_always_firth) {
              // Does any genotype column have zero case or zero control
              // dosage?  If yes, faster to skip logistic regression than
              // wait for convergence failure.
              for (uint32_t allele_idx = 0; allele_idx != allele_ct; ++allele_idx) {
                if (IsSet(const_alleles, allele_idx)) {
                  continue;
                }
                const double tot_dosage = a1_dosages[allele_idx];
                const double case_dosage = a1_case_dosages[allele_idx];
                if ((case_dosage == 0.0) || (case_dosage == tot_dosage)) {
                  if (is_sometimes_firth) {
                    goto GlmLogisticThreadD_firth_fallback;
                  }
                  glm_err = SetGlmErr1(kGlmErrcodeSeparation, allele_idx);
                  goto GlmLogisticThreadD_skip_regression;
                }
              }
              if (!cur_cc_residualize) {
                CatPredLayout cat_pl;
                const CatPredLayout* cur_cat = nullptr;
                if (cat_ok) {
                  CatSetVariantLayout(cat_layout, &cat_set, sample_nm, cur_sample_ct, missing_ct, cat_scratch, &cat_pl);
                  cur_cat = &cat_pl;
                }
                BoolErr fit_fail = LogisticRegressionCatD(nm_pheno_buf, nm_predictors_pmaj_buf, nullptr, cur_cat, nm_sample_ct, cur_predictor_ct, warm_start, &is_unfinished, coef_return, cholesky_decomp_return, pp_buf, sample_variance_buf, hh_return, gradient_buf, dcoef_buf, inv_1d_buf, dbl_2d_buf);
                if (warm_start && (fit_fail || is_unfinished)) {
                  // Don't let the warm start introduce new failures.
                  ZeroDArr(cur_predictor_ctav, coef_return);
                  warm_start = 0;
                  is_unfinished = 0;
                  fit_fail = LogisticRegressionCatD(nm_pheno_buf, nm_predictors_pmaj_buf, nullptr, cur_cat, nm_sample_ct, cur_predictor_ct, warm_start, &is_unfinished, coef_return, cholesky_decomp_return, pp_buf, sample_variance_buf, hh_return, gradient_buf, dcoef_buf, inv_1d_buf, dbl_2d_buf);
                }
                if ((!fit_fail) && LogisticIsSeparatedD(nm_pheno_buf, nm_predictors_pmaj_buf, dcoef_buf, nm_sample_ct, cur_predictor_ct, coef_return, &is_unfinished, cholesky_decomp_return, pp_buf, inverse_corr_buf, dbl_2d_buf)) {
                  fit_fail = 1;
                  is_unfinished = 0;
                }
                if (fit_fail) {
                  if (is_sometimes_firth) {
                    ZeroDArr(cur_predictor_ctav, coef_return);
                    goto GlmLogisticThreadD_firth_fallback;
                  }
                  glm_err = SetGlmErr0(kGlmErrcodeLogisticConvergeFail);
                  goto GlmLogisticThreadD_skip_regression;
                }
              } else {
                if (LogisticRegressionResidualizedD(nm_pheno_buf, nm_predictors_pmaj_buf, sample_nm, cur_cc_residualize, nm_sample_ct, cur_predictor_ct, &is_unfinished, coef_return, cholesky_decomp_return, inv_1d_buf, dbl_2d_buf, pp_buf, sample_variance_buf, hh_return, gradient_buf, dcoef_buf, mean_centered_pmaj_buf, sample_offsets_buf)) {
                  if (is_sometimes_firth) {
                    ZeroDArr(cur_predictor_ctav, coef_return);
                    goto GlmLogisticThreadD_firth_fallback;
                  }
                  glm_err = SetGlmErr0(kGlmErrcodeLogisticConvergeFail);
                  goto GlmLogisticThreadD_skip_regression;
                }
                is_residualized = 1;
                cur_regressed_predictor_stop = domdev_third + allele_ct - const_allele_ct;
                cur_regressed_predictor_ctav = RoundUpPow2(cur_regressed_predictor_stop, kDoublePerDVec);
                cur_regressed_predictor_ctavp1 = cur_regressed_predictor_ctav + 1;
                cur_biallelic_regressed_predictor_stop = domdev_third + 2;
              }
              // unlike FirthRegressionD(), hh_return isn't inverted yet, do
              // that here
              for (uint32_t pred_uidx = is_residualized; pred_uidx != cur_regressed_predictor_stop; ++pred_uidx) {
                double* hh_inv_row = &(hh_return[pred_uidx * cur_regressed_predictor_ctav]);
                // ZeroDArr(cur_regressed_predictor_stop, gradient_buf);
                // gradient_buf[pred_uidx] = 1.0;
                // (y is gradient_buf, x is dcoef_buf)
                // SolveLinearSystemD(cholesky_decomp_return, &(gradient_buf[is_residualized]), cur_regressed_predictor_stop - is_residualized, &(hh_inv_row[is_residualized]));
                // that works, but doesn't exploit the sparsity of y

                // hh_return does now have vector-aligned rows
                ZeroDArr(pred_uidx, hh_inv_row);

                double dxx = 1.0;
                for (uint32_t row_idx = pred_uidx; row_idx != cur_regressed_predictor_stop; ++row_idx) {
                  const double* ll_row = &(cholesky_decomp_return[row_idx * cur_regressed_predictor_ctav]);
                  for (uint32_t col_idx = pred_uidx; col_idx != row_idx; ++col_idx) {
                    dxx -= ll_row[col_idx] * hh_inv_row[col_idx];
                  }
                  hh_inv_row[row_idx] = dxx / ll_row[row_idx];
                  dxx = 0.0;
                }
                for (uint32_t col_idx = cur_regressed_predictor_stop; col_idx > is_residualized; ) {
                  dxx = hh_inv_row[--col_idx];
                  double* hh_inv_row_iter = &(hh_inv_row[cur_regressed_predictor_stop - 1]);
                  for (uint32_t row_idx = cur_regressed_predictor_stop - 1; row_idx > col_idx; --row_idx) {
                    dxx -= cholesky_decomp_return[row_idx * cur_regressed_predictor_ctav + col_idx] * (*hh_inv_row_iter--);
                  }
                  *hh_inv_row_iter = dxx / cholesky_decomp_return[col_idx * cur_regressed_predictor_ctavp1];
                }
              }
            } else {
              if (!is_always_firth) {
              GlmLogisticThreadD_firth_fallback:
                block_aux_iter[extra_regression_idx].firth_fallback = 1;
                if (allele_ct_m2 && beta_se_multiallelic_fused) {
                  for (uint32_t uii = 1; uii != allele_ct - 1; ++uii) {
                    block_aux_iter[uii].firth_fallback = 1;
                  }
                }
              }
              if (!cur_cc_residualize) {
                CatPredLayout firth_cat_pl;
                const CatPredLayout* firth_cat = nullptr;
                if (cat_ok) {
                  CatSetVariantLayout(cat_layout, &cat_set, sample_nm, cur_sample_ct, missing_ct, cat_scratch, &firth_cat_pl);
                  firth_cat = &firth_cat_pl;
                }
                BoolErr fit_fail = FirthRegressionCatD(nm_pheno_buf, nm_predictors_pmaj_buf, nullptr, firth_cat, nm_sample_ct, cur_predictor_ct, coef_return, &is_unfinished, hh_return, inv_1d_buf, dbl_2d_buf, pp_buf, sample_variance_buf, gradient_buf, dcoef_buf, hdiag_buf, score_buf, hh0_buf, tmpnxk_buf);
                if (warm_start && (fit_fail || is_unfinished)) {
                  ZeroDArr(cur_predictor_ctav, coef_return);
                  is_unfinished = 0;
                  fit_fail = FirthRegressionCatD(nm_pheno_buf, nm_predictors_pmaj_buf, nullptr, firth_cat, nm_sample_ct, cur_predictor_ct, coef_return, &is_unfinished, hh_return, inv_1d_buf, dbl_2d_buf, pp_buf, sample_variance_buf, gradient_buf, dcoef_buf, hdiag_buf, score_buf, hh0_buf, tmpnxk_buf);
                }
                if (fit_fail) {
                  glm_err = SetGlmErr0(kGlmErrcodeFirthConvergeFail);
                  goto GlmLogisticThreadD_skip_regression;
                }
              } else {
                if (FirthRegressionResidualizedD(nm_pheno_buf, nm_predictors_pmaj_buf, sample_nm, cur_cc_residualize, nm_sample_ct, cur_predictor_ct, coef_return, &is_unfinished, hh_return, inv_1d_buf, dbl_2d_buf, pp_buf, sample_variance_buf, gradient_buf, dcoef_buf, hdiag_buf, score_buf, hh0_buf, tmpnxk_buf, mean_centered_pmaj_buf, sample_offsets_buf)) {
                  glm_err = SetGlmErr0(kGlmErrcodeFirthConvergeFail);
                  goto GlmLogisticThreadD_skip_regression;
                }
                is_residualized = 1;
                cur_regressed_predictor_stop = domdev_third + allele_ct - const_allele_ct;
                cur_regressed_predictor_ctav = RoundUpPow2(cur_regressed_predictor_stop, kDoublePerDVec);
                cur_regressed_predictor_ctavp1 = cur_regressed_predictor_ctav + 1;
                cur_biallelic_regressed_predictor_stop = domdev_third + 2;
              }
            }
            // validParameters() check
            for (uint32_t pred_uidx = 1; pred_uidx != cur_regressed_predictor_stop; ++pred_uidx) {
              const double hh_inv_diag_element = hh_return[pred_uidx * cur_regressed_predictor_ctavp1];
              if ((hh_inv_diag_element < 1e-20) || (!isfinite_d(hh_inv_diag_element))) {
                glm_err = SetGlmErr0(kGlmErrcodeInvalidResult);
                goto GlmLogisticThreadD_skip_regression;
              }
              // use sample_variance_buf[] to store diagonal square roots
              sample_variance_buf[pred_uidx] = sqrt(hh_inv_diag_element);
            }
            if (!is_residualized) {
              sample_variance_buf[0] = sqrt(hh_return[0]);
            }
            // intercept is exempt, see LinearCoefCorrTooHigh()
            for (uint32_t pred_uidx = 2; pred_uidx < cur_regressed_predictor_stop; ++pred_uidx) {
              const double cur_hh_inv_diag_sqrt = 0.99999 * sample_variance_buf[pred_uidx];
              const double* hh_inv_row_iter = &(hh_return[pred_uidx * cur_regressed_predictor_ctav + 1]);
              const double* hh_inv_diag_sqrts_iter = &(sample_variance_buf[1]);
              for (uint32_t pred_uidx2 = 1; pred_uidx2 != pred_uidx; ++pred_uidx2) {
                if ((*hh_inv_row_iter++) > cur_hh_inv_diag_sqrt * (*hh_inv_diag_sqrts_iter++)) {
                  glm_err = SetGlmErr0(kGlmErrcodeInvalidResult);
                  goto GlmLogisticThreadD_skip_regression;
                }
              }
            }
            if (is_unfinished) {
              block_aux_iter[extra_regression_idx].is_unfinished = 1;
              if (allele_ct_m2 && beta_se_multiallelic_fused) {
                for (uint32_t uii = 1; uii != allele_ct - 1; ++uii) {
                  block_aux_iter[uii].is_unfinished = 1;
                }
              }
            }
            {
              double* beta_se_iter2 = beta_se_iter;
              for (uint32_t pred_uidx = reported_pred_uidx_start; pred_uidx != reported_pred_uidx_biallelic_end; ++pred_uidx) {
                // In the multiallelic-fused case, if the first allele is
                // constant, this writes the beta/se values for the first
                // nonconstant, non-omitted allele where the results for the
                // first allele belong.  We correct that at the end of this
                // block.
                *beta_se_iter2++ = coef_return[pred_uidx];
                *beta_se_iter2++ = sample_variance_buf[pred_uidx];
              }
              if (cur_constraint_ct) {
                // bugfix (4 Sep 2021): forgot to update this for residualize
                // case
                *beta_se_iter2++ = 0.0;

                uint32_t joint_test_idx = AdvTo1Bit(cur_joint_test_params, 0);
                for (uint32_t uii = 1; uii != cur_constraint_ct; ++uii) {
                  joint_test_idx = AdvTo1Bit(cur_joint_test_params, joint_test_idx + 1);
                  cur_constraints_con_major[uii * cur_regressed_predictor_stop + joint_test_idx] = 1.0;
                }
                double chisq;
                if (!LinearHypothesisChisq(coef_return, cur_constraints_con_major, hh_return, cur_constraint_ct, cur_regressed_predictor_stop, cur_regressed_predictor_ctav, &chisq, tmphxs_buf, h_transpose_buf, inner_buf, inv_1d_buf, outer_buf)) {
                  *beta_se_iter2++ = chisq;
                } else {
                  const GlmErr glm_err2 = SetGlmErr0(kGlmErrcodeRankDeficient);
                  memcpy(&(beta_se_iter2[-1]), &glm_err2, 8);
                  *beta_se_iter2++ = -9.0;
                }
                // next test may have different alt allele count
                joint_test_idx = AdvTo1Bit(cur_joint_test_params, 0);
                for (uint32_t uii = 1; uii != cur_constraint_ct; ++uii) {
                  joint_test_idx = AdvTo1Bit(cur_joint_test_params, joint_test_idx + 1);
                  cur_constraints_con_major[uii * cur_regressed_predictor_stop + joint_test_idx] = 0.0;
                }
              }
              if (!const_allele_ct) {
                if (beta_se_multiallelic_fused || (!hide_covar)) {
                  for (uint32_t extra_allele_idx = 0; extra_allele_idx != allele_ct_m2; ++extra_allele_idx) {
                    *beta_se_iter2++ = coef_return[cur_biallelic_regressed_predictor_stop + extra_allele_idx];
                    *beta_se_iter2++ = sample_variance_buf[cur_biallelic_regressed_predictor_stop + extra_allele_idx];
                  }
                }
              } else if (!beta_se_multiallelic_fused) {
                if (!hide_covar) {
                  // Need to insert some {CONST_ALLELE, -9} entries.
                  const GlmErr glm_err2 = SetGlmErr0(kGlmErrcodeConstAllele);
                  const uint32_t cur_raw_allele_idx = extra_regression_idx + (extra_regression_idx >= omitted_allele_idx);
                  uint32_t extra_read_allele_idx = 0;
                  for (uint32_t allele_idx = 0; allele_idx != allele_ct; ++allele_idx) {
                    if ((allele_idx == omitted_allele_idx) || (allele_idx == cur_raw_allele_idx)) {
                      continue;
                    }
                    if (IsSet(const_alleles, allele_idx)) {
                      memcpy(beta_se_iter2, &glm_err2, 8);
                      beta_se_iter2[1] = -9.0;
                      beta_se_iter2 = &(beta_se_iter2[2]);
                    } else {
                      *beta_se_iter2++ = coef_return[cur_biallelic_regressed_predictor_stop + extra_read_allele_idx];
                      *beta_se_iter2++ = sample_variance_buf[cur_biallelic_regressed_predictor_stop + extra_read_allele_idx];
                      ++extra_read_allele_idx;
                    }
                  }
                }
              } else {
                const GlmErr glm_err2 = SetGlmErr0(kGlmErrcodeConstAllele);
                // Special-case first nonconst allele since it's positioned
                // discontinuously, and its BETA/SE may already be correctly
                // filled.
                uint32_t allele_idx = omitted_allele_idx? 0 : 1;
                if (IsSet(const_alleles, allele_idx)) {
                  memcpy(&(beta_se_iter[2 * include_intercept]), &glm_err2, 8);
                  beta_se_iter[2 * include_intercept + 1] = -9.0;
                  allele_idx = AdvTo0Bit(const_alleles, 1);
                  if (allele_idx == omitted_allele_idx) {
                    allele_idx = AdvTo0Bit(const_alleles, omitted_allele_idx + 1);
                  }
                  const uint32_t skip_ct = allele_idx - 1 - (allele_idx > omitted_allele_idx);
                  for (uint32_t uii = 0; uii != skip_ct; ++uii) {
                    memcpy(beta_se_iter2, &glm_err2, 8);
                    beta_se_iter2[1] = -9.0;
                    beta_se_iter2 = &(beta_se_iter2[2]);
                  }
                  *beta_se_iter2++ = coef_return[1];
                  *beta_se_iter2++ = sample_variance_buf[1];
                }
                ++allele_idx;
                uint32_t nonconst_allele_idx_m1 = 0;
                for (; allele_idx != allele_ct; ++allele_idx) {
                  if (allele_idx == omitted_allele_idx) {
                    continue;
                  }
                  if (!IsSet(const_alleles, allele_idx)) {
                    *beta_se_iter2++ = coef_return[cur_biallelic_regressed_predictor_stop + nonconst_allele_idx_m1];
                    *beta_se_iter2++ = sample_variance_buf[cur_biallelic_regressed_predictor_stop + nonconst_allele_idx_m1];
                    ++nonconst_allele_idx_m1;
                  } else {
                    memcpy(beta_se_iter2, &glm_err2, 8);
                    beta_se_iter2[1] = -9.0;
                    beta_se_iter2 = &(beta_se_iter2[2]);
                  }
                }
              }
            }
            while (0) {
            GlmLogisticThreadD_skip_regression:
              {
                uint32_t reported_ct = reported_pred_uidx_biallelic_end + (cur_constraint_ct != 0) - reported_pred_uidx_start;
                if (allele_ct_m2 && (beta_se_multiallelic_fused || (!hide_covar))) {
                  reported_ct += allele_ct_m2;
                }
                for (uint32_t uii = 0; uii != reported_ct; ++uii) {
                  memcpy(&(beta_se_iter[uii * 2]), &glm_err, 8);
                  beta_se_iter[uii * 2 + 1] = -9.0;
                }
              }
            }
            beta_se_iter = &(beta_se_iter[2 * max_reported_test_ct]);
          }
        }
        block_aux_iter = &(block_aux_iter[allele_ct - 1]);
        if (local_covars_iter) {
          local_covars_iter = &(local_covars_iter[local_covar_ct * max_sample_ct]);
        }
      }
    }
    parity = 1 - parity;
    variant_idx_offset += cur_block_variant_ct;
    while (0) {
    GlmLogisticThreadD_err:
      UpdateU64IfSmaller(new_err_info, &common->err_info);
    }
  } while (!THREAD_BLOCK_FINISH(arg));
  THREAD_RETURN;
}

// only pass the parameters which aren't also needed by the compute threads,
// for now
// xx := intercept, followed by the covariates in the regression.
static void LogisticStartFillX(const float* covars_cmaj_f, const double* covars_cmaj_d, const uintptr_t* parameter_subset, uint32_t sample_ct, uint32_t covar_ct, uint32_t domdev_third, double* xx) {
  const uintptr_t sample_ctav = RoundUpPow2(sample_ct, kDoublePerDVec);
  // unlike the double-precision matrix, covars_cmaj_f has vector-aligned
  // columns
  const uintptr_t covar_stride = covars_cmaj_f? RoundUpPow2(sample_ct, kFloatPerFVec) : sample_ct;
  FillDVec(sample_ct, 1.0, xx);
  double* xx_iter = &(xx[sample_ctav]);
  for (uint32_t covar_idx = 0; covar_idx != covar_ct; ++covar_idx) {
    if (parameter_subset && (!IsSet(parameter_subset, 2 + domdev_third + covar_idx))) {
      continue;
    }
    for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
      const uintptr_t ulii = covar_idx * covar_stride + sample_idx;
      xx_iter[sample_idx] = covars_cmaj_f? S_CAST(double, covars_cmaj_f[ulii]) : covars_cmaj_d[ulii];
    }
    ZeroDArr(sample_ctav - sample_ct, &(xx_iter[sample_ct]));
    xx_iter = &(xx_iter[sample_ctav]);
  }
}

// Allocates everything in *start, which describes a sample set with sample_ct
// samples.  If is_linear is set, the parts which don't depend on the phenotype
// are also computed.
static BoolErr LogisticStartAlloc(const float* covars_cmaj_f, const double* covars_cmaj_d, const uintptr_t* parameter_subset, uint32_t sample_ct, uint32_t covar_ct, uint32_t domdev_third, uint32_t is_single_prec, uint32_t is_linear, LogisticStart* start) {
  start->is_ok = 0;
  start->is_linear = is_linear;
  start->sample_ct = sample_ct;
  const uint32_t kept_covar_ct = parameter_subset? PopcountBitRange(parameter_subset, 2 + domdev_third, 2 + domdev_third + covar_ct) : covar_ct;
  const uintptr_t pred_ct = kept_covar_ct + 1;
  start->pred_ct = pred_ct;
  start->inv_mult = 1.0;
  start->resid_f = nullptr;
  start->vv_f = nullptr;
  start->resid_d = nullptr;
  start->vv_d = nullptr;
  if (unlikely(bigstack_alloc_d(pred_ct, &start->coefs) ||
               bigstack_alloc_d(pred_ct * pred_ct, &start->inv_info) ||
               bigstack_alloc_d(pred_ct, &start->xty))) {
    return 1;
  }
  if (is_single_prec) {
    const uintptr_t sample_ctav = RoundUpPow2(sample_ct, kFloatPerFVec);
    if (unlikely(bigstack_calloc_f(sample_ctav, &start->resid_f) ||
                 bigstack_calloc_f(sample_ctav, &start->vv_f))) {
      return 1;
    }
  } else {
    const uintptr_t sample_ctav = RoundUpPow2(sample_ct, kDoublePerDVec);
    if (unlikely(bigstack_calloc_d(sample_ctav, &start->resid_d) ||
                 bigstack_calloc_d(sample_ctav, &start->vv_d))) {
      return 1;
    }
  }
  if (!is_linear) {
    return 0;
  }
  unsigned char* bigstack_mark = g_bigstack_base;
  double* xx;
  double* dbl_2d_buf;
  MatrixInvertBuf1* inv_1d_buf = S_CAST(MatrixInvertBuf1*, bigstack_alloc(pred_ct * kMatrixInvertBuf1CheckedAlloc));
  if (unlikely((!inv_1d_buf) ||
               bigstack_alloc_d(pred_ct * RoundUpPow2(sample_ct, kDoublePerDVec), &xx) ||
               bigstack_alloc_d(pred_ct * MAXV(pred_ct, 7), &dbl_2d_buf))) {
    return 1;
  }
  LogisticStartFillX(covars_cmaj_f, covars_cmaj_d, parameter_subset, sample_ct, covar_ct, domdev_third, xx);
  MultiplySelfTransposeStrided(xx, pred_ct, sample_ct, RoundUpPow2(sample_ct, kDoublePerDVec), start->inv_info);
  if (!InvertSymmdefStridedMatrix(pred_ct, pred_ct, start->inv_info, inv_1d_buf, dbl_2d_buf)) {
    ReflectStridedMatrix0(pred_ct, pred_ct, start->inv_info);
    start->is_ok = 1;
  }
  BigstackReset(bigstack_mark);
  return 0;
}

// Ordinary analysis: *start describes the covariate-only logistic regression.
// If that regression fails, start->is_ok is left at 0.
static BoolErr LogisticStartFitNull(const float* pheno_f, const double* pheno_d, const float* covars_cmaj_f, const double* covars_cmaj_d, const uintptr_t* parameter_subset, uint32_t sample_ct, uint32_t covar_ct, uint32_t domdev_third, LogisticStart* start) {
  unsigned char* bigstack_mark = g_bigstack_base;
  const uintptr_t sample_ctav = RoundUpPow2(sample_ct, kDoublePerDVec);
  const uintptr_t pred_ct = start->pred_ct;
  const uintptr_t pred_ctav = RoundUpPow2(pred_ct, kDoublePerDVec);
  double* xx;
  double* yy;
  double* coefs;
  double* ll;
  double* pp;
  double* vv;
  double* hh;
  double* grad;
  double* dcoef;
  double* dbl_2d_buf;
  MatrixInvertBuf1* inv_1d_buf = S_CAST(MatrixInvertBuf1*, bigstack_alloc(pred_ct * kMatrixInvertBuf1CheckedAlloc));
  if (unlikely((!inv_1d_buf) ||
               bigstack_alloc_d(pred_ct * sample_ctav, &xx) ||
               bigstack_calloc_d(sample_ctav, &yy) ||
               bigstack_calloc_d(pred_ctav, &coefs) ||
               bigstack_alloc_d(pred_ct * pred_ctav, &ll) ||
               bigstack_alloc_d(sample_ctav, &pp) ||
               bigstack_alloc_d(sample_ctav, &vv) ||
               bigstack_alloc_d(pred_ct * pred_ctav, &hh) ||
               bigstack_alloc_d(pred_ctav, &grad) ||
               bigstack_alloc_d(pred_ctav, &dcoef) ||
               bigstack_alloc_d(pred_ct * MAXV(pred_ct, 7), &dbl_2d_buf))) {
    return 1;
  }
  LogisticStartFillX(covars_cmaj_f, covars_cmaj_d, parameter_subset, sample_ct, covar_ct, domdev_third, xx);
  for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
    yy[sample_idx] = pheno_f? S_CAST(double, pheno_f[sample_idx]) : pheno_d[sample_idx];
  }
  uint32_t is_unfinished = 0;
  start->is_ok = 0;
  if ((!LogisticRegressionD(yy, xx, nullptr, sample_ct, pred_ct, &is_unfinished, coefs, ll, pp, vv, hh, grad, dcoef, inv_1d_buf, dbl_2d_buf)) && (!is_unfinished) && (!InvertSymmdefStridedMatrix(pred_ct, pred_ctav, hh, inv_1d_buf, dbl_2d_buf))) {
    ReflectStridedMatrix0(pred_ct, pred_ctav, hh);
    for (uintptr_t pred_idx = 0; pred_idx != pred_ct; ++pred_idx) {
      memcpy(&(start->inv_info[pred_idx * pred_ct]), &(hh[pred_idx * pred_ctav]), pred_ct * sizeof(double));
    }
    memcpy(start->coefs, coefs, pred_ct * sizeof(double));
    // pp currently contains p - y
    if (start->resid_f) {
      for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
        start->resid_f[sample_idx] = S_CAST(float, -pp[sample_idx]);
        start->vv_f[sample_idx] = S_CAST(float, vv[sample_idx]);
      }
    } else {
      for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
        start->resid_d[sample_idx] = -pp[sample_idx];
        start->vv_d[sample_idx] = vv[sample_idx];
      }
    }
    start->is_ok = 1;
  }
  BigstackReset(bigstack_mark);
  return 0;
}

// Permutation tests: *start describes the first Newton step from the
// intercept-only model, i.e. a rescaled linear regression.  Covariate effects
// on a permuted phenotype are small, so this is about as good a starting point
// as the covariate-only fit; and since the (X'X)^{-1} computed by
// LogisticStartAlloc() applies to every permutation, it's cheap enough to use
// even when only one variant is left.
// The original phenotype must be processed in the same way: a permutation
// which is equivalent to it should yield the same statistic up to rounding
// error, not just up to the convergence tolerance, or ties won't be recognized.
// (Variants with missing genotypes only use inv_info; see
// LogisticStartLinearNm().)
static void LogisticStartFillLinear(const float* pheno_f, const double* pheno_d, const float* covars_cmaj_f, const double* covars_cmaj_d, const uintptr_t* parameter_subset, uint32_t sample_ct, uint32_t covar_ct, uint32_t domdev_third, LogisticStart* start) {
  if (!start->is_ok) {
    return;
  }
  const uintptr_t pred_ct = start->pred_ct;
  double case_ct = 0.0;
  for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
    case_ct += pheno_f? S_CAST(double, pheno_f[sample_idx]) : pheno_d[sample_idx];
  }
  const double pbar = case_ct / u31tod(sample_ct);
  const double vbar = pbar * (1.0 - pbar);
  double* xty = start->xty;
  double* coefs = start->coefs;
  // y - pbar is orthogonal to the intercept
  xty[0] = 0.0;
  const uintptr_t covar_stride = covars_cmaj_f? RoundUpPow2(sample_ct, kFloatPerFVec) : sample_ct;
  uintptr_t pred_idx = 1;
  for (uint32_t covar_idx = 0; covar_idx != covar_ct; ++covar_idx) {
    if (parameter_subset && (!IsSet(parameter_subset, 2 + domdev_third + covar_idx))) {
      continue;
    }
    double dxx = 0.0;
    if (covars_cmaj_f) {
      const float* covar_col = &(covars_cmaj_f[covar_idx * covar_stride]);
      for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
        dxx += S_CAST(double, covar_col[sample_idx]) * (S_CAST(double, pheno_f[sample_idx]) - pbar);
      }
    } else {
      const double* covar_col = &(covars_cmaj_d[covar_idx * covar_stride]);
      for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
        dxx += covar_col[sample_idx] * (pheno_d[sample_idx] - pbar);
      }
    }
    xty[pred_idx++] = dxx;
  }
  for (uintptr_t row_idx = 0; row_idx != pred_ct; ++row_idx) {
    const double* inv_row = &(start->inv_info[row_idx * pred_ct]);
    double dxx = 0.0;
    for (uintptr_t col_idx = 0; col_idx != pred_ct; ++col_idx) {
      dxx += inv_row[col_idx] * xty[col_idx];
    }
    coefs[row_idx] = dxx;
  }
  // resid := y - pbar - X * (linear coefficients)
  if (start->resid_f) {
    const float base = S_CAST(float, pbar + coefs[0]);
    for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
      start->resid_f[sample_idx] = pheno_f[sample_idx] - base;
      start->vv_f[sample_idx] = S_CAST(float, vbar);
    }
  } else {
    const double base = pbar + coefs[0];
    for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
      start->resid_d[sample_idx] = pheno_d[sample_idx] - base;
      start->vv_d[sample_idx] = vbar;
    }
  }
  pred_idx = 1;
  for (uint32_t covar_idx = 0; covar_idx != covar_ct; ++covar_idx) {
    if (parameter_subset && (!IsSet(parameter_subset, 2 + domdev_third + covar_idx))) {
      continue;
    }
    if (start->resid_f) {
      const float* covar_col = &(covars_cmaj_f[covar_idx * covar_stride]);
      const float cur_coef = S_CAST(float, coefs[pred_idx]);
      for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
        start->resid_f[sample_idx] -= covar_col[sample_idx] * cur_coef;
      }
    } else {
      const double* covar_col = &(covars_cmaj_d[covar_idx * covar_stride]);
      const double cur_coef = coefs[pred_idx];
      for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
        start->resid_d[sample_idx] -= covar_col[sample_idx] * cur_coef;
      }
    }
    ++pred_idx;
  }
  const double vbar_recip = 1.0 / vbar;
  for (uintptr_t ulii = 0; ulii != pred_ct; ++ulii) {
    coefs[ulii] *= vbar_recip;
  }
  coefs[0] += log(pbar / (1.0 - pbar));
  start->inv_mult = vbar_recip;
}

static void GlmLogisticStartFillLinear(GlmLogisticCtx* ctx) {
  const GlmCtx* common = ctx->common;
  LogisticStartFillLinear(ctx->pheno_f, ctx->pheno_d, ctx->covars_cmaj_f, ctx->covars_cmaj_d, common->parameter_subset, common->sample_ct, common->covar_ct, 0, &ctx->start);
  LogisticStartFillLinear(ctx->pheno_x_f, ctx->pheno_x_d, ctx->covars_cmaj_x_f, ctx->covars_cmaj_x_d, common->parameter_subset_x, common->sample_ct_x, common->covar_ct_x, 0, &ctx->start_x);
  LogisticStartFillLinear(ctx->pheno_y_f, ctx->pheno_y_d, ctx->covars_cmaj_y_f, ctx->covars_cmaj_y_d, common->parameter_subset_y, common->sample_ct_y, common->covar_ct_y, 0, &ctx->start_y);
}

// Allocates and fills ctx->start{,_x,_y}.
static BoolErr GlmLogisticStartInit(uint32_t is_perm, GlmLogisticCtx* ctx) {
  ctx->start.is_ok = 0;
  ctx->start_x.is_ok = 0;
  ctx->start_y.is_ok = 0;
  ctx->start.pred_ct = 0;
  ctx->start_x.pred_ct = 0;
  ctx->start_y.pred_ct = 0;
  const GlmCtx* common = ctx->common;
  const GlmFlags glm_flags = common->glm_flags;
  // Residualized regressions already start from the covariate-only fit.
  // Cases with more than one genotype-dependent predictor aren't handled yet
  // (except that multiallelic variants just fall back on the cold start).
  if (common->local_covar_ct || (glm_flags & (kfGlmFirthResidualize | kfGlmCcResidualize | kfGlmInteraction | kfGlmGenotypic | kfGlmHethom)) || (common->parameter_subset && (!IsSet(common->parameter_subset, 1)))) {
    return 0;
  }
  const uint32_t is_single_prec = (glm_flags / kfGlmSinglePrecCc) & 1;
  if (unlikely(LogisticStartAlloc(ctx->covars_cmaj_f, ctx->covars_cmaj_d, common->parameter_subset, common->sample_ct, common->covar_ct, 0, is_single_prec, is_perm, &ctx->start))) {
    return 1;
  }
  if (common->sample_ct_x) {
    if (unlikely(LogisticStartAlloc(ctx->covars_cmaj_x_f, ctx->covars_cmaj_x_d, common->parameter_subset_x, common->sample_ct_x, common->covar_ct_x, 0, is_single_prec, is_perm, &ctx->start_x))) {
      return 1;
    }
  }
  if (common->sample_ct_y) {
    if (unlikely(LogisticStartAlloc(ctx->covars_cmaj_y_f, ctx->covars_cmaj_y_d, common->parameter_subset_y, common->sample_ct_y, common->covar_ct_y, 0, is_single_prec, is_perm, &ctx->start_y))) {
      return 1;
    }
  }
  if (is_perm) {
    GlmLogisticStartFillLinear(ctx);
    return 0;
  }
  if (unlikely(LogisticStartFitNull(ctx->pheno_f, ctx->pheno_d, ctx->covars_cmaj_f, ctx->covars_cmaj_d, common->parameter_subset, common->sample_ct, common->covar_ct, 0, &ctx->start))) {
    return 1;
  }
  if (common->sample_ct_x) {
    if (unlikely(LogisticStartFitNull(ctx->pheno_x_f, ctx->pheno_x_d, ctx->covars_cmaj_x_f, ctx->covars_cmaj_x_d, common->parameter_subset_x, common->sample_ct_x, common->covar_ct_x, 0, &ctx->start_x))) {
      return 1;
    }
  }
  if (common->sample_ct_y) {
    if (unlikely(LogisticStartFitNull(ctx->pheno_y_f, ctx->pheno_y_d, ctx->covars_cmaj_y_f, ctx->covars_cmaj_y_d, common->parameter_subset_y, common->sample_ct_y, common->covar_ct_y, 0, &ctx->start_y))) {
      return 1;
    }
  }
  return 0;
}

PglErr GlmLogistic(const char* cur_pheno_name, const char* const* test_names, const char* const* test_names_x, const char* const* test_names_y, const uint32_t* variant_bps, const char* const* variant_ids, const char* const* allele_storage, const GlmInfo* glm_info_ptr, const uint32_t* local_sample_uidx_order, const uintptr_t* local_variant_include, const char* outname, uint32_t raw_variant_ct, uint32_t variant_ct, uint32_t max_chr_blen, double ci_size, double ln_pfilter, double output_min_ln, uint32_t max_thread_ct, uintptr_t pgr_alloc_cacheline_ct, uintptr_t overflow_buf_size, uint32_t local_sample_ct, PgenFileInfo* pgfip, GlmLogisticCtx* ctx, TextStream* local_covar_txsp, LlStr** outfnames_ll_ptr, uintptr_t* valid_variants, uintptr_t* valid_alleles, uintptr_t* maxt_variants, uintptr_t* maxt_alleles, double* orig_ln_pvals, double* orig_permstats, uintptr_t* valid_allele_ct_ptr, uintptr_t* maxt_allele_ct_ptr) {
  unsigned char* bigstack_mark = g_bigstack_base;
  char* cswritep = nullptr;
  PglErr reterr = kPglRetSuccess;
  CompressStreamState css;
  ThreadGroup tg;
  PreinitCstream(&css);
  PreinitThreads(&tg);
  {
    GlmCtx* common = ctx->common;
    const uintptr_t* variant_include = common->variant_include;
    const ChrInfo* cip = common->cip;
    const uintptr_t* allele_idx_offsets = common->allele_idx_offsets;
    const AlleleCode* omitted_alleles = common->omitted_alleles;

    const uint32_t sample_ct = common->sample_ct;
    const uint32_t sample_ct_x = common->sample_ct_x;
    const uint32_t sample_ct_y = common->sample_ct_y;
    const uint32_t covar_ct = common->covar_ct;
    const uintptr_t local_covar_ct = common->local_covar_ct;
    const uint32_t covar_ct_x = common->covar_ct_x;
    const uint32_t covar_ct_y = common->covar_ct_y;

    uintptr_t max_sample_ct = MAXV(sample_ct, sample_ct_x);
    if (max_sample_ct < sample_ct_y) {
      max_sample_ct = sample_ct_y;
    }
    // obvious todo: wrap these in structs
    uint32_t* local_sample_idx_order = nullptr;
    uint32_t local_line_idx = 0;
    uint32_t local_xy = 0;  // 1 = chrX, 2 = chrY

    const char* local_line_iter = nullptr;
    uint32_t local_prev_chr_code = UINT32_MAX;
    uint32_t local_chr_code = UINT32_MAX;
    uint32_t local_bp = UINT32_MAX;
    uint32_t local_skip_chr = 1;
    if (local_covar_ct) {
      reterr = TextRewind(local_covar_txsp);
      if (unlikely(reterr)) {
        goto GlmLogistic_ret_TSTREAM_FAIL;
      }
      local_line_idx = glm_info_ptr->local_header_line_ct;
      reterr = TextSkip(local_line_idx, local_covar_txsp);
      if (unlikely(reterr)) {
        goto GlmLogistic_ret_TSTREAM_FAIL;
      }
      if (unlikely(bigstack_alloc_u32(local_sample_ct, &local_sample_idx_order))) {
        goto GlmLogistic_ret_NOMEM;
      }
      for (uint32_t uii = 0; uii != local_sample_ct; ++uii) {
        const uint32_t cur_uidx = local_sample_uidx_order[uii];
        uint32_t cur_idx = UINT32_MAX;
        if ((cur_uidx != UINT32_MAX) && IsSet(common->sample_include, cur_uidx)) {
          cur_idx = RawToSubsettedPos(common->sample_include, common->sample_include_cumulative_popcounts, cur_uidx);
        }
        local_sample_idx_order[uii] = cur_idx;
      }
    }

    const GlmFlags glm_flags = glm_info_ptr->flags;
    const uint32_t output_zst = (glm_flags / kfGlmZs) & 1;
    // forced-singlethreaded
    reterr = InitCstreamAlloc(outname, 0, output_zst, 1, overflow_buf_size, &css, &cswritep);
    if (unlikely(reterr)) {
      goto GlmLogistic_ret_1;
    }
    if (outfnames_ll_ptr) {
      if (unlikely(PushLlStr(outname, outfnames_ll_ptr))) {
        goto GlmLogistic_ret_NOMEM;
      }
    }
    const uint32_t report_neglog10p = (glm_flags / kfGlmLog10) & 1;
    const uint32_t add_interactions = (glm_flags / kfGlmInteraction) & 1;
    const uint32_t domdev_third = (glm_flags & (kfGlmGenotypic | kfGlmHethom))? 1 : 0;
    const uint32_t domdev_third_p1 = domdev_third + 1;

    const uint32_t constraint_ct = common->constraint_ct;
    const uint32_t constraint_ct_x = common->constraint_ct_x;
    const uint32_t constraint_ct_y = common->constraint_ct_y;

    const uint32_t max_extra_allele_ct = common->max_extra_allele_ct;
    uint32_t biallelic_predictor_ct = 2 + domdev_third + covar_ct * (1 + add_interactions * domdev_third_p1);
    uint32_t biallelic_predictor_ct_x = 2 + domdev_third + covar_ct_x * (1 + add_interactions * domdev_third_p1);
    uint32_t biallelic_predictor_ct_y = 2 + domdev_third + covar_ct_y * (1 + add_interactions * domdev_third_p1);
    const uintptr_t* parameter_subset = common->parameter_subset;
    const uintptr_t* parameter_subset_x = common->parameter_subset_x;
    const uintptr_t* parameter_subset_y = common->parameter_subset_y;
    if (parameter_subset) {
      biallelic_predictor_ct = PopcountWords(parameter_subset, BitCtToWordCt(biallelic_predictor_ct));
      if (sample_ct_x) {
        biallelic_predictor_ct_x = PopcountWords(parameter_subset_x, BitCtToWordCt(biallelic_predictor_ct_x));
      } else {
        biallelic_predictor_ct_x = 0;
      }
      if (sample_ct_y) {
        biallelic_predictor_ct_y = PopcountWords(parameter_subset_y, BitCtToWordCt(biallelic_predictor_ct_y));
      } else {
        biallelic_predictor_ct_y = 0;
      }
    }
    uint32_t biallelic_reported_test_ct = GetBiallelicReportedTestCt(parameter_subset, glm_flags, covar_ct, common->tests_flag);
    uintptr_t max_reported_test_ct = biallelic_reported_test_ct;
    uint32_t biallelic_reported_test_ct_x = 0;
    if (sample_ct_x) {
      biallelic_reported_test_ct_x = GetBiallelicReportedTestCt(parameter_subset_x, glm_flags, covar_ct_x, common->tests_flag);
      if (biallelic_reported_test_ct_x > max_reported_test_ct) {
        max_reported_test_ct = biallelic_reported_test_ct_x;
      }
    }
    uint32_t biallelic_reported_test_ct_y = 0;
    if (sample_ct_y) {
      biallelic_reported_test_ct_y = GetBiallelicReportedTestCt(parameter_subset_y, glm_flags, covar_ct_y, common->tests_flag);
      if (biallelic_reported_test_ct_y > max_reported_test_ct) {
        max_reported_test_ct = biallelic_reported_test_ct_y;
      }
    }
    const uint32_t hide_covar = (glm_flags / kfGlmHideCovar) & 1;
    const uint32_t include_intercept = (glm_flags / kfGlmIntercept) & 1;
    const GlmColFlags glm_cols = glm_info_ptr->cols;
    const uint32_t test_col = glm_cols & kfGlmColTest;
    if (unlikely((!test_col) && (max_reported_test_ct > 1))) {
      // this is okay in plain multiallelic case due to A1 column
      logerrputs("Error: --glm's 'test' column cannot be omitted when results for multiple\npredictors are reported.  (Did you forget 'hide-covar'?)\n");
      goto GlmLogistic_ret_INCONSISTENT_INPUT;
    }
    const uint32_t main_mutated = ((glm_flags & (kfGlmDominant | kfGlmRecessive | kfGlmHetonly | kfGlmHethom)) != kfGlm0);
    // if 'fused', one row per variant
    // otherwise, one row per tested allele
    const uint32_t beta_se_multiallelic_fused = (!domdev_third) && (!main_mutated) && (!common->tests_flag) && (!add_interactions);
    if (beta_se_multiallelic_fused || (!hide_covar)) {
      max_reported_test_ct += max_extra_allele_ct;
    }
    common->max_reported_test_ct = max_reported_test_ct;

    const uint32_t is_sometimes_firth = !(glm_flags & kfGlmNoFirth);
    const uint32_t is_always_firth = (glm_flags / kfGlmFirth) & 1;
    const uint32_t is_cc_residualize = !!(glm_flags & (kfGlmFirthResidualize | kfGlmCcResidualize));

    uint32_t x_code = UINT32_MAXM1;
    uint32_t x_start = 0;
    uint32_t x_end = 0;
    if (sample_ct_x) {
      GetXymtCodeStartAndEndUnsafe(cip, kChrOffsetX, &x_code, &x_start, &x_end);
    }
    uint32_t y_code = UINT32_MAXM1;
    uint32_t y_start = 0;
    uint32_t y_end = 0;
    if (sample_ct_y) {
      GetXymtCodeStartAndEndUnsafe(cip, kChrOffsetY, &y_code, &y_start, &y_end);
    }
    const uint32_t chr_col = glm_cols & kfGlmColChrom;

    // includes trailing tab
    char* chr_buf = nullptr;
    if (chr_col) {
      if (unlikely(bigstack_alloc_c(max_chr_blen, &chr_buf))) {
        goto GlmLogistic_ret_NOMEM;
      }
    }

    uint32_t calc_thread_ct = (max_thread_ct > 8)? (max_thread_ct - 1) : max_thread_ct;
    if (calc_thread_ct > variant_ct) {
      calc_thread_ct = variant_ct;
    }

    const uint32_t is_single_prec = (glm_flags / kfGlmSinglePrecCc) & 1;
    const uint32_t main_omitted = parameter_subset && (!IsSet(parameter_subset, 1));
    const uint32_t xmain_ct = main_mutated + main_omitted;
    const uint32_t gcount_cc_col = glm_cols & kfGlmColGcountcc;
    // workflow is similar to --make-bed
    uintptr_t workspace_alloc;
    if (is_single_prec) {
      workspace_alloc = GetLogisticWorkspaceSizeF(sample_ct, biallelic_predictor_ct, domdev_third_p1, max_extra_allele_ct, constraint_ct, xmain_ct, gcount_cc_col, is_sometimes_firth, is_cc_residualize);
      if (sample_ct_x) {
        const uintptr_t workspace_alloc_x = GetLogisticWorkspaceSizeF(sample_ct_x, biallelic_predictor_ct_x, domdev_third_p1, max_extra_allele_ct, constraint_ct_x, xmain_ct, gcount_cc_col, is_sometimes_firth, is_cc_residualize);
        if (workspace_alloc_x > workspace_alloc) {
          workspace_alloc = workspace_alloc_x;
        }
      }
      if (sample_ct_y) {
        const uintptr_t workspace_alloc_y = GetLogisticWorkspaceSizeF(sample_ct_y, biallelic_predictor_ct_y, domdev_third_p1, max_extra_allele_ct, constraint_ct_y, xmain_ct, gcount_cc_col, is_sometimes_firth, is_cc_residualize);
        if (workspace_alloc_y > workspace_alloc) {
          workspace_alloc = workspace_alloc_y;
        }
      }
    } else {
      workspace_alloc = GetLogisticWorkspaceSizeD(sample_ct, biallelic_predictor_ct, domdev_third_p1, max_extra_allele_ct, constraint_ct, xmain_ct, gcount_cc_col, is_sometimes_firth, is_cc_residualize);
      if (sample_ct_x) {
        const uintptr_t workspace_alloc_x = GetLogisticWorkspaceSizeD(sample_ct_x, biallelic_predictor_ct_x, domdev_third_p1, max_extra_allele_ct, constraint_ct_x, xmain_ct, gcount_cc_col, is_sometimes_firth, is_cc_residualize);
        if (workspace_alloc_x > workspace_alloc) {
          workspace_alloc = workspace_alloc_x;
        }
      }
      if (sample_ct_y) {
        const uintptr_t workspace_alloc_y = GetLogisticWorkspaceSizeD(sample_ct_y, biallelic_predictor_ct_y, domdev_third_p1, max_extra_allele_ct, constraint_ct_y, xmain_ct, gcount_cc_col, is_sometimes_firth, is_cc_residualize);
        if (workspace_alloc_y > workspace_alloc) {
          workspace_alloc = workspace_alloc_y;
        }
      }
    }
    if (unlikely(GlmLogisticStartInit((glm_info_ptr->perm_flags & kfGlmPermAdaptive) || glm_info_ptr->mperm_ct, ctx))) {
      goto GlmLogistic_ret_NOMEM;
    }
    ctx->cat_enabled = 0;
    if (!local_covar_ct) {
      // see GlmLogisticThreadD()
      uintptr_t cat_bytes = CatWorkspaceBytes(&(ctx->cat_layout), parameter_subset, domdev_third, biallelic_predictor_ct + max_extra_allele_ct, sample_ct);
      if (sample_ct_x) {
        const uintptr_t cat_bytes_x = CatWorkspaceBytes(&(ctx->cat_layout_x), parameter_subset_x, domdev_third, biallelic_predictor_ct_x + max_extra_allele_ct, sample_ct_x);
        if (cat_bytes_x > cat_bytes) {
          cat_bytes = cat_bytes_x;
        }
      }
      if (sample_ct_y) {
        const uintptr_t cat_bytes_y = CatWorkspaceBytes(&(ctx->cat_layout_y), parameter_subset_y, domdev_third, biallelic_predictor_ct_y + max_extra_allele_ct, sample_ct_y);
        if (cat_bytes_y > cat_bytes) {
          cat_bytes = cat_bytes_y;
        }
      }
      if (cat_bytes) {
        workspace_alloc += cat_bytes;
        ctx->cat_enabled = 1;
      }
    }
    // +1 is for top-level common->workspace_bufs
    const uint32_t dosage_is_present = pgfip->gflags & kfPgenGlobalDosagePresent;
    GlmReserveMultidosageWorkspace(max_sample_ct, common, &workspace_alloc);
    uintptr_t thread_xalloc_cacheline_ct = (workspace_alloc / kCacheline) + 1;

    uintptr_t per_variant_xalloc_byte_ct = max_sample_ct * local_covar_ct * (2 - is_single_prec) * sizeof(float);
    uintptr_t per_alt_allele_xalloc_byte_ct = sizeof(LogisticAuxResult);
    if (beta_se_multiallelic_fused) {
      per_variant_xalloc_byte_ct += 2 * max_reported_test_ct * sizeof(double);
    } else {
      per_alt_allele_xalloc_byte_ct += 2 * max_reported_test_ct * sizeof(double);
    }
    STD_ARRAY_DECL(unsigned char*, 2, main_loadbufs);
    common->thread_mhc = nullptr;
    common->dosage_presents = nullptr;
    common->dosage_mains = nullptr;
    uint32_t read_block_size;
    uintptr_t max_alt_allele_block_size;
    if (unlikely(PgenMtLoadInit(variant_include, max_sample_ct, variant_ct, bigstack_left(), pgr_alloc_cacheline_ct, thread_xalloc_cacheline_ct, per_variant_xalloc_byte_ct, per_alt_allele_xalloc_byte_ct, pgfip, &calc_thread_ct, &common->genovecs, max_extra_allele_ct? (&common->thread_mhc) : nullptr, nullptr, nullptr, dosage_is_present? (&common->dosage_presents) : nullptr, dosage_is_present? (&common->dosage_mains) : nullptr, nullptr, nullptr, &read_block_size, &max_alt_allele_block_size, main_loadbufs, &common->pgr_ptrs, &common->read_variant_uidx_starts))) {
      goto GlmLogistic_ret_NOMEM;
    }
    if (unlikely(SetThreadCt(calc_thread_ct, &tg))) {
      goto GlmLogistic_ret_NOMEM;
    }
    LogisticAuxResult* logistic_block_aux_bufs[2];
    double* block_beta_se_bufs[2];

    for (uint32_t uii = 0; uii != 2; ++uii) {
      if (unlikely(BIGSTACK_ALLOC_X(LogisticAuxResult, max_alt_allele_block_size, &(logistic_block_aux_bufs[uii])))) {
        goto GlmLogistic_ret_NOMEM;
      }
      if (beta_se_multiallelic_fused) {
        if (unlikely(bigstack_alloc_d(read_block_size * 2 * max_reported_test_ct, &(block_beta_se_bufs[uii])))) {
          goto GlmLogistic_ret_NOMEM;
        }
      } else {
        if (unlikely(bigstack_alloc_d(max_alt_allele_block_size * 2 * max_reported_test_ct, &(block_beta_se_bufs[uii])))) {
          goto GlmLogistic_ret_NOMEM;
        }
      }
      if (local_covar_ct) {
        // bugfix (18 May 2018): don't want sizeof(float) here
        if (is_single_prec) {
          if (unlikely(bigstack_alloc_f(read_block_size * max_sample_ct * local_covar_ct, &(ctx->local_covars_vcmaj_f[uii])))) {
            goto GlmLogistic_ret_NOMEM;
          }
        } else {
          if (unlikely(bigstack_alloc_d(read_block_size * max_sample_ct * local_covar_ct, &(ctx->local_covars_vcmaj_d[uii])))) {
            goto GlmLogistic_ret_NOMEM;
          }
        }
      } else {
        ctx->local_covars_vcmaj_f[uii] = nullptr;
        ctx->local_covars_vcmaj_d[uii] = nullptr;
      }
    }

    if (is_single_prec && (max_sample_ct > 100000)) {
      logerrputs("Warning: --glm's 'single-prec-cc' mode is not recommended on more than ~100000\nsamples.\n");
    }
    common->workspace_bufs = S_CAST(unsigned char**, bigstack_alloc_raw_rd(calc_thread_ct * sizeof(intptr_t)));
    for (uint32_t tidx = 0; tidx != calc_thread_ct; ++tidx) {
      common->workspace_bufs[tidx] = S_CAST(unsigned char*, bigstack_alloc_raw(workspace_alloc));
    }
    common->err_info = (~0LLU) << 32;
    SetThreadFuncAndData(is_single_prec? GlmLogisticThreadF : GlmLogisticThreadD, ctx, &tg);

    const uint32_t ref_col = glm_cols & kfGlmColRef;
    const uint32_t alt1_col = glm_cols & kfGlmColAlt1;
    const uint32_t alt_col = glm_cols & kfGlmColAlt;
    const uintptr_t* nonref_flags = pgfip->nonref_flags;
    const uint32_t all_nonref = (pgfip->gflags & kfPgenGlobalAllNonref) && (!nonref_flags);
    const uint32_t provref_col = ref_col && ProvrefCol(variant_include, nonref_flags, glm_cols / kfGlmColMaybeprovref, raw_variant_ct, all_nonref);
    const uint32_t omitted_col = glm_cols & kfGlmColOmitted;
    const uint32_t a1_ct_col = glm_cols & kfGlmColA1count;
    const uint32_t tot_allele_col = glm_cols & kfGlmColTotallele;
    const uint32_t a1_ct_cc_col = glm_cols & kfGlmColA1countcc;
    const uint32_t tot_allele_cc_col = glm_cols & kfGlmColTotallelecc;
    const uint32_t a1_freq_col = glm_cols & kfGlmColA1freq;
    const uint32_t a1_freq_cc_col = glm_cols & kfGlmColA1freqcc;
    const uint32_t mach_r2_col = glm_cols & kfGlmColMachR2;
    const uint32_t firth_yn_col = (glm_cols & kfGlmColFirthYn) && is_sometimes_firth && (!is_always_firth);
    const uint32_t nobs_col = glm_cols & kfGlmColNobs;
    const uint32_t orbeta_col = glm_cols & (kfGlmColBeta | kfGlmColOrbeta);
    const uint32_t report_beta_instead_of_odds_ratio = glm_cols & kfGlmColBeta;
    const uint32_t se_col = glm_cols & kfGlmColSe;
    const uint32_t ci_col = (ci_size != 0.0) && (glm_cols & kfGlmColCi);
    const uint32_t z_col = glm_cols & kfGlmColTz;
    const uint32_t p_col = glm_cols & kfGlmColP;
    const uint32_t err_col = glm_cols & kfGlmColErr;
    *cswritep++ = '#';
    if (chr_col) {
      cswritep = strcpya_k(cswritep, "CHROM\t");
    }
    if (variant_bps) {
      cswritep = strcpya_k(cswritep, "POS\t");
    }
    cswritep = strcpya_k(cswritep, "ID");
    if (ref_col) {
      cswritep = strcpya_k(cswritep, "\tREF");
    }
    if (alt1_col) {
      cswritep = strcpya_k(cswritep, "\tALT1");
    }
    if (alt_col) {
      cswritep = strcpya_k(cswritep, "\tALT");
    }
    if (provref_col) {
      cswritep = strcpya_k(cswritep, "\tPROVISIONAL_REF?");
    }
    cswritep = strcpya_k(cswritep, "\tA1");
    if (omitted_col) {
      cswritep = strcpya_k(cswritep, "\tOMITTED");
    }
    if (a1_ct_col) {
      cswritep = strcpya_k(cswritep, "\tA1_CT");
    }
    if (tot_allele_col) {
      cswritep = strcpya_k(cswritep, "\tALLELE_CT");
    }
    if (a1_ct_cc_col) {
      cswritep = strcpya_k(cswritep, "\tA1_CASE_CT\tA1_CTRL_CT");
    }
    if (tot_allele_cc_col) {
      cswritep = strcpya_k(cswritep, "\tCASE_ALLELE_CT\tCTRL_ALLELE_CT");
    }
    if (gcount_cc_col) {
      cswritep = strcpya_k(cswritep, "\tCASE_NON_A1_CT\tCASE_HET_A1_CT\tCASE_HOM_A1_CT\tCTRL_NON_A1_CT\tCTRL_HET_A1_CT\tCTRL_HOM_A1_CT");
    }
    if (a1_freq_col) {
      cswritep = strcpya_k(cswritep, "\tA1_FREQ");
    }
    if (a1_freq_cc_col) {
      cswritep = strcpya_k(cswritep, "\tA1_CASE_FREQ\tA1_CTRL_FREQ");
    }
    if (mach_r2_col) {
      cswritep = strcpya_k(cswritep, "\tMACH_R2");
    }
    if (firth_yn_col) {
      cswritep = strcpya_k(cswritep, "\tFIRTH?");
    }
    if (test_col) {
      cswritep = strcpya_k(cswritep, "\tTEST");
    }
    if (nobs_col) {
      cswritep = strcpya_k(cswritep, "\tOBS_CT");
    }
    if (orbeta_col) {
      if (report_beta_instead_of_odds_ratio) {
        cswritep = strcpya_k(cswritep, "\tBETA");
      } else {
        cswritep = strcpya_k(cswritep, "\tOR");
      }
    }
    if (se_col) {
      if (report_beta_instead_of_odds_ratio) {
        cswritep = strcpya_k(cswritep, "\tSE");
      } else {
        cswritep = strcpya_k(cswritep, "\tLOG(OR)_SE");
      }
    }
    double ci_zt = 0.0;
    if (ci_col) {
      cswritep = strcpya_k(cswritep, "\tL");
      cswritep = dtoa_g(ci_size * 100, cswritep);
      cswritep = strcpya_k(cswritep, "\tU");
      cswritep = dtoa_g(ci_size * 100, cswritep);
      ci_zt = QuantileToZscore((ci_size + 1.0) * 0.5);
    }
    if (z_col) {
      if (!constraint_ct) {
        cswritep = strcpya_k(cswritep, "\tZ_STAT");
      } else {
        // F-statistic for joint tests.
        cswritep = strcpya_k(cswritep, "\tZ_OR_F_STAT");
      }
    }
    if (p_col) {
      if (report_neglog10p) {
        cswritep = strcpya_k(cswritep, "\tNEG_LOG10_P");
      } else {
        cswritep = strcpya_k(cswritep, "\tP");
      }
    }
    if (err_col) {
      cswritep = strcpya_k(cswritep, "\tERRCODE");
    }
    AppendBinaryEoln(&cswritep);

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
    uintptr_t write_variant_uidx_base = 0;
    uintptr_t cur_bits = variant_include[0];
    uint32_t parity = 0;
    uint32_t read_block_idx = 0;
    uint32_t chr_fo_idx = UINT32_MAX;
    uint32_t chr_end = 0;
    uint32_t chr_buf_blen = 0;
    double mach_r2_mult = 1.0;

    uint32_t cur_biallelic_reported_test_ct = 0;
    uint32_t primary_reported_test_idx = include_intercept;
    uint32_t cur_constraint_ct = 0;

    const char* const* cur_test_names = nullptr;
    const double* cur_test_mults = nullptr;
    uint32_t prev_block_variant_ct = 0;
    uint32_t pct = 0;
    uint32_t next_print_variant_idx = (variant_ct + 99) / 100;
    uint32_t allele_ct = 2;
    uint32_t omitted_allele_idx = 0;
    uintptr_t valid_allele_ct = 0;
    uintptr_t maxt_allele_ct = 0;
    logprintfww5("--glm %s regression on phenotype '%s': ", is_always_firth? "Firth" : (is_sometimes_firth? "logistic-Firth hybrid" : "logistic"), cur_pheno_name);
    fputs("0%", stdout);
    fflush(stdout);
    for (uint32_t variant_idx = 0; ; ) {
      const uint32_t cur_block_variant_ct = MultireadNonempty(variant_include, &tg, raw_variant_ct, read_block_size, pgfip, &read_block_idx, &reterr);
      if (unlikely(reterr)) {
        goto GlmLogistic_ret_PGR_FAIL;
      }
      if (local_covar_ct && cur_block_variant_ct) {
        const uint32_t uidx_start = read_block_idx * read_block_size;
        const uint32_t uidx_end = MINV(raw_variant_ct, uidx_start + read_block_size);
        if (local_variant_include) {
          reterr = ReadLocalCovarBlock(common, local_sample_uidx_order, local_variant_include, uidx_start, uidx_end, cur_block_variant_ct, local_sample_ct, glm_info_ptr->local_cat_ct, local_covar_txsp, &local_line_idx, &local_xy, is_single_prec? ctx->local_covars_vcmaj_f[parity] : nullptr, is_single_prec? nullptr : ctx->local_covars_vcmaj_d[parity], local_sample_idx_order);
        } else {
          float* prev_local_covar_row_f = nullptr;
          double* prev_local_covar_row_d = nullptr;
          if (variant_idx) {
            if (is_single_prec) {
              prev_local_covar_row_f = &(ctx->local_covars_vcmaj_f[1 - parity][(read_block_size - 1) * max_sample_ct * local_covar_ct]);
            } else {
              // bugfix (3 Jan 2026): forgot this case
              prev_local_covar_row_d = &(ctx->local_covars_vcmaj_d[1 - parity][(read_block_size - 1) * max_sample_ct * local_covar_ct]);
            }
          }
          reterr = ReadRfmix2Block(common, variant_bps, local_sample_uidx_order, prev_local_covar_row_f, prev_local_covar_row_d, uidx_start, uidx_end, cur_block_variant_ct, local_sample_ct, glm_info_ptr->local_cat_ct, glm_info_ptr->local_chrom_col, glm_info_ptr->local_bp_col, glm_info_ptr->local_first_covar_col, local_covar_txsp, &local_line_iter, &local_line_idx, &local_prev_chr_code, &local_chr_code, &local_bp, &local_skip_chr, is_single_prec? ctx->local_covars_vcmaj_f[parity] : nullptr, is_single_prec? nullptr : ctx->local_covars_vcmaj_d[parity], local_sample_idx_order);
        }
        if (unlikely(reterr)) {
          goto GlmLogistic_ret_1;
        }
      }
      if (variant_idx) {
        JoinThreads(&tg);
        reterr = S_CAST(PglErr, common->err_info);
        if (unlikely(reterr)) {
          PgenErrPrintNV(reterr, common->err_info >> 32);
          goto GlmLogistic_ret_1;
        }
      }
      if (!IsLastBlock(&tg)) {
        common->cur_block_variant_ct = cur_block_variant_ct;
        const uint32_t uidx_start = read_block_idx * read_block_size;
        ComputeUidxStartPartition(variant_include, cur_block_variant_ct, calc_thread_ct, uidx_start, common->read_variant_uidx_starts);
        PgrCopyBaseAndOffset(pgfip, calc_thread_ct, common->pgr_ptrs);
        ctx->block_aux = logistic_block_aux_bufs[parity];
        common->block_beta_se = block_beta_se_bufs[parity];
        if (variant_idx + cur_block_variant_ct == variant_ct) {
          DeclareLastThreadBlock(&tg);
        }
        if (unlikely(SpawnThreads(&tg))) {
          goto GlmLogistic_ret_THREAD_CREATE_FAIL;
        }
      }
      parity = 1 - parity;
      if (variant_idx) {
        // write *previous* block results
        const double* beta_se_iter = block_beta_se_bufs[parity];
        const LogisticAuxResult* cur_block_aux = logistic_block_aux_bufs[parity];
        uintptr_t allele_bidx = 0;
        for (uint32_t variant_bidx = 0; variant_bidx != prev_block_variant_ct; ++variant_bidx) {
          const uint32_t write_variant_uidx = BitIter1(variant_include, &write_variant_uidx_base, &cur_bits);
          if (write_variant_uidx >= chr_end) {
            do {
              ++chr_fo_idx;
              chr_end = cip->chr_fo_vidx_start[chr_fo_idx + 1];
            } while (write_variant_uidx >= chr_end);
            const uint32_t chr_idx = cip->chr_file_order[chr_fo_idx];
            if ((chr_idx == x_code) && sample_ct_x) {
              cur_biallelic_reported_test_ct = biallelic_reported_test_ct_x;
              cur_constraint_ct = constraint_ct_x;
              cur_test_names = test_names_x;
              cur_test_mults = common->test_beta_mults_x;
            } else if ((chr_idx == y_code) && sample_ct_y) {
              cur_biallelic_reported_test_ct = biallelic_reported_test_ct_y;
              cur_constraint_ct = constraint_ct_y;
              cur_test_names = test_names_y;
              cur_test_mults = common->test_beta_mults_y;
            } else {
              cur_biallelic_reported_test_ct = biallelic_reported_test_ct;
              cur_constraint_ct = constraint_ct;
              cur_test_names = test_names;
              cur_test_mults = common->test_beta_mults;
            }
            mach_r2_mult = GlmMachR2Mult(cip, chr_idx, common->x_all_male);
            if (cur_constraint_ct) {
              // bugfix (17 May 2018): this was using reported_test_ct instead
              // of cur_reported_test_ct.
              primary_reported_test_idx = cur_biallelic_reported_test_ct - 1;
            }
            if (chr_col) {
              char* chr_name_end = chrtoa(cip, chr_idx, chr_buf);
              *chr_name_end = '\t';
              chr_buf_blen = 1 + S_CAST(uintptr_t, chr_name_end - chr_buf);
            }
          }
          uintptr_t allele_idx_offset_base = write_variant_uidx * 2;
          if (allele_idx_offsets) {
            allele_idx_offset_base = allele_idx_offsets[write_variant_uidx];
            allele_ct = allele_idx_offsets[write_variant_uidx + 1] - allele_idx_offsets[write_variant_uidx];
          }
          const uint32_t allele_ct_m1 = allele_ct - 1;
          const uint32_t extra_allele_ct = allele_ct - 2;
          if (omitted_alleles) {
            omitted_allele_idx = omitted_alleles[write_variant_uidx];
          }
          const char* const* cur_alleles = &(allele_storage[allele_idx_offset_base]);
          uint32_t variant_is_valid = 0;
          uint32_t variant_in_maxt = 0;
          uint32_t a1_allele_idx = 0;
          for (uint32_t nonomitted_allele_idx = 0; nonomitted_allele_idx != allele_ct_m1; ++nonomitted_allele_idx, ++a1_allele_idx) {
            if (beta_se_multiallelic_fused) {
              if (!nonomitted_allele_idx) {
                primary_reported_test_idx = include_intercept;
              } else {
                primary_reported_test_idx = cur_biallelic_reported_test_ct + nonomitted_allele_idx - 1;
              }
            }
            if (nonomitted_allele_idx == omitted_allele_idx) {
              ++a1_allele_idx;
            }
            const double primary_beta = beta_se_iter[primary_reported_test_idx * 2];
            const double primary_se = beta_se_iter[primary_reported_test_idx * 2 + 1];
            const uint32_t allele_is_valid = (primary_se != -9.0);
            variant_is_valid |= allele_is_valid;
            {
              const LogisticAuxResult* auxp = &(cur_block_aux[allele_bidx]);
              if (ln_pfilter <= 0.0) {
                if (!allele_is_valid) {
                  goto GlmLogistic_allele_iterate;
                }
                double permstat;
                double primary_ln_pval;
                if (!cur_constraint_ct) {
                  permstat = fabs(primary_beta / primary_se);
                  // could precompute a tstat threshold instead
                  primary_ln_pval = ZscoreToLnP(permstat);
                } else {
                  // cur_constraint_ct may be different on chrX/chrY than it is
                  // on autosomes, so just have permstat be -log(pval) to be
                  // safe
                  primary_ln_pval = FstatToLnP(primary_se / u31tod(cur_constraint_ct), cur_constraint_ct, auxp->sample_obs_ct);
                  permstat = -primary_ln_pval;
                }
                if (primary_ln_pval > ln_pfilter) {
                  if (orig_ln_pvals) {
                    orig_ln_pvals[valid_allele_ct] = primary_ln_pval;
                  }
                  if (orig_permstats) {
                    orig_permstats[valid_allele_ct] = permstat;
                  }
                  goto GlmLogistic_allele_iterate;
                }
              }
              uint32_t inner_reported_test_ct = cur_biallelic_reported_test_ct;
              if (extra_allele_ct) {
                if (beta_se_multiallelic_fused) {
                  // in fused case, we're only performing a single multiple
                  // regression, so list all additive results together,
                  // possibly with intercept before.
                  if (!nonomitted_allele_idx) {
                    inner_reported_test_ct = 1 + include_intercept;
                  } else if (nonomitted_allele_idx == extra_allele_ct) {
                    inner_reported_test_ct -= include_intercept;
                  } else {
                    inner_reported_test_ct = 1;
                  }
                } else if (!hide_covar) {
                  inner_reported_test_ct += extra_allele_ct;
                }
              }
              // possible todo: make number-to-string operations, strlen(),
              // etc. happen only once per variant.
              for (uint32_t allele_test_idx = 0; allele_test_idx != inner_reported_test_ct; ++allele_test_idx) {
                uint32_t test_idx = allele_test_idx;
                if (beta_se_multiallelic_fused && nonomitted_allele_idx) {
                  if (!allele_test_idx) {
                    test_idx = primary_reported_test_idx;
                  } else {
                    // bugfix (26 Jun 2019): only correct to add 1 here in
                    // include_intercept case
                    test_idx += include_intercept;
                  }
                }
                if (chr_col) {
                  cswritep = memcpya(cswritep, chr_buf, chr_buf_blen);
                }
                if (variant_bps) {
                  cswritep = u32toa_x(variant_bps[write_variant_uidx], '\t', cswritep);
                }
                cswritep = strcpya(cswritep, variant_ids[write_variant_uidx]);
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
                  for (uint32_t tmp_allele_idx = 1; tmp_allele_idx != allele_ct; ++tmp_allele_idx) {
                    if (unlikely(Cswrite(&css, &cswritep))) {
                      goto GlmLogistic_ret_WRITE_FAIL;
                    }
                    cswritep = strcpyax(cswritep, cur_alleles[tmp_allele_idx], ',');
                  }
                  --cswritep;
                }
                *cswritep++ = '\t';
                if (provref_col) {
                  *cswritep++ = (all_nonref || (nonref_flags && IsSet(nonref_flags, write_variant_uidx)))? 'Y' : 'N';
                  *cswritep++ = '\t';
                }
                const uint32_t multi_a1 = extra_allele_ct && beta_se_multiallelic_fused && (test_idx != primary_reported_test_idx);
                if (multi_a1) {
                  for (uint32_t allele_idx = 0; allele_idx != allele_ct; ++allele_idx) {
                    if (allele_idx == omitted_allele_idx) {
                      continue;
                    }
                    if (unlikely(Cswrite(&css, &cswritep))) {
                      goto GlmLogistic_ret_WRITE_FAIL;
                    }
                    cswritep = strcpyax(cswritep, cur_alleles[allele_idx], ',');
                  }
                  --cswritep;
                } else {
                  // The overflow buffer has room for two alleles beyond the
                  // ID; REF and ALT1 may already be pending.
                  if (unlikely(Cswrite(&css, &cswritep))) {
                    goto GlmLogistic_ret_WRITE_FAIL;
                  }
                  cswritep = strcpya(cswritep, cur_alleles[a1_allele_idx]);
                }
                if (omitted_col) {
                  *cswritep++ = '\t';
                  cswritep = strcpya(cswritep, cur_alleles[omitted_allele_idx]);
                }
                if (a1_ct_col) {
                  *cswritep++ = '\t';
                  if (!multi_a1) {
                    cswritep = dtoa_g(auxp->a1_dosage, cswritep);
                  } else {
                    cswritep = strcpya_k(cswritep, "NA");
                  }
                }
                if (tot_allele_col) {
                  *cswritep++ = '\t';
                  cswritep = u32toa(auxp->allele_obs_ct, cswritep);
                }
                if (a1_ct_cc_col) {
                  *cswritep++ = '\t';
                  if (!multi_a1) {
                    cswritep = dtoa_g(auxp->a1_case_dosage, cswritep);
                    *cswritep++ = '\t';
                    cswritep = dtoa_g(auxp->a1_dosage - auxp->a1_case_dosage, cswritep);
                  } else {
                    cswritep = strcpya_k(cswritep, "NA\tNA");
                  }
                }
                if (tot_allele_cc_col) {
                  *cswritep++ = '\t';
                  cswritep = u32toa_x(auxp->case_allele_obs_ct, '\t', cswritep);
                  cswritep = u32toa(auxp->allele_obs_ct - auxp->case_allele_obs_ct, cswritep);
                }
                if (gcount_cc_col) {
                  if (!multi_a1) {
                    STD_ARRAY_KREF(uint32_t, 6) cur_geno_hardcall_cts = auxp->geno_hardcall_cts;
                    for (uint32_t uii = 0; uii != 6; ++uii) {
                      *cswritep++ = '\t';
                      cswritep = u32toa(cur_geno_hardcall_cts[uii], cswritep);
                    }
                  } else {
                    cswritep = strcpya_k(cswritep, "\tNA\tNA\tNA\tNA\tNA\tNA");
                  }
                }
                if (a1_freq_col) {
                  *cswritep++ = '\t';
                  if (!multi_a1) {
                    cswritep = dtoa_g(auxp->a1_dosage / S_CAST(double, auxp->allele_obs_ct), cswritep);
                  } else {
                    cswritep = strcpya_k(cswritep, "NA");
                  }
                }
                if (a1_freq_cc_col) {
                  *cswritep++ = '\t';
                  if (!multi_a1) {
                    cswritep = dtoa_g(auxp->a1_case_dosage / S_CAST(double, auxp->case_allele_obs_ct), cswritep);
                    *cswritep++ = '\t';
                    cswritep = dtoa_g((auxp->a1_dosage - auxp->a1_case_dosage) / S_CAST(double, auxp->allele_obs_ct - auxp->case_allele_obs_ct), cswritep);
                  } else {
                    cswritep = strcpya_k(cswritep, "NA\tNA");
                  }
                }
                if (mach_r2_col) {
                  *cswritep++ = '\t';
                  if (mach_r2_mult != 0.0) {
                    cswritep = dtoa_g(auxp->mach_r2 * mach_r2_mult, cswritep);
                  } else {
                    cswritep = strcpya_k(cswritep, "NA");
                  }
                }
                if (firth_yn_col) {
                  *cswritep++ = '\t';
                  // 'Y' - 'N' = 11
                  *cswritep++ = 'N' + 11 * auxp->firth_fallback;
                }
                if (test_col) {
                  *cswritep++ = '\t';
                  if (test_idx < cur_biallelic_reported_test_ct) {
                    cswritep = strcpya(cswritep, cur_test_names[test_idx]);
                  } else {
                    // always use basic dosage for untested alleles
                    cswritep = strcpya_k(cswritep, "ADD");
                    if (!beta_se_multiallelic_fused) {
                      // extra alt allele covariate.
                      uint32_t test_xallele_idx = test_idx - cur_biallelic_reported_test_ct;
                      // now we have the 0-based relative position in a list
                      // with the omitted_allele_idx and a1_allele_idx removed.
                      // correct this to the absolute index.  (there may be a
                      // cleaner way to do this with nonomitted_allele_idx?)
                      if (omitted_allele_idx < a1_allele_idx) {
                        test_xallele_idx = test_xallele_idx + (test_xallele_idx >= omitted_allele_idx);
                      }
                      test_xallele_idx = test_xallele_idx + (test_xallele_idx >= a1_allele_idx);
                      if (a1_allele_idx < omitted_allele_idx) {
                        test_xallele_idx = test_xallele_idx + (test_xallele_idx >= omitted_allele_idx);
                      }
                      if (!test_xallele_idx) {
                        cswritep = strcpya_k(cswritep, "_REF");
                      } else {
                        cswritep = strcpya_k(cswritep, "_ALT");
                        cswritep = u32toa(test_xallele_idx, cswritep);
                      }
                    }
                  }
                }
                if (nobs_col) {
                  *cswritep++ = '\t';
                  cswritep = u32toa(auxp->sample_obs_ct, cswritep);
                }
                double ln_pval = kLnPvalError;
                double permstat = 0.0;
                uint32_t test_is_valid;
                if ((!cur_constraint_ct) || (test_idx != primary_reported_test_idx)) {
                  double beta = beta_se_iter[2 * test_idx];
                  double se = beta_se_iter[2 * test_idx + 1];
                  test_is_valid = (se != -9.0);
                  double zscore = 0.0;
                  if (test_is_valid) {
                    zscore = beta / se;
                    permstat = fabs(zscore);
                    ln_pval = ZscoreToLnP(zscore);
                  }
                  if (cur_test_mults && test_is_valid && (test_idx < cur_biallelic_reported_test_ct)) {
                    // translate back to original covariate units
                    const double cur_mult = cur_test_mults[test_idx];
                    beta *= cur_mult;
                    se *= cur_mult;
                  }
                  if (orbeta_col) {
                    *cswritep++ = '\t';
                    if (test_is_valid) {
                      if (report_beta_instead_of_odds_ratio) {
                        cswritep = dtoa_g(beta, cswritep);
                      } else {
                        cswritep = lntoa_g(beta, cswritep);
                      }
                    } else {
                      cswritep = strcpya_k(cswritep, "NA");
                    }
                  }
                  if (se_col) {
                    *cswritep++ = '\t';
                    if (test_is_valid) {
                      cswritep = dtoa_g(se, cswritep);
                    } else {
                      cswritep = strcpya_k(cswritep, "NA");
                    }
                  }
                  if (ci_col) {
                    *cswritep++ = '\t';
                    if (test_is_valid) {
                      const double ci_radius = ci_zt * se;
                      if (report_beta_instead_of_odds_ratio) {
                        cswritep = dtoa_g(beta - ci_radius, cswritep);
                        *cswritep++ = '\t';
                        cswritep = dtoa_g(beta + ci_radius, cswritep);
                      } else {
                        cswritep = lntoa_g(beta - ci_radius, cswritep);
                        *cswritep++ = '\t';
                        cswritep = lntoa_g(beta + ci_radius, cswritep);
                      }
                    } else {
                      cswritep = strcpya_k(cswritep, "NA\tNA");
                    }
                  }
                  if (z_col) {
                    *cswritep++ = '\t';
                    if (test_is_valid) {
                      cswritep = dtoa_g(zscore, cswritep);
                    } else {
                      cswritep = strcpya_k(cswritep, "NA");
                    }
                  }
                } else {
                  // joint test: use F-test instead of Wald test
                  test_is_valid = allele_is_valid;
                  if (orbeta_col) {
                    cswritep = strcpya_k(cswritep, "\tNA");
                  }
                  if (se_col) {
                    cswritep = strcpya_k(cswritep, "\tNA");
                  }
                  if (ci_col) {
                    cswritep = strcpya_k(cswritep, "\tNA\tNA");
                  }
                  if (z_col) {
                    *cswritep++ = '\t';
                    if (test_is_valid) {
                      cswritep = dtoa_g(primary_se / u31tod(cur_constraint_ct), cswritep);
                    } else {
                      cswritep = strcpya_k(cswritep, "NA");
                    }
                  }
                  // could avoid recomputing
                  if (test_is_valid) {
                    ln_pval = FstatToLnP(primary_se / u31tod(cur_constraint_ct), cur_constraint_ct, auxp->sample_obs_ct);
                    permstat = -ln_pval;
                  }
                }
                if (p_col) {
                  *cswritep++ = '\t';
                  if (test_is_valid) {
                    if (report_neglog10p) {
                      double reported_val = (-kRecipLn10) * ln_pval;
                      cswritep = dtoa_g(reported_val, cswritep);
                    } else {
                      double reported_ln = MAXV(ln_pval, output_min_ln);
                      cswritep = lntoa_g(reported_ln, cswritep);
                    }
                  } else {
                    cswritep = strcpya_k(cswritep, "NA");
                  }
                }
                if (err_col) {
                  *cswritep++ = '\t';
                  if (test_is_valid) {
                    if (!auxp->is_unfinished) {
                      *cswritep++ = '.';
                    } else {
                      cswritep = strcpya_k(cswritep, "UNFINISHED");
                    }
                  } else {
                    uint64_t glm_errcode;
                    memcpy(&glm_errcode, &(beta_se_iter[2 * test_idx]), 8);
                    cswritep = AppendGlmErrstr(glm_errcode, cswritep);
                  }
                }
                AppendBinaryEoln(&cswritep);
                if (unlikely(Cswrite(&css, &cswritep))) {
                  goto GlmLogistic_ret_WRITE_FAIL;
                }
                if ((test_idx == primary_reported_test_idx) && allele_is_valid) {
                  if (orig_ln_pvals) {
                    orig_ln_pvals[valid_allele_ct] = ln_pval;
                  }
                  if (orig_permstats) {
                    orig_permstats[valid_allele_ct] = permstat;
                  }
                }
              }
            }
          GlmLogistic_allele_iterate:
            ++allele_bidx;
            valid_allele_ct += allele_is_valid;
            if (valid_alleles && allele_is_valid) {
              SetBit(allele_idx_offset_base + a1_allele_idx, valid_alleles);
            }
            if (maxt_alleles) {
              // max(T) also permutes alleles whose regression failed in a way
              // that may not recur under other phenotype labelings: their
              // permutations belong in every replicate's maximum, even though
              // their own EMP1/EMP2 are undefined.
              uint32_t allele_in_maxt = allele_is_valid;
              if (!allele_is_valid) {
                uint64_t glm_errcode;
                memcpy(&glm_errcode, &primary_beta, 8);
                allele_in_maxt = GlmErrIsLabelDependent(glm_errcode);
              }
              if (allele_in_maxt) {
                SetBit(allele_idx_offset_base + a1_allele_idx, maxt_alleles);
                ++maxt_allele_ct;
                variant_in_maxt = 1;
              }
            }
            if (!beta_se_multiallelic_fused) {
              beta_se_iter = &(beta_se_iter[2 * max_reported_test_ct]);
            }
          }
          if (beta_se_multiallelic_fused) {
            beta_se_iter = &(beta_se_iter[2 * max_reported_test_ct]);
          }
          if ((!variant_is_valid) && valid_alleles) {
            ClearBit(write_variant_uidx, valid_variants);
          }
          if ((!variant_in_maxt) && maxt_alleles) {
            ClearBit(write_variant_uidx, maxt_variants);
          }
        }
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
      ++read_block_idx;
      prev_block_variant_ct = cur_block_variant_ct;
      variant_idx += cur_block_variant_ct;
      // crucially, this is independent of the PgenReader block_base
      // pointers
      pgfip->block_base = main_loadbufs[parity];
    }
    if (unlikely(CswriteCloseNull(&css, cswritep))) {
      goto GlmLogistic_ret_WRITE_FAIL;
    }
    if (pct > 10) {
      putc_unlocked('\b', stdout);
    }
    fputs("\b\b", stdout);
    logputs("done.\n");
    logprintf("Results written to %s .\n", outname);
    *valid_allele_ct_ptr = valid_allele_ct;
    if (maxt_allele_ct_ptr) {
      *maxt_allele_ct_ptr = maxt_allele_ct;
    }
  }
  while (0) {
  GlmLogistic_ret_NOMEM:
    reterr = kPglRetNomem;
    break;
  GlmLogistic_ret_TSTREAM_FAIL:
    TextStreamErrPrint("--glm local-covar= file", local_covar_txsp);
    break;
  GlmLogistic_ret_PGR_FAIL:
    PgenErrPrintN(reterr);
    break;
  GlmLogistic_ret_WRITE_FAIL:
    reterr = kPglRetWriteFail;
    break;
  GlmLogistic_ret_INCONSISTENT_INPUT:
    reterr = kPglRetInconsistentInput;
    break;
  GlmLogistic_ret_THREAD_CREATE_FAIL:
    reterr = kPglRetThreadCreateFail;
    break;
  }
 GlmLogistic_ret_1:
  CleanupThreads(&tg);
  CswriteCloseCond(&css, cswritep);
  BigstackReset(bigstack_mark);
  pgfip->block_base = nullptr;
  return reterr;
}

PglErr GlmFirthPerm(const char* cur_pheno_name, const uintptr_t* orig_pheno_cc, const uint32_t* variant_bps, const char* const* variant_ids, const uintptr_t* valid_alleles, const uintptr_t* maxt_alleles, const char* const* allele_storage, const GlmInfo* glm_info_ptr, const PermConfig* perm_config_ptr, const uint32_t* local_sample_uidx_order, const uintptr_t* local_variant_include, const double* orig_logistic_permstats, const PhenoCol* permute_within_phenocol, const uintptr_t* sex_male, uint32_t raw_sample_ct, uint32_t raw_variant_ct, uint32_t orig_variant_ct, uintptr_t orig_allele_ct, uintptr_t valid_allele_ct, uintptr_t maxt_allele_ct, uint32_t max_chr_blen, double ln_pfilter, uint32_t max_thread_ct, uintptr_t pgr_alloc_cacheline_ct, uintptr_t overflow_buf_size, uint32_t local_sample_ct, PgenFileInfo* pgfip, GlmLogisticCtx* ctx, sfmt_t* sfmtp, TextStream* local_covar_txsp, uintptr_t* remaining_variants, char* outname, char* outname_end) {
  unsigned char* bigstack_mark = g_bigstack_base;
  char* cswritep = nullptr;
  char* mperm_all_cswritep = nullptr;
  FILE* mperm_best_file = nullptr;
  PglErr reterr = kPglRetSuccess;
  CompressStreamState css;
  CompressStreamState mperm_all_css;
  ThreadGroup tg;
  PreinitCstream(&css);
  PreinitCstream(&mperm_all_css);
  PreinitThreads(&tg);
  {
    GlmCtx* common = ctx->common;
    // gcountcc isn't reported by permutation tests, and the workspace size
    // computed below assumes it's off.
    ctx->gcount_case_interleaved_vec = nullptr;
    ctx->gcount_case_interleaved_vec_x = nullptr;
    ctx->gcount_case_interleaved_vec_y = nullptr;
    const uintptr_t* orig_variant_include = common->variant_include;
    const ChrInfo* cip = common->cip;
    const uintptr_t* allele_idx_offsets = common->allele_idx_offsets;
    const AlleleCode* omitted_alleles = common->omitted_alleles;

    const uint32_t raw_sample_ctl = BitCtToWordCt(raw_sample_ct);
    const uint32_t sample_ct = common->sample_ct;
    const uint32_t sample_ct_x = common->sample_ct_x;
    const uint32_t sample_ct_y = common->sample_ct_y;
    const uint32_t covar_ct = common->covar_ct;
    const uintptr_t local_covar_ct = common->local_covar_ct;
    const uint32_t covar_ct_x = common->covar_ct_x;
    const uint32_t covar_ct_y = common->covar_ct_y;

    uintptr_t max_sample_ct = MAXV(sample_ct, sample_ct_x);
    if (max_sample_ct < sample_ct_y) {
      max_sample_ct = sample_ct_y;
    }
    uint32_t max_covar_ct = MAXV(covar_ct, covar_ct_x);
    if (max_covar_ct < covar_ct_y) {
      max_covar_ct = covar_ct_y;
    }
    uint32_t* local_sample_idx_order = nullptr;
    uint32_t local_line_idx = 0;
    uint32_t local_xy = 0;  // 1 = chrX, 2 = chrY

    const char* local_line_iter = nullptr;
    uint32_t local_prev_chr_code = UINT32_MAX;
    uint32_t local_chr_code = UINT32_MAX;
    uint32_t local_bp = UINT32_MAX;
    uint32_t local_skip_chr = 1;
    if (local_covar_ct) {
      reterr = TextRewind(local_covar_txsp);
      if (unlikely(reterr)) {
        goto GlmFirthPerm_ret_TSTREAM_FAIL;
      }
      local_line_idx = glm_info_ptr->local_header_line_ct;
      reterr = TextSkip(local_line_idx, local_covar_txsp);
      if (unlikely(reterr)) {
        goto GlmFirthPerm_ret_TSTREAM_FAIL;
      }
      if (unlikely(bigstack_alloc_u32(local_sample_ct, &local_sample_idx_order))) {
        goto GlmFirthPerm_ret_NOMEM;
      }
      for (uint32_t uii = 0; uii != local_sample_ct; ++uii) {
        const uint32_t cur_uidx = local_sample_uidx_order[uii];
        uint32_t cur_idx = UINT32_MAX;
        if ((cur_uidx != UINT32_MAX) && IsSet(common->sample_include, cur_uidx)) {
          cur_idx = RawToSubsettedPos(common->sample_include, common->sample_include_cumulative_popcounts, cur_uidx);
        }
        local_sample_idx_order[uii] = cur_idx;
      }
    }

    const uintptr_t* sample_include = common->sample_include;
    const uintptr_t* sample_include_union = sample_include;
    uint32_t sample_union_ct = sample_ct;
    if (sample_ct_x || sample_ct_y) {
      // sample_ct_x == 0 means chrX uses the main sample set, and
      // sample_include_x is null then; likewise for chrY.
      const uint32_t x_samples_are_different = sample_ct_x && ((sample_ct_x != sample_ct) || (!wordsequal(sample_include, common->sample_include_x, raw_sample_ctl)));
      const uint32_t y_samples_are_different = sample_ct_y && ((sample_ct_y != sample_ct) || (!wordsequal(sample_include, common->sample_include_y, raw_sample_ctl)));
      if (x_samples_are_different || y_samples_are_different) {
        uintptr_t* sample_include_union_tmp;
        if (unlikely(bigstack_alloc_w(raw_sample_ctl, &sample_include_union_tmp))) {
          goto GlmFirthPerm_ret_NOMEM;
        }
        memcpy(sample_include_union_tmp, sample_include, raw_sample_ctl * sizeof(intptr_t));
        if (x_samples_are_different) {
          BitvecOr(common->sample_include_x, raw_sample_ctl, sample_include_union_tmp);
        }
        if (y_samples_are_different) {
          BitvecOr(common->sample_include_y, raw_sample_ctl, sample_include_union_tmp);
        }
        sample_include_union = sample_include_union_tmp;
        sample_union_ct = PopcountWords(sample_include_union, raw_sample_ctl);
      }
    }

    const uint32_t raw_variant_ctl = BitCtToWordCt(raw_variant_ct);
    uint32_t remaining_variant_ct = PopcountWords(remaining_variants, raw_variant_ctl);
    FillSubsetChrFoVidxStart(remaining_variants, cip, common->subset_chr_fo_vidx_start);
    common->variant_include = remaining_variants;

    const uintptr_t raw_allele_ct = allele_idx_offsets? allele_idx_offsets[raw_variant_ct] : (2 * raw_variant_ct);
    const uintptr_t raw_allele_ctl = BitCtToWordCt(raw_allele_ct);
    // There are RawToSubsettedPosW(valid_alleles,
    // valid_alleles_cumulative_popcounts_w, x) calls with x = raw_allele_ct.
    // In this case, we may need one more entry.
    uintptr_t* valid_alleles_cumulative_popcounts_w;
    if (unlikely(bigstack_alloc_w(1 + (raw_allele_ct / kBitsPerWord), &valid_alleles_cumulative_popcounts_w))) {
      goto GlmFirthPerm_ret_NOMEM;
    }
    FillCumulativePopcountsW(valid_alleles, raw_allele_ctl, valid_alleles_cumulative_popcounts_w);
    if ((raw_allele_ct % kBitsPerWord) == 0) {
      valid_alleles_cumulative_popcounts_w[raw_allele_ctl] = valid_allele_ct;
    }
    // Under max(T), maxt_alleles is a superset of valid_alleles (it also has
    // alleles whose observed regression failed in a label-dependent way; see
    // GlmErrIsLabelDependent()); their permutation statistics count toward
    // max(T), but their own EMP1/EMP2 stay NA.  Otherwise it's valid_alleles.
    // .mperm.dump.all columns are indexed by maxt_alleles position.
    const uintptr_t* maxt_alleles_cumulative_popcounts_w = valid_alleles_cumulative_popcounts_w;
    if (maxt_alleles != valid_alleles) {
      uintptr_t* maxt_cumulative_popcounts_tmp;
      if (unlikely(bigstack_alloc_w(1 + (raw_allele_ct / kBitsPerWord), &maxt_cumulative_popcounts_tmp))) {
        goto GlmFirthPerm_ret_NOMEM;
      }
      FillCumulativePopcountsW(maxt_alleles, raw_allele_ctl, maxt_cumulative_popcounts_tmp);
      if ((raw_allele_ct % kBitsPerWord) == 0) {
        maxt_cumulative_popcounts_tmp[raw_allele_ctl] = maxt_allele_ct;
      }
      maxt_alleles_cumulative_popcounts_w = maxt_cumulative_popcounts_tmp;
    }

    // common->glm_flags has been updated with hide-covar and ~intercept;
    // this is *not* true for glm_info_ptr->flags.
    const GlmFlags glm_flags = common->glm_flags;
    const uint32_t domdev_third = (glm_flags & (kfGlmGenotypic | kfGlmHethom))? 1 : 0;
    const uint32_t domdev_third_p1 = domdev_third + 1;
    const uint32_t add_interactions = (glm_flags / kfGlmInteraction) & 1;

    const uint32_t constraint_ct = common->constraint_ct;
    const uint32_t constraint_ct_x = common->constraint_ct_x;
    const uint32_t constraint_ct_y = common->constraint_ct_y;

    const uint32_t max_extra_allele_ct = common->max_extra_allele_ct;
    uint32_t biallelic_predictor_ct = 2 + domdev_third + covar_ct * (1 + add_interactions * domdev_third_p1);
    // Same formula as for the rest of the genome.  (domdev_third can currently
    // only be set here when chrX/chrY are skipped or analyzed with the main
    // sample set, so the extra terms are a safeguard.)
    uint32_t biallelic_predictor_ct_x = 2 + domdev_third + covar_ct_x * (1 + add_interactions * domdev_third_p1);
    uint32_t biallelic_predictor_ct_y = 2 + domdev_third + covar_ct_y * (1 + add_interactions * domdev_third_p1);
    const uintptr_t* parameter_subset = common->parameter_subset;
    const uintptr_t* parameter_subset_x = common->parameter_subset_x;
    const uintptr_t* parameter_subset_y = common->parameter_subset_y;
    if (parameter_subset) {
      biallelic_predictor_ct = PopcountWords(parameter_subset, BitCtToWordCt(biallelic_predictor_ct));
      if (sample_ct_x) {
        biallelic_predictor_ct_x = PopcountWords(parameter_subset_x, BitCtToWordCt(biallelic_predictor_ct_x));
      } else {
        biallelic_predictor_ct_x = 0;
      }
      if (sample_ct_y) {
        biallelic_predictor_ct_y = PopcountWords(parameter_subset_y, BitCtToWordCt(biallelic_predictor_ct_y));
      } else {
        biallelic_predictor_ct_y = 0;
      }
    }
    uint32_t biallelic_reported_test_ct = GetBiallelicReportedTestCt(parameter_subset, glm_flags, covar_ct, common->tests_flag);
    uintptr_t max_reported_test_ct = biallelic_reported_test_ct;
    uint32_t biallelic_reported_test_ct_x = 0;
    if (sample_ct_x) {
      biallelic_reported_test_ct_x = GetBiallelicReportedTestCt(parameter_subset_x, glm_flags, covar_ct_x, common->tests_flag);
      if (biallelic_reported_test_ct_x > max_reported_test_ct) {
        max_reported_test_ct = biallelic_reported_test_ct_x;
      }
    }
    uint32_t biallelic_reported_test_ct_y = 0;
    if (sample_ct_y) {
      biallelic_reported_test_ct_y = GetBiallelicReportedTestCt(parameter_subset_y, glm_flags, covar_ct_y, common->tests_flag);
      if (biallelic_reported_test_ct_y > max_reported_test_ct) {
        max_reported_test_ct = biallelic_reported_test_ct_y;
      }
    }
    // hide_covar always 1, include_intercept always 0
    const uint32_t main_mutated = ((glm_flags & (kfGlmDominant | kfGlmRecessive | kfGlmHetonly | kfGlmHethom)) != kfGlm0);
    const uint32_t beta_se_multiallelic_fused = (!domdev_third) && (!main_mutated) && (!common->tests_flag) && (!add_interactions);
    if (beta_se_multiallelic_fused) {
      max_reported_test_ct += max_extra_allele_ct;
    }
    common->max_reported_test_ct = max_reported_test_ct;

    uint32_t x_code = UINT32_MAXM1;
    uint32_t x_start = 0;
    uint32_t x_end = 0;
    if (sample_ct_x) {
      GetXymtCodeStartAndEndUnsafe(cip, kChrOffsetX, &x_code, &x_start, &x_end);
    }
    uint32_t y_code = UINT32_MAXM1;
    uint32_t y_start = 0;
    uint32_t y_end = 0;
    if (sample_ct_y) {
      GetXymtCodeStartAndEndUnsafe(cip, kChrOffsetY, &y_code, &y_start, &y_end);
    }
    const PermFlags perm_flags = perm_config_ptr->flags;
    const uint32_t chr_col = perm_flags & kfPermColChrom;

    // includes trailing tab
    char* chr_buf = nullptr;
    if (chr_col) {
      if (unlikely(bigstack_alloc_c(max_chr_blen, &chr_buf))) {
        goto GlmFirthPerm_ret_NOMEM;
      }
    }

    uint32_t calc_thread_ct = (max_thread_ct > 8)? (max_thread_ct - 1) : max_thread_ct;
    if (calc_thread_ct > remaining_variant_ct) {
      calc_thread_ct = remaining_variant_ct;
    }

    uint32_t* perm_idx_to_orig_uidx;
    uint32_t* cat_cumulative_sizes;
    uint32_t* cat_case_cts;
    uint32_t cat_ct;
    if (unlikely(PermuteWithinInit(sample_include_union, permute_within_phenocol, orig_pheno_cc, raw_sample_ctl, sample_union_ct, &cat_ct, &perm_idx_to_orig_uidx, &cat_cumulative_sizes, &cat_case_cts))) {
      goto GlmFirthPerm_ret_NOMEM;
    }
    if (PermMixesSexesOnXy(cip, remaining_variants, sex_male, perm_idx_to_orig_uidx, cat_cumulative_sizes, cat_ct)) {
      // Label swaps between the sexes aren't exchangeable on chrX/chrY when
      // the phenotype is associated with sex.
      if (unlikely(PermuteWithinSplitBySex(sex_male, orig_pheno_cc, perm_idx_to_orig_uidx, &cat_ct, &cat_cumulative_sizes, &cat_case_cts))) {
        goto GlmFirthPerm_ret_NOMEM;
      }
      logprintfww("--glm: Permutations for phenotype '%s' are stratified by sex, since chrX/chrY variants are present.\n", cur_pheno_name);
    }

    uint32_t* valid_allele_emp1_ctx2s;  // x2 since tie treated as 0.5
    uintptr_t* pheno_cc_tmp;
    if (unlikely(bigstack_calloc_u32(valid_allele_ct, &valid_allele_emp1_ctx2s) ||
                 bigstack_alloc_w(raw_sample_ctl, &pheno_cc_tmp))) {
      goto GlmFirthPerm_ret_NOMEM;
    }

    const GlmPermFlags glm_perm_flags = glm_info_ptr->perm_flags;
    const uint32_t perm_adapt = (glm_perm_flags / kfGlmPermAdaptive) & 1;
    const uint32_t perms_total = perm_adapt? perm_config_ptr->aperm_max : glm_info_ptr->mperm_ct;
    const uint32_t mperm_save_best = (!perm_adapt) && (perm_flags & kfPermMpermSaveBest);
    const uint32_t mperm_save_all = (!perm_adapt) && (perm_flags & kfPermMpermSaveAll);
    uint32_t* valid_allele_emp1_denoms = nullptr;  // 0 iff incomplete
    double* mperm_best_stats = nullptr;
    double* mperm_all_stats = nullptr;
    if (perm_adapt) {
      if (unlikely(bigstack_calloc_u32(valid_allele_ct, &valid_allele_emp1_denoms))) {
        goto GlmFirthPerm_ret_NOMEM;
      }
    } else {
      if (unlikely(bigstack_calloc_d(perms_total, &mperm_best_stats))) {
        goto GlmFirthPerm_ret_NOMEM;
      }
      if (mperm_save_all) {
        if (unlikely(bigstack_alloc_d(maxt_allele_ct, &mperm_all_stats))) {
          goto GlmFirthPerm_ret_NOMEM;
        }
      }
    }

    if (unlikely(GlmLogisticStartInit(1, ctx))) {
      goto GlmFirthPerm_ret_NOMEM;
    }

    // Firth regression is slow enough that we may as well just process only
    // one permutation at a time
    const uint32_t is_firth_residualize = !!(glm_flags & (kfGlmFirthResidualize | kfGlmCcResidualize));
    const uint32_t is_single_prec = (glm_flags / kfGlmSinglePrecCc) & 1;
    const uint32_t main_omitted = parameter_subset && (!IsSet(parameter_subset, 1));
    const uint32_t xmain_ct = main_mutated + main_omitted;
    // GlmLogistic() may have set this, but no categorical-covariate scratch is
    // budgeted here.
    ctx->cat_enabled = 0;
    uintptr_t workspace_alloc;
    if (is_single_prec) {
      workspace_alloc = GetLogisticWorkspaceSizeF(sample_ct, biallelic_predictor_ct, domdev_third_p1, max_extra_allele_ct, constraint_ct, xmain_ct, 0, 1, is_firth_residualize);
      if (sample_ct_x) {
        const uintptr_t workspace_alloc_x = GetLogisticWorkspaceSizeF(sample_ct_x, biallelic_predictor_ct_x, domdev_third_p1, max_extra_allele_ct, constraint_ct_x, xmain_ct, 0, 1, is_firth_residualize);
        if (workspace_alloc_x > workspace_alloc) {
          workspace_alloc = workspace_alloc_x;
        }
      }
      if (sample_ct_y) {
        const uintptr_t workspace_alloc_y = GetLogisticWorkspaceSizeF(sample_ct_y, biallelic_predictor_ct_y, domdev_third_p1, max_extra_allele_ct, constraint_ct_y, xmain_ct, 0, 1, is_firth_residualize);
        if (workspace_alloc_y > workspace_alloc) {
          workspace_alloc = workspace_alloc_y;
        }
      }
    } else {
      workspace_alloc = GetLogisticWorkspaceSizeD(sample_ct, biallelic_predictor_ct, domdev_third_p1, max_extra_allele_ct, constraint_ct, xmain_ct, 0, 1, is_firth_residualize);
      if (sample_ct_x) {
        const uintptr_t workspace_alloc_x = GetLogisticWorkspaceSizeD(sample_ct_x, biallelic_predictor_ct_x, domdev_third_p1, max_extra_allele_ct, constraint_ct_x, xmain_ct, 0, 1, is_firth_residualize);
        if (workspace_alloc_x > workspace_alloc) {
          workspace_alloc = workspace_alloc_x;
        }
      }
      if (sample_ct_y) {
        const uintptr_t workspace_alloc_y = GetLogisticWorkspaceSizeD(sample_ct_y, biallelic_predictor_ct_y, domdev_third_p1, max_extra_allele_ct, constraint_ct_y, xmain_ct, 0, 1, is_firth_residualize);
        if (workspace_alloc_y > workspace_alloc) {
          workspace_alloc = workspace_alloc_y;
        }
      }
    }
    // +1 is for top-level common->workspace_bufs
    const uint32_t dosage_is_present = pgfip->gflags & kfPgenGlobalDosagePresent;
    GlmReserveMultidosageWorkspace(max_sample_ct, common, &workspace_alloc);
    uintptr_t thread_xalloc_cacheline_ct = (workspace_alloc / kCacheline) + 1;

    uintptr_t per_variant_xalloc_byte_ct = max_sample_ct * local_covar_ct * (2 - is_single_prec) * sizeof(float);
    uintptr_t per_alt_allele_xalloc_byte_ct = sizeof(LogisticAuxResult);
    if (beta_se_multiallelic_fused) {
      per_variant_xalloc_byte_ct += 2 * max_reported_test_ct * sizeof(double);
    } else {
      per_alt_allele_xalloc_byte_ct += 2 * max_reported_test_ct * sizeof(double);
    }
    common->thread_mhc = nullptr;
    common->dosage_presents = nullptr;
    common->dosage_mains = nullptr;
    const uint32_t output_zst = (perm_flags / kfPermZs) & 1;
    const uint32_t ref_col = perm_flags & kfPermColRef;
    const uintptr_t* nonref_flags = pgfip->nonref_flags;
    const uint32_t all_nonref = (pgfip->gflags & kfPgenGlobalAllNonref) && (!nonref_flags);
    const uint32_t provref_col = ref_col && ProvrefCol(orig_variant_include, nonref_flags, perm_flags / kfPermColMaybeprovref, raw_variant_ct, all_nonref);

    char* outname_end2 = outname_end;
    reterr = InitPermReportWriter(perm_flags, perm_adapt, provref_col, overflow_buf_size, outname, &outname_end2, &css, &cswritep);
    if (unlikely(reterr)) {
      goto GlmFirthPerm_ret_1;
    }

    {
      char* write_iter = strcpya_k(g_logbuf, "Starting ");
      if (perm_adapt) {
        write_iter = strcpya_k(write_iter, "adaptive");
      } else {
        write_iter = strcpya_k(write_iter, "max(T)");
      }
      write_iter = strcpya_k(write_iter, " permutation for phenotype '");
      write_iter = strcpya(write_iter, cur_pheno_name);
      write_iter = strcpya_k(write_iter, "' (");
      write_iter = wtoa(orig_allele_ct, write_iter);
      write_iter = strcpya_k(write_iter, " allele test");
      if (orig_allele_ct != 1) {
        *write_iter++ = 's';
      }
      write_iter = strcpya_k(write_iter, ", ");
      if (orig_allele_ct == valid_allele_ct) {
        write_iter = strcpya_k(write_iter, "all");
      } else {
        write_iter = wtoa(valid_allele_ct, write_iter);
      }
      strcpy_k(write_iter, " valid).\n");
      WordWrapB(0);
      logputsb();
    }
    if (mperm_save_best) {
      strcpy_k(outname_end2, ".dump.best");
      logprintfww("Dumping best permutation %s to %s .\n", constraint_ct? "absolute-log-pvals" : "absolute Z-scores", outname);
      if (unlikely(fopen_checked(outname, FOPEN_WB, &mperm_best_file))) {
        goto GlmFirthPerm_ret_OPEN_FAIL;
      }
      // no header line
      const double best_orig_permstat = MaxElementD(orig_logistic_permstats, valid_allele_ct);
      char* write_iter = strcpya_k(g_textbuf, "0\t");
      write_iter = dtoa_g(best_orig_permstat, write_iter);
      AppendBinaryEoln(&write_iter);
      if (fwrite_checked(g_textbuf, write_iter - g_textbuf, mperm_best_file)) {
        goto GlmFirthPerm_ret_WRITE_FAIL;
      }
    }

    uint32_t omitted_allele_idx = 0;
    uint32_t allele_ct = 2;
    if (mperm_save_all) {
      if ((maxt_allele_ct + 1) * kMaxDoubleGSlen > kMaxLongLine) {
        logerrputs("Error: Too many valid alleles for --mperm-save-all.\n");
        reterr = kPglRetNotYetSupported;
        goto GlmFirthPerm_ret_1;
      }
      if (output_zst) {
        strcpy_k(outname_end2, ".dump.all.zst");
      } else {
        strcpy_k(outname_end2, ".dump.all");
      }
      logprintfww("Dumping all permutation %s to %s .\n", constraint_ct? "absolute-log-pvals" : "absolute Z-scores", outname);
      reterr = InitCstreamAlloc(outname, 0, output_zst, 1, kCompressStreamBlock + kMaxMediumLine, &mperm_all_css, &mperm_all_cswritep);
      if (unlikely(reterr)) {
        goto GlmFirthPerm_ret_1;
      }
      // no header line
      *mperm_all_cswritep++ = '0';
      uintptr_t valid_allele_idx = 0;
      uintptr_t variant_uidx_base = 0;
      uintptr_t cur_bits = orig_variant_include[0];
      for (uint32_t variant_idx = 0; variant_idx != orig_variant_ct; ++variant_idx) {
        const uint32_t variant_uidx = BitIter1(orig_variant_include, &variant_uidx_base, &cur_bits);
        uintptr_t allele_idx_offset_base = variant_uidx * 2;
        if (allele_idx_offsets) {
          allele_idx_offset_base = allele_idx_offsets[variant_uidx];
          allele_ct = allele_idx_offsets[variant_uidx + 1] - allele_idx_offset_base;
        }
        if (omitted_alleles) {
          omitted_allele_idx = omitted_alleles[variant_uidx];
        }
        for (uint32_t aidx = 0; aidx != allele_ct; ++aidx) {
          if (aidx == omitted_allele_idx) {
            continue;
          }
          *mperm_all_cswritep++ = '\t';
          if (!IsSet(valid_alleles, allele_idx_offset_base + aidx)) {
            mperm_all_cswritep = strcpya_k(mperm_all_cswritep, "NA");
            continue;
          }
          mperm_all_cswritep = dtoa_g(orig_logistic_permstats[valid_allele_idx], mperm_all_cswritep);
          ++valid_allele_idx;
        }
        if (unlikely(Cswrite(&mperm_all_css, &mperm_all_cswritep))) {
          goto GlmFirthPerm_ret_WRITE_FAIL;
        }
      }
      AppendBinaryEoln(&mperm_all_cswritep);
    }

    uintptr_t bytes_avail = bigstack_left();
    if (is_firth_residualize) {
      uintptr_t cc_residualize_alloc_size = is_single_prec? GetFillSampleOffsetsWorkspaceSizeF(max_sample_ct, max_covar_ct, 1) : GetFillSampleOffsetsWorkspaceSizeD(max_sample_ct, max_covar_ct, 1);
      if (unlikely(bytes_avail < cc_residualize_alloc_size)) {
        goto GlmFirthPerm_ret_NOMEM;
      }
      bytes_avail -= cc_residualize_alloc_size;
    }
    STD_ARRAY_DECL(unsigned char*, 2, main_loadbufs);
    uint32_t read_block_size;
    uintptr_t max_alt_allele_block_size;
    if (unlikely(PgenMtLoadInit(remaining_variants, max_sample_ct, remaining_variant_ct, bytes_avail, pgr_alloc_cacheline_ct, thread_xalloc_cacheline_ct, per_variant_xalloc_byte_ct, per_alt_allele_xalloc_byte_ct, pgfip, &calc_thread_ct, &common->genovecs, max_extra_allele_ct? (&common->thread_mhc) : nullptr, nullptr, nullptr, dosage_is_present? (&common->dosage_presents) : nullptr, dosage_is_present? (&common->dosage_mains) : nullptr, nullptr, nullptr, &read_block_size, &max_alt_allele_block_size, main_loadbufs, &common->pgr_ptrs, &common->read_variant_uidx_starts))) {
      goto GlmFirthPerm_ret_NOMEM;
    }
    if (unlikely(SetThreadCt(calc_thread_ct, &tg))) {
      goto GlmFirthPerm_ret_NOMEM;
    }
    LogisticAuxResult* logistic_block_aux_bufs[2];
    double* block_beta_se_bufs[2];

    for (uint32_t uii = 0; uii != 2; ++uii) {
      if (unlikely(BIGSTACK_ALLOC_X(LogisticAuxResult, max_alt_allele_block_size, &(logistic_block_aux_bufs[uii])))) {
        goto GlmFirthPerm_ret_NOMEM;
      }
      if (beta_se_multiallelic_fused) {
        if (unlikely(bigstack_alloc_d(read_block_size * 2 * max_reported_test_ct, &(block_beta_se_bufs[uii])))) {
          goto GlmFirthPerm_ret_NOMEM;
        }
      } else {
        if (unlikely(bigstack_alloc_d(max_alt_allele_block_size * 2 * max_reported_test_ct, &(block_beta_se_bufs[uii])))) {
          goto GlmFirthPerm_ret_NOMEM;
        }
      }
      if (local_covar_ct) {
        if (is_single_prec) {
          if (unlikely(bigstack_alloc_f(read_block_size * max_sample_ct * local_covar_ct, &(ctx->local_covars_vcmaj_f[uii])))) {
            goto GlmFirthPerm_ret_NOMEM;
          }
        } else {
          if (unlikely(bigstack_alloc_d(read_block_size * max_sample_ct * local_covar_ct, &(ctx->local_covars_vcmaj_d[uii])))) {
            goto GlmFirthPerm_ret_NOMEM;
          }
        }
      } else {
        ctx->local_covars_vcmaj_f[uii] = nullptr;
        ctx->local_covars_vcmaj_d[uii] = nullptr;
      }
    }

    common->workspace_bufs = S_CAST(unsigned char**, bigstack_alloc_raw_rd(calc_thread_ct * sizeof(intptr_t)));
    for (uint32_t tidx = 0; tidx != calc_thread_ct; ++tidx) {
      common->workspace_bufs[tidx] = S_CAST(unsigned char*, bigstack_alloc_raw(workspace_alloc));
    }
    common->err_info = (~0LLU) << 32;
    SetThreadFuncAndData(is_single_prec? GlmLogisticThreadF : GlmLogisticThreadD, ctx, &tg);


    const double aperm_alpha = perm_config_ptr->aperm_alpha;
    const double adaptive_intercept = perm_config_ptr->aperm_init_interval;
    const double adaptive_slope = perm_config_ptr->aperm_interval_slope;
    uint32_t adapt_check_pidx = perm_config_ptr->aperm_min - 1;
    double adaptive_ci_zt = 0.0;
    if (perm_adapt) {
      adaptive_ci_zt = QuantileToZscore(1.0 - perm_config_ptr->aperm_beta / (2.0 * u63tod(orig_allele_ct)));
    }
    uint32_t next_print_perm_idx = 0;
    uint32_t perms_actual = perms_total;
    uintptr_t converge_fail_ct = 0;
    for (uint32_t perm_idx = 0; perm_idx != perms_total; ++perm_idx) {
      if (perm_idx == next_print_perm_idx) {
        if (perm_adapt) {
          printf("\r%u permutations complete, %u variant%s remaining.         \b\b\b\b\b\b\b\b\b", perm_idx, remaining_variant_ct, (remaining_variant_ct == 1)? "" : "s");
        } else {
          printf("\r%u permutations complete.", perm_idx);
        }
        fflush(stdout);
        if (next_print_perm_idx < 20) {
          next_print_perm_idx += 4;
        } else if (next_print_perm_idx < 200) {
          next_print_perm_idx += 10;
        } else {
          next_print_perm_idx += 100;
        }
      }
      // Generate and preprocess phenotype permutation.
      for (; ; ++converge_fail_ct) {
        GlmErr glm_err = 0;
        PermuteWithinB(perm_idx_to_orig_uidx, cat_cumulative_sizes, cat_case_cts, raw_sample_ctl, cat_ct, sfmtp, pheno_cc_tmp);
        FillPhenoCc(sample_include, pheno_cc_tmp, sample_ct, ctx->pheno_cc, ctx->pheno_f, ctx->pheno_d);
        if (is_firth_residualize) {
          if (is_single_prec) {
            if (unlikely(FillSampleOffsetsF(ctx->pheno_f, ctx->covars_cmaj_f, sample_ct, covar_ct, ctx->cc_residualize, &glm_err))) {
              assert(0);
              goto GlmFirthPerm_ret_NOMEM;
            }
          } else {
            if (unlikely(FillSampleOffsetsD(ctx->pheno_d, ctx->covars_cmaj_d, sample_ct, covar_ct, ctx->cc_residualize, &glm_err))) {
              assert(0);
              goto GlmFirthPerm_ret_NOMEM;
            }
          }
          if (glm_err) {
            continue;
          }
        }
        if (sample_ct_x) {
          FillPhenoCc(common->sample_include_x, pheno_cc_tmp, sample_ct_x, ctx->pheno_x_cc, ctx->pheno_x_f, ctx->pheno_x_d);
          if (is_firth_residualize) {
            if (is_single_prec) {
              if (unlikely(FillSampleOffsetsF(ctx->pheno_x_f, ctx->covars_cmaj_x_f, sample_ct_x, covar_ct_x, ctx->cc_residualize_x, &glm_err))) {
                assert(0);
                goto GlmFirthPerm_ret_NOMEM;
              }
            } else {
              if (unlikely(FillSampleOffsetsD(ctx->pheno_x_d, ctx->covars_cmaj_x_d, sample_ct_x, covar_ct_x, ctx->cc_residualize_x, &glm_err))) {
                assert(0);
                goto GlmFirthPerm_ret_NOMEM;
              }
            }
            if (glm_err) {
              continue;
            }
          }
        }
        if (sample_ct_y) {
          FillPhenoCc(common->sample_include_y, pheno_cc_tmp, sample_ct_y, ctx->pheno_y_cc, ctx->pheno_y_f, ctx->pheno_y_d);
          if (is_firth_residualize) {
            if (is_single_prec) {
              if (unlikely(FillSampleOffsetsF(ctx->pheno_y_f, ctx->covars_cmaj_y_f, sample_ct_y, covar_ct_y, ctx->cc_residualize_y, &glm_err))) {
                assert(0);
                goto GlmFirthPerm_ret_NOMEM;
              }
            } else {
              if (unlikely(FillSampleOffsetsD(ctx->pheno_y_d, ctx->covars_cmaj_y_d, sample_ct_y, covar_ct_y, ctx->cc_residualize_y, &glm_err))) {
                assert(0);
                goto GlmFirthPerm_ret_NOMEM;
              }
            }
            if (glm_err) {
              continue;
            }
          }
        }
        break;
      }
      GlmLogisticStartFillLinear(ctx);

      // Main workflow:
      // 1. Set n=0, load/skip block 0
      //
      // 2. Spawn threads processing block n
      // 3. If n>0, save results for block (n-1)
      // 4. Increment n by 1
      // 5. Load/skip block n unless eof
      // 6. Join threads
      // 7. Goto step 2 unless eof
      //
      // 8. Save results for last block
      //
      // 9. If mperm, calculate mperm_best_stats, etc.
      // 10. If adaptive and perm_idx == adapt_check_pidx, update
      //     remaining_variants
      uintptr_t calc_variant_uidx_base = 0;
      uintptr_t cur_bits = remaining_variants[0];
      uint32_t parity = 0;
      uint32_t read_block_idx = 0;
      uint32_t chr_fo_idx = UINT32_MAX;
      uint32_t chr_end = 0;

      uint32_t cur_biallelic_reported_test_ct = 0;
      uint32_t primary_reported_test_idx = 0;
      uint32_t cur_constraint_ct = 0;

      uint32_t prev_block_variant_ct = 0;
      pgfip->block_base = main_loadbufs[0];
      ReinitThreads(&tg);
      for (uint32_t variant_idx = 0; ; ) {
        const uint32_t cur_block_variant_ct = MultireadNonempty(remaining_variants, &tg, raw_variant_ct, read_block_size, pgfip, &read_block_idx, &reterr);
        if (unlikely(reterr)) {
          goto GlmFirthPerm_ret_PGR_FAIL;
        }
        if (local_covar_ct && cur_block_variant_ct) {
          const uint32_t uidx_start = read_block_idx * read_block_size;
          const uint32_t uidx_end = MINV(raw_variant_ct, uidx_start + read_block_size);
          if (local_variant_include) {
            reterr = ReadLocalCovarBlock(common, local_sample_uidx_order, local_variant_include, uidx_start, uidx_end, cur_block_variant_ct, local_sample_ct, glm_info_ptr->local_cat_ct, local_covar_txsp, &local_line_idx, &local_xy, is_single_prec? ctx->local_covars_vcmaj_f[parity] : nullptr, is_single_prec? nullptr : ctx->local_covars_vcmaj_d[parity], local_sample_idx_order);
          } else {
            float* prev_local_covar_row_f = nullptr;
            double* prev_local_covar_row_d = nullptr;
            if (variant_idx) {
              if (is_single_prec) {
                prev_local_covar_row_f = &(ctx->local_covars_vcmaj_f[1 - parity][(read_block_size - 1) * max_sample_ct * local_covar_ct]);
              } else {
                prev_local_covar_row_d = &(ctx->local_covars_vcmaj_d[1 - parity][(read_block_size - 1) * max_sample_ct * local_covar_ct]);
              }
            }
            reterr = ReadRfmix2Block(common, variant_bps, local_sample_uidx_order, prev_local_covar_row_f, prev_local_covar_row_d, uidx_start, uidx_end, cur_block_variant_ct, local_sample_ct, glm_info_ptr->local_cat_ct, glm_info_ptr->local_chrom_col, glm_info_ptr->local_bp_col, glm_info_ptr->local_first_covar_col, local_covar_txsp, &local_line_iter, &local_line_idx, &local_prev_chr_code, &local_chr_code, &local_bp, &local_skip_chr, is_single_prec? ctx->local_covars_vcmaj_f[parity] : nullptr, is_single_prec? nullptr : ctx->local_covars_vcmaj_d[parity], local_sample_idx_order);
          }
          if (unlikely(reterr)) {
            goto GlmFirthPerm_ret_1;
          }
        }
        if (variant_idx) {
          JoinThreads(&tg);
          reterr = S_CAST(PglErr, common->err_info);
          if (unlikely(reterr)) {
            PgenErrPrintNV(reterr, common->err_info >> 32);
            goto GlmFirthPerm_ret_1;
          }
        }
        if (!IsLastBlock(&tg)) {
          common->cur_block_variant_ct = cur_block_variant_ct;
          const uint32_t uidx_start = read_block_idx * read_block_size;
          ComputeUidxStartPartition(remaining_variants, cur_block_variant_ct, calc_thread_ct, uidx_start, common->read_variant_uidx_starts);
          PgrCopyBaseAndOffset(pgfip, calc_thread_ct, common->pgr_ptrs);
          ctx->block_aux = logistic_block_aux_bufs[parity];
          common->block_beta_se = block_beta_se_bufs[parity];
          if (variant_idx + cur_block_variant_ct == remaining_variant_ct) {
            DeclareLastThreadBlock(&tg);
          }
          if (unlikely(SpawnThreads(&tg))) {
            goto GlmFirthPerm_ret_THREAD_CREATE_FAIL;
          }
        }
        parity = 1 - parity;
        if (variant_idx) {
          // save *previous* block results
          const double* beta_se_iter = block_beta_se_bufs[parity];
          const LogisticAuxResult* cur_block_aux = logistic_block_aux_bufs[parity];
          uintptr_t allele_bidx = 0;
          for (uint32_t variant_bidx = 0; variant_bidx != prev_block_variant_ct; ++variant_bidx) {
            const uint32_t calc_variant_uidx = BitIter1(remaining_variants, &calc_variant_uidx_base, &cur_bits);
            if (calc_variant_uidx >= chr_end) {
              do {
                ++chr_fo_idx;
                chr_end = cip->chr_fo_vidx_start[chr_fo_idx + 1];
              } while (calc_variant_uidx >= chr_end);
              const uint32_t chr_idx = cip->chr_file_order[chr_fo_idx];
              if ((chr_idx == x_code) && sample_ct_x) {
                cur_biallelic_reported_test_ct = biallelic_reported_test_ct_x;
                cur_constraint_ct = constraint_ct_x;
              } else if ((chr_idx == y_code) && sample_ct_y) {
                cur_biallelic_reported_test_ct = biallelic_reported_test_ct_y;
                cur_constraint_ct = constraint_ct_y;
              } else {
                cur_biallelic_reported_test_ct = biallelic_reported_test_ct;
                cur_constraint_ct = constraint_ct;
              }
              if (cur_constraint_ct) {
                primary_reported_test_idx = cur_biallelic_reported_test_ct - 1;
              }
            }
            uintptr_t allele_idx_offset_base = calc_variant_uidx * 2;
            if (allele_idx_offsets) {
              allele_idx_offset_base = allele_idx_offsets[calc_variant_uidx];
              allele_ct = allele_idx_offsets[calc_variant_uidx + 1] - allele_idx_offsets[calc_variant_uidx];
            }
            const uint32_t allele_ct_m1 = allele_ct - 1;
            if (omitted_alleles) {
              omitted_allele_idx = omitted_alleles[calc_variant_uidx];
            }
            uint32_t a1_allele_idx = 0;
            for (uint32_t nonomitted_allele_idx = 0; nonomitted_allele_idx != allele_ct_m1; ++nonomitted_allele_idx, ++a1_allele_idx) {
              if (beta_se_multiallelic_fused) {
                // er, do we actually need this if-statement or can we just
                // always use the second formula?
                if (!nonomitted_allele_idx) {
                  primary_reported_test_idx = 0;
                } else {
                  primary_reported_test_idx = cur_biallelic_reported_test_ct + nonomitted_allele_idx - 1;
                }
              }
              if (nonomitted_allele_idx == omitted_allele_idx) {
                ++a1_allele_idx;
              }
              const uintptr_t allele_uidx = allele_idx_offset_base + a1_allele_idx;
              if (IsSet(maxt_alleles, allele_uidx)) {
                const uint32_t observed_valid = IsSet(valid_alleles, allele_uidx);
                const uintptr_t valid_allele_idx = observed_valid? RawToSubsettedPosW(valid_alleles, valid_alleles_cumulative_popcounts_w, allele_uidx) : 0;
                if (perm_adapt) {
                  if (valid_allele_emp1_denoms[valid_allele_idx]) {
                    goto GlmFirthPerm_allele_iterate;
                  }
                }
                const double primary_beta = beta_se_iter[primary_reported_test_idx * 2];
                const double primary_se = beta_se_iter[primary_reported_test_idx * 2 + 1];
                const LogisticAuxResult* auxp = &(cur_block_aux[allele_bidx]);
                double permstat;
                if (primary_se == -9.0) {
                  permstat = -1.0;
                } else if (!cur_constraint_ct) {
                  if (primary_beta == 0.0) {
                    permstat = 0.0;
                  } else if (primary_se == 0.0) {
                    permstat = DBL_MAX;
                  } else {
                    permstat = fabs(primary_beta / primary_se);
                  }
                } else {
                  permstat = -FstatToLnP(primary_se / u31tod(cur_constraint_ct), cur_constraint_ct, auxp->sample_obs_ct);
                }
                if (observed_valid) {
                  const double orig_permstat = orig_logistic_permstats[valid_allele_idx];
                  valid_allele_emp1_ctx2s[valid_allele_idx] += PermstatEmp1Incr2(orig_permstat, permstat, 0, is_single_prec);
                }
                if (perm_adapt) {
                  if (perm_idx == adapt_check_pidx) {
                    const uint32_t perm_ct = perm_idx + 1;
                    const double emp1 = u31tod(valid_allele_emp1_ctx2s[valid_allele_idx] + 2) / u31tod(2 * (perm_ct + 1));
                    const double ci_radius = adaptive_ci_zt * sqrt(emp1 * (1 - emp1) / u31tod(perm_ct));
                    if ((emp1 - ci_radius > aperm_alpha) || (emp1 + ci_radius < aperm_alpha)) {
                      valid_allele_emp1_denoms[valid_allele_idx] = perm_ct + 1;
                    }
                  }
                } else {
                  if (permstat > mperm_best_stats[perm_idx]) {
                    mperm_best_stats[perm_idx] = permstat;
                  }
                  if (mperm_all_stats) {
                    mperm_all_stats[RawToSubsettedPosW(maxt_alleles, maxt_alleles_cumulative_popcounts_w, allele_uidx)] = permstat;
                  }
                }
              }
            GlmFirthPerm_allele_iterate:
              ++allele_bidx;
              if (!beta_se_multiallelic_fused) {
                beta_se_iter = &(beta_se_iter[2 * max_reported_test_ct]);
              }
            }  // for nonomitted_allele_idx
            if (beta_se_multiallelic_fused) {
              beta_se_iter = &(beta_se_iter[2 * max_reported_test_ct]);
            }
          }  // for variant_bidx
        }
        if (variant_idx == remaining_variant_ct) {
          break;
        }
        ++read_block_idx;
        prev_block_variant_ct = cur_block_variant_ct;
        variant_idx += cur_block_variant_ct;
        // crucially, this is independent of the PgenReader block_base
        // pointers
        pgfip->block_base = main_loadbufs[parity];
      }
      if (perm_adapt) {
        if ((perm_idx == adapt_check_pidx) || (perm_idx + 1 == perms_total)) {
          uint32_t first_adapt_check_pidx = adapt_check_pidx - perm_idx;
          remaining_variant_ct = UpdateAdaptiveRemainingVariants(valid_alleles, valid_alleles_cumulative_popcounts_w, allele_idx_offsets, omitted_alleles, raw_variant_ctl, valid_allele_ct, perm_idx, 1, adaptive_intercept, adaptive_slope, valid_allele_emp1_denoms, remaining_variants, &first_adapt_check_pidx, &perms_actual);
          if (!remaining_variant_ct) {
            break;
          }
          adapt_check_pidx = first_adapt_check_pidx + perm_idx + 1;
          FillSubsetChrFoVidxStart(remaining_variants, cip, common->subset_chr_fo_vidx_start);
        }
      } else {
        if (mperm_best_file) {
          char* write_iter = u32toa_x(perm_idx + 1, '\t', g_textbuf);
          write_iter = dtoa_g(mperm_best_stats[perm_idx], write_iter);
          AppendBinaryEoln(&write_iter);
          if (fwrite_checked(g_textbuf, write_iter - g_textbuf, mperm_best_file)) {
            goto GlmFirthPerm_ret_WRITE_FAIL;
          }
        }
        if (mperm_all_stats) {
          mperm_all_cswritep = u32toa(perm_idx + 1, mperm_all_cswritep);
          uintptr_t maxt_allele_idx = 0;
          uintptr_t variant_uidx_base = 0;
          uintptr_t variant_uidx_bits = orig_variant_include[0];
          for (uint32_t variant_idx = 0; variant_idx != orig_variant_ct; ++variant_idx) {
            const uint32_t variant_uidx = BitIter1(orig_variant_include, &variant_uidx_base, &variant_uidx_bits);
            uintptr_t allele_idx_offset_base = variant_uidx * 2;
            if (allele_idx_offsets) {
              allele_idx_offset_base = allele_idx_offsets[variant_uidx];
              allele_ct = allele_idx_offsets[variant_uidx + 1] - allele_idx_offset_base;
            }
            if (omitted_alleles) {
              omitted_allele_idx = omitted_alleles[variant_uidx];
            }
            for (uint32_t aidx = 0; aidx != allele_ct; ++aidx) {
              if (aidx == omitted_allele_idx) {
                continue;
              }
              *mperm_all_cswritep++ = '\t';
              if (!IsSet(maxt_alleles, allele_idx_offset_base + aidx)) {
                mperm_all_cswritep = strcpya_k(mperm_all_cswritep, "NA");
                continue;
              }
              const double cur_permstat = mperm_all_stats[maxt_allele_idx];
              if (cur_permstat < 0.0) {
                mperm_all_cswritep = strcpya_k(mperm_all_cswritep, "NA");
              } else {
                mperm_all_cswritep = dtoa_g(cur_permstat, mperm_all_cswritep);
              }
              ++maxt_allele_idx;
            }
            if (unlikely(Cswrite(&mperm_all_css, &mperm_all_cswritep))) {
              goto GlmFirthPerm_ret_WRITE_FAIL;
            }
          }
          AppendBinaryEoln(&mperm_all_cswritep);
        }
      }
    }
    putc_unlocked('\r', stdout);
    logprintf("%u %s permutation%s complete.", perms_actual, perm_adapt? "(adaptive)" : "max(T)", (perms_actual == 1)? "" : "s");
    if (perm_adapt) {
      // strlen(" xxxxxxxxxx variants remaining.") - strlen(" (adaptive)")
      fputs("                    ", stdout);
    }
    logputs("\n");
    if (converge_fail_ct) {
      logerrprintfww("Warning: %" PRIuPTR " permutation%s skipped due to residual convergence failure.\n", converge_fail_ct, (converge_fail_ct == 1)? "" : "s");
    }
    if (mperm_best_file) {
      if (unlikely(fclose_null(&mperm_best_file))) {
        goto GlmFirthPerm_ret_WRITE_FAIL;
      }
    }
    if (mperm_all_stats) {
      if (unlikely(CswriteCloseNull(&mperm_all_css, mperm_all_cswritep))) {
        goto GlmFirthPerm_ret_WRITE_FAIL;
      }
    }
    if (unlikely(WritePermReportBody(orig_variant_include, cip, variant_bps, variant_ids, valid_alleles, allele_idx_offsets, allele_storage, omitted_alleles, nonref_flags, orig_logistic_permstats, valid_allele_emp1_ctx2s, valid_allele_emp1_denoms, orig_variant_ct, all_nonref, provref_col, ln_pfilter, perm_flags, perms_total, 0, is_single_prec, mperm_best_stats, &css, &cswritep, chr_buf))) {
      goto GlmFirthPerm_ret_WRITE_FAIL;
    }
    *outname_end2 = '\0';
    if (output_zst) {
      strcpy_k(outname_end2, ".zst");
    }
    logprintfww("Permutation test report written to %s .\n", outname);
  }
  while (0) {
  GlmFirthPerm_ret_NOMEM:
    reterr = kPglRetNomem;
    break;
  GlmFirthPerm_ret_OPEN_FAIL:
    reterr = kPglRetOpenFail;
    break;
  GlmFirthPerm_ret_TSTREAM_FAIL:
    TextStreamErrPrint("--glm local-covar= file", local_covar_txsp);
    break;
  GlmFirthPerm_ret_PGR_FAIL:
    PgenErrPrintN(reterr);
    break;
  GlmFirthPerm_ret_WRITE_FAIL:
    reterr = kPglRetWriteFail;
    break;
  GlmFirthPerm_ret_THREAD_CREATE_FAIL:
    reterr = kPglRetThreadCreateFail;
    break;
  }
 GlmFirthPerm_ret_1:
  CleanupThreads(&tg);
  CswriteCloseCond(&mperm_all_css, mperm_all_cswritep);
  CswriteCloseCond(&css, cswritep);
  fclose_cond(mperm_best_file);
  BigstackReset(bigstack_mark);
  pgfip->block_base = nullptr;
  return reterr;
}

/*
static inline BoolErr vecaligned_malloc2(uintptr_t size, void* aligned_pp) {
  if (vecaligned_malloc(size, aligned_pp)) {
    return 1;
  }
  memset(*S_CAST(unsigned char**, aligned_pp), 85, size);
  return 0;
}

void LogisticTestFirthF() {
  const uint32_t sample_ct = 2777;
  const uint32_t sample_ctav = RoundUpPow2(sample_ct, kFloatPerFVec);
  const uint32_t predictor_ct = 5;
  const uint32_t predictor_ctav = RoundUpPow2(predictor_ct, kFloatPerFVec);
  float* yy;
  float* xx;
  float* beta;
  float* pp;
  float* vv;
  float* hh;
  float* ustar;
  float* delta;
  MatrixInvertBuf1* inv_1d_buf;
  double* dbl_2d_buf;
  float* hdiag;
  float* ww;
  float* hh0_buf;
  float* tmpnxk_buf;
  double* half_inverted_buf;
  vecaligned_malloc2(sample_ctav * sizeof(float), &yy);
  vecaligned_malloc2(sample_ctav * predictor_ct * sizeof(float), &xx);
  vecaligned_malloc2(predictor_ctav * sizeof(float), &beta);
  vecaligned_malloc2(sample_ctav * sizeof(float), &pp);
  vecaligned_malloc2(sample_ctav * sizeof(float), &vv);
  vecaligned_malloc2(predictor_ct * predictor_ctav * sizeof(float), &hh);
  vecaligned_malloc2(predictor_ctav * sizeof(float), &ustar);
  vecaligned_malloc2(predictor_ctav * sizeof(float), &delta);
  vecaligned_malloc2(predictor_ct * kMatrixInvertBuf1CheckedAlloc, &inv_1d_buf);
  vecaligned_malloc2(predictor_ct * MAXV(predictor_ct, 7) * sizeof(double), &dbl_2d_buf);
  vecaligned_malloc2(sample_ctav * sizeof(float), &hdiag);
  vecaligned_malloc2(sample_ctav * sizeof(float), &ww);
  vecaligned_malloc2(predictor_ct * predictor_ctav * sizeof(float), &hh0_buf);
  vecaligned_malloc2(predictor_ct * sample_ctav * sizeof(float), &tmpnxk_buf);
  vecaligned_malloc2(predictor_ct * MAXV(predictor_ct, 3) * sizeof(double), &half_inverted_buf);
  for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
    if (cos(S_CAST(double, sample_idx + 1) * 0.001) > 0.0) {
      yy[sample_idx] = 1.0;
    } else {
      yy[sample_idx] = 0.0;
    }
  }
  ZeroFArr(sample_ctav - sample_ct, &(yy[sample_ct]));
  for (uint32_t pred_idx = 0; pred_idx != predictor_ct; ++pred_idx) {
    float* xx_col = &(xx[pred_idx * sample_ctav]);
    for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
      float dxx = S_CAST(float, 1.0);
      float dyy = S_CAST(float, sample_idx + 1) * S_CAST(float, 0.001);
      for (uint32_t uii = 0; uii < pred_idx; ++uii) {
        dxx *= dyy;
      }
      xx_col[sample_idx] = dxx;
    }
    ZeroFArr(sample_ctav - sample_ct, &(xx_col[sample_ct]));
  }
  ZeroFArr(predictor_ctav, beta);
  uint32_t is_unfinished = 0;
  BoolErr reterr = FirthRegressionF(yy, xx, nullptr, sample_ct, predictor_ct, beta, &is_unfinished, hh, half_inverted_buf, inv_1d_buf, dbl_2d_buf, pp, vv, ustar, delta, hdiag, ww, hh0_buf, tmpnxk_buf);
  printf("coef: %g %g %g %g %g\n", S_CAST(double, beta[0]), S_CAST(double, beta[1]), S_CAST(double, beta[2]), S_CAST(double, beta[3]), S_CAST(double, beta[4]));
  printf("sqrt(diag(hh)): %g %g %g %g %g\n", S_CAST(double, sqrtf(hh[0])), S_CAST(double, sqrtf(hh[predictor_ctav + 1])), S_CAST(double, sqrtf(hh[2 * (predictor_ctav + 1)])), S_CAST(double, sqrtf(hh[3 * (predictor_ctav + 1)])), S_CAST(double, sqrtf(hh[4 * (predictor_ctav + 1)])));
  printf("p-values:");
  for (uint32_t pred_idx = 0; pred_idx != predictor_ct; ++pred_idx) {
    const double bt = S_CAST(double, beta[pred_idx]);
    const double se = S_CAST(double, sqrtf(hh[pred_idx * (predictor_ctav + 1)]));
    const double permstat = bt / se;
    const double ln_pval = ZscoreToLnP(permstat);
    char outbuf[24];
    char* outbuf_iter = outbuf;
    *outbuf_iter++ = ' ';
    outbuf_iter = lntoa_g(ln_pval, outbuf_iter);
    *outbuf_iter = '\0';
    fputs(outbuf, stdout);
  }
  printf("\n");
  printf("reterr: %u  is_unfinished: %u\n", S_CAST(uint32_t, reterr), is_unfinished);
}

void LogisticTestD() {
  const uint32_t sample_ct = 2777;
  const uint32_t sample_ctav = RoundUpPow2(sample_ct, kDoublePerDVec);
  const uint32_t predictor_ct = 5;
  const uint32_t predictor_ctav = RoundUpPow2(predictor_ct, kDoublePerDVec);
  double* yy;
  double* xx;
  double* coef;
  double* ll;
  double* pp;
  double* vv;
  double* hh;
  double* grad;
  double* dcoef;
  MatrixInvertBuf1* inv_1d_buf;
  double* dbl_2d_buf;
  vecaligned_malloc2(sample_ctav * sizeof(double), &yy);
  vecaligned_malloc2(sample_ctav * predictor_ct * sizeof(double), &xx);
  vecaligned_malloc2(predictor_ctav * sizeof(double), &coef);
  vecaligned_malloc2(predictor_ct * predictor_ctav * sizeof(double), &ll);
  vecaligned_malloc2(sample_ctav * sizeof(double), &pp);
  vecaligned_malloc2(sample_ctav * sizeof(double), &vv);
  vecaligned_malloc2(predictor_ct * predictor_ctav * sizeof(double), &hh);
  vecaligned_malloc2(predictor_ctav * sizeof(double), &grad);
  vecaligned_malloc2(predictor_ctav * sizeof(double), &dcoef);
  vecaligned_malloc2(predictor_ct * kMatrixInvertBuf1CheckedAlloc, &inv_1d_buf);
  vecaligned_malloc2(predictor_ct * MAXV(predictor_ct, 7) * sizeof(double), &dbl_2d_buf);
  for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
    if (cos(S_CAST(double, sample_idx + 1) * 0.001) > 0.0) {
      yy[sample_idx] = 1.0;
    } else {
      yy[sample_idx] = 0.0;
    }
  }
  ZeroDArr(sample_ctav - sample_ct, &(yy[sample_ct]));
  for (uint32_t pred_idx = 0; pred_idx != predictor_ct; ++pred_idx) {
    double* xx_col = &(xx[pred_idx * sample_ctav]);
    for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
      double dxx = 1.0;
      double dyy = S_CAST(double, sample_idx + 1) * 0.001;
      for (uint32_t uii = 0; uii < pred_idx; ++uii) {
        dxx *= dyy;
      }
      xx_col[sample_idx] = dxx;
    }
    ZeroDArr(sample_ctav - sample_ct, &(xx_col[sample_ct]));
  }
  ZeroDArr(predictor_ctav, coef);
  uint32_t is_unfinished = 0;
  BoolErr reterr = LogisticRegressionD(yy, xx, nullptr, sample_ct, predictor_ct, &is_unfinished, coef, ll, pp, vv, hh, grad, dcoef, inv_1d_buf, dbl_2d_buf);
  printf("coef: %g %g %g %g %g\n", coef[0], coef[1], coef[2], coef[3], coef[4]);
  for (uint32_t pred_uidx = 0; pred_uidx != predictor_ct; ++pred_uidx) {
    double* hh_inv_row = &(hh[pred_uidx * predictor_ctav]);
    ZeroDArr(predictor_ct, grad);
    grad[pred_uidx] = 1.0;
    SolveLinearSystemD(ll, grad, predictor_ct, hh_inv_row);
  }
  printf("sqrt(diag(hh)): %g %g %g %g %g\n", sqrt(hh[0]), sqrt(hh[predictor_ctav + 1]), sqrt(hh[2 * (predictor_ctav + 1)]), sqrt(hh[3 * (predictor_ctav + 1)]), sqrt(hh[4 * (predictor_ctav + 1)]));
  printf("p-values:");
  for (uint32_t pred_idx = 0; pred_idx != predictor_ct; ++pred_idx) {
    const double bt = coef[pred_idx];
    const double se = sqrt(hh[pred_idx * (predictor_ctav + 1)]);
    const double permstat = bt / se;
    const double ln_pval = ZscoreToLnP(permstat);
    char outbuf[24];
    char* outbuf_iter = outbuf;
    *outbuf_iter++ = ' ';
    outbuf_iter = lntoa_g(ln_pval, outbuf_iter);
    *outbuf_iter = '\0';
    fputs(outbuf, stdout);
  }
  printf("\n");
  printf("reterr: %u  is_unfinished: %u\n", S_CAST(uint32_t, reterr), is_unfinished);
}

void LogisticTestFirthD() {
  const uint32_t sample_ct = 2777;
  const uint32_t sample_ctav = RoundUpPow2(sample_ct, kDoublePerDVec);
  const uint32_t predictor_ct = 5;
  const uint32_t predictor_ctav = RoundUpPow2(predictor_ct, kDoublePerDVec);
  double* yy;
  double* xx;
  double* beta;
  double* pp;
  double* vv;
  double* hh;
  double* ustar;
  double* delta;
  MatrixInvertBuf1* inv_1d_buf;
  double* dbl_2d_buf;
  double* hdiag;
  double* ww;
  double* hh0_buf;
  double* tmpnxk_buf;
  vecaligned_malloc2(sample_ctav * sizeof(double), &yy);
  vecaligned_malloc2(sample_ctav * predictor_ct * sizeof(double), &xx);
  vecaligned_malloc2(predictor_ctav * sizeof(double), &beta);
  vecaligned_malloc2(sample_ctav * sizeof(double), &pp);
  vecaligned_malloc2(sample_ctav * sizeof(double), &vv);
  vecaligned_malloc2(predictor_ct * predictor_ctav * sizeof(double), &hh);
  vecaligned_malloc2(predictor_ctav * sizeof(double), &ustar);
  vecaligned_malloc2(predictor_ctav * sizeof(double), &delta);
  vecaligned_malloc2(predictor_ct * kMatrixInvertBuf1CheckedAlloc, &inv_1d_buf);
  vecaligned_malloc2(predictor_ct * MAXV(predictor_ct, 7) * sizeof(double), &dbl_2d_buf);
  vecaligned_malloc2(sample_ctav * sizeof(double), &hdiag);
  vecaligned_malloc2(sample_ctav * sizeof(double), &ww);
  vecaligned_malloc2(predictor_ct * predictor_ctav * sizeof(double), &hh0_buf);
  vecaligned_malloc2(predictor_ct * sample_ctav * sizeof(double), &tmpnxk_buf);
  for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
    if (cos(S_CAST(double, sample_idx + 1) * 0.001) > 0.0) {
      yy[sample_idx] = 1.0;
    } else {
      yy[sample_idx] = 0.0;
    }
  }
  ZeroDArr(sample_ctav - sample_ct, &(yy[sample_ct]));
  for (uint32_t pred_idx = 0; pred_idx != predictor_ct; ++pred_idx) {
    double* xx_col = &(xx[pred_idx * sample_ctav]);
    for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
      double dxx = 1.0;
      double dyy = S_CAST(double, sample_idx + 1) * 0.001;
      for (uint32_t uii = 0; uii < pred_idx; ++uii) {
        dxx *= dyy;
      }
      xx_col[sample_idx] = dxx;
    }
    ZeroDArr(sample_ctav - sample_ct, &(xx_col[sample_ct]));
  }
  ZeroDArr(predictor_ctav, beta);
  uint32_t is_unfinished = 0;
  BoolErr reterr = FirthRegressionD(yy, xx, nullptr, sample_ct, predictor_ct, &is_unfinished, beta, hh, inv_1d_buf, dbl_2d_buf, pp, vv, ustar, delta, hdiag, ww, hh0_buf, tmpnxk_buf);
  printf("beta: %g %g %g %g %g\n", beta[0], beta[1], beta[2], beta[3], beta[4]);
  printf("sqrt(diag(hh)): %g %g %g %g %g\n", sqrt(hh[0]), sqrt(hh[predictor_ctav + 1]), sqrt(hh[2 * (predictor_ctav + 1)]), sqrt(hh[3 * (predictor_ctav + 1)]), sqrt(hh[4 * (predictor_ctav + 1)]));
  printf("p-values:");
  for (uint32_t pred_idx = 0; pred_idx != predictor_ct; ++pred_idx) {
    const double bt = beta[pred_idx];
    const double se = sqrt(hh[pred_idx * (predictor_ctav + 1)]);
    const double permstat = bt / se;
    const double ln_pval = ZscoreToLnP(permstat);
    char outbuf[24];
    char* outbuf_iter = outbuf;
    *outbuf_iter++ = ' ';
    outbuf_iter = lntoa_g(ln_pval, outbuf_iter);
    *outbuf_iter = '\0';
    fputs(outbuf, stdout);
  }
  printf("\n");
  printf("reterr: %u  is_unfinished: %u\n", S_CAST(uint32_t, reterr), is_unfinished);
}

void LogisticTestInternal() {
  LogisticTestFirthD();
}
*/

#ifdef __cplusplus
}  // namespace plink2
#endif

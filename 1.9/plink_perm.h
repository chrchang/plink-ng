#ifndef __PLINK_PERM_H__
#define __PLINK_PERM_H__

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


// Permutation generation and interpretation code common to many association
// tests.

#include "SFMT.h"
#include "plink_common.h"

// Inputs/outputs for multithreaded permutation generators.
extern uint32_t g_perm_pheno_nm_ct;
extern uint32_t g_perm_case_ct;
extern uint32_t g_perm_tot_quotient;
extern uint64_t g_perm_totq_magic;
extern uint32_t g_perm_totq_preshift;
extern uint32_t g_perm_totq_postshift;
extern uint32_t g_perm_totq_incr;
extern uint32_t g_perm_is_1bit;
extern uint32_t g_perm_generation_thread_ct;
extern uintptr_t g_perm_vec_ct;

extern uint32_t g_perm_cluster_ct;
extern uint32_t* g_perm_cluster_map;
extern uint32_t* g_perm_cluster_starts;
extern uint32_t* g_perm_cluster_case_cts;
extern uintptr_t* g_perm_cluster_cc_preimage;
extern uint32_t* g_perm_tot_quotients;
extern uint64_t* g_perm_totq_magics;
extern uint32_t* g_perm_totq_preshifts;
extern uint32_t* g_perm_totq_postshifts;
extern uint32_t* g_perm_totq_incrs;

extern uintptr_t* g_perm_vecs;

extern double* g_perm_vecstd;
extern double* g_perm_pheno_d2;
extern uint32_t* g_perm_sample_to_cluster;
extern uint32_t* g_perm_qt_cluster_thread_wkspace;

extern double* g_perm_pmajor;
extern uint32_t* g_perm_precomputed_mods; // [n] = 2^32 mod (n-2)

void generate_cc_perm_vec(uint32_t tot_ct, uint32_t set_ct, uint32_t tot_quotient, uint64_t totq_magic, uint32_t totq_preshift, uint32_t totq_postshift, uint32_t totq_incr, uintptr_t* perm_vec, sfmt_t* sfmtp);

void generate_cc_perm1(uint32_t tot_ct, uint32_t set_ct, uint32_t tot_quotient, uint64_t totq_magic, uint32_t totq_preshift, uint32_t totq_postshift, uint32_t totq_incr, uintptr_t* perm_vec, sfmt_t* sfmtp);

void generate_cc_cluster_perm_vec(uint32_t tot_ct, uintptr_t* preimage, uint32_t cluster_ct, uint32_t* cluster_map, uint32_t* cluster_starts, uint32_t* cluster_case_cts, uint32_t* tot_quotients, uint64_t* totq_magics, uint32_t* totq_preshifts, uint32_t* totq_postshifts, uint32_t* totq_incrs, uintptr_t* perm_vec, sfmt_t* sfmtp);

void generate_cc_cluster_perm1(uint32_t tot_ct, uintptr_t* preimage, uint32_t cluster_ct, uint32_t* cluster_map, uint32_t* cluster_starts, uint32_t* cluster_case_cts, uint32_t* tot_quotients, uint64_t* totq_magics, uint32_t* totq_preshifts, uint32_t* totq_postshifts, uint32_t* totq_incrs, uintptr_t* perm_vec, sfmt_t* sfmtp);

THREAD_RET_TYPE generate_cc_perms_thread(void* arg);

THREAD_RET_TYPE generate_cc_cluster_perms_thread(void* arg);

THREAD_RET_TYPE generate_qt_perms_smajor_thread(void* arg);

THREAD_RET_TYPE generate_qt_cluster_perms_smajor_thread(void* arg);

THREAD_RET_TYPE generate_qt_perms_pmajor_thread(void* arg);

THREAD_RET_TYPE generate_qt_cluster_perms_pmajor_thread(void* arg);

// Efficient "vertical popcount" support.
void transpose_perms(uintptr_t* perm_vecs, uint32_t perm_vec_ct, uint32_t pheno_nm_ct, uint32_t* perm_vecst);

void transpose_perm1s(uintptr_t* perm_vecs, uint32_t perm_vec_ct, uint32_t pheno_nm_ct, uint32_t* perm_vecst);

#ifdef __LP64__
HEADER_INLINE void unroll_incr_1_4(const __m128i* acc1, __m128i* acc4, uint32_t acc1_vec_ct) {
  const __m128i m1x4 = {0x1111111111111111LLU, 0x1111111111111111LLU};
  __m128i loader;
  uint32_t vidx;
  for (vidx = 0; vidx < acc1_vec_ct; vidx++) {
    loader = *acc1++;
    *acc4 = _mm_add_epi64(*acc4, _mm_and_si128(loader, m1x4));
    acc4++;
    loader = _mm_srli_epi64(loader, 1);
    *acc4 = _mm_add_epi64(*acc4, _mm_and_si128(loader, m1x4));
    acc4++;
    loader = _mm_srli_epi64(loader, 1);
    *acc4 = _mm_add_epi64(*acc4, _mm_and_si128(loader, m1x4));
    acc4++;
    loader = _mm_srli_epi64(loader, 1);
    *acc4 = _mm_add_epi64(*acc4, _mm_and_si128(loader, m1x4));
    acc4++;
  }
}

HEADER_INLINE void unroll_incr_4_8(const __m128i* acc4, __m128i* acc8, uint32_t acc4_vec_ct) {
  const __m128i m4 = {0x0f0f0f0f0f0f0f0fLLU, 0x0f0f0f0f0f0f0f0fLLU};
  __m128i loader;
  uint32_t vidx;
  for (vidx = 0; vidx < acc4_vec_ct; vidx++) {
    loader = *acc4++;
    *acc8 = _mm_add_epi64(*acc8, _mm_and_si128(loader, m4));
    acc8++;
    loader = _mm_srli_epi64(loader, 4);
    *acc8 = _mm_add_epi64(*acc8, _mm_and_si128(loader, m4));
    acc8++;
  }
}

HEADER_INLINE void unroll_zero_incr_4_8(__m128i* acc4, __m128i* acc8, uint32_t acc4_vec_ct) {
  const __m128i m4 = {0x0f0f0f0f0f0f0f0fLLU, 0x0f0f0f0f0f0f0f0fLLU};
  __m128i loader;
  uint32_t vidx;
  for (vidx = 0; vidx < acc4_vec_ct; vidx++) {
    loader = *acc4;
    *acc4++ = _mm_setzero_si128();
    *acc8 = _mm_add_epi64(*acc8, _mm_and_si128(loader, m4));
    acc8++;
    loader = _mm_srli_epi64(loader, 4);
    *acc8 = _mm_add_epi64(*acc8, _mm_and_si128(loader, m4));
    acc8++;
  }
}

HEADER_INLINE void unroll_incr_8_32(const __m128i* acc8, __m128i* acc32, uint32_t acc8_vec_ct) {
  const __m128i m8x32 = {0x000000ff000000ffLLU, 0x000000ff000000ffLLU};
  __m128i loader;
  uint32_t vidx;
  for (vidx = 0; vidx < acc8_vec_ct; vidx++) {
    loader = *acc8++;
    *acc32 = _mm_add_epi64(*acc32, _mm_and_si128(loader, m8x32));
    acc32++;
    loader = _mm_srli_epi64(loader, 8);
    *acc32 = _mm_add_epi64(*acc32, _mm_and_si128(loader, m8x32));
    acc32++;
    loader = _mm_srli_epi64(loader, 8);
    *acc32 = _mm_add_epi64(*acc32, _mm_and_si128(loader, m8x32));
    acc32++;
    loader = _mm_srli_epi64(loader, 8);
    *acc32 = _mm_add_epi64(*acc32, _mm_and_si128(loader, m8x32));
    acc32++;
  }
}

HEADER_INLINE void unroll_zero_incr_8_32(__m128i* acc8, __m128i* acc32, uint32_t acc8_vec_ct) {
  const __m128i m8x32 = {0x000000ff000000ffLLU, 0x000000ff000000ffLLU};
  __m128i loader;
  uint32_t vidx;
  for (vidx = 0; vidx < acc8_vec_ct; vidx++) {
    loader = *acc8;
    *acc8++ = _mm_setzero_si128();
    *acc32 = _mm_add_epi64(*acc32, _mm_and_si128(loader, m8x32));
    acc32++;
    loader = _mm_srli_epi64(loader, 8);
    *acc32 = _mm_add_epi64(*acc32, _mm_and_si128(loader, m8x32));
    acc32++;
    loader = _mm_srli_epi64(loader, 8);
    *acc32 = _mm_add_epi64(*acc32, _mm_and_si128(loader, m8x32));
    acc32++;
    loader = _mm_srli_epi64(loader, 8);
    *acc32 = _mm_add_epi64(*acc32, _mm_and_si128(loader, m8x32));
    acc32++;
  }
}
#else
HEADER_INLINE void unroll_incr_1_4(const uintptr_t* acc1, uintptr_t* acc4, uint32_t acc1_word_ct) {
  uint32_t widx;
  uintptr_t loader;
  for (widx = 0; widx < acc1_word_ct; widx++) {
    loader = *acc1++;
    *acc4 += loader & 0x11111111U;
    acc4++;
    loader >>= 1;
    *acc4 += loader & 0x11111111U;
    acc4++;
    loader >>= 1;
    *acc4 += loader & 0x11111111U;
    acc4++;
    loader >>= 1;
    *acc4 += loader & 0x11111111U;
    acc4++;
  }
}

HEADER_INLINE void unroll_incr_4_8(const uintptr_t* acc4, uintptr_t* acc8, uint32_t acc4_word_ct) {
  uint32_t widx;
  uintptr_t loader;
  for (widx = 0; widx < acc4_word_ct; widx++) {
    loader = *acc4++;
    *acc8 += loader & 0x0f0f0f0fU;
    acc8++;
    loader >>= 4;
    *acc8 += loader & 0x0f0f0f0fU;
    acc8++;
  }
}

HEADER_INLINE void unroll_zero_incr_4_8(uintptr_t* acc4, uintptr_t* acc8, uint32_t acc4_word_ct) {
  uint32_t widx;
  uintptr_t loader;
  for (widx = 0; widx < acc4_word_ct; widx++) {
    loader = *acc4;
    *acc4++ = 0;
    *acc8 += loader & 0x0f0f0f0fU;
    acc8++;
    loader >>= 4;
    *acc8 += loader & 0x0f0f0f0fU;
    acc8++;
  }
}

HEADER_INLINE void unroll_incr_8_32(const uintptr_t* acc8, uintptr_t* acc32, uint32_t acc8_word_ct) {
  uint32_t widx;
  uintptr_t loader;
  for (widx = 0; widx < acc8_word_ct; widx++) {
    loader = *acc8++;
    *acc32 += (uint8_t)loader;
    acc32++;
    loader >>= 8;
    *acc32 += (uint8_t)loader;
    acc32++;
    loader >>= 8;
    *acc32 += (uint8_t)loader;
    acc32++;
    loader >>= 8;
    *acc32 += loader;
    acc32++;
  }
}

HEADER_INLINE void unroll_zero_incr_8_32(uintptr_t* acc8, uintptr_t* acc32, uint32_t acc8_word_ct) {
  uint32_t widx;
  uintptr_t loader;
  for (widx = 0; widx < acc8_word_ct; widx++) {
    loader = *acc8;
    *acc8++ = 0;
    *acc32 += (uint8_t)loader;
    acc32++;
    loader >>= 8;
    *acc32 += (uint8_t)loader;
    acc32++;
    loader >>= 8;
    *acc32 += (uint8_t)loader;
    acc32++;
    loader >>= 8;
    *acc32 += loader;
    acc32++;
  }
}
#endif

// Writes "<line_idx> <stat> <stat> ...\n" (one --mperm-save-all line), with NA
// for negative stats.
int32_t mperm_dump_write_line(FILE* outfile, const double* stats, uintptr_t stat_ct, uintptr_t stride, uint32_t line_idx);

// Warns when a label-swapping permutation test covers chrX/chrY variants
// without being stratified by sex.  Under a sex-associated phenotype, such
// permutations are not exchangeable on chrX/chrY (sexes are coded or included
// differently there), and empirical p-values can be anti-conservative.
void sexchr_perm_warning(const char* flag_name, const Chrom_info* chrom_info_ptr, const uintptr_t* marker_exclude, uint32_t check_x, uint32_t check_y, uintptr_t unfiltered_sample_ct, const uintptr_t* pheno_nm, const uintptr_t* sex_male, const uint32_t* cluster_map, const uint32_t* cluster_starts, uint32_t cluster_ct);

int32_t make_perm_pheno(pthread_t* threads, char* outname, char* outname_end, uintptr_t unfiltered_sample_ct, uintptr_t* sample_exclude, uintptr_t sample_ct, char* sample_ids, uintptr_t max_sample_id_len, uint32_t cluster_ct, uint32_t* cluster_map, uint32_t* cluster_starts, uint32_t pheno_nm_ct, uintptr_t* pheno_nm, uintptr_t* pheno_c, double* pheno_d, char* output_missing_pheno, uint32_t permphe_ct);

#endif // __PLINK_PERM_H__

// This library is part of PLINK 2.0, copyright (C) 2005-2026 Shaun Purcell,
// Christopher Chang, Benjamin Demaille.
//
// This library is free software: you can redistribute it and/or modify it
// under the terms of the GNU Lesser General Public License as published by the
// Free Software Foundation; either version 3 of the License, or (at your
// option) any later version.
//
// This library is distributed in the hope that it will be useful, but WITHOUT
// ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
// FITNESS FOR A PARTICULAR PURPOSE.  See the GNU Lesser General Public License
// for more details.
//
// You should have received a copy of the GNU Lesser General Public License
// along with this library.  If not, see <http://www.gnu.org/licenses/>.

#include "pgenlib_ffi_support.h"

#include "plink2_bits.h"
#include "plink2_simd.h"

#ifdef __cplusplus
namespace plink2 {
#endif

void GenoarrToBytesMinus9(const uintptr_t* genoarr, uint32_t sample_ct, int8_t* genobytes) {
  const uint32_t word_ct_m1 = (sample_ct - 1) / kBytesPerWord;
  const Quarterword* read_alias = R_CAST(const Quarterword*, genoarr);
  unsigned char* genobytes_uc = DowncastToUc(genobytes);
  for (uint32_t widx = 0; ; ++widx) {
    uintptr_t qw = Unpack0303(read_alias[widx]);
    // now each byte is in {0, 1, 2, 3}.  Convert the 3s to -9s in a branchless
    // manner.
    // (-9) - 3 = -12, which is represented as 244 in a uint8_t
    const uintptr_t geno_missing = qw & (qw >> 1) & kMask0101;
    qw += geno_missing * 244;
    if (widx == word_ct_m1) {
      SubwordStore(qw, ModNz(sample_ct, kBytesPerWord), &(genobytes_uc[widx * kBytesPerWord]));
      return;
    }
    CopyToUnalignedOffsetW(genobytes_uc, &qw, widx);
  }
}

static const int32_t kGenoInt32Quads[1024] ALIGNV16 = QUAD_TABLE256(0, 1, 2, -9);

void GenoarrToInt32sMinus9(const uintptr_t* genoarr, uint32_t sample_ct, int32_t* geno_int32) {
  GenoarrLookup256x4bx4(genoarr, kGenoInt32Quads, sample_ct, geno_int32);
}

// todo: use GenoarrLookup16x8bx2()
static const int64_t kGenoToInt64[4] = {0, 1, 2, -9};

void GenoarrToInt64sMinus9(const uintptr_t* genoarr, uint32_t sample_ct, int64_t* geno_int64) {
  const uint32_t word_ct_m1 = (sample_ct - 1) / kBitsPerWordD2;
  int64_t* write_iter = geno_int64;
  uint32_t subgroup_len = kBitsPerWordD2;
  for (uint32_t widx = 0; ; ++widx) {
    if (widx >= word_ct_m1) {
      if (widx > word_ct_m1) {
        return;
      }
      subgroup_len = ModNz(sample_ct, kBitsPerWordD2);
    }
    uintptr_t geno_word = genoarr[widx];
    for (uint32_t uii = 0; uii != subgroup_len; ++uii) {
      *write_iter++ = kGenoToInt64[geno_word & 3];
      geno_word >>= 2;
    }
  }
}

// missing = -9
const double kGenoDoublePairs[32] ALIGNV16 = PAIR_TABLE16(0.0, 1.0, 2.0, -9.0);

const uint64_t kGenoToIntcodeDPairs[32] ALIGNV16 = PAIR_TABLE16(0, 0x100000000LLU, 0x100000001LLU, 0xfffffff7fffffff7LLU);

void GenoarrPhasedToAlleleCodes(const uint64_t* genoarr_to_intcode_dpair_table, const uintptr_t* genoarr, const uintptr_t* phasepresent, const uintptr_t* phaseinfo, uint32_t sample_ct, uint32_t phasepresent_ct, unsigned char* phasebytes, int32_t* allele_codes) {
  // phasebytes can be nullptr, phasepresent cannot
  GenoarrToAlleleCodes(genoarr_to_intcode_dpair_table, genoarr, sample_ct, allele_codes);
  // allele_codes and phasebytes can point into the middle of a Python/R array,
  // so we can't assume more than 4-byte and 1-byte alignment respectively.
  unsigned char* allele_codes_uc = R_CAST(unsigned char*, allele_codes);
  // little-endian {1, 0}
  const uint64_t alt_ref_pair = 1;
  uintptr_t sample_uidx_base = 0;
  uintptr_t cur_bits = phasepresent[0];
  if (!phasebytes) {
    for (uint32_t phased_idx = 0; phased_idx != phasepresent_ct; ++phased_idx) {
      const uintptr_t sample_uidx = BitIter1(phasepresent, &sample_uidx_base, &cur_bits);
      if (IsSet(phaseinfo, sample_uidx)) {
        // 1|0
        CopyToUnalignedOffsetU64(allele_codes_uc, &alt_ref_pair, sample_uidx);
      }
    }
    return;
  }
  // 0 and 2 = homozygous, automatically phased; otherwise patch in from
  // phaseinfo if phasepresent_ct is nonzero
  // so, start off by extracting low bit from each pair and flipping it
  const uint32_t word_ct_m1 = (sample_ct - 1) / kBytesPerWord;
  const Quarterword* read_alias = R_CAST(const Quarterword*, genoarr);
  for (uint32_t widx = 0; ; ++widx) {
    uintptr_t qw = Unpack0303(read_alias[widx]);
    qw = (~qw) & kMask0101;
    if (widx == word_ct_m1) {
      SubwordStore(qw, ModNz(sample_ct, kBytesPerWord), &(phasebytes[widx * kBytesPerWord]));
      break;
    }
    CopyToUnalignedOffsetW(phasebytes, &qw, widx);
  }
  for (uint32_t phased_idx = 0; phased_idx != phasepresent_ct; ++phased_idx) {
    const uintptr_t sample_uidx = BitIter1(phasepresent, &sample_uidx_base, &cur_bits);
    phasebytes[sample_uidx] = 1;
    if (IsSet(phaseinfo, sample_uidx)) {
      CopyToUnalignedOffsetU64(allele_codes_uc, &alt_ref_pair, sample_uidx);
    }
  }
}

void GenoarrMPToAlleleCodes(const uint64_t* geno_to_intcode_dpair_table, const PgenVariant* pgv, uint32_t sample_ct, unsigned char* phasebytes, int32_t* allele_codes) {
  // phasebytes can be nullptr, phasepresent cannot
  const uintptr_t* genoarr = pgv->genovec;
  const uintptr_t* phasepresent = pgv->phasepresent;
  const uintptr_t* phaseinfo = pgv->phaseinfo;
  const uint32_t phasepresent_ct = pgv->phasepresent_ct;
  const uint32_t patch_01_ct = pgv->patch_01_ct;
  const uint32_t patch_10_ct = pgv->patch_10_ct;
  if ((!patch_01_ct) && (!patch_10_ct)) {
    GenoarrPhasedToAlleleCodes(geno_to_intcode_dpair_table, genoarr, phasepresent, phaseinfo, sample_ct, phasepresent_ct, phasebytes, allele_codes);
    return;
  }
  GenoarrToAlleleCodes(geno_to_intcode_dpair_table, genoarr, sample_ct, allele_codes);
  // See e.g. PglMultiallelicSparseToDense().
  if (patch_01_ct) {
    const uintptr_t* patch_01_set = pgv->patch_01_set;
    const AlleleCode* patch_01_vals = pgv->patch_01_vals;
    uintptr_t sample_idx_base = 0;
    uintptr_t cur_bits = patch_01_set[0];
    int32_t* allele_codes1 = &(allele_codes[1]);
    for (uint32_t uii = 0; uii != patch_01_ct; ++uii) {
      const uintptr_t sample_idx = BitIter1(patch_01_set, &sample_idx_base, &cur_bits);
      allele_codes1[2 * sample_idx] = patch_01_vals[uii];
    }
  }
  if (phasebytes) {
    // Initialize 0/2 phasebytes before processing patch_10.
    const uint32_t word_ct_m1 = (sample_ct - 1) / kBytesPerWord;
    const Quarterword* read_alias = R_CAST(const Quarterword*, genoarr);
    for (uint32_t widx = 0; ; ++widx) {
      uintptr_t qw = Unpack0303(read_alias[widx]);
      qw = (~qw) & kMask0101;
      if (widx == word_ct_m1) {
        SubwordStore(qw, ModNz(sample_ct, kBytesPerWord), &(phasebytes[widx * kBytesPerWord]));
        break;
      }
      CopyToUnalignedOffsetW(phasebytes, &qw, widx);
    }
  }
  if (patch_10_ct) {
    const uintptr_t* patch_10_set = pgv->patch_10_set;
    const AlleleCode* patch_10_vals = pgv->patch_10_vals;
    uintptr_t sample_idx_base = 0;
    uintptr_t cur_bits = patch_10_set[0];
    if (!phasebytes) {
      for (uint32_t uii = 0; uii != patch_10_ct; ++uii) {
        const uintptr_t sample_idx = BitIter1(patch_10_set, &sample_idx_base, &cur_bits);
        allele_codes[2 * sample_idx] = patch_10_vals[2 * uii];
        allele_codes[2 * sample_idx + 1] = patch_10_vals[2 * uii + 1];
      }
    } else {
      for (uint32_t uii = 0; uii != patch_10_ct; ++uii) {
        const uintptr_t sample_idx = BitIter1(patch_10_set, &sample_idx_base, &cur_bits);
        const AlleleCode ac0 = patch_10_vals[2 * uii];
        const AlleleCode ac1 = patch_10_vals[2 * uii + 1];
        allele_codes[2 * sample_idx] = ac0;
        allele_codes[2 * sample_idx + 1] = ac1;
        if (ac0 != ac1) {
          phasebytes[sample_idx] = 0;
          // When phasepresent bit is set, we'll fix this up later.
        }
      }
    }
  }
  uintptr_t sample_uidx_base = 0;
  uintptr_t cur_bits = phasepresent[0];
  if (!phasebytes) {
    for (uint32_t phased_idx = 0; phased_idx != phasepresent_ct; ++phased_idx) {
      const uintptr_t sample_uidx = BitIter1(phasepresent, &sample_uidx_base, &cur_bits);
      if (IsSet(phaseinfo, sample_uidx)) {
        swap_i32(&(allele_codes[2 * sample_uidx]), &(allele_codes[2 * sample_uidx + 1]));
      }
    }
    return;
  }
  for (uint32_t phased_idx = 0; phased_idx != phasepresent_ct; ++phased_idx) {
    const uintptr_t sample_uidx = BitIter1(phasepresent, &sample_uidx_base, &cur_bits);
    phasebytes[sample_uidx] = 1;
    if (IsSet(phaseinfo, sample_uidx)) {
      swap_i32(&(allele_codes[2 * sample_uidx]), &(allele_codes[2 * sample_uidx + 1]));
    }
  }
}

// missing = -9
// may want a double-lookup function for this
static const int32_t kGenoToHap0Code[6] = {0, 0, 1, -9, 0, 1};
static const int32_t kGenoToHap1Code[6] = {0, 1, 1, -9, 0, 0};

// todo: write version of this which fills phasebytes
void GenoarrPhasedToHapCodes(const uintptr_t* genoarr, const uintptr_t* phaseinfo, uint32_t variant_batch_size, int32_t* hap0_codes_iter, int32_t* hap1_codes_iter) {
  // assumes genoarr and phaseinfo have already been transposed
  const uint32_t word_ct_m1 = (variant_batch_size - 1) / kBitsPerWordD2;
  const Halfword* phaseinfo_alias = R_CAST(const Halfword*, phaseinfo);
  uint32_t subgroup_len = kBitsPerWordD2;
  for (uint32_t widx = 0; ; ++widx) {
    if (widx >= word_ct_m1) {
      if (widx > word_ct_m1) {
        return;
      }
      subgroup_len = ModNz(variant_batch_size, kBitsPerWordD2);
    }
    uintptr_t geno_word = genoarr[widx];
    uintptr_t phaseinfo_hw = phaseinfo_alias[widx];
    for (uint32_t uii = 0; uii != subgroup_len; ++uii) {
      const uintptr_t cur_pgeno_code = (geno_word & 3) + 4 * (phaseinfo_hw & 1);
      *hap0_codes_iter++ = kGenoToHap0Code[cur_pgeno_code];
      *hap1_codes_iter++ = kGenoToHap1Code[cur_pgeno_code];
      geno_word >>= 2;
      phaseinfo_hw >>= 1;
    }
  }
}

// todo: use GenoarrLookup256x4bx4()
static const float kGenoToFloat[4] = {0.0, 1.0, 2.0, -9.0};

void Dosage16ToFloatsMinus9(const uintptr_t* genoarr, const uintptr_t* dosage_present, const uint16_t* dosage_main, uint32_t sample_ct, uint32_t dosage_ct, float* geno_float) {
  const uint32_t word_ct_m1 = (sample_ct - 1) / kBitsPerWordD2;
  float* write_iter = geno_float;
  uint32_t subgroup_len = kBitsPerWordD2;
  for (uint32_t widx = 0; ; ++widx) {
    if (widx >= word_ct_m1) {
      if (widx > word_ct_m1) {
        break;
      }
      subgroup_len = ModNz(sample_ct, kBitsPerWordD2);
    }
    uintptr_t geno_word = genoarr[widx];
    for (uint32_t uii = 0; uii != subgroup_len; ++uii) {
      *write_iter++ = kGenoToFloat[geno_word & 3];
      geno_word >>= 2;
    }
  }
  if (dosage_ct) {
    const uint16_t* dosage_main_iter = dosage_main;
    uintptr_t sample_uidx_base = 0;
    uintptr_t cur_bits = dosage_present[0];
    for (uint32_t dosage_idx = 0; dosage_idx != dosage_ct; ++dosage_idx) {
      const uintptr_t sample_uidx = BitIter1(dosage_present, &sample_uidx_base, &cur_bits);
      // multiply by 2^{-14}
      geno_float[sample_uidx] = S_CAST(float, *dosage_main_iter++) * S_CAST(float, 0.00006103515625);
    }
  }
}

void Dosage16ToDoubles(const double* geno_double_pair_table, const uintptr_t* genoarr, const uintptr_t* dosage_present, const uint16_t* dosage_main, uint32_t sample_ct, uint32_t dosage_ct, double* geno_double) {
  GenoarrLookup16x8bx2(genoarr, geno_double_pair_table, sample_ct, geno_double);
  if (dosage_ct) {
    const uint16_t* dosage_main_iter = dosage_main;
    uintptr_t sample_uidx_base = 0;
    uintptr_t cur_bits = dosage_present[0];
    for (uint32_t dosage_idx = 0; dosage_idx != dosage_ct; ++dosage_idx) {
      const uintptr_t sample_uidx = BitIter1(dosage_present, &sample_uidx_base, &cur_bits);
      geno_double[sample_uidx] = S_CAST(double, *dosage_main_iter++) * 0.00006103515625;
    }
  }
}

BoolErr Dosage16ToDoublesMeanimpute(const uintptr_t* genoarr, const uintptr_t* dosage_present, const uint16_t* dosage_main, uint32_t sample_ct, uint32_t dosage_ct, double* geno_double) {
  STD_ARRAY_DECL(uint32_t, 4, genocounts);
  double geno_double_pair_buf[32] ALIGNV16;
  if (!dosage_ct) {
    GenoarrCountFreqsUnsafe(genoarr, sample_ct, genocounts);
    const double* geno_double_pair_table = kGenoDoublePairs;
    if (genocounts[3]) {
      const uint32_t denom = sample_ct - genocounts[3];
      if (!denom) {
        return 1;
      }
      const uint32_t numer = genocounts[1] + 2 * genocounts[2];
      const double missing_val = u63tod(numer) / u31tod(denom);
      geno_double_pair_buf[0] = 0.0;
      geno_double_pair_buf[2] = 1.0;
      geno_double_pair_buf[4] = 2.0;
      geno_double_pair_buf[6] = missing_val;
      InitLookup16x8bx2(geno_double_pair_buf);
      geno_double_pair_table = geno_double_pair_buf;
    }
    GenoarrLookup16x8bx2(genoarr, geno_double_pair_table, sample_ct, geno_double);
    return 0;
  }
  // In the generic case, it may be faster to check for the existence of a
  // missing value before calling GenoarrCountInvsubsetFreqs2() (since if there
  // are no missing values, we don't need to count at all).  However, we assume
  // the caller is using this function over Dosage16ToDoubles() for a reason.
  GenoarrCountInvsubsetFreqs2(genoarr, dosage_present, sample_ct, sample_ct - dosage_ct, genocounts);
  const double* geno_double_pair_table = kGenoDoublePairs;
  if (genocounts[3]) {
    uint64_t denom = sample_ct - genocounts[3];
    if (!denom) {
      return 1;
    }
    denom *= 16384LLU;
    uint64_t numer = 0;
    for (uint32_t dosage_idx = 0; dosage_idx != dosage_ct; ++dosage_idx) {
      numer += dosage_main[dosage_idx];
    }
    numer += 16384LLU * (genocounts[1] + 2 * genocounts[2]);
    const double missing_val = u63tod(numer) / u63tod(denom);
    geno_double_pair_buf[0] = 0.0;
    geno_double_pair_buf[2] = 1.0;
    geno_double_pair_buf[4] = 2.0;
    geno_double_pair_buf[6] = missing_val;
    InitLookup16x8bx2(geno_double_pair_buf);
    geno_double_pair_table = geno_double_pair_buf;
  }
  GenoarrLookup16x8bx2(genoarr, geno_double_pair_table, sample_ct, geno_double);
  uintptr_t sample_uidx_base = 0;
  uintptr_t cur_bits = dosage_present[0];
  for (uint32_t dosage_idx = 0; dosage_idx != dosage_ct; ++dosage_idx) {
    const uintptr_t sample_uidx = BitIter1(dosage_present, &sample_uidx_base, &cur_bits);
    geno_double[sample_uidx] = S_CAST(double, dosage_main[dosage_idx]) * 0.00006103515625;
  }
  return 0;
}

// Returns (first haplotype dosage) - (second haplotype dosage) for a sample
// with an explicit dosage, in 1/16384 units, following the plink2
// --export vcf-dosage=HDS convention:
// * explicit dosage-phase: stored difference.
// * hardcall-phased het: the largest difference consistent with the dosage,
//   with the sign taken from phaseinfo.
// * otherwise: 0 (dosage split evenly).
// *dphase_delta_iterp must be advanced in lockstep with the dosage_present
// bits, so this must be called in increasing sample index order.
static inline int32_t DosagePhasedDelta(const PgenVariant* pgvp, uintptr_t sample_uidx, uint32_t dosage_int, const int16_t** dphase_delta_iterp) {
  if (pgvp->dphase_ct && IsSet(pgvp->dphase_present, sample_uidx)) {
    const int32_t delta = **dphase_delta_iterp;
    *dphase_delta_iterp += 1;
    return delta;
  }
  if (pgvp->phasepresent_ct && IsSet(pgvp->phasepresent, sample_uidx)) {
    const int32_t homdist = (dosage_int > 16384)? (32768 - dosage_int) : dosage_int;
    return IsSet(pgvp->phaseinfo, sample_uidx)? homdist : -homdist;
  }
  return 0;
}

static const float kGenoToHapFloats[8] = {0.0, 0.0, 0.5, 0.5, 1.0, 1.0, -9.0, -9.0};

void PhasedDosage16ToFloatsMinus9(const PgenVariant* pgvp, uint32_t sample_ct, float* hap_dosages) {
  const uintptr_t* genoarr = pgvp->genovec;
  const uint32_t word_ct_m1 = (sample_ct - 1) / kBitsPerWordD2;
  float* write_iter = hap_dosages;
  uint32_t subgroup_len = kBitsPerWordD2;
  for (uint32_t widx = 0; ; ++widx) {
    if (widx >= word_ct_m1) {
      if (widx > word_ct_m1) {
        break;
      }
      subgroup_len = ModNz(sample_ct, kBitsPerWordD2);
    }
    uintptr_t geno_word = genoarr[widx];
    for (uint32_t uii = 0; uii != subgroup_len; ++uii) {
      const uint32_t cur_geno = geno_word & 3;
      write_iter[0] = kGenoToHapFloats[2 * cur_geno];
      write_iter[1] = kGenoToHapFloats[2 * cur_geno + 1];
      write_iter = &(write_iter[2]);
      geno_word >>= 2;
    }
  }
  const uint32_t phasepresent_ct = pgvp->phasepresent_ct;
  if (phasepresent_ct) {
    const uintptr_t* phasepresent = pgvp->phasepresent;
    const uintptr_t* phaseinfo = pgvp->phaseinfo;
    uintptr_t sample_uidx_base = 0;
    uintptr_t cur_bits = phasepresent[0];
    for (uint32_t phased_idx = 0; phased_idx != phasepresent_ct; ++phased_idx) {
      const uintptr_t sample_uidx = BitIter1(phasepresent, &sample_uidx_base, &cur_bits);
      // phaseinfo bit set: 1|0
      const uint32_t first_hap_alt = IsSet(phaseinfo, sample_uidx);
      hap_dosages[2 * sample_uidx] = S_CAST(float, first_hap_alt);
      hap_dosages[2 * sample_uidx + 1] = S_CAST(float, 1 - first_hap_alt);
    }
  }
  const uint32_t dosage_ct = pgvp->dosage_ct;
  if (dosage_ct) {
    const uintptr_t* dosage_present = pgvp->dosage_present;
    const uint16_t* dosage_main = pgvp->dosage_main;
    const int16_t* dphase_delta_iter = pgvp->dphase_delta;
    uintptr_t sample_uidx_base = 0;
    uintptr_t cur_bits = dosage_present[0];
    for (uint32_t dosage_idx = 0; dosage_idx != dosage_ct; ++dosage_idx) {
      const uintptr_t sample_uidx = BitIter1(dosage_present, &sample_uidx_base, &cur_bits);
      const int32_t dosage_int = dosage_main[dosage_idx];
      const int32_t delta = DosagePhasedDelta(pgvp, sample_uidx, dosage_int, &dphase_delta_iter);
      // multiply by 2^{-15}
      hap_dosages[2 * sample_uidx] = S_CAST(float, dosage_int + delta) * S_CAST(float, 0.000030517578125);
      hap_dosages[2 * sample_uidx + 1] = S_CAST(float, dosage_int - delta) * S_CAST(float, 0.000030517578125);
    }
  }
}

static const double kGenoToHapDoubles[8] = {0.0, 0.0, 0.5, 0.5, 1.0, 1.0, -9.0, -9.0};

void PhasedDosage16ToDoublesMinus9(const PgenVariant* pgvp, uint32_t sample_ct, double* hap_dosages) {
  const uintptr_t* genoarr = pgvp->genovec;
  const uint32_t word_ct_m1 = (sample_ct - 1) / kBitsPerWordD2;
  double* write_iter = hap_dosages;
  uint32_t subgroup_len = kBitsPerWordD2;
  for (uint32_t widx = 0; ; ++widx) {
    if (widx >= word_ct_m1) {
      if (widx > word_ct_m1) {
        break;
      }
      subgroup_len = ModNz(sample_ct, kBitsPerWordD2);
    }
    uintptr_t geno_word = genoarr[widx];
    for (uint32_t uii = 0; uii != subgroup_len; ++uii) {
      const uint32_t cur_geno = geno_word & 3;
      write_iter[0] = kGenoToHapDoubles[2 * cur_geno];
      write_iter[1] = kGenoToHapDoubles[2 * cur_geno + 1];
      write_iter = &(write_iter[2]);
      geno_word >>= 2;
    }
  }
  const uint32_t phasepresent_ct = pgvp->phasepresent_ct;
  if (phasepresent_ct) {
    const uintptr_t* phasepresent = pgvp->phasepresent;
    const uintptr_t* phaseinfo = pgvp->phaseinfo;
    uintptr_t sample_uidx_base = 0;
    uintptr_t cur_bits = phasepresent[0];
    for (uint32_t phased_idx = 0; phased_idx != phasepresent_ct; ++phased_idx) {
      const uintptr_t sample_uidx = BitIter1(phasepresent, &sample_uidx_base, &cur_bits);
      const uint32_t first_hap_alt = IsSet(phaseinfo, sample_uidx);
      hap_dosages[2 * sample_uidx] = u31tod(first_hap_alt);
      hap_dosages[2 * sample_uidx + 1] = u31tod(1 - first_hap_alt);
    }
  }
  const uint32_t dosage_ct = pgvp->dosage_ct;
  if (dosage_ct) {
    const uintptr_t* dosage_present = pgvp->dosage_present;
    const uint16_t* dosage_main = pgvp->dosage_main;
    const int16_t* dphase_delta_iter = pgvp->dphase_delta;
    uintptr_t sample_uidx_base = 0;
    uintptr_t cur_bits = dosage_present[0];
    for (uint32_t dosage_idx = 0; dosage_idx != dosage_ct; ++dosage_idx) {
      const uintptr_t sample_uidx = BitIter1(dosage_present, &sample_uidx_base, &cur_bits);
      const int32_t dosage_int = dosage_main[dosage_idx];
      const int32_t delta = DosagePhasedDelta(pgvp, sample_uidx, dosage_int, &dphase_delta_iter);
      hap_dosages[2 * sample_uidx] = S_CAST(double, dosage_int + delta) * 0.000030517578125;
      hap_dosages[2 * sample_uidx + 1] = S_CAST(double, dosage_int - delta) * 0.000030517578125;
    }
  }
}

void AlleleCodesToHapDosageFloatsMinus9(const int32_t* allele_codes, const unsigned char* phasebytes, uint32_t sample_ct, int32_t allele_idx, float* hap_dosages) {
  for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
    const int32_t code0 = allele_codes[2 * sample_idx];
    if (code0 < 0) {
      hap_dosages[2 * sample_idx] = S_CAST(float, -9.0);
      hap_dosages[2 * sample_idx + 1] = S_CAST(float, -9.0);
      continue;
    }
    const uint32_t hap0_match = (code0 == allele_idx);
    const uint32_t hap1_match = (allele_codes[2 * sample_idx + 1] == allele_idx);
    if ((hap0_match != hap1_match) && (!phasebytes[sample_idx])) {
      hap_dosages[2 * sample_idx] = S_CAST(float, 0.5);
      hap_dosages[2 * sample_idx + 1] = S_CAST(float, 0.5);
    } else {
      hap_dosages[2 * sample_idx] = S_CAST(float, hap0_match);
      hap_dosages[2 * sample_idx + 1] = S_CAST(float, hap1_match);
    }
  }
}

void AlleleCodesToHapDosageDoublesMinus9(const int32_t* allele_codes, const unsigned char* phasebytes, uint32_t sample_ct, int32_t allele_idx, double* hap_dosages) {
  for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
    const int32_t code0 = allele_codes[2 * sample_idx];
    if (code0 < 0) {
      hap_dosages[2 * sample_idx] = -9.0;
      hap_dosages[2 * sample_idx + 1] = -9.0;
      continue;
    }
    const uint32_t hap0_match = (code0 == allele_idx);
    const uint32_t hap1_match = (allele_codes[2 * sample_idx + 1] == allele_idx);
    if ((hap0_match != hap1_match) && (!phasebytes[sample_idx])) {
      hap_dosages[2 * sample_idx] = 0.5;
      hap_dosages[2 * sample_idx + 1] = 0.5;
    } else {
      hap_dosages[2 * sample_idx] = u31tod(hap0_match);
      hap_dosages[2 * sample_idx + 1] = u31tod(hap1_match);
    }
  }
}

// Shared by MultiallelicDosagesToHapDosage{Floats,Doubles}(); exactly one of
// hap_floats and hap_doubles is non-null.
static void MultiallelicDosagesToHapDosageMain(const PgenVariant* pgvp, uint32_t allele_idx, float* hap_floats, double* hap_doubles) {
  const uint32_t dosage_ct = pgvp->dosage_ct;
  if (!dosage_ct) {
    return;
  }
  const uintptr_t* dosage_present = pgvp->dosage_present;
  const uint16_t* dosage_main = pgvp->dosage_main;
  const uint32_t dphase_ct = pgvp->dphase_ct;
  const uintptr_t* dphase_present = pgvp->dphase_present;
  const int16_t* dphase_delta_iter = pgvp->dphase_delta;
  const uint32_t multidosage_sample_ct = pgvp->multidosage_sample_ct;
  const uintptr_t* multidosage_present = pgvp->multidosage_present;
  const unsigned char* multidosage_cts_iter = pgvp->multidosage_cts;
  const AlleleCode* multidosage_codes_iter = pgvp->multidosage_codes;
  const uint16_t* multidosage_vals_iter = pgvp->multidosage_vals;
  const uint32_t multidphase_sample_ct = pgvp->multidphase_sample_ct;
  const uintptr_t* multidphase_present = pgvp->multidphase_present;
  const unsigned char* multidphase_cts_iter = pgvp->multidphase_cts;
  const AlleleCode* multidphase_codes_iter = pgvp->multidphase_codes;
  const int16_t* multidphase_delta_iter = pgvp->multidphase_delta;
  uintptr_t sample_uidx_base = 0;
  uintptr_t cur_bits = dosage_present[0];
  for (uint32_t dosage_idx = 0; dosage_idx != dosage_ct; ++dosage_idx) {
    const uintptr_t sample_uidx = BitIter1(dosage_present, &sample_uidx_base, &cur_bits);
    // u: allele_idx's dosage (16384 = one copy); d: its haplotype difference
    // (first minus second, same units).  Haplotype dosages are (u + d) / 32768
    // and (u - d) / 32768.
    const int32_t alt_dosage = dosage_main[dosage_idx];
    int32_t rare_dosage_sum = 0;
    int32_t u = 0;
    if (multidosage_sample_ct && IsSet(multidosage_present, sample_uidx)) {
      const uint32_t entry_ct = *multidosage_cts_iter++;
      for (uint32_t entry_idx = 0; entry_idx != entry_ct; ++entry_idx) {
        const uint32_t code = *multidosage_codes_iter++;
        const int32_t val = *multidosage_vals_iter++;
        rare_dosage_sum += val;
        if (code == allele_idx) {
          u = val;
        }
      }
    }
    if (!allele_idx) {
      u = 32768 - alt_dosage;
    } else if (allele_idx == 1) {
      u = alt_dosage - rare_dosage_sum;
    }
    int32_t d = 0;
    if (dphase_ct && IsSet(dphase_present, sample_uidx)) {
      const int32_t alt_delta = *dphase_delta_iter++;
      int32_t rare_delta_sum = 0;
      if (multidphase_sample_ct && IsSet(multidphase_present, sample_uidx)) {
        const uint32_t entry_ct = *multidphase_cts_iter++;
        for (uint32_t entry_idx = 0; entry_idx != entry_ct; ++entry_idx) {
          const uint32_t code = *multidphase_codes_iter++;
          const int32_t val = *multidphase_delta_iter++;
          rare_delta_sum += val;
          if (code == allele_idx) {
            d = val;
          }
        }
      }
      if (!allele_idx) {
        d = -alt_delta;
      } else if (allele_idx == 1) {
        d = alt_delta - rare_delta_sum;
      }
    }
    // multiply by 2^{-15}
    if (hap_floats) {
      hap_floats[2 * sample_uidx] = S_CAST(float, u + d) * S_CAST(float, 0.000030517578125);
      hap_floats[2 * sample_uidx + 1] = S_CAST(float, u - d) * S_CAST(float, 0.000030517578125);
    } else {
      hap_doubles[2 * sample_uidx] = S_CAST(double, u + d) * 0.000030517578125;
      hap_doubles[2 * sample_uidx + 1] = S_CAST(double, u - d) * 0.000030517578125;
    }
  }
}

void MultiallelicDosagesToHapDosageFloats(const PgenVariant* pgvp, uint32_t allele_idx, float* hap_dosages) {
  MultiallelicDosagesToHapDosageMain(pgvp, allele_idx, hap_dosages, nullptr);
}

void MultiallelicDosagesToHapDosageDoubles(const PgenVariant* pgvp, uint32_t allele_idx, double* hap_dosages) {
  MultiallelicDosagesToHapDosageMain(pgvp, allele_idx, nullptr, hap_dosages);
}

double LinearCombinationMeanimpute(const double* weights, const uintptr_t* genoarr, const uintptr_t* dosage_present, const uint16_t* dosage_main, uint32_t sample_ct, uint32_t dosage_ct) {
  const uint32_t word_ct = DivUp(sample_ct, kBitsPerWordD2);
  double result = 0.0;
  double result2 = 0.0;
  double miss_weight = 0.0;
  if (!dosage_ct) {
    for (uint32_t widx = 0; widx != word_ct; ++widx) {
      const uintptr_t geno_word = genoarr[widx];
      if (!geno_word) {
        continue;
      }
      const double* cur_weights = &(weights[widx * kBitsPerWordD2]);
      uintptr_t geno_word1 = geno_word & kMask5555;
      uintptr_t geno_word2 = (geno_word >> 1) & kMask5555;
      uintptr_t geno_missing_word = geno_word1 & geno_word2;
      geno_word1 ^= geno_missing_word;
      while (geno_word1) {
        const uint32_t sample_idx_lowbits = ctzw(geno_word1) / 2;
        result += cur_weights[sample_idx_lowbits];
        geno_word1 &= geno_word1 - 1;
      }
      geno_word2 ^= geno_missing_word;
      while (geno_word2) {
        const uint32_t sample_idx_lowbits = ctzw(geno_word2) / 2;
        result2 += cur_weights[sample_idx_lowbits];
        geno_word2 &= geno_word2 - 1;
      }
      while (geno_missing_word) {
        const uint32_t sample_idx_lowbits = ctzw(geno_missing_word) / 2;
        miss_weight += cur_weights[sample_idx_lowbits];
        geno_missing_word &= geno_missing_word - 1;
      }
    }
    result += 2 * result2;
    if (miss_weight != 0.0) {
      // bugfix (29 Oct 2019): previous mean-imputation formula was based on
      // *weighted* MAF, which was obviously nonsense when negative weights
      // were present.
      STD_ARRAY_DECL(uint32_t, 4, genocounts);
      GenoarrCountFreqsUnsafe(genoarr, sample_ct, genocounts);
      const double numer = u63tod(genocounts[1] + 2 * genocounts[2]);
      const double denom = u31tod(sample_ct - genocounts[3]);
      result += miss_weight * (numer / denom);
    }
    return result;
  }
  const Halfword* dosage_present_hws = R_CAST(const Halfword*, dosage_present);
  uint32_t onealt_ct = 0;
  uint32_t twoalt_ct = 0;
  uint32_t missing_ct = 0;
  for (uint32_t widx = 0; widx != word_ct; ++widx) {
    const uintptr_t geno_word = genoarr[widx];
    if (geno_word) {
      const double* cur_weights = &(weights[widx * kBitsPerWordD2]);
      uintptr_t geno_word1 = geno_word & kMask5555;
      uintptr_t geno_word2 = (geno_word >> 1) & kMask5555;
      uintptr_t geno_missing_word = geno_word1 & geno_word2;
      const uintptr_t dosage_word = UnpackHalfwordToWord(dosage_present_hws[widx]);
      const uintptr_t mask_word = ~(geno_missing_word | dosage_word);
      // samples with a dosage are handled below, don't mean-impute them
      geno_missing_word &= ~dosage_word;
      geno_word1 &= mask_word;
      while (geno_word1) {
        const uint32_t sample_idx_lowbits = ctzw(geno_word1) / 2;
        result += cur_weights[sample_idx_lowbits];
        // probably sparse enough that this is faster than popcount?
        ++onealt_ct;
        geno_word1 &= geno_word1 - 1;
      }
      geno_word2 &= mask_word;
      while (geno_word2) {
        const uint32_t sample_idx_lowbits = ctzw(geno_word2) / 2;
        result2 += cur_weights[sample_idx_lowbits];
        ++twoalt_ct;
        geno_word2 &= geno_word2 - 1;
      }
      while (geno_missing_word) {
        const uint32_t sample_idx_lowbits = ctzw(geno_missing_word) / 2;
        miss_weight += cur_weights[sample_idx_lowbits];
        ++missing_ct;
        geno_missing_word &= geno_missing_word - 1;
      }
    }
  }
  result += result2 * 2;
  const uint16_t* dosage_main_iter = dosage_main;
  double resultx = 0.0;
  uintptr_t sample_uidx_base = 0;
  uintptr_t cur_bits = dosage_present[0];
  if (miss_weight == 0.0) {
    for (uint32_t dosage_idx = 0; dosage_idx != dosage_ct; ++dosage_idx) {
      const uintptr_t sample_uidx = BitIter1(dosage_present, &sample_uidx_base, &cur_bits);
      resultx += S_CAST(double, *dosage_main_iter++) * weights[sample_uidx];
    }
    result += 0.00006103515625 * resultx;
    return result;
  }
  // Also need to track dosage-sum for mean-imputation.
  uint64_t dosage_sum = 0;
  for (uint32_t dosage_idx = 0; dosage_idx != dosage_ct; ++dosage_idx) {
    const uintptr_t sample_uidx = BitIter1(dosage_present, &sample_uidx_base, &cur_bits);
    const uint32_t cur_dosage = *dosage_main_iter++;
    dosage_sum += cur_dosage;
    resultx += u31tod(cur_dosage) * weights[sample_uidx];
  }
  result += 0.00006103515625 * resultx;
  const double numer = u63tod(16384 * S_CAST(uint64_t, onealt_ct + 2 * twoalt_ct) + dosage_sum);
  const double denom = 16384 * u31tod(sample_ct - missing_ct);
  result += miss_weight * (numer / denom);
  return result;
}

void BytesToBitsUnsafe(const uint8_t* boolbytes, uint32_t sample_ct, uintptr_t* bitarr) {
  const uint32_t ull_ct_m1 = (sample_ct - 1) / 8;
  const unsigned char* boolbytes_uc = DowncastKToUc(boolbytes);
  unsigned char* write_alias = DowncastToUc(bitarr);
  for (uint32_t ullidx = 0; ; ++ullidx) {
    uint64_t cur_ull;
    if (ullidx >= ull_ct_m1) {
      if (ullidx > ull_ct_m1) {
        return;
      }
      cur_ull = SubU64Load(&(boolbytes_uc[ullidx * sizeof(int64_t)]), ModNz(sample_ct, 8));
    } else {
      CopyFromUnalignedOffsetU64(&cur_ull, boolbytes_uc, ullidx);
    }
    // assuming boolbytes is 0/1-valued, this multiply-and-shift maps binary
    //  h0000000g0000000f... to binary hgfedcba.
    //  ^       ^       ^
    //  |       |       |
    // 56      48      40
    // (the constant has bits 0, 7, 14, 21, 28, 35, 42, and 49 set)
    // (can also use _pext_u64() in AVX2 case)
    write_alias[ullidx] = S_CAST(unsigned char, (cur_ull * 0x2040810204081LLU) >> 49);
  }
}

void BytesToGenoarrUnsafe(const int8_t* genobytes, uint32_t sample_ct, uintptr_t* genoarr) {
  const uint32_t word_ct_m1 = (sample_ct - 1) / kBytesPerWord;
  const unsigned char* genobytes_uc = DowncastKToUc(genobytes);
  Quarterword* write_alias = R_CAST(Quarterword*, genoarr);
  for (uint32_t widx = 0; ; ++widx) {
    uintptr_t ww;
    if (widx >= word_ct_m1) {
      if (widx > word_ct_m1) {
        return;
      }
      ww = SubwordLoad(&(genobytes_uc[widx * kBytesPerWord]), ModNz(sample_ct, kBytesPerWord));
    } else {
      CopyFromUnalignedOffsetW(&ww, genobytes_uc, widx);
    }
    write_alias[widx] = Pack0303Mask(ww);
  }
}

void AlleleCodesToGenoarrUnsafe(const int32_t* allele_codes, const unsigned char* phasepresent_bytes, uint32_t sample_ct, uintptr_t* genoarr, uintptr_t* phasepresent, uintptr_t* phaseinfo) {
  // - If phasepresent_bytes is nullptr, phasepresent is not updated.  In this
  //   case, phaseinfo is updated iff it's not nullptr.  It's okay for both
  //   phasepresent and phaseinfo to be nullptr here.
  // - Otherwise, phasepresent and phaseinfo are always updated; neither can be
  //   nullptr.
  // - Trailing bits of phasepresent/phaseinfo may not be zeroed out.
  const uint32_t word_ct_m1 = (sample_ct - 1) / kBitsPerWordD2;
  uint32_t subgroup_len = kBitsPerWordD2;
  const uint32_t* read_alias = R_CAST(const uint32_t*, allele_codes);
  Halfword* phaseinfo_alias = R_CAST(Halfword*, phaseinfo);
  if (!phasepresent_bytes) {
    for (uint32_t widx = 0; ; ++widx) {
      if (widx >= word_ct_m1) {
        if (widx > word_ct_m1) {
          return;
        }
        subgroup_len = ModNz(sample_ct, kBitsPerWordD2);
      }
      uintptr_t geno_write_word = 0;
      if (!phaseinfo) {
        for (uint32_t uii = 0; uii != subgroup_len; ++uii) {
          // 0,0 -> 0
          // 0,1 or 1,0 -> 1
          // 1,1 -> 2
          // -9,-9 -> 3
          // undefined behavior on e.g. 0,2
          const uint32_t first_code = *read_alias++;
          const uint32_t second_code = *read_alias++;
          uintptr_t cur_geno;
          if (first_code <= 1) {
            cur_geno = first_code + second_code;
          } else {
            // todo: test whether branchless is better
            // (in practice, this will usually be predictable?)
            cur_geno = 3;
          }
          geno_write_word |= (cur_geno << (uii * 2));
        }
      } else {
        Halfword phaseinfo_write_hw = 0;
        for (uint32_t uii = 0; uii != subgroup_len; ++uii) {
          // set phaseinfo_write_hw bit iff 1,0
          const uint32_t first_code = *read_alias++;
          const uint32_t second_code = *read_alias++;
          uintptr_t cur_geno;
          if (first_code <= 1) {
            cur_geno = first_code + second_code;
            phaseinfo_write_hw |= (cur_geno & first_code) << uii;
          } else {
            // todo: test whether branchless is better
            // (in practice, this will usually be predictable?)
            cur_geno = 3;
          }
          geno_write_word |= (cur_geno << (uii * 2));
        }
        phaseinfo_alias[widx] = phaseinfo_write_hw;
      }
      genoarr[widx] = geno_write_word;
    }
  }
  const unsigned char* phasepresent_bytes_iter = phasepresent_bytes;
  Halfword* phasepresent_alias = R_CAST(Halfword*, phasepresent);
  for (uint32_t widx = 0; ; ++widx) {
    if (widx >= word_ct_m1) {
      if (widx > word_ct_m1) {
        return;
      }
      subgroup_len = ModNz(sample_ct, kBitsPerWordD2);
    }
    uintptr_t geno_write_word = 0;
    Halfword phasepresent_write_hw = 0;
    Halfword phaseinfo_write_hw = 0;
    for (uint32_t uii = 0; uii != subgroup_len; ++uii) {
      const uint32_t first_code = *read_alias++;
      const uint32_t second_code = *read_alias++;
      uintptr_t cur_geno;
      if (first_code <= 1) {
        cur_geno = first_code + second_code;
        const uint32_t cur_phasepresent = cur_geno & phasepresent_bytes_iter[uii];
        phasepresent_write_hw |= cur_phasepresent << uii;
        phaseinfo_write_hw |= (cur_phasepresent & first_code) << uii;
      } else {
        cur_geno = 3;
      }
      geno_write_word |= (cur_geno << (uii * 2));
    }
    phasepresent_bytes_iter = &(phasepresent_bytes_iter[subgroup_len]);
    phasepresent_alias[widx] = phasepresent_write_hw;
    phaseinfo_alias[widx] = phaseinfo_write_hw;
    genoarr[widx] = geno_write_word;
  }
}

// Does not clear trailing bits of genovec, phasepresent, or phaseinfo.
// Returns max(2, 1 + max allele code) if allele_codes is valid, -1 if invalid.
int32_t ConvertMultiAlleleCodesUnsafe(const int32_t* allele_codes, const unsigned char* phasepresent_bytes, uint32_t sample_ct, uintptr_t* genoarr, uintptr_t* patch_01_set, AlleleCode* patch_01_vals, uintptr_t* patch_10_set, AlleleCode* patch_10_vals, uint32_t* patch_01_ctp, uint32_t* patch_10_ctp, uintptr_t* phasepresent, uintptr_t* phaseinfo) {
  const uint32_t sample_ctl = DivUp(sample_ct, kBitsPerWord);
  const uint32_t word_ct_m1 = (sample_ct - 1) / kBitsPerWordD2;
  uint32_t subgroup_len = kBitsPerWordD2;
  const uint32_t* read_alias = R_CAST(const uint32_t*, allele_codes);
  if (phasepresent_bytes) {
    BytesToBitsUnsafe(phasepresent_bytes, sample_ct, phasepresent);
  }
  Halfword* phasepresent_alias = R_CAST(Halfword*, phasepresent);
  Halfword* phaseinfo_alias = R_CAST(Halfword*, phaseinfo);
  // todo: try scanning allele_codes for its maximum value upfront, instead of
  // checking in inner loops; then mirror PglMultiallelicDenseToSparse() in
  // valid multiallelic case, and call AlleleCodesToGenoarrUnsafe() otherwise.
  ZeroWArr(sample_ctl, patch_01_set);
  ZeroWArr(sample_ctl, patch_10_set);
  uint32_t max_allele_code = 1;
  Halfword* patch_01_set_alias = R_CAST(Halfword*, patch_01_set);
  Halfword* patch_10_set_alias = R_CAST(Halfword*, patch_10_set);
  AlleleCode* patch_01_iter = patch_01_vals;
  AlleleCode* patch_10_iter = patch_10_vals;
  for (uint32_t widx = 0; ; ++widx) {
    if (widx >= word_ct_m1) {
      if (widx > word_ct_m1) {
        if (max_allele_code >= kPglMaxAlleleCt) {
          return -1;
        }
        *patch_01_ctp = patch_01_iter - patch_01_vals;
        *patch_10_ctp = (patch_10_iter - patch_10_vals) >> 1;
        return S_CAST(int32_t, max_allele_code + 1);
      }
      subgroup_len = ModNz(sample_ct, kBitsPerWordD2);
    }
    uintptr_t geno_write_word = 0;
    Halfword phaseinfo_write_hw = 0;
    Halfword het_2_hw = 0;
    for (uint32_t uii = 0; uii != subgroup_len; ++uii) {
      // 0,0 -> 0
      // 0,x or x,0 -> 1
      // x,y -> 2
      // -9,-9 -> 3
      const uint32_t first_code = *read_alias++;
      const uint32_t second_code = *read_alias++;
      uintptr_t cur_geno = 0;
      if (first_code == 0) {
        if (second_code != 0) {
          cur_geno = 1;
          if (second_code > 1) {
            if (second_code > max_allele_code) {
              max_allele_code = second_code;
            }
            patch_01_set_alias[widx] |= 1U << uii;
            // If second_code is actually out-of-range, harmlessly truncate
            // here, and error out before function return.
            // (this code is correct without the static-cast, but may as well
            // be explicit about where truncation could happen.)
            *patch_01_iter++ = S_CAST(AlleleCode, second_code);
          }
        }
      } else if (first_code == 0xfffffff7U) {
        if (second_code != 0xfffffff7U) {
          return -1;
        }
        cur_geno = 3;
      } else {
        // first_code >= 1
        if (second_code == 0) {
          cur_geno = 1;
          phaseinfo_write_hw |= 1U << uii;
          if (first_code > 1) {
            if (first_code > max_allele_code) {
              max_allele_code = first_code;
            }
            patch_01_set_alias[widx] |= 1U << uii;
            *patch_01_iter++ = S_CAST(AlleleCode, first_code);
          }
        } else {
          cur_geno = 2;
          if (first_code <= second_code) {
            if (second_code > 1) {
              if (second_code > max_allele_code) {
                max_allele_code = second_code;
              }
              patch_10_set_alias[widx] |= 1U << uii;
              *patch_10_iter++ = S_CAST(AlleleCode, first_code);
              *patch_10_iter++ = S_CAST(AlleleCode, second_code);
              if (first_code != second_code) {
                het_2_hw |= 1U << uii;
              }
            }
          } else {
            // first_code > second_code
            if (first_code > max_allele_code) {
              max_allele_code = first_code;
            }
            phaseinfo_write_hw |= 1U << uii;
            patch_10_set_alias[widx] |= 1U << uii;
            het_2_hw |= 1U << uii;
            *patch_10_iter++ = S_CAST(AlleleCode, second_code);
            *patch_10_iter++ = S_CAST(AlleleCode, first_code);
          }
        }
      }
      geno_write_word |= (cur_geno << (uii * 2));
    }
    genoarr[widx] = geno_write_word;
    if (phasepresent_bytes) {
      const uintptr_t het_1_word = geno_write_word & (~(geno_write_word >> 1)) & kMask5555;
      Halfword het_hw = het_2_hw | PackWordToHalfword(het_1_word);
      phasepresent_alias[widx] &= het_hw;
    }
    if (phaseinfo_alias) {
      phaseinfo_alias[widx] = phaseinfo_write_hw;
    }
  }
}

static inline uint32_t BiallelicDosage16Halfdist(uint32_t dosage_int) {
  const uint32_t dosage_int_rem = dosage_int & 16383;
  return abs_i32(S_CAST(int32_t, dosage_int_rem) - 8192);
}

void FloatsToDosage16(const float* floatarr, uint32_t sample_ct, uint32_t hard_call_halfdist, uintptr_t* genoarr, uintptr_t* dosage_present, uint16_t* dosage_main, uint32_t* dosage_ct_ptr) {
  const uint32_t word_ct_m1 = (sample_ct - 1) / kBitsPerWordD2;
  const float* read_iter = floatarr;
  Halfword* dosage_present_alias = R_CAST(Halfword*, dosage_present);
  uint16_t* dosage_main_iter = dosage_main;
  uint32_t subgroup_len = kBitsPerWordD2;
  for (uint32_t widx = 0; ; ++widx) {
    if (widx >= word_ct_m1) {
      if (widx > word_ct_m1) {
        if (widx % 2) {
          dosage_present_alias[widx] = 0;
        }
        break;
      }
      subgroup_len = ModNz(sample_ct, kBitsPerWordD2);
    }
    uintptr_t geno_word = 0;
    uint32_t dosage_present_hw = 0;
    for (uint32_t sample_idx_lowbits = 0; sample_idx_lowbits != subgroup_len; ++sample_idx_lowbits) {
      // 0..2 -> 0..32768
      const float fxx = (*read_iter++) * 16384 + 0.5;
      uintptr_t cur_geno = 3;
      if ((fxx >= 0.0) && (fxx < 32769)) {
        uint32_t dosage_int = S_CAST(int32_t, fxx);
        const uint32_t cur_halfdist = BiallelicDosage16Halfdist(dosage_int);
        if (cur_halfdist >= hard_call_halfdist) {
          cur_geno = (dosage_int + (8192 * k1LU)) / 16384;
        }
        if (cur_halfdist != 8192) {
          dosage_present_hw |= 1U << sample_idx_lowbits;
          *dosage_main_iter++ = dosage_int;
        }
      }
      geno_word |= cur_geno << (2 * sample_idx_lowbits);
    }
    genoarr[widx] = geno_word;
    dosage_present_alias[widx] = dosage_present_hw;
  }
  *dosage_ct_ptr = dosage_main_iter - dosage_main;
}

void DoublesToDosage16(const double* doublearr, uint32_t sample_ct, uint32_t hard_call_halfdist, uintptr_t* genoarr, uintptr_t* dosage_present, uint16_t* dosage_main, uint32_t* dosage_ct_ptr) {
  const uint32_t word_ct_m1 = (sample_ct - 1) / kBitsPerWordD2;
  const double* read_iter = doublearr;
  Halfword* dosage_present_alias = R_CAST(Halfword*, dosage_present);
  uint16_t* dosage_main_iter = dosage_main;
  uint32_t subgroup_len = kBitsPerWordD2;
  for (uint32_t widx = 0; ; ++widx) {
    if (widx >= word_ct_m1) {
      if (widx > word_ct_m1) {
        if (widx % 2) {
          dosage_present_alias[widx] = 0;
        }
        break;
      }
      subgroup_len = ModNz(sample_ct, kBitsPerWordD2);
    }
    uintptr_t geno_word = 0;
    uint32_t dosage_present_hw = 0;
    for (uint32_t sample_idx_lowbits = 0; sample_idx_lowbits != subgroup_len; ++sample_idx_lowbits) {
      // 0..2 -> 0..32768
      const double dxx = (*read_iter++) * 16384 + 0.5;
      uintptr_t cur_geno = 3;
      if ((dxx >= 0.0) && (dxx < 32769)) {
        uint32_t dosage_int = S_CAST(int32_t, dxx);
        const uint32_t cur_halfdist = BiallelicDosage16Halfdist(dosage_int);
        if (cur_halfdist >= hard_call_halfdist) {
          cur_geno = (dosage_int + (8192 * k1LU)) / 16384;
        }
        if (cur_halfdist != 8192) {
          dosage_present_hw |= 1U << sample_idx_lowbits;
          *dosage_main_iter++ = dosage_int;
        }
      }
      geno_word |= cur_geno << (2 * sample_idx_lowbits);
    }
    genoarr[widx] = geno_word;
    dosage_present_alias[widx] = dosage_present_hw;
  }
  *dosage_ct_ptr = dosage_main_iter - dosage_main;
}

// Shared by Sparse{Floats,Doubles}ToDosage16(); exactly one of float_vals and
// double_vals is non-null.
static void SparseToDosage16Main(const uint32_t* sample_ids, const float* float_vals, const double* double_vals, uint32_t list_len, uint32_t sample_ct, uint32_t common_geno, uint32_t hard_call_halfdist, uintptr_t* genoarr, uintptr_t* dosage_present, uint16_t* dosage_main, uint32_t* dosage_ct_ptr) {
  const uintptr_t common_word = common_geno * kMask5555;
  const uint32_t word_ct = NypCtToWordCt(sample_ct);
  for (uint32_t widx = 0; widx != word_ct; ++widx) {
    genoarr[widx] = common_word;
  }
  ZeroTrailingNyps(sample_ct, genoarr);
  ZeroWArr(BitCtToWordCt(sample_ct), dosage_present);
  uint16_t* dosage_main_iter = dosage_main;
  for (uint32_t list_idx = 0; list_idx != list_len; ++list_idx) {
    const uint32_t sample_idx = sample_ids[list_idx];
    // Same arithmetic as {Floats,Doubles}ToDosage16(), including the float
    // rounding of the scaled value.
    uint32_t in_range;
    uint32_t dosage_int = 0;
    if (float_vals) {
      // 0..2 -> 0..32768
      const float fxx = float_vals[list_idx] * 16384 + 0.5;
      in_range = (fxx >= 0.0) && (fxx < 32769);
      if (in_range) {
        dosage_int = S_CAST(int32_t, fxx);
      }
    } else {
      const double dxx = double_vals[list_idx] * 16384 + 0.5;
      in_range = (dxx >= 0.0) && (dxx < 32769);
      if (in_range) {
        dosage_int = S_CAST(int32_t, dxx);
      }
    }
    uintptr_t cur_geno = 3;
    if (in_range) {
      const uint32_t cur_halfdist = BiallelicDosage16Halfdist(dosage_int);
      if (cur_halfdist >= hard_call_halfdist) {
        cur_geno = (dosage_int + (8192 * k1LU)) / 16384;
      }
      if (cur_halfdist != 8192) {
        SetBit(sample_idx, dosage_present);
        *dosage_main_iter++ = dosage_int;
      }
    }
    const uint32_t shift = 2 * (sample_idx % kBitsPerWordD2);
    uintptr_t* geno_wordp = &(genoarr[sample_idx / kBitsPerWordD2]);
    *geno_wordp = ((*geno_wordp) & (~((3 * k1LU) << shift))) | (cur_geno << shift);
  }
  *dosage_ct_ptr = dosage_main_iter - dosage_main;
}

void SparseFloatsToDosage16(const uint32_t* sample_ids, const float* vals, uint32_t list_len, uint32_t sample_ct, uint32_t common_geno, uint32_t hard_call_halfdist, uintptr_t* genoarr, uintptr_t* dosage_present, uint16_t* dosage_main, uint32_t* dosage_ct_ptr) {
  SparseToDosage16Main(sample_ids, vals, nullptr, list_len, sample_ct, common_geno, hard_call_halfdist, genoarr, dosage_present, dosage_main, dosage_ct_ptr);
}

void SparseDoublesToDosage16(const uint32_t* sample_ids, const double* vals, uint32_t list_len, uint32_t sample_ct, uint32_t common_geno, uint32_t hard_call_halfdist, uintptr_t* genoarr, uintptr_t* dosage_present, uint16_t* dosage_main, uint32_t* dosage_ct_ptr) {
  SparseToDosage16Main(sample_ids, nullptr, vals, list_len, sample_ct, common_geno, hard_call_halfdist, genoarr, dosage_present, dosage_main, dosage_ct_ptr);
}

// Biallelic phased case of ToMultiallelicDosageRecordMain().  plink2 imports
// biallelic HDS with its own rule (ParseVcfBiallelicHds() and
// VcfConvertPhasedBiallelicDosageLine(), then ApplyHardCallThreshPhased()):
// the dosage and the haplotype difference are rounded separately, and with
// no GT field and --dosage-erase-threshold 0 the whole rule reduces to the
// per-sample logic below.
static void ToBiallelicPhasedDosageRecord(const float* float_vals, const double* double_vals, uint32_t sample_ct, uint32_t hc_thresh, PgenVariant* pgvp) {
  const uint32_t sample_ctl = BitCtToWordCt(sample_ct);
  uintptr_t* genovec = pgvp->genovec;
  uintptr_t* phasepresent = pgvp->phasepresent;
  uintptr_t* phaseinfo = pgvp->phaseinfo;
  uintptr_t* dosage_present = pgvp->dosage_present;
  uintptr_t* dphase_present = pgvp->dphase_present;
  ZeroWArr(NypCtToWordCt(sample_ct), genovec);
  ZeroWArr(sample_ctl, phasepresent);
  ZeroWArr(sample_ctl, phaseinfo);
  ZeroWArr(sample_ctl, dosage_present);
  ZeroWArr(sample_ctl, dphase_present);
  uint16_t* dosage_main_iter = pgvp->dosage_main;
  int16_t* dphase_delta_iter = pgvp->dphase_delta;
  const uint32_t hard_call_halfdist = 8192 - hc_thresh;
  uint32_t phasepresent_ct = 0;
  for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
    double hap1;
    double hap2;
    if (float_vals) {
      hap1 = S_CAST(double, float_vals[2 * sample_idx]);
      hap2 = S_CAST(double, float_vals[2 * sample_idx + 1]);
    } else {
      hap1 = double_vals[2 * sample_idx];
      hap2 = double_vals[2 * sample_idx + 1];
    }
    uintptr_t cur_geno = 3;
    // written to be false on NaN
    if ((hap1 >= 0.0) && (hap1 <= 1.0) && (hap2 >= 0.0) && (hap2 <= 1.0)) {
      // 16384 = one copy
      const uint32_t dosage_int = S_CAST(int32_t, (hap1 + hap2) * 16384 + 0.5);
      const int32_t dphase_delta = S_CAST(int32_t, (1.0 + hap1 - hap2) * 16384 + 0.5) - 16384;
      const uint32_t abs_dphase_delta = abs_i32(dphase_delta);
      const uint32_t side1 = dosage_int + dphase_delta;
      const uint32_t side2 = dosage_int - dphase_delta;
      if ((!(side1 % 16384)) && (!(side2 % 16384)) && (!((side1 ^ side2) & 16384))) {
        // Exactly a hardcall (with each haplotype at 0, 1, or 0.5): no dosage.
        cur_geno = dosage_int / 16384;
      } else {
        SetBit(sample_idx, dosage_present);
        *dosage_main_iter++ = dosage_int;
        const uint32_t halfdist = abs_i32(S_CAST(int32_t, dosage_int & 16383) - 8192);
        uint32_t keep_dphase = (dphase_delta != 0);
        if (halfdist >= hard_call_halfdist) {
          cur_geno = (dosage_int + 8192) / 16384;
          // dphase_delta is maximal iff one haplotype is 0 or 1; then the
          // reader can infer it from the phased hardcall.
          if ((cur_geno == 1) && (abs_dphase_delta > 8192) && ((abs_dphase_delta == dosage_int) || (abs_dphase_delta + dosage_int == 32768))) {
            keep_dphase = 0;
          }
        }
        if (keep_dphase) {
          SetBit(sample_idx, dphase_present);
          *dphase_delta_iter++ = dphase_delta;
        }
      }
      if ((cur_geno == 1) && (abs_dphase_delta > 8192)) {
        SetBit(sample_idx, phasepresent);
        if (dphase_delta > 0) {
          SetBit(sample_idx, phaseinfo);
        }
        ++phasepresent_ct;
      }
    }
    genovec[sample_idx / kBitsPerWordD2] |= cur_geno << (2 * (sample_idx % kBitsPerWordD2));
  }
  pgvp->patch_01_ct = 0;
  pgvp->patch_10_ct = 0;
  pgvp->phasepresent_ct = phasepresent_ct;
  pgvp->dosage_ct = dosage_main_iter - pgvp->dosage_main;
  pgvp->dphase_ct = dphase_delta_iter - pgvp->dphase_delta;
  pgvp->multidosage_sample_ct = 0;
  pgvp->multidphase_sample_ct = 0;
}

// Shared by {Floats,Doubles}ToMultiallelicDosageRecord(); exactly one of
// float_vals and double_vals is non-null.
static void ToMultiallelicDosageRecordMain(const float* float_vals, const double* double_vals, uint32_t sample_ct, uint32_t allele_ct, uint32_t is_phased, uint32_t hc_thresh, PgenVariant* pgvp) {
  if ((allele_ct == 2) && is_phased) {
    ToBiallelicPhasedDosageRecord(float_vals, double_vals, sample_ct, hc_thresh, pgvp);
    return;
  }
  const uint32_t alt_ct = allele_ct - 1;
  const uint32_t val_ct = is_phased? (2 * alt_ct) : alt_ct;
  double vals[2 * kPglMaxAltAlleleCt];
  SampleAlleleVals sav;
  MultiallelicImportCall call;
  MultiallelicRecordFiller mrf;
  MultiallelicRecordFillInit(sample_ct, pgvp, &mrf);
  for (uint32_t sample_idx = 0; sample_idx != sample_ct; ++sample_idx) {
    const uintptr_t offset = S_CAST(uintptr_t, sample_idx) * val_ct;
    if (float_vals) {
      for (uint32_t uii = 0; uii != val_ct; ++uii) {
        vals[uii] = S_CAST(double, float_vals[offset + uii]);
      }
    } else {
      memcpy(vals, &(double_vals[offset]), val_ct * sizeof(double));
    }
    uint32_t has_dphase;
    const DosageParseResult dpr = MdValsToSampleAlleleVals(vals, val_ct, is_phased? kMdFormHds : kMdFormDs, allele_ct, 0, 0.0, &sav, &has_dphase);
    if (dpr == kDosageParseOk) {
      MultiallelicImportCallFromVals(&sav, has_dphase, hc_thresh, 0, &call);
    } else {
      MultiallelicImportCallSetMissing(&call);
    }
    MultiallelicRecordFillSample(sample_idx, &call, &sav, &mrf);
  }
  MultiallelicRecordFillFinish(&mrf);
}

void FloatsToMultiallelicDosageRecord(const float* vals, uint32_t sample_ct, uint32_t allele_ct, uint32_t is_phased, uint32_t hc_thresh, PgenVariant* pgvp) {
  ToMultiallelicDosageRecordMain(vals, nullptr, sample_ct, allele_ct, is_phased, hc_thresh, pgvp);
}

void DoublesToMultiallelicDosageRecord(const double* vals, uint32_t sample_ct, uint32_t allele_ct, uint32_t is_phased, uint32_t hc_thresh, PgenVariant* pgvp) {
  ToMultiallelicDosageRecordMain(nullptr, vals, sample_ct, allele_ct, is_phased, hc_thresh, pgvp);
}

#ifdef __cplusplus
}  // namespace plink2
#endif

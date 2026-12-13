#ifndef __PGENLIB_FFI_SUPPORT_H__
#define __PGENLIB_FFI_SUPPORT_H__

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

#include "pgenlib_misc.h"
#include "plink2_base.h"

#ifdef __cplusplus
namespace plink2 {
#endif

// Could define a slightly-more-efficient version of this function which uses a
// missing code of 3 instead of -9.  But let's play well with existing scripts
// first.
void GenoarrToBytesMinus9(const uintptr_t* genoarr, uint32_t sample_ct, int8_t* genobytes);

void GenoarrToInt32sMinus9(const uintptr_t* genoarr, uint32_t sample_ct, int32_t* geno_int32);

void GenoarrToInt64sMinus9(const uintptr_t* genoarr, uint32_t sample_ct, int64_t* geno_int64);

// May want to use STD_ARRAY_INIT_{START,END}... though it may not be worth the
// additional compilation headaches here.
extern const double kGenoDoublePairs[32];

HEADER_INLINE void GenoarrToDoublesMinus9(const uintptr_t* genoarr, uint32_t sample_ct, double* geno_double) {
  GenoarrLookup16x8bx2(genoarr, kGenoDoublePairs, sample_ct, geno_double);
}

HEADER_INLINE void GenoarrToAlleleCodes(const uint64_t* geno_to_intcode_pair_table, const uintptr_t* genoarr, uint32_t sample_ct, int32_t* allele_codes) {
  GenoarrLookup16x8bx2(genoarr, geno_to_intcode_pair_table, sample_ct, allele_codes);
}

extern const uint64_t kGenoToIntcodeDPairs[32];

// For FFI, allele_codes is always int32_t.  Python/R programmers should not
// need to worry about whether pgenlib was compiled with 1-, 2-, or 4-byte
// AlleleCode.
//
// phasebytes can be nullptr; if it isn't, entry is 1 iff genotype is an
// explicitly phased het, OR genotype is homozygous
// phasepresent cannot be nullptr
void GenoarrPhasedToAlleleCodes(const uint64_t* geno_to_intcode_dpair_table, const uintptr_t* genoarr, const uintptr_t* phasepresent, const uintptr_t* phaseinfo, uint32_t sample_ct, uint32_t phasepresent_ct, unsigned char* phasebytes, int32_t* allele_codes);

HEADER_INLINE void GenoarrPhasedToAlleleCodesMinus9(const uintptr_t* genoarr, const uintptr_t* phasepresent, const uintptr_t* phaseinfo, uint32_t sample_ct, uint32_t phasepresent_ct, unsigned char* phasebytes, int32_t* allele_codes) {
  GenoarrPhasedToAlleleCodes(kGenoToIntcodeDPairs, genoarr, phasepresent, phaseinfo, sample_ct, phasepresent_ct, phasebytes, allele_codes);
}

void GenoarrMPToAlleleCodes(const uint64_t* geno_to_intcode_dpair_table, const PgenVariant* pgv, uint32_t sample_ct, unsigned char* phasebytes, int32_t* allele_codes);

HEADER_INLINE void GenoarrMPToAlleleCodesMinus9(const PgenVariant* pgv, uint32_t sample_ct, unsigned char* phasebytes, int32_t* allele_codes) {
  GenoarrMPToAlleleCodes(kGenoToIntcodeDPairs, pgv, sample_ct, phasebytes, allele_codes);
}

// assumes transposed genoarr, phaseinfo
void GenoarrPhasedToHapCodes(const uintptr_t* genoarr, const uintptr_t* phaseinfo, uint32_t variant_batch_size, int32_t* hap0_codes_iter, int32_t* hap1_codes_iter);

void Dosage16ToFloatsMinus9(const uintptr_t* genoarr, const uintptr_t* dosage_present, const uint16_t* dosage_main, uint32_t sample_ct, uint32_t dosage_ct, float* geno_float);

void Dosage16ToDoubles(const double* geno_double_pair_table, const uintptr_t* genoarr, const uintptr_t* dosage_present, const uint16_t* dosage_main, uint32_t sample_ct, uint32_t dosage_ct, double* geno_double);

// If all samples are missing, this errors out.
BoolErr Dosage16ToDoublesMeanimpute(const uintptr_t* genoarr, const uintptr_t* dosage_present, const uint16_t* dosage_main, uint32_t sample_ct, uint32_t dosage_ct, double* geno_double);

// Phased (per-haplotype) dosages for a biallelic variant loaded with
// PgrGetDp(), on a [0, 1] scale.  hap_dosages[2k] and hap_dosages[2k + 1] are
// set to the first and second haplotype dosages of sample k, in the same
// order as GenoarrMPToAlleleCodes() and plink2 --export vcf-dosage=HDS:
// * explicit dosage + dosage-phase: stored values.
// * explicit dosage, hardcall-phased het: the dosage is assigned so that the
//   two haplotypes differ as much as possible, in the hardcall phase
//   direction.
// * explicit dosage, unphased: split evenly between the two haplotypes.
// * hardcall only: 0/1 per haplotype when phased (homozygous calls are
//   trivially phased), 0.5/0.5 for an unphased het.
// * missing: -9 for both haplotypes.
void PhasedDosage16ToFloatsMinus9(const PgenVariant* pgvp, uint32_t sample_ct, float* hap_dosages);

void PhasedDosage16ToDoublesMinus9(const PgenVariant* pgvp, uint32_t sample_ct, double* hap_dosages);

// Hardcall-only equivalent of the above for an arbitrary allele, given the
// output of GenoarrMPToAlleleCodes() with non-null phasebytes.
void AlleleCodesToHapDosageFloatsMinus9(const int32_t* allele_codes, const unsigned char* phasebytes, uint32_t sample_ct, int32_t allele_idx, float* hap_dosages);

void AlleleCodesToHapDosageDoublesMinus9(const int32_t* allele_codes, const unsigned char* phasebytes, uint32_t sample_ct, int32_t allele_idx, double* hap_dosages);

// For a multiallelic record loaded by PgrGetMDp() (with rare-alt dosage
// buffers): overwrites the haplotype dosages of allele allele_idx for every
// sample with an explicit dosage, on a [0, 1] scale, as plink2 --export
// vcf-dosage=HDS does: the stored per-haplotype values when the sample has
// dosage-phase, and an even split otherwise.  (Unlike the biallelic case,
// there's no implicit dosage-phase for phased heterozygous hardcalls, since
// the .pgen specification doesn't permit that state in multiallelic records.)
// Other samples are left alone; fill them first with
// AlleleCodesToHapDosage{Floats,Doubles}Minus9().
void MultiallelicDosagesToHapDosageFloats(const PgenVariant* pgvp, uint32_t allele_idx, float* hap_dosages);

void MultiallelicDosagesToHapDosageDoubles(const PgenVariant* pgvp, uint32_t allele_idx, double* hap_dosages);

// Currently requires trailing bits of genoarr to be zeroed out.
double LinearCombinationMeanimpute(const double* weights, const uintptr_t* genoarr, const uintptr_t* dosage_present, const uint16_t* dosage_main, uint32_t sample_ct, uint32_t dosage_ct);

HEADER_INLINE void Dosage16ToDoublesMinus9(const uintptr_t* genoarr, const uintptr_t* dosage_present, const uint16_t* dosage_main, uint32_t sample_ct, uint32_t dosage_ct, double* geno_double) {
  Dosage16ToDoubles(kGenoDoublePairs, genoarr, dosage_present, dosage_main, sample_ct, dosage_ct, geno_double);
}

HEADER_INLINE void DenseDosage16ToFloatsMinus9(const uint16_t* dosage_main, uint32_t dosage_ct, float* geno_float) {
  for (uint32_t dosage_idx = 0; dosage_idx != dosage_ct; ++dosage_idx) {
    const uint16_t cur_dosage_int = dosage_main[dosage_idx];
    geno_float[dosage_idx] = (cur_dosage_int == 65535)? S_CAST(float, -9) : (S_CAST(float, cur_dosage_int) * S_CAST(float, 1.0 / 16384.0));
  }
}

HEADER_INLINE void DenseDosage16ToDoubles(const uint16_t* dosage_main, uint32_t dosage_ct, double missing_val, double* geno_double) {
  for (uint32_t dosage_idx = 0; dosage_idx != dosage_ct; ++dosage_idx) {
    const uint16_t cur_dosage_int = dosage_main[dosage_idx];
    geno_double[dosage_idx] = (cur_dosage_int == 65535)? missing_val : (u31tod(cur_dosage_int) * (1.0 / 16384.0));
  }
}

// Does not zero out trailing bits of bitarr.
void BytesToBitsUnsafe(const uint8_t* boolbytes, uint32_t sample_ct, uintptr_t* bitarr);

// Bottom 2 bits are extracted from every byte.  Conveniently, -9 and 3 are
// treated identically.
// Does not zero out trailing bits of genoarr.
void BytesToGenoarrUnsafe(const int8_t* genobytes, uint32_t sample_ct, uintptr_t* genoarr);

// - Assumes biallelic variant, does not validate that.
// - Low bit of each element of phasepresent_bytes is significant.
// - If phasepresent_bytes is nullptr, phasepresent is not updated.  In this
//   case, phaseinfo is updated iff it's not nullptr.  It's okay for both
//   phasepresent and phaseinfo to be nullptr here.
// - Otherwise, phasepresent and phaseinfo are always updated; neither can be
//   nullptr.
// - Trailing bits of phasepresent/phaseinfo may not be zeroed out.
void AlleleCodesToGenoarrUnsafe(const int32_t* allele_codes, const unsigned char* phasepresent_bytes, uint32_t sample_ct, uintptr_t* genoarr, uintptr_t* phasepresent, uintptr_t* phaseinfo);

// Does not clear trailing bits of genovec, phasepresent, or phaseinfo.
// Returns min(2, 1 + max allele code) if allele_codes is valid, -1 if invalid.
int32_t ConvertMultiAlleleCodesUnsafe(const int32_t* allele_codes, const unsigned char* phasepresent_bytes, uint32_t sample_ct, uintptr_t* genoarr, uintptr_t* patch_01_set, AlleleCode* patch_01_vals, uintptr_t* patch_10_set, AlleleCode* patch_10_vals, uint32_t* patch_01_ctp, uint32_t* patch_10_ctp, uintptr_t* phasepresent, uintptr_t* phaseinfo);

void FloatsToDosage16(const float* floatarr, uint32_t sample_ct, uint32_t hard_call_halfdist, uintptr_t* genoarr, uintptr_t* dosage_present, uint16_t* dosage_main, uint32_t* dosage_ct_ptr);

void DoublesToDosage16(const double* doublearr, uint32_t sample_ct, uint32_t hard_call_halfdist, uintptr_t* genoarr, uintptr_t* dosage_present, uint16_t* dosage_main, uint32_t* dosage_ct_ptr);

// Sparse counterparts of {Floats,Doubles}ToDosage16(): samples not in
// sample_ids have ALT dosage common_geno (0 or 2), with no explicit dosage,
// and the vals of listed samples are converted exactly as
// {Floats,Doubles}ToDosage16() would convert them.  sample_ids must be
// strictly increasing and less than sample_ct.  Trailing bits of genoarr and
// dosage_present are cleared.
void SparseFloatsToDosage16(const uint32_t* sample_ids, const float* vals, uint32_t list_len, uint32_t sample_ct, uint32_t common_geno, uint32_t hard_call_halfdist, uintptr_t* genoarr, uintptr_t* dosage_present, uint16_t* dosage_main, uint32_t* dosage_ct_ptr);

void SparseDoublesToDosage16(const uint32_t* sample_ids, const double* vals, uint32_t list_len, uint32_t sample_ct, uint32_t common_geno, uint32_t hard_call_halfdist, uintptr_t* genoarr, uintptr_t* dosage_present, uint16_t* dosage_main, uint32_t* dosage_ct_ptr);

// Converts per-allele dosages to a record for
// SpgwAppendMultiallelicGenovecDphase16() (or, when allele_ct == 2, the
// biallelic dosage append functions), with the same hardcall, hardcall-phase,
// and dosage-erasure rules as plink2's VCF/BCF dosage import (hc_thresh is
// --hard-call-threshold in dosage units, 16384 = one copy; the
// --dosage-erase-threshold is 0).
// - Unphased (is_phased == 0): vals has sample_ct rows of (allele_ct - 1) ALT
//   dosages, on a [0, 2] scale (like VCF FORMAT:DS).
// - Phased: vals has 2 * sample_ct rows, the first and second haplotypes of
//   each sample, of (allele_ct - 1) ALT dosages on a [0, 1] scale (like
//   FORMAT:HDS).
// The REF dosage is the remainder.  A sample with an invalid value (negative,
// e.g. -9, NaN, too large, or ALT dosages summing to more than the maximum
// beyond a small rounding tolerance) is missing.
// Every PgenVariant array is written, including dphase_present/dphase_delta
// and the multidosage/multidphase arrays (whose present bitvecs must be
// allocated even when allele_ct == 2, and whose entry arrays need room for
// sample_ct * (allele_ct - 2) entries).  Trailing bits of genovec are cleared.
void FloatsToMultiallelicDosageRecord(const float* vals, uint32_t sample_ct, uint32_t allele_ct, uint32_t is_phased, uint32_t hc_thresh, PgenVariant* pgvp);

void DoublesToMultiallelicDosageRecord(const double* vals, uint32_t sample_ct, uint32_t allele_ct, uint32_t is_phased, uint32_t hc_thresh, PgenVariant* pgvp);

HEADER_INLINE void BiallelicDosage16MaybemissingInvert(uint32_t dosage_ct, uint16_t* dosage_main) {
  for (uint32_t uii = 0; uii != dosage_ct; ++uii) {
    if (dosage_main[uii] != 65535) {
      dosage_main[uii] = 32768 - dosage_main[uii];
    }
  }
}

#ifdef __cplusplus
}  // namespace plink2
#endif

#endif  // __PGENLIB_FFI_SUPPORT_H__

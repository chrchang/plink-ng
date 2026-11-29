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

#include "plink2_pgen_emit.h"

#include <assert.h>
#include <string.h>

#include "plink2_cmdline.h"

#ifdef __cplusplus
namespace plink2 {
#endif

uintptr_t PgenEmitMaxByteCt(uint32_t sample_ct, uint32_t max_allele_ct, PgenGlobalFlags phase_dosage_gflags, uint32_t max_vrec_len, uint32_t extra_bitarr_ct) {
  const uintptr_t bitarr_byte_ct = RoundUpPow2(BitCtToWordCt(sample_ct) * sizeof(intptr_t), kCacheline);
  const uintptr_t u16arr_byte_ct = RoundUpPow2(sample_ct * sizeof(int16_t), kCacheline);
  // genovec
  uintptr_t byte_ct = RoundUpPow2(NypCtToWordCt(sample_ct) * sizeof(intptr_t), kCacheline) + extra_bitarr_ct * bitarr_byte_ct;
  if (max_allele_ct > 2) {
    // patch_01_set, patch_10_set, patch_01_vals, patch_10_vals
    byte_ct += 2 * bitarr_byte_ct + RoundUpPow2(sample_ct, kCacheline) + u16arr_byte_ct;
  }
  if (phase_dosage_gflags) {
    // pre-encoded tracks (an unsuccessful attempt leaves the arena untouched)
    byte_ct += RoundUpPow2(max_vrec_len, kCacheline);
    // phasepresent, phaseinfo
    byte_ct += 2 * bitarr_byte_ct;
    if (phase_dosage_gflags & kfPgenGlobalDosagePresent) {
      const uint32_t track_ct = 1 + ((phase_dosage_gflags / kfPgenGlobalDosagePhasePresent) & 1);
      // dosage_present + dosage_main, dphase_present + dphase_delta
      uintptr_t track_byte_ct = bitarr_byte_ct + u16arr_byte_ct;
      if (max_allele_ct > 2) {
        // rare-alt present, cts, codes, and vals/deltas
        const uintptr_t md_entry_ct = S_CAST(uintptr_t, sample_ct) * (max_allele_ct - 2);
        track_byte_ct += bitarr_byte_ct + RoundUpPow2(sample_ct, kCacheline) + RoundUpPow2(md_entry_ct * sizeof(AlleleCode), kCacheline) + RoundUpPow2(md_entry_ct * sizeof(int16_t), kCacheline);
      }
      byte_ct += track_ct * track_byte_ct;
    }
  }
  return byte_ct;
}

BoolErr PgenEmitterInit(uint32_t sample_ct, PgenGlobalFlags phase_dosage_gflags, PgenEmitter* emp) {
  emp->emit = nullptr;
  emp->arena_iter = nullptr;
  emp->arena_end = nullptr;
  emp->aux_pwcp = nullptr;
  emp->sample_ct = sample_ct;
  if (!phase_dosage_gflags) {
    return 0;
  }
  const uint32_t sample_ctl2 = NypCtToWordCt(sample_ct);
  uintptr_t* genovec_invert_buf;
  uintptr_t* genovec_hets_buf;
  if (unlikely(BIGSTACK_ALLOC_X(PgenWriterCommon, 1, &emp->aux_pwcp) ||
               bigstack_alloc_w(sample_ctl2, &genovec_invert_buf) ||
               bigstack_alloc_w(sample_ctl2, &genovec_hets_buf))) {
    return 1;
  }
  PwcInitAuxEncoder(sample_ct, phase_dosage_gflags, genovec_invert_buf, genovec_hets_buf, emp->aux_pwcp);
  return 0;
}

// Copies the first byte_ct bytes of src (if non-null) into the arena,
// cacheline-aligned.  The arena slot is sized for the worst case, so this
// can't fail.
static void* PgenEmitCopy(const void* src, uintptr_t byte_ct, PgenEmitter* emp) {
  if (!src) {
    return nullptr;
  }
  unsigned char* dst = emp->arena_iter;
  memcpy(dst, src, byte_ct);
  emp->arena_iter = &(dst[RoundUpPow2(byte_ct, kCacheline)]);
  assert(emp->arena_iter <= emp->arena_end);
  return dst;
}

uintptr_t* PgenEmitCopyBits(const uintptr_t* src, PgenEmitter* emp) {
  return S_CAST(uintptr_t*, PgenEmitCopy(src, BitCtToWordCt(emp->sample_ct) * sizeof(intptr_t), emp));
}

static uintptr_t* PgenEmitCopyGenovec(const uintptr_t* genovec, PgenEmitter* emp) {
  return S_CAST(uintptr_t*, PgenEmitCopy(genovec, NypCtToWordCt(emp->sample_ct) * sizeof(intptr_t), emp));
}

void PgenEmitBiallelicGenovec(const uintptr_t* genovec, PgenEmitter* emp) {
  PgenEmit* emitp = emp->emit;
  emitp->kind = kPgenEmitBiallelicGenovec;
  emitp->pgv.genovec = PgenEmitCopyGenovec(genovec, emp);
}

// If aux-track encoding succeeded, records the variant as
// kPgenEmitBiallelicGenovecAux and returns 1.  (On failure, the caller
// records the full append call instead, so that replay reproduces the
// one-step function's error behavior exactly.)
static uint32_t PgenEmitAuxBiallelicGenovec(const uintptr_t* genovec, PglErr aux_err, uint32_t aux_byte_ct, unsigned char aux_vrtype, PgenEmitter* emp) {
  if (aux_err) {
    return 0;
  }
  PgenEmit* emitp = emp->emit;
  emitp->aux = emp->arena_iter;
  emitp->aux_byte_ct = aux_byte_ct;
  emitp->aux_vrtype = aux_vrtype;
  emp->arena_iter = &(emp->arena_iter[RoundUpPow2(aux_byte_ct, kCacheline)]);
  emitp->kind = kPgenEmitBiallelicGenovecAux;
  emitp->pgv.genovec = PgenEmitCopyGenovec(genovec, emp);
  return 1;
}

void PgenEmitBiallelicGenovecHphase(const uintptr_t* genovec, const uintptr_t* phasepresent, const uintptr_t* phaseinfo, PgenEmitter* emp) {
  if (emp->aux_pwcp) {
    uint32_t aux_byte_ct;
    unsigned char aux_vrtype;
    const PglErr aux_err = PwcEncodeBiallelicHphaseAux(genovec, phasepresent, phaseinfo, emp->aux_pwcp, emp->arena_iter, &aux_byte_ct, &aux_vrtype);
    if (PgenEmitAuxBiallelicGenovec(genovec, aux_err, aux_byte_ct, aux_vrtype, emp)) {
      return;
    }
  }
  PgenEmit* emitp = emp->emit;
  emitp->kind = kPgenEmitBiallelicGenovecHphase;
  emitp->pgv.genovec = PgenEmitCopyGenovec(genovec, emp);
  emitp->pgv.phasepresent = PgenEmitCopyBits(phasepresent, emp);
  emitp->pgv.phaseinfo = PgenEmitCopyBits(phaseinfo, emp);
}

void PgenEmitBiallelicGenovecDosage16(const uintptr_t* genovec, const uintptr_t* dosage_present, const uint16_t* dosage_main, uint32_t dosage_ct, PgenEmitter* emp) {
  if (emp->aux_pwcp) {
    uint32_t aux_byte_ct;
    unsigned char aux_vrtype;
    const PglErr aux_err = PwcEncodeBiallelicDosage16Aux(dosage_present, dosage_main, dosage_ct, emp->aux_pwcp, emp->arena_iter, &aux_byte_ct, &aux_vrtype);
    if (PgenEmitAuxBiallelicGenovec(genovec, aux_err, aux_byte_ct, aux_vrtype, emp)) {
      return;
    }
  }
  PgenEmit* emitp = emp->emit;
  emitp->kind = kPgenEmitBiallelicGenovecDosage16;
  emitp->pgv.genovec = PgenEmitCopyGenovec(genovec, emp);
  // The writer ignores the dosage arrays when dosage_ct is zero; and they
  // needn't fit in the arena then (e.g. late dosage erase).
  emitp->pgv.dosage_present = dosage_ct? PgenEmitCopyBits(dosage_present, emp) : nullptr;
  emitp->pgv.dosage_main = S_CAST(uint16_t*, PgenEmitCopy(dosage_main, dosage_ct * sizeof(int16_t), emp));
  emitp->pgv.dosage_ct = dosage_ct;
}

void PgenEmitBiallelicGenovecDphase16(const uintptr_t* genovec, const uintptr_t* phasepresent, const uintptr_t* phaseinfo, const uintptr_t* dosage_present, const uintptr_t* dphase_present, const uint16_t* dosage_main, const int16_t* dphase_delta, uint32_t dosage_ct, uint32_t dphase_ct, PgenEmitter* emp) {
  if (emp->aux_pwcp) {
    uint32_t aux_byte_ct;
    unsigned char aux_vrtype;
    const PglErr aux_err = PwcEncodeBiallelicDphase16Aux(genovec, phasepresent, phaseinfo, dosage_present, dphase_present, dosage_main, dphase_delta, dosage_ct, dphase_ct, emp->aux_pwcp, emp->arena_iter, &aux_byte_ct, &aux_vrtype);
    if (PgenEmitAuxBiallelicGenovec(genovec, aux_err, aux_byte_ct, aux_vrtype, emp)) {
      return;
    }
  }
  PgenEmit* emitp = emp->emit;
  emitp->kind = kPgenEmitBiallelicGenovecDphase16;
  emitp->pgv.genovec = PgenEmitCopyGenovec(genovec, emp);
  emitp->pgv.phasepresent = PgenEmitCopyBits(phasepresent, emp);
  emitp->pgv.phaseinfo = PgenEmitCopyBits(phaseinfo, emp);
  // (as in PgenEmitBiallelicGenovecDosage16())
  emitp->pgv.dosage_present = dosage_ct? PgenEmitCopyBits(dosage_present, emp) : nullptr;
  emitp->pgv.dphase_present = dphase_ct? PgenEmitCopyBits(dphase_present, emp) : nullptr;
  emitp->pgv.dosage_main = S_CAST(uint16_t*, PgenEmitCopy(dosage_main, dosage_ct * sizeof(int16_t), emp));
  emitp->pgv.dphase_delta = S_CAST(int16_t*, PgenEmitCopy(dphase_delta, dphase_ct * sizeof(int16_t), emp));
  emitp->pgv.dosage_ct = dosage_ct;
  emitp->pgv.dphase_ct = dphase_ct;
}

static void PgenEmitCopyPatches(const uintptr_t* genovec, const uintptr_t* patch_01_set, const AlleleCode* patch_01_vals, const uintptr_t* patch_10_set, const AlleleCode* patch_10_vals, uint32_t allele_ct, uint32_t patch_01_ct, uint32_t patch_10_ct, PgenEmitter* emp) {
  PgenEmit* emitp = emp->emit;
  emitp->allele_ct = allele_ct;
  emitp->pgv.genovec = PgenEmitCopyGenovec(genovec, emp);
  emitp->pgv.patch_01_set = PgenEmitCopyBits(patch_01_set, emp);
  emitp->pgv.patch_01_vals = S_CAST(AlleleCode*, PgenEmitCopy(patch_01_vals, patch_01_ct * sizeof(AlleleCode), emp));
  emitp->pgv.patch_10_set = PgenEmitCopyBits(patch_10_set, emp);
  emitp->pgv.patch_10_vals = S_CAST(AlleleCode*, PgenEmitCopy(patch_10_vals, patch_10_ct * 2 * sizeof(AlleleCode), emp));
  emitp->pgv.patch_01_ct = patch_01_ct;
  emitp->pgv.patch_10_ct = patch_10_ct;
}

void PgenEmitMultiallelicSparse(const uintptr_t* genovec, const uintptr_t* patch_01_set, const AlleleCode* patch_01_vals, const uintptr_t* patch_10_set, const AlleleCode* patch_10_vals, uint32_t allele_ct, uint32_t patch_01_ct, uint32_t patch_10_ct, PgenEmitter* emp) {
  emp->emit->kind = kPgenEmitMultiallelicSparse;
  PgenEmitCopyPatches(genovec, patch_01_set, patch_01_vals, patch_10_set, patch_10_vals, allele_ct, patch_01_ct, patch_10_ct, emp);
}

// Multiallelic counterpart of PgenEmitAuxBiallelicGenovec().
static uint32_t PgenEmitAuxMultiallelic(const uintptr_t* genovec, const uintptr_t* patch_01_set, const AlleleCode* patch_01_vals, const uintptr_t* patch_10_set, const AlleleCode* patch_10_vals, uint32_t allele_ct, uint32_t patch_01_ct, uint32_t patch_10_ct, PglErr aux_err, uint32_t aux_byte_ct, unsigned char aux_vrtype, PgenEmitter* emp) {
  if (aux_err) {
    return 0;
  }
  PgenEmit* emitp = emp->emit;
  emitp->aux = emp->arena_iter;
  emitp->aux_byte_ct = aux_byte_ct;
  emitp->aux_vrtype = aux_vrtype;
  emp->arena_iter = &(emp->arena_iter[RoundUpPow2(aux_byte_ct, kCacheline)]);
  emitp->kind = kPgenEmitMultiallelicAux;
  PgenEmitCopyPatches(genovec, patch_01_set, patch_01_vals, patch_10_set, patch_10_vals, allele_ct, patch_01_ct, patch_10_ct, emp);
  return 1;
}

void PgenEmitMultiallelicGenovecHphase(const uintptr_t* genovec, const uintptr_t* patch_01_set, const AlleleCode* patch_01_vals, const uintptr_t* patch_10_set, const AlleleCode* patch_10_vals, const uintptr_t* phasepresent, const uintptr_t* phaseinfo, uint32_t allele_ct, uint32_t patch_01_ct, uint32_t patch_10_ct, PgenEmitter* emp) {
  if (emp->aux_pwcp) {
    uint32_t aux_byte_ct;
    unsigned char aux_vrtype;
    const PglErr aux_err = PwcEncodeMultiallelicHphaseAux(genovec, patch_10_set, patch_10_vals, patch_10_ct, phasepresent, phaseinfo, emp->aux_pwcp, emp->arena_iter, &aux_byte_ct, &aux_vrtype);
    if (PgenEmitAuxMultiallelic(genovec, patch_01_set, patch_01_vals, patch_10_set, patch_10_vals, allele_ct, patch_01_ct, patch_10_ct, aux_err, aux_byte_ct, aux_vrtype, emp)) {
      return;
    }
  }
  PgenEmit* emitp = emp->emit;
  emitp->kind = kPgenEmitMultiallelicGenovecHphase;
  PgenEmitCopyPatches(genovec, patch_01_set, patch_01_vals, patch_10_set, patch_10_vals, allele_ct, patch_01_ct, patch_10_ct, emp);
  emitp->pgv.phasepresent = PgenEmitCopyBits(phasepresent, emp);
  emitp->pgv.phaseinfo = PgenEmitCopyBits(phaseinfo, emp);
}

// Copies the rare-alt dosage (track_idx 0) or dosage-phase (track_idx 1)
// lists of src.
static void PgenEmitCopyMdTrack(const PgenVariant* src, uint32_t track_idx, PgenEmitter* emp) {
  PgenVariant* dst = &emp->emit->pgv;
  const uint32_t sample_ct = track_idx? src->multidphase_sample_ct : src->multidosage_sample_ct;
  const unsigned char* cts = track_idx? src->multidphase_cts : src->multidosage_cts;
  uintptr_t entry_ct = 0;
  for (uint32_t uii = 0; uii != sample_ct; ++uii) {
    entry_ct += cts[uii];
  }
  if (!track_idx) {
    dst->multidosage_sample_ct = sample_ct;
    dst->multidosage_present = PgenEmitCopyBits(src->multidosage_present, emp);
    dst->multidosage_cts = S_CAST(unsigned char*, PgenEmitCopy(cts, sample_ct, emp));
    dst->multidosage_codes = S_CAST(AlleleCode*, PgenEmitCopy(src->multidosage_codes, entry_ct * sizeof(AlleleCode), emp));
    dst->multidosage_vals = S_CAST(uint16_t*, PgenEmitCopy(src->multidosage_vals, entry_ct * sizeof(int16_t), emp));
  } else {
    dst->multidphase_sample_ct = sample_ct;
    dst->multidphase_present = PgenEmitCopyBits(src->multidphase_present, emp);
    dst->multidphase_cts = S_CAST(unsigned char*, PgenEmitCopy(cts, sample_ct, emp));
    dst->multidphase_codes = S_CAST(AlleleCode*, PgenEmitCopy(src->multidphase_codes, entry_ct * sizeof(AlleleCode), emp));
    dst->multidphase_delta = S_CAST(int16_t*, PgenEmitCopy(src->multidphase_delta, entry_ct * sizeof(int16_t), emp));
  }
}

void PgenEmitMultiallelicGenovecDphase16(const PgenVariant* pgvp, uint32_t allele_ct, PgenEmitter* emp) {
  if (emp->aux_pwcp) {
    uint32_t aux_byte_ct;
    unsigned char aux_vrtype;
    const PglErr aux_err = PwcEncodeMultiallelicDphase16Aux(pgvp, allele_ct, emp->aux_pwcp, emp->arena_iter, &aux_byte_ct, &aux_vrtype);
    if (PgenEmitAuxMultiallelic(pgvp->genovec, pgvp->patch_01_set, pgvp->patch_01_vals, pgvp->patch_10_set, pgvp->patch_10_vals, allele_ct, pgvp->patch_01_ct, pgvp->patch_10_ct, aux_err, aux_byte_ct, aux_vrtype, emp)) {
      return;
    }
  }
  PgenEmit* emitp = emp->emit;
  emitp->kind = kPgenEmitMultiallelicGenovecDphase16;
  PgenEmitCopyPatches(pgvp->genovec, pgvp->patch_01_set, pgvp->patch_01_vals, pgvp->patch_10_set, pgvp->patch_10_vals, allele_ct, pgvp->patch_01_ct, pgvp->patch_10_ct, emp);
  PgenVariant* dst = &emitp->pgv;
  dst->phasepresent = PgenEmitCopyBits(pgvp->phasepresent, emp);
  dst->phaseinfo = PgenEmitCopyBits(pgvp->phaseinfo, emp);
  dst->phasepresent_ct = pgvp->phasepresent_ct;
  dst->dosage_present = PgenEmitCopyBits(pgvp->dosage_present, emp);
  dst->dosage_main = S_CAST(uint16_t*, PgenEmitCopy(pgvp->dosage_main, pgvp->dosage_ct * sizeof(int16_t), emp));
  dst->dosage_ct = pgvp->dosage_ct;
  dst->dphase_present = PgenEmitCopyBits(pgvp->dphase_present, emp);
  dst->dphase_delta = S_CAST(int16_t*, PgenEmitCopy(pgvp->dphase_delta, pgvp->dphase_ct * sizeof(int16_t), emp));
  dst->dphase_ct = pgvp->dphase_ct;
  PgenEmitCopyMdTrack(pgvp, 0, emp);
  PgenEmitCopyMdTrack(pgvp, 1, emp);
}

PglErr PgenEmitReplay(const PgenEmit* emitp, STPgenWriter* spgwp) {
  const PgenVariant* pgvp = &emitp->pgv;
  switch (emitp->kind) {
  case kPgenEmitBiallelicGenovec:
    return SpgwAppendBiallelicGenovec(pgvp->genovec, spgwp);
  case kPgenEmitBiallelicGenovecHphase:
    return SpgwAppendBiallelicGenovecHphase(pgvp->genovec, pgvp->phasepresent, pgvp->phaseinfo, spgwp);
  case kPgenEmitBiallelicGenovecDosage16:
    return SpgwAppendBiallelicGenovecDosage16(pgvp->genovec, pgvp->dosage_present, pgvp->dosage_main, pgvp->dosage_ct, spgwp);
  case kPgenEmitBiallelicGenovecDphase16:
    return SpgwAppendBiallelicGenovecDphase16(pgvp->genovec, pgvp->phasepresent, pgvp->phaseinfo, pgvp->dosage_present, pgvp->dphase_present, pgvp->dosage_main, pgvp->dphase_delta, pgvp->dosage_ct, pgvp->dphase_ct, spgwp);
  case kPgenEmitMultiallelicSparse:
    return SpgwAppendMultiallelicSparse(pgvp->genovec, pgvp->patch_01_set, pgvp->patch_01_vals, pgvp->patch_10_set, pgvp->patch_10_vals, emitp->allele_ct, pgvp->patch_01_ct, pgvp->patch_10_ct, spgwp);
  case kPgenEmitMultiallelicGenovecHphase:
    return SpgwAppendMultiallelicGenovecHphase(pgvp->genovec, pgvp->patch_01_set, pgvp->patch_01_vals, pgvp->patch_10_set, pgvp->patch_10_vals, pgvp->phasepresent, pgvp->phaseinfo, emitp->allele_ct, pgvp->patch_01_ct, pgvp->patch_10_ct, spgwp);
  case kPgenEmitMultiallelicGenovecDphase16:
    return SpgwAppendMultiallelicGenovecDphase16(pgvp, emitp->allele_ct, spgwp);
  case kPgenEmitBiallelicGenovecAux:
    return SpgwAppendBiallelicGenovecWithAux(pgvp->genovec, emitp->aux, emitp->aux_byte_ct, emitp->aux_vrtype, spgwp);
  case kPgenEmitMultiallelicAux:
    return SpgwAppendMultiallelicWithAux(pgvp->genovec, pgvp->patch_01_set, pgvp->patch_01_vals, pgvp->patch_10_set, pgvp->patch_10_vals, emitp->allele_ct, pgvp->patch_01_ct, pgvp->patch_10_ct, emitp->aux, emitp->aux_byte_ct, emitp->aux_vrtype, spgwp);
  default:
    return kPglRetImproperFunctionCall;
  }
}

#ifdef __cplusplus
}  // namespace plink2
#endif

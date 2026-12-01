#ifndef __PLINK2_PGEN_EMIT_H__
#define __PLINK2_PGEN_EMIT_H__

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

// Recorded .pgen append calls, for parallelizing a single-writer job: worker
// threads compute output variants and record each one's append call (with
// its phase/dosage tracks pre-encoded when possible, see
// PwcInitAuxEncoder()), and the main thread replays the records, in order,
// through the one STPgenWriter.  Since the main track is still encoded
// serially, the output is identical to the serial version's.

#include "include/pgenlib_write.h"

#ifdef __cplusplus
namespace plink2 {
#endif

ENUM_U31_DEF_START()
  kPgenEmitNone,
  kPgenEmitBiallelicGenovec,
  kPgenEmitBiallelicGenovecHphase,
  kPgenEmitBiallelicGenovecDosage16,
  kPgenEmitBiallelicGenovecDphase16,
  kPgenEmitMultiallelicSparse,
  kPgenEmitMultiallelicGenovecHphase,
  kPgenEmitMultiallelicGenovecDphase16,
  // Phase/dosage tracks pre-encoded; only the main track is left for the
  // main thread.
  kPgenEmitBiallelicGenovecAux,
  kPgenEmitMultiallelicAux
ENUM_U31_DEF_END(PgenEmitKind);

// One output variant's append call.  pgv's buffers, and aux, point into the
// recording thread's arena.
typedef struct PgenEmitStruct {
  PgenVariant pgv;
  unsigned char* aux;
  uint32_t aux_byte_ct;
  uint32_t aux_vrtype;
  PgenEmitKind kind;
  uint32_t allele_ct;
} PgenEmit;

// Per-thread recording state.  Before each variant, point emit at its record
// (with kind = kPgenEmitNone) and arena_iter/arena_end at a slot of at least
// PgenEmitMaxByteCt() bytes.
typedef struct PgenEmitterStruct {
  PgenEmit* emit;
  unsigned char* arena_iter;
  unsigned char* arena_end;
  // Pre-encodes the phase/dosage tracks when non-null.
  PgenWriterCommon* aux_pwcp;
  uint32_t sample_ct;
} PgenEmitter;

// Worst-case arena bytes for one variant, plus extra_bitarr_ct sample_ct-bit
// arrays for the caller's own PgenEmitCopyBits() calls.  phase_dosage_gflags
// and max_vrec_len are the writer's.
uintptr_t PgenEmitMaxByteCt(uint32_t sample_ct, uint32_t max_allele_ct, PgenGlobalFlags phase_dosage_gflags, uint32_t max_vrec_len, uint32_t extra_bitarr_ct);

// Allocates and initializes emp->aux_pwcp when phase_dosage_gflags is
// nonzero (otherwise sets it to nullptr).  emp->emit and the arena pointers
// are left for the caller.
BoolErr PgenEmitterInit(uint32_t sample_ct, PgenGlobalFlags phase_dosage_gflags, PgenEmitter* emp);

// Copies a sample_ct-bit array (if non-null) into the arena.
uintptr_t* PgenEmitCopyBits(const uintptr_t* src, PgenEmitter* emp);

// Counterparts of the PwcAppend...() / SpgwAppend...() functions.  They
// can't fail; an error from the one-step function surfaces on replay.
void PgenEmitBiallelicGenovec(const uintptr_t* genovec, PgenEmitter* emp);

void PgenEmitBiallelicGenovecHphase(const uintptr_t* genovec, const uintptr_t* phasepresent, const uintptr_t* phaseinfo, PgenEmitter* emp);

void PgenEmitBiallelicGenovecDosage16(const uintptr_t* genovec, const uintptr_t* dosage_present, const uint16_t* dosage_main, uint32_t dosage_ct, PgenEmitter* emp);

void PgenEmitBiallelicGenovecDphase16(const uintptr_t* genovec, const uintptr_t* phasepresent, const uintptr_t* phaseinfo, const uintptr_t* dosage_present, const uintptr_t* dphase_present, const uint16_t* dosage_main, const int16_t* dphase_delta, uint32_t dosage_ct, uint32_t dphase_ct, PgenEmitter* emp);

void PgenEmitMultiallelicSparse(const uintptr_t* genovec, const uintptr_t* patch_01_set, const AlleleCode* patch_01_vals, const uintptr_t* patch_10_set, const AlleleCode* patch_10_vals, uint32_t allele_ct, uint32_t patch_01_ct, uint32_t patch_10_ct, PgenEmitter* emp);

void PgenEmitMultiallelicGenovecHphase(const uintptr_t* genovec, const uintptr_t* patch_01_set, const AlleleCode* patch_01_vals, const uintptr_t* patch_10_set, const AlleleCode* patch_10_vals, const uintptr_t* phasepresent, const uintptr_t* phaseinfo, uint32_t allele_ct, uint32_t patch_01_ct, uint32_t patch_10_ct, PgenEmitter* emp);

void PgenEmitMultiallelicGenovecDphase16(const PgenVariant* pgvp, uint32_t allele_ct, PgenEmitter* emp);

// Main thread: performs a recorded append call.
PglErr PgenEmitReplay(const PgenEmit* emitp, STPgenWriter* spgwp);

#ifdef __cplusplus
}  // namespace plink2
#endif

#endif  // __PLINK2_PGEN_EMIT_H__

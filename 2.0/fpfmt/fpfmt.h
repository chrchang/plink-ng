// Copyright 2025 The Go Authors. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

// C99 port of the float64 formatting half of Russ Cox's fpfmt
// (https://github.com/rsc/fpfmt, https://research.swtch.com/fp); see
// README.plink2.  Both functions produce digits only: a decimal significand d
// and exponent p with |f| = d * 10^p (correctly rounded, or the shortest
// round-trip value).  Laying the digits out as text is left to the caller.

#ifndef FPFMT_H
#define FPFMT_H

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

// Sets *dp, *pp to the n-digit decimal form of |f|, correctly rounded (ties
// to even): 10^(n-1) <= *dp < 10^n, and |f| ~= *dp * 10^*pp.
// f must be finite and nonzero, and 1 <= n <= 18.
void FpfmtFixedWidth(double f, uint32_t n, uint64_t* dp, int32_t* pp);

// Sets *dp, *pp to the shortest decimal d * 10^p that reads back as |f|,
// choosing the one closest to |f| when several have that length (ties to
// even).  *dp has no trailing zeros and at most 17 digits.  f must be finite
// and nonzero.
void FpfmtShort(double f, uint64_t* dp, int32_t* pp);

#ifdef __cplusplus
}
#endif

#endif  // FPFMT_H

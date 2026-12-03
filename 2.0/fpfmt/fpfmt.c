// Copyright 2025 The Go Authors. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

// C99 port of FixedWidth() and Short() from fpfmt.go in
// https://github.com/rsc/fpfmt; see README.plink2.  The algorithm is described
// at https://research.swtch.com/fp.  Comments are mostly the original's.

#include "fpfmt.h"

#include <string.h>

#include "fpfmt_pow10tab.h"

#if defined(_MSC_VER) && !defined(__clang__)
#  include <intrin.h>
#endif

// Define FPFMT_NO_INT128 to test the portable FpfmtMul64() used by 32-bit
// builds.
#if defined(__SIZEOF_INT128__) && !defined(FPFMT_NO_INT128)
#  define FPFMT_HAVE_U128
__extension__ typedef unsigned __int128 FpfmtU128;
#endif

// Returns the high 64 bits of x * y, and sets *lo to the low 64 bits.
static inline uint64_t FpfmtMul64(uint64_t x, uint64_t y, uint64_t* lo) {
#if defined(FPFMT_HAVE_U128)
  const FpfmtU128 r = (FpfmtU128)x * y;
  *lo = (uint64_t)r;
  return (uint64_t)(r >> 64);
#elif defined(_MSC_VER) && !defined(__clang__) && defined(_M_X64) && !defined(FPFMT_NO_INT128)
  uint64_t hi;
  *lo = _umul128(x, y, &hi);
  return hi;
#else
  const uint64_t x0 = x & 0xffffffffU;
  const uint64_t x1 = x >> 32;
  const uint64_t y0 = y & 0xffffffffU;
  const uint64_t y1 = y >> 32;
  const uint64_t w0 = x0 * y0;
  const uint64_t t = x1 * y0 + (w0 >> 32);
  const uint64_t w1 = (t & 0xffffffffU) + x0 * y1;
  *lo = x * y;
  return x1 * y1 + (t >> 32) + (w1 >> 32);
#endif
}

// Number of leading zero bits in x, which must be nonzero.
static inline int FpfmtClz64(uint64_t x) {
#if defined(__GNUC__) || defined(__clang__)
  return __builtin_clzll(x);
#elif defined(_MSC_VER) && defined(_M_X64)
  unsigned long idx;
  _BitScanReverse64(&idx, x);
  return 63 - (int)idx;
#else
  int n = 0;
  while (!(x & (UINT64_C(1) << 63))) {
    x <<= 1;
    ++n;
  }
  return n;
#endif
}

static inline uint64_t FpfmtRotr64(uint64_t x, int s) {
  return (x >> s) | (x << (64 - s));
}

// unpack64 returns m, e such that |f| = m * 2**e, with m's high bit set.
// The caller is expected to have handled 0, NaN, and ±Inf already.
static inline void FpfmtUnpack64(double f, uint64_t* mp, int* ep) {
  const int shift = 64 - 53;
  const int min_exp = -(1074 + shift);
  uint64_t b;
  memcpy(&b, &f, sizeof(b));
  uint64_t m = (UINT64_C(1) << 63) | ((b & ((UINT64_C(1) << 52) - 1)) << shift);
  const int e = (int)((b >> 52) & ((1U << shift) - 1));
  if (e == 0) {
    m &= ~(UINT64_C(1) << 63);
    const int s = FpfmtClz64(m);
    *mp = m << s;
    *ep = min_exp - s;
    return;
  }
  *mp = m;
  *ep = (e - 1) + min_exp;
}

// An "unrounded" value is the integer part of a nonnegative real x, times 4,
// plus a half bit (bit 1) and a sticky bit (bit 0, set iff x was not exactly
// representable in this form).
static inline uint64_t FpfmtUFloor(uint64_t u) { return u >> 2; }
static inline uint64_t FpfmtURound(uint64_t u) { return (u + 1 + ((u >> 2) & 1)) >> 2; }
static inline uint64_t FpfmtUCeil(uint64_t u) { return (u + 3) >> 2; }

static inline uint64_t FpfmtUDiv(uint64_t u, uint64_t d) {
  return (u / d) | (u & 1) | (u % d != 0);
}

// log10Pow2(x) returns ⌊log₁₀ 2**x⌋ = ⌊x * log₁₀ 2⌋.
static inline int FpfmtLog10Pow2(int x) {
  // log₁₀ 2 ≈ 0.30102999566 ≈ 78913 / 2^18
  return (x * 78913) >> 18;
}

// log2Pow10(x) returns ⌊log₂ 10**x⌋ = ⌊x * log₂ 10⌋.
static inline int FpfmtLog2Pow10(int x) {
  // log₂ 10 ≈ 3.32192809489 ≈ 108853 / 2^15
  return (x * 108853) >> 15;
}

// skewed computes the skewed footprint of m * 2**e,
// which is ⌊log₁₀ 3/4 * 2**e⌋ = ⌊e*(log₁₀ 2)-(log₁₀ 4/3)⌋.
static inline int FpfmtSkewed(int e) {
  return (e * 631305 - 261663) >> 21;
}

static const uint64_t kFpfmtU64Pow10[20] = {
  UINT64_C(1), UINT64_C(10), UINT64_C(100), UINT64_C(1000), UINT64_C(10000),
  UINT64_C(100000), UINT64_C(1000000), UINT64_C(10000000),
  UINT64_C(100000000), UINT64_C(1000000000), UINT64_C(10000000000),
  UINT64_C(100000000000), UINT64_C(1000000000000),
  UINT64_C(10000000000000), UINT64_C(100000000000000),
  UINT64_C(1000000000000000), UINT64_C(10000000000000000),
  UINT64_C(100000000000000000), UINT64_C(1000000000000000000),
  UINT64_C(10000000000000000000)
};

// Scaling constants for a given e, p pair: 10^p's table entry, and the shift.
typedef struct FpfmtScalerStruct {
  uint64_t pm_hi;
  uint64_t pm_lo;
  int s;
} FpfmtScaler;

// prescale returns the scaling constants for e, p.
// lp must be log2Pow10(p).
static inline FpfmtScaler FpfmtPrescale(int e, int p, int lp) {
  FpfmtScaler c;
  c.pm_hi = FpfmtPow10Tab[p - kFpfmtPow10Min][0];
  c.pm_lo = FpfmtPow10Tab[p - kFpfmtPow10Min][1];
  c.s = -(e + lp + 3);
  return c;
}

// uscale returns unround(x * 2**e * 10**p).
// The caller should pass c = prescale(e, p, log2Pow10(p))
// and should have left-justified x so its high bit is set.
// (For both callers here, 0 < c.s < 64.)
static inline uint64_t FpfmtUScale(uint64_t x, FpfmtScaler c) {
  uint64_t mid;
  uint64_t hi = FpfmtMul64(x, c.pm_hi, &mid);
  uint64_t sticky = 1;
  if (!(hi & ((UINT64_C(1) << c.s) - 1))) {
    uint64_t unused;
    const uint64_t mid2 = FpfmtMul64(x, c.pm_lo, &unused);
    sticky = (mid - mid2 > 1);
    hi -= (mid < mid2);
  }
  return (hi >> c.s) | sticky;
}

// trimZeros removes trailing zeros from x * 10**p.
// If x ends in k zeros, trimZeros returns x/10**k, p+k.
// It assumes that x ends in at most 16 zeros.
static inline void FpfmtTrimZeros(uint64_t x, int p, uint64_t* xp, int32_t* pp) {
  const uint64_t max_u64 = ~UINT64_C(0);
  const uint64_t inv5p8 = UINT64_C(0xc767074b22e90e21);  // inverse of 5**8
  const uint64_t inv5p4 = UINT64_C(0xd288ce703afb7e91);  // inverse of 5**4
  const uint64_t inv5p2 = UINT64_C(0x8f5c28f5c28f5c29);  // inverse of 5**2
  const uint64_t inv5 = UINT64_C(0xcccccccccccccccd);  // inverse of 5
  uint64_t d;

  // Cut 1 zero, or else return.
  d = FpfmtRotr64(x * inv5, 1);
  if (d <= max_u64 / 10) {
    x = d;
    p += 1;
  } else {
    *xp = x;
    *pp = p;
    return;
  }

  // Cut 8 zeros, then 4, then 2, then 1.
  d = FpfmtRotr64(x * inv5p8, 8);
  if (d <= max_u64 / 100000000) {
    x = d;
    p += 8;
  }
  d = FpfmtRotr64(x * inv5p4, 4);
  if (d <= max_u64 / 10000) {
    x = d;
    p += 4;
  }
  d = FpfmtRotr64(x * inv5p2, 2);
  if (d <= max_u64 / 100) {
    x = d;
    p += 2;
  }
  d = FpfmtRotr64(x * inv5, 1);
  if (d <= max_u64 / 10) {
    x = d;
    p += 1;
  }
  *xp = x;
  *pp = p;
}

void FpfmtFixedWidth(double f, uint32_t n, uint64_t* dp, int32_t* pp) {
  uint64_t m;
  int e;
  FpfmtUnpack64(f, &m, &e);
  int p = (int)n - 1 - FpfmtLog10Pow2(e + 63);
  const uint64_t u = FpfmtUScale(m, FpfmtPrescale(e, p, FpfmtLog2Pow10(p)));
  uint64_t d = FpfmtURound(u);
  if (d >= kFpfmtU64Pow10[n]) {
    d = FpfmtURound(FpfmtUDiv(u, 10));
    --p;
  }
  *dp = d;
  *pp = -p;
}

void FpfmtShort(double f, uint64_t* dp, int32_t* pp) {
  const int min_exp = -1085;
  uint64_t m;
  int e;
  FpfmtUnpack64(f, &m, &e);

  uint64_t min;
  int p;
  int z = 11;  // extra zero bits at bottom of m; 11 for 53-bit m
  if ((m == (UINT64_C(1) << 63)) && (e > min_exp)) {
    p = -FpfmtSkewed(e + z);
    min = m - (UINT64_C(1) << (z - 2));  // min = m - 1/4 * 2**(e+z)
  } else {
    if (e < min_exp) {
      z = 11 + (min_exp - e);
    }
    p = -FpfmtLog10Pow2(e + z);
    min = m - (UINT64_C(1) << (z - 1));  // min = m - 1/2 * 2**(e+z)
  }
  const uint64_t max = m + (UINT64_C(1) << (z - 1));  // max = m + 1/2 * 2**(e+z)
  const uint64_t odd = (m >> z) & 1;

  const FpfmtScaler pre = FpfmtPrescale(e, p, FpfmtLog2Pow10(p));
  const uint64_t dmin = FpfmtUCeil(FpfmtUScale(min, pre) + odd);
  const uint64_t dmax = FpfmtUFloor(FpfmtUScale(max, pre) - odd);

  uint64_t d = dmax / 10;
  if (d * 10 >= dmin) {
    FpfmtTrimZeros(d, -(p - 1), dp, pp);
    return;
  }
  d = dmin;
  if (d < dmax) {
    d = FpfmtURound(FpfmtUScale(m, pre));
  }
  *dp = d;
  *pp = -p;
}

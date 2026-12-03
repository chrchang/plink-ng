// Checks FormatNum() in 2.0/utils/ptxt/ptxt.cc, the %.<prec>g formatter
// behind 'ptxt print'.  The functions are pulled out of ptxt.cc at build time
// (see Makefile), so this always tests the real code.
//
// At precisions 1 to 17 the output must match printf's %.<prec>g.  At
// precision 0 (shortest round trip) it must read back as the same double, no
// shorter decimal may do so, and it must match printf at its own length
// whenever printf's value reads back too (i.e. it must be the closest
// candidate of that length).
//
// Usage: fmtcheck [N]   N values per pattern family per precision
//                       (default 3000000; about 1 minute on an M2 Pro).
// Exits 1 on any mismatch.
//
// Comparing against printf assumes a correctly rounding libc, which holds
// for glibc and macOS on non-integral values.  (Integral values are skipped:
// FormatNum prints them as integers, like awk.)

#include "plink2_base.h"
#include "fpfmt/fpfmt.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <chrono>
using namespace plink2;
#include "fmt_extracted.h"
static uint64_t s = 0x9E3779B97F4A7C15ULL;
static uint64_t rnd() { s ^= s << 13; s ^= s >> 7; s ^= s << 17; return s; }

static double RandVal(long i) {
  double d;
  switch (i % 7) {
    case 0: { uint64_t bits = rnd(); memcpy(&d, &bits, 8); break; }
    case 1: d = (double)(rnd() % 100000000) / pow(10, rnd() % 12); break;
    case 2: d = ((double)(rnd() % 2000000) + 0.5) / pow(10, rnd() % 10); break;
    case 3: d = (rnd() % 100000000) * ldexp(1.0, (int)(rnd() % 80) - 60); break;
    case 4: {  // decimal ties at the prec-th digit, nudged by 0..2 ulps
      double base = (double)(rnd() % 1000000000000000ULL) + 0.5;
      d = base * pow(10, (int)(rnd() % 40) - 25);
      int nudge = (int)(rnd() % 5) - 2;
      for (; nudge > 0; --nudge) d = nextafter(d, INFINITY);
      for (; nudge < 0; ++nudge) d = nextafter(d, 0);
      break;
    }
    case 5: {  // powers of 2 (asymmetric rounding intervals) and denormals
      d = ldexp(1.0, (int)(rnd() % 2098) - 1074);
      if (rnd() & 1) d = nextafter(d, (rnd() & 1) ? INFINITY : 0);
      break;
    }
    default: d = (double)(rnd() % 1000) / 7.0 * pow(10, (int)(rnd() % 30) - 15); break;
  }
  if (rnd() & 1) d = -d;
  return d;
}

// Number of significant digits in a %g-style string.
static uint32_t SigDigits(const char* a) {
  uint32_t nd = 0;
  int lead = 1;
  for (const char* t = a; *t && *t != 'e'; ++t) {
    if (*t < '0' || *t > '9') continue;
    if (lead && *t == '0') continue;
    lead = 0;
    ++nd;
  }
  return nd;
}

// Returns 1 if some (nd)-digit decimal reads back as d (nd >= 1).
static int ShorterExists(double d, uint32_t nd) {
  char c[64];
  snprintf(c, sizeof c, "%.*e", (int)nd - 1, fabs(d));
  // c is the correctly rounded nd-digit value; its neighbors in the last
  // digit are the only other candidates that could be closer than 1 ulp.
  uint64_t q = 0;
  const char* t = c;
  for (; *t != 'e'; ++t) if (*t != '.') q = q * 10 + (*t - '0');
  const int x = atoi(t + 1) - (int)(nd - 1);
  for (int delta = -1; delta <= 1; ++delta) {
    char b[64];
    snprintf(b, sizeof b, "%llue%d", (unsigned long long)(q + delta), x);
    if (strtod(b, nullptr) == fabs(d)) return 1;
  }
  return 0;
}

int main(int argc, char** argv) {
  const long per = (argc > 1) ? atol(argv[1]) : 3000000;
  long bad = 0, n = 0, nonint = 0;
  char a[128], c[128];
  for (uint32_t prec = 0; prec <= 17; ++prec) {
    for (long i = 0; i < per; ++i) {
      const double d = RandVal(i);
      if (!(d == d) || isinf(d)) continue;
      ++n;
      const uint32_t la = FormatNum(d, prec, a); a[la] = 0;
      if (d == floor(d) && fabs(d) < 9.2e18) continue;  // integer path, not under test
      ++nonint;
      if (prec) {
        snprintf(c, sizeof c, "%.*g", (int)prec, d);
        if (strcmp(a, c)) { if (bad < 8) printf("prec %u %.17g: ptxt=%s printf=%s\n", prec, d, a, c); ++bad; }
        continue;
      }
      const uint32_t nd = SigDigits(a);
      const char* why = nullptr;
      if (strtod(a, nullptr) != d) why = "doesn't round-trip";
      else if (nd > 1 && ShorterExists(d, nd - 1)) why = "not shortest";
      else {
        snprintf(c, sizeof c, "%.*g", (int)nd, d);
        if (strtod(c, nullptr) == d && strcmp(a, c)) why = "not closest";
      }
      if (why) { if (bad < 8) printf("prec 0 %.17g: ptxt=%s (%s)\n", d, a, why); ++bad; }
    }
  }
  printf("%ld values, %ld non-integral: %ld mismatches\n", n, nonint, bad);
  // Timing on typical values.
  char buf[64]; double acc = 0;
  auto ns = [](auto x, auto y) { return std::chrono::duration<double, std::nano>(y - x).count() / 1e7; };
  const uint32_t precs[3] = {6, 17, 0};
  for (uint32_t pi = 0; pi < 3; ++pi) {
    auto t0 = std::chrono::steady_clock::now();
    for (int i = 1; i < 10000000; ++i) acc += FormatNum(i * 1.37e-3 + 1e-9, precs[pi], buf);
    auto t1 = std::chrono::steady_clock::now();
    printf("FormatNum prec %u: %.1f ns\n", precs[pi], ns(t0, t1));
  }
  auto t2 = std::chrono::steady_clock::now();
  for (int i = 1; i < 10000000; ++i) acc += snprintf(buf, 64, "%.6g", i * 1.37e-3 + 1e-9);
  auto t3 = std::chrono::steady_clock::now();
  printf("snprintf %%.6g: %.1f ns (%g)\n", ns(t2, t3), acc);
  return bad ? 1 : 0;
}

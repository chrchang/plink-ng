// Force-included (via -include) when building the PCA accuracy-harness
// binary: makes the .eigenvec/.eigenval writers (and everything else in
// plink2_matrix_calc.cc) print 17 significant digits instead of 6, so errors
// far below the normal output precision can be measured.
#ifndef PCA_ACCURACY_FULL_PRECISION_H
#define PCA_ACCURACY_FULL_PRECISION_H

#include <stdio.h>
#include "../../../include/plink2_string.h"

#ifdef __cplusplus
namespace plink2 {
#endif

static inline char* PcaAccuracyDtoa(double dxx, char* start) {
  return &(start[snprintf(start, 32, "%.17g", dxx)]);
}

#ifdef __cplusplus
}
#endif

#define dtoa_g(dxx, start) PcaAccuracyDtoa(dxx, start)

#endif

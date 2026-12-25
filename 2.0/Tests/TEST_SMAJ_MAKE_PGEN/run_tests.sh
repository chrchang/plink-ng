#!/bin/bash

# --make-pgen on a sample-major plink 1 .bed.
#
# The .bed is transposed straight to the final .pgen when the genotype matrix
# doesn't change.  This was also done with --sort-vars, --indiv-sort, --chr,
# --maj-ref, --zero-cluster, etc., so genotypes were assigned to the wrong
# samples/variants/alleles, or the .pgen didn't match the .pvar.
#
# Each case is compared with the same run on an equivalent variant-major .bed.
# compare.py also verifies that the shortcut is still used when it's safe.

set -exo pipefail

python3 compare.py "$1/plink2" $2 $3

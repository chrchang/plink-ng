#!/bin/bash

# The --r[2]-[un]phased matrix shapes compute the correlation matrix in row
# and column windows as large as memory allows.  --debug vcor-window= forces
# small windows here; the output must be identical.

# The weekly workflow sets PLINK2_FULL_TESTS=1 to sweep more window sizes and thread counts.

set -exo pipefail

plink2="$1/plink2 $2"

windows="3 16"
threads="1 4"
if [[ -n "$PLINK2_FULL_TESTS" ]]; then
  windows="1 3 7 16 100"
  threads="1 2 3 8"
fi

cmp_outputs() {
  for f in $1.*; do
    ext=${f#$1.}
    if [[ "$ext" != "log" ]]; then
      cmp $f $2.$ext
    fi
  done
}

$plink2 --dummy 150 301 0.02 acgt phase-freq=1 --seed 6 --make-pgen --out tmp_d > /dev/null

for spec in sq:"--r2-unphased square" tri4:"--r-unphased triangle bin4" sq0b:"--r2-unphased square0 bin" phtri:"--r-phased triangle"; do
  name=${spec%%:*}
  $plink2 --pfile tmp_d ${spec#*:} --out tmp_ref_$name > /dev/null
  for n in $windows; do
    for t in $threads; do
      $plink2 --pfile tmp_d ${spec#*:} --debug vcor-window=$n --threads $t --out tmp_cap_$name > /dev/null
      cmp_outputs tmp_ref_$name tmp_cap_$name
    done
  done
done

for p in 1 2 3; do
  $plink2 --pfile tmp_d --r2-unphased triangle --parallel $p 3 --out tmp_par > /dev/null
  $plink2 --pfile tmp_d --r2-unphased triangle --parallel $p 3 --debug vcor-window=7 --out tmp_parcap > /dev/null
  cmp_outputs tmp_par tmp_parcap
done

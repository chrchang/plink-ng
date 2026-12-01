#!/bin/bash

# The sample-major --export formats (and ind-major-bed) transpose the
# genotype matrix in as many passes, and write batches, as memory requires.
# --debug smaj-pass-samples= forces small passes and batches here; the output
# must be identical.  603 samples, so that even the coarsest cap still means
# several passes, and the last pass is a partial one.

# The weekly workflow sets PLINK2_FULL_TESTS=1 to sweep more caps and thread counts.

set -exo pipefail

plink2="$1/plink2 $2"

caps="1 100"
threads="0"
if [[ -n "$PLINK2_FULL_TESTS" ]]; then
  caps="1 5 37 100 250"
  threads="1 2 8"
fi

$plink2 --dummy 603 800 0.03 acgt phase-freq=0.5 --seed 3 --make-pgen --out tmp_d > /dev/null
# phylip-phased requires every het to be phased
$plink2 --dummy 603 800 acgt phase-freq=1 --seed 4 --make-pgen --out tmp_dp > /dev/null

for spec in A:tmp_d AD:tmp_d ped:tmp_d compound-genotypes:tmp_d phylip:tmp_d phylip-phased:tmp_dp ind-major-bed:tmp_d eigt:tmp_d; do
  fmt=${spec%%:*}
  infile=${spec#*:}
  $plink2 --pfile $infile --export $fmt --out tmp_ref_$fmt > /dev/null
  for n in $caps; do
    for t in $threads; do
      if [[ "$t" == "0" ]]; then
        tflag=""
      else
        tflag="--threads $t"
      fi
      $plink2 --pfile $infile --export $fmt $tflag --debug smaj-pass-samples=$n --out tmp_cap_$fmt > /dev/null
      for f in tmp_ref_$fmt.*; do
        ext=${f#tmp_ref_$fmt.}
        if [[ "$ext" != "log" ]]; then
          cmp $f tmp_cap_$fmt.$ext
        fi
      done
    done
  done
done

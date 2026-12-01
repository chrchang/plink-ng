#!/bin/bash

# KING's low-memory paths: --make-king[-table] computes the sample-pair
# triangle in as many passes as memory requires, and --king-table-subset /
# --make-king-table rel-check load as many sample pairs at a time as fit
# (reloading the rest later, including under --parallel).
# --debug king-cells= / king-pairs= force those here; the output must be
# identical.

# The weekly workflow sets PLINK2_FULL_TESTS=1 to sweep more caps.

set -exo pipefail

plink2="$1/plink2 $2"

cell_caps="300 3000"
pair_caps="1 7"
if [[ -n "$PLINK2_FULL_TESTS" ]]; then
  cell_caps="1 300 1000 3000 15000"
  pair_caps="1 7 100 1000"
fi

cmp_outputs() {
  for f in $1.*; do
    ext=${f#$1.}
    if [[ "$ext" != "log" ]]; then
      cmp $f $2.$ext
    fi
  done
}

$plink2 --dummy 203 1000 0.02 --seed 5 --make-pgen --out tmp_d > /dev/null
# families of 4, for rel-check
awk 'BEGIN{OFS="\t"} NR==1{print "#FID","IID","SEX"; next} {print "f" int((NR-2)/4), $1, $2}' tmp_d.psam > tmp_d2.psam
mv tmp_d2.psam tmp_d.psam

for spec in tri:"--make-king triangle" tbl:"--make-king-table" cut:"--king-cutoff 0.1"; do
  name=${spec%%:*}
  $plink2 --pfile tmp_d ${spec#*:} --out tmp_ref_$name > /dev/null
  for n in $cell_caps; do
    $plink2 --pfile tmp_d ${spec#*:} --debug king-cells=$n --out tmp_cap${n}_$name > /dev/null
    cmp_outputs tmp_ref_$name tmp_cap${n}_$name
  done
done

awk 'NR == 1 || NR % 7 == 0' tmp_ref_tbl.kin0 > tmp_subset.kin0
for spec in sub:"--make-king-table --king-table-subset tmp_subset.kin0" rel:"--make-king-table rel-check"; do
  name=${spec%%:*}
  $plink2 --pfile tmp_d ${spec#*:} --out tmp_ref_$name > /dev/null
  for n in $pair_caps; do
    $plink2 --pfile tmp_d ${spec#*:} --debug king-pairs=$n --out tmp_cap${n}_$name > /dev/null
    cmp_outputs tmp_ref_$name tmp_cap${n}_$name
  done
  for p in 1 2 3; do
    $plink2 --pfile tmp_d ${spec#*:} --parallel $p 3 --out tmp_par_$name > /dev/null
    $plink2 --pfile tmp_d ${spec#*:} --parallel $p 3 --debug king-pairs=5 --out tmp_parcap_$name > /dev/null
    cmp_outputs tmp_par_$name tmp_parcap_$name
  done
done

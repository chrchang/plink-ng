#!/bin/bash

# --eiggeno on a transposed (TGENO) .geno file loads as many variants per pass
# as memory allows, and skips passes with no variants left after --chr.
# --debug eig-load-variants= forces small passes here.  Each import must
# match both an uncapped import and the source fileset.
#
# Chromosome layout (4000 variants): 1 = 1-1200, 2 = 1201-2600,
# 3 = 2601-2650, 4 = 2651-4000.  With either 256- or 512-variant passes,
# --chr 1 skips trailing passes, --chr 3 leading and trailing ones,
# --chr 1,4 middle ones, and --chr 2,4 leading ones.
#
# The weekly workflow sets PLINK2_FULL_TESTS=1 to sweep more caps.

set -exo pipefail

plink2="$1/plink2 $2"

caps="1"
if [[ -n "$PLINK2_FULL_TESTS" ]]; then
  caps="1 300 1000"
fi

$plink2 --dummy 203 4000 0.03 acgt --seed 7 --make-pgen --out tmp_d0 > /dev/null
awk 'BEGIN{OFS="\t"} /^#/{print; next} {n++; $1 = (n <= 1200)? 1 : (n <= 2600)? 2 : (n <= 2650)? 3 : 4; print}' tmp_d0.pvar > tmp_d.pvar
cp tmp_d0.pgen tmp_d.pgen
cp tmp_d0.psam tmp_d.psam
$plink2 --pfile tmp_d --export eigt --out tmp_e > /dev/null

for c in all 1 3 1,4 2,4; do
  if [[ "$c" == "all" ]]; then
    chrflag=""
  else
    chrflag="--chr $c"
  fi
  $plink2 --pfile tmp_d $chrflag --export A --out tmp_src > /dev/null
  cut -f 7- tmp_src.raw > tmp_src_geno.txt
  $plink2 --eiggeno tmp_e.geno --eigind tmp_e.ind --eigsnp tmp_e.snp $chrflag --make-pgen --out tmp_ref > /dev/null
  $plink2 --pfile tmp_ref --export A --out tmp_ref_a > /dev/null
  cut -f 7- tmp_ref_a.raw | cmp tmp_src_geno.txt -
  for n in $caps; do
    $plink2 --eiggeno tmp_e.geno --eigind tmp_e.ind --eigsnp tmp_e.snp $chrflag --debug eig-load-variants=$n --make-pgen --out tmp_cap > /dev/null
    for ext in pgen pvar psam; do
      cmp tmp_ref.$ext tmp_cap.$ext
    done
  done
done

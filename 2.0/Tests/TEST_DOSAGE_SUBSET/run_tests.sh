#!/bin/bash

# Dosage and phased-dosage reads with a sample subset.
#
# Reading with --keep must give the same values as first writing the subset
# with --make-pgen and then reading it unsubsetted.  The subsets cover a
# random half (with some all-kept 64-sample blocks), every third sample, and
# a contiguous block; the datasets cover sparse and dense dosages, with and
# without dosage phasing.

set -exo pipefail

plink2="$1/plink2 $2 $3"

$plink2 --dummy 700 300 0.02 dosage-freq=0.05 --make-pgen --out tmp_sparse > /dev/null
$plink2 --dummy 700 300 0.02 dosage-freq=0.6 --make-pgen --out tmp_dense > /dev/null
$plink2 --dummy 700 300 0.02 dosage-freq=0.4 phase-freq=0.7 --make-pgen --out tmp_phased > /dev/null

awk 'NR > 1 && (NR <= 130 || ((NR * 7919) % 1000) < 500) {print $1}' tmp_sparse.psam > tmp_keep_rand.txt
awk 'NR > 1 && NR % 3 == 0 {print $1}' tmp_sparse.psam > tmp_keep_every3.txt
awk 'NR > 200 && NR <= 520 {print $1}' tmp_sparse.psam > tmp_keep_block.txt

for data in sparse dense phased; do
  for keep in rand every3 block; do
    $plink2 --pfile tmp_$data --keep tmp_keep_$keep.txt --make-pgen --out tmp_sub > /dev/null
    $plink2 --pfile tmp_$data --keep tmp_keep_$keep.txt --export A-transpose vcf vcf-dosage=HDS-force --out tmp_direct > /dev/null
    $plink2 --pfile tmp_sub --export A-transpose vcf vcf-dosage=HDS-force --out tmp_presub > /dev/null
    diff -q tmp_direct.traw tmp_presub.traw
    diff -q <(grep -v '^##' tmp_direct.vcf) <(grep -v '^##' tmp_presub.vcf)
  done
done

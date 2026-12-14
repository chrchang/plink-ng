#!/bin/bash

# --sample-diff counts-only reads biallelic hardcall records as difflists when
# they are stored sparsely, and then only visits the pairs touching a difflist
# sample.  The per-variant report path always reads densely, so its
# .sdiff.summary is the reference here.
#
# The sparse filesets cover rare, near-fixed-ALT, almost-all-het and
# almost-all-missing (common genotype missing -> dense fallback) records, LD
# copies of sparse records, chrX (even samples male), and chrY (chr 2
# relabeled).  Pair sets: all pairs among a small subset (high pair count per
# sample, so the dense fallback for long difflists triggers), one base sample
# vs. many, and random same-sex pairs (some repeated in both orders).  The
# 4000-sample fileset has difflists longer than one 64-entry group.

set -exo pipefail

BUILD=$1
EXTRA1=$2
EXTRA2=$3

COLS="counts-cols=+nobs,+nobsibs,+ibs0,+ibs1"

# check <fileset> <other flags> <--sample-diff pair args...>
check() {
    local ds="$1"
    local flags="$2"
    shift 2
    $BUILD/plink2 $EXTRA1 $EXTRA2 --pfile $ds $flags --sample-diff counts-only $COLS "$@" --out tmp_counts
    $BUILD/plink2 $EXTRA1 $EXTRA2 --pfile $ds $flags --sample-diff $COLS "$@" --out tmp_main
    diff -q tmp_counts.sdiff.summary tmp_main.sdiff.summary
}

for ns in 400 4000; do
    awk -v ns=$ns -f ../TEST_MISSING_FUSION/make_sparse_vcf.awk > tmp_s.vcf
    awk -v ns=$ns 'BEGIN {print "#IID\tSEX"; for (i = 0; i != ns; ++i) {printf "s%03d\t%d\n", i, 2 - (i % 2)}}' > tmp_sex.txt
    $BUILD/plink2 $EXTRA1 $EXTRA2 --vcf tmp_s.vcf --update-sex tmp_sex.txt --make-pgen --out tmp_s
    awk 'BEGIN {OFS = "\t"} /^#/ {print; next} {if ($1 == "2") {$1 = "Y"}; print}' tmp_s.pvar > tmp_y.pvar
    mv tmp_y.pvar tmp_s.pvar

    # all pairs among 30 males / 30 females
    males=$(awk 'BEGIN {for (i = 0; i != 60; i += 2) {printf "s%03d ", i * 3}}')
    females=$(awk 'BEGIN {for (i = 1; i != 61; i += 2) {printf "s%03d ", i * 3}}')
    check tmp_s "" ids=$males
    check tmp_s "" ids=$females
    # one base sample vs. every other same-sex sample
    others=$(awk -v ns=$ns 'BEGIN {for (i = 3; i < ns; i += 2) {printf "s%03d ", i}}')
    check tmp_s "" base=s001 $others
    # random same-sex pairs; each also appears reversed
    awk -v ns=$ns 'BEGIN {
      srand(11);
      for (k = 0; k != 3 * ns; ++k) {
        a = int(rand() * ns);
        b = int(rand() * ns);
        if ((a % 2) != (b % 2)) {
          b = (b + 1) % ns;
        }
        if (a == b) {
          continue;
        }
        printf "s%03d\ts%03d\n", a, b;
        if (k % 50 == 0) {
          printf "s%03d\ts%03d\n", b, a;
        }
      }
    }' > tmp_pairs.txt
    check tmp_s "" file=tmp_pairs.txt
    # autosomes only, so that male-female pairs are allowed
    awk -v ns=$ns 'BEGIN {srand(13); for (k = 0; k != ns; ++k) {a = int(rand() * ns); b = int(rand() * ns); if (a != b) {printf "s%03d\ts%03d\n", a, b}}}' > tmp_pairs_mf.txt
    check tmp_s "--chr 1" file=tmp_pairs_mf.txt
done

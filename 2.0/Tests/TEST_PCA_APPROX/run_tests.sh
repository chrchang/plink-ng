#!/bin/bash

# "--pca approx" (block Krylov iteration) vs. exact --pca.
#
# The block Krylov method builds its projected matrix from every pass over
# the genotype data, so any pass-to-pass inconsistency (e.g. a stale thread
# group state on a later pass) shows up as a large eigenvalue error even for
# well-separated PCs.  The old FastPCA port only depended on its final pass
# and would not have noticed.
#
# Checks, against exact --pca on the same data:
# - well-separated PCs: eigenvalues match to output precision, and
#   1 - |corr(eigenvectors)| <= 1e-6, with --threads 1, 3 and the default.
#   (The convergence test stops once each residual is <= 1e-3 times the
#   eigenvalue gap, which bounds the eigenvector angle by ~1e-3, i.e.
#   1 - |corr| by ~5e-7; exactly where it stops varies with floating-point
#   rounding across platforms.  A broken pass yields errors many orders of
#   magnitude larger.)
# - PCs inside the noise bulk: eigenvalues match to the requested bulk-tol=
#   (2e-2 by default; 1e-3 is requested in most checks below);
# - small sample count (the Krylov space is exhausted) and
#   rank-deficient genotype matrices (fewer variants than requested Krylov
#   directions): results still match exact PCA;
# - more PCs than variants: clean error.
# Hardcall-only biallelic data goes through the genotype-native kernel; a
# multiallelic variant forces the expanded-double path.

set -exo pipefail

plink2="$1/plink2 $2 $3"

# n samples in 5 discrete populations with decreasing differentiation, m
# variants, optional missing-call rate.  Population frequency = ancestral
# frequency + uniform shift, clipped.
gen_data() {
  awk -v n=$1 -v m=$2 -v seed=$3 -v miss=${4:-0} 'BEGIN {
    srand(seed)
    for (s = 1; s <= n; ++s) {
      print "s" s, "s" s, 0, 0, 0, -9 > "tmp_data.fam"
    }
    for (v = 1; v <= m; ++v) {
      print 1, "v" v, 0, v * 1000, "A", "C" > "tmp_data.bim"
      p = 0.1 + 0.8 * rand()
      for (k = 0; k < 5; ++k) {
        q = p + (0.4 / (k + 1)) * (rand() - 0.5)
        f[k] = (q < 0.02)? 0.02 : ((q > 0.98)? 0.98 : q)
      }
      line = ""
      for (s = 0; s < n; ++s) {
        q = f[s % 5]
        line = line ((rand() < miss)? 3 : ((rand() < q) + (rand() < q)))
      }
      print line
    }
  }' > tmp_data.txt
  # Text genotype counts -> .bed via --import-dosage would be slower; build a
  # .ped instead.
  awk 'NR == FNR { g[FNR] = $0; m = FNR; next }
       {
         out = $1 " " $2 " 0 0 0 -9"
         s = FNR
         for (v = 1; v <= m; ++v) {
           c = substr(g[v], s, 1)
           out = out ((c == 3)? " 0 0" : ((c == 2)? " A A" : ((c == 1)? " A C" : " C C")))
         }
         print out
       }' tmp_data.txt tmp_data.fam > tmp_data.ped
  awk '{ print $1, $2, $3, $4 }' tmp_data.bim > tmp_data.map
  $plink2 --pedmap tmp_data --make-bed --out tmp_data > /dev/null
}

# compare_pcs <prefix1> <prefix2> <PC count to compare as vectors>
#   <vector tol (1 - |corr|)> <eigenvalue PC count> <eigenvalue rel tol>
compare_pcs() {
  paste $1.eigenval $2.eigenval | awk -v ct=$5 -v tol=$6 '
    function abs(x) { return (x < 0)? -x : x }
    NR <= ct { d = abs($1 - $2) / $1; if (d > tol) { print "eigenvalue " NR ": " $1 " vs. " $2; exit 1 } }'
  awk -v ct=$3 -v tol=$4 'function abs(x) { return (x < 0)? -x : x }
    FNR == 1 { for (i = 1; i <= NF; ++i) { if ($i == "PC1") { c0 = i } }; next }
    NR == FNR { for (k = 0; k < ct; ++k) { a[FNR, k] = $(c0 + k) }; next }
    { for (k = 0; k < ct; ++k) { b[FNR, k] = $(c0 + k) }; n = FNR }
    END {
      for (k = 0; k < ct; ++k) {
        saa = sbb = sab = 0
        for (i = 2; i <= n; ++i) { saa += a[i, k] * a[i, k]; sbb += b[i, k] * b[i, k]; sab += a[i, k] * b[i, k] }
        d = 1 - abs(sab) / sqrt(saa * sbb)
        if (d > tol) { print "PC" (k + 1) ": 1 - |corr| = " d; exit 1 }
      }
    }' $1.eigenvec $2.eigenvec
}

# 1. Main comparison: 1000 samples, 3000 variants.  PCs 1-4 carry the
# population structure; 5-10 are inside the bulk.
gen_data 1000 3000 1
$plink2 --bfile tmp_data --pca 10 --out tmp_exact > /dev/null
for threads in 1 3 0; do
  if [[ $threads -eq 0 ]]; then
    targ=""
  else
    targ="--threads $threads"
  fi
  $plink2 --bfile tmp_data --pca 10 approx bulk-tol=0.001 $targ --seed 7 --out tmp_approx > /dev/null
  # more than one pass must have happened for this test to mean anything
  test "$(grep -o '[0-9]* passes over the data' tmp_approx.log | cut -d ' ' -f 1)" -ge 3
  compare_pcs tmp_exact tmp_approx 4 1e-6 4 2e-6
  compare_pcs tmp_exact tmp_approx 0 0 10 1e-3
done
# Default bulk-tol=.
$plink2 --bfile tmp_data --pca 10 approx --seed 7 --out tmp_approx > /dev/null
compare_pcs tmp_exact tmp_approx 4 1e-6 4 2e-6
compare_pcs tmp_exact tmp_approx 0 0 10 2e-2
# bulk-tol= without 'approx', or out of range.
if $plink2 --bfile tmp_data --pca 10 bulk-tol=0.01 --out tmp_approx > /dev/null; then
  exit 1
fi
grep -q "bulk-tol= requires 'approx'" tmp_approx.log
for tol in 0 1 x; do
  if $plink2 --bfile tmp_data --pca 10 approx bulk-tol=$tol --out tmp_approx > /dev/null; then
    exit 1
  fi
done

# 1b. Same data with one variant made triallelic (expanded-double path).
$plink2 --bfile tmp_data --export vcf --out tmp_data > /dev/null
awk -F '\t' -v OFS='\t' '!/^#/ && ($3 == "v10") { $5 = $5 ",G"; for (i = 10; i <= NF; ++i) { if ($i == "1/1") { $i = "2/2" } } } { print }' tmp_data.vcf > tmp_multi.vcf
$plink2 --vcf tmp_multi.vcf --make-pgen --out tmp_multi > /dev/null
$plink2 --pfile tmp_multi --pca 10 --out tmp_exact_multi > /dev/null
$plink2 --pfile tmp_multi --pca 10 approx bulk-tol=0.001 --seed 7 --out tmp_approx > /dev/null
compare_pcs tmp_exact_multi tmp_approx 4 1e-6 4 2e-6
compare_pcs tmp_exact_multi tmp_approx 0 0 10 1e-3

# 2. Different seeds agree with each other on the separated PCs.
$plink2 --bfile tmp_data --pca 4 approx --seed 11 --out tmp_approx2 > /dev/null
$plink2 --bfile tmp_data --pca 10 --out tmp_exact > /dev/null
compare_pcs tmp_exact tmp_approx2 4 1e-6 4 2e-6

# 3. Small sample count: with 5 PCs the block width is 15, so the 4th block
# exhausts the 55-dimensional sample space and is partly zero-padded.  (Exact
# --pca needs >= 50 samples without --read-freq.)
# (--maf: exact --pca's GRM frequency floor at this sample size.)
gen_data 55 400 2
$plink2 --bfile tmp_data --maf 0.05 --pca 5 --out tmp_exact > /dev/null
$plink2 --bfile tmp_data --maf 0.05 --pca 5 approx --out tmp_approx > /dev/null
test "$(grep -o '[0-9]* passes over the data (block size 15)' tmp_approx.log | cut -d ' ' -f 1)" -le 4
compare_pcs tmp_exact tmp_approx 3 1e-6 5 2e-6

# 4. Rank-deficient genotype matrix: 300 samples, 14 variants; 10 PCs
# requested, so the Krylov space runs out of new directions and is padded.
gen_data 300 14 3
$plink2 --bfile tmp_data --pca 10 --out tmp_exact > /dev/null
$plink2 --bfile tmp_data --pca 10 approx --out tmp_approx > /dev/null
compare_pcs tmp_exact tmp_approx 0 0 10 2e-6

# 5. Several genotype-native kernel batches (4096 variants each, the last one
# partial and not a multiple of 4), with missing calls; "--pca approx"
# mean-imputes them.
gen_data 300 13001 5 0.02
$plink2 --bfile tmp_data --pca 6 meanimpute --out tmp_exact > /dev/null
for threads in 1 3; do
  $plink2 --bfile tmp_data --pca 6 approx bulk-tol=0.001 --threads $threads --seed 7 --out tmp_approx > /dev/null
  compare_pcs tmp_exact tmp_approx 4 1e-6 4 2e-6
  compare_pcs tmp_exact tmp_approx 0 0 6 1e-3
done

# 6. More PCs than variants.
gen_data 300 6 4
if $plink2 --bfile tmp_data --pca 8 approx --out tmp_approx > /dev/null; then
  exit 1
fi
grep -q "Too few variants" tmp_approx.log

rm -f tmp_*

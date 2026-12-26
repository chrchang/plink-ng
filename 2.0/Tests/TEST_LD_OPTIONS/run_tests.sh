#!/bin/bash

# LD pruning, --r2 window, and LD Score options with no other test coverage:
# --indep-pairphase, --indep-order, --indep-preferred, --ld-window-cm,
# --ld-score-founders, and --ld-score-window-cm.
# Requires plink (1.9) to be in the system PATH.
#
# Regression check: --ld-score's default 1 cM window was stored as exactly
# 1.0, while an explicit --ld-score-window-cm value is stretched by a small
# epsilon, so variants exactly 1 cM away were dropped by the default window
# but kept by an explicit "--ld-score-window-cm 1".

set -exo pipefail

plink2="$1/plink2 $2 $3"

python3 make_data.py
$plink2 --vcf tmp_data.vcf --make-pgen --out tmp_data > /dev/null
$plink2 --pfile tmp_data --make-bed --out tmp_data > /dev/null

# --- --indep-order ---
# '1' replicates PLINK 1.x exactly; the default ('2') prunes differently
# with these parameters.
plink --bfile tmp_data --indep-pairwise 30 3 0.2 --out plink19_prune > /dev/null
$plink2 --pfile tmp_data --indep-pairwise 30 3 0.2 --indep-order 1 --out tmp_o1 > /dev/null
$plink2 --pfile tmp_data --indep-pairwise 30 3 0.2 --out tmp_o2 > /dev/null
$plink2 --pfile tmp_data --indep-pairwise 30 3 0.2 --indep-order 2 --out tmp_o2b > /dev/null
diff -q tmp_o1.prune.in plink19_prune.prune.in
diff -q tmp_o1.prune.out plink19_prune.prune.out
diff -q tmp_o2.prune.in tmp_o2b.prune.in
if diff -q tmp_o1.prune.in tmp_o2.prune.in > /dev/null; then
    exit 1
fi
if $plink2 --pfile tmp_data --indep-pairwise 30 3 0.2 --indep-order 3 --out tmp_bad > /dev/null 2>&1; then
    exit 1
fi

# --- --indep-preferred ---
# Four variants the default run prunes, far enough apart not to compete
# with each other, are all kept when preferred.  An unknown ID is ignored.
awk -F 'v' 'NR == 1 {print "v" $2; last = $2; next} $2 - last >= 60 {print "v" $2; last = $2}' tmp_o2.prune.out | head -n 4 > tmp_pref.txt
test "$(wc -l < tmp_pref.txt)" -eq 4
test "$(grep -cxFf tmp_pref.txt tmp_o2.prune.in || true)" -eq 0
for order in 1 2; do
    $plink2 --pfile tmp_data --indep-pairwise 30 3 0.2 --indep-order $order --indep-preferred tmp_pref.txt --out tmp_pref$order > /dev/null
    test "$(grep -cxFf tmp_pref.txt tmp_pref$order.prune.in)" -eq 4
    # prune.in and prune.out still partition the variants.
    test "$(cat tmp_pref$order.prune.in tmp_pref$order.prune.out | sort -u | wc -l)" -eq 300
done
{ cat tmp_pref.txt; echo nosuch; } > tmp_pref_extra.txt
$plink2 --pfile tmp_data --indep-pairwise 30 3 0.2 --indep-preferred tmp_pref_extra.txt --out tmp_pref_extra > /dev/null
diff -q tmp_pref2.prune.in tmp_pref_extra.prune.in
# Two preferred variants with identical genotypes tie, and a tie removes the
# later one, under both pruning orders and both pruning commands.
$plink2 --vcf tmp_dup.vcf --make-pgen --out tmp_dup > /dev/null
printf 'v5\nv5dup\n' > tmp_dup_pref.txt
for cmd in pairwise pairphase; do
    for order in 1 2; do
        $plink2 --pfile tmp_dup --indep-$cmd 30 3 0.2 --indep-order $order --indep-preferred tmp_dup_pref.txt --out tmp_dup_$cmd$order > /dev/null
        grep -qx v5 tmp_dup_$cmd$order.prune.in
        grep -qx v5dup tmp_dup_$cmd$order.prune.out
    done
done

# --- --indep with --indep-preferred ---
# a, b, c, d are independent, and x is a noisy sum of them.  VIFs are 10 for x,
# and 3.25 for the others.
awk 'BEGIN {
    OFS = "\t"
    print "##fileformat=VCFv4.2"
    print "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">"
    line = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT"
    for (i = 0; i < 64; ++i) { line = line "\tS" i }
    print line
    split("a b x c d", ids, " ")
    split("1 2 0 4 8", bits, " ")
    for (v = 1; v <= 5; ++v) {
        line = "1\t" (1000 * v) "\t" ids[v] "\tA\tC\t.\t.\t.\tGT"
        for (i = 0; i < 64; ++i) {
            if (bits[v]) {
                dosage = 2 * (int(i / bits[v]) % 2)
            } else {
                dosage = (i % 2) + (int(i / 2) % 2) + (int(i / 4) % 2) + (int(i / 8) % 2) - 1
                if (dosage < 0) { dosage = 0 }
                if (dosage > 2) { dosage = 2 }
            }
            line = line "\t" ((dosage == 0)? "0/0" : ((dosage == 1)? "0/1" : "1/1"))
        }
        print line
    }
}' > tmp_vif.vcf
$plink2 --vcf tmp_vif.vcf --make-pgen --out tmp_vif > /dev/null
$plink2 --pfile tmp_vif --indep 5 1 5 --out tmp_vif0 > /dev/null
test "$(tr '\n' ' ' < tmp_vif0.prune.in)" = "a b c d "
# Only x exceeds the threshold, but removing any other variant is enough to fix
# that.
echo x > tmp_vif_pref1.txt
$plink2 --pfile tmp_vif --indep 5 1 5 --indep-preferred tmp_vif_pref1.txt --out tmp_vif1 > /dev/null
grep -qx x tmp_vif1.prune.in
test "$(wc -l < tmp_vif1.prune.in)" -eq 4
# If everything is preferred, the result is the same as without the flag.
printf 'a\nb\nx\nc\nd\n' > tmp_vif_pref2.txt
$plink2 --pfile tmp_vif --indep 5 1 5 --indep-preferred tmp_vif_pref2.txt --out tmp_vif2 > /dev/null
diff -q tmp_vif0.prune.in tmp_vif2.prune.in
# Preferred variants are pruned as if the others were absent.
awk '!/^#/ && NR % 3 == 0 {print $3}' tmp_data.pvar > tmp_vif_pref3.txt
$plink2 --pfile tmp_data --indep 1000kb 1.5 --indep-preferred tmp_vif_pref3.txt --out tmp_vif3 > /dev/null
$plink2 --pfile tmp_data --extract tmp_vif_pref3.txt --indep 1000kb 1.5 --out tmp_vif4 > /dev/null
grep -Fxf tmp_vif_pref3.txt tmp_vif3.prune.in | diff -q - tmp_vif4.prune.in
test "$(wc -l < tmp_vif4.prune.in)" -gt 1
test "$(wc -l < tmp_vif4.prune.out)" -gt 1

# --- constant variants ---
# These are treated as MAF=0 variants in LD with every other variant in the
# window: removed when there's a non-constant variant in the window, and
# otherwise one is kept.  (They used to be removed unless isolated.)
# chr1: v1 non-constant; v2, v3 constant and isolated.
# chr2: v4 non-constant, v5 constant, same window.
# chr3: v6 constant, alone on its chromosome.
# chr4: v7-v9 constant, same window.
# chr5: v10-v11 constant, v12 non-constant.  v10-v11 and v11-v12 share windows,
#       v10-v12 do not.
awk 'BEGIN {
    OFS = "\t"
    print "##fileformat=VCFv4.2"
    print "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">"
    line = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT"
    for (i = 0; i < 60; ++i) { line = line "\tS" i }
    print line
    split("1 1 1 2 2 3 4 4 4 5 5 5", chr, " ")
    split("100000 200000 300000 100000 100100 100000 100000 100100 100200 100000 100900 101800", pos, " ")
    split("p r a p r r r a r r r p", kind, " ")
    for (v = 1; v <= 12; ++v) {
        line = chr[v] "\t" pos[v] "\tv" v "\tA\tC\t.\t.\t.\tGT"
        for (i = 0; i < 60; ++i) {
            line = line "\t" ((kind[v] == "a")? "1|1" : ((kind[v] == "r")? "0|0" : ((i % 2)? "0|1" : "1|1")))
        }
        print line
    }
}' > tmp_const.vcf
$plink2 --vcf tmp_const.vcf --make-pgen --out tmp_const > /dev/null
for args in "--indep 1kb 2" "--indep-pairwise 1kb 0.5" "--indep-pairwise 1kb 0.5 --indep-order 1" "--indep-pairphase 1kb 0.5" "--indep-pairphase 1kb 0.5 --indep-order 1"; do
    $plink2 --pfile tmp_const $args --out tmp_const1 > /dev/null
    test "$(tr '\n' ' ' < tmp_const1.prune.in)" = "v1 v2 v3 v4 v6 v7 v10 v12 "
    test "$(tr '\n' ' ' < tmp_const1.prune.out)" = "v5 v8 v9 v11 "
done
# --indep-preferred constant variants do not displace non-constant variants, and
# are only displaced by other preferred variants.
printf 'v5\nv8\nv11\n' > tmp_const_pref1.txt
printf 'v4\nv5\nv8\nv9\nv11\nv12\n' > tmp_const_pref2.txt
for args in "--indep 1kb 2" "--indep-pairwise 1kb 0.5" "--indep-pairwise 1kb 0.5 --indep-order 1" "--indep-pairphase 1kb 0.5" "--indep-pairphase 1kb 0.5 --indep-order 1"; do
    $plink2 --pfile tmp_const $args --indep-preferred tmp_const_pref1.txt --out tmp_const2 > /dev/null
    test "$(tr '\n' ' ' < tmp_const2.prune.in)" = "v1 v2 v3 v4 v5 v6 v8 v11 v12 "
    $plink2 --pfile tmp_const $args --indep-preferred tmp_const_pref2.txt --out tmp_const3 > /dev/null
    test "$(tr '\n' ' ' < tmp_const3.prune.in)" = "v1 v2 v3 v4 v6 v8 v12 "
done

# --- --indep singular correlation matrix ---
# x3 = x1 + x2, while x4 and x5 are independent of everything else.  Only x3
# should be removed.
awk 'BEGIN {
    OFS = "\t"
    print "##fileformat=VCFv4.2"
    print "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">"
    line = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT"
    for (i = 0; i < 72; ++i) { line = line "\tS" i }
    print line
    for (v = 1; v <= 5; ++v) {
        line = "1\t" (1000 * v) "\tx" v "\tA\tC\t.\t.\t.\tGT"
        for (i = 0; i < 72; ++i) {
            x1 = i % 2
            x2 = int(i / 2) % 2
            if (v == 1) { dosage = x1 }
            if (v == 2) { dosage = x2 }
            if (v == 3) { dosage = x1 + x2 }
            if (v == 4) { dosage = int(i / 4) % 3 }
            if (v == 5) { dosage = int(i / 12) % 2 }
            line = line "\t" ((dosage == 0)? "0/0" : ((dosage == 1)? "0/1" : "1/1"))
        }
        print line
    }
}' > tmp_singular.vcf
$plink2 --vcf tmp_singular.vcf --make-pgen --out tmp_singular > /dev/null
$plink2 --pfile tmp_singular --indep 50 5 2 --out tmp_singular > /dev/null
test "$(tr '\n' ' ' < tmp_singular.prune.in)" = "x1 x2 x4 x5 "
echo x3 > tmp_singular_pref.txt
$plink2 --pfile tmp_singular --indep 50 5 2 --indep-preferred tmp_singular_pref.txt --out tmp_singular_pref > /dev/null
test "$(tr '\n' ' ' < tmp_singular_pref.prune.in)" = "x1 x3 x4 x5 "
# With missing genotypes, the correlation matrix can be indefinite.  Here,
# r(y,b) = 0.5, r(b,c) = -1, r(x,x_neg) = -1, and all other pairs, including
# (y,c), are uncorrelated.  c is redundant given b, even though the only linear
# dependency in the full matrix is between x and x_neg.
awk 'BEGIN {
    OFS = "\t"
    print "##fileformat=VCFv4.2"
    print "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">"
    line = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT"
    for (i = 0; i < 64; ++i) { line = line "\tS" i }
    print line
    split("b c x y x_neg", ids, " ")
    for (v = 1; v <= 5; ++v) {
        line = "1\t" (1000 * v) "\t" ids[v] "\tA\tC\t.\t.\t.\tGT"
        for (i = 0; i < 64; ++i) {
            b = i % 2
            x = int(i / 2) % 2
            h = int(i / 8) % 2
            if (v == 1) { a = b }
            if (v == 2) { a = h? "." : (1 - b) }
            if (v == 3) { a = x }
            if (v == 4) { a = h? b : (int(i / 4) % 2) }
            if (v == 5) { a = 1 - x }
            line = line "\t" a "/" a
        }
        print line
    }
}' > tmp_indef.vcf
$plink2 --vcf tmp_indef.vcf --make-pgen --out tmp_indef > /dev/null
$plink2 --pfile tmp_indef --indep 5 5 2 --out tmp_indef > /dev/null
test "$(tr '\n' ' ' < tmp_indef.prune.in)" = "b x y "
echo c > tmp_indef_pref.txt
$plink2 --pfile tmp_indef --indep 5 5 2 --indep-preferred tmp_indef_pref.txt --out tmp_indef_pref > /dev/null
test "$(tr '\n' ' ' < tmp_indef_pref.prune.in)" = "c x y "
# Here, each pair of variants is only observed together in its own block of 8
# samples, and only v0 is preferred.  v0's VIF is 2, and those of v1-v4 are 0,
# 1.5, 1.5, and -0.5.  Removing v2 or v3 is enough to get v0 under the
# threshold, while removing v1 would make the matrix singular.  chr2 is the same
# as chr1, except that v3 and v4 are swapped.
awk 'BEGIN {
    OFS = "\t"
    print "##fileformat=VCFv4.2"
    print "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">"
    line = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT"
    for (i = 0; i < 80; ++i) { line = line "\tS" i }
    print line
    # 4 * correlation, for pairs 01 02 03 04 12 13 14 23 24 34
    split("-2 2 0 2 -2 2 -4 -2 -2 2", r4, " ")
    split("0 1 2 3 4 0 1 2 4 3", order, " ")
    for (v = 1; v <= 10; ++v) {
        chr = (v <= 5)? 1 : 2
        line = chr "\t" v "\t" chr "v" order[v] "\tA\tC\t.\t.\t.\tGT"
        pair = 0
        for (j = 0; j < 4; ++j) {
            for (k = j + 1; k < 5; ++k) {
                ++pair
                for (t = 0; t < 8; ++t) {
                    a = t % 2
                    if ((order[v] == k) && (t < 4 - r4[pair])) { a = 1 - a }
                    if ((order[v] != j) && (order[v] != k)) { a = "." }
                    line = line "\t" a "/" a
                }
            }
        }
        print line
    }
}' > tmp_zerodiag.vcf
printf '1v0\n2v0\n' > tmp_zerodiag_pref.txt
$plink2 --vcf tmp_zerodiag.vcf --make-pgen --out tmp_zerodiag > /dev/null
$plink2 --pfile tmp_zerodiag --indep 5 5 1.6 --indep-preferred tmp_zerodiag_pref.txt --out tmp_zerodiag > /dev/null
for chr in 1 2; do
    # v2 and v3 are tied
    grep "^$chr" tmp_zerodiag.prune.out | grep -qx "${chr}v[23]"
    test "$(grep -c "^$chr" tmp_zerodiag.prune.out)" -eq 1
done

# --- --indep-pairphase ---
# v5swap has the same genotypes as v5 (genotype r^2 = 1), but opposite phase
# at every het, so haplotype r^2 is low: --indep-pairwise prunes one of the
# two, --indep-pairphase keeps both.
$plink2 --vcf tmp_swap.vcf --make-pgen --out tmp_swap > /dev/null
$plink2 --pfile tmp_swap --indep-pairwise 10 1 0.5 --out tmp_pw > /dev/null
$plink2 --pfile tmp_swap --indep-pairphase 10 1 0.5 --out tmp_pp > /dev/null
test "$(grep -cxE 'v5|v5swap' tmp_pw.prune.in)" -eq 1
test "$(grep -cxE 'v5|v5swap' tmp_pp.prune.in)" -eq 2
$plink2 --pfile tmp_swap --indep-pairphase 10kb 0.5 --out tmp_ppkb > /dev/null
test "$(grep -cxE 'v5|v5swap' tmp_ppkb.prune.in)" -eq 2
# It requires phased genotypes.
if $plink2 --bfile tmp_data --indep-pairphase 10 1 0.5 --out tmp_bad > /dev/null 2>&1; then
    exit 1
fi

# --- --indep with a large window ---
# This used to segfault on Linux, when OpenBLAS was multithreaded.
$plink2 --pfile tmp_data --indep 300 300 100 --out tmp_large > /dev/null
test "$(cat tmp_large.prune.in tmp_large.prune.out | wc -l)" -eq 300

# --- --indep... window size parsing ---
# Trailing garbage and fractional variant counts used to be ignored.
for cmd in pairwise pairphase; do
    for window in 0 0.5 10garbage 10kbx 2.5 2147483647.5 "10x kb"; do
        if $plink2 --pfile tmp_swap --indep-$cmd $window 1 0.5 --out tmp_bad > /dev/null 2>&1; then
            exit 1
        fi
        grep -q "window size '${window% kb}'" tmp_bad.log
    done
    $plink2 --pfile tmp_swap --indep-$cmd 2.5kb 0.5 --out tmp_frac > /dev/null
    $plink2 --pfile tmp_swap --indep-$cmd 2.5 kb 0.5 --out tmp_frac2 > /dev/null
    diff -q tmp_frac.prune.in tmp_frac2.prune.in
    # Oversized integers are clamped.
    $plink2 --pfile tmp_swap --indep-$cmd 2147483647 1 0.5 --out tmp_max > /dev/null
    $plink2 --pfile tmp_swap --indep-$cmd 2147483648 1 0.5 --out tmp_max2 > /dev/null
    diff -q tmp_max.prune.in tmp_max2.prune.in
done

# --- --ld-window-cm ---
# A 0-cM window includes variants with the same coordinate, on both sides.
# (It used to exclude the ones after the first variant.)
awk 'BEGIN {OFS = "\t"} /^##/ {print; next} /^#CHROM/ {print $1, $2, $3, $4, $5, "CM"; next} {print $1, $2, $3, $4, $5, int(n++ / 4)}' tmp_data.pvar > tmp_tie.pvar
cp tmp_data.pgen tmp_tie.pgen
cp tmp_data.psam tmp_tie.psam
for cm in 0 0.001 0.999; do
    $plink2 --pfile tmp_tie --r2-unphased --ld-window-cm $cm --ld-window-r2 0 --out tmp_tie > /dev/null
    # 75 groups of 4 variants
    test "$(tail -n +2 tmp_tie.vcor | wc -l)" -eq 450
    $plink2 --pfile tmp_tie --r2-unphased --ld-snp v6 --ld-window-cm $cm --ld-window-r2 0 --out tmp_tie1 > /dev/null
    test "$(tail -n +2 tmp_tie1.vcor | wc -l)" -eq 3
done

# --- --ld-score-founders / --ld-score-window-cm ---
# cM = bp / 10000, so 1 cM = 10 kb; every fifth sample is a nonfounder.
awk 'BEGIN {OFS = "\t"} /^##/ {print; next} /^#CHROM/ {print $1, $2, $3, $4, $5, "CM"; next} {print $1, $2, $3, $4, $5, $2 / 10000}' tmp_data.pvar > tmp_cm.pvar
awk 'BEGIN {OFS = "\t"} NR == 1 {print "#IID", "PAT", "MAT", "SEX"; next} {i = NR - 2; if (i % 5 == 4) {print $1, "S" (i - 4), "S" (i - 3), "NA"} else {print $1, "0", "0", "NA"}}' tmp_data.psam > tmp_cm.psam
cp tmp_data.pgen tmp_cm.pgen
# $1: output prefix; remaining args: flags.  Prints the scores' hash.
ldscore_hash() {
    local out=$1
    shift
    $plink2 --pfile tmp_cm --ld-score cols=chrom,pos,nobsi,l2 "$@" --out $out > /dev/null
    tail -n +2 $out.ldscore | cksum
}
# Nonfounders must be handled explicitly.
if $plink2 --pfile tmp_cm --ld-score --ld-score-window-kb 20 --out tmp_bad > /dev/null 2>&1; then
    exit 1
fi
founders_kb20=$(ldscore_hash tmp_f20 --ld-score-founders --ld-score-window-kb 20)
test "$(ldscore_hash tmp_kf20 --keep-founders --ld-score-window-kb 20)" = "$founders_kb20"
test "$(ldscore_hash tmp_nf20 --nonfounders --ld-score-window-kb 20)" != "$founders_kb20"
# cM windows match the equivalent kb windows.
test "$(ldscore_hash tmp_cm2 --ld-score-founders --ld-score-window-cm 2)" = "$founders_kb20"
founders_kb10=$(ldscore_hash tmp_f10 --ld-score-founders --ld-score-window-kb 10)
test "$(ldscore_hash tmp_cm1 --ld-score-founders --ld-score-window-cm 1)" = "$founders_kb10"
# The default window is 1 cM, including variants exactly 1 cM away.
test "$(ldscore_hash tmp_def --ld-score-founders)" = "$founders_kb10"
test "$(awk 'NR == 12 {print $4}' tmp_def.ldscore)" -eq 21
# With several limits, the narrowest applies.
test "$(ldscore_hash tmp_kb20cm1 --ld-score-founders --ld-score-window-kb 20 --ld-score-window-cm 1)" = "$founders_kb10"
test "$(ldscore_hash tmp_kb5cm1 --ld-score-founders --ld-score-window-kb 5 --ld-score-window-cm 1)" = "$(ldscore_hash tmp_kb5 --ld-score-founders --ld-score-window-kb 5)"
test "$(ldscore_hash tmp_w7cm1 --ld-score-founders --ld-score-window 7 --ld-score-window-cm 1)" = "$(ldscore_hash tmp_w7 --ld-score-founders --ld-score-window 7)"
# Without cM coordinates, the default window is an error.
if $plink2 --pfile tmp_data --ld-score --out tmp_bad > /dev/null 2>&1; then
    exit 1
fi
if $plink2 --pfile tmp_cm --ld-score --ld-score-founders --ld-score-window-cm -1 --out tmp_bad > /dev/null 2>&1; then
    exit 1
fi

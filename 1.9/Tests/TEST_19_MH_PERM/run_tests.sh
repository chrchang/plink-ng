#!/bin/bash

# --mh/--bd perm and mperm=.  Labels are shuffled within clusters, so EMP1 is
# checked against the exact within-cluster permutation distribution on
# autosomal data without missing calls (check_emp1.awk), and against an
# independent Monte Carlo reference on data with missing calls, chrX/chrY/chrM
# variants and heterozygous haploid calls (mc_emp1.awk).  The observed
# statistics in --mperm-save-all row 0 must match the main .cmh report, the
# same shuffle must be applied to every variant, EMP2 must match the dumps,
# and results must not depend on the thread count, the adaptive batch size,
# or the number of max(T) passes.
#
# Usage: ./run_tests.sh {plink 1.9 dir}
# plink (1.9) is taken from {plink 1.9 dir}, or from the system PATH if that
# is empty or omitted.

set -uo pipefail

plink19="${1:+$1/}plink"
plink() {
    command "$plink19" "$@"
}

failed=0
check() {
    if [[ "$2" -eq 0 ]]; then
        echo "ok: $1"
    else
        echo "FAILED: $1"
        failed=1
    fi
}

# 40 small matched sets (2-6 members) plus clusters of 70 and 130.  In each
# dataset, v3 and v4 are identical, v5 is v3 with the alleles swapped, and v6
# carries a planted effect.
awk -v n_small=40 -v n_auto=12 -v n_x=0 -v n_y=0 -v n_mt=0 -v miss=0 -v het_hap=0 -v seed=3 -v prefix=tmp_clean -f make_data.awk
awk -v n_small=40 -v n_auto=8 -v n_x=4 -v n_y=2 -v n_mt=2 -v miss=0.06 -v het_hap=0.03 -v seed=5 -v prefix=tmp_messy -f make_data.awk
for d in clean messy; do
    plink --file tmp_$d --make-bed --out tmp_$d > /dev/null 2>&1
    plink --bfile tmp_$d --recode A --out tmp_$d > /dev/null 2>&1
done
wc="--within tmp_clean.clst"
wm="--within tmp_messy.clst"

n=50000
plink --bfile tmp_clean $wc --mh mperm=$n --seed 1 --out tmp_exact > /dev/null
awk -v n=$n -v z=4 -f check_emp1.awk tmp_clean.clst tmp_clean.raw tmp_exact.cmh.mperm
check "--mh mperm EMP1 matches the exact within-cluster permutation p-value" $?

n=20000
plink --bfile tmp_messy $wm --mh mperm=$n --seed 1 --out tmp_mc > /dev/null 2>&1
awk -v n=$n -v mc=2000 -v z=4 -v seed=11 -f mc_emp1.awk tmp_messy.clst tmp_messy.bim tmp_messy.raw tmp_mc.cmh.mperm
check "--mh mperm EMP1 matches a Monte Carlo reference (missing calls, chrX/Y/M)" $?

# --mperm-save-all row 0 holds the observed statistics (more precise than the
# 4 significant digits in .cmh).
stat_ok=0
for d in clean messy; do
    w="--within tmp_$d.clst"
    plink --bfile tmp_$d $w --mh mperm=1000 --mperm-save-all --seed 2 --out tmp_dall_$d > /dev/null 2>&1 || stat_ok=1
    awk 'NR == FNR { if (FNR == 1) for (i = 2; i <= NF; ++i) o[i - 1] = $i; next } FNR > 1 { s = o[FNR - 1]; c = $7; if (c == "NA") { if (s != "NA") bad = 1 } else if ((s == "NA") || ((s - c) ^ 2 > (6e-4 * c + 1e-6) ^ 2)) { print "mismatch", $2, c, s; bad = 1 } } END { exit bad || (FNR != 1 + ((FILENAME ~ /clean/)? 12 : 16)) }' tmp_dall_$d.mperm.dump.all tmp_dall_$d.cmh || stat_ok=1
done
check "--mh mperm observed statistics match the .cmh report" $stat_ok

# The same shuffle is applied to every variant: identical and allele-swapped
# variants have identical permutation statistics.
awk '{ if (($4 != $5) || ($4 != $6)) bad = 1 } END { exit bad || (NR != 1001) }' tmp_dall_messy.mperm.dump.all
check "--mh mperm shuffles are shared across variants" $?

# EMP2 is recomputable from the --mperm-save-all rows.
awk 'NR == FNR { if ($1 == 0) { for (i = 2; i <= NF; ++i) o[i - 1] = $i } else { m = -1; for (i = 2; i <= NF; ++i) if (($i != "NA") && ($i + 0 > m)) m = $i + 0; mx[++np] = m } next } FNR > 1 { j = FNR - 1; if (o[j] == "NA") { if ($4 != "NA") bad = 1; next } c = 0; for (p = 1; p <= np; ++p) if (mx[p] >= o[j] - 1e-6 * (1 + o[j])) ++c; e = (c + 1) / (np + 1); if (($4 - e) ^ 2 > (1e-3 * e) ^ 2) { print "EMP2 mismatch", $2, $4, e; bad = 1 } } END { exit bad }' tmp_dall_messy.mperm.dump.all tmp_dall_messy.cmh.mperm
check "--mh mperm EMP2 matches --mperm-save-all" $?

# Thread count and the number of max(T) passes (--memory 7 forces several)
# must not change the results; neither may the thread count or batch size in
# adaptive mode.
plink --bfile tmp_messy $wm --mh mperm=200000 --mperm-save --seed 4 --threads 1 --out tmp_t1 > /dev/null 2>&1
plink --bfile tmp_messy $wm --mh mperm=200000 --mperm-save --seed 4 --threads 4 --out tmp_t4 > /dev/null 2>&1
plink --bfile tmp_messy $wm --mh mperm=200000 --mperm-save --seed 4 --threads 3 --memory 7 --debug --out tmp_lowmem > /dev/null 2>&1
cmp -s tmp_t1.cmh.mperm tmp_t4.cmh.mperm && cmp -s tmp_t1.cmh.mperm tmp_lowmem.cmh.mperm && \
    cmp -s tmp_t1.mperm.dump.best tmp_t4.mperm.dump.best && cmp -s tmp_t1.mperm.dump.best tmp_lowmem.mperm.dump.best
check "--mh mperm results don't depend on thread count or batching" $?
plink --bfile tmp_messy $wm --mh perm --seed 4 --threads 1 --out tmp_a1 > /dev/null 2>&1
plink --bfile tmp_messy $wm --mh perm --seed 4 --threads 4 --perm-batch-size 37 --out tmp_a4 > /dev/null 2>&1
cmp -s tmp_a1.cmh.perm tmp_a4.cmh.perm
check "--mh perm results don't depend on thread count or batch size" $?

# Adaptive and max(T) runs consume the same shuffles, so a variant which
# stopped after k adaptive permutations has the EMP1 of mperm=k.  The planted
# signal must run to the maximum.
ad_ok=0
awk 'NR > 1 && $2 == "v6" { exit ($4 != 1000000) }' tmp_a1.cmh.perm || ad_ok=1
for v in v3 v9 v13 v15; do
    np=$(awk -v v=$v '$2 == v { print $4 }' tmp_a1.cmh.perm)
    plink --bfile tmp_messy $wm --mh mperm=$np --seed 4 --out tmp_ad_$v > /dev/null 2>&1 || ad_ok=1
    awk -v v=$v 'NR == FNR { if ($2 == v) e = $3; next } $2 == v { exit ($3 != e) }' tmp_a1.cmh.perm tmp_ad_$v.cmh.mperm || ad_ok=1
done
check "--mh perm EMP1 matches mperm= with the same permutation count" $ad_ok

# perm-count reports EMP1 * (N + 1) - 1 and EMP2 * (N + 1) - 1; --pfilter
# filters on EMP1.
plink --bfile tmp_messy $wm --mh mperm=1000 perm-count --seed 2 --out tmp_cnt > /dev/null 2>&1
plink --bfile tmp_messy $wm --mh mperm=1000 --pfilter 0.3 --seed 2 --out tmp_pf > /dev/null 2>&1
awk 'NR == FNR { if (FNR > 1) { e1[$2] = $3; e2[$2] = $4 } next } FNR > 1 { d1 = ($3 + 1) / 1001 - e1[$2]; d2 = ($4 + 1) / 1001 - e2[$2]; if ((d1 * d1 > 1e-6 * e1[$2] * e1[$2]) || (d2 * d2 > 1e-6 * e2[$2] * e2[$2])) bad = 1 } END { exit bad }' tmp_dall_messy.cmh.mperm tmp_cnt.cmh.mperm && \
    cmp -s <(awk 'NR == 1 || $3 <= 0.3' tmp_dall_messy.cmh.mperm) tmp_pf.cmh.mperm
check "--mh mperm perm-count and --pfilter" $?

# --bd permutes the CMH statistic, exactly as --mh does; 'perm-bd' is
# retired.  --adjust still writes its report; the deprecated --perm/--mperm
# flags still apply.
plink --bfile tmp_messy $wm --bd mperm=1000 --seed 2 --out tmp_bd > /dev/null 2>&1
plink --bfile tmp_messy $wm --bd perm-bd --out tmp_pbd > /dev/null 2>&1
pbd=$?
plink --bfile tmp_messy $wm --mh perm --adjust --seed 2 --out tmp_adj > /dev/null 2>&1
plink --bfile tmp_messy $wm --mh --mperm 1000 --seed 2 --out tmp_dep > /dev/null 2>&1
cmp -s tmp_bd.cmh.mperm tmp_dall_messy.cmh.mperm && [[ $pbd -ne 0 ]] && grep -q "'perm-bd' has been retired" tmp_pbd.log && \
    [[ -s tmp_adj.cmh.adjusted ]] && [[ -s tmp_adj.cmh.perm ]] && cmp -s tmp_dep.cmh.mperm tmp_dall_messy.cmh.mperm
check "--bd mperm, retired perm-bd, --adjust, deprecated --mperm" $?

# Variants whose observed statistic is undefined must still take part in
# max(T) when some relabeling makes them informative.  Cluster c1 holds 25
# disjoint genotyped pairs (A/A, C/C) and one case, who is genotyped only at
# v1: wherever a replicate puts the case on a genotyped sample, that pair's
# statistic is 3, so every replicate's maximum is 3 and v1's EMP2 is 1.
# (Skipping the undefined variants gave EMP2 = 0.042.)
awk 'BEGIN { for (j = 1; j <= 25; j++) print 1, "v" j, 0, j }' > tmp_sparse.map
awk 'BEGIN { for (i = 1; i <= 52; i++) {
    printf "%d %d 0 0 1 %d", i, i, 1 + ((i == 1) || (i == 51))
    for (j = 1; j <= 25; j++) printf " %s", (i == 2 * j - 1)? "A A" : (((i == 2 * j) || (i > 50))? "C C" : "0 0")
    print ""
} }' > tmp_sparse.ped
awk '{ print $1, $2, ($1 > 50)? "c2" : "c1" }' tmp_sparse.ped > tmp_sparse.clst
sp_ok=0
for flag in mh bd; do
    plink --file tmp_sparse --within tmp_sparse.clst --$flag mperm=2000 --mperm-save --seed 3 --out tmp_sparse_$flag > /dev/null || sp_ok=1
    awk 'NR == 2 { exit !(($2 == "v1") && ($4 == 1)) }' tmp_sparse_$flag.cmh.mperm || sp_ok=1
    awk '$2 != 3 { bad++ } END { exit (bad || (NR != 2001)) }' tmp_sparse_$flag.mperm.dump.best || sp_ok=1
done
check "--mh/--bd max(T) includes variants with an undefined observed statistic" $sp_ok

exit $failed

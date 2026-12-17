#!/bin/bash

# --tdt mperm= (basic TDT, parentdt1, parentdt2, exact) and --dfam
# perm/mperm=.  EMP1 is checked against the exact permutation distribution
# (check_emp1.awk, check_dfam_emp1.awk), the statistic column against the
# main report (for --tdt, including chrX data with heterozygous haploid calls
# and Mendel errors), and EMP2 against the --mperm-save/--mperm-save-all
# dumps.  Results must not depend on the thread count or on the number of
# permutation passes.
#
# Usage: ./run_tests.sh {plink 1.9 dir}
# plink (1.9) is taken from {plink 1.9 dir}, or from the system PATH if that
# is empty or omitted.

set -uo pipefail

# plink 1.9 from {plink 1.9 dir}, or from the PATH if that is empty or omitted.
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

# 150 nuclear families over 30 variants, with planted transmission
# distortion at variants 5, 15 and 25; about 60% of parent pairs are
# discordant.
awk -v n_fam=150 -v n_var=30 -v seed=7 -f make_families.awk > tmp_fam.ped
awk 'BEGIN { for (j = 1; j <= 30; ++j) print 1, "v" j, 0, 1000 * j }' > tmp_fam.map
plink --file tmp_fam --make-bed --out tmp_fam > /dev/null
plink --bfile tmp_fam --recode A --out tmp_fam > /dev/null

n=20000
plink --bfile tmp_fam --tdt mperm=$n --seed 1 --out tmp_basic > /dev/null
plink --bfile tmp_fam --tdt mperm=$n parentdt1 --seed 1 --out tmp_par > /dev/null
plink --bfile tmp_fam --tdt mperm=$n parentdt2 --seed 1 --out tmp_com > /dev/null
plink --bfile tmp_fam --tdt exact mperm=$n --seed 1 --out tmp_exact > /dev/null

awk -v mode=basic -v n=$n -v z=4 -f check_emp1.awk tmp_fam.raw tmp_basic.tdt.mperm
check "--tdt mperm EMP1 matches the exact permutation p-value" $?
awk -v mode=par -v n=$n -v z=4 -f check_emp1.awk tmp_fam.raw tmp_par.tdt.mperm
check "--tdt mperm parentdt1 EMP1 matches the exact permutation p-value" $?
awk -v mode=com -v n=$n -v z=4 -f check_emp1.awk tmp_fam.raw tmp_com.tdt.mperm
check "--tdt mperm parentdt2 EMP1 matches the exact permutation p-value" $?

# The planted signals must survive the max(T) correction, and EMP2 >= EMP1.
awk 'BEGIN { min2 = 1 } NR > 1 { if ($5 < $4) bad = 1; if ($5 < min2) { min2 = $5; best = $2 } } END { exit bad || (best != "v15") || (min2 > 0.1) }' tmp_basic.tdt.mperm
check "--tdt mperm EMP2 >= EMP1, and the strongest signal survives max(T)" $?

# Within a variant, the exact p-value is a monotone function of the
# chi-square statistic, so EMP1 is identical given the same seed; P must
# match the main report.
cmp -s <(awk '{ print $1, $2, $4 }' tmp_basic.tdt.mperm) <(awk '{ print $1, $2, $4 }' tmp_exact.tdt.mperm) && \
    awk 'NR == FNR { if (FNR > 1) p[$2] = $9; next } FNR > 1 && ($3 != p[$2]) { bad = 1 } END { exit bad }' tmp_exact.tdt tmp_exact.tdt.mperm
check "--tdt exact mperm: same EMP1 as chi-square, P matches .tdt" $?

# chrX data with heterozygous haploid calls and Mendel errors: the statistic
# column must match the main report.
awk -v n_trio=67 -v n_var=200 -v seed=19 -f ../TEST_19_TDT_EPI_CLUSTER/make_trios.awk > tmp_trio.ped
awk 'BEGIN { for (j = 1; j <= 200; ++j) print (j > 100)? 23 : 1, "v" j, 0, 1000 * j }' > tmp_trio.map
plink --file tmp_trio --make-bed --out tmp_trio > /dev/null 2>&1
plink --bfile tmp_trio --tdt mperm=1000 --seed 2 --out tmp_trio > /dev/null 2>&1
awk 'NR == FNR { if (FNR > 1) c[$2] = $9; next } FNR > 1 { ++n; if ($1 == 23) ++nx; if ($3 != c[$2]) bad = 1 } END { exit bad || (n != 200) || (nx != 100) }' tmp_trio.tdt tmp_trio.tdt.mperm
check "--tdt mperm statistic matches .tdt on chrX/Mendel-error data" $?

# parentdt1/parentdt2 permutation excludes chrX (swapping a father's and a
# mother's labels isn't valid there); the basic TDT permutation keeps it.
awk 'BEGIN { for (j = 1; j <= 30; ++j) print (j > 15)? 23 : 1, "v" j, 0, 1000 * j }' > tmp_fx.map
cp tmp_fam.ped tmp_fx.ped
plink --file tmp_fx --make-bed --out tmp_fx > /dev/null 2>&1
x_ok=0
for m in parentdt1 parentdt2 basic; do
    mods=$m
    [[ $m == basic ]] && mods=
    plink --bfile tmp_fx --tdt mperm=200 $mods --seed 1 --out tmp_fx_$m > /dev/null 2>&1 || x_ok=1
done
awk '$1 == 23 { bad = 1 } END { exit bad || (NR != 16) }' tmp_fx_parentdt1.tdt.mperm || x_ok=1
awk '$1 == 23 { bad = 1 } END { exit bad || (NR != 16) }' tmp_fx_parentdt2.tdt.mperm || x_ok=1
awk '$1 == 23 { ++nx } END { exit (nx != 15) || (NR != 31) }' tmp_fx_basic.tdt.mperm || x_ok=1
grep -q "Excluding 15 chrX variants" tmp_fx_parentdt1.log || x_ok=1
check "--tdt parentdt1/parentdt2 mperm exclude chrX; basic mperm keeps it" $x_ok

# Thread count and permutation batching (--memory 12 forces several passes)
# must not change the results.
plink --bfile tmp_fam --tdt mperm=$n parentdt2 --seed 1 --threads 1 --out tmp_com_t1 > /dev/null
plink --bfile tmp_fam --tdt mperm=$n parentdt2 --seed 1 --threads 3 --out tmp_com_t3 > /dev/null
plink --bfile tmp_fam --tdt mperm=400000 --seed 4 --threads 1 --out tmp_big > /dev/null
plink --bfile tmp_fam --tdt mperm=400000 --seed 4 --threads 1 --memory 12 --debug --out tmp_big_lowmem > /dev/null
cmp -s tmp_com.tdt.mperm tmp_com_t1.tdt.mperm && cmp -s tmp_com.tdt.mperm tmp_com_t3.tdt.mperm && \
    cmp -s tmp_big.tdt.mperm tmp_big_lowmem.tdt.mperm
check "--tdt mperm results don't depend on thread count or batching" $?

# --mperm-save-all row 0 holds the observed statistics; each permutation's
# --mperm-save value is the maximum of its --mperm-save-all row; and EMP2 is
# recomputable from the --mperm-save values.  (Exact mode: minimum p.)
for x in com exact; do
    if [[ $x == com ]]; then mods="parentdt2"; else mods="exact"; fi
    plink --bfile tmp_fam --tdt mperm=500 $mods --seed 3 --mperm-save-all --out tmp_dall_$x > /dev/null
    plink --bfile tmp_fam --tdt mperm=500 $mods --seed 3 --mperm-save --out tmp_dbest_$x > /dev/null
done
dump_ok=0
for x in com exact; do
    sign=1
    [[ $x == exact ]] && sign=-1
    cmp -s tmp_dall_$x.tdt.mperm tmp_dbest_$x.tdt.mperm || dump_ok=1
    awk -v sign=$sign 'NR == FNR { if (NF != 31) bad = 1; m = sign * $2; for (i = 3; i <= NF; ++i) if (sign * $i > m) m = sign * $i; best[$1] = sign * m; ++rows; next } { d = $2 - best[$1]; if (d * d > 1e-10 * ($2 * $2 + 1e-20)) bad = 1 } END { exit bad || (rows != 501) }' tmp_dall_$x.mperm.dump.all tmp_dbest_$x.mperm.dump.best || dump_ok=1
    awk 'NR == FNR { if (FNR > 1) obs[FNR - 1] = $3; next } FNR == 1 { for (i = 2; i <= NF; ++i) { d = $i - obs[i - 1]; if (d * d > 1e-6 * ($i * $i + 1e-12)) bad = 1 } } END { exit bad }' tmp_dbest_$x.tdt.mperm tmp_dall_$x.mperm.dump.all || dump_ok=1
    # (observed statistics from dump row 0, which has more precision than the
    # .tdt.mperm column; exact ties are common)
    awk -v sign=$sign 'FILENAME ~ /best$/ { if (FNR > 1) best[++n] = $2; next } FILENAME ~ /all$/ { if (FNR == 1) for (i = 2; i <= NF; ++i) obs[i - 1] = $i; next } FNR > 1 { o = obs[FNR - 1]; c = 0; for (i = 1; i <= n; ++i) if (sign * best[i] >= sign * o * (1 - sign * 1e-7)) ++c; e = (c + 1) / (n + 1); d = $5 - e; if (d * d > 1e-6 * (e * e)) { print "EMP2 mismatch", $0, e; bad = 1 } } END { exit bad }' tmp_dbest_$x.mperm.dump.best tmp_dall_$x.mperm.dump.all tmp_dbest_$x.tdt.mperm || dump_ok=1
done
check "--tdt mperm dump files are consistent with each other and with EMP2" $dump_ok

# perm-count reports (EMP1 * (N + 1) - 1) and EMP2 * (N + 1) - 1; --pfilter
# filters on EMP1.
plink --bfile tmp_fam --tdt mperm=$n perm-count --seed 1 --out tmp_cnt > /dev/null
plink --bfile tmp_fam --tdt mperm=$n --pfilter 0.05 --seed 1 --out tmp_pf > /dev/null
awk -v n=$n 'NR == FNR { if (FNR > 1) { e1[$2] = $4; e2[$2] = $5 }; next } FNR > 1 { d1 = ($4 + 1) / (n + 1) - e1[$2]; d2 = ($5 + 1) / (n + 1) - e2[$2]; if (d1 * d1 > 1e-6 * e1[$2] * e1[$2] || d2 * d2 > 1e-6 * e2[$2] * e2[$2]) bad = 1 } END { exit bad }' tmp_basic.tdt.mperm tmp_cnt.tdt.mperm && \
    cmp -s <(awk 'NR == 1 || $4 <= 0.05' tmp_basic.tdt.mperm) tmp_pf.tdt.mperm
check "--tdt mperm perm-count and --pfilter" $?

# --adjust still writes its report alongside the permutation test.
plink --bfile tmp_fam --tdt mperm=100 --adjust --seed 1 --out tmp_adj > /dev/null && \
    test -s tmp_adj.tdt.adjusted && test -s tmp_adj.tdt.mperm
check "--tdt mperm --adjust" $?

# Parent-of-origin analysis is asymptotic-only: permutation requests and the
# permutation-only 'pat'/'mat' modifiers are rejected, while the plain test
# still runs.
poo_ok=0
for args in "--tdt poo mperm=100" "--tdt poo perm" "--tdt poo set-test" "--tdt poo pat" "--tdt --pat --poo"; do
  plink --bfile tmp_fam $args --out tmp_poo > tmp_poo.out 2>&1 && poo_ok=1
  grep -q "permutation tests" tmp_poo.out || poo_ok=1
done
plink --bfile tmp_fam --tdt poo --out tmp_poo > /dev/null && \
    awk 'NR > 1 && $NF != "NA" { n++ } END { exit !n }' tmp_poo.tdt.poo || poo_ok=1
check "--tdt poo is asymptotic-only" $poo_ok

# --dfam: 120 nuclear families (some with only affected children), 40
# parentless sibships and 30 unrelated samples.  Only parents have missing
# calls in tmp_df, so the exact check applies; tmp_dm has missing calls for
# everyone.
awk -v n_fam=120 -v n_sib=40 -v n_unrel=30 -v n_var=20 -v miss_par=0.15 -v miss_other=0 -v seed=5 -v struct_out=tmp_df.struct -f make_dfam.awk > tmp_df.ped
awk -v n_fam=120 -v n_sib=40 -v n_unrel=30 -v n_var=20 -v miss_par=0.15 -v miss_other=0.05 -v seed=9 -v struct_out=tmp_dm.struct -f make_dfam.awk > tmp_dm.ped
awk 'BEGIN { for (j = 1; j <= 20; ++j) print 1, "v" j, 0, 1000 * j }' > tmp_df.map
cp tmp_df.map tmp_dm.map
for x in df dm; do
    plink --file tmp_$x --make-bed --out tmp_$x > /dev/null
done
plink --bfile tmp_df --recode A --out tmp_df > /dev/null

plink --bfile tmp_df --dfam mperm=$n --seed 1 --out tmp_dfam > /dev/null
plink --bfile tmp_df --dfam mperm=$n no-unrelateds --seed 1 --out tmp_dfam_nu > /dev/null
awk -v n=$n -v z=4 -f check_dfam_emp1.awk tmp_df.struct tmp_df.raw tmp_dfam.dfam.mperm && \
    awk -v n=$n -v z=4 -v no_unrel=1 -f check_dfam_emp1.awk tmp_df.struct tmp_df.raw tmp_dfam_nu.dfam.mperm
check "--dfam mperm EMP1 matches the exact permutation p-value" $?

# With missing calls everywhere: --mperm-save-all row 0 (the observed
# statistics, as recomputed by the permutation code) must match .dfam, and
# EMP2 must be recomputable from --mperm-save.
plink --bfile tmp_dm --dfam mperm=500 --seed 2 --mperm-save-all --out tmp_dm_all > /dev/null
plink --bfile tmp_dm --dfam mperm=500 --seed 2 --mperm-save --out tmp_dm_best > /dev/null
cmp -s tmp_dm_all.dfam.mperm tmp_dm_best.dfam.mperm && \
    awk 'NR == FNR { if (FNR > 1) c[FNR - 1] = $7; next } FNR == 1 { for (i = 2; i <= NF; ++i) { o = c[i - 1]; if ((o == "NA")? ($i != "NA") : (($i - o) ^ 2 > 1e-6 * (o * o + 1e-8))) bad = 1 } } END { exit bad }' tmp_dm_all.dfam tmp_dm_all.mperm.dump.all && \
    awk 'FILENAME ~ /best$/ { if (FNR > 1) best[++n] = $2; next } FILENAME ~ /all$/ { if (FNR == 1) for (i = 2; i <= NF; ++i) obs[i - 1] = $i; next } FNR > 1 && ($3 != "NA") { o = obs[FNR - 1]; c = 0; for (i = 1; i <= n; ++i) if (best[i] >= o * (1 - 1e-7)) ++c; e = (c + 1) / (n + 1); d = $5 - e; if (d * d > 1e-6 * (e * e)) bad = 1 } END { exit bad }' tmp_dm_best.mperm.dump.best tmp_dm_all.mperm.dump.all tmp_dm_best.dfam.mperm
check "--dfam mperm statistic matches .dfam, and EMP2 matches the dumps" $?

# Thread count and batching must not matter, for max(T) (--memory 10 forces
# two passes) or adaptive permutation (--perm-batch-size).
plink --bfile tmp_dm --dfam mperm=20000 --seed 3 --out tmp_dm_m > /dev/null
plink --bfile tmp_dm --dfam mperm=20000 --seed 3 --threads 1 --memory 10 --debug --out tmp_dm_m1 > /dev/null
plink --bfile tmp_dm --dfam perm --seed 3 --out tmp_dm_a > /dev/null
plink --bfile tmp_dm --dfam perm --seed 3 --threads 1 --perm-batch-size 64 --out tmp_dm_a1 > /dev/null
cmp -s tmp_dm_m.dfam.mperm tmp_dm_m1.dfam.mperm && cmp -s tmp_dm_a.dfam.perm tmp_dm_a1.dfam.perm
check "--dfam perm/mperm results don't depend on thread count or batching" $?

# Adaptive permutation stops early on null variants, runs to the maximum on
# the planted signal (variant 3), and agrees with max(T) EMP1 when it runs
# long enough.
awk 'NR == FNR { if (FNR > 1) m[$2] = $4; next } FNR > 1 { if ($2 == "v3") { if ($5 != 1000000) bad = 1 } else { if ($5 >= 1000000) bad = 1; if ($5 >= 5000) { d = $4 - m[$2]; if (d * d > 16 * ($4 * (1 - $4) + 1e-4) / $5) bad = 1 } } } END { exit bad }' tmp_dm_m.dfam.mperm tmp_dm_a.dfam.perm
check "--dfam perm adaptive stopping" $?

plink --bfile tmp_df --dfam mperm=100 --adjust --seed 1 --out tmp_dfam_adj > /dev/null && \
    test -s tmp_dfam_adj.dfam.adjusted && test -s tmp_dfam_adj.dfam.mperm
check "--dfam mperm --adjust" $?

# Gene-dropping is only implemented for --assoc, --linear, and --logistic
# (see TEST_19_GENEDROP); the other entry points must error out rather than
# silently run a label-swapping permutation test.
gd_ok=0
for mods in "--model genedrop" "--assoc --genedrop"; do
    plink --bfile tmp_fam $mods --out tmp_gd > tmp_gd.out 2>&1 && gd_ok=1
    grep -q "Gene-dropping permutation" tmp_gd.out || gd_ok=1
done
check "genedrop outside --assoc/--linear/--logistic is rejected" $gd_ok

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
plink --file tmp_sparse --within tmp_sparse.clst --dfam mperm=2000 --mperm-save --seed 3 --out tmp_sparse > /dev/null
r=$?
awk 'NR == 2 { exit !(($2 == "v1") && ($5 == 1)) }' tmp_sparse.dfam.mperm || r=1
awk '$2 != 3 { bad++ } END { exit (bad || (NR != 2001)) }' tmp_sparse.mperm.dump.best || r=1
check "--dfam max(T) includes variants with an undefined observed statistic" $r

# parentdt1/parentdt2 swap the case and control parents' labels.  An affected
# father with two unaffected partners belongs to two such families, so their
# swaps must be linked: with one variant (father A/A, mothers C/C), every
# replicate then has the observed statistic, while independent swaps
# cancelled out in half of them.
printf 'F D 0 0 1 2 A A\nF M1 0 0 2 1 C C\nF M2 0 0 2 1 C C\nF K1 D M1 2 2 A C\nF K2 D M2 2 2 A C\n' > tmp_half.ped
echo "1 v1 0 10" > tmp_half.map
r=0
for mode in parentdt1 parentdt2; do
    plink --file tmp_half --tdt mperm=2000 $mode --mperm-save-all --seed 3 --out tmp_half_$mode > /dev/null || r=1
    awk 'NR == 1 { obs = $2 } $2 != obs { bad++ } END { exit (bad || (NR != 2001)) }' tmp_half_$mode.mperm.dump.all || r=1
done
check "--tdt parentdt1/parentdt2 swap a shared parent's label consistently" $r

exit $failed

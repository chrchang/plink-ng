#!/bin/bash

# --assoc genedrop (gene-dropping permutation test).  EMP1 is checked
# against the exact gene-dropping distribution (exact_emp1.py) for
# case/control and QT phenotypes, in both adaptive and max(T) mode, on data
# with missing calls, Mendel errors, heterozygous haploid calls, a duo, a
# child with unknown sex, and missing phenotypes.  Adaptive EMP1 is also
# checked on multigenerational pedigrees (exact_emp1_ped.py), with hidden
# genotypes of ungenotyped parents, Mendel errors (including ones only
# visible through a hidden parent), and pedigree loops.  Results must not
# depend on the thread count or on the number of permutation passes, and
# EMP2 must agree with the --mperm-save dumps.  make_review_cases.py adds
# regression cases whose expectations are derived by hand: fixed children
# of randomized parents, max(T) with an undefined observed statistic, ties
# at huge QT statistics, constant QT phenotypes, and underflowed Fisher
# p-values.
#
# --linear/--logistic genedrop share the engine: without covariates (and
# with --xchr-model 2 and no chrX sex covariate), --linear's |t| ranks
# replicates exactly as --assoc's QT statistic does, so its reports must
# match --assoc's exactly.  exact_emp1_glm.py checks --linear and
# --logistic EMP1, with and without a covariate, against the exact
# gene-dropping distribution of the regression statistic.
#
# Usage: ./run_tests.sh {plink 1.9 dir}
# plink (1.9) is taken from {plink 1.9 dir}, or from the system PATH if that
# is empty or omitted.

set -uo pipefail

plink19="${1:+$1/}plink"
# --allow-no-sex keeps the unknown-sex child's phenotype, so it's a child
# whose chrX transmission must be held fixed.
plink() {
    command "$plink19" --allow-no-sex "$@"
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

# check_emp2 {.mperm.dump.all} {.mperm.dump.best} {.mperm} {perm ct}
# EMP2 = (1 + # of replicates whose best statistic is >= the observed one) /
# (1 + # of replicates with a defined best statistic); replicates whose
# statistics are all undefined (an all-NA dump row) don't count.
check_emp2() {
    awk -v N="$4" -v MINCT="${5:-20}" 'FILENAME == ARGV[1] {
  if (!$1) {
    ob = -1;
    for (i = 2; i <= NF; i++) { obs[i] = $i; if (($i != "NA") && ($i > ob)) ob = $i }
    obest = (ob < 0)? "NA" : ob; nf = NF; next
  }
  b = -1; for (i = 2; i <= NF; i++) if (($i != "NA") && ($i > b)) b = $i;
  rows++;
  if (b < 0) { rbest[$1] = "NA"; next }
  rbest[$1] = b; m++; next
}
FILENAME == ARGV[2] {
  if (!$1) {
    # observed maximum
    if (($2 == "NA") || (obest == "NA")) { if ($2 != obest) { print "observed best mismatch"; bad++ } next }
    if (($2 - obest > 1e-5 * ($2 + 1)) || (obest - $2 > 1e-5 * ($2 + 1))) { print "observed best mismatch"; bad++ }
    next
  }
  if (($2 == "NA") || (rbest[$1] == "NA")) { if ($2 != rbest[$1]) { print "best mismatch: " $1; bad++ } next }
  if (($2 - rbest[$1] > 1e-5 * ($2 + 1)) || (rbest[$1] - $2 > 1e-5 * ($2 + 1))) { print "best mismatch: " $1; bad++ }
  next
}
FNR == 1 { next }
{
  col = FNR;
  if ($3 == "NA") { if (obs[col] != "NA") bad++; next }
  # one reference distribution for every variant: the replicates with a
  # defined maximum
  c = obs[col]; k = 0;
  for (r = 1; r <= rows; r++) if ((rbest[r] != "NA") && (rbest[r] >= c - 1e-5 * (c + 1))) k++;
  e = (k + 1) / (m + 1);
  if ((e - $4 > 1e-3 * e) || ($4 - e > 1e-3 * e)) { print "EMP2 mismatch: " $2 " " $4 " " e; bad++ }
  ct++
}
END { if (bad || (rows != N) || (ct < MINCT)) exit 1 }' "$1" "$2" "$3"
}

# compare_emp1 {exact_emp1.py output} {.perm/.mperm} {perm ct, or 0 to use
# the NP column}
# Each EMP1 must be within 5 standard errors of its expectation
# (2 * N * p + 2) / (2 * (N + 1)), and NA exactly where expected.
compare_emp1() {
    awk -v N="$3" 'NR == FNR {r[$1] = $2; next}
FNR > 1 {
  p = $3; e = r[$2];
  if ((e == "NA") || (p == "NA")) { if (e != p) { print "NA mismatch: " $2 " " p " " e; bad++ } else na++; next }
  if (e == "SKIP") { skip++; next }
  n = N; if (!n) n = $4;
  ex = (2 * n * e + 2) / (2 * (n + 1));
  se = sqrt(e * (1 - e) / n) + 1e-4;
  z = (p - ex) / se;
  if ((z > 5) || (z < -5)) { print "EMP1 off: " $2 " " p " " ex; bad++ }
  ct++
}
END { if (bad || (ct < 20)) { print ct " checked, " skip " skipped, " bad " bad"; exit 1 } }' "$1" "$2"
}

python3 make_data.py 7 10 20 30 10 tmp_gd || exit 1
plink --file tmp_gd --make-bed --out tmp_gd > /dev/null || exit 1
plink --bfile tmp_gd --recode A --out tmp_gd > /dev/null || exit 1
python3 exact_emp1.py tmp_gd maxt > tmp_exact_cc_maxt.txt || exit 1
python3 exact_emp1.py tmp_gd adapt > tmp_exact_cc_adapt.txt || exit 1
python3 exact_emp1.py tmp_gd maxt tmp_gd.qt > tmp_exact_qt_maxt.txt || exit 1
python3 exact_emp1.py tmp_gd adapt tmp_gd.qt > tmp_exact_qt_adapt.txt || exit 1

# --aperm settings that make every variant run exactly 39999 permutations
APERM="--aperm 39998 40000 1e-300"

plink --bfile tmp_gd --assoc genedrop mperm=40000 --seed 1 --out tmp_cc_m > /dev/null && \
    compare_emp1 tmp_exact_cc_maxt.txt tmp_cc_m.assoc.mperm 40000
check "C/C max(T) EMP1 matches the exact gene-dropping p-value" $?

plink --bfile tmp_gd --assoc genedrop $APERM --seed 1 --out tmp_cc_a > /dev/null && \
    compare_emp1 tmp_exact_cc_adapt.txt tmp_cc_a.assoc.perm 0
check "C/C adaptive EMP1 matches the exact gene-dropping p-value" $?

plink --bfile tmp_gd --pheno tmp_gd.qt --assoc genedrop mperm=40000 --seed 1 --out tmp_qt_m > /dev/null 2>&1 && \
    compare_emp1 tmp_exact_qt_maxt.txt tmp_qt_m.qassoc.mperm 40000
check "QT max(T) EMP1 matches the exact gene-dropping p-value" $?

plink --bfile tmp_gd --pheno tmp_gd.qt --assoc genedrop $APERM --seed 1 --out tmp_qt_a > /dev/null 2>&1 && \
    compare_emp1 tmp_exact_qt_adapt.txt tmp_qt_a.qassoc.perm 0
check "QT adaptive EMP1 matches the exact gene-dropping p-value" $?

# chrY and MT have no random transmission; they're left out of the
# permutation report.  The main report is unchanged.
plink --bfile tmp_gd --assoc --out tmp_plain > /dev/null && \
    cmp -s tmp_plain.assoc tmp_cc_m.assoc && \
    grep -q "Excluding 2 chrY/MT/haploid variants" tmp_cc_m.log && \
    [[ $(awk 'NR > 1 && ($1 != 1) && ($1 != 23)' tmp_cc_m.assoc.mperm | wc -l) -eq 0 ]] && \
    [[ $(awk 'NR > 1' tmp_cc_m.assoc.mperm | wc -l) -eq 40 ]]
check "chrY/MT excluded from the permutation report; .assoc unchanged" $?

# Thread count and permutation batching (--memory 10 --debug forces several
# passes)
plink --bfile tmp_gd --assoc genedrop mperm=300000 --seed 2 --threads 1 --memory 10 --debug --out tmp_b1 > tmp_b1.out && \
    plink --bfile tmp_gd --assoc genedrop mperm=300000 --seed 2 --threads 3 --out tmp_b3 > /dev/null && \
    [[ $(tr -cd '%' < tmp_b1.out | wc -c) -gt 2 ]] && \
    cmp -s tmp_b1.assoc.mperm tmp_b3.assoc.mperm
check "max(T) results don't depend on thread count or batching" $?

plink --bfile tmp_gd --assoc genedrop fisher mperm=2000 --mperm-save-all --seed 3 --threads 1 --out tmp_f1 > /dev/null && \
    plink --bfile tmp_gd --assoc genedrop fisher mperm=2000 --mperm-save-all --seed 3 --threads 4 --out tmp_f4 > /dev/null && \
    cmp -s tmp_f1.assoc.fisher.mperm tmp_f4.assoc.fisher.mperm && \
    cmp -s tmp_f1.mperm.dump.all tmp_f4.mperm.dump.all && \
    plink --bfile tmp_gd --assoc genedrop --seed 3 --threads 1 --out tmp_a1 > /dev/null && \
    plink --bfile tmp_gd --assoc genedrop --seed 3 --threads 4 --out tmp_a4 > /dev/null && \
    cmp -s tmp_a1.assoc.perm tmp_a4.assoc.perm
check "Fisher max(T) and adaptive results don't depend on thread count" $?

# EMP2 must agree with the dumps: each replicate's best statistic in
# --mperm-save's file must be the maximum of its --mperm-save-all row, and
# EMP2 = (1 + # of replicates whose best statistic is >= the observed one) /
# (N + 1), with the observed statistics taken from row 0 of the
# --mperm-save-all file (written at full precision).
plink --bfile tmp_gd --assoc genedrop mperm=1000 --mperm-save --seed 4 --out tmp_best > /dev/null && \
    plink --bfile tmp_gd --assoc genedrop mperm=1000 --mperm-save-all --seed 4 --out tmp_all > /dev/null && \
    cmp -s tmp_best.assoc.mperm tmp_all.assoc.mperm && \
    check_emp2 tmp_all.mperm.dump.all tmp_best.mperm.dump.best tmp_best.assoc.mperm 1000
check "max(T) EMP2 agrees with --mperm-save and --mperm-save-all" $?

# perm-count reports the EMP1 numerator (as printed, to 4 significant digits),
# and --pfilter drops rows
plink --bfile tmp_gd --assoc genedrop perm-count mperm=1000 --seed 4 --out tmp_cnt > /dev/null && \
    awk 'NR == FNR { if ((FNR > 1) && ($3 != "NA")) cnt[$2] = $3; next }
FNR > 1 && ($3 != "NA") {
  e = (2 * cnt[$2] + 2) / (2 * 1001);
  if ((e - $3 > 1e-3 * e) || ($3 - e > 1e-3 * e)) { print "perm-count mismatch: " $2 " " $3 " " e; bad++ }
  ct++
}
END { if (bad || (ct < 20)) exit 1 }' tmp_cnt.assoc.mperm tmp_best.assoc.mperm && \
    plink --bfile tmp_gd --assoc genedrop mperm=1000 --pfilter 0.3 --seed 4 --out tmp_pf > /dev/null && \
    [[ $(awk 'NR > 1 && ($3 == "NA" || $3 > 0.3)' tmp_pf.assoc.mperm | wc -l) -eq 0 ]] && \
    [[ $(awk 'NR > 1 && $3 != "NA" && $3 <= 0.3' tmp_best.assoc.mperm | wc -l) -eq $(awk 'NR > 1' tmp_pf.assoc.mperm | wc -l) ]]
check "perm-count and --pfilter" $?

# Multigenerational pedigrees (adaptive only)
python3 make_ped_data.py 11 12 15 50 20 tmp_ped || exit 1
plink --file tmp_ped --make-bed --out tmp_ped > /dev/null 2>&1 || exit 1
plink --bfile tmp_ped --recode A --out tmp_ped > /dev/null 2>&1 || exit 1
python3 exact_emp1_ped.py tmp_ped > tmp_exact_ped_cc.txt || exit 1
plink --bfile tmp_ped --assoc genedrop $APERM --seed 1 --out tmp_ped_cc > /dev/null 2>&1 && \
    compare_emp1 tmp_exact_ped_cc.txt tmp_ped_cc.assoc.perm 0
check "C/C adaptive EMP1 matches the exact value on multigenerational pedigrees" $?

# fewer families, so the exact QT distribution stays enumerable
python3 make_ped_data.py 13 3 10 60 20 tmp_pedq || exit 1
plink --file tmp_pedq --make-bed --out tmp_pedq > /dev/null 2>&1 || exit 1
plink --bfile tmp_pedq --recode A --out tmp_pedq > /dev/null 2>&1 || exit 1
python3 exact_emp1_ped.py tmp_pedq tmp_pedq.qt > tmp_exact_pedq_qt.txt || exit 1
plink --bfile tmp_pedq --pheno tmp_pedq.qt --assoc genedrop $APERM --seed 1 --out tmp_pedq_qt > /dev/null 2>&1 && \
    compare_emp1 tmp_exact_pedq_qt.txt tmp_pedq_qt.qassoc.perm 0
check "QT adaptive EMP1 matches the exact value on multigenerational pedigrees" $?

plink --bfile tmp_ped --assoc genedrop --seed 3 --threads 1 --out tmp_ped_a1 > /dev/null 2>&1 && \
    plink --bfile tmp_ped --assoc genedrop --seed 3 --threads 4 --out tmp_ped_a4 > /dev/null 2>&1 && \
    cmp -s tmp_ped_a1.assoc.perm tmp_ped_a4.assoc.perm
check "multigenerational adaptive results don't depend on thread count" $?

# Regression cases (see make_review_cases.py)
python3 make_review_cases.py tmp_rc || exit 1
for c in glmwarm glmwarm9 glmgtyp glmgtyp2 glmlink glmqsep glmord0 glmord1 glmout fixdesc_full fixdesc_miss fixdesc_absent maxundef qtbig qtconst mendelped mendelsib xfreeze qtcancel qtperfect qtshift xsibs xstray xstray2 xstray3 autostray autostray0 qttiny fisher0; do
    plink --file tmp_rc_$c --make-bed --out tmp_rc_$c > /dev/null 2>&1 || exit 1
done

# A randomized father whose daughter is held fixed (her mother's genotypes
# missing, or her mother absent) must be frozen; otherwise the null
# father-daughter genotype correlation, which the shared phenotype turns
# into extra variance, exists only in the observed data.  (Before the fix:
# 7.2% of 3000 null variants had EMP1 < 0.05.)
fd_ok=0
for m in full miss absent; do
    plink --bfile tmp_rc_fixdesc_$m --assoc genedrop --aperm 998 1000 1e-300 --seed 3 --out tmp_rc_fd_$m > /dev/null 2>&1 || fd_ok=1
    awk 'NR > 1 && ($3 != "NA") { n++; if ($3 < 0.05) a++ } END { if ((n != 3000) || (a / n > 0.06)) { print "fixed descendants: " a / n; exit 1 } }' tmp_rc_fd_$m.assoc.perm || fd_ok=1
done
! plink --bfile tmp_rc_fixdesc_absent --assoc genedrop mperm=100 --out tmp_rc_fd_m > /dev/null 2>&1 || fd_ok=1
grep -q "does not support multigenerational" tmp_rc_fd_m.log || fd_ok=1
check "randomized parents of fixed children are frozen (duo children too)" $fd_ok

plink --bfile tmp_rc_maxundef --assoc genedrop mperm=10000 --seed 1 --out tmp_rc_maxundef > /dev/null 2>&1 && \
    awk 'NR == 2 { if (($2 != "v1") || ($3 > 0.3) || ($3 < 0.2) || ($4 != 1)) exit 1 } NR == 3 { if (($3 != "NA") || ($4 != "NA")) exit 1 }' tmp_rc_maxundef.assoc.mperm
check "max(T) includes variants with an undefined observed statistic" $?

qb_ok=0
plink --bfile tmp_rc_qtbig --assoc genedrop mperm=10000 --seed 1 --out tmp_rc_qtbig_m > /dev/null 2>&1 || qb_ok=1
plink --bfile tmp_rc_qtbig --assoc genedrop $APERM --seed 1 --out tmp_rc_qtbig_a > /dev/null 2>&1 || qb_ok=1
awk 'FNR == 2 { if (($3 < 0.23) || ($3 > 0.27)) exit 1 }' tmp_rc_qtbig_m.qassoc.mperm tmp_rc_qtbig_a.qassoc.perm || qb_ok=1
check "ties are recognized at huge QT statistics" $qb_ok

qc_ok=0
for mode in "mperm=1000" "perm"; do
    plink --bfile tmp_rc_qtconst --assoc genedrop $mode --seed 1 --out tmp_rc_qtconst > /dev/null 2>&1 || qc_ok=1
    awk 'NR == 2 { if ($3 != "NA") exit 1 }' tmp_rc_qtconst.qassoc.*perm || qc_ok=1
    rm -f tmp_rc_qtconst.qassoc.*perm
done
check "constant QT phenotypes give NA" $qc_ok

# A Mendel error freezes its entire connected pedigree at the variant
plink --bfile tmp_rc_mendelped --assoc genedrop --seed 1 --out tmp_rc_mendelped > /dev/null 2>&1 && \
    awk 'NR == 2 { if ($3 != "NA") exit 1 }' tmp_rc_mendelped.assoc.perm && \
    grep -q "Mendel errors froze 1 (pedigree, variant) pair;" tmp_rc_mendelped.log && \
    plink --bfile tmp_rc_mendelsib --assoc genedrop mperm=100 --seed 1 --out tmp_rc_mendelsib > /dev/null 2>&1 && \
    awk 'NR == 2 { if ($3 != "NA") exit 1 }' tmp_rc_mendelsib.assoc.mperm
check "a Mendel error freezes its whole pedigree" $?

# What gets randomized must not depend on a randomized sample's observed
# call.  (Before the fix: 50% of variants had EMP1 < 0.05.)
plink --bfile tmp_rc_xfreeze --assoc genedrop --aperm 998 1000 1e-300 --seed 3 --out tmp_rc_xfreeze > /dev/null 2>&1 && \
    awk 'NR > 1 && ($3 != "NA") { n++; if ($3 < 0.05) a++ } END { if ((n < 900) || (a / n > 0.06)) { print "xfreeze: " n " " a / n; exit 1 } }' tmp_rc_xfreeze.assoc.perm
check "chrX daughter freezing doesn't depend on randomized calls" $?

# Mathematically tied QT statistics must tie despite cancellation
qc2_ok=0
plink --bfile tmp_rc_qtcancel --assoc genedrop $APERM --seed 1 --out tmp_rc_qtcancel_a > /dev/null 2>&1 || qc2_ok=1
plink --bfile tmp_rc_qtcancel --assoc genedrop mperm=40000 --seed 1 --out tmp_rc_qtcancel_m > /dev/null 2>&1 || qc2_ok=1
awk 'FNR == 2 { if (($3 < 0.058) || ($3 > 0.067)) exit 1 }' tmp_rc_qtcancel_a.qassoc.perm tmp_rc_qtcancel_m.qassoc.mperm || qc2_ok=1
awk 'NR == 2 { if (($4 < 0.119) || ($4 > 0.131)) exit 1 }' tmp_rc_qtcancel_m.qassoc.mperm || qc2_ok=1
check "QT ties survive cancellation (EMP1 0.0625, EMP2 0.125)" $qc2_ok

# Perfect fits tie exactly; per-variant centering (of the raw phenotypes)
# keeps an ungenotyped sample's phenotype from costing precision.
for c in "qtperfect 0.117 0.133 0.237 0.263" "qtshift 0.058 0.067 0.119 0.131" "qttiny 0.24 0.26 0.485 0.515"; do
    set -- $c
    qc3_ok=0
    plink --bfile tmp_rc_$1 --assoc genedrop $APERM --seed 1 --out tmp_rc_$1_a > /dev/null 2>&1 || qc3_ok=1
    plink --bfile tmp_rc_$1 --assoc genedrop mperm=40000 --seed 1 --out tmp_rc_$1_m > /dev/null 2>&1 || qc3_ok=1
    awk -v lo=$2 -v hi=$3 'FNR == 2 { if (($3 < lo) || ($3 > hi)) exit 1 }' tmp_rc_$1_a.qassoc.perm tmp_rc_$1_m.qassoc.mperm || qc3_ok=1
    awk -v lo=$4 -v hi=$5 'NR == 2 { if (($4 < lo) || ($4 > hi)) exit 1 }' tmp_rc_$1_m.qassoc.mperm || qc3_ok=1
    check "QT ties: $1" $qc3_ok
done

# Jointly impossible chrX sibling calls are a Mendel error
xs_ok=0
for mode in "perm" "mperm=100"; do
    plink --bfile tmp_rc_xsibs --assoc genedrop $mode --seed 1 --out tmp_rc_xsibs > /dev/null 2>&1 || xs_ok=1
    awk 'NR == 2 { if ($3 != "NA") exit 1 }' tmp_rc_xsibs.assoc.*perm || xs_ok=1
    grep -q "Mendel errors froze 1 (pedigree, variant) pair;" tmp_rc_xsibs.log || xs_ok=1
    rm -f tmp_rc_xsibs.assoc.*perm
done
check "jointly impossible chrX sibling calls freeze the pedigree" $xs_ok

# ... also when their shared father is named but excluded from the analysis
xst_ok=0
for c in "xstray NA 1" "xstray2 NA 1" "xstray3 OK 0"; do
    set -- $c
    for mode in "perm" "mperm=100"; do
        plink --bfile tmp_rc_$1 --remove tmp_rc_xstray_rm.txt --assoc genedrop $mode --seed 1 --out tmp_rc_$1 > /dev/null 2>&1 || xst_ok=1
        awk -v want=$2 'NR == 2 { if ((want == "NA") != ($3 == "NA")) exit 1 }' tmp_rc_$1.assoc.*perm || xst_ok=1
        [ "$(grep -c 'Mendel errors froze' tmp_rc_$1.log)" = "$3" ] || xst_ok=1
        rm -f tmp_rc_$1.assoc.*perm
    done
done
check "chrX: daughters of an excluded father share his allele" $xst_ok

# ... but that father doesn't connect pedigrees on autosomes, so the result
# can't depend on a child's sex.
ast_ok=0
for c in autostray autostray0; do
    for mode in "$APERM" "mperm=10000"; do
        plink --bfile tmp_rc_$c --remove tmp_rc_xstray_rm.txt --assoc genedrop $mode --seed 1 --out tmp_rc_$c > /dev/null 2>&1 || ast_ok=1
    done
done
awk 'FNR == 2 { if ($3 == "NA") exit 1 }' tmp_rc_autostray.assoc.perm tmp_rc_autostray.assoc.mperm || ast_ok=1
cmp -s tmp_rc_autostray.assoc.perm tmp_rc_autostray0.assoc.perm || ast_ok=1
cmp -s tmp_rc_autostray.assoc.mperm tmp_rc_autostray0.assoc.mperm || ast_ok=1
check "autosomes: an excluded father doesn't connect pedigrees" $ast_ok

plink --bfile tmp_rc_fisher0 --assoc genedrop fisher mperm=1000 --seed 1 --out tmp_rc_fisher0 > /dev/null 2>&1 && \
    awk 'NR == 2 { if ($4 != 1) exit 1 }' tmp_rc_fisher0.assoc.fisher.mperm
check "Fisher EMP2 counts underflowed ties" $?

# Error cases
! plink --bfile tmp_ped --assoc genedrop mperm=100 --out tmp_mg_gd > /dev/null 2>&1 && \
    grep -q "max(T) permutation does not support multigenerational" tmp_mg_gd.log
check "multigenerational pedigrees are rejected by max(T)" $?

# F0's grandfather becomes the son of his own granddaughter
awk '($1 == "F0") && ($2 == "GP") { $3 = "SK1"; $4 = "GK0_0" } 1' tmp_ped.ped > tmp_loop.ped
cp tmp_ped.map tmp_loop.map
awk '($1 == "F0") && (($2 == "GK0_0") || ($2 == "SK1")) { print $5 }' tmp_ped.ped | sort | tr '\n' ' ' | grep -q "^1 2 $" && \
    plink --file tmp_loop --make-bed --out tmp_loop > /dev/null 2>&1 && \
    ! plink --bfile tmp_loop --assoc genedrop --out tmp_loop_gd > /dev/null 2>&1 && \
    grep -q "Pedigree loop detected ('F0 .*' is listed as their own ancestor)" tmp_loop_gd.log
check "pedigree cycles are rejected" $?

err_ok=0
plink --bfile tmp_gd --pheno tmp_gd.qt --assoc genedrop lin --out tmp_e1 > /dev/null 2>&1 && err_ok=1
grep -q "'genedrop' and 'lin'" tmp_e1.log || err_ok=1
awk '{print $1, $2, $1}' tmp_gd.fam > tmp_gd.clst
plink --bfile tmp_gd --assoc genedrop --within tmp_gd.clst --out tmp_e2 > /dev/null 2>&1 && err_ok=1
grep -q "cannot be used with --within" tmp_e2.log || err_ok=1
check "genedrop + lin / --within are rejected" $err_ok

# --linear genedrop vs. --assoc genedrop (QT): identical reports
lin_ok=0
for spec in "tmp_gd|--pheno tmp_gd.qt|--aperm 998 2000 1e-300" "tmp_gd|--pheno tmp_gd.qt|mperm=2000" "tmp_ped|--pheno tmp_ped.qt|--aperm 998 2000 1e-300"; do
    IFS='|' read -r bf ph mo <<< "$spec"
    plink --bfile $bf $ph --assoc genedrop $mo --seed 5 --out tmp_la > /dev/null 2>&1 || lin_ok=1
    plink --bfile $bf $ph --linear genedrop no-x-sex $mo --xchr-model 2 --seed 5 --out tmp_ll > /dev/null 2>&1 || lin_ok=1
    paste <(awk '{print $2, $3, $4}' tmp_la.qassoc.*perm) <(awk '{print $2, $3, $4}' tmp_ll.assoc.linear.*perm) | \
        awk '($1 != $4) || ($2 != $5) || ($3 != $6) { bad++ } END { if (bad || (NR < 30)) exit 1 }' || lin_ok=1
    rm -f tmp_la.* tmp_ll.*
done
check "--linear genedrop matches --assoc genedrop (no covariates)" $lin_ok

# --linear/--logistic genedrop vs. the exact distribution
python3 make_glm_data.py 3 24 tmp_glm || exit 1
plink --file tmp_glm --make-bed --out tmp_glm > /dev/null || exit 1
plink --bfile tmp_glm --recode A --out tmp_glm > /dev/null || exit 1
for model in linear logistic; do
    if [[ $model == linear ]]; then ph=tmp_glm.qt; else ph=tmp_glm.cc; fi
    for cv in "" tmp_glm.cov; do
        cov_flag=""
        cov_desc="no covariates"
        if [[ -n $cv ]]; then cov_flag="--covar $cv"; cov_desc="covariate"; fi
        python3 exact_emp1_glm.py tmp_glm adapt $model $ph $cv > tmp_glm_exact_a.txt || exit 1
        python3 exact_emp1_glm.py tmp_glm maxt $model $ph $cv > tmp_glm_exact_m.txt || exit 1
        plink --bfile tmp_glm --pheno $ph $cov_flag --$model genedrop $APERM --seed 1 --out tmp_glm_a > /dev/null 2>&1 && \
            compare_emp1 tmp_glm_exact_a.txt tmp_glm_a.assoc.$model.perm 0
        check "--$model adaptive EMP1 matches the exact value ($cov_desc)" $?
        plink --bfile tmp_glm --pheno $ph $cov_flag --$model genedrop mperm=40000 --seed 1 --out tmp_glm_m > /dev/null 2>&1 && \
            compare_emp1 tmp_glm_exact_m.txt tmp_glm_m.assoc.$model.mperm 40000
        check "--$model max(T) EMP1 matches the exact value ($cov_desc)" $?
    done
done

glt_ok=0
for spec in "logistic|tmp_gd||mperm=700" "logistic|tmp_gd||" "linear|tmp_ped|--pheno tmp_ped.qt|" "logistic|tmp_ped||"; do
    IFS='|' read -r model bf ph mo <<< "$spec"
    plink --bfile $bf $ph --$model genedrop $mo --seed 4 --threads 1 --out tmp_gt1 > /dev/null 2>&1 || glt_ok=1
    plink --bfile $bf $ph --$model genedrop $mo --seed 4 --threads 7 --out tmp_gt7 > /dev/null 2>&1 || glt_ok=1
    for f in tmp_gt1.assoc.$model.*perm; do
        cmp -s "$f" "tmp_gt7${f#tmp_gt1}" || glt_ok=1
    done
    rm -f tmp_gt1.* tmp_gt7.*
done
check "--linear/--logistic genedrop results don't depend on thread count" $glt_ok

plink --bfile tmp_gd --logistic genedrop mperm=1000 --mperm-save --seed 4 --out tmp_lbest > /dev/null 2>&1 && \
    plink --bfile tmp_gd --logistic genedrop mperm=1000 --mperm-save-all --seed 4 --out tmp_lall > /dev/null 2>&1 && \
    cmp -s tmp_lbest.assoc.logistic.mperm tmp_lall.assoc.logistic.mperm && \
    check_emp2 tmp_lall.mperm.dump.all tmp_lbest.mperm.dump.best tmp_lbest.assoc.logistic.mperm 1000
check "--logistic max(T) EMP2 agrees with --mperm-save and --mperm-save-all" $?

# --logistic with a strong observed effect: only replicates without a
# finite MLE (0.39%) may fail
plink --bfile tmp_rc_glmwarm --logistic genedrop $APERM --seed 1 --out tmp_lw_a > /dev/null 2>&1 && \
    plink --bfile tmp_rc_glmwarm --logistic genedrop mperm=40000 --seed 1 --out tmp_lw_m > /dev/null 2>&1 && \
    awk 'FNR == 2 { if (($3 < 0.0305) || ($3 > 0.0397)) { print FILENAME ": " $3; exit 1 } }' tmp_lw_a.assoc.logistic.perm tmp_lw_m.assoc.logistic.mperm && \
    plink --bfile tmp_rc_glmwarm9 --logistic genedrop $APERM --seed 1 --out tmp_lw9 > /dev/null 2>&1 && \
    awk 'NR == 2 { if ($4 < 39700) { print "NP " $4; exit 1 } }' tmp_lw9.assoc.logistic.perm
check "--logistic: exact EMP1 with a strong observed effect (0.0351)" $?

# max(T) replicates whose regressions all fail don't count toward EMP2
plink --bfile tmp_rc_glmgtyp --linear genedrop genotypic mperm=10000 --mperm-save --mperm-save-all --seed 1 --out tmp_lg > /dev/null 2>&1 && \
    awk 'NR == 2 { if (($3 < 0.49) || ($3 > 0.51) || ($4 != 1)) { print $3, $4; exit 1 } }' tmp_lg.assoc.linear.mperm && \
    check_emp2 tmp_lg.mperm.dump.all tmp_lg.mperm.dump.best tmp_lg.assoc.linear.mperm 10000 1
check "max(T) EMP2 excludes replicates whose regressions all fail" $?

# EMP2 uses one reference distribution for every variant, including
# replicates where v1's own regression failed, so it can be smaller than
# EMP1 (here EMP1 ~= 0.5, EMP2 ~= 0.25)
plink --bfile tmp_rc_glmgtyp2 --linear genedrop genotypic mperm=10000 --mperm-save --mperm-save-all --seed 1 --out tmp_lg2 > /dev/null 2>&1 && \
    awk 'NR == 2 { if (($3 < 0.49) || ($3 > 0.51) || ($4 < 0.235) || ($4 > 0.265)) { print $3, $4; exit 1 } }' tmp_lg2.assoc.linear.mperm && \
    check_emp2 tmp_lg2.mperm.dump.all tmp_lg2.mperm.dump.best tmp_lg2.assoc.linear.mperm 10000 2
check "max(T) EMP2 uses one reference distribution (EMP2 < EMP1 allowed)" $?

# Six trios, two linked variants: whenever one attains its maximal |t|,
# the other is monomorphic.  With a common reference distribution, EMP2 of
# the observed (extreme) outcome is 4/64; conditioning on each variant's own
# regression would give 2/62 and a familywise error rate of 4/64 at 0.05.
plink --bfile tmp_rc_glmlink --linear genedrop mperm=10000 --seed 1 --out tmp_lk > /dev/null 2>&1 && \
    awk 'NR == 2 { if (($4 < 0.057) || ($4 > 0.068)) { print $4; exit 1 } } NR == 3 { if ($3 != "NA") exit 1 }' tmp_lk.assoc.linear.mperm
check "max(T) EMP2 controls the familywise error rate (linked variants)" $?

# quasi-separation: observed fit fails; spurious convergence is rejected
# regardless of sample order
qs_ok=0
for mode in "$APERM" "mperm=10000"; do
    plink --bfile tmp_rc_glmqsep --logistic genedrop $mode --seed 1 --out tmp_qs > /dev/null 2>&1 || qs_ok=1
    awk 'NR == 2 { if ($3 != "NA") exit 1 }' tmp_qs.assoc.logistic.*perm || qs_ok=1
    rm -f tmp_qs.assoc.logistic.*perm
    for c in glmord0 glmord1; do
        plink --bfile tmp_rc_$c --logistic genedrop $mode --seed 1 --out tmp_$c > /dev/null 2>&1 || qs_ok=1
        awk 'NR == 2 { if (($3 < 0.49) || ($3 > 0.51)) exit 1 }' tmp_$c.assoc.logistic.*perm || qs_ok=1
        rm -f tmp_$c.assoc.logistic.*perm
    done
done
plink --bfile tmp_rc_glmord0 --logistic genedrop mperm=10000 --seed 1 --out tmp_o0 > /dev/null 2>&1 && \
    plink --bfile tmp_rc_glmord1 --logistic genedrop mperm=10000 --seed 1 --out tmp_o1 > /dev/null 2>&1 && \
    awk 'FNR == 2 { if ($4 != 1) exit 1 }' tmp_o0.assoc.logistic.mperm tmp_o1.assoc.logistic.mperm || qs_ok=1
plink --bfile tmp_rc_glmqsep --logistic genedrop mperm=1000 --mperm-save --mperm-save-all --seed 1 --out tmp_qsd > /dev/null 2>&1 || qs_ok=1
check_emp2 tmp_qsd.mperm.dump.all tmp_qsd.mperm.dump.best tmp_qsd.assoc.logistic.mperm 1000 0 || qs_ok=1
head -1 tmp_qsd.mperm.dump.best | grep -q "^0 NA$" || qs_ok=1
check "--logistic: quasi-separated fits fail regardless of sample order" $qs_ok

# ...but a fitted probability near 0 or 1 from an outlying covariate value
# doesn't make a finite MLE fail: both transmissions' regressions succeed
plink --bfile tmp_rc_glmout --covar tmp_rc_glmout.cov --logistic genedrop $APERM --seed 1 --out tmp_go_a > /dev/null 2>&1 && \
    plink --bfile tmp_rc_glmout --covar tmp_rc_glmout.cov --logistic genedrop mperm=10000 --seed 1 --out tmp_go_m > /dev/null 2>&1 && \
    awk 'NR == 2 { if (($3 < 0.24) || ($3 > 0.26) || ($4 != 39999)) { print $3, $4; exit 1 } }' tmp_go_a.assoc.logistic.perm && \
    awk 'NR == 2 { if (($3 < 0.24) || ($3 > 0.26) || ($4 < 0.48) || ($4 > 0.52)) { print $3, $4; exit 1 } }' tmp_go_m.assoc.logistic.mperm && \
    plink --bfile tmp_rc_glmout --covar tmp_rc_glmout9350.cov --logistic genedrop $APERM --seed 1 --out tmp_go9_a > /dev/null 2>&1 && \
    awk 'NR == 2 { if (($3 < 0.24) || ($3 > 0.26) || ($4 != 39999)) { print $3, $4; exit 1 } }' tmp_go9_a.assoc.logistic.perm
check "--logistic: an outlying covariate doesn't make a finite-MLE fit fail" $?

gle_ok=0
plink --bfile tmp_ped --linear genedrop mperm=100 --pheno tmp_ped.qt --out tmp_ge1 > /dev/null 2>&1 && gle_ok=1
grep -q "max(T) permutation does not support multigenerational" tmp_ge1.log || gle_ok=1
plink --bfile tmp_gd --logistic genedrop --within tmp_gd.clst --out tmp_ge2 > /dev/null 2>&1 && gle_ok=1
grep -q "cannot be used with --within" tmp_ge2.log || gle_ok=1
plink --bfile tmp_gd --logistic genedrop no-snp --out tmp_ge3 > /dev/null 2>&1 && gle_ok=1
grep -q "'genedrop' and 'no-snp'" tmp_ge3.log || gle_ok=1
check "--linear/--logistic genedrop: max(T) multigen, --within, no-snp rejected" $gle_ok

if [[ $failed -ne 0 ]]; then
    exit 1
fi

#!/bin/bash

# --epistasis-boost, checked against PLINK 1.9's --fast-epistasis boost
# .epi.cc report.

set -exo pipefail

fails() {
    "$@" && exit 1 || true
}

plink --simulate simulate.txt --simulate-ncases 150 --simulate-ncontrols 150 --seed 1 --out tmp_data > /dev/null

# Spread the variants over three chromosomes at 400 kb spacing, so that the
# report has both same-chromosome and cross-chromosome pairs.
awk 'BEGIN{OFS="\t"} {print int((NR - 1) / 200) + 1, $2, 0, ((NR - 1) % 200) * 400000 + 1, $5, $6}' tmp_data.bim > tmp_relabeled.bim
mv tmp_relabeled.bim tmp_data.bim

compare() {
    awk -f compare.awk "$1" "$2"
}

summary_compare() {
    awk -f summary.awk "$1" "$2"
}

# Prints a report's rows, except for pairs whose p-values are too close to $1 to
# tell which side they're on from printed values.  PLINK 1.9 prints p-values with
# 4 significant digits, so its rounding error is at most 0.05%; pairs within 0.1%
# are excluded, based on plink2's 6-digit p-values in the unfiltered report from
# section 1.
drop_borderline() {
    awk -v e="$1" 'FNR == NR { if (!/^#/ && $NF >= e * 0.999 && $NF <= e * 1.001) { skip[$2 "|" $4]; skip[$4 "|" $2] } next }
        !(($2 "|" $4) in skip)' plink2.PHENO1.epi.cc "$2"
}

# Applies a p-value threshold to a report.
filter_p() {
    awk -v e="$1" 'FNR == 1 || $NF <= e + 0' "$2"
}

# 1. The two-stage test of Wan et al.
#    An empty genotype row or column costs two degrees of freedom instead of
#    dropping the pair, so the report has a DF column.  --epi1 1 reports every
#    pair.
plink --bfile tmp_data --fast-epistasis boost --epi1 1 --out plink19
$1/plink2 $2 $3 --bfile tmp_data --epistasis-boost --epi1 1 --out plink2
compare plink19.epi.cc plink2.PHENO1.epi.cc
head -n 1 plink2.PHENO1.epi.cc | grep -qx '#CHROM1	ID1	CHROM2	ID2	STAT	DF	P'

# 2. Stricter thresholds, with --epi2 set apart from --epi1 so that the
#    summary's N_SIG is counted on its own threshold.
#    PLINK 1.9 only applies --epi1 to the screening statistic, so its report can
#    contain pairs whose final p-value is larger, and it raises those pairs'
#    BEST_CHISQ contributions to the threshold.  plink2 drops the pairs, and
#    keeps the final statistic.
for e in 0.01 0.001 0.0001
do
    plink --bfile tmp_data --fast-epistasis boost --epi1 $e --epi2 0.005 --out plink19_bp
    $1/plink2 $2 $3 --bfile tmp_data --epistasis-boost --epi1 $e --epi2 0.005 --out plink2_bp
    drop_borderline $e plink2_bp.PHENO1.epi.cc > tmp_bp_plink2.epi.cc
    compare <(drop_borderline $e plink19_bp.epi.cc | filter_p $e -) tmp_bp_plink2.epi.cc
    awk -v epi1=$e -f summary.awk plink19_bp.epi.cc.summary plink2_bp.PHENO1.epi.cc.summary
    # Same pairs and statistics as filtering an unscreened report on P.
    diff -q <(drop_borderline $e plink2.PHENO1.epi.cc | filter_p $e -) tmp_bp_plink2.epi.cc
done
# Make sure at least one pair passes the screen but not the final test.
$1/plink2 $2 $3 --bfile tmp_data --epistasis-boost --epi1 0.05 --epi2 0.05 --out plink2_bf
plink --bfile tmp_data --fast-epistasis boost --epi1 0.05 --epi2 0.05 --out plink19_bf
drop_borderline 0.05 plink19_bf.epi.cc > tmp_bf_plink19.epi.cc
filter_p 0.05 tmp_bf_plink19.epi.cc > tmp_bf_filtered.epi.cc
test "$(wc -l < tmp_bf_filtered.epi.cc)" -lt "$(wc -l < tmp_bf_plink19.epi.cc)"
compare tmp_bf_filtered.epi.cc <(drop_borderline 0.05 plink2_bf.PHENO1.epi.cc)
# With --epi1 = --epi2, N_SIG is the number of reported pairs.
awk 'FNR == NR { if (FNR > 1) { ++ct[$2]; ++ct[$4] } next }
     FNR > 1 && $3 != ct[$2] + 0 { print "N_SIG mismatch on " $2; exit 1 }' plink2_bf.PHENO1.epi.cc plink2_bf.PHENO1.epi.cc.summary

# 3. The --epi1 default is 5e-6, which only a run with no --epi1 at all checks.
plink --bfile tmp_data --fast-epistasis boost --epi2 0.005 --out plink19_bd
$1/plink2 $2 $3 --bfile tmp_data --epistasis-boost --epi2 0.005 --out plink2_bd
awk -v epi1=5e-6 -f summary.awk plink19_bd.epi.cc.summary plink2_bd.PHENO1.epi.cc.summary
plink --bfile tmp_data --fast-epistasis boost --epi1 5e-6 --epi2 0.005 --out plink19_be
diff -q <(tail -n +2 plink19_bd.epi.cc) <(tail -n +2 plink19_be.epi.cc)

# 4. Rare variants with missing calls, where empty genotype rows and columns
#    pull the degrees of freedom down and throw some pairs out altogether.
#    N_TOT counts the pairs that were tested, so the summary is what checks
#    that both programs throw out the same ones.
plink --simulate simulate_rare.txt --simulate-ncases 40 --simulate-ncontrols 40 --simulate-missing 0.1 --seed 1 --out tmp_rare > /dev/null
plink --bfile tmp_rare --fast-epistasis boost --epi1 1 --epi2 0.02 --out plink19_br
$1/plink2 $2 $3 --bfile tmp_rare --epistasis-boost --epi1 1 --epi2 0.02 --out plink2_br
compare plink19_br.epi.cc plink2_br.PHENO1.epi.cc
summary_compare plink19_br.epi.cc.summary plink2_br.PHENO1.epi.cc.summary
test "$(awk '!/^#/ && $6 != 4' plink2_br.PHENO1.epi.cc | wc -l)" -gt 0
test "$(awk '!/^#/ && $6 == 4' plink2_br.PHENO1.epi.cc | wc -l)" -gt 0

# 5. The .summary report: N_SIG, N_TOT, BEST_CHISQ and the variant it names.
plink --bfile tmp_data --fast-epistasis boost --epi1 1 --epi2 0.05 --out plink19_s
$1/plink2 $2 $3 --bfile tmp_data --epistasis-boost --epi1 1 --epi2 0.05 --out plink2_s
summary_compare plink19_s.epi.cc.summary plink2_s.PHENO1.epi.cc.summary

# 5b. When every two-locus genotype is equally common in cases and controls, the
#     screening statistic is zero up to rounding error, which must not make
#     BEST_CHISQ negative.
awk 'BEGIN { for (i = 0; i < 18; i++) { print "F" i, "I" i, 0, 0, 1, 1 + int(i / 9), 1 + (int(i / 3) % 3 > 0), 1 + (int(i / 3) % 3 > 1), 1 + (i % 3 > 0), 1 + (i % 3 > 1) } }' > tmp_null.ped
printf '1 s0 0 1\n1 s1 0 2\n' > tmp_null.map
$1/plink2 $2 $3 --pedmap tmp_null --epistasis-boost --out plink2_null
awk 'NR > 1 { ct++; if ($6 < 0) { print "negative BEST_CHISQ: " $0; bad = 1 } } END { exit bad || (ct != 2) }' plink2_null.PHENO1.epi.cc.summary

# 6. --epi1 filters the main report without changing the summary's N_TOT, which
#    counts every pair the fit stage could have been reached from.
$1/plink2 $2 $3 --bfile tmp_data --epistasis-boost --epi1 0.001 --epi2 0.05 --out plink2_p1
test "$(grep -vc '^#' plink2_p1.PHENO1.epi.cc)" -lt "$(grep -vc '^#' plink2_s.PHENO1.epi.cc)"
diff <(cut -f2,4 plink2_p1.PHENO1.epi.cc.summary) <(cut -f2,4 plink2_s.PHENO1.epi.cc.summary)

# 7. --threads 1 must reproduce the default run.
$1/plink2 $2 $3 --bfile tmp_data --epistasis-boost --epi1 1 --threads 1 --out plink2_st
diff -q plink2.PHENO1.epi.cc plink2_st.PHENO1.epi.cc
diff -q plink2.PHENO1.epi.cc.summary plink2_st.PHENO1.epi.cc.summary

# 8. --parallel: the chunks concatenate to the whole report.
for i in 1 2 3
do
    $1/plink2 $2 $3 --bfile tmp_data --epistasis-boost --epi1 1 --parallel $i 3 --out plink2_par$i
done
cat plink2_par1.PHENO1.epi.cc.1 plink2_par2.PHENO1.epi.cc.2 plink2_par3.PHENO1.epi.cc.3 > plink2_par.PHENO1.epi.cc
diff -q plink2.PHENO1.epi.cc plink2_par.PHENO1.epi.cc

# 9. 'zs' is the same report, compressed.
$1/plink2 $2 $3 --bfile tmp_data --epistasis-boost zs --epi1 1 --out plink2_zs
$1/plink2 $2 $3 --zst-decompress plink2_zs.PHENO1.epi.cc.zst > plink2_zs.PHENO1.epi.cc
diff -q plink2.PHENO1.epi.cc plink2_zs.PHENO1.epi.cc

# 10. 'cols=-p' drops the p-value column, mirroring old 'nop'.
$1/plink2 $2 $3 --bfile tmp_data --epistasis-boost cols=-p --epi1 1 --out plink2_nop
head -n 1 plink2_nop.PHENO1.epi.cc | grep -qx '#CHROM1	ID1	CHROM2	ID2	STAT	DF'

# 11. --fast-epistasis boost is accepted as a synonym, modifiers included, and
#     --fast-epistasis without 'boost' is not: its default test is retired.
$1/plink2 $2 $3 --bfile tmp_data --fast-epistasis boost --epi1 1 --out plink2_fe
diff -q plink2.PHENO1.epi.cc plink2_fe.PHENO1.epi.cc
diff -q plink2.PHENO1.epi.cc.summary plink2_fe.PHENO1.epi.cc.summary
$1/plink2 $2 $3 --bfile tmp_data --fast-epistasis boost cols=-p --epi1 1 --out plink2_fenop
diff -q plink2_nop.PHENO1.epi.cc plink2_fenop.PHENO1.epi.cc
fails $1/plink2 $2 $3 --bfile tmp_data --fast-epistasis --epi1 1 --out plink2_bad
fails $1/plink2 $2 $3 --bfile tmp_data --fast-epistasis zs --epi1 1 --out plink2_bad

# 12. Rejected: the retired tests and the flag dependencies.
fails $1/plink2 $2 $3 --bfile tmp_data --fast-epistasis boost case-only --out plink2_bad
fails $1/plink2 $2 $3 --bfile tmp_data --fast-epistasis boost no-ueki --out plink2_bad
fails $1/plink2 $2 $3 --bfile tmp_data --fast-epistasis boost joint-effects --out plink2_bad
fails $1/plink2 $2 $3 --bfile tmp_data --epistasis-boost case-only --out plink2_bad
fails $1/plink2 $2 $3 --bfile tmp_data --epistasis-boost boost --out plink2_bad
fails $1/plink2 $2 $3 --bfile tmp_data --epi1 0.01 --out plink2_bad
fails $1/plink2 $2 $3 --bfile tmp_data --epistasis-boost --gap 100 --out plink2_bad

# 13. Covariates.  PLINK 1.9 has none here, so the adjusted statistic is
#     checked against oracle_covar.py, which fits the same two models with a
#     different coding.
plink --simulate simulate_covar.txt --simulate-ncases 75 --simulate-ncontrols 75 --seed 1 --out tmp_oc > /dev/null
awk 'BEGIN{OFS=" "} {print $1, $2, ((NR*7)%11)*0.25, (NR%3)*1.0}' tmp_oc.fam > tmp_oc_cov_body.txt
(echo "#FID IID Q1 B1"; cat tmp_oc_cov_body.txt) > tmp_oc_cov.txt
$1/plink2 $2 $3 --bfile tmp_oc --epistasis-boost no-firth --epi1 1 --covar tmp_oc_cov.txt --out plink2_oc
# The oracle is slow in pure Python.  The weekly workflow
# (auto_checkcommits_tests_linuxmac.yml) sets PLINK2_FULL_TESTS=1 to check all
# 190 pairs; otherwise only the 28 pairs among the first 8 variants are.
oc_variant_ct=8
[ -n "$PLINK2_FULL_TESTS" ] && oc_variant_ct=$(awk "END {print NR}" tmp_oc.bim)
python3 oracle_covar.py tmp_oc tmp_oc_cov.txt $oc_variant_ct > tmp_oc_oracle.txt
awk -v "n=$oc_variant_ct" 'NR == FNR { if (FNR <= n) keep[$2] = 1; next }
     /^#/ || (($2 in keep) && ($4 in keep))' tmp_oc.bim plink2_oc.PHENO1.epi.cc > tmp_oc_checked.epi.cc
awk -f cmp_covar.awk tmp_oc_oracle.txt tmp_oc_checked.epi.cc

# 14. A sampling zero costs the full model a parameter but does not cost the
#     table a degree of freedom, so the adjusted DF is the unadjusted one on
#     every pair; only an empty row or column, which drops a genotype level
#     outright, brings either below 4.
$1/plink2 $2 $3 --bfile tmp_oc --epistasis-boost --epi1 1 --out plink2_oc_un
awk 'NR == FNR { if (FNR > 1) df1[$2 "|" $4] = $6; next }
     FNR > 1 {
       k = $2 "|" $4
       if ($6 != df1[k]) { print "adjusted DF " $6 " vs unadjusted " df1[k] " on " k; exit 1 }
       if ($6 < 4) { ++reduced }
       ++compared
     }
     END { if (compared == 0) { print "no pairs compared"; exit 1 }
           print compared " pairs agree on DF, " reduced+0 " of them below 4" }' plink2_oc_un.PHENO1.epi.cc plink2_oc.PHENO1.epi.cc
# A pair the unadjusted scan gives fewer than 4 degrees of freedom has a
# variant with a missing genotype level, which is the case that does reduce
# them; the refit of that one pair has to agree.  (The simulated data has
# hundreds of these, but nothing guarantees one, so this is conditional.)
awk 'FNR > 1 && $6 < 4 { print $2; print $4; exit }' plink2.PHENO1.epi.cc > tmp_df2_vars.txt
df2_expected=$(awk 'FNR > 1 && $6 < 4 { print $6; exit }' plink2.PHENO1.epi.cc)
if [ -n "$df2_expected" ]; then
    awk 'BEGIN{OFS=" "} {print $1, $2, ((NR*7)%11)*0.25}' tmp_data.fam > tmp_df2_cov_body.txt
    (echo "#FID IID Q1"; cat tmp_df2_cov_body.txt) > tmp_df2_cov.txt
    $1/plink2 $2 $3 --bfile tmp_data --extract tmp_df2_vars.txt --epistasis-boost no-firth --epi1 1 --covar tmp_df2_cov.txt --out plink2_df2
    awk -v want="$df2_expected" 'FNR > 1 { if ($6 != want) { print "expected DF " want ", got " $6; exit 1 }; ++n }
         END { if (n != 1) { print "expected one pair, got " n+0; exit 1 }
               print "reduced-DF pair refit at DF " want }' plink2_df2.PHENO1.epi.cc
fi

# 15. A covariate that is constant over the analysis samples is dropped, and
#     the run then has nothing to adjust for, so it must reproduce the
#     unadjusted report exactly.
awk 'BEGIN{OFS=" "} {print $1, $2, 1}' tmp_oc.fam > tmp_oc_const_body.txt
(echo "#FID IID CONST"; cat tmp_oc_const_body.txt) > tmp_oc_const.txt
$1/plink2 $2 $3 --bfile tmp_oc --epistasis-boost no-firth --epi1 1 --covar tmp_oc_const.txt --out plink2_oc_const 2> plink2_oc_const.err
grep -q "Excluding constant covariate 'CONST'" plink2_oc_const.err
diff -q plink2_oc_un.PHENO1.epi.cc plink2_oc_const.PHENO1.epi.cc

# 16. A sample missing a covariate is left out of the whole scan, not just of
#     the refit, so the screen sees the same samples the refit does.
awk 'BEGIN{OFS=" "} {print $1, $2, (NR == 1)? "NA" : ((NR*7)%11)*0.25}' tmp_oc.fam > tmp_oc_miss_body.txt
(echo "#FID IID Q1"; cat tmp_oc_miss_body.txt) > tmp_oc_miss.txt
head -n 1 tmp_oc.fam | awk '{print $1, $2}' > tmp_oc_drop.txt
$1/plink2 $2 $3 --bfile tmp_oc --epistasis-boost no-firth --epi1 1 --covar tmp_oc_miss.txt --out plink2_oc_miss
$1/plink2 $2 $3 --bfile tmp_oc --epistasis-boost --epi1 1 --remove tmp_oc_drop.txt --out plink2_oc_rm
diff <(cut -f2,4 plink2_oc_miss.PHENO1.epi.cc.summary) <(cut -f2,4 plink2_oc_rm.PHENO1.epi.cc.summary)

# 17. Rejected: a categorical covariate, which the refit cannot code yet.
awk 'BEGIN{OFS=" "} {print $1, $2, (NR%2)? "left" : "right"}' tmp_oc.fam > tmp_oc_cat_body.txt
(echo "#FID IID SIDE"; cat tmp_oc_cat_body.txt) > tmp_oc_cat.txt
fails $1/plink2 $2 $3 --bfile tmp_oc --epistasis-boost no-firth --epi1 1 --covar tmp_oc_cat.txt --out plink2_bad

# 18. 'log10' reports -log10(p) under a NEG_LOG10_P header.
$1/plink2 $2 $3 --bfile tmp_data --epistasis-boost log10 --epi1 1 --out plink2_log10
head -n 1 plink2_log10.PHENO1.epi.cc | grep -qx '#CHROM1	ID1	CHROM2	ID2	STAT	DF	NEG_LOG10_P'
paste <(cut -f 7 plink2.PHENO1.epi.cc) <(cut -f 7 plink2_log10.PHENO1.epi.cc) | awk 'NR > 1 {d = -log($1) / log(10) - $2; if (d < 0) {d = -d} if (d > 1e-4 * (1 + $2)) {exit 1}}'

# 19. Case/control counts whose bit arrays take an odd number (7 or more) of
#     words: the per-group bitvectors were packed at that unaligned stride, and
#     PopcountWordsIntersect() crashed on them.
$1/plink2 $2 $3 --dummy 800 20 0.5 --seed 1 --epistasis-boost --epi1 1 --out plink2_n800

# 20. The set modes, which PLINK 1.9 also has, so they are checked against it.
#     setA is 40 variants on the first chromosome, setB 30 on the second.
#     With --epi1 1 every pair tested is reported, including one whose
#     statistic is zero up to rounding noise of either sign (seed 1791033820
#     once left such a pair out of set-by-all).
{
    printf 'setA\n'
    awk 'NR <= 40 {print $2}' tmp_data.bim
    printf 'END\n\nsetB\n'
    awk 'NR > 200 && NR <= 230 {print $2}' tmp_data.bim
    printf 'END\n'
} > tmp_sets.txt

# 20a. One set: every pair inside it, which is still a triangle.
plink --bfile tmp_data --set tmp_sets.txt --set-names setA --fast-epistasis boost set-by-set --epi1 1 --out plink19_sbs
$1/plink2 $2 $3 --bfile tmp_data --set tmp_sets.txt --set-names setA --epistasis-boost set-by-set --epi1 1 --out plink2_sbs
compare plink19_sbs.epi.cc plink2_sbs.PHENO1.epi.cc
test "$(grep -vc '^#' plink2_sbs.PHENO1.epi.cc)" -eq 780

# 20b. Two sets: every ordered pair across them.
plink --bfile tmp_data --set tmp_sets.txt --fast-epistasis boost set-by-set --epi1 1 --out plink19_2s
$1/plink2 $2 $3 --bfile tmp_data --set tmp_sets.txt --epistasis-boost set-by-set --epi1 1 --out plink2_2s
compare plink19_2s.epi.cc plink2_2s.PHENO1.epi.cc
test "$(grep -vc '^#' plink2_2s.PHENO1.epi.cc)" -eq 1200

# 20c. set-by-all: the set against every variant, minus the self-pairs.
plink --bfile tmp_data --set tmp_sets.txt --set-names setA --fast-epistasis boost set-by-all --epi1 1 --out plink19_sba
$1/plink2 $2 $3 --bfile tmp_data --set tmp_sets.txt --set-names setA --epistasis-boost set-by-all --epi1 1 --out plink2_sba
compare plink19_sba.epi.cc plink2_sba.PHENO1.epi.cc
test "$(grep -vc '^#' plink2_sba.PHENO1.epi.cc)" -eq 23960

# 21. --parallel splits the row list in both modes, and the chunks concatenate.
for i in 1 2 3
do
    $1/plink2 $2 $3 --bfile tmp_data --set tmp_sets.txt --set-names setA --epistasis-boost set-by-all --epi1 1 --parallel $i 3 --out plink2_sbap$i
done
cat plink2_sbap1.PHENO1.epi.cc.1 plink2_sbap2.PHENO1.epi.cc.2 plink2_sbap3.PHENO1.epi.cc.3 > plink2_sbap.PHENO1.epi.cc
diff -q plink2_sba.PHENO1.epi.cc plink2_sbap.PHENO1.epi.cc
for i in 1 2 3
do
    $1/plink2 $2 $3 --bfile tmp_data --set tmp_sets.txt --set-names setA --epistasis-boost set-by-set --epi1 1 --parallel $i 3 --out plink2_sbsp$i
done
cat plink2_sbsp1.PHENO1.epi.cc.1 plink2_sbsp2.PHENO1.epi.cc.2 plink2_sbsp3.PHENO1.epi.cc.3 > plink2_sbsp.PHENO1.epi.cc
diff -q plink2_sbs.PHENO1.epi.cc plink2_sbsp.PHENO1.epi.cc

# 22. A variant filter takes variants out of the sets, so the row count follows.
printf 'common_0\ncommon_1\n' > tmp_set_exclude.txt
$1/plink2 $2 $3 --bfile tmp_data --exclude tmp_set_exclude.txt --set tmp_sets.txt --set-names setA --epistasis-boost set-by-set --epi1 1 --out plink2_sbsf
test "$(grep -vc '^#' plink2_sbsf.PHENO1.epi.cc)" -eq 703

# 23. Rejected: a set mode with no --set, the two modes together, set-by-all
#     with more than one set, and set-by-set with more than two.
fails $1/plink2 $2 $3 --bfile tmp_data --epistasis-boost set-by-set --out plink2_bad
fails $1/plink2 $2 $3 --bfile tmp_data --set tmp_sets.txt --epistasis-boost set-by-set set-by-all --out plink2_bad
fails $1/plink2 $2 $3 --bfile tmp_data --set tmp_sets.txt --epistasis-boost set-by-all --out plink2_bad
{
    cat tmp_sets.txt
    printf '\nsetC\ncommon_5\nEND\n'
} > tmp_three.txt
fails $1/plink2 $2 $3 --bfile tmp_data --set tmp_three.txt --epistasis-boost set-by-set --out plink2_bad

# 24. The set definitions have to outlive every bigstack reset between where
#     they are built and the scan.  Freed set memory is only overwritten once
#     the scan's own sample-sized buffers are large enough, so this needs a
#     sample count well above the other tests'.
plink --dummy 40000 600 0.1 acgt --seed 1 --make-bed --out tmp_wide > /dev/null
awk 'BEGIN{OFS="\t"} {print int((NR - 1) / 200) + 1, $2, 0, ((NR - 1) % 200) * 400000 + 1, $5, $6}' tmp_wide.bim > tmp_wide_relabeled.bim
mv tmp_wide_relabeled.bim tmp_wide.bim
{
    printf 'setA\n'
    awk 'NR <= 40 {print $2}' tmp_wide.bim
    printf 'END\n\nsetB\n'
    awk 'NR > 200 && NR <= 230 {print $2}' tmp_wide.bim
    printf 'END\n'
} > tmp_wide_sets.txt
plink --bfile tmp_wide --set tmp_wide_sets.txt --fast-epistasis boost set-by-set --epi1 1 --out plink19_wide
$1/plink2 $2 $3 --bfile tmp_wide --set tmp_wide_sets.txt --epistasis-boost set-by-set --epi1 1 --out plink2_wide
compare plink19_wide.epi.cc plink2_wide.PHENO1.epi.cc

# 21. Firth regression for the covariate-adjusted refit.  The fixture is 240
#     samples and 30 rare variants, so that many pairs have a genotype cell
#     with no cases or no controls, which logistic regression cannot fit
#     properly.  oracle.tsv holds R's penalized likelihood ratio (direct
#     maximization of the Jeffreys-penalized log-likelihood, with the
#     interaction terms held at zero for the null fit, as in logistf's test)
#     and glm()'s likelihood ratio.  'firth' uses the former everywhere,
#     'no-firth' the latter wherever it converges, and the default
#     'firth-fallback' is a mix of the two.
$1/plink2 $2 $3 --pedmap firth/data --epistasis-boost firth --epi1 1 --covar firth/cov.txt --out plink2_firth
awk -v col=3 -f cmp_firth.awk firth/oracle.tsv plink2_firth.PHENO1.epi.cc
$1/plink2 $2 $3 --pedmap firth/data --epistasis-boost no-firth --epi1 1 --covar firth/cov.txt --out plink2_nofirth
awk -v col=4 -f cmp_firth.awk firth/oracle.tsv plink2_nofirth.PHENO1.epi.cc
$1/plink2 $2 $3 --pedmap firth/data --epistasis-boost --epi1 1 --covar firth/cov.txt --out plink2_fallback
$1/plink2 $2 $3 --pedmap firth/data --epistasis-boost firth-fallback --epi1 1 --covar firth/cov.txt --out plink2_fallback2
diff plink2_fallback.PHENO1.epi.cc plink2_fallback2.PHENO1.epi.cc
awk -f firth_modes.awk plink2_firth.PHENO1.epi.cc plink2_nofirth.PHENO1.epi.cc plink2_fallback.PHENO1.epi.cc
# The summary is built from the screen, which the refit does not touch.
diff plink2_firth.PHENO1.epi.cc.summary plink2_nofirth.PHENO1.epi.cc.summary
diff plink2_fallback.PHENO1.epi.cc.summary plink2_nofirth.PHENO1.epi.cc.summary
# Results do not depend on the thread count.
$1/plink2 $2 $3 --threads 8 --pedmap firth/data --epistasis-boost firth --epi1 1 --covar firth/cov.txt --out plink2_firth_t8
diff plink2_firth.PHENO1.epi.cc plink2_firth_t8.PHENO1.epi.cc
# Without covariates there is nothing to refit, so the Firth modifiers change
# nothing.
$1/plink2 $2 $3 --pedmap firth/data --epistasis-boost --epi1 1 --out plink2_firth_nocov_default
$1/plink2 $2 $3 --pedmap firth/data --epistasis-boost firth --epi1 1 --out plink2_firth_nocov
diff plink2_firth_nocov_default.PHENO1.epi.cc plink2_firth_nocov.PHENO1.epi.cc
# The three modes are mutually exclusive, and plain --epistasis has no 'firth'.
fails $1/plink2 $2 $3 --pedmap firth/data --epistasis-boost firth no-firth --out plink2_bad
fails $1/plink2 $2 $3 --pedmap firth/data --epistasis-boost firth firth-fallback --out plink2_bad
fails $1/plink2 $2 $3 --pedmap firth/data --epistasis firth --out plink2_bad

# 25. Several case/control phenotypes in one run.  Each phenotype's report and
#     summary must be byte-identical to a single-phenotype run that selects it
#     with --pheno-name, so the phenotypes differ in which samples are missing;
#     a quantitative phenotype in the file is skipped.  Covariates and
#     --parallel are covered too.
awk 'BEGIN{OFS="\t"}
     {
       cc2 = ((NR * NR + 3 * NR) % 5 < 2) ? 2 : 1
       if (NR % 11 == 0) cc2 = -9
       cc3 = ((NR * 5) % 7 < 3) ? 2 : 1
       if (NR % 13 == 0) cc3 = -9
       print $1, $2, $6, cc2, cc3, ((NR * 13) % 17) * 0.5
     }' tmp_oc.fam > tmp_multi_body.txt
(printf '#FID\tIID\tCC1\tCC2\tCC3\tQ1\n'; cat tmp_multi_body.txt) > tmp_multi_pheno.txt
for cov in "" "--covar tmp_oc_cov.txt"
do
    $1/plink2 $2 $3 --bfile tmp_oc --pheno tmp_multi_pheno.txt --epistasis-boost --epi1 1 --epi2 0.005 $cov --out plink2_multi
    test ! -e plink2_multi.Q1.epi.cc
    for p in CC1 CC2 CC3
    do
        $1/plink2 $2 $3 --bfile tmp_oc --pheno tmp_multi_pheno.txt --pheno-name $p --epistasis-boost --epi1 1 --epi2 0.005 $cov --out plink2_single_$p
        cmp plink2_multi.$p.epi.cc plink2_single_$p.$p.epi.cc
        cmp plink2_multi.$p.epi.cc.summary plink2_single_$p.$p.epi.cc.summary
        test "$(wc -l < plink2_multi.$p.epi.cc)" -gt 1
    done
    # The phenotypes really are different analyses.
    if cmp -s plink2_multi.CC1.epi.cc plink2_multi.CC2.epi.cc; then exit 1; fi
    # --parallel jobs concatenate to the single run, for every phenotype.
    for j in 1 2 3
    do
        $1/plink2 $2 $3 --bfile tmp_oc --pheno tmp_multi_pheno.txt --epistasis-boost --epi1 1 --epi2 0.005 $cov --parallel $j 3 --out plink2_multi_par
    done
    for p in CC1 CC2 CC3
    do
        cat plink2_multi_par.$p.epi.cc.1 plink2_multi_par.$p.epi.cc.2 plink2_multi_par.$p.epi.cc.3 > tmp_multi_par_cat.txt
        cmp plink2_multi.$p.epi.cc tmp_multi_par_cat.txt
    done
done
# Set modes run per phenotype as well.
{
    printf 'setA\n'
    awk 'NR <= 20 {print $2}' tmp_oc.bim
    printf 'END\n\nsetB\n'
    awk 'NR > 10 && NR <= 20 {print $2}' tmp_oc.bim
    printf 'END\n'
} > tmp_multi_sets.txt
$1/plink2 $2 $3 --bfile tmp_oc --set tmp_multi_sets.txt --pheno tmp_multi_pheno.txt --epistasis-boost set-by-set --epi1 1 --out plink2_multi_set
for p in CC2 CC3
do
    $1/plink2 $2 $3 --bfile tmp_oc --set tmp_multi_sets.txt --pheno tmp_multi_pheno.txt --pheno-name $p --epistasis-boost set-by-set --epi1 1 --out plink2_single_set_$p
    cmp plink2_multi_set.$p.epi.cc plink2_single_set_$p.$p.epi.cc
    cmp plink2_multi_set.$p.epi.cc.summary plink2_single_set_$p.$p.epi.cc.summary
done
# Only a quantitative phenotype selected: still an error.
fails $1/plink2 $2 $3 --bfile tmp_oc --pheno tmp_multi_pheno.txt --pheno-name Q1 --epistasis-boost --out plink2_bad

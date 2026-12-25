#!/bin/bash

# --glm permutation tests ('aperm' and 'mperm='), linear and Firth.
#
# Every permutation run with the same --seed draws the same phenotype
# permutations (they come from a single random stream, independent of
# threading and batching), so a --mperm-save-all dump from a max(T) run gives
# the permutation statistics behind an adaptive run as well.
#
# Regression checks:
#   - With chrY present, permutation crashed whenever chrX used the same
#     samples and covariates as the rest of the genome (e.g. with 'sex' or
#     'no-x-sex').
#   - Linear adaptive permutation skipped the stopping check for every allele
#     of a multiallelic variant after the first one, as long as an earlier
#     allele was still active.
#   - max(T) skipped variants whose observed regression was invalid, even
#     when the failure depends on the phenotype labels (e.g. an exact fit), so
#     their permutations were missing from every permutation's maximum.
#   - Ties between a permutation statistic and the original statistic were
#     detected with exact equality, but the two are computed by different
#     code, so exact ties often differed in the last bits and counted as 0 or
#     1 instead of 1/2.  Identity permutations (--permute-within with one
#     sample per category) make every permutation statistic a tie.
#   - Permutation swapped phenotypes between males and females, which isn't
#     valid on chrX/chrY when the phenotype is associated with sex.

set -exo pipefail

plink2="$1/plink2 $2 $3"

python3 make_data.py
$plink2 --vcf tmp_data.vcf --psam tmp_data.psam --make-pgen --out tmp_data > /dev/null

covars="--covar tmp_data.psam --covar-name COV1,COV2"
# Runs --glm on phenotype(s) $2 with output prefix tmp_$1; further arguments
# are --glm modifiers, then any other flags after a "--".  (Categorical
# phenotypes such as CL are skipped by --glm.)
glm() {
    local name=$1 pheno=$2
    shift 2
    local mods=()
    while [[ $# -gt 0 && $1 != "--" ]]; do
        mods+=("$1")
        shift
    done
    [[ $# -gt 0 ]] && shift
    $plink2 --pfile tmp_data --pheno-name "$pheno" --glm perm-count "${mods[@]}" $covars --seed 11 "$@" --out "tmp_$name" > /dev/null
}

# 1. chrX with the main sample/covariate set, plus chrY.
for mod in sex no-x-sex; do
    glm lin_$mod QT $mod mperm=200 --mperm-save-all
    python3 check_perm.py report tmp_lin_$mod.QT.glm.linear.mperm.dump.all tmp_lin_$mod.QT.glm.linear.mperm
    glm lin_${mod}_a QT $mod aperm -- --aperm 5 200
    test -s tmp_lin_${mod}_a.QT.glm.linear.aperm
    glm firth_$mod CC $mod firth mperm=100 --mperm-save-all
    python3 check_perm.py report tmp_firth_$mod.CC.glm.firth.mperm.dump.all tmp_firth_$mod.CC.glm.firth.mperm
done

# 2. Adaptive permutation, replayed from a max(T) dump.  The triallelic
# variants on chr2 have effects from one or both ALT alleles.
glm adapt QT aperm -- --aperm 5 4000
allele_test_ct=$(grep -o '([0-9]* allele tests' tmp_adapt.log | tr -dc 0-9)
glm adapt_m QT mperm=4000 --mperm-save-all
python3 check_perm.py adaptive tmp_adapt_m.QT.glm.linear.mperm.dump.all tmp_adapt.QT.glm.linear.aperm "$allele_test_ct" 4000
glm fadapt CC firth aperm -- --aperm 5 1000
glm fadapt_m CC firth mperm=1000 --mperm-save-all
python3 check_perm.py adaptive tmp_fadapt_m.CC.glm.firth.mperm.dump.all tmp_fadapt.CC.glm.firth.aperm "$allele_test_ct" 1000

# 3. Ties.
glm ident QT,CL mperm=40 -- --permute-within CL
python3 check_perm.py identity tmp_ident.QT.glm.linear.mperm 40
glm fident CC,CL firth mperm=40 -- --permute-within CL
python3 check_perm.py identity tmp_fident.CC.glm.firth.mperm 40
# No covariates here: then a permutation's statistic depends only on its
# genotype x phenotype table, and near ties are exact ties.
covars=""
glm two TWO allow-no-covars mperm=1000 --mperm-save-all
python3 check_perm.py ties tmp_two.TWO.glm.linear.mperm.dump.all tmp_two.TWO.glm.linear.mperm
# Similarly for Firth regression.  Single precision must recognize the same ties
# as double precision, although statistics for the same table can differ by much
# more there when the samples are in a different order.
glm fties CC firth allow-no-covars mperm=1000
glm fties_sp CC firth single-prec-cc allow-no-covars mperm=1000
# (Slightly different small statistics may be treated as tied in single precision.)
awk 'function abs(x) { return (x < 0)? -x : x } NR == FNR { id[FNR] = $2 $5; e1[FNR] = $(NF - 1); e2[FNR] = $NF; n = FNR; next } (id[FNR] != $2 $5) || ((e1[FNR] == "NA") != ($(NF - 1) == "NA")) { bad = 1 } (FNR > 1) && ((abs(e1[FNR] - $(NF - 1)) > 2) || (abs(e2[FNR] - $NF) > 2)) { bad = 1 } END { exit (bad || (n < 2) || (FNR != n)) }' tmp_fties.CC.glm.firth.mperm tmp_fties_sp.CC.glm.firth.mperm

# 4. Label swaps between the sexes aren't exchangeable on chrX/chrY when the
# phenotype is associated with sex, so with chrX/chrY variants present,
# permutation is stratified by sex, crossed with any --permute-within
# categories.  That must match an explicit --permute-within on the
# corresponding sex-crossed category (SXC, RCS).
covars="--covar tmp_data.psam --covar-name COV1,COV2"
glm sx QT,SXC mperm=200
grep -q "stratified by sex" tmp_sx.log
glm sx_w QT,SXC mperm=200 -- --permute-within SXC
if grep -q "stratified by sex" tmp_sx_w.log; then exit 1; fi
cmp tmp_sx.QT.glm.linear.mperm tmp_sx_w.QT.glm.linear.mperm
glm fsx CC,SXC firth mperm=100
glm fsx_w CC,SXC firth mperm=100 -- --permute-within SXC
cmp tmp_fsx.CC.glm.firth.mperm tmp_fsx_w.CC.glm.firth.mperm
glm rc QT,RC mperm=200 -- --permute-within RC
glm rc_w QT,RCS mperm=200 -- --permute-within RCS
cmp tmp_rc.QT.glm.linear.mperm tmp_rc_w.QT.glm.linear.mperm
# Without chrX/chrY variants, permutation isn't stratified by sex.
glm sx_auto QT,SXC mperm=20 -- --chr 1,2
if grep -q "stratified by sex" tmp_sx_auto.log; then exit 1; fi

# 5. An exact fit has an infinite statistic (SE 0, P 0), ranked above every
# finite one.  v1 fits the phenotype exactly, and most of its permutations
# are ordinary fits; v2 is ordinary.  Enumerating the 90 distinct phenotype
# assignments (ties counting 1/2) gives v1 EMP1 = EMP2 = 1/90 = 0.0111 and v2
# EMP2 = 0.7222 (0.5667 if v1 were left out of max(T)).
printf '%s\n' "F0 I 0 0 1 3 C C C C" "F1 I 0 0 1 3 C C A C" "F2 I 0 0 1 5 A C C C" \
    "F3 I 0 0 1 5 A C A A" "F4 I 0 0 1 7 A A A C" "F5 I 0 0 1 7 A A A C" > tmp_maxtinv.ped
printf '%s\n' "1 v1 0 1000" "1 v2 0 2000" > tmp_maxtinv.map
$plink2 --pedmap tmp_maxtinv --allow-no-sex --glm allow-no-covars mperm=40000 --mperm-save-all --seed 1 --threads 1 --out tmp_maxtinv > /dev/null
awk -F '\t' 'NR == 1 { for (i = 1; i <= NF; ++i) col[$i] = i; next } $col["ID"] == "v1" { if (($col["SE"] != 0) || ($col["T_STAT"] != "inf") || ($col["P"] != 0)) exit 1; ++n } END { exit (n != 1) }' tmp_maxtinv.PHENO1.glm.linear
awk '$2 == "v1" { if (($(NF - 1) < 0.008) || ($(NF - 1) > 0.015) || ($NF < 0.008) || ($NF > 0.015)) exit 1; ++n } $2 == "v2" { if (($NF < 0.711) || ($NF > 0.733)) exit 1; ++n } END { exit (n != 2) }' tmp_maxtinv.PHENO1.glm.linear.mperm
# v1's dump column holds a statistic for every permutation; the observed one
# and the exact fits (2 of the 90 distinct assignments, so about 889
# permutations) are the most extreme possible.
awk '($2 !~ /^[0-9.e+-]+$/) || ((NR == 1) && !(($2 + 0) > 1e300)) { ++bad } ($2 + 0) > 1e300 { ++exact } END { exit (bad || (exact < 700) || (exact > 1100)) }' tmp_maxtinv.PHENO1.glm.linear.mperm.dump.all

# 6. Same as section 5 for Firth regression.  C is nearly anti-collinear
# with v1, and with --max-corr/--vif loosened, the coefficient-correlation
# check decides whether a fit is valid; for logistic regression that depends
# on the fitted weights, so v1's observed failure (INVALID_RESULT) is
# label-dependent, and 79 of its 200 permutations succeed (at least 50 are
# required here, to allow for platform-dependent rounding).
printf '%s\n' "F0 I 0 0 1 2 C C A A" "F1 I 0 0 1 1 C A A A" "F2 I 0 0 1 2 A A C A" "F3 I 0 0 1 1 C C C A" "F4 I 0 0 1 2 C A C C" "F5 I 0 0 1 1 A A A A" "F6 I 0 0 1 2 C C C A" "F7 I 0 0 1 1 C A C C" "F8 I 0 0 1 1 A A C A" "F9 I 0 0 1 1 C C C C" "F10 I 0 0 1 2 C A A A" "F11 I 0 0 1 2 A A C A" "F12 I 0 0 1 2 C C A A" "F13 I 0 0 1 1 C A C C" "F14 I 0 0 1 2 A A A A" "F15 I 0 0 1 1 C C A A" > tmp_finv.ped
printf '%s\n' "1 v1 0 1" "1 v2 0 2" > tmp_finv.map
printf '%s\n' "F0 I 0.00000" "F1 I -1.00000" "F2 I -1.99440" "F3 I -0.00280" "F4 I -1.00280" "F5 I -1.99440" "F6 I 0.00000" "F7 I -1.00560" "F8 I -2.00000" "F9 I 0.00280" "F10 I -0.99440" "F11 I -1.99440" "F12 I 0.00560" "F13 I -1.00280" "F14 I -2.00000" "F15 I 0.00560" > tmp_finv.cov
$plink2 --pedmap tmp_finv --covar tmp_finv.cov --glm firth perm-count mperm=200 --max-corr 0.9999999999 --vif 1e12 --mperm-save-all --seed 11 --threads 1 --out tmp_finv > /dev/null
awk -F '\t' 'NR == 1 { for (i = 1; i <= NF; ++i) col[$i] = i; next } $col["ID"] == "v1" && $col["TEST"] == "ADD" { if ($col["ERRCODE"] != "INVALID_RESULT") exit 1; ++n } END { exit (n != 1) }' tmp_finv.PHENO1.glm.firth
awk 'NR == 1 { if ($2 != "NA") exit 1; next } $2 != "NA" { ++fitted } END { exit (fitted < 50) }' tmp_finv.PHENO1.glm.firth.mperm.dump.all
python3 check_perm.py report tmp_finv.PHENO1.glm.firth.mperm.dump.all tmp_finv.PHENO1.glm.firth.mperm

# 7. An exact fit is classified the same way by the main regression and by
# permutations, although they round differently.  v1 fits the phenotype
# exactly.  One --permute-within category per sample makes every permutation
# the identity, so v1's statistic is the most extreme possible in every
# permutation, tying its own (EMP1_CT = EMP2_CT = 20); v2 ties itself in each
# (EMP1_CT = 20), and never has the permutation maximum (EMP2_CT = 40).
# (Previously, the main regression rejected v1's fit while the permutations
# accepted it with a finite statistic.)
printf '%s\n' "F0 I 0 0 1 3 C C C C" "F1 I 0 0 1 3 C C C A" "F2 I 0 0 1 3 C C C C" \
    "F3 I 0 0 1 3 C C C C" "F4 I 0 0 1 3 C C C A" "F5 I 0 0 1 3 C C A A" \
    "F6 I 0 0 1 3 C C C A" "F7 I 0 0 1 3 C C C A" "F8 I 0 0 1 3 C C C C" \
    "F9 I 0 0 1 3 C C A A" "F10 I 0 0 1 3 C C A A" "F11 I 0 0 1 3 C C A A" \
    "F12 I 0 0 1 4 C A C C" > tmp_exfit.ped
printf '%s\n' "1 v1 0 1" "1 v2 0 2" > tmp_exfit.map
{ echo "#FID IID CL"; awk '{ print $1, $2, "g" NR }' tmp_exfit.ped; } > tmp_exfit_cl.txt
$plink2 --pedmap tmp_exfit --pheno tmp_exfit_cl.txt --glm allow-no-covars perm-count mperm=40 --permute-within CL --mperm-save-all --seed 1 --threads 1 --out tmp_exfit > /dev/null
awk '($2 + 0) > 1e300 { ++exact } END { exit ((NR != 41) || (exact != NR)) }' tmp_exfit.PHENO1.glm.linear.mperm.dump.all
awk '$2 == "v1" { if (($(NF - 1) != 20) || ($NF != 20)) exit 1; ++n } $2 == "v2" { if (($(NF - 1) != 20) || ($NF != 40)) exit 1; ++n } END { exit (n != 2) }' tmp_exfit.PHENO1.glm.linear.mperm
# Unrestricted: enumerating the 13 distinct phenotype assignments gives v1
# EMP1 = EMP2 = 1/26 = 0.0385, and v2 EMP2 = 7/13 = 0.5385.
$plink2 --pedmap tmp_exfit --glm allow-no-covars mperm=40000 --seed 1 --threads 1 --out tmp_exfit_u > /dev/null
awk '$2 == "v1" { if (($(NF - 1) < 0.034) || ($(NF - 1) > 0.043) || ($NF < 0.034) || ($NF > 0.043)) exit 1; ++n } $2 == "v2" { if (($NF < 0.528) || ($NF > 0.549)) exit 1; ++n } END { exit (n != 2) }' tmp_exfit_u.PHENO1.glm.linear.mperm

# 8. Like section 7, but with a large rounding error in the phenotype sum of
# squares: the excluded samples' squared phenotypes are subtracted from the
# all-sample sum, and one of them is 10^8.  998 samples fit exactly; every
# identity permutation must still recognize that.
awk 'BEGIN { split("C C,A A,0 0", calls, ","); for (i = 0; i < 1001; ++i) { c = ((i < 2) || (i == 1000))? 3 : (i % 2) + 1; printf "F%d I 0 0 1 %d %s\n", i, (i == 1000)? 100000000 : 5 + (i % 2) * 2, calls[c] } }' > tmp_exmiss.ped
printf '%s\n' "1 v1 0 1" > tmp_exmiss.map
{ echo "#FID IID CL"; awk '{ print $1, $2, "g" NR }' tmp_exmiss.ped; } > tmp_exmiss_cl.txt
$plink2 --pedmap tmp_exmiss --pheno tmp_exmiss_cl.txt --glm allow-no-covars perm-count mperm=40 --permute-within CL --mperm-save-all --seed 1 --threads 1 --out tmp_exmiss > /dev/null
awk '($2 + 0) > 1e300 { ++exact } END { exit ((NR != 41) || (exact != NR)) }' tmp_exmiss.PHENO1.glm.linear.mperm.dump.all
awk '$2 == "v1" { if (($(NF - 1) != 20) || ($NF != 20)) exit 1; ++n } END { exit (n != 1) }' tmp_exmiss.PHENO1.glm.linear.mperm

# 9. Section 8 at 50000 samples, where a fixed relative rounding tolerance for
# the all-sample sums is no longer enough: it scales with sample count.
awk 'BEGIN { split("C C,A A,0 0", calls, ","); for (i = 0; i <= 50000; ++i) { c = ((i < 2) || (i == 50000))? 3 : (i % 2) + 1; printf "F%d I 0 0 1 %d %s\n", i, (i == 50000)? 16777216 : 5 + (i % 2) * 2, calls[c] } }' > tmp_exbig.ped
printf '%s\n' "1 v1 0 1" > tmp_exbig.map
{ echo "#FID IID CL"; awk '{ print $1, $2, "g" NR }' tmp_exbig.ped; } > tmp_exbig_cl.txt
$plink2 --pedmap tmp_exbig --pheno tmp_exbig_cl.txt --glm allow-no-covars perm-count mperm=20 --permute-within CL --mperm-save-all --seed 1 --threads 1 --out tmp_exbig > /dev/null
awk '($2 + 0) > 1e300 { ++exact } END { exit ((NR != 21) || (exact != NR)) }' tmp_exbig.PHENO1.glm.linear.mperm.dump.all
awk '$2 == "v1" { if (($(NF - 1) != 10) || ($NF != 10)) exit 1; ++n } END { exit (n != 1) }' tmp_exbig.PHENO1.glm.linear.mperm

# 10. Section 9 with 270000 excluded samples sharing one phenotype value: the
# rounding errors of subtracting their squared phenotypes all go the same
# way, so the rounding tolerance must grow linearly with sample count.
awk 'BEGIN { split("C C,A A,0 0", calls, ","); for (i = 0; i < 300000; ++i) { c = (i < 30000)? (i % 2) + 1 : 3; printf "F%d I 0 0 1 %s %s\n", i, (i < 30000)? 5 + (i % 2) * 2 : "1234.5", calls[c] } }' > tmp_exrep.ped
printf '%s\n' "1 v1 0 1" > tmp_exrep.map
{ echo "#FID IID CL"; awk '{ print $1, $2, "g" NR }' tmp_exrep.ped; } > tmp_exrep_cl.txt
$plink2 --pedmap tmp_exrep --pheno tmp_exrep_cl.txt --glm allow-no-covars perm-count mperm=20 --permute-within CL --mperm-save-all --seed 1 --threads 1 --out tmp_exrep > /dev/null
awk '($2 + 0) > 1e300 { ++exact } END { exit ((NR != 21) || (exact != NR)) }' tmp_exrep.PHENO1.glm.linear.mperm.dump.all
awk '$2 == "v1" { if (($(NF - 1) != 10) || ($NF != 10)) exit 1; ++n } END { exit (n != 1) }' tmp_exrep.PHENO1.glm.linear.mperm

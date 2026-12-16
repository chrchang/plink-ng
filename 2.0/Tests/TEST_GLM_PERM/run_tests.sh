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

# 4. Label swaps between the sexes aren't exchangeable on chrX/chrY when the
# phenotype is associated with sex, so a permutation test covering chrX/chrY
# warns unless the --permute-within categories separate males and females.
covars="--covar tmp_data.psam --covar-name COV1,COV2"
glm sxw QT,SXC mperm=20
grep -q "not stratified by sex" tmp_sxw.log
glm sxw_rc QT,RC mperm=20 -- --permute-within RC
grep -q "not stratified by sex" tmp_sxw_rc.log
glm sxw_sxc QT,SXC mperm=20 -- --permute-within SXC
if grep -q "not stratified by sex" tmp_sxw_sxc.log; then exit 1; fi
glm sxw_noxy QT,SXC mperm=20 -- --chr 1,2
if grep -q "not stratified by sex" tmp_sxw_noxy.log; then exit 1; fi

# 5. max(T) includes variants whose observed regression failed in a
# label-dependent way.  v1 fits the phenotype exactly (INVALID_RESULT), but
# most permutations can be fit; v2 is ordinary.  Enumerating all 720
# phenotype permutations gives v2 EMP2 = 0.7111 (ties counting 1/2), or
# 0.5667 if v1 were left out.
printf '%s\n' "F0 I 0 0 1 3 C C C C" "F1 I 0 0 1 3 C C A C" "F2 I 0 0 1 5 A C C C" \
    "F3 I 0 0 1 5 A C A A" "F4 I 0 0 1 7 A A A C" "F5 I 0 0 1 7 A A A C" > tmp_maxtinv.ped
printf '%s\n' "1 v1 0 1000" "1 v2 0 2000" > tmp_maxtinv.map
$plink2 --pedmap tmp_maxtinv --allow-no-sex --glm allow-no-covars mperm=40000 --mperm-save-all --seed 1 --threads 1 --out tmp_maxtinv > /dev/null
grep -q "INVALID_RESULT" tmp_maxtinv.PHENO1.glm.linear
awk '$2 == "v1" { if (($(NF - 1) != "NA") || ($NF != "NA")) exit 1; ++n } $2 == "v2" { if (($NF < 0.7) || ($NF > 0.722)) exit 1; ++n } END { exit (n != 2) }' tmp_maxtinv.PHENO1.glm.linear.mperm
# v1's dump column holds its permutation statistics (only the exact-fit
# permutations are NA).
awk 'NR == 1 { if ($2 != "NA") exit 1; next } $2 != "NA" { ++fitted } END { exit (fitted < 38000) }' tmp_maxtinv.PHENO1.glm.linear.mperm.dump.all

# 6. An exact fit's permutations must be classified the same way as the
# observed regression.  The main and permutation regressions compute RSS by
# different code paths, so rounding used to let exact-fit permutations of v1
# pass validity checks with huge statistics.  One --permute-within category
# per sample makes every permutation the identity: v1 is NA in every row, and
# v2 ties itself every time (EMP1_CT = EMP2_CT = 20).
printf '%s\n' "F0 I 0 0 1 5 C C C C" "F1 I 0 0 1 5 C C C A" "F2 I 0 0 1 5 C C C C" \
    "F3 I 0 0 1 6 C A A A" "F4 I 0 0 1 6 C A C A" > tmp_exfit.ped
printf '%s\n' "1 v1 0 1" "1 v2 0 2" > tmp_exfit.map
printf '%s\n' "#FID IID CL" "F0 I g0" "F1 I g1" "F2 I g2" "F3 I g3" "F4 I g4" > tmp_exfit_cl.txt
$plink2 --pedmap tmp_exfit --pheno tmp_exfit_cl.txt --glm allow-no-covars perm-count mperm=40 --permute-within CL --mperm-save-all --seed 1 --threads 1 --out tmp_exfit > /dev/null
awk '{ if ($2 != "NA") exit 1 } END { exit (NR != 41) }' tmp_exfit.PHENO1.glm.linear.mperm.dump.all
awk '$2 == "v2" { if (($(NF - 1) != 20) || ($NF != 20)) exit 1; ++n } END { exit (n != 1) }' tmp_exfit.PHENO1.glm.linear.mperm

# 7. Same as section 5 for Firth regression: v1's observed Firth fit fails
# (INVALID_RESULT), but 150 of its 500 permutations succeed and count toward
# the maxima.
printf '%s\n' "F0 I 0 0 1 1 C C C C" "F1 I 0 0 1 1 C A C A" "F2 I 0 0 1 2 A A C C" \
    "F3 I 0 0 1 2 C A C A" "F4 I 0 0 1 1 A A C C" "F5 I 0 0 1 2 A A A A" \
    "F6 I 0 0 1 1 C C C C" "F7 I 0 0 1 2 C A C C" "F8 I 0 0 1 1 A A C C" \
    "F9 I 0 0 1 2 C C A A" "F10 I 0 0 1 2 0 0 0 0" "F11 I 0 0 1 1 0 0 0 0" > tmp_finv.ped
printf '%s\n' "1 v1 0 1" "1 v2 0 2" > tmp_finv.map
printf '%s\n' "F0 I -136" "F1 I -135" "F2 I -134" "F3 I -136" "F4 I -135" "F5 I -134" \
    "F6 I -136" "F7 I -135" "F8 I -134" "F9 I -136" "F10 I -127" "F11 I -143" > tmp_finv.cov
$plink2 --pedmap tmp_finv --covar tmp_finv.cov --glm firth perm-count mperm=500 --mperm-save-all --seed 11 --threads 1 --out tmp_finv > /dev/null
grep -q "INVALID_RESULT" tmp_finv.PHENO1.glm.firth
awk 'NR == 1 { if ($2 != "NA") exit 1; next } $2 != "NA" { ++fitted } END { exit (fitted < 100) }' tmp_finv.PHENO1.glm.firth.mperm.dump.all
python3 check_perm.py report tmp_finv.PHENO1.glm.firth.mperm.dump.all tmp_finv.PHENO1.glm.firth.mperm

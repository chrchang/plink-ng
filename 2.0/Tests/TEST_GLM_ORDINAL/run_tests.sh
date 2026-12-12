#!/bin/bash

# --glm ordinal: proportional-odds (cumulative logit) regression of a
# categorical phenotype, levels in natural-sort order, one test per
# non-omitted allele.
#
# The genotype/phenotype/covariate fixture is TEST_GLM_MULTINOMIAL's (600
# samples, CAT levels alpha < beta < delta < gamma, 5 covariates, 41 variants
# incl. dosages, missing calls, chrX, and multiallelic ones), plus
# ord_extra.vcf from make_extra.awk: two variants separated in the
# proportional-odds model, and two that are not although a level is set apart.
# The ref_*.txt reference values come from oracle.R (base R + MASS), whose
# outputs are committed.

set -exo pipefail

plink2="$1/plink2 $2 $3"
fixture=../TEST_GLM_MULTINOMIAL

$plink2 --vcf $fixture/mn.vcf.gz dosage=DS --update-sex $fixture/sex.txt --make-pgen --out tmp_data > /dev/null
$plink2 --vcf $fixture/mn_multi.vcf.gz --update-sex $fixture/sex.txt --make-pgen --out tmp_multi > /dev/null
awk -f make_extra.awk $fixture/pheno.txt > tmp_extra.vcf
cmp tmp_extra.vcf ord_extra.vcf
$plink2 --vcf ord_extra.vcf --update-sex $fixture/sex.txt --make-pgen --out tmp_extra > /dev/null

# Runs --glm on the three filesets and concatenates the reports.
# $1: output name.  Remaining arguments: phenotype/covariate/--glm arguments.
run_all() {
    out=$1
    shift
    for fs in data multi extra; do
        $plink2 --pfile tmp_$fs "$@" --out ${out}_$fs > /dev/null
    done
    cat ${out}_data.*.glm.ordinal > $out.txt
    tail -n +2 ${out}_multi.*.glm.ordinal >> $out.txt
    tail -n +2 ${out}_extra.*.glm.ordinal >> $out.txt
}

# 1. Every model and test, with coefficients, against oracle.R.
for model in add dominant recessive hetonly genotypic hethom; do
    modifier=$model
    if [ $model = add ]; then
        modifier=""
    fi
    for t in lrt score wald; do
        run_all tmp_${model}_$t --pheno $fixture/pheno.txt --pheno-name CAT --covar $fixture/covar.txt --glm ordinal=$t omit-ref $modifier cols=+beta
        awk -v stat=$(echo $t | tr a-z A-Z) -f compare.awk ref_$model.txt tmp_${model}_$t.txt
    done
done
# The default test is the likelihood ratio test, and the level order is
# logged.
$plink2 --pfile tmp_data --pheno $fixture/pheno.txt --pheno-name CAT --covar $fixture/covar.txt --glm ordinal omit-ref cols=+beta --out tmp_default > /dev/null
cmp tmp_default.CAT.glm.ordinal tmp_add_lrt_data.CAT.glm.ordinal
grep -q "level order (lowest first): alpha, beta, delta, gamma\." tmp_default.log

# 2. Separation follows the proportional-odds rule: osep_top and osep_bottom
#    are separated, omid and omid_top (and TEST_GLM_MULTINOMIAL's sep1, which
#    sets one level apart) are not.
awk -F '\t' '$3 ~ /^osep_/ { if ($NF != "SEPARATION,ALT1" && $NF != "SEPARATION,REF") { print $3 ": " $NF; exit 1 }; ++sep_ct }
             $3 == "omid" || $3 == "omid_top" || $3 == "sep1" { if ($NF != ".") { print $3 ": " $NF; exit 1 }; ++ok_ct }
             END { if (sep_ct != 2 || ok_ct != 3) { print "separation fixture rows missing"; exit 1 } }' tmp_add_lrt.txt

# 3. Without covariates (chrX still gets the sex covariate).
run_all tmp_nocovar --pheno $fixture/pheno.txt --pheno-name CAT --glm ordinal omit-ref allow-no-covars cols=+beta
awk -v stat=LRT -f compare.awk ref_add_nocovar.txt tmp_nocovar.txt

# 4. Coefficients are reported like --glm logistic's: by default, the odds
#    ratio exp(BETA), with LOG(OR)_SE = SE and confidence bounds
#    exp(BETA -/+ z SE).
$plink2 --pfile tmp_data --pheno $fixture/pheno.txt --pheno-name CAT --covar $fixture/covar.txt --glm ordinal omit-ref --ci 0.95 --out tmp_or > /dev/null
$plink2 --pfile tmp_data --pheno $fixture/pheno.txt --pheno-name CAT --covar $fixture/covar.txt --glm ordinal omit-ref cols=+beta --ci 0.95 --out tmp_beta > /dev/null
awk -F '\t' 'FNR == 1 { ++f; for (i = 1; i <= NF; ++i) { c[f, $i] = i }; next }
             f == 1 { beta[$3] = $c[1, "BETA"]; se[$3] = $c[1, "SE"]; next }
             {
               b = beta[$3]
               if (b == "NA") { if ($c[2, "OR"] != "NA") { print $3 ": OR should be NA"; exit 1 }; next }
               s = se[$3]
               if ($c[2, "LOG(OR)_SE"] != s) { print $3 ": SE mismatch"; exit 1 }
               want["OR"] = exp(b); want["L95"] = exp(b - 1.959964 * s); want["U95"] = exp(b + 1.959964 * s)
               for (k in want) {
                 d = $c[2, k] - want[k]
                 if (d * d > (2e-5 * want[k]) ^ 2) { print $3 ": " k " " $c[2, k] ", expected " want[k]; exit 1 }
               }
             }' tmp_beta.CAT.glm.ordinal tmp_or.CAT.glm.ordinal

# 5. With two levels, the model is ordinary logistic regression of the higher
#    level: CAT2's levels are hi < lo, and logit P(y = lo) = -theta + x'beta,
#    so with lo as the case, the coefficient, its standard error, and the
#    Wald statistic must match --glm's.  (No variant with a missing call: see
#    TEST_GLM_MULTINOMIAL part 5.)
awk 'NR == 1 { print "#IID\tLO"; next } { print $1 "\t" (($5 == "lo")? 2 : 1) }' $fixture/pheno.txt > tmp_lo.txt
$plink2 --pfile tmp_data --geno 0 --pheno tmp_lo.txt --pheno-name LO --covar $fixture/covar.txt --glm no-firth omit-ref hide-covar cols=+beta --out tmp_logistic > /dev/null
$plink2 --pfile tmp_data --geno 0 --pheno $fixture/pheno.txt --pheno-name CAT2 --covar $fixture/covar.txt --glm ordinal=wald omit-ref cols=+beta --out tmp_two_levels > /dev/null
awk -F '\t' 'FNR == 1 { ++f; for (i = 1; i <= NF; ++i) { c[f, $i] = i }; next }
             f == 1 { beta[$3] = $c[1, "BETA"]; se[$3] = $c[1, "SE"]; z[$3] = $c[1, "Z_STAT"]; next }
             {
               ++ct
               if ($c[2, "ERRCODE"] != ".") { if (z[$3] != "NA") { print $3 ": unexpected error"; exit 1 }; next }
               if ((beta[$3] - $c[2, "BETA"]) ^ 2 > (2e-5 * beta[$3]) ^ 2 + 1e-12) { print $3 ": BETA " $c[2, "BETA"] ", expected " beta[$3]; exit 1 }
               if ((se[$3] - $c[2, "SE"]) ^ 2 > (2e-5 * se[$3]) ^ 2) { print $3 ": SE " $c[2, "SE"] ", expected " se[$3]; exit 1 }
               if ((z[$3] ^ 2 - $c[2, "CHISQ"]) ^ 2 > (4e-5 * z[$3] ^ 2) ^ 2 + 1e-12) { print $3 ": CHISQ " $c[2, "CHISQ"] ", expected " z[$3] ^ 2; exit 1 }
             }
             END { if (!ct) { print "no rows compared"; exit 1 } }' tmp_logistic.LO.glm.logistic tmp_two_levels.CAT2.glm.ordinal

# 6. Results do not depend on the thread count.  (Without $2/$3, which may
#    set --threads themselves.)
for th in 1 3; do
    $1/plink2 --threads $th --pfile tmp_data --pheno $fixture/pheno.txt --pheno-name CAT --covar $fixture/covar.txt --glm ordinal omit-ref cols=+beta --out tmp_threads$th > /dev/null
    cmp tmp_threads$th.CAT.glm.ordinal tmp_add_lrt_data.CAT.glm.ordinal
    $1/plink2 --threads $th --pfile tmp_multi --pheno $fixture/pheno.txt --pheno-name CAT --covar $fixture/covar.txt --glm ordinal=lrt omit-ref genotypic cols=+beta --out tmp_threads${th}_multi > /dev/null
    cmp tmp_threads${th}_multi.CAT.glm.ordinal tmp_genotypic_lrt_multi.CAT.glm.ordinal
done

# 7. --adjust reports every row with a valid statistic.
$plink2 --pfile tmp_data --pheno $fixture/pheno.txt --pheno-name CAT --covar $fixture/covar.txt --glm ordinal --adjust --out tmp_adjust > /dev/null
test "$(tail -n +2 tmp_adjust.CAT.glm.ordinal.adjusted | wc -l)" -eq "$(awk -F '\t' 'NR > 1 && $NF == "."' tmp_adjust.CAT.glm.ordinal | wc -l)"

# 8. Conflicting and unsupported modifiers are rejected.
for bad in "multinomial ordinal" "ordinal multinomial-ref=beta" "ordinal interaction" "ordinal=lrt multinomial=wald" "ordinal=bogus"; do
    if $plink2 --pfile tmp_data --pheno $fixture/pheno.txt --pheno-name CAT --covar $fixture/covar.txt --glm $bad --out tmp_bad > /dev/null 2>&1; then
        echo "'--glm $bad' should have been rejected"
        exit 1
    fi
done

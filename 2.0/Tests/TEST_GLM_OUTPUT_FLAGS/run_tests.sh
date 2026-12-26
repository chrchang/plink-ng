#!/bin/bash

# --glm output and multicollinearity flags with no other test coverage:
# --ci, --vif, --max-corr, --perm-format, --perm-count, and --mperm-save.
# Also linear regression's design-only coefficient-correlation ERRCODE.

set -exo pipefail

plink2="$1/plink2 $2 $3"

python3 make_data.py
$plink2 --vcf tmp_data.vcf --psam tmp_data.psam --make-pgen --out tmp_data > /dev/null

# --ci: normal-approximation intervals for linear, logistic, and Firth.
for ci in 0.9 0.95; do
    pct=$(python3 -c "print(round(100 * $ci))")
    $plink2 --pfile tmp_data --pheno-name QT,CC --covar-name C1 --glm --ci $ci --out tmp_ci$pct > /dev/null
    python3 check_glm_out.py ci tmp_ci$pct.QT.glm.linear $ci
    python3 check_glm_out.py ci tmp_ci$pct.CC.glm.logistic.hybrid $ci
    $plink2 --pfile tmp_data --pheno-name CC --covar-name C1 --glm firth --ci $ci --out tmp_cif$pct > /dev/null
    python3 check_glm_out.py ci tmp_cif$pct.CC.glm.firth $ci
done
# No CI columns without --ci.
$plink2 --pfile tmp_data --pheno-name QT --covar-name C1 --glm --out tmp_noci > /dev/null
if head -n 1 tmp_noci.QT.glm.linear | grep -q 'L95'; then
    exit 1
fi
for bad in 0.005 1 1.5; do
    if $plink2 --pfile tmp_data --pheno-name QT --covar-name C1 --glm --ci $bad --out tmp_cibad > /dev/null 2>&1; then
        exit 1
    fi
done

# Per-variant checks: v2 and C5 have correlation r (about 0.993), and with
# just those two predictors, VIF = 1 / (1 - r^2) (about 74).  Thresholds
# just below and above r and the VIF bracket the result.  The correlation
# check comes first.
read -r r vif < <(python3 check_glm_out.py corr tmp_data.psam tmp_data.vcf v2 C5)
vif_lo=$(python3 -c "print($vif * 0.999)")
vif_hi=$(python3 -c "print($vif * 1.001)")
r_lo=$(python3 -c "print($r - 0.0001)")
r_hi=$(python3 -c "print($r + 0.0001)")
# $1: expected v2 ERRCODE; $2: phenotype; remaining args: extra flags.
check_v2_errcode() {
    local expected=$1
    local pheno=$2
    shift 2
    $plink2 --pfile tmp_data --pheno-name $pheno --covar-name C5 "$@" --out tmp_vc > /dev/null
    local fname
    fname=$(ls tmp_vc.$pheno.glm.*)
    # Every other variant is unaffected.
    test "$(awk -F '\t' 'NR > 1 {print $3 ":" $NF}' "$fname" | tr '\n' ' ')" = "v1:. v2:$expected v3:. v4:. v5:. v6:. "
    rm -f tmp_vc.*
}
for glm in "--glm hide-covar" "--glm hide-covar firth"; do
    pheno=QT
    [[ $glm == *firth ]] && pheno=CC
    check_v2_errcode VIF_TOO_HIGH $pheno $glm
    check_v2_errcode VIF_TOO_HIGH $pheno $glm --vif "$vif_lo"
    check_v2_errcode . $pheno $glm --vif "$vif_hi"
    check_v2_errcode CORR_TOO_HIGH $pheno $glm --vif "$vif_hi" --max-corr "$r_lo"
    check_v2_errcode . $pheno $glm --vif "$vif_hi" --max-corr "$r_hi"
    check_v2_errcode VIF_TOO_HIGH $pheno $glm --vif "$vif_lo" --max-corr "$r_hi"
done
# Logistic regression doesn't skip the VIF check either.
check_v2_errcode VIF_TOO_HIGH CC --glm hide-covar
check_v2_errcode . CC --glm hide-covar --vif "$vif_hi"

# Covariate-only checks happen before any regression, and are fatal.  C1
# and C2 have VIF about 131 and correlation about 0.996.
glm_c1c2() {
    $plink2 --pfile tmp_data --pheno-name QT --covar-name C1,C2 --glm "$@" --out tmp_c1c2 > /dev/null 2>&1
}
if glm_c1c2; then
    exit 1
fi
grep -q 'VIF_TOO_HIGH' tmp_c1c2.log
glm_c1c2 --vif 200
if glm_c1c2 --vif 200 --max-corr 0.99; then
    exit 1
fi
grep -q 'CORR_TOO_HIGH' tmp_c1c2.log

# With those checks loosened, two nearly anti-collinear covariates make their
# coefficient estimates almost perfectly correlated.  Linear regression's
# check for that depends only on the design matrix, and has its own ERRCODE.
awk 'BEGIN { for (i = 0; i < 40; ++i) printf "F%d I 0 0 1 %g %s\n", i, (i * 37) % 11 + 1, ((i * 13) % 3 == 0)? "C C" : (((i * 13) % 3 == 1)? "C A" : "A A") }' > tmp_cc.ped
printf '%s\n' "1 v1 0 1" > tmp_cc.map
awk 'BEGIN { print "#FID IID C1 C2"; for (i = 0; i < 40; ++i) { c1 = (i * 17) % 23 + 1; printf "F%d I %d %.4f\n", i, c1, -c1 + 0.0001 * ((i * 7) % 5 - 2) } }' > tmp_cc.cov
$plink2 --pedmap tmp_cc --covar tmp_cc.cov --glm --vif 1e12 --max-corr 0.9999999999 --out tmp_cc > /dev/null
awk 'NR > 1 { if ($NF != "COEF_CORR_TOO_HIGH") exit 1; ++n } END { exit (n != 3) }' tmp_cc.PHENO1.glm.linear

# The intercept is exempt from that check.  With 'intercept', covariates aren't
# centered, so a covariate with a large negative mean has a coefficient estimate
# almost perfectly correlated with the intercept's.  Results must match those
# with a large positive mean.  (Single-precision logistic regression isn't
# accurate with this covariate, so we just check that there's a result.)
awk 'BEGIN { print "#FID IID QT CC"; for (i = 0; i < 40; ++i) printf "F%d I %g %d\n", i, (i * 37) % 11 + 1, 1 + ((i * 29) % 7 < 3) }' > tmp_ic_y.txt
for sign in - ""; do
    awk -v sign="$sign" 'BEGIN { print "#FID IID C1"; for (i = 0; i < 40; ++i) printf "F%d I %d\n", i, sign 3000 + (i * 17) % 23 }' > tmp_ic$sign.cov
    for mode in "no-firth" "firth" "no-firth single-prec-cc" "firth mperm=10"; do
        $plink2 --pedmap tmp_cc --pheno tmp_ic_y.txt --covar tmp_ic$sign.cov --glm intercept $mode --seed 1 --out tmp_ic$sign > /dev/null
        for f in tmp_ic$sign.QT.glm.linear tmp_ic$sign.CC.glm.*[ch]; do
            # skip the intercept, which is supposed to change
            awk -v mode="$mode" 'NR == 1 { for (i = 1; i <= NF; ++i) col[$i] = i; next } $col["TEST"] != "INTERCEPT" { print mode, $col["TEST"], $col["P"], $NF }' $f
        done
        rm -f tmp_ic$sign.*.glm.*
    done > tmp_ic$sign.txt
done
cat tmp_ic-.txt
awk '($(NF - 1) == "NA") || (($NF != ".") && !/single-prec-cc/) { exit 1 } END { exit (NR != 16) }' tmp_ic-.txt
paste -d ' ' tmp_ic-.txt tmp_ic.txt | awk '!/single-prec-cc/ { ++n; h = NF / 2; p1 = $(h - 1); p2 = $(NF - 1); d = p1 - p2; if (($(h - 2) != $(NF - 2)) || (d > 0.001) || (d < -0.001)) { print "mismatch: " $0; bad = 1 } } END { exit (bad || (n != 12)) }'

# Exact fits.  GENO = 5 + G/2 + C fits exactly, and the genotype explains
# part of it: BETA is reported with SE 0, an infinite T_STAT, and P 0.
# COV = 3 + 2C is already fit exactly by the covariate, so the genotype's
# statistic is 0/0: INVALID_RESULT.
awk 'BEGIN { split("C C,C A,A A", calls, ","); for (i = 0; i < 30; ++i) printf "F%d I 0 0 1 -9 %s\n", i, calls[i % 3 + 1] }' > tmp_ex.ped
printf '%s\n' "1 v1 0 1" > tmp_ex.map
awk 'BEGIN { print "#FID IID C GENO COV"; for (i = 0; i < 30; ++i) { c = (i * 7) % 5; printf "F%d I %d %g %d\n", i, c, 5 + 0.5 * (i % 3) + c, 3 + 2 * c } }' > tmp_ex.txt
$plink2 --pedmap tmp_ex --pheno tmp_ex.txt --pheno-name GENO,COV --covar tmp_ex.txt --covar-name C --glm hide-covar --out tmp_ex > /dev/null
awk -F '\t' 'NR == 1 { for (i = 1; i <= NF; ++i) col[$i] = i; next } { if (($col["BETA"] != 0.5) || ($col["SE"] != 0) || ($col["T_STAT"] != "inf") || ($col["P"] != 0) || ($col["ERRCODE"] != ".")) exit 1; ++n } END { exit (n != 1) }' tmp_ex.GENO.glm.linear
awk 'NR > 1 { if ($NF != "INVALID_RESULT") exit 1; ++n } END { exit (n != 1) }' tmp_ex.COV.glm.linear

# An intercept whose true value is 0 has a 0/0 statistic in an exact fit
# (this used to hang).
printf '%s\n' "F0 I 0 0 1 0 C C" "F1 I 0 0 1 4 A A" "F2 I 0 0 1 0 C C" "F3 I 0 0 1 4 A A" "F4 I 0 0 1 0 C C" "F5 I 0 0 1 4 A A" "F6 I 0 0 1 0 C C" "F7 I 0 0 1 4 A A" "F8 I 0 0 1 0 C C" "F9 I 0 0 1 4 A A" > tmp_exi.ped
printf '%s\n' "1 v1 0 1" > tmp_exi.map
$plink2 --pedmap tmp_exi --glm allow-no-covars intercept --out tmp_exi > /dev/null
awk -F '\t' 'NR == 1 { for (i = 1; i <= NF; ++i) col[$i] = i; next } $col["TEST"] == "INTERCEPT" { if ($col["ERRCODE"] != "INVALID_RESULT") exit 1; ++n } $col["TEST"] == "ADD" { if (($col["T_STAT"] != "inf") || ($col["P"] != 0)) exit 1; ++n } END { exit (n != 2) }' tmp_exi.PHENO1.glm.linear

# Fits with modest residual variance are not exact fits, even when the
# phenotype is large relative to it: a large covariate effect (RSS 8), or a
# huge phenotype value on a sample whose genotype is missing.
printf '%s\n' "F0 I 0 0 1 -9 C C" "F1 I 0 0 1 -9 C C" "F2 I 0 0 1 -9 C C" "F3 I 0 0 1 -9 C C" "F4 I 0 0 1 -9 A A" "F5 I 0 0 1 -9 A A" "F6 I 0 0 1 -9 A A" "F7 I 0 0 1 -9 A A" > tmp_nex.ped
printf '%s\n' "1 v1 0 1" > tmp_nex.map
printf '%s\n' "#FID IID Y" "F0 I -32764" "F1 I -32762" "F2 I 32772" "F3 I 32774" "F4 I -32760" "F5 I -32758" "F6 I 32776" "F7 I 32778" > tmp_nex_y.txt
printf '%s\n' "#FID IID X" "F0 I -1" "F1 I -1" "F2 I 1" "F3 I 1" "F4 I -1" "F5 I -1" "F6 I 1" "F7 I 1" > tmp_nex_c.txt
$plink2 --pedmap tmp_nex --pheno tmp_nex_y.txt --covar tmp_nex_c.txt --glm hide-covar --out tmp_nex > /dev/null
awk -F '\t' 'NR == 1 { for (i = 1; i <= NF; ++i) col[$i] = i; next } { if (($col["SE"] - 0.447214 > 1e-6) || (0.447214 - $col["SE"] > 1e-6)) exit 1; ++n } END { exit (n != 1) }' tmp_nex.Y.glm.linear
printf '%s\n' "F0 I 0 0 1 -9 C C" "F1 I 0 0 1 -9 C C" "F2 I 0 0 1 -9 C C" "F3 I 0 0 1 -9 C C" "F4 I 0 0 1 -9 A A" "F5 I 0 0 1 -9 A A" "F6 I 0 0 1 -9 A A" "F7 I 0 0 1 -9 A A" "F8 I 0 0 1 -9 0 0" > tmp_nex9.ped
cp tmp_nex.map tmp_nex9.map
for excluded_pheno in 67108864 154618822663; do
    printf '%s\n' "#FID IID Y" "F0 I 4" "F1 I 6" "F2 I 4" "F3 I 6" "F4 I 8" "F5 I 10" "F6 I 8" "F7 I 10" "F8 I $excluded_pheno" > tmp_nex9_y.txt
    $plink2 --pedmap tmp_nex9 --pheno tmp_nex9_y.txt --glm allow-no-covars --out tmp_nex9 > /dev/null
    awk -F '\t' 'NR == 1 { for (i = 1; i <= NF; ++i) col[$i] = i; next } { if (($col["SE"] - 0.408248 > 1e-6) || (0.408248 - $col["SE"] > 1e-6)) exit 1; ++n } END { exit (n != 1) }' tmp_nex9.Y.glm.linear
done

# The coefficient-correlation check depends only on the design matrix, so it
# still applies to exact fits.
printf '%s\n' "#FID IID Y" "F0 I 3" "F1 I 3" "F2 I 3" "F3 I 3" "F4 I 5" "F5 I 5" "F6 I 5" "F7 I 5" > tmp_excc_y.txt
printf '%s\n' "#FID IID C" "F0 I -0.003" "F1 I 0.003" "F2 I -0.003" "F3 I 0.003" "F4 I -2.003" "F5 I -1.997" "F6 I -2.003" "F7 I -1.997" > tmp_excc_c.txt
$plink2 --pedmap tmp_nex --pheno tmp_excc_y.txt --covar tmp_excc_c.txt --glm hide-covar --vif 1e12 --max-corr 0.9999999999 --out tmp_excc > /dev/null
awk 'NR > 1 { if ($NF != "COEF_CORR_TOO_HIGH") exit 1; ++n } END { exit (n != 1) }' tmp_excc.Y.glm.linear

# --adjust with p = 0: all exact fits, and a mix of exact and ordinary fits.
# p = 0 stays 0 after genomic control, and the GC column must be finite.
# (With only exact fits, the median p-value is 0, so lambda is infinite.)
awk 'BEGIN { split("C C,C A,A A", calls, ","); for (i = 0; i < 30; ++i) printf "F%d I 0 0 1 -9 %s %s %s\n", i, calls[i % 3 + 1], calls[(2 * i) % 3 + 1], calls[int(i / 3) % 3 + 1] }' > tmp_exa.ped
printf '%s\n' "1 v1 0 1" "1 v2 0 2" "1 v3 0 3" > tmp_exa.map
awk 'BEGIN { print "#FID IID Y"; for (i = 0; i < 30; ++i) printf "F%d I %g\n", i, 1 + 2 * (i % 3) }' > tmp_exa.txt
for snps in "--snp v1" ""; do
    $plink2 --pedmap tmp_exa --pheno tmp_exa.txt $snps --glm allow-no-covars --adjust --out tmp_exa > /dev/null
    if [ -n "$snps" ]; then
        grep -q 'lambda (based on median chisq) = inf' tmp_exa.log
        grep -q 'median chisq is infinite' tmp_exa.log
    else
        grep -q 'lambda (based on median chisq) = [0-9]' tmp_exa.log
    fi
    awk -F '\t' 'NR == 1 { for (i = 1; i <= NF; ++i) col[$i] = i; next } { if (($col["GC"] !~ /^[0-9.e+-]+$/) || ($col["GC"] ~ /n/)) exit 1 } $2 == "v1" { if (($col["UNADJ"] != 0) || ($col["GC"] != 0) || ($col["BONF"] != 0)) exit 1 }' tmp_exa.Y.glm.linear.adjusted
done
# p = 0 must stay the most significant result after genomic control, even
# next to a finite p-value too small for a double (v2, p ~ 4e-1049); and the
# GC-ordered --pfilter must keep both.
awk 'BEGIN { split("C C,C A,A A", calls, ","); for (i = 0; i < 1000; ++i) { g1 = (i % 2) * 2; g2 = (i < 2)? 2 - g1 : g1; g3 = (int(i / 2) % 2) * 2; printf "F%d I 0 0 1 -9 %s %s %s\n", i, calls[g1 + 1], calls[g2 + 1], calls[g3 + 1] } }' > tmp_exg.ped
printf '%s\n' "1 v1 0 1" "1 v2 0 2" "1 v3 0 3" > tmp_exg.map
awk 'BEGIN { print "#FID IID Y"; for (i = 0; i < 1000; ++i) printf "F%d I %d\n", i, 3 + (i % 2) * 2 }' > tmp_exg.txt
$plink2 --pedmap tmp_exg --pheno tmp_exg.txt --glm allow-no-covars --adjust gc --pfilter 0.55 --out tmp_exg > /dev/null
awk -F '\t' 'NR == 1 { for (i = 1; i <= NF; ++i) col[$i] = i; next } $2 == "v1" { if ($col["GC"] != 0) exit 1; ++n } $2 == "v2" { if (!(($col["GC"] + 0) > 0)) exit 1; ++n } END { exit (n != 2) }' tmp_exg.Y.glm.linear.adjusted

# Invalid values, and use without --glm.
for flags in "--glm --vif 0.5" "--glm --max-corr 1.5" "--glm --max-corr -0.1" "--freq --vif 100" "--freq --max-corr 0.9"; do
    if $plink2 --pfile tmp_data --pheno-name QT --covar-name C1 $flags --out tmp_bad > /dev/null 2>&1; then
        exit 1
    fi
done

# Permutation output.  Every run with the same --seed draws the same
# permutations.
perm_run() {
    local out=$1
    shift
    $plink2 --pfile tmp_data --pheno-name QT --covar-name C1 --seed 3 "$@" --out $out > /dev/null
}
perm_run tmp_m --glm mperm=50
head -n 1 tmp_m.QT.glm.linear.mperm | diff - <(printf '#CHROM\tID\tREF\tALT\tA1\tOMITTED\tEMP1\tEMP2\n')
perm_run tmp_mc --glm mperm=50 --perm-format counts
head -n 1 tmp_mc.QT.glm.linear.mperm | diff - <(printf '#CHROM\tID\tREF\tALT\tA1\tOMITTED\tEMP1_CT\tEMP2_CT\n')
python3 check_glm_out.py counts tmp_mc.QT.glm.linear.mperm tmp_m.QT.glm.linear.mperm 50
# --perm-count is an alias for '--perm-format counts'.
perm_run tmp_mc2 --glm mperm=50 --perm-count
diff tmp_mc.QT.glm.linear.mperm tmp_mc2.QT.glm.linear.mperm

# 'zs' and cols=.
perm_run tmp_mz --glm mperm=50 --perm-format zs cols=pos,alt1,omitted
perm_run tmp_mz2 --glm mperm=50 --perm-format cols=pos,alt1,omitted
zstd -dc tmp_mz.QT.glm.linear.mperm.zst | diff - tmp_mz2.QT.glm.linear.mperm
head -n 1 tmp_mz2.QT.glm.linear.mperm | diff - <(printf '#POS\tID\tALT1\tA1\tOMITTED\tEMP1\tEMP2\n')
diff <(cut -f 6- tmp_mz2.QT.glm.linear.mperm) <(cut -f 7- tmp_m.QT.glm.linear.mperm)
perm_run tmp_mp --glm mperm=50 --perm-format counts cols=chrom,ref,alt,provref
head -n 1 tmp_mp.QT.glm.linear.mperm | diff - <(printf '#CHROM\tID\tREF\tALT\tPROVISIONAL_REF?\tA1\tEMP1_CT\tEMP2_CT\n')
test "$(tail -n +2 tmp_mp.QT.glm.linear.mperm | cut -f 5 | sort -u)" = "N"
for flags in "--perm-format counts --perm-format zs" "--perm-format cols=chrom cols=pos" "--perm-format bad"; do
    if perm_run tmp_pbad --glm mperm=50 $flags 2> /dev/null; then
        exit 1
    fi
done

# Adaptive permutation: PERM_CT varies, and EMP1 = (EMP1_CT+1)/(PERM_CT+1).
perm_run tmp_a --glm aperm --aperm 10 200
perm_run tmp_ac --glm aperm --aperm 10 200 --perm-format counts
head -n 1 tmp_ac.QT.glm.linear.aperm | diff - <(printf '#CHROM\tID\tREF\tALT\tA1\tOMITTED\tEMP1_CT\tPERM_CT\n')
diff <(cut -f 8 tmp_a.QT.glm.linear.aperm) <(cut -f 8 tmp_ac.QT.glm.linear.aperm)
python3 check_glm_out.py counts tmp_ac.QT.glm.linear.aperm tmp_a.QT.glm.linear.aperm col

# --mperm-save writes just the per-permutation maximum statistics, which
# match the maxima of the --mperm-save-all statistics.
perm_run tmp_ms --glm mperm=50 --mperm-save --perm-count
test -s tmp_ms.QT.glm.linear.mperm.dump.best
test ! -e tmp_ms.QT.glm.linear.mperm.dump.all
perm_run tmp_msa --glm mperm=50 --mperm-save-all --perm-count
test ! -e tmp_msa.QT.glm.linear.mperm.dump.best
test "$(wc -l < tmp_ms.QT.glm.linear.mperm.dump.best)" -eq 51
python3 check_glm_out.py dump tmp_msa.QT.glm.linear.mperm.dump.all tmp_ms.QT.glm.linear.mperm.dump.best tmp_ms.QT.glm.linear.mperm
perm_run tmp_msb --glm mperm=50 --mperm-save --mperm-save-all
diff tmp_ms.QT.glm.linear.mperm.dump.best tmp_msb.QT.glm.linear.mperm.dump.best
diff tmp_msa.QT.glm.linear.mperm.dump.all tmp_msb.QT.glm.linear.mperm.dump.all

# Linear-regression precision with a small phenotype spread next to a distant
# excluded sample: phenotypes 0, 1e-3, 2e-3 on genotyped samples, and 1000 on
# an ungenotyped one.  The phenotype is centered over all samples, so RSS
# (y'y - (X'y)'b) suffers cancellation; t must still be sqrt(3) to the
# printed precision.  (It was 1.73194, from a fit just above the old
# recomputation threshold.)
printf '%s\n' "F0 I 0 0 1 0 A A" "F1 I 0 0 1 0.001 A C" "F2 I 0 0 1 0.002 A C" "F3 I 0 0 1 1000 0 0" > tmp_spread.ped
printf '%s\n' "1 v1 0 1" > tmp_spread.map
$plink2 --pedmap tmp_spread --glm allow-no-covars --out tmp_spread > /dev/null
awk -F '\t' 'NR == 1 { for (i = 1; i <= NF; ++i) col[$i] = i; next } { if ($col["T_STAT"] != 1.73205) exit 1; ++n } END { exit (n != 1) }' tmp_spread.PHENO1.glm.linear

# qt-residualize when the covariates explain the phenotype exactly
# (Y = 5 + 2X): the residualized phenotype is rounding error, and must not be
# treated as real variation (it gave t = -21.4, P = 3e-29 at 60 samples).
# Like the ordinary regression, it's INVALID_RESULT, with permutations
# skipped.  Control: genuine +/-1 residuals give the same t and P, and the
# same permutation statistics, at phenotype scales 1, 1e-9 and 1e-30.
for n in 12 60; do
    awk -v n=$n 'BEGIN { split("A A,A C,C C", c, ","); for (i = 0; i < n; ++i) printf "F%d I 0 0 1 %d %s\n", i, 5 + 2 * i, c[int(3 * i / n) + 1] }' > tmp_qtr.ped
    printf '%s\n' "1 v1 0 1" > tmp_qtr.map
    { echo "#FID IID X"; awk '{ print $1, $2, NR - 1 }' tmp_qtr.ped; } > tmp_qtr.cov
    for m in "" permute-qt-residuals; do
        $plink2 --pedmap tmp_qtr --covar tmp_qtr.cov --glm hide-covar qt-residualize $m mperm=20 --seed 1 --out tmp_qtr > /dev/null
        awk -F '\t' 'NR == 1 { for (i = 1; i <= NF; ++i) col[$i] = i; next } ($col["ERRCODE"] == "INVALID_RESULT") && ($col["P"] == "NA") { ++n } END { exit ((NR != 2) || (n != 1)) }' tmp_qtr.PHENO1.glm.linear
    done
done
for sc in 1 1e-9 1e-30; do
    { echo "#FID IID Y"; awk -v sc=$sc '{ printf "%s %s %.17g\n", $1, $2, (5 + 2 * (NR - 1) + (((NR - 1) % 2)? 1 : -1)) * sc }' tmp_qtr.ped; } > tmp_qtr_y.txt
    for m in "" permute-qt-residuals; do
        $plink2 --pedmap tmp_qtr --pheno tmp_qtr_y.txt --covar tmp_qtr.cov --glm hide-covar qt-residualize $m mperm=20 --mperm-save-all --seed 1 --out tmp_qtr_${sc}_${m:-p} > /dev/null
        awk -F '\t' 'NR == 1 { for (i = 1; i <= NF; ++i) col[$i] = i; next } ($col["ERRCODE"] == ".") && ($col["T_STAT"] == -0.207496) { ++n } END { exit ((NR != 2) || (n != 1)) }' tmp_qtr_${sc}_${m:-p}.Y.glm.linear
        cmp tmp_qtr_1_${m:-p}.Y.glm.linear.mperm.dump.all tmp_qtr_${sc}_${m:-p}.Y.glm.linear.mperm.dump.all
    done
done
# Same, but the exact covariate fit only holds on the variant's genotyped
# samples: a 61st sample (missing genotype; X at the covariate mean, Y off
# the line) shifts the intercept, so all 60 genotyped samples share one
# nonzero residual and the genotype test has nothing left to explain (it gave
# t = -19.1, P = 1e-26).  The residualization's rounding-error scale has to
# reach the genotype regression; checked in both permutation modes at three
# scales (mperm= disables phenotype batching, so these runs use the
# single-phenotype regression path), and once in a two-phenotype batch
# without mperm=.  Y2, with genuine +/-1 residuals, is the control.
awk 'BEGIN { split("A A,A C,C C", c, ","); for (i = 0; i < 61; ++i) printf "F%d I 0 0 1 -9 %s\n", i, (i < 60)? c[int(i / 20) + 1] : "0 0" }' > tmp_qtrm.ped
printf '%s\n' "1 v1 0 1" > tmp_qtrm.map
{ echo "#FID IID X"; awk 'BEGIN { for (i = 0; i < 60; ++i) print "F" i, "I", i; print "F60 I 29.5" }'; } > tmp_qtrm.cov
for sc in 1 1e-9 1e-30; do
    { echo "#FID IID Y Y2"; awk -v sc=$sc 'BEGIN { for (i = 0; i < 60; ++i) printf "F%d I %.17g %.17g\n", i, (5 + 2 * i) * sc, (5 + 2 * i + ((i % 2)? 1 : -1)) * sc; printf "F60 I %.17g %.17g\n", 64.0625 * sc, 64.0625 * sc }'; } > tmp_qtrm.txt
    if [ "$sc" = 1 ]; then
        $plink2 --pedmap tmp_qtrm --pheno tmp_qtrm.txt --covar tmp_qtrm.cov --glm hide-covar qt-residualize --out tmp_qtrm_batch > /dev/null
        grep -q "quantitative phenotypes #1-2" tmp_qtrm_batch.log
        awk -F '\t' 'NR == 1 { for (i = 1; i <= NF; ++i) col[$i] = i; next } ($col["ERRCODE"] == "INVALID_RESULT") && ($col["P"] == "NA") { ++n } END { exit ((NR != 2) || (n != 1)) }' tmp_qtrm_batch.Y.glm.linear
        awk -F '\t' 'NR == 1 { for (i = 1; i <= NF; ++i) col[$i] = i; next } ($col["ERRCODE"] == ".") && ($col["T_STAT"] == -0.207496) { ++n } END { exit ((NR != 2) || (n != 1)) }' tmp_qtrm_batch.Y2.glm.linear
    fi
    for m in "" permute-qt-residuals; do
        for pn in "--pheno-name Y" ""; do
            rm -f tmp_qtrm.Y.glm.linear.mperm
            $plink2 --pedmap tmp_qtrm --pheno tmp_qtrm.txt $pn --covar tmp_qtrm.cov --glm hide-covar qt-residualize $m mperm=20 --mperm-save-all --seed 1 --out tmp_qtrm > /dev/null
            awk -F '\t' 'NR == 1 { for (i = 1; i <= NF; ++i) col[$i] = i; next } ($col["ERRCODE"] == "INVALID_RESULT") && ($col["P"] == "NA") { ++n } END { exit ((NR != 2) || (n != 1)) }' tmp_qtrm.Y.glm.linear
            if [ -e tmp_qtrm.Y.glm.linear.mperm ]; then
                echo "unexpected permutation report"
                exit 1
            fi
        done
        awk -F '\t' 'NR == 1 { for (i = 1; i <= NF; ++i) col[$i] = i; next } ($col["ERRCODE"] == ".") && ($col["T_STAT"] == -0.207496) { ++n } END { exit ((NR != 2) || (n != 1)) }' tmp_qtrm.Y2.glm.linear
        cp tmp_qtrm.Y2.glm.linear.mperm.dump.all tmp_qtrm_${sc}_${m:-p}.dump
        cmp tmp_qtrm_1_${m:-p}.dump tmp_qtrm_${sc}_${m:-p}.dump
    done
done
# Conversely, extreme phenotypes on samples with missing genotypes must not
# make genuine residual variation look like rounding error.  8 genotyped
# samples with Y = 1.1(G - 1) + X + Z (covariate X), plus two samples with
# missing genotypes, X = 0 and Y = +B, -B: the genotyped samples' residuals
# don't depend on B, and the genotype regression's RSS is exactly 8.  At
# B = 21474836480 this gave SE 0, P 0, and at B = 34359738368
# INVALID_RESULT.  Checked in the batch (two-phenotype) and single-phenotype
# paths.
for b in 0 21474836480 34359738368; do
    awk 'BEGIN { split("A A,C C", c, ","); for (i = 0; i < 10; ++i) printf "F%d I 0 0 1 -9 %s\n", i, (i < 8)? c[int(i / 4) + 1] : "0 0" }' > tmp_qtrb.ped
    printf '%s\n' "1 v1 0 1" > tmp_qtrb.map
    { echo "#FID IID X"; awk 'BEGIN { for (i = 0; i < 10; ++i) printf "F%d I %d\n", i, (i < 8)? ((int(i / 2) % 2)? 1 : -1) : 0 }'; } > tmp_qtrb.cov
    { echo "#FID IID Y Y2"; awk -v b=$b 'BEGIN { for (i = 0; i < 8; ++i) { g = int(i / 4) * 2; x = (int(i / 2) % 2)? 1 : -1; z = (i % 2)? 1 : -1; y = 1.1 * (g - 1) + x + z; printf "F%d I %.17g %.17g\n", i, y, y } printf "F8 I %s %s\nF9 I -%s -%s\n", b, b, b, b }'; } > tmp_qtrb.txt
    for pn in "" "--pheno-name Y"; do
        $plink2 --pedmap tmp_qtrb --pheno tmp_qtrb.txt $pn --covar tmp_qtrb.cov --glm hide-covar qt-residualize --out tmp_qtrb > /dev/null
        awk -F '\t' 'NR == 1 { for (i = 1; i <= NF; ++i) col[$i] = i; next } ($col["ERRCODE"] == ".") && ($col["BETA"] == 1.1) && ($col["SE"] == 0.408248) && ($col["T_STAT"] == 2.69444) { ++n } END { exit ((NR != 2) || (n != 1)) }' tmp_qtrb.Y.glm.linear
    done
done

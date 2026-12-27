#!/bin/bash

# --meta-analysis, checked against PLINK 1.9.
#
# Two simulated case/control studies of the same 400 variants, with different
# sample sizes, run through PLINK 1.9's --logistic (with --ci, which is what
# adds the SE column the meta-analysis needs).

set -exo pipefail

BUILD=$1
EXTRA1=$2
EXTRA2=$3

# One simulated fileset split into two studies by sample, so both reports
# cover the same variants with the same alleles; two independent --simulate
# runs would disagree on A1/A2 for some variants and the comparison would then
# be about allele-mismatch handling rather than the meta-analysis itself.
plink --simulate simulate.txt --simulate-ncases 800 --simulate-ncontrols 800 --simulate-missing 0.02 --seed 20260914 --out tmp_all > /dev/null
# Alternate samples rather than splitting the file in half: --simulate writes
# all the cases first, so a positional split leaves one study with a constant
# phenotype, and PLINK 1.9 then skips the regression with only a warning.
awk '{if (NR % 2) {print $1, $2 > "tmp_studyA.txt"} else {print $1, $2 > "tmp_studyB.txt"}}' tmp_all.fam
plink --bfile tmp_all --keep tmp_studyA.txt --make-bed --out tmp_s1 > /dev/null
plink --bfile tmp_all --keep tmp_studyB.txt --make-bed --out tmp_s2 > /dev/null
plink --bfile tmp_s1 --logistic --ci 0.95 --out tmp_r1 > /dev/null
# The regression has to have actually run; PLINK 1.9 only warns when it skips.
test -s tmp_r1.assoc.logistic
plink --bfile tmp_s2 --logistic --ci 0.95 --out tmp_r2 > /dev/null
plink --bfile tmp_s1 --logistic beta --ci 0.95 --out tmp_b1 > /dev/null
plink --bfile tmp_s2 --logistic beta --ci 0.95 --out tmp_b2 > /dev/null

compare() {
    awk -f compare.awk "$1" "$2"
}

# 1. Defaults.
plink --meta-analysis tmp_r1.assoc.logistic tmp_r2.assoc.logistic --out plink19
$BUILD/plink2 $EXTRA1 $EXTRA2 --meta-analysis tmp_r1.assoc.logistic tmp_r2.assoc.logistic --out plink2
compare plink19.meta plink2.meta

# 2. Each mode that changes the row set or the effect-size column.
for mode in "report-all" "no-map" "no-allele" "study"
do
    plink --meta-analysis tmp_r1.assoc.logistic tmp_r2.assoc.logistic + $mode --out plink19_$mode
    $BUILD/plink2 $EXTRA1 $EXTRA2 --meta-analysis tmp_r1.assoc.logistic tmp_r2.assoc.logistic + $mode --out plink2_$mode
    compare plink19_$mode.meta plink2_$mode.meta
done

# 3. 'logscale', against reports that carry BETA instead of OR.
plink --meta-analysis tmp_b1.assoc.logistic tmp_b2.assoc.logistic + logscale --out plink19_log
$BUILD/plink2 $EXTRA1 $EXTRA2 --meta-analysis tmp_b1.assoc.logistic tmp_b2.assoc.logistic + logscale --out plink2_log
compare plink19_log.meta plink2_log.meta

# 4. 'weighted-z' adds two columns; PLINK 1.9 computes the same Z.
plink --meta-analysis tmp_r1.assoc.logistic tmp_r2.assoc.logistic + weighted-z --out plink19_wz
$BUILD/plink2 $EXTRA1 $EXTRA2 --meta-analysis tmp_r1.assoc.logistic tmp_r2.assoc.logistic + weighted-z --out plink2_wz
compare plink19_wz.meta plink2_wz.meta
# The comparison against PLINK 1.9 above has to allow for its approximation of
# the inverse normal CDF, so pin plink2's own weighted Z against a
# recomputation from the study files.
python3 wz_check.py plink2_wz.meta tmp_r1.assoc.logistic tmp_r2.assoc.logistic
# P_WZ is not compared against PLINK 1.9 (see compare.awk); check instead that
# it is the p-value of the WEIGHTED_Z plink2 reports, by confirming the two
# order the rows the same way.
awk '
    /^#/ {
        for (i = 1; i <= NF; ++i) { if ($i == "WEIGHTED_Z") { zc = i } else if ($i == "P_WZ") { pc = i } }
        next
    }
    { print (($zc < 0)? -$zc : $zc), $pc }
' plink2_wz.meta | sort -g | awk '
    {
        ++n;
        if (n > 1 && $2 > prev_p * (1 + 1e5)) {
            print "P_WZ increases with |WEIGHTED_Z|: " $1 " " $2 " after " prev_p; exit 1
        }
        prev_p = $2;
    }
    END { if (n < 2) { print "not enough weighted-Z rows"; exit 1 } print n " weighted-Z p-values are monotone in |Z|" }
'

# 5. The field-name flags, on reports whose columns have been renamed so the
#    defaults cannot match.
awk 'NR == 1 {sub(/ CHR /, " CHROMOSOME "); sub(/ SNP /, " MARKER "); sub(/ BP /, " POSITION "); sub(/ SE /, " STDERR ")} {print}' tmp_r1.assoc.logistic > tmp_renamed1.txt
awk 'NR == 1 {sub(/ CHR /, " CHROMOSOME "); sub(/ SNP /, " MARKER "); sub(/ BP /, " POSITION "); sub(/ SE /, " STDERR ")} {print}' tmp_r2.assoc.logistic > tmp_renamed2.txt
$BUILD/plink2 $EXTRA1 $EXTRA2 --meta-analysis tmp_renamed1.txt tmp_renamed2.txt \
    --meta-analysis-chr-field CHROMOSOME --meta-analysis-snp-field MARKER \
    --meta-analysis-bp-field POSITION --meta-analysis-se-field STDERR --out plink2_renamed
compare plink19.meta plink2_renamed.meta

# 6. Without those flags the renamed reports must be rejected, not silently
#    mis-parsed.
if $BUILD/plink2 $EXTRA1 $EXTRA2 --meta-analysis tmp_renamed1.txt tmp_renamed2.txt --out plink2_bad 2> tmp_bad_err.txt; then
    echo "--meta-analysis unexpectedly accepted a report with no recognized CHR field"
    exit 1
fi

# 7. 'zs' is the same report, compressed.
$BUILD/plink2 $EXTRA1 $EXTRA2 --meta-analysis tmp_r1.assoc.logistic tmp_r2.assoc.logistic + zs --out plink2_zs
$BUILD/plink2 $EXTRA1 $EXTRA2 --zst-decompress plink2_zs.meta.zst > plink2_zs.meta
diff -q plink2.meta plink2_zs.meta

# 8. A variant ID repeated within one report counts once, using its first
#    usable row (issue #834).  Before each of the first 10 variants, insert a
#    copy with an NA effect, which is unusable and so must not count as the
#    first appearance; after the last row, append a copy of the next 20 with
#    the effect reversed, which must be ignored.  The result must be the
#    unmodified 'logscale' report.
awk 'NR == 1 {print; next}
     NR <= 11 {na = $0; $7 = "NA"; print; print na; next}
     NR <= 31 {line[NR] = $0}
     {print}
     END {for (i = 12; i <= 31; ++i) {$0 = line[i]; $7 = -$7; print}}' tmp_b1.assoc.logistic > tmp_dup1.txt
$BUILD/plink2 $EXTRA1 $EXTRA2 --meta-analysis tmp_dup1.txt tmp_b2.assoc.logistic + logscale --out plink2_dup
diff -q plink2_log.meta plink2_dup.meta
# (The NA rows are skipped while reading, so only the appended copies count.)
grep -q "^Warning: 20 duplicate rows ignored" plink2_dup.log
# PLINK 1.9 also keeps the first appearance, so it agrees on the
# appended-copies half.
awk 'NR > 11 && NR <= 31 {line[NR] = $0}
     {print}
     END {for (i = 12; i <= 31; ++i) {$0 = line[i]; $7 = -$7; print}}' tmp_b1.assoc.logistic > tmp_dup1b.txt
plink --meta-analysis tmp_dup1b.txt tmp_b2.assoc.logistic + logscale --out plink19_dup
$BUILD/plink2 $EXTRA1 $EXTRA2 --meta-analysis tmp_dup1b.txt tmp_b2.assoc.logistic + logscale --out plink2_dupb
compare plink19_dup.meta plink2_dupb.meta

# 9. When both reports name A2, the whole allele pair has to match, possibly
#    swapped; matching A1 alone is not enough (issue #835).
printf 'CHR BP SNP A1 A2 BETA SE\n1 100 rs_same A G 0.4 0.1\n1 200 rs_swap A G 0.4 0.1\n1 300 rs_a2mm A G 0.4 0.1\n1 400 rs_a1mm A G 0.4 0.1\n' > tmp_al1.txt
printf 'CHR BP SNP A1 A2 BETA SE\n1 100 rs_same A G 0.2 0.1\n1 200 rs_swap G A -0.2 0.1\n1 300 rs_a2mm A C 0.2 0.1\n1 400 rs_a1mm C G 0.2 0.1\n' > tmp_al2.txt
plink --meta-analysis tmp_al1.txt tmp_al2.txt + qt report-all --out plink19_al
$BUILD/plink2 $EXTRA1 $EXTRA2 --meta-analysis tmp_al1.txt tmp_al2.txt + qt report-all --out plink2_al
compare plink19_al.meta plink2_al.meta
awk '!/^#/ {n[$3] = $6} END {exit !(n["rs_same"] == 2 && n["rs_swap"] == 2 && n["rs_a2mm"] == 1 && n["rs_a1mm"] == 1)}' plink2_al.meta
grep -q "^Warning: 2 rows discarded due to an unresolvable allele mismatch" plink2_al.log
# As in PLINK 1.07, a report with an A2 column never matches one without, in
# either file order; two reports without A2 are matched on A1.
printf 'CHR BP SNP A1 BETA SE\n1 100 rs_same A 0.2 0.1\n1 300 rs_a2mm A 0.2 0.1\n' > tmp_al3.txt
printf 'CHR BP SNP A1 BETA SE\n1 100 rs_same A 0.3 0.1\n1 300 rs_a2mm C 0.3 0.1\n' > tmp_al4.txt
$BUILD/plink2 $EXTRA1 $EXTRA2 --meta-analysis tmp_al1.txt tmp_al3.txt + qt report-all --out plink2_al13
$BUILD/plink2 $EXTRA1 $EXTRA2 --meta-analysis tmp_al3.txt tmp_al1.txt + qt report-all --out plink2_al31
$BUILD/plink2 $EXTRA1 $EXTRA2 --meta-analysis tmp_al3.txt tmp_al4.txt + qt report-all --out plink2_al34
awk '!/^#/ && $3 == "rs_same" {print $6}' plink2_al13.meta plink2_al31.meta plink2_al34.meta | tr '\n' ' ' | grep -qx "1 1 2 "
awk '!/^#/ && $3 == "rs_a2mm" {print $6}' plink2_al34.meta | grep -qx "1"

# 10. As in PLINK 1.07, a variant is identified by chromosome, position and ID
#     (just ID with 'no-map'); chromosome names are normalized ("chr1" is "1",
#     "23" is "X").  Within a file, a row with mismatched alleles does not count
#     as the variant's first appearance.
printf 'CHR BP SNP A1 A2 BETA SE\n1 100 rs_pos A G 0.4 0.1\nchrX 200 rs_x A G 0.4 0.1\n1 300 rs_mm A G 0.34 0.1\n' > tmp_key1.txt
printf 'CHR BP SNP A1 A2 BETA SE\n1 500 rs_pos A G 0.4 0.1\n23 200 rs_x A G 0.4 0.1\n1 300 rs_mm A C 0.9 0.1\n1 300 rs_mm A G 0.34 0.1\n' > tmp_key2.txt
$BUILD/plink2 $EXTRA1 $EXTRA2 --meta-analysis tmp_key1.txt tmp_key2.txt + qt report-all --out plink2_key
awk '!/^#/ {print $1, $2, $3, $6}' plink2_key.meta | tr '\n' ',' | grep -qx "1 100 rs_pos 1,1 300 rs_mm 2,1 500 rs_pos 1,chrX 200 rs_x 2,"
grep -q "^Warning: 1 row discarded due to an unresolvable allele mismatch" plink2_key.log
# 'no-map' implies 'no-allele', so there the A/C row is rs_mm's first
# appearance in tmp_key2.txt (BETA (0.34 + 0.9) / 2).
$BUILD/plink2 $EXTRA1 $EXTRA2 --meta-analysis tmp_key1.txt tmp_key2.txt + qt report-all no-map --out plink2_key_nomap
awk '!/^#/ {print $1, $2, $5}' plink2_key_nomap.meta | tr '\n' ',' | grep -qx "rs_mm 2 0.62,rs_pos 2 0.4,rs_x 2 0.4,"
# weighted-z with p-values so small (p = 1e-(4 * 10^307)) that ln(p) is
# finite but the chisq would overflow: opposite-direction studies used to sum
# z-scores of +inf and -inf, and abort on an assertion.  |Z| is now
# sqrt(-2 ln p), so equal opposite studies cancel (Z = 0, P = 1)...
exp4=$(awk 'BEGIN { s = "4"; for (i = 0; i < 307; ++i) s = s "0"; print s }')
printf 'CHR SNP BP A1 A2 BETA SE P NMISS\n1 rs1 1 A C 1 0.01 1e-%s 500\n' $exp4 > tmp_hugez1.txt
printf 'CHR SNP BP A1 A2 BETA SE P NMISS\n1 rs1 1 A C -1 0.01 1e-%s 500\n' $exp4 > tmp_hugez2.txt
$BUILD/plink2 $EXTRA1 $EXTRA2 --meta-analysis tmp_hugez1.txt tmp_hugez2.txt + weighted-z logscale --out plink2_hugez
awk 'NR == 1 { for (i = 1; i <= NF; ++i) col[$i] = i; next } { if (($col["WEIGHTED_Z"] != 0) || ($col["P_WZ"] != 1)) exit 1; ++n } END { exit ((NR != 2) || (n != 1)) }' plink2_hugez.meta
# ...and such a p-value still outweighs an ordinary tiny one (1e-400) in the
# other direction, with Z = sqrt(2 * 2e307 * ln(10)) / sqrt(2) ~ 6.786e153.
# (Truncating it to 2.22507e-308 would flip the sign.)
exp2=$(awk 'BEGIN { s = "2"; for (i = 0; i < 307; ++i) s = s "0"; print s }')
printf 'CHR SNP BP A1 A2 BETA SE P NMISS\n1 rs1 1 A C 1 0.01 1e-%s 500\n' $exp2 > tmp_hugez1.txt
printf 'CHR SNP BP A1 A2 BETA SE P NMISS\n1 rs1 1 A C -1 0.01 1e-400 500\n' > tmp_hugez2.txt
$BUILD/plink2 $EXTRA1 $EXTRA2 --meta-analysis tmp_hugez1.txt tmp_hugez2.txt + weighted-z logscale --out plink2_hugez2
if grep -q "underflowed" plink2_hugez2.log; then
    echo "unexpected underflow warning"
    exit 1
fi
awk 'NR == 1 { for (i = 1; i <= NF; ++i) col[$i] = i; next } { z = $col["WEIGHTED_Z"] + 0; if ((z < 6.785e153) || (z > 6.787e153)) exit 1; ++n } END { exit ((NR != 2) || (n != 1)) }' plink2_hugez2.meta
# Random-effects estimate when one study's weight dominates: the variance
# denominator used to round to zero, and the fixed-effects result was then
# reported.  Q = 4, so tau^2 = 1.5 and the weights are 1/1.5 and 1/2.5, for a
# pooled effect of 0.75 with SE sqrt(1.5 * 2.5 / 4) and P = 0.438578.
# rs2's variance denominator used to underflow in one file order (same expected
# results), and rounding error in rs3's pooled effect must not be mistaken for
# heterogeneity.
printf 'SNP BETA SE\nrs1 0 1e-9\nrs2 0 1e-70\nrs3 0.9 3e-18\n' > tmp_prec1.txt
printf 'SNP BETA SE\nrs1 2 1\nrs2 2e100 1e100\nrs3 0 1\n' > tmp_prec2.txt
for files in "tmp_prec1.txt tmp_prec2.txt" "tmp_prec2.txt tmp_prec1.txt"; do
    $BUILD/plink2 $EXTRA1 $EXTRA2 --meta-analysis $files + qt no-map --out plink2_prec
    awk 'NR == 1 { for (i = 1; i <= NF; ++i) col[$i] = i; next } { b = $col["BETA_R"]; p = $col["P_R"]; if ($1 == "rs3") { if ((b != 0.9) || (p != 0) || ($col["I2"] != 0)) exit 1 } else { if ($1 == "rs2") b /= 1e100; if ((b < 0.74999) || (b > 0.75001) || (p < 0.43857) || (p > 0.43859)) exit 1 } ++n } END { exit ((NR != 4) || (n != 3)) }' plink2_prec.meta
done
# Rounding error in the pooled effect must not be mistaken for heterogeneity
# when an SE is smaller than it (rs1, rs2; rs2 also covers re2), and pairwise
# weight products must not overflow (rs3: tau^2 = 1, mean 1, SE sqrt(1/3)).
# rs3's RE2 statistic is also large enough for ChisqToLnP() to return -inf;
# P_RE2 must be exactly "0", since NaN is printed as "0e+00" on ARM, and aborts
# on x86.
printf 'SNP BETA SE\nrs1 0.9 3e-18\nrs2 0.1 7e-18\nrs3 0 1e-77\n' > tmp_round1.txt
printf 'SNP BETA SE\nrs1 0 1\nrs2 0.1 1e-18\nrs3 1 1e-77\n' > tmp_round2.txt
printf 'SNP BETA SE\nrs2 0.1 6e-18\nrs3 2 1e-77\n' > tmp_round3.txt
for files in "tmp_round1.txt tmp_round2.txt tmp_round3.txt" "tmp_round3.txt tmp_round2.txt tmp_round1.txt"; do
    $BUILD/plink2 $EXTRA1 $EXTRA2 --meta-analysis $files + qt no-map re2 --out plink2_round
    awk 'NR == 1 { for (i = 1; i <= NF; ++i) col[$i] = i; next } { b = $col["BETA_R"]; p = $col["P_R"]; i2 = $col["I2"]; if ($1 == "rs1") { if ((b != 0.9) || (p != 0) || (i2 != 0)) exit 1 } else if ($1 == "rs2") { if ((b != 0.1) || (p != 0) || (i2 != 0) || ($col["TAU2"] != 0)) exit 1 } else if ((b < 0.99999) || (b > 1.00001) || (p < 0.083264) || (p > 0.083265) || ($col["P_RE2"] "" != "0")) exit 1; ++n } END { exit ((NR != 4) || (n != 3)) }' plink2_round.meta
done
# re2 must use the global likelihood maximum.  In rs1 and rs2, tau^2 = 0 is only
# a local maximum, while it is the global maximum in rs3.  Expected values are
# from a brute-force scan.
printf 'SNP BETA SE\nrs1 3.20867 0.639182\nrs2 0.1 0.1\nrs3 1 0.2\n' > tmp_ml1.txt
printf 'SNP BETA SE\nrs1 -0.975573 1.78114\nrs2 3 1\nrs3 1.1 0.3\n' > tmp_ml2.txt
printf 'SNP BETA SE\nrs2 -2.5 0.9\nrs3 -3 1.2\n' > tmp_ml3.txt
$BUILD/plink2 $EXTRA1 $EXTRA2 --meta-analysis tmp_ml1.txt tmp_ml2.txt tmp_ml3.txt + qt no-map re2 --out plink2_ml
awk 'function near(x, y) { return (x >= y * 0.9999) && (x <= y * 1.0001) } NR == 1 { for (i = 1; i <= NF; ++i) col[$i] = i; next } { t = ($1 == "rs1")? 2.0067 : (($1 == "rs2")? 3.7662 : 0); p = ($1 == "rs1")? 1.66607e-05 : (($1 == "rs2")? 0.0472019 : 2.94295e-08); if ((!near($col["TAU2"], t)) || (!near($col["P_RE2"], p))) exit 1; ++n } END { exit ((NR != 4) || (n != 3)) }' plink2_ml.meta
# Effects that cancel exactly must give P = 1 in every file order, even when
# the SEs (2^-58) are smaller than the individual effects' rounding error.
for i in 1 2 3; do
    awk -v i=$i 'BEGIN { split("0.1 -0.1 0", b, " "); print "SNP BETA SE"; for (k = 0; k < 3; ++k) print "rs" (k + 1), b[(i + k - 1) % 3 + 1], "3.469446951953614e-18" }' > tmp_cancel$i.txt
done
$BUILD/plink2 $EXTRA1 $EXTRA2 --meta-analysis tmp_cancel1.txt tmp_cancel2.txt tmp_cancel3.txt + qt no-map --out plink2_cancel
awk 'NR == 1 { for (i = 1; i <= NF; ++i) col[$i] = i; next } { if (($col["BETA"] != 0) || ($col["P"] != 1) || ($col["P_R"] != 1)) exit 1; ++n } END { exit ((NR != 4) || (n != 3)) }' plink2_cancel.meta
# Squares of effects and standard errors must not overflow, or cause NaN, and a
# huge effect must not affect other studies' SEs.
printf 'SNP BETA SE\nrs1 1 1e200\nrs2 1e160 1\nrs3 1 1e-77\nrs4 1e78 1e-77\nrs5 10 1\nrs6 10 1\nrs7 0 1e-77\nrs8 1.7e308 1e300\n' > tmp_huge1.txt
printf 'SNP BETA SE\nrs1 2 1e200\nrs2 2e160 1\nrs3 1 1e200\nrs4 -1e78 1e-77\nrs5 1e160 1e161\nrs6 1e307 1e308\nrs7 1e76 0.1\nrs8 -1.7e308 1e300\n' > tmp_huge2.txt
printf 'rs1 1 1 1.5 1.5 1 0 1\nrs2 0 0.0026998 1.5e+160 1.5e+160 0 100 0\nrs3 0 0 1 1 1 0 0\nrs4 1 1 0 0 0 100 0\nrs5 1.52397e-23 1.52397e-23 10 10 0.920344 0 1.04057e-22\nrs6 1.52397e-23 1.52397e-23 10 10 0.920344 0 1.04057e-22\nrs7 1.52397e-23 0.317311 1e-76 5e+75 0 100 0\nrs8 1 1 0 0 0 100 0\n' > tmp_huge_expected.txt
for files in "tmp_huge1.txt tmp_huge2.txt" "tmp_huge2.txt tmp_huge1.txt"; do
    $BUILD/plink2 $EXTRA1 $EXTRA2 --meta-analysis $files + qt no-map re2 --out plink2_huge
    awk 'NR == 1 { for (i = 1; i <= NF; ++i) col[$i] = i; next } { print $1, $col["P"], $col["P_R"], $col["BETA"], $col["BETA_R"], $col["Q"], $col["I2"], $col["P_RE2"] }' plink2_huge.meta > tmp_huge_out.txt
    diff -q tmp_huge_expected.txt tmp_huge_out.txt
done

# re2 results must not depend on the effects' units: rs1-rs3 are the same
# variant, with effects and SEs multiplied by 1, 1e-4, and 1e-8.  (An absolute
# convergence threshold used to stop the fit early for small units.)
printf 'SNP BETA SE\nrs1 0 1\nrs2 0 1e-4\nrs3 0 1e-8\n' > tmp_unit1.txt
printf 'SNP BETA SE\nrs1 10 2\nrs2 1e-3 2e-4\nrs3 1e-7 2e-8\n' > tmp_unit2.txt
$BUILD/plink2 $EXTRA1 $EXTRA2 --meta-analysis tmp_unit1.txt tmp_unit2.txt + qt no-map re2 --out plink2_unit
awk 'function near(x, y) { return (x > y * 0.99999) && (x < y * 1.00001) } NR == 1 { for (i = 1; i <= NF; ++i) col[$i] = i; next } { u = ($1 == "rs1")? 1 : (($1 == "rs2")? 1e-8 : 1e-16); if ((!near($col["TAU2"], 22.4093 * u)) || (!near($col["P_RE2"], 7.4525e-05))) exit 1; ++n } END { exit ((NR != 4) || (n != 3)) }' plink2_unit.meta
# Same for studies with different weights, and effects with 17 digits (these
# must be parsed exactly): study 1 has effect j^2 * m / 1024 and SE j * 2^-65,
# and study 2 has effect -k^2 * m / 1024 and SE k * 2^-65.
for i in 1 2; do
    awk -v i=$i 'BEGIN { print "SNP BETA SE"; for (j = 1; j < 20; ++j) for (k = 1; k < 20; ++k) for (m = 1; m < 8; m += 3) { x = (i == 1)? j : k; printf "rs%d_%d_%d %.17g %.17g\n", j, k, m, ((i == 1)? 1 : -1) * x * x * m / 1024, x / 36893488147419103232 } }' > tmp_wcancel$i.txt
done
$BUILD/plink2 $EXTRA1 $EXTRA2 --meta-analysis tmp_wcancel1.txt tmp_wcancel2.txt + qt no-map --out plink2_wcancel
awk 'NR == 1 { for (i = 1; i <= NF; ++i) col[$i] = i; next } { if (($col["BETA"] != 0) || ($col["P"] != 1)) exit 1; ++n } END { exit (n != 1083) }' plink2_wcancel.meta
# Nonzero sums must not be mistaken for rounding error, in any file order.
# Effects are (1, -1 + 2^-50) with SE 2^-54, (1, 22.25 * 2^-52, -1) with SE
# 2^-51, (1, 1e-17, -1) with SE 1e-17, (1, -9, 2^-116) with SEs (1, 3, 1) *
# 2^-120, and (2^50, -(2^50 - 1)) with SE 2^-4.  Studies have the same weights in
# rs5's random-effects model, so BETA_R must be equal to BETA.
printf 'SNP BETA SE\nrs1 1 5.551115123125783e-17\nrs2 1 4.440892098500626e-16\nrs3 1 1e-17\nrs4 1 7.5231638452626401e-37\nrs5 1125899906842624 0.0625\n' > tmp_near1.txt
printf 'SNP BETA SE\nrs1 -0.9999999999999991 5.551115123125783e-17\nrs2 4.9404924595819466e-15 4.440892098500626e-16\nrs3 1e-17 1e-17\nrs4 -9 2.2569491535787920e-36\nrs5 -1125899906842623 0.0625\n' > tmp_near2.txt
printf 'SNP BETA SE\nrs2 -1 4.440892098500626e-16\nrs3 -1 1e-17\nrs4 1.2037062152420224e-35 7.5231638452626401e-37\n' > tmp_near3.txt
for order in "1 2 3" "1 3 2" "2 1 3" "2 3 1" "3 1 2" "3 2 1"; do
    set -- $order
    $BUILD/plink2 $EXTRA1 $EXTRA2 --meta-analysis tmp_near$1.txt tmp_near$2.txt tmp_near$3.txt + qt no-map --out plink2_near
    awk 'function near(x, y) { return (x > y * 0.9999) && (x < y * 1.0001) } NR == 1 { for (i = 1; i <= NF; ++i) col[$i] = i; next } { if (!near($col["P"], ($1 == "rs1")? 1.12243e-29 : (($1 == "rs2")? 1.33595e-10 : (($1 == "rs3")? 0.563703 : (($1 == "rs4")? 3.34661e-28 : 1.12243e-29))))) exit 1; if (($1 == "rs4") && (!near($col["BETA"], 5.70177e-36))) exit 1; if (($1 == "rs5") && (($col["BETA"] != 0.5) || ($col["BETA_R"] != 0.5))) exit 1; ++n } END { exit ((NR != 6) || (n != 5)) }' plink2_near.meta
done
# rs1's global maximum (tau^2 = 0.11) is close to another local maximum at zero.
# rs2's second study used to be lost to underflow.
printf 'SNP BETA SE\nrs1 -0.7929729890967779 1\nrs2 0 1e-70\n' > tmp_scan1.txt
printf 'SNP BETA SE\nrs1 3.0774488733856855 1.97\nrs2 1e100 1e98\n' > tmp_scan2.txt
for files in "tmp_scan1.txt tmp_scan2.txt" "tmp_scan2.txt tmp_scan1.txt"; do
    $BUILD/plink2 $EXTRA1 $EXTRA2 --meta-analysis $files + qt no-map re2 --out plink2_scan
    awk 'function near(x, y) { return (x > y * 0.9999) && (x < y * 1.0001) } NR == 1 { for (i = 1; i <= NF; ++i) col[$i] = i; next } { if ($1 == "rs1") { if ((!near($col["TAU2"], 0.11)) || (!near($col["P_RE2"], 0.996863))) exit 1 } else if ((!near($col["TAU2"], 2.4995e199)) || ($col["P_RE2"] + 0 > 1e-300)) exit 1; ++n } END { exit ((NR != 3) || (n != 2)) }' plink2_scan.meta
done
# Maximum exactly at the point where the scan starts (rs1: tau^2 = 0) or ends
# (rs2-rs9: SEs are equal, so tau^2 = <mean squared deviation> - SE^2, which is
# 2.25 * k^2 - SE^2 here).  These could be missed due to rounding error.
i=0
for dev in -7 -1 1 7; do
    i=$((i+1))
    awk -v dev=$dev 'BEGIN { print "SNP BETA SE"; print "rs1", 15 + dev, 5; for (k = 2; k < 10; ++k) print "rs" k, (15 + dev) * k * 0.3, k * 0.7 }' > tmp_edge$i.txt
done
for order in "1 2 3 4" "4 3 2 1" "2 4 1 3" "3 1 4 2"; do
    set -- $order
    $BUILD/plink2 $EXTRA1 $EXTRA2 --meta-analysis tmp_edge$1.txt tmp_edge$2.txt tmp_edge$3.txt tmp_edge$4.txt + qt no-map re2 --out plink2_edge
    awk 'function near(x, y) { return (x > y * 0.9999) && (x < y * 1.0001) } NR == 1 { for (i = 1; i <= NF; ++i) col[$i] = i; next } { k = substr($1, 3) + 0; if (k == 1) { if (($col["TAU2"] + 0 > 1e-9) || (!near($col["P_RE2"], 8.60158e-09))) exit 1 } else if ((!near($col["TAU2"], 1.76 * k * k)) || (!near($col["P_RE2"], 1.0783e-38))) exit 1; ++n } END { exit ((NR != 10) || (n != 9)) }' plink2_edge.meta
done

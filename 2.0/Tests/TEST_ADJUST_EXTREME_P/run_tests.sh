#!/bin/bash

# --adjust-file on extreme p-values.
#
# 1. A p-value of exactly 0 (or a -log10(p) too large for ln(p) to be finite)
#    used to overflow LnPToChisq() and abort on an assertion.  It is p = 0,
#    as in --adjust's own output: every adjusted p-value (GC included) is 0,
#    and it ranks above any nonzero p-value, even one too small for a double
#    (4e-1049 below).  The legacy 'INF' string is still truncated to
#    log(DBL_MIN).
# 2. The Sidak corrections computed 1 - exp(c log(1-p)), which is exactly 0
#    once cp falls below ~2^{-53}: p = 1e-20 over 3 tests came out as 0
#    instead of 3e-20.

set -exo pipefail

plink2="$1/plink2 $2 $3"

# 1.
printf '#CHROM\tPOS\tID\tA1\tP\n1\t1\ta\tA\t0.01\n1\t2\tz\tA\t0\n1\t3\tc\tA\t0.3\n' > tmp_zero.txt
printf '#CHROM\tPOS\tID\tA1\tP\n1\t1\ta\tA\t0.01\n1\t2\tz\tA\tINF\n1\t3\tc\tA\t0.3\n' > tmp_inf.txt
for m in "" gc log10
do
$plink2 --adjust-file tmp_zero.txt $m --out tmp_zero > /dev/null
$plink2 --adjust-file tmp_inf.txt $m --out tmp_inf > /dev/null
if grep -qi 'nan' tmp_zero.adjusted tmp_inf.adjusted; then
    echo "unexpected nan"
    exit 1
fi
# z is first; p = 0 prints as 0, or as the 2147483647 sentinel for -log10(p).
z0=0
if [ "$m" = "log10" ]; then
    z0=2147483647
fi
awk -F '\t' -v z0=$z0 'NR == 2 { if ($2 != "z") exit 1; for (i = 4; i <= NF; ++i) if ($i != z0) exit 1; ++n } END { exit (n != 1) }' tmp_zero.adjusted
awk -F '\t' -v z0=$z0 '$2 == "z" { if (($4 == z0) || ($4 + 0 == 0)) exit 1; ++n } END { exit (n != 1) }' tmp_inf.adjusted
done
printf '#CHROM\tPOS\tID\tA1\tLOG10_P\n1\t1\ta\tA\t2\n1\t2\tz\tA\t1e308\n1\t3\tc\tA\t0.5\n' > tmp_huge.txt
$plink2 --adjust-file tmp_zero.txt --out tmp_zero > /dev/null
$plink2 --adjust-file tmp_huge.txt input-log10 --out tmp_huge > /dev/null
diff <(grep -w z tmp_huge.adjusted) <(grep -w z tmp_zero.adjusted)
# GC ranking with p = 0 next to p = 4e-1049, and the GC-ordered --pfilter.
printf '#CHROM\tPOS\tID\tA1\tP\n1\t1\tz\tA\t0\n1\t2\ttiny\tA\t4.09305e-1049\n1\t3\tnull\tA\t1\n' > tmp_rank.txt
$plink2 --adjust-file tmp_rank.txt gc --pfilter 0.4 --out tmp_rank > /dev/null
awk -F '\t' 'NR > 1 { if (($2 != "z") || ($5 != 0)) exit 1; ++n } END { exit (n != 1) }' tmp_rank.adjusted

# 2. Unadjusted p-values from 1e-5 to 1e-40 over 3 tests: SIDAK_SS and
#    SIDAK_SD must be 3p and 3p (smallest p first), within printed precision.
for e in 5 10 17 20 25 30 40
do
printf '#CHROM\tPOS\tID\tA1\tP\n1\t1\ta\tA\t1e-%s\n1\t2\tb\tA\t0.5\n1\t3\tc\tA\t0.9\n' $e > tmp_sidak.txt
$plink2 --adjust-file tmp_sidak.txt --out tmp_sidak > /dev/null
awk -F '\t' -v p=1e-$e '$2 == "a" { for (i = 7; i <= 8; ++i) { r = $i / (3 * p); if ((r < 0.9999) || (r > 1.0001)) { print "column " i " is " $i " for p = " p; exit 1 } } }' tmp_sidak.adjusted
done

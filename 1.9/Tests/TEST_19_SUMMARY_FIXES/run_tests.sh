#!/bin/bash

# Regression tests for PLINK 1.9 per-sample/per-variant summary fixes: --score
# (genotype and dosage), --q-score-range, --check-sex/--impute-sex,
# --mendel-multigen on chrX, and --freq case-control with clusters.
#
# Usage: ./run_tests.sh {plink 1.9 dir}
# plink (1.9) is taken from {plink 1.9 dir}, or from the system PATH if that
# is empty or omitted.

set -uo pipefail

if [[ -n "${1:-}" ]]; then
    # Each check runs one level further down.
    case "$1" in
        /*) plink19="$1/plink" ;;
        *) plink19="../$1/plink" ;;
    esac
else
    plink19=plink
fi
plink() {
    command "$plink19" --memory 64 "$@"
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

fresh() {
    cd "$top" || exit 1
    rm -rf tmp_case
    mkdir tmp_case && cd tmp_case || exit 1
}
top=$(pwd)

# fixture {prefix} {.fam text} {.bim text} {.bed bytes after the magic number}
fixture() {
    printf '%b' "$2" > "$1.fam"
    printf '%b' "$3" > "$1.bim"
    printf "\\x6c\\x1b\\x01$4" > "$1.bed"
}
bed_hex() {
    od -An -tx1 -j3 "$1" | tr -d ' \n'
}
# rejected {description} {expected message} {plink args...}: the command must
# exit cleanly with the given (word-wrapped) message.
rejected() {
    local desc=$1 msg=$2 output status
    shift 2
    output=$(plink "$@" 2>&1)
    status=$?
    test $status -ne 0 && test $status -lt 128 &&
        echo "$output" | tr '\n' ' ' | grep -F "$msg" > /dev/null
    check "$desc" $?
}
# last_col {.profile file}: final column, space-separated
last_col() {
    awk 'NR > 1 { printf "%s ", $NF }' "$1"
}

FOUR='F 1 0 0 1 2\nF 2 0 0 2 1\nF 3 0 0 1 1\nF 4 0 0 2 2\n'
# a: A1/A1, het, A2/A2, missing.  b: A1/A1, A1/A1, het, A2/A2.
score_fixture() {
    fresh
    fixture x "$FOUR" '1 a 0 100 A G\n1 b 0 200 A G\n' '\x78\xe0'
    printf 'SNP A1 A2 F 1 F 2 F 3 F 4\na A G 1 0.5 0 NA\nb A G 1 1 0.5 0\n' > dos
    printf 'a A 1\nb A 1\n' > w
    printf 'a 1\nb 2\n' > q
}

# Everything below should hold for both --score implementations.
for mode in genotype dosage; do
    if [[ $mode == genotype ]]; then
        src="--bfile x"
        avg=""
    else
        src="--fam x.fam --dosage dos format=1"
        avg="no-sum"
    fi

    score_fixture

    # Later ranges with the same name overwrote earlier reports.
    printf 'same 1 1\nother 0 5\nsame 2 2\n' > r
    rejected "$mode --q-score-range rejects duplicate range names" \
        "Duplicate range name 'same'" \
        $src --score w $avg --q-score-range r q --out dup
    test -z "$(ls | grep '^dup.*profile$')"
    check "$mode --q-score-range writes nothing on duplicate names" $?

    # On macOS and Windows, these are the same file by default.
    printf 'lo 1 1\nLO 2 2\n' > r
    case "$(uname)" in
        Darwin|MINGW*|MSYS*|CYGWIN*) ignore_case=1 ;;
        *) ignore_case=0 ;;
    esac
    if [[ $ignore_case -eq 1 ]]; then
        rejected "$mode --q-score-range rejects names differing only in case" \
            "Duplicate range name 'lo'" \
            $src --score w $avg --q-score-range r q --out dup
    else
        plink $src --score w $avg --q-score-range r q --out dup > /dev/null 2>&1 &&
            test -s dup.lo.profile && test -s dup.LO.profile
        check "$mode --q-score-range allows names differing only in case" $?
    fi

    # Numeric prefixes and nonfinite values were accepted as weights.
    for bad in 1,5 1e400 nan inf 0.5x; do
        printf 'a A %s\n' "$bad" > w_bad
        rejected "$mode --score rejects weight '$bad'" "No valid entries" \
            $src --score w_bad $avg --out bad
    done
    printf 'a A 1,5\nb A 1\n' > w_bad
    printf 'b A 1\n' > w_b
    plink $src --score w_bad $avg --out bad > /dev/null 2>&1
    plink $src --score w_b $avg --out good > /dev/null 2>&1
    cmp -s bad.profile good.profile
    check "$mode --score skips only the invalid line" $?

    # Same for range keys and bounds; infinite bounds remain valid.
    printf 'lo 1 1\nbad 1,5 9\nall -inf inf\n' > r
    printf 'a 1\nb 2,5\n' > q_bad
    printf 'a A 1\n' > w_a
    plink $src --score w $avg --q-score-range r q_bad --out out > /dev/null 2>&1
    plink $src --score w_a $avg --out good > /dev/null 2>&1
    test ! -e out.bad.profile && cmp -s out.lo.profile good.profile &&
        cmp -s out.all.profile good.profile
    check "$mode --q-score-range requires complete numeric tokens" $?

    # A large weight in one range zeroed out later ranges' scores.
    printf 'a A 1e20\nb A 1\n' > w_big
    printf 'r1 1 1\nr2 2 2\n' > r
    plink $src --score w_big $avg --q-score-range r q --out out > /dev/null 2>&1
    plink $src --score w_b $avg --out good > /dev/null 2>&1
    cmp -s out.r2.profile good.profile
    check "$mode --q-score-range scores are independent" $?

    # Averages over zero observations depended on the weight.
    for wt in 0 1 -2; do
        printf 'a A %s\n' "$wt" > w_one
        plink $src --score w_one $avg no-mean-imputation --out out > /dev/null 2>&1
        test "$(awk 'NR == 5 { print $NF }' out.profile)" = nan
        check "$mode --score average over no observations is nan (weight $wt)" $?
    done

    # Small scores were compared to an absolute cutoff in the dosage case.
    printf 'a A 1e-14\nb A 0\n' > w_tiny
    plink $src --score w_tiny sum --out out > /dev/null 2>&1
    test "$(awk 'NR == 2 { print ($NF > 0) }' out.profile)" = 1
    check "$mode --score keeps small nonzero scores" $?

    # The defaulted effect column could collide with the variant ID column.
    printf 'A a 1\n' > cols
    rejected "$mode --score 2 1 is rejected cleanly" "column numbers cannot match" \
        $src --score cols 2 1 --out out
    plink $src --score cols 2 1 3 $avg --out out > /dev/null 2>&1 &&
        cmp -s out.profile <(plink $src --score w_a $avg --out good > /dev/null 2>&1; cat good.profile)
    check "$mode --score 2 1 3 works" $?
done

# include-cnt reported the number of scored variants, not observations.
score_fixture
for impute in "" no-mean-imputation; do
    plink --fam x.fam --dosage dos format=1 --score w include-cnt no-sum $impute \
          --out out > /dev/null 2>&1
    test "$(awk 'NR > 1 { printf "%s ", $4 }' out.profile)" = "2 2 2 1 "
    check "dosage include-cnt excludes missing dosages ($impute)" $?
done

# A large weight shouldn't affect samples with zero dosage there, like sample 3.
printf 'a A 1e20\nb A 1\n' > w_big
plink --fam x.fam --dosage dos format=1 --score w_big sum --out out > /dev/null 2>&1
printf 'b A 1\n' > w_b
plink --fam x.fam --dosage dos format=1 --score w_b sum --out good > /dev/null 2>&1
test "$(awk 'NR == 4 { print ($NF > 0), $NF }' out.profile)" = \
     "$(awk 'NR == 4 { print 1, $NF }' good.profile)"
check "dosage --score keeps scores much smaller than an unused weight" $?

# Similarly, a weight of 1 shouldn't affect a sample with zero dosage there.
printf 'a A 1\nb A 1e-17\n' > w_tiny
plink --fam x.fam --dosage dos format=1 --score w_tiny sum --out out > /dev/null 2>&1
printf 'b A 1e-17\n' > w_b
plink --fam x.fam --dosage dos format=1 --score w_b sum --out good > /dev/null 2>&1
test "$(awk 'NR == 4 { print ($NF > 0), $NF }' out.profile)" = \
     "$(awk 'NR == 4 { print 1, $NF }' good.profile)"
check "dosage --score keeps tiny scores when a larger weight is unused" $?
# Rounding error from actual cancellation is still cleaned up.
printf 'SNP A1 A2 F 1 F 2 F 3 F 4\na A G 0.1 1 0 0\nb A G 0.2 0 0 0\nc A G 0.3 0 0 0\n' > dos_cancel
printf 'a A 1\nb A 1\nc A -1\n' > w_cancel
plink --fam x.fam --dosage dos_cancel format=1 --score w_cancel sum --out out > /dev/null 2>&1
test "$(last_col out.profile | awk '{ print $1, ($2 > 0) }')" = "0 1"
check "dosage --score still rounds cancelled scores to zero" $?

# ...but a remainder which isn't tiny is kept, no matter how large the weights.
printf 'SNP A1 A2 F 1 F 2 F 3 F 4\na A G 2 0 0 0\nb A G 2 0 0 0\n' > dos_two
printf 'a A 100000000000000\nb A -99999999999999\n' > w_cancel
plink --fam x.fam --dosage dos_two format=1 --score w_cancel sum --out out > /dev/null 2>&1
test "$(awk 'NR == 2 { print $NF }' out.profile)" = 1
check "dosage --score keeps the difference between large weights" $?
printf 'a A 1e308\nb A -9e307\n' > w_cancel
plink --fam x.fam --dosage dos_two format=1 --score w_cancel sum --out out > /dev/null 2>&1
test "$(awk 'NR == 2 { print $NF }' out.profile)" = 1e+307
check "dosage --score handles an overflowing sum of absolute values" $?

# --q-score-range can be read from a pipe.
printf 'r1 1 1\n' | plink --bfile x --score w --q-score-range /dev/stdin q --out out > /dev/null 2>&1 &&
    test -s out.r1.profile
check "--q-score-range range file can be a pipe" $?

# NaN thresholds disabled sex calls.
fresh
fixture x "$FOUR" '23 a 0 100 A G\n23 b 0 200 A G\n' '\xf0\xf0'
rejected "--check-sex rejects a nan ceiling" "Invalid --check-sex female" \
    --bfile x --check-sex nan 0.8 --out out
rejected "--check-sex rejects a nan floor" "Invalid --check-sex male" \
    --bfile x --check-sex 0.2 nan --out out
rejected "--impute-sex rejects a nan ceiling" "Invalid --impute-sex female" \
    --bfile x --impute-sex nan 0.8 --make-bed --out out
rejected "--impute-sex rejects a nan floor" "Invalid --impute-sex male" \
    --bfile x --impute-sex 0.2 nan --make-bed --out out

# --set-hh-missing used the pre-imputation sexes to decide whether there was
# anything to do.
fresh
fixture x 'F 1 0 0 2 2\nF 2 0 0 2 1\n' '23 x 0 100 A G\n24 y 0 200 A G\n' '\x0e\x04'
plink --bfile x --impute-sex y-only --make-bed --set-hh-missing \
      --keep-allele-order --out out > /dev/null 2>&1 &&
    test "$(bed_hex out.bed)" = 0d04
check "--impute-sex --set-hh-missing cleans newly haploid X calls" $?
# Y calls of a newly female sample (#2: 1 of 2 Y calls nonmissing)
fixture y 'F 1 0 0 1 2\nF 2 0 0 1 1\n' '24 y1 0 100 A G\n24 y2 0 200 A G\n24 y3 0 300 A G\n' '\x00\x04\x04'
plink --bfile y --impute-sex y-only 1 3 --make-bed --set-hh-missing \
      --keep-allele-order --out out > /dev/null 2>&1 &&
    test "$(awk '{ printf "%s", $5 }' out.fam)" = 12 &&
    test "$(bed_hex out.bed)" = 040404
check "--impute-sex --set-hh-missing erases newly nonmale Y calls" $?

# Without --set-hh-missing, --recode vcf truncated a newly haploid het call to
# one allele.  With no het calls, haploid output is still used.
bim=
for i in 1 2 3 4 5 6 7 8 9; do bim="${bim}23 v$i 0 ${i}00 A G\n"; done
rest='\xf0\xf0\xf0\xf0\xf0\xf0\xf0\xf0'
F4='F 1 0 0 2 1\nF 2 0 0 2 1\nF 3 0 0 2 1\nF 4 0 0 2 1\n'
fixture het "$F4" "$bim" "\\xf2$rest"
fixture hom "$F4" "$bim" "\\xf0$rest"
for p in het hom; do
    plink --bfile $p --impute-sex 0.2 0.5 --recode vcf --keep-allele-order \
          --out $p > /dev/null 2>&1
done
test "$(awk '$3 == "v1" { print $10, $11 }' het.vcf)" = "0/1 1/1" &&
    test "$(awk '$3 == "v1" { print $10, $11 }' hom.vcf)" = "1 1"
check "--impute-sex --recode vcf keeps newly haploid het calls" $?

# Conversely, the original sexes' het. haploids don't matter when the sample is
# now female: this must match imputing and exporting separately.
fixture old 'F 1 0 0 1 1\nF 2 0 0 2 1\nF 3 0 0 2 1\n' "$bim" \
    '\x32\x32\x32\x32\x32\x32\x32\x32\x32'
plink --bfile old --impute-sex 0.2 0.5 --recode vcf --keep-allele-order \
      --out direct > /dev/null 2>&1
plink --bfile old --impute-sex 0.2 0.5 --make-bed --keep-allele-order \
      --out step1 > /dev/null 2>&1
plink --bfile step1 --recode vcf --keep-allele-order --out step2 > /dev/null 2>&1
test "$(awk '$3 == "v1" { print $10, $11, $12 }' direct.vcf)" = "0/1 1 0" &&
    test "$(grep -v '^##' direct.vcf)" = "$(grep -v '^##' step2.vcf)"
check "--impute-sex --recode vcf ignores obsolete het. haploids" $?

# A missing male's X genotype was only inferred when his father matched his
# mother.
fresh
fixture x 'F gf 0 0 1 1\nF gm 0 0 2 1\nF dad gf gm 1 1\nF mom 0 0 2 1\nF kid dad mom 2 1\n' \
    '1 aut 0 300 A G\n23 diff 0 100 A G\n23 same 0 200 A G\n' '\xd3\x03\xd3\x03\xd0\x03'
plink --bfile x --mendel --mendel-multigen --keep-allele-order --out out > /dev/null 2>&1
# (the autosomal genotype is still a het, which is compatible)
test "$(awk 'NR > 1 { printf "%s:%s ", $2, $3 }' out.lmendel)" = "aut:0 diff:1 same:1 "
check "--mendel-multigen infers a male's X from his mother alone" $?
plink --bfile x --chr 23 --set-me-missing --mendel-multigen --make-bed \
      --keep-allele-order --out out > /dev/null 2>&1 &&
    test "$(bed_hex out.bed)" = d301d001
check "--set-me-missing --mendel-multigen agrees" $?

# Cluster stratification silently won over case/control.
score_fixture
printf 'F 1 A\nF 2 A\nF 3 B\nF 4 B\n' > cl
rejected "--freq case-control --within is rejected" "cannot be used with --within" \
    --bfile x --within cl --freq case-control --out out
rejected "--freq case-control --family is rejected" "cannot be used with --within" \
    --bfile x --family --freq case-control --out out

cd "$top" && rm -rf tmp_case
exit $failed

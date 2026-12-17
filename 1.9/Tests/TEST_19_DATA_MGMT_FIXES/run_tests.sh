#!/bin/bash

# Regression tests for PLINK 1.9 data management fixes: outputs that would
# replace their own inputs, sex masks under --indiv-sort/--set-me-missing,
# filtered --recode fastphase, --recode list/rlist, --write-snplist
# --allow-no-vars, and --merge-list .fam comments.  Each check failed before
# its fix.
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

# Each check runs in a fresh directory, since several deliberately aim outputs
# at their inputs.
fresh() {
    cd "$top" || exit 1
    rm -rf tmp_case
    mkdir tmp_case && cd tmp_case || exit 1
}
top=$(pwd)

# fixture {prefix} {.fam text} {.bim text} {.bed bytes after the magic number}
# All fixtures have at most 4 samples, so each variant is one .bed byte; the
# low bits are the first sample.
fixture() {
    printf '%b' "$2" > "$1.fam"
    printf '%b' "$3" > "$1.bim"
    printf "\\x6c\\x1b\\x01$4" > "$1.bed"
}
PAIR='F 2 0 0 1 -9\nF 1 0 0 2 -9\n'
FOUR="F 4 0 0 1 -9\nF 3 0 0 2 -9\n$PAIR"
bed_hex() {
    od -An -tx1 -j3 "$1" | tr -d ' \n'
}
# x.bed/x.bim/x.fam checksums, to detect any change to the input fileset.
x_sums() {
    cksum x.bed x.bim x.fam
}
make_x() {
    fixture x "$FOUR" '1 a 0 100 A G\n1 b 0 101 C T\n' '\xe0\x6f'
}

# x and y, in a fresh directory, with x's checksums in $before.
merge_setup() {
    fresh
    make_x
    fixture y "$FOUR" '2 d 0 100 A T\n' '\xca'
    printf 'x\ny\n' > inputs
    before=$(x_sums)
}

# --merge-list wrote the merged .fam and truncated the merged .bed before
# reading a listed input with the same name.
merge_setup
plink --merge-list inputs --out x > /dev/null 2>&1
test $? -ne 0 && test "$(x_sums)" = "$before"
check "--merge-list rejects an output that is also an input" $?

# Same for the final --make-bed fileset written after the '-merge' one.
merge_setup
plink --merge-list inputs --make-bed --out x > /dev/null 2>&1
test $? -ne 0 && test "$(x_sums)" = "$before"
check "--merge-list --make-bed rejects a final output that is also an input" $?

# ...and for --bmerge without --make-bed.
merge_setup
plink --bfile x --bmerge y --out x > /dev/null 2>&1
test $? -ne 0 && test "$(x_sums)" = "$before"
check "--bmerge rejects an output that is also an input" $?

# The existing same-prefix --make-bed backup still works with a merge.
merge_setup
for ext in bed bim fam; do cp x.$ext orig.$ext; done
plink --bfile x --bmerge y --make-bed --out x > /dev/null 2>&1 &&
    cmp -s x.bed~ orig.bed && cmp -s x.bim~ orig.bim && cmp -s x.fam~ orig.fam
check "--bfile x --bmerge y --make-bed --out x backs up x" $?

# --make-bed compared only .bed paths, so a hard link escaped the backup.
fresh
make_x
before=$(x_sums)
ln x.bed alias.bed
plink --bfile x --snp a --make-bed --out alias > /dev/null 2>&1
test $? -ne 0 && test "$(x_sums)" = "$before"
check "--make-bed rejects an output hard-linked to an input" $?

# A cross-suffix collision (here the output .fam is the input .bim) is never
# a backup case.
fresh
make_x
cp x.bim z.fam
before=$(cksum z.fam)
plink --bed x.bed --bim z.fam --fam x.fam --make-bed --out z > /dev/null 2>&1
test $? -ne 0 && test "$(cksum z.fam)" = "$before"
check "--make-bed rejects an output .fam that is the input .bim" $?

# The supported same-prefix backup is unchanged.
fresh
make_x
for ext in bed bim fam; do cp x.$ext orig.$ext; done
plink --bfile x --keep-allele-order --make-bed --out x > /dev/null 2>&1 &&
    cmp -s x.bed~ orig.bed && cmp -s x.bim~ orig.bim && cmp -s x.fam~ orig.fam &&
    cmp -s x.bed orig.bed
check "--make-bed --out {input prefix} still backs up the input" $?

# --recode lgen, lgen-ref and rlist wrote a filtered .fam over the input .fam.
for fmt in lgen lgen-ref rlist; do
    fresh
    make_x
    before=$(x_sums)
    plink --bfile x --filter-females --recode $fmt --out x > /dev/null 2>&1
    test $? -ne 0 && test "$(x_sums)" = "$before"
    check "--recode $fmt rejects an output .fam that is the input .fam" $?
done

# --make-bed --indiv-sort applied X/Y edits through an unsorted male mask.
# IID 2 is male, IID 1 female; both are heterozygous on X and missing on Y.
fresh
fixture x "$PAIR" '23 xhet 0 100 A G\n24 ymiss 0 101 A G\n' '\x0a\x05'
plink --bfile x --make-bed --indiv-sort natural --set-hh-missing \
      --keep-allele-order --out out > /dev/null 2>&1 &&
    test "$(bed_hex out.bed)" = 0605
check "--indiv-sort --set-hh-missing erases the male X heterozygote" $?
plink --bfile x --make-bed --indiv-sort natural --fill-missing-a2 \
      --keep-allele-order --out out > /dev/null 2>&1 &&
    test "$(bed_hex out.bed)" = 0a0d
check "--indiv-sort --fill-missing-a2 fills the male Y call" $?

# --set-me-missing --set-hh-missing inverted the male mask on X.  The trio is
# consistent; 'other' is a heterozygous male.
fresh
fixture x 'F dad 0 0 1 -9\nF mom 0 0 2 -9\nF girl dad mom 2 -9\nF other 0 0 1 -9\n' \
        '23 xhet 0 100 A G\n' '\xac'
plink --bfile x --make-bed --keep-allele-order --set-me-missing \
      --set-hh-missing --out out > /dev/null 2>&1 &&
    test "$(bed_hex out.bed)" = 6c
check "--set-me-missing --set-hh-missing keeps the daughter's X call" $?

# Filtered --recode fastphase read past the retained variants.
fresh
plink --dummy 30 200 0.1 --seed 3 --make-bed --out d > /dev/null 2>&1
awk 'NR % 3 != 1 { print $2 }' d.bim > ex
plink --bfile d --exclude ex --make-bed --out sub > /dev/null 2>&1
fp_ok=0
for fmt in fastphase fastphase-1chr; do
    rm -f ./*.inp
    plink --bfile d --exclude ex --recode $fmt --out a > /dev/null 2>&1 || fp_ok=1
    plink --bfile sub --recode $fmt --out b > /dev/null 2>&1 || fp_ok=1
    for f in a*.inp; do
        cmp -s "$f" "b${f#a}" || fp_ok=1
    done
done
check "filtered --recode fastphase matches an exported subset" $fp_ok

# --recode list/rlist omit-nonmale-y lost the .bed position after a Y variant
# with no retained samples.
for fmt in list rlist; do
    fresh
    fixture x "$PAIR" '24 y 0 100 A G\n26 mt 0 101 C T\n' '\x05\x0f'
    plink --bfile x --filter-females --keep-allele-order --recode $fmt \
          omit-nonmale-y --out out > /dev/null 2>&1
    if [[ $fmt == list ]]; then
        grep -q '^26 mt TT F 1$' out.list
    else
        ! grep -q mt out.rlist
    fi
    check "--recode $fmt omit-nonmale-y keeps later variants aligned" $?
done

# --recode list/rlist 01 wrote the input missing code, so missing calls looked
# like A1 homozygotes.
fresh
fixture x "$FOUR" '1 v 0 100 A G\n' '\xe4'
plink --bfile x --keep-allele-order --recode list 01 \
      --output-missing-genotype N --out out > /dev/null 2>&1 &&
    grep -q '^1 v NN F 3$' out.list
check "--recode list 01 writes the output missing code" $?
plink --bfile x --keep-allele-order --recode rlist 01 \
      --output-missing-genotype N --out out > /dev/null 2>&1 &&
    grep -q '^v NIL N N F 3$' out.rlist
check "--recode rlist 01 writes the output missing code" $?

# --write-snplist --allow-no-vars left an earlier run's list behind.
fresh
fixture x "$PAIR" '1 a 0 100 A G\n' '\x0a'
echo absent > none
plink --bfile x --write-snplist --out out > /dev/null 2>&1
plink --bfile x --extract none --allow-no-vars --write-snplist --out out > /dev/null 2>&1 &&
    test -f out.snplist && test ! -s out.snplist
check "--write-snplist --allow-no-vars writes an empty list" $?

# A '#' line in a --merge-list .fam passed the sample scan but not the
# genotype pass.
fresh
fixture x "# family information\n$PAIR" '1 a 0 100 A G\n' '\x0a'
fixture y "$PAIR" '2 b 0 100 A T\n' '\x0a'
printf 'x\ny\n' > inputs
plink --merge-list inputs --out out > /dev/null 2>&1 &&
    test "$(bed_hex out.bed)" = 0a0a
check "--merge-list skips .fam comment lines" $?

cd "$top" && rm -rf tmp_case
exit $failed

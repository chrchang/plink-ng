#!/bin/bash

# Regression tests for PLINK 1.9 data management fixes: outputs that would
# replace their own inputs, sex masks under --indiv-sort/--set-me-missing,
# filtered --recode fastphase, --recode list/rlist, --write-snplist
# --allow-no-vars, and --merge-list .fam comments.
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
# Names, link targets and contents of everything in the current directory
# except .log files, which every run writes.  A rejected command must leave
# this unchanged.
dir_state() {
    ls -lA | awk '$NF !~ /\.log$/ && NR > 1 { print $1, $NF, $(NF-1), $(NF-2) }'
    find . -type f ! -name '*.log' | sort | xargs cksum
}
# rejected {description} {expected message} {plink args...}: the command must
# fail with the given error message, and leave the directory unchanged.
rejected() {
    local desc=$1 msg=$2 before output status
    shift 2
    before=$(dir_state)
    output=$(plink "$@" 2>&1)
    status=$?
    # (messages are word-wrapped)
    test $status -ne 0 && test "$(dir_state)" = "$before" &&
        tr '\n' ' ' <<< "$output" | grep -qF "$msg"
    check "$desc" $?
}
# replaces {description} {--out prefix} {input file} {plink args...}: the
# command must warn that the input file is replaced, and write the same files
# as with another prefix.
replaces() {
    local desc=$1 prefix=$2 input=$3 ok=0
    shift 3
    plink "$@" --out ref > /dev/null 2>&1 || ok=1
    rm -f ref.log ref.nosex
    plink "$@" --out "$prefix" > replaces.txt 2>&1 || ok=1
    tr '\n' ' ' < replaces.txt | grep -q "Warning: Output file [^ ]* will replace input file $input" || ok=1
    for f in ref.*; do cmp -s "$f" "$prefix.${f#ref.}" || ok=1; done
    test ! -e "$input~" || ok=1
    rm -f ref.* replaces.txt
    check "$desc" $ok
}
make_x() {
    fixture x "$FOUR" '1 a 0 100 A G\n1 b 0 101 C T\n' '\xe0\x6f'
}

# x and y in a fresh directory, plus a --merge-list file naming both.
merge_setup() {
    fresh
    make_x
    fixture y "$FOUR" '2 d 0 100 A T\n' '\xca'
    printf 'x\ny\n' > inputs
}

# --merge-list wrote the merged .fam and truncated the merged .bed before
# reading a listed input with the same name.
merge_setup
rejected "--merge-list rejects an output that is also an input" \
         "would overwrite input file" \
         --merge-list inputs --out x

# The final --make-bed fileset is written after the inputs have been read, so
# it may replace one, with a warning.
merge_setup
replaces "--merge-list --make-bed warns when it replaces an input" \
         x x.bed --merge-list inputs --make-bed
merge_setup
replaces "--bmerge --make-bed warns when it replaces the second input" \
         y y.bed --bfile x --bmerge y --make-bed

# ...and for --bmerge without --make-bed.
merge_setup
rejected "--bmerge rejects an output that is also an input" \
         "would overwrite input file" \
         --bfile x --bmerge y --out x

# --merge-mode 6/7 write no fileset themselves, but --make-bed still does.
for mode in 6 7; do
    merge_setup
    replaces "--merge-mode $mode --make-bed warns when it replaces a merge input" \
             y y.bed --bfile x --bmerge y --merge-mode $mode --make-bed
done

# --recode outputs are written after the merge too.
for fmt in "" compound-genotypes; do
    merge_setup
    plink --bfile y --recode --out t > /dev/null 2>&1
    # shellcheck disable=SC2086
    replaces "--merge --recode${fmt:+ $fmt} warns when it replaces a merge input" \
             t t.ped --bfile x --merge t.ped t.map --recode $fmt
    merge_setup
    plink --bfile y --recode --out t > /dev/null 2>&1
    echo t.ped t.map > list
    # shellcheck disable=SC2086
    replaces "--merge-list --recode${fmt:+ $fmt} warns when it replaces a merge input" \
             t t.map --bfile x --merge-list list --recode $fmt
    merge_setup
    plink --bfile x --recode --out t > /dev/null 2>&1
    # shellcheck disable=SC2086
    replaces "--file t --bmerge --recode${fmt:+ $fmt} warns when it replaces t.ped" \
             t t.ped --file t --bmerge y --recode $fmt
done
# The existing same-prefix --make-bed backup still works with a merge.
merge_setup
for ext in bed bim fam; do cp x.$ext orig.$ext; done
plink --bfile x --bmerge y --make-bed --out x > /dev/null 2>&1 &&
    cmp -s x.bed~ orig.bed && cmp -s x.bim~ orig.bim && cmp -s x.fam~ orig.fam
check "--bfile x --bmerge y --make-bed --out x backs up x" $?

# The supported same-prefix backup is unchanged, including "./x" vs. "x".
for prefix in x ./x; do
    fresh
    make_x
    for ext in bed bim fam; do cp x.$ext orig.$ext; done
    plink --bfile $prefix --keep-allele-order --make-bed --out x > /dev/null 2>&1 &&
        cmp -s x.bed~ orig.bed && cmp -s x.bim~ orig.bim && cmp -s x.fam~ orig.fam &&
        cmp -s x.bed orig.bed
    check "--bfile $prefix --make-bed --out x still backs up the input" $?
done

# Each file is checked, not just the .bed.
fresh
make_x
cp x.bed other.bed
cp x.bim orig.bim
cp x.fam orig.fam
plink --bed other.bed --bim x.bim --fam x.fam --snp a --filter-females \
      --make-bed --out x > /dev/null 2>&1 &&
    cmp -s x.bim~ orig.bim && cmp -s x.fam~ orig.fam && test ! -e x.bed~
check "--make-bed backs up a .bim and .fam that go with another .bed" $?

# A hard link would still lead to the renamed input.  (These aren't detected on
# Windows, where only full paths are compared.)
for ext in bed bim fam; do
    fresh
    make_x
    ln x.$ext z.$ext
    rejected "--make-bed rejects an output .$ext hard-linked to an input" \
             "are links to the same file" \
             --bfile x --snp a --make-bed --out z
done

# So would the output, if the input name is a symlink to it.
fresh
make_x
ln -s x.bim z.bim
rejected "--make-bed rejects an input .bim symlinked to the output" \
         "are links to the same file" \
         --bed x.bed --bim z.bim --fam x.fam --snp a --make-bed --out x
# The reverse is fine, as is an input symlink with the output's own name.
fresh
make_x
cp x.bim orig.bim
ln -s x.bim z.bim
plink --bed x.bed --bim x.bim --fam x.fam --snp a --make-bed --out z > /dev/null 2>&1 &&
    cmp -s x.bim~ orig.bim && test "$(wc -l < z.bim)" -eq 1
check "--make-bed with an output .bim symlinked to the input backs it up" $?
fresh
make_x
cp x.bim orig.bim
mv x.bim real.bim
ln -s real.bim x.bim
plink --bfile x --snp a --make-bed --out x > /dev/null 2>&1 &&
    cmp -s x.bim~ orig.bim && test "$(wc -l < x.bim)" -eq 1
check "--bfile x --make-bed --out x works when x.bim is a symlink" $?

# Two names for the same symlink.
fresh
make_x
mv x.bim real.bim
ln -s real.bim x.bim
if ln -P x.bim z.bim 2> /dev/null && [[ -L z.bim ]]; then
    rejected "--make-bed rejects an output .bim hard-linked to an input symlink" \
             "are links to the same file" \
             --bfile x --snp a --make-bed --out z
fi

# If an input and its backup name are already links to the same file, renaming
# wouldn't create a separate backup.
for how in "" "--bmerge y"; do
    for ext in bed bim fam; do
        for layout in hard backup-to-input input-to-backup backup-via-input; do
            merge_setup
            case $layout in
                hard) ln x.$ext x.$ext~ ;;
                backup-to-input) ln -s x.$ext x.$ext~ ;;
                input-to-backup) mv x.$ext x.$ext~; ln -s x.$ext~ x.$ext ;;
                backup-via-input)
                    mv x.$ext real; ln -s real x.$ext; ln -s x.$ext x.$ext~ ;;
            esac
            # shellcheck disable=SC2086
            rejected "--make-bed${how:+ $how} rejects linked x.$ext and x.$ext~ ($layout)" \
                     "are links to the same file" \
                     --bfile x $how --snp a --make-bed --out x
        done
    done
done
fresh
make_x
ln -s x.bim x.bim~
ln -s x.bim~ z.bim
rejected "--make-bed rejects an output .bim linked to the input through x.bim~" \
         "are links to the same file" \
         --bfile x --snp a --make-bed --out z

# Nothing is renamed if an input is missing.
fresh
make_x
mv x.bed other.bed
mv x.fam saved.fam
echo old > x.bim~
rejected "--make-bed with a missing .fam renames nothing" \
         "Error: Failed to open" \
         --bed other.bed --bim x.bim --fam x.fam --make-bed --out x

# The reference and second fileset may share a .fam: the backup must wait until
# the merge has read it.
for mode in 1 7; do
    merge_setup
    mv x.bed other.bed
    for ext in bim fam; do cp x.$ext orig.$ext; done
    ok=0
    for out in ref x; do
        plink --bed other.bed --bim x.bim --fam x.fam --bmerge y.bed y.bim x.fam \
              --merge-mode $mode --make-bed --out $out > /dev/null 2>&1 || ok=1
    done
    for ext in bed bim fam; do cmp -s ref.$ext x.$ext || ok=1; done
    for ext in bim fam; do cmp -s x.$ext~ orig.$ext || ok=1; done
    check "--merge-mode $mode --make-bed backs up a shared .fam after the merge" $ok
done

# --keep-autoconv writes its fileset before the merge inputs are read.
merge_setup
cp x.bim y.bim
printf '\x6c\x1b\x01\x00\x00' > y.bed
plink --bfile x --recode --out t > /dev/null 2>&1
rejected "--keep-autoconv --bmerge rejects a kept fileset over a merge input" \
         "would overwrite input file" \
         --file t --keep-autoconv --bmerge y --merge-mode 6 --out y
plink --bfile x --recode --out u > /dev/null 2>&1
cp y.bed z.bed
plink --file t --keep-autoconv --merge u --merge-mode 6 --out z > /dev/null 2>&1 &&
    grep -q 'for a concordance rate of 1' z.log
check "--keep-autoconv --merge --merge-mode 6 may replace unrelated files" $?
rejected "--keep-autoconv --bmerge rejects a missing fileset" \
         "Error: Failed to open" \
         --file t --keep-autoconv --bmerge missing --merge-mode 6 --out missing
rejected "--keep-autoconv --bmerge rejects a missing .bed" \
         "Error: Failed to open" \
         --file t --keep-autoconv --bmerge new.bed x.bim x.fam --merge-mode 6 --out new
rejected "--keep-autoconv --merge-list is rejected" \
         "Error: --keep-autoconv cannot be used with --merge-list." \
         --file t --keep-autoconv --merge-list inputs --recode lgen --out y
plink --file t --keep-autoconv --bmerge y --merge-mode 6 --out z > /dev/null 2>&1 &&
    grep -q 'for a concordance rate of 0.28' z.log
check "--keep-autoconv --bmerge --merge-mode 6 works with another prefix" $?

# --recode lgen, lgen-ref and rlist write a filtered .fam over the input .fam,
# which is already in memory: just a warning.
for fmt in lgen lgen-ref rlist; do
    fresh
    make_x
    replaces "--recode $fmt warns when it replaces the input .fam" \
             x x.fam --bfile x --filter-females --recode $fmt
done

# Text inputs are checked under their original names, not the autoconverted
# ones.
fresh
make_x
plink --bfile x --recode --out t > /dev/null 2>&1
replaces "--file t --recode lgen --out t warns when it replaces t.map" \
         t t.map --file t --snp a --recode lgen
fresh
make_x
plink --bfile x --recode --out t > /dev/null 2>&1
replaces "--file t --recode --out t warns when it replaces t.ped" \
         t t.ped --file t --snp a --recode
for bgz in "" bgz; do
    fresh
    make_x
    # shellcheck disable=SC2086
    plink --bfile x --recode vcf $bgz --out t > /dev/null 2>&1
    f=t.vcf${bgz:+.gz}
    # shellcheck disable=SC2086
    replaces "--vcf $f --recode vcf${bgz:+ $bgz} --out t warns when it replaces $f" \
             t $f --vcf $f --snp a --recode vcf $bgz
done
fresh
make_x
plink --bfile x --recode lgen --out t > /dev/null 2>&1
replaces "--lfile t --recode rlist --out t warns when it replaces t.fam" \
         t t.fam --lfile t --filter-females --recode rlist
fresh
make_x
plink --bfile x --recode lgen --out t > /dev/null 2>&1
replaces "--lfile t --make-bed --out t warns when it replaces t.fam" \
         t t.fam --lfile t --filter-females --make-bed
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
    status=$?
    if [[ $fmt == list ]]; then
        test $status -eq 0 && grep -q '^26 mt TT F 1$' out.list
    else
        # no retained sample has a nonmissing call
        test $status -eq 0 && test -f out.rlist && test ! -s out.rlist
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

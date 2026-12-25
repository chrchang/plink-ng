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
# rejected {description} {plink args...}: the command must fail and leave the
# directory unchanged.
rejected() {
    local desc=$1
    shift
    local before
    before=$(dir_state)
    plink "$@" > /dev/null 2>&1
    test $? -ne 0 && test "$(dir_state)" = "$before"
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
merge_setup
ln -s y.bed z.map
replaces "--bmerge --recode warns when z.map is linked to a merge input" \
         z y.bed --bfile x --bmerge y --recode

# The existing same-prefix --make-bed backup still works with a merge.
merge_setup
for ext in bed bim fam; do cp x.$ext orig.$ext; done
plink --bfile x --bmerge y --make-bed --out x > /dev/null 2>&1 &&
    cmp -s x.bed~ orig.bed && cmp -s x.bim~ orig.bim && cmp -s x.fam~ orig.fam
check "--bfile x --bmerge y --make-bed --out x backs up x" $?

# A backup destination must not be a merge input.
merge_setup
fixture 'x.bed~' "$FOUR" '3 c 0 100 A T\n3 d 0 101 C G\n' '\xca\xac'
mv 'x.bed~.bim' 'x.bim~'
mv 'x.bed~.fam' 'x.fam~'
mv 'x.bed~.bed' 'x.bed~'
rejected "--make-bed rejects a backup destination that is a merge input" \
         --bfile x --bmerge 'x.bed~' 'x.bim~' 'x.fam~' --make-bed --out x

# --make-bed compared only .bed paths, so a hard link escaped the backup.
fresh
make_x
ln x.bed alias.bed
rejected "--make-bed rejects an output hard-linked to an input" \
         --bfile x --snp a --make-bed --out alias

# A rejected hard link must not have replaced an earlier backup on the way.
fresh
make_x
printf '1 old 0 100 A G\n' > 'x.bim~'
ln x.bim alias.bim
rejected "--make-bed rejects a hard link before touching earlier backups" \
         --bfile x --snp a --make-bed --out alias

# Symlinks to a single input file must be rejected too, before the input is
# renamed (which would leave the link dangling and let --make-bed recreate
# the input with the wrong sample count).
for ext in bed fam; do
    fresh
    make_x
    ln -s x.$ext alias.$ext
    rejected "--make-bed rejects an output .$ext symlinked to an input" \
             --bfile x --keep-allele-order --filter-females --make-bed --out alias
done

# A cross-suffix collision (here the output .fam is the input .bim) is never
# a backup case.
fresh
make_x
cp x.bim z.fam
rejected "--make-bed rejects an output .fam that is the input .bim" \
         --bed x.bed --bim z.fam --fam x.fam --make-bed --out z

# If a rename fails partway, the earlier ones are undone.
fresh
make_x
mkdir 'x.bim~'
rejected "--make-bed with an unusable backup name leaves the input in place" \
         --bfile x --make-bed --out x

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
# The conversion itself must not replace its own input.
fresh
make_x
plink --bfile x --recode --out t > /dev/null 2>&1
ln -s t.ped z.bed
rejected "--file t --out z rejects z.bed linked to t.ped" --file t --out z

# --keep-autoconv with --recode lgen would write the same .fam twice; this is
# rejected before anything is written, whatever the prefix.
fresh
make_x
plink --bfile x --recode --out t > /dev/null 2>&1
rejected "--keep-autoconv --recode lgen is rejected up front" \
         --file t --keep-autoconv --recode lgen --out z

# Autoconversion's temporary fileset must not replace (and later delete) an
# existing fileset that happens to have its name.
for how in bmerge merge-list; do
    fresh
    make_x
    plink --bfile x --recode --out t > /dev/null 2>&1
    fixture z-temporary "$FOUR" '3 c 0 100 A T\n3 d 0 101 C G\n' '\xca\xac'
    for ext in bed bim fam; do cp z-temporary.$ext orig.$ext; done
    echo z-temporary > inputs
    if [[ $how == bmerge ]]; then
        plink --file t --bmerge z-temporary --make-bed --out z > /dev/null 2>&1
    else
        plink --file t --merge-list inputs --make-bed --out z > /dev/null 2>&1
    fi
    test $? -eq 0 && test "$(wc -l < z.bim)" -eq 4 &&
        cmp -s z-temporary.bed orig.bed && cmp -s z-temporary.bim orig.bim &&
        cmp -s z-temporary.fam orig.fam
    check "--file + --$how keeps an existing z-temporary fileset" $?
done
fresh
make_x
plink --bfile x --recode lgen --out z-temporary > /dev/null 2>&1
cp z-temporary.fam orig.fam
plink --lfile z-temporary --make-bed --out z > /dev/null 2>&1 &&
    cmp -s z-temporary.fam orig.fam && cmp -s z.fam orig.fam
check "--lfile z-temporary --make-bed --out z keeps z-temporary.fam" $?

# The '-merge' intermediate fileset is checked against text inputs too.
merge_setup
plink --bfile x --recode lgen --out z-merge > /dev/null 2>&1
rejected "--lfile z-merge --bmerge y --make-bed --out z is rejected" \
         --lfile z-merge --bmerge y --make-bed --out z

# A .diff report must not replace a merge input.
merge_setup
ln -s y.bed check.diff
rejected "--merge-mode 7 rejects a .diff report linked to an input" \
         --bfile x --bmerge y --merge-mode 7 --out check
merge_setup
cp y.bed z.diff
rejected "--merge-mode 6 rejects a .diff report that is an input" \
         --bfile x --bmerge z.diff y.bim y.fam --merge-mode 6 --out z

# A backup destination named elsewhere on the command line is still to be
# read, so it can't be replaced.
fresh
make_x
printf '1 a 0 100 G A\n1 b 0 101 T C\n' > 'x.bim~'
rejected "--make-bed rejects a backup destination used by --a2-allele" \
         --bfile x --a2-allele 'x.bim~' 6 2 --make-bed --out x
fresh
make_x
printf 'F 1\nF 2\nF 3\nF 4\n' > 'x.fam~'
rejected "--make-bed rejects a backup destination used by --indiv-sort" \
         --bfile x --indiv-sort file 'x.fam~' --make-bed --out x

# ...including when the arguments come from --script or --rerun, and when
# the named file doesn't exist yet.
fresh
make_x
printf '1 a 0 100 G A\n1 b 0 101 T C\n' > 'x.bim~'
echo "--bfile x --a2-allele x.bim~ 6 2 --make-bed --out x" > commands
rejected "--script: --make-bed rejects a backup destination used by --a2-allele" \
         --script commands
fresh
make_x
printf '1 a 0 100 G A\n1 b 0 101 T C\n' > 'x.bim~'
plink --bfile x --a2-allele 'x.bim~' 6 2 --make-bed --out control > /dev/null 2>&1
rejected "--rerun: --make-bed rejects a backup destination used by --a2-allele" \
         --rerun control.log --out x
fresh
make_x
rejected "--make-bed rejects a missing backup destination used by --a2-allele" \
         --bfile x --a2-allele 'x.bim~' 6 2 --make-bed --out x

# A hard link from a --recode output to an input that --make-bed backs up
# still reaches the backup.
for ext in bed bim; do
    fresh
    make_x
    ln x.$ext x.map
    rejected "--make-bed --recode lgen rejects x.map hard-linked to x.$ext" \
             --bfile x --make-bed --recode lgen --out x
done
merge_setup
ln x.bed x.map
rejected "--bmerge --make-bed --recode lgen rejects x.map hard-linked to x.bed" \
         --bfile x --bmerge y --make-bed --recode lgen --out x

# The temporary fileset must not take the name of a missing input, which
# would then be read from it.
fresh
make_x
plink --bfile x --recode --out t > /dev/null 2>&1
echo sentinel > z-temporary.fam
echo z-temporary2 > inputs
rejected "--merge-list naming a missing z-temporary2 fails" \
         --file t --merge-list inputs --make-bed --out z
fresh
make_x
plink --bfile x --recode --out t > /dev/null 2>&1
rejected "--bmerge naming a missing z-temporary fails" \
         --file t --bmerge z-temporary --make-bed --out z

# Dangling symlinks are names in use, not free scratch names.
fresh
make_x
printf 'old\n' > 'x.bed~'
ln -s missing 'x.bed~.old'
plink --bfile x --make-bed --out x > /dev/null 2>&1 &&
    test -L 'x.bed~.old' && test "$(readlink 'x.bed~.old')" = missing &&
    test ! -e missing
check "--make-bed leaves a dangling x.bed~.old symlink alone" $?
fresh
make_x
plink --bfile x --recode --out t > /dev/null 2>&1
ln -s missing z-temporary.bed
plink --file t --make-bed --out z > /dev/null 2>&1 &&
    test -L z-temporary.bed && test ! -e missing && test "$(wc -l < z.bim)" -eq 2
check "--file autoconversion leaves a dangling z-temporary.bed symlink alone" $?

# --merge-list can be a redirected stream, which can only be opened once.
merge_setup
plink --bfile x --recode --out t > /dev/null 2>&1
echo y > list
plink --file t --merge-list list --make-bed --out control > /dev/null 2>&1
plink --file t --merge-list /dev/stdin --make-bed --out out < list > /dev/null 2>&1 &&
    test "$(wc -l < out.bim)" -eq 3 && cmp -s out.bed control.bed &&
    cmp -s out.bim control.bim && cmp -s out.fam control.fam
check "--file t --merge-list /dev/stdin reads the redirected list" $?
# (a pipe can't be rewound, so it's an error; it must not hang)
mkfifo pipe
echo y > pipe &
writer=$!
plink --file t --merge-list pipe --make-bed --out out2 > /dev/null 2>&1 &
reader=$!
( sleep 20; kill $reader $writer ) > /dev/null 2>&1 &
watchdog=$!
wait $reader
status=$?
{ kill $watchdog; wait $watchdog; } 2> /dev/null
test $status -ne 0 && test $status -lt 128
check "--file t --merge-list {named pipe} fails without hanging" $?

# An output symlinked to a backup destination would overwrite the new backup.
for how in "missing lgen" "existing lgen" "missing" "existing"; do
    fresh
    make_x
    if [[ $how == existing* ]]; then echo old > 'x.bed~'; fi
    ln -s 'x.bed~' x.map
    fmt=${how#*ing}
    # shellcheck disable=SC2086
    rejected "--make-bed --recode$fmt rejects x.map linked to ${how%% *} x.bed~" \
             --bfile x --make-bed --recode $fmt --out x
done
merge_setup
ln -s 'x.bed~' x-merge.bed
rejected "--bmerge --make-bed rejects x-merge.bed linked to x.bed~" \
         --bfile x --bmerge y --make-bed --out x
# ...whatever writes it: the fileset itself, any --recode format, or another
# command.
for ext in bim fam; do
    fresh
    make_x
    mv x.$ext orig.$ext
    ln -s 'x.bed~' x.$ext
    if [[ $ext == bim ]]; then
        inputs=(--bed x.bed --bim orig.bim --fam x.fam)
    else
        inputs=(--bed x.bed --bim x.bim --fam orig.fam)
    fi
    rejected "--make-bed rejects x.$ext linked to x.bed~" \
             "${inputs[@]}" --make-bed --out x
done
fresh
make_x
mv x.fam orig.fam
ln -s 'x.bim~' x.fam
rejected "--make-bed rejects x.fam linked to x.bim~" \
         --bed x.bed --bim x.bim --fam orig.fam --make-bed --out x
for how in "vcf --recode vcf" "vcf.gz --recode vcf bgz" "traw --recode A-transpose" \
           "chr-1.recode.phase.inp --recode fastphase" "frq --freq" \
           "bim.tmp --freq" "genome.gz --genome gz"; do
    fresh
    make_x
    ln -s 'x.bed~' "x.${how%% *}"
    # shellcheck disable=SC2086
    rejected "--make-bed ${how#* } rejects x.${how%% *} linked to x.bed~" \
             --bfile x --make-bed ${how#* } --out x
done
fresh
make_x
ln x.bed x.frq
rejected "--make-bed --freq rejects x.frq hard-linked to x.bed" \
         --bfile x --make-bed --freq --out x
fresh
make_x
mkdir sub
mv x.* sub
ln -s 'x.bed~' sub/x.frq
before=$(cd sub && dir_state)
plink --bfile sub/x --make-bed --freq --out sub/x > /dev/null 2>&1
test $? -ne 0 && test "$(cd sub && dir_state)" = "$before"
check "--make-bed --freq rejects sub/x.frq linked to sub/x.bed~" $?
# Links that can't be outputs are left alone.
fresh
make_x
cp x.bed orig.bed
echo old > 'x.bed~'
ln x.bed x.orig.bed
ln -s 'x.bed~' x.prev.bed
ln -s 'x.bed~' y.frq
ln 'x.bed~' x.hardlink
plink --bfile x --make-bed --freq --out x > /dev/null 2>&1 &&
    cmp -s 'x.bed~' orig.bed && cmp -s x.orig.bed orig.bed &&
    cmp -s x.prev.bed orig.bed && test "$(cat x.hardlink)" = old
check "--make-bed still works next to other links to the input and backup" $?

# Dangling symlinks are followed to the final target, across directories,
# without leaving anything behind.
fresh
make_x
mkdir sub
ln -s sub/ref2 ref
ln -s '../x.bim~' sub/ref2
rejected "--make-bed rejects a missing --a2-allele file linked twice to a backup" \
         --bfile x --a2-allele ref 6 2 --make-bed --out x
fresh
make_x
mkdir sub
ln -s sub/link 'x.bim~'
ln -s target sub/link
ln -s sub/target ref
rejected "--make-bed rejects a missing --a2-allele file behind a linked backup" \
         --bfile x --a2-allele ref 6 2 --make-bed --out x
test -z "$(find . -name target)"
check "...and removes its placeholder" $?
fresh
make_x
ln -s 'x.bed~' 'x.bed~'
rejected "--make-bed rejects a backup destination that can't be resolved" \
         --bfile x --make-bed --out x

fresh
make_x
rm x.bim
rejected "--make-bed with a missing .bim renames nothing" \
         --bfile x --make-bed --out x

# Files written midway through a run must not replace an auxiliary input that
# hasn't been read yet, or stand in for a missing one.
for ref in z-merge.bim ref; do
    merge_setup
    if [[ $ref == ref ]]; then
        ln -s z-merge.bim ref
    else
        printf '1 a 0 100 G A\n1 b 0 101 T C\n' > $ref
    fi
    rejected "--bmerge --make-bed rejects -merge.bim used by --a2-allele $ref" \
             --bfile x --bmerge y --make-bed --a2-allele $ref 6 2 --out z
done
fresh
make_x
plink --bfile x --recode --out t > /dev/null 2>&1
printf '1 a 0 100 G A\n1 b 0 101 T C\n' > z.bim
rejected "--keep-autoconv rejects an output used by --a2-allele" \
         --file t --keep-autoconv --freq --a2-allele z.bim 6 2 --out z
fresh
make_x
ln -s 'x.bim~' ref
rejected "--make-bed rejects a missing --a2-allele file linked to a backup" \
         --bfile x --a2-allele ref 6 2 --make-bed --out x

# Missing merge inputs that the temporary fileset would supply.
for how in bmerge merge-list; do
    fresh
    make_x
    plink --bfile x --recode --out t > /dev/null 2>&1
    for ext in bed bim fam; do ln -s z-temporary.$ext y.$ext; done
    echo y > list
    arg=y
    if [[ $how == merge-list ]]; then arg=list; fi
    rejected "--$how rejects missing inputs linked to z-temporary" \
             --file t --$how $arg --make-bed --out z
done
merge_setup
for ext in bed bim fam; do ln -s z-merge.$ext w.$ext; done
rejected "--bmerge rejects missing inputs linked to z-merge" \
         --bfile x --bmerge w --make-bed --out z
fresh
make_x
if [[ -e X.bed ]]; then
    plink --bfile x --recode --out t > /dev/null 2>&1
    echo Z-temporary > list
    rejected "--merge-list rejects a missing case variant of z-temporary" \
             --file t --merge-list list --make-bed --out z
    rejected "--make-bed rejects a missing case variant of a backup" \
             --bfile x --a2-allele 'X.bim~' 6 2 --make-bed --out x
fi

# An earlier backup is replaced only when the new one is complete.
fresh
make_x
for ext in bed bim fam; do cp x.$ext orig.$ext; printf 'old\n' > x.$ext~; done
plink --bfile x --keep-allele-order --make-bed --out x > /dev/null 2>&1 &&
    cmp -s x.bed~ orig.bed && cmp -s x.bim~ orig.bim && cmp -s x.fam~ orig.fam &&
    test -z "$(ls | grep -F '.old')"
check "--make-bed replaces earlier backups and leaves no stray files" $?

# Same-prefix --lfile conversion reuses the input .fam, as before.
for extra in "" "--freq --keep-autoconv"; do
    fresh
    make_x
    plink --bfile x --recode lgen --out t > /dev/null 2>&1
    cp t.fam orig.fam
    # shellcheck disable=SC2086
    plink --lfile t $extra --out t > /dev/null 2>&1 &&
        cmp -s t.fam orig.fam && plink --bfile t --freq --out t2 > /dev/null 2>&1
    check "--lfile t ${extra:+$extra }--out t still works" $?
done

# A merge with both --make-bed and --recode lgen backs up the reference.
merge_setup
for ext in bed bim fam; do cp x.$ext orig.$ext; done
plink --bfile x --bmerge y --make-bed --recode lgen --out x > /dev/null 2>&1 &&
    cmp -s x.bed~ orig.bed && test "$(wc -l < x.bim)" -eq 3 && test -s x.lgen
check "--bfile x --bmerge y --make-bed --recode lgen --out x works" $?

# --recode conflicts are found before anything is renamed.
merge_setup
ln -s y.bim x.map
rejected "--make-bed --recode lgen checks .map before backing anything up" \
         --bed x.bed --bim y.bim --fam x.fam --make-bed --recode lgen --out x

# A sample-major .bed is transposed to {out}.bed.vmaj after the backup.
smaj() {
    fresh
    fixture x "$FOUR" '1 a 0 100 A G\n1 b 0 200 C T\n' '\xe4\x1b'
    cp x.bed vmaj.bed
    printf '\x6c\x1b\x00\x00\x03\x0c\x0f' > x.bed
}
smaj
ln -s x.bim~ x.bed.vmaj
rejected "--make-bed with x.bed.vmaj linked to x.bim~" --bfile x --make-bed --snp a --out x
smaj
ln x.bim x.bed.vmaj
rejected "--make-bed with x.bed.vmaj hard-linked to x.bim" --bfile x --make-bed --out x
rejected "--freq with x.bed.vmaj hard-linked to x.bim" --bfile x --freq --out x
smaj
mv x.bed x.bed.vmaj
rejected "sample-major --bed x.bed.vmaj --out x" --bed x.bed.vmaj --bim x.bim --fam x.fam --freq --out x
smaj
printf 'a G\nb T\n' > x.bed.vmaj
rejected "sample-major .bed with --a2-allele x.bed.vmaj" --bfile x --a2-allele x.bed.vmaj --make-bed --out x
smaj
cp x.bed orig.bed
echo leftover > x.bed.vmaj
plink --bfile x --make-bed --keep-allele-order --out x > /dev/null 2>&1 &&
    cmp -s x.bed~ orig.bed && test "$(wc -l < x.bim)" -eq 2 && test "$(wc -c < x.bed)" -eq 5
check "sample-major --bfile x --make-bed --out x works" $?
# An already variant-major x.bed.vmaj isn't rewritten.
smaj
mv vmaj.bed x.bed.vmaj
cp x.bed.vmaj orig.vmaj
plink --bed x.bed.vmaj --bim x.bim --fam x.fam --freq --out x > /dev/null 2>&1 &&
    cmp -s x.bed.vmaj orig.vmaj
check "variant-major --bed x.bed.vmaj --out x works" $?

# A phenotype name can put 'bed' in the middle of an output filename.
pheno_setup() {
    fresh
    plink --dummy 100 10 --seed 1 --make-bed --out x > /dev/null 2>&1
    awk 'BEGIN {print "FID IID bed"} {print $1,$2,NR+0.5}' x.fam > phen
}
pheno_setup
ln -s x.bed~ x.bed.qassoc
rejected "--make-bed with x.bed.qassoc linked to x.bed~" \
         --bfile x --pheno phen --all-pheno --make-bed --assoc --out x
rm x.bed.qassoc
cp x.bed orig.bed
backup_ok=0
for ext in bak old orig backup; do ln x.bed x.bed.$ext; done
ln x.bed x.old.bed
plink --bfile x --pheno phen --all-pheno --make-bed --assoc --out x > /dev/null 2>&1 || backup_ok=1
for f in x.bed~ x.bed.bak x.bed.old x.bed.orig x.bed.backup x.old.bed; do
    cmp -s $f orig.bed || backup_ok=1
done
check "--make-bed ignores the user's own hard-linked backups" $backup_ok

# --tucc write-bed writes {out}.tucc.{bed,bim,fam}.
tucc_setup() {
    fresh
    fixture x 'F dad 0 0 1 1\nF mom 0 0 2 1\nF kid dad mom 1 2\n' \
            '1 a 0 100 A G\n1 b 0 200 C T\n' '\x2a\x2e'
}
tucc_setup
ln -s x.bed~ x.tucc.fam
rejected "--make-bed --tucc with x.tucc.fam linked to x.bed~" --bfile x --make-bed --tucc write-bed --out x
tucc_setup
for ext in bed bim fam; do mv x.$ext x.tucc.$ext; done
rejected "--bfile x.tucc --tucc write-bed --out x" --bfile x.tucc --tucc write-bed --out x
plink --bfile x.tucc --tucc write-bed --out y > /dev/null 2>&1 &&
    test "$(wc -l < y.tucc.fam)" -eq 2
check "--bfile x.tucc --tucc write-bed --out y works" $?

tucc_setup
ln x.bed z.tucc.ped
rejected "--tucc with z.tucc.ped hard-linked to x.bed" --bfile x --tucc --out z

# With a merge, the reference fileset is checked too...
for mode in 1 6 7; do
    tucc_setup
    for ext in bed bim fam; do mv x.$ext x.tucc.$ext; cp x.tucc.$ext y.$ext; done
    rejected "--bfile x.tucc --bmerge y --merge-mode $mode --tucc write-bed --out x" \
             --bfile x.tucc --bmerge y --merge-mode $mode --tucc write-bed --out x
done
# ...as are links to the merged fileset, whether or not it already exists...
for infix in "" -merge; do
    extra=
    [[ -n "$infix" ]] && extra=--make-bed
    for old in 0 1; do
        tucc_setup
        for ext in bed bim fam; do cp x.$ext y.$ext; done
        desc=new
        [[ $old -eq 1 ]] && desc=existing && cp x.fam z$infix.fam
        ln -s z$infix.fam z.tucc.fam
        # shellcheck disable=SC2086
        rejected "--bmerge --tucc $extra with z.tucc.fam linked to $desc z$infix.fam" \
                 --bfile x --bmerge y --tucc write-bed $extra --out z
    done
done
tucc_setup
for ext in bed bim fam; do cp x.$ext y.$ext; done
ln -s z-merge.bed z.lgen
rejected "--bmerge --recode lgen with z.lgen linked to z-merge.bed" \
         --bfile x --bmerge y --recode lgen --out z
# ...while the other merge inputs have been read by then.
for mode in 1 6; do
    tucc_setup
    for ext in bed bim fam; do cp x.$ext z.tucc.$ext; done
    plink --bfile x --bmerge z.tucc --merge-mode $mode --tucc write-bed --out ref > /dev/null 2>&1
    plink --bfile x --bmerge z.tucc --merge-mode $mode --tucc write-bed --out z > out.txt 2>&1 &&
        tr '\n' ' ' < out.txt | grep -q "Warning: Output file z.tucc.fam will replace input file z.tucc.fam" &&
        cmp -s z.tucc.bed ref.tucc.bed && cmp -s z.tucc.fam ref.tucc.fam
    check "--bmerge z.tucc --merge-mode $mode --tucc write-bed --out z warns" $?
done

# Text inputs have been converted by the time --tucc writes anything.
tucc_setup
plink --bfile x --recode lgen --out z.tucc > /dev/null 2>&1
plink --lfile z.tucc --tucc write-bed --out ref > /dev/null 2>&1
plink --lfile z.tucc --tucc write-bed --out z > out.txt 2>&1 &&
    tr '\n' ' ' < out.txt | grep -q "Warning: Output file z.tucc.fam will replace input file z.tucc.fam" &&
    cmp -s z.tucc.bed ref.tucc.bed && cmp -s z.tucc.fam ref.tucc.fam
check "--lfile z.tucc --tucc write-bed --out z warns" $?
tucc_setup
plink --bfile x --recode --out z.tucc > /dev/null 2>&1
plink --file z.tucc --tucc --out ref > /dev/null 2>&1
plink --file z.tucc --tucc --out z > out.txt 2>&1 &&
    tr '\n' ' ' < out.txt | grep -q "Warning: Output file z.tucc.ped will replace input file z.tucc.ped" &&
    cmp -s z.tucc.ped ref.tucc.ped
check "--file z.tucc --tucc --out z warns" $?

# --tucc and --make-bed run before --recode reads the --recode-allele file.
for args in "z.tucc.fam --tucc write-bed" "z.bim --make-bed" "z.bim --make-just-bim"; do
    tucc_setup
    file=${args%% *}
    printf 'a G\nb T\n' > "$file"
    # shellcheck disable=SC2086
    plink --bfile x ${args#* } --recode A --recode-allele $file --out ref > /dev/null 2>&1 &&
        head -1 ref.raw | grep -q 'a_G b_T'
    check "${args#* } --recode-allele $file --out ref works" $?
    rm -f ref.*
    # shellcheck disable=SC2086
    rejected "${args#* } --recode-allele $file --out z" \
             --bfile x ${args#* } --recode A --recode-allele $file --out z
done
# Other files that are read after --make-bed or --recode has written something.
tucc_setup
printf 'a A 1\nb C 1\n' > z.bim
rejected "--make-bed --score z.bim --out z" --bfile x --make-bed --score z.bim --out z
tucc_setup
printf 'F dad 1 2\nF mom 1 3\nF kid 2 4\n' > z.fam
rejected "--make-bed --all-pheno --pheno z.fam --out z" --bfile x --pheno z.fam --all-pheno --make-bed --assoc --out z
tucc_setup
printf 'SNP P\na 0.00001\n' > z.map
echo 'SNP P' > other
rejected "--recode --clump other,z.map --out z" --bfile x --recode --clump other,z.map --out z
tucc_setup
printf 'a 2\n' > z.bed
rejected "--make-bed --update-chr z.bed --out z" --bfile x --update-chr z.bed --make-bed --out z
# Files that are read first may still be replaced.
tucc_setup
echo a > z.bim
plink --bfile x --extract z.bim --make-bed --out z > /dev/null 2>&1 &&
    test "$(wc -l < z.bim)" -eq 1 && grep -q 100 z.bim
check "--extract z.bim --make-bed --out z works" $?

# --make-just-bim/--make-just-fam may only replace the same-type input.
tucc_setup
ln x.bed z.fam
rejected "--make-just-fam with z.fam hard-linked to x.bed" --bfile x --make-just-fam --out z
tucc_setup
plink --bfile x --snp a --make-just-bim --out x > /dev/null 2>&1 && test "$(wc -l < x.bim)" -eq 1
check "--bfile x --make-just-bim --out x works" $?
tucc_setup
for ext in bed bim fam; do cp x.$ext y.$ext; done
plink --bfile x --bmerge y --make-just-bim --out z > /dev/null 2>&1 && test "$(wc -l < z.bim)" -eq 2
check "--bmerge --make-just-bim works" $?

# Later outputs may not reach a transposed sample-major .bed through a link.
# (With few variants, PLINK reads the whole file before it's damaged.)
tucc_smaj() {
    tucc_setup
    awk 'BEGIN{for(i=1;i<=20000;i++) print 1,"a"i,0,i,"A","G"}' > x.bim
    { printf '\x6c\x1b\x00'; head -c 15000 /dev/zero | LC_ALL=C tr '\0' '\252'; } > x.bed
}
tucc_smaj
plink --bfile x --tucc write-bed --make-bed --out ref > /dev/null 2>&1 &&
    test "$(wc -c < ref.bed.vmaj)" -eq 20003 && test "$(wc -c < ref.bed)" -eq 20003
check "sample-major --tucc write-bed --make-bed works" $?
rm -f ref.*
ln -s z.bed.vmaj z.tucc.fam
rejected "--tucc with z.tucc.fam linked to z.bed.vmaj" --bfile x --tucc write-bed --make-bed --out z
mv z.tucc.fam z.map
rejected "--recode with z.map linked to z.bed.vmaj" --bfile x --recode --out z

# A dangling backup link into a missing directory hid links to that backup.
fresh
fixture x "$PAIR" '1 a 0 100 A G\n1 b 0 200 C T\n' '\x0a\x05'
ln -s missing/path x.bed~
ln -s x.bed~ x.vcf
rejected "x.vcf linked to an x.bed~ that points into a missing directory" \
         --bfile x --make-bed --recode vcf --out x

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

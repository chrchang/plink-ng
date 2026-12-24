#!/bin/bash

# A run must not overwrite one of its own inputs, except through the
# documented '~' backup (--make-bed/--make-[b]pgen with the input's own names),
# or by rewriting a same-type .pvar/.bim or .psam/.fam that is already in
# memory; or, with a warning, through --export or a post-merge --make-... once
# the input has been fully read.  Covers links, other file types, --export outputs, autoconversion
# and --pmerge[-list], and the backup itself (rollback; destinations that
# are still needed).  Each check runs in a fresh directory.

set -exo pipefail

# (absolute, since each check runs in a subdirectory)
BUILD=$(cd "$1" && pwd)
EXTRA1=$2
EXTRA2=$3

top=$PWD
plink2() { "$BUILD/plink2" $EXTRA1 $EXTRA2 "$@"; }
fresh() { cd "$top" && rm -rf work && mkdir work && cd work; }
fixture() { printf '%b' "$2" > "$1.fam"; printf '%b' "$3" > "$1.bim"; printf "\\x6c\\x1b\\x01$4" > "$1.bed"; }
FOUR='F 4 0 0 1 -9\nF 3 0 0 2 -9\nF 2 0 0 1 -9\nF 1 0 0 2 -9\n'
make_x() { fixture x "$FOUR" '1 a 0 100 A G\n1 b 0 101 C T\n' '\xe0\x6f'; }
make_px() { make_x; plink2 --bfile x --make-pgen --out x > /dev/null; rm x.bed x.bim x.fam x.log; }
make_py() { fixture y "$FOUR" '2 d 0 100 A T\n' '\xca'; plink2 --bfile y --make-pgen --out y > /dev/null; rm y.bed y.bim y.fam y.log; }
# Everything in the directory except logs: names, link targets, contents.
dir_state() {
    ls -lA | awk 'NR > 1 && $NF !~ /\.log$/ && $NF != "out.txt" { print $1, $NF, $(NF-1), $(NF-2) }'
    find . -type f ! -name '*.log' ! -name out.txt | sort | xargs cksum
}
# The run must fail with the given message and leave everything as it was.
rejected() {
    local msg=$1
    shift
    local before
    before=$(dir_state)
    if plink2 "$@" > out.txt 2>&1; then
        echo "expected failure: $*"
        exit 1
    fi
    # (messages are word-wrapped)
    tr "\n" " " < out.txt | grep -qF "$msg"
    test "$(dir_state)" = "$before"
}

# replaces {--out prefix} {input file} {args...}: the run must warn that the
# input file is replaced, and write the same files as with another prefix.
replaces() {
    local prefix=$1 input=$2
    shift 2
    plink2 "$@" --out ref > /dev/null
    rm ref.log
    plink2 "$@" --out "$prefix" > out.txt 2>&1
    tr "\n" " " < out.txt | grep -Eq "Warning: Output file [^ ]+ will replace [^.]*input file $input"
    for f in ref.*; do
        cmp "$f" "$prefix.${f#ref.}"
    done
    test ! -e "$input~"
}

# 1. Links and other file types.
fresh; make_x; ln x.bed alias.bed
rejected "would overwrite input file x.bed (they are linked)" --bfile x --keep-females --make-bed --out alias
fresh; make_x; ln -s x.fam alias.fam
rejected "would overwrite input file x.fam (they are linked)" --bfile x --keep-females --make-bed --out alias
fresh; make_px; ln x.pgen alias.pgen
rejected "would overwrite input file x.pgen (they are linked)" --pfile x --keep-females --make-pgen --out alias
fresh; make_px; ln x.psam alias.psam
rejected "would overwrite input file x.psam (they are linked)" --pfile x --keep-females --make-pgen --out alias
fresh; make_x; cp x.bim z.fam
rejected "Output file z.fam would overwrite input file z.fam" --bed x.bed --bim z.fam --fam x.fam --make-bed --out z

# 2. --export formats that share the input's .fam/.map.
for fmt in lgen lgen-ref rlist; do
    fresh; make_x
    replaces x x.fam --bfile x --keep-females --export $fmt
done
fresh; make_x; ln x.fam alias.fam
replaces alias x.fam --bfile x --keep-females --export lgen
# The .bed and .bim are still in use.
fresh; make_x; ln x.bim alias.map
rejected "Output file alias.map would overwrite input file x.bim (they are linked)" --bfile x --export lgen --out alias
# ...unless --make-bed backs the input up first.
fresh; make_x; cp x.fam orig.fam
plink2 --bfile x --keep-females --make-bed --export lgen --out x > /dev/null
cmp x.fam~ orig.fam
test "$(wc -l < x.fam)" -eq 2

# 3. The backup.  An old backup is replaced only once everything has moved.
fresh; make_x; for e in bed bim fam; do cp x.$e orig.$e; echo old > x.$e~; done
plink2 --bfile x --make-bed --out x > /dev/null
for e in bed bim fam; do cmp x.$e~ orig.$e; done
cmp x.bed orig.bed
test -z "$(ls ./*.old* 2> /dev/null)"
fresh; make_x; mkdir x.bim~
rejected "Backup destination x.bim~ is a directory" --bfile x --make-bed --out x
# A backup destination that's still to be read is an error, not a silent
# substitution of the renamed input.
fresh; make_x; printf '1 a 0 100 G A\n1 b 0 101 T C\n' > x.bim~
rejected "Backup destination x.bim~ is named on the command line" --bfile x --ref-allele x.bim~ 6 2 --make-bed --out x
fresh; make_x; printf 'F 1\nF 2\nF 3\nF 4\n' > x.fam~
rejected "Backup destination x.fam~ is named on the command line" --bfile x --indiv-sort file x.fam~ --make-bed --out x
fresh; make_px; ln x.psam x.pgen~
rejected "Backup destination x.pgen~ is an input file" --pfile x --make-pgen --out x

# An output that would reach a backup destination through a symlink, whether or
# not an older backup exists.
fresh; make_x; ln -s x.bed~ x.map
rejected "Output file x.map would overwrite" --bfile x --make-bed --export lgen --out x
echo old > x.bed~
rejected "Output file x.map would overwrite" --bfile x --make-bed --export lgen --out x

# 4. Autoconversion: the original text inputs, and the temporary fileset.
fresh; make_x; plink2 --bfile x --export ped --out t > /dev/null
cp t.ped orig.ped; cp t.map orig.map
replaces t t.map --pedmap t --snp a --export lgen
cp orig.map t.map
replaces t t.ped --pedmap t --snp a --export ped
cp orig.ped t.ped; cp orig.map t.map
replaces t t.map --pedmap t --keep-autoconv --snp a --export ped
fresh; printf '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\n1\t100\ta\tA\tG\t.\t.\t.\tGT\t0/1\t1/1\n' > v.vcf
replaces v v.vcf --vcf v.vcf --export vcf
# The conversion itself must not replace its input.
fresh; make_x; plink2 --bfile x --export ped --out t > /dev/null; ln -s t.ped z.pgen
rejected "Output file z.pgen would overwrite input file t.ped (they are linked)" --pedmap t --out z
# An existing z-temporary fileset is neither overwritten nor deleted, and is
# what --pmerge z-temporary reads.
fresh; make_x; plink2 --bfile x --export ped --out t > /dev/null
fixture zz "$FOUR" '3 c 0 100 A T\n3 d 0 101 C G\n' '\xca\xac'
plink2 --bfile zz --make-pgen --out z-temporary > /dev/null
rm zz.*
for e in pgen pvar psam; do cp z-temporary.$e orig.$e; done
plink2 --pedmap t --pmerge z-temporary --make-pgen --out z > /dev/null
test "$(grep -vc '^#' z.pvar)" -eq 4
for e in pgen pvar psam; do cmp z-temporary.$e orig.$e; done
# (the conversion went to z-temporary2, which is gone again)
test -z "$(ls z-temporary2* 2> /dev/null)"
# --pmerge naming a fileset that doesn't exist must not read the temporary
# conversion instead.
fresh; make_x; plink2 --bfile x --export ped --out t > /dev/null
if plink2 --pedmap t --pmerge z-temporary --make-pgen --out z > out.txt 2>&1; then
    exit 1
fi
test ! -e z.pgen

# --keep-autoconv output that is still needed as an auxiliary input.
fresh; make_x; plink2 --bfile x --export ped --out t > /dev/null
printf '1 100 a G A\n1 101 b T C\n' > z.pvar
rejected "z.pvar would be overwritten by this run" --pedmap t --keep-autoconv --ref-allele z.pvar 4 3 --export vcf --out z

# 5. --pmerge[-list].
# The merged fileset must not replace an auxiliary input that is still unread.
fresh; make_px; make_py; printf '1 100 a G A\n1 101 b T C\n' > z-merge.pvar
rejected "z-merge.pvar would be overwritten by this run" --pfile x --pmerge y --ref-allele z-merge.pvar 4 3 --make-pgen --out z
for case in "--pfile ./x --pmerge y --out x" "--pfile x --pmerge y --out ./x"; do
    fresh; make_px; make_py
    # shellcheck disable=SC2086
    rejected "appears in the input" $case
done
fresh; make_px; make_py; ln x.pgen alias.pgen
rejected "output filename 'alias.pgen' appears in the input" --pfile x --pmerge y --out alias
fresh; make_px; make_py; ln -s x.pvar alias.pvar
rejected "output filename 'alias.pvar' appears in the input" --pfile x --pmerge y --out alias
fresh; make_px; make_py; printf 'x\ny\n' > list
replaces x x.pgen --pmerge-list list pfile --make-pgen
fresh; make_x; fixture y "$FOUR" '2 d 0 100 A T\n' '\xca'; printf 'x\ny\n' > list
replaces x x.bed --pmerge-list list bfile --make-bed
fresh; make_px; make_py
replaces y y.pgen --pfile x --pmerge y --make-pgen
fresh; make_px; make_py
replaces x x.pvar --pfile x --pmerge y --make-just-pvar
# --make-bed's .pgen/.pvar/.psam merge result has no '-merge' in its name.
fresh; make_px; make_py
rejected "output filename 'x.pgen' appears in the input" --pfile x --pmerge y --make-bed --out x
# multi-pass merge: an input with an intermediate fileset's name
fresh
# (interleaved positions, so that this isn't a concatenation job)
pos=100
for f in a b c; do
    fixture tmp "$FOUR" "1 ${f}1 0 $pos A G\n1 ${f}2 0 $((pos + 300)) A G\n" '\xe0\x6f'
    plink2 --bfile tmp --make-pgen --out $f > /dev/null
    pos=$((pos + 100))
done
fixture tmp "$FOUR" '1 q 0 700 A G\n' '\xac'
plink2 --bfile tmp --make-pgen --out z-merge-tmp1-1 > /dev/null
rm tmp.*
printf 'a\nb\nc\nz-merge-tmp1-1\n' > list
rejected "input z-merge-tmp1-1.pgen could be overwritten by an intermediate merge fileset" --pmerge-list list pfile --debug pmerge-pass-size=2 --out z
printf 'a\nb\nc\n' > list
plink2 --pmerge-list list pfile --debug pmerge-pass-size=2 --out z > /dev/null
test "$(grep -vc '^#' z.pvar)" -eq 6

cd "$top"
rm -rf work

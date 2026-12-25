#!/bin/bash

# --make-bed/--make-[b]pgen onto the input fileset, and --pmerge onto an input
# .pgen, when the output reaches the input under another name.

set -exo pipefail

# (absolute, since each check runs in a subdirectory)
BUILD=$(cd "$1" && pwd)
EXTRA1=$2
EXTRA2=$3

top=$PWD
plink2() { "$BUILD/plink2" $EXTRA1 $EXTRA2 "$@"; }
# x.{bed,bim,fam}, x.{pgen,pvar,psam}, and y.{pgen,pvar,psam}
fresh() {
    cd "$top"
    rm -rf work
    mkdir work
    cd work
    plink2 --dummy 6 5 0.1 --seed 1 --make-bed --out x > /dev/null
    plink2 --bfile x --make-pgen --out x > /dev/null
    awk 'BEGIN { print "##INFO=<ID=N,Number=1,Type=Integer,Description=\"n\">" } { print $0 "\t" (/^#/? "INFO" : "N=" NR) }' x.pvar > x2.pvar
    mv x2.pvar x.pvar
    plink2 --dummy 6 4 0.1 --seed 2 --make-pgen --out y > /dev/null
    mkdir orig
    cp x.* y.* orig
}
unchanged() {
    for f in "$@"; do
        cmp $f orig/$f
    done
}
rejected() {
    local msg=$1
    shift
    if plink2 "$@" > out.txt 2>&1; then
        echo "expected failure: $*"
        exit 1
    fi
    # (messages are word-wrapped)
    tr "\n" " " < out.txt | grep -qF "$msg"
    unchanged {x,y}.{pgen,pvar,psam} x.{bed,bim,fam}
}

# 1. The backup.
fresh
plink2 --bfile ./x --make-bed --out x > /dev/null
for ext in bed bim fam; do
    cmp x.$ext~ orig/x.$ext
done
cmp x.bed orig/x.bed
plink2 --pfile x --make-pgen --out ./x > /dev/null
for ext in pgen pvar psam; do
    cmp x.$ext~ orig/x.$ext
done
fresh
plink2 --pfile x --make-just-pvar --out x > /dev/null
cmp x.pvar~ orig/x.pvar

# If an input and its backup name are already links to the same file, renaming
# wouldn't create a separate backup.
for ext in bed bim fam; do
    for layout in hard backup-to-input input-to-backup backup-via-input; do
        fresh
        case $layout in
            hard) ln x.$ext x.$ext~ ;;
            backup-to-input) ln -s x.$ext x.$ext~ ;;
            input-to-backup) mv x.$ext x.$ext~; ln -s x.$ext~ x.$ext ;;
            backup-via-input) mv x.$ext real; ln -s real x.$ext; ln -s x.$ext x.$ext~ ;;
        esac
        rejected "Input file x.$ext and backup destination x.$ext~ are links to the same file" --bfile x --thin-count 2 --seed 1 --make-bed --out x
        cmp x.$ext~ orig/x.$ext
    done
done
fresh
ln -s x.bed x.bed~
ln -s x.bed~ z.bed
rejected "Input file x.bed and backup destination x.bed~ are links to the same file" --bfile x --thin-count 2 --seed 1 --make-bed --out z
fresh
ln x.pvar x.pvar~
rejected "Input file x.pvar and backup destination x.pvar~ are links to the same file" --pfile x --thin-count 2 --seed 1 --make-just-pvar --out x
# Two names for the same symlink.
fresh
mv x.bed real.bed
ln -s real.bed x.bed
if ln -P x.bed z.bed 2> /dev/null && [ -L z.bed ]; then
    rejected "Output file z.bed and the corresponding input file are links to the same file" --bfile x --thin-count 2 --seed 1 --make-bed --out z
fi

# Each file is checked separately: .bed and "bpgen" filesets share .bim/.fam.
fresh
rm x.pgen
plink2 --bfile x --thin-count 2 --seed 1 --make-bpgen --out x > /dev/null
test ! -e x.bed~
cmp x.bed orig/x.bed
for ext in bim fam; do
    cmp x.$ext~ orig/x.$ext
done
plink2 --bed x.bed --bim x.bim~ --fam x.fam~ --freq --out f > /dev/null
plink2 --bpfile x --freq --out f > /dev/null

# 2. If one rename fails, the others are undone.
fresh
mkdir x.fam~
rejected "Failed to append '~' to input filename x.fam" --bfile x --make-bed --out x
test ! -e x.bed~
test ! -e x.bim~

# 3. Renaming the input doesn't help with hard links, or when the input name is
#    a symlink to the output.
fresh
ln x.bed z.bed
rejected "Output file z.bed and the corresponding input file are links to the same file" --bfile x --maf 0.01 --make-bed --out z
fresh
ln x.pgen z.pgen
rejected "Output file z.pgen and the corresponding input file are links to the same file" --pfile x --make-pgen --out z
fresh
ln x.pvar z.pvar
rejected "Output file z.pvar and the corresponding input file are links to the same file" --pfile x --make-just-pvar --out z

fresh
mv x.bed other.bed
cp orig/x.bed x.bed
ln x.bim z.bim
rejected "Output file x.bim and the corresponding input file are links to the same file" --bed other.bed --bim z.bim --fam x.fam --make-bed --out x
# This applies to every file in the fileset, and earlier backups are kept.
for ext in bed bim fam; do
    fresh
    ln x.$ext z.$ext
    for e in bed bim fam; do
        echo old $e > x.$e~
        echo old $e > z.$e~
    done
    args="--bed x.bed --bim x.bim --fam x.fam"
    rejected "Output file x.$ext and the corresponding input file are links to the same file" ${args/x.$ext/z.$ext} --maf 0.01 --make-bed --out x
    for e in bed bim fam; do
        test "$(cat x.$e~)" = "old $e"
        test "$(cat z.$e~)" = "old $e"
    done
done
fresh
mv x.fam x2.fam
echo old > x.bed~
if plink2 --bfile x --make-bed --out x > /dev/null 2>&1; then
    exit 1
fi
cmp x.bed orig/x.bed
test "$(cat x.bed~)" = old

fresh
for ext in bed bim fam; do
    ln -s x.$ext z.$ext
done
rejected "Output file x.bed and the corresponding input file are links to the same file" --bfile z --make-bed --out x
test -L z.bed
# The reverse is fine: the output symlink is left dangling by the rename.
plink2 --bfile x --make-bed --out z > /dev/null
cmp x.bed~ orig/x.bed

# 4. --pmerge[-list].
fresh
ln x.pgen h.pgen
ln -s y.pgen s.pgen
printf 'x\n./y\n' > list
rejected "output filename 'x.pgen' appears in the input" --pfile x --pmerge y --out x
rejected "output filename 'x.pgen' appears in the input" --pfile ./x --pmerge y --out x
rejected "output filename './y.pgen' appears in the input" --pfile x --pmerge y --out ./y
rejected "output filename 'y.pgen' appears in the input" --pmerge-list list --out y
rejected "output filename 'h.pgen' appears in the input" --pfile x --pmerge y --out h
rejected "output filename 's.pgen' appears in the input" --pfile x --pmerge y --out s

cd "$top"
rm -rf work

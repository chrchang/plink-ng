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

# Nothing is renamed if a .pgen's index is missing.
fresh
"$BUILD/pgen_compress" -i x.pgen indexed.pgen > /dev/null
rm x.pgen
mv indexed.pgen.pgi moved.pgi
for ext in pvar psam; do
    echo previous > x.$ext~
done
if plink2 --pgen indexed.pgen --pvar x.pvar --psam x.psam --make-pgen --out x > /dev/null 2>&1; then
    exit 1
fi
unchanged x.pvar x.psam
for ext in pvar psam; do
    test "$(cat x.$ext~)" = previous
done
plink2 --pgen indexed.pgen --pgi moved.pgi --pvar x.pvar --psam x.psam --make-pgen --out x > /dev/null
for ext in pvar psam; do
    cmp x.$ext~ orig/x.$ext
done

# When the .pgen is renamed, its index is renamed to match, so that the backup
# remains usable.
fresh
"$BUILD/pgen_compress" -i x.pgen indexed.pgen > /dev/null
mv indexed.pgen x.pgen
mv indexed.pgen.pgi x.pgen.pgi
cp x.pgen indexed.pgen
cp x.pgen.pgi indexed.pgi
plink2 --pfile x --freq --out before > /dev/null
plink2 --pfile x --make-pgen --out x > /dev/null
cmp x.pgen~ indexed.pgen
cmp x.pgen~.pgi indexed.pgi
test ! -e x.pgen.pgi
plink2 --pgen x.pgen~ --pvar x.pvar~ --psam x.psam~ --freq --out backup > /dev/null
plink2 --pfile x --freq --out after > /dev/null
cmp before.afreq backup.afreq
cmp before.afreq after.afreq

# An explicitly named index isn't renamed.
fresh
"$BUILD/pgen_compress" -i x.pgen indexed.pgen > /dev/null
cp indexed.pgen x.pgen
cp indexed.pgen.pgi x.pgen.pgi
plink2 --pfile x --pgi x.pgen.pgi --make-pgen --out x > /dev/null
cmp x.pgen~ indexed.pgen
cmp x.pgen.pgi indexed.pgen.pgi
test ! -e x.pgen~.pgi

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

# 5. Outputs written after a same-type input has been fully read may replace it,
#    with a warning.
replaces() {
    local msg=$1
    local prefix=$2
    shift 2
    plink2 "$@" --out ref > /dev/null
    plink2 "$@" --out $prefix > out.txt 2>&1
    tr "\n" " " < out.txt | grep -qF "$msg"
    for f in ref.*; do
        if [ $f != ref.log ]; then
            # (VCF headers have no output prefix, so these match exactly)
            cmp $f $prefix.${f#ref.}
        fi
    done
    rm ref.*
}
fresh
replaces "Output file x.fam will replace input file x.fam" x --bfile x --thin-indiv-count 3 --seed 1 --export lgen
fresh
plink2 --pfile x --export vcf --out t > /dev/null
replaces "Output file t.vcf will replace input file t.vcf" t --vcf t.vcf --maf 0.2 --export vcf
plink2 --pfile x --export ped --out t > /dev/null
replaces "Output file t.ped will replace input file t.ped" t --pedmap t --maf 0.2 --export ped
plink2 --pfile x --export vcf bgz --out t > /dev/null
replaces "Output file t.vcf.gz will replace input file t.vcf.gz" t --vcf t.vcf.gz --maf 0.2 --export vcf bgz
# (a different output type doesn't trigger the warning)
plink2 --vcf t.vcf.gz --export vcf --out t > out.txt 2>&1
if grep -q "will replace" out.txt; then
    exit 1
fi
fresh
replaces "Output file y.pgen will replace input file y.pgen" y --pfile x --pmerge y --make-pgen
fresh
printf 'x\ny\n' > list
replaces "Output file x.pgen will replace input file x.pgen" x --pmerge-list list --make-pgen
fresh
printf 'y.pgen y.pvar y.psam\nx.bed x.bim x.fam\n' > list
replaces "Output file x.fam will replace input file x.fam" x --pmerge-list list --export lgen --thin-indiv-count 3 --seed 1
fresh
replaces "Output file x.fam will replace input file x.fam" x --bfile x --pmerge y --export lgen --thin-indiv-count 3 --seed 1
test $(grep -c "will replace" out.txt) -eq 1
# .bim/.fam are shared by .bed and "bpgen" filesets.
fresh
rm x.pgen x.pvar x.psam
replaces "Output file x.bim will replace input file x.bim" x --bfile x --pmerge y --make-bpgen
tr "\n" " " < out.txt | grep -qF "Output file x.fam will replace input file x.fam"
fresh
rm x.pgen x.pvar x.psam
replaces "Output file x.bed will replace input file x.bed" x --bfile x --pmerge y --make-bed

cd "$top"
rm -rf work

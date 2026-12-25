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
plink2 --bfile tmp --make-pgen --out q > /dev/null
rm tmp.*
merge() { plink2 --pmerge-list list pfile --debug pmerge-pass-size=2 "$@" > /dev/null; }
printf 'a\nb\nc\nq\n' > list
merge --out ref4
printf 'a\nb\nc\n' > list
merge --out ref3
test "$(grep -vc '^#' ref3.pvar)" -eq 6
# Intermediate filesets skip names that are in use, by an input, a link to
# one, or an unrelated file.
for e in pgen pvar psam; do cp q.$e z-merge-tmp1-1.$e; done
printf 'a\nb\nc\nz-merge-tmp1-1\n' > list
merge --out z
for e in pgen pvar psam; do cmp z.$e ref4.$e; cmp z-merge-tmp1-1.$e q.$e; rm z-merge-tmp1-1.$e; done
printf 'a\nb\nc\n' > list
cp c.pgen orig.pgen
for how in "ln" "ln -s"; do
    $how c.pgen z-merge-tmp1-1.pgen
    echo unrelated > z-merge-tmp1-2.locked
    merge --out z
    cmp c.pgen orig.pgen
    test "$(cat z-merge-tmp1-2.locked)" = unrelated
    for e in pgen pvar psam; do cmp z.$e ref3.$e; done
    rm z-merge-tmp1-1.pgen z-merge-tmp1-2.locked
    test -z "$(ls ./*-merge-tmp* 2> /dev/null)"
done
for e in pgen pvar psam; do mv c.$e z-merge-tmp-cohort.$e; done
printf 'a\nb\nz-merge-tmp-cohort\n' > list
merge --out z
for e in pgen pvar psam; do cmp z.$e ref3.$e; done

# 6. A --pmerge-list entry can't name part of the temporary conversion: that
# file didn't exist when the run started.
fresh; make_x; make_py
printf '#FID\tIID\tSEX\nF\t14\t1\nF\t13\t2\nF\t12\t1\nF\t11\t2\n' > y.psam
plink2 --bfile x --export ped --out t > /dev/null
echo sentinel > z-temporary.pgen.pgi
for entry in "y.pgen y.pvar z-temporary2.psam" "y.pgen z-temporary2.pvar y.psam" "z-temporary2.pgen y.pvar y.psam"; do
    echo "$entry" > list
    missing=$(echo "$entry" | tr ' ' '\n' | grep temporary)
    rejected "input $missing does not exist" --pedmap t --pmerge-list list --make-pgen --out z
done
# (Existing metadata can be shared.)
echo 'y.pgen y.pvar y.psam' > list
plink2 --pedmap t --pmerge-list list --make-pgen --out z > /dev/null
test "$(grep -vc '^#' z.psam)" -eq 8
plink2 --bfile x --export vcf id-paste=iid --out v > /dev/null
rm -f z.*
plink2 --bfile x --make-just-psam --out s > /dev/null
echo 'y.pgen y.pvar s.psam' > list
plink2 --vcf v.vcf --psam s.psam --pmerge-list list --make-pgen --out z > /dev/null
test "$(grep -vc '^#' z.psam)" -eq 4

# 7. Conversion scratch files.
fresh; make_x; plink2 --bfile x --export ped --out t > /dev/null
echo sentinel > z-temporary.pgen.pgi
echo a > z-temporary2.fam.tmp
echo old > z-temporary3.bed.smaj
plink2 --pedmap t --extract z-temporary2.fam.tmp --make-pgen --out z > /dev/null
test "$(grep -vc '^#' z.pvar)" -eq 1
test "$(cat z-temporary2.fam.tmp)" = a
test "$(cat z-temporary3.bed.smaj)" = old
test "$(cat z-temporary.pgen.pgi)" = sentinel
rm z.*
echo a > z.fam.tmp
rejected "z.fam.tmp would be overwritten by this run" --pedmap t --keep-autoconv --extract z.fam.tmp --export vcf --out z
rm z.fam.tmp
ln t.ped z.bed.smaj
rejected "Output file z.bed.smaj would overwrite input file t.ped" --pedmap t --out z

# 8. Outputs of any type that reach a live input or a backup.
fresh; make_x; ln -s x.bed~ x.raw
rejected "x.raw would overwrite" --bfile x --make-bed --export A --out x
fresh; make_x; ln x.bed z.raw
rejected "Output file z.raw would overwrite input file x.bed (they are linked)" --bfile x --export A --out z
for how in "traw Av" "geno eig" "snp eig" "mgf mgf" "pheno.txt mgf" "dat beagle-unphased" "phy phylip" "strct_in structure" "info hv-1chr" "phase.inp fastphase-1chr"; do
    fresh; make_x; ln x.bim "z.${how% *}"
    rejected "would overwrite input file x.bim" --bfile x --export "${how#* }" --out z
done
for how in "chr-1.ped hv" "chr-1.phase.inp fastphase"; do
    fresh; make_x; ln x.bed "z.${how% *}"
    rejected "is a link to input file x.bed" --bfile x --export "${how#* }" --out z
done
fresh; make_x; ln -s x.bed~ x.afreq
rejected "x.afreq is a link to x.bed~" --bfile x --make-bed --freq --out x
fresh; make_x; ln x.bed x.afreq
rejected "x.afreq is a link to input file x.bed" --bfile x --make-bed --freq --out x
# Links that can't be outputs are left alone.
fresh; make_x; cp x.bed orig.bed; echo old > x.bed~
ln x.bed x.orig.bed; ln -s x.bed~ x.prev.bed; ln -s x.bed~ y.afreq; ln x.bed~ x.hardlink
plink2 --bfile x --make-bed --freq --out x > /dev/null
cmp x.bed~ orig.bed; cmp x.orig.bed orig.bed; test "$(cat x.hardlink)" = old
# --make-just-... doesn't read the .bed, but still must not replace it.
for e in fam bim psam pvar; do
    fresh; make_x; ln x.bed z.$e
    rejected "Output file z.$e would overwrite input file x.bed (they are linked)" --bfile x --make-just-$e --out z
done
fresh; make_x; cp x.fam orig.fam
plink2 --bfile x --keep-females --make-just-fam --out x > /dev/null
test "$(wc -l < x.fam)" -eq 2
# With INFO, --make-just-pvar rereads the input .pvar, so it's backed up.
info_pvar() { printf '##INFO=<ID=AA,Number=1,Type=String,Description="x">\n#CHROM\tPOS\tID\tREF\tALT\tINFO\n1\t100\ta\tG\tA\tAA=q\n1\t101\tb\tT\tC\tAA=r\n' > x.pvar; }
fresh; make_px; info_pvar; cp x.pvar orig.pvar; echo old > x.pvar~
plink2 --pfile x --snp a --make-just-pvar --out x > out.txt
cmp x.pvar~ orig.pvar
grep -q "AA=q" x.pvar
test "$(grep -vc '^#' x.pvar)" -eq 1
fresh; make_px; info_pvar; printf '1 100 a G A\n1 101 b T C\n' > x.pvar~
rejected "Backup destination x.pvar~ is named on the command line" --pfile x --ref-allele x.pvar~ 4 3 --make-just-pvar --out x
fresh; make_px; info_pvar; ln -s x.pvar~ x.afreq
rejected "x.afreq is a link to x.pvar~" --pfile x --make-just-pvar --freq --out x

# 9. A conversion can't replace its genotype source, or other metadata that
# isn't a .psam/.fam.
fresh; make_x; plink2 --bfile x --export vcf --out a > /dev/null; mv a.vcf z.pgen
rejected "Output file z.pgen would overwrite input file z.pgen" --vcf z.pgen --out z
fresh; make_x; plink2 --bfile x --export ped --out t > /dev/null; cp t.ped z.pgen; cp t.map z.pvar
rejected "Output file z.pgen would overwrite input file z.pgen" --ped z.pgen --map t.map --out z
rejected "Output file z.pvar would overwrite input file z.pvar" --ped t.ped --map z.pvar --out z
fresh; make_x; plink2 --bfile x --export vcf id-paste=iid --out v > /dev/null; plink2 --bfile x --make-just-psam --out z > /dev/null; cp z.psam orig.psam
plink2 --vcf v.vcf --psam z.psam --out z > /dev/null
cmp z.psam orig.psam

# 10. Dangling symlinks are followed to the final target, across directories,
# without leaving anything behind.
fresh; make_x; mkdir sub; ln -s sub/link x.bim~; ln -s target sub/link
plink2 --bfile x --make-bed --out x > /dev/null
test ! -L x.bim~
test ! -e sub/target
fresh; make_x; ln -s x.bed~ x.bed~
rejected "Failed to check whether x.bed~ conflicts" --bfile x --make-bed --out x

# 11. HAPS conversions: a kept .pgen is written via .pgen.tmp, without a
# .pgen.pgi.
make_haps() {
    fresh
    printf '1 a 100 A G 0 0 1 1\n1 b 200 T C 0 1 0 1\n' > t.haps
    printf 'ID_1 ID_2 missing\n0 0 0\nF 1 0\nF 2 0\n' > t.sample
}
make_haps; mv t.haps z.pgen.tmp
rejected "Output file z.pgen.tmp would overwrite input file z.pgen.tmp" --haps z.pgen.tmp --sample t.sample --out z
make_haps; echo a > z.pgen.tmp
rejected "z.pgen.tmp would be overwritten by this run" --haps t.haps --sample t.sample --keep-autoconv --extract z.pgen.tmp --freq --out z
make_haps; echo a > z.pgen.pgi
plink2 --haps t.haps --sample t.sample --keep-autoconv --extract z.pgen.pgi --freq --out z > /dev/null
test "$(cat z.pgen.pgi)" = a
test "$(grep -vc '^#' z.afreq)" -eq 1

# 12. A phenotype or --pheno-name entry can put 'bed' in the middle of an
# output filename.
fresh
plink2 --dummy 100 10 --seed 1 --make-bed --out x > /dev/null
awk 'BEGIN {print "#FID IID bed"} {print $1,$2,NR+0.5}' x.fam > phen
ln -s x.bed~ x.bed.glm.linear
rejected "x.bed.glm.linear is a link to x.bed~" --bfile x --pheno phen --make-bed --glm allow-no-covars --out x
rm x.bed.glm.linear
cp x.bed orig.bed
for e in bak old orig backup; do ln x.bed x.bed.$e; done
plink2 --bfile x --pheno phen --make-bed --glm allow-no-covars --out x > /dev/null
cmp x.bed~ orig.bed
for e in bak old orig backup; do cmp x.bed.$e orig.bed; done

# 13. A dangling or unreadable input is found before anything is renamed.
for e in bim fam; do
    fresh; make_x; mv x.$e saved.$e; ln -s missing x.$e; echo old > x.bed~
    rejected "Failed to open x.$e" --bfile x --make-bed --out x
done
fresh; make_x; rm x.bim; mkdir x.bim; echo old > x.bed~
rejected "Failed to open x.bim" --bfile x --make-bed --out x

# 14. --loop-cats writes {out}.{category}.bed, etc.
loop_setup() {
    fresh; make_x
    printf 'F 4 A\nF 3 A\nF 2 B\nF 1 B\n' > cats
    for e in bed bim fam; do cp x.$e x.B.$e; done
}
loop_setup
rejected "Output file x.B.bed would overwrite input file x.B.bed" --bfile x.B --pheno cats --pheno-col-nums 3 --loop-cats PHENO1 --make-bed --out x
rejected "Output file x.B.bed would overwrite input file x.B.bed" --bfile x.B --pheno cats --pheno-col-nums 3 --loop-cats PHENO1 --export ind-major-bed --out x
ln x.bed x.A.raw
rejected "Output file x.A.raw would overwrite input file x.bed (they are linked)" --bfile x --pheno cats --pheno-col-nums 3 --loop-cats PHENO1 --export A --out x
rm x.A.raw
ln x.bed x.A.chr-1.ped
rejected "x.A.chr-1.ped is a link to input file x.bed" --bfile x --pheno cats --pheno-col-nums 3 --loop-cats PHENO1 --export hv --out x
rm x.A.chr-1.ped x.B.*
# x.bed isn't an output here, so there's nothing to back up.
cp x.bed orig.bed
plink2 --bfile x --pheno cats --pheno-col-nums 3 --loop-cats PHENO1 --make-bed --out x > /dev/null
cmp x.bed orig.bed
test ! -e x.bed~
test "$(wc -l < x.A.fam)" -eq 2
test "$(wc -l < x.B.fam)" -eq 2

CATS="--pheno cats --pheno-col-nums 3 --loop-cats PHENO1"
# (--make-just-fam doesn't load the .bed, but still must not replace it.)
loop_setup; rm x.B.*; ln x.bed z.A.fam
rejected "Output file z.A.fam would overwrite input file x.bed (they are linked)" --bfile x $CATS --make-just-fam --out z
loop_setup; rm x.B.*; ln x.bed z.fam; cp x.bed orig.bed
plink2 --bfile x $CATS --make-just-fam --out z > /dev/null
cmp x.bed orig.bed
test "$(wc -l < z.A.fam)" -eq 2
# Conversion and merge inputs have been fully read, so there's just a warning.
loop_setup; rm x.B.*; plink2 --bfile x --export vcf --out z.A > /dev/null
replaces z z.A.vcf --vcf z.A.vcf --id-delim _ $CATS --export vcf
loop_setup; rm x.B.*; plink2 --bfile x --export vcf --out z > /dev/null; cp z.vcf orig.vcf
plink2 --vcf z.vcf --id-delim _ $CATS --export vcf --out z > out.txt 2>&1
cmp z.vcf orig.vcf
if grep -q "will replace" out.txt; then exit 1; fi
loop_setup; rm x.B.*; make_py; plink2 --bfile x --make-pgen --out z.A > /dev/null
replaces z z.A.pgen --pfile z.A --pmerge y $CATS --make-pgen
loop_setup; rm x.B.*; make_py; plink2 --bfile x --make-pgen --out z.A > /dev/null; printf 'z.A\ny\n' > list
replaces z z.A.pvar --pmerge-list list $CATS --make-pgen
# --export hv/fastphase filenames also contain a chromosome.
fresh; make_x; plink2 --bfile x --export ped --out z.chr-1 > /dev/null
replaces z z.chr-1.ped --pedmap z.chr-1 --export hv
loop_setup; rm x.B.*; plink2 --bfile x --export ped --out z.A.chr-1 > /dev/null
replaces z z.A.chr-1.ped --pedmap z.A.chr-1 $CATS --export hv

# 15. A dangling backup link into a missing directory hid links to that backup.
fresh; make_x; ln -s missing/path x.bed~; ln -s x.bed~ x.afreq
rejected "x.bed~ is a symbolic link to a nonexistent directory" --bfile x --make-bed --freq --out x

# 16. A sample-major .bed is transposed to {out}.pgen.vmaj.
smaj() { fresh; make_x; printf '\x6c\x1b\x00\x00\x03\x0c\x0f' > x.bed; }
smaj; ln x.bim x.pgen.vmaj
rejected "Output file x.pgen.vmaj would overwrite input file x.bim (they are linked)" --bfile x --freq --out x
rejected "x.pgen.vmaj is a link to input file x.bim" --bfile x --snp a --make-bed --out x
smaj; mv x.bed x.pgen.vmaj
rejected "Output file x.pgen.vmaj would overwrite input file x.pgen.vmaj" --bed x.pgen.vmaj --bim x.bim --fam x.fam --freq --out x
smaj; echo a > x.pgen.vmaj
rejected "x.pgen.vmaj would be overwritten by this run" --bfile x --extract x.pgen.vmaj --freq --out x
# --loop-cats --make-pgen wrote one {out}.pgen, instead of one per category.
smaj; printf 'F 4 A\nF 3 A\nF 2 B\nF 1 B\n' > cats
plink2 --bfile x --make-bed --out vmaj > /dev/null
plink2 --bfile x $CATS --make-pgen --out z > /dev/null
plink2 --bfile vmaj $CATS --make-pgen --out ref > /dev/null
for c in A B; do cmp z.$c.pgen ref.$c.pgen; done
test ! -e z.pgen

# 17. --tucc writes {out}.tucc.pgen, etc.
tucc_setup() {
    fresh
    fixture x 'F dad 0 0 1 1\nF mom 0 0 2 1\nF kid dad mom 1 2\n' '1 a 0 100 A G\n1 b 0 101 C T\n' '\x2a\x2e'
}
tucc_setup; plink2 --bfile x --make-pgen --out x.tucc > /dev/null
rejected "Output file x.tucc.pgen would overwrite input file x.tucc.pgen" --pfile x.tucc --tucc --out x
printf 'F dad A\nF mom A\nF kid A\n' > cats
for e in pgen pvar psam; do mv x.tucc.$e x.A.tucc.$e; done
rejected "Output file x.A.tucc.pgen would overwrite input file x.A.tucc.pgen" --pfile x.A.tucc $CATS --tucc --out x
plink2 --pfile x.A.tucc --tucc --out y > /dev/null
test -s y.tucc.pgen
tucc_setup; ln -s x.bed~ x.tucc.psam
rejected "x.tucc.psam is a link to x.bed~" --bfile x --make-bed --tucc --out x

# 18. If --make-pgen has nothing else to do, a sample-major .bed is transposed
# directly to {out}.pgen, before phenotypes are loaded.
smaj; printf 'F 4 1\nF 3 2\nF 2 1\nF 1 2\n' > z.pgen
rejected "z.pgen would be overwritten by this run" --bfile x --pheno z.pgen --make-pgen --out z
mv z.pgen z.pgen.vmaj; cp z.pgen.vmaj orig.txt
plink2 --bfile x --pheno z.pgen.vmaj --make-pgen --out z > /dev/null
cmp z.pgen.vmaj orig.txt
smaj; plink2 --bfile x --make-pgen --out ref > /dev/null; mv x.bed x.pgen; cp x.pgen orig.bed
plink2 --bed x.pgen --bim x.bim --fam x.fam --make-pgen --out x > /dev/null
cmp x.pgen~ orig.bed
cmp x.pgen ref.pgen
# Later outputs may not reach the transposed file through a link.
smaj; ln -s z.pgen z.vcf
rejected "Output file z.vcf would overwrite input file z.pgen (they are linked)" --bfile x --make-pgen --export vcf --out z
smaj; ln -s z.pgen.vmaj z.bed
rejected "Output file z.bed would overwrite input file z.pgen.vmaj (they are linked)" --bfile x --make-bed --out z
smaj; ln -s z.pgen.vmaj z.chr-1.ped
rejected "z.chr-1.ped is a link to input file z.pgen.vmaj" --bfile x --export hv --out z
# (With --loop-cats, this is only known after the transpose.  Small inputs are
# fully buffered, and wouldn't be affected.)
fresh
plink2 --dummy 128 5000 --seed 1 --export ind-major-bed --out x > /dev/null
awk '{print $1,$2,(NR%2?"A":"B")}' x.fam > cats
ln -s z.pgen.vmaj z.A.pgen
if plink2 --bfile x $CATS --make-pgen --out z > out.txt 2>&1; then exit 1; fi
tr "\n" " " < out.txt | grep -qF "Output file z.A.pgen would overwrite input file z.pgen.vmaj (they are linked)"
test ! -e z.A.psam
test "$(wc -c < z.pgen.vmaj)" -gt 100000

# 19. --tucc may replace a conversion or merge input, with a warning.
tucc_y() { sed 's/^1 /2 /;s/ a / d /;s/ b / e /' x.bim > y.bim; plink2 --bed x.bed --bim y.bim --fam x.fam --make-pgen --out y > /dev/null; }
tucc_setup; tucc_y; plink2 --bfile x --make-pgen --out z.tucc > /dev/null
replaces z z.tucc.pgen --pfile z.tucc --pmerge y --tucc
tucc_setup; tucc_y; plink2 --bfile x --make-pgen --out z.A.tucc > /dev/null; printf 'F dad A\nF mom A\nF kid A\n' > cats
replaces z z.A.tucc.pgen --pfile z.A.tucc --pmerge y $CATS --tucc
for prefix in z.tucc z.A.tucc; do
    tucc_setup; printf 'F dad A\nF mom A\nF kid A\n' > cats
    plink2 --bfile x --export ped --out q > /dev/null; mv q.ped $prefix.psam
    extra=; if [ $prefix = z.A.tucc ]; then extra=$CATS; fi
    replaces z $prefix.psam --ped $prefix.psam --map q.map $extra --tucc
done

# 20. Auxiliary inputs that are read after --tucc, --make-..., or --export has
# written something.  {file} is replaced by the name of the auxiliary file.
# late {output that collides} {contents} {args...}: must work when the file has
# an unrelated name, and be rejected (before anything is written) when it's
# named like the output.
late() {
    local name=$1 contents=$2
    shift 2
    tucc_setup
    printf '%b' "$contents" > aux.txt
    printf 'F dad g1\nF mom g1\nF kid g2\n' > clusters
    plink2 "${@/\{file\}/aux.txt}" --out ref > /dev/null
    rm ref.*
    mv aux.txt "$name"
    rejected "Output file $name would overwrite input file $name" "${@/\{file\}/$name}" --out z
}
ALLELES='a A\nb C\n'
late z.tucc.psam "$ALLELES" --bfile x --tucc --export A --export-allele {file}
late z.fam "$ALLELES" --bfile x --make-bed --export A --export-allele {file}
late z.psam "$ALLELES" --bfile x --make-pgen --export A --export-allele {file}
late z.bim "$ALLELES" --bfile x --make-just-bim --export A --export-allele {file}
late z.tucc.psam 'F kid\nF dad\nF mom\n' --bfile x --tucc --indiv-sort f {file} --make-pgen
# (These are read after the new .psam/.pvar is written.)
late z.psam 'a g1\n' --bfile x --within clusters --zero-cluster {file} --make-pgen
late z.pvar 'a g1\n' --bfile x --within clusters --zero-cluster {file} --sort-vars --make-pgen
late z.bim 'a A 1\nb C 1\n' --bfile x --make-bed --bad-freqs --score {file}
late z.raw 'a A 1\nb C 1\n' --bfile x --export A --bad-freqs --score {file}
late z.pvar 'a\n' --bfile x --make-pgen --glm allow-no-covars --condition-list {file}
late z.pvar '1 1 200 S\n' --bfile x --make-pgen --make-set {file} --write-set
late z.map 'ID P\na 0.00001\n' --bfile x --export ped --clump {file}
# The silent case: these used to produce different output.
tucc_setup; printf "$ALLELES" > al
plink2 --bfile x --tucc --make-bed --export A --export-allele al --out z > /dev/null
head -1 z.raw | grep -q "a_A.*b_C"
# --flip-subset requires A/T or C/G SNPs.
tucc_setup; sed -i.orig 's/A G/A T/' x.bim; echo a > flip; echo 'F dad' > z.fam
plink2 --bfile x --flip flip --flip-subset z.fam --make-bed --out ref > /dev/null
rejected "Output file z.fam would overwrite input file z.fam" --bfile x --flip flip --flip-subset z.fam --make-bed --out z
mv flip z.bim; mv z.fam sub
rejected "Output file z.bim would overwrite input file z.bim" --bfile x --flip z.bim --flip-subset sub --make-bed --out z
# Links and per-chromosome files.
tucc_setup; printf "$ALLELES" > al; ln al z.tucc.psam
rejected "Output file z.tucc.psam would overwrite input file al (they are linked)" --bfile x --tucc --export A --export-allele al --out z
tucc_setup; printf 'a A 1\nb C 1\n' > z.chr-1.ped
rejected "z.chr-1.ped is a link to input file z.chr-1.ped" --bfile x --export hv --bad-freqs --score z.chr-1.ped --out z
# Files that are read first may still be replaced: directly, or because the
# colliding operation comes later.
tucc_setup; echo a > z.pvar
plink2 --bfile x --extract z.pvar --make-pgen --out z > /dev/null
test "$(grep -vc '^#' z.pvar)" -eq 1
tucc_setup; printf 'F kid\nF dad\nF mom\n' > z.psam
plink2 --bfile x --indiv-sort f z.psam --make-pgen --out z > /dev/null
test "$(awk 'NR == 2 {print $2}' z.psam)" = kid
tucc_setup; printf "$ALLELES" > z.raw
plink2 --bfile x --export A --export-allele z.raw --out z > /dev/null
head -1 z.raw | grep -q "a_A.*b_C"
# (The new genotype file is opened after --zero-cluster's file is read.)
tucc_setup; printf 'F dad g1\nF mom g1\nF kid g2\n' > clusters; printf 'a g1\n' > z.pgen
plink2 --bfile x --within clusters --zero-cluster z.pgen --make-pgen --out z > /dev/null
plink2 --pfile z --export A --out z > /dev/null
test "$(awk '$2 == "dad" {print $7}' z.raw)" = NA
# With --loop-cats, these files are reread for each category.
loop_setup; rm x.B.*; printf "$ALLELES" > z.A.psam; cp z.A.psam z.B.psam; cp z.A.psam al
rejected "Output file z.A.psam would overwrite input file z.A.psam" --bfile x $CATS --ref-allele force z.A.psam 2 1 --make-pgen --out z
plink2 --bfile x $CATS --ref-allele force al 2 1 --make-pgen --out ref > /dev/null
plink2 --bfile x $CATS --ref-allele force z.B.psam 2 1 --make-pgen --out z > /dev/null
for f in ref.*.p*; do cmp "$f" "z.${f#ref.}"; done
loop_setup; rm x.B.*; printf "$ALLELES" > z.B.psam
rejected "Output file z.B.psam would overwrite input file z.B.psam" --bfile x $CATS --make-pgen --export A --export-allele z.B.psam --out z
loop_setup; rm x.B.*; plink2 --bfile x --freq --out f > /dev/null; mv f.afreq z.A.raw
rejected "Output file z.A.raw would overwrite input file z.A.raw" --bfile x $CATS --read-freq z.A.raw --export A --out z

cd "$top"
rm -rf work

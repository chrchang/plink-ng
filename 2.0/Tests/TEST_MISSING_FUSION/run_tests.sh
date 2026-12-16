#!/bin/bash

# --missing's per-sample counts used to come from a dedicated pass over the
# genotypes.  They are now tallied inside the allele-frequency pass for the
# autosomal biallelic part of a dosage-free file, with chrX/chrY/haploid left
# to the old pass.  Every case below pins the two against each other, since a
# mistake there would silently change QC numbers rather than fail loudly.
#
# Both passes also read sparse records as difflists and count only their
# missing calls, so the sparse fileset below is checked against a .bed copy of
# itself: .bed is always read densely.
#
# --mind forces the old path: its filter has to run before allele frequencies
# are computed, so the counts cannot ride along with them.  The threshold is
# set so that nothing is actually removed, which makes the two runs comparable.

set -exo pipefail

UNFUSED="--mind 0.99999"
SCOLS="scols=maybefid,maybesid,nmissdosage,nmiss,nmisshh,hethap,nobs,fmissdosage,fmiss,fmisshh"

awk -f make_vcf.awk > tmp_h.vcf
awk -v multi=1 -f make_vcf.awk > tmp_hm.vcf
for i in $(seq 0 119); do
    s=$(printf 's%03d' $i)
    if [ $(( i % 17 )) -eq 0 ]; then
        echo -e "$s\t$s\t0"
    elif [ $(( i % 2 )) -eq 0 ]; then
        echo -e "$s\t$s\t1"
    else
        echo -e "$s\t$s\t2"
    fi
done > tmp_sex.txt
awk 'NR % 2 == 0 {print $1, $2}' tmp_sex.txt > tmp_keep.txt

BUILD=$1
EXTRA1=$2
EXTRA2=$3

$1/plink2 $2 $3 --vcf tmp_h.vcf --double-id --update-sex tmp_sex.txt --split-par b37 --make-pgen --out tmp_all
# autosomes only: the separate pass disappears entirely
$1/plink2 $2 $3 --pfile tmp_all --chr 1,2 --make-pgen --out tmp_auto
# a multiallelic file, which is not eligible and must fall back
$BUILD/plink2 $EXTRA1 $EXTRA2 --vcf tmp_hm.vcf --double-id --update-sex tmp_sex.txt --split-par b37 --make-pgen --out tmp_multi

check() {
    local ds="$1"
    shift
    $BUILD/plink2 $EXTRA1 $EXTRA2 --pfile $ds "$@" --out tmp_fused
    $BUILD/plink2 $EXTRA1 $EXTRA2 --pfile $ds "$@" $UNFUSED --out tmp_unfused
    # the threshold must not actually drop anyone, or the reports would cover
    # different samples
    grep -q "^0 samples removed due to missing genotype data" tmp_unfused.log
    diff -q tmp_fused.smiss tmp_unfused.smiss
    diff -q tmp_fused.vmiss tmp_unfused.vmiss
}

for ds in tmp_all tmp_auto tmp_multi; do
    check $ds --missing
    check $ds --missing $SCOLS
    check $ds --missing --freq --hardy --geno-counts
    check $ds --missing --nonfounders
    check $ds --missing $SCOLS --y-nosex-missing-stats
    check $ds --missing --geno 0.15
    # a sample subset makes the fused path derive the genotype counts itself
    check $ds --missing --keep tmp_keep.txt
    check $ds --missing --keep tmp_keep.txt --freq --hardy
    # no vcols= column needs counts, so there is no allele-frequency pass for
    # the sample counts to ride along with
    check $ds --missing vcols=ref,alt
    check $ds --missing vcols=chrom,pos $SCOLS
done

# The autosome-only file needs no separate pass at all; the mixed one still
# runs a small one for chrX/chrY/chrMT.
$BUILD/plink2 $EXTRA1 $EXTRA2 --pfile tmp_auto --missing --out tmp_a > tmp_a.stdout
test "$(grep -c 'Calculating sample missingness' tmp_a.log)" -eq 0
$BUILD/plink2 $EXTRA1 $EXTRA2 --pfile tmp_all --missing --out tmp_m > tmp_m.stdout
test "$(grep -c 'Calculating sample missingness' tmp_m.log)" -eq 1
# ...and a multiallelic file is not eligible, so it keeps the full pass.
$BUILD/plink2 $EXTRA1 $EXTRA2 --pfile tmp_multi --missing --out tmp_x > tmp_x.stdout
test "$(grep -c 'Calculating sample missingness' tmp_x.log)" -eq 1

# Mostly-sparse records (rare, near-fixed-ALT, almost-all-missing, empty, and
# LD-compressed ones) through both passes, against .bed, which is never
# sparse.  Two sample counts, so that both thread partitions and a subset
# with a different difflist-length limit are covered.
awk -f make_sparse_vcf.awk > tmp_s.vcf
for i in $(seq 0 399); do
    s=$(printf 's%03d' $i)
    if [ $(( i % 17 )) -eq 0 ]; then
        echo -e "$s\t$s\t0"
    elif [ $(( i % 2 )) -eq 0 ]; then
        echo -e "$s\t$s\t1"
    else
        echo -e "$s\t$s\t2"
    fi
done > tmp_ssex.txt
awk 'NR % 3 == 0 {print $1, $2}' tmp_ssex.txt > tmp_skeep.txt
$BUILD/plink2 $EXTRA1 $EXTRA2 --vcf tmp_s.vcf --double-id --update-sex tmp_ssex.txt --make-pgen --out tmp_sp
$BUILD/plink2 $EXTRA1 $EXTRA2 --pfile tmp_sp --chr 1,2 --make-pgen --out tmp_sp_auto
for ds in tmp_sp tmp_sp_auto; do
    $BUILD/plink2 $EXTRA1 $EXTRA2 --pfile $ds --make-bed --out ${ds}_b
    for args in "--missing" "--missing $SCOLS" "--missing --keep tmp_skeep.txt --freq cols=chrom,ref,alt,altfreq,nobs --hardy" "--missing $UNFUSED" "--missing $UNFUSED --keep tmp_skeep.txt" "--missing --threads 1" "--missing $UNFUSED --threads 3"; do
        $BUILD/plink2 $EXTRA1 $EXTRA2 --pfile $ds $args --out tmp_sp_p
        $BUILD/plink2 $EXTRA1 $EXTRA2 --bfile ${ds}_b $args --out tmp_sp_b
        diff -q tmp_sp_p.smiss tmp_sp_b.smiss
        diff -q tmp_sp_p.vmiss tmp_sp_b.vmiss
    done
done
$BUILD/plink2 $EXTRA1 $EXTRA2 --pfile tmp_sp --missing --keep tmp_skeep.txt --freq cols=chrom,ref,alt,altfreq,nobs --hardy --out tmp_sp_p
$BUILD/plink2 $EXTRA1 $EXTRA2 --bfile tmp_sp_b --missing --keep tmp_skeep.txt --freq cols=chrom,ref,alt,altfreq,nobs --hardy --out tmp_sp_b
diff -q tmp_sp_p.afreq tmp_sp_b.afreq
diff -q tmp_sp_p.hardy tmp_sp_b.hardy
# the counts must not be trivially zero
test "$(awk 'NR > 1 && $(NF - 1) > 0' tmp_sp_p.smiss | wc -l)" -gt 100
# Without --missing, subsetted genotype counts of sparse (difflist and 1-bit)
# records come from the reader's count-only path instead.
$BUILD/plink2 $EXTRA1 $EXTRA2 --pfile tmp_sp --keep tmp_skeep.txt --freq cols=chrom,ref,alt,altfreq,nobs --hardy --geno-counts cols=chrom,ref,alt,homref,refalt,altxy,hapref,hapalt,missing --out tmp_sp_p
$BUILD/plink2 $EXTRA1 $EXTRA2 --bfile tmp_sp_b --keep tmp_skeep.txt --freq cols=chrom,ref,alt,altfreq,nobs --hardy --geno-counts cols=chrom,ref,alt,homref,refalt,altxy,hapref,hapalt,missing --out tmp_sp_b
diff -q tmp_sp_p.afreq tmp_sp_b.afreq
diff -q tmp_sp_p.hardy tmp_sp_b.hardy
diff -q tmp_sp_p.gcount tmp_sp_b.gcount
# Subsetted genotype reads of sparse records, with an evenly spaced and a
# random subset, and one keeping 95%.  With 4000 samples, difflists span
# several 64-entry groups, and these subsets exercise both of the reader's
# per-group subset loops.
awk -v ns=4000 -f make_sparse_vcf.awk > tmp_sb.vcf
$BUILD/plink2 $EXTRA1 $EXTRA2 --vcf tmp_sb.vcf --double-id --chr 1,2 --make-pgen --out tmp_sb
$BUILD/plink2 $EXTRA1 $EXTRA2 --pfile tmp_sb --make-bed --out tmp_sb_b
awk 'NR > 1 && NR % 3 == 0 {print $1, $2}' tmp_sb.psam > tmp_sbkeep3.txt
awk 'NR > 1 && ((NR * 7919) % 1000) < 500 {print $1, $2}' tmp_sb.psam > tmp_sbkeep_rand.txt
awk 'NR > 1 && NR % 20 != 0 {print $1, $2}' tmp_sb.psam > tmp_sbkeep95.txt
# Contiguous subsets: a rare variant's first difflist group usually spans
# samples 0..~2800, so these usually keep all or none of its range, which
# reading and counting both shortcut.
awk 'NR > 1 && NR <= 3301 {print $1, $2}' tmp_sb.psam > tmp_sbkeep_head.txt
awk 'NR > 3001 {print $1, $2}' tmp_sb.psam > tmp_sbkeep_tail.txt
# All but three scattered samples: groups whose range holds one of them are
# counted with the branch-per-entry loop.
awk 'NR > 1 && NR != 1001 && NR != 2002 && NR != 3003 {print $1, $2}' tmp_sb.psam > tmp_sbkeep_drop3.txt
for keep in tmp_sbkeep3.txt tmp_sbkeep_rand.txt tmp_sbkeep95.txt tmp_sbkeep_head.txt tmp_sbkeep_tail.txt tmp_sbkeep_drop3.txt; do
  $BUILD/plink2 $EXTRA1 $EXTRA2 --pfile tmp_sb --keep $keep --export A-transpose --make-bed --out tmp_sbk_p
  $BUILD/plink2 $EXTRA1 $EXTRA2 --bfile tmp_sb_b --keep $keep --export A-transpose --make-bed --out tmp_sbk_b
  diff -q tmp_sbk_p.bed tmp_sbk_b.bed
  diff -q tmp_sbk_p.traw tmp_sbk_b.traw
  $BUILD/plink2 $EXTRA1 $EXTRA2 --pfile tmp_sb --keep $keep --geno-counts --out tmp_sbk_p
  $BUILD/plink2 $EXTRA1 $EXTRA2 --bfile tmp_sb_b --keep $keep --geno-counts --out tmp_sbk_b
  diff -q <(cut -f 2,5- tmp_sbk_p.gcount) <(cut -f 2,6- tmp_sbk_b.gcount)
done

# --mind still filters on the same counts it always did.
$BUILD/plink2 $EXTRA1 $EXTRA2 --pfile tmp_all --mind 0.08 --missing --out tmp_mind
$BUILD/plink2 $EXTRA1 $EXTRA2 --pfile tmp_all --mind 0.08 --write-samples --out tmp_mind2
diff -q <(cut -f 1,2 tmp_mind.smiss | tail -n +2) <(tail -n +2 tmp_mind2.id)

# Cross-check the autosomal counts against PLINK 1.9, which computes them its
# own way.
$BUILD/plink2 $EXTRA1 $EXTRA2 --pfile tmp_auto --export ped --out tmp_auto19
plink --file tmp_auto19 --missing --out tmp_19
$BUILD/plink2 $EXTRA1 $EXTRA2 --pfile tmp_auto --missing --out tmp_p2
awk 'NR > 1 {print $2, $3}' tmp_p2.smiss | sort > tmp_p2_cts.txt
awk 'NR > 1 {print $2, $4}' tmp_19.imiss | sort > tmp_19_cts.txt
diff -q tmp_p2_cts.txt tmp_19_cts.txt

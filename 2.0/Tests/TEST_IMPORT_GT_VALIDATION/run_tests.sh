#!/bin/bash

# GT values referring to nonexistent alleles, and other GT text which isn't
# fully parsed, must be rejected by --vcf and --bcf, instead of being silently
# converted to a different genotype.  Also covers other invalid import
# settings/IDs that used to generate unusable .psam and .pvar files.

set -exo pipefail

python3 check_gt.py $1/plink2 $2 $3

# Duplicate sample IDs.
printf '##fileformat=VCFv4.2\n##contig=<ID=1>\n##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA_1\tB_1\tA_1\n1\t100\trs1\tA\tC\t.\t.\t.\tGT\t0/0\t0/1\t1/1\n' > tmp_dup.vcf
python3 ../utils/vcf_to_bcf.py tmp_dup.vcf tmp_dup.bcf
for f in vcf bcf; do
    for idmode in "" "--const-fid F" "--double-id" "--id-delim _"; do
        if $1/plink2 $2 $3 --$f tmp_dup.$f $idmode --out tmp_dup 2> tmp_err.txt; then
            echo "expected --$f to reject duplicate sample IDs"
            exit 1
        fi
        grep -q "Duplicate sample ID \".*A.1\" in --$f file" tmp_err.txt
    done
done
# Same IID, different FIDs or SIDs: not duplicates.
sed 's/A_1$/A_2/' tmp_dup.vcf > tmp_nodup.vcf
$1/plink2 $2 $3 --vcf tmp_nodup.vcf --id-delim _ --make-pgen --out tmp_nodup
$1/plink2 $2 $3 --vcf tmp_nodup.vcf --id-delim _ --iid-sid --make-pgen --out tmp_nodup

# Empty strings, spaces, and line breaks in arguments that are copied to
# whitespace-delimited ID columns.
for fid in "" "a b" $'a\tb' $'a\nb' $'a\rb'; do
    if $1/plink2 $2 $3 --vcf tmp_nodup.vcf --const-fid "$fid" --out tmp_space 2> tmp_err.txt; then
        exit 1
    fi
    grep -q "const-fid argument must be nonempty" tmp_err.txt
done
for flag in set-missing-var-ids set-all-var-ids var-id-multi var-id-multi-nonsnp; do
    extra=""
    if [[ $flag == var-id-multi* ]]; then
        extra="--set-all-var-ids @:#"
    fi
    for tmpl in '@ #' $'@\t#' $'@\n#' $'@:#\r'; do
        if $1/plink2 $2 $3 --vcf tmp_nodup.vcf $extra --$flag "$tmpl" --make-pgen --out tmp_space 2> tmp_err.txt; then
            exit 1
        fi
        grep -q "$flag template string cannot contain spaces" tmp_err.txt
    done
done

#!/bin/bash

# --vcf/--bcf 'dosage=' import of records with neither GT nor the dosage
# field(s): every call must be missing.  Previously, VCF import parsed the
# first FORMAT subfield as GT (e.g. a GP-only line under dosage=DS became
# hom-REF calls, or an "invalid GT" error), and BCF import crashed, since it
# checked whether the dosage fields existed anywhere in the file rather than
# in the record.  BCF input is written by ../utils/vcf_to_bcf.py.

set -exo pipefail

P="$1/plink2 $2 $3"

cat > tmp_in.vcf <<'VCFEOF'
##fileformat=VCFv4.3
##contig=<ID=1,length=1000>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=DS,Number=A,Type=Float,Description="Dosage">
##FORMAT=<ID=HDS,Number=.,Type=Float,Description="Haplotype dosages">
##FORMAT=<ID=GP,Number=G,Type=Float,Description="Genotype probabilities">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	s0	s1	s2
1	1	v0	A	C	.	.	.	GT:DS	0/1:0.9	1/1:2	0|0:0.1
1	2	v1	A	C	.	.	.	GP	0.1,0.2,0.7	0,0,1	1,0,0
1	3	v2	A	C	.	.	.	DS	0.25	1.5	.
1	4	v3	A	C	.	.	.	HDS:GP	0.5,0.5:0,1,0	0,1:0,1,0	1,1:0,0,1
1	5	v4	A	C	.	.	.	GT	0/1	1|0	./.
VCFEOF
python3 ../utils/vcf_to_bcf.py tmp_in.vcf tmp_in.bcf

# Expected ALT dosages (--export A counts REF alleles, so 2 - dosage).
cat > tmp_expected_ds.txt <<'TXTEOF'
v0	1.1	0	1.9
v1	NA	NA	NA
v2	1.75	0.5	NA
v3	NA	NA	NA
v4	1	1	NA
TXTEOF
# With dosage=HDS, v3 (HDS present, no GT) gets HDS dosages.
cat > tmp_expected_hds.txt <<'TXTEOF'
v0	1.1	0	1.9
v1	NA	NA	NA
v2	1.75	0.5	NA
v3	1	1	0
v4	1	1	NA
TXTEOF

for fmt in vcf bcf; do
    for field in DS HDS; do
        $P --$fmt tmp_in.$fmt dosage=$field --export A --out tmp_${fmt}_$field
        # transpose: one line per variant
        awk 'NR == 1 {for (i = 7; i <= NF; ++i) {split($i, a, "_"); id[i] = a[1]}; nc = NF; next} {for (i = 7; i <= nc; ++i) v[i] = v[i] "\t" $i} END {for (i = 7; i <= nc; ++i) print id[i] v[i]}' tmp_${fmt}_$field.raw > tmp_${fmt}_${field}_t.txt
        if [ $field = DS ]; then
            diff tmp_${fmt}_${field}_t.txt tmp_expected_ds.txt
        else
            diff tmp_${fmt}_${field}_t.txt tmp_expected_hds.txt
        fi
    done
done

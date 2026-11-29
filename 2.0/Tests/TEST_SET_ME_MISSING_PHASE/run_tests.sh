#!/bin/bash

# --set-me-missing on fully phased data: erasing a variant's Mendel errors
# must not drop the other samples' phase.  When every het of a variant is
# phased, phasepresent is implicit, and the erasing step used to mask (and
# then check) a stale buffer instead, which could unphase the whole variant.
# Checked with 1 thread and with 3 (the parallel write path).

set -exo pipefail

plink2="$1/plink2 $2"

# Father P / mother M / child K, and unrelated U.  v1 and v3 have a Mendel
# error in K (hom-ALT child of hom-REF parents); v2 has none.  U's hets are
# phased.
printf '#IID\tPAT\tMAT\tSEX\nP\t0\t0\t1\nM\t0\t0\t2\nK\tP\tM\t1\nU\t0\t0\t2\n' > tmp_me.psam
cat > tmp_me.vcf <<'VCF'
##fileformat=VCFv4.2
##contig=<ID=1,length=100000000>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	P	M	K	U
1	1000	v1	A	G	.	.	.	GT	0|0	0|0	1|1	0|1
1	2000	v2	C	T	.	.	.	GT	1|0	0|0	0|1	1|0
1	3000	v3	G	A,C	.	.	.	GT	0|0	0|0	2|2	1|2
VCF
$plink2 --vcf tmp_me.vcf --psam tmp_me.psam --make-pgen --out tmp_me_data > /dev/null
for t in 1 3; do
  $plink2 --pfile tmp_me_data --set-me-missing --make-pgen --threads $t --out tmp_me_t$t > /dev/null
  grep -q '^--set-me-missing: 2 Mendel errors addressed' tmp_me_t$t.log
  $plink2 --pfile tmp_me_t$t --export vcf --out tmp_me_t$t > /dev/null
  # U keeps its phase everywhere; K's erroneous calls are missing.
  [[ "$(grep -v '^#' tmp_me_t$t.vcf | cut -f 13 | tr '\n' ' ')" == "0|1 1|0 1|2 " ]] || exit 1
  [[ "$(grep -v '^#' tmp_me_t$t.vcf | cut -f 3,12 | tr '\t\n' ': ')" == "v1:.|. v2:0|1 v3:.|. " ]] || exit 1
done

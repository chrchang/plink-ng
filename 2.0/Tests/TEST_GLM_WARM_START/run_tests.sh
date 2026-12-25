#!/bin/bash

# --glm logistic/Firth regressions usually start one Newton step away from the
# covariate-only fit.  That's a bad starting point for very rare variants when
# the case/control ratio is unbalanced among their carriers' covariate values:
# Firth regression can then cycle instead of converging.  Such variants must
# be left to the ordinary starting point.
#
# We verify that single- and double-precision regressions, which take different
# trajectories, agree, and that nothing is reported as unfinished.

set -exo pipefail

plink2="$1/plink2 $2 $3"

python3 - <<'PY'
import math
import random
random.seed(7)
n = 300
m = 600
z = [random.gauss(0, 1) for _ in range(n)]
liab = [1.5 * x + math.log(1 / random.random() - 1) for x in z]
cutoff = {"BAL": sorted(liab)[n // 2], "UNBAL": sorted(liab)[(n * 93) // 100]}
with open("tmp_data.psam", "w") as f:
    f.write("#IID\tSEX\tBAL\tUNBAL\tCOV1\tCOV2\n")
    for i in range(n):
        f.write("s%d\t2\t%d\t%d\t%.5f\t%.5f\n" % (i, 1 + (liab[i] > cutoff["BAL"]), 1 + (liab[i] > cutoff["UNBAL"]), z[i], random.gauss(0, 1)))
with open("tmp_data.vcf", "w") as f:
    f.write("##fileformat=VCFv4.2\n##contig=<ID=1,length=1000000>\n")
    f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
    f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join("s%d" % i for i in range(n)) + "\n")
    for v in range(m):
        gts = ["0/0"] * n
        # 1-3 homozygous carriers for most variants, then some common ones
        if v < 500:
            for i in random.sample(range(n), 1 + v % 3):
                gts[i] = "1/1"
        else:
            maf = random.uniform(0.02, 0.5)
            gts = ["%d/%d" % (random.random() < maf, random.random() < maf) for _ in range(n)]
        f.write("1\t%d\tv%d\tA\tG\t.\t.\t.\tGT\t%s\n" % (v + 1, v, "\t".join(gts)))
PY
$plink2 --vcf tmp_data.vcf --psam tmp_data.psam --make-pgen --out tmp_data > /dev/null
for mode in firth firth-fallback; do
    for prec in dp sp; do
        mod=""
        if [ $prec = sp ]; then
            mod=single-prec-cc
        fi
        $plink2 --pfile tmp_data --pheno-name BAL,UNBAL --covar tmp_data.psam --covar-name COV1,COV2 --glm $mode $mod hide-covar omit-ref cols=+beta,-orbeta --out tmp_${mode}_$prec > /dev/null
    done
    for pheno in BAL UNBAL; do
        python3 compare.py tmp_${mode}_dp.$pheno.glm.* tmp_${mode}_sp.$pheno.glm.*
    done
done

# Permutation tests, missing genotypes: when phenotypes are only exchanged
# between samples with missing genotypes, every permutation yields the original
# regression, so every statistic must tie the original one.  This requires the
# starting point to not depend on the samples with missing genotypes.
python3 - <<'PY'
import random
random.seed(1)
n = 300
m = 60
miss = 40
with open("tmp_miss.psam", "w") as f:
    f.write("#IID\tSEX\tCC\tCL\tCOV1\tCOV2\n")
    for i in range(n):
        z = random.gauss(0, 1)
        f.write("s%d\t2\t%d\t%s\t%.5f\t%.5f\n" % (i, 1 + (random.gauss(z, 1) > 0), "miss" if i < miss else "c%d" % i, z, random.gauss(0, 1)))
with open("tmp_miss.vcf", "w") as f:
    f.write("##fileformat=VCFv4.2\n##contig=<ID=1,length=1000000>\n")
    f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
    f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join("s%d" % i for i in range(n)) + "\n")
    for v in range(m):
        maf = random.uniform(0.1, 0.5)
        gts = ["./."] * miss + ["%d/%d" % (random.random() < maf, random.random() < maf) for _ in range(n - miss)]
        f.write("1\t%d\tv%d\tA\tG\t.\t.\t.\tGT\t%s\n" % (v + 1, v, "\t".join(gts)))
PY
$plink2 --vcf tmp_miss.vcf --psam tmp_miss.psam --make-pgen --out tmp_miss > /dev/null
for prec in "" single-prec-cc; do
    $plink2 --pfile tmp_miss --pheno-name CC,CL --permute-within CL --covar tmp_miss.psam --covar-name COV1,COV2 --glm firth $prec hide-covar mperm=20 perm-count --seed 1 --out tmp_miss > /dev/null
    python3 ../TEST_GLM_PERM/check_perm.py identity tmp_miss.CC.glm.firth.mperm 20
    # adaptive: EMP1_CT must be half the permutation count
    $plink2 --pfile tmp_miss --pheno-name CC,CL --permute-within CL --covar tmp_miss.psam --covar-name COV1,COV2 --glm firth $prec hide-covar aperm perm-count --aperm 6 50 --seed 1 --out tmp_miss > /dev/null
    awk 'NR == 1 { for (i = 1; i <= NF; ++i) { if ($i == "EMP1_CT") c = i; if ($i == "PERM_CT") p = i } next } $c != "NA" { ++n; if (2 * $c != $p) bad = 1 } END { exit ((!n) || bad) }' tmp_miss.CC.glm.firth.aperm
done

#!/bin/bash

# Imputation-r2 (MACH_R2, MINIMAC3_R2) on chrX, chrY and MT, in --glm and
# --freq.
#
# MACH_R2 (--glm cols=+machr2 in every mode, --freq cols=+machr2):
# - chrX: computed like an autosome when all samples are female, like chrY
#   when all samples are male, NA otherwise.  (--glm used to depend on
#   whether chrX got its own sample/covariate set, multinomial always
#   reported NA, and --freq never computed chrX.)
# - chrY: haploid-corrected.  (--glm used to report twice that.)
# - MT: NA.
# MINIMAC3_R2 (--freq cols=+minimac3r2): on chrX, computed whenever there are
# no unknown-sex samples, with each male contributing one haplotype; it used
# to be NA.  On chrY it used to be twice the right value on the fast path.
# --mach-r2-filter/--minimac3-r2-filter now act on computed chrX values.

set -exo pipefail

plink2="$1/plink2 $2 $3"

# Part 1: --glm across modes, hardcall+dosage VCF with sex-appropriate ploidy.
# chr2 carries an exact copy of the chrX genotypes.
for sexmode in female male mixed; do
    python3 - "$sexmode" <<'PY'
import random, sys
sexmode = sys.argv[1]
random.seed(23)
n = 120
ids = ["s%d" % i for i in range(n)]
if sexmode == "female":
    sex = [2] * n
elif sexmode == "male":
    sex = [1] * n
else:
    sex = [(1, 2, 2)[i % 3] for i in range(n)]

def call(ploidy, p):
    # Imprecise dosage centered on the true genotype.
    g = sum(random.random() < p for _ in range(ploidy))
    ds = min(max(g + random.uniform(-0.3, 0.3), 0.0), float(ploidy))
    if ploidy == 1:
        return "%d:%.3f" % (g, ds)
    return "%s:%.3f" % (("0/0", "0/1", "1/1")[g], ds)

rows = []
for v in range(4):
    p = 0.2 + 0.1 * v
    rows.append(("1", 1000 + v, [call(2, p) for i in range(n)]))
    xcalls = [call(1 if sex[i] == 1 else 2, p) for i in range(n)]
    rows.append(("X", 10000000 + v, xcalls))
    rows.append(("2", 2000 + v, xcalls))
    rows.append(("Y", 5000000 + v, [call(1, p) if sex[i] == 1 else ".:." for i in range(n)]))
    rows.append(("MT", 100 + v, [call(1, p) for i in range(n)]))
rows.sort(key=lambda r: ("1", "2", "X", "Y", "MT").index(r[0]))
with open("tmp_data.vcf", "w") as f:
    f.write("##fileformat=VCFv4.2\n")
    for c, l in (("1", 100000), ("2", 100000), ("X", 100000000), ("Y", 50000000), ("MT", 16569)):
        f.write("##contig=<ID=%s,length=%d>\n" % (c, l))
    f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
    f.write('##FORMAT=<ID=DS,Number=A,Type=Float,Description="Dosage">\n')
    f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(ids) + "\n")
    for chrom, pos, calls in rows:
        f.write("%s\t%d\tc%s_%d\tA\tG\t.\t.\t.\tGT:DS\t%s\n" % (chrom, pos, chrom, pos, "\t".join(calls)))
with open("tmp_data.psam", "w") as f:
    f.write("#IID\tSEX\tQT\tCC\tCAT\n")
    for i in range(n):
        f.write("%s\t%d\t%.6f\t%d\t%s\n" % (ids[i], sex[i], random.gauss(0, 1), random.randint(1, 2), random.choice(("lo", "mid", "hi"))))
PY
    $plink2 --vcf tmp_data.vcf dosage=DS --psam tmp_data.psam --make-pgen --out tmp_data > /dev/null
    $plink2 --pfile tmp_data --freq cols=chrom,machr2 --out tmp_freq > /dev/null

    for chrsel in "" "--chr X"; do
        $plink2 --pfile tmp_data $chrsel --glm allow-no-covars multinomial cols=+machr2 --out tmp_glm > /dev/null
        $plink2 --pfile tmp_data $chrsel --pheno-name CAT --glm allow-no-covars ordinal cols=+machr2 --out tmp_glm_ord > /dev/null
        python3 - "$sexmode" "$chrsel" <<'PY'
import sys
sexmode, chrsel = sys.argv[1], sys.argv[2]

def load(fname):
    with open(fname) as f:
        header = f.readline().rstrip("\n").split("\t")
        i = header.index("ID")
        k = header.index("MACH_R2")
        rows = [line.rstrip("\n").split("\t") for line in f]
        return {r[i]: r[k] for r in rows}

freq = load("tmp_freq.afreq")
modes = {m: load("tmp_glm.%s.glm.%s" % m) for m in
         (("QT", "linear"), ("CC", "logistic.hybrid"), ("CAT", "multinomial.hybrid"))}
modes["ordinal"] = load("tmp_glm_ord.CAT.glm.ordinal")
lin = modes[("QT", "linear")]
assert lin, "no linear output"
for m, vals in modes.items():
    assert vals.keys() == lin.keys(), m
    for vid, val in vals.items():
        assert val == lin[vid], (m, vid, val, lin[vid])

def close(a, b):
    return abs(float(a) - float(b)) <= 1e-5 * max(1.0, abs(float(b)))

for vid, val in lin.items():
    chrom, pos = vid[1:].split("_")
    if chrom == "MT":
        assert val == "NA", (vid, val)
        assert freq[vid] == "NA", (vid, freq[vid])
    elif chrom == "X":
        if sexmode == "mixed":
            assert val == "NA", (vid, val)
            assert freq[vid] == "NA", (vid, freq[vid])
        else:
            assert close(val, freq[vid]), (vid, val, freq[vid])
            if sexmode == "female" and not chrsel:
                assert close(val, lin["c2_" + str(2000 + int(pos) - 10000000)]), vid
            if sexmode == "male":
                assert float(val) < 1.5, (vid, val)
    elif chrom == "Y":
        assert close(val, freq[vid]), (vid, val, freq[vid])
        assert float(val) < 1.5, (vid, val)
    else:
        assert close(val, freq[vid]), (vid, val, freq[vid])
assert any(v.startswith("cX_") for v in lin)
if (not chrsel) and (sexmode != "female"):
    assert any(v.startswith("cY_") for v in lin)
PY
    done
done

# Part 2: --freq against independently computed values, from phased HDS
# data (including a triallelic variant and duplicated variants).
for sexmode in female male mixed nosex; do
    python3 make_data.py $sexmode tmp_hds
    $plink2 --vcf tmp_hds.vcf dosage=HDS --psam tmp_hds.psam --make-pgen --out tmp_hds > /dev/null
    for metric in minimac3r2 machr2; do
        $plink2 --pfile tmp_hds --freq cols=chrom,$metric --out tmp_hds_$metric > /dev/null
        $plink2 --pfile tmp_hds --freq cols=chrom,$metric --threads 1 --out tmp_hds_${metric}_t1 > /dev/null
        cmp tmp_hds_$metric.afreq tmp_hds_${metric}_t1.afreq
    done
    python3 - $sexmode <<'PY'
import sys
sexmode = sys.argv[1]
ref = {}
with open("tmp_hds.ref") as f:
    for line in f:
        vid, minimac3, mach = line.rstrip("\n").split("\t")
        ref[vid] = (float(minimac3), float(mach))

def check(fname, which, expect_na):
    with open(fname) as f:
        header = f.readline().rstrip("\n").split("\t")
        i = header.index("ID")
        rows = [line.rstrip("\n").split("\t") for line in f]
    assert len(rows) == len(ref)
    for r in rows:
        val = r[-1]
        want = ref[r[i]][which]
        if expect_na:
            assert val == "NA", (fname, r[i], val)
        else:
            assert abs(float(val) - want) <= 2e-4 * max(1.0, abs(want)), (fname, r[i], val, want)

check("tmp_hds_minimac3r2.afreq", 0, sexmode == "nosex")
check("tmp_hds_machr2.afreq", 1, sexmode in ("mixed", "nosex"))
PY
done

# The filters act on computed chrX values (mixed: minimac3-r2 only), and
# keep variants where the value is NA.
python3 make_data.py mixed tmp_hds
$plink2 --vcf tmp_hds.vcf dosage=HDS --psam tmp_hds.psam --make-pgen --out tmp_hds > /dev/null
$plink2 --pfile tmp_hds --minimac3-r2-filter 0.87 --write-snplist --out tmp_flt3 > /dev/null
$plink2 --pfile tmp_hds --mach-r2-filter 0.87 --write-snplist --out tmp_fltm > /dev/null
[[ "$(cat tmp_flt3.snplist | wc -l)" -eq "$(awk '$2 >= 0.87' tmp_hds.ref | wc -l)" ]]
[[ "$(cat tmp_flt3.snplist | wc -l)" -lt 10 ]]
[[ "$(cat tmp_fltm.snplist | wc -l)" -eq 10 ]]

# chrY: minimac3-r2 equals (haploid-corrected) MaCH-r2, on both the fast path
# and the unknown-sex-sample path, and both equal all-male chrX MaCH-r2.
# (The unknown-sex-sample path still ignores multiallelic dosages, so the
# triallelic variant v10000040 is left out of that comparison.)
python3 make_data.py male tmp_hds
$plink2 --vcf tmp_hds.vcf dosage=HDS --psam tmp_hds.psam --make-pgen --out tmp_hds > /dev/null
$plink2 --pfile tmp_hds --freq cols=chrom,machr2 --out tmp_xm > /dev/null
awk 'BEGIN{FS=OFS="\t"} /^#/{print;next} {$1="Y"; print}' tmp_hds.pvar > tmp_y.pvar
cp tmp_hds.pgen tmp_y.pgen
cp tmp_hds.psam tmp_y.psam
$plink2 --pfile tmp_y --freq cols=chrom,machr2 --out tmp_ym > /dev/null
$plink2 --pfile tmp_y --freq cols=chrom,minimac3r2 --out tmp_y3 > /dev/null
awk 'BEGIN{FS=OFS="\t"} NR==3{$2="NA"} {print}' tmp_hds.psam > tmp_y.psam
$plink2 --pfile tmp_y --freq cols=chrom,minimac3r2 --out tmp_y3s > /dev/null
[[ "$(cut -f2- tmp_xm.afreq)" == "$(cut -f2- tmp_ym.afreq)" ]]
[[ "$(cut -f3 tmp_ym.afreq | tail -n +2)" == "$(cut -f3 tmp_y3.afreq | tail -n +2)" ]]
[[ "$(grep -v v10000040 tmp_y3.afreq | cut -f3)" == "$(grep -v v10000040 tmp_y3s.afreq | cut -f3)" ]]

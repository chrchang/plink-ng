#!/bin/bash

# --glm cols=+machr2 on chrX, chrY and MT.
#
# The worker threads compute MACH_R2 with the diploid formula.  All --glm
# modes must report:
# - chrX: NA, unless all samples are female, in which case it's treated like
#   an autosome.  (linear/logistic used to report the uncorrected value
#   whenever chrX didn't get its own sample/covariate set, e.g. all-male data
#   or a chrX-only run; multinomial always reported NA.)
# - chrY: the haploid-corrected value, matching --freq cols=+machr2.  (Used to
#   be twice that.)
# - MT: NA.
# chr2 carries an exact copy of the chrX genotypes; with all-female data,
# chrX must match it.

set -exo pipefail

plink2="$1/plink2 $2 $3"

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
with open("tmp_data.vcf", "w") as f:
    f.write("##fileformat=VCFv4.2\n")
    for c, l in (("1", 100000), ("2", 100000), ("X", 100000000), ("Y", 50000000), ("MT", 16569)):
        f.write("##contig=<ID=%s,length=%d>\n" % (c, l))
    f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
    f.write('##FORMAT=<ID=DS,Number=A,Type=Float,Description="Dosage">\n')
    f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(ids) + "\n")
    rows.sort(key=lambda r: ("1", "2", "X", "Y", "MT").index(r[0]))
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
    elif chrom == "X":
        if sexmode == "female":
            if not chrsel:
                assert close(val, lin["c2_" + str(2000 + int(pos) - 10000000)]), vid
        else:
            assert val == "NA", (vid, val)
    elif chrom == "Y":
        assert close(val, freq[vid]), (vid, val, freq[vid])
        assert float(val) < 1.5, (vid, val)
    else:
        assert val != "NA", vid
assert any(v.startswith("cX_") for v in lin)
if (not chrsel) and (sexmode != "female"):
    assert any(v.startswith("cY_") for v in lin)
PY
    done
done

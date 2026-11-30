#!/bin/bash

# --sort-vars with an INFO column.  When the INFO strings don't all fit in
# memory, they're reloaded through temporary shard files (and, past 240
# shards, resharded recursively); --debug sort-vars-info-batch= forces that
# here.  The shard path used to undercount its memory needs, overrunning the
# workspace (corrupting the output, which could grow without bound), and the
# resharding step handed the text reader a filename buffer that it then
# overwrote (failures, or wrong INFO strings, depending on thread timing).
# Every path must match the in-memory one, which is checked against a Python
# sort.

set -exo pipefail

plink2="$1/plink2 $2"

# 3000 variants: chromosome blocks out of order, positions shuffled within
# each block, INFO strings of varying length (some missing).
python3 - <<'PY'
import random
rng = random.Random(1)
chroms = ["3", "1", "22", "2"]
recs = []
for c in chroms:
    poss = list(range(1000, 1000 + 10 * 750, 10))
    rng.shuffle(poss)
    for p in poss:
        recs.append((c, p))
with open("tmp_in.vcf", "w") as f:
    f.write("##fileformat=VCFv4.2\n")
    for c in ["1", "2", "3", "22"]:
        f.write("##contig=<ID=%s,length=100000>\n" % c)
    f.write('##INFO=<ID=AF,Number=1,Type=Float,Description="x">\n')
    f.write('##INFO=<ID=CSQ,Number=.,Type=String,Description="x">\n')
    f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="x">\n')
    f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\n")
    lines = []
    for i, (c, p) in enumerate(recs):
        r = rng.random()
        if r < 0.1:
            info = "."
        else:
            info = "AF=%.4f;CSQ=%s" % (rng.random(), "|".join("v%d" % rng.randrange(10**6) for _ in range(rng.randrange(1, 40))))
        f.write("%s\t%d\tv%d\tA\tG\t.\t.\t%s\tGT\t0/1\t1/1\n" % (c, p, i, info))
        lines.append((["1", "2", "3", "22"].index(c), p, "%s\t%d\tv%d\tA\tG\t%s\n" % (c, p, i, info)))
lines.sort()
with open("tmp_expected.txt", "w") as f:
    f.write("".join(l[2] for l in lines))
PY
$plink2 --vcf tmp_in.vcf --make-pgen --out tmp_in > /dev/null
$plink2 --pfile tmp_in --sort-vars --make-pgen --out tmp_ref > /dev/null
grep -v "^#" tmp_ref.pvar > tmp_ref_body.txt
diff -q tmp_expected.txt tmp_ref_body.txt
for n in 500 7 1; do
  $plink2 --pfile tmp_in --sort-vars --debug sort-vars-info-batch=$n --make-pgen --out tmp_b$n > /dev/null
  cmp tmp_ref.pvar tmp_b$n.pvar
  cmp tmp_ref.pgen tmp_b$n.pgen
  ! ls tmp_b$n.info.tmp* 2> /dev/null
done

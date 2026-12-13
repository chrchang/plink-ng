# Phased-HDS chrX data for --freq cols=+machr2/+minimac3r2, with independently
# computed reference values.
import random, sys

# usage: make_data.py <sexmode: female|male|mixed|nosex> <out prefix>
# Writes <prefix>.vcf (phased GT + HDS), <prefix>.psam, and <prefix>.ref
# (independent minimac3-r2 / MaCH-r2 reference values, ALT frequencies, and
# haplotype count per variant ID; males contribute one haplotype, everyone
# else two).
sexmode, prefix = sys.argv[1], sys.argv[2]
random.seed(31)
n = 150
ids = ["s%d" % i for i in range(n)]
if sexmode == "female":
    sex = [2] * n
elif sexmode == "male":
    sex = [1] * n
else:
    sex = [(1, 2, 2)[i % 3] for i in range(n)]
    if sexmode == "nosex":
        sex[5] = 0


def q(x):
    # plink stores dosages in 1/16384 units
    return round(x * 16384) / 16384


def imputed_hap(true_allele, alt_ct, noise):
    # haplotype dosage vector over alts, summing to <= 1
    v = [0.0] * alt_ct
    if true_allele:
        v[true_allele - 1] = 1.0
    if random.random() < noise:
        # smear toward a random allele
        other = random.randrange(alt_ct + 1)
        w = random.uniform(0.2, 0.6)
        v = [(1 - w) * x for x in v]
        if other:
            v[other - 1] += w
    return [q(x) for x in v]


def r2_stats(haps, alt_ct):
    # haps: list of per-haplotype alt-dosage vectors; ref = 1 - sum
    H = len(haps)
    if not H:
        return float("nan")
    vecs = [[1 - sum(h)] + h for h in haps]
    m = [sum(v[k] for v in vecs) / H for k in range(alt_ct + 1)]
    msq = sum(x * x for x in m)
    exp = H * (1 - msq)
    obs = sum(sum(x * x for x in v) for v in vecs) - H * msq
    return obs / exp if exp > 1e-12 else float("nan")


variants = []
pos = 10000000
for vi in range(8):
    alt_ct = 2 if vi == 3 else 1
    freqs = [0.15 + 0.08 * vi] + ([0.2] if alt_ct == 2 else [])
    for dup in range(2 if vi in (1, 5) else 1):
        # duplicates encourage LD-compressed storage
        variants.append((pos, alt_ct, freqs, vi))
        pos += 10

calls_by_var = []
for pos, alt_ct, freqs, vi in variants:
    random.seed(1000 + vi)  # duplicates get identical data
    calls = []
    for i in range(n):
        ploidy = 1 if sex[i] == 1 else 2
        noise = 0.5 if sex[i] == 1 else 0.15
        haps = []
        alleles = []
        for _ in range(ploidy):
            r = random.random()
            a = 0
            acc = 0.0
            for k, f in enumerate(freqs):
                acc += f
                if r < acc:
                    a = k + 1
                    break
            alleles.append(a)
            haps.append(imputed_hap(a, alt_ct, noise))
        calls.append((ploidy, alleles, haps))
    calls_by_var.append(calls)

with open(prefix + ".vcf", "w") as f:
    f.write("##fileformat=VCFv4.2\n##contig=<ID=X,length=100000000>\n")
    f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
    f.write('##FORMAT=<ID=HDS,Number=.,Type=Float,Description="Haploid dosage">\n')
    f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(ids) + "\n")
    for (pos, alt_ct, freqs, vi), calls in zip(variants, calls_by_var):
        alts = "C,G" if alt_ct == 2 else "C"
        fields = []
        for ploidy, alleles, haps in calls:
            gt = "|".join(str(a) for a in alleles)
            hds = ",".join("%.6f" % x for h in haps for x in h)
            fields.append(gt + ":" + hds)
        f.write("X\t%d\tv%d\tA\t%s\t.\t.\t.\tGT:HDS\t%s\n" % (pos, pos, alts, "\t".join(fields)))

with open(prefix + ".psam", "w") as f:
    f.write("#IID\tSEX\tQT\n")
    for i in range(n):
        f.write("%s\t%s\t%.4f\n" % (ids[i], "NA" if sex[i] == 0 else sex[i], random.gauss(0, 1)))

with open(prefix + ".ref", "w") as f:
    for (pos, alt_ct, freqs, vi), calls in zip(variants, calls_by_var):
        haps = [h for ploidy, alleles, hs in calls for h in hs]
        minimac3 = r2_stats(haps, alt_ct)
        # MaCH-r2: unphased; each diploid sample's two haplotypes replaced by
        # their mean, then x2.  Haploid: plain haplotype value.
        unph = []
        for ploidy, alleles, hs in calls:
            if ploidy == 2:
                mean = [(a + b) / 2 for a, b in zip(hs[0], hs[1])]
                unph += [mean, mean]
            else:
                unph.append(hs[0])
        mach = r2_stats(unph, alt_ct) * (2 if all(p == 2 for p, _, _ in calls) else 1)
        q_haps = [[q(float("%.6f" % x)) for x in h] for h in haps]
        freqs = [sum(h[k] for h in q_haps) / len(q_haps) for k in range(alt_ct)]
        f.write("v%d\t%r\t%r\t%s\t%d\n" % (pos, minimac3, mach, ",".join(repr(x) for x in freqs), len(haps)))

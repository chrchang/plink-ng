#!/usr/bin/env python3
"""Writes a random VCF with multiallelic DS/HDS/GP dosages, for plink2
--vcf/--bcf dosage import tests.

Usage:
  vcf_multiallelic_dosage_gen.py <output .vcf> <seed> [sample_ct] [variant_ct]

Each variant gets 2-6 or 13 alleles (mostly 3+; 13 exercises two-digit
allele indexes) and a random FORMAT subset of
GT:DS:HDS:GP (GT usually present).  Calls are diploid, or haploid (chrX
males are not modeled; haploid calls are just one-allele GTs).  Dosage
values come from a mix of exact calls, near-exact calls (to exercise the
hardcall and erase thresholds), and diffuse distributions, printed with 1-6
decimal places, and are sometimes missing ('.').  ALT-dosage sums sometimes
exceed the maximum by a little (multiallelic variants only), as rounding
can make them.  GT is either
consistent with the dosage (sometimes phased) or unrelated.
"""

import math
import random
import sys


def rand_copies(rng, allele_ct, total):
    # allele dosages summing to total (1 or 2)
    mode = rng.random()
    vec = [0.0] * allele_ct
    if mode < 0.3:
        for _ in range(int(total)):
            vec[rng.randrange(allele_ct)] += 1.0
        return vec
    if mode < 0.6:
        for _ in range(int(total)):
            vec[rng.randrange(allele_ct)] += 1.0
        # nudge
        a = rng.randrange(allele_ct)
        b = rng.randrange(allele_ct)
        amt = min(vec[a], rng.random() * 0.12)
        vec[a] -= amt
        vec[b] += amt
        return vec
    weights = [rng.random() ** 2 for _ in range(allele_ct)]
    tot = sum(weights)
    return [w * total / tot for w in weights]


def fmt(rng, x):
    digits = rng.choice([1, 2, 3, 4, 6, 6])
    s = "%.*f" % (digits, x)
    if "." in s:
        s = s.rstrip("0").rstrip(".")
    return s if s != "-0" else "0"


def alt_vals(rng, copies):
    # ALT entries, occasionally rounded up so that the sum slightly exceeds
    # the maximum
    vals = [fmt(rng, x) for x in copies[1:]]
    if sum(float(v) for v in vals) > sum(copies) + 0.001:
        # coarse rounding overshot; keep the sum within tolerance
        vals = ["%.6f" % x for x in copies[1:]]
    if (len(vals) > 1) and (rng.random() < 0.15):
        # round up to 3 decimal places (the biallelic code path has no
        # tolerance for this)
        vals = ["%.3f" % (math.ceil(x * 1000 - 1e-9) / 1000) for x in copies[1:]]
    return vals


def main():
    out_fname = sys.argv[1]
    rng = random.Random(int(sys.argv[2]))
    sample_ct = int(sys.argv[3]) if len(sys.argv) > 3 else 50
    variant_ct = int(sys.argv[4]) if len(sys.argv) > 4 else 40
    out = open(out_fname, "w")
    out.write("##fileformat=VCFv4.3\n")
    out.write("##contig=<ID=1,length=1000000>\n")
    out.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
    out.write('##FORMAT=<ID=DS,Number=A,Type=Float,Description="Dosage">\n')
    out.write('##FORMAT=<ID=HDS,Number=.,Type=Float,Description="Haplotype dosages">\n')
    out.write('##FORMAT=<ID=GP,Number=G,Type=Float,Description="Genotype probabilities">\n')
    out.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join("s%d" % i for i in range(sample_ct)) + "\n")
    for vidx in range(variant_ct):
        allele_ct = rng.choice([2, 3, 3, 3, 4, 4, 5, 6, 13])
        alleles = ["A" + "C" * i for i in range(allele_ct)]
        fields = ["GT"] if rng.random() < 0.9 else []
        for key in ("DS", "HDS", "GP"):
            if rng.random() < 0.6:
                fields.append(key)
        if (not fields) or (fields == ["GT"]):
            fields.append("DS")
        has_gt = "GT" in fields
        cols = ["1", str(vidx + 1), "v%d" % vidx, alleles[0], ",".join(alleles[1:]), ".", ".", ".", ":".join(fields)]
        for _ in range(sample_ct):
            haploid = has_gt and (rng.random() < 0.15)
            hap_ct = 1 if haploid else 2
            haps = [rand_copies(rng, allele_ct, 1) for _ in range(hap_ct)]
            if rng.random() < 0.3:
                haps = [haps[0]] * hap_ct
            # heterozygous call with both haplotypes split 50/50 (HDS gives
            # no phase), paired with a phased GT
            split_het = None
            if (hap_ct == 2) and (rng.random() < 0.06):
                split_het = rng.sample(range(allele_ct), 2)
                hap = [0.0] * allele_ct
                hap[split_het[0]] = 0.5
                hap[split_het[1]] = 0.5
                haps = [hap, hap]
            copies = [sum(h[i] for h in haps) for i in range(allele_ct)]
            entries = []
            for key in fields:
                missing = rng.random() < 0.08
                if key == "GT":
                    if rng.random() < 0.06:
                        entries.append("." if haploid else rng.choice(["./.", ".|."]))
                        continue
                    if split_het is not None:
                        calls = split_het
                        entries.append("%d|%d" % tuple(calls))
                        continue
                    if rng.random() < 0.7:
                        # most likely alleles
                        calls = [max(range(allele_ct), key=lambda i: h[i]) for h in haps]
                    else:
                        calls = [rng.randrange(allele_ct) for _ in range(hap_ct)]
                    sep = "|" if rng.random() < 0.5 else "/"
                    entries.append(sep.join(str(c) for c in calls))
                elif missing:
                    entries.append(".")
                elif key == "DS":
                    entries.append(",".join(alt_vals(rng, copies)))
                elif key == "HDS":
                    entries.append(",".join(sum((alt_vals(rng, h) for h in haps), [])))
                elif rng.random() < 0.03:
                    # all-zero GP: always missing
                    entries.append(",".join(["0"] * (allele_ct if haploid else (allele_ct * (allele_ct + 1) // 2))))
                else:
                    if haploid:
                        probs = haps[0]
                    else:
                        probs = []
                        for b in range(allele_ct):
                            for a in range(b + 1):
                                p = haps[0][a] * haps[1][b]
                                if a != b:
                                    p += haps[0][b] * haps[1][a]
                                probs.append(p)
                    entries.append(",".join(fmt(rng, p) for p in probs))
            # trailing fields may be dropped
            while (len(entries) > 1) and (entries[-1] == ".") and (rng.random() < 0.5):
                entries.pop()
            cols.append(":".join(entries))
        out.write("\t".join(cols) + "\n")
    out.close()


main()

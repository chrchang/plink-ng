#!/usr/bin/env python3
import os
import random
import subprocess
import sys

plink2 = sys.argv[1:]
rng = random.Random(5)
sample_ct = 30
chroms = ["1"] * 30 + ["2"] * 10 + ["X"] * 10 + ["Y"] * 4 + ["MT"] * 6
variant_ct = len(chroms)


def write(fname, lines):
    with open(fname, "w") as f:
        f.write("".join(line + "\n" for line in lines))


def run(*args):
    return subprocess.run(plink2 + list(args), stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)


def run_ok(*args):
    result = run(*args)
    if result.returncode:
        sys.exit("FAILED: %s\n%s" % (" ".join(args), result.stderr))


# Trios, with IIDs in descending order.
fam = []
for i in range(sample_ct):
    parents = "%d %d" % (sample_ct - i + 2, sample_ct - i + 1) if i % 3 == 2 else "0 0"
    fam.append("F%d %d %s %d %d" % (i // 3, sample_ct - i, parents, 1 + i % 3 % 2, 1 + i % 2))
ids = [line.split()[:2] for line in fam]

alleles = [rng.choice([("A", "G"), ("C", "T"), ("A", "T")]) for _ in chroms]
genos = [[rng.choice([0, 1, 2, 2, 3, 3, 3]) if j % 5 else rng.choice([0, 3]) for j in range(variant_ct)] for _ in range(sample_ct)]
# v6 and v7 are identical, to support the --rm-dup case.
alleles[7] = alleles[6]
for row in genos:
    row[7] = row[6]
bed = bytearray(b"\x6c\x1b\x00")
for row in genos:
    for j in range(0, variant_ct, 4):
        bed.append(sum(geno << (2 * k) for k, geno in enumerate(row[j:j + 4])))

# "rev" has descending positions on chr1, and "dup" has a duplicate ID.
for ds in ("srt", "rev", "dup"):
    bim = []
    for j, chrom in enumerate(chroms):
        bp = 1000 - j if (ds == "rev" and chrom == "1") else 1000 + j
        var_id = 6 if (ds == "dup" and j == 7) else j
        bim.append("%s v%d 0 %d %s %s" % (chrom, var_id, bp, alleles[j][0], alleles[j][1]))
    for orient in ("s", "v"):
        prefix = "tmp_%s_%s" % (ds, orient)
        write(prefix + ".fam", fam)
        write(prefix + ".bim", bim)
    with open("tmp_%s_s.bed" % ds, "wb") as f:
        f.write(bed)
# Variant-major version.
vbed = bytearray(b"\x6c\x1b\x01")
for j in range(variant_ct):
    for i in range(0, sample_ct, 4):
        vbed.append(sum(genos[i + k][j] << (2 * k) for k in range(min(4, sample_ct - i))))
for ds in ("srt", "rev", "dup"):
    with open("tmp_%s_v.bed" % ds, "wb") as f:
        f.write(vbed)

write("tmp_a1.txt", ["%s v%d" % (a[0], j) for j, a in enumerate(alleles)])
write("tmp_a2.txt", ["%s v%d" % (a[1], j) for j, a in enumerate(alleles)])
write("tmp_at.txt", ["v%d" % j for j, a in enumerate(alleles) if a == ("A", "T")])
write("tmp_order.txt", [" ".join(x) for x in sorted(ids)])
write("tmp_snps.txt", ["v1", "v2", "v11"])
write("tmp_samples.txt", [" ".join(x) for x in ids[:12]])
write("tmp_zero.txt", ["v1 g1", "v12 g1", "v13 g2"])
write("tmp_clusters.txt", ["%s %s g%d" % (x[0], x[1], 1 + i % 2) for i, x in enumerate(ids)])
write("tmp_genes.txt", ["1 1005 1012 G1", "2 1031 1034 G2"])
write("tmp_map.txt", ["v1 -5"])
write("tmp_ref.fa", [">%s\n%s" % (c, "".join(rng.choice("ACGT") for _ in range(1100))) for c in ("1", "2", "X", "Y", "MT")])

# (dataset, shortcut expected, arguments)
cases = [
    # Genotype matrix unchanged.
    ("srt", 1, ""),
    ("rev", 1, "--zero-cms"),
    ("srt", 1, "--flip tmp_snps.txt"),
    ("srt", 1, "--real-ref-alleles"),
    ("srt", 1, "--split-par 1045 1048"),
    # Reordering.
    ("srt", 0, "--indiv-sort natural"),
    ("srt", 0, "--indiv-sort ascii"),
    ("srt", 0, "--indiv-sort file tmp_order.txt"),
    ("rev", 0, "--sort-vars"),
    ("rev", 0, "--sort-vars --indiv-sort natural"),
    # Recoding.
    ("srt", 0, "--ref-allele force tmp_a1.txt 1 2"),
    ("srt", 0, "--alt-allele force tmp_a2.txt 1 2"),
    ("srt", 0, "--alt1-allele force tmp_a2.txt 1 2"),
    ("srt", 0, "--maj-ref force"),
    ("srt", 0, "--ref-from-fa force --fa tmp_ref.fa"),
    ("srt", 0, "--flip tmp_at.txt --flip-subset tmp_samples.txt"),
    ("srt", 0, "--zero-cluster tmp_zero.txt --within tmp_clusters.txt"),
    ("srt", 0, "--set-mixed-mt-missing"),
    ("srt", 0, "--set-mixed-mt-missing keep-dosage"),
    ("srt", 0, "--set-invalid-haploid-missing"),
    ("srt", 0, "--set-invalid-haploid-missing keep-dosage"),
    ("srt", 0, "--set-me-missing"),
    ("srt", 0, "--fill-missing-with-ref"),
    # Filters.
    ("srt", 0, "--chr 2"),
    ("srt", 0, "--not-chr 1"),
    ("srt", 0, "--autosome"),
    ("srt", 0, "--exclude-palindromic-snps"),
    ("srt", 0, "--extract tmp_snps.txt"),
    ("srt", 0, "--keep tmp_samples.txt"),
    ("srt", 0, "--maf 0.2"),
    ("srt", 0, "--update-map tmp_map.txt 2 1"),
    ("srt", 0, "--make-set tmp_genes.txt --gene G2"),
    ("srt", 0, "--make-set tmp_genes.txt --gene-all"),
    ("srt", 0, "--king-cutoff 0.02"),
    ("dup", 0, "--rm-dup force-first"),
]


def contents(prefix, input_flag="--pfile"):
    run_ok(input_flag, prefix, "--export", "vcf", "--out", prefix + "_e")
    with open(prefix + "_e.vcf") as f:
        return [line for line in f if not line.startswith("##")]


baseline = {}
fail_ct = 0
for ds, shortcut_expected, args in cases:
    desc = "%s --make-pgen %s" % (ds, args)
    outs = ("tmp_out_s", "tmp_out_v")
    for out in outs:
        for ext in (".pgen", ".pvar", ".psam", ".pgen.vmaj"):
            if os.path.exists(out + ext):
                os.remove(out + ext)
    for orient, out in zip("sv", outs):
        run_ok("--bfile", "tmp_%s_%s" % (ds, orient), "--make-pgen", *(args.split() + ["--out", out]))
    expected = contents(outs[1])
    if ds not in baseline:
        run_ok("--bfile", "tmp_%s_v" % ds, "--make-pgen", "--out", "tmp_base")
        baseline[ds] = contents("tmp_base")
    problems = []
    if not shortcut_expected and expected == baseline[ds]:
        problems.append("case has no effect")
    if int(not os.path.exists(outs[0] + ".pgen.vmaj")) != shortcut_expected:
        problems.append("shortcut use not as expected")
    result = run("--pfile", outs[0], "--validate", "--out", "tmp_val")
    if result.returncode:
        problems.append("--validate failed")
    elif contents(outs[0]) != expected:
        problems.append("contents differ")
    print("%s: %s" % ("FAILED (%s)" % ", ".join(problems) if problems else "ok", desc), flush=True)
    fail_ct += bool(problems)

# --loop-cats writes one fileset per category.
write("tmp_cats.txt", ["#FID IID C"] + ["%s %s c%d" % (x[0], x[1], i % 2) for i, x in enumerate(ids)])
for orient in "sv":
    for cat in ("c0", "c1"):
        fname = "tmp_loop_%s.%s.pgen" % (orient, cat)
        if os.path.exists(fname):
            os.remove(fname)
    run_ok("--bfile", "tmp_srt_" + orient, "--pheno", "tmp_cats.txt", "--loop-cats", "C", "--make-pgen", "--out", "tmp_loop_" + orient)
loop_ok = all(os.path.exists("tmp_loop_s.%s.pgen" % cat) and contents("tmp_loop_s." + cat) == contents("tmp_loop_v." + cat) for cat in ("c0", "c1"))
print("%s: srt --make-pgen --loop-cats" % ("ok" if loop_ok else "FAILED"), flush=True)
fail_ct += not loop_ok

# Variants with negative positions are skipped even without a filter flag.
with open("tmp_srt_s.bim") as f:
    bim = f.read().splitlines()
bim[4] = bim[4].replace(" 1004 ", " -1 ")
write("tmp_neg.bim", bim)
for make_flag, input_flag in (("--make-pgen", "--pfile"), ("--make-bpgen", "--bpfile")):
    for orient in "sv":
        run_ok("--bed", "tmp_srt_%s.bed" % orient, "--bim", "tmp_neg.bim", "--fam", "tmp_srt_s.fam", make_flag, "--out", "tmp_neg_" + orient)
    expected = contents("tmp_neg_v", input_flag)
    validate_ok = not run(input_flag, "tmp_neg_s", "--validate", "--out", "tmp_val").returncode
    neg_ok = (len(expected) == variant_ct) and validate_ok and (contents("tmp_neg_s", input_flag) == expected)
    print("%s: negative position, %s" % ("ok" if neg_ok else "FAILED", make_flag), flush=True)
    fail_ct += not neg_ok

if fail_ct:
    sys.exit("%d/%d cases failed." % (fail_ct, len(cases) + 3))

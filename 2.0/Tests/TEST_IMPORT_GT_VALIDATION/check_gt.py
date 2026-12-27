#!/usr/bin/env python3
"""usage: check_gt.py <plink2> [extra plink2 args...]

Places one GT value at a time in an otherwise-ordinary VCF/BCF, and verifies
that invalid values are rejected no matter which parsing loop sees them, while
the largest valid allele index is imported correctly.
"""

import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
VCF_TO_BCF = os.path.join(HERE, "..", "utils", "vcf_to_bcf.py")
PLINK2 = [sys.argv[1]] + [a for a in sys.argv[2:] if a]
HEADER = """##fileformat=VCFv4.2
##contig=<ID=1>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype Quality">
##FORMAT=<ID=DS,Number=A,Type=Float,Description="Dosage">
"""
# Covers full vectors and the remainder, for all vector widths.
SAMPLE_CT = 75


def alts(alt_ct):
    out = []
    for i in range(alt_ct):
        s = "C"
        while True:
            s += "ACGT"[i % 4]
            i //= 4
            if not i:
                break
        out.append(s)
    return ",".join(out)


def make_vcf(fname, alt_ct, gt, pos, sep, fmt):
    """All samples are 0<sep>1, except that sample #pos has the given GT."""
    gts = ["0%s1" % sep] * SAMPLE_CT
    gts[pos] = gt
    if fmt == "GT:GQ":
        gts = [x + ":50" for x in gts]
    elif fmt == "GT:DS":
        gts = [x + ":." for x in gts]
    with open(fname, "w", newline="\n") as f:
        f.write(HEADER)
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t")
        f.write("\t".join("s%d" % i for i in range(SAMPLE_CT)) + "\n")
        f.write("1\t100\trs1\tC\t%s\t.\t.\t.\t%s\t%s\n" % (alts(alt_ct), fmt, "\t".join(gts)))


def run(job):
    idx, kind, alt_ct, gt, pos, sep, fmt, flags, expected = job
    prefix = "tmp_gt%d" % idx
    vcf = prefix + ".vcf"
    make_vcf(vcf, alt_ct, gt, pos, sep, fmt)
    infile = vcf
    if kind == "bcf":
        infile = prefix + ".bcf"
        subprocess.run([sys.executable, VCF_TO_BCF, vcf, infile], check=True)
    cmd = PLINK2 + ["--" + kind, infile] + flags + ["--threads", "2", "--memory", "640"]
    if fmt == "GT:DS":
        cmd[len(PLINK2) + 2:len(PLINK2) + 2] = ["dosage=DS"]
    cmd += ["--export", "vcf", "--out", prefix + "_out"]
    proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
    desc = "%s alt_ct=%d gt=%s pos=%d sep=%s fmt=%s %s" % (kind, alt_ct, gt, pos, sep, fmt, " ".join(flags))
    if expected is None:
        ok = proc.returncode != 0 and "invalid GT field" in proc.stderr
        if "error" in flags and gt[0] == ".":
            # either complaint is fine
            ok = ok or (proc.returncode != 0 and "GT half-call" in proc.stderr)
        got = "rc=%d %s" % (proc.returncode, proc.stderr.strip())
    else:
        got = proc.stderr
        if proc.returncode == 0:
            with open(prefix + "_out.vcf") as f:
                got = f.read().rstrip("\n").split("\n")[-1].split("\t")[9 + pos].split(":")[0]
        a1, _, a2 = got.replace("|", "/").partition("/")
        if a1 == a2:
            # '|' vs. '/' isn't meaningful here
            got = a1 + "/" + a2
        ok = (got == expected)
    for suffix in (".vcf", ".bcf", "_out.vcf", "_out.log"):
        if os.path.exists(prefix + suffix):
            os.remove(prefix + suffix)
    return None if ok else "%s: expected %s, got %s" % (desc, expected or "invalid-GT error", got)


def main():
    jobs = []

    def add(*args):
        jobs.append((len(jobs),) + args)

    POSITIONS = (0, 40, SAMPLE_CT - 1)
    for sep in "/|":
        for alt_ct in (1, 2, 3, 9, 10, 61, 62, 63, 70):
            top = alt_ct
            bad = alt_ct + 1
            fmts = ["GT", "GT:GQ"] + (["GT:DS"] if alt_ct == 1 else [])
            for fmt in fmts:
                flags = ["--vcf-min-gq", "20"] if fmt == "GT:GQ" else []
                for i, tmpl in enumerate(("0{s}{a}", "{a}{s}0", "1{s}{a}", "{a}{s}{a}", "{a}")):
                    pos = POSITIONS[(i + alt_ct) % 3]
                    gt = tmpl.format(s=sep, a=bad)
                    add("vcf", alt_ct, gt, pos, sep, fmt, flags, None)
                    # int16 GT is only accepted when it's necessary
                    add("bcf", alt_ct, gt, pos, sep, fmt, flags, None)
                # largest valid index
                for kind in ("vcf", "bcf"):
                    for gt in ("%d%s%d" % (top, sep, top), "0%s%d" % (sep, top)):
                        expected = gt if "0" == gt[0] else gt.replace("|", "/")
                        add(kind, alt_ct, gt, 40, sep, fmt, flags, expected)
                # Out-of-range half-calls: always invalid.
                for mode in ("missing", "haploid", "reference", "error"):
                    hflags = flags + ["--vcf-half-call", mode]
                    add("vcf", alt_ct, ".%s%d" % (sep, bad), 40, sep, fmt, hflags, None)
                    add("bcf", alt_ct, ".%s%d" % (sep, bad), 40, sep, fmt, hflags, None)
                add("vcf", alt_ct, ".%s." % sep, 40, sep, fmt, flags, "./.")
                add("vcf", alt_ct, ".", 40, sep, fmt, flags, "./.")
        # Text following the parsed part of the GT.
        for alt_ct in (1, 2, 11):
            for fmt in ("GT", "GT:GQ") + (("GT:DS",) if alt_ct == 1 else ()):
                for gt in ("0{s}1x", "1x", "10x", ".x", ".{s}.x", "0{s}.x", "0{s}12", "12{s}0", "12{s}12", ".{s}1x", "0{s}1 "):
                    gt = gt.format(s=sep)
                    add("vcf", alt_ct, gt, POSITIONS[len(jobs) % 3], sep, fmt, ["--vcf-half-call", "missing"], None)
    # Invalid index in a polyploid-width BCF record.
    for sep in "/|":
        for alt_ct in (1, 2):
            add("bcf", alt_ct, "0%s0%s%d" % (sep, sep, alt_ct + 1), 40, sep, "GT", ["--polyploid-mode", "missing"], None)
            for kind in ("vcf", "bcf"):
                add(kind, alt_ct, "0%s0%s1" % (sep, sep), 40, sep, "GT", ["--polyploid-mode", "missing"], "./.")

    # Polyploid GT starting with a missing allele isn't a half-call.
    for fmt in ("GT", "GT:DS"):
        for kind in ("vcf", "bcf"):
            add(kind, 1, "./0/1", 40, "/", fmt, ["--polyploid-mode", "missing", "--vcf-half-call", "haploid"], "./.")

    with ThreadPoolExecutor(4) as pool:
        failures = [x for x in pool.map(run, jobs) if x]
    for x in failures[:20]:
        print(x)
    print("%d of %d checks passed." % (len(jobs) - len(failures), len(jobs)))
    sys.exit(bool(failures))


main()

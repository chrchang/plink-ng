"""Checks for PLINK 1.9 --r/--r2, --blocks, and --indep... fixes.

Usage: python3 check_ld.py {plink 1.9 executable}
"""

import gzip
import math
import os
import shutil
import struct
import subprocess
import sys

plink = shutil.which(sys.argv[1])
if plink is None:
    sys.exit("plink executable not found: " + sys.argv[1])
plink = os.path.abspath(plink)
failed = 0


def check(name, ok):
    global failed
    print(("ok: " if ok else "FAILED: ") + name)
    if not ok:
        failed = 1


def write(fname, text):
    with open(fname, "w") as f:
        f.write(text)


def read(fname):
    with open(fname) as f:
        return f.read()


def fixture(genos, chroms="1", pos=None, cms=None, ids=None, sex=None, pheno=None):
    """genos: one string per variant, with a character in "012." per sample."""
    n = len(genos[0])
    ct = len(genos)
    sex = sex or [2] * n
    pheno = pheno or [1] * n
    pos = pos or list(range(1, ct + 1))
    cms = cms or [0] * ct
    ids = ids or ["s%d" % i for i in range(ct)]
    if isinstance(chroms, str):
        chroms = [chroms] * ct
    write("x.fam", "".join("F i%d 0 0 %d %d\n" % (i, sex[i], pheno[i]) for i in range(n)))
    write("x.bim", "".join("%s %s %s %d A G\n" % row for row in zip(chroms, ids, cms, pos)))
    buf = bytearray(b"\x6c\x1b\x01")
    for g in genos:
        for j in range(0, n, 4):
            buf.append(sum("0.12".index(c) << (2 * k) for k, c in enumerate(g[j : j + 4])))
    with open("x.bed", "wb") as f:
        f.write(buf)


def run(args, out="z"):
    """Returns (exit code, whitespace-normalized console output)."""
    cmd = [plink, "--bfile", "x", "--memory", "64", "--threads", "2"]
    cmd += ["--keep-allele-order", "--out", out] + args.split()
    p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    return p.returncode, " ".join(p.stdout.decode().split())


def run_ok(args, out="z"):
    rc, output = run(args, out)
    if rc:
        sys.exit("unexpected failure: %s\n%s" % (args, output))


def rejected(name, args, msg):
    rc, output = run(args)
    check(name, 0 < rc < 128 and msg in output)


def table(args):
    run_ok(args)
    return [line.split() for line in read("z.ld").splitlines()[1:]]


def prune_in(args):
    run_ok(args)
    return read("z.prune.in").split()


def blocks(args=""):
    run_ok("--blocks " + args)
    return read("z.blocks").split()


shutil.rmtree("tmp_case", ignore_errors=True)
os.mkdir("tmp_case")
os.chdir("tmp_case")
g = "02" * 100

# --- --r/--r2 output handling
fixture([g, g])
for i, args in enumerate(["--r", "--r2 dprime", "--r2 square"]):
    os.mkdir("bad%d.ld" % i)
    rc, _ = run(args, "bad%d" % i)
    check(args + ": unwritable output file is an error", 0 < rc < 128)

for args in ["--r2", "--r2 dprime", "--r2 inter-chr"]:
    run_ok(args, "one")
    before = read("one.ld").splitlines()
    run_ok(args + " --snp s1", "one")
    check(args + ": single-variant run writes just the header", len(before) == 2 and read("one.ld").splitlines() == before[:1])
run_ok("--r2 gz --snp s1", "one")
with gzip.open("one.ld.gz", "rt") as f:
    check("--r2 gz: single-variant run writes just the header", f.read().splitlines() == before[:1])

# --- phased chrX LD, with samples removed.  Founders are interleaved with
# nonfounder-like removed samples of both sexes, over a 64-bit word boundary.
base = ["00222", "02022"]
fixture(base, "X", sex=[1, 2, 2, 2, 2])
check("chrX haplotype counts 1,2,2,4 give zero LD", table("--r2 dprime-signed --ld-window-r2 0")[0][-2:] == ["0", "0"])
a = "00102210202" * 13
b = "01202110200" * 13
sexes = [1 + (i * i % 3 == 1) for i in range(len(a))]
# hemizygous males can't be heterozygous
a = "".join("0" if s == 1 and c == "1" else c for c, s in zip(a, sexes))
b = "".join("2" if s == 1 and c == "1" else c for c, s in zip(b, sexes))
modes = ["--r2 dprime-signed", "--r2 dprime", "--r d", "--r inter-chr dprime-signed", "--r"]
fixture([a, b, b[::-1]], ["X", "X", "1"], sex=sexes)
expected = [table(m + " --ld-window-r2 0") for m in modes]
a2 = b2 = c2 = ""
sexes2 = []
removed = []
for i in range(len(a)):
    for j in range(i % 3):
        removed.append("F i%d\n" % len(a2))
        a2 += "2"
        b2 += "0"
        c2 += "2"
        sexes2.append(1 + (i + j) % 2)
    a2 += a[i]
    b2 += b[i]
    c2 += b[::-1][i]
    sexes2.append(sexes[i])
fixture([a2, b2, c2], ["X", "X", "1"], sex=sexes2)
write("remove", "".join(removed))
observed = [table(m + " --ld-window-r2 0 --remove remove") for m in modes]
for m, e, o in zip(modes, expected, observed):
    check(m + ": chrX result unaffected by removed samples", len(e) > 0 and e == o)

# --- --ld-window-cm
fixture([g] * 5, cms=[0, 0, 0, 1, 1])
for mod in ["", " dprime"]:
    for cm in ["0", "0.001"]:
        rows = table("--r2%s --ld-snp s1 --ld-window-cm %s" % (mod, cm))
        check("--r2%s --ld-snp --ld-window-cm %s includes ties" % (mod, cm), [r[5] for r in rows] == ["s0", "s1", "s2"])
        rows = table("--r2%s --ld-window-cm %s" % (mod, cm))
        check("--r2%s --ld-window-cm %s includes ties" % (mod, cm), [(r[2], r[5]) for r in rows] == [("s0", "s1"), ("s0", "s2"), ("s1", "s2"), ("s3", "s4")])
for mod in ["inter-chr", "square", "bin"]:
    rejected("--r2 %s + --ld-window-cm rejected" % mod, "--r2 %s --ld-window-cm 0.1" % mod, "--ld-window-cm flag cannot be used")
rejected("--ld-window-cm without --r/--r2 rejected", "--freq --ld-window-cm 0.1", "--ld-window-cm flag must be used with")

# --- bin4 precision
n = 50000
fixture(["0" * (n - 1) + "1", "0" * (n - 2) + "10", "0" * n])
for flag, expected_r in [("--r", -1.0 / (n - 1)), ("--r2", 1.0 / (n - 1) ** 2)]:
    for mod, code in [("bin", "d"), ("bin4", "f")]:
        run_ok(flag + " " + mod)
        with open("z.ld.bin", "rb") as f:
            vals = struct.unpack("9" + code, f.read())
        check("%s %s: rare variants" % (flag, mod), math.isclose(vals[1], expected_r, rel_tol=1e-6) and math.isnan(vals[2]))

# --- --blocks confidence-interval thresholds
fixture([g, g])
for recomb in ["0.02", "0.5", "0.71", "0.8", "0.9", "0.98"]:
    check("--blocks-recomb-highci %s: perfect-LD block found" % recomb, blocks("--blocks-recomb-highci " + recomb) == ["*", "s0", "s1"])
fixture(["0" * 199 + "1"] * 2)
rc, output = run("--blocks --blocks-min-maf 0.1", "skip")
check("--blocks skip message has actual MAF threshold", rc == 0 and "MAF >= 0.1." in output)

# --- --indep... window size
fixture([g, g], pos=[1, 1001])
for flag, thresh in [("--indep-pairwise", ".5"), ("--indep-pairphase", ".5"), ("--indep", "2")]:
    for window in ["1kb", "1 kb", "1KB", "2"]:
        check("%s %s accepted" % (flag, window), prune_in("%s %s 1 %s" % (flag, window, thresh)) == ["s0"])
    for window in ["2garbage", "2.5kb", "2kbx", "1", "0kb", "1x kb"]:
        rejected("%s %s rejected" % (flag, window), "%s %s 1 %s" % (flag, window, thresh), "window size '%s'" % window.split()[0])
fixture([g, g], pos=[1, 1002])
check("kb window excludes 1001 bp", prune_in("--indep-pairwise 1kb 1 .5") == ["s0", "s1"])
fixture([g, g], pos=[1, 2147000000])
for flag, thresh in [("--indep-pairwise", ".5"), ("--indep-pairphase", ".5"), ("--indep", "2")]:
    for window in ["2147483kb", "2147484kb", "4294968kb"]:
        check("%s %s: no overflow" % (flag, window), prune_in("%s %s 1 %s" % (flag, window, thresh)) == ["s0"])

# --- --indep... constant sites
for flag, thresh in [("--indep-pairwise", ".5"), ("--indep-pairphase", ".5"), ("--indep", "2")]:
    # constant sites are treated as MAF=0 sites in LD with everything else in
    # the window
    # chr1: isolated; chr2: with non-constant; chr3: alone; chr4: all constant;
    # chr5: s8-s9 and s9-s10 (non-constant) share windows, s8-s10 do not
    fixture(
        ["0000", "0202", "2222", "0202", "0000", "0000", "0000", "2222", "0000", "0000", "0202"],
        ["1", "1", "1", "2", "2", "3", "4", "4", "5", "5", "5"],
        pos=[1, 3000, 6000, 1, 100, 1, 1, 100, 1, 1900, 3800],
    )
    check(flag + " constant sites", prune_in("%s 2 kb 1 %s" % (flag, thresh)) == ["s0", "s1", "s2", "s3", "s5", "s6", "s8", "s10"])

# --- --indep singular correlation matrix
# a+b is the only variant which depends on the others
genos = [[], [], [], [], [], []]
for a in range(2):
    for b in range(2):
        for c in range(3):
            for d in range(2):
                for e in range(2):
                    for row, val in zip(genos, [c, d, a, b, a + b, e]):
                        row.append(str(val) * 2)
fixture(["".join(row) for row in genos])
expected = ["s0", "s1", "s2", "s3", "s5"]
check("--indep singular matrix", prune_in("--indep 50 5 2") == expected)
# a and b are in the first window, a+b is not
check("--indep singular matrix, later window", prune_in("--indep 4 2 2") == expected)

# --- --indep indefinite correlation matrix
# This is possible with missing genotypes: r(y,b) = 0.5 and r(b,c) = -1, while
# all other pairs, including (y,c), are uncorrelated.
var = dict((name, []) for name in ["x", "x_neg", "y", "b", "c", "d", "e"])
for i in range(64):
    x, y, b, d, e, h = [(i >> k) & 1 for k in range(6)]
    for name, val in [("x", 2 * x), ("x_neg", 2 - 2 * x), ("y", 2 * b if h else 2 * y), ("b", 2 * b), ("c", "." if h else 2 - 2 * b), ("d", 2 * d), ("e", 2 * e)]:
        var[name].append(str(val))
names = ["x", "y", "b", "c", "d", "e"]
fixture(["".join(var[name]) for name in names], ids=names)
# (x, y, b, c) is nonsingular, but (b, c) in the next window is singular.
check("--indep singular overlap", prune_in("--indep 4 2 2") == ["x", "y", "b", "d", "e"])
# c is redundant given b, even though the only linear dependency in the full
# matrix is between x and x_neg.
names = ["b", "c", "x", "y", "x_neg"]
fixture(["".join(var[name]) for name in names], ids=names)
check("--indep indefinite matrix", prune_in("--indep 5 5 2") == ["b", "x", "y"])

os.chdir("..")
shutil.rmtree("tmp_case")
sys.exit(failed)

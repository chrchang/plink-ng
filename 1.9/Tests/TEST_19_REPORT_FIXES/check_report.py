"""Checks for PLINK 1.9 --clump and --meta-analysis fixes.

Usage: python3 check_report.py {plink 1.9 executable}
"""

import itertools
import math
import os
import resource
import shutil
import signal
import subprocess
import sys

plink = shutil.which(sys.argv[1])
if plink is None:
    sys.exit("plink executable not found: " + sys.argv[1])
plink = os.path.abspath(plink)
failed = 0


def check(name, ok, detail=""):
    global failed
    print(("ok: " if ok else "FAILED: ") + name, "" if ok else detail)
    if not ok:
        failed = 1


def write(fname, text):
    with open(fname, "w") as f:
        f.write(text)


def run(flags, expect_fail=False, preexec=None):
    """Returns console output, plus return code when expect_fail is set."""
    for fname in os.listdir("."):
        if fname.startswith("tmp_out."):
            os.remove(fname)
    p = subprocess.run(
        [plink, "--memory", "64", "--out", "tmp_out"] + flags.split(),
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        preexec_fn=preexec,
    )
    text = p.stdout.decode()
    if "runtime error:" in text or "AddressSanitizer" in text:
        check("no sanitizer diagnostics for " + flags, False, text)
    if expect_fail:
        return p.returncode, text
    if p.returncode:
        sys.exit("plink %s failed:\n%s" % (flags, text))
    return text


def table(suffix):
    with open("tmp_out." + suffix) as f:
        lines = [line.split() for line in f.read().splitlines() if line.strip()]
    return [dict(zip(lines[0], row)) for row in lines[1:]]


def clump(flags="", suffix="clumped"):
    run("--bfile tmp_g --clump tmp_r " + flags)
    return table(suffix)


def meta(flags="+ qt"):
    run("--meta-analysis tmp_a tmp_b " + flags)
    return table("meta")


# --- --clump ---

# x and y have identical genotypes; z is independent of them.
write("tmp_g.fam", "".join("f %d 0 0 1 1\n" % i for i in range(1, 5)))
write("tmp_g.bim", "1 x 0 100 A C\n1 y 0 200 A C\n1 z 0 300 A C\n")
with open("tmp_g.bed", "wb") as bed:
    bed.write(bytes([108, 27, 1, 240, 240, 204]))

write("tmp_r", "SNP P\nx 1e-6\ny .003\nz .002\n")
rows = clump()
check("--clump control", len(rows) == 1 and rows[0]["SP2"] == "y(1)" and rows[0]["TOTAL"] == "1", rows)

# radius is exclusive, and need not be a whole number of base pairs
for kb, total in ((".1", "0"), (".1005", "1"), (".101", "1"), ("inf", "1")):
    rows = clump("--clump-kb " + kb)
    check("--clump-kb %s vs. variant 100 bp away" % kb, rows[0]["TOTAL"] == total, rows)

for flags in ("--clump-kb nan", "--clump-p1 nan", "--clump-p2 nan", "--clump-r2 nan", "--clump-range tmp_r --clump-range-border nan"):
    rc, out = run("--bfile tmp_g --clump tmp_r " + flags, expect_fail=True)
    check(flags.split(" tmp_r ")[-1] + " rejected", rc > 0 and "Invalid" in out, out)

# missing and malformed p-values are skipped
for bad in ("nan", "NA", ".003junk"):
    write("tmp_r", "SNP P\nx 1e-6\ny %s\n" % bad)
    rows = clump()
    check("--clump skips P=" + bad, rows[0]["TOTAL"] == "0" and rows[0]["NSIG"] == "0", rows)
# this crashed
write("tmp_r", "SNP P\nx 1e-6\nx nan\n")
rows = clump()
check("--clump NaN P after index P", len(rows) == 1 and float(rows[0]["P"]) == 1e-6 and rows[0]["TOTAL"] == "0", rows)

# repeated IDs: smallest eligible p-value is used, regardless of row order
write("tmp_s", "SNP P\ny .001\n")
for order in ("x 1e-6\nx .03\n", "x .03\nx 1e-6\n"):
    write("tmp_r", "SNP P\n" + order)
    rows = clump("tmp_s --clump-index-first")
    check("--clump-index-first repeated ID " + repr(order), float(rows[0]["P"]) == 1e-6 and rows[0]["TOTAL"] == "2", rows)
# second file's smaller p-value for the index variant must not be used
write("tmp_r", "SNP P\nx 1e-5\n")
write("tmp_s", "SNP P\nx 1e-7\n")
rows = clump("tmp_s --clump-index-first")
check("--clump-index-first ignores second file's P", float(rows[0]["P"]) == 1e-5 and rows[0]["F"] == "1", rows)

# --clump-best with two files: proxies must come from the second
write("tmp_s", "SNP P\ny .001\n")
for order in ("x .003\nx 1e-6\n", "x 1e-6\nx .003\n"):
    write("tmp_r", "SNP P\n" + order)
    rows = clump("tmp_s --clump-index-first --clump-best", "clumped.best")
    check("--clump-best proxy file " + repr(order), rows[0]["PSNP"] == "y" and float(rows[0]["P"]) == 0.001 and rows[0]["F"] == "2", rows)
write("tmp_s", "SNP P\nx .002\ny .001\n")
rows = clump("tmp_s --clump-index-first --clump-best", "clumped.best")
check("--clump-best same variant in second file", rows[0]["PSNP"] == "x" and rows[0]["RSQ"] == "*" and float(rows[0]["P"]) == 0.002, rows)
# with one file, the result shouldn't depend on row order
for others, psnp in ((("x .002", "x .003"), "x"), (("y .002", "y .003"), "y")):
    for rows in itertools.permutations(("x 1e-6",) + others):
        write("tmp_r", "SNP P\n" + "\n".join(rows) + "\n")
        best = clump("--clump-best", "clumped.best")[0]
        check("one-file --clump-best " + repr(rows), best["PSNP"] == psnp and float(best["P"]) == 0.002, best)

for rows in itertools.permutations(("x 1e-6 lead", "y .002 n2", "y .002 n1")):
    write("tmp_r", "SNP P NOTE\n" + "\n".join(rows) + "\n")
    run("--bfile tmp_g --clump tmp_r --clump-best --clump-annotate NOTE")
    with open("tmp_out.clumped.best") as f:
        best = f.read().split()
    check("--clump-best annotation " + repr(rows), best[-1] == "n1", best)

for rows in itertools.permutations(("x 1e-6 n1", "x 1e-6 n2")):
    write("tmp_r", "SNP P NOTE\n" + "\n".join(rows) + "\n")
    run("--bfile tmp_g --clump tmp_r --clump-best --clump-annotate NOTE")
    with open("tmp_out.clumped.best") as f:
        best = f.read().split()
    check("--clump-best tied index entries " + repr(rows), best[-1] == "n2", best)

# --clump-verbose must describe the row that passed --clump-p2
for order in ("y .003 yes\ny .03 no\n", "y .03 no\ny .003 yes\n"):
    write("tmp_r", "SNP P NOTE\nx 1e-6 lead\n" + order)
    run("--bfile tmp_g --clump tmp_r --clump-verbose --clump-annotate NOTE")
    with open("tmp_out.clumped") as f:
        proxies = [line.split() for line in f if line.strip().startswith("y ")]
    check("--clump-verbose repeated ID " + repr(order), len(proxies) == 1 and proxies[0][-1] == "yes" and float(proxies[0][-2]) == 0.003, proxies)

# missing index variants are reported even when none are present
write("tmp_r", "SNP P\nu1 1e-6\nu2 1e-7\nu1 1e-8\ny .5\n")
out = run("--bfile tmp_g --clump tmp_r")
check("--clump reports missing IDs without any clumps", "No significant --clump results" in out and "'u1' is missing" in out and "'u2' is missing" in out and out.count("is missing from") == 2, out)

# --- --meta-analysis ---

header = "CHR SNP BP A1 A2 BETA SE P NMISS\n"
write("tmp_a", header + "1 x 100 A C 1 1 .31731051 100\n")
write("tmp_b", header + "1 x 100 C A -1 1 .31731051 100\n1 x 100 A C 9 1 .01 100\n")
row = meta("+ qt study weighted-z")[0]
check("--meta-analysis control", row["N"] == "2" and all(float(row[k]) == 1 for k in ("BETA", "BETA(R)", "F0", "F1")) and all(abs(float(row[k]) - math.erfc(1)) < 0.0001 for k in ("P", "P(R)", "P(WZ)")), row)

# rows with trailing junk in a numeric column are rejected by both passes
good = {"BP": "100", "BETA": "1", "SE": "1", "P": ".3", "NMISS": "100"}
problems = {"BP": "BAD_BP", "BETA": "BAD_ES", "SE": "BAD_SE", "P": "BAD_P", "NMISS": "BAD_ESS"}
for col in good:
    vals = dict(good)
    vals[col] += "kb"
    write("tmp_b", header + "1 x %(BP)s A C %(BETA)s %(SE)s %(P)s %(NMISS)s\n" % vals)
    rows = meta("+ qt weighted-z report-all")
    with open("tmp_out.prob") as f:
        prob = f.read().split()
    check("--meta-analysis rejects %s=%s" % (col, vals[col]), len(rows) == 1 and rows[0]["N"] == "1" and prob == ["tmp_b", "x", problems[col]], (rows, prob))
for bp in ("1e2", "+100"):
    write("tmp_b", header + "1 x %s A C 1 1 .3 100\n" % bp)
    rows = meta("+ qt")
    check("--meta-analysis BP=" + bp, len(rows) == 1 and rows[0]["N"] == "2", rows)


def meta_expected(betas, ses):
    """Direct DerSimonian-Laird calculation with exact rationals."""
    from fractions import Fraction

    # float() since plink's inputs are rounded to doubles
    bs = [Fraction(float(b)) for b in betas]
    vs = [Fraction(float(s)) ** 2 for s in ses]

    def pooled(tau2):
        ws = [1 / (v + tau2) for v in vs]
        mean = sum(w * b for w, b in zip(ws, bs)) / sum(ws)
        # |z|/sqrt(2), without leaving rational arithmetic until the end
        z2 = mean * mean * sum(ws)
        return float(mean), math.erfc(math.sqrt(z2 / 2)) if z2 < 5000 else 0.0

    ws = [1 / v for v in vs]
    mean = sum(w * b for w, b in zip(ws, bs)) / sum(ws)
    q = sum(w * (b - mean) ** 2 for w, b in zip(ws, bs))
    df = len(bs) - 1
    tau2 = max(Fraction(0), (q - df) / (sum(ws) - sum(w * w for w in ws) / sum(ws)))
    i2 = float(max(Fraction(0), 100 * (1 - df / q))) if q else 0.0
    # Q column is actually the heterogeneity p-value
    if q > 1000:
        pq = 0.0
    elif df == 1:
        pq = math.erfc(math.sqrt(q / 2))
    else:
        assert df == 2
        pq = math.exp(-q / 2)
    return pooled(0) + pooled(tau2) + (pq, i2)


cases = (
    (("0.5", "0.25"), ("0.5", "0.25")),
    (("0.5", "-0.75"), ("0.125", "0.25")),
    (("0", "2"), ("1e-9", "1")),
    (("2", "0"), ("1", "1e-9")),
    (("0", "2"), ("1e-20", "1")),
    (("1", "1"), ("1e-200", "1e-200")),
    (("1", "2"), ("1e-200", "1e-200")),
    (("1", "2"), ("1e200", "1e200")),
    # rounding error in pooled effect larger than the SEs
    (("0.1", "0.1"), ("1e-18", "6e-18")),
    (("0.1", "0.1", "0.1"), ("7e-18", "1e-18", "6e-18")),
    # effects cancel
    (("0.1", "-0.1", "0"), ("3.469446951953614e-18",) * 3),
    (("0", "-0.1", "0.1"), ("3.469446951953614e-18",) * 3),
    (("0.390625", "-1"), ("4.336808689942018e-18", "6.938893903907228e-18")),
    (("-1", "0.390625"), ("6.938893903907228e-18", "4.336808689942018e-18")),
    # tau^2 underflows
    (("0", "2e-200"), ("1e-200", "1e-200")),
    (("1e-200", "-3e-200", "5e-200"), ("1e-200", "2e-200", "1.5e-200")),
    # squared weight ratio underflows
    (("0", "2"), ("1e-200", "1")),
    (("2", "0"), ("1", "1e-200")),
    (("0", "2", "3"), ("1e-200", "1", "0.5")),
    (("0", "2", "3"), ("1e-200", "1e-100", "0.5")),
    (("0.5", "-0.25", "1.5"), ("0.25", "0.125", "0.5")),
    (("0.5", "0.25", "0.75"), ("0.5", "0.5", "0.5")),
    (("1", "2", "4"), ("0.1", "0.1", "1e-9")),
)
for betas, ses in cases:
    fnames = ("tmp_a", "tmp_b", "tmp_c")[: len(betas)]
    for fname, beta, se in zip(fnames, betas, ses):
        write(fname, "SNP BETA SE\nx %s %s\n" % (beta, se))
    run("--meta-analysis " + " ".join(fnames) + " + qt no-map")
    row = table("meta")[0]
    expected = meta_expected(betas, ses)
    got = [float(row[k]) if row[k] != "NA" else math.nan for k in ("BETA", "P", "BETA(R)", "P(R)", "Q", "I")]
    # the report has 4 decimal places/significant digits, and 2 for I
    ok = all(abs(g - e) <= tol for g, e, tol in zip(got, expected, (6e-5, 6e-5, 6e-5, 6e-5, 6e-5, 6e-3)))
    check("--meta-analysis BETA=%s SE=%s" % (betas, ses), ok, (row, expected))

# Effects which cancel exactly must have P=1, whatever the weights are: study 1
# has effect j^2 * m and SE j, study 2 has effect -k^2 * m and SE k, times a
# power of 2 which makes the SEs much smaller than the effects' rounding error.
cancel_ct = 0
with open("tmp_a", "w") as fa, open("tmp_b", "w") as fb:
    fa.write("SNP BETA SE\n")
    fb.write("SNP BETA SE\n")
    for j in range(1, 20):
        for k in range(1, 20):
            for m in (1, 3, 7):
                for (f, beta, se) in ((fa, j * j * m, j), (fb, -k * k * m, k)):
                    f.write("v%d %r %r\n" % (cancel_ct, beta / 1024.0, se * 2.0**-65))
                cancel_ct += 1
rows = meta("+ qt no-map")
bad = [row for row in rows if float(row["P"]) != 1 or float(row["BETA"]) != 0]
check("--meta-analysis canceling effects", len(rows) == cancel_ct and not bad, bad[:3])

# Nonzero sums must not be mistaken for rounding error, in any file order.
near_cancel_cases = (
    ((1.0, -1 + 2.0**-50), (2.0**-54,) * 2),
    ((1.0, 22.25 * 2.0**-52, -1.0), (2.0**-51,) * 3),
    ((1.0, 1e-17, -1.0), (1e-17,) * 3),
    ((1.0, 1e-40, -1.0), (1e-40,) * 3),
    # weights 1 and 1/9
    ((1 + 2.0**-52, -9.0), (1e-17, 3e-17)),
)
for betas, ses in near_cancel_cases:
    expected = meta_expected(betas, ses)
    bad = []
    for order in itertools.permutations(range(len(betas))):
        fnames = ("tmp_a", "tmp_b", "tmp_c")[: len(betas)]
        for fname, idx in zip(fnames, order):
            write(fname, "SNP BETA SE\nx %r %r\n" % (betas[idx], ses[idx]))
        run("--meta-analysis " + " ".join(fnames) + " + qt no-map")
        row = table("meta")[0]
        if abs(float(row["P"]) - expected[1]) > 6e-4 * expected[1]:
            bad.append((order, row))
    check("--meta-analysis nearly canceling BETA=%s SE=%s" % (betas, ses), not bad, (bad[:2], expected))

# --- write failures ---


def limit_file_size():
    signal.signal(signal.SIGXFSZ, signal.SIG_IGN)
    resource.setrlimit(resource.RLIMIT_FSIZE, (2048, 2048))


# Each oversized report must exceed the limit only when its buffer is flushed
# at close time.
write("tmp_r", "SNP P NOTE\nx 1e-6 lead\ny .003 " + "v" * 2500 + "\n")
rc, out = run("--bfile tmp_g --clump tmp_r --clump-best --clump-annotate NOTE", expect_fail=True, preexec=limit_file_size)
check(".clumped.best write failure", rc > 0 and "written to" not in out, out)
write("tmp_ranges", "".join("1 1 1000 %s%d\n" % ("r" * 60, i) for i in range(40)))
write("tmp_r", "SNP P\nx 1e-6\ny .003\n")
rc, out = run("--bfile tmp_g --clump tmp_r --clump-range tmp_ranges", expect_fail=True, preexec=limit_file_size)
check(".clumped.ranges write failure", rc > 0 and "written to" not in out, out)
for fname in ("tmp_a", "tmp_b"):
    write(fname, "SNP BETA SE\n" + "".join("a%d 1 1\n" % i for i in range(32)))
rc, out = run("--meta-analysis tmp_a tmp_b + qt no-map", expect_fail=True, preexec=limit_file_size)
check(".meta write failure", rc > 0 and "written to" not in out, out)

sys.exit(failed)

"""Checks for PLINK 1.9 --linear, --logistic, --lasso, --test-missing, --adjust,
--qfam, --tdt poo, and --fast-epistasis fixes.

Usage: python3 check_assoc.py {plink 1.9 executable}
"""

import math
import os
import random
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


def table(fname):
    with open(fname) as f:
        return [line.split() for line in f.read().splitlines()]


def near(x, y, tol=0.001):
    # reports have 4 significant digits
    return abs(float(x) - y) <= tol * abs(y)


def run(flags, out="tmp_out", threads=2, expect_fail=False, preexec=None):
    for fname in os.listdir("."):
        if fname.startswith(out + "."):
            os.remove(fname)
    p = subprocess.run(
        [plink, "--bfile", "tmp_a", "--keep-allele-order", "--seed", "42", "--threads", str(threads), "--out", out] + flags.split(),
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        preexec_fn=preexec,
    )
    if expect_fail:
        return p.returncode, p.stdout.decode()
    if p.returncode:
        sys.exit("plink %s failed:\n%s" % (flags, p.stdout.decode()))
    return out


def fixture(rows, y, trios=0):
    """rows: one list per variant, with A1 dosages (3 = missing).  The first
    3 * trios samples are father/mother/child trios; the rest are unrelated."""
    fam = []
    for i, v in enumerate(y):
        if i < 3 * trios:
            ids = "%d %s" % (i // 3, ("D 0 0 1", "M 0 0 2", "K D M 1")[i % 3])
        else:
            ids = "U%d i%d 0 0 %d" % (i, i, 1 + i % 2)
        fam.append("%s %s\n" % (ids, v))
    write("tmp_a.fam", "".join(fam))
    write("tmp_a.bim", "".join("1 s%d 0 %d A G\n" % (i, i + 1) for i in range(len(rows))))
    buf = bytearray(b"\x6c\x1b\x01")
    for row in rows:
        assert len(row) == len(y)
        for j in range(0, len(row), 4):
            buf.append(sum((3, 2, 0, 1)[g] << (2 * k) for k, g in enumerate(row[j : j + 4])))
    with open("tmp_a.bed", "wb") as f:
        f.write(buf)


# --- --linear intercept standard error ---

x = [0, 1, 2] * 12
y = [5 + 2 * g + (i // 3 % 3 - 1) * 6 for i, g in enumerate(x)]
fixture([x], y)
write("tmp_c.txt", "".join("U%d i%d %d\n" % (i, i, g) for i, g in enumerate(x)))
# SSE = 24 * 36, df = 34, Sxx = 24, mean(x) = 1
se = math.sqrt(864 / 34.0 * (1 / 36.0 + 1 / 24.0))
for opt in ("", "no-snp --covar tmp_c.txt"):
    rows = table(run("--linear intercept %s --ci .95" % opt) + ".assoc.linear")
    col = rows[0].index("SE")
    check("--linear intercept %s standard error and CI" % opt, near(rows[2][col], se) and near(rows[2][col + 1], 5 - 1.959964 * se), rows[2])

# --- --lasso optimality ---

# Highly correlated predictors.
a = [0, 1] * 2500
b = [1, 0] + a[2:]
for xs in ([a, b], [b, a]):
    fixture(xs, [v + 5 for v in b])
    effects = [float(r[-1]) for r in table(run("--lasso .5 .1 report-zeroes") + ".lasso")[1:]]
    check(
        "--lasso finds the unique solution (true predictor #%d)" % (1 + xs.index(b)),
        all(near(v, 1 - 0.1 * 5000 / 4999) if col is b else v == 0 for v, col in zip(effects, xs)),
        effects,
    )

# --- --test-missing ---

fixture([[3] * 6 + [0] * 14], [2] * 10 + [1] * 10)
fisher_p = 2 / 184.571428571  # 2 * C(10, 6) / C(20, 6)
for threads in (1, 2, 8):
    out = run("--test-missing mperm=99 --mperm-save", threads=threads)
    best = table(out + ".mperm.dump.best")[1:]
    emp1, emp2 = map(float, table(out + ".missing.mperm")[1][-2:])
    # The observed table is maximally extreme, so all EMP1 successes are ties,
    # which count half as much there.
    check(
        "--test-missing max(T), one variant, %d thread(s)" % threads,
        near(emp2, 2 * emp1 - 0.01) and all(float(r[1]) >= fisher_p * 0.999 for r in best),
        (emp1, emp2, best[:3]),
    )

# --- --adjust with p-values that underflow to zero ---

n = 1000
fixture([[3] * n + [0] * n, ([3] + [0] * 9) * (2 * n // 10), [3] * 10 + [0] * (2 * n - 10)], [2] * n + [1] * n)
rows = table(run("--test-missing --adjust") + ".missing.adjusted")
# s0's P is 0; s1 has equal missingness, P = 1
check("--adjust keeps P = 0 --test-missing results", [r[1] for r in rows[1:]] == ["s0", "s2", "s1"] and rows[1][2:] == ["0"] * 7, rows)
p2 = float(rows[2][2])
check("--adjust counts P = 0 results when correcting the others", near(rows[2][3], 3 * p2) and near(rows[2][4], 2 * p2), rows)

fixture([[0, 1, 2] * 1000, [0, 1] * 1500], [5 + 10 * (i % 3) + (i % 2) for i in range(3000)])
rows = table(run("--linear --adjust") + ".assoc.linear.adjusted")
check("--adjust prints P = 0 as 0", rows[1][1] == "s0" and rows[1][2] == "0" and "INF" not in sum(rows, []), rows)
rows = table(run("--linear --adjust log10") + ".assoc.linear.adjusted")
check("--adjust log10 prints P = 0 as INF", rows[1][2] == "INF", rows)

# Genomic control when P can't be converted back to an accurate chi-square
# statistic.
n = 2000
rng = random.Random(1)
y = [1 + (i % 2) for i in range(n)]
rows = []
for flip in (0.05, 0.1, 0.15):
    rows.append([(v - 1 if rng.random() > flip else 2 - v) for v in y])
fixture(rows, y)
rows = table(run("--logistic --adjust") + ".assoc.logistic")
stats = sorted(float(r[-2]) ** 2 for r in rows[1:])
with open("tmp_out.log") as f:
    lam = float([line for line in f if "Genomic inflation" in line][0].split("=")[1].rstrip(".\n"))
check("--logistic --adjust uses the original statistics for genomic control", near(lam, stats[1] / 0.456), (lam, stats))
out = run("--assoc fisher --adjust")
with open("tmp_out.log") as f:
    lam = float([line for line in f if "Genomic inflation" in line][0].split("=")[1].rstrip(".\n"))
ps = sorted(float(r[-2]) for r in table(out + ".assoc.fisher")[1:])
check("--assoc fisher --adjust lambda is right for tiny P", 1e-300 < ps[1] < 1e-200 and near(math.erfc(math.sqrt(lam * 0.456 / 2)), ps[1], 0.05), (lam, ps))

# Genomic control when multiple p-values underflow to zero.
n = 10000
y = [1 + (i % 2) for i in range(n)]
rng = random.Random(1)
weak, strong = ([(v - 1 if rng.random() > flip else 2 - v) * 2 for v in y] for flip in (0.25, 0.1))
for rows in ([weak, strong], [strong, weak]):
    fixture(rows, y)
    for cmd, suffix in (("logistic", ".assoc.logistic"), ("assoc", ".assoc")):
        for gc in ("", "gc"):
            out = run("--%s --adjust %s --lambda 100" % (cmd, gc))
            report = table(out + suffix)
            col = report[0].index("STAT" if cmd == "logistic" else "CHISQ")
            expected = {}
            for r in report[1:]:
                chisq = float(r[col]) ** 2 if cmd == "logistic" else float(r[col])
                expected[r[1]] = math.erfc(math.sqrt(chisq / 200))
            adjusted = table(out + suffix + ".adjusted")
            check(
                "--%s --adjust %s assigns GC p-values to the right variants" % (cmd, gc),
                all(r[2] == "0" and near(r[3], expected[r[1]], 0.05) for r in adjusted[1:]),
                (adjusted, expected),
            )
            if gc:
                check("--%s --adjust gc report is sorted" % cmd, float(adjusted[1][3]) < float(adjusted[2][3]), adjusted)

# --- --qfam ---

kids = [0, 1, 0, 1, 1, 1, 0, 1]
geno = [g for k in kids for g in (1, 0, k)]


def qfam(kid_phenos, flags, unrelated=0):
    fixture([geno + [0, 1] * (unrelated // 2)], [v for k in kid_phenos for v in (5, 6, k)] + [k % 7 for k in range(unrelated)], 8)
    out = run("--qfam " + flags)
    return table(out + ".qfam.within")[1], table(out + ".qfam.within.perm")


for trait in (4, 4.1):
    row, perm = qfam([trait] * 8, "mperm=99 emp-se")
    check("--qfam reports NA for a constant trait (%g)" % trait, row[-3:] == ["NA"] * 3 and perm[1][2:] == ["NA"] * 5, (row, perm))
row, perm = qfam(range(8), "mperm=1 emp-se")
check("--qfam emp-se with one permutation", len(perm[0]) == len(perm[1]) and perm[1][3] != "NA" and perm[1][4] == "NA", perm)
# Phenotype is a linear function of genotype.
for slope in (0.5, 0.7, -0.3):
    row, perm = qfam([1.3 + slope * k for k in kids], "mperm=99 emp-se")
    check("--qfam reports NA for an exact fit (slope %g)" % slope, row[-3:] == ["NA"] * 3 and perm[1][2:] == ["NA"] * 5, (row, perm))
# A child with a missing genotype isn't in the regression, so their phenotype
# shouldn't matter.
geno9 = geno + [1, 0, 3]
for kid_phenos in (range(8), [4.1] * 8, [1.3 + 0.7 * k for k in kids]):
    reports = []
    for excluded in (8, 67108864, 1e15):
        fixture([geno9], [v for k in list(kid_phenos) + [excluded] for v in (5, 6, k)], 9)
        out = run("--qfam mperm=99 emp-se")
        reports.append(table(out + ".qfam.within") + table(out + ".qfam.within.perm"))
    check("--qfam ignores phenotypes of samples with missing genotypes", reports[0] == reports[1] == reports[2], reports)
# Rounding error in running sums increases with sample size; it shouldn't affect
# whether a fit is recognized as exact.
n = 50000
big_geno = [1, 0, 0, 1, 0, 1] * (n // 2) + [1, 0, 3]


def big_qfam(flags, kid_pheno, excluded):
    y = []
    for i in range(n):
        y += [5, 6, kid_pheno(i, i % 2)]
    fixture([big_geno], y + [5, 6, excluded], n + 1)
    return table(run(flags) + ".qfam.within")[1]


for slope, excluded in ((0.7, 1.65), (0.7, 10), (0.7, 100), (7, 13)):
    row = big_qfam("--qfam mperm=5 emp-se", lambda i, g: "%.6g" % (slope * 13 / 7 + slope * g), excluded)
    check("--qfam reports NA for an exact fit with many samples (slope %g, excluded phenotype %g)" % (slope, excluded), row[-3:] == ["NA"] * 3, row)
# Not quite exact: residuals are +/- 1e-9.
for scale in (1, 10):
    for excluded in (1.65, 100):
        row = big_qfam("--qfam mperm=5", lambda i, g: "%.12g" % (scale * (1.3 + 0.7 * g + (i // 2 % 2 * 2 - 1) * 1e-9)), excluded)
        check(
            "--qfam reports an almost exact fit accurately (scale %d, excluded phenotype %g)" % (scale, excluded),
            row[-1] != "NA" and near(row[-3], 0.7 * scale) and near(row[-2], 0.35e9 * math.sqrt(n - 2)),
            row,
        )
# One genuine residual, with and without a large constant offset.
for offset in (10, 2000000000000):
    row = big_qfam("--qfam mperm=5", lambda i, g: offset + 10 * g + (i == 0), 13)
    check("--qfam isn't affected by a constant phenotype offset (%d)" % offset, row[-1] != "NA" and near(row[-3], 10) and near(row[-2], 250000), row)
    row = big_qfam("--qfam mperm=5", lambda i, g: offset + 10 * g, 13)
    check("--qfam reports NA for an exact fit with a constant phenotype offset (%d)" % offset, row[-3:] == ["NA"] * 3, row)
# More families/singletons than eligible samples: this used to write past the
# end of a buffer.  Unrelated founders aren't in the within-family regression,
# so the main report is unaffected.
row, perm = qfam(range(8), "mperm=99")
row2, perm = qfam(range(8), "mperm=99", 600)
check("--qfam with many unrelated founders", row == row2 and near(perm[1][-1], 99), (row, row2, perm))

# --- --tdt poo --output-min-p ---

fixture([[1, 0, 1] * 8 + [0, 1, 1] * 8], [1, 1, 2] * 16, 16)
row = table(run("--tdt poo --output-min-p .1") + ".tdt.poo")[1]
check("--tdt poo applies --output-min-p to parental tests", row[5] == row[8] == "0.1", row)

# --- --fast-epistasis ---

fixture([[i % 3 for i in range(180)], [(i // 3) % 3 for i in range(180)]], [1] * 90 + [2] * 90)
for mode in ("", "boost"):
    out = run("--fast-epistasis %s --epi1 1" % mode)
    summary = table(out + ".epi.cc.summary")[1:]
    check("--fast-epistasis %s best partner of a null pair" % mode, [r[-1] for r in summary] == ["s1", "s0"], summary)
# Screening statistic is slightly negative before rounding error is handled.
fixture([[i // 3 % 3 for i in range(18)], [i % 3 for i in range(18)]], [1] * 9 + [2] * 9)
summary = table(run("--fast-epistasis boost") + ".epi.cc.summary")
col = summary[0].index("BEST_CHISQ")
check("--fast-epistasis boost BEST_CHISQ is nonnegative", all(float(r[col]) >= 0 for r in summary[1:]), summary)
# s0 has no tests in the second piece, and s2 has none in the first
fixture([[i % 3 for i in range(162)], [(i // 3) % 3 for i in range(162)], [(i // 9) % 3 for i in range(162)], [(i // 27) % 3 for i in range(162)]], [1] * 81 + [2] * 81)
run("--fast-epistasis", out="tmp_whole")
for i in ("1", "2"):
    run("--fast-epistasis --parallel %s 2" % i, out="tmp_part" + i)
    shutil.copy("tmp_part%s.epi.cc.summary.%s" % (i, i), "tmp_part.epi.cc.summary." + i)
subprocess.check_call([plink, "--epistasis-summary-merge", "tmp_part.epi.cc.summary", "2", "--out", "tmp_merged"], stdout=subprocess.DEVNULL)
merged = table("tmp_merged.epi.cc.summary")[1:]
check(
    "--epistasis-summary-merge with all-zero statistics",
    all(r[1] != r[-1] and "NA" not in r for r in merged) and [r[:6] for r in merged] == [r[:6] for r in table("tmp_whole.epi.cc.summary")[1:]],
    merged,
)

# --- write failures at file close ---

# With a file size limit, output that fits in the stdio buffer isn't rejected
# until the file is closed.


def limit_fsize(nbyte):
    def f():
        signal.signal(signal.SIGXFSZ, signal.SIG_IGN)
        resource.setrlimit(resource.RLIMIT_FSIZE, (nbyte, nbyte))

    return f


def check_write_failure(flags, suffix, desc):
    """Runs once to get the output file sizes, then again with a limit that only
    the file with the given suffix exceeds."""
    out = run(flags)
    sizes = {f: os.path.getsize(f) for f in os.listdir(".") if f.startswith(out + ".")}
    size = sizes.pop(out + suffix)
    # the log is longer in the failure case, and the console output isn't
    # subject to the limit since it's a pipe
    limit = max(max(sizes.values()) + 200, size - 200)
    if limit >= size or size >= 4096:
        check(desc + " (test setup)", False, (size, sizes))
        return
    code, text = run(flags, expect_fail=True, preexec=limit_fsize(limit))
    check(desc, code != 0 and "write failure" in text.lower(), (code, text))


rng = random.Random(5)
rows = [[rng.randrange(3) for _ in range(40)] for _ in range(10)]
perm = "mperm=40 --mperm-save-all"
fixture(rows, [1 + (i % 2) for i in range(40)])
check_write_failure("--logistic " + perm, ".mperm.dump.all", "--logistic --mperm-save-all write failure is reported")
check_write_failure("--assoc " + perm, ".mperm.dump.all", "--assoc --mperm-save-all write failure is reported")
fixture([[3 if rng.random() < 0.3 else 0 for _ in range(40)] for _ in rows], [1 + (i % 2) for i in range(40)])
check_write_failure("--test-missing " + perm, ".mperm.dump.all", "--test-missing --mperm-save-all write failure is reported")
fixture(rows, [rng.gauss(0, 1) for _ in range(40)])
check_write_failure("--linear " + perm, ".mperm.dump.all", "--linear --mperm-save-all write failure is reported")
check_write_failure("--assoc " + perm, ".mperm.dump.all", "QT --assoc --mperm-save-all write failure is reported")
rows = [[rng.randrange(3) for _ in range(40)] for _ in range(30)]
fixture(rows, [1 + (i % 2) for i in range(40)])
check_write_failure("--fast-epistasis --epi1 1e-10", ".epi.cc.summary", "--fast-epistasis summary write failure is reported")
check_write_failure("--assoc --adjust", ".assoc.adjusted", "--adjust write failure is reported")

sys.exit(failed)

"""When cases and controls are (quasi-)completely separated by the predictors,
the logistic regression maximum-likelihood estimate doesn't exist, but the
log-likelihood still converges.  firth-fallback must use Firth regression, and
no-firth must report an error, instead of printing a huge standard error and a
p-value near 1.

Usage: python3 check_separation.py {plink2} [up to 2 extra plink2 args]
"""

import os
import subprocess
import sys

plink2 = sys.argv[1:]
failed = 0


def check(name, ok, detail=""):
    global failed
    print(("ok: " if ok else "FAILED: ") + name, "" if ok else detail)
    if not ok:
        failed = 1


def fixture(cells):
    """cells: {A1 count: (control count, case count)}"""
    geno = []
    pheno = []
    for g in sorted(cells):
        for status, ct in enumerate(cells[g]):
            geno += [g] * ct
            pheno += [status + 1] * ct
    write_fileset(geno, pheno, [(i * 7) % 11 - 5 for i in range(len(geno))])


def write_fileset(geno, pheno, cov):
    n = len(geno)
    with open("tmp_s.fam", "w") as f:
        f.write("".join("F i%d 0 0 %d %d\n" % (i, 1 + i % 2, pheno[i]) for i in range(n)))
    with open("tmp_s.bim", "w") as f:
        f.write("1 s0 0 1 A G\n")
    buf = bytearray(b"\x6c\x1b\x01")
    for j in range(0, n, 4):
        buf.append(sum((3, 2, 0)[g] << (2 * k) for k, g in enumerate(geno[j : j + 4])))
    with open("tmp_s.bed", "wb") as f:
        f.write(buf)
    with open("tmp_cov.txt", "w") as f:
        f.write("#FID IID C0\n" + "".join("F i%d %.10g\n" % (i, cov[i]) for i in range(n)))


def write_outlier_fileset(outlier, ct, offset):
    geno = []
    pheno = []
    cov = []
    for g in (0, 1):
        for c, ctrl_ct, case_ct in ((0, ct, ct), (1, 4, 6), (outlier, 0, 1)):
            geno += [g] * (ctrl_ct + case_ct)
            pheno += [1] * ctrl_ct + [2] * case_ct
            cov += [c + offset] * (ctrl_ct + case_ct)
    write_fileset(geno, pheno, cov)


def glm(flags):
    """Returns the rows of the --glm report, as dicts."""
    for fname in os.listdir("."):
        if fname.startswith("plink2_out."):
            os.remove(fname)
    subprocess.check_call(
        plink2 + ["--bfile", "tmp_s", "--out", "plink2_out", "--glm"] + flags.split(),
        stdout=subprocess.DEVNULL,
    )
    fname = [f for f in os.listdir(".") if f.startswith("plink2_out.PHENO1.glm")][0]
    with open(fname) as f:
        rows = [line.split() for line in f]
    return [dict(zip(rows[0], row)) for row in rows[1:]]


SEPARATED = (
    # no cases among A1 homozygotes, everything else mixed
    ("genotypic", {0: (40, 20), 1: (30, 30), 2: (12, 0)}),
    ("hethom", {0: (40, 20), 1: (30, 30), 2: (12, 0)}),
    ("recessive", {0: (40, 20), 1: (30, 30), 2: (12, 0)}),
    # no controls among A1 homozygotes
    ("recessive", {0: (40, 20), 1: (30, 30), 2: (0, 12)}),
    # additive model: only heterozygotes are mixed
    ("", {0: (30, 0), 1: (30, 30), 2: (0, 30)}),
)
STAT_COLS = ("OR", "LOG(OR)_SE", "Z_OR_F_STAT", "Z_STAT", "P", "ERRCODE")

for model, cells in SEPARATED:
    fixture(cells)
    for prec in ("", "single-prec-cc"):
        for cov in ("allow-no-covars", "hide-covar --covar tmp_cov.txt"):
            desc = "%s %s, %s" % (model or "additive", prec, cov.split()[0])
            args = " ".join((model, prec, "%s", "cols=+firth", cov))
            rows = glm(args % "firth-fallback")
            firth_rows = glm(args.replace(" cols=+firth", "") % "firth")
            check("firth-fallback uses Firth regression: " + desc, all(r["FIRTH?"] == "Y" and r["ERRCODE"] == "." for r in rows), rows)
            check(
                "firth-fallback matches firth: " + desc,
                [[r.get(c) for c in STAT_COLS] for r in rows] == [[r.get(c) for c in STAT_COLS] for r in firth_rows],
                (rows, firth_rows),
            )
            rows = glm(args.replace(" cols=+firth", "") % "no-firth")
            check("no-firth reports an error: " + desc, all(r["P"] == "NA" and r["ERRCODE"] != "." for r in rows), rows)

# One sample away from separation: the regular estimate exists.
for model, cells in (("genotypic", {0: (40, 20), 1: (30, 30), 2: (12, 1)}), ("", {0: (30, 1), 1: (30, 30), 2: (0, 30)})):
    fixture(cells)
    for prec in ("", "single-prec-cc"):
        rows = glm("%s %s firth-fallback cols=+firth allow-no-covars" % (model, prec))
        check(
            "logistic regression is still used without separation: %s %s" % (model or "additive", prec),
            all(r["FIRTH?"] == "N" and r["ERRCODE"] == "." for r in rows),
            rows,
        )

# A covariate with an extreme outlier: until that sample's fitted probability is
# close enough to 1, Newton's method behaves as if there is separation, but the
# regular estimate exists.  Adding a constant to the covariate makes rounding
# error larger, but shouldn't change the result.
for outlier, ct, offset in ((500, 1000, 0), (5000, 50000, 0), (5000, 50000, 10), (5000, 50000, 50), (5000, 50000, 100)):
    write_outlier_fileset(outlier, ct, offset)
    # sqrt(1/8 + 1/12 + (negligible contribution from the other samples))
    expected_se = (5.0 / 24 + 1.0 / ct) ** 0.5
    # With an offset, the single-precision regression itself can fail here.
    for prec in ("",) if offset else ("", "single-prec-cc"):
        # Single-precision isn't recommended for >100k samples: whether the
        # regular convergence criterion is satisfied, and how close the estimate
        # is, then depends on the BLAS library's rounding behavior.
        is_imprecise = prec and (ct == 50000)
        or_tol = 0.05 if is_imprecise else 0.001
        se_tol = 0.01 if is_imprecise else 0.001
        ok_errcodes = (".", "UNFINISHED") if is_imprecise else (".",)
        for mode in ("firth-fallback cols=+firth", "no-firth"):
            row = glm("%s %s --covar tmp_cov.txt" % (prec, mode))[1]
            check(
                "covariate outlier (%d, offset %d) isn't mistaken for separation: %s %s" % (outlier, offset, prec, mode),
                row.get("FIRTH?", "N") == "N" and row["ERRCODE"] in ok_errcodes and abs(float(row["OR"]) - 1.5) < or_tol and abs(float(row["LOG(OR)_SE"]) - expected_se) < se_tol,
                row,
            )

# Same outlier, but with 'intercept', the covariate isn't centered.
for offset in (0, 10000, -10000):
    write_outlier_fileset(5000, 50000, offset)
    for mode in ("firth-fallback cols=+firth", "no-firth"):
        row = [r for r in glm("%s intercept --covar tmp_cov.txt" % mode) if r["TEST"] == "C0"][0]
        check(
            "uncentered covariate outlier (offset %d) isn't mistaken for separation: %s" % (offset, mode),
            row.get("FIRTH?", "N") == "N" and row["ERRCODE"] == "." and abs(float(row["OR"]) - 1.5) < 0.001 and abs(float(row["LOG(OR)_SE"]) - (5.0 / 24 + 1.0 / 50000) ** 0.5) < 0.001,
            row,
        )

# One control has a tiny positive covariate value, and one case has a covariate
# value of 1; the covariate is 0 for everyone else.  The control prevents
# separation, but just barely: the estimate is ln(1e8) + O(1).
# When the control's value is 0 or negative instead, there is separation.
# (The genotype is added to the covariate, so that this isn't visible from the
# covariate alone.)
for tiny in (1e-8, 0, -1e-8):
    geno = []
    pheno = []
    cov = []
    for g in (0, 1):
        for c, ctrl_ct, case_ct in ((0, 100, 100), (tiny, 1, 0), (1, 0, 1)):
            geno += [g] * (ctrl_ct + case_ct)
            pheno += [1] * ctrl_ct + [2] * case_ct
            cov += [g + c] * (ctrl_ct + case_ct)
    write_fileset(geno, pheno, cov)
    for flags in ("", "intercept "):
        row = [r for r in glm(flags + "no-firth cols=+beta,-orbeta --covar tmp_cov.txt --vif 1000") if r["TEST"] == "C0"][0]
        if tiny > 0:
            check("near-separation: %s" % flags, row["ERRCODE"] == "." and abs(float(row["BETA"]) - 19.1288) < 0.001, row)
        else:
            check("separation, control at %g: %s" % (tiny, flags), row["ERRCODE"] == "LOGISTIC_CONVERGE_FAIL", row)

# Both outcomes are present at covariate values 0 and 1, so there's no
# separation.  But the outlier is so extreme that the coefficient change needed
# to move its log-odds by 1 is negligible for all other samples.
geno = []
pheno = []
cov = []
for g in (0, 1):
    for c, ctrl_ct, case_ct in ((0, 100, 100), (1, 1, 1), (2000000, 0, 1)):
        geno += [g] * (ctrl_ct + case_ct)
        pheno += [1] * ctrl_ct + [2] * case_ct
        cov += [c] * (ctrl_ct + case_ct)
write_fileset(geno, pheno, cov)
for flags in ("no-firth", "intercept no-firth", "firth-fallback cols=+firth"):
    row = [r for r in glm(flags + " --covar tmp_cov.txt") if r["TEST"] == "C0"][0]
    check(
        "very extreme covariate outlier isn't mistaken for separation: %s" % flags,
        row.get("FIRTH?", "N") == "N" and row["ERRCODE"] == "." and abs(float(row["P"]) - 0.999945) < 0.00001,
        row,
    )

# (covariate - genotype) is zero when both outcomes are present, and positive for
# the remaining cases.  With many samples, rounding error must not hide this
# exact linear dependency.
for ct in (5000, 50000):
    geno = []
    pheno = []
    cov = []
    for g in (0, 1):
        for c, ctrl_ct, case_ct in ((g, ct, ct), (g + 1, 0, 100)):
            geno += [g] * (ctrl_ct + case_ct)
            pheno += [1] * ctrl_ct + [2] * case_ct
            cov += [c] * (ctrl_ct + case_ct)
    write_fileset(geno, pheno, cov)
    for flags in ("", "intercept "):
        row = [r for r in glm(flags + "no-firth --covar tmp_cov.txt --vif 1000") if r["TEST"] == "C0"][0]
        check("large-sample separation (%d): no-firth %s" % (ct, flags), row["ERRCODE"] == "LOGISTIC_CONVERGE_FAIL", row)
        row = [r for r in glm(flags + "firth-fallback cols=+firth --covar tmp_cov.txt --vif 1000") if r["TEST"] == "C0"][0]
        check("large-sample separation (%d): firth-fallback %s" % (ct, flags), row["FIRTH?"] == "Y" and row["ERRCODE"] == ".", row)

sys.exit(failed)

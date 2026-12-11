#!/usr/bin/env python3
"""--pca approx accuracy harness.

Usage:
  c++ -O2 -std=c++11 -o gen_pca_data gen_pca_data.cc
  ./build.sh                      # builds ./plink2_fullprec
  ./harness.py [--plink2 PATH ...] [--only SUBSTRING ...] [--seeds N]
               [--threads N] [--workdir DIR] [--verbose]

Generates structured-population datasets (see gen_pca_data.cc), computes the
exact top eigenpairs with non-approximate --pca, then runs "--pca approx" with
each given binary (several --seed values) and compares.  The binaries should
print 17 significant digits (build.sh does this), otherwise the measured
errors bottom out around 1e-6.

Per-PC error measures (for PC i, approximate eigenvector u_i, exact
eigenvector v_i and eigenvalue lambda_i):
  vec    1 - |u_i . v_i|, only over "separated" PCs, whose relative eigenvalue
         gap to both neighbours is at least 2% (eigenvectors inside the
         Marchenko-Pastur bulk are not well determined, so this is undefined
         there).
  val    |approx eigenvalue - lambda_i| / lambda_i
  var    variance deficit 1 - (u_i' GRM u_i) / lambda_i.  u_i' GRM u_i is
         bounded above using the exact top-J eigenpairs (J = K + 40): sum over
         j <= J of lambda_j (u_i . v_j)^2, plus lambda_{J+1} times the rest of
         u_i's squared norm.  This is the measure the PCAone paper uses
         ("explained variance"); it stays meaningful inside the bulk.
The exact reference uses --pca's 'meanimpute' modifier, so that it handles
missing calls the same way --pca approx does.

Each is reported as log10 of the max over PCs and seeds; -16 is roughly
perfect double precision.  Wall-clock seconds and passes over the genotype
data are medians over seeds.

Pure Python (no numpy) so it runs anywhere.
"""

import argparse
import math
import os
import re
import statistics
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))

# name: (sample_ct, variant_ct, npop, fst_max, fst_min, alpha, missing_rate,
#        K values)
SCENARIOS = {
    "discrete12": (6000, 30000, 12, 0.02, 0.001, 0.0, 0.0, (2, 10, 20)),
    "admix8": (6000, 30000, 8, 0.05, 0.002, 0.3, 0.0, (2, 10, 20)),
    "weak20": (8000, 20000, 20, 0.004, 0.0005, 0.0, 0.0, (10,)),
    "wide_n": (10000, 12000, 10, 0.01, 0.001, 0.5, 0.0, (10,)),
    "missing": (6000, 30000, 8, 0.05, 0.002, 0.3, 0.02, (10,)),
}


def run(cmd, log_path=None):
    t0 = time.monotonic()
    res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    elapsed = time.monotonic() - t0
    if res.returncode:
        sys.stderr.write(res.stdout.decode(errors="replace"))
        raise RuntimeError("command failed: " + " ".join(cmd))
    return elapsed


def read_eigvecs(prefix):
    vecs = None
    with open(prefix + ".eigenvec") as f:
        header = f.readline().split()
        first_pc = next(i for i, h in enumerate(header) if h.startswith("PC"))
        for line in f:
            toks = line.split()
            vals = [float(x) for x in toks[first_pc:]]
            if vecs is None:
                vecs = [[] for _ in vals]
            for col, v in zip(vecs, vals):
                col.append(v)
    with open(prefix + ".eigenval") as f:
        vals = [float(line) for line in f if line.strip()]
    # normalize (both writers already emit unit vectors, but be safe)
    for col in vecs:
        norm = math.sqrt(sum(x * x for x in col))
        for i in range(len(col)):
            col[i] /= norm
    return vecs, vals


def read_pass_ct(prefix, k):
    """Passes over the genotype data, from the .log file.  Binaries predating
    the block Krylov implementation always made K+2 passes."""
    with open(prefix + ".log") as f:
        m = re.search(r"(\d+) pass(?:es)? over the data", f.read())
    return int(m.group(1)) if m else k + 2


def dot(a, b):
    return math.fsum(x * y for x, y in zip(a, b))


def log10_or_floor(x):
    return math.log10(x) if x > 1e-17 else -17.0


def compare(approx_vecs, approx_vals, exact_vecs, exact_vals):
    k = len(approx_vecs)
    jj = len(exact_vecs) - 1  # keep exact_vals[jj] as the tail bound
    separated = []
    for i in range(k):
        lam = exact_vals[i]
        gaps = []
        if i:
            gaps.append(exact_vals[i - 1] - lam)
        gaps.append(lam - exact_vals[i + 1])
        separated.append(min(gaps) / lam >= 0.02)
    vec_errs = []
    val_errs = []
    var_errs = []
    for i in range(k):
        u = approx_vecs[i]
        coefs = [dot(u, exact_vecs[j]) for j in range(jj)]
        sq = math.fsum(c * c for c in coefs)
        q_hi = math.fsum(exact_vals[j] * coefs[j] * coefs[j] for j in range(jj)) + exact_vals[jj] * max(0.0, 1.0 - sq)
        var_errs.append(max(0.0, 1.0 - q_hi / exact_vals[i]))
        val_errs.append(abs(approx_vals[i] - exact_vals[i]) / exact_vals[i])
        vec_errs.append(1.0 - abs(coefs[i]) if separated[i] else None)
    return vec_errs, val_errs, var_errs, separated


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--plink2", action="append", help="binary to test (repeatable); default ./plink2_fullprec")
    parser.add_argument("--only", action="append", help="only run scenarios containing this substring")
    parser.add_argument("--seeds", type=int, default=3)
    parser.add_argument("--threads", type=int, default=0, help="--threads value (default: plink2's default)")
    parser.add_argument("--workdir", default=os.path.join(HERE, "work"))
    parser.add_argument("--extra", default="", help="extra arguments appended to each --pca approx run")
    parser.add_argument("--verbose", action="store_true", help="print per-PC errors")
    args = parser.parse_args()
    binaries = args.plink2 or [os.path.join(HERE, "plink2_fullprec")]
    exact_bin = binaries[0]
    gen = os.path.join(HERE, "gen_pca_data")
    os.makedirs(args.workdir, exist_ok=True)
    thread_args = ["--threads", str(args.threads)] if args.threads else []

    print("%-11s %3s %-24s %6s %6s %6s %8s %6s" % ("scenario", "K", "binary", "vec", "val", "var", "seconds", "passes"))
    for name, (n, m, npop, fmax, fmin, alpha, miss, ks) in SCENARIOS.items():
        if args.only and not any(s in name for s in args.only):
            continue
        data = os.path.join(args.workdir, name)
        if not os.path.exists(data + ".bed"):
            run([gen, data, str(n), str(m), str(npop), repr(fmax), repr(fmin), repr(alpha), repr(miss), "1"])
        jj = max(ks) + 40
        exact = os.path.join(args.workdir, "%s_exact%d_mi" % (name, jj))
        if not os.path.exists(exact + ".eigenval"):
            run([exact_bin, "--bfile", data, "--pca", str(jj), "meanimpute", "--out", exact] + thread_args)
        exact_vecs, exact_vals = read_eigvecs(exact)
        for k in ks:
            for bi, binary in enumerate(binaries):
                worst = [None, 0.0, 0.0]
                times = []
                passes = []
                per_pc = None
                for seed in range(1, args.seeds + 1):
                    out = os.path.join(args.workdir, "%s_k%d_b%d_s%d" % (name, k, bi, seed))
                    cmd = [binary, "--bfile", data, "--pca", str(k), "approx", "--seed", str(seed), "--out", out] + thread_args
                    if args.extra:
                        cmd += args.extra.split()
                    times.append(run(cmd))
                    passes.append(read_pass_ct(out, k))
                    vecs, vals = read_eigvecs(out)
                    vec_errs, val_errs, var_errs, separated = compare(vecs, vals, exact_vecs, exact_vals)
                    sep_errs = [e for e in vec_errs if e is not None]
                    if sep_errs:
                        worst[0] = max(worst[0] or 0.0, max(sep_errs))
                    worst[1] = max(worst[1], max(val_errs))
                    worst[2] = max(worst[2], max(var_errs))
                    if per_pc is None:
                        per_pc = [list(t) for t in zip(vec_errs, val_errs, var_errs)]
                    else:
                        for row, errs in zip(per_pc, zip(vec_errs, val_errs, var_errs)):
                            for c in range(3):
                                if errs[c] is not None:
                                    row[c] = max(row[c], errs[c])
                vec_str = "%6.1f" % log10_or_floor(worst[0]) if worst[0] is not None else "%6s" % "-"
                label = os.path.basename(binary)[-24:]
                print("%-11s %3d %-24s %s %6.1f %6.1f %8.2f %6g" % (name, k, label, vec_str, log10_or_floor(worst[1]), log10_or_floor(worst[2]), statistics.median(times), statistics.median(passes)))
                if args.verbose:
                    for i, (ve, va, vr) in enumerate(per_pc):
                        vs = "%6.1f" % log10_or_floor(ve) if ve is not None else "%6s" % "-"
                        print("    PC%-3d lambda=%-10.5g %s %6.1f %6.1f" % (i + 1, exact_vals[i], vs, log10_or_floor(va), log10_or_floor(vr)))
                sys.stdout.flush()


if __name__ == "__main__":
    main()

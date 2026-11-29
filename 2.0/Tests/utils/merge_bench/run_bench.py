#!/usr/bin/env python3
"""--pmerge-list benchmark: times plink2 merge jobs on synthetic filesets,
for one or more plink2 binaries, at one or more --threads values.

Example:
  python3 run_bench.py --plink2 base=/path/to/old/plink2 \\
      --plink2 new=/path/to/new/plink2 --threads 1,8 \\
      --work-dir /tmp/merge_bench

Base data comes from ../dosage_bench/gen_dosage_data.cc (built here):
  hc:   biallelic hardcalls only (1% missing)
  rich: 20% multiallelic, 30% dosages, 50% phased (that generator's defaults)
The generator spreads variants evenly over chromosomes 1-22, positions
1000, 1100, ...  Each scenario's input filesets are then cut out of a base
fileset with the first --plink2 binary (--keep/--extract/--chr +
--make-pgen); see SCENARIOS below.  Sample batches are interleaved (sample i
goes to batch i % k) unless the scenario says "contiguous", so every input's
samples are scattered across the merged sample order (the worst case for
the per-sample scatter; samples2-contig is the best case).

Each (scenario, threads, binary) runs once untimed (warm file cache) and then
--reps times, with the binaries taking turns within each rep; the median wall time, median CPU (user + sys) time, and max peak RSS
are reported, along
with throughput in input genotypes (sum over inputs of samples x variants)
per second and the ratio to the first binary.  Results also go to
<work dir>/results.tsv.  With --verify, merged outputs of every binary are
compared byte-for-byte with the first binary's (.pgen, .pvar, .psam).

Base data is regenerated only when --samples/--variants change, and a
scenario's inputs only when its definition changes.
"""

import argparse
import filecmp
import os
import shlex
import shutil
import statistics
import subprocess
import sys
import time

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
GEN_DIR = os.path.normpath(os.path.join(SCRIPT_DIR, "..", "dosage_bench"))
INCLUDE_DIR = os.path.normpath(os.path.join(SCRIPT_DIR, "..", "..", "..", "include"))

BASES = {
    "hc": ["multi=0", "dosage=0", "phase=0", "missing=0.01"],
    "rich": [],
}


def sample_batches(k):
    """k interleaved, disjoint sample batches covering everyone."""
    return [("keep_mod", k, b) for b in range(k)]


def variant_mod(m, residues):
    return ("extract_mod", m, tuple(residues))


# Each scenario: (name, base, inputs, extra merge flags, description).
# An input is a list of filters applied to the base fileset:
#   ("keep_mod", k, b):           samples with index % k == b
#   ("keep_one", i):              sample i only
#   ("keep_range", k, b):         b-th of k contiguous sample blocks
#   ("extract_mod", m, residues): variants with index % m in residues
#   ("chr", c):                   chromosome c only
#   ("info",):                    add a 6-key INFO column to the .pvar
# An empty filter list means the whole base fileset (hard-linked, not
# rewritten).
def build_scenarios():
    s = []
    # Disjoint samples, identical variant sets: the commonest merge (cohort
    # or batch combination).  Every variant is a k-way record merge.
    for k in (2, 20, 50):
        s.append(("samples%d" % k, "hc", [[f] for f in sample_batches(k)], "",
                  "%d disjoint sample batches, all variants%s" % (k, " (multipass)" if k > 20 else "")))
    s.append(("samples2-contig", "hc", [[("keep_range", 2, b)] for b in range(2)], "",
              "2 contiguous sample blocks (merged order = file order)"))
    s.append(("samples2-rich", "rich", [[f] for f in sample_batches(2)], "",
              "2 sample batches, multiallelic+dosage+phase"))
    s.append(("samples2-info", "hc", [[f, ("info",)] for f in sample_batches(2)], "",
              "2 sample batches, 6-key INFO column (pvar-heavy)"))
    # Disjoint samples, partially overlapping variants (array-chip merge):
    # each input covers 3/4 of the variants, half are shared.
    s.append(("varoverlap2", "hc",
              [[sample_batches(2)[0], variant_mod(4, (0, 1, 2))],
               [sample_batches(2)[1], variant_mod(4, (1, 2, 3))]], "",
              "2 sample batches x 3/4 of variants each (1/2 shared)"))
    # Same samples, overlapping variants: --merge-mode nm-match comparisons on
    # the shared third.
    s.append(("regenotyped", "hc", [[variant_mod(3, (0, 1))], [variant_mod(3, (1, 2))]], "",
              "same samples twice, 2/3 of variants each (1/3 shared, nm-match)"))
    # Many single-sample filesets (e.g. per-sample VCF conversions): per-pass
    # overhead and the O(filesets x samples) per-variant mask work dominate.
    # chr22 only, to keep this scenario's size moderate.
    s.append(("singletons400", "hc", [[("keep_one", i), ("chr", 22)] for i in range(400)], "",
              "400 single-sample filesets, chr22 only (multipass)"))
    # Per-chromosome files with identical samples: concatenation fast path.
    s.append(("concat22", "hc", [[("chr", c)] for c in range(1, 23)], "",
              "22 per-chromosome filesets, same samples (concat path)"))
    s.append(("concat22-rich", "rich", [[("chr", c)] for c in range(1, 23)], "",
              "22 per-chromosome filesets, multiallelic+dosage+phase"))
    s.append(("concat22-vzs", "hc", [[("chr", c)] for c in range(1, 23)], "--pmerge-output-vzs",
              "concat22 with --pmerge-output-vzs"))
    return s


SCENARIOS = build_scenarios()


def build_generator(work_dir):
    exe = os.path.join(work_dir, "gen_dosage_data")
    src = os.path.join(GEN_DIR, "gen_dosage_data.cc")
    srcs = [src] + [os.path.join(INCLUDE_DIR, f) for f in
                    ("pgenlib_write.cc", "pgenlib_misc.cc", "plink2_base.cc", "plink2_bits.cc", "plink2_simd.cc")]
    if os.path.exists(exe) and all(os.path.getmtime(exe) > os.path.getmtime(x) for x in srcs):
        return exe
    cxx = os.environ.get("CXX", "c++")
    cmd = [cxx, "-std=c++17", "-O2", "-I" + INCLUDE_DIR, "-o", exe] + srcs + ["-lz"]
    print("building generator:", " ".join(shlex.quote(c) for c in cmd), flush=True)
    subprocess.run(cmd, check=True)
    return exe


def run_quiet(cmd, log_fname):
    with open(log_fname, "w") as log:
        if subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT).returncode:
            sys.exit("command failed (see %s): %s" % (log_fname, " ".join(cmd)))


def line_ct(fname):
    with open(fname, "rb") as f:
        return sum(1 for line in f if not line.startswith(b"#"))


def add_info_column(pvar_fname):
    """Appends a deterministic imputation-style INFO column."""
    tmp_fname = pvar_fname + ".tmp"
    with open(pvar_fname) as fin, open(tmp_fname, "w") as fout:
        fout.write('##INFO=<ID=AF,Number=A,Type=Float,Description="Allele frequency">\n'
                   '##INFO=<ID=MAF,Number=1,Type=Float,Description="Minor allele frequency">\n'
                   '##INFO=<ID=R2,Number=1,Type=Float,Description="Imputation r2">\n'
                   '##INFO=<ID=ER2,Number=1,Type=Float,Description="Empirical r2">\n'
                   '##INFO=<ID=AC,Number=A,Type=Integer,Description="Allele count">\n'
                   '##INFO=<ID=IMPUTED,Number=0,Type=Flag,Description="Imputed">\n')
        for line in fin:
            if line.startswith("##"):
                fout.write(line)
                continue
            line = line.rstrip("\n")
            if line.startswith("#"):
                fout.write(line + "\tINFO\n")
                continue
            vidx = int(line.split("\t", 3)[2][1:])
            h = (vidx * 2654435761) & 0xffffffff
            af = 0.01 + (h % 9800) / 10000.0
            fout.write("%s\tAF=%.5f;MAF=%.5f;R2=%.4f;ER2=%.4f;AC=%d;IMPUTED\n" %
                       (line, af, min(af, 1 - af), 0.3 + (h >> 20) / 1500.0 % 0.7,
                        0.2 + (h >> 12) % 800 / 1000.0, h % 20000))
    os.replace(tmp_fname, pvar_fname)


def derive_input(plink2, base_prefix, filters, sample_ct, variant_ct, out_prefix, scratch):
    flags = []
    want_info = False
    for f in filters:
        if f[0] == "keep_mod":
            fname = "%s.keep" % out_prefix
            with open(fname, "w") as fh:
                fh.write("".join("s%d\n" % i for i in range(f[2], sample_ct, f[1])))
            flags += ["--keep", fname]
        elif f[0] == "keep_range":
            fname = "%s.keep" % out_prefix
            lo = sample_ct * f[2] // f[1]
            hi = sample_ct * (f[2] + 1) // f[1]
            with open(fname, "w") as fh:
                fh.write("".join("s%d\n" % i for i in range(lo, hi)))
            flags += ["--keep", fname]
        elif f[0] == "keep_one":
            fname = "%s.keep" % out_prefix
            with open(fname, "w") as fh:
                fh.write("s%d\n" % f[1])
            flags += ["--keep", fname]
        elif f[0] == "extract_mod":
            fname = "%s.extract" % out_prefix
            with open(fname, "w") as fh:
                fh.write("".join("v%d\n" % i for i in range(variant_ct) if i % f[1] in f[2]))
            flags += ["--extract", fname]
        elif f[0] == "chr":
            flags += ["--chr", str(f[1])]
        elif f[0] == "info":
            want_info = True
        else:
            raise ValueError(f)
    if flags:
        run_quiet([plink2, "--pfile", base_prefix, "--threads", "4", "--make-pgen", "--out", out_prefix] + flags,
                  os.path.join(scratch, "derive.log"))
    else:
        for ext in ("pgen", "pvar", "psam"):
            shutil.copyfile("%s.%s" % (base_prefix, ext), "%s.%s" % (out_prefix, ext))
    if want_info:
        add_info_column(out_prefix + ".pvar")


def generate(args, work_dir, scenarios, plink2):
    """Returns {scenario name: (list file, input genotype count)}.  Base
    filesets are regenerated when --samples/--variants change; a scenario's
    inputs are rederived when its definition changes."""
    data_dir = os.path.join(work_dir, "data")
    os.makedirs(data_dir, exist_ok=True)
    params = "%d %d" % (args.samples, args.variants)
    params_fname = os.path.join(data_dir, "params.txt")
    if os.path.exists(params_fname):
        with open(params_fname) as f:
            if f.read().strip() != params:
                shutil.rmtree(data_dir)
                os.makedirs(data_dir)
    for base in sorted(set(s[1] for s in scenarios)):
        prefix = os.path.join(data_dir, base)
        if os.path.exists(prefix + "_multi.pgen"):
            continue
        exe = build_generator(work_dir)
        cmd = [exe, prefix, str(args.samples), str(args.variants)] + BASES[base]
        print("generating:", " ".join(cmd), flush=True)
        subprocess.run(cmd, check=True)
    with open(params_fname, "w") as f:
        f.write(params + "\n")
    out = {}
    for name, base, inputs, _, _ in scenarios:
        sdir = os.path.join(data_dir, name)
        list_fname = os.path.join(sdir, "list.txt")
        stamp_fname = os.path.join(sdir, "definition.txt")
        definition = repr((base, inputs))
        stamp_ok = False
        if os.path.exists(stamp_fname):
            with open(stamp_fname) as f:
                stamp_ok = (f.read() == definition)
        if not stamp_ok:
            shutil.rmtree(sdir, ignore_errors=True)
            os.makedirs(sdir)
            # _multi is the generator's real output; _bi is the collapsed
            # copy.  hc has no multiallelics, so they're identical there.
            base_prefix = os.path.join(data_dir, base + "_multi")
            print("deriving %s (%d inputs)" % (name, len(inputs)), flush=True)
            for i, filters in enumerate(inputs):
                derive_input(plink2, base_prefix, filters, args.samples, args.variants,
                             os.path.join(sdir, "in%d" % i), sdir)
            with open(list_fname, "w") as f:
                f.write("".join(os.path.join(sdir, "in%d\n" % i) for i in range(len(inputs))))
            with open(stamp_fname, "w") as f:
                f.write(definition)
        geno_ct = 0
        for i in range(len(inputs)):
            prefix = os.path.join(sdir, "in%d" % i)
            geno_ct += line_ct(prefix + ".psam") * line_ct(prefix + ".pvar")
        out[name] = (list_fname, geno_ct)
    return out


def run_once(cmd, log_fname):
    """Returns (wall seconds, CPU seconds, peak RSS in MiB)."""
    with open(log_fname, "w") as log:
        start = time.perf_counter()
        proc = subprocess.Popen(cmd, stdout=log, stderr=subprocess.STDOUT)
        _, status, rusage = os.wait4(proc.pid, 0)
        wall = time.perf_counter() - start
    returncode = os.waitstatus_to_exitcode(status) if hasattr(os, "waitstatus_to_exitcode") else (status >> 8)
    if returncode != 0:
        sys.exit("command failed (exit code %d; see %s): %s" % (returncode, log_fname, " ".join(cmd)))
    # ru_maxrss is in bytes on macOS, KiB on Linux
    rss_mib = rusage.ru_maxrss / (1048576.0 if sys.platform == "darwin" else 1024.0)
    return wall, rusage.ru_utime + rusage.ru_stime, rss_mib


def outputs_match(prefix1, prefix2):
    for ext in ("pgen", "psam"):
        if not filecmp.cmp("%s.%s" % (prefix1, ext), "%s.%s" % (prefix2, ext), shallow=False):
            return False
    for ext in ("pvar", "pvar.zst"):
        f1 = "%s.%s" % (prefix1, ext)
        if os.path.exists(f1):
            if not filecmp.cmp(f1, "%s.%s" % (prefix2, ext), shallow=False):
                return False
    return True


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--plink2", action="append", metavar="LABEL=PATH",
                        help="plink2 binary to time (repeatable; the first is the baseline and derives the inputs)")
    parser.add_argument("--work-dir", help="directory for data, outputs, and logs")
    parser.add_argument("--samples", type=int, default=20000)
    parser.add_argument("--variants", type=int, default=100000)
    parser.add_argument("--threads", default="8", help="comma-separated --threads values (default 8)")
    parser.add_argument("--memory", type=int, default=8000, help="plink2 --memory value (MiB)")
    parser.add_argument("--reps", type=int, default=3)
    parser.add_argument("--scenarios", help="comma-separated subset of: " + ",".join(s[0] for s in SCENARIOS))
    parser.add_argument("--verify", action="store_true", help="byte-compare merged outputs against the first binary's")
    parser.add_argument("--keep-outputs", action="store_true", help="keep merged filesets (deleted after each scenario by default)")
    parser.add_argument("--list", action="store_true", help="list scenarios and exit")
    args = parser.parse_args()

    if args.list:
        for name, base, inputs, extra, desc in SCENARIOS:
            print("%-15s %-5s %3d inputs  %s%s" % (name, base, len(inputs), desc, ("  [" + extra + "]") if extra else ""))
        return
    if not args.plink2 or not args.work_dir:
        parser.error("--plink2 and --work-dir are required")
    bins = []
    for spec in args.plink2:
        label, sep, path = spec.partition("=")
        if not sep:
            label, path = os.path.basename(os.path.dirname(os.path.abspath(spec))) or "plink2", spec
        bins.append((label, os.path.abspath(path)))
    scenarios = SCENARIOS
    if args.scenarios:
        wanted = args.scenarios.split(",")
        unknown = set(wanted) - set(s[0] for s in SCENARIOS)
        if unknown:
            sys.exit("unknown scenario(s): " + ",".join(sorted(unknown)))
        scenarios = [s for s in SCENARIOS if s[0] in wanted]
    thread_cts = [int(t) for t in args.threads.split(",")]

    work_dir = os.path.abspath(args.work_dir)
    os.makedirs(work_dir, exist_ok=True)
    data = generate(args, work_dir, scenarios, bins[0][1])
    out_dir = os.path.join(work_dir, "out")
    os.makedirs(out_dir, exist_ok=True)

    rows = []
    for name, _, _, extra, _ in scenarios:
        list_fname, geno_ct = data[name]
        for thread_ct in thread_cts:
            # Binaries take turns within each rep, so slow drifts (thermal
            # state, I/O writeback) hit every binary about equally.
            cmds = []
            for label, path in bins:
                out = os.path.join(out_dir, "%s_t%d_%s" % (name, thread_ct, label))
                cmd = [path, "--pmerge-list", list_fname, "--threads", str(thread_ct),
                       "--memory", str(args.memory)] + shlex.split(extra) + ["--out", out]
                cmds.append((label, out, cmd))
                run_once(cmd, out + ".stdout")
            walls = [[] for _ in bins]
            cpus = [[] for _ in bins]
            peak_rss = [0.0 for _ in bins]
            for _ in range(args.reps):
                for bin_idx, (label, out, cmd) in enumerate(cmds):
                    wall, cpu, rss = run_once(cmd, out + ".stdout")
                    walls[bin_idx].append(wall)
                    cpus[bin_idx].append(cpu)
                    peak_rss[bin_idx] = max(peak_rss[bin_idx], rss)
            base_wall = statistics.median(walls[0])
            base_prefix = cmds[0][1]
            for bin_idx, (label, out, cmd) in enumerate(cmds):
                wall = statistics.median(walls[bin_idx])
                ratio = ""
                match = ""
                if bin_idx:
                    ratio = "%.2f" % (wall / base_wall)
                    if args.verify:
                        match = "same" if outputs_match(base_prefix, out) else "DIFF"
                cpu = statistics.median(cpus[bin_idx])
                rows.append([name, str(thread_ct), label, "%.2f" % wall, "%.2f" % cpu, "%.0f" % (geno_ct / wall / 1e6),
                             "%.0f" % peak_rss[bin_idx], ratio, match])
                print("%-15s t=%-3d %-10s %8.2f s  (cpu %7.2f s)  %6s Mgeno/s  %7s MiB  %s %s" %
                      (name, thread_ct, label, wall, cpu, rows[-1][5], rows[-1][6], ratio, match), flush=True)
            if not args.keep_outputs:
                # Merged filesets can be several GB each, and a nearly-full
                # disk makes write times erratic.
                for _, out, _ in cmds:
                    for ext in ("pgen", "pvar", "pvar.zst", "psam"):
                        if os.path.exists("%s.%s" % (out, ext)):
                            os.remove("%s.%s" % (out, ext))

    header = ["scenario", "threads", "binary", "wall_s", "cpu_s", "Mgeno_per_s", "peak_MiB", "vs_first", "output"]
    if not args.verify:
        header.pop()
        rows = [r[:-1] for r in rows]
    lines = ["\t".join(header)] + ["\t".join(r) for r in rows]
    with open(os.path.join(work_dir, "results.tsv"), "w") as f:
        f.write("\n".join(lines) + "\n")
    print()
    widths = [max(len(line.split("\t")[i]) for line in lines) for i in range(len(header))]
    for line in lines:
        print("  ".join(field.rjust(widths[i]) if i > 2 else field.ljust(widths[i])
                        for i, field in enumerate(line.split("\t"))))


if __name__ == "__main__":
    main()

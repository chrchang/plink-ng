#!/usr/bin/env python3
"""--make-pgen benchmark for the single-writer path (MakePgenRobust()), which
plink2 takes for --sort-vars, for multiallelic splits, and whenever the
multithreaded writer's per-thread buffers (64k variants each) don't fit in
--memory, e.g. dosage data at large sample counts.  Times one or more plink2
binaries on synthetic filesets.

Example:
  python3 run_bench.py --plink2 base=/path/to/old/plink2 \\
      --plink2 new=/path/to/new/plink2 --threads 1,8 \\
      --work-dir /tmp/make_pgen_bench

Base data comes from ../dosage_bench/gen_dosage_data.cc, as in
../merge_bench (hc: biallelic hardcalls with 1% missing; rich: 20%
multiallelic, 30% dosages, 50% phased); a --work-dir shared with merge_bench
reuses its base filesets.  Each (scenario, threads, binary) runs once untimed
(warm file cache) and then --reps times, with the binaries taking turns
within each rep; the median wall and CPU (user + sys) times, max peak RSS,
throughput in input genotypes per second, and the ratio to the first binary
are reported.  Results also go to <work dir>/make_pgen_results.tsv.
"""

import argparse
import os
import shlex
import statistics
import subprocess
import sys

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(SCRIPT_DIR, "..", "merge_bench"))
from run_bench import BASES, build_generator, outputs_match, run_once  # noqa: E402

# (name, base, extra flags, description).  {data} is the base-data
# directory.  With the default sizes and --memory, every scenario takes the
# MakePgenRobust() path; rich-plain only because of the memory limit.
SCENARIOS = [
    ("hc-sortvars", "hc", "--sort-vars", "hardcalls, --sort-vars"),
    ("hc-keep-sortvars", "hc", "--keep {data}/half.keep --sort-vars", "hardcalls, every other sample, --sort-vars"),
    ("hc-indiv-sortvars", "hc", "--indiv-sort ascii --sort-vars", "hardcalls, samples permuted, --sort-vars"),
    ("rich-plain", "rich", "", "multiallelic+dosage+phase, no changes (memory fallback)"),
    ("rich-keep", "rich", "--keep {data}/half.keep", "rich, every other sample"),
    ("rich-sortvars", "rich", "--sort-vars", "rich, --sort-vars"),
    ("rich-split", "rich", "multiallelics=-", "rich, multiallelic split"),
]


def generate(args, work_dir, bases):
    data_dir = os.path.join(work_dir, "data")
    os.makedirs(data_dir, exist_ok=True)
    params = "%d %d" % (args.samples, args.variants)
    params_fname = os.path.join(data_dir, "params.txt")
    if os.path.exists(params_fname):
        with open(params_fname) as f:
            if f.read().strip() != params:
                sys.exit("%s was generated with different --samples/--variants; use another --work-dir" % data_dir)
    for base in bases:
        prefix = os.path.join(data_dir, base)
        if os.path.exists(prefix + "_multi.pgen"):
            continue
        exe = build_generator(work_dir)
        cmd = [exe, prefix, str(args.samples), str(args.variants)] + BASES[base]
        print("generating:", " ".join(cmd), flush=True)
        subprocess.run(cmd, check=True)
    with open(params_fname, "w") as f:
        f.write(params + "\n")
    with open(os.path.join(data_dir, "half.keep"), "w") as f:
        f.write("".join("s%d\n" % i for i in range(0, args.samples, 2)))
    return data_dir


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--plink2", action="append", metavar="LABEL=PATH",
                        help="plink2 binary to time (repeatable; the first is the baseline)")
    parser.add_argument("--work-dir", help="directory for data, outputs, and logs")
    parser.add_argument("--samples", type=int, default=20000)
    parser.add_argument("--variants", type=int, default=100000)
    parser.add_argument("--threads", default="8", help="comma-separated --threads values (default 8)")
    parser.add_argument("--memory", type=int, default=8000, help="plink2 --memory value (MiB)")
    parser.add_argument("--reps", type=int, default=3)
    parser.add_argument("--scenarios", help="comma-separated subset of: " + ",".join(s[0] for s in SCENARIOS))
    parser.add_argument("--verify", action="store_true", help="byte-compare outputs against the first binary's")
    parser.add_argument("--keep-outputs", action="store_true", help="keep output filesets (deleted after each scenario by default)")
    parser.add_argument("--list", action="store_true", help="list scenarios and exit")
    args = parser.parse_args()

    if args.list:
        for name, base, extra, desc in SCENARIOS:
            print("%-18s %-5s %s%s" % (name, base, desc, ("  [" + extra + "]") if extra else ""))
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
    data_dir = generate(args, work_dir, sorted(set(s[1] for s in scenarios)))
    out_dir = os.path.join(work_dir, "make_pgen_out")
    os.makedirs(out_dir, exist_ok=True)

    rows = []
    for name, base, extra, _ in scenarios:
        in_prefix = os.path.join(data_dir, base + "_multi")
        geno_ct = args.samples * args.variants
        for thread_ct in thread_cts:
            cmds = []
            for label, path in bins:
                out = os.path.join(out_dir, "%s_t%d_%s" % (name, thread_ct, label))
                cmd = [path, "--pfile", in_prefix, "--make-pgen"] + shlex.split(extra.format(data=data_dir)) + \
                      ["--threads", str(thread_ct), "--memory", str(args.memory), "--out", out]
                # "--make-pgen multiallelics=-": modifier must follow the flag
                if extra.startswith("multiallelics"):
                    cmd = [path, "--pfile", in_prefix, "--make-pgen", extra, "--threads", str(thread_ct),
                           "--memory", str(args.memory), "--out", out]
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
            base_out = cmds[0][1]
            for bin_idx, (label, out, cmd) in enumerate(cmds):
                wall = statistics.median(walls[bin_idx])
                ratio = ""
                match = ""
                if bin_idx:
                    ratio = "%.2f" % (wall / base_wall)
                    if args.verify:
                        match = "same" if outputs_match(base_out, out) else "DIFF"
                cpu = statistics.median(cpus[bin_idx])
                rows.append([name, str(thread_ct), label, "%.2f" % wall, "%.2f" % cpu, "%.0f" % (geno_ct / wall / 1e6),
                             "%.0f" % peak_rss[bin_idx], ratio, match])
                print("%-18s t=%-3d %-10s %8.2f s  (cpu %7.2f s)  %6s Mgeno/s  %7s MiB  %s %s" %
                      (name, thread_ct, label, wall, cpu, rows[-1][5], rows[-1][6], ratio, match), flush=True)
            if not args.keep_outputs:
                for _, out, _ in cmds:
                    for ext in ("pgen", "pvar", "pvar.zst", "psam"):
                        if os.path.exists("%s.%s" % (out, ext)):
                            os.remove("%s.%s" % (out, ext))

    header = ["scenario", "threads", "binary", "wall_s", "cpu_s", "Mgeno_per_s", "peak_MiB", "vs_first", "output"]
    if not args.verify:
        header.pop()
        rows = [r[:-1] for r in rows]
    lines = ["\t".join(header)] + ["\t".join(r) for r in rows]
    with open(os.path.join(work_dir, "make_pgen_results.tsv"), "w") as f:
        f.write("\n".join(lines) + "\n")
    print()
    widths = [max(len(line.split("\t")[i]) for line in lines) for i in range(len(header))]
    for line in lines:
        print("  ".join(field.rjust(widths[i]) if i > 2 else field.ljust(widths[i])
                        for i, field in enumerate(line.split("\t"))))


if __name__ == "__main__":
    main()

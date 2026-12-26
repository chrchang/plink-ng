"""Checks for PLINK 1.9 --genome, --cluster, --neighbour, --rel-cutoff, --pca,
and --homozyg fixes.

Usage: python3 check_relatedness.py {plink 1.9 executable}
"""

import gzip
import math
import os
import random
import resource
import shutil
import signal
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


def read(fname, mode="r"):
    with open(fname, mode) as f:
        return f.read()


def table(fname):
    return [line.split() for line in read(fname).splitlines()]


def fixture(rows, x_ct=0, parents=None, pheno=None):
    """rows: one list per variant, with A2 dosages (3 = missing).  The last
    x_ct variants are on chrX."""
    n = len(rows[0])
    parents = parents or ["0 0"] * n
    pheno = pheno or [1] * n
    write("x.fam", "".join("F i%d %s 2 %d\n" % (i, parents[i], pheno[i]) for i in range(n)))
    write("x.bim", "".join("%d s%d 0 %d A G\n" % (23 if i >= len(rows) - x_ct else 1, i, 20000 * i + 1) for i in range(len(rows))))
    buf = bytearray(b"\x6c\x1b\x01")
    for row in rows:
        for j in range(0, n, 4):
            buf.append(sum((0, 2, 3, 1)[g] << (2 * k) for k, g in enumerate(row[j : j + 4])))
    with open("x.bed", "wb") as f:
        f.write(buf)


def run(args, out="z", source="--bfile x", fsize=None):
    """Returns (exit code, whitespace-normalized console output)."""

    def limit():
        # writes past this size fail with EFBIG
        signal.signal(signal.SIGXFSZ, signal.SIG_IGN)
        resource.setrlimit(resource.RLIMIT_FSIZE, (fsize, fsize))

    cmd = [plink] + source.split() + ["--memory", "64", "--threads", "2", "--out", out] + args.split()
    p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, preexec_fn=limit if fsize else None)
    return p.returncode, " ".join(p.stdout.decode().split())


def run_ok(args, out="z", source="--bfile x"):
    rc, output = run(args, out, source)
    if rc:
        sys.exit("unexpected failure (%d): %s\n%s" % (rc, args, output))
    return output


def rejected(name, args, msg, source="--bfile x", fsize=None):
    rc, output = run(args, "z", source, fsize)
    check(name, 0 < rc < 128 and msg in output)


def clusters(prefix):
    return {row[1]: row[2] for row in table(prefix + ".cluster2")}


def random_rows(rng, variant_ct, sample_ct, missing_ct=1):
    return [[rng.choice([0, 1, 2] * 5 + [3] * missing_ct) for _ in range(sample_ct)] for _ in range(variant_ct)]


def test_rel_cutoff():
    rng = random.Random(5)
    rows = random_rows(rng, 200, 11, 0)
    for row in rows:
        row[1] = row[0]
        row[10] = row[9]
    fixture(rows)
    # i9 is alone in its cluster, and i8 is unassigned
    write("c", "".join("F i%d c%d\n" % (i, i // 2) for i in range(8)) + "F i9 c4\nF i10 c5\n")
    run_ok("--rel-cutoff 0.6 --within c --cluster", "p")
    kept = [row[1] for row in table("p.rel.id")]
    check("--rel-cutoff: duplicates pruned", len(kept) == 9)
    run_ok("--keep p.rel.id --within c --cluster", "q")
    for ext in (".cluster1", ".cluster2", ".cluster3"):
        check("--rel-cutoff + --within + --cluster: %s matches prefiltered run" % ext, read("p" + ext) == read("q" + ext))
    write("c", "F %s c\n" % ({"i0", "i1"} - set(kept)).pop())
    run_ok("--rel-cutoff 0.6 --within c --cluster", "p")
    run_ok("--keep p.rel.id --cluster", "q")
    check("--rel-cutoff: only cluster emptied", read("p.cluster2") == read("q.cluster2"))

    # i4 has no calls in common with the others
    fixture([[0, 2, 3, 0, 2, 1], [3, 3, 0, 3, 3, 2]] * 10)
    output = run_ok("--rel-cutoff 0.2 --make-grm-gz no-gz")
    check("--rel-cutoff: undefined relationships", "2 people excluded" in output and len(table("z.grm.id")) == 4 and len(table("z.grm")) == 10)


def write_grm_gz(lines):
    with gzip.open("g.grm.gz", "wb") as f:
        f.write("".join(line + "\n" for line in lines).encode())


def test_rel_cutoff_batch():
    write("g.grm.id", "F i0\nF i1\nF i2\n")
    good = ["1 1 10 1", "2 1 10 0.5", "2 2 10 1", "3 1 10 0", "3 2 10 0.125", "3 3 10 1"]
    write_grm_gz(good)
    run_ok("--rel-cutoff 0.2 --make-grm-gz no-gz", source="--grm-gz g")
    check("batch --rel-cutoff: valid .grm.gz", len(table("z.grm")) == 3 and len(table("z.grm.id")) == 2)
    run_ok("--rel-cutoff 0.2 --make-grm-bin", source="--grm-gz g")
    check("batch --rel-cutoff: .grm.gz -> .grm.bin", read("z.grm.bin", "rb") == struct.pack("3f", 1, 0.125 if "i1" in read("z.grm.id") else 0, 1))
    for name, idx, line in (
        ("truncated diagonal", 2, "2"),
        ("truncated last diagonal", 5, "3 3 10"),
        ("nonnumeric diagonal", 0, "1 1 10 x"),
        ("nonnumeric observation count", 4, "3 2 x 0.125"),
        ("duplicate pair", 4, "3 1 10 0.125"),
        ("out-of-order pair", 1, "1 2 10 0.5"),
        ("trailing characters in first index", 1, "2.1 1 10 0.5"),
        ("trailing characters in second index", 1, "2 1x 10 0.5"),
        ("trailing characters in observation count", 1, "2 1 10junk 0.5"),
        ("negative observation count", 1, "2 1 -10 0.5"),
        ("undefined observation count", 1, "2 1 nan 0.5"),
        ("infinite observation count", 1, "2 1 inf 0.5"),
        ("observation count overflows float", 1, "2 1 1%s 0.5" % ("0" * 39)),
        ("trailing characters in relationship", 1, "2 1 10 0.5junk"),
    ):
        write_grm_gz(good[:idx] + [line] + good[idx + 1 :])
        for arg in ("", " --make-grm-bin", " --make-grm-gz", " --make-grm-gz no-gz"):
            rejected("batch --rel-cutoff%s: %s" % (arg, name), "--rel-cutoff" + arg, "Improperly formatted .grm.gz file", "--grm-gz g")

    # leading/repeated whitespace, non-integer counts, and undefined
    # relationships are ok
    write_grm_gz(["  1 1 10 1", "\t2  1 10.5 0.1", " 2 2 1e1 1 ", "3 1 10 nan", "3 2 10 0.125", "  3\t3\t10\t1"])
    run_ok("--rel-cutoff 0.2 --make-grm-bin", source="--grm-gz g")
    expected = (1, 0.1, 1, math.nan, 0.125, 1)
    check("batch --rel-cutoff: whitespace, .grm.bin", read("z.grm.bin", "rb") == struct.pack("6f", *expected) and read("z.grm.N.bin", "rb") == struct.pack("6f", 10, 10.5, 10, 10, 10, 10))
    run_ok("--rel-cutoff 0.2 --make-grm-gz no-gz", source="--grm-gz g")
    check("batch --rel-cutoff: whitespace, .grm", [" ".join(row) for row in table("z.grm")] == ["1 1 10 1", "2 1 10.5 0.1", "2 2 1e1 1", "3 1 10 nan", "3 2 10 0.125", "3 3 10 1"])

    def write_bin(rel_ct, obs_ct):
        with open("g.grm.bin", "wb") as f:
            f.write(struct.pack("%df" % rel_ct, *([1, 0.5, 1, 0, 0.125, 1, 1][:rel_ct])))
        with open("g.grm.N.bin", "wb") as f:
            f.write(struct.pack("%df" % obs_ct, *([10] * obs_ct)))

    write_bin(6, 6)
    run_ok("--rel-cutoff 0.2 --make-grm-bin", source="--grm-bin g")
    check("batch --rel-cutoff: valid .grm.bin", len(read("z.grm.bin", "rb")) == 12 and len(read("z.grm.N.bin", "rb")) == 12)
    for ct in (5, 7):
        write_bin(ct, 6)
        rejected("batch --rel-cutoff: %d .grm.bin entries" % ct, "--rel-cutoff", "Invalid g.grm.bin file size", "--grm-bin g")
        write_bin(6, ct)
        rejected("batch --rel-cutoff: %d .grm.N.bin entries" % ct, "--rel-cutoff --make-grm-gz", "Invalid g.grm.N.bin file size", "--grm-bin g")
    write_bin(6, 5)
    run_ok("--rel-cutoff", source="--grm-bin g")

    # write errors, both before and during the final flush
    for n in (50, 200):
        write("g.grm.id", "".join("F i%d\n" % i for i in range(n)))
        entry_ct = n * (n + 1) // 2
        with open("g.grm.bin", "wb") as f:
            f.write(struct.pack("f", 0) * entry_ct)
        with open("g.grm.N.bin", "wb") as f:
            f.write(struct.pack("f", 10) * entry_ct)
        rejected("batch --rel-cutoff: matrix write error, %d samples" % n, "--rel-cutoff --make-grm-bin", "File write failure", "--grm-bin g", 4 * entry_ct - 100)
    write("g.grm.id", "".join("%s i%d\n" % ("F" * 50, i) for i in range(50)))
    with open("g.grm.bin", "wb") as f:
        f.write(struct.pack("f", 0) * (50 * 51 // 2))
    rejected("batch --rel-cutoff: ID write error", "--rel-cutoff", "File write failure", "--grm-bin g", 2000)


def test_rel_cutoff_batch_overwrite():
    exts = (".grm.id", ".grm.gz", ".grm.bin", ".grm.N.bin")

    def reset():
        for fname in os.listdir("."):
            if fname.startswith(("g.grm", "z.grm")):
                os.remove(fname)
        write("g.grm.id", "F i0\nF i1\n")
        write_grm_gz(["1 1 10 1", "2 1 10 0.5", "2 2 10 1"])
        for ext, vals in ((".grm.bin", (1, 0.5, 1)), (".grm.N.bin", (10, 10, 10))):
            with open("g" + ext, "wb") as f:
                f.write(struct.pack("3f", *vals))

    def blocked(name, source, args, out):
        before = [read("g" + ext, "rb") for ext in exts]
        rc, output = run("--rel-cutoff 0.2" + args, out, source)
        check(
            "batch --rel-cutoff overwrite: " + name,
            0 < rc < 128 and "input and output files cannot match" in output and before == [read("g" + ext, "rb") for ext in exts],
        )

    for source in ("--grm-gz g", "--grm-bin g"):
        for out in ("g", "./g", os.path.abspath("g"), "../tmp/g"):
            reset()
            blocked("%s --out %s" % (source, os.path.relpath(out) if os.path.isabs(out) else out), source, "", out)
    # links between individual files
    for source, args, in_ext, out_ext in (
        ("--grm-gz g", "", ".grm.id", ".grm.id"),
        ("--grm-gz g", " --make-grm-gz", ".grm.gz", ".grm.gz"),
        ("--grm-gz g", " --make-grm-gz no-gz", ".grm.gz", ".grm"),
        ("--grm-bin g", " --make-grm-bin", ".grm.bin", ".grm.bin"),
        ("--grm-bin g", " --make-grm-bin", ".grm.N.bin", ".grm.N.bin"),
        ("--grm-bin g", " --make-grm-bin", ".grm.bin", ".grm.N.bin"),
    ):
        for link in (os.symlink, os.link):
            reset()
            link("g" + in_ext, "z" + out_ext)
            blocked("%s%s, z%s -> g%s (%s)" % (source, args, out_ext, in_ext, link.__name__), source, args, "z")
    # outputs that aren't written, or are ordinary existing files, are fine
    reset()
    os.symlink("g.grm.gz", "z.grm.gz")
    write("z.grm.id", "old\n")
    run_ok("--rel-cutoff 0.2 --make-grm-bin", source="--grm-gz g")
    check("batch --rel-cutoff overwrite: valid run", len(table("z.grm.id")) == 1 and len(read("z.grm.bin", "rb")) == 4)


def test_ibs_reuse():
    fixture([[0, 1, 2, 2]] * 100)
    for extra in ("", " --distance ibs", " --distance ibs flat-missing", " --ibs-matrix"):
        run_ok("--cluster --K 3 --neighbour 1 1" + extra)
        ids = clusters("z")
        check("--cluster%s: identical pair merged first" % extra, ids["i2"] == ids["i3"] and len(set(ids.values())) == 3)
        row = table("z.nearest")[1]
        check("--neighbour%s: IBS" % extra, row[3] == "0.5" and row[6] == "i1")

    # with missing genotypes and chrX
    rng = random.Random(3)
    fixture(random_rows(rng, 200, 9), x_ct=70, pheno=[1 + i % 2 for i in range(9)])
    write("c", "F i0 A\nF i1 A\nF i2 B\nF i3 B\n")
    base = "--cluster --mds-plot 2 --neighbour 1 3"
    for clust in ("", " --within c"):
        run_ok(base + clust, "p")
        run_ok("--genome", "g")
        run_ok("--distance triangle bin flat-missing", "d")
        for extra in (" --distance ibs flat-missing", " --ibs-matrix", " --genome", " --read-dists d.dist.bin", " --read-genome g.genome --ppc 1e-9 --ibs-matrix"):
            run_ok(base + clust + extra, "q")
            for ext in (".cluster1", ".nearest"):
                expected = [row[:7] for row in table("p" + ext)]
                check(base + clust + extra + ": " + ext, expected == [row[:7] for row in table("q" + ext)])
            mds = [[float(x) for x in row[3:]] for row in table("p.mds")[1:]]
            mds2 = [[float(x) for x in row[3:]] for row in table("q.mds")[1:]]
            check(base + clust + extra + ": .mds", all(abs(abs(x) - abs(y)) < 1e-4 for r1, r2 in zip(mds, mds2) for x, y in zip(r1, r2)))
        run_ok("--cluster missing --neighbour 1 3 --genome" + clust, "q")
        check("--cluster missing --neighbour --genome%s: .nearest" % clust, read("p.nearest") == read("q.nearest"))
        run_ok("--cluster missing" + clust, "p2")
        check("--cluster missing%s: .mdist.missing" % clust, read("p2.mdist.missing") == read("q.mdist.missing"))
        run_ok("--cluster missing --neighbour 1 3 --read-genome g.genome" + clust, "q")
        check("--cluster missing --neighbour --read-genome%s: .nearest" % clust, all(a[1:3] == b[1:3] and abs(float(a[3]) - float(b[3])) < 2e-4 for a, b in zip(table("p.nearest")[1:], table("q.nearest")[1:])))

    calls = [row[:2] for row in rows_from_bed(9)[:130]]
    expected = 1 - sum((row[0] == 3) != (row[1] == 3) for row in calls) / 130.0
    check("--cluster missing: chrX excluded from denominator", abs(float(table("p2.mdist.missing")[1][0]) - expected) < 1e-6)

    fixture([[rng.randrange(3) for _ in range(9)] for _ in range(200)], x_ct=70, pheno=[1 + i % 2 for i in range(9)])
    run_ok("--distance triangle bin", "d")
    outputs = []
    for extra in ("", " --read-dists d.dist.bin", " --ibs-matrix"):
        output = run_ok("--ibs-test 1024 --seed 1" + extra)
        outputs.append(output[output.index("Between-group IBS") : output.index("IBS group-difference")])
    check("--ibs-test: same IBS values with --read-dists and --ibs-matrix", outputs[0] == outputs[1] == outputs[2])


def rows_from_bed(n):
    data = read("x.bed", "rb")[3:]
    stride = (n + 3) // 4
    decode = {0: 0, 1: 3, 2: 1, 3: 2}
    return [[decode[(data[i + j // 4] >> (2 * (j % 4))) & 3] for j in range(n)] for i in range(0, len(data), stride)]


def test_neighbour():
    fixture([[0, 2, 0, 2]] * 50)
    run_ok("--neighbour 1 3")
    rows = table("z.nearest")[1:]
    check("--neighbour: zero IBS", len(rows) == 12 and all(len({row[6] for row in rows[i : i + 3]} - {rows[i][1]}) == 3 for i in range(0, 12, 3)))

    # i0 and i1 have no calls in common
    fixture([[0, 3, 0, 1], [3, 2, 1, 2], [3, 1, 1, 2]] * 30)
    run_ok("--genome", "g")
    run_ok("--distance triangle bin flat-missing", "d")
    for extra in ("", " --genome", " --distance ibs", " --read-genome g.genome", " --read-dists d.dist.bin"):
        output = run_ok("--cluster --neighbour 1 3" + extra)
        rows = table("z.nearest")[1:]
        check(
            "--neighbour%s: no jointly-called variants" % extra,
            output.count("1 sample pair has undefined IBS") == 1
            and [row[1] for row in rows if row[3:7] == ["NA"] * 4] == ["i0", "i1"]
            and all(row[2] == "3" for row in rows if "NA" in row),
        )
        merges = clusters("z")
        check("--cluster%s: no jointly-called variants" % extra, len(merges) == 4)

    # i0 and i1 only have monomorphic variants in common.  --distance assigns
    # zero weight to them.
    fixture([[0, 3, 0, 1], [3, 2, 1, 2], [3, 1, 1, 2]] * 30 + [[0] * 4] * 30)
    output = run_ok("--neighbour 1 3 --distance ibs")
    check("--neighbour: zero shared weight", "1 sample pair has undefined IBS (no jointly-called variants with nonzero weight)" in output)

    fixture([[0, 1, 2, 2]] * 100, x_ct=50)
    run_ok("--genome --neighbour 1 1")
    check("--genome + --neighbour: chrX excluded from denominator", table("z.nearest")[1][3] == "0.5" and float(table("z.genome")[1][11]) == 0.5)


def test_genome():
    rows = [[0, 1, 2, 1, 2, 1]] * 100
    for parents, expected in (
        (("i0 0", "i0 0"), "HS"),
        (("i0 0", "i1 0"), "OT"),
        (("0 i0", "0 i0"), "HS"),
        (("0 i0", "0 i1"), "OT"),
        (("i0 i1", "i0 i1"), "FS"),
        (("i0 i1", "i0 i2"), "HS"),
        (("i0 i1", "i2 i1"), "HS"),
        (("i0 i1", "i2 i3"), "OT"),
        # i5 is both child and paternal half-sib of i4
        (("i0 i1", "i0 i4"), "PO"),
    ):
        fixture(rows, parents=["0 0"] * 4 + list(parents))
        run_ok("--genome")
        check("--genome: RT for parents %s, %s" % parents, table("z.genome")[-1][4] == expected)

    fixture([[0] * 4] * 100)
    msg = "No variants are informative for --genome's IBD estimates"
    for args, ct in (("", 7), (" --min 0.1", 1), (" --max 0.9", 1)):
        output = run_ok("--genome" + args)
        check("--genome%s: undefined PI_HAT" % args, msg in output and len(table("z.genome")) == ct)

    fixture([[0, 1, 2, 2]] * 100)
    run_ok("--genome", "g")
    lines = read("g.genome").splitlines(True)
    fields = lines[1].split()
    swapped = " ".join(fields[2:4] + fields[:2] + fields[4:]) + "\n"
    for name, line in (("duplicate", lines[1]), ("reversed duplicate", swapped)):
        write("bad", "".join(lines[:-1] + [line]))
        rejected("--read-genome: %s pair" % name, "--read-genome bad --cluster --neighbour 1 2", "Duplicate sample pair on line 7")
    write("bad", "".join(lines[:-1]))
    rejected("--read-genome: absent pair", "--read-genome bad --cluster", "does not include all sample pairs")
    write("good", "".join([lines[0], swapped] + lines[:1:-1]))
    run_ok("--read-genome good --cluster", "p")
    run_ok("--read-genome g.genome --cluster", "q")
    check("--read-genome: pair order doesn't matter", read("p.cluster2") == read("q.cluster2"))


def test_homozyg():
    # Every sample is homozygous everywhere.
    for variant_ct in (50, 60, 98, 99, 100, 150):
        fixture([[0, 2, 0, 2]] * variant_ct)
        for threshold in ("0.05", "1"):
            run_ok("--homozyg-snp 20 --homozyg-kb 1 --homozyg-window-threshold " + threshold)
            check("--homozyg: %d variants, threshold %s" % (variant_ct, threshold), [row[9] for row in table("z.hom")[1:]] == [str(variant_ct)] * 4)


def test_pca():
    fixture([[0, 1, 2, 2]] * 3 + [[0, 3, 3, 2]] * 7)
    run_ok("--pca 4", "p")
    check("--pca: all eigenvalues reported without var-wts", len(table("p.eigenval")) == 4 and float(table("p.eigenval")[3][0]) < 0)
    output = run_ok("--pca 4 var-wts", "q")
    pc_ct = sum(float(row[0]) > 1e-9 for row in table("p.eigenval"))
    check("--pca var-wts: warning", "Only %d of the top 4 eigenvalues are positive" % pc_ct in output and 0 < pc_ct < 4)
    check("--pca var-wts: eigenvalues and eigenvectors", all(read("p" + ext) == read("q" + ext) for ext in (".eigenval", ".eigenvec")))
    rows = table("q.eigenvec.var")
    check("--pca var-wts: weights", len(rows) == 10 and all(len(row) == 8 and all(math.isfinite(float(x)) for x in row[4 : 4 + pc_ct]) and row[4 + pc_ct :] == ["nan"] * (4 - pc_ct) for row in rows))

    # last sample duplicates i3
    rng = random.Random(5)
    rows = [[0, 2] + [rng.randrange(3) for _ in range(6)] for _ in range(200)]
    fixture([row + [row[3]] for row in rows])
    write("c", "".join("F i%d c\n" % i for i in range(8)))
    output = run_ok("--pca 8 var-wts --within c --pca-cluster-names c")
    vec = table("z.eigenvec")
    vals = [float(row[0]) for row in table("z.eigenval")]
    pc_ct = sum(x > 1e-9 for x in vals)
    check("--pca projection: warning", "Only %d of the top 8 eigenvalues are positive. Variant weights and projections are undefined" % pc_ct in output and 2 < pc_ct < 8)
    check("--pca projection: reference samples", len(vals) == 8 and all(len(row) == 10 and "nan" not in row for row in vec[:8]))
    check(
        "--pca projection: duplicate sample",
        all(abs(float(x) - float(y)) < 1e-5 for x, y in zip(vec[3][2 : 2 + pc_ct], vec[8][2 : 2 + pc_ct])) and vec[8][2 + pc_ct :] == ["nan"] * (8 - pc_ct),
    )
    write("c", "F i0 c\nF i1 d\n")
    rejected("--pca-cluster-names: too few samples", "--pca --within c --pca-cluster-names c", "Too few samples")


def test_distance_wts():
    fixture([[0, 1, 2, 2]] * 100)
    write("w", "s0 1\n")
    rejected("--make-grm-gz + --distance-wts: exit code", "--make-grm-gz --distance-wts w noheader", "currently under development")


if os.path.isdir("tmp"):
    shutil.rmtree("tmp")
os.mkdir("tmp")
os.chdir("tmp")
test_rel_cutoff()
test_rel_cutoff_batch()
test_rel_cutoff_batch_overwrite()
test_ibs_reuse()
test_neighbour()
test_genome()
test_homozyg()
test_pca()
test_distance_wts()
os.chdir("..")
if failed:
    sys.exit(1)
shutil.rmtree("tmp")

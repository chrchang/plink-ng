"""Checks for PLINK 1.9 --vcf and --bcf import fixes.

Usage: python3 check_vcf.py {plink 1.9 executable}
"""

import gzip
import os
import random
import re
import shutil
import struct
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


META = (
    "##fileformat=VCFv4.2\n"
    '##FILTER=<ID=PASS,Description="ok">\n'
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="g">\n'
    '##FORMAT=<ID=GTR,Number=1,Type=Integer,Description="t">\n'
    "##contig=<ID=1,length=1000000>\n"
)
COLS = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"


def vcf_bytes(rows, samples):
    """rows: list of (pos, id, ref, alts, format, [sample fields])."""
    text = META + COLS + "\t".join(samples) + "\n"
    for pos, vid, ref, alts, fmt, vals in rows:
        text += "\t".join(["1", str(pos), vid, ref, ",".join(alts), ".", "PASS", ".", fmt] + vals) + "\n"
    return text.encode()


def tstr(s):
    b = s.encode()
    if len(b) < 15:
        return bytes([len(b) << 4 | 7]) + b
    return b"\xf7\x12" + struct.pack("<h", len(b)) + b


def bcf_bytes(rows, samples, width=1, n_sample=None, old_padding=False):
    """Uncompressed BCF with GT (or GTR) values stored in {width}-byte ints.

    BCFv2.2 pads short vectors with an end-of-vector value; before that, the
    missing value was used.
    """
    text = (META + COLS + "\t".join(samples)).encode() + b"\n\0"
    code, type_code = {1: ("b", 1), 2: ("h", 2), 4: ("i", 3)}[width]
    pad = -(1 << (8 * width - 1)) + (0 if old_padding else 1)
    out = b"BCF\2\2" + struct.pack("<I", len(text)) + text
    for pos, vid, ref, alts, fmt, vals in rows:
        shared = struct.pack("<iiif", 0, pos - 1, len(ref), 0.0)
        n = len(samples) if n_sample is None else n_sample
        shared += struct.pack("<II", (len(alts) + 1) << 16, 1 << 24 | n)
        shared += tstr(vid) + tstr(ref) + b"".join(map(tstr, alts)) + b"\x11\0"
        vecs = []
        for val in vals:
            if fmt == "GTR":
                vecs.append([int(val)])
                continue
            toks = re.findall(r"([/|]?)([0-9]+|\.)", val)
            vecs.append([(0 if a == "." else 2 * int(a) + 2) | (sep == "|") for sep, a in toks])
        ploidy = max(map(len, vecs))
        indiv = bytes([0x11, {"GT": 1, "GTR": 2}[fmt], ploidy << 4 | type_code])
        for vec in vecs:
            indiv += struct.pack("<%d%s" % (ploidy, code), *(vec + [pad] * (ploidy - len(vec))))
        out += struct.pack("<II", len(shared), len(indiv)) + shared + indiv
    return out


def run(kind, data, flags=()):
    """Returns (return code, console output)."""
    for fname in os.listdir("."):
        if fname.startswith("tmp_out"):
            os.remove(fname)
    with open("tmp_in." + kind, "wb") as f:
        f.write(data)
    p = subprocess.run(
        [plink, "--memory", "128", "--" + kind, "tmp_in." + kind, "--out", "tmp_out"] + list(flags),
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
    )
    text = p.stdout.decode()
    if "runtime error:" in text or "AddressSanitizer" in text:
        check("no sanitizer diagnostics", False, text)
    return p.returncode, text


def lines(suffix):
    if not os.path.exists("tmp_out" + suffix):
        return []
    with open("tmp_out" + suffix) as f:
        return [line.split() for line in f]


def genotypes():
    """Per variant, the number of A1 copies for each sample (None = missing)."""
    sample_ct = len(lines(".fam"))
    stride = (sample_ct + 3) // 4
    with open("tmp_out.bed", "rb") as f:
        bed = f.read()[3:]
    decode = {0: 2, 1: None, 2: 1, 3: 0}
    result = []
    for i in range(0, len(bed), stride):
        result.append([decode[bed[i + j // 4] >> (2 * (j % 4)) & 3] for j in range(sample_ct)])
    return result


def rejects(name, message, kind, data, flags=()):
    rc, text = run(kind, data, flags)
    flat = " ".join(text.split())
    check(name, 0 < rc < 128 and message in flat, "rc %d\n%s" % (rc, text))


def accepts(name, kind, data, flags=(), **expect):
    """expect: any of ids, fam, alleles, geno, skip."""
    rc, text = run(kind, data, flags)
    if rc:
        check(name, False, text)
        return
    bim = lines(".bim")
    got = {
        "ids": [x[1] for x in bim],
        "fam": [x[:2] for x in lines(".fam")],
        "alleles": [x[4:] for x in bim],
        "skip": [x[0] for x in lines(".skip.3allele")],
    }
    if "geno" in expect:
        got["geno"] = genotypes()
    got = {k: got[k] for k in expect}
    check(name, got == expect, "expected %s, got %s" % (expect, got))


def row(vals, alts="C", vid="v", fmt="GT", pos=1, ref="A"):
    return (pos, vid, ref, alts.split(","), fmt, vals.split())


def both(rows, samples):
    return [("vcf", vcf_bytes(rows, samples)), ("bcf", bcf_bytes(rows, samples))]


ST = ["S", "T"]

# --- Sample IDs and counts ---

rejects("empty sample ID in the header", "Empty sample ID", "vcf", vcf_bytes([row("0/1 1/1 0/0")], ["S", "", "T"]))
rejects("--vcf row with an extra genotype", "more tokens than expected", "vcf", vcf_bytes([row("0/1 1/1")], ["S"]))
rejects("trailing empty sample ID", "Empty sample ID", "vcf", vcf_bytes([row("0/1")], ["S", ""]))
rejects("--bcf trailing empty sample ID", "Empty sample ID", "bcf", bcf_bytes([row("0/1 1/1")], ["S", ""]))
many = ",".join(["C" * i for i in range(1, 12)])
rejects("same, 10+ ALT alleles", "more tokens than expected", "vcf", vcf_bytes([row("0/1 1/1", many)], ["S"]))
rejects(
    "same, --biallelic-only with 2 ALT alleles",
    "more tokens than expected",
    "vcf",
    vcf_bytes([row("0/1 1/1", "C,G")], ["S"]),
    ["--biallelic-only"],
)
rejects("--bcf record with a different sample count", "sample count", "bcf", bcf_bytes([row("0/1 1/1")], ["S"], n_sample=2))
for kind, data in both([row("0/0 0/1")], ["S", "S_S"]):
    rejects("--%s sample IDs that collide after splitting" % kind, "FID/IID 'S S'", kind, data)
    accepts("--%s same IDs, --double-id" % kind, kind, data, ["--double-id"], fam=[["S", "S"], ["S_S", "S_S"]])
    rejects("--%s --const-fid with a space" % kind, "--const-fid", kind, data, ["--const-fid", "A B"])

# The last ID used to be cut off at the first space.
sp = ["--id-delim", " "]
for ids, extra in ((["F A", "F B"], []), (["F A", "F B"], ["--double-id"]), (["F F", "F B"], ["--double-id"]), (["F A"], [])):
    for kind, data in both([row(" ".join(["0/1"] * len(ids)))], ids):
        accepts("--%s --id-delim ' ' %s %s" % (kind, ids, extra), kind, data, sp + extra, fam=[x.split() for x in ids])
        if kind == "vcf":
            crlf = data.replace(b"\n", b"\r\n")
            accepts("same, CRLF", kind, crlf, sp + extra, fam=[x.split() for x in ids])
for kind, data in both([row("0/0 0/1")], ["F A", "F A"]):
    for extra in ([], ["--double-id"]):
        rejects("--%s --id-delim ' ', duplicate last ID %s" % (kind, extra), "FID/IID 'F A'", kind, data, sp + extra)
for kind, data in both([row("0/0 0/1")], ["F A", "F B C"]):
    rejects("--%s --id-delim ' ', two spaces in the last ID" % kind, "Multiple instances", kind, data, sp)

# Sample counts must also be checked when there's no GT field.
for fmt in ["DP", "GTR"]:
    for n in [1, 2, 3, 4]:
        data = vcf_bytes([row("0/1 1/1", pos=1), (2, "w", "A", ["C"], fmt, ["1"] * n)], ST)
        name = "--vcf FORMAT=%s, %d samples instead of 2" % (fmt, n)
        if n == 2:
            accepts(name, "vcf", data, geno=[[1, 2], [None, None]])
        else:
            rejects(name, "fewer tokens" if n < 2 else "more tokens than expected", "vcf", data)

# With --allow-no-samples, genotype columns must not be ignored.
sites = vcf_bytes([row("")], [])
for hdr, extra, ok in [
    ("", "", 1),
    ("", "\tGT", 0),
    ("", "\tGT\t0/1\t1/1", 0),
    ("\tFORMAT", "", 1),
    ("\tFORMAT", "\tGT", 1),
    ("\tFORMAT", "\tGT\t0/1", 0),
    ("\tFORMAT\t", "", 1),
    ("\tFORMAT\t", "\tGT", 1),
    ("\tFORMAT\t", "\tGT\t0/1", 0),
    ("\tFORMAT\t", "\tGT\t0/1\t1/1", 0),
    ("\tFORMAT ", "\tGT\t0/1", 0),
    ("\tS\tT", "\t0/1\t1/1", 0),
    ("\tFORMATS\tT", "\tGT\t0/1", 0),
    ("X", "", 0),
]:
    text = META + COLS[: -len("\tFORMAT\t")] + hdr + "\n1\t1\tv\tA\tC\t.\tPASS\tX=1" + extra + "\n"
    for eoln in ["\n", "\r\n"]:
        name = "--allow-no-samples, header %r, record %r, line ending %r" % (hdr, extra, eoln)
        data = text.replace("\n", eoln).encode()
        if ok:
            accepts(name, "vcf", data, ["--allow-no-samples"], ids=["v"], fam=[])
        else:
            message = "more tokens than expected" if hdr.strip() in ("", "FORMAT") else "header line"
            rejects(name, message, "vcf", data, ["--allow-no-samples"])
for kind, data in both([row("0/0 0/1")], ["S\rX", "T"]) + both([row("0/0 0/1")], ["S", "T\rX"]):
    rejects("--%s carriage return in sample ID" % kind, "Carriage return", kind, data)

# --- Truncated files ---

two = [row("0/1", vid="v1"), row("0/1", vid="v2", pos=2)]
data = vcf_bytes(two, ["S"])
accepts("--vcf .gz", "vcf", gzip.compress(data), ids=["v1", "v2"])
rejects("--vcf .gz without its trailer", "File read failure", "vcf", gzip.compress(data)[:-8])
data = bcf_bytes(two, ["S"])
accepts("--bcf uncompressed", "bcf", data, ids=["v1", "v2"])
rec_len = len(data) - len(bcf_bytes(two[:1], ["S"]))
ends = []
for cut in range(1, rec_len):
    rc, text = run("bcf", data[:-cut])
    ends.append(0 < rc < 128)
check("--bcf cut anywhere in the last record", all(ends), ends)
# Last record is skipped without being fully read.
rejects(
    "--bcf cut in a skipped record",
    "Improperly formatted",
    "bcf",
    bcf_bytes([row("0/1"), row("0/1", "C,G")], ["S"])[:-1],
    ["--biallelic-only", "strict"],
)
rejects("--bcf .gz without its trailer", "File read failure", "bcf", gzip.compress(data)[:-8])
rows = [row("0/1", vid="v%d" % i, pos=i + 1) for i in range(5000)]
for kind, data in both(rows, ["S"]):
    data = gzip.compress(data)
    accepts("--%s .gz, 5000 variants" % kind, kind, data, ids=[r[1] for r in rows])
    rejects("--%s same, without the .gz trailer" % kind, "File read failure", kind, data[:-8])
    rejects("--%s same, cut in half" % kind, "Error: ", kind, data[: len(data) // 2])

# --- FORMAT keys and alleles ---

rows = [row("0/1", vid="base"), row("1", vid="other", fmt="GTR")]
for kind, data in both(rows, ["S"]):
    accepts("--%s FORMAT key starting with GT" % kind, kind, data, geno=[[1], [None]])
    accepts("--%s same, --vcf-require-gt" % kind, kind, data, ["--vcf-require-gt"], ids=["base"])
rows = [row("0/1", ".A"), row("0/2", ".A,G"), row("0/0", "."), row("0/2", "G,.A")]
for kind, data in both(rows[:2] + rows[3:], ["S"]):
    accepts("--%s single breakend ALT" % kind, kind, data, alleles=[[".A", "A"], ["G", "A"], [".A", "A"]])
accepts("--vcf missing ALT", "vcf", vcf_bytes(rows[2:3], ["S"]), alleles=[["0", "A"]], geno=[[0]])
for ref_only in (("A", "."), ("A", "A")):
    # BCF has no ALT entry at all in the first case.
    kinds = ["vcf", "bcf"] if ref_only[1] == "." else ["vcf"]
    for kind in kinds:
        to_data = {"vcf": vcf_bytes, "bcf": bcf_bytes}[kind]
        for flags in ([], ["--biallelic-only"]):
            hflags = flags + ["--vcf-half-call", "missing"]

            def ref_only_data(gt):
                r = row("0/0 " + gt, ref_only[1])
                return to_data([r if kind == "vcf" else r[:3] + ([],) + r[4:]], ST)

            for gt in ["0/1", "1/0", "1|1", "1", "1/.", "./1", "0/0/1"]:
                name = "--%s GT %s, ALT=%s %s" % (kind, gt, ref_only[1], flags)
                rejects(name, "GT", kind, ref_only_data(gt), hflags)
            for gt, geno in [("0/0", 0), ("0", 0), ("./.", None), ("0/.", None)]:
                name = "--%s GT %s, ALT=%s %s" % (kind, gt, ref_only[1], flags)
                accepts(name, kind, ref_only_data(gt), hflags, alleles=[["0", "A"]], geno=[[0, geno]])
accepts(
    "--vcf ALT identical to REF",
    "vcf",
    vcf_bytes([row("0/0", "AT", ref="AT"), row("0/0", "A")], ["S"]),
    alleles=[["0", "AT"], ["0", "A"]],
)
for alts in [".,G", "G,.", ".,.", "C,.,G", ".,.A", many + ",."]:
    for gt in ["0/0 0/0", "0/1 1/1"]:
        for kind, data in both([row(gt, alts)], ST):
            for flags in [[], ["--biallelic-only"]]:
                rejects("--%s ALT=%s, GT %s %s" % (kind, alts, gt, flags), "Missing allele code", kind, data, flags)
for alts in [".", ""]:
    # Explicit missing ALT allele in BCF.
    accepts("--bcf ALT=%r" % alts, "bcf", bcf_bytes([row("0/0 ./.", alts)], ST), alleles=[["0", "A"]], geno=[[0, None]])
    rejects("--bcf ALT=%r, GT 0/1" % alts, "GT", "bcf", bcf_bytes([row("0/0 0/1", alts)], ST))
for gt in ["0/2", "2/0", "2", "10/10", "0/10", "10", "1x", "0/1x", "x", "0/x", "./2", "./10", "2/."]:
    for flags in [[], ["--vcf-half-call", "haploid"]]:
        rejects("--vcf invalid GT %s %s" % (gt, flags[1:]), "GT", "vcf", vcf_bytes([row(gt)], ["S"]), flags)
for gt in ["0/12", "12", "0/1x", "1x", "4294967297", "0/4294967297"]:
    rejects("--vcf invalid GT %s, 11 ALT alleles" % gt, "invalid GT", "vcf", vcf_bytes([row(gt, many)], ["S"]))
# The entire GT must be checked, even if the call would be treated as missing.
for alts, bad in [("C", "2"), ("C,G", "3"), (many, "12")]:
    for tmpl_gt in ["./%s", "%s/.", ".|%s", ".x", "./.x", "./x", "./", "0/1/", "././", "0/1/%s", "./1/%s", "./%s/1", "0/1/1x", "0//1"]:
        gt = tmpl_gt % bad if "%" in tmpl_gt else tmpl_gt
        for flags in [[], ["--vcf-half-call", "missing"], ["--vcf-half-call", "missing", "--biallelic-only"]]:
            rejects(
                "--vcf invalid GT %s, ALT %s %s" % (gt, alts[:5], flags),
                "invalid GT",
                "vcf",
                vcf_bytes([row("0/0 " + gt, alts)], ST),
                flags,
            )
for gt in ["0/3", "3/0", "0/10", "10"]:
    rejects(
        "--vcf --biallelic-only invalid GT " + gt,
        "invalid GT",
        "vcf",
        vcf_bytes([row(gt, "C,G")], ["S"]),
        ["--biallelic-only"],
    )

# Spaces, etc. don't end a GT value.  (row() splits on them.)
for alts in ["C", "C,G", many]:
    for gt in ["0 /1", "1 /0", "0/1 x", "0/1 ", "1 ", "0/ 1", ". /1", "./. ", "0/1\x0b", "0/1/1 ", "1\r/0", "0/1\rx"]:
        for vals in ([gt, "0/0"], ["0/0", gt]):
            for flags in [[], ["--vcf-half-call", "missing", "--biallelic-only"]]:
                rejects(
                    "--vcf GT %r in %s, ALT %s %s" % (gt, vals, alts[:5], flags),
                    "invalid GT",
                    "vcf",
                    vcf_bytes([(1, "v", "A", alts.split(","), "GT", vals)], ST),
                    flags,
                )

    # A carriage return is only valid at the end of the line.
    for gt, geno in [("0/0", 0), ("0", 0), ("./.", None)]:
        for vals, ok in [([gt + "\r", "0/0"], 0), (["0/0", gt + "\r"], 1)]:
            data = vcf_bytes([(1, "v", "A", alts.split(","), "GT", vals)], ST)
            if ok:
                accepts("--vcf GT values %r, ALT %s" % (vals, alts[:5]), "vcf", data, geno=[[0, geno]])
            else:
                rejects("--vcf GT values %r, ALT %s" % (vals, alts[:5]), "invalid GT", "vcf", data)

# --- Filters are applied before --biallelic-only counts ALT alleles ---

for fmt, flag, fail in [("GT:GQ", "--vcf-min-gq", ":1"), ("GT:GP", "--vcf-min-gp", ":0,0,0,0,0,0")]:
    for gt in ["0/2", "2/0", "2", "1/2"]:
        ok = ":30" if fmt == "GT:GQ" else ":0,1,0,0,0,0"
        data = vcf_bytes([row("0/1%s %s%s" % (ok, gt, fail), "C,G", fmt=fmt)], ST)
        accepts(
            "--biallelic-only with %s below %s" % (gt, flag),
            "vcf",
            data,
            ["--biallelic-only", flag, "10" if fmt == "GT:GQ" else "0.5"],
            ids=["v"],
            geno=[[1, None]],
        )

# The GQ filter precedes the half-call check.
for alts in ["C", "C,G", many]:
    a = str(alts.count(",") + 1)
    for gt in [a + "/.", "./" + a]:
        for flags in [[], ["--biallelic-only"]]:
            flags = flags + ["--vcf-min-gq", "10"]
            name = "%s, %s ALT, %s" % (gt, a, flags)
            data = vcf_bytes([row("0/1:30 %s:1" % gt, alts, fmt="GT:GQ")], ST)
            accepts("low-GQ half-call " + name, "vcf", data, flags, geno=[[1, None]])
            data = vcf_bytes([row("0/0:30 %s:30" % gt, alts, fmt="GT:GQ")], ST)
            rejects("high-GQ half-call " + name, "GT half-call", "vcf", data, flags)

# --- Generated variant IDs ---

tmpl = ["--make-bed", "--set-missing-var-ids", "@:#:$1:$2"]


def var_ids(name, alts, ids, flags, ok, positions=None):
    rows = [row("0/1", a, i, pos=p) for a, i, p in zip(alts, ids, positions or [1] * len(ids))]
    if ok is None:
        rejects(name, "Duplicate ID '1:1:A:C'", "vcf", vcf_bytes(rows, ["S"]), tmpl + flags)
    else:
        accepts(name, "vcf", vcf_bytes(rows, ["S"]), tmpl + flags, ids=ok)


var_ids("separated duplicate generated IDs", ["C", "G", "C"], [".", ".", "."], [], None)
var_ids("same, due to truncation", ["CC", "G", "CT"], [".", ".", "."], ["--new-id-max-allele-len", "1"], None)
var_ids("generated ID matches an earlier ID", ["T", "G", "C"], ["1:1:A:C", "x", "."], [], None)
var_ids("generated ID matches a later ID", ["C", "G", "T"], [".", "x", "1:1:A:C"], [], None)
var_ids("generated ID matches an excluded variant", ["C", "CC"], [".", "1:1:A:C"], ["--snps-only"], ["1:1:A:C"])
var_ids("existing duplicate IDs are still allowed", ["C", "G", "T"], ["x", ".", "x"], [], ["x", "1:1:A:G", "x"])
var_ids(
    "same alleles at different positions",
    ["C", "C", "C"],
    [".", ".", "."],
    [],
    ["1:1:A:C", "1:2:A:C", "1:3:A:C"],
    [1, 2, 3],
)
rejects(
    "--set-missing-var-ids template with a space",
    "cannot contain spaces",
    "vcf",
    vcf_bytes([row("0/1")], ["S"]),
    ["--make-bed", "--set-missing-var-ids", "@ #"],
)

# --- GT decoding vs. a separate implementation ---


def model(vals, alt_ct, mode, biallelic):
    """Returns (ALT index, A1 counts), or None if the variant is skipped."""
    calls = []
    for val in vals:
        toks = re.split(r"[/|]", val)
        if len(toks) > 2:
            calls.append(None)
            continue
        if len(toks) == 2 and toks.count(".") == 1:
            if mode == "missing":
                toks = ["."]
            elif mode == "haploid":
                toks.remove(".")
            else:
                toks = [t.replace(".", "0") for t in toks]
        if "." in toks:
            calls.append(None)
        else:
            calls.append([int(t) for t in toks] * (2 // len(toks)))
    counts = [sum(c.count(a) for c in calls if c) for a in range(1, alt_ct + 1)]
    if biallelic and sum(c > 0 for c in counts) > 1:
        return None
    best = counts.index(max(counts)) + 1
    return best, [c.count(best) if c and set(c) <= {0, best} else None for c in calls]


rng = random.Random(1)
sample_ct = 37
samples = ["s%d" % i for i in range(sample_ct)]


def random_gt(alt_ct):
    ploidy = rng.choice([1, 2, 2, 2, 2, 2, 3])
    pool = [".", "0", "0", str(rng.randint(1, alt_ct)), "1"]
    gt = rng.choice(pool)
    for _ in range(ploidy - 1):
        gt += rng.choice("/|") + rng.choice(pool)
    return gt


rows = []
for i in range(600):
    alt_ct = rng.choice([1, 1, 2, 3, 9, 10, 12])
    vals = [random_gt(alt_ct) for _ in samples]
    if i % 3 == 0:
        # Mostly reference, so that some multiallelic variants survive
        # --biallelic-only.
        keep = rng.sample(range(sample_ct), 2)
        vals = [v if j in keep else "0/0" for j, v in enumerate(vals)]
    if i % 5 == 0:
        # no triploids
        vals = [v if len(re.findall("[/|]", v)) < 2 else "0/1" for v in vals]
    alts = ["C" * (j + 1) for j in range(alt_ct)]
    rows.append((i + 1, "v%d" % i, "A", alts, "GT", vals))
inputs = [("vcf", "vcf", vcf_bytes(rows, samples))]
for width in (1, 2, 4):
    # At most 12 GT bytes per sample are supported.
    inputs.append(("bcf int%d" % (8 * width), "bcf", bcf_bytes(rows, samples, width)))
inputs.append(("bcf v2.1 padding", "bcf", bcf_bytes(rows, samples, 1, old_padding=True)))
for mode in ("missing", "haploid", "reference"):
    for biallelic in (False, True):
        expected = []
        for r in rows:
            m = model(r[5], len(r[3]), mode, biallelic)
            if m:
                expected.append((r[1], r[3][m[0] - 1], m[1]))
        if biallelic:
            multi = sum(len(rows[int(e[0][1:])][3]) > 1 for e in expected)
            check("some multiallelic variants are kept", multi > 10, str(multi))
        flags = ["--vcf-half-call", mode, "--double-id"] + (["--biallelic-only"] if biallelic else [])
        for name, kind, data in inputs:
            rc, text = run(kind, data, flags)
            got = [] if rc else [(b[1], b[4], g) for b, g in zip(lines(".bim"), genotypes())]
            bad = [(e, g) for e, g in zip(expected, got) if e != g]
            check(
                "%s, --vcf-half-call %s%s" % (name, mode, ", --biallelic-only" if biallelic else ""),
                got == expected,
                text if rc else "%d vs %d variants, first difference: %s" % (len(expected), len(got), bad[:1]),
            )

for gt in ("0/1/.", "0/./1", "./0/1", "1/./.", "./1/.", "././1", "././.", "0/1/1"):
    for alts in ("C", "C,G", many):
        for kind, data in both([row("0/1 " + gt, alts)], ST):
            for flags in ([], ["--biallelic-only"]):
                accepts("--%s %s is missing %s" % (kind, gt, flags), kind, data, flags, geno=[[1, None]])

for gt in ("1/.", "./1", "1|.", ".|0"):
    for alts in ("C", "C,G", many):
        for kind, data in both([row("0/0 " + gt, alts)], ST):
            for flags in ([], ["--vcf-half-call", "error"], ["--biallelic-only"]):
                rejects("--%s %s is an error %s" % (kind, gt, flags), "GT half-call", kind, data, flags)

sys.exit(failed)

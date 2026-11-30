#!/usr/bin/env python3
"""Independent check of plink2 --vcf/--bcf import of multiallelic dosages.

Usage:
  vcf_multiallelic_dosage_check.py <.vcf> <.pvar> <dumpcalls output>
      <DS | HDS | GP> <hct> <erase> <certainty> [float32]

<DS | HDS | GP> is the 'dosage=' field (GP-force is GP).  <hct> and <erase>
are plink2's integer --hard-call-threshold / --dosage-erase-threshold values
(16384ths of a copy; import defaults 1638 and 0), and <certainty> the
--import-dosage-certainty value as given (0 if unused).  'float32' rounds
every dosage value to single precision first, as BCF stores them.  Only
multiallelic variants' genotypes are checked (biallelic ones go through the
older code path); every variant's .pvar alleles must match the VCF.  GT
fields must not contain half-calls or polyploid calls.

Expected stored record for each sample, per the plink2 definitions:
  * The dosage comes from HDS when dosage=HDS and the sample has one (K-1
    values: haploid; 2(K-1): diploid, the first haplotype's ALT dosages then
    the second's), else from the dosage field: DS, K-1 ALT dosages on a 0..2
    scale (0..1 if GT is haploid); GP, genotype probabilities (K(K+1)/2 in
    colex order, or K if GT is haploid), normalized by their sum.  The REF
    dosage is the remainder; an ALT sum may exceed the maximum by at most
    0.005 per ALT allele (REF is then 0).
  * --import-dosage-certainty: the sample is missing (GT ignored) unless the
    largest GP value (raw), or for DS/HDS the largest genotype probability of
    the maximal-heterozygosity distribution (haploid: largest allele dosage),
    exceeds the threshold.  An all-zero GP is always missing.
  * Dosages are scaled to 32768 per sample (diploid HDS: each haplotype to
    16384, u = h1 + h2, d = h1 - h2); each ALT value is rounded to the
    nearest integer (ties up) and REF gets the remainder, unless the rounded
    ALT values exceed the total, in which case the values are rescaled to the
    total and largest-remainder rounding (ties to the lower allele index) is
    used.  Computed exactly from the
    decimal text; samples whose rounding is within 1e-6 of a tie are skipped
    (plink2 uses doubles).
  * For a DS/GP dosage with a phased heterozygous GT a|b, a dosage-phase
    value is synthesized: with x and y the dosages of a and b (both
    nonzero), the left allele's haplotype difference is +min(x, y), the right
    one's -min(x, y), and every other allele's 0.
  * Hardcall, phase, and erase rules as in bgen_multiallelic_import_check.py.
  * Samples without a dosage keep their GT call (phase included).
"""

import struct
import sys
from fractions import Fraction

TOL = Fraction(5, 1000)


class Ambiguous(Exception):
    pass


def fail(msg):
    sys.exit("vcf_multiallelic_dosage_check: " + msg)


def to_val(s, use_f32):
    if use_f32:
        return Fraction(struct.unpack("<f", struct.pack("<f", float(s)))[0])
    return Fraction(s)


def lr_round(vals, target):
    # vals: Fractions summing to target
    q = [int(v) for v in vals]  # nonnegative, so int() floors
    rems = [v - qi for v, qi in zip(vals, q)]
    deficit = target - sum(q)
    order = sorted(range(len(vals)), key=lambda i: (-rems[i], i))
    if 0 < deficit < len(vals):
        if abs(rems[order[deficit - 1]] - rems[order[deficit]]) < Fraction(1, 10 ** 6):
            raise Ambiguous()
    for i in range(len(vals)):
        if (rems[i] < Fraction(1, 10 ** 6)) or (rems[i] > 1 - Fraction(1, 10 ** 6)):
            if rems[i] != 0:
                raise Ambiguous()
    for i in order[:deficit]:
        q[i] += 1
    return q


def round_alts(vals, target):
    # ALT entries (vals[1:]) to the nearest integer, ties up; REF (vals[0])
    # gets the remainder.  Falls back to largest-remainder rounding if the
    # rounded ALT values exceed target.
    out = [0] * len(vals)
    for i in range(1, len(vals)):
        frac = vals[i] - int(vals[i])
        if abs(frac - Fraction(1, 2)) < Fraction(1, 10 ** 6):
            raise Ambiguous()
        out[i] = int(vals[i] + Fraction(1, 2))
    if sum(out) <= target:
        out[0] = target - sum(out)
        return out
    tot = sum(vals)
    return lr_round([v * target / tot for v in vals], target)


def max_het_prob(copies):
    xs = sorted([x for x in copies if x > 0], reverse=True)
    h1, h2, cap = [], [], Fraction(1)
    for x in xs:
        take = min(x, cap)
        h1.append(take)
        h2.append(x - take)
        cap -= take
    best = Fraction(0)
    for i in range(len(xs)):
        best = max(best, h1[i] * h2[i])
        for j in range(i + 1, len(xs)):
            best = max(best, h1[i] * h2[j] + h1[j] * h2[i])
    return best


def certain_enough(prob, cert):
    if cert == 0:
        return True
    if abs(prob - cert) < Fraction(1, 10 ** 9):
        raise Ambiguous()
    return prob > cert


def alt_vector(vals, vmax, k):
    # returns copies (REF first) summing to vmax, or None if invalid
    if any(v > vmax for v in vals):
        return None
    s = sum(vals)
    if s > vmax + TOL * (k - 1):
        return None
    if abs(s - vmax) < Fraction(1, 10 ** 9) and s != vmax:
        raise Ambiguous()
    if s <= vmax:
        return [vmax - s] + list(vals)
    # overshoot: REF 0, ALT values unscaled (round_alts rescales if needed)
    return [Fraction(0)] + list(vals)


def parse_gt(gt, k):
    # returns (a1, a2, phased, phaseinfo, haploid); a1 None if missing
    sep = "|" if "|" in gt else ("/" if "/" in gt else None)
    if sep is None:
        if gt == ".":
            return None, None, 0, 0, True
        a = int(gt)
        return a, a, 0, 0, True
    left, right = gt.split(sep)
    if left == "." or right == ".":
        return None, None, 0, 0, False
    left = int(left)
    right = int(right)
    a1, a2 = min(left, right), max(left, right)
    phased = (sep == "|") and (a1 != a2)
    return a1, a2, int(phased), int(phased and left > right), False


def gt_split(u, gt_info):
    # dosage-phase synthesized from a phased heterozygous GT a|b for a DS/GP
    # dosage: the left allele gets +min(x, y), the right one -min(x, y)
    a1, a2, phased, phaseinfo = gt_info
    if (not phased) or (not u[a1]) or (not u[a2]):
        return None
    m = min(u[a1], u[a2])
    d = [0] * len(u)
    left, right = (a2, a1) if phaseinfo else (a1, a2)
    d[left] = m
    d[right] = -m
    return d


def phased_erase_dist(u, d):
    """sum_{j,i} |x_ji - 16384 * r_ji| minimized over valid hardcall targets,
    where x_1 = u + d and x_2 = u - d are the doubled haplotype dosages (32768
    = one copy), each r_j sums to 2, and r_1 + r_2 is even for every allele
    (brute force over all pairs).  Targets using an allele with x = 0 on
    both haplotypes cost >= 32768 > 4 * erase, so only the other alleles are
    enumerated."""
    present = [i for i in range(len(u)) if u[i] or d[i]]
    u = [u[i] for i in present]
    d = [d[i] for i in present]
    k = len(u)
    targets = []
    for a in range(k):
        for b in range(a, k):
            r = [0] * k
            r[a] += 1
            r[b] += 1
            targets.append(r)
    best = None
    for r1 in targets:
        for r2 in targets:
            if any((r1[i] + r2[i]) % 2 for i in range(k)):
                continue
            dist = sum(abs(u[i] + d[i] - 16384 * r1[i]) + abs(u[i] - d[i] - 16384 * r2[i]) for i in range(k))
            if (best is None) or (dist < best):
                best = dist
    return best

def expected_token(u, d, hct, erase):
    k = len(u)
    r = [(x + 8192) // 16384 for x in u]
    err = sum(abs(u[i] - 16384 * r[i]) for i in range(k))
    phased = None
    if (sum(r) != 2) or (err > 2 * hct):
        a = b = None
    else:
        alleles = [i for i in range(k) for _ in range(r[i])]
        a, b = alleles
        if (d is not None) and (a != b):
            diff = d[b] - d[a]
            if abs(diff) > 16384:
                phased = (b, a) if diff > 0 else (a, b)
    if d is None:
        erased = err <= 2 * erase
    else:
        erased = phased_erase_dist(u, d) <= 4 * erase
    if a is None:
        call = "."
    elif phased:
        call = "%d|%d" % phased
    else:
        call = "%d/%d" % (a, b)
    if erased:
        return call
    tok = call + "=" + ",".join(str(x) for x in u)
    if d is not None:
        tok += "~" + ",".join(str(x) for x in d)
    return tok


def sample_expected(entry, fields, k, mode, hct, erase, cert, use_f32):
    subs = entry.split(":")
    sub = {fields[i]: (subs[i] if i < len(subs) else ".") for i in range(len(fields))}
    gt_info = (None, None, 0, 0)
    haploid = False
    if "GT" in sub:
        a1, a2, ph, pinfo, haploid = parse_gt(sub["GT"], k)
        gt_info = (a1, a2, ph, pinfo)

    def gt_token():
        if gt_info[0] is None:
            return "."
        if gt_info[2]:
            left, right = (gt_info[1], gt_info[0]) if gt_info[3] else (gt_info[0], gt_info[1])
            return "%d|%d" % (left, right)
        return "%d/%d" % (gt_info[0], gt_info[1])

    def missing_field(s):
        # as in plink2's biallelic code: '?', or '.' not followed by a digit
        # (so ".,." is missing)
        return (s == "") or (s[0] == "?") or ((s[0] == ".") and not s[1:2].isdigit())

    if mode == "HDS" and "HDS" in sub and not missing_field(sub["HDS"]):
        vals = [to_val(x, use_f32) for x in sub["HDS"].split(",")]
        if len(vals) == k - 1:
            copies = alt_vector(vals, Fraction(1), k)
            if copies is None:
                return "INVALID"
            if not certain_enough(max(copies), cert):
                return "."
            # haploid HDS: scaled to 32768 directly
            u = round_alts([c * 32768 for c in copies], 32768)
            return expected_token(u, None, hct, erase)
        if len(vals) != 2 * (k - 1):
            return "INVALID"
        haps = [alt_vector(vals[:k - 1], Fraction(1), k), alt_vector(vals[k - 1:], Fraction(1), k)]
        if None in haps:
            return "INVALID"
        if not certain_enough(max_het_prob([haps[0][i] + haps[1][i] for i in range(k)]), cert):
            return "."
        h1 = round_alts([c * 16384 for c in haps[0]], 16384)
        h2 = round_alts([c * 16384 for c in haps[1]], 16384)
        u = [h1[i] + h2[i] for i in range(k)]
        d = [h1[i] - h2[i] for i in range(k)] if h1 != h2 else None
        return expected_token(u, d, hct, erase)
    key = "GP" if mode == "GP" else "DS"
    if key not in sub or missing_field(sub[key]):
        return gt_token()
    vals = [to_val(x, use_f32) for x in sub[key].split(",")]
    if key == "GP":
        if len(vals) != (k if haploid else k * (k + 1) // 2):
            return "INVALID"
        if max(vals) <= cert or max(vals) == 0:
            if cert and abs(max(vals) - cert) < Fraction(1, 10 ** 9):
                raise Ambiguous()
            return "."
        denom = sum(vals)
        if haploid:
            scaled = [v * 32768 / denom for v in vals]
        else:
            scaled = [Fraction(0)] * k
            g = 0
            for b in range(k):
                for a in range(b + 1):
                    scaled[a] += vals[g] * 16384 / denom
                    scaled[b] += vals[g] * 16384 / denom
                    g += 1
        u = round_alts(scaled, 32768)
        return expected_token(u, gt_split(u, gt_info), hct, erase)
    if len(vals) != k - 1:
        return "INVALID"
    vmax = Fraction(1) if haploid else Fraction(2)
    copies = alt_vector(vals, vmax, k)
    if copies is None:
        return "INVALID"
    prob = max(copies) if haploid else max_het_prob(copies)
    if not certain_enough(prob, cert):
        return "."
    u = round_alts([c * 32768 / vmax for c in copies], 32768)
    return expected_token(u, gt_split(u, gt_info), hct, erase)


def main():
    vcf_fname, pvar_fname, calls_fname, mode, hct, erase, cert = sys.argv[1:8]
    use_f32 = (len(sys.argv) > 8) and (sys.argv[8] == "float32")
    hct = int(hct)
    erase = int(erase)
    # plink2 shrinks the --import-dosage-certainty value by 2^-44 relative
    cert = Fraction(float(cert)) * (1 - Fraction(1, 2 ** 44))
    if mode == "GP-force":
        mode = "GP"
    pvar_alleles = {}
    for line in open(pvar_fname):
        if not line.startswith("#"):
            f = line.rstrip("\n").split("\t")
            pvar_alleles[f[2]] = f[3:5]
    calls = {}
    for line in open(calls_fname):
        f = line.rstrip("\n").split("\t")
        calls[f[0]] = f[2:]
    stats = {"variants": 0, "samples": 0, "dosages": 0, "dphases": 0, "phased": 0, "missing": 0, "skipped": 0}
    for line in open(vcf_fname):
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        varid = f[2]
        if pvar_alleles.get(varid) != [f[3], f[4]]:
            fail(varid + ": .pvar alleles mismatch")
        k = 1 + len(f[4].split(","))
        if k == 2:
            continue
        fields = f[8].split(":")
        got = calls[varid]
        for sidx, entry in enumerate(f[9:]):
            try:
                expected = sample_expected(entry, fields, k, mode, hct, erase, cert, use_f32)
            except Ambiguous:
                stats["skipped"] += 1
                continue
            if expected == "INVALID":
                fail("%s sample %d: generator produced invalid input %s" % (varid, sidx, entry))
            if got[sidx] != expected:
                fail("%s sample %d (%s): got %s, expected %s" % (varid, sidx, entry, got[sidx], expected))
            stats["samples"] += 1
            stats["dosages"] += ("=" in expected)
            stats["dphases"] += ("~" in expected)
            stats["phased"] += ("|" in expected)
            stats["missing"] += expected.startswith(".")
        stats["variants"] += 1
    if not stats["variants"]:
        fail("no multiallelic variants checked")
    if stats["skipped"] * 20 > stats["samples"]:
        fail("too many ambiguous samples skipped")
    print("vcf_multiallelic_dosage_check: %s ok (%s)" % (vcf_fname, ", ".join("%d %s" % (stats[key], key) for key in ("variants", "samples", "dosages", "dphases", "phased", "missing", "skipped"))))


if __name__ == "__main__":
    main()

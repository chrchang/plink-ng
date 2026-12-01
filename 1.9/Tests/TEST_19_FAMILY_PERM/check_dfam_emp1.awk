# Checks a --dfam mperm= report against the exact permutation distribution,
# for data where only parents have missing calls (so every permuted cluster's
# case count among genotyped members, and hence the denominator, is fixed).
#
# Each replicate flips each nuclear family's transmissions (where both
# parents are genotyped and at least one is heterozygous) with probability
# 1/2, and draws a uniformly random set of cases within each sibship-type
# cluster (a family with both affected and unaffected children whose parents
# aren't informative, or a parentless sibship) and within the unrelated
# cluster.  So twice the numerator is a sum of independent terms:
#   +/- [2 * case A1 count - case count * parental A1 count]  (families)
#   2 * (A1 count among K random members - expected value)     (clusters)
# whose exact distribution is computed by convolution (multivariate
# hypergeometric for the clusters).  EMP1 must match
#   P(|S| > |S_obs|) + P(|S| == |S_obs|) / 2
# within z standard errors, and the CHISQ column must match.
#
# Usage: awk -v n=<perms> -v z=<tol> [-v no_unrel=1] -f check_dfam_emp1.awk
#          x.struct x.raw x.dfam.mperm
# (x.struct from make_dfam.awk; x.raw from --recode A.)

function choose(a, b,    r, i) {
    if ((b < 0) || (b > a)) {
        return 0
    }
    r = 1
    for (i = 1; i <= b; ++i) r = r * (a - b + i) / i
    return r
}

function absval(x) {
    return (x < 0)? -x : x
}

# Adds a label-permuted cluster (members in mem[1..mem_ct]) to the current
# variant's terms.
function add_cluster(is_unrel,    i, g, cases, case_a1, n0, n1, n2, t, cp, ctrl, cc, e, v, a1, k0, k1, k2, tot) {
    cases = 0
    case_a1 = 0
    n0 = 0
    n1 = 0
    n2 = 0
    for (i = 1; i <= mem_ct; ++i) {
        g = geno[mem[i], j]
        if (g == "NA") {
            print "unexpected missing call in a cluster"
            bad = 1
            return
        }
        if (g == 2) ++n2
        else if (g == 1) ++n1
        else ++n0
        if (ph[mem[i]] == 2) {
            ++cases
            case_a1 += g
        }
    }
    t = mem_ct
    if ((cases == 0) || (cases == t) || ((n2 == 0) && (n1 == 0)) || (n1 == t) || (n2 == t)) {
        return
    }
    cp = cases / t
    ctrl = t - cases
    if (is_unrel) {
        a1 = 2 * n2 + n1
        e = cp * a1
        v = e * (2 * t - a1) * ctrl / (t * (2 * t - 1))
    } else {
        cc = cp * ctrl / (t * (t - 1))
        e = 2 * cp * n2 + cp * n1
        v = 4 * (cc * n2 * (t - n2) - cc * n2 * n1) + cc * n1 * (t - n1)
    }
    s_obs += 2 * case_a1
    shift += 2 * e
    denom += v
    # convolve with the distribution of 2 * (A1 count among the cases)
    tot = choose(t, cases)
    split("", ndist)
    for (k2 = 0; (k2 <= n2) && (k2 <= cases); ++k2) {
        for (k1 = 0; (k1 <= n1) && (k1 + k2 <= cases); ++k1) {
            k0 = cases - k1 - k2
            if (k0 > n0) continue
            w = choose(n2, k2) * choose(n1, k1) * choose(n0, k0) / tot
            c = 2 * (2 * k2 + k1)
            for (x in dist) ndist[x + c] += dist[x] * w
        }
    }
    split("", dist)
    for (x in ndist) dist[x] = ndist[x]
}

FILENAME == ARGV[1] {
    units[++unit_ct] = $0
    next
}

FILENAME == ARGV[2] {
    if (FNR == 1) {
        n_var = NF - 6
        next
    }
    ph[$2] = $6
    for (jj = 1; jj <= n_var; ++jj) geno[$2, jj] = $(jj + 6)
    next
}

FNR == 1 {
    next
}

{
    j = FNR - 1
    split("", dist)
    dist[0] = 1
    s_obs = 0
    shift = 0
    denom = 0
    unrel_ct = 0
    for (u = 1; u <= unit_ct; ++u) {
        nf = split(units[u], fld, " ")
        if (fld[1] == "U") {
            unrel[++unrel_ct] = fld[2]
            continue
        }
        if (fld[1] == "S") {
            mem_ct = 0
            for (i = 2; i <= nf; ++i) mem[++mem_ct] = fld[i]
            add_cluster(0)
            continue
        }
        # nuclear family
        case_ct = 0
        for (i = 4; i <= nf; ++i) case_ct += (ph[fld[i]] == 2)
        if (!case_ct) continue
        gp = geno[fld[2], j]
        gm = geno[fld[3], j]
        if ((gp != "NA") && (gm != "NA") && ((gp == 1) || (gm == 1))) {
            d = 0
            n_obs = 0
            for (i = 4; i <= nf; ++i) {
                if ((ph[fld[i]] != 2) || (geno[fld[i], j] == "NA")) continue
                d += 2 * geno[fld[i], j] - (gp + gm)
                ++n_obs
            }
            s_obs += d
            denom += 0.25 * ((gp == 1) + (gm == 1)) * n_obs
            if (d) {
                split("", ndist)
                for (x in dist) {
                    ndist[x + d] += 0.5 * dist[x]
                    ndist[x - d] += 0.5 * dist[x]
                }
                split("", dist)
                for (x in ndist) dist[x] = ndist[x]
            }
        } else if (case_ct < nf - 3) {
            mem_ct = 0
            for (i = 4; i <= nf; ++i) mem[++mem_ct] = fld[i]
            add_cluster(0)
        }
    }
    if (!no_unrel) {
        mem_ct = 0
        for (i = 1; i <= unrel_ct; ++i) mem[++mem_ct] = unrel[i]
        add_cluster(1)
    }
    if (denom == 0) {
        if ($3 != "NA") {
            print "expected NA:", $0
            bad = 1
        }
        next
    }
    chisq = (s_obs - shift) ^ 2 / (4 * denom)
    if ((chisq - $3) ^ 2 > 1e-6 * (chisq * chisq + 1e-6)) {
        print "CHISQ mismatch:", $0, "expected", chisq
        bad = 1
    }
    t_obs = absval(s_obs - shift)
    p = 0
    for (x in dist) {
        # array keys are strings; force numeric comparisons
        a = absval(x + 0 - shift)
        if (a > t_obs + 1e-7) {
            p += dist[x]
        } else if (a >= t_obs - 1e-7) {
            p += 0.5 * dist[x]
        }
    }
    expect = (p * n + 1) / (n + 1)
    var = p * (1 - p)
    if (var < 1 / n) {
        var = 1 / n
    }
    tol = z * sqrt(var / n) + 1e-4 * expect
    if (($4 - expect) ^ 2 > tol * tol) {
        print "EMP1 mismatch:", $0, "exact", p, "expected", expect
        bad = 1
    }
    ++rows
}

END {
    if (rows != n_var) {
        print "expected", n_var, "valid report rows, found", rows + 0
        bad = 1
    }
    exit bad
}

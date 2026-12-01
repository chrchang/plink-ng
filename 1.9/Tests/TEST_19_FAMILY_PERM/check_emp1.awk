# Checks a --tdt mperm= report against the exact permutation distribution.
#
# Each permutation flips every family's transmissions with probability 1/2
# (and, independently, swaps each discordant parent pair's phenotypes), so
# the permuted statistic's numerator is a sum of independently sign-flipped
# per-family contributions.  Its exact distribution is computed here by
# convolution, giving the exact permutation p-value
#   P(|S| > |S_obs|) + P(|S| == |S_obs|) / 2
# (PLINK 1.9 counts ties as half), which the report's Monte Carlo EMP1 must
# match within z standard errors.  The CHISQ column is checked too.
#
# Per-family contributions are recomputed from allele counts, independently
# of plink's lookup tables:
#   TDT:      sum over genotyped affected children with both parents
#             genotyped and at least one heterozygous parent, of
#             [# het parents] - 2 * [# A1 alleles transmitted by het parents]
#   parenTDT: [control parent's A1 count] - [case parent's A1 count], for
#             discordant parent pairs with both parents genotyped
# The denominators are the TDT observation count and the sum of squared
# parenTDT contributions.
#
# Usage: awk -v mode={basic|par|com} -v n=<perms> -v z=<tolerance>
#          -f check_emp1.awk x.raw x.tdt.mperm
# (x.raw from --recode A, so genotypes are A1 allele counts.)

FNR == NR {
    if (FNR == 1) {
        n_var = NF - 6
        next
    }
    id = $1 " " $2
    pat[id] = $1 " " $3
    mat[id] = $1 " " $4
    ph[id] = $6
    for (j = 1; j <= n_var; ++j) g[id, j] = $(j + 6)
    ids[++n_id] = id
    next
}

FNR == 1 {
    # assemble nuclear families from the .raw
    for (i = 1; i <= n_id; ++i) {
        id = ids[i]
        if (!((pat[id] in ph) && (mat[id] in ph))) {
            continue
        }
        key = pat[id] SUBSEP mat[id]
        if (!(key in fam_idx)) {
            fam_idx[key] = ++n_fam
            fpat[n_fam] = pat[id]
            fmat[n_fam] = mat[id]
            kid_ct[n_fam] = 0
        }
        f = fam_idx[key]
        if (ph[id] == 2) {
            kids[f, ++kid_ct[f]] = id
        }
    }
    for (f = 1; f <= n_fam; ++f) {
        pp = ph[fpat[f]]
        mp = ph[fmat[f]]
        disc[f] = ((pp == 1) || (pp == 2)) && ((mp == 1) || (mp == 2)) && (pp != mp)
        if (disc[f]) {
            case_par[f] = (pp == 2)? fpat[f] : fmat[f]
            ctrl_par[f] = (pp == 2)? fmat[f] : fpat[f]
        }
    }
    row = 0
    bad = 0
    next
}

{
    ++row
    j = row
    n_term = 0
    obs_ct = 0
    tdt_sum = 0
    par_sum = 0
    par_denom = 0
    for (f = 1; f <= n_fam; ++f) {
        gp = g[fpat[f], j]
        gm = g[fmat[f], j]
        if (disc[f] && (gp != "NA") && (gm != "NA")) {
            w = g[ctrl_par[f], j] - g[case_par[f], j]
            par_sum += w
            par_denom += w * w
            if ((mode != "basic") && w) {
                term[++n_term] = w
            }
        }
        if ((gp == "NA") || (gm == "NA") || ((gp != 1) && (gm != 1))) {
            continue
        }
        d = 0
        for (k = 1; k <= kid_ct[f]; ++k) {
            gk = g[kids[f, k], j]
            if (gk == "NA") {
                continue
            }
            het_ct = (gp == 1) + (gm == 1)
            a1_trans = gk - ((gp == 1)? 0 : gp / 2) - ((gm == 1)? 0 : gm / 2)
            obs_ct += het_ct
            d += het_ct - 2 * a1_trans
        }
        tdt_sum += d
        if ((mode != "par") && d) {
            term[++n_term] = d
        }
    }
    if (mode == "basic") {
        s_obs = tdt_sum
        denom = obs_ct
    } else if (mode == "par") {
        s_obs = par_sum
        denom = par_denom
    } else {
        s_obs = tdt_sum + par_sum
        denom = obs_ct + par_denom
    }
    if (denom == 0) {
        if ($3 != "NA") {
            print "expected NA:", $0
            bad = 1
        }
        next
    }
    chisq = s_obs * s_obs / denom
    if ((chisq - $3) ^ 2 > 1e-6 * (chisq * chisq + 1e-6)) {
        print "CHISQ mismatch:", $0, "expected", chisq
        bad = 1
    }
    # exact distribution of sum(+/- term[t])
    split("", dist)
    dist[0] = 1
    for (t = 1; t <= n_term; ++t) {
        split("", ndist)
        c = term[t]
        for (v in dist) {
            ndist[v + c] += 0.5 * dist[v]
            ndist[v - c] += 0.5 * dist[v]
        }
        split("", dist)
        for (v in ndist) dist[v] = ndist[v]
    }
    a_obs = (s_obs < 0)? -s_obs : s_obs
    p = 0
    for (v in dist) {
        # array keys are strings; force numeric comparisons
        a = v + 0
        if (a < 0) {
            a = -a
        }
        if (a > a_obs) {
            p += dist[v]
        } else if (a == a_obs) {
            p += 0.5 * dist[v]
        }
    }
    expect = (p * n + 1) / (n + 1)
    var = p * (1 - p)
    if (var < 1 / n) {
        var = 1 / n
    }
    tol = z * sqrt(var / n) + 1e-4 * expect
    diff = $4 - expect
    if (diff * diff > tol * tol) {
        print "EMP1 mismatch:", $0, "exact", p, "expected", expect
        bad = 1
    }
}

END {
    if (row != n_var) {
        print "expected", n_var, "report rows, found", row
        bad = 1
    }
    exit bad
}

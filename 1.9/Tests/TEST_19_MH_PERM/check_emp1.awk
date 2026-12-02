# Compares --mh mperm= EMP1 values against the exact within-cluster
# permutation distribution of the CMH statistic, for autosomal data without
# missing calls.  (Then each cluster's case allele count is fixed, so the
# statistic is a function of the total case A1 count S, whose exact
# distribution is the convolution of the per-cluster distributions of the A1
# count of a uniformly random case subset.)
#
# Usage: awk -v n=<perm ct> -v z=<tolerance in SEs> -f check_emp1.awk
#   <cluster file> <.raw file> <.cmh.mperm file>
# Exits nonzero if any EMP1 is more than z standard errors away from its
# expected value.  1.9 counts ties as half a success, so
#   E[EMP1] = (n * (2 * P(T > t) + P(T = t)) + 2) / (2 * (n + 1)).

FILENAME == ARGV[1] {
    clus[$1 " " $2] = $3
    next
}

FILENAME == ARGV[2] {
    if (FNR == 1) {
        n_var = NF - 6
        next
    }
    s = FNR - 1
    c = clus[$1 " " $2]
    if (!(c in cidx)) {
        cidx[c] = ++n_clus
    }
    k = cidx[c]
    memb_ct[k]++
    memb[k, memb_ct[k]] = s
    is_case[s] = ($6 == 2)
    for (j = 1; j <= n_var; ++j) {
        g[s, j] = $(6 + j)
    }
    next
}

FNR > 1 {
    exp_emp1[$2] = $3
    var_line[FNR - 1] = $2
}

function abs(x) {
    return (x < 0)? -x : x
}

END {
    bad = 0
    for (j = 1; j <= n_var; ++j) {
        # dist[s]: probability that the total case A1 count is s
        delete dist
        dist[0] = 1
        dist_max = 0
        e_tot = 0
        s_obs = 0
        v_tot = 0
        for (k = 1; k <= n_clus; ++k) {
            m = memb_ct[k]
            case_ct = 0
            a1 = 0
            case_a1 = 0
            for (i = 1; i <= m; ++i) {
                s = memb[k, i]
                case_ct += is_case[s]
                a1 += g[s, j]
                if (is_case[s]) {
                    case_a1 += g[s, j]
                }
            }
            tot = 2 * m
            if ((case_ct == 0) || (case_ct == m) || (a1 == 0) || (a1 == tot)) {
                continue
            }
            s_obs += case_a1
            e_tot += 2 * case_ct * a1 / tot
            v_tot += (2 * case_ct) * (tot - 2 * case_ct) * a1 * (tot - a1) / (tot * tot * (tot - 1))
            # cnt[c, x]: number of size-c subsets of the members seen so far
            # with A1 count x
            delete cnt
            cnt[0, 0] = 1
            for (i = 1; i <= m; ++i) {
                gi = g[memb[k, i], j]
                cmax = (i < case_ct)? i : case_ct
                for (cc = cmax; cc >= 1; --cc) {
                    for (x = 2 * cc; x >= gi; --x) {
                        if (((cc - 1, x - gi) in cnt)) {
                            cnt[cc, x] += cnt[cc - 1, x - gi]
                        }
                    }
                }
            }
            total = 0
            for (x = 0; x <= 2 * case_ct; ++x) {
                if ((case_ct, x) in cnt) {
                    total += cnt[case_ct, x]
                }
            }
            delete newdist
            for (y = 0; y <= dist_max; ++y) {
                if (!(y in dist)) {
                    continue
                }
                for (x = 0; x <= 2 * case_ct; ++x) {
                    if ((case_ct, x) in cnt) {
                        newdist[y + x] += dist[y] * cnt[case_ct, x] / total
                    }
                }
            }
            dist_max += 2 * case_ct
            delete dist
            for (y in newdist) {
                dist[y] = newdist[y]
            }
        }
        name = var_line[j]
        if (v_tot == 0) {
            if (exp_emp1[name] != "NA") {
                print name ": expected NA, got " exp_emp1[name]
                bad = 1
            }
            continue
        }
        d_obs = abs(s_obs - e_tot)
        p_gt = 0
        p_eq = 0
        for (y in dist) {
            d = abs(y - e_tot)
            if (abs(d - d_obs) < 1e-7) {
                p_eq += dist[y]
            } else if (d > d_obs) {
                p_gt += dist[y]
            }
        }
        mean = (n * (2 * p_gt + p_eq) + 2) / (2 * (n + 1))
        var1 = 4 * p_gt + p_eq - (2 * p_gt + p_eq) ^ 2
        se = sqrt(n * var1) / (2 * (n + 1))
        dev = abs(exp_emp1[name] - mean)
        status = (dev > z * se + 1e-9)? "  ** OUT OF RANGE **" : ""
        printf("%s: EMP1 %s, exact expectation %.5g (se %.3g)%s\n", name, exp_emp1[name], mean, se, status)
        if (status != "") {
            bad = 1
        }
    }
    exit bad
}

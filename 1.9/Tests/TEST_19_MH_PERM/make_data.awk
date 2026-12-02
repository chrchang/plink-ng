# Generates a case/control .ped/.map/cluster file for --mh/--bd permutation
# tests.
#
# Clusters: n_small matched sets of 2-6 members, plus two large clusters (70
# and 130 members) so that both the packed small-cluster layout and the
# multi-word layout are exercised.  A1 frequencies differ between clusters,
# and so does the case fraction, so stratification matters.
#
# Variables: n_small, n_auto (autosomal variants), n_x, n_y, n_mt, miss
# (per-call missing rate), het_hap (rate of heterozygous haploid calls on
# chrX/chrY), seed, prefix (output file prefix).
# Variants 3 and 4 are identical, and variant 5 is variant 3 with the alleles
# swapped; variant 6 carries a planted effect.

function rbin(p) { return (rand() < p) }

function draw_geno(p, ploidy,   a, b) {
    # returns 0 = A1/A1, 1 = A1/A2, 2 = A2/A2, -1 = missing
    if (rbin(miss)) {
        return -1
    }
    if (ploidy == 1) {
        if (rbin(het_hap)) {
            return 1
        }
        return rbin(p)? 0 : 2
    }
    a = rbin(p)
    b = rbin(p)
    return (a && b)? 0 : ((a || b)? 1 : 2)
}

function code(g, a1, a2) {
    if (g == -1) {
        return "0 0"
    }
    if (g == 0) {
        return a1 " " a1
    }
    if (g == 1) {
        return a1 " " a2
    }
    return a2 " " a2
}

BEGIN {
    srand(seed)
    n = 0
    for (c = 1; c <= n_small + 2; ++c) {
        if (c == n_small + 1) {
            sz = 70
        } else if (c == n_small + 2) {
            sz = 130
        } else {
            sz = 2 + int(rand() * 5)
        }
        cfreq[c] = 0.15 + 0.6 * rand()
        case_frac = 0.2 + 0.6 * rand()
        ncase = 0
        for (i = 1; i <= sz; ++i) {
            ++n
            clus[n] = c
            sex[n] = 1 + rbin(0.5)
            aff[n] = 1 + rbin(case_frac)
            ncase += (aff[n] == 2)
            first[c] = (i == 1)? n : first[c]
        }
        # guarantee at least one case and one control
        if (ncase == 0) {
            aff[n] = 2
        } else if (ncase == sz) {
            aff[n] = 1
        }
    }
    n_var = n_auto + n_x + n_y + n_mt
    for (j = 1; j <= n_var; ++j) {
        if (j <= n_auto) {
            chr[j] = 1
        } else if (j <= n_auto + n_x) {
            chr[j] = 23
        } else if (j <= n_auto + n_x + n_y) {
            chr[j] = 24
        } else {
            chr[j] = 26
        }
        shift[j] = 0.3 * (rand() - 0.5)
    }
    for (s = 1; s <= n; ++s) {
        line = "F" s " I" s " 0 0 " sex[s] " " aff[s]
        for (j = 1; j <= n_var; ++j) {
            if ((j == 4) && (n_auto >= 5)) {
                g = g3
            } else if ((j == 5) && (n_auto >= 5)) {
                g = (g3 == -1)? -1 : (2 - g3)
            } else {
                p = cfreq[clus[s]] + shift[j]
                if ((j == 6) && (aff[s] == 2)) {
                    p += 0.25
                }
                p = (p < 0.02)? 0.02 : ((p > 0.98)? 0.98 : p)
                ploidy = 2
                if ((chr[j] == 26) || ((chr[j] == 23) && (sex[s] == 1))) {
                    ploidy = 1
                } else if (chr[j] == 24) {
                    ploidy = (sex[s] == 1)? 1 : 0
                }
                if (ploidy == 0) {
                    g = -1
                } else {
                    g = draw_geno(p, ploidy)
                }
                if (j == 3) {
                    g3 = g
                }
            }
            line = line " " code(g, "A", "C")
        }
        print line > (prefix ".ped")
        print "F" s, "I" s, "c" clus[s] > (prefix ".clst")
    }
    for (j = 1; j <= n_var; ++j) {
        print chr[j], "v" j, 0, 1000 * j > (prefix ".map")
    }
}

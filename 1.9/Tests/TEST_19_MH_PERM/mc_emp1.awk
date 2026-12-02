# Independent Monte Carlo reference for --mh permutation EMP1 values, for
# data with missing calls and chrX/chrY/chrM variants: shuffles case/control
# labels within clusters with awk's own RNG, recomputes the allelic CMH
# statistic (males haploid on chrX, only males counted on chrY, everyone
# haploid on chrM, heterozygous haploid calls missing), and compares the resulting EMP1 values to plink's.
#
# Usage: awk -v n=<plink perm ct> -v mc=<reference perm ct> -v z=<tolerance
#   in SEs> -v seed=<seed> -f mc_emp1.awk <cluster file> <.bim file>
#   <.raw file> <.cmh.mperm or .cmh.perm file>
# Ties count as half a success, as in plink 1.9.  Exits nonzero if any
# variant's two EMP1 estimates differ by more than z combined standard errors.

FILENAME == ARGV[1] {
    clus[$1 " " $2] = $3
    next
}

FILENAME == ARGV[2] {
    chr[FNR] = $1
    next
}

FILENAME == ARGV[3] {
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
    lab[s] = ($6 == 2)
    male = ($5 == 1)
    for (j = 1; j <= n_var; ++j) {
        ploidy = 2
        if ((chr[j] == 26) || (chr[j] == "MT") || (((chr[j] == 23) || (chr[j] == "X")) && male)) {
            ploidy = 1
        } else if ((chr[j] == 24) || (chr[j] == "Y")) {
            ploidy = male? 1 : 0
        }
        x = $(6 + j)
        # heterozygous haploid calls are treated as missing
        if ((x == "NA") || (ploidy == 0) || ((ploidy == 1) && (x == 1))) {
            a1[s, j] = 0
            tot[s, j] = 0
        } else {
            a1[s, j] = (ploidy == 1)? (x / 2) : x
            tot[s, j] = ploidy
        }
    }
    next
}

FNR > 1 {
    emp1[FNR - 1] = $3
    name[FNR - 1] = $2
}

function abs(x) {
    return (x < 0)? -x : x
}

function cmh_stat(j,   k, i, s, ca, ct, ta, tt, num, den) {
    num = 0
    den = 0
    for (k = 1; k <= n_clus; ++k) {
        ca = 0
        ct = 0
        ta = 0
        tt = 0
        for (i = 1; i <= memb_ct[k]; ++i) {
            s = memb[k, i]
            ta += a1[s, j]
            tt += tot[s, j]
            if (cur[s]) {
                ca += a1[s, j]
                ct += tot[s, j]
            }
        }
        if ((ct == 0) || (ct == tt) || (ta == 0) || (ta == tt)) {
            continue
        }
        num += ca - ct * ta / tt
        den += ct * (tt - ct) * ta * (tt - ta) / (tt * tt * (tt - 1))
    }
    return (den == 0)? -1 : (num * num / den)
}

END {
    srand(seed)
    for (s in lab) {
        cur[s] = lab[s]
    }
    for (j = 1; j <= n_var; ++j) {
        obs[j] = cmh_stat(j)
        succ2[j] = 0
    }
    for (p = 1; p <= mc; ++p) {
        for (k = 1; k <= n_clus; ++k) {
            m = memb_ct[k]
            for (i = 1; i <= m; ++i) {
                perm[i] = memb[k, i]
            }
            for (i = m; i > 1; --i) {
                r = 1 + int(rand() * i)
                t = perm[i]
                perm[i] = perm[r]
                perm[r] = t
            }
            # perm[] now holds a random ordering; assign the original labels
            # in member order
            for (i = 1; i <= m; ++i) {
                cur[perm[i]] = lab[memb[k, i]]
            }
        }
        for (j = 1; j <= n_var; ++j) {
            if (obs[j] < 0) {
                continue
            }
            st = cmh_stat(j)
            if (st > obs[j] + 1e-7) {
                succ2[j] += 2
            } else if (st > obs[j] - 1e-7) {
                succ2[j] += 1
            }
        }
    }
    bad = 0
    for (j = 1; j <= n_var; ++j) {
        if (obs[j] < 0) {
            if (emp1[j] != "NA") {
                print name[j] ": expected NA, got " emp1[j]
                bad = 1
            }
            continue
        }
        ref = (succ2[j] + 2) / (2 * (mc + 1))
        q = (ref < 0.5)? ref : 1 - ref
        se = sqrt(q * (1 - q) * (1 / n + 1 / mc))
        dev = abs(emp1[j] - ref)
        status = (dev > z * se + 1e-4)? "  ** OUT OF RANGE **" : ""
        printf("%s: EMP1 %s, reference %.5g (se %.3g)%s\n", name[j], emp1[j], ref, se, status)
        if (status != "") {
            bad = 1
        }
    }
    exit bad
}

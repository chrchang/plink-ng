# Writes a .ped of n_fam nuclear families over n_var biallelic A/C variants.
# Each family has a father, a mother, and 1-3 children; about 60% of parent
# pairs are discordant for the phenotype, and most children are affected.
# Affected children preferentially inherit allele A from heterozygous parents
# at variants 5, 15, and 25, with transmission probabilities 0.65, 0.6, and
# 0.58.  About 2% of calls are missing.  There are no Mendel errors, so the
# .ped genotypes are exactly what --tdt sees.
#
# Usage: awk -v n_fam=<n> -v n_var=<m> -v seed=<s> -f make_families.awk > x.ped

function rnd() {
    s = (s * 69069 + 1) % 4294967296
    return s / 4294967296
}

function allele(p) {
    return (rnd() < p)? "A" : "C"
}

function transmit(a, b, bias) {
    if (a == b) {
        return a
    }
    if (bias == 0.5) {
        return (rnd() < 0.5)? a : b
    }
    return (rnd() < bias)? "A" : "C"
}

function call(a, b) {
    return (rnd() < 0.02)? "0 0" : a " " b
}

BEGIN {
    s = seed
    for (j = 1; j <= n_var; ++j) freq[j] = 0.1 + 0.4 * rnd()
    for (f = 1; f <= n_fam; ++f) {
        for (j = 1; j <= n_var; ++j) {
            for (p = 0; p < 4; ++p) a[p, j] = allele(freq[j])
        }
        r = rnd()
        if (r < 0.6) {
            fp = 2; mp = 1
            if (rnd() < 0.5) { fp = 1; mp = 2 }
        } else {
            fp = (r < 0.75)? 2 : 1
            mp = fp
        }
        fline = "f" f " fa" f " 0 0 1 " fp
        mline = "f" f " mo" f " 0 0 2 " mp
        for (j = 1; j <= n_var; ++j) {
            fline = fline " " call(a[0, j], a[1, j])
            mline = mline " " call(a[2, j], a[3, j])
        }
        print fline
        print mline
        n_kid = 1 + int(3 * rnd())
        for (k = 1; k <= n_kid; ++k) {
            kp = (rnd() < 0.8)? 2 : 1
            cline = "f" f " ch" f "_" k " fa" f " mo" f " " (1 + int(2 * rnd())) " " kp
            for (j = 1; j <= n_var; ++j) {
                bias = 0.5
                if (kp == 2) {
                    if (j == 5) bias = 0.65
                    else if (j == 15) bias = 0.6
                    else if (j == 25) bias = 0.58
                }
                cline = cline " " call(transmit(a[0, j], a[1, j], bias), transmit(a[2, j], a[3, j], bias))
            }
            print cline
        }
    }
}

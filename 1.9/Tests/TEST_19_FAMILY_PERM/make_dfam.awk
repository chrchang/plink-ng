# Writes a .ped for --dfam over n_var biallelic A/C variants, plus a
# structure file (struct_out) listing the analysis units:
#   F <father> <mother> <child>...   nuclear family, both parents in the .ped
#   S <child>...                     sibship whose parents aren't in the .ped
#   U <sample>                       unrelated sample
# There are n_fam nuclear families (1-4 children; some families have only
# affected children, some have both affected and unaffected children), n_sib
# parentless sibships (2-4 children), and n_unrel unrelated samples.  Affected
# children preferentially inherit allele A at variant 3 (probability 0.7).
# Parents' calls are missing with probability miss_par, so families
# regularly fall back on the sibship statistic; everyone else's calls are
# missing with probability miss_other.  There are no Mendel errors.
#
# Usage: awk -v n_fam=<n> -v n_sib=<n> -v n_unrel=<n> -v n_var=<m>
#          -v miss_par=<p> -v miss_other=<p> -v seed=<s>
#          -v struct_out=<file> -f make_dfam.awk > x.ped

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

function call(a, b, miss) {
    return (rnd() < miss)? "0 0" : a " " b
}

# prints a child line; parental alleles in pa[]
function child(fid, iid, fa, mo, aff,    line, j, bias) {
    line = fid " " iid " " fa " " mo " " (1 + int(2 * rnd())) " " aff
    for (j = 1; j <= n_var; ++j) {
        bias = ((aff == 2) && (j == 3))? 0.7 : 0.5
        line = line " " call(transmit(pa[0, j], pa[1, j], bias), transmit(pa[2, j], pa[3, j], bias), miss_other)
    }
    print line
}

BEGIN {
    s = seed
    for (j = 1; j <= n_var; ++j) freq[j] = 0.15 + 0.35 * rnd()
    for (f = 1; f <= n_fam; ++f) {
        for (j = 1; j <= n_var; ++j) {
            for (p = 0; p < 4; ++p) pa[p, j] = allele(freq[j])
        }
        fline = "f" f " fa" f " 0 0 1 " (1 + int(2 * rnd()))
        mline = "f" f " mo" f " 0 0 2 " (1 + int(2 * rnd()))
        for (j = 1; j <= n_var; ++j) {
            fline = fline " " call(pa[0, j], pa[1, j], miss_par)
            mline = mline " " call(pa[2, j], pa[3, j], miss_par)
        }
        print fline
        print mline
        n_kid = 1 + int(4 * rnd())
        all_case = (rnd() < 0.4)
        st = "F fa" f " mo" f
        for (k = 1; k <= n_kid; ++k) {
            aff = (all_case || (k == 1))? 2 : ((rnd() < 0.5)? 2 : 1)
            child("f" f, "ch" f "_" k, "fa" f, "mo" f, aff)
            st = st " ch" f "_" k
        }
        print st > struct_out
    }
    for (f = 1; f <= n_sib; ++f) {
        for (j = 1; j <= n_var; ++j) {
            for (p = 0; p < 4; ++p) pa[p, j] = allele(freq[j])
        }
        n_kid = 2 + int(3 * rnd())
        st = "S"
        for (k = 1; k <= n_kid; ++k) {
            aff = (k == 1)? 2 : ((k == 2)? 1 : (1 + int(2 * rnd())))
            child("s" f, "sc" f "_" k, "sfa" f, "smo" f, aff)
            st = st " sc" f "_" k
        }
        print st > struct_out
    }
    for (u = 1; u <= n_unrel; ++u) {
        line = "u" u " u" u " 0 0 " (1 + int(2 * rnd())) " " (1 + int(2 * rnd()))
        for (j = 1; j <= n_var; ++j) line = line " " call(allele(freq[j]), allele(freq[j]), miss_other)
        print line
        print "U u" u > struct_out
    }
}

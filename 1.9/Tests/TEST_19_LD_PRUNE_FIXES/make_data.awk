# Writes {prefix}.ped/.map: n founders, chromosome 1 with n1 SNPs 1 kb apart
# and chromosome 2 with n2 SNPs 500 bp apart.  Each haplotype keeps the
# previous SNP's allele with probability 0.3, so neighboring SNPs are in LD.
# No missing calls.  Uses its own LCG so that every awk produces the same
# data.

function rnd() {
    lcg = (lcg * 69069 + 1) % 4294967296
    return lcg / 4294967296
}

BEGIN {
    lcg = seed
    nsnp = n1 + n2
    for (k = 1; k <= nsnp; ++k) {
        c = (k <= n1)? 1 : 2
        pos = (c == 1)? 1000 * k : 500 * (k - n1)
        print c "\tsnp" k "\t0\t" pos > (prefix ".map")
        if ((k == 1) || (k == n1 + 1)) {
            for (h = 1; h <= 2 * n; ++h) {
                hap[h] = (rnd() < 0.3)? 1 : 0
            }
        }
        p = 0.1 + 0.4 * rnd()
        for (h = 1; h <= 2 * n; ++h) {
            if (rnd() >= 0.3) {
                hap[h] = (rnd() < p)? 1 : 0
            }
            g[k, h] = hap[h]
        }
    }
    for (i = 1; i <= n; ++i) {
        line = "f" i " i" i " 0 0 0 -9"
        for (k = 1; k <= nsnp; ++k) {
            line = line " " (g[k, 2 * i - 1]? "A" : "G") " " (g[k, 2 * i]? "A" : "G")
        }
        print line > (prefix ".ped")
    }
}

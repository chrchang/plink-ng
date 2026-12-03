# Generates a segmental CNV fileset: <prefix>.fam, <prefix>.cnv, and a region
# list <prefix>.genes.
#
# Variables:
#   n        sample count
#   max_seg  maximum number of segments per sample (uniform 0..max_seg)
#   qt       if 1, phenotypes are quantitative; otherwise case/control
#   miss     fraction of samples with a missing phenotype
#   gene_ct  number of regions
#   seed     random seed
#   prefix   output file prefix
#   span     (optional) segment starts are drawn from [1000, 2 * span];
#            default 60000
#   max_len  (optional) maximum segment length / 2; default 15000
#
# Segment coordinates are even and region coordinates are odd, so no segment
# shares an endpoint with a region; PLINK 1.07's --cnv-count used a strict
# comparison there while PLINK 1.9's is inclusive.  Segments are at least
# 2 bp long, since PLINK 1.07 divided by zero when computing GRICH for
# zero-length segments.  A portable LCG is used instead of rand() so that the
# data don't depend on the awk implementation.

function rnd() {
    lcg = (lcg * 16807) % 2147483647
    return lcg / 2147483647
}

function rint(lo, hi) {
    return lo + int(rnd() * (hi - lo + 1))
}

BEGIN {
    lcg = seed + 12345
    if (!span) {
        span = 60000
    }
    if (!max_len) {
        max_len = 15000
    }
    for (i = 0; i < 5; i++) {
        rnd()
    }
    fam = prefix ".fam"
    cnv = prefix ".cnv"
    genes = prefix ".genes"
    printf "" > fam
    print "FID IID CHR BP1 BP2 TYPE SCORE SITES" > cnv
    split("0 1 1 3 3 4", types, " ")
    for (i = 1; i <= n; i++) {
        if (rnd() < miss) {
            pheno = -9
        } else if (qt) {
            # sum of uniforms, roughly normal
            pheno = sprintf("%.4f", rnd() + rnd() + rnd() - 1.5)
        } else {
            pheno = 1 + (rnd() < 0.45)
        }
        # deliberately varied FID/IID lengths
        print "F" i, "S" (i * 7), 0, 0, 1 + (i % 2), pheno > fam
        seg_ct = rint(0, max_seg)
        for (k = 0; k < seg_ct; k++) {
            chr = (rnd() < 0.5)? 1 : ((rnd() < 0.5)? 2 : 3)
            bp1 = 2 * rint(500, span)
            bp2 = bp1 + 2 * rint(1, max_len)
            printf "%s %s %d %d %d %d %.3f %d\n", "F" i, "S" (i * 7), chr, bp1, bp2, types[rint(1, 6)], rnd() * 50, rint(3, 200) > cnv
        }
    }
    printf "" > genes
    for (g = 1; g <= gene_ct; g++) {
        chr = rint(1, 3)
        start = 2 * rint(500, span + 4000) + 1
        stop = start + 2 * rint(500, 8000)
        print chr, start, stop, "G" g > genes
    }
    # an exact duplicate of the first region, which must be ignored
    if (gene_ct) {
        close(genes)
        getline line < genes
        close(genes)
        sub(/G1$/, "G1dup", line)
        print line >> genes
    }
}

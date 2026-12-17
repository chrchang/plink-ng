# Small dataset for exact checks of --linear/--logistic genedrop.
#
# Usage: python3 make_glm_data.py {seed} {variant ct} {out prefix}
#
# Writes {out}.ped/.map (chr1), {out}.qt (QT phenotype), {out}.cc
# (case/control phenotype, 1/2), and {out}.cov (one covariate).  There are
# 5 trios whose parents are often heterozygous (so the children's genotypes
# can change), plus 60 unrelated phenotyped samples whose genotypes stay
# fixed; the phenotypes depend weakly on genotype and on the covariate.
# Parents are unphenotyped.  Genotypes are Mendel-consistent.
import math
import random
import sys

rng = random.Random(int(sys.argv[1]))
nvar = int(sys.argv[2])
out = sys.argv[3]
TRIO_CT = 5
UNREL_CT = 60

fr = [rng.uniform(0.25, 0.75) for _ in range(nvar)]


def founder():
    return [(rng.random() < f) + (rng.random() < f) for f in fr]


def transmit(g):
    return 1 if g == 2 else (0 if g == 0 else (rng.random() < 0.5))


def gstr(gs):
    return ['A A' if g == 2 else ('A C' if g == 1 else 'C C') for g in gs]


rows = []
pheno = []
for t in range(TRIO_CT):
    fid = 'T%d' % t
    pa = founder()
    ma = founder()
    kid = [transmit(a) + transmit(b) for a, b in zip(pa, ma)]
    rows.append([fid, 'P', '0', '0', '1', '-9'] + gstr(pa))
    rows.append([fid, 'M', '0', '0', '2', '-9'] + gstr(ma))
    rows.append([fid, 'K', 'P', 'M', str(rng.choice([1, 2])), '-9'] + gstr(kid))
    pheno.append((fid, 'K', kid))
for u in range(UNREL_CT):
    fid = 'U%d' % u
    g = founder()
    rows.append([fid, 'I', '0', '0', str(rng.choice([1, 2])), '-9'] + gstr(g))
    pheno.append((fid, 'I', g))
with open(out + '.ped', 'w') as f:
    for r in rows:
        f.write(' '.join(r) + '\n')
with open(out + '.map', 'w') as f:
    for v in range(nvar):
        f.write('1 v%d 0 %d\n' % (v + 1, 1000 * (v + 1)))
with open(out + '.qt', 'w') as fq, open(out + '.cc', 'w') as fc, open(out + '.cov', 'w') as fv:
    for fid, iid, g in pheno:
        cov = rng.gauss(0, 1)
        lin = 0.3 * g[0] + 0.5 * cov + rng.gauss(0, 1)
        fq.write('%s %s %.6f\n' % (fid, iid, lin))
        prob = 1.0 / (1.0 + math.exp(-(0.4 * (g[0] - 1) + 0.5 * cov)))
        fc.write('%s %s %d\n' % (fid, iid, 2 if rng.random() < prob else 1))
        fv.write('%s %s %.6f\n' % (fid, iid, cov))

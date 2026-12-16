# Writes a multigenerational pedigree dataset for the --assoc genedrop
# adaptive-permutation tests: {out}.ped/.map (chr1 and chrX) and {out}.qt.
#
# Usage: python3 make_ped_data.py {seed} {family ct} {unrelated ct}
#          {chr1 variant ct} {chrX variant ct} {out}
#
# Each family has founder grandparents, 2-3 children, and two of the
# children have spouses (founders) and 1-3 children of their own.  In odd
# families, two of those grandchildren (cousins) also have a child together,
# so the pedigree has a loop.  Some genotypes are replaced at random (Mendel
# errors), some calls are missing, the first child of every third family is
# ungenotyped (a parent with hidden genotypes), some male chrX calls are
# heterozygous, some children have no phenotype, and one leaf child has
# unknown sex.
import random
import sys

seed = int(sys.argv[1])
nfam = int(sys.argv[2])
nunrel = int(sys.argv[3])
nauto = int(sys.argv[4])
nx = int(sys.argv[5])
out = sys.argv[6]
rng = random.Random(seed)
nvar = nauto + nx
freqs = [rng.uniform(0.15, 0.5) for _ in range(nvar)]
chroms = ['1'] * nauto + ['23'] * nx


def founder_geno(sex):
    g = []
    for v in range(nvar):
        f = freqs[v]
        if (chroms[v] == '1') or (sex != 1):
            g.append((rng.random() < f, rng.random() < f))
        else:
            a = rng.random() < f
            g.append((a, a))
    return g


def child_geno(fg, mg, sex):
    g = []
    for v in range(nvar):
        if chroms[v] == '1':
            g.append((rng.choice(fg[v]), rng.choice(mg[v])))
        elif sex == 1:
            a = rng.choice(mg[v])
            g.append((a, a))
        else:
            g.append((fg[v][0], rng.choice(mg[v])))
    return g


def add_errors(g, sex):
    # Mendel errors are added to the written calls only; descendants inherit
    # the true genotypes.
    out_g = []
    for v in range(nvar):
        gv = g[v]
        if rng.random() < 0.04:
            if (chroms[v] == '23') and (sex == 1):
                a = rng.random() < 0.5
                gv = (a, a)
            else:
                gv = (rng.random() < 0.5, rng.random() < 0.5)
        out_g.append(gv)
    return out_g


# [fid, iid, pat, mat, sex, true genotypes, ungenotyped]
samples = []


def add(fid, iid, pat, mat, sex, g, ungenotyped=False):
    samples.append([fid, iid, pat, mat, sex, g, ungenotyped])
    return samples[-1]


def make_child(fid, iid, father, mother, sex=None):
    if sex is None:
        sex = rng.choice([1, 2])
    return add(fid, iid, father[1], mother[1], sex, child_geno(father[5], mother[5], sex))


for fi in range(nfam):
    fid = 'F%d' % fi
    gp = add(fid, 'GP', '0', '0', 1, founder_geno(1))
    gm = add(fid, 'GM', '0', '0', 2, founder_geno(2))
    kids = [make_child(fid, 'K%d' % k, gp, gm) for k in range(rng.choice([2, 3]))]
    if fi % 3 == 0:
        kids[0][6] = True
    grandkids = []
    for k in kids[:2]:
        sp_sex = 3 - k[4]
        sp = add(fid, 'S' + k[1], '0', '0', sp_sex, founder_geno(sp_sex))
        father, mother = (k, sp) if k[4] == 1 else (sp, k)
        cur = [make_child(fid, 'G%s_%d' % (k[1], j), father, mother) for j in range(rng.choice([1, 2, 3]))]
        grandkids.append(cur)
    if fi % 2 == 1:
        # cousins have a child
        a = grandkids[0][0]
        b = grandkids[1][0]
        if a[4] == b[4]:
            b[4] = 3 - a[4]
            # regenerate b's genotypes for its new sex
            for s in samples:
                if (s[0] == fid) and (s[1] == b[3]):
                    mother = s
                if (s[0] == fid) and (s[1] == b[2]):
                    father = s
            b[5] = child_geno(father[5], mother[5], b[4])
        father, mother = (a, b) if a[4] == 1 else (b, a)
        make_child(fid, 'C', father, mother)
    if fi == 2:
        # leaf child with unknown sex
        leaf = samples[-1]
        if not any((s[0] == fid) and (leaf[1] in (s[2], s[3])) for s in samples):
            leaf[4] = 0
for ui in range(nunrel):
    sex = rng.choice([1, 2])
    add('U%d' % ui, 'U', '0', '0', sex, founder_geno(sex))
with open(out + '.ped', 'w') as f:
    for (fid, iid, pat, mat, sex, g, ungenotyped) in samples:
        pheno = rng.choice(['1', '2'])
        if (pat != '0') and (rng.random() < 0.15):
            pheno = '-9'
        row = [fid, iid, pat, mat, str(sex), pheno]
        wg = add_errors(g, sex) if pat != '0' else g
        for v in range(nvar):
            gv = wg[v]
            if (sex == 1) and (chroms[v] == '23') and (rng.random() < 0.02):
                gv = (False, True)
            if ungenotyped or (rng.random() < 0.06):
                row += ['0', '0']
            else:
                row += ['A' if gv[0] else 'C', 'A' if gv[1] else 'C']
        f.write(' '.join(row) + '\n')
with open(out + '.map', 'w') as f:
    for v in range(nvar):
        f.write('%s v%d 0 %d\n' % (chroms[v], v, 1000 * (v + 1)))
with open(out + '.qt', 'w') as f:
    for s in samples:
        f.write('%s %s %.4f\n' % (s[0], s[1], rng.gauss(10, 2)))

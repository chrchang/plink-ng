# Writes a small pedigree dataset for the --assoc genedrop tests:
# {out}.ped/.map (chr1, chrX, one chrY and one MT variant), and {out}.qt.
#
# Usage: python3 make_data.py {seed} {family ct} {unrelated ct}
#          {chr1 variant ct} {chrX variant ct} {out}
#
# Children usually follow Mendelian inheritance, but some genotypes are
# replaced at random (Mendel errors), some male chrX calls are heterozygous,
# some calls are missing, one family has a missing mother (a duo), one child
# has unknown sex, and two samples have missing case/control phenotypes.
import random
import sys

seed = int(sys.argv[1])
nfam = int(sys.argv[2])
nunrel = int(sys.argv[3])
nauto = int(sys.argv[4])
nx = int(sys.argv[5])
out = sys.argv[6]
rng = random.Random(seed)
nvar = nauto + nx + 2
freqs = [rng.uniform(0.1, 0.5) for _ in range(nvar)]
chroms = ['1'] * nauto + ['23'] * nx + ['24', '26']


def founder_geno(sex):
    g = []
    for v in range(nvar):
        f = freqs[v]
        c = chroms[v]
        if (c == '1') or ((c == '23') and (sex != 1)):
            g.append((rng.random() < f, rng.random() < f))
        elif (c == '24') and (sex != 1):
            g.append(None)
        else:
            a = rng.random() < f
            g.append((a, a))
    return g


def child_geno(fg, mg, sex):
    g = []
    for v in range(nvar):
        c = chroms[v]
        if c == '1':
            g.append((rng.choice(fg[v]), rng.choice(mg[v])))
        elif c == '23':
            if sex == 1:
                a = rng.choice(mg[v])
                g.append((a, a))
            else:
                g.append((fg[v][0], rng.choice(mg[v])))
        elif c == '24':
            g.append(fg[v] if sex == 1 else None)
        else:
            g.append(mg[v])
        if (g[-1] is not None) and (c in ('1', '23')) and (rng.random() < 0.03):
            g[-1] = (rng.random() < 0.5, rng.random() < 0.5)
    return g


samples = []
for fi in range(nfam):
    fid = 'F%d' % fi
    fg = founder_geno(1)
    mg = founder_geno(2)
    samples.append([fid, 'P', '0', '0', 1, fg])
    if fi != 1:
        samples.append([fid, 'M', '0', '0', 2, mg])
    for k in range(rng.choice([1, 2, 3])):
        sex = rng.choice([1, 2])
        samples.append([fid, 'K%d' % k, 'P', 'M', sex, child_geno(fg, mg, sex)])
for ui in range(nunrel):
    sex = rng.choice([1, 2])
    samples.append(['U%d' % ui, 'U', '0', '0', sex, founder_geno(sex)])
# unknown-sex child (keeps its chrX genotypes; only autosomes matter)
for s in samples:
    if (s[0] == 'F2') and (s[1] == 'K0'):
        s[4] = 0
with open(out + '.ped', 'w') as f:
    for idx, (fid, iid, pat, mat, sex, g) in enumerate(samples):
        pheno = rng.choice(['1', '2'])
        if (fid, iid) in (('F3', 'P'), ('F4', 'K0')):
            pheno = '-9'
        row = [fid, iid, pat, mat, str(sex), pheno]
        for v in range(nvar):
            gv = g[v]
            if (gv is not None) and (sex == 1) and (chroms[v] == '23') and (rng.random() < 0.02):
                gv = (False, True)
            if (gv is None) or (rng.random() < 0.02):
                row += ['0', '0']
            else:
                row += ['A' if gv[0] else 'C', 'A' if gv[1] else 'C']
        f.write(' '.join(row) + '\n')
with open(out + '.map', 'w') as f:
    for v in range(nvar):
        f.write('%s v%d 0 %d\n' % (chroms[v], v, 1000 * (v + 1)))
with open(out + '.qt', 'w') as f:
    for (fid, iid, pat, mat, sex, g) in samples:
        f.write('%s %s %.4f\n' % (fid, iid, rng.gauss(10, 2)))

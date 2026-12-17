# Exact gene-dropping EMP1 (ties count half) for --linear/--logistic
# genedrop on a two-generation, Mendel-consistent, autosomal dataset,
# computed independently of plink from a --recode A .raw file.
#
# Usage: python3 exact_emp1_glm.py {prefix} {adapt | maxt} {linear | logistic}
#            {pheno file} [{covariate file}]
#
# The model is phenotype ~ 1 + ADD [+ covariate]; the statistic is |t| of
# ADD (linear) or its Wald chi-square (logistic).  Only samples in the
# phenotype file are analyzed; parents are never randomized.
# adapt: each child independently redraws one allele from each heterozygous
#   parent.
# maxt: each child's transmissions are complemented with probability 1/2.
# Prints "{variant ID} {expected EMP1}", or NA when no analyzed child's
# genotype can change or the observed regression fails.  Replicates whose
# regression fails are excluded (the expectation is conditional on success).
import itertools
import math
import sys

EPS = 2.0 ** -30
prefix, mode, model, phenofile = sys.argv[1:5]
covfile = sys.argv[5] if len(sys.argv) > 5 else None
fam = [l.split() for l in open(prefix + '.fam')]
bim = [l.split() for l in open(prefix + '.bim')]
raw = [l.split() for l in open(prefix + '.raw')][1:]
ids = [(r[0], r[1]) for r in fam]
idx = dict((k, i) for i, k in enumerate(ids))
geno = [[None if t == 'NA' else int(t) for t in r[6:]] for r in raw]
ph = {}
for l in open(phenofile):
    t = l.split()
    ph[(t[0], t[1])] = float(t[2])
cov = {}
if covfile:
    for l in open(covfile):
        t = l.split()
        cov[(t[0], t[1])] = float(t[2])
if model == 'logistic':
    ph = dict((k, v - 1.0) for k, v in ph.items())
anal = [i for i, k in enumerate(ids) if k in ph]
links = {}
for i, r in enumerate(fam):
    if (r[2] != '0') and (r[3] != '0'):
        links[i] = (idx[(r[0], r[2])], idx[(r[0], r[3])])


def solve(a, b):
    # Gauss-Jordan; returns (inverse of a, a^-1 b) or None if singular
    n = len(a)
    m = [list(a[i]) + [1.0 if j == i else 0.0 for j in range(n)] + [b[i]] for i in range(n)]
    for c in range(n):
        p = max(range(c, n), key=lambda r: abs(m[r][c]))
        if abs(m[p][c]) < 1e-300:
            return None
        m[c], m[p] = m[p], m[c]
        d = m[c][c]
        m[c] = [x / d for x in m[c]]
        for r in range(n):
            if r != c and m[r][c] != 0.0:
                f = m[r][c]
                m[r] = [x - f * y for x, y in zip(m[r], m[c])]
    return [row[n:2 * n] for row in m], [row[2 * n] for row in m]


def fit(xs, ys):
    n = len(ys)
    p = len(xs[0])
    if n <= p:
        return None
    if model == 'linear':
        xtx = [[sum(x[a] * x[b] for x in xs) for b in range(p)] for a in range(p)]
        xty = [sum(x[a] * yv for x, yv in zip(xs, ys)) for a in range(p)]
        r = solve(xtx, xty)
        if r is None:
            return None
        inv, beta = r
        rss = sum((yv - sum(bb * xv for bb, xv in zip(beta, x))) ** 2 for x, yv in zip(xs, ys))
        s2 = rss / (n - p)
        var = s2 * inv[1][1]
        if var <= 0:
            return None
        return abs(beta[1]) / math.sqrt(var)
    beta = [0.0] * p
    for it in range(60):
        h = [[0.0] * p for _ in range(p)]
        gr = [0.0] * p
        for x, yv in zip(xs, ys):
            pr = 1.0 / (1.0 + math.exp(-sum(bb * xv for bb, xv in zip(beta, x))))
            w = pr * (1 - pr)
            for a in range(p):
                gr[a] += x[a] * (yv - pr)
                for b in range(p):
                    h[a][b] += w * x[a] * x[b]
        r = solve(h, gr)
        if r is None:
            return None
        inv, d = r
        beta = [bb + dd for bb, dd in zip(beta, d)]
        if sum(abs(dd) for dd in d) < 1e-12 * (1 + sum(abs(bb) for bb in beta)):
            break
    else:
        return None
    h = [[0.0] * p for _ in range(p)]
    for x in xs:
        pr = 1.0 / (1.0 + math.exp(-sum(bb * xv for bb, xv in zip(beta, x))))
        w = pr * (1 - pr)
        for a in range(p):
            for b in range(p):
                h[a][b] += w * x[a] * x[b]
    r = solve(h, [0.0] * p)
    if r is None:
        return None
    inv = r[0]
    return beta[1] * beta[1] / inv[1][1]


def stat(v, over):
    xs = []
    ys = []
    for i in anal:
        g = over.get(i, geno[i][v])
        if g is None:
            continue
        row = [1.0, float(g)]
        if covfile:
            row.append(cov[ids[i]])
        xs.append(row)
        ys.append(ph[ids[i]])
    return fit(xs, ys)


for v, b in enumerate(bim):
    kl = []
    for c in anal:
        if c not in links:
            continue
        f, m = links[c]
        cg, fd, md = geno[c][v], geno[f][v], geno[m][v]
        if (cg is None) or (fd is None) or (md is None):
            continue
        lo = (fd == 2) + (md == 2)
        hi = (fd != 0) + (md != 0)
        assert lo <= cg <= hi
        if lo == hi:
            continue
        comp = fd + md - cg
        if mode == 'maxt':
            if comp == cg:
                continue
            outs = [(cg, 0.5), (comp, 0.5)]
        else:
            outs = [(lo + j, q) for j, q in {1: [(0, 0.5), (1, 0.5)], 2: [(0, 0.25), (1, 0.5), (2, 0.25)]}[hi - lo]]
        kl.append((c, outs))
    orig = stat(v, {})
    if (not kl) or (orig is None):
        print(b[1], 'NA')
        continue
    tol = EPS * max(1.0, orig)
    gt = tie = ok = 0.0
    for combo in itertools.product(*[k[1] for k in kl]):
        pr = 1.0
        over = {}
        for (c, outs), (na, q) in zip(kl, combo):
            over[c] = na
            pr *= q
        s = stat(v, over)
        if s is None:
            continue
        ok += pr
        if s > orig + tol:
            gt += pr
        elif s >= orig - tol:
            tie += pr
    print(b[1], '%.6f' % ((gt + 0.5 * tie) / ok))

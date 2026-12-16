# Exact gene-dropping EMP1 (ties count half) for --assoc genedrop, computed
# independently of plink from a --recode A .raw file.
#
# Usage: python3 exact_emp1.py {prefix} {adapt | maxt} [{QT pheno file}]
#
# adapt: each child independently redraws one allele from each heterozygous
#   parent.
# maxt: each child's transmissions are complemented with probability 1/2.
# Children (phenotyped, both parents present) whose genotype can't change, or
# that have missing data at the variant, keep their observed genotype; so do
# all children of a pedigree (connected through parent links, duos
# included) with a Mendel error at the variant.  Male chrX heterozygous
# calls are treated as missing.  Every parent must be a founder.
# All samples are assumed to keep their phenotypes (--allow-no-sex).
# Prints "{variant ID} {expected EMP1}", NA when no child can change, or
# SKIP for QT variants with too many children to enumerate.
import itertools
import sys

prefix = sys.argv[1]
mode = sys.argv[2]
qtfile = sys.argv[3] if len(sys.argv) > 3 else None
fam = [l.split() for l in open(prefix + '.fam')]
bim = [l.split() for l in open(prefix + '.bim')]
raw = [l.split() for l in open(prefix + '.raw')][1:]
ids = [(r[0], r[1]) for r in fam]
idx = dict((k, i) for i, k in enumerate(ids))
sex = [int(r[4]) for r in fam]
y = None
if qtfile:
    qd = {}
    for l in open(qtfile):
        t = l.split()
        qd[(t[0], t[1])] = float(t[2])
    y = [qd[k] for k in ids]
    has_pheno = [True] * len(ids)
    ymean = sum(y) / len(y)
    y = [v - ymean for v in y]
else:
    has_pheno = [r[5] in ('1', '2') for r in fam]
case = [r[5] == '2' for r in fam]
geno = [[None if v == 'NA' else int(v) for v in r[6:]] for r in raw]
kids = []
for i, r in enumerate(fam):
    if has_pheno[i] and ((r[0], r[2]) in idx) and ((r[0], r[3]) in idx):
        kids.append((i, idx[(r[0], r[2])], idx[(r[0], r[3])]))
# pedigrees: connected components of the parent links
links = []
ped_comp = list(range(len(fam)))


def root(x):
    while ped_comp[x] != x:
        x = ped_comp[x]
    return x


for i, r in enumerate(fam):
    pa = [idx.get((r[0], r[2])), idx.get((r[0], r[3]))]
    links.append(pa)
    for p in pa:
        if p is not None:
            if (fam[p][2], fam[p][3]) != ('0', '0') and (((fam[p][0], fam[p][2]) in idx) or ((fam[p][0], fam[p][3]) in idx)):
                sys.stderr.write('exact_emp1.py: parents must be founders\n')
                sys.exit(1)
            a, b = root(i), root(p)
            ped_comp[max(a, b)] = min(a, b)
ped_comp = [root(i) for i in range(len(fam))]
EPS = 1.0 / 2**30  # plink 1.9's EPSILON
BINOM = {0: [(0, 1.0)], 1: [(0, 0.5), (1, 0.5)], 2: [(0, 0.25), (1, 0.5), (2, 0.25)]}


def chisq(ca1, cobs, ua1, uobs):
    ca2 = cobs - ca1
    ua2 = uobs - ua1
    tot = cobs + uobs
    num = cobs * (ca2 + ua2)
    den = num * ((tot - cobs) * (tot - ca2 - ua2))
    if den == 0:
        return 0.0
    d = ca2 * tot - num
    return d * d * tot / den


def tsq(n, sy, syy, sg, sgg, sgy):
    if n * sgg - sg * sg <= 0:
        return 0.0
    gss = (n * sgg - sg * sg) / n
    yss = syy - sy * sy / n
    gy = sgy - sy * sg / n
    den = gss * yss - gy * gy
    if den <= 0:
        return 1e300 if gy != 0 else 0.0
    return (n - 2) * gy * gy / den


for v, b in enumerate(bim):
    is_x = (b[0] == '23')
    if (b[0] != '1') and (not is_x):
        continue
    ca1 = cobs = ua1 = uobs = n = 0
    sy = syy = sg = sgg = sgy = 0.0
    for i in range(len(fam)):
        g = geno[i][v]
        if (g is None) or (not has_pheno[i]):
            continue
        if is_x and (sex[i] == 1):
            if g == 1:
                continue
            p, a = 1, g // 2
        else:
            p, a = 2, g
        if y is not None:
            gg = a * (3 - p)
            n += 1
            sy += y[i]
            syy += y[i] * y[i]
            sg += gg
            sgg += gg * gg
            sgy += gg * y[i]
        elif case[i]:
            ca1 += a
            cobs += p
        else:
            ua1 += a
            uobs += p
    # pedigrees with a Mendel error: no assignment of values to the
    # pedigree's founders (observed calls fixed, missing calls free) makes
    # every child's observed call possible (absent parents unconstrained)
    def dom(i):
        g = geno[i][v]
        hap = is_x and (sex[i] == 1)
        if (g is None) or (hap and (g == 1)):
            return (0, 1) if hap else (0, 1, 2)
        return (g // 2,) if hap else (g,)

    def trans1(d):
        return (0,) if d == 0 else ((1,) if d == 2 else (0, 1))

    pedigrees = {}
    for i in range(len(fam)):
        pedigrees.setdefault(ped_comp[i], []).append(i)
    flagged = set()
    for cid, members in pedigrees.items():
        founders = [i for i in members if links[i] == [None, None]]
        kids_here = [i for i in members if links[i] != [None, None] and not (is_x and (sex[i] == 0))]
        if not kids_here:
            continue
        ok_any = False
        for vals_f in itertools.product(*[dom(i) for i in founders]):
            a = dict(zip(founders, vals_f))
            ok = True
            for i in kids_here:
                f, mo = links[i]
                tm = (0, 1) if mo is None else trans1(a[mo])
                if is_x and (sex[i] == 1):
                    poss = set(tm)
                else:
                    if f is None:
                        tf = (0, 1)
                    elif is_x:
                        tf = (a[f],)
                    else:
                        tf = trans1(a[f])
                    poss = set(x + y2 for x in tf for y2 in tm)
                if not (set(dom(i)) & poss):
                    ok = False
                    break
            if ok:
                ok_any = True
                break
        if not ok_any:
            flagged.add(cid)
    kl = []
    for (c, f, mo) in kids:
        if ped_comp[c] in flagged:
            continue
        cg = geno[c][v]
        md = geno[mo][v]
        if (cg is None) or (md is None):
            continue
        if not is_x:
            fd = geno[f][v]
            if fd is None:
                continue
            a = cg
            lo = (fd == 2) + (md == 2)
            hi = (fd != 0) + (md != 0)
            comp = fd + md - a
            sc = 1
        elif sex[c] == 1:
            if cg == 1:
                continue
            a = cg // 2
            lo = (md == 2)
            hi = (md != 0)
            comp = md - a
            sc = 2
        else:
            fg = geno[f][v]
            if (sex[c] != 2) or (fg is None) or (fg == 1):
                continue
            pa = fg // 2
            a = cg
            lo = pa + (md == 2)
            hi = pa + (md != 0)
            comp = 2 * pa + md - a
            sc = 1
        if (a < lo) or (a > hi) or (lo == hi):
            continue
        if mode == 'maxt':
            if comp == a:
                continue
            outs = [(a, 0.5), (comp, 0.5)]
        else:
            outs = [(lo + j, q) for (j, q) in BINOM[hi - lo]]
        kl.append((c, a, sc, outs))
    if not kl:
        print(b[1], 'NA')
        continue
    if y is None:
        if (not (ca1 + ua1)) or (not (cobs + uobs - ca1 - ua1)):
            print(b[1], 'NA')
            continue
        orig = chisq(ca1, cobs, ua1, uobs)
        dist = {(0, 0): 1.0}
        for (c, a, sc, outs) in kl:
            nd = {}
            for (dc, du), pr in dist.items():
                for (na, q) in outs:
                    key = (dc + na - a, du) if case[c] else (dc, du + na - a)
                    nd[key] = nd.get(key, 0.0) + pr * q
            dist = nd
        stats = [(chisq(ca1 + dc, cobs, ua1 + du, uobs), pr) for (dc, du), pr in dist.items()]
    else:
        if (n < 3) or (n * sgg - sg * sg <= 0):
            print(b[1], 'NA')
            continue
        orig = tsq(n, sy, syy, sg, sgg, sgy)
        if len(kl) > 14:
            print(b[1], 'SKIP')
            continue
        stats = []
        for combo in itertools.product(*[k[3] for k in kl]):
            dg = dgg = dgy = 0.0
            pr = 1.0
            for (c, a, sc, outs), (na, q) in zip(kl, combo):
                dg += sc * (na - a)
                dgg += sc * sc * (na * na - a * a)
                dgy += sc * (na - a) * y[c]
                pr *= q
            stats.append((tsq(n, sy, syy, sg + dg, sgg + dgg, sgy + dgy), pr))
    tol = EPS * max(1.0, orig)  # ties are recognized with relative tolerance
    gt = sum(pr for s, pr in stats if s > orig + tol)
    tie = sum(pr for s, pr in stats if orig - tol <= s <= orig + tol)
    print(b[1], '%.6f' % (gt + 0.5 * tie))

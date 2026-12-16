# Exact adaptive gene-dropping EMP1 (ties count half) for --assoc genedrop
# on multigenerational pedigrees, computed independently of plink from a
# --recode A .raw file.
#
# Usage: python3 exact_emp1_ped.py {prefix} [{QT pheno file}]
#
# Every sample with both parents present is a child; children are visited
# parents-first.  At each variant a child is held fixed (keeps its observed
# call, and is a founder for its own children) when
#   - it has unknown sex and the variant is on chrX,
#   - a needed parent is held fixed with a missing call,
#   - (chrX daughters) her father is randomized, has a missing call, and
#     his simulated allele isn't determined,
#   - its pedigree (connected through parent links, duos included) has a
#     Mendel error at the variant: its observed calls can't all be true at
#     once (found by brute force, with missing calls and absent parents
#     unconstrained), or
#   - it is frozen: some fixed child of it (duo children included; on chrX,
#     not a son) is informative, i.e. has an observed call or an
#     informative fixed child of its own.  Freezing repeats until nothing
#     changes, and skips children whose simulated value is already
#     determined.
# Otherwise it's randomized: its genotype is redrawn from its parents'
# current genotypes in every replicate, and enters the statistic when it's
# phenotyped and its call is observed.  After these decisions, the script
# also checks (by brute force) that the observed calls are jointly possible.
# Male chrX heterozygous calls are treated as missing.  All samples are
# assumed to keep their phenotypes (--allow-no-sex).
# Prints "{variant ID} {expected EMP1}", NA when no phenotyped child's
# genotype can change, or SKIP when the QT distribution is too large.
import itertools
import sys

prefix = sys.argv[1]
qtfile = sys.argv[2] if len(sys.argv) > 2 else None
fam = [l.split() for l in open(prefix + '.fam')]
bim = [l.split() for l in open(prefix + '.bim')]
raw = [l.split() for l in open(prefix + '.raw')][1:]
ids = [(r[0], r[1]) for r in fam]
idx = dict((k, i) for i, k in enumerate(ids))
sex = [int(r[4]) for r in fam]
nsamp = len(fam)
if qtfile:
    qd = {}
    for l in open(qtfile):
        t = l.split()
        qd[(t[0], t[1])] = float(t[2])
    y = [qd[k] for k in ids]
    has_pheno = [True] * nsamp
    ymean = sum(y) / nsamp
    y = [v - ymean for v in y]
else:
    y = None
    has_pheno = [r[5] in ('1', '2') for r in fam]
case = [r[5] == '2' for r in fam]
geno = [[None if v == 'NA' else int(v) for v in r[6:]] for r in raw]
parents = [None] * nsamp
# link_parents: (father or None, mother or None), duos included
link_parents = [None] * nsamp
link_kids = [[] for _ in range(nsamp)]
for i, r in enumerate(fam):
    fa = idx.get((r[0], r[2]))
    mo = idx.get((r[0], r[3]))
    link_parents[i] = (fa, mo)
    for p in (fa, mo):
        if p is not None:
            link_kids[p].append(i)
    if (fa is not None) and (mo is not None):
        parents[i] = (fa, mo)
order = []
seen = [False] * nsamp


def visit(i):
    if seen[i]:
        return
    seen[i] = True
    if parents[i]:
        visit(parents[i][0])
        visit(parents[i][1])
        order.append(i)


for i in range(nsamp):
    visit(i)
# pedigrees: connected components of the parent links
comp = list(range(nsamp))


def root(x):
    while comp[x] != x:
        x = comp[x]
    return x


for i in range(nsamp):
    for p in link_parents[i]:
        if p is not None:
            a, b = root(i), root(p)
            comp[max(a, b)] = min(a, b)
comp = [root(i) for i in range(nsamp)]
# all samples, parents first (duo children included)
all_order = []
seen2 = [False] * nsamp


def visit2(i):
    if not seen2[i]:
        seen2[i] = True
        for p in link_parents[i]:
            if p is not None:
                visit2(p)
        all_order.append(i)


for i in range(nsamp):
    visit2(i)
EPS = 1.0 / 2**30  # plink 1.9's EPSILON


def trans(d):
    return (0,) if d == 0 else ((1,) if d == 2 else (0, 1))


def outcomes(c, vals, is_x):
    # possible values of child c given its parents' values, with
    # probabilities
    f, m = parents[c]
    if is_x and (sex[c] == 1):
        tf = [(0, 1.0)]
    elif is_x:
        tf = [(vals[f], 1.0)]
    else:
        t = trans(vals[f])
        tf = [(a, 1.0 / len(t)) for a in t]
    t = trans(vals[m])
    res = {}
    for (a, p) in tf:
        for b in t:
            res[a + b] = res.get(a + b, 0.0) + p / len(t)
    return res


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


def consistent(members, fixed_val, obs, is_x):
    # all assignments of values to the randomized samples in members (in
    # topological order) such that each value is possible given the parents'
    # values, and observed samples have their observed value
    asg = [dict()]
    for c in members:
        nasg = []
        for a in asg:
            vals = dict(fixed_val)
            vals.update(a)
            for v in outcomes(c, vals, is_x):
                if (obs[c] is None) or (obs[c] == v):
                    na = dict(a)
                    na[c] = v
                    nasg.append(na)
        asg = nasg
    return asg


for v, b in enumerate(bim):
    is_x = (b[0] == '23')
    obs = []
    for i in range(nsamp):
        g = geno[i][v]
        if (g is not None) and is_x and (sex[i] == 1):
            g = None if g == 1 else g // 2
        obs.append(g)
    ca1 = cobs = ua1 = uobs = n = 0
    sy = syy = sg = sgg = sgy = 0.0
    for i in range(nsamp):
        a = obs[i]
        if (a is None) or (not has_pheno[i]):
            continue
        p = 1 if (is_x and (sex[i] == 1)) else 2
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
    def domain(x):
        return (0, 1) if (is_x and (sex[x] == 1)) else (0, 1, 2)

    def feasible(members):
        # can the observed calls of these samples (a whole pedigree, in
        # parents-first order) all be true at once?  Missing calls and
        # absent parents are unconstrained; samples of unknown sex are
        # skipped on chrX.  Only values still needed by unvisited children
        # are kept.
        members = [x for x in members if not (is_x and (sex[x] == 0))]
        last = {}
        for pos, x in enumerate(members):
            for p in link_parents[x]:
                if p is not None:
                    last[p] = pos
        states = set([()])
        for pos, x in enumerate(members):
            nstates = set()
            for st in states:
                a = dict(st)
                fa, mo = link_parents[x]
                if (fa is None) and (mo is None):
                    cands = domain(x)
                else:
                    tm = (0, 1) if mo is None else trans(a[mo])
                    if is_x and (sex[x] == 1):
                        cands = set(tm)
                    else:
                        if fa is None:
                            tf = (0, 1)
                        elif is_x:
                            tf = (a[fa],)
                        else:
                            tf = trans(a[fa])
                        cands = set(u + w for u in tf for w in tm)
                for val in cands:
                    if (obs[x] is None) or (obs[x] == val):
                        na = dict(a)
                        na[x] = val
                        nstates.add(tuple(sorted((k, w) for k, w in na.items() if last.get(k, -1) > pos)))
            states = nstates
            if not states:
                return False
        return True

    flagged = set()
    pedigrees = {}
    for x in all_order:
        pedigrees.setdefault(comp[x], []).append(x)
    for cid, members in pedigrees.items():
        if (len(members) > 1) and (not feasible(members)):
            flagged.add(cid)

    def decide(frozen):
        # randomization decisions, given the set of frozen samples
        rand = [False] * nsamp
        fixed_val = {}
        for i in range(nsamp):
            if (not parents[i]) and (obs[i] is not None):
                fixed_val[i] = obs[i]
        support = {}
        # values the simulation can give each sample
        simv = dict((i, set([obs[i]])) for i in range(nsamp))
        for c in order:
            f, m = parents[c]
            ok = (c not in frozen) and (comp[c] not in flagged) and (not (is_x and (sex[c] == 0)))
            needed_parents = (m,) if (is_x and (sex[c] == 1)) else (f, m)
            for p in needed_parents:
                if (not rand[p]) and (obs[p] is None):
                    ok = False
            if ok and is_x and (sex[c] == 2) and rand[f] and (obs[f] is None) and (len(simv[f]) > 1):
                ok = False
            if ok:
                # randomized ancestors, in topological order
                anc = set()
                stack = [c]
                while stack:
                    x = stack.pop()
                    for p in parents[x]:
                        if rand[p] and (p not in anc):
                            anc.add(p)
                            stack.append(p)
                members = [x for x in order if x in anc]
                obs_c = dict((x, obs[x]) for x in members)
                obs_c[c] = None
                asg = consistent(members + [c], fixed_val, obs_c, is_x)
                vals = set(a[c] for a in asg)
                if (obs[c] is not None) and (obs[c] not in vals):
                    # impossible outside a flagged pedigree
                    sys.stderr.write('unflagged Mendel error at %s\n' % b[1])
                    sys.exit(1)
            if ok:
                rand[c] = True
                support[c] = vals if obs[c] is None else set([obs[c]])
                simv[c] = set()
                for fv in simv[f]:
                    for mv in simv[m]:
                        simv[c] |= set(outcomes(c, {f: fv, m: mv}, is_x))
            elif obs[c] is not None:
                fixed_val[c] = obs[c]
        return rand, fixed_val

    def depends(k, p):
        # does child k's genotype depend on parent p's?
        return not (is_x and (sex[k] == 1) and (p == link_parents[k][0]))

    # Freeze every randomized parent (with more than one possible simulated
    # value) of an informative fixed child,
    # until nothing changes.  Informative: observed call, or an informative
    # dependent fixed child.
    frozen = set()
    while True:
        rand, fixed_val = decide(frozen)
        simvals = {}
        for x in range(nsamp):
            if not rand[x]:
                simvals[x] = set([obs[x]])
        for c in order:
            if rand[c]:
                res = set()
                for fv in simvals[parents[c][0]]:
                    for mv in simvals[parents[c][1]]:
                        vals = {parents[c][0]: fv, parents[c][1]: mv}
                        res |= set(outcomes(c, vals, is_x))
                simvals[c] = res
        memo = {}

        def informative(x):
            if x not in memo:
                memo[x] = (obs[x] is not None) or any(informative(k) for k in link_kids[x] if (not rand[k]) and depends(k, x))
            return memo[x]

        new = set()
        for k in range(nsamp):
            if rand[k] or (not informative(k)):
                continue
            for p in link_parents[k]:
                if (p is not None) and depends(k, p) and rand[p] and (len(simvals[p]) > 1):
                    new.add(p)
        if not new:
            break
        frozen |= new
    # the observed calls must be jointly possible
    members = [x for x in order if rand[x]]
    if not consistent(members, fixed_val, obs, is_x):
        sys.stderr.write('observed calls impossible at %s\n' % b[1])
        sys.exit(1)
    # Distribution of the changes to the statistic's components: simulate
    # each family's randomized samples parents-first, keeping only the values
    # of samples with unvisited children.
    families = {}
    for x in members:
        families.setdefault(fam[x][0], []).append(x)
    total = {(0, 0, 0.0) if y is not None else (0, 0): 1.0}
    skip = False
    for fid, fm in families.items():
        last_use = {}
        for pos, x in enumerate(fm):
            last_use[x] = pos
            for p in parents[x]:
                last_use[p] = pos
        dist = {((), (0, 0, 0.0) if y is not None else (0, 0)): 1.0}
        for pos, x in enumerate(fm):
            nd = {}
            contrib = has_pheno[x] and (obs[x] is not None)
            for (live, dl), pr in dist.items():
                vals = dict(fixed_val)
                vals.update(dict(live))
                for val, q in outcomes(x, vals, is_x).items():
                    nl = dict(live)
                    nl[x] = val
                    nl = tuple(sorted((k, w) for k, w in nl.items() if last_use[k] > pos))
                    d = dl
                    if contrib and (val != obs[x]):
                        da = val - obs[x]
                        if y is not None:
                            sc = 2 if (is_x and (sex[x] == 1)) else 1
                            d = (d[0] + sc * da, d[1] + sc * sc * (val * val - obs[x] * obs[x]), d[2] + sc * da * y[x])
                        elif case[x]:
                            d = (d[0] + da, d[1])
                        else:
                            d = (d[0], d[1] + da)
                    nd[(nl, d)] = nd.get((nl, d), 0.0) + pr * q
            dist = nd
        fd = {}
        for (live, d), pr in dist.items():
            fd[d] = fd.get(d, 0.0) + pr
        if len(total) * len(fd) > 300000:
            skip = True
            break
        nt = {}
        for d1, p1 in total.items():
            for d2, p2 in fd.items():
                d = tuple(a + b for a, b in zip(d1, d2))
                nt[d] = nt.get(d, 0.0) + p1 * p2
        total = nt
    if skip:
        print(b[1], 'SKIP')
        continue
    if all(all(x == 0 for x in d) for d in total):
        print(b[1], 'NA')
        continue
    if y is None:
        if (not (ca1 + ua1)) or (not (cobs + uobs - ca1 - ua1)):
            print(b[1], 'NA')
            continue
        orig = chisq(ca1, cobs, ua1, uobs)
        stats = [(chisq(ca1 + dc, cobs, ua1 + du, uobs), pr) for (dc, du), pr in total.items()]
    else:
        if (n < 3) or (n * sgg - sg * sg <= 0):
            print(b[1], 'NA')
            continue
        orig = tsq(n, sy, syy, sg, sgg, sgy)
        stats = [(tsq(n, sy, syy, sg + dg, sgg + dgg, sgy + dgy), pr) for (dg, dgg, dgy), pr in total.items()]
    tol = EPS * max(1.0, orig)  # ties are recognized with relative tolerance
    gt = sum(pr for s, pr in stats if s > orig + tol)
    tie = sum(pr for s, pr in stats if orig - tol <= s <= orig + tol)
    print(b[1], '%.6f' % (gt + 0.5 * tie))

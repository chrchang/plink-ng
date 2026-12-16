# Writes small datasets for --assoc genedrop regression cases.  Each case is
# checked against an expectation derived by hand, not from plink's output.
#
# Usage: python3 make_review_cases.py {out prefix}
#
# {out}_fixdesc_{full,miss,absent}: 200 three-generation families on a null
#   (chr1 and chrX).  Grandparents GP x GM have a son F and two other
#   children; F x M have a daughter D.  F and D share a random case/control
#   status; everyone else is unphenotyped.  20 unrelated trios with a
#   phenotyped child keep every variant testable.  In 'miss', M's genotypes are all missing; in 'absent', M
#   isn't in the dataset.  If F were randomized while D is held fixed, the
#   F-D genotype correlation would be broken in the replicates only.
# {out}_maxundef: two trios with unphenotyped AB x AA parents; the case child
#   is AA at both variants, the control child is AB at v1 and AA at v2.
#   Under every pair of complement coins exactly one variant has discordant
#   children, so every replicate's max chi-square equals v1's observed
#   statistic: EMP2(v1) = 1.
# {out}_qtbig: one QT trio (AB father y=4, AA mother y=3, AB child y=4.0001):
#   the observed squared t-statistic is huge, half the redraws reproduce it,
#   and half give a smaller one, so EMP1 is about 0.25.
# {out}_qtconst: QT, all genotyped samples have y=3; one ungenotyped sample
#   has y=20.  The statistic is undefined: NA.
# {out}_mendelped: the pedigree from the Mendel-error discussion: paternal
#   grandparents AA x AB, father AA, mother AB, child CC (impossible).  The
#   father and child are phenotyped.  The whole connected pedigree is frozen
#   at the variant, so no genotype can change: NA.  (Cutting only the
#   child's incoming edges would randomize the father.)
# {out}_mendelsib: AC x AA parents with a CC case child (impossible) and an
#   AC control child.  The sibling is held fixed too, so max(T) gives NA.
# {out}_xfreeze: 100 four-generation chrX families on a stratified null
#   (1000 variants; allele frequencies differ by family stratum, and the
#   phenotyped grandmother's case/control status is her stratum).
#   Great-grandparents GGF x GGM have a daughter GM; GM x GF have a son S
#   with all calls missing; S x W have an observed daughter D.  20
#   independent trios with random phenotypes are added.  Whether S's
#   daughter is held fixed must not depend on GM's observed call (which is
#   being randomized); otherwise observed homozygotes are preferentially
#   randomized, and nearly every variant looks significant.
# {out}_qtcancel: AC x AA parents (unphenotyped) and four QT children: AA
#   3.00003, AA 3, AA 3, AC 7.  Of the 16 transmission patterns, the
#   observed one and its complement give the same (maximal) statistic, so
#   EMP1 = 0.5 * 2/16 = 0.0625 and EMP2 = 2/16 = 0.125.
# {out}_qtperfect: same parents, three QT children AA 3, AC 7, AC 7.  The
#   observed pattern and its complement are both perfect fits, so EMP1 =
#   0.5 * 2/8 = 0.125 and EMP2 = 0.25.
# {out}_qtshift: same parents, four QT children AA 3.00013, AA 3, AA 3,
#   AC 3.1, plus an unrelated ungenotyped sample with phenotype 20 (which
#   moves the phenotype mean far from the analyzed samples').  EMP1 =
#   0.0625, EMP2 = 0.125.
# {out}_xsibs: chrX, father with a missing call, AC mother, daughters AA and
#   CC (the father can't give A to one and C to the other), and a son.  The
#   pedigree has a Mendel error, so it's frozen: NA.
# {out}_xstray: as xsibs, but the daughters' father F is excluded with
#   --remove ({out}_xstray_rm.txt); the son's father G stays.  F is still
#   named by both daughters, so they must share his allele: NA.
# {out}_xstray2: daughter D2's mother M2 is excluded too, so D2 is outside
#   the pedigree, linked to it only through F: NA.
# {out}_xstray3: as xstray2, but D2 is AC (consistent): not frozen.
# {out}_autostray: chr1.  Excluded father F (same removal list) has
#   daughter D1 by AA mother M1, with D1 CC (an autosomal Mendel error),
#   and AC daughter M2 by excluded mother GM; M2 has four phenotyped
#   children by AA father P.  On autosomes, F
#   doesn't connect the two families, so the second isn't frozen; the
#   result must not change when D1's sex is unknown ({out}_autostray0).
# {out}_qttiny: AC x AA parents (unphenotyped), QT children AA 0, AC 1e-6,
#   AC 2e-6, plus an unrelated ungenotyped sample with phenotype 10.
#   EMP1 = 0.5 * 4/8 = 0.25, EMP2 = 0.5.
# {out}_glmwarm: AC x AA parents (unphenotyped), 20 children; cases 6 AC
#   4 AA, controls 1 AC 9 AA.  Each child's genotype is an independent fair
#   coin, so with the 2x2 Wald statistic (logistic), exact EMP1 = 0.035089
#   (conditional on the 99.61% of replicates with a finite MLE).
# {out}_glmwarm9: same, but cases 9 AC 1 AA: still only 0.39% of
#   replicates lack a finite MLE.
# {out}_glmgtyp: QT, --linear genotypic.  Child 1 (AC x AA parents) is AA
#   with QT 4, child 2 (AC x CC parents) is CC with QT 5, and two founders
#   are AC with QT 2 and 3.  Only the observed transmission pattern gives a
#   full-rank genotypic regression, so every successful replicate ties:
#   EMP1 ~= 0.5, EMP2 = 1 (replicates whose regressions all fail don't
#   count).
# {out}_glmgtyp2: the same, plus variant v2 on chromosome 2 whose genotypic
#   regression always succeeds, with statistic 0.111111 or 1.5.  EMP2 uses
#   one reference distribution (every replicate has a defined maximum
#   now), so v1's EMP2 ~= 0.25 < EMP1 ~= 0.5.
# {out}_glmlink: six trios (AC/AC fathers, AA/AA mothers, unphenotyped) and
#   two linked variants; children 1-3 (QT 3, 4, 5) have paternal haplotypes
#   AA/CC, children 4-6 (QT 8, 9, 10) AC/CA.  Observed: children 1-3
#   received CC (AC at both variants) and children 4-6 received AC (AA at
#   v1, AC at v2), so v1 attains its maximal |t| and v2 is monomorphic.
#   Exactly 4 of the 64 transmission patterns attain that maximum (2 per
#   variant), so v1's EMP2 = 4/64.
# {out}_glmqsep: AB x AA parents, 11 male children; cases 7 AB 0 AA,
#   controls 3 AB 1 AA: quasi-separated, so the observed logistic
#   regression fails (NA).  (In this sample order, Newton's coefficient
#   updates used to vanish spuriously once fitted probabilities rounded to
#   0 or 1.)
# {out}_glmord0, {out}_glmord1: the same parents, 5 male children (case AB,
#   case AA, control AB, two controls AA) in two orders.  Every replicate
#   regression that has a finite MLE ties the observed one, so EMP1 ~= 0.5
#   and EMP2 = 1 in both orders.
# {out}_glmout: logistic with a covariate ({out}_glmout.cov).  One
#   randomized child (AB x AA parents; AB case, covariate 1), and fixed
#   samples: AA/cov 0 (1 case, 3 controls), AA/cov 1 (3, 1), AB/cov 0 (1, 3),
#   AB/cov 1 (5, 1), and an AA case with covariate 12, whose fitted
#   probability is within ~1e-13 of 1.  Both transmissions have a finite
#   MLE (Wald 0.098184 observed, 0.010580 otherwise), so EMP1 = 0.25 with
#   every replicate counted, and EMP2 = 0.5.  {out}_glmout9350.cov changes
#   the outlying covariate to 9350, which drives the covariate's
#   information ratio to ~1e-8 without separation.
# {out}_fisher0: 300 AA cases, 300 CC controls, and an AC case child of
#   unphenotyped AC x AA parents.  Every Fisher p-value underflows to 0, so
#   EMP2 = 1.
import random
import sys

out = sys.argv[1]


def write(name, rows, chroms):
    with open('%s_%s.ped' % (out, name), 'w') as f:
        for r in rows:
            f.write(' '.join(r) + '\n')
    with open('%s_%s.map' % (out, name), 'w') as f:
        for v, c in enumerate(chroms):
            f.write('%s v%d 0 %d\n' % (c, v + 1, 1000 * (v + 1)))


def fixdesc():
    rng = random.Random(5)
    nauto = 1500
    nx = 1500
    chroms = ['1'] * nauto + ['23'] * nx
    freqs = [rng.uniform(0.2, 0.5) for _ in chroms]

    def founder(sex):
        g = []
        for c, fr in zip(chroms, freqs):
            if (c == '23') and (sex == 1):
                a = rng.random() < fr
                g.append((a, a))
            else:
                g.append((rng.random() < fr, rng.random() < fr))
        return g

    def child(fg, mg, sex):
        g = []
        for c, a, b in zip(chroms, fg, mg):
            if c == '1':
                g.append((rng.choice(a), rng.choice(b)))
            elif sex == 1:
                x = rng.choice(b)
                g.append((x, x))
            else:
                g.append((a[0], rng.choice(b)))
        return g

    fams = []
    for fi in range(200):
        fid = 'F%d' % fi
        gp = founder(1)
        gm = founder(2)
        f = child(gp, gm, 1)
        sibs = [child(gp, gm, s) for s in (1, 2)]
        m = founder(2)
        d = child(f, m, 2)
        st = rng.choice('12')
        fams.append((fid, gp, gm, f, sibs, m, d, st))
    trios = []
    for ti in range(20):
        p = founder(1)
        q = founder(2)
        sex = rng.choice([1, 2])
        trios.append(('T%d' % ti, p, q, child(p, q, sex), sex, rng.choice('12')))

    def gstr(g):
        return ['%s %s' % ('A' if a else 'C', 'A' if b else 'C') for a, b in g]

    for mode in ('full', 'miss', 'absent'):
        rows = []
        for fid, gp, gm, f, sibs, m, d, st in fams:
            rows.append([fid, 'GP', '0', '0', '1', '-9'] + gstr(gp))
            rows.append([fid, 'GM', '0', '0', '2', '-9'] + gstr(gm))
            rows.append([fid, 'F', 'GP', 'GM', '1', st] + gstr(f))
            for j, s in enumerate(sibs):
                rows.append([fid, 'S%d' % j, 'GP', 'GM', str(j + 1), '-9'] + gstr(s))
            if mode == 'full':
                rows.append([fid, 'M', '0', '0', '2', '-9'] + gstr(m))
            elif mode == 'miss':
                rows.append([fid, 'M', '0', '0', '2', '-9'] + ['0 0'] * len(chroms))
            rows.append([fid, 'D', 'F', 'M', '2', st] + gstr(d))
        for tid, p, q, k, sex, st in trios:
            rows.append([tid, 'P', '0', '0', '1', '-9'] + gstr(p))
            rows.append([tid, 'M', '0', '0', '2', '-9'] + gstr(q))
            rows.append([tid, 'K', 'P', 'M', str(sex), st] + gstr(k))
        write('fixdesc_' + mode, rows, chroms)


fixdesc()
write('maxundef', [
    ['T1', 'P', '0', '0', '1', '-9', 'A C', 'A C'],
    ['T1', 'M', '0', '0', '2', '-9', 'A A', 'A A'],
    ['T1', 'K', 'P', 'M', '1', '2', 'A A', 'A A'],
    ['T2', 'P', '0', '0', '1', '-9', 'A C', 'A C'],
    ['T2', 'M', '0', '0', '2', '-9', 'A A', 'A A'],
    ['T2', 'K', 'P', 'M', '1', '1', 'A C', 'A A']], ['1', '1'])
write('qtbig', [
    ['T', 'P', '0', '0', '1', '4', 'A C'],
    ['T', 'M', '0', '0', '2', '3', 'A A'],
    ['T', 'K', 'P', 'M', '1', '4.0001', 'A C']], ['1'])
write('qtconst', [
    ['T', 'P', '0', '0', '1', '3', 'A C'],
    ['T', 'M', '0', '0', '2', '3', 'A A'],
    ['T', 'K', 'P', 'M', '1', '3', 'A C'],
    ['U1', 'U', '0', '0', '1', '3', 'A C'],
    ['U2', 'U', '0', '0', '2', '3', 'C C'],
    ['U3', 'U', '0', '0', '1', '3', 'A A'],
    ['U4', 'U', '0', '0', '2', '20', '0 0']], ['1'])
def xfreeze():
    rng = random.Random(9)
    nvar = 1000
    fr = [[rng.uniform(0.05, 0.3) for _ in range(nvar)]]
    fr.append([min(0.95, f + rng.uniform(0.4, 0.6)) for f in fr[0]])

    def founder(sex, st):
        g = []
        for f in fr[st]:
            if sex == 1:
                a = rng.random() < f
                g.append((a, a))
            else:
                g.append((rng.random() < f, rng.random() < f))
        return g

    def child(fg, mg, sex):
        g = []
        for a, b in zip(fg, mg):
            x = rng.choice(b)
            g.append((x, x) if sex == 1 else (a[0], x))
        return g

    def gstr(g):
        return ['%s %s' % ('A' if a else 'C', 'A' if b else 'C') for a, b in g]

    rows = []
    for fi in range(100):
        st = fi % 2
        fid = 'F%d' % fi
        ggf = founder(1, st)
        ggm = founder(2, st)
        gm = child(ggf, ggm, 2)
        gf = founder(1, st)
        son = child(gf, gm, 1)
        w = founder(2, st)
        d = child(son, w, 2)
        rows.append([fid, 'GGF', '0', '0', '1', '-9'] + gstr(ggf))
        rows.append([fid, 'GGM', '0', '0', '2', '-9'] + gstr(ggm))
        rows.append([fid, 'GM', 'GGF', 'GGM', '2', '2' if st else '1'] + gstr(gm))
        rows.append([fid, 'GF', '0', '0', '1', '-9'] + gstr(gf))
        rows.append([fid, 'S', 'GF', 'GM', '1', '-9'] + ['0 0'] * nvar)
        rows.append([fid, 'W', '0', '0', '2', '-9'] + gstr(w))
        rows.append([fid, 'D', 'S', 'W', '2', '-9'] + gstr(d))
    for ti in range(20):
        p = founder(1, 0)
        q = founder(2, 0)
        sex = rng.choice([1, 2])
        rows.append(['T%d' % ti, 'P', '0', '0', '1', '-9'] + gstr(p))
        rows.append(['T%d' % ti, 'M', '0', '0', '2', '-9'] + gstr(q))
        rows.append(['T%d' % ti, 'K', 'P', 'M', str(sex), rng.choice('12')] + gstr(child(p, q, sex)))
    write('xfreeze', rows, ['23'] * nvar)


xfreeze()
write('qtcancel', [
    ['T', 'P', '0', '0', '1', '-9', 'A C'],
    ['T', 'M', '0', '0', '2', '-9', 'A A'],
    ['T', 'K1', 'P', 'M', '1', '3.00003', 'A A'],
    ['T', 'K2', 'P', 'M', '1', '3', 'A A'],
    ['T', 'K3', 'P', 'M', '2', '3', 'A A'],
    ['T', 'K4', 'P', 'M', '2', '7', 'A C']], ['1'])
write('qtperfect', [
    ['T', 'P', '0', '0', '1', '-9', 'A C'],
    ['T', 'M', '0', '0', '2', '-9', 'A A'],
    ['T', 'K1', 'P', 'M', '1', '3', 'A A'],
    ['T', 'K2', 'P', 'M', '1', '7', 'A C'],
    ['T', 'K3', 'P', 'M', '2', '7', 'A C']], ['1'])
write('qtshift', [
    ['T', 'P', '0', '0', '1', '-9', 'A C'],
    ['T', 'M', '0', '0', '2', '-9', 'A A'],
    ['T', 'K1', 'P', 'M', '1', '3.00013', 'A A'],
    ['T', 'K2', 'P', 'M', '1', '3', 'A A'],
    ['T', 'K3', 'P', 'M', '2', '3', 'A A'],
    ['T', 'K4', 'P', 'M', '2', '3.1', 'A C'],
    ['U', 'U1', '0', '0', '1', '20', '0 0']], ['1'])
write('xsibs', [
    ['X', 'P', '0', '0', '1', '-9', '0 0'],
    ['X', 'M', '0', '0', '2', '-9', 'A C'],
    ['X', 'D1', 'P', 'M', '2', '1', 'A A'],
    ['X', 'D2', 'P', 'M', '2', '1', 'C C'],
    ['X', 'S', 'P', 'M', '1', '2', 'A A']], ['23'])
def xstray(d2, d2geno):
    rows = [['X', 'F', '0', '0', '1', '-9', '0 0'],
            ['X', 'G', '0', '0', '1', '-9', '0 0'],
            ['X', 'M', '0', '0', '2', '-9', 'A C'],
            ['X', 'M2', '0', '0', '2', '-9', 'A C'],
            ['X', 'D1', 'F', 'M', '2', '1', 'A A'],
            ['X', 'D2', 'F', d2, '2', '1', d2geno],
            ['X', 'S', 'G', 'M', '1', '2', 'A A']]
    return rows


write('xstray', xstray('M', 'C C'), ['23'])
write('xstray2', xstray('M2', 'C C'), ['23'])
write('xstray3', xstray('M2', 'A C'), ['23'])
def autostray(d1sex):
    return [['A', 'F', '0', '0', '1', '-9', 'A A'],
            ['A', 'GM', '0', '0', '2', '-9', 'A A'],
            ['A', 'M1', '0', '0', '2', '-9', 'A A'],
            ['A', 'D1', 'F', 'M1', d1sex, '-9', 'C C'],
            ['A', 'M2', 'F', 'GM', '2', '-9', 'A C'],
            ['A', 'P', '0', '0', '1', '-9', 'A A'],
            ['A', 'K1', 'P', 'M2', '1', '2', 'A C'],
            ['A', 'K2', 'P', 'M2', '2', '2', 'A C'],
            ['A', 'K3', 'P', 'M2', '1', '1', 'A A'],
            ['A', 'K4', 'P', 'M2', '2', '1', 'A A']]


write('autostray', autostray('2'), ['1'])
write('autostray0', autostray('0'), ['1'])
write('qttiny', [
    ['T', 'P', '0', '0', '1', '-9', 'A C'],
    ['T', 'M', '0', '0', '2', '-9', 'A A'],
    ['T', 'K1', 'P', 'M', '1', '0', 'A A'],
    ['T', 'K2', 'P', 'M', '1', '0.000001', 'A C'],
    ['T', 'K3', 'P', 'M', '2', '0.000002', 'A C'],
    ['U', 'U1', '0', '0', '1', '10', '0 0']], ['1'])
with open('%s_xstray_rm.txt' % out, 'w') as f:
    f.write('X F\nX M2\nA F\nA GM\n')
def kids2x2(case_ac, case_aa, ctrl_ac, ctrl_aa, order_seed=None):
    rows = [['W', 'P', '0', '0', '1', '-9', 'A C'],
            ['W', 'M', '0', '0', '2', '-9', 'A A']]
    kids = [('2', 'A C')] * case_ac + [('2', 'A A')] * case_aa + [('1', 'A C')] * ctrl_ac + [('1', 'A A')] * ctrl_aa
    if order_seed is not None:
        random.Random(order_seed).shuffle(kids)
    for i, (ph, g) in enumerate(kids):
        rows.append(['W', 'K%d' % i, 'P', 'M', str(1 + (i % 2)), ph, g])
    return rows


write('glmwarm', kids2x2(6, 4, 1, 9), ['1'])
write('glmwarm9', kids2x2(9, 1, 1, 9), ['1'])
write('glmgtyp', [
    ['G1', 'P', '0', '0', '1', '-9', 'A C'],
    ['G1', 'M', '0', '0', '2', '-9', 'A A'],
    ['G1', 'K', 'P', 'M', '1', '4', 'A A'],
    ['G2', 'P', '0', '0', '1', '-9', 'A C'],
    ['G2', 'M', '0', '0', '2', '-9', 'C C'],
    ['G2', 'K', 'P', 'M', '1', '5', 'C C'],
    ['F1', 'I', '0', '0', '2', '2', 'A C'],
    ['F2', 'I', '0', '0', '2', '3', 'A C']], ['1'])
def sibs(children):
    rows = [['F', 'dad', '0', '0', '1', '-9', 'A B'],
            ['F', 'mom', '0', '0', '2', '-9', 'A A']]
    for i, c in enumerate(children.split()):
        rows.append(['F', 'c%d' % i, 'dad', 'mom', '1', c[0], 'A ' + c[1]])
    return rows


write('glmgtyp2', [
    ['G1', 'P', '0', '0', '1', '-9', 'A C', 'C C'],
    ['G1', 'M', '0', '0', '2', '-9', 'A A', 'C C'],
    ['G1', 'K', 'P', 'M', '1', '4', 'A A', 'C C'],
    ['G2', 'P', '0', '0', '1', '-9', 'A C', 'A C'],
    ['G2', 'M', '0', '0', '2', '-9', 'C C', 'A A'],
    ['G2', 'K', 'P', 'M', '1', '5', 'C C', 'A A'],
    ['F1', 'I', '0', '0', '1', '2', 'A C', 'A A'],
    ['F2', 'I', '0', '0', '2', '3', 'A C', 'A C']], ['1', '2'])
link_rows = []
for j, qt in enumerate([3, 4, 5, 8, 9, 10]):
    # children 1-3 received the father's C-C haplotype (of A-A/C-C),
    # children 4-6 his A-C haplotype (of A-C/C-A)
    kid = ['A C', 'A C'] if j < 3 else ['A A', 'A C']
    link_rows.append(['L%d' % j, 'P', '0', '0', '1', '-9', 'A C', 'A C'])
    link_rows.append(['L%d' % j, 'M', '0', '0', '2', '-9', 'A A', 'A A'])
    link_rows.append(['L%d' % j, 'K', 'P', 'M', '1', str(qt)] + kid)
write('glmlink', link_rows, ['1', '1'])
write('glmqsep', sibs('2B 2B 1A 1B 2B 2B 1B 2B 1B 2B 2B'), ['1'])
write('glmord0', sibs('2B 2A 1B 1A 1A'), ['1'])
write('glmord1', sibs('2B 2A 1A 1B 1A'), ['1'])
def glmout():
    rows = [['K', 'dad', '0', '0', '1', '-9', 'A B'],
            ['K', 'mom', '0', '0', '2', '-9', 'A A'],
            ['K', 'kid', 'dad', 'mom', '1', '2', 'A B']]
    covs = [('K', 'kid', 1)]
    idx = 0
    for geno, cov, ncase, nctrl in [('A A', 0, 1, 3), ('A A', 1, 3, 1), ('A B', 0, 1, 3), ('A B', 1, 5, 1), ('A A', 12, 1, 0)]:
        for ph in ['2'] * ncase + ['1'] * nctrl:
            fid = 'U%d' % idx
            idx += 1
            rows.append([fid, 'I', '0', '0', '1', ph, geno])
            covs.append((fid, 'I', cov))
    with open('%s_glmout.cov' % out, 'w') as f:
        for fid, iid, cov in covs:
            f.write('%s %s %d\n' % (fid, iid, cov))
    # the same, with the outlying covariate value 9350: it dominates the
    # unweighted information, but the fit is still finite and well-conditioned
    with open('%s_glmout9350.cov' % out, 'w') as f:
        for fid, iid, cov in covs:
            f.write('%s %s %d\n' % (fid, iid, 9350 if cov == 12 else cov))
    return rows


write('glmout', glmout(), ['1'])
write('mendelped', [
    ['P', 'GF', '0', '0', '1', '-9', 'A A'],
    ['P', 'GM', '0', '0', '2', '-9', 'A C'],
    ['P', 'F', 'GF', 'GM', '1', '2', 'A A'],
    ['P', 'M', '0', '0', '2', '-9', 'A C'],
    ['P', 'K', 'F', 'M', '2', '1', 'C C']], ['1'])
write('mendelsib', [
    ['T', 'P', '0', '0', '1', '-9', 'A C'],
    ['T', 'M', '0', '0', '2', '-9', 'A A'],
    ['T', 'K1', 'P', 'M', '1', '2', 'C C'],
    ['T', 'K2', 'P', 'M', '2', '1', 'A C']], ['1'])
rows = [['T', 'P', '0', '0', '1', '-9', 'A C'],
        ['T', 'M', '0', '0', '2', '-9', 'A A'],
        ['T', 'K', 'P', 'M', '1', '2', 'A C']]
for i in range(300):
    rows.append(['A%d' % i, 'U', '0', '0', '1', '2', 'A A'])
    rows.append(['C%d' % i, 'U', '0', '0', '1', '1', 'C C'])
write('fisher0', rows, ['1'])

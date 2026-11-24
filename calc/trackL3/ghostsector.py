"""Track L3: two-loop C_A S_2 ghost sector in BMHV ("B", with BM one-loop counterterms) and NDR ("N", MS-bar),
general covariant gauge xi, p-hat = 0.

Functions (all amputated 1PI, normalised to the tree, F = 1 + a C_A F1 + a^2 C_A S_2 F2 + ...):
  ghost self-energy  cbar(p) c(-p)                    [validation: must reproduce calc/trackL2 gt1, gt2]
  ghost-gluon vertex cbar(p out) G_mu(p in) c(0 in)    [Taylor kinematics: zero incoming ghost momentum]
  zeta-ghost-ghost   zeta(-p) c(p) c(0)
Diagrams are built from explicit Feynman rules (Peskin conventions):
  ghost prop i/q^2, gluon prop -i P(q)/q^2 with P = g - (1-xi) qq/q^2, fermion prop i qslash/q^2,
  cbar^a G^b_mu c^c vertex  -g f^{abc} p'_mu (p' = momentum of the outgoing antighost line),
  three-gluon g f^{abc} V (Peskin, all momenta incoming) = algebra.v3, fermion vertex i g gammabar^mu P_R T^a,
  loop measure int d^dk/(2pi)^d = (i/16pi^2) * engine measure; 1/q^2 = -1/D.
The constants (powers of i, colour) are multiplied out by hand below; colour factors are computed with SU(2)
structure constants (C_A = 2) and are exact multiples of C_A f^{abc}.  The zeta-c-c vertex overall sign
(Grassmann ordering) is fixed by the one-loop NDR pole +C_A xi/(2 eps) of 2610.38618 (one-loop S_sct^{zeta cc}).
Fermion-loop dressing of a gluon line: P/D -> (P/D) X (P/D) * a S_2, X = loop (1/2 tr / D D) - K, with K the
one-loop S_2 counterterms (singular, BMHV evanescent, BMHV finite) exactly as in calc/trackL2/twoloop.py.
Three-gluon S_2 counterterm: V -> (-2/(3 eps) + [B] 1/6) Vbar.   Run: python -I ghostsector.py  (about 1 min)."""
import sys
import os
import site
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'trackL2'))
sys.path.append(site.getusersitepackages())
import time
from itertools import product
import sympy as sp
from flint import fmpq as Q
from common2 import (A, ONE, GX, Kv, Lv, Pv, KP, LP, idx, vec, vneg, num, wick1, wick2, Res, sE, sL, sXi, cl, h11)
from algebra import vadd
from engine import Rat, fmpq_poly

INV_EPS = Rat(fmpq_poly([1]), fmpq_poly([0, 1]))
R = sp.Rational

# ------------------------------------------------------------------ family of denominators
FAM = [vec(K=1), vec(K=1, P=1), vec(L=1), vec(L=1, P=1), vec(K=1, L=-1)]


def line_of(q):
    for n, f in enumerate(FAM):
        if q == f or q == vneg(f) or tuple(sorted(vneg(q))) == f:
            return n
    raise ValueError('momentum not in family: %s' % (q,))


def V(*vs):
    return vadd(*vs)


def gl_opts(i, j, q):
    return [(A.pair('D', i, j), 0), (A.mul(A.pair('D', i, q), A.pair('D', j, q)), 1)]


def integ(factors, dens, glines, loops):
    """sum over gluon-propagator numerator choices; dens: list of momenta (one power each), glines (i, j, q)"""
    tot = Res()
    a0 = [0] * 5
    for q in dens:
        a0[line_of(q)] += 1
    for choice in product(*[gl_opts(*g) for g in glines]):
        a = list(a0)
        fac = ONE
        ex = list(factors)
        for (e, lng), g in zip(choice, glines):
            ex.append(e)
            if lng:
                a[line_of(g[2])] += 1
                fac = fac * GX
        n = num(A.mul(*ex)) * fac
        if n.is_zero():
            continue
        tot = tot + (wick2(n, a) if loops == 2 else wick1(n, a[:2]))
    return tot


def ser(r, fac=None):
    if fac is not None:
        r = r * fac
    return sp.expand(r.series(0))


# ------------------------------------------------------------------ colour (SU(2): f = epsilon, C_A = 2)
def eps3(a, b, c):
    return sp.LeviCivita(a, b, c)


def colour3(fn):
    """fn(a, b, c, sum-index-tuple) -> value; returns coefficient kappa in  col^{abc} = kappa C_A f^{abc}"""
    rng = range(3)
    s = 0
    for a, b, c in product(rng, rng, rng):
        v = fn(a, b, c)
        s += v * eps3(a, b, c)
    return sp.nsimplify(s / 6 / 2)


def colA():
    return colour3(lambda a, b, c: sum(eps3(a, e, x) * eps3(x, b, y) * eps3(y, e, c)
                                       for e in range(3) for x in range(3) for y in range(3)))


def colB():
    return colour3(lambda a, b, c: sum(eps3(a, e1, y) * eps3(y, e2, c) * eps3(b, e1, e2)
                                       for e1 in range(3) for e2 in range(3) for y in range(3)))


def colZ():
    return colour3(lambda a, b, c: sum(eps3(x, e, b) * eps3(y, e, c) * eps3(a, x, y)
                                       for e in range(3) for x in range(3) for y in range(3)))


def colGh():
    """f^{aex} f^{xec} = kappa C_A delta^{ac}"""
    s = sum(eps3(0, e, x) * eps3(x, e, 0) for e in range(3) for x in range(3))
    return sp.nsimplify(s / 2)


# ------------------------------------------------------------------ gluon-line dressing
al, be = idx(71), idx(72)


def tr4(t, q, i, j):
    return A.add(A.smul(A.mul(A.pair(t, q, q), A.pair(t, i, j)), -1), A.mul(A.pair(t, i, q), A.pair(t, j, q)))


def bubble_momenta(q):
    if q == Kv:
        return Lv, V(Lv, vneg(Kv))           # l, l-k     (D3, D5)
    if q == KP:
        return LP, V(Lv, vneg(Kv))           # l+p, l-k   (D4, D5)
    raise ValueError(q)


def dressings(i, j, q, sc):
    """list of (name, factors, dens, glines, loops, multiplier) replacing the bare gluon line (i, j, q).
       multiplier: None, Rat or ('eps-1'); everything in units a S_2 (times the bare diagram constant)."""
    ty = 4 if sc == 'B' else 'D'
    out = []
    q1, q2 = bubble_momenta(q)
    tl = A.smul(A.trace([al, q1, be, q2], ty), Q(1, 2))
    out.append(('loop', [tl], [q, q, q1, q2], [(i, al, q), (be, j, q)], 2, None))
    Ks = A.smul(tr4(ty, q, al, be), Q(-2, 3))
    out.append(('Ks', [A.smul(Ks, -1)], [q, q], [(i, al, q), (be, j, q)], 1, INV_EPS))
    if sc == 'B':
        assert dict(q).get('K') == 1 and 'L' not in dict(q)
        Ke = A.smul(A.pair(4, al, be), ONE * Q(1, 3) * h11)
        out.append(('Ke', [A.smul(Ke, -1)], [q, q], [(i, al, q), (be, j, q)], 1, INV_EPS))
        Kf = A.add(A.smul(tr4(4, q, al, be), Q(5, 6)), A.smul(A.mul(A.pair(4, q, q), A.pair(4, al, be)), Q(1, 3)))
        out.append(('Kf', [A.smul(Kf, -1)], [q, q], [(i, al, q), (be, j, q)], 1, None))
    return out


def run(pieces):
    """pieces: list of (name, factors, dens, glines, loops, multiplier, const) -> dict name -> series"""
    res = {}
    for name, f, d, g, lp, mult, c in pieces:
        r = integ(f, d, g, lp)
        s = ser(r, mult) * c
        res[name] = res.get(name, 0) + sp.expand(s)
    return res


# ------------------------------------------------------------------ ghost self-energy (validation)
def ghost_se(sc):
    """ratio to tree i p^2:  one loop  -a C_A I  ->  F1 = colGh-normalised;  diagram = i a col I, I below"""
    n1, n2 = idx(1), idx(2)
    kap = colGh()                       # f^{aex} f^{xec} = kap C_A delta   (kap = -1)
    # diagram = g^2 col (-i)(i)(i)/(16pi^2) int p^{n1} (k+p)^{n2} P/(D1 D2) = i a col I ; ratio = diagram/(i p^2)
    c = kap
    base = [A.pair('D', n1, Pv), A.pair('D', n2, KP)]
    one = [('F1', base, [Kv, KP], [(n1, n2, Kv)], 1, None, c)]
    two = []
    for nm, f, d, g, lp, mult in dressings(n1, n2, Kv, sc):
        two.append((nm, base + f, d + [KP], g, lp, mult, c))
    return run(one), run(two)


# ------------------------------------------------------------------ ghost-gluon vertex, Taylor kinematics
def ghost_vertex(sc):
    """cbar^a(p out) G^b_mu(p in) c^c(0 in); tree -g f^{abc} p^mu.  Contract with p_mu (p^2 = 1)."""
    ty = 4 if sc == 'B' else 'D'
    mu, n1, n3, r1, r2 = idx(11), idx(12), idx(13), idx(14), idx(15)
    pmu = A.pair(ty, mu, Pv)                      # projection on the tree structure (external index 4-dim in B)
    kA, kB = colA(), colB()
    one, two = [], []
    # ---- A: gluon on the ghost line.  ghost y: k (D1); ghost x: k+p (D2); gluon V1->V3: k (D1)
    #      diagram = -g a col_A int N/(D1^2 D2) ; ratio to tree = a kA C_A int N.p
    baseA = [A.pair('D', n1, Pv), A.mul(A.pair('D', mu, KP), pmu), A.pair('D', n3, Kv)]
    one.append(('A', baseA, [Kv, Kv, KP], [(n1, n3, Kv)], 1, None, kA))
    for nm, f, d, g, lp, mult in dressings(n1, n3, Kv, sc):
        two.append(('A.' + nm, baseA + f, d + [Kv, KP], g, lp, mult, kA))
    # ---- B: external gluon on the three-gluon vertex.  ghost y: -k (D1); gluon b: -k (D1); gluon a: p+k (D2)
    #      V3 factor (-k)^{n3}; V1 factor p^{n1}; 3-vertex legs (mu, p), (r1, -(p+k)), (r2, k)
    #      diagram = -g a col_B int N/(D1^2 D2) ; ratio = a kB C_A int N.p
    v3 = lambda t: A.v3(t, (mu, Pv), (r1, vneg(KP)), (r2, Kv))
    baseB = lambda vx: [A.pair('D', n1, Pv), A.smul(A.pair('D', n3, Kv), -1), vx, pmu]
    gB = [(n1, r1, KP), (n3, r2, Kv)]
    one.append(('B', baseB(v3('D')), [Kv, Kv, KP], gB, 1, None, kB))
    for nm, f, d, g, lp, mult in dressings(n1, r1, KP, sc):          # dressing on gluon a (p+k)
        two.append(('Ba.' + nm, baseB(v3('D')) + f, d + [Kv, Kv], g + [(n3, r2, Kv)], lp, mult, kB))
    for nm, f, d, g, lp, mult in dressings(n3, r2, Kv, sc):          # dressing on gluon b (k)
        two.append(('Bb.' + nm, baseB(v3('D')) + f, d + [Kv, KP], [(n1, r1, KP)] + g, lp, mult, kB))
    # three-gluon S_2 counterterm: V -> (-2/(3eps)) Vbar_ty  (+ 1/6 Vbar in B)
    two.append(('B.GGGs', baseB(v3(ty)), [Kv, Kv, KP], gB, 1, INV_EPS, kB * R(-2, 3)))
    if sc == 'B':
        two.append(('B.GGGf', baseB(v3(4)), [Kv, Kv, KP], gB, 1, None, kB * R(1, 6)))
    # ---- C: fermion triangle instead of the three-gluon vertex: V -> (1/2)(t1 - t2), t = (1/2) tr / (D D D)
    #      orientation 1 (gamma^mu, gamma^r1, gamma^r2): fermion momenta q1 = -L-p, q2 = k-L, q3 = -L
    #      orientation 2 (gamma^mu, gamma^r2, gamma^r1): q1 = L, q2 = L-k, q3 = L+p
    mL = vneg(Lv)
    t1 = A.smul(A.trace([mu, V(mL, vneg(Pv)), r1, V(Kv, mL), r2, mL], ty), Q(1, 2))
    t2 = A.smul(A.trace([mu, Lv, r2, V(Lv, vneg(Kv)), r1, LP], ty), Q(1, 2))
    two.append(('C1', baseB(t1), [Kv, Kv, KP, V(Lv, Pv), V(Kv, mL), Lv], gB, 2, None, kB * R(1, 2)))
    two.append(('C2', baseB(t2), [Kv, Kv, KP, Lv, V(Lv, vneg(Kv)), LP], gB, 2, None, kB * R(-1, 2)))
    return run(one), run(two)


# ------------------------------------------------------------------ zeta c c, one ghost at zero momentum
def zeta_cc(sc, sign):
    """zeta^a(-p) c^b(p) c^c(0).  ghost y (V2->zeta): -k (D1); gluon V1->V2: -k (D1); ghost x (V1->zeta): p+k (D2).
       V2 factor (-k)^{n2}, V1 factor (p+k)^{n1}.  ratio = sign * kZ C_A int N (sign fixed by the one-loop pole)."""
    n1, n2 = idx(21), idx(22)
    kZ = colZ() * sign
    base = [A.pair('D', n1, KP), A.smul(A.pair('D', n2, Kv), -1)]
    one = [('T', base, [Kv, Kv, KP], [(n1, n2, Kv)], 1, None, kZ)]
    two = []
    for nm, f, d, g, lp, mult in dressings(n1, n2, Kv, sc):
        two.append(('T.' + nm, base + f, d + [Kv, KP], g, lp, mult, kZ))
    return run(one), run(two)


# ------------------------------------------------------------------ second kinematics (checks of locality of the remainders)
def ghost_vertex_q0(sc):
    """cbar^a(p out) G^b_mu(0) c^c(p in).  A: ghosts x, y both k+p (D2^2), gluon k (D1); V3 factor (k+p), V2 (k+p)^mu, V1 p.
       B: ghost y k+p (D2), gluons a, b both k (D1^2); 3-vertex legs (mu, 0), (r1, k), (r2, -k); V3 factor (k+p), V1 p.
       C: triangle, orientation 1 Tr[mu l r1 (l-k) r2 l], orientation 2 Tr[mu (l-k) r2 l r1 (l-k)].  Constants as in
       ghost_vertex (each diagram = -g a col int N)."""
    ty = 4 if sc == 'B' else 'D'
    mu, n1, n3, r1, r2 = idx(11), idx(12), idx(13), idx(14), idx(15)
    pmu = A.pair(ty, mu, Pv)
    kA, kB = colA(), colB()
    one, two = [], []
    baseA = [A.pair('D', n1, Pv), A.mul(A.pair('D', mu, KP), pmu), A.pair('D', n3, KP)]
    one.append(('A', baseA, [KP, KP, Kv], [(n1, n3, Kv)], 1, None, kA))
    for nm, f, d, g, lp, mult in dressings(n1, n3, Kv, sc):
        two.append(('A.' + nm, baseA + f, d + [KP, KP], g, lp, mult, kA))
    v3 = lambda t: A.v3(t, (mu, ()), (r1, Kv), (r2, vneg(Kv)))
    baseB = lambda vx: [A.pair('D', n1, Pv), A.pair('D', n3, KP), vx, pmu]
    gB = [(n1, r1, Kv), (n3, r2, Kv)]
    one.append(('B', baseB(v3('D')), [KP, Kv, Kv], gB, 1, None, kB))
    for nm, f, d, g, lp, mult in dressings(n1, r1, Kv, sc):
        two.append(('Ba.' + nm, baseB(v3('D')) + f, d + [KP, Kv], g + [(n3, r2, Kv)], lp, mult, kB))
    for nm, f, d, g, lp, mult in dressings(n3, r2, Kv, sc):
        two.append(('Bb.' + nm, baseB(v3('D')) + f, d + [KP, Kv], [(n1, r1, Kv)] + g, lp, mult, kB))
    two.append(('B.GGGs', baseB(v3(ty)), [KP, Kv, Kv], gB, 1, INV_EPS, kB * R(-2, 3)))
    if sc == 'B':
        two.append(('B.GGGf', baseB(v3(4)), [KP, Kv, Kv], gB, 1, None, kB * R(1, 6)))
    lmk = V(Lv, vneg(Kv))
    t1 = A.smul(A.trace([mu, Lv, r1, lmk, r2, Lv], ty), Q(1, 2))
    t2 = A.smul(A.trace([mu, lmk, r2, Lv, r1, lmk], ty), Q(1, 2))
    two.append(('C1', baseB(t1), [KP, Kv, Kv, Lv, Lv, lmk], gB, 2, None, kB * R(1, 2)))
    two.append(('C2', baseB(t2), [KP, Kv, Kv, lmk, lmk, Lv], gB, 2, None, kB * R(-1, 2)))
    return run(one), run(two)


def zeta_cc_q0(sc, sign):
    """zeta^a(0) c^b(p) c^c(-p).  ghost x (V1->zeta): p+k (D2), ghost y (V2->zeta): -(p+k) (D2), gluon V1->V2: -k (D1).
       V1 factor (p+k)^{n1}, V2 factor -(p+k)^{n2}.  Same constant and sign as zeta_cc."""
    n1, n2 = idx(21), idx(22)
    kZ = colZ() * sign
    base = [A.pair('D', n1, KP), A.smul(A.pair('D', n2, KP), -1)]
    one = [('T', base, [KP, KP, Kv], [(n1, n2, Kv)], 1, None, kZ)]
    two = []
    for nm, f, d, g, lp, mult in dressings(n1, n2, Kv, sc):
        two.append(('T.' + nm, base + f, d + [KP, KP], g, lp, mult, kZ))
    return run(one), run(two)


def total(d):
    return sp.expand(sum(d.values()))


def poles(x):
    x = sp.expand(x)
    return sp.expand(sum(t for t in sp.Add.make_args(x) if t.has(sE)))


def finite(x):
    return sp.expand(sp.expand(x) - poles(x))


def main():
    t0 = time.time()
    out = {}
    print('colour: f^{aex}f^{xec} =', colGh(), 'C_A delta;  A:', colA(), 'C_A f;  B:', colB(), 'C_A f;  zeta:', colZ(), 'C_A f')
    # fix the zeta-c-c sign from the one-loop NDR pole
    o, _ = zeta_cc('N', 1), None
    p1 = sp.expand(total(o[0])).coeff(sE, -1)
    sgn = sp.sign(sp.simplify(p1 / sXi)) * 1
    sgn = int(sgn)                 # want pole = + xi/2
    print('zeta-c-c: raw one-loop pole', p1, '-> sign', sgn)
    for sc in ('N', 'B'):
        print('==== scheme', sc, '(%.0f s)' % (time.time() - t0))
        for nm, fn in (('ghostSE', ghost_se), ('cGc', ghost_vertex), ('zcc', lambda s: zeta_cc(s, sgn)),
                       ('cGc_q0', ghost_vertex_q0), ('zcc_q0', lambda s: zeta_cc_q0(s, sgn))):
            o1, o2 = fn(sc)
            F1, F2 = total(o1), total(o2)
            out[sc, nm] = (F1, F2, o2)
            print('  %-8s one loop F1 =' % nm, cl(F1))
            for k, v in o2.items():
                print('      %-12s %s' % (k, cl(v)))
            print('  %-8s two loops C_A S_2 F2 =' % nm, cl(F2))
            sys.stdout.flush()
    return out


def analyse(out):
    X = sXi
    zG, zg = R(5, 6), -R(5, 12)
    print('==== analysis')
    rem = {}
    for nm in ('ghostSE', 'cGc', 'zcc', 'cGc_q0', 'zcc_q0'):
        F1N = finite(out['N', nm][0])
        F1B = finite(out['B', nm][0])
        assert sp.expand(F1N - F1B) == 0
        comp = sp.expand(2 * zg * F1N + zG * X * sp.diff(F1N, X))
        dF = sp.expand(out['B', nm][1] - out['N', nm][1])
        r = sp.expand(dF - comp)
        rem[nm] = r
        print('%-8s  NDR F2 poles: %s ;  NDR F2 finite: %s' % (nm, cl(poles(out['N', nm][1])), cl(finite(out['N', nm][1]))))
        print('%-8s  BMHV F2 poles: %s ;  BMHV F2 finite: %s' % (nm, cl(poles(out['B', nm][1])), cl(finite(out['B', nm][1]))))
        print('%-8s  B-N = %s ; composition = %s ; remainder = %s ; L-coefficient of remainder %s'
              % (nm, cl(dF), cl(comp), cl(r), sp.factor(r.coeff(sL, 1))))
    return rem


if __name__ == '__main__':
    o = main()
    rem = analyse(o)
    X = sXi
    dcc = finite(rem['ghostSE'])
    dv = finite(rem['cGc'])
    dz = finite(rem['zcc'])
    print('==== results (units a^2 C_A S_2, finite parts after MS-bar subtraction in both schemes)')
    print('Delta_cbarc  =', sp.factor(dcc))
    print('Delta_cbarGc =', sp.factor(dv))
    print('Delta_zetacc =', sp.factor(dz))
    print('second kinematics: Delta_cbarGc(q_G=0) - Delta_cbarGc(k_c=0) =', sp.factor(sp.expand(finite(rem['cGc_q0']) - dv)),
          ';  Delta_zetacc(q_zeta=0) - Delta_zetacc(k_c=0) =', sp.factor(sp.expand(finite(rem['zcc_q0']) - dz)))
    print('Delta_cbarGc - Delta_cbarc =', sp.factor(sp.expand(dv - dcc)))
    print('ST mismatch delta = Delta_zetacc - Delta_cbarGc =', sp.factor(sp.expand(dz - dv)), '  at xi=1:', sp.expand(dz - dv).subs(X, 1),
          '  (2610.38618/2504.06080 finite zeta counterterm +35/432 -> expect -35/432)')

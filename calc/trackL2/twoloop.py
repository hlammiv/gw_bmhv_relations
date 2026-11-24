"""Track L2, two loops, general gauge parameter xi: gluon (C_A S_2), fermion (C_2^2, C_2 S_2, C_2 C_A) and ghost (C_A S_2)
two-point functions, BMHV ("B": fermion traces / external indices 4-dim, one-loop counterterms of 2004.14398 with the
P_R kinetic counterterm of 2504.06080/2610.38618) and NDR ("N": all d-dim, MS-bar).  phat = 0.
Port of calc/trackL/l1_gluon_S2.wl, l2_fermion_SE.wl and calc/refL/g4_ghost.wl (diagram list and normalisation),
with every gluon propagator g^{mu nu}/D -> [g^{mu nu} + (1-xi) q^mu q^nu / D]/D  (D = -q^2).
Units: one loop a = g^2/16pi^2 (times colour), two loops a^2.  Run:  python3 twoloop.py  (about a minute)."""
import sys
import time
from itertools import product
import sympy as sp
from common2 import (A, ctx, ONE, GX, DD, Kv, Lv, Pv, KP, LP, KmL, LmK, idx, vec, vneg, num, wick1, wick2, Res,
                     sE, sL, sXi, z3, cl, TNs, trunc, xi, eps)
from engine import Rat, fmpq_poly

R = sp.Rational
from flint import fmpq as Q
XI = sXi


def glprop(i, j, q):
    """list of (expr, extra power, xi factor) for a gluon propagator numerator between indices i, j, momentum q"""
    return [(A.pair('D', i, j), 0, ONE), (A.mul(A.pair('D', i, q), A.pair('D', j, q)), 1, GX)]


def diag(base, glines, a, loops=2, proj=None):
    """base: list of expressions; glines: list of (i, j, q, line);  a: tuple of indices; returns Res"""
    tot = Res()
    opts = [glprop(i, j, q) for (i, j, q, ln) in glines]
    for choice in product(*opts):
        aa = list(a)
        fac = ONE
        ex = list(base)
        for (e, inc, f), (i, j, q, ln) in zip(choice, glines):
            ex.append(e)
            aa[ln] += inc
            fac = fac * f
        e = A.mul(*ex) if proj is None else A.mul(proj, *ex)
        n = num(e) * fac
        if n.is_zero():
            continue
        tot = tot + (wick2(n, aa) if loops == 2 else wick1(n, aa[:2]))
    return tot


def S(sc):
    return 4 if sc == 'B' else 'D'


def ser(r, fac=None, order=0):
    if fac is not None:
        r = r * fac
    return sp.expand(r.series(order))


def ratc(c0, c1=0):
    """Rat(c0 + c1 eps) helper; use for 1/eps via Rat(1, eps)"""
    return Rat(fmpq_poly([c0, c1]))


INV_EPS = Rat(fmpq_poly([1]), fmpq_poly([0, 1]))


def xipoly(c0, c1):
    """ring element c0 + c1 xi"""
    c0, c1 = sp.Rational(c0), sp.Rational(c1)
    return ONE * Q(int(c0.p), int(c0.q)) + xi * Q(int(c1.p), int(c1.q))


# ===================================================================== gluon self-energy
mu, nu, al, be, al2, s_, al_, be_, al2_, s2_ = (idx(n) for n in (8, 9, 1, 2, 3, 4, 11, 12, 13, 14))


def gluon(sc):
    ty = S(sc)
    out = {}
    for pj in ('G', 'Q'):
        ext = A.pair(ty, mu, nu) if pj == 'G' else A.mul(A.pair(ty, mu, Pv), A.pair(ty, nu, Pv))
        r = {}
        vA = A.v3('D', (mu, Pv), (al_, Kv), (be_, vneg(KP)))
        vB = lambda i, j: A.v3('D', (nu, vneg(Pv)), (i, vneg(Kv)), (j, KP))
        # one-loop YM: gluon loop (lines 0: k, 1: k+p) and ghost loop
        r['YMgl'] = diag([ext, vA, vB(al2_, s2_)], [(al_, al2_, Kv, 0), (be_, s2_, KP, 1)], (1, 1), loops=1) * Q(-1, 2)
        r['YMgh'] = Res() - wick1(num(A.mul(ext, A.pair('D', mu, KP), A.pair('D', nu, Kv))), (1, 1))
        # one-loop fermion loop (S_2)
        r['one'] = Res() - wick1(num(A.mul(ext, A.smul(A.trace([mu, Kv, nu, KP], ty), ratq(1, 2)))), (1, 1))
        # (i) V: fermion lines k, k+p, l+p, l ; gluon k-l (line 4)
        tV = A.smul(A.trace([mu, KP, s_, LP, nu, Lv, s2_, Kv], ty), ratq(1, 2))
        r['V'] = diag([ext, tV], [(s_, s2_, KmL, 4)], (1, 1, 1, 1, 1)) * Q(-1, 2)
        # (ii) triangle + three-gluon vertex: gluons on lines 0 (k), 1 (k+p); fermion l (2), l+p (3), l-k (4)
        t3 = A.smul(A.trace([nu, LP, be, LmK, al, Lv], ty), ratq(1, 2))
        r['B1'] = diag([ext, vA, t3], [(al_, al, Kv, 0), (be_, be, KP, 1)], (1, 1, 1, 1, 1))
        # (iii) gluon loop with fermion-loop insertion: two gluons on line 0, one on line 1; fermion loop l, l-k
        t2 = A.smul(A.trace([al, Lv, al2, LmK], ty), ratq(1, 2))
        r['C'] = diag([ext, vA, vB(idx(23), s2_), t2], [(al_, al, Kv, 0), (al2, idx(23), Kv, 0), (be_, s2_, KP, 1)],
                      (2, 1, 1, 0, 1)) * (-1)
        # (vi) gluon loop with S_2 two-point counterterms K^{al al2}
        if sc == 'B':
            tr4 = A.add(A.smul(A.mul(A.pair(4, Kv, Kv), A.pair(4, al, al2)), -1), A.mul(A.pair(4, al, Kv), A.pair(4, al2, Kv)))
            Ks = A.add(A.smul(tr4, ratq(-2, 3)), A.smul(A.pair(4, al, al2), ratq(1, 3) * G_h11()))
            Kf = A.add(A.smul(tr4, ratq(5, 6)), A.smul(A.mul(A.pair(4, Kv, Kv), A.pair(4, al, al2)), ratq(1, 3)))
        else:
            trD = A.add(A.smul(A.mul(A.pair('D', Kv, Kv), A.pair('D', al, al2)), -1), A.mul(A.pair('D', al, Kv), A.pair('D', al2, Kv)))
            Ks = A.smul(trD, ratq(-2, 3))
            Kf = None
        gl3 = [(al_, al, Kv, 0), (al2, idx(23), Kv, 0), (be_, s2_, KP, 1)]
        r['E2s'] = diag([ext, vA, vB(idx(23), s2_), Ks], gl3, (2, 1), loops=1) * INV_EPS
        r['E2f'] = diag([ext, vA, vB(idx(23), s2_), Kf], gl3, (2, 1), loops=1) if Kf is not None else Res()
        # (vii) three-gluon counterterm (S_2): singular -2/(3 eps) (4-dim in B), finite 1/6 (B)
        vAct = A.v3(ty, (mu, Pv), (al, Kv), (be, vneg(KP)))
        e3 = diag([ext, vAct, vB(al2_, s2_)], [(al, al2_, Kv, 0), (be, s2_, KP, 1)], (1, 1), loops=1) * (-1)
        r['E3s'] = e3 * Rat(fmpq_poly([-2]), fmpq_poly([0, 3]))
        r['E3f'] = e3 * Rat(fmpq_poly([1, 0]), fmpq_poly([6])) if sc == 'B' else Res()
        out[pj] = r
    return out


def ratq(p, q):
    from flint import fmpq
    return ONE * fmpq(p, q)


def G_h11():
    from common2 import h11
    return h11


def TNdict(out, keys, dG, extra=None):
    """sum of pieces -> (T, N) series"""
    g = sum((out['G'][k] for k in keys), Res())
    q = sum((out['Q'][k] for k in keys), Res())
    return TNs(ser(g), ser(q), dG)


# ===================================================================== fermion self-energy
r_, s3_, ia, ib, ic = (idx(n) for n in (31, 32, 33, 34, 35))
ra, rb, sa, sb, ca, cb = (idx(n) for n in (41, 42, 43, 44, 45, 46))


def fermion(sc):
    ty = S(sc)
    proj = A.smul(A.scalar(1), ratq(1, 4))       # 1/(4 P^2) at P = 1; the Pv is put in the trace
    Sx = lambda lst: A.trace([Pv] + lst, ty)
    r = {}
    r['I1'] = diag([proj, Sx([ra, KP, rb])], [(ra, rb, Kv, 0)], (1, 1), loops=1) * (-1)
    r['IF'] = diag([proj, Sx([ra, KP, rb]), A.pair(ty, KP, KP)], [(ra, rb, Kv, 0)], (1, 2), loops=1) * (-1)
    # gluon two-point insertions on the one-loop gluon line: S[{a, KP, b}] P(a,al) (-K^{al al2}) P(al2, b)
    tr4 = lambda t: A.add(A.smul(A.mul(A.pair(t, Kv, Kv), A.pair(t, al, al2)), -1), A.mul(A.pair(t, al, Kv), A.pair(t, al2, Kv)))
    ins = lambda Kt: diag([proj, Sx([ra, KP, rb]), A.smul(Kt, -1)], [(ra, al, Kv, 0), (al2, rb, Kv, 0)], (2, 1), loops=1) * (-1)
    r['Ps'] = ins(A.smul(tr4(ty), ratq(-2, 3)))                       # x S_2/eps
    from common2 import h11
    r['Pe'] = ins(A.smul(A.pair(4, al, al2), ratq(1, 3) * h11)) if sc == 'B' else Res()
    r['Pf'] = ins(A.add(A.smul(tr4(4), ratq(5, 6)), A.smul(A.mul(A.pair(4, Kv, Kv), A.pair(4, al, al2)), ratq(1, 3)))) if sc == 'B' else Res()
    r['Pym'] = ins(tr4('D'))                                          # x C_A (13-3xi)/6 /eps
    # two loops
    r['R'] = diag([proj, Sx([ra, KP, sa, LP, sb, KP, rb])], [(ra, rb, Kv, 0), (sa, sb, KmL, 4)], (1, 2, 0, 1, 1))
    r['C'] = diag([proj, Sx([sa, vneg(Lv), ra, KmL, sb, KP, rb])], [(ra, rb, Kv, 0), (sa, sb, LP, 3)], (1, 1, 1, 1, 1))
    tl = A.smul(A.trace([al, Lv, al2, LmK], ty), ratq(-1, 2))
    r['VPf'] = diag([proj, Sx([ra, KP, rb]), tl], [(ra, al, Kv, 0), (al2, rb, Kv, 0)], (2, 1, 1, 0, 1))
    vg1 = A.v3('D', (al, Kv), (ca, vneg(Lv)), (cb, LmK))
    vg2 = A.v3('D', (al2, vneg(Kv)), (idx(51), Lv), (idx(52), KmL))
    r['VPg'] = diag([proj, Sx([ra, KP, rb]), vg1, vg2], [(ra, al, Kv, 0), (al2, rb, Kv, 0), (ca, idx(51), Lv, 2), (cb, idx(52), LmK, 4)],
                    (2, 1, 1, 0, 1)) * Q(-1, 2)
    r['VPgh'] = diag([proj, Sx([ra, KP, rb]), A.mul(A.pair('D', al, Lv), A.pair('D', al2, LmK))], [(ra, al, Kv, 0), (al2, rb, Kv, 0)],
                     (2, 1, 1, 0, 1)) * (-1)
    v3t = A.v3('D', (ia, KP), (ib, LmK), (ic, vneg(LP)))
    r['T3'] = diag([proj, Sx([idx(61), vneg(Lv), idx(62), vneg(Kv), idx(63)]), v3t],
                   [(idx(63), ia, KP, 1), (idx(62), ib, LmK, 4), (idx(61), ic, LP, 3)], (1, 1, 1, 1, 1)) * Q(1, 2)
    return r


# ===================================================================== ghost self-energy (C_A S_2)
def ghost(sc):
    ty = S(sc)
    r = {}
    # gt1 = -C_A Int p_mu q_nu P^{mu nu}(k)/(D1 D2), q = k+p  (P^2 = 1)
    base = [A.mul(A.pair('D', ra, Pv), A.pair('D', rb, KP))]
    r['g1'] = diag(base, [(ra, rb, Kv, 0)], (1, 1), loops=1) * (-1)
    # insertion: P/D -> (P/D) X (P/D), X = (1/2) tr / (D3 D5)  (fermion loop) or -K (counterterms)
    tl = A.smul(A.trace([al, Lv, al2, LmK], ty), ratq(1, 2))
    r['ins'] = diag(base + [tl], [(ra, al, Kv, 0), (al2, rb, Kv, 0)], (2, 1, 1, 0, 1)) * (-1)
    tr4 = lambda t: A.add(A.smul(A.mul(A.pair(t, Kv, Kv), A.pair(t, al, al2)), -1), A.mul(A.pair(t, al, Kv), A.pair(t, al2, Kv)))
    ins = lambda Kt: diag(base + [A.smul(Kt, -1)], [(ra, al, Kv, 0), (al2, rb, Kv, 0)], (2, 1), loops=1) * (-1)
    from common2 import h11
    r['Ks'] = ins(A.smul(tr4(ty), ratq(-2, 3)))
    r['Ke'] = ins(A.smul(A.pair(4, al, al2), ratq(1, 3) * h11)) if sc == 'B' else Res()
    r['Kf'] = ins(A.add(A.smul(tr4(4), ratq(5, 6)), A.smul(A.mul(A.pair(4, Kv, Kv), A.pair(4, al, al2)), ratq(1, 3)))) if sc == 'B' else Res()
    return r


def xr(c0, c1, den=1):
    """Res multiplier (c0 + c1 xi)/den as a tuple usable in Res.__mul__"""
    return xipoly(R(c0, den), R(c1, den))


# ===================================================================== main
def main():
    t0 = time.time()
    res = {}
    for sc in ('N', 'B'):
        dG = 4 if sc == 'B' else 4 - 2 * sE
        gl = gluon(sc)
        ym = TNdict(gl, ['YMgl', 'YMgh'], dG)
        one = TNdict(gl, ['one'], dG)
        pieces = {}
        pieces['V'] = TNdict(gl, ['V'], dG)
        pieces['B1'] = TNdict(gl, ['B1'], dG)
        pieces['C'] = TNdict(gl, ['C'], dG)
        # vertex counterterm, C_A part: 2 x (-(3+xi)/4)/eps x one-loop fermion loop
        vct = {pj: gl[pj]['one'] * (xipoly(R(-3, 2), R(-1, 2))) * INV_EPS for pj in ('G', 'Q')}
        pieces['vCT'] = TNs(ser(vct['G']), ser(vct['Q']), dG)
        pieces['E2s'] = TNdict(gl, ['E2s'], dG)
        pieces['E2f'] = TNdict(gl, ['E2f'], dG)
        pieces['E3s'] = TNdict(gl, ['E3s'], dG)
        pieces['E3f'] = TNdict(gl, ['E3f'], dG)
        T = sp.expand(sum(v[0] for v in pieces.values()))
        N = sp.expand(sum(v[1] for v in pieces.values()))
        print('==== scheme', sc, ' (%.0f s)' % (time.time() - t0))
        print('one-loop YM {T,N} (C_A):', cl(ym[0]), ',', cl(ym[1]))
        print('one-loop fermion loop {T,N} (S_2):', cl(one[0]), ',', cl(one[1]))
        for k, v in pieces.items():
            print('   %-5s T = %s   N = %s' % (k, cl(v[0]), cl(v[1])))
        print('gluon C_A S_2 two loops:  T =', cl(T), '   N =', cl(N))
        res[sc, 'gl'] = (T, N)
        res[sc, 'ym'] = ym
        sys.stdout.flush()
        # ---------------- fermion
        f = fermion(sc)
        cs = Rat(fmpq_poly([0]), fmpq_poly([1]))
        csx = xipoly(0, -1)                          # c_s = -xi/eps (C_2), times INV_EPS
        cf = xipoly(R(5, 6), R(1, 6)) if sc == 'B' else ONE * 0
        s1 = ser(f['I1']) + (-sXi / sE) + (sp.Rational(5, 6) + sXi / 6 if sc == 'B' else 0)
        s1raw = ser(f['I1'])
        # C_2^2: R + C + (cs+cf) IF + 2 cs I1
        y4 = ser(f['R'] + f['C']) + ser(f['IF'] * csx * INV_EPS) + (ser(f['IF'] * cf) if sc == 'B' else 0) + ser(f['I1'] * csx * INV_EPS) * 2
        # C_2 S_2
        y2 = ser(f['VPf']) + ser((f['Ps'] + f['Pe']) * INV_EPS) + ser(f['Pf'])
        # C_2 C_A
        pcs = {'crossed x(-1/2)': ser(f['C']) * R(-1, 2), 'gluon loop': ser(f['VPg']), 'ghost loop': ser(f['VPgh']),
               'three-gluon': ser(f['T3']), 'vertex CT C_A x2': ser(f['I1'] * xipoly(R(-3, 2), R(-1, 2)) * INV_EPS),
               'YM gluon CT': ser(f['Pym'] * xipoly(R(13, 6), R(-1, 2)) * INV_EPS)}
        ya = sp.expand(sum(pcs.values()))
        print('fermion one loop: s =', cl(s1raw), '  renormalised:', cl(s1))
        for k, v in pcs.items():
            print('   ', k, ':', cl(v))
        print('C_2^2 :', cl(y4))
        print('C_2S_2:', cl(y2))
        print('C_2C_A:', cl(ya))
        res[sc, 'f'] = (s1, y4, y2, ya)
        sys.stdout.flush()
        # ---------------- ghost
        g = ghost(sc)
        g1 = ser(g['g1'])
        g2 = ser(g['ins']) + ser((g['Ks'] + g['Ke']) * INV_EPS) + ser(g['Kf'])
        print('ghost one loop gt1 =', cl(g1), ';  two loops C_A S_2: gt2 =', cl(g2))
        res[sc, 'gh'] = (g1, g2)
        sys.stdout.flush()
    print('==== comparison (%.0f s)' % (time.time() - t0))
    return res


def pole_free(x):
    """finite part (eps^0) of a Laurent expression"""
    x = sp.expand(x)
    return sp.expand(x.coeff(sE, 0)) if x.has(sE) else x


def compare(res):
    """composition Gamma_B(g, xi) = (1+z) Gamma_N(g(1+z_g), xi(1+z_xi)) + local, one-loop constants
       z_psi = (7+5xi)/6 C_2, z_G = 5/6 S_2, z_g = -z_G/2, z_xi = z_G, no ghost constant (z_c = z_G)."""
    zG = R(5, 6)
    zg = -zG / 2
    zxi = zG
    fin = lambda x: sp.expand(sp.expand(x).subs(sE, sp.oo)) if False else sp.expand(sp.series(x, sE, 0, 1).removeO().coeff(sE, 0))
    rn = lambda x: sp.expand(sum(t for t in sp.Add.make_args(sp.expand(x)) if not t.has(1 / sE) and not t.has(sE)))
    out = {}
    # gluon, C_A S_2 :  T_B - T_N  vs  (zG + 2 zg) T1R + zxi xi d/dxi T1R
    T1R = rn(res['N', 'ym'][0])
    pred = sp.expand((zG + 2 * zg) * T1R + zxi * XI * sp.diff(T1R, XI))
    dT = sp.expand(res['B', 'gl'][0] - res['N', 'gl'][0])
    out['gluon T'] = (dT, pred)
    out['gluon N_B'] = (res['B', 'gl'][1], 0)
    s1N = rn(res['N', 'f'][0])
    s1B = rn(res['B', 'f'][0])
    z1 = sp.factor(s1B - s1N)
    print('one loop: z_psi = s_B^R - s_N^R =', z1, ' C_2   (Track H: (7+5 xi)/6)')
    out['fermion C2^2'] = (sp.expand(res['B', 'f'][1] - res['N', 'f'][1]), sp.expand(z1 * s1N))
    out['fermion C2S2'] = (sp.expand(res['B', 'f'][2] - res['N', 'f'][2]), sp.expand(2 * zg * s1N + zxi * XI * sp.diff(s1N, XI)))
    out['fermion C2CA'] = (sp.expand(res['B', 'f'][3] - res['N', 'f'][3]), 0)
    g1R = rn(res['N', 'gh'][0])
    out['ghost CAS2'] = (sp.expand(res['B', 'gh'][1] - res['N', 'gh'][1]), sp.expand(2 * zg * g1R + zxi * XI * sp.diff(g1R, XI)))
    for k, (d, p) in out.items():
        rem = sp.expand(d - p)
        logs = sp.expand(rem.coeff(sL, 1)), sp.expand(rem.coeff(sL, 2)), sp.expand(rem.coeff(z3)), sp.expand(rem.coeff(sp.pi, 2))
        print('%-13s B - N = %s' % (k, cl(d)))
        print('%-13s predicted log part = %s ;  remainder = %s ;  [L, L^2, z3, pi^2] coefficients of remainder: %s'
              % ('', cl(p), cl(rem), [sp.factor(x) for x in logs]))
    return out


if __name__ == '__main__':
    res = main()
    compare(res)

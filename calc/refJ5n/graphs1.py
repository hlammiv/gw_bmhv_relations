"""Referee J5n: one-loop graphs with exactly dressed gluon lines (own engine eng1.py).
Returns contributions to T, Gt, V (ratio to tree), coefficient of a^n (colour symbols included), Laurent in ep, incl. L."""
import sympy as sp
from eng1 import *

IK, IPP = sp.symbols('IK IPP')
def finish(sc, lines, nloops, order):
    """sc: polynomial in K2, IK(=1/K2), P2, IPP(=1/P2), KH, QQt, IQt, QBt, QEt, G11"""
    sub = {}
    for tag, var in lines.items():
        V, IV = (K2, IK) if var == 'k' else (P2, IPP)
        sub[sp.Symbol('QQ' + tag)] = V
        sub[sp.Symbol('IQ' + tag)] = IV
        sub[sp.Symbol('QB' + tag)] = V - KH
    sc = sp.expand(sc.subs(sub))
    QEs = [sp.Symbol('QE' + t) for t in lines]
    N = order
    g11 = G(1, 0, 1, 0)
    lg11 = sum(s * lgam_series(m) for m, s in g11[1])
    gens = [K2, IK, P2, IPP, KH] + QEs + [sp.Symbol('G11')]
    Pl = sp.Poly(sc, *gens)
    KP = (K2 + 1 - P2) / 2
    groups = {}
    for mon, cf in Pl.terms():
        nk, ik, np_, ip, m = mon[:5]
        nq = dict(zip(lines, mon[5:5 + len(QEs)]))
        ng = mon[-1]
        a1 = sum(n for t, n in nq.items() if lines[t] == 'k')
        b1 = sum(n for t, n in nq.items() if lines[t] == 'p')
        A, B = ik - nk, ip - np_
        w = poch((d - 4) / 2, m) / poch((d - 1) / 2, m)
        hp = sp.Poly(sp.expand((K2 - KP ** 2) ** m), K2, P2)
        for (i, j), c2 in hp.terms():
            gg = G(A - i, a1, B - j, b1)
            if gg is None: continue
            R, ms = gg
            key = (ms, ng)
            groups[key] = groups.get(key, 0) + cf * c2 * w * R
    tot = {}
    for (ms, ng), R in groups.items():
        lg = sum(s * lgam_series(m) for m, s in ms) + ng * lg11 - nloops * ep * L
        Rr = sp.together(sp.expand(R) * g11[0] ** ng)
        ser = smul(tser(Rr, N), sexp(todict(lg), N + 6), N)
        for k, v in ser.items(): tot[k] = tot.get(k, 0) + v
    return sp.expand(sum(v * ep ** k for k, v in tot.items()))


KV = {'k': 1}
PmK = {'p': 1, 'k': -1}
KmP = {'k': 1, 'p': -1}
P = {'p': 1}
mP = {'p': -1}
mK = {'k': -1}
ZERO = {}

def ext_proj(m, n, scheme):
    if scheme == 'B':
        return (met(m, n, 'b') - vec(P, m) * vec(P, n)) * sp.Rational(1, 3)
    return (met(m, n) - vec(P, m) * vec(P, n)) * (1 / (d - 1))


def lam3s(scheme):
    return S2 * ((-sp.Rational(2, 3) / ep + sp.Rational(1, 6)) if scheme == 'B' else (-sp.Rational(2, 3) / ep))


def T_gluonloop(scheme, ins1=(), ins2=(), s3=(False, False), order=0):
    m, n, r, s, r2, s2 = [idx() for _ in range(6)]
    V1 = V3(m, r, s, P, mK, KmP, bar=s3[0]) * (lam3s(scheme) if s3[0] else 1)
    V2 = V3(n, r2, s2, mP, KV, PmK, bar=s3[1]) * (lam3s(scheme) if s3[1] else 1)
    D1 = line_tensor(KV, ins1, scheme, r, r2, '1')
    D2 = line_tensor(PmK, ins2, scheme, s, s2, '2')
    M = V1 * D1 * D2 * V2 * ext_proj(m, n, scheme) * (-sp.Rational(1, 2) * CA)
    sc = scalar(M)
    nl = 1 + len(ins1) + len(ins2)
    return -finish(sc, {'1': 'k', '2': 'p'}, nl, order)


def T_ghostloop(scheme, order=0):
    m, n = idx(), idx()
    # M = -g^2 CA int k_m (k-p)_n /(k^2 (k-p)^2)
    M = vec(KV, m) * vec(KmP, n) * ext_proj(m, n, scheme) * (-CA)
    sc = scalar(M) * IK * IPP
    return -finish(sc, {}, 1, order)


def Gt(scheme, ins=(), order=0):
    m, n = idx(), idx()
    D = line_tensor(PmK, ins, scheme, m, n, '1')
    M = vec(P, m) * D * vec(KV, n) * CA     # g^2 CA int p.D(p-k).k / k^2
    sc = scalar(M) * IK
    return -finish(sc, {'1': 'p'}, 1 + len(ins), order)


def V_ex(scheme, ins=(), order=0):
    """gluon exchange: (ig)^3 colour(-CA/2) f^{abc} int k_r k_m p_s D_rs(p-k)/k^4 ; V = 1 + p.M/(i g f p^2)"""
    r, s, m = idx(), idx(), idx()
    D = line_tensor(PmK, ins, scheme, r, s, '1')
    M = vec(KV, r) * vec(KV, m) * vec(P, s) * D * vec(P, m) * (-1) * (-CA / 2)    # (ig)^2 = -g^2 relative to tree
    sc = scalar(M) * IK ** 2
    return finish(sc, {'1': 'p'}, 1 + len(ins), order)


def V_3g(scheme, ins1=(), ins2=(), s3=False, order=0):
    """ghost line A(c in, gluon y1 out)  C(gluon y2, cbar out); 3g (b,mu,0),(y1,s1,q),(y2,s2,-q), q = p-k ;
    (ig)^3 colour (-CA/2) f^{abc} int k_r1 p_r2 D(q)_{r1 s1} D(q)_{r2 s2} V3_{mu s1 s2}(0,q,-q)/k^2"""
    r1, s1, r2, s2, m = [idx() for _ in range(5)]
    D1 = line_tensor(PmK, ins1, scheme, r1, s1, '1')
    D2 = line_tensor(PmK, ins2, scheme, r2, s2, '2')
    V = V3(m, s1, s2, ZERO, PmK, {'p': -1, 'k': 1}, bar=s3) * (lam3s(scheme) if s3 else 1)
    M = vec(KV, r1) * vec(P, r2) * D1 * D2 * V * vec(P, m) * (-1) * (-CA / 2)
    sc = scalar(M) * IK
    return finish(sc, {'1': 'p', '2': 'p'}, 1 + len(ins1) + len(ins2), order)

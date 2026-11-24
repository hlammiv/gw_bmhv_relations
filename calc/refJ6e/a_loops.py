# Referee J6e (a): broken phase, top Yukawa only, fermion loop BMHV - NDR for
#   scalar kinetic terms (O(p^2)), vector-scalar mixing (O(p)), vector mass terms (p = 0)
# then compare with KSW 2611.00141 finite counterterms (transcribed independently, a_ksw.py).
# Conventions: Gamma = -i Tr log(i dslash - X), X = Vslash T P + M P_R + M^dag P_L;
#   Gamma_2 = (1/2) sum_ij phi_i(-p) K_ij(p) phi_j(p),  K_ij = i N_c int tr[S(k) O_i S(k+p) O_j].
import sys, pickle
import numpy as np
import sympy as sp
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from eng import *

y, g, gp, m = sp.symbols('y g gp m', positive=True)
lam = sp.Symbol('lam')
PV = [3, 1, 2, 5]           # external momentum p^mu (contravariant), p^1 != 0
P2 = sum(ETA[i] * PV[i]**2 for i in range(4))
PSL = slash4(PV)
s2 = sp.sqrt(2)

# chiral projectors as lists of (coef, tokens)
PL = [(sp.Rational(1, 2), []), (-sp.Rational(1, 2), [('5',)])]
PR = [(sp.Rational(1, 2), []), (sp.Rational(1, 2), [('5',)])]
ONE = [(sp.Integer(1), [])]

def gb(mu):
    return ('B', G[mu])

# operators: list of (f_out, f_in, coef, dirac-list)   flavours 0 = t, 1 = b
YL = sp.Rational(1, 6); YR = [sp.Rational(2, 3), -sp.Rational(1, 3)]
def ops(mu=1):
    O = {}
    O['h'] = [(0, 0, y / s2, ONE)]
    O['G0'] = [(0, 0, -sp.I * y / s2, PR), (0, 0, sp.I * y / s2, PL)]
    O['G1'] = [(1, 0, -y / s2, PR), (0, 1, -y / s2, PL)]
    O['G2'] = [(1, 0, sp.I * y / s2, PR), (0, 1, -sp.I * y / s2, PL)]
    sx = [[0, 1], [1, 0]]; sy = [[0, -sp.I], [sp.I, 0]]; sz = [[1, 0], [0, -1]]
    for name, s in (('W1', sx), ('W2', sy), ('W3', sz)):
        lst = []
        for a in range(2):
            for b in range(2):
                if s[a][b] != 0:
                    lst.append((a, b, g * s[a][b] / 2, [(c, [gb(mu)] + t) for c, t in PL]))
        O[name] = lst
    lst = []
    for a in range(2):
        lst.append((a, a, gp * YL, [(c, [gb(mu)] + t) for c, t in PL]))
        lst.append((a, a, gp * YR[a], [(c, [gb(mu)] + t) for c, t in PR]))
    O['B'] = lst
    return O

MASS = [m, 0]

def build_terms(Oi, Oj, order):
    """terms for int tr[S(k) Oi S(k+lam p) Oj] at lam^order"""
    terms = []
    for (f1o, f1i, ci, di) in Oi:          # Oi: f1o <- f1i ; S(k) carries flavour f1o (left of Oi)
        for (f2o, f2i, cj, dj) in Oj:
            # chain: S_{fa}(k) Oi_{fa fb} S_{fb}(k+p) Oj_{fb fa}
            fa, fb = f1o, f1i
            if f2o != fb or f2i != fa:
                continue
            for (cdi, ti) in di:
                for (cdj, tj) in dj:
                    # S(k) numerator: kslash or m
                    numA = [(1, [('S', 's1')], ['s1']), (MASS[fa], [], [])]
                    # S(k+lam p) numerator: kslash + lam pslash + m, with denominator expansion
                    numB = [(1, [('S', 's2')], ['s2'], 0), (1, [('B', PSL)], [], 1), (MASS[fb], [], [], 0)]
                    # denominator expansion of 1/((k+lam p)^2 - m^2): list (coef, ndots, lampow, extra power)
                    expn = [(1, 0, 0, 0),
                            (-2, 1, 1, 1), (-P2, 0, 2, 1),
                            (4, 2, 2, 2)]
                    for (cA, tA, sA) in numA:
                        if cA == 0:
                            continue
                        for (cB, tB, sB, lB) in numB:
                            if cB == 0:
                                continue
                            for (ce, nd, le, xp) in expn:
                                if lB + le != order:
                                    continue
                                slots = {}
                                for s in sA + sB:
                                    slots[s] = ('g', 1, 1)
                                for q in range(nd):
                                    slots['d%d' % q] = ('p', 0, 1)
                                toks = tA + ti + tB + tj
                                coef = ci * cj * cdi * cdj * cA * cB * ce
                                # denominators: S(k): 1 power of flavour fa; S(k+p): 1+xp powers of flavour fb
                                den = {fa: 1}
                                den[fb] = den.get(fb, 0) + 1 + xp
                                terms.append((coef, toks, slots, den))
    return terms

def Jratio(ap, b):
    """J(ap,b)/[i (4pi)^{-D/2} Gamma(2-D/2)] at m=1, 4-dim mass power separately"""
    D = Dsym
    r = (-1)**(ap + b) * sp.gammasimp(sp.gamma(ap + D / 2) / sp.gamma(D / 2)) * \
        sp.gammasimp(sp.gamma(b - ap - D / 2) / sp.gamma(2 - D / 2)) / sp.factorial(b - 1)
    return sp.simplify(r) * m**(4 + 2 * ap - 2 * b)

_jc = {}
def evaluate(terms, scheme):
    tot = sp.Integer(0)
    for (coef, toks, slots, den) in terms:
        nmass = den.get(0, 0) if MASS[0] != 0 else 0
        nless = den.get(1, 0) + (den.get(0, 0) if MASS[0] == 0 else 0)
        if nmass == 0:
            continue     # scaleless
        r, tf = tensor_factor(len(slots))
        key = (r - nless, nmass)
        if key not in _jc:
            _jc[key] = Jratio(*key)
        jr = _jc[key]
        acc = sp.Integer(0)
        for c, asg in tensor_reduce(slots):
            tt = []
            dots = []
            for t in toks:
                if t[0] == 'S':
                    tt.append(asg[t[1]])
                else:
                    tt.append(t)
            for sid, a in asg.items():
                if a[0] == 'p':
                    dots.append(a[1])
            sign, bars, hats, s5 = normal(tt, scheme)
            if s5 and scheme == 'NDR':
                continue
            for hc, rem in reduce_hats(hats):
                assert not rem
                M = bar_matrix(bars, dots, PV)
                if s5:
                    M = M @ G5
                tr = np.trace(M)
                if abs(tr) < 1e-12:
                    continue
                acc += c * sign * hc * tosym(tr)
        tot += coef * tf * jr * acc
    return sp.expand(tot.subs(nh, Dsym - 4))

def kernel(i, j, order, mu=1, muj=None):
    Oi = ops(mu)[i]
    Oj = ops(mu if muj is None else muj)[j]
    terms = build_terms(Oi, Oj, order)
    TB = evaluate(terms, 'BMHV')
    TN = evaluate(terms, 'NDR')
    eps = sp.Symbol('eps')
    dB = sp.together(TB - TN)
    # T = i(4pi)^{-D/2} Gamma(eps) * stuff, D = 4 - 2eps; BMHV-NDR finite: lim stuff_diff/eps
    diff = sp.limit(sp.simplify(dB.subs(Dsym, 4 - 2 * eps)) / eps, eps, 0)
    pole = sp.simplify(TN.subs(Dsym, 4))
    # K = i*Nc*T ; T = (i/16pi^2)[...]  ->  K in units 1/16pi^2 = - Nc [...]
    return sp.simplify(-diff), sp.simplify(-pole)   # times N_c

if __name__ == '__main__':
    res = {}
    scal = ['h', 'G0', 'G1', 'G2']
    vec = ['B', 'W1', 'W2', 'W3']
    print('p =', PV, ' p^2 =', P2)
    # kinetic: K = Z p^2
    for a in scal:
        for b in scal:
            d, pl = kernel(a, b, 2)
            res[('Z', a, b)] = (sp.simplify(d / P2), sp.simplify(pl / P2))
            print('Z', a, b, ' BMHV-NDR:', res[('Z', a, b)][0], '  NDR pole (x1/eps):', res[('Z', a, b)][1], flush=True)
    # masses: K^{11} = M g^{11} = -M
    for a in vec:
        for b in vec:
            d, pl = kernel(a, b, 0, mu=1)
            res[('M', a, b)] = (sp.simplify(-d), sp.simplify(-pl))
            print('M', a, b, ' BMHV-NDR:', res[('M', a, b)][0], '  NDR pole:', res[('M', a, b)][1], flush=True)
    # mixing: K_{V s}^1 = -i X p^1  (V_mu component mu=1)
    for a in vec:
        for b in scal:
            d, pl = kernel(a, b, 1, mu=1)
            res[('X', a, b)] = (sp.simplify(sp.I * d / PV[1]), sp.simplify(sp.I * pl / PV[1]))
            d2, pl2 = kernel(b, a, 1, mu=1)
            # K_{s V}^1 = +i X p^1
            chk = sp.simplify(-sp.I * d2 / PV[1])
            print('X', a, b, ' BMHV-NDR:', res[('X', a, b)][0], ' (from sV order:', chk, ')  NDR pole:', res[('X', a, b)][1], flush=True)
    # off-diagonal mass check mu != nu vanishes
    d, pl = kernel('W1', 'W1', 0, mu=1, muj=2)
    print('M W1W1 (mu=1,nu=2) =', d)
    pickle.dump(res, open('a_loops.pkl', 'wb'))

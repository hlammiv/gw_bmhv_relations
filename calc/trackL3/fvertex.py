"""Track L3: fermion-gluon vertex psibar(p) G^a_mu(0) psi(p) at zero gluon momentum, one loop (C_2, C_A) and the
two-loop S_2 parts (C_2 S_2, C_A S_2), BMHV (BM one-loop counterterms, right-handed fermions, gammabar P_R vertices)
and NDR, general xi.  Conventions and dressing rules as in ghostsector.py.

Gamma^mu = gammabar^mu A + p^mu pslash B (p^2 = 1), tree A = 1.  Ratios to the tree i g gamma^mu T^a P_R:
  abelian-type   (colour T^e T^a T^e = (C_2 - C_A/2) T^a):  -a (C_2 - C_A/2) N_ab
  non-abelian    (colour T^e2 T^e1 f^{a e1 e2} = -(i/2) C_A T^a):  -(a C_A/2) N_na
  two loops: dressing of a gluon line by a S_2 X; three-gluon counterterm V -> c_ct Vbar; fermion triangle
  V -> (1/2)(t1 - t2) (both orientations, colour +-(i/2) S_2 f; no symmetry factor: the two gluons end on
  different points of the open line).
Projections: P1 = Tr[gamma_mu Gamma^mu], P2 = p_mu Tr[pslash Gamma^mu]; B: A = (P1-P2)/12, B = (4 P2 - P1)/12;
N: A = (P1 - P2)/(4(d-1)), B = P2/4 - A.   Run: python -I fvertex.py  (about 2 min)."""
import sys
import os
import site
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, '..', 'trackL2'))
sys.path.append(site.getusersitepackages())
import time
import sympy as sp
from flint import fmpq as Q
from common2 import A, ONE, Kv, Lv, Pv, KP, idx, vneg, sE, sL, sXi, cl
from ghostsector import integ, ser, dressings, V, INV_EPS, finite, poles

R = sp.Rational


def projections(sc, line, extra):
    """line: list of gamma elements (indices/vectors) of the open line containing idx mu; returns (P1-factors, P2-factors)"""
    ty = 4 if sc == 'B' else 'D'
    mu = idx(11)
    p1 = [A.trace([mu] + line, ty)] + extra
    p2 = [A.trace([Pv] + line, ty), A.pair(ty, mu, Pv)] + extra
    return p1, p2


def fvertex(sc):
    ty = 4 if sc == 'B' else 'D'
    mu, rho, sig, al, be = idx(11), idx(12), idx(13), idx(14), idx(15)
    pieces = []          # (name, colour-structure, factors-builder(line, extra), dens, glines, loops, mult, const)
    # ---- abelian-type: line gamma^sig (p+k) gamma^mu (p+k) gamma^rho ; gluon (sig, rho, k)
    lab = [sig, KP, mu, KP, rho]
    pieces.append(('ab1', 'C', lab, [], [KP, KP, Kv], [(sig, rho, Kv)], 1, None, -1))
    for nm, f, d, g, lp, mult in dressings(sig, rho, Kv, sc):
        pieces.append(('ab.' + nm, 'S', lab, f, d + [KP, KP], g, lp, mult, -1))
    # ---- non-abelian: line gamma^sig (p+k) gamma^rho; gluons (rho, al, k), (sig, be, k); V(mu 0, al -k, be k)
    lna = [sig, KP, rho]
    v3 = lambda t: A.v3(t, (mu, ()), (al, vneg(Kv)), (be, Kv))
    gna = [(rho, al, Kv), (sig, be, Kv)]
    pieces.append(('na1', 'A', lna, [v3('D')], [KP, Kv, Kv], gna, 1, None, R(-1, 2)))
    for nm, f, d, g, lp, mult in dressings(rho, al, Kv, sc):
        pieces.append(('na.' + nm, 'AS', lna, [v3('D')] + f, d + [KP, Kv], g + [(sig, be, Kv)], lp, mult, R(-1, 2)))
    for nm, f, d, g, lp, mult in dressings(sig, be, Kv, sc):
        pieces.append(('na.' + nm, 'AS', lna, [v3('D')] + f, d + [KP, Kv], [(rho, al, Kv)] + g, lp, mult, R(-1, 2)))
    pieces.append(('na.GGGs', 'AS', lna, [v3(ty)], [KP, Kv, Kv], gna, 1, INV_EPS, R(-1, 2) * R(-2, 3)))
    if sc == 'B':
        pieces.append(('na.GGGf', 'AS', lna, [v3(4)], [KP, Kv, Kv], gna, 1, None, R(-1, 2) * R(1, 6)))
    # ---- fermion triangle: orientation 1 Tr[mu (l-k) al l be (l-k)], orientation 2 Tr[mu l be (l-k) al l]
    lmk = V(Lv, vneg(Kv))
    t1 = A.smul(A.trace([mu, lmk, al, Lv, be, lmk], ty), Q(1, 2))
    t2 = A.smul(A.trace([mu, Lv, be, lmk, al, Lv], ty), Q(1, 2))
    pieces.append(('tri1', 'AS', lna, [t1], [KP, Kv, Kv, lmk, lmk, Lv], gna, 2, None, R(-1, 2) * R(1, 2)))
    pieces.append(('tri2', 'AS', lna, [t2], [KP, Kv, Kv, Lv, Lv, lmk], gna, 2, None, R(-1, 2) * R(-1, 2)))
    out = {}
    d = 4 if sc == 'B' else 4 - 2 * sE
    for name, col, line, extra, dens, gl, lp, mult, c in pieces:
        p1f, p2f = projections(sc, line, extra)
        P = []
        for fac in (p1f, p2f):
            r = integ(fac, dens, gl, lp)
            P.append(sp.expand(ser(r, mult) * c))
        if sc == 'B':
            Av = (P[0] - P[1]) / 12
            Bv = (4 * P[1] - P[0]) / 12
        else:
            Av = (P[0] - P[1]) / (4 * (d - 1))
            Bv = P[1] / 4 - Av
        trunc = lambda x: sp.expand(sp.series(sp.expand(x), sE, 0, 1).removeO())
        if name in out:                      # several pieces with the same name (e.g. both dressed lines): sum
            c0, a0, b0 = out[name]
            out[name] = (col, sp.expand(a0 + trunc(Av)), sp.expand(b0 + trunc(Bv)))
        else:
            out[name] = (col, trunc(Av), trunc(Bv))
    return out


def main():
    t0 = time.time()
    res = {}
    for sc in ('N', 'B'):
        o = fvertex(sc)
        print('==== scheme', sc, '(%.0f s)' % (time.time() - t0))
        for k, (col, a, b) in o.items():
            print('   %-10s [%s]  A = %s ;  B = %s' % (k, col, cl(a), cl(b)))
        # assemble colour structures.  abelian-type: (C_2 - C_A/2) x ; non-abelian C_A
        one = {k: v for k, v in o.items() if k in ('ab1', 'na1')}
        A1 = {'C2': o['ab1'][1], 'CA': sp.expand(-o['ab1'][1] / 2 + o['na1'][1])}
        B1 = {'C2': o['ab1'][2], 'CA': sp.expand(-o['ab1'][2] / 2 + o['na1'][2])}
        Aab = sp.expand(sum(v[1] for k, v in o.items() if k.startswith('ab.')))
        Bab = sp.expand(sum(v[2] for k, v in o.items() if k.startswith('ab.')))
        Ana = sp.expand(sum(v[1] for k, v in o.items() if k.startswith('na.') or k.startswith('tri')))
        Bna = sp.expand(sum(v[2] for k, v in o.items() if k.startswith('na.') or k.startswith('tri')))
        A2 = {'C2S2': Aab, 'CAS2': sp.expand(-Aab / 2 + Ana)}
        B2 = {'C2S2': Bab, 'CAS2': sp.expand(-Bab / 2 + Bna)}
        for c in ('C2', 'CA'):
            print('  one loop %-5s A = %s ; B = %s' % (c, cl(A1[c]), cl(B1[c])))
        for c in ('C2S2', 'CAS2'):
            print('  two loops %-5s A = %s ; B = %s' % (c, cl(A2[c]), cl(B2[c])))
        res[sc] = (A1, B1, A2, B2)
        sys.stdout.flush()
    return res


def analyse(res):
    X = sXi
    zG, zg = R(5, 6), -R(5, 12)
    out = {}
    for c1, c2 in (('C2', 'C2S2'), ('CA', 'CAS2')):
        for s, ix1, ix2 in (('A', 0, 2), ('B', 1, 3)):
            f1N = finite(res['N'][ix1][c1])
            f1B = finite(res['B'][ix1][c1])
            comp = sp.expand(2 * zg * f1N + zG * X * sp.diff(f1N, X))
            dF = sp.expand(res['B'][ix2][c2] - res['N'][ix2][c2])
            rem = sp.expand(dF - comp)
            out[c2, s] = rem
            print('%-5s %s:  one-loop B-N = %s ;  NDR two-loop poles %s ; BMHV poles %s' % (c2, s, sp.factor(sp.expand(f1B - f1N)),
                  cl(poles(res['N'][ix2][c2])), cl(poles(res['B'][ix2][c2]))))
            print('            B-N = %s ; composition = %s ; remainder = %s' % (cl(dF), cl(comp), cl(rem)))
    return out


if __name__ == '__main__':
    r = main()
    o = analyse(r)
    X = sXi
    print('==== results: finite local remainders of the vertex (gamma^mu coefficient), units a^2 x colour')
    dvC2S2 = finite(o['C2S2', 'A'])
    dvCAS2 = finite(o['CAS2', 'A'])
    print('Delta_psiGpsi[C2S2] =', sp.factor(dvC2S2), ' ; p^mu pslash part of remainder:', cl(o['C2S2', 'B']))
    print('Delta_psiGpsi[CAS2] =', sp.factor(dvCAS2), ' ; p^mu pslash part of remainder:', cl(o['CAS2', 'B']))
    dpsi = -(2679 * X ** 2 + 1792 * X + 55129) / R(43200)      # calc/trackL2 fermion C2S2 remainder (finite)
    zgzG = -(60 * X ** 2 - 243 * X + 1775) / R(3456)           # ghostsector: Delta_cGc - Delta_cc
    K_C2S2 = sp.factor(sp.expand(dpsi - dvC2S2 + 0))
    K_CAS2 = sp.factor(sp.expand(0 - dvCAS2 + zgzG))
    print('kinetic finite counterterm needed (KS form, -K a^2 psibar i dbar-slash P_R psi):')
    print('   K[C2S2] =', K_C2S2, ' at xi=1:', K_C2S2.subs(X, 1), '  (2504.06080/2610.38618: 41/108)')
    print('   K[CAS2] =', K_CAS2, ' at xi=1:', K_CAS2.subs(X, 1), '  (2504.06080/2610.38618: -25/144)')

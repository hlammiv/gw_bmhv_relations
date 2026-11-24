"""Track L3: independent re-assembly of the two-loop C_A S_2 gluon self-energy (BMHV with BM one-loop counterterms,
and NDR), general xi, from explicit Feynman rules (same conventions as ghostsector.py), on the calc/trackL2 engine.
Purpose: the general-xi BMHV gluon C_A S_2 function of calc/trackL2/twoloop.py was single-code.

Normalisation: i Pi^{mu nu} = -i R^{mu nu}, tree transverse R = p^2 g - p p.  R = T (p^2 g - pp) - N pp, i.e.
the (T, N) of calc/trackL2 (Pi_code = -R).  Contributions (units a^2 C_A S_2), each derived in the comments:
  V   : fermion loop, internal gluon across (colour Tr T^a T^e T^b T^e -> -C_A S_2/2): R = +1/2 J_V
  B1  : three-gluon vertex + fermion triangle, both orientations (colour +-(i/2) S_2 f), both mirror images:
        R = (1/2) x 2 x [ 1/2 J(t1) - 1/2 J(t2) ]  (the YM-loop symmetry factor 1/2 survives: exchanging the two
        internal gluons maps one triangle orientation onto the other)
  YM  : gluon loop R = (C_A/2) J_YM ; dressing of either line by a S_2 X, X = loop - K (as ghostsector.py)
  E3  : three-gluon S_2 counterterm on either vertex, V -> (-2/(3 eps) + [B] 1/6) Vbar
  vCT : one-loop fermion loop with the C_A part -(3+xi)/(4 eps) of the vertex counterterm on either vertex
Run: python -I gluon.py   (about 1 min)."""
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
from common2 import A, ONE, Kv, Lv, Pv, KP, LP, idx, vneg, Res, sE, sL, sXi, cl, TNs, xi
from engine import Rat, fmpq_poly
from ghostsector import integ, ser, dressings, V, INV_EPS, finite, poles

R = sp.Rational


def xipoly(c0, c1):
    return ONE * Q(c0.p, c0.q) + xi * Q(c1.p, c1.q)


def gluon(sc):
    ty = 4 if sc == 'B' else 'D'
    dG = 4 if sc == 'B' else 4 - 2 * sE
    mu, nu, ro, si, a1, b1, a2, b2 = (idx(n) for n in (1, 2, 3, 4, 5, 6, 7, 8))
    res = {}
    for pj in ('G', 'Q'):
        ext = A.pair(ty, mu, nu) if pj == 'G' else A.mul(A.pair(ty, mu, Pv), A.pair(ty, nu, Pv))
        pieces = []          # (name, factors, dens, glines, loops, mult, const)
        # ---- one-loop fermion bubble  R = a S_2 X_B (only for the vertex counterterm)
        tb = A.smul(A.trace([mu, Lv, nu, V(Lv, vneg(Pv))], ty), Q(1, 2))
        # one-loop in k: rename L -> K : bubble with momenta k, k - p  -> use k, k+p by k -> -k ... use (k+p, k):
        tb1 = A.smul(A.trace([mu, KP, nu, Kv], ty), Q(1, 2))
        vct = xipoly(R(-3, 2), R(-1, 2))               # 2 x (-(3+xi)/4)
        pieces.append(('vCT', [ext, tb1], [KP, Kv], [], 1, (vct, INV_EPS), 1))
        # ---- V: Tr[g^mu q1 g^ro q2 g^nu q3 g^si q4], q1 = k, q2 = l, q3 = l+p, q4 = k+p ; gluon (ro, si) momentum k-l
        tV = A.smul(A.trace([mu, Kv, ro, Lv, nu, LP, si, KP], ty), Q(1, 2))
        pieces.append(('V', [ext, tV], [Kv, Lv, LP, KP, V(Kv, vneg(Lv))], [(ro, si, V(Kv, vneg(Lv)))], 2, None, R(1, 2)))
        # ---- B1: three-gluon vertex with mu (p in), legs (a1, -(k+p)), (b1, k); gluons a1-a2 (k+p), b1-b2 (k)
        #      triangle with nu (-p in): orientation 1 Tr[nu (l+p) a2 (l-k) b2 l], orientation 2 Tr[nu (-l) b2 (k-l) a2 (-l-p)]
        v3 = lambda t: A.v3(t, (mu, Pv), (a1, vneg(KP)), (b1, Kv))
        mL = vneg(Lv)
        t1 = A.smul(A.trace([nu, LP, a2, V(Lv, vneg(Kv)), b2, Lv], ty), Q(1, 2))
        t2 = A.smul(A.trace([nu, mL, b2, V(Kv, mL), a2, V(mL, vneg(Pv))], ty), Q(1, 2))
        gl = [(a1, a2, KP), (b1, b2, Kv)]
        pieces.append(('B1', [ext, v3('D'), t1], [KP, Kv, LP, V(Lv, vneg(Kv)), Lv], gl, 2, None, R(1, 2)))   # symmetry 1/2 x 2 mirrors x (1/2) colour
        pieces.append(('B1', [ext, v3('D'), t2], [KP, Kv, Lv, LP, V(Kv, mL)], gl, 2, None, R(-1, 2)))
        # ---- YM gluon loop: vA = V(mu p, a1 -(k+p), b1 k) at A ; vB = V(nu -p, a2 k+p, b2 -k) at B; lines a1-a2 (k+p), b1-b2 (k)
        vB = A.v3('D', (nu, vneg(Pv)), (a2, KP), (b2, vneg(Kv)))
        vBt = lambda t: A.v3(t, (nu, vneg(Pv)), (a2, KP), (b2, vneg(Kv)))
        half = R(1, 2)
        for nm, f, d, g, lp, mult in dressings(a1, a2, KP, sc):
            pieces.append(('YMd.' + nm, [ext, v3('D'), vB] + f, d + [Kv], g + [(b1, b2, Kv)], lp, mult, half))
        for nm, f, d, g, lp, mult in dressings(b1, b2, Kv, sc):
            pieces.append(('YMd.' + nm, [ext, v3('D'), vB] + f, d + [KP], [(a1, a2, KP)] + g, lp, mult, half))
        # ---- E3: three-gluon S_2 counterterm on vertex A or B
        for which in ('A', 'B'):
            fa = [ext, v3(ty), vB] if which == 'A' else [ext, v3('D'), vBt(ty)]
            pieces.append(('E3s', fa, [KP, Kv], gl if False else [(a1, a2, KP), (b1, b2, Kv)], 1, INV_EPS, half * R(-2, 3)))
            if sc == 'B':
                fb = [ext, v3(4), vB] if which == 'A' else [ext, v3('D'), vBt(4)]
                pieces.append(('E3f', fb, [KP, Kv], [(a1, a2, KP), (b1, b2, Kv)], 1, None, half * R(1, 6)))
        # ==== C_2 S_2 part (names 'c2.'): V with colour (C_2 - C_A/2) -> C_2 coefficient 1, R = -J_V ;
        #      fermion self-energy insertion on either arc, colour Tr T^a T^e T^e T^b = C_2 S_2, R = -J ;
        #      one-loop bubble with the kinetic counterterm (S -> S delta qbar^2/D, delta = -xi/eps, [B] +(5+xi)/6)
        #      and with the C_2 part -xi/eps of the vertex counterterm on either vertex.
        kl = V(Kv, vneg(Lv))
        pieces.append(('c2.V', [ext, tV], [Kv, Lv, LP, KP, kl], [(ro, si, kl)], 2, None, R(-1)))
        tS1 = A.smul(A.trace([mu, Kv, ro, Lv, si, Kv, nu, KP], ty), Q(1, 2))
        tS2 = A.smul(A.trace([mu, Kv, nu, KP, ro, LP, si, KP], ty), Q(1, 2))
        pieces.append(('c2.SE', [ext, tS1], [Kv, Kv, KP, Lv, kl], [(ro, si, kl)], 2, None, R(-1)))
        pieces.append(('c2.SE', [ext, tS2], [Kv, KP, KP, LP, kl], [(ro, si, kl)], 2, None, R(-1)))
        for q in (Kv, KP):
            pieces.append(('c2.kin', [ext, tb1, A.pair(ty, q, q)], [KP, Kv, q], [], 1, (xipoly(R(0), R(-1)), INV_EPS), 1))
            if sc == 'B':
                pieces.append(('c2.kin', [ext, tb1, A.pair(4, q, q)], [KP, Kv, q], [], 1, None, R(5, 6)))
                pieces.append(('c2.kin', [ext, tb1, A.pair(4, q, q)], [KP, Kv, q], [], 1, (xipoly(R(0), R(1)), None), R(1, 6)))
        pieces.append(('c2.vct', [ext, tb1], [KP, Kv], [], 1, (xipoly(R(0), R(-2)), INV_EPS), 1))
        # ---- one-loop YM and one-loop fermion bubble (for reference)
        pieces.append(('1YM', [ext, v3('D'), vB], [KP, Kv], [(a1, a2, KP), (b1, b2, Kv)], 1, None, half))
        pieces.append(('1f', [ext, tb1], [KP, Kv], [], 1, None, 1))
        out = {}
        for name, f, d, g, lp, mult, c in pieces:
            r = integ(f, d, g, lp)
            if isinstance(mult, tuple):
                r = r * mult[0]
                if mult[1] is not None:
                    r = r * mult[1]
                s = ser(r)
            else:
                s = ser(r, mult)
            out[name] = out.get(name, 0) + sp.expand(-s * c)          # Pi_code = -R
        res[pj] = out
    tn = {}
    for k in res['G']:
        tn[k] = TNs(res['G'][k], res['Q'].get(k, 0), dG)
    return tn


def main():
    t0 = time.time()
    out = {}
    for sc in ('N', 'B'):
        tn = gluon(sc)
        two = [k for k in tn if not k.startswith('1') and not k.startswith('c2.')]
        twoc2 = [k for k in tn if k.startswith('c2.')]
        T2 = sp.expand(sum(tn[k][0] for k in twoc2))
        N2 = sp.expand(sum(tn[k][1] for k in twoc2))
        T = sp.expand(sum(tn[k][0] for k in two))
        N = sp.expand(sum(tn[k][1] for k in two))
        print('==== scheme', sc, '(%.0f s)' % (time.time() - t0))
        print('  one-loop YM (C_A)  T, N =', cl(tn['1YM'][0]), ',', cl(tn['1YM'][1]))
        print('  one-loop fermion (S_2) T, N =', cl(tn['1f'][0]), ',', cl(tn['1f'][1]))
        for k in two:
            print('     %-10s T = %s   N = %s' % (k, cl(tn[k][0]), cl(tn[k][1])))
        print('  gluon C_A S_2 two loops: T =', cl(T), '   N =', cl(N))
        print('  gluon C_2 S_2 two loops: T =', cl(T2), '   N =', cl(N2))
        out[sc] = (T, N, tn['1YM'][0], T2, N2)
        sys.stdout.flush()
    # comparison with calc/trackL2/twoloop.out
    ref = {'N': (sp.sympify('L**2*(2*xi + 3)/6 + L*(6*xi**2 - 4*xi - 75)/18 + (-40*xi**2 - 40*xi + 288*z3 + 531)/72 + 5/(4*eps) - (2*xi + 3)/(6*eps**2)'),
                 sp.Integer(0)),
           'B': (sp.sympify('L**2*(2*xi + 3)/6 + L*(12*xi**2 - 23*xi - 150)/36 + (-870*xi**2 - 503*xi + 3456*z3 + 7119)/864 + (3*xi**2 - xi + 90)/(72*eps) - (2*xi + 3)/(6*eps**2)'),
                 sp.sympify('-(67*xi + 73)/1080 + (4*xi + 13)/(36*eps)'))}
    loc = {'L': sL, 'xi': sXi, 'eps': sE, 'z3': sp.Symbol('z3')}
    for sc in ('N', 'B'):
        rT = ref[sc][0].subs({sp.Symbol(k): v for k, v in loc.items()})
        rN = ref[sc][1].subs({sp.Symbol(k): v for k, v in loc.items()})
        print('compare with calc/trackL2 (%s): T diff = %s ; N diff = %s' % (sc, sp.simplify(out[sc][0] - rT), sp.simplify(out[sc][1] - rN)))
    # one-loop YM T (gluon + ghost loop) from calc/trackL2/twoloop.out (the ghost loop is not rebuilt here)
    T1 = sp.expand(-sL * (3 * sXi - 13) / 6 - (9 * sXi ** 2 + 18 * sXi + 97) / 36)
    pred = sp.expand(R(5, 6) * sXi * sp.diff(T1, sXi))
    rem = sp.expand(out['B'][0] - out['N'][0] - pred)
    print('gluon T remainder (B - N - z_xi xi d_xi T_YM):', cl(rem), ' ; N_B =', cl(out['B'][1]))
    # C_2 S_2: composition (2 z_g + z_xi xi d_xi) on the one-loop C_2 part (none: the one-loop gluon has no C_2) -> 0;
    # also z_psi^(1) does not enter the gluon.  Remainder = B - N.
    rem2 = sp.expand(out['B'][3] - out['N'][3])
    print('gluon C_2 S_2: T_B - T_N =', cl(rem2), ' ; N_B - N_N =', cl(sp.expand(out['B'][4] - out['N'][4])))
    return out


if __name__ == '__main__':
    main()

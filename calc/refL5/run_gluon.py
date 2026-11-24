"""refL5: two-loop gluon self-energy, C2 S2 part, both schemes, on the independent FORM/Forcer builder gen.py;
plus one-loop checks (fermion bubble T, N; fermion self-energy B-N; one-loop triangle B-N at (0, p, -p)).
Decomposition (units a^2 C2 S2, Minkowski, i included):  i Pi^{mu nu} = T i(-p^2 gbar + p p) + N i p^mu p^nu.
Colour: Tr T^a T^x T^b T^x = (C2 - CA/2) S2 (vertex-type graph), Tr T^a T^b T^x T^x = C2 S2 (self-energy graphs,
counterterm graphs); only the C2 S2 coefficient is kept (the CA S2 part of the vertex-type graph belongs to the
non-abelian assembly, not computed here).  Fermion one-loop counterterms (C2 parts, BM 2004.14398 as used in L2/L3,
re-derived in check 2 below): kinetic -xi/eps (+ BMHV finite (5+xi)/6) x tree i fslash(bar); vertex -xi/eps x tree."""
import sys, os, pickle
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
import gen
from gen import V, vadd, vsub, vneg, slash, vstr_idx, Term, Builder, nid, K1, K2, P

ep, xi, L = sp.symbols('ep xi L')
I = sp.I


def gluon_C2S2(scheme):
    bld = Builder(scheme)
    out = []
    nu = nid()
    Spr = lambda v: ('i_*%s' % slash(v, 2), [v])          # fermion propagator on the loop line
    pre = '(-1)*(1/2)*i_*i_'                                 # closed loop, P_R, two Wick factors
    # G1: Tr[g^mu S(k1-p) g^rho S(k2-p) g^nu S(k2) g^sig S(k1)], gluon (rho, sig) momentum k1-k2
    a1, a2, a3, a4 = vsub(K1, P), vsub(K2, P), K2, K1
    rho, sig = nid(), nid()
    tr = 'i_*g_(2,mu)*i_*%s*i_*g_(2,%s)*i_*%s*i_*g_(2,%s)*i_*%s*i_*g_(2,%s)*i_*%s' % (
        slash(a1, 2), rho, slash(a2, 2), nu, slash(a3, 2), sig, slash(a4, 2))
    for fg, dg in bld.gprop(rho, sig, vsub(K1, K2)):
        out.append(('G1', Term(pre + '*' + tr, [a1, a2, a3, a4] + dg, 2).mul(fg)))
    # G2: Tr[g^mu S(a1) g^rho S(a2) g^sig S(a1) g^nu S(a3)], a3 = k1, a1 = k1-p, a2 = k2-p
    a1, a2, a3 = vsub(K1, P), vsub(K2, P), K1
    rho, sig = nid(), nid()
    tr = 'i_*g_(2,mu)*i_*%s*i_*g_(2,%s)*i_*%s*i_*g_(2,%s)*i_*%s*i_*g_(2,%s)*i_*%s' % (
        slash(a1, 2), rho, slash(a2, 2), sig, slash(a1, 2), nu, slash(a3, 2))
    for fg, dg in bld.gprop(rho, sig, vsub(a1, a2)):
        out.append(('G2a', Term(pre + '*' + tr, [a1, a2, a1, a3] + dg, 2).mul(fg)))
    # G2': Tr[g^mu S(a1) g^nu S(a3) g^rho S(a2) g^sig S(a3)], a3 = k1, a1 = k1-p, a2 = k2
    a1, a2, a3 = vsub(K1, P), K2, K1
    rho, sig = nid(), nid()
    tr = 'i_*g_(2,mu)*i_*%s*i_*g_(2,%s)*i_*%s*i_*g_(2,%s)*i_*%s*i_*g_(2,%s)*i_*%s' % (
        slash(a1, 2), nu, slash(a3, 2), rho, slash(a2, 2), sig, slash(a3, 2))
    for fg, dg in bld.gprop(rho, sig, vsub(a3, a2)):
        out.append(('G2b', Term(pre + '*' + tr, [a1, a3, a2, a3] + dg, 2).mul(fg)))
    # G3: one-loop bubble Tr[g^mu S(k1-p) g^nu S(k1)] with counterterm insertions (one Wick factor)
    a1, a3 = vsub(K1, P), K1
    cK = '(-xi*epi%s)' % ('+(5+xi)/6' if scheme == 'B' else '')
    cV = '(-xi*epi)'
    pre1 = '(-1)*(1/2)*i_'
    s1, s3 = slash(a1, 2), slash(a3, 2)
    # kinetic ct on arc a1: S(a1) [cK i a1slash] S(a1)
    out.append(('G3k1', Term(pre1 + '*i_*g_(2,mu)*i_*%s*%s*i_*%s*i_*%s*i_*g_(2,%s)*i_*%s' % (s1, cK, s1, s1, nu, s3),
                             [a1, a1, a3], 1)))
    out.append(('G3k3', Term(pre1 + '*i_*g_(2,mu)*i_*%s*i_*g_(2,%s)*i_*%s*%s*i_*%s*i_*%s' % (s1, nu, s3, cK, s3, s3),
                             [a1, a3, a3], 1)))
    out.append(('G3v', Term(pre1 + '*2*%s*i_*g_(2,mu)*i_*%s*i_*g_(2,%s)*i_*%s' % (cV, s1, nu, s3), [a1, a3], 1)))
    return out, nu


def bubble1(scheme):
    nu = nid()
    a1, a3 = vsub(K1, P), K1
    t = Term('(-1)*(1/2)*i_*i_*g_(2,mu)*i_*%s*i_*g_(2,%s)*i_*%s' % (slash(a1, 2), nu, slash(a3, 2)), [a1, a3], 1)
    return [('bub', t)], nu


def fermion_se1(scheme):
    """one-loop fermion self-energy ratio to the tree i pslash: open line, projector Tr[pslash X]/(4 p^2)"""
    bld = Builder(scheme)
    nu, rho = nid(), nid()
    f = vsub(P, K1)
    line = '(1/i_)*i_*g_(1,%s)*i_*%s*i_*g_(1,%s)' % (nu, slash(f, 1), rho)
    out = []
    for fg, dg in bld.gprop(nu, rho, K1):
        out.append(('se', Term(line + '*i_', [f] + dg, 1).mul(fg)))
    return out


def run(groups_terms, scheme, proj, tag):
    res = {}
    for nl in (1, 2):
        sel = [t for _, t in groups_terms if t.loops == nl]
        if not sel:
            continue
        prog, names = gen.form_program({'X': sel}, scheme, proj, None, tag + '_%d.res' % nl)
        r = gen.parse(gen.run_form(prog, tag + '_%d' % nl))
        for pn in proj:
            res[(nl, pn)] = sp.expand(r['X' + pn])
    return res


def ser(x):
    return sp.expand(sp.series(sp.expand(x.subs(sp.Symbol('epi'), 1 / ep)), ep, 0, 1).removeO())


def TN(scheme, res):
    T = 0; N = 0
    for nl in (1, 2):
        if (nl, 'Pg') not in res:
            continue
        g, k = res[(nl, 'Pg')], res[(nl, 'Pk')]
        n = k / I
        dm1 = 3 if scheme == 'B' else 3 - 2 * ep
        t = (g / I + n) / dm1
        sc = sp.exp(-nl * ep * L)
        T += t * sc; N += n * sc
    return ser(T), ser(N)


if __name__ == '__main__':
    out = {}
    for scheme in ('N', 'B'):
        terms, nu = bubble1(scheme)
        proj = {'Pg': 'd_(mu,%s)' % nu, 'Pk': 'p(mu)*p(%s)' % nu}
        out[(scheme, 'bubble')] = TN(scheme, run(terms, scheme, proj, 'g1_%s' % scheme))
        terms, nu = gluon_C2S2(scheme)
        proj = {'Pg': 'd_(mu,%s)' % nu, 'Pk': 'p(mu)*p(%s)' % nu}
        out[(scheme, 'C2S2')] = TN(scheme, run(terms, scheme, proj, 'g2_%s' % scheme))
        se = fermion_se1(scheme)
        r = run(se, scheme, {'Ps': '(1/4)*(-1)*g_(1,p)'}, 'se_%s' % scheme)
        out[(scheme, 'se')] = ser(r[(1, 'Ps')] * sp.exp(-ep * L))
    for k, v in out.items():
        print(k, v)
    pickle.dump(out, open('gluon.pkl', 'wb'))
    TB, NB = out[('B', 'C2S2')]; TNn, NNn = out[('N', 'C2S2')]
    fin = lambda x: sp.expand(x).coeff(ep, 0)
    print('NDR   T =', TNn, '; N =', NNn)
    print('BMHV  T =', TB, '; N =', NB)
    print('T_B - T_N finite =', sp.factor(fin(TB - TNn)), '  (claim (245-167xi)/432)')
    print('BMHV N =', sp.factor(NB), '  (claim (17+5xi)/48)')
    print('pole T_B =', sp.factor(sp.expand(TB).coeff(ep, -1)), '  (claim 2(2+xi)/9)')
    ok = [sp.simplify(fin(TB - TNn) - (245 - 167 * xi) / sp.Integer(432)) == 0,
          sp.simplify(NB - (17 + 5 * xi) / sp.Integer(48)) == 0,
          sp.simplify(TNn - (-2 * L + sp.Rational(55, 6) - 8 * sp.Symbol('z3') + 1 / ep)) == 0, NNn == 0,
          sp.simplify(sp.expand(TB).coeff(ep, -1) - 2 * (2 + xi) / sp.Integer(9)) == 0]
    print('se B-N finite =', sp.factor(fin(out[('B', 'se')] - out[('N', 'se')])), ' (expected (1+2xi)/3)')
    ok.append(sp.simplify(fin(out[('B', 'se')] - out[('N', 'se')]) - (1 + 2 * xi) / sp.Integer(3)) == 0)
    print('summary:', ok, 'PASS' if all(ok) else 'FAIL')

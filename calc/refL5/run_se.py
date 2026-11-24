"""refL5: two-loop fermion self-energy, C2 S2 part (gluon dressed by the fermion bubble and the BM S2 two-point
counterterms), both schemes, ratio to the tree i pslash; and the C2 S2 vertex at kin1 / self-energy with the
transverse (5/6) part of BM's finite GG counterterm switched off (Paper I abelian convention), to derive the
5/6, 5/4, 5/12 convention offsets against Track H diagram by diagram."""
import sys, os, pickle
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
import gen
from gen import slash, Term, Builder, nid, K1, P, vsub
from run_gluon import run, ser
ep, xi, L = sp.symbols('ep xi L')

def se_C2S2(scheme):
    bld = Builder(scheme)
    nu, rho, g, d = nid(), nid(), nid(), nid()
    f = vsub(P, K1)
    line = '(1/i_)*i_*g_(1,%s)*i_*%s*i_*g_(1,%s)' % (nu, slash(f, 1), rho)
    out = []
    for f1_, d1 in bld.gprop(nu, g, K1):
        for f2_, d2 in bld.gprop(d, rho, K1):
            for fx, dx, lx, lab in bld.inserts(g, d, K1):
                t = Term(line + '*i_', [f] + d1 + d2 + dx, 1 + lx).mul(f1_).mul(f2_).mul(fx)
                if lx:
                    t.mul('i_')
                out.append(('se.' + lab, t))
    return out

def total(res):
    tot = 0
    for nl in (1, 2):
        if (nl, 'Ps') in res:
            tot += res[(nl, 'Ps')] * sp.exp(-nl * ep * L)
    return ser(tot)

fin = lambda x: sp.expand(x).coeff(ep, 0)
out = {}
for c56 in ('-5/6', '0'):
    Builder.c56 = c56
    for scheme in ('N', 'B'):
        out[(c56, scheme, 'se')] = total(run(se_C2S2(scheme), scheme, {'Ps': '(1/4)*(-1)*g_(1,p)'}, 'se2_%s_%s' % (scheme, c56.replace('/', '').replace('-', 'm'))))
        terms = gen.vertex_terms(scheme, 1, 'abS2')
        r = run(terms, scheme, {'P1': '(1/4)*g_(1,mu)', 'P2': '(1/4)*(-1)*g_(1,p)*p(mu)'}, 'vab_%s_%s' % (scheme, c56.replace('/', '').replace('-', 'm')))
        A = 0
        for nl in (1, 2):
            if (nl, 'P1') in r:
                A += (r[(nl, 'P1')] - r[(nl, 'P2')]) / (3 if scheme == 'B' else 3 - 2 * ep) * sp.exp(-nl * ep * L)
        out[(c56, scheme, 'vA')] = ser(A)
Builder.c56 = '-5/6'
for k, v in out.items():
    print(k, v)
pickle.dump(out, open('se2.pkl', 'wb'))
D = {}
for c56 in ('-5/6', '0'):
    D[(c56, 'psipsi')] = sp.factor(fin(out[(c56, 'B', 'se')] - out[(c56, 'N', 'se')]))
    D[(c56, 'psiGpsi')] = sp.factor(fin(out[(c56, 'B', 'vA')] - out[(c56, 'N', 'vA')]))
    D[(c56, 'K')] = sp.factor(D[(c56, 'psipsi')] - D[(c56, 'psiGpsi')])
    print('c56 =', c56, ': Delta_psipsi[C2S2] =', D[(c56, 'psipsi')], '; Delta_psiGpsi[C2S2] =', D[(c56, 'psiGpsi')], '; K = Dpp - DpGp =', D[(c56, 'K')])
want = {'psipsi': -(2679*xi**2 + 1792*xi + 55129) / sp.Integer(43200), 'psiGpsi': -(552*xi**2 + 471*xi + 17977) / sp.Integer(10800),
        'K': (16779 + 92*xi - 471*xi**2) / sp.Integer(43200)}
ok = [sp.simplify(D[('-5/6', k)] - w) == 0 for k, w in want.items()]
# Track H abelian (E5, E10): z_psi(Y^2TrY^2) = -(552xi^2+471xi+4477)/10800 ; s_B - s_N finite -(2679xi^2+1792xi+94729)/43200 + 7/4
trH_z = -(552*xi**2 + 471*xi + 4477) / sp.Integer(10800)
trH_se = -(2679*xi**2 + 1792*xi + 94729) / sp.Integer(43200) + sp.Rational(7, 4)
print('offsets (BM - Paper-I convention): psipsi', sp.simplify(D[('-5/6', 'psipsi')] - D[('0', 'psipsi')]),
      ' psiGpsi', sp.simplify(D[('-5/6', 'psiGpsi')] - D[('0', 'psiGpsi')]), ' K', sp.simplify(D[('-5/6', 'K')] - D[('0', 'K')]))
print('Paper-I-convention vertex remainder = Track H z_psi(Y2TrY2):', sp.simplify(D[('0', 'psiGpsi')] - trH_z) == 0)
print('Paper-I-convention self-energy remainder = Track H s_B - s_N finite:', sp.simplify(D[('0', 'psipsi')] - trH_se) == 0)
ok += [sp.simplify(D[('0', 'psiGpsi')] - trH_z) == 0, sp.simplify(D[('0', 'psipsi')] - trH_se) == 0]
print('summary:', ok, 'PASS' if all(ok) else 'FAIL')

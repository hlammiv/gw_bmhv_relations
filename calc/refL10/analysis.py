"""refL10 analysis of the A projection ghat_{mu nu} p_rho Gamma^{mu nu rho}(p,-p,0) / tree, per C_A S2 (= M_bh).
Reads per_A2.pkl (run.py A, fix32.py).  Writes analysis.out."""
import sys, os, pickle
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
import run, integ
from integ import ep
HERE = os.path.dirname(os.path.abspath(__file__))
xi, cT, ce, c3, L = sp.symbols('xi cT ce c3 L')
z3 = sp.Symbol('z3')
PER = pickle.load(open(os.path.join(HERE, 'per_A2.pkl'), 'rb'))
for x in PER:
    integ.rebuild_PH(x[3])
out = []
checks = []


def P(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    out.append(s)


def CHECK(name, ok):
    checks.append(ok)
    P('CHECK %-70s %s' % (name, 'pass' if ok else 'FAIL'))


def total(sel=None):
    acc = {1: 0, 2: 0}
    for (_, n, nl, v) in PER:
        if sel is None or n in sel:
            acc[nl] += v
    return run.finish(acc, 4 * ep)


F = total()
F = sp.expand(F.subs(sp.zeta(3), z3))
p2, p1, p0 = (sp.expand(F.coeff(ep, k)) for k in (-2, -1, 0))
BM = {cT: sp.Rational(5, 6), ce: 1, c3: sp.Rational(1, 6)}
P('== M_bh = A projection at (p,-p,0), pbar only, per C_A S2; c_T, c_e, c_3 symbolic (BM: 5/6, 1, 1/6)')
P('ep^-2 :', sp.factor(p2))
P('ep^-1 :', sp.collect(p1, [L, cT, ce, c3]))
P('-- BM values:')
d2, d1 = sp.factor(p2.subs(BM)), sp.factor(p1.subs(BM))
P('ep^-2 :', d2)
P('ep^-1 :', d1)
w2 = -(16 * xi**2 - 32 * xi + 289) / sp.Integer(576)
w1 = (3200 * xi**2 - 3592 * xi + 37547) / sp.Integer(34560)
CHECK('double pole = worker/L9 -(16xi^2-32xi+289)/576', sp.simplify(d2 - w2) == 0)
CHECK('single pole = worker/L9 (3200xi^2-3592xi+37547)/34560', sp.simplify(d1 - w1) == 0)
CHECK('poles L-free at ce = 1 (any cT, c3)', sp.expand(p1.subs(ce, 1)).coeff(L) == 0 and not p2.subs(ce, 1).has(L))
ks2, ks1 = 2 * d2.subs(xi, 1), 2 * d1.subs(xi, 1)
P('KS units (x2) at xi=1:', ks2, ks1)
CHECK('KS (4.11) xi=1: -91/96, 2477/1152', ks2 == sp.Rational(-91, 96) and ks1 == sp.Rational(2477, 1152))
# sensitivities
dcT = sp.factor(sp.diff(p1, cT)); dc3 = sp.factor(sp.diff(p1, c3))
P('d(single)/d cT =', dcT, ';  d(double)/d cT =', sp.diff(p2, cT))
CHECK('d/dcT = -(3xi-5)/4 (worker table)', sp.simplify(dcT + (3 * xi - 5) / 4) == 0)
P('d(single)/d c3 =', dc3, ';  d(double)/d c3 =', sp.diff(p2, c3))
nl = sp.factor(sp.expand(p1).coeff(L))
P('L/ep coefficient (general ce):', nl)
CHECK('L/ep = (ce-1)(16xi^2-32xi-47)/288 (worker)', sp.simplify(nl - (ce - 1) * (16 * xi**2 - 32 * xi - 47) / 288) == 0)
P('double pole at general ce:', sp.factor(p2))
# finite part at BM values vs worker's (= L9's printed) A-structure finite part
f0 = sp.expand(p0.subs(BM))
wf = (L**2 * (16 * xi**2 - 32 * xi + 289) / 576 - L * (660 * xi**3 + 660 * xi**2 - 3452 * xi + 28187) / 17280
      + (192000 * xi**3 - 137200 * xi**2 - 486272 * xi + 1898547) / sp.Integer(2073600))
P('finite (BM):', sp.collect(f0, L))
P('finite minus worker/L9:', sp.factor(sp.expand(f0 - wf)))
CHECK('finite part = worker/L9 printed F_fin (BM values)', sp.simplify(f0 - wf) == 0)
# graph-class locality
for name, sel in (('vertex graphs + GGG CT', [30, 31, 32]),):
    r = total(sel)
    P(name, ': ep^-2', sp.factor(r.coeff(ep, -2)), ' L/ep', sp.factor(sp.expand(r.coeff(ep, -1)).coeff(L)))
    CHECK(name + ' local (L-free poles)', sp.expand(r.coeff(ep, -1)).coeff(L) == 0)
r = total(list(range(30)))
P('Pi_R-dressed YM graphs: ep^-2', sp.factor(r.coeff(ep, -2)), ' L/ep', sp.factor(sp.expand(r.coeff(ep, -1)).coeff(L)))
P('%d/%d checks pass' % (sum(checks), len(checks)))
open(os.path.join(HERE, 'analysis.out'), 'w').write('\n'.join(out) + '\n')

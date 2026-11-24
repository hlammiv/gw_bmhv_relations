"""Track L7 (referee revision): dependence on the finite one-loop S2 gluon counterterm convention.
BM (2004.14398, used throughout L7): finite -(5/6) S2 Sbar_GG (transverse) + (1/3) gbar qbar^2.
SW (2312.11291, abelian): no transverse finite term.  Files res_*w.pkl from run.py with L7_SW=1.
Prints ghost X, Y poles, psibar psi C2S2 O(eta) finite part and the C2S2 Slavnov-Taylor (Ward) violation
at psibar(p)G(p)psi(0), eta^0, in both conventions."""
import os, pickle
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
ep, L, C2, CA, S2, xi = sp.symbols('ep L C2 CA S2 xi')
z3 = sp.Symbol('z3')
pole = lambda x: sp.expand(sum(t for t in sp.Add.make_args(sp.expand(x)) if t.as_coeff_exponent(ep)[1] < 0))
fin = lambda x: sp.expand(sum(t for t in sp.Add.make_args(sp.expand(x)) if t.as_coeff_exponent(ep)[1] == 0))


def cc(x, mon):
    """coefficient of a colour monomial (exact powers of C2, CA, S2), as in analysis.py"""
    x = sp.expand(x)
    pw = sp.Poly(mon, C2, CA, S2).monoms()[0]
    return sp.expand(sum(t / mon for t in sp.Add.make_args(x) if sp.Poly(t, C2, CA, S2).monoms()[0] == pw))


def two(t, k, mon):
    return cc(pickle.load(open(os.path.join(HERE, 'res_%s.pkl' % t), 'rb'))['two'].get(k, 0), mon)


for conv, suf in (('BM', ''), ('SW', 'w')):
    print('=== convention %s' % conv)
    X = two('G1BS' + suf, 'S0', CA * S2)
    Y = sp.expand(X + two('G1BS' + suf, 'S1', CA * S2))    # S1 = O(eta) coeff of p^2[X(1-eta)+eta Y] = Y - X
    print('  ghost X pole [CA S2]: %s' % sp.factor(pole(X)))
    print('  ghost Y pole [CA S2]: %s' % sp.factor(pole(Y)))
    print('  ghost X finite (L=0) [CA S2]: %s' % sp.factor(fin(X).subs(L, 0)))
    print('  ghost Y finite (L=0) [CA S2]: %s ; L^1 coeff %s' % (sp.factor(fin(Y).subs(L, 0)), sp.factor(fin(Y).coeff(L))))
    s1 = two('S1BS' + suf, 'S1', C2 * S2)
    print('  psibar psi O(eta) [C2 S2]: pole %s ; finite %s' % (pole(s1), sp.collect(fin(s1), L)))
    W = fin(two('V2BS' + suf, 'A0', C2 * S2) + two('V2BS' + suf, 'B0', C2 * S2))
    Sg = fin(two('S1BS' + suf, 'S0', C2 * S2))
    v = sp.factor(sp.expand(Sg - W))
    print('  C2S2 ST violation Sigma - (A+B) at eta^0 (ghost, Rbar c psi have no C2S2 part): %s' % v)
    if conv == 'BM':
        vBM = v
    else:
        print('  SW - BM violation: %s' % sp.factor(v - vBM))
        print('  SW violation vs 2312.11291 TrY^2Y^2 finite ct (471xi^2-92xi+1221)/43200, up to sign: %s'
              % sp.factor(v + (471 * xi ** 2 - 92 * xi + 1221) / sp.Integer(43200)))

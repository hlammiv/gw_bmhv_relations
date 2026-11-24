"""refJ4c r4: the restricted forest rule R_j implemented from the written description of trackB_grouping_rule.tex,
applied by hand to the gauge-loop group G (site on the fermion line, inner part = gluon+ghost self-energy).
Inner loop exact in d at d-dim q:  Pi_amp^{ab}(q) = (q^2 g - q q) pi_amp (-q^2)^{-eps},  pi_amp from r2 (Forcer, own
Feynman rules, ghost sign fixed by transversality).  Forest counterterm: -K[pi_amp] (no (-q^2)^{-eps}).
Hard region at p = 0 (D_X = 0); soft-region scan: the two inner lines l, l+q cannot both be made q-independent by a
shift -> no soft region.  Outer 4D at fixed mode: gamma algebra with 4D angular average qbar^a qbar^b -> gbar qbar^2/4:
  X = qhat^2 pit (-q^2)^{-eps} [-2 q^2 + qbar^2/2] / (q^2)^4      (pi_amp = i pit; from W = i i^2 (-i qhat^2)(-1) ...)
Euclidean: qhat^2 = -mu^2, q^2 = -(Q^2+mu^2), qbar^2 = -Q^2;  int d^4Q/pi^2 Q^{2m}(Q^2+mu^2)^{-a} = B(m+2,a-m-2) mu^{2(m+2-a)}.
Lemma: x = -c0 - c1/2."""
import re, os, sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
eps, xi, kap, z2, z3, z4 = sp.symbols('eps xi kap z2 z3 z4')
txt = open(os.path.join(HERE, 'fw', 'one_d4.res')).read()
body = re.search(r'EPIG=\((.*?)\);', txt, re.S).group(1).replace('\n', '').replace('i_', 'I').replace('ep', 'eps')
PIG = sp.sympify(body, locals=dict(eps=eps, xi=xi, kap=kap, z2=z2, z3=z3, z4=z4, I=sp.I)).subs(kap, 1)
pit = sp.series(-PIG / (3 - 2 * eps) / sp.I, eps, 0, 2).removeO()          # pi_amp / i
pole = sp.expand(pit).coeff(eps, -1) / eps
def outer(a_shift):
    # -mu^2 * int d^4Q/pi^2 [2 A^{-3-a} - (Q^2/2) A^{-4-a}], coefficient of mu^{-2a}
    t1 = sp.gamma(2) * sp.gamma(1 + a_shift) / sp.gamma(3 + a_shift)
    t2 = sp.gamma(3) * sp.gamma(1 + a_shift) / sp.gamma(4 + a_shift)
    return -(2 * t1 - t2 / 2)
c1 = sp.expand(sp.series(pit * outer(eps), eps, 0, 1).removeO())
c0 = sp.expand(-pole * outer(0))
x = sp.expand(sp.series(-c0 - c1 / 2, eps, 0, 1).removeO())
print('pi_amp/i =', sp.collect(sp.expand(pit), eps, sp.factor))
print('c0 =', sp.factor(c0), '   c1 =', sp.collect(c1, eps, sp.factor))
print('pole(c0+c1) =', sp.simplify(sp.expand(c0 + c1).coeff(eps, -1)))
print('rule x_G =', sp.collect(x, eps, sp.factor))
w = -5 * (13 - 3 * xi) / (72 * eps) + (45 * xi**2 + 219 * xi - 74) / 432
print('worker G group - rule (mine) =', sp.simplify(w - x))

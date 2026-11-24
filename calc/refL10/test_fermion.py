"""refL10: one-loop fermion subgraph checks against BM's singular S2 counterterms (own code).
bubble i Pi^{ij}(k) contracted with gbar_ij and kb_i kb_j; triangle (k,-k,0) with leg 3 contracted with p."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
import run, colour
from integ import *
from feyn import Idx, V3, ct_gg
K = {'k': 1}


def pole_part(expr_over_base):
    """inner result over base1 with X=(-k^2)^{-ep}: return Laurent coefficients ep^-1, ep^0 (L_k = log(-k^2) dropped)"""
    e = sp.expand(expr_over_base.subs(PH).subs(X, 1) * Dk ** 6)
    s = run.series_ep(sp.together(e), 1) / Dk ** 6
    return sp.expand(s.subs(run.L, 0))


bub = '(-1)*(1/2)*(i_)^5*g_(1,bi)*g_(1,lb)*g_(1,bj)*(g_(1,lb)-g_(1,kb))'
out = []
for name, cont in (('gbar', 'd_(bi,bj)'), ('kbkb', 'kb(bi)*kb(bj)')):
    E = run.run_form(bub + '*' + cont, 'tb_' + name) / sp.I      # run_form multiplies by i_
    v = do_inner(E.subs(run.feyn_mh, d - 4), 1, 1, 1)
    bp = pole_part(v)
    A, B = Idx('i', 'bar'), Idx('j', 'bar')
    C = run.run_form(ct_gg(A, B, K) + '*' + cont, 'tc_' + name) / sp.I
    C = sp.expand(C.subs({sp.Symbol('cT'): sp.Rational(5, 6), sp.Symbol('ce'): 1}))
    s = sp.expand(bp + C)
    out.append('bubble+CT [%s]: pole %s ; finite %s' % (name, sp.factor(s.coeff(ep, -1)), sp.factor(s.coeff(ep, 0))))

# triangle, both orientations, f-projected colour (Tr[T^c T^e3 T^e1] -> i S2/2 f^{c e3 e1}; reversed -> -i S2/2)
tri = {1: ('g_(1,p)*g_(1,lb)*g_(1,bx3)*(g_(1,lb)-g_(1,kb))*g_(1,bx1)*g_(1,lb)', 1, sp.I / 2),
       2: ('g_(1,p)*g_(1,lb)*g_(1,bx1)*(g_(1,lb)+g_(1,kb))*g_(1,bx3)*g_(1,lb)', -1, -sp.I / 2)}
for name, cont in (('gbar', 'd_(bx1,bx3)'), ('kbkb', 'kb(bx1)*kb(bx3)'), ('pkb', 'p(bx1)*kb(bx3)'), ('kbp', 'kb(bx1)*p(bx3)'), ('pp', 'p(bx1)*p(bx3)')):
    tot = 0
    for o, (tr, sig, cf) in tri.items():
        E = run.run_form('(-1)*(1/2)*(i_)^7*' + tr + '*' + cont, 'tt%d_%s' % (o, name)) / sp.I
        v = do_inner(E.subs(run.feyn_mh, d - 4), 2, 1, sig)
        tot += cf * pole_part(v)        # colour in units S2 f^{c e3 e1}
    E3, X3, X1 = Idx('E3', 'pvec'), Idx('x3', 'bar'), Idx('x1', 'bar')
    C = run.run_form('(-2/3/ep)*' + V3(E3, {}, X3, K, X1, {'k': -1}, comps=('b',)) + '*' + cont, 'tc3_' + name) / sp.I
    s = sp.expand((tot + C).subs({run.PP: -1}))
    out.append('triangle+CT [%s]: pole %s   (triangle pole %s)' % (name, sp.factor(s.coeff(ep, -1)),
                                                                 sp.factor(sp.expand(tot).coeff(ep, -1))))
print('\n'.join(out))
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'test_fermion.out'), 'w').write('\n'.join(out) + '\n')

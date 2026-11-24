"""Track L10: eta^0 finite parts of the local structures at BM's set (c_T = 5/6, ce = 1), per C_A S2, compared with
the L9 printed finite parts (trackL_gauge_evanescent.tex), which refer to (p,-p,0) at eta -> 0."""
import pickle, sys, os
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
xi, L, ep, cT, ce, cCA, z2, z3 = sp.symbols('xi L ep cT ce cCA z2 z3')
L9fin = {
    'bh': (16*xi**2-32*xi+289)/sp.Integer(576)*L**2 - (660*xi**3+660*xi**2-3452*xi+28187)/sp.Integer(17280)*L
          + (192000*xi**3-137200*xi**2-486272*xi+1898547)/sp.Integer(2073600),
    'hb': (8*xi**2+4*xi+183)/sp.Integer(576)*L**2 + (20*xi**3+980*xi**2-8016*xi-10729)/sp.Integer(17280)*L
          - (128800*xi**3+3003960*xi**2-17665052*xi+34206457+(933120*xi**2+9642240*xi+49662720)*z3)/sp.Integer(14515200),
    'hh': (6*xi**2-13*xi-56)/sp.Integer(144)*L**2 - (28*xi**3+136*xi**2-371*xi-3936)/sp.Integer(864)*L
          + (7520*xi**3+22550*xi**2-102227*xi-1139528)/sp.Integer(103680)}
F = pickle.load(open(os.path.join(HERE, 'F.pkl'), 'rb'))
for run in sys.argv[1:]:
    blk = {'bh': 'bh', 'bh2': 'bh', 'hb': 'hb', 'hb2': 'hb', 'hh': 'hh', 'bb': 'bb'}[run]
    for k in ('A', 'B1', 'B2'):
        v = sp.expand(F[run]['l2'][k].coeff(cCA).subs({cT: sp.Rational(5, 6), ce: 1}).coeff(ep, 0))
        print('%s %s finite: %s' % (run, k, sp.collect(v, [L, z3, z2], sp.factor)))
        if blk in L9fin:
            print('    minus L9 printed finite part: %s' % sp.collect(sp.expand(v - L9fin[blk]), [L, z3, z2], sp.factor))

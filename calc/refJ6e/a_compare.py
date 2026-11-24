# Referee J6e (a): loop (a_loops.pkl) + KSW (a_ksw.pkl), top Yukawa only, broken phase.
import os, sys, pickle
import sympy as sp
here = os.path.dirname(os.path.abspath(__file__))
L = pickle.load(open(os.path.join(here, 'a_loops.pkl'), 'rb'))
K = pickle.load(open(os.path.join(here, 'a_ksw.pkl'), 'rb'))
y, g, gp, m = sp.symbols('y g gp m', positive=True)
v = sp.Symbol('v', positive=True)
yu, yd, yl, Nc = sp.symbols('y_u y_d y_l N_c', real=True)
sub_loop = {m: y * v / sp.sqrt(2)}
sub_k = {yu: y, yd: 0, yl: 0}
Zt, Xt, Mt = K['tree']; Z1, X1, M1 = K['ksw_Ycons']; Z2, X2, M2 = K['ksw_Yviol']
dZs = set()
print('%-4s %-12s %-30s %-30s %-30s %s' % ('', 'entry', 'loop BMHV-NDR', 'KSW', 'sum', 'sum/tree'))
for kind, T, A, B in (('Z', Zt, Z1, Z2), ('X', Xt, X1, X2), ('M', Mt, M1, M2)):
    for key in T:
        lp = sp.simplify(Nc * L[(kind,) + key][0].subs(sub_loop)) if (kind,) + key in L else None
        if lp is None:
            continue
        ks = sp.simplify((A[key] + B[key]).subs(sub_k))
        tot = sp.simplify(lp + ks)
        tr = T[key]
        ratio = sp.simplify(tot / tr) if tr != 0 else ('0' if tot == 0 else 'NONZERO')
        if tr != 0:
            dZs.add(ratio)
        print('%-4s %-12s %-30s %-30s %-30s %s' % (kind, str(key), lp, ks, tot, ratio))
print('distinct ratios sum/tree over all nonzero tree entries:', dZs)
# NDR pole check: kinetic pole = N_c y^2 x tree for h (H_2 = N_c y^2)
print('NDR poles (x N_c, units 1/(16pi^2 eps)):')
for key in [('Z', 'h', 'h'), ('Z', 'G0', 'G0'), ('Z', 'G1', 'G1'), ('X', 'W1', 'G2'), ('X', 'W3', 'G0'), ('X', 'B', 'G0'), ('M', 'W1', 'W1')]:
    print('  ', key, sp.simplify(Nc * L[key][1].subs(sub_loop)))
# m_t^2 bookkeeping
print('W1W1: loop', sp.simplify(Nc * L[('M', 'W1', 'W1')][0]), ' KSW', sp.simplify((M1[('W1', 'W1')] + M2[('W1', 'W1')]).subs(sub_k).subs(v, sp.sqrt(2) * m / y)))

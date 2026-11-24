import pickle, sympy as sp
xi, eta, ep, zs, zf, d1s, z3 = sp.symbols('xi eta ep zs zf d1s z3')
CT = {zs: -xi, d1s: -xi, zf: (5 + xi)/6}
def AB(P1, P2):
    u = 1 - eta
    A = (P1 - P2/u)/3; B = (P2/u - A)/u
    tr = lambda X: sp.expand(sp.series(sp.expand(X/sp.I), eta, 0, 2).removeO())
    return tr(A), tr(B)
def show(lbl, e):
    e = sp.expand(e)
    for k in (0, 1):
        c = e.coeff(eta, k)
        print('  %s eta^%d: ' % (lbl, k), ' | '.join('ep^%d: %s' % (j, sp.factor(c.coeff(ep, j))) for j in (-2, -1, 0)))
W = {1: {'C2C2': ((7344*xi**2*z3 - 9332*xi**2 + 23616*xi*z3 - 31519*xi - 720*z3 + 3471)/sp.Integer(2520),
                  -(6336*xi**2*z3 - 3417*xi**2 + 2016*xi*z3 - 5082*xi - 288*z3 + 1891)/sp.Integer(2520)),
         'C2S2': (-(5797*xi**2 + 3256*xi - 106253)/sp.Integer(32400), 4*(7*xi**2 + 4*xi - 29)/sp.Integer(81))},
     2: {'C2C2': (-(22032*xi**2*z3 - 39217*xi**2 + 101088*xi*z3 - 81460*xi - 231984*z3 + 466925)/sp.Integer(45360),
                  (216*xi**2*z3 - 237*xi**2 + 15336*xi*z3 - 1252*xi - 27648*z3 + 35341)/sp.Integer(3780)),
         'C2S2': (-(467*xi**2 + 316*xi + 40167)/sp.Integer(32400), sp.Rational(7, 18))}}
for kin in (1, 2):
    R = pickle.load(open('/home/hlamm/Desktop/Ideas/contin_gw/calc/refL7/res_v%d.pkl' % kin, 'rb'))
    names = sorted(set(k[:-3] for k in R))
    for cn, col in (('SW', 'C2C2'), ('SW', 'C2S2'), ('BM', 'C2S2')):
        sel = [n for n in names if n.startswith(cn + '_') and ((col == 'C2S2') == (('_vp' in n) or ('ct_ph' in n)))]
        P1 = sum(R[n + '_V1'] for n in sel).subs(CT); P2 = sum(R[n + '_V2'] for n in sel).subs(CT)
        A, B = AB(P1, P2)
        print('kin%d %s %s (%d graphs: %s)' % (kin, cn, col, len(sel), ','.join(s[3:] for s in sel)))
        show('A', A); show('B', B)
        npole = 0
        for n in sel:
            a, b = AB(R[n + '_V1'].subs(CT), R[n + '_V2'].subs(CT))
            if sp.expand(a.coeff(eta, 1)).coeff(ep, -1) != 0 or sp.expand(a.coeff(eta, 1)).coeff(ep, -2) != 0: npole += 1
        print('   graphs with an O(eta) pole in A:', npole, 'of', len(sel))
        if (cn, col) in (('SW', 'C2C2'), ('BM', 'C2S2')):
            wa, wb = W[kin][col]
            print('   worker finite O(eta): A1 diff =', sp.simplify(sp.expand(A).coeff(eta, 1).coeff(ep, 0) - wa), ' B1 diff =', sp.simplify(sp.expand(B).coeff(eta, 1).coeff(ep, 0) - wb))
print('SW 2312.11291 vertex pole (=-ct): C2^2 -xi^2/(2ep^2) + (xi^2-9xi-9)/(12ep);  C2S2 (24xi^2-3xi-1)/(180ep)')

"""Track J6e (b): SM-side W-gamma box with dimensional IR regularization, BMHV minus NDR, projected with a general
evanescent four-fermion convention (tau on the HV side, a on the NDR side), per diagram, compared with the LEFT
classes of E18 (Track K engine), for general photon evanescent coupling c_gamma and photon gauge parameter xi_A.

Input: x1_box.txt (FORM, x1_box.frm = calc/trackJ6d/b1_box.frm diagrams + projections P1, P2 + references).
Decomposition (checked on the references in (0)):
   P1 = tr1[A gb_lam P_R] tr3[B gb^lam P_R]/16 (hat traces normalised): hat-free part x (HV) ; c1 + c3 (NDR).
   P2 = P1 with ghat_c ghat_d appended on line 2 and ghat_d ghat_c on line 4:  P2 = nh x - nh(nh-1) y  (HV),
        P2 = nh c1 + (2 nh - nh^2) c3 (NDR),  with y the Track-K coefficient of the antisymmetric hat pair and
        c1, c3 the coefficients of B_1, B_3 (antisymmetrised basis).  Both give  Yc = (P2 - nh P1)/(nh (1 - nh)).
   Physical coefficient:  HV(tau):  P1 - (1 - tau)(nh/2) Yc   (Track K: c(tau) = x - (1-tau)(n/2) y);
                          NDR(a):   P1 + (1 + 4a/3)(nh/2) Yc  (E18 / 2306.03138: B_3 -> (1 - (1 + 4a/3) eps) V).
   (tau, a) = (1, -3/4) is the J6d projection.  Single-hat-per-line structures are evanescent in both (zero physical part).
Integrals: massless photon (dN = dNx = 1/k^2), W propagator dW = 1/(k^2 - M_W^2), dWx = 1/(k^2 - xi_W M_W^2) (partial
fractions), int d^Dk/(i pi^{D/2}) (k^2)^s/(k^2 - M^2) = T(s, 1, M^2) exact in D = 4 - 2 eps (IR poles from s < -2).
Units as calc/trackJ6d/b2_box.py: ratio to tree times 16 pi^2: -M_W^2 sum coeff x integral; photon couplings in units of e.
"""
import re
import sys
import sympy as sp

nh, ep = sp.symbols('nh epsilon')
xW, xN = sp.symbols('xW xN')
dk, dW, dWx, dN, dNx, kb2, kh2 = sp.symbols('dk dW dWx dN dNx kb2 kh2')
tags = sp.symbols('l1 r1 h1 l2 r2 h2 l3 r3 h3 l4 r4 h4')
l1, r1, h1, l2, r2, h2, l3, r3, h3, l4, r4, h4 = tags
tau, a = sp.symbols('tau a')
cg = sp.Symbol('c_gamma')

txt = open('x1_box.txt').read().replace('\n', ' ')
E = {}
for m in re.finditer(r'(\w+)\s*=\s*([^;]*);', txt):
    E[m.group(1)] = sp.expand(sp.sympify(m.group(2).replace('^', '**')))

print('=== (0) reference structures: projections and decomposition ===')
for nm in ('RT', 'RH', 'RB1', 'RU', 'RC'):
    print('  %-3s P1 = %-12s P2 = %s' % (nm, sp.factor(E[nm + 'P1']), sp.factor(E[nm + 'P2'])))
Yc = lambda P1, P2: sp.simplify((P2 - nh * P1) / (nh * (1 - nh)))
physHV = lambda P1, P2: sp.simplify(P1 - (1 - tau) * nh / 2 * Yc(P1, P2))
physND = lambda P1, P2: sp.simplify(P1 + (1 + 4 * a / 3) * nh / 2 * Yc(P1, P2))
# HV tau structure: physical = tau * nh ; tree = 1 ; NDR: B1 -> 1, U -> 16[1 + ...], C -> 4[1 + a(4 - d)]
assert sp.simplify(physHV(E['RHP1'], E['RHP2']) - tau * nh) == 0
assert sp.simplify(physHV(E['RTP1'], E['RTP2']) - 1) == 0 and sp.simplify(physND(E['RB1P1'], E['RB1P2']) - 1) == 0
assert sp.simplify(physND(E['RCP1'], E['RCP2']) - 4 * (1 - a * nh)) == 0
U = sp.factor(physND(E['RUP1'], E['RUP2']))
print('  HV tau structure -> tau*nh ; NDR crossed -> 4[1 + a(4 - d)] (definition of a) ; uncrossed ->', U,
      ' (= 16 - (6 + 4a) eps: Track K B_k decomposition (10 - 6 eps) B_1 + 6 B_3 with the same B_3 rule)')
assert sp.simplify(U - (16 + 3 * nh + 6 * (1 + 4 * a / 3) * nh / 2)) == 0

# ------------------------------------------------------------------ radial reduction
def poch(x, n):
    r = sp.Integer(1)
    for i in range(n):
        r *= (x + i)
    return r
def cfac(n1, n2):
    return sp.factorial(n1 + 1) * poch(nh / 2, n2) / poch(2 + nh / 2, n1 + n2)
def reduce_radial(expr):
    out = {}
    if expr == 0:
        return out
    P = sp.Poly(expr, dk, dW, dWx, dN, dNx, kb2, kh2)
    for (ak, eW, eWx, eN, eNx, n1, n2), c in P.terms():
        key = (n1 + n2 - ak - eN - eNx, eW, eWx)        # photon massless: dN, dNx -> 1/k^2
        out[key] = sp.expand(out.get(key, 0) + c * cfac(n1, n2))
    return out
diags = ['13', '23', '14', '24']
R = {}
for s in 'BN':
    for d in diags:
        r1_, r2_ = reduce_radial(E['%s%sP1' % (s, d)]), reduce_radial(E['%s%sP2' % (s, d)])
        R[(s, d)] = {k: (r1_.get(k, 0), r2_.get(k, 0)) for k in set(r1_) | set(r2_)}

MW2 = sp.Symbol('M_W2', positive=True)
Dd = 4 - 2 * ep
def T(s, M2):
    return (-1) ** (s + 1) * sp.gamma(s + Dd / 2) * sp.gamma(1 - s - Dd / 2) / sp.gamma(Dd / 2) * M2 ** (s + Dd / 2 - 1)
def integral(key, xw):
    s, eW, eWx = key
    if eW and eWx:
        return (T(s, MW2) - T(s, xw * MW2)) / (MW2 - xw * MW2)
    if eW:
        return T(s, MW2)
    if eWx:
        return T(s, xw * MW2)
    return 0                     # scaleless

def hard(d, sub, xw, xn, tval, aval):
    """hard (= full, DR-IR) BMHV - NDR of diagram d, physical coefficient, units of the tree, x 16pi^2/e^2."""
    tot = 0
    for k, (B, _) in R[('B', d)].items():
        pass
    keys = set(R[('B', d)]) | set(R[('N', d)])
    for k in keys:
        Bp = R[('B', d)].get(k, (0, 0)); Np = R[('N', d)].get(k, (0, 0))
        cB = physHV(*[sp.expand(x.subs(sub).subs({xW: xw, xN: xn})) for x in Bp]).subs(tau, tval)
        cN = physND(*[sp.expand(x.subs(sub).subs({xW: xw, xN: xn})) for x in Np]).subs(a, aval)
        dc = sp.simplify((cB - cN).subs(nh, -2 * ep))
        if dc == 0:
            continue
        tot += dc * integral(k, xw)
    val = sp.series(sp.simplify(-MW2 * tot), ep, 0, 1).removeO()
    val = sp.simplify(sp.expand(val))
    assert not val.has(ep), ('pole left', d, val)
    return sp.nsimplify(val, rational=True) if val.is_number else val

# ------------------------------------------------------------------ LEFT classes from the Track K engine
sys.path.insert(0, '../trackK')
import kengine as K
ck = K.ndr_one_loop('V')
hv = K.hv_one_loop('V', 'L', 'L')
cls = {'13': 'b', '23': 'c2', '14': 'c1', '24': "b'"}
dr = {}
for d, c in cls.items():
    dn = {k: sp.expand(v.subs(K.nsym, -2 * K.eps)) for k, v in ck[c].items()}
    vN = dn.get(1, 0) + dn.get(3, 0) * (1 - (1 + sp.Rational(4, 3) * a) * K.eps)
    vN = sp.series(sp.expand(vN), K.eps, 0, 2).removeO().coeff(K.eps, 1)
    c0, c1_ = K.eps_parts(K.hv_phys(hv[c]))
    vH = c1_.get('VLL', 0).subs(K.tau, tau)
    dr[d] = sp.expand(K.SIGN[c] * (vH - vN) / 4)
print('\n  E18 / Track K per-class Delta r(tau, a) (units alpha/4pi x Q_i Q_j):', {cls[d]: dr[d] for d in diags})

print('\n=== (1) per diagram, Feynman gauge, general (tau, a): hard BMHV - NDR / (Q_i Q_j) vs -Delta r_class ===')
def photon_sub(cgv):
    s = {}
    for i in range(4):
        s[tags[3 * i]] = sp.Symbol('Q%d' % (i + 1)); s[tags[3 * i + 1]] = sp.Symbol('Q%d' % (i + 1))
        s[tags[3 * i + 2]] = cgv * sp.Symbol('Q%d' % (i + 1))
    return s
Qs = sp.symbols('Q1 Q2 Q3 Q4')
pair = {'13': (0, 2), '23': (1, 2), '14': (0, 3), '24': (1, 3)}
res = {}
for cgv in (1, 0, cg):
    for d in diags:
        v = hard(d, photon_sub(cgv), 1, 1, tau, a)
        i, j = pair[d]
        q = sp.factor(sp.nsimplify(sp.simplify(v / (Qs[i] * Qs[j])), rational=True))
        res[(cgv, d)] = q
        cmp = sp.simplify(q + dr[d])
        print('  c_gamma = %-7s D%s (class %-2s): %-40s  + Delta r_class = %s' % (cgv, d, cls[d], sp.expand(q), sp.factor(cmp)))
        if cgv == 1:
            assert cmp == 0
print('  => c_gamma = 1: hard(D) = -Delta r_class(tau, a) for every diagram and every (tau, a) [per-diagram correspondence].')

print('\n=== (2) photon gauge parameter: xi_A dependence of the hard difference (xi_W = 1) ===')
for cgv in (1, 0, cg):
    for d in diags:
        v = hard(d, photon_sub(cgv), 1, xN, tau, a)
        i, j = pair[d]
        q = sp.factor(sp.nsimplify(sp.simplify(v / (Qs[i] * Qs[j])), rational=True))
        extra = sp.factor(sp.nsimplify(sp.simplify(q - res[(cgv, d)]), rational=True))
        print('  c_gamma = %-7s D%s: hard/(Q_iQ_j) - Feynman value = %s' % (cgv, d, extra))
        res[('xi', cgv, d)] = extra
print('  W gauge parameter (xi_A = 1): ', end='')
xws = sp.Rational(3, 7)
ok = True
for cgv in (1, 0):
    for d in diags:
        v = hard(d, photon_sub(cgv), xws, 1, tau, a)
        i, j = pair[d]
        q = sp.factor(sp.nsimplify(sp.simplify(v / (Qs[i] * Qs[j])), rational=True))
        ok &= sp.simplify(q - res[(cgv, d)]) == 0
print('xi_W = 3/7 gives the Feynman-gauge values for c_gamma = 0, 1:', ok)

print('\n=== (3) summed hard box for beta and mu decay, general (tau, a, c_gamma, xi_A) ===')
procs = {'beta': (sp.Rational(2, 3), -sp.Rational(1, 3), -1, 0), 'mu': (0, -1, -1, 0)}
X = sp.Symbol('X')
Bsum = {}
for pr, qv in procs.items():
    tot = 0
    for d in diags:
        i, j = pair[d]
        tot += (res[(cg, d)] + res[('xi', cg, d)]) * qv[i] * qv[j]
    Bsum[pr] = sp.factor(sp.expand(tot))
    print('  %-4s: %s' % (pr, Bsum[pr]))
dB = sp.factor(sp.nsimplify(sp.expand(Bsum['beta'] - Bsum['mu']), rational=True))
print('  B_beta - B_mu (hard) =', dB)
target = -sp.Rational(8, 3) * (a + sp.Rational(3, 4) + cg**2 * (1 - tau) / 4)
assert sp.simplify(dB - target) == 0
print('              = 4(X - 2)/3 + (2/3) c_gamma^2 (tau - 1) - (2/3)(tau - 1),  X = tau/2 - 2a  (check:',
      sp.simplify(dB - (sp.Rational(4, 3) * (tau / 2 - 2 * a - 2) + sp.Rational(2, 3) * (cg**2 - 1) * (tau - 1))) == 0, ')')
print('  => xi_A drops out of B_beta - B_mu; at c_gamma = 1 it is 4(X - 2)/3 (J6d [C], now computed);')
print('     the c_gamma dependence cancels in the ratio only for tau = 1 (the J6d/referee statement holds at tau = 1 only).')
for cgv in (1, 0):
    print('     c_gamma = %d: B_beta - B_mu = %s ; beta alone: %s ; mu alone: %s' % (cgv, sp.factor(dB.subs(cg, cgv)),
          sp.factor(sp.nsimplify(Bsum['beta'], rational=True).subs(cg, cgv)), sp.factor(sp.nsimplify(Bsum['mu'], rational=True).subs(cg, cgv))))
Bsum = {k: sp.nsimplify(v, rational=True) for k, v in Bsum.items()}
import pickle
pickle.dump({'Bsum': Bsum, 'res': {str(k): v for k, v in res.items()}}, open('x2_box.pkl', 'wb'))

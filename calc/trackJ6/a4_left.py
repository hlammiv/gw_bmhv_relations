"""Track J6: LEFT side of the beta-decay matching.  One-loop QED correction to
     O = (ubar gamma^mu P_L d)(ebar gamma_mu P_L nu)
on open lines, HV (four-dimensional operator, D-dimensional photon; evanescent projection parameter tau
of Track K) versus NDR with the evanescent parameter a of Cirigliano et al. 2306.03138,
     g^al g^rho g^be P_L (x) g_be g_rho g_al P_L = 4[1 + a(4-d)] g^rho P_L (x) g_rho P_L + E(a).
Uses the Track K engine (calc/trackK/kengine.py): each diagram = (alpha/4pi) * charge * s * (1/4)(1/eps + const) * structure.
Classes for (psibar_1 G psi_2)(psibar_3 G psi_4) = (u d)(e nu):
   a1: photon u-d (Q_u Q_d);  b: photon between the two outgoing lines u,e (Q_u Q_e, s=-1);
   c2: photon d-e (Q_d Q_e, s=+1);  a2, b', c1 involve the neutrino and vanish.
"""
import sys
sys.path.insert(0, '../trackK')
import sympy as sp
import kengine as K
from kengine import nsym, eps, tau

a = sp.Symbol('a')
Qu, Qd, Qe = sp.symbols('Q_u Q_d Q_e')
charge = {'a1': Qu * Qd, 'b': Qu * Qe, 'c2': Qd * Qe}
phys = {Qu: sp.Rational(2, 3), Qd: -sp.Rational(1, 3), Qe: -1}

# ---- NDR: B_k coefficients, then the a-prescription  B_3 -> (1 - (1+4a/3) eps) V  (from the definition of a)
ck = K.ndr_one_loop('V')
ndr = {}
for c in charge:
    d = {k: sp.expand(v.subs(nsym, -2 * eps)) for k, v in ck[c].items()}
    assert set(d) <= {1, 3}, d
    val = d.get(1, 0) + d.get(3, 0) * (1 - (1 + sp.Rational(4, 3) * a) * eps)
    val = sp.series(sp.expand(val), eps, 0, 2).removeO()
    ndr[c] = (val.coeff(eps, 0), sp.expand(val.coeff(eps, 1)))
    print('NDR  class %-3s: B_k = %s  ->  (%s) + (%s) eps' % (c, d, ndr[c][0], ndr[c][1]))
# cross-check of the prescription against its definition: class c2 structure = 4(1 + 2 a eps)
assert sp.expand(ndr['c2'][0] - 4) == 0 and sp.expand(ndr['c2'][1] - 8 * a) == 0
# BMU/Greek value of kengine corresponds to a = -1
assert sp.expand((-(1 + sp.Rational(4, 3) * a)).subs(a, -1) - sp.Rational(1, 3)) == 0

# ---- HV
hv = K.hv_one_loop('V', 'L', 'L')
hvp = {}
for c in charge:
    p = K.hv_phys(hv[c])
    c0, c1 = K.eps_parts(p)
    hvp[c] = (c0, c1)
    print('HV   class %-3s: eps^0 %s ; eps^1 %s' % (c, c0, c1))

print()
pole_n = sum(charge[c] * K.SIGN[c] * ndr[c][0] for c in charge) / 4
pole_h = sum(charge[c] * K.SIGN[c] * hvp[c][0].get('VLL', 0) for c in charge) / 4
print('pole coefficient of VLL (vertex diagrams): NDR', sp.factor(pole_n), ' HV', sp.factor(pole_h))
wf = -(Qu**2 + Qd**2 + Qe**2) / 2      # Feynman gauge wave-function part, same in both schemes
print('  + wave functions (Feynman gauge) %s : total = %s  (gamma_0: C ~ 1 + (alpha/4pi) * 2 * ln(M^2/mu^2))'
      % (wf, sp.simplify((pole_n + wf).subs(phys))))

r_n = sp.expand(sum(charge[c] * K.SIGN[c] * ndr[c][1] for c in charge) / 4)
print('finite constant of the LEFT matrix element, NDR(a):  r_NDR =', r_n, ' ->', sp.expand(r_n.subs(phys)))
print('   a-dependence of C_beta = -d r/da * a = %s * a   [Cirigliano et al.: (alpha/pi) a/6 = (alpha/4pi) 2a/3]'
      % sp.expand(-sp.diff(r_n, a).subs(phys)))
names = sorted(set().union(*[set(hvp[c][1]) for c in charge]))
r_h = {nm: sp.expand(sum(charge[c] * K.SIGN[c] * hvp[c][1].get(nm, 0) for c in charge) / 4) for nm in names}
print('finite constants, HV(tau):')
for nm in names:
    print('   %s : %s  -> %s' % (nm, r_h[nm], sp.expand(r_h[nm].subs(phys))))
d = sp.expand(r_h['VLL'] - r_n)
print('Delta r = r_HV(tau) - r_NDR(a) on VLL =', sp.collect(d, [Qu * Qd, Qu * Qe, Qd * Qe]), ' ->', sp.expand(d.subs(phys)))
print('  per class:', {c: sp.expand(K.SIGN[c] * (hvp[c][1].get('VLL', 0) - ndr[c][1]) / 4) for c in charge})
B = lambda aa: aa / 6 - sp.Rational(3, 4)
BHV = sp.expand(B(a) - d.subs(phys) / 4)
print('C_beta^HV(tau) = 1 + (alpha/pi) ln(M_Z/mu) + (alpha/pi) B_HV,  B_HV = B(a) - Delta r/4 =', BHV,
      ' (a must drop out:', sp.diff(BHV, a) == 0, ')')
for t in (0, 1, 2):
    print('   tau = %d : B_HV = %s ;  NDR a = -1 (Greek/BMU): %s, a = 1: %s' % (t, BHV.subs(tau, t), B(-1), B(1)))
print('chirality-violating finite terms (to be removed by the chiral-symmetry-restoring counterterm):',
      {nm: sp.expand(v.subs(phys)) for nm, v in r_h.items() if nm != 'VLL'})

"""Track J6d, step 3: fermion-loop W self-energy, BMHV minus NDR, exact in D = 4 - 2 eps.

Input: w1_self.txt (FORM, w1_self.frm): the trace tr[V^mu (K+m1) V^nu (K+p+m2)] d1 d2 to O(p^2), as terms
kb2^n1 kh2^n2 d1^a e2^b x {d_(mu,nu), p.p d_(mu,nu), p(mu) p(nu)}.
Integrals (exact):  int d^Dk/(i pi^{D/2}) (k^2)^s / (k^2 - m^2)^a
      = (-1)^{s+a} Gamma(s + D/2) Gamma(a - s - D/2) / (Gamma(D/2) Gamma(a)) (m^2)^{s + D/2 - a}
with the radial factor c(n1, n2) of b2_box.py.  Pi^{mu nu} = -(g_W^2/16 pi^2) x (colour) x int[trace]
(i Pi = sum of diagrams; one W vertex coupling g_W = g/sqrt2 each), (4 pi)^eps and mu^{2 eps} dropped (MS-bar;
they multiply the finite difference by 1 + O(eps)).
Cases: (a) one massless doublet: m1 = m2 = 0 is scaleless; to separate UV from IR a common mass m is put in both
denominators (the numerator mass terms drop out of the LL loop, so this is also an exactly degenerate doublet);
(b) t-b loop at p = 0: m1 = m_t, m2 = 0 (and the reverse).
"""
import re
import sympy as sp

ep = sp.Symbol('epsilon')
nh = -2 * ep
D = 4 - 2 * ep
m2s, mt2 = sp.symbols('m2 m_t2', positive=True)
d1, e2, kb2, kh2 = sp.symbols('d1 e2 kb2 kh2')
dmn, pp, pmpn = sp.symbols('gbar_munu pbar2 pbar_mu_pbar_nu')

txt = open('w1_self.txt').read().replace('\n', ' ')
E = {}
for m in re.finditer(r'(\w+)\s*=\s*([^;]*);', txt):
    body = m.group(2).replace('d_(mu,nu)', 'gbar_munu').replace('p(mu)*p(nu)', 'pbar_mu_pbar_nu').replace('p.p', 'pbar2')
    body = body.replace('ord', '1').replace('^', '**')
    E[m.group(1)] = sp.expand(sp.sympify(body))

def poch(x, n):
    r = sp.Integer(1)
    for i in range(n):
        r *= (x + i)
    return r
def cfac(n1, n2):
    return sp.factorial(n1 + 1) * poch(nh / 2, n2) / poch(2 + nh / 2, n1 + n2)
def T(s, a, M2):
    if a == 0:
        return 0
    return (-1) ** (s + a) * sp.gamma(s + D / 2) * sp.gamma(a - s - D / 2) / (sp.gamma(D / 2) * sp.gamma(a)) * M2 ** (s + D / 2 - a)

def integrate(expr, case):
    tot = 0
    P = sp.Poly(expr, d1, e2, kb2, kh2)
    for (a, b, n1, n2), c in P.terms():
        n = n1 + n2
        if case == 'degenerate':
            val = T(n, a + b, m2s)
        elif case == 'top1':          # m1 = m_t, m2 = 0  (e2 = 1/k^2)
            val = T(n - b, a, mt2)
        elif case == 'top2':          # m1 = 0, m2 = m_t  (d1 = 1/k^2)
            val = T(n - a, b, mt2)
        tot += c * cfac(n1, n2) * val
    return tot

def eps0(x):
    s = sp.series(sp.simplify(x), ep, 0, 1).removeO()
    return sp.simplify(sp.expand(s))

print('=== (1) one left-handed doublet, O(p^2), common IR mass m (units g_W^2/16pi^2 per colour) ===')
dB2 = integrate(E['PiB2'], 'degenerate')
dN2 = integrate(E['PiN2'], 'degenerate')
diff2 = eps0(-(dB2 - dN2))
print('  Pi_BMHV - Pi_NDR at O(p^2) =', diff2)
assert not diff2.has(sp.log) and not diff2.has(m2s)
nd = sp.series(sp.simplify(-dN2), ep, 0, 1).removeO()
print('  NDR pole part (check, transverse):', sp.factor(sp.expand(nd).coeff(ep, -1)))
cg = sp.expand(diff2).coeff(dmn)
B = sp.expand(cg).coeff(pp)
C = sp.expand(diff2).coeff(pmpn)
print('  decomposition  B pbar^2 gbar + C pbar pbar = -C (pbar^2 gbar - pbar pbar) + (B + C) pbar^2 gbar :  B = %s, C = %s' % (B, C))
print('  non-transverse part (B + C) pbar^2 gbar^{mu nu} with B + C = %s  [units g_W^2/16pi^2 = g^2/(32 pi^2)]' % (B + C))
print('    = %s g^2/(16 pi^2) per doublet; KSW 2611.00141 restoring counterterm (1/16pi^2) 1/2 dF_W Wbar Box Wbar,' % ((B + C) / 2))
print('      dF_W = -(N_f/3)(1+N_c) g^2 S_2(F_L) = -g^2/6 per doublet  =>  Pi_ct = -dF_W pbar^2 gbar = +g^2/6 pbar^2 gbar')
print('    BMHV - NDR + counterterm, non-transverse part:', sp.simplify((B + C) / 2 + sp.Rational(1, 6)), '(units g^2/16pi^2)')
assert sp.simplify((B + C) / 2 + sp.Rational(1, 6)) == 0
print('    transverse remainder -C (pbar^2 g - pbar pbar), C =', C, ': the KSW counterterm cancels BMHV - NDR completely')
print('    (no finite delta Z_W left); in any case it is common to beta and muon decay and O(q^2/M_W^2).')
assert C == 0

print('\n=== (2) the same at p = 0 ===')
d0 = eps0(-(integrate(E['PiB0'], 'degenerate') - integrate(E['PiN0'], 'degenerate')))
print('  degenerate doublet of mass m: Pi_BMHV(0) - Pi_NDR(0) =', d0, ' (-> 0 for m -> 0; massless: scaleless, exactly 0)')
for case in ('top1', 'top2'):
    dt = eps0(-(integrate(E['PiB0'], case) - integrate(E['PiN0'], case)))
    print('  t-b loop (%s), per colour: Pi_BMHV(0) - Pi_NDR(0) = %s   [units g_W^2/16pi^2]' % (case, dt))
ndr_t = sp.series(sp.simplify(-integrate(E['PiN0'], 'top1')), ep, 0, 1).removeO()
print('  NDR t-b loop at p = 0 (per colour, for orientation):', sp.simplify(sp.expand(ndr_t)))
print('  => with N_c = 3: Delta Pi_WW(0) = N_c g^2 m_t^2/(32 pi^2) x (coefficient above), a non-symmetric W mass shift,')
print('     removed by the Yukawa/Higgs-sector restoring counterterm (KSW S_fct,Higgs, phi^dagger phi W W); not compared here.')
print('     It enters beta and muon decay through the same W propagator at q^2 ~ 0 and cancels identically in the ratio.')

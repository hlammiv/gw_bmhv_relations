"""Track C, check 1: one-loop gauge-boson two-point function.

Schemes (single right-handed fermion of hypercharge Y; multiply by Tr Y^2 for the model):
  B   standard BMHV chiral QED (2109.11042): vertex i e Y gammabar^mu P_R, propagator i kslash/k^2
  II  "propagator prescription": same vertices, propagator S_chi = i kbarslash/k^2 only
      (the gamma5-odd part; the claim is that B == II identically)
  V   vector-like covariant form with ONE projector: tr[gamma^mu P_R S gamma^nu S]
      (Luscher-type construction with D_V = i dslash + e Y Aslash, see note)
  RR  loop made of the two gamma5-even pieces R/2 = i khatslash/k^2
Output: i Pi^{mu nu}(p) / (e^2 Y^2) in units i/(16 pi^2), expanded in eps; p may have a hat part.
We verify
  * Pi_B == Pi_II (integrand level)
  * Pi_V - Pi_B == Pi_RR (integrand level) and Pi_V = (1/2) Pi_QED, exactly transverse in d dims
  * divergent part of Pi_B  vs  S_sct of 2109.11042 eq. (SingularCT1Loop)
  * non-transverse finite part of Pi_B vs first term of S_fct, eq. (Sfct1L)
  * LIM_{d->4}(Pi_V - Pi_B) = + (1/3) pbar^2 gbar^{mu nu}: equals the counterterm vertex exactly.
"""
import sympy as sp
from bmhv_engine import *

x = sp.Symbol('x', positive=True)
p0, p1, p2, p3, ph = sp.symbols('p0 p1 p2 p3 ph', real=True)
p = [p0, p1, p2, p3, ph, 0]
pbar2 = p0**2 - p1**2 - p2**2 - p3**2
phat2 = -ph**2
psq = pbar2 + phat2
P2 = sp.Symbol('P2')       # stands for p^2 inside Delta
L = sp.Symbol('L')         # log(-p^2/mu^2)

l = lvec(two_hat=True)
k = [l[i] - x*p[i] for i in range(6)]
kp = [l[i] + (1 - x)*p[i] for i in range(6)]
Sk, Skp = slash(k), slash(kp)
bar = lambda v: v[:4] + [0, 0]
hat = lambda v: [0, 0, 0, 0] + v[4:]

def numerator(scheme, mu, nu):
    """i Pi = - int tr[V S V S],  V = i e gamma..., S = i kslash/k^2  ->  -e^2 * int tr[...]/(k^2 (k+p)^2);
    we return -tr[...] (coefficient of e^2 Y^2)."""
    gm, gn = g_up(mu), g_up(nu)
    if scheme == 'B':
        M = gm*PR*Sk*gn*PR*Skp
    elif scheme == 'II':
        M = gm*PR*slash(bar(k))*gn*PR*slash(bar(kp))
    elif scheme == 'V':
        M = gm*PR*Sk*gn*Skp
    elif scheme == 'QED':
        M = gm*Sk*gn*Skp
    elif scheme == 'RR':   # tr[gammabar^mu (R/2)(k) gammabar^nu P_L (R/2)(k+p)] with R/2 = i khat/k^2
        M = gm*slash(hat(k))*gn*PL*slash(hat(kp))
    return -tr(M)

def Pi(scheme, mu, nu):
    N = numerator(scheme, mu, nu)
    Delta = -x*(1 - x)*P2
    r = loop_integrate(N, 2, Delta, average_hat=True)
    # Delta^-eps = (x(1-x))^-eps * exp(-eps L)
    r = r.replace(DeltaEps, lambda D: sp.exp(-eps*(sp.log(x) + sp.log(1 - x) + L)))
    r = sp.series(r, eps, 0, 1).removeO()
    r = sp.integrate(sp.expand(r), (x, 0, 1))
    return sp.expand(r.subs(P2, psq))

def Pi_fast(scheme, mu, nu):
    """independent evaluation path: Laurent series term by term + closed-form Feynman integrals"""
    N = numerator(scheme, mu, nu)
    r = loop_integrate_series(N, 2, -x*(1 - x)*P2, U_ + V_ + L, average_hat=True)
    return sp.expand(feynman_int01(r, x).subs(P2, psq))

comps = [(0, 0), (1, 1), (0, 1), (1, 2)]
gbar = lambda m, n: ETA[m] if m == n else 0
pu = [p0, p1, p2, p3]

# --- integrand-level identities
for (m, n) in comps:
    assert sp.expand(numerator('B', m, n) - numerator('II', m, n)) == 0
    assert sp.expand(numerator('V', m, n) - numerator('B', m, n) - numerator('RR', m, n)) == 0
print("[identity, true by algebra] integrands: Pi_B == Pi_II,  Pi_V - Pi_B == Pi_RR")

res = {s: {c: Pi(s, *c) for c in comps} for s in ('B', 'V', 'QED', 'RR')}

for s_ in res:
    for c in comps:
        assert sp.expand(res[s_][c] - Pi_fast(s_, *c)) == 0
print("two independent integration paths (sympy series/integrate vs closed forms) agree   OK")

# --- V = QED/2 after integration (the gamma5-odd part integrates to zero), and transverse
for c in comps:
    assert sp.simplify(res['V'][c] - res['QED'][c]/2) == 0
# transversality of QED for barred index with full p (need the hat components too; test at ph=0)
full = {(m, n): Pi_fast('QED', m, n).subs(ph, 0) for m in range(4) for n in range(4) if m <= n}
for n in range(4):
    div = sum(ETA[m]*pu[m]*full[(min(m, n), max(m, n))] for m in range(4))
    assert sp.simplify(div) == 0
print("[QED identity, not a chiral test] Pi_V = Pi_QED/2 and p_mu Pi_QED^{mu nu} = 0 (p hat = 0)")

# --- BMHV result versus the tensor structures of 2109.11042
# Fit: i Pi_B/(e^2) = A1*(pbar^mu pbar^nu - pbar^2 gbar) /eps + A2 * phat^2 gbar /eps + finite
def decompose(expr, m, n):
    pole = sp.expand(expr.coeff(eps, -1))
    fin = sp.expand(expr.coeff(eps, 0))
    return pole, fin

print("\nBMHV self-energy  i Pi_B^{mu nu}/(e^2 Y^2) in units i/16pi^2:")
ok = True
for c in comps:
    m, n = c
    T = pu[m]*pu[n] - pbar2*gbar(m, n)
    pole, fin = decompose(res['B'][c], m, n)
    pole_claim = sp.Rational(2, 3)*T - sp.Rational(1, 3)*phat2*gbar(m, n)
    ok &= sp.expand(pole - pole_claim) == 0
    # finite part at phat = 0:  transverse piece * (c1 - (2/3) L) + local non-transverse piece
    fin0 = fin.subs(ph, 0)
    nonT = sp.Rational(-1, 3)*pbar2*gbar(m, n)
    transverse = sp.expand(fin0 - nonT)
    ratio = sp.simplify(transverse/T) if T != 0 else transverse
    print(f"  ({m},{n}): pole ok={sp.expand(pole - pole_claim) == 0};  (finite - (-1/3) pbar^2 gbar)/T = {ratio}")
assert ok
print("  [TEST vs 2109.11042] pole part = (2/3)(pbar^mu pbar^nu - pbar^2 gbar) - (1/3) phat^2 gbar   OK")
print("  -> S_sct = -(e^2/16pi^2 eps) Y^2 [ (2/3) Sbar_AA + (1/3) int (1/2) Abar hat-d^2 Abar ]  (matches 2109.11042)")

# --- difference V - B
print("\nDifference  i(Pi_V - Pi_B)/(e^2 Y^2)  (= RR loop):")
for c in comps:
    m, n = c
    d = sp.expand(res['V'][c] - res['B'][c])
    assert sp.expand(d - res['RR'][c]) == 0
    pole, fin = decompose(d, m, n)
    T = pu[m]*pu[n] - pbar2*gbar(m, n)
    print(f"  ({m},{n}): pole = {sp.factor(pole)},  finite(phat=0) = {sp.factor(fin.subs(ph, 0))}")
    assert sp.expand(fin.subs(ph, 0) - sp.Rational(1, 3)*pbar2*gbar(m, n)) == 0
print("  [TEST vs 2109.11042] LIM (Pi_V - Pi_B) = +(1/3) pbar^2 gbar^{mu nu}  per unit e^2 Y^2/(16 pi^2)")
print("  counterterm vertex from S_fct = -(e^2 Y^2/(6*16pi^2)) Abar.dbar^2 Abar :  +(1/3) pbar^2 gbar^{mu nu}   -> equal, no remainder")

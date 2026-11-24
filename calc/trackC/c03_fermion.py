"""Track C, check 3: fermion self-energy and fermion-gauge vertex at zero momentum transfer,
general R_xi gauge, external momentum p purely 4-dimensional and off-shell (IR safe).

Rules (Minkowski, as in 2109.11042):  S(q) = i qslash/q^2,
  photon propagator  -i [g_{mu nu} - (1-xi) k_mu k_nu/k^2]/k^2   (d-dimensional),
  B   : vertex i e Y gammabar^mu P_R                         (standard BMHV)
  Vb  : vertex i e Y gammabar^mu, ONE projector P_R at the end of the line
        (vector-like coupling of the 4-dim gauge field; Luscher-type line  S_A P_L)
  V   : vertex i e Y gamma^mu (d-dim gauge field), one projector
Diagrams (coefficients of e^2 Y^2 resp. e^3 Y^3, units i/(16 pi^2)):
  Sig = i Gamma^(1)_{psibar psi}(p),   Lam^rho = i Gamma^(1) rho(p,p)
Ward identity:  Lam^rho = (eY) d Sig / d p_rho.
Tested claims
  (1) B violates it by a local term:  Lam_B^rho - d_rho Sig_B = (5+xi)/6 gammabar^rho P_R
      -> counterterm (5+xi)/6 e^2 Y^2/(16 pi^2) i psibar dbarslash P_R psi   [2109.11042 eq. (Sfct1L)]
  (2) this violation equals, at integrand level, MINUS the diagram in which both fermion
      propagators adjacent to the external vertex are replaced by R/2 = i qhatslash/q^2
  (3) Vb and V satisfy the identity exactly (to the order computed, incl. finite parts)
  (4) differences  Sig_V - Sig_B,  Lam_V - Lam_B  (local, finite) are printed.
"""
import sympy as sp
from bmhv_engine import *

x = sp.Symbol('x', positive=True)
xi = sp.Symbol('xi')
p0, p1, p2, p3 = sp.symbols('p0 p1 p2 p3', real=True)
p = [p0, p1, p2, p3, 0, 0]
psq = p0**2 - p1**2 - p2**2 - p3**2
P2 = sp.Symbol('P2')
l = lvec()            # lhat along h1 only: no external hats
Delta = -x*(1 - x)*P2
bar = lambda v: v[:4] + [0, 0]
hat = lambda v: [0, 0, 0, 0] + v[4:]

Lsym = sp.Symbol('L')    # L = log(-p^2/mu^2), kept symbolic (no branch ambiguities)
_cache = {}
def mat_integrate(M, m, weight):
    """elementwise loop integral, then Feynman-parameter integral with weight(x)."""
    logD = sp.log(x) + sp.log(1 - x) + Lsym
    def f(N):
        N = sp.expand(N)
        if N == 0:
            return 0
        key = (N, m, weight)
        if key not in _cache:
            r = loop_integrate_series(N, m, Delta, U_ + V_ + Lsym)
            _cache[key] = feynman_int01(r*weight, x)
        return _cache[key]
    return M.applyfunc(f)

def contract(scheme, mid, kvec):
    """sum_{mu,nu} G^mu mid G^nu [g_{mu nu}] and  kslash-type contraction for the gauge part.
    returns (feynman_part, gauge_part) where gauge part = G.k mid G.k (to be multiplied by -(1-xi)/k^2)."""
    if scheme in ('B', 'Vb', 'RR'):
        fe = bar_index_sum(lambda gu, gd: gu*mid*gd)
        ks = slash(bar(kvec))
    else:
        fe = bar_index_sum(lambda gu, gd: gu*mid*gd) + hat_index_sum(lambda gu, gd: gu*mid*gd)
        ks = slash(kvec)
    return fe, ks*mid*ks

def Sigma(scheme):
    # Feynman part: 1/(k^2 q^2), l = k + x p
    k = [l[i] - x*p[i] for i in range(6)]; q = [l[i] + (1 - x)*p[i] for i in range(6)]
    mid = (PR*slash(q)*PR*0 + PR*slash(q)) if scheme == 'B' else slash(q)   # P_R q P_R... see below
    # B: gbar^mu P_R qslash gbar^nu P_R = gbar^mu (P_R qslash P_L) gbar^nu ; we put projectors explicitly
    if scheme == 'B':
        mid = PR*slash(q)*PL
    fe, _ = contract(scheme, mid, k)
    A = mat_integrate(-fe*PR, 2, 1)
    # gauge part: 1/(k^4 q^2) = int 2x /(l^2-Delta)^3, l = k + (1-x) p
    k = [l[i] - (1 - x)*p[i] for i in range(6)]; q = [l[i] + x*p[i] for i in range(6)]
    mid = PR*slash(q)*PL if scheme == 'B' else slash(q)
    _, ga = contract(scheme, mid, k)
    Bm = mat_integrate(+(1 - xi)*ga*PR, 3, 2*x)
    return (A + Bm).applyfunc(sp.expand)

def Lambda(scheme, rho):
    g = g_up(rho)
    k = [l[i] - x*p[i] for i in range(6)]; q = [l[i] + (1 - x)*p[i] for i in range(6)]
    if scheme == 'B':
        mid = PR*slash(q)*g*PR*slash(q)*PL
    elif scheme == 'RR':
        mid = PR*slash(hat(q))*g*slash(hat(q))*PL
    else:
        mid = slash(q)*g*slash(q)
    fe, ga = contract(scheme, mid, k)
    A = mat_integrate(fe*PR, 3, 2*x)                      # 1/(k^2 q^4)
    Bm = mat_integrate(-(1 - xi)*ga*PR, 4, 6*x*(1 - x))   # 1/(k^4 q^4)
    return (A + Bm).applyfunc(sp.expand)

def dSigma(Sig, rho):
    """total derivative d/dp_rho of Sig(p, P2=p^2, L=log(-p^2))"""
    pc = [p0, p1, p2, p3][rho]
    dP2 = 2*pc                                            # dP2/dp_rho = 2 p^rho
    return (ETA[rho]*Sig.diff(pc) + dP2*Sig.diff(P2) + dP2/P2*Sig.diff(Lsym)).applyfunc(sp.expand)

fin = lambda M: M.subs(P2, psq).applyfunc(sp.simplify)
zero = sp.zeros(8)
res = {}
for sch in ('B', 'Vb', 'V'):
    Sig = Sigma(sch)
    res[sch] = {'Sig': Sig}
    for rho in (0, 1):
        Lam = Lambda(sch, rho)
        res[sch][rho] = Lam
        X = fin(Lam - dSigma(Sig, rho))
        if sch == 'B':
            target = (5 + xi)/6*g_up(rho)*PR
            assert (X - target).applyfunc(sp.simplify) == zero, X
            RR = fin(Lambda('RR', rho))
            assert (X + RR).applyfunc(sp.simplify) == zero
            print(f"B : Lam^{rho} - d^{rho} Sig = (5+xi)/6 gammabar^{rho} P_R  [TEST vs 2109.11042];  = -(RR insertion) [identity]")
        else:
            # keep only the P_L ... P_R block (psibar_R ... psi_R); the rest is evanescent
            Xp = (PL*X).applyfunc(sp.simplify)
            assert Xp == zero, Xp
            assert X.applyfunc(sp.simplify) == zero
            print(f"{sch}: Ward identity Lam^{rho} = d^{rho} Sig  [QED identity, zero at integrand level; here it only tests the integration code]")

# pole parts and differences
pslash = slash(p)
def coeff_of(M, basis):
    """M = c * basis  -> c"""
    for i in range(8):
        for j in range(8):
            if basis[i, j] != 0:
                c = sp.simplify(M[i, j]/basis[i, j])
                assert (M - c*basis).applyfunc(sp.simplify) == zero, "not proportional"
                return c
SB = res['B']['Sig'].subs(P2, psq)
cB = coeff_of(SB, pslash*PR)
print("Sig_B = [", sp.collect(sp.expand(cB), eps), "] pbarslash P_R")
for sch in ('Vb', 'V'):
    dS = (PL*(res[sch]['Sig'] - res['B']['Sig'])).subs(P2, psq).applyfunc(sp.simplify)
    print(f"P_L (Sig_{sch} - Sig_B) = [", sp.factor(coeff_of(dS, pslash*PR)), "] pbarslash P_R")
    for rho in (0,):
        dL = (PL*(res[sch][rho] - res['B'][rho])).subs(P2, psq).applyfunc(sp.simplify)
        print(f"P_L (Lam_{sch} - Lam_B)^{rho} = [", sp.factor(coeff_of(dL, g_up(rho)*PR)), "] gammabar^rho P_R")

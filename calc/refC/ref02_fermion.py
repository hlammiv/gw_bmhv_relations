"""Referee check 2: fermion Ward-identity violation in standard BMHV, general xi.
Different method from the author's c03 (which uses off-shell p, Feynman parameters, massless photon):
here ZERO external momentum, photon-mass IR regulator (lam^2 in the photon denominators only; this
does not touch the Ward-identity algebra, which only uses d/dp S = -S gamma S on the fermion line).

  A_Lam^rho(0,0) - e d/dp_rho A_Sig(p)|_{p=0}
     = e^3 int gt^mu [ S gt^rho S - S G^rho S ] gt^nu Dprop_{mu nu}(k),   S = kslash/k^2,
  Dprop = g_{mu nu}/(k^2-lam^2) - (1-xi) k_mu k_nu/(k^2-lam^2)^2,  gt^mu = gammabar^mu P_R  (scheme B).
A counterterm  c * i psibar dbarslash P_R psi  restores the identity iff the bracket integrates to
  + c (16 pi^2/e^2) gammabar^rho P_R  in units i/16pi^2.   2109.11042 eq.(Sfct1L): c = (5+xi)/6 e^2/16pi^2.
"""
import sympy as sp
from ref_engine import *
xi, lam2 = sp.symbols('xi lam2', positive=True)
ksl = sl(lvec)
def X(rho, vertex='B'):
    gt = (lambda m: G[m]*PR) if vertex=='B' else (lambda m: G[m])
    mid = ksl*(gt(rho) - G[rho])*ksl                      # times 1/k^4
    if vertex!='B': return sp.zeros(8)
    fe = sp.zeros(8)
    for m in range(4):
        fe += ETA[m]*gt(m)*mid*gt(m)                       # g_{mu nu} part, 1/(k^4 (k^2-lam2))
    kb = sl(bar(lvec))
    ga = (kb*PR)*mid*(kb*PR)                               # k_mu k_nu part, 1/(k^4 (k^2-lam2)^2)
    tot = sp.zeros(8)
    for i in range(8):
        for j in range(8):
            v = 0
            if fe[i,j] != 0: v += integrate_poly(fe[i,j], 1, lam2, n0=2)
            if ga[i,j] != 0: v += -(1-xi)*integrate_poly(ga[i,j], 2, lam2, n0=2)
            tot[i,j] = sp.simplify(laurent(v, sp.log(lam2), 0)) if v != 0 else 0
    return tot
for rho in (0, 2):
    Xr = X(rho)
    target = (5+xi)/6*G[rho]*PR
    d = (Xr - target).applyfunc(sp.simplify)
    print(f"rho={rho}:  X^rho - (5+xi)/6 gammabar^rho P_R == 0 :", d == sp.zeros(8))
    assert d == sp.zeros(8)
    # show the coefficient explicitly
    i,j = [(a,b) for a in range(8) for b in range(8) if (G[rho]*PR)[a,b]!=0][0]
    print("        coefficient =", sp.factor(sp.simplify(Xr[i,j]/(G[rho]*PR)[i,j])), "  (pole-free, lam-independent)")
print("CONFIRMED: Lam_B^rho - d^rho Sig_B = (5+xi)/6 gammabar^rho P_R, matches eq.(Sfct1L) of 2109.11042 incl. sign.")
print("Scheme V / Vbar: the bracket [S G^rho S - S G^rho S] vanishes identically at integrand level -> the")
print("  'exact Ward identity for all xi' in scheme V is the textbook QED identity with a spectator projector.")

"""Referee check of the 'DR measure lemma' and of 'BMHV = massless - PV(M=inf)'. Independent code."""
import mpmath as mp, sympy as sp
mp.mp.dps=30
# --- (a) the lemma is integration by parts:  (1/Gamma(k)) int t^(k-1) G = -(1/Gamma(k+1)) int t^k G'(t) -> -(G(inf)-G(0))
#     numerics with explicit subtraction (independent of the author's Beta-function route)
def I(G,G0,Ginf,powers,kap):
    """analytic continuation: split at 1, subtract G0 below and sum a_al t^al + Ginf above."""
    lo=mp.quad(lambda t:t**(kap-1)*(G(t)-G0),[0,1e-6,1e-3,1])
    hi=mp.quad(lambda t:t**(kap-1)*(G(t)-Ginf-sum(a*t**al for al,a in powers)),[1,1e3,1e6,mp.inf])
    return (lo+hi+G0/kap-Ginf/kap-sum(a/(kap+al) for al,a in powers))/mp.gamma(kap)
cases=[("exp(-t)",lambda t:mp.e**(-t),1,0,[]),
       ("sqrt(t/(1+t))",lambda t:mp.sqrt(t/(1+t)),0,1,[]),
       ("(2/pi)atan t",lambda t:2/mp.pi*mp.atan(t),0,1,[]),
       ("log(1+t)/(1+t)",lambda t:mp.log(1+t)/(1+t),0,0,[]),
       ("t^2/(1+t)  [=t-1+1/(1+t)]",lambda t:t*t/(1+t),0,-1,[(1,1)]),
       ("sqrt(1+t)-sqrt(t) + 2 + 3 t^0.5",lambda t:mp.sqrt(1+t)-mp.sqrt(t)+2+3*mp.sqrt(t),3,2,[(mp.mpf(1)/2,3)]),
       ("1/log(e+t) (slower than any power)",lambda t:1/mp.log(mp.e+t),1,0,[])]
for name,G,G0,Ginf,pw in cases:
    sgn = "-" if "slower" in name else ""     # tail not power-suppressed: must continue from kappa<0, where it converges
    vals=[I(G,G0,Ginf,pw,mp.mpf(sgn+k)) for k in ("0.02","0.005","0.00125")]
    print(f"{name:38s} |kappa|=.02,.005,.00125: "+", ".join(f"{float(v):+.5f}" for v in vals)+f"   G(0)-G(inf)={G0-Ginf:+d}")
# log growth: G=log(1+t). Mellin transform is pi/(kappa sin(pi kappa)) on -1<kappa<0
for k in ("-0.02","-0.005"):
    k=mp.mpf(k); print(f"log(1+t): kappa={float(k)}: (1/Gamma)M = {float(mp.pi/(k*mp.sin(mp.pi*k))/mp.gamma(k)):+.2f}  (~1/kappa: a genuine pole, lemma inapplicable)")
# --- (b) FULL (gamma5-even) amplitude where the fixed-mu integral is only conditionally convergent: 2D vacuum polarization.
#  symmetric 2D integration at fixed mass m:  Pi_{mu nu}(m) = (1/2pi)[ delta + 2 (q q - q^2 delta) J(m) ],  J = int_0^1 x(1-x)/(m^2+x(1-x)q^2)
#  DR (d = 2+2 kappa), massless: pieces computed below.  (overall sign/charge convention common to both sides)
x,q2,m,kp=sp.symbols('x q2 m kappa',positive=True)
J=lambda mm: sp.integrate(x*(1-x)/(mm**2+x*(1-x)*q2),(x,0,1))
G0_delta = sp.Rational(1,2)/sp.pi*(1-2*q2*sp.limit(J(m),m,0)); G0_qq = (1/sp.pi)*sp.limit(J(m),m,0)       # coefficients of delta and q q
Ginf_delta = sp.limit(sp.Rational(1,2)/sp.pi*(1-2*q2*J(m)),m,sp.oo); Ginf_qq = sp.limit((1/sp.pi)*J(m),m,sp.oo)
d=2+2*kp
# DR: evanescent piece  2 delta (d-2)/d * int d^dl/(2pi)^d l^2/(l^2+Delta)^2 -> -(1/2pi) delta ; rest is 2D-finite
ev=sp.limit(2*(d-2)/d*(d/2)*sp.gamma(1-d/2)/(4*sp.pi)**(d/2),kp,0)
DR_delta = ev + (-2)*sp.Rational(1,4)/sp.pi ; DR_qq = 4*sp.Rational(1,4)/sp.pi/q2
print("2D vac. pol.: DR  = (%s) delta + (%s) q q"%(sp.simplify(DR_delta),sp.simplify(DR_qq)))
print("              G(0)-G(inf) = (%s) delta + (%s) q q   [massless minus PV at M=inf, symmetric integration]"%(sp.simplify(G0_delta-Ginf_delta),sp.simplify(G0_qq-Ginf_qq)))
assert sp.simplify(DR_delta-(G0_delta-Ginf_delta))==0 and sp.simplify(DR_qq-(G0_qq-Ginf_qq))==0
print("              G(inf) = (%s) delta  != 0: non-decoupling of the PV field is what restores transversality"%Ginf_delta)
# --- (c) where it fails: log-divergent fixed-mu integral (4D vacuum polarization scalar integral, cut off at L)
#  G(t) ~ int_0^1 dx x(1-x) log((t+x(1-x)q^2)/L^2): log growth -> (1/Gamma(kappa)) M[G] ~ 1/kappa (the UV pole), not G(0)-G(inf)
Gl=lambda t: mp.quad(lambda xx: xx*(1-xx)*mp.log(t+xx*(1-xx)),[0,1])
for k in ("-0.02","-0.005"):
    k=mp.mpf(k)
    # continuation for -1<kappa<0 with G(0) subtracted below 1; above 1 subtract (1/6) log t
    lo=mp.quad(lambda t:t**(k-1)*(Gl(t)-Gl(0)),[0,1]); hi=mp.quad(lambda t:t**(k-1)*(Gl(t)-mp.log(t)/6),[1,mp.inf])
    val=(lo+hi+Gl(0)/k+mp.mpf(1)/6/k**2)/mp.gamma(k)
    print(f"4D vac-pol-like log case: kappa={float(k)}: {float(val):+.3f}   (1/(6 kappa) = {float(1/(6*k)):+.3f})")
print("r2 done")

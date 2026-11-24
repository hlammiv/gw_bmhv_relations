"""Referee F2, r2: the two-parameter integrals A (self-energy) and L1 (vertex), my own integrator.

Method (different from the author's nested adaptive quad with analytic subtraction): trapezoid rule in
(a, b) = (ln s, ln t).  The integrands are analytic and decay exponentially in a, b, so the rule converges
geometrically; convergence is checked by changing the step.  p^2 = 1, (4 pi)^(-2-n/2) stripped.

 (A) direct A and L1 at n<0 for several w: compare with the author's table, and L1 = A.
 (B) Delta A(n,w) = A(n,w) - A_DR(n): this difference CONVERGES for -2 < n < 2, including n = 0 and n > 0,
     so the finite part needs no extrapolation: Delta A(0,w) = 0 exactly and
        dDeltaA/dn|_0 = F(w) = int ds dt s (s+t)^-3 e^{-st/(s+t)} [ -ln((s+tau)/(s+t)) + e^{-2wt} - 1 ].
     Fit Delta A(n) with a polynomial through 13 points on both sides of n=0.
 (C) order of limits: w -> infinity at fixed n<0 gives A_inf = 2 Gamma(-n/2) B(2, 1+n/2), finite part
     3/2 - gamma_E, not 1 - gamma_E.  Fit the approach.
 (D) sterile partner / BMHV: closed forms for the remainder at every n, and my integrator.
"""
import numpy as np, sys
from scipy.special import gamma as G, beta as Bt
EG=np.euler_gamma
def grid(lo,hi,h):
    a=np.arange(lo,hi+h/2,h); return a
def integ(f,lo=(-260,-260),hi=(70,70),h=0.125,chunk=400):
    a=grid(lo[0],hi[0],h); b=grid(lo[1],hi[1],h); tot=0.0
    tb=np.exp(b)[None,:]
    for i in range(0,len(a),chunk):
        sa=np.exp(a[i:i+chunk])[:,None]
        with np.errstate(over='ignore',under='ignore',invalid='ignore'):
            v=f(sa,tb)*sa*tb
        v=np.where(np.isfinite(v),v,0.0)
        tot+=v.sum()
    return tot*h*h
def tau(t,w): return -np.expm1(-2*w*t)/(2*w)
def fA(n,w):
    return lambda s,t: s/(s+t)**3*(s+tau(t,w))**(-n/2)*np.exp(-s*t/(s+t))*(2+n*np.exp(-2*w*t))
def fL(n,w):
    def f(s,t):
        ta=tau(t,w); ex=np.exp(-2*w*t)
        return t/(s+t)**2*(s+ta)**(-n/2)*np.exp(-s*t/(s+t))*((1/(s+t)+s*s/(s+t)**2)*(2+n*ex)+n*ex/(s+ta)+n*ex*(2*w+(n/2)*ex/(s+ta)))
    return f
ADR=lambda n:(2+n)*G(-n/2)*Bt(2+n/2,1+n/2)
ok=True
print("(A) direct integrals, n<0 (author: n=-0.6: 4.21434206, 4.40538019, 4.64297093; n=-0.3: 7.29396385, 7.37524448, 7.49131217)")
auth={(-0.6,0.3):4.21434206,(-0.6,1.0):4.40538019,(-0.6,5.0):4.64297093,(-0.3,0.3):7.29396385,(-0.3,1.0):7.37524448,(-0.3,5.0):7.49131217}
for (n,w),av in auth.items():
    lo=(-40/abs(n/2),)*2 if abs(n)<0.5 else (-130,-130)
    A=integ(fA(n,w),lo=lo); L=integ(fL(n,w),lo=lo)
    good=abs(A-av)<2e-8 and abs(L/A-1)<1e-9; ok&=good
    print(f"   n={n:+.1f} w={w:3.1f}: A={A:.9f}  L1={L:.9f}  L1/A-1={L/A-1:+.1e}  A-author={A-av:+.1e}  {'OK' if good else 'FAIL'}")
n,w=-0.6,1.0
A1=integ(fA(n,w),lo=(-130,-130),h=0.125); A2=integ(fA(n,w),lo=(-130,-130),h=0.25); A3=integ(fA(n,w),lo=(-130,-130),h=0.5)
print(f"   step test n=-0.6 w=1: h=0.5 {A3:.12f}, 0.25 {A2:.12f}, 0.125 {A1:.12f}")
print("   more Ward-identity points (not in the author's table):")
for n,w in [(-1.2,0.05),(-0.9,40.0),(-0.45,700.0),(-1.5,2.0)]:
    lo=(-45/abs(n/2),)*2
    A=integ(fA(n,w),lo=lo); L=integ(fL(n,w),lo=lo); good=abs(L/A-1)<1e-9; ok&=good
    print(f"   n={n:+.2f} w={w:6.2f}: A={A:.9f}  L1/A-1={L/A-1:+.1e}  {'OK' if good else 'FAIL'}")

print("\n(B) Delta A = A - A_DR (convergent through n=0)")
def fD(n,w):
    def f(s,t):
        ta=tau(t,w); ex=np.exp(-2*w*t)
        # (s+ta)^(-n/2)(2+n ex) - (s+t)^(-n/2)(2+n), written to avoid cancellation at small w t
        r=np.log1p((ta-t)/(s+t))            # ln((s+tau)/(s+t)) <= 0
        return s/(s+t)**3*np.exp(-s*t/(s+t))*(s+t)**(-n/2)*(np.expm1(-n/2*r)*(2+n*ex)+n*np.expm1(-2*w*t))
    return f
def fF(w):
    def f(s,t):
        ta=tau(t,w)
        return s/(s+t)**3*np.exp(-s*t/(s+t))*(-np.log1p((ta-t)/(s+t))+np.expm1(-2*w*t))
    return f
box=dict(lo=(-90,-90),hi=(90,90),h=0.125)
# validate Delta A against the direct integral at n=-0.6
for w in (0.3,5.0):
    d=integ(fD(-0.6,w),**box); print(f"   check n=-0.6 w={w}: A_DR + Delta A = {ADR(-0.6)+d:.9f}  (direct/author {auth[(-0.6,w)]:.9f})"); ok&=abs(ADR(-0.6)+d-auth[(-0.6,w)])<2e-8
ns=np.array([-0.6,-0.5,-0.4,-0.3,-0.2,-0.1,-0.05,0.05,0.1,0.2,0.3,0.4,0.5])
print("   finite part of A_DR + 2/n at n->0 is 1 - gamma_E = %.8f (closed form; (2+n)Gamma(-n/2)B(2+n/2,1+n/2))"%(1-EG))
Fs={}
for w in (0.05,0.3,1.0,5.0,50.0):
    d=np.array([integ(fD(n,w),**box) for n in ns])
    c=np.polyfit(ns,d,7)[::-1]
    F=integ(fF(w),**box); Fs[w]=F
    good=abs(c[0])<2e-6 and abs(c[1]-F)<2e-4; ok&=good
    slopeDR=(ADR(-1e-4)+2/(-1e-4)-(ADR(1e-4)+2/1e-4))/(-2e-4)
    print(f"   w={w:5.2f}: fit Delta A = {c[0]:+.2e} + {c[1]:+.6f} n + {c[2]:+.5f} n^2 ...;  exact dDelta/dn = F(w) = {F:+.7f};  total dA/dn|_0 = {F+slopeDR:+.5f}  {'OK' if good else 'FAIL'}")
print("   => finite part of A is 1 - gamma_E for every w, exactly (Delta A(0)=0 pointwise), O(n) coefficient F(w):")
ws=np.array([1e-3,1e-2,1e-1,1,10,1e2,1e3,1e4,1e5]); Fv=np.array([integ(fF(w),lo=(-90,-90),hi=(90,90),h=0.125) for w in ws])
for w,F in zip(ws,Fv): print(f"      w/p^2={w:8.0e}  F={F:+.6f}   F/ln(w)={F/np.log(w) if w!=1 else float('nan'):+.4f}")
dl=(Fv[-1]-Fv[-2])/np.log(10); print(f"   large-w slope dF/dln w = {dl:+.5f}  (analytic: tower/defect term -> -1/4 per e-fold, i.e. Delta A ~ (1/2)[1-(w/p^2)^(n/2)] )")
dl0=(Fv[1]-Fv[0])/np.log(10); print(f"   small-w: F -> 0 like w ln w: F(1e-3)={Fv[0]:+.2e}, F(1e-2)={Fv[1]:+.2e}")

print("\n(C) order of limits.  A_inf(n) = lim_{w->inf, n<0 fixed} A = 2 Gamma(-n/2) B(2,1+n/2):  A_inf + 2/n -> 3/2 - gamma_E = %.6f, not 1 - gamma_E = %.6f"%(1.5-EG,1-EG))
Ainf=lambda n:2*G(-n/2)*Bt(2,1+n/2)
for n in (-0.8,-0.4):
    row=[]
    for w in (1e2,1e4,1e6,1e8):
        row.append(ADR(n)+integ(fD(n,w),lo=(-110,-110),hi=(90,90),h=0.125))
    row=np.array(row); r=(row[1:]-Ainf(n))/(row[:-1]-Ainf(n))
    good=abs(r[-1]-100**(n/2))<2e-2*100**(n/2); ok&=good
    print(f"   n={n}: A(w=1e2,1e4,1e6,1e8) = {row[0]:.6f} {row[1]:.6f} {row[2]:.6f} {row[3]:.6f};  A_inf = {Ainf(n):.6f};  ratios of (A-A_inf): {r[0]:.4f} {r[1]:.4f} {r[2]:.4f}  (w^(n/2) predicts {100**(n/2):.4f})  {'OK' if good else 'FAIL'}")
for n in (-1e-2,-1e-3): print(f"   A_inf + 2/n at n={n}: {Ainf(n)+2/n:.6f};   A_DR + 2/n: {ADR(n)+2/n:.6f}")
print("   Ward identity in the w->inf limit: L1_inf = 2 Gamma(-n/2)[B(1,2+n/2) - (n/2) B(2,1+n/2)] = A_inf: ",end="")
n=-0.37; l=2*G(-n/2)*(Bt(1,2+n/2)-(n/2)*Bt(2,1+n/2)); print(f"{l:.10f} vs {Ainf(n):.10f}"); ok&=abs(l-Ainf(n))<1e-12

print("\n(D) sterile partner, no defect (BMHV).  Remainder integrands derived independently (see report):")
print("    Feynman:  -n int t (s+t)^(-3-n/2) E = -n Gamma(-n/2) B(1+n/2,2+n/2);   gauge: (n/2) int s t (s+t)^(-4-n/2) E = (n/2) Gamma(-n/2) B(2+n/2,2+n/2)")
for n in (-0.6,-0.4,-0.2,-0.1,-0.05,-1e-3,-1e-6):
    fe=-n*G(-n/2)*Bt(1+n/2,2+n/2); ga=(n/2)*G(-n/2)*Bt(2+n/2,2+n/2)
    s=""
    if n<=-0.2:   # (smaller |n| would need a box beyond double-precision range in ln s; closed forms are exact anyway)
        num=integ(lambda s,t:-n*t*(s+t)**(-3-n/2)*np.exp(-s*t/(s+t)),lo=(-200,-200),h=0.25)
        num2=integ(lambda s,t:(n/2)*s*t*(s+t)**(-4-n/2)*np.exp(-s*t/(s+t)),lo=(-200,-200),h=0.25)
        s=f"  my integrator: {num:.6f}, {num2:.6f}"; ok&=abs(num-fe)<1e-7 and abs(num2-ga)<1e-7
    print(f"   n={n:+.0e}: Feynman {fe:.8f}  gauge {ga:+.8f}  -> (5+xi)/6 at xi=1: {fe:.6f}; xi=0: {fe+ga:.6f} (5/6={5/6:.6f}){s}")
print("   (author: 1.16645, 1.07688, 1.03697 and 0.18746, 0.17639, 0.17136 at n=-0.2,-0.1,-0.05)")
print("\nALL OK" if ok else "\nFAILURE"); sys.exit(0 if ok else 1)

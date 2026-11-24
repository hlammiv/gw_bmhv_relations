"""Referee F2, r3: what the closed fermion loop looks like when the photon carries transverse momentum.

(1) One-oscillator trace (exact Laguerre matrix elements, level cut K):
      Tr[ E(k) q1^N E(k')^dag q2^N ] = (1-q)^-1 exp{ -(1/4w)[ (k^2+k'^2)(1+q)/(1-q) - 2 k k' (q1+q2)/(1-q) ] },  q=q1 q2, q_i=e^{-2 w t_i}.
    Hence on forms (x) oscillators in n dimensions (fermion factor (1+q)^n without, (1-q)^n with (-1)^F):
      Tr      = coth^n(wT) exp(-Q),     Str = exp(-Q),    Q = (1/4w)[(k^2+k'^2) coth wT - 2 k.k' cosh(w(t1-t2))/sinh(wT)],  T=t1+t2.
    The supertrace (gamma5-odd weight) is n-INDEPENDENT but not 1 at khat != 0: a gaussian form factor, not regulated by n.
    Three insertions (triangle) checked too: Str_3 has no n either.
(2) UV exponent.  At khat=khat'=0 the gamma5-even weight is coth^n ~ (wT)^-n  (pole 1/n: the author's Pi).
    Folded with two bulk photon legs to the defect, int d^n k d^n k' e^{-s1 k^2 - s2 k'^2} Tr = coth^n (4 pi)^-n det(M)^(-n/2),
    which behaves like T^(-n/2) at small T: the physical exchange between zero modes has the (4+n)-dimensional pole 2/n,
    and is a different function from Pi(khat=0).
(3) Tree exchange between zero modes: (2w)^(n/2)-normalised int ds e^{-s k^2}(1+2 w s)^(-n/2) = k^-2 [1 - (n/2) e^z E1(z) + O(n^2)].
"""
import numpy as np, sys
from math import sqrt, exp
from scipy.special import eval_genlaguerre, exp1
from scipy.integrate import quad
def Emat(kappa,K):
    M=np.zeros((K+1,K+1),complex)
    for m in range(K+1):
        for n in range(K+1):
            lo,hi=min(m,n),max(m,n); d=hi-lo; r=1.0
            for j in range(lo+1,hi+1): r/=sqrt(j)
            M[m,n]=r*(1j*kappa)**d*exp(-kappa**2/2)*eval_genlaguerre(lo,d,kappa**2)
    return M
ok=True; w=0.7; K=140; N=np.arange(K+1)
def Q2(k,kp,t1,t2):
    T=t1+t2; return ((k*k+kp*kp)/np.tanh(w*T)-2*k*kp*np.cosh(w*(t1-t2))/np.sinh(w*T))/(4*w)
print("(1) two-insertion trace, one oscillator (this is n=1; n dims factorise over Cartesian directions)")
for k,kp,t1,t2 in [(0.8,0.8,0.5,0.9),(1.1,-0.4,0.7,0.3),(0.6,1.3,1.2,0.4)]:
    q1,q2=np.exp(-2*w*t1),np.exp(-2*w*t2)
    num=np.trace(Emat(k/sqrt(2*w),K)@np.diag(q1**N)@Emat(kp/sqrt(2*w),K).conj().T@np.diag(q2**N))
    cl=np.exp(-Q2(k,kp,t1,t2))/(1-q1*q2)
    good=abs(num-cl)<1e-10; ok&=good
    print(f"   k={k}, k'={kp}, t=({t1},{t2}): brute {num.real:.12f}  closed {cl:.12f};  n=1 trace/coth = str = exp(-Q) = {np.exp(-Q2(k,kp,t1,t2)):.6f}  {'OK' if good else 'FAIL'}")
print("   three insertions: Str_3 = (1-q) Tr_B[E(k1) q1^N E(k2) q2^N E(k3) q3^N] per direction; n-independence = multiplicativity over directions.")
k1,k2,k3=np.array([0.5,0.3]),np.array([-0.9,0.4]),np.array([0.2,-0.6]); t=(0.4,0.7,0.25); qq=[np.exp(-2*w*x) for x in t]
def tr3(a,b,c): return (1-qq[0]*qq[1]*qq[2])*np.trace(Emat(a/sqrt(2*w),K)@np.diag(qq[0]**N)@Emat(b/sqrt(2*w),K)@np.diag(qq[1]**N)@Emat(c/sqrt(2*w),K)@np.diag(qq[2]**N))
s2=tr3(k1[0],k2[0],k3[0])*tr3(k1[1],k2[1],k3[1])
th=1.1; R=np.array([[np.cos(th),-np.sin(th)],[np.sin(th),np.cos(th)]]); r1,r2,r3_=R@k1,R@k2,R@k3
s2r=tr3(r1[0],r2[0],r3_[0])*tr3(r1[1],r2[1],r3_[1])
good=abs(s2-s2r)<1e-10; ok&=good
print(f"   n=2 Str_3 = {s2.real:.10f}{s2.imag:+.1e}i; after rotating all khat_i: {s2r.real:.10f}  (O(n) invariant, no explicit n; khat need not be conserved)  {'OK' if good else 'FAIL'}")
print("\n(2) UV exponents of the gamma5-even two-point weight (n=-0.5, x=t1/T=0.3, s1=0.8, s2=1.7)")
n=-0.5; x=0.3; s1,s2_=0.8,1.7
def Wfold(T):
    c=1/np.tanh(w*T); d=np.cosh(w*T*(2*x-1))/np.sinh(w*T)
    det=(s1+c/(4*w))*(s2_+c/(4*w))-d*d/(16*w*w)
    return (1/np.tanh(w*T))**n*det**(-n/2)
for T in (1e-3,1e-5):
    e0=np.log((1/np.tanh(w*T))**n/(1/np.tanh(w*T/10))**n)/np.log(10); e1=np.log(Wfold(T)/Wfold(T/10))/np.log(10)
    print(f"   T={T:.0e}: d ln(weight)/d ln T:  khat=0 (4D photon): {e0:+.4f} (= -n = {-n});   folded with bulk photon legs: {e1:+.4f} (= -n/2 = {-n/2})")
    ok&=abs(e0+n)<1e-3 and abs(e1+n/2)<1e-2
print("   with the external zero-mode form factors e^{-k^2/4w} e^{-k'^2/4w} included (s_i -> s_i + 1/4w): small-T weight / [T^(-n/2) (S+1/2w)^(-n/2)], S=s1+s2:")
def Wext(T,s1,s2,x):
    c=1/np.tanh(w*T); d=np.cosh(w*T*(2*x-1))/np.sinh(w*T)
    det=(s1+1/(4*w)+c/(4*w))*(s2+1/(4*w)+c/(4*w))-d*d/(16*w*w)
    return (1/np.tanh(w*T))**n*det**(-n/2)
ref=None
for s1,s2,x in [(0.8,1.7,0.3),(2.4,0.1,0.3),(0.05,0.02,0.7),(30.,5.,0.5)]:
    T=1e-7; r=Wext(T,s1,s2,x)/(T**(-n/2)*(s1+s2+1/(2*w))**(-n/2)); ref=ref or r
    print(f"      s1={s1}, s2={s2}, x={x}: {r:.8f}"); ok&=abs(r/ref-1)<1e-5
print("      constant: the leading (logarithmic) UV pole of the loop has exactly the S-dependence (1+2wS)^(-n/2) of a bulk-local F^2 counterterm")
print("      inserted in the tree exchange.  Not covered: the O(T) corrections, which meet the quadratic divergence of the g^{mu nu} terms.")
print("\n(3) tree-level exchange between zero modes")
for z in (0.05,1.0,20.0):
    k2=1.0; ww=k2/(2*z)
    for n in (-0.02,0.02):
        v=quad(lambda s:np.exp(-s*k2)*(1+2*ww*s)**(-n/2),0,np.inf,epsabs=1e-13)[0]
        print(f"   z=k^2/2w={z:5.2f} n={n:+.2f}: (k^2 D_eff - 1)/n = {(v-1)/n:+.5f}   -(1/2) e^z E1(z) = {-0.5*np.exp(z)*exp1(z):+.5f}")
        ok&=abs((v-1)/n+0.5*np.exp(z)*exp1(z))<0.03
print("   small z: -(1/2)e^z E1 ~ (1/2)(ln z + gamma): a logarithm, as (k^2/mu^2)^(n/2) gives in DR;  large z: -w/k^2 (power correction).")
print("   integer n=1: k^2 D_eff = sqrt(pi z) e^z erfc(sqrt z) -> ", [round(float(quad(lambda s:np.exp(-s)*(1+s/z)**(-0.5),0,np.inf)[0]),4) for z in (0.01,1,100)], " for z=0.01,1,100: NOT 4D (~|k|/sqrt(w)) below the scale w.")
print("\nALL OK" if ok else "\nFAILURE"); sys.exit(0 if ok else 1)

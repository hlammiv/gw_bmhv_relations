"""Referee F2, r1: form factors and zero-mode self-energy integrand at integer n = 1, 2 by brute force,
in the GAMMA-MATRIX language (no forms, no psi/psi^dag algebra, no expm of a truncated x):
   n=1: Kaplan's 5D operator   D = i qslash + g5 d_s + w s                         (internal space V = C)
   n=2: 6D vortex              D = i qslash + g5 sigma^a d_a + w (x1 - i g5 sigma3 x2)   (V = C^2)
i.e. D = i qslash + P_+ (x) T_+ + P_- (x) T_+^dag  with  T_+ = Gamma^a d_a + A + iB.
Minimal coupling d_M -> d_M - i e A_M gives vertices  gamma^mu E(khat)  and  g5 Gamma^a E(khat),  E = exp(i khat.x).
Oscillator matrix elements of E are the exact Laguerre formula, so the only truncation is the level cut.
Checks:
 (1) sum over level N of |<N|E|0>|^2 = Poisson(N; khat^2/2w)
 (2) Feynman-gauge integrand  sum_M <0|Gamma_M E^dag D(q)^-1 Gamma_M E|0> P_R = -(-i qslash)[2 S0 + n S1] P_R,
     S0 = sum_N P_N/(q^2+2wN), S1 = sum_N P_N/(q^2+2w(N+1));  4D and transverse polarisations SEPARATELY
     (transverse part alone must be -(-i qslash) n S1: the 'factor n').
 (3) n=2: rotating khat leaves the result unchanged.
"""
import numpy as np, sys
from math import factorial, sqrt, exp
from scipy.special import eval_genlaguerre
from scipy.linalg import lu_factor, lu_solve

s0=np.eye(2,dtype=complex); sx=np.array([[0,1],[1,0]],complex); sy=np.array([[0,-1j],[1j,0]]); sz=np.diag([1.,-1.]).astype(complex)
# Weyl-basis euclidean gammas (my own choice): gamma^i = [[0,-i s_i],[i s_i,0]], gamma^4=[[0,1],[1,0]]
def blk(a,b): return np.block([[np.zeros((2,2)),a],[b,np.zeros((2,2))]])
gam=[blk(-1j*s,1j*s) for s in (sx,sy,sz)]+[blk(s0,s0)]
g5=gam[0]@gam[1]@gam[2]@gam[3]
assert np.allclose(g5@g5,np.eye(4))
PR=(np.eye(4)+g5)/2; PL=(np.eye(4)-g5)/2
sl=lambda v: sum(v[m]*gam[m] for m in range(4))

def Emat(kappa,K):
    """<m|exp(i kappa (a+a^dag))|n>, m,n<=K, exact."""
    M=np.zeros((K+1,K+1),complex)
    for m in range(K+1):
        for n in range(K+1):
            lo,hi=min(m,n),max(m,n); d=hi-lo
            # sqrt(lo!/hi!) computed stably
            r=1.0
            for j in range(lo+1,hi+1): r/=sqrt(j)
            M[m,n]=r*(1j*kappa)**d*exp(-kappa**2/2)*eval_genlaguerre(lo,d,kappa**2)
    return M
def ladder(K):
    a=np.diag(np.sqrt(np.arange(1,K+1)),1).astype(complex); return a

def run(n,K,w,khat,q):
    a1=ladder(K); I=np.eye(K+1)
    if n==1:
        x=[(a1+a1.T)/sqrt(2*w)]; d=[sqrt(w/2)*(a1-a1.T)]
        Tp=d[0]+w*x[0]                 # V=C
        Gam=[np.eye(1)]; dV=1; chi=np.array([1.0])
        E=Emat(khat[0]/sqrt(2*w),K); osc=[I]; 
        lev=np.arange(K+1)
        vac_o=np.zeros(K+1); vac_o[0]=1
    else:
        x=[np.kron((a1+a1.T)/sqrt(2*w),I),np.kron(I,(a1+a1.T)/sqrt(2*w))]
        d=[np.kron(sqrt(w/2)*(a1-a1.T),I),np.kron(I,sqrt(w/2)*(a1-a1.T))]
        Gam=[sx,sy]; dV=2
        Tp=sum(np.kron(Gam[a],d[a]) for a in range(2))+w*(np.kron(s0,x[0])-1j*np.kron(sz,x[1]))
        chi=np.array([1,1])/sqrt(2)
        E=np.kron(Emat(khat[0]/sqrt(2*w),K),Emat(khat[1]/sqrt(2*w),K))
        lev=np.add.outer(np.arange(K+1),np.arange(K+1)).ravel()
        vac_o=np.zeros((K+1)**2); vac_o[0]=1
    dO=len(vac_o)
    zero=np.kron(chi,vac_o) if n==2 else vac_o.astype(complex)
    # zero mode check: T_+ zero = 0, and T_+^dag has no partner on low levels
    assert np.linalg.norm(Tp@zero)<1e-12
    lam=khat@khat/(2*w)
    amp=E@vac_o
    wN=np.array([np.sum(np.abs(amp[lev==N])**2) for N in range(10)])
    P=np.array([exp(-lam)*lam**N/factorial(N) for N in range(K)])
    d1=np.max(np.abs(wN-P[:10]))
    # full operator on spinor(4) x V x osc
    EV=np.kron(np.eye(dV),E) if n==2 else E
    dT=dV*dO
    D=1j*np.kron(sl(q),np.eye(dT))+np.kron(PR,Tp)+np.kron(PL,Tp.conj().T)
    lu=lu_factor(D)
    # transverse gammas  g5 (x) Gamma^a
    def GamT(a): return np.kron(Gam[a],np.eye(dO)) if n==2 else np.eye(dO)
    Ez=EV@zero
    res4=np.zeros((4,4),complex); resT=np.zeros((4,4),complex)
    for m in range(4):
        R=np.kron(gam[m],Ez.reshape(-1,1)); L=np.kron(gam[m].conj().T,Ez.reshape(-1,1))
        res4+=L.conj().T@lu_solve(lu,R)
    for a in range(n):
        v=GamT(a)@Ez
        R=np.kron(g5,v.reshape(-1,1)); L=np.kron(g5.conj().T,v.reshape(-1,1))
        resT+=L.conj().T@lu_solve(lu,R)
    q2=q@q
    S0=sum(P[N]/(q2+2*w*N) for N in range(K)); S1=sum(P[N]/(q2+2*w*(N+1)) for N in range(K))
    c4=-(-1j*sl(q))*2*S0; cT=-(-1j*sl(q))*n*S1
    d4=np.max(np.abs(PL@(res4-c4)@PR)); dT_=np.max(np.abs(PL@(resT-cT)@PR))
    # ratio transverse/(S1 * (i qslash)) to exhibit the factor n
    fac=np.trace((resT@PR)@(sl(q)))/np.trace((1j*sl(q)*S1)@PR@sl(q))
    mass=np.max(np.abs(PR@(res4+resT)@PR))
    return d1,d4,dT_,fac,mass,PL@(res4+resT)@PR,PR@(res4+resT)@PR

ok=True; w=0.8
q=np.array([0.31,-0.17,0.44,0.29])
d1,d4,dT_,fac,mass,_,m1=run(1,90,w,np.array([0.9]),q); m1m=run(1,90,w,np.array([-0.9]),q)[6]
print(f"n=1 (5D wall, K=90): Poisson dev {d1:.1e}; 4D-polarisation integrand dev {d4:.1e}; transverse dev {dT_:.1e}; transverse/(i qslash S1) = {fac.real:.10f} (claim n=1)")
ok&= d1<1e-12 and d4<1e-10 and dT_<1e-10 and abs(fac-1)<1e-9
kh=np.array([0.7,-0.6]); th=0.83; rot=np.array([[np.cos(th),-np.sin(th)],[np.sin(th),np.cos(th)]])
for K in (16,22):
    d1,d4,dT_,fac,mass,r1,m2=run(2,K,w,kh,q)
    print(f"n=2 (6D vortex, K={K}): Poisson dev {d1:.1e}; 4D-pol dev {d4:.1e}; transverse dev {dT_:.1e}; transverse/(i qslash S1) = {fac.real:.10f} (claim n=2)")
ok&= d1<1e-12 and d4<1e-9 and dT_<1e-9 and abs(fac-2)<1e-8
_,_,_,_,_,r2,_=run(2,22,w,rot@kh,q); m2m=run(2,22,w,-kh,q)[6]
dr=np.max(np.abs(r1-r2)); print(f"n=2: rotating khat by {th} rad changes the integrand by {dr:.1e}"); ok&=dr<1e-9
print(f"R-spinor output (NOT a zero-mode matrix element: in the gamma-matrix language it is the overlap with the first massive level, profile phi_0 on the other chirality): odd in khat: n=1 |M(k)+M(-k)| = {np.max(np.abs(m1+m1m)):.1e}, n=2 {np.max(np.abs(m2+m2m)):.1e}; size {np.max(np.abs(m1)):.2f}")
ok&= np.max(np.abs(m1+m1m))<1e-10 and np.max(np.abs(m2+m2m))<1e-9
print("ALL OK" if ok else "FAILURE"); sys.exit(0 if ok else 1)

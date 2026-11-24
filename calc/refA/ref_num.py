"""Referee numerics, independent of calc/trackA and of ref_dr.py's loop engine.
(1) literal-B shift: g(m;q) = 2D integral at fixed |khat|=m and q != 0, to test g(0+)=0, g(inf), q-independence.
(2) chiral bubble at fixed m with symmetric (polar) integration: trace and a.
(3) lemma on a non-smooth g; (4) exceptional momentum; (5) matrix-model counterexample to the general no-go."""
import sympy as sp, numpy as np, mpmath as mp
from scipy import integrate
k1,k2,m,q1,q2=sp.symbols('k1 k2 m q1 q2',real=True)
sx=sp.Matrix([[0,1],[1,0]]); sy=sp.Matrix([[0,-sp.I],[sp.I,0]]); sz=sp.diag(1,-1); I2=sp.eye(2); kr=sp.kronecker_product
g=[kr(sx,I2),kr(sy,I2),kr(sz,sx)]; g5=-sp.I*g[0]*g[1]; one=sp.eye(4); Pp=(one+g5)/2; Pm=(one-g5)/2
tr=lambda M: sp.expand(M.trace()/2)
K=k1*g[0]+k2*g[1]+m*g[2]; KQ=(k1+q1)*g[0]+(k2+q2)*g[1]+m*g[2]
d0=k1**2+k2**2+m**2; dq=(k1+q1)**2+(k2+q2)**2+m**2
S0=-sp.I*K/d0; SQ=-sp.I*KQ/dq; D0=sp.I*K; DQ=sp.I*KQ      # full propagators (with denominators)
odd=lambda M:(M-g5*M*g5)/2
qq=(0.7,-0.4); Q=np.hypot(*qq)
def two_center(f,mm):
    """int d^2k/(2pi)^2 f, plane split by the perpendicular bisector of 0 and -q; polar about each centre."""
    tot=0
    for c,dirn in (((0.,0.),(-qq[0]/Q,-qq[1]/Q)),((-qq[0],-qq[1]),(qq[0]/Q,qq[1]/Q))):
        phi0=np.arctan2(dirn[1],dirn[0])
        def ang(th):
            rmax=Q/(2*np.cos(th)) if np.cos(th)>1e-12 else np.inf
            h=lambda r: r*f(c[0]+r*np.cos(th+phi0),c[1]+r*np.sin(th+phi0))
            pts=[mm,10*mm] if 10*mm<min(rmax,1e9) else None
            if np.isinf(rmax):
                return integrate.quad(h,0,50*max(mm,Q),points=[p for p in (mm,10*mm) if p<50*max(mm,Q)],epsabs=1e-10,epsrel=1e-8,limit=400)[0]+integrate.quad(h,50*max(mm,Q),np.inf,epsabs=1e-10,epsrel=1e-8,limit=400)[0]
            return integrate.quad(h,0,rmax,points=[p for p in (mm,10*mm) if p<rmax],epsabs=1e-10,epsrel=1e-8,limit=400)[0]
        tot+=integrate.quad(ang,-np.pi,np.pi,points=[-np.pi/2,0,np.pi/2],epsabs=1e-8,epsrel=1e-7,limit=200)[0]
    return tot/(2*np.pi)**2
print("(1) literal-B: g(m;q) = [(2T-U)_proj - (2T-U)_unproj](sym), q =",qq,";  (Pi'-Pi)/e^2 = -(g(0+)-g(inf))")
def lit(a,b,mu,nu,proj):
    V=lambda i: g[i]*(a*Pp+b*Pm); p=odd if proj else (lambda M:M)
    T=tr(D0*p(S0*V(mu)*SQ*V(nu)*S0)); U=tr(D0*p(S0*V(mu)*SQ)*DQ*p(SQ*V(nu)*S0))
    return 2*T-U
fl={q1:-q1,q2:-q2}
import sys
CASES=(("vector",(1,1)),("chiral",(1,0)),("axial",(1,-1))) if "--all" in sys.argv else (() if "--skip1" in sys.argv else (("vector",(1,1)),))
for name,(a,b) in CASES:
    for (mu,nu) in ((0,0),(1,1),(0,1)):
        d=lit(a,b,mu,nu,True)-lit(a,b,mu,nu,False)
        d=(d+ (lit(a,b,nu,mu,True)-lit(a,b,nu,mu,False)).subs(fl,simultaneous=True).subs({k1:-k1,k2:-k2},simultaneous=True))/2
        d=sp.simplify(d.subs({q1:qq[0],q2:qq[1]}))
        fr=sp.lambdify((k1,k2,m),sp.re(d),'numpy'); fi=sp.lambdify((k1,k2,m),sp.im(d),'numpy')
        row=[]
        for mm in (0.003,0.03,1.0,30.0,1000.0):
            row.append(two_center(lambda a_,b_: fr(a_,b_,mm)+0*a_,mm))
        im=two_center(lambda a_,b_: fi(a_,b_,1.0)+0*a_,1.0)
        print(f"   {name} [{mu+1}{nu+1}]  g(m) at m=0.003,0.03,1,30,1000: "+" ".join(f"{v:+.6f}" for v in row)+f"   Im g(1)={im:+.1e}")
print("   reference: 1/(6 pi) =",1/(6*np.pi))
print("(2) chiral bubble trace: tr over mu of integrand gbar^mu P+ S(k+q) gbar^mu P+ S(k):",
      sp.simplify(sum(tr(g[i]*Pp*SQ*g[i]*Pp*S0) for i in range(2))), " (=> a=0 exactly, any m)")
print("    vector bubble integrand trace (should be prop. to m^2):",sp.factor(sp.simplify(sum(tr(g[i]*SQ*g[i]*S0) for i in range(2)))))
print("(3) lemma, non-smooth g(t)=(2+sqrt t)/(1+sqrt t): g(0)-g(inf)=1")
mp.mp.dps=30
gg=lambda t:(2+mp.sqrt(t))/(1+mp.sqrt(t)); h=lambda t: gg(t)-t/(t+1)
for nn in (mp.mpf('1e-2'),mp.mpf('1e-3'),mp.mpf('1e-4')):
    s=nn/2
    I=h(0)/s+mp.quad(lambda t:t**(s-1)*(h(t)-h(0)),[0,mp.mpf('1e-6'),1e-3,1])+mp.quad(lambda t:t**(s-1)*h(t),[1,100,mp.inf])
    val=mp.pi**s/mp.gamma(s)/(2*mp.pi)**nn*(I+mp.gamma(1+s)*mp.gamma(-s))
    print(f"    n={float(nn):.0e}: {float(val):.6f}")
print("    log-growing g(t)=log(1+t) (UV-divergent subintegral): closed form -Gamma(-n/2)*pref-> pole:",
      [float(mp.pi**(n_/2)/(2*mp.pi)**n_*(-mp.gamma(-n_/2))) for n_ in (mp.mpf('1e-2'),mp.mpf('1e-3'))])
print("(4) exceptional momentum q=0: g(m)=int d^2k/(2pi)^2 m^2/(k^2+m^2)^2 = 1/(4pi) for ALL m -> g(0+)=g(inf), DR value 0, vs -1/(4pi) at q!=0")
for mm in (1e-3,1.,1e3):
    print("    m=",mm, integrate.quad(lambda r: r*mm**2/(r*r+mm**2)**2,0,np.inf)[0]/(2*np.pi), 1/(4*np.pi))
print("(5) matrix model: covariant propagators obeying GW with FIELD-INDEPENDENT R (ultralocal R = 2 c i m ghat, or R = 0)")
N=12; r=np.random.default_rng(11); sxn=np.array([[0,1],[1,0]],complex); szn=np.diag([1.,-1]).astype(complex)
C=r.normal(size=(N,N))+1j*r.normal(size=(N,N)); Z=np.zeros((N,N))
Dq=np.kron(np.block([[Z,C],[-C.conj().T,Z]]),np.eye(2)); G5=np.kron(np.kron(szn,np.eye(N)),np.eye(2)); Gh=np.kron(np.kron(szn,np.eye(N)),sxn)
mm=0.37; DA=Dq+1j*mm*Gh; SA=np.linalg.inv(DA)
Uq=np.linalg.qr(r.normal(size=(N,N))+1j*r.normal(size=(N,N)))[0]; U=np.kron(np.kron(np.eye(2),Uq),np.eye(2))
for c in (0.0,0.8):
    R=2*c*1j*mm*Gh
    def Dprime(S): return np.linalg.inv((S-G5@S@G5)/2+R/2)
    Dp=Dprime(SA); Dpg=Dprime(U@SA@U.conj().T)
    print(f"    c={c}: GW residual {np.abs(G5@Dp+Dp@G5-Dp@G5@R@Dp).max():.1e}; covariance residual |D'[A^U]-U D'[A] U^dag| {np.abs(Dpg-U@Dp@U.conj().T).max():.1e}; [R,U]={np.abs(R@U-U@R).max():.1e}")

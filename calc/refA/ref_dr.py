"""Referee recomputation (independent of calc/trackA).  Exact symbolic DR, d = 2 - 2 eps.
Own Clifford rep (2 bar + 2 hat dims, khat = (a,b) generic), own Schwinger-parameter master formula,
x-integral done as exact Beta functions at symbolic eps, then expanded."""
import sympy as sp, itertools
eps = sp.Symbol('eps'); e = sp.Symbol('e', positive=True)
k1,k2,ha,hb,q1,q2,x,l1,l2 = sp.symbols('k1 k2 ha hb q1 q2 x l1 l2', real=True)
H = sp.Symbol('H')   # khat^2
sx=sp.Matrix([[0,1],[1,0]]); sy=sp.Matrix([[0,-sp.I],[sp.I,0]]); sz=sp.diag(1,-1); I2=sp.eye(2)
kr=sp.kronecker_product
# Jordan-Wigner, different from author's rep
g=[kr(sx,I2), kr(sy,I2), kr(sz,sx), kr(sz,sy)]
g5=(-sp.I*g[0]*g[1]); one=sp.eye(4)
for i in range(4):
    for j in range(4):
        assert (g[i]*g[j]+g[j]*g[i]) == 2*(1 if i==j else 0)*one
assert g5*g[0]+g[0]*g5==sp.zeros(4) and g5*g[2]-g[2]*g5==sp.zeros(4) and g5*g5==one
Pp=(one+g5)/2; Pm=(one-g5)/2
tr=lambda M: sp.expand(M.trace()/2)
def sl(a,b,full=True): return a*g[0]+b*g[1]+((ha*g[2]+hb*g[3]) if full else 0*one)
Ks=sl(k1,k2); KQs=sl(k1+q1,k2+q2)
S=lambda M: -sp.I*M       # S0 numerator
D=lambda M: sp.I*M        # D0
odd=lambda M: ((M-g5*M*g5)/2).applyfunc(sp.expand)
ident=lambda M: M
Q2=q1**2+q2**2
def hat_reduce(N):
    """numerator must depend on (ha,hb) only via ha^2+hb^2 after angular average; replace by H."""
    N=sp.expand(N); out=0
    for (ea,eb),c in sp.Poly(N,ha,hb).terms():
        if ea%2 or eb%2: continue
        n=(ea+eb)//2
        # 2-dim-rep average is NOT the d-dim one; demand exact rotational form instead
        out+=c*ha**ea*hb**eb
    out=sp.expand(out)
    # check it is a polynomial in (ha^2+hb^2): substitute ha^2 -> H - hb^2 and require hb to drop
    red=sp.expand(out.subs(ha,sp.sqrt(H-hb**2)))
    assert not red.has(hb), "numerator not a function of khat^2 only"
    return red
def master(e1,e2,c,N):
    """int d^dl/(2pi)^d l1^e1 l2^e2 (lhat^2)^c/(l^2+Delta)^N = coef * Delta^pw   (n = -2 eps)"""
    A=sp.Rational(e1+e2,2); n=-2*eps; d=2+n
    coef=(2*sp.pi)**(-d)*sp.gamma(sp.Rational(e1+1,2))*sp.gamma(sp.Rational(e2+1,2))*sp.pi**(n/2)*sp.rf(n/2,c)*sp.gamma(N-A-c-d/2)/sp.gamma(N)
    return coef, A+c+d/2-N
from functools import lru_cache
LQ=sp.Symbol('LQ')   # log(q^2); must cancel in finite answers
@lru_cache(maxsize=None)
def scal(e1,e2,c,Ntot,a,b,j):
    """Laurent series (to eps^0) of everything except Q2^(integer part); Q2^(-eps) -> exp(-eps LQ)."""
    coef,pw=master(e1,e2,c,Ntot)
    beta=sp.gamma(b+j+pw)*sp.gamma(a+pw)/sp.gamma(a+b+j+2*pw)
    f=coef*beta*sp.gamma(Ntot)/(sp.gamma(a)*sp.gamma(b))*sp.exp(-eps*LQ)
    return sp.expand(sp.series(f,eps,0,1).removeO()), sp.simplify(pw+eps)
def loop(N,a,b,order=0):
    N=hat_reduce(N); Ntot=a+b
    Nl=sp.expand(N.subs({k1:l1-x*q1,k2:l2-x*q2},simultaneous=True))
    res=0
    for (e1,e2,c),cf in sp.Poly(Nl,l1,l2,H).terms():
        if e1%2 or e2%2: continue
        for (j,),cj in sp.Poly(cf,x).terms():
            ser,ip=scal(e1,e2,c,Ntot,a,b,j)
            res+=cj*ser*Q2**ip
    return sp.expand(res)
def lau(expr):
    ser=sp.expand(expr)
    fin=sp.simplify(ser.coeff(eps,0))
    assert sp.simplify(sp.diff(fin,LQ))==0, "log(q^2) survives"
    return sp.simplify(ser.coeff(eps,-1)), fin
dl=lambda m,n: 1 if m==n else 0
ep=lambda m,n: {(0,1):1,(1,0):-1}.get((m,n),0)
qv=[q1,q2]; qt=[q2,-q1]
def JR(a,s,m,n): return e**2/(4*sp.pi)*(a*dl(m,n)-(qv[m]+s*sp.I*qt[m])*(qv[n]+s*sp.I*qt[n])/Q2)
def show(name,val): print(f"{name:55s} {sp.simplify(val)}")

print("== master-formula numeric validation at integer nhat (d=3): int d^3l l1^2 lh^2/(l^2+1)^5")
import mpmath as mp
coef,pw=master(2,0,1,5); val=sp.N(coef.subs(eps,-sp.Rational(1,2)))
# brute force: l1, l2, lh (1 hat dim)
bf=mp.quad(lambda a,b,c: a*a*c*c/(a*a+b*b+c*c+1)**5,[-mp.inf,0,mp.inf],[-mp.inf,0,mp.inf],[-mp.inf,0,mp.inf])/(2*mp.pi)**3
print("   formula",val," brute force",bf)

print("== (i) vector bubble  Pi^{mn}(q) = -e^2 int tr[g^m S0(k+q) g^n S0(k)]")
PiV={}
for m in range(2):
    for n in range(2):
        p,f=lau(-e**2*loop(tr(g[m]*S(KQs)*g[n]*S(Ks)),1,1)); PiV[m,n]=f
        show(f"Pi_V[{m+1}{n+1}] pole={p}; finite - (e^2/pi)(d-qq/q^2):", f-e**2/sp.pi*(dl(m,n)-qv[m]*qv[n]/Q2))
print("== anomaly: int khat^2/(k^2 (k+q)^2)")
p,f=lau(loop(ha**2+hb**2,1,1)); print("   pole",p," finite",f)
print("== <Delta5>(q) coefficient of A_n(q):  -tr[2 g5 khat S(k+q) (ie g^n) S(k)] sign chain done explicitly")
# <psibar M psi> = -Tr[M S_A], S_A^(1) = -S0 V S0, V=ie g^n A_n ; M = 2 g5 hat-dslash -> 2 g5 i khat-slash
Kh=ha*g[2]+hb*g[3]
for n in range(2):
    # <Delta5>(x) -> momentum q flowing in: +tr[M(k) ... ] : Tr[M S0 V S0] = int tr[M S0(k+q) V(q) S0(k)], M acts with momentum k+q (hat part same)
    p,f=lau(loop(tr(2*g5*sp.I*Kh*S(KQs)*(sp.I*e*g[n])*S(Ks)),1,1))
    expect=-(e/sp.pi)*sum(ep(m,n)*sp.I*qv[m] for m in range(2))
    show(f"Delta5[{n+1}] pole={p}; finite - [-(e/pi) eps^(mn) i q_m]:", f-expect)
    via=sum(sp.I*qv[m]*(-sp.I)*ep(m,r)*(-sp.I/e)*PiV[r,n] for m in range(2) for r in range(2))
    show(f"   i q_m <j5^m> via Pi_V minus same:", via-expect)

print("== (ii) chiral bubble, vertex g^m (c+ P+ + c- P-)")
cp,cm=sp.symbols('cp cm',real=True)
vert=lambda m,a,b: g[m]*(a*Pp+b*Pm)
def bubble(a,b):
    out={}
    for m in range(2):
        for n in range(2):
            p,f=lau(-e**2*loop(tr(vert(m,a,b)*S(KQs)*vert(n,a,b)*S(Ks)),1,1)); assert p==0; out[m,n]=f
    return out
Pic=bubble(1,0)
a_=sp.Symbol('a')
for s in (1,-1):
    sol=sp.solve([sp.simplify(Pic[m,n]-JR(a_,s,m,n)) for m in range(2) for n in range(2)],a_,dict=True)
    print(f"   fit JR(a,s={s}):",sol)
print("   trace Pi_std^{mm} =",sp.simplify(Pic[0,0]+Pic[1,1]),"  (JR trace = e^2/(4pi) * 2a)")
Pig=bubble(cp,cm)
for m in range(2):
    for n in range(2):
        show(f"Pi_gen[{m+1}{n+1}] - [c+^2 JR(0,-)+c-^2 JR(0,+)+c+c- e^2/2pi d]:",
             Pig[m,n]-cp**2*JR(0,-1,m,n)-cm**2*JR(0,1,m,n)-cp*cm*e**2/(2*sp.pi)*dl(m,n))
print("== claim 6: K^{mr} = -e^2 int tr[g^m S0(k+q) g^r S0(k) P_-]")
Kk={}
for m in range(2):
    for r in range(2):
        p,f=lau(-e**2*loop(tr(g[m]*S(KQs)*g[r]*S(Ks)*Pm),1,1)); Kk[m,r]=f
for m in range(2):
    for r in range(2):
        show(f"K[{m+1}{r+1}] - JR(1,-1) + i e^2/4pi eps:", Kk[m,r]-JR(1,-1,m,r)+sp.I*e**2/(4*sp.pi)*ep(m,r))
for r in range(2):
    show(f"q_m K^(m{r+1}) =", sum(qv[m]*Kk[m,r] for m in range(2)))
    show(f"K^({r+1} s) q_s =", sum(qv[s]*Kk[r,s] for s in range(2)))
    show(f"q_m JR(1,-1)^(m{r+1}) =", sum(qv[m]*JR(1,-1,m,r) for m in range(2)))

print("== (iii) literal Conjecture B:  Pi' = -e^2 (2T - U), symmetrised")
def literal(a,b,proj):
    out={}
    for m in range(2):
        for n in range(2):
            Vm,Vn=vert(m,a,b),vert(n,a,b)
            T=tr(D(Ks)*proj(S(Ks)*Vm*S(KQs)*Vn*S(Ks)))
            U=tr(D(Ks)*proj(S(Ks)*Vm*S(KQs))*D(KQs)*proj(S(KQs)*Vn*S(Ks)))
            out[m,n]=2*loop(T,2,1)-loop(U,2,2)
    fl=lambda ex: ex.subs({q1:-q1,q2:-q2},simultaneous=True)
    res={}
    for m in range(2):
        for n in range(2):
            p,f=lau(-e**2*(out[m,n]+fl(out[n,m]))/2); res[m,n]=(p,f)
    return res
for name,(a,b) in (("vector",(1,1)),("chiral",(1,0)),("axial",(1,-1)),("general",(cp,cm))):
    Lp=literal(a,b,odd); L0=literal(a,b,ident)
    for m in range(2):
        for n in range(2):
            show(f"{name} [{m+1}{n+1}] pole'={Lp[m,n][0]} pole={L0[m,n][0]}  Pi'-Pi =", sp.factor(sp.simplify(Lp[m,n][1]-L0[m,n][1])))
    if name=="vector":
        show("   sanity unprojected vector [11]-PiV:", L0[0,0][1]-PiV[0,0])

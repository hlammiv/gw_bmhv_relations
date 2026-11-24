# Numeric check of matrix-valued form algebra (4D, Grassmann) for Hong's boundary-term variation.
import numpy as np, itertools, sympy as sp
rng=np.random.default_rng(1)
D=4; N=2
def wedge_basis(p): return list(itertools.combinations(range(D),p))
def sign_merge(a,b):
    l=list(a)+list(b)
    if len(set(l))<len(l): return 0,None
    s=1; l2=l[:]
    for i in range(len(l2)):
        for j in range(len(l2)-1-i):
            if l2[j]>l2[j+1]: l2[j],l2[j+1]=l2[j+1],l2[j]; s=-s
    return s,tuple(l2)
class F:
    def __init__(s,c): s.c=c  # dict idx->matrix
    def __mul__(s,o):
        r={}
        for a,x in s.c.items():
            for b,y in o.c.items():
                sg,k=sign_merge(a,b)
                if sg: r[k]=r.get(k,0)+sg*(x@y)
        return F(r)
    def __add__(s,o):
        r=dict(s.c)
        for k,v in o.c.items(): r[k]=r.get(k,0)+v
        return F(r)
    def sc(s,a): return F({k:a*v for k,v in s.c.items()})
    def tr4(s): return np.trace(s.c.get((0,1,2,3),np.zeros((N,N))))
def rnd(p,herm=False,central=False):
    c={}
    for k in wedge_basis(p):
        if central: c[k]=rng.normal()*np.eye(N)
        else:
            m=rng.normal(size=(N,N))+1j*rng.normal(size=(N,N)); m=m-m.conj().T; m-=np.trace(m)/N*np.eye(N)
            c[k]=m  # anti-hermitian traceless
    return F(c)
V=rnd(1,central=True); W=rnd(1); dW=rnd(2); da=rnd(1); al=rnd(0)
comm=lambda X,Y:X*Y+(Y*X).sc(-1)
# delta W = da + [W,al]; delta dW = [dW,al] - (W da + da W)
dWv = da + comm(W,al)
ddWv = comm(dW,al) + (W*da + da*W).sc(-1)
def var_X(a,b):
    # X = a Tr(V W dW) + b Tr(V W^3)
    t1 = (V*dWv*dW + V*W*ddWv).tr4()
    W3v = dWv*W*W + W*dWv*W + W*W*dWv
    t2 = (V*W3v).tr4()
    return a*t1+b*t2
A1=(V*da*dW).tr4(); A2=(V*da*W*W).tr4()
for a,b in [(1,0),(0,1),(2,1.5),(3,2),(1,0.5)]:
    v=var_X(a,b); pred=a*A1+(3*b-2*a)*A2
    print(a,b,abs(v-pred))
# Hong canonical: 2 Tr[V da (dW-2W^2)] + 9/2 Tr[V da W^2]
print('Hong canon check', abs(var_X(2,1.5)-(2*A1-4*A2+4.5*A2)))
# kappa family
k=sp.symbols('kappa'); a=2+k; b=sp.Rational(3,2)+k/2
print('dW coeff',sp.simplify(a),' W^2 coeff',sp.simplify(3*b-2*a))
# fractions canonical/(B-conserving 3 V omega3): omega3(W)=WdW+2/3 W^3
print('fractions',sp.Rational(2,3), sp.Rational(3,2)/2)
# hermitian: W=-iA -> 2WdW+3/2W^3 = -2(AdA - 3i/4 A^3)
A_,dA_=sp.symbols('AdA A3')
print(sp.expand(2*(-1)*A_ + sp.Rational(3,2)*sp.I*dA_))
# HHH: consistent 1/3[dAdA - i/2 dA3] + ct 1/3[2dAdA - 3i/2 dA3] = dAdA - 2i/3 dA3
x,y=sp.symbols('dAdA dA3')
print(sp.expand(sp.Rational(1,3)*(x-sp.I/2*y)+sp.Rational(1,3)*(2*x-3*sp.I/2*y)))
# J1 cell integrals along u=t^rho
t,r=sp.symbols('t rho',positive=True)
print(sp.simplify(sp.integrate(t*t**r,(t,0,1))/sp.Rational(1,2)), sp.simplify(sp.integrate(t**2*t**r,(t,0,1))/sp.Rational(1,3)))

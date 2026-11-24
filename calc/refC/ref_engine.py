"""Referee engine for track C, written from scratch (does not import calc/trackC).

Minkowski mostly-minus, d = 4-2eps.  Cl(1,5) realised as  G^mu = g^mu (x) s1 (mu=0..3, Dirac rep),
G^4 = i g5 (x) s1,  G^5 = i 1 (x) s2 ;  BMHV gamma5 = g5 (x) 1.   tr 1 = 4 (trace/2).

Loop integrals: derived from the standard d-dim formula
  int d^dl/(2pi)^d (l^2)^t/(l^2-D)^m = i (-1)^(t+m)/(4pi)^(d/2) Gamma(t+d/2)Gamma(m-t-d/2)/(Gamma(d/2)Gamma(m)) D^(t-m+d/2)
and the angular average  (lbar^2)^a (lhat^2)^b -> (l^2)^(a+b) (2)_a (-eps)_b/(2-eps)_(a+b).
Everything is returned in units  i/(16 pi^2) * (4 pi)^eps  with exact Gamma functions (expanded by sympy).
"""
import sympy as sp
eps = sp.Symbol('eps')
I = sp.I
s1 = sp.Matrix([[0,1],[1,0]]); s2 = sp.Matrix([[0,-I],[I,0]]); s3 = sp.Matrix([[1,0],[0,-1]]); e2 = sp.eye(2)
K = sp.kronecker_product
g0 = K(s3, e2)
gi = [K(I*s2, s) for s in (s1, s2, s3)]          # Dirac rep: g^i = [[0,s],[-s,0]]
g4d = [g0] + gi
g5_4 = I*g4d[0]*g4d[1]*g4d[2]*g4d[3]
G = [K(g, s1) for g in g4d] + [I*K(g5_4, s1), I*K(sp.eye(4), s2)]
ETA = [1,-1,-1,-1,-1,-1]
ONE = sp.eye(8)
G5 = K(g5_4, e2)
PR = (ONE+G5)/2; PL = (ONE-G5)/2

def selfcheck():
    for a in range(6):
        for b in range(6):
            assert G[a]*G[b]+G[b]*G[a] == 2*(ETA[a] if a==b else 0)*ONE
    assert G5 == I*G[0]*G[1]*G[2]*G[3] and G5*G5 == ONE
    for a in range(4): assert G5*G[a]+G[a]*G5 == sp.zeros(8)
    for a in (4,5):    assert G5*G[a]-G[a]*G5 == sp.zeros(8)
selfcheck()

def sl(v):
    """v^mu contravariant, 6 comps -> v_mu G^mu"""
    M = sp.zeros(8)
    for a in range(6):
        if v[a] != 0: M += ETA[a]*v[a]*G[a]
    return M
def tr(M): return sp.expand(M.trace()/2)
bar = lambda v: list(v[:4])+[0,0]
hat = lambda v: [0,0,0,0]+list(v[4:])
dot = lambda u,v: sum(ETA[i]*u[i]*v[i] for i in range(6))

L = sp.symbols('l0 l1 l2 l3 lh')
lvec = [L[0],L[1],L[2],L[3],L[4],0]      # lhat along direction 4 only (valid when no hat index is summed
                                          # and external momenta are 4-dimensional)
def dfact(n):
    r = 1
    for k in range(1,n,2): r *= k
    return r
def poch(z,n):
    r = sp.Integer(1)
    for i in range(n): r *= (z+i)
    return r

def scalar_int(t, m, Delta):
    """int (l^2)^t/(l^2-Delta)^m, units i/(16pi^2)(4pi)^eps ; t may be a negative integer."""
    d2 = 2-eps
    return (-1)**(t+m)*sp.gamma(t+d2)*sp.gamma(m-t-d2)/(sp.gamma(d2)*sp.gamma(m))*Delta**(t-m+d2)/Delta**(-eps)*sp.Symbol('DEPS')

def integrate_poly(N, m, Delta, n0=0):
    """int N(l)/((l^2)^n0 (l^2-Delta)^m), N polynomial in l0..l3, lh.  Returns expression containing
    the symbol DEPS = Delta^(-eps)."""
    P = sp.Poly(sp.expand(N), *L)
    res = 0
    for (a0,a1,a2,a3,b), c in P.terms():
        ex = (a0,a1,a2,a3)
        if any(e%2 for e in ex) or b%2: continue
        a = sum(ex)//2; bb = b//2; s = a+bb
        # 4-dim symmetric average of lbar components -> (lbar^2)^a
        f = sp.Integer(1)
        for e,sg in zip(ex,ETA[:4]): f *= dfact(e)*sg**(e//2)
        f /= poch(4,0) if a==0 else sp.prod([4+2*j for j in range(a)])
        f *= (-1)**bb                       # lh^2 = -lhat^2
        ang = poch(2,a)*poch(-eps,bb)/poch(2-eps,s)
        res += c*f*ang*scalar_int(s-n0, m, Delta)
    return res

def laurent(expr, logD, order=0):
    """expand in eps to O(eps^order), DEPS -> exp(-eps*logD)"""
    expr = sp.sympify(expr).subs(sp.Symbol('DEPS'), sp.exp(-eps*logD))
    return sp.expand(sp.series(expr, eps, 0, order+1).removeO())

"""Check 3: evaluate (i/16pi^2) tr[alpha_A gamma5 a_2(D_A^2)] for an abelian field, Track J conventions.
Euclidean, hermitian gammas, gamma5 = g1 g2 g3 g4, D_A = gamma_mu (d_mu + i yR A_mu P_R + i yL A_mu P_L).
Heat kernel: e^{t D^2}(x,x) = (4 pi t)^-2 sum t^n a_n, D^2 = Dc_mu Dc_mu + X, Dc = d + i P,
a_2 = (1/12) Om_{mu nu} Om_{mu nu} + (1/6) Dc^2 X + (1/2) X^2, Om = [Dc_mu, Dc_nu] = i P_{mu nu}.
"""
import sympy as sp
from sympy import I, Matrix, eye, zeros, Rational as R
x = sp.symbols('x1:5', real=True)
yR, yL = sp.symbols('yR yL', real=True)
A = [sp.Function('A%d' % (m+1))(*x) for m in range(4)]
s = [Matrix([[0,1],[1,0]]), Matrix([[0,-I],[I,0]]), Matrix([[1,0],[0,-1]])]
def blk(a,b,c,d):
    M = zeros(4,4); M[:2,:2]=a; M[:2,2:]=b; M[2:,:2]=c; M[2:,2:]=d; return M
g = [blk(zeros(2,2), -I*s[k], I*s[k], zeros(2,2)) for k in range(3)] + [blk(zeros(2,2), eye(2), eye(2), zeros(2,2))]
g5 = g[0]*g[1]*g[2]*g[3]
for m in range(4):
    for n in range(4):
        assert g[m]*g[n]+g[n]*g[m] == 2*(1 if m==n else 0)*eye(4)
assert g5*g5 == eye(4)
eps = sp.LeviCivita
assert (g5*g[0]*g[1]*g[2]*g[3]).trace() == 4
PR, PL = (eye(4)+g5)/2, (eye(4)-g5)/2
d = lambda M, m: M.applyfunc(lambda e: sp.diff(e, x[m]))
# D = gamma.d + M,  M = i gamma_mu A_mu (yR PR + yL PL)
Mm = zeros(4,4)
for m in range(4): Mm += I*g[m]*A[m]*(yR*PR + yL*PL)
# D^2 f = d^2 f + {gamma_mu, M} d_mu f + (gamma_mu d_mu M + M^2) f
P = [(g[m]*Mm + Mm*g[m])/(2*I) for m in range(4)]          # i P_mu = {gamma_mu, M}/2
X = Mm*Mm
for m in range(4): X += g[m]*d(Mm, m) - I*d(P[m], m) + P[m]*P[m]
X = X.applyfunc(sp.expand)
comm = lambda a,b: a*b-b*a
Dc = lambda M, m: d(M, m) + I*comm(P[m], M)
a2 = X*X/2
for m in range(4):
    a2 += Dc(Dc(X, m), m)/6
    for n in range(4):
        Pmn = d(P[n], m) - d(P[m], n) + I*comm(P[m], P[n])
        a2 += -Pmn*Pmn/12
t = sp.expand((g5*a2).trace())
# targets
dd = lambda f, *ms: sp.diff(f, *[x[m] for m in ms])
A2 = sum(a*a for a in A)
box_divA = sum(dd(A[m], m, n, n) for m in range(4) for n in range(4))
div_AA2 = sum(dd(A[m]*A2, m) for m in range(4))
epsdAdA = sum(eps(m,n,r,q)*dd(A[n], m)*dd(A[q], r) for m in range(4) for n in range(4) for r in range(4) for q in range(4))
c1, c2, c3 = sp.symbols('c1 c2 c3')
# fit t = c1*box_divA + c2*div_AA2 + c3*epsdAdA with c's polynomial in yR,yL: solve at sample charges
res = {}
for (r, l) in [(1,0), (0,1), (1,1), (2,1), (1,-1), (3,1)]:
    tt = sp.expand(t.subs({yR: r, yL: l}))
    # coefficient extraction by matching three independent monomials
    e1 = tt.coeff(dd(A[0],0,0,0))            # from box_divA: coefficient 1
    e2 = tt.coeff(dd(A[0],0)).coeff(A[0]**2) # from div_AA2: d1(A1^3) -> 3 A1^2 d1A1
    e3 = tt.coeff(dd(A[1],0)).coeff(dd(A[3],2))  # eps_{1234} d1A2 d3A4: appears with 2*... count below
    k3 = sp.expand(epsdAdA).coeff(dd(A[1],0)).coeff(dd(A[3],2))
    c = (e1, e2/3, e3/k3)
    rem = sp.expand(tt - c[0]*box_divA - c[1]*div_AA2 - c[2]*epsdAdA)
    res[(r,l)] = (c, rem)
    print("yR,yL =", (r,l), " tr[g5 a2] = (%s) box div A + (%s) div(A A^2) + (%s) eps dA dA ; remainder:" % c, rem)
# Track J normalisation: Delta = (i/16pi^2) int alpha (yR - yL) tr[g5 a2]; print 16 pi^2 Delta / alpha for sterile partner
c, rem = res[(1,0)]
print("\nSterile partner (yR=1,yL=0): 16 pi^2 * Delta/alpha = i*tr[g5 a2] =",
      [sp.nsimplify(I*ci) for ci in c], " x [box div A, div(A A^2), eps dA dA]")
print("Track J eq.(CE): -delta_alpha C_E /alpha (delta A = -d alpha) = [-1/3, +1/3] ; eq.(odd): 16pi^2*(-i/24pi^2) = ", sp.nsimplify(-I*R(16,24)))

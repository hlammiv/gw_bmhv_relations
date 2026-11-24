"""Referee J3, check 3: in 4D (abelian, one loop) a local current of mass dimension 3 is fixed by its
divergence up to c * d_nu F_{nu mu}.  Hence B7 (div j_BMHV) + covariant anomaly (div j_F) determine j*
completely up to c dF, which is curl-free; the curvature is NOT information beyond B7.
Ansatz: most general Bose-symmetric polynomial kernels of the right degree; impose (sum p)_mu K = 0.
"""
import itertools
from sympy import symbols, LeviCivita, KroneckerDelta as KD, solve, expand, Poly

p = symbols('p0:4'); q = symbols('q0:4'); r = symbols('r0:4')
def dot(a, b): return sum(x * y for x, y in zip(a, b))

# O(A): K_{mu nu}(p) = a p^2 d + b p_mu p_nu
a, b = symbols('a b')
eqs = []
for nu in range(4):
    e = expand(sum(p[mu] * (a * dot(p, p) * KD(mu, nu) + b * p[mu] * p[nu]) for mu in range(4)))
    eqs += Poly(e, *p).coeffs()
print('O(A) conserved:', solve(eqs, [a, b], dict=True), ' -> only a = -b, i.e. (p^2 d - p p) = d_nu F_{nu mu}')

# O(A^2): linear in momenta, all tensors
c = symbols('c0:8')
def K2(mu, nu, rho, P, Q):
    return (sum(LeviCivita(mu, nu, rho, s) * (c[0] * P[s] + c[1] * Q[s]) for s in range(4))
            + c[2] * KD(mu, nu) * P[rho] + c[3] * KD(mu, nu) * Q[rho] + c[4] * KD(mu, rho) * P[nu]
            + c[5] * KD(mu, rho) * Q[nu] + c[6] * KD(nu, rho) * P[mu] + c[7] * KD(nu, rho) * Q[mu])
eqs = []
for mu, nu, rho in itertools.product(range(4), repeat=3):   # Bose symmetry
    eqs += Poly(expand(K2(mu, nu, rho, p, q) - K2(mu, rho, nu, q, p)), *p, *q).coeffs()
for nu, rho in itertools.product(range(4), repeat=2):         # conservation
    eqs += Poly(expand(sum((p[m] + q[m]) * K2(m, nu, rho, p, q) for m in range(4))), *p, *q).coeffs()
print('O(A^2) Bose-symmetric conserved local kernels:', solve(eqs, c, dict=True))

# O(A^3): constant, Bose symmetric -> c (dd+dd+dd)
cc = symbols('cc')
eqs = []
for nu, rho, sg in itertools.product(range(4), repeat=3):
    e = sum((p[m] + q[m] + r[m]) * cc * (KD(m, nu) * KD(rho, sg) + KD(m, rho) * KD(nu, sg) + KD(m, sg) * KD(nu, rho)) for m in range(4))
    eqs += Poly(expand(e), *p, *q, *r).coeffs()
print('O(A^3) conserved:', solve(eqs, [cc], dict=True))

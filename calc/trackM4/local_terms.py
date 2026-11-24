"""
Track M4 (c): local terms available to absorb the violation.
1. Three-photon function of ONE abelian field: the most general local gamma5-odd term of dimension 1,
   eps^{m1 m2 m3 s} (c1 k1 + c2 k2 + c3 k3)_s, symmetrized over the Bose group S3 (legs (m_i, k_i)),
   with k1 + k2 + k3 = 0.  Shows it vanishes identically -> no (finite or evanescent, eps x local)
   Bose-symmetric counterterm exists; equivalently the abelian analogue of Chen's Z_JK K^mu,
   A_mu K^mu = -4 eps A A dA, is identically zero.
   Consequence: the O(eps) part of the Bose-averaged two-loop blob (68/9 - 32 z3/3 at (k,-k,0)) is
   NOT a local polynomial (a local one would have to vanish).
2. Fermion sector: a symmetric (BRST-invariant) dimension-4 term is f(Y) psibar i Dslash P_R psi, whose
   vertex/kinetic ratio is Y; the violation needs vertex = a^3 x Y^2 TrY^5, kinetic = 0.
"""
import itertools
import sympy as sp
from sympy.combinatorics import Permutation

c = sp.symbols("c1:4")
# represent eps^{m1 m2 m3 s} v_s by the antisymmetric index slots: a term eps[(i,j,k)] * v
# Bose permutation pi acts as (m_i, k_i) -> (m_pi(i), k_pi(i)); eps^{m_pi1 m_pi2 m_pi3 s} = sgn(pi) eps^{m1 m2 m3 s}
K = sp.symbols("K1:4")          # momenta as formal symbols, then impose K3 = -K1 - K2
total = 0
for p in itertools.permutations(range(3)):
    sgn = Permutation(list(p)).signature()
    # term with legs relabelled: sum_i c_i k_{p(i)}, eps indices m_{p(1)} m_{p(2)} m_{p(3)}
    total += sgn*sum(c[i]*K[p[i]] for i in range(3))
total = sp.expand(total.subs(K[2], -K[0] - K[1]))
print("Bose-symmetrized local term  eps^{m1m2m3s} (c.k)_s  ->  coefficient vector:", sp.factor(total))

# 2. symmetric fermion counterterm f psibar i Dslash P_R psi: kinetic f, vertex f*Y.  Solve f = 0, f Y = Y^2 TrY^5 x
f, Y, T5, x = sp.symbols("f Y T5 x")
print("symmetric counterterm f*(kinetic, vertex) = (0, x Y^2 TrY^5):", sp.solve([f, f*Y - x*Y**2*T5], [f], dict=True),
      " (no solution unless x = 0)")

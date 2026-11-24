"""s0: symbolic derivation (sympy) of the three-insertion transverse supertraces of one direction, and comparison
with the closed forms coded in tf5_common.py.

Bosons: Tr[e^{X1} u1^N e^{X2} u2^N e^{X3} u3^N], X_i = alpha_i a^dag + beta_i a.  Moving the u^N to the right and using
BCH, = exp[A B (1/2 + Q/(1-Q)) + 1/2 sum_{i<j}(B_i A_j - A_i B_j)]/(1-Q), A_i = alpha_i P_i, B_i = beta_i/P_i,
P = (1, u1, u1 u2).  E(khat) = exp(i kappa (a + a^dag)), kappa = khat/sqrt(2w): alpha = beta = i kappa.
Insertions: e^X a = (d_beta - alpha/2) e^X,  e^X a^dag = (d_alpha + beta/2) e^X.
Fermion (one direction, |0>,|1>): DD = r (psi^dag a + psi a^dag), <0|DD|1> = r a^dag, <1|DD|0> = r a; (-1)^F = diag(1,-1);
e^{-tH} = u^{N_B} diag(1, u).  Two DD's at chain positions p < q: the F = 0 path has a^dag at p, a at q and the
fermion in |1> between them; the F = 1 path (sign -1) has a at p, a^dag at q and |1> outside.
"""
import sympy as sy
import numpy as np
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tf5_common import transverse_factors

fails = []
def check(name, ok, info=''):
    print(('PASS ' if ok else 'FAIL ') + name + ('  ' + info if info else ''))
    if not ok:
        fails.append(name)

u1, u2, u3 = sy.symbols('u1 u2 u3', positive=True)
k = sy.symbols('k1:4', real=True)
al = sy.symbols('a1:4'); be = sy.symbols('b1:4')
u = [u1, u2, u3]; Q = u1 * u2 * u3
P = [1, u1, u1 * u2]
A = [al[i] * P[i] for i in range(3)]; B = [be[i] / P[i] for i in range(3)]
expo = sum(A) * sum(B) * (sy.Rational(1, 2) + Q / (1 - Q)) + sy.Rational(1, 2) * sum(
    B[i] * A[j] - A[i] * B[j] for i in range(3) for j in range(i + 1, 3))
Z = sy.exp(expo) / (1 - Q)
sub = {al[i]: sy.I * k[i] for i in range(3)}; sub.update({be[i]: sy.I * k[i] for i in range(3)})
m0 = (Z * (1 - Q)).subs(sub)
e0 = sy.expand(expo.subs(sub))

def ins(kind, p, F):
    return sy.diff(F, be[p]) - al[p] / 2 * F if kind == 'a' else sy.diff(F, al[p]) + be[p] / 2 * F

r2 = sy.Symbol('r2', positive=True)    # 2w
Pp = {}
for (p, q) in [(0, 1), (0, 2), (1, 2)]:
    btw = sy.prod([u[i] for i in range(p, q)]); out = sy.prod([u[i] for i in range(3) if not (p <= i < q)])
    val = r2 * (ins('ad', p, ins('a', q, Z)) * btw - ins('a', p, ins('ad', q, Z)) * out)
    Pp[(p, q)] = sy.simplify(sy.powsimp(sy.expand((val.subs(sub) / m0)), combine='exp'))
    # coefficient-free check: value at k = 0 vanishes (level pairing)
    check(f's0 DD pair {(p+1, q+1)} vanishes at khat = 0', sy.simplify(Pp[(p, q)].subs({k[0]: 0, k[1]: 0, k[2]: 0})) == 0)

# numerical comparison with the coded closed forms (n = 1: Gram = outer product), random points
rng = np.random.default_rng(1)
f_e0 = sy.lambdify((k, u), e0)
f_P = {pq: sy.lambdify((k, u, r2), Pp[pq]) for pq in Pp}
worst = 0
for trial in range(20):
    w = rng.uniform(0.3, 2)
    kh = rng.normal(size=3)
    t = rng.uniform(0.05, 2, size=3)
    uu = list(np.exp(-2 * w * t))
    kap = list(kh / np.sqrt(2 * w))
    G = np.outer(kh, kh)
    m0c, P12, P13, P23 = transverse_factors(G, w, *t)
    ref_m0 = np.exp(complex(f_e0(kap, uu)).real)
    for name, val, pq in (('P12', P12, (0, 1)), ('P13', P13, (0, 2)), ('P23', P23, (1, 2))):
        ref = complex(f_P[pq](kap, uu, 2 * w))
        worst = max(worst, abs(val - ref) / (abs(ref) + 1e-12))
    worst = max(worst, abs(m0c - ref_m0) / ref_m0)
check('s0 closed forms in tf5_common = sympy derivation (20 random points)', worst < 1e-10, f'max rel dev {worst:.1e}')
print('\nFAILURES:', fails if fails else 'none')
raise SystemExit(1 if fails else 0)

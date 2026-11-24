"""
Referee J13b: bar moments from Wishart generating functions (independent of calc/refM3b/barmom.py).

Two loop vectors v1, v2 transverse to the four-dimensional external Q live in n = d-1 dimensions;
their projections onto the k = 3 dimensional "bar-transverse" subspace have Gram tb_ij.  Under the
rotation-invariant integral, E[tb11^a tb12^b tb22^c | T] is a polynomial M(T) in the full transverse
Gram T_ij.  For i.i.d. Gaussian v's the Gram and the frame are independent, so
   E_g[ h(tb) g(T) ] = E_W[ M(T) g(T) ]
for every test polynomial g; with T = Wbar + Wtil (Wishart in k and n-k dims) both sides are Wishart
moments, which follow from det(1 - 2 Theta)^(-m/2).  Solve the small linear system for M.
"""
import sympy as sp
from functools import lru_cache

n, kdim, m = sp.symbols("n k m")
t11, t12, t22 = sp.symbols("t11 t12 t22")


@lru_cache(None)
def wmom(x, y, z, mm):
    """E[W11^x W12^y W22^z] for a 2x2 Wishart with mm degrees of freedom (identity covariance)."""
    gen = (1 - 2 * t11 - 2 * t22 + 4 * t11 * t22 - 4 * t12 ** 2) ** (-mm / 2)
    d = sp.diff(gen, t11, x, t12, y, t22, z) if (x or y or z) else gen
    return sp.factor(sp.simplify(d.subs({t11: 0, t12: 0, t22: 0}) / 2 ** y))


def expect_split(poly, A, Bv):
    """poly in symbols A=(a11,a12,a22) (Wishart k) and Bv (Wishart n-k); return expectation."""
    P = sp.Poly(sp.expand(poly), *A, *Bv)
    out = 0
    for (x1, y1, z1, x2, y2, z2), c in P.terms():
        out += c * wmom(x1, y1, z1, kdim) * wmom(x2, y2, z2, n - kdim)
    return out


def expect_full(poly, T):
    P = sp.Poly(sp.expand(poly), *T)
    return sum(c * wmom(x, y, z, n) for (x, y, z), c in P.terms())


@lru_cache(None)
def moment(a, b, c):
    """return dict {(x,y,z): coeff(n,k)} with E[tb11^a tb12^b tb22^c | T] = sum coeff T11^x T12^y T22^z."""
    w1, w2 = 2 * a + b, 2 * c + b
    ys = [y for y in range(0, min(w1, w2) + 1) if (w1 - y) % 2 == 0]
    mons = [((w1 - y) // 2, y, (w2 - y) // 2) for y in ys]
    A = sp.symbols("A11 A12 A22")
    B = sp.symbols("B11 B12 B22")
    T = sp.symbols("T11 T12 T22")
    Tsum = [A[i] + B[i] for i in range(3)]
    mon = lambda e, V: V[0] ** e[0] * V[1] ** e[1] * V[2] ** e[2]
    h = A[0] ** a * A[1] ** b * A[2] ** c
    Cs = sp.symbols("C0:%d" % len(mons))
    eqs = []
    for g in mons:
        lhs = expect_split(h * mon(g, Tsum), A, B)
        rhs = sum(Cs[i] * expect_full(mon(mons[i], T) * mon(g, T), T) for i in range(len(mons)))
        eqs.append(sp.Eq(lhs, rhs))
    sol = sp.solve(eqs, Cs, dict=True)[0]
    return {mons[i]: sp.factor(sol[Cs[i]]) for i in range(len(mons))}


if __name__ == "__main__":
    print(moment(1, 0, 0))
    print(moment(0, 1, 0))
    print(moment(2, 0, 0))
    print(moment(1, 0, 1))
    print(moment(0, 2, 0))
    # sanity: k = n must give tb = T
    for abc in [(2, 0, 0), (1, 1, 1), (0, 2, 1), (2, 1, 1)]:
        r = moment(*abc)
        print(abc, {kk: sp.simplify(v.subs(kdim, n)) for kk, v in r.items()})

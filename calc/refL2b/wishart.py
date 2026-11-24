"""Average of polynomials in the 4-dim (barred) transverse Gram entries B11=kb.kb, B12=kb.lb, B22=lb.lb
(components orthogonal to p inside the 4-dim space, a 3-dim space) at fixed full transverse Gram G (an N=d-1 dim space).

Method (independent of tensor-reduction / Schwinger routes):  E[poly(B) | G] = c(G) with c a polynomial of the same
degree; with Gaussian rows x_t ~ N(0, Sigma) the conditional law of X given X^T X is uniform on its O(N) orbit, so
E_X[poly(W_3)] = E_X[c(W_N)] for all Sigma, where W_n is a 2x2 Wishart matrix with n degrees of freedom.  Both sides are
polynomials in Sigma (Wick), which fixes c by a small linear solve.
"""
import sympy as sp
from functools import lru_cache
from itertools import combinations

Nsym = sp.Symbol("N")


def pairings(slots):
    if not slots:
        yield []
        return
    a = slots[0]
    for i in range(1, len(slots)):
        b = slots[i]
        rest = slots[1:i] + slots[i + 1:]
        for p in pairings(rest):
            yield [(a, b)] + p


def monos(r):
    return [(a, b, r - a - b) for a in range(r + 1) for b in range(r + 1 - a)]   # exponents of (11, 12, 22)


@lru_cache(maxsize=None)
def wishart_moment(m, n):
    """E[W11^a W12^b W22^c] for W ~ Wishart_2(n, Sigma), as dict over Sigma monomials (a',b',c') -> poly in n"""
    a, b, c = m
    facs = [(0, 0)] * a + [(0, 1)] * b + [(1, 1)] * c
    r = len(facs)
    slots = list(range(2 * r))
    idx = []
    for f in facs:
        idx += [f[0], f[1]]
    out = {}
    for pr in pairings(slots):
        # cycles: union-find with factor edges (2f,2f+1) and pairing edges
        par = list(range(2 * r))

        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x
        for f in range(r):
            par[find(2 * f)] = find(2 * f + 1)
        for s, t in pr:
            par[find(s)] = find(t)
        ncyc = len({find(x) for x in range(2 * r)})
        e = [0, 0, 0]
        for s, t in pr:
            i, j = sorted((idx[s], idx[t]))
            e[{(0, 0): 0, (0, 1): 1, (1, 1): 2}[(i, j)]] += 1
        key = tuple(e)
        out[key] = out.get(key, 0) + n ** ncyc
    return out


@lru_cache(maxsize=None)
def avg_matrix(r):
    """A[(target G-monomial)][(source B-monomial)] rational in N"""
    ms = monos(r)
    def mat(n):
        M = sp.zeros(len(ms), len(ms))
        for j, m in enumerate(ms):
            mom = wishart_moment(m, n)
            for k, v in mom.items():
                M[ms.index(k), j] = v
        return M
    MN = mat(Nsym)
    M3 = mat(sp.Integer(3))
    A = MN.LUsolve(M3)
    A = A.applyfunc(sp.factor)
    res = {}
    for j, src in enumerate(ms):
        res[src] = {ms[i]: A[i, j] for i in range(len(ms)) if A[i, j] != 0}
    return res


if __name__ == "__main__":
    import time
    for r in range(1, 5):
        t = time.time()
        A = avg_matrix(r)
        print(r, time.time() - t)
    print(avg_matrix(1)[(1, 0, 0)], avg_matrix(2)[(2, 0, 0)], avg_matrix(2)[(0, 2, 0)])

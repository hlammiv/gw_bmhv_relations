"""Referee SC3: two-vector moments E[(tb1.tb1)^a (tb1.tb2)^b (tb2.tb2)^c] of the projections tb = H t of two fixed
vectors t1,t2 (Gram T11,T12,T22) onto a uniformly random rank-r subspace of R^N.  Independent derivation:
t1 = |t1| n, n uniform; h = |Hn|^2 ~ Beta(r/2,(N-r)/2); t2 = alpha n + beta u, u uniform on the sphere of n-perp;
on n-perp, PHP = diag(1 x (r-1), 1-h along w = PHn, 0), |w|^2 = h(1-h); u-moments via Gaussians.
No linear solve, no frame averaging (different from calc/trackSC3/mom.py)."""
import sympy as sp
from functools import lru_cache
ep = sp.Symbol("ep")
T11, T12, T22 = sp.symbols("T11 T12 T22", positive=True)


def poch(x, n):
    r = sp.Integer(1)
    for i in range(n):
        r *= (x + i)
    return r


def dfact(n):
    r = 1
    while n > 1:
        r *= n; n -= 2
    return r


@lru_cache(None)
def moment(a, b, c, N=None, r=3):
    if N is None:
        N = 3 - 2 * ep
    h, uw, S, sq, be = sp.symbols("h uw S sq be")   # sq = sqrt(T11), be = beta
    w = sp.sqrt(h * (1 - h))
    al = T12 / sq
    A = sq**2 * h
    B = T12 * h + sq * be * w * uw
    C = al**2 * h + 2 * al * be * w * uw + be**2 * ((1 - h) * uw**2 + S)
    P = sp.Poly(sp.expand(A**a * B**b * C**c), uw, S)
    M = N - 1
    tot = 0
    for (j, m), co in P.terms():
        if j % 2:
            continue
        jj = j // 2
        Eu = sp.Integer(dfact(j - 1)) * 2**m * poch(sp.Rational(r - 1, 2), m) / (2**(jj + m) * poch(M / 2, jj + m))
        tot += co * Eu
    tot = sp.expand(tot)
    # be^2 -> T22 - T12^2/T11 ; odd be vanish (paired with odd uw)
    Pb = sp.Poly(tot, be)
    t2 = 0
    for (k,), co in Pb.terms():
        assert k % 2 == 0
        t2 += co * (T22 - T12**2 / sq**2)**(k // 2)
    t2 = sp.expand(t2)
    # h moments (w^2 = h(1-h) already polynomial since uw even => w even)
    Ph = sp.Poly(t2, h)
    t3 = 0
    for (k,), co in Ph.terms():
        t3 += co * poch(sp.Rational(r, 2), k) / poch(N / 2, k)
    t3 = sp.expand(t3.subs(sq, sp.sqrt(T11)))
    return sp.factor(sp.simplify(t3)) if False else sp.simplify(t3)


def ea(i, j):
    """E[(t1.e)^i (t2.e)^j], e uniform unit in the 3-dim bar-perp space, in tb11,tb12,tb22 (my own: from (u.e)^2n)."""
    if (i + j) % 2:
        return 0
    n = (i + j) // 2
    x, y = sp.symbols("x y")
    tb11, tb12, tb22 = sp.symbols("tb11 tb12 tb22")
    den = 1
    for k in range(n):
        den *= 3 + 2 * k
    e = sp.expand((x**2 * tb11 + 2 * x * y * tb12 + y**2 * tb22)**n * dfact(2 * n - 1) / den)
    # E[(x a1 + y a2)^{2n}] = sum binom(2n,i) x^i y^j E[a1^i a2^j]
    return sp.expand(e.coeff(x, i).coeff(y, j) / sp.binomial(2 * n, i))


if __name__ == "__main__":
    import re, sys
    print(moment(1, 0, 0), moment(0, 1, 0), moment(2, 0, 0).factor(), moment(0, 2, 0).factor())
    # compare with the J5 data table (read as data only), 2-vector entries
    txt = open(sys.argv[1]).read().replace("\\\n", "").replace("\n", "")
    loc = {"ep": ep, "rat": lambda a, b=1: sp.sympify(a) / sp.sympify(b), "T11": T11, "T12": T12, "T22": T22}
    n = bad = 0
    for st in txt.split(";"):
        st = st.replace(" ", "")
        mm = re.match(r"FillBM\((\d+),(\d+),(\d+),(\d+),(\d+),(\d+)\)=(.*)", st)
        if not mm:
            continue
        a, b, c13, c, c23, c33 = map(int, mm.groups()[:6])
        if c13 or c23 or c33 or a + b + c > 4:
            continue
        rhs = sp.sympify(mm.group(7).replace("^", "**"), locals=loc)
        d = sp.simplify(rhs - moment(a, b, c))
        n += 1
        if d != 0:
            bad += 1; print("MISMATCH", a, b, c, d)
    print("compared", n, "two-vector entries through degree 4; mismatches:", bad)

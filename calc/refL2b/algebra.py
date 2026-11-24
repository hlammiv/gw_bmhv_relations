"""Mixed 4-dim / d-dim Lorentz algebra by explicit index-graph contraction.

Vectors are integer combinations (ck, cl, cp) of k, l, p.  An edge is
   ('v', vec, idx, bar)   vector^idx            (bar: 4-dim projection)
   ('g', i, j, bar)        metric g^{ij} or gbar^{ij}
Dirac traces are expanded into perfect matchings (dimension-independent), the remaining index graph is contracted
by following chains (a chain is 4-dimensional if any of its links is barred).  Dots are then expanded over the basis
  kk kl ll kp lp pp | KK KL LL     (capitals: barred; barred dots with p equal full ones since p is 4-dim).
Coefficients are polynomials in d and eta = 1 - xi:  dict (dpow, epow) -> Fraction.
"""
from fractions import Fraction as Fr
from functools import lru_cache
import itertools

K = (1, 0, 0)
Lv = (0, 1, 0)
P = (0, 0, 1)


def vadd(*vs):
    return tuple(sum(x) for x in zip(*vs))


def vneg(v):
    return tuple(-x for x in v)


def vsub(a, b):
    return vadd(a, vneg(b))


# ---------------- polynomial coefficients
def pmul(a, b):
    r = {}
    for (d1, e1), x in a.items():
        for (d2, e2), y in b.items():
            k = (d1 + d2, e1 + e2)
            r[k] = r.get(k, 0) + x * y
    return {k: v for k, v in r.items() if v != 0}


def padd(a, b):
    r = dict(a)
    for k, v in b.items():
        r[k] = r.get(k, 0) + v
    return {k: v for k, v in r.items() if v != 0}


def pconst(x):
    return {(0, 0): Fr(x)} if x != 0 else {}


ETA = {(0, 1): Fr(1)}
DIM = {(1, 0): Fr(1)}


# ---------------- terms
class T:
    __slots__ = ("c", "ip", "edges", "dots", "den", "els")

    def __init__(self, c=None, ip=0, edges=(), dots=(), den=(0, 0, 0, 0, 0, 0)):
        self.c = c if c is not None else pconst(1)
        self.ip = ip
        self.edges = list(edges)
        self.dots = list(dots)
        self.den = tuple(den)


def tmul(a, b):
    return T(pmul(a.c, b.c), a.ip + b.ip, a.edges + b.edges, a.dots + b.dots,
             tuple(x + y for x, y in zip(a.den, b.den)))


def prod(*factors):
    """each factor: list of T (alternatives, summed). returns list of T"""
    res = [T()]
    for f in factors:
        res = [tmul(a, b) for a in res for b in f]
    return res


def scal(x, ip=0):
    return [T(pconst(x), ip)]


# ---------------- denominators
DENS = {K: 0, Lv: 1, vsub(K, P): 2, vsub(Lv, P): 3, vsub(K, Lv): 4}


def den_index(q):
    if q in DENS:
        return DENS[q]
    if vneg(q) in DENS:
        return DENS[vneg(q)]
    raise ValueError("momentum %s not in family" % (q,))


def dvec(q, n=1):
    d = [0] * 6
    d[den_index(q)] = n
    return tuple(d)


# ---------------- Feynman-rule building blocks (Minkowski, symbolic dots)
_cnt = itertools.count()


def new_idx(name="i"):
    return "%s%d" % (name, next(_cnt))


def gluon_prop(mu, nu, q):
    """-i [g - eta q q / q^2] / q^2   (d-dimensional)"""
    return [T(pconst(1), 3, [("g", mu, nu, False)], [], dvec(q, 1)),          # -i = i^3
            T({(0, 1): Fr(-1)}, 3, [("v", q, mu, False), ("v", q, nu, False)], [], dvec(q, 2))]


def three_gluon(mu, k1, nu, k2, rho, k3, bar=False, coef=1):
    """g f^{abc}[g^{mu nu}(k1-k2)^rho + g^{nu rho}(k2-k3)^mu + g^{rho mu}(k3-k1)^nu]  (colour stripped)"""
    c = pconst(coef) if not isinstance(coef, dict) else coef
    return [T(c, 0, [("g", mu, nu, bar), ("v", vsub(k1, k2), rho, bar)]),
            T(c, 0, [("g", nu, rho, bar), ("v", vsub(k2, k3), mu, bar)]),
            T(c, 0, [("g", rho, mu, bar), ("v", vsub(k3, k1), nu, bar)])]


def gg_ct(mu, nu, q, kind, coef):
    """two-point counterterm vertices (factor i included); coef is a poly dict.
    kind 'T'   : i c (-q^2 g + q q)           d-dim (S_GG)
         'Tbar': i c (-qbar^2 gbar + qbar qbar)
         'evan': i c (-qhat^2) gbar            from c * int 1/2 Gbar dhat^2 Gbar
         'GddG': i c (2 qbar^2) gbar           from c * (- int Gbar dbar^2 Gbar)"""
    if kind == "T":
        return [T(pmul(coef, pconst(-1)), 1, [("g", mu, nu, False)], [(q, q, False)]),
                T(coef, 1, [("v", q, mu, False), ("v", q, nu, False)])]
    if kind == "Tbar":
        return [T(pmul(coef, pconst(-1)), 1, [("g", mu, nu, True)], [(q, q, True)]),
                T(coef, 1, [("v", q, mu, True), ("v", q, nu, True)])]
    if kind == "evan":   # qhat^2 = q^2 - qbar^2
        return [T(pmul(coef, pconst(-1)), 1, [("g", mu, nu, True)], [(q, q, False)]),
                T(coef, 1, [("g", mu, nu, True)], [(q, q, True)])]
    if kind == "GddG":
        return [T(pmul(coef, pconst(2)), 1, [("g", mu, nu, True)], [(q, q, True)])]
    raise ValueError(kind)


# ---------------- Dirac traces
@lru_cache(maxsize=None)
def matchings(n):
    """perfect matchings of 0..n-1 with the sign of the trace recursion"""
    if n == 0:
        return [(1, ())]
    out = []
    for j in range(1, n):
        sign = 1 if (j % 2 == 1) else -1
        rest = [x for x in range(1, n) if x != j]
        for s, m in matchings(n - 2):
            mm = tuple((rest[a], rest[b]) for a, b in m)
            out.append((sign * s, ((0, j),) + mm))
    return out


def trace(elements, bar):
    """tr of a gamma string (normalised tr 1 = 4).  elements: ('s', vec) slash or ('i', idx).  All gammas share `bar`.
    Returns list of T (edges/dots only, coefficient 4*sign)."""
    n = len(elements)
    if n % 2:
        return []
    out = []
    for sign, m in matchings(n):
        edges, dots = [], []
        for a, b in m:
            ea, eb = elements[a], elements[b]
            if ea[0] == "s" and eb[0] == "s":
                dots.append((ea[1], eb[1], bar))
            elif ea[0] == "s":
                edges.append(("v", ea[1], eb[1], bar))
            elif eb[0] == "s":
                edges.append(("v", eb[1], ea[1], bar))
            else:
                edges.append(("g", ea[1], eb[1], bar))
        out.append(T(pconst(4 * sign), 0, edges, dots))
    return out


# ---------------- contraction
def contract(t):
    """returns (coefpoly, dots list) with all indices contracted"""
    at = {}
    for n, e in enumerate(t.edges):
        if e[0] == "v":
            at.setdefault(e[2], []).append(n)
        else:
            at.setdefault(e[1], []).append(n)
            at.setdefault(e[2], []).append(n)
    for k, v in at.items():
        if len(v) != 2:
            raise ValueError("index %s appears %d times" % (k, len(v)))
    used = [False] * len(t.edges)
    dots = list(t.dots)
    c = dict(t.c)

    def other(idx, n):
        a, b = at[idx]
        if a == n and b == n:
            return n
        return b if a == n else a

    for n, e in enumerate(t.edges):
        if used[n] or e[0] != "v":
            continue
        used[n] = True
        bar = e[3]
        idx = e[2]
        cur = n
        while True:
            m = other(idx, cur)
            em = t.edges[m]
            used[m] = True
            bar = bar or em[3]
            if em[0] == "v":
                dots.append((e[1], em[1], bar))
                break
            # metric: continue from its other index
            nxt = em[2] if em[1] == idx else em[1]
            if em[1] == em[2]:
                raise ValueError("self-loop metric on chain")
            idx = nxt
            cur = m
    for n, e in enumerate(t.edges):
        if used[n]:
            continue
        # closed metric loop
        used[n] = True
        bar = e[3]
        if e[1] == e[2]:
            pass
        else:
            start = e[1]
            idx = e[2]
            cur = n
            while idx != start:
                m = other(idx, cur)
                em = t.edges[m]
                used[m] = True
                bar = bar or em[3]
                idx = em[2] if em[1] == idx else em[1]
                cur = m
        c = pmul(c, pconst(4) if bar else DIM)
    return c, dots


# monomial: 9 exponents kk kl ll kp lp pp KK KL LL
def basic(i, j, bar):
    if i > j:
        i, j = j, i
    if j == 2 or not bar:
        return {(0, 0): 0, (0, 1): 1, (1, 1): 2, (0, 2): 3, (1, 2): 4, (2, 2): 5}[(i, j)]
    return {(0, 0): 6, (0, 1): 7, (1, 1): 8}[(i, j)]


def dot_poly(u, v, bar):
    r = {}
    for i in range(3):
        if u[i] == 0:
            continue
        for j in range(3):
            if v[j] == 0:
                continue
            b = basic(i, j, bar)
            m = [0] * 9
            m[b] = 1
            m = tuple(m)
            r[m] = r.get(m, 0) + u[i] * v[j]
    return r


def mono_mul(a, b):
    r = {}
    for m1, x in a.items():
        for m2, y in b.items():
            m = tuple(p + q for p, q in zip(m1, m2))
            r[m] = r.get(m, 0) + x * y
    return {k: v for k, v in r.items() if v != 0}


def evaluate(terms, acc=None):
    """terms -> dict (den5, mono9) -> poly ; pp exponent of the den folded into mono[5]. i-power must be even;
    the i^ip factor is applied."""
    if acc is None:
        acc = {}
    for t in terms:
        c, dots = contract(t)
        if not c:
            continue
        if t.ip % 2:
            raise ValueError("odd power of i")
        sgn = 1 if t.ip % 4 == 0 else -1
        poly = {(0,) * 9: Fr(sgn)}
        for u, v, bar in dots:
            poly = mono_mul(poly, dot_poly(u, v, bar))
            if not poly:
                break
        den5 = t.den[:5]
        for m, x in poly.items():
            m = list(m)
            m[5] -= t.den[5]
            key = (den5, tuple(m))
            acc[key] = padd(acc.get(key, {}), pmul(c, pconst(x)))
    return {k: v for k, v in acc.items() if v}

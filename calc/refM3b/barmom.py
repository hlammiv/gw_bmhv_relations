"""
Referee's own moment table, BAR version (not the hat version of trackM3).
l_i = x_i Q + t_i, Q four-dimensional with Q.Q = 1 (Euclidean), t_i in the N = d-1 = 3-2ep
dimensional space orthogonal to Q.  lbar_i = x_i Q + tbar_i, tbar_i = P t_i with P a rank-3
projector (the 3 four-dimensional directions orthogonal to Q).  For fixed T_ij = t_i.t_j,
  E[prod_m tbar_{a_m}.tbar_{b_m}] = sum_{pairings p} c_{type(p)}(N) prod_p T,
with c solving  sum_q c_{type(q)} N^{cyc(p v q)} = 3^{cyc(p v pi0)}  (one equation per type).
Output: FORM table BM(n11,n12,n13,n22,n23,n33) in symbols T11..T33, coefficients rat(.,.) in ep.
The table is checked against Gaussian/Wick moments in barmom_check (run as __main__).
"""
import itertools, os, sys
from functools import lru_cache
import sympy as sp

ep = sp.Symbol('ep')
N = 3 - 2*ep
R = 3
NAMES = [(1, 1), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)]


def pairings(idx):
    if not idx:
        yield (); return
    f = idx[0]
    for j in range(1, len(idx)):
        for p in pairings(idx[1:j] + idx[j + 1:]):
            yield ((f, idx[j]),) + p


@lru_cache(None)
def plist(n2):
    return list(pairings(tuple(range(n2))))


def cyc(p, q, n2):
    par = list(range(n2))
    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]; x = par[x]
        return x
    for a, b in p + q:
        par[f(a)] = f(b)
    comp = {}
    for x in range(n2):
        comp.setdefault(f(x), 0)
        comp[f(x)] += 1
    return tuple(sorted(v // 2 for v in comp.values()))


@lru_cache(None)
def coeffs(n):
    if n == 0:
        return {(): sp.Integer(1)}
    n2 = 2 * n
    pi0 = tuple((2 * m, 2 * m + 1) for m in range(n))
    P = plist(n2)
    typ = {p: cyc(p, pi0, n2) for p in P}
    types = sorted(set(typ.values()))
    cs = sp.symbols('c0:%d' % len(types))
    eqs = []
    for t in types:
        s = next(p for p in P if typ[p] == t)
        lhs = sum(N ** len(cyc(s, q, n2)) * cs[types.index(typ[q])] for q in P)
        eqs.append(sp.expand(lhs) - R ** len(t))
    sol = sp.solve(eqs, cs, dict=True)[0]
    return {t: sp.factor(sol[cs[i]]) for i, t in enumerate(types)}


def moment(mon):
    n = len(mon); n2 = 2 * n
    c = coeffs(n)
    pi0 = tuple((2 * m, 2 * m + 1) for m in range(n))
    vec = [v for ab in mon for v in ab]
    out = {}
    for p in plist(n2):
        key = tuple(sorted(tuple(sorted((vec[x], vec[y]))) for x, y in p))
        out[key] = out.get(key, 0) + c[cyc(p, pi0, n2)]
    return {k: sp.factor(v) for k, v in out.items() if v != 0}


def table(maxdeg, fn):
    if os.path.exists(fn):
        return open(fn).read()
    L = ["CTable,sparse,BM(6);"]
    for deg in range(maxdeg + 1):
        for ex in itertools.product(range(deg + 1), repeat=6):
            if sum(ex) != deg:
                continue
            mon = [nm for nm, e in zip(NAMES, ex) for _ in range(e)]
            mom = moment(mon) if mon else {(): sp.Integer(1)}
            terms = []
            for tk, cc in mom.items():
                num, den = sp.fraction(sp.together(cc))
                tm = "*".join("T%d%d" % p for p in tk) if tk else "1"
                terms.append("rat(%s,%s)*%s" % (sp.expand(num), sp.expand(den), tm))
            L.append("Fill BM(%s) = %s;" % (",".join(map(str, ex)), "+".join(terms).replace("**", "^")))
    txt = "\n".join(L)
    open(fn, "w").write(txt)
    return txt


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    t = table(5, os.path.join(here, "fw", "bm5.txt"))
    print("lines", t.count("Fill"))
    print("E[tb11] =", coeffs(1), " expect 3/N")

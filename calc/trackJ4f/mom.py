"""Track J4f: bar-moment tables for Forcer (own implementation; checked against calc/refM3b/barmom.py at r = 1
and against the one-loop engine of calc/trackJ4d at r != 1, see v1_tables.py).

Euclidean.  External momentum Q (d-dimensional, Q.Q = 1), Qbar its four-dimensional part, r = Qbar.Qbar.
Loop momenta l_a = X_a Q + t_a, X_a = l_a.Q, t_a in the N = d-1 = 3-2ep dimensional space orthogonal to Q.

(1) Direct mode (Q four-dimensional, r = 1): lbar_a = X_a Q + tbar_a, tbar_a = P3 t_a (P3 = rank-3 projector),
    E[prod tbar.tbar] = sum_{pairings} c_type(N) prod T_ab, T_ab = t_a.t_b = l_a.l_b - X_a X_b   (table BM).
(2) Rule mode (Q d-dimensional, 0 < r < 1).  In Q^perp let w be the unit vector along qbar_perp = Qbar - r Q;
    t_a = y_a w + u_a, u_a orthogonal to Q and w.  Then (derivation in derivation/trackB/trackB_Y6.tex, App. A)
       lbar_a.lbar_b = r Z_a Z_b + ubar_a.ubar_b,  lbar_a.Qbar = r Z_a,  Qbar.Qbar = r,
       Z_a = X_a + sg y_a,  sg^2 = (1-r)/r,
    ubar_a = P3 u_a with P3 a rank-3 projector inside the (N-1)-dimensional space orthogonal to Q and w:
       E_u[prod ubar.ubar] = BM with N -> N-1 in U_ab = u_a.u_b = T_ab - y_a y_b            (table UM),
    and the remaining average over the direction of w (single fixed vector in N dimensions):
       E[y_{a_1}...y_{a_2n}] = sum_{pairings} prod T / (N (N+2) ... (N+2n-2))                  (table YM).
Coefficients are rational functions of ep, written as FORM rat(num, den).
"""
import itertools, os
from functools import lru_cache
import sympy as sp

ep = sp.Symbol('ep')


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
        comp.setdefault(f(x), 0); comp[f(x)] += 1
    return tuple(sorted(v // 2 for v in comp.values()))


@lru_cache(None)
def coeffs(n, Nstr, R=3):
    """c_type for E[prod_{m<n} tbar_{2m}.tbar_{2m+1}] = sum_tau c_{type(tau v pi0)} prod_tau T, rotations in
    N dimensions (N given as a string in ep), rank-R projector."""
    N = sp.sympify(Nstr, locals={'ep': ep})
    if n == 0:
        return {(): sp.Integer(1)}
    n2 = 2*n
    pi0 = tuple((2*m, 2*m + 1) for m in range(n))
    P = plist(n2)
    typ = {p: cyc(p, pi0, n2) for p in P}
    types = sorted(set(typ.values()))
    cs = sp.symbols('c0:%d' % len(types))
    eqs = []
    for t in types:
        s = next(p for p in P if typ[p] == t)
        lhs = sum(N**len(cyc(s, q, n2))*cs[types.index(typ[q])] for q in P)
        eqs.append(sp.expand(lhs) - R**len(t))
    sol = sp.solve(eqs, cs, dict=True)[0]
    return {t: sp.factor(sol[cs[i]]) for i, t in enumerate(types)}


def moment(mon, Nstr):
    """mon: list of index pairs (a, b); returns dict sorted-pair-tuple -> coefficient."""
    n = len(mon); n2 = 2*n
    c = coeffs(n, Nstr)
    pi0 = tuple((2*m, 2*m + 1) for m in range(n))
    vec = [v for ab in mon for v in ab]
    out = {}
    for p in plist(n2):
        key = tuple(sorted(tuple(sorted((vec[x], vec[y]))) for x, y in p))
        out[key] = out.get(key, 0) + c[cyc(p, pi0, n2)]
    return {k: sp.factor(v) for k, v in out.items() if v != 0}


def _rat(cc):
    num, den = sp.fraction(sp.together(cc))
    return ('rat(%s,%s)' % (sp.expand(num), sp.expand(den))).replace('**', '^')


def pair_names(nv):
    return [(i, j) for i in range(1, nv + 1) for j in range(i, nv + 1)]


def table(tname, sym_in, sym_out, nv, maxdeg, Nstr, fn):
    """FORM CTable tname(n_11, n_12, ...) = E[prod (sym_in_ab)^{n_ab}] in sym_out_ab (pairs over nv vectors)."""
    if os.path.exists(fn):
        return open(fn).read()
    names = pair_names(nv)
    L = ['CTable,sparse,%s(%d);' % (tname, len(names))]
    for deg in range(maxdeg + 1):
        for ex in itertools.product(range(deg + 1), repeat=len(names)):
            if sum(ex) != deg: continue
            mon = [nm for nm, e in zip(names, ex) for _ in range(e)]
            mom = moment(mon, Nstr) if mon else {(): sp.Integer(1)}
            terms = []
            for tk, cc in mom.items():
                tm = '*'.join('%s%d%d' % (sym_out, a, b) for a, b in tk) if tk else '1'
                terms.append('%s*%s' % (_rat(cc), tm))
            L.append('Fill %s(%s) = %s;' % (tname, ','.join(map(str, ex)), '+'.join(terms) if terms else '0'))
    txt = '\n'.join(L)
    open(fn, 'w').write(txt)
    return txt


def ytable(nv, maxdeg, fn, Nstr='3-2*ep'):
    """YM(n_1..n_nv) = E[prod y_a^{n_a}] = sum_pairings prod T / prod_{m<n}(N+2m), total degree 2n <= maxdeg."""
    if os.path.exists(fn):
        return open(fn).read()
    N = sp.sympify(Nstr, locals={'ep': ep})
    L = ['CTable,sparse,YM(%d);' % nv]
    for ex in itertools.product(range(maxdeg + 1), repeat=nv):
        tot = sum(ex)
        if tot > maxdeg: continue
        if tot % 2:
            L.append('Fill YM(%s) = 0;' % ','.join(map(str, ex))); continue
        n = tot // 2
        den = sp.Integer(1)
        for m in range(n): den *= (N + 2*m)
        slots = [a for a, e in enumerate(ex, 1) for _ in range(e)]
        cnt = {}
        for p in plist(tot):
            key = tuple(sorted(tuple(sorted((slots[x], slots[y]))) for x, y in p))
            cnt[key] = cnt.get(key, 0) + 1
        terms = []
        for tk, c in cnt.items():
            tm = '*'.join('T%d%d' % ab for ab in tk) if tk else '1'
            terms.append('%s*%s' % (_rat(sp.Integer(c)/den), tm))
        L.append('Fill YM(%s) = %s;' % (','.join(map(str, ex)), '+'.join(terms)))
    txt = '\n'.join(L)
    open(fn, 'w').write(txt)
    return txt


HERE = os.path.dirname(os.path.abspath(__file__))
FW = os.path.join(HERE, 'fw')


def bm_direct(nv, maxdeg):
    """direct mode (r = 1): tb_ab -> BM in T_ab, N = d-1."""
    os.makedirs(FW, exist_ok=True)
    return table('BM', 'tb', 'T', nv, maxdeg, '3-2*ep', os.path.join(FW, 'BM_v%d_d%d.txt' % (nv, maxdeg)))


def bm_rule(nv, maxdeg):
    """rule mode: ub_ab -> UM in U_ab (N-1 = d-2) and the y table."""
    os.makedirs(FW, exist_ok=True)
    a = table('UM', 'ub', 'U', nv, maxdeg, '2-2*ep', os.path.join(FW, 'UM_v%d_d%d.txt' % (nv, maxdeg)))
    b = ytable(nv, 2*maxdeg, os.path.join(FW, 'YM_v%d_d%d.txt' % (nv, 2*maxdeg)))
    return a + '\n' + b

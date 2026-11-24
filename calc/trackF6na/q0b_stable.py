"""q0b: rewrite the q0 expressions in a numerically stable form and derive their scaling-region limits.

Stable form: u_i = 1 - o_i (o_i = -expm1(-2 w t_i) passed in), 1 - Q = oQ (= -expm1(-2 w T)), and the last kappa
eliminated in favour of the net transverse momentum K = sum_i kappa_i (so that K = 0 cancels exactly).
  e0 = -K^2 (2 - oQ)/(2 oQ) + REM(o, kappa),          REM = O(T) at small T
  P_S = NUM_S(o, kappa_1..kappa_{N-1}, K) / oQ^{m_S}
Scaling limit (T -> 0 with kappa^2 ~ w T, i.e. o_i -> eps y_i, kappa -> sqrt(eps) kappa, eps -> 0):
  e0 -> -K^2/(2 eps Y) (Y = sum y_i),   P_S -> leading power of eps; printed and stored.
Writes tf6_stable.pkl.
"""
import sympy as sy, pickle, os, itertools
here = os.path.dirname(os.path.abspath(__file__))
d = pickle.load(open(os.path.join(here, 'tf6_factors.pkl'), 'rb'))
from sympy import *   # noqa: needed for eval of srepr strings
r2 = sy.Symbol('r2', positive=True)
fails = []
def check(name, ok, info=''):
    print(('PASS ' if ok else 'FAIL ') + name + ('  ' + info if info else ''), flush=True)
    if not ok:
        fails.append(name)

out = {}
for N in (3, 4):
    u = sy.symbols(f'u1:{N+1}', positive=True)
    k = sy.symbols(f'k1:{N+1}', real=True)
    o = sy.symbols(f'o1:{N+1}', positive=True)
    oQ, K, eps = sy.symbols('oQ K eps', positive=True)
    y = sy.symbols(f'y1:{N+1}', positive=True)
    Q = sy.prod(u)
    subs_u = {u[i]: 1 - o[i] for i in range(N)}
    subs_k = {k[N - 1]: K - sum(k[:N - 1])}
    res = {}
    e0 = eval(d[N]['e0'])
    lead = -(sum(k))**2 * (1 + Q) / (2 * (1 - Q))
    rem = sy.together(sy.expand(e0 - lead))
    num, den = sy.fraction(sy.factor(rem))
    # den should be a power of (Q - 1) times a monomial in u
    numS = sy.expand(num.subs(subs_u).subs(subs_k))
    denS = sy.factor(den.subs(subs_u))
    res['rem'] = (numS, denS)
    # check REM = O(T): scaling o -> eps y, kappa -> sqrt(eps) kappa
    sc = {o[i]: eps * y[i] for i in range(N)}
    sc.update({kk: sy.sqrt(eps) * kk for kk in list(k[:N - 1]) + [K]})
    remsc = sy.simplify(sy.series((numS / denS).subs(sc), eps, 0, 1).removeO())
    check(f'N={N}: e0 + K^2(1+Q)/(2(1-Q)) = O(T) (vanishes in the scaling limit)', remsc == 0, str(remsc))
    for key, s in d[N].items():
        if key == 'e0':
            continue
        e = eval(s)
        num, den = sy.fraction(sy.factor(e))
        numS = sy.expand(num.subs(subs_u).subs(subs_k))
        denp = sy.factor(den)
        # identify power of (Q-1)
        m = sy.degree(sy.Poly(denp, *u), u[0])   # (u1..uN - 1)^m has degree m in u1
        rest = sy.simplify(denp / (Q - 1)**m)
        check(f'N={N} S={key}: denominator = c (Q-1)^{m}', rest.is_number, str(rest))
        coef = sy.simplify(rest * (-1)**m)       # den = rest (Q-1)^m = rest (-1)^m oQ^m
        res[key] = (sy.expand(numS / coef), m)
        # scaling limit: numerator leading power
        lim = sy.expand(numS.subs(sc) / coef)
        lim = sy.Poly(lim, eps)
        # lowest power of eps
        terms = lim.terms()
        pmin = min(t[0][0] for t in terms) if terms else None
        lead_num = sum(c * eps**p[0] for p, c in terms if p[0] == pmin) / eps**pmin
        # oQ -> eps Y
        res[('scal',) + key] = (sy.factor(lead_num), pmin, m)
        print(f'   N={N} S={key}: scaling numerator ~ eps^{pmin}, denominator oQ^{m}:  {sy.factor(lead_num)}')
    out[N] = {kk: (sy.srepr(v[0]), v[1]) if kk != 'rem' else (sy.srepr(v[0]), sy.srepr(v[1])) for kk, v in res.items()
              if not (isinstance(kk, tuple) and kk[0] == 'scal')}
    out[N]['scal'] = {kk[1:]: (sy.srepr(v[0]), v[1], v[2]) for kk, v in res.items() if isinstance(kk, tuple) and kk[0] == 'scal'}
pickle.dump(out, open(os.path.join(here, 'tf6_stable.pkl'), 'wb'))
print('\nFAILURES:', fails if fails else 'none')
raise SystemExit(1 if fails else 0)

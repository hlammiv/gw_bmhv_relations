"""Track J4d: the subtracted mode rule R_j at three loops, for Ward-violation classes whose inner part is at
most one loop once the one-loop photon self-energy is integrated out ("dressed photon").

Reuses from calc/trackJ4c/gr_lib.py: the integrand builder (build, FORM traces), routing, the bar/hat tensor
averages (_box, _hatf), the outer 4D fixed-mode tadpole (_outer_val).  New here:
  * lines with an eps-dependent power: a dressed photon of momentum k carries the factor (-k^2)^{-e eps}
    (marker symbol EX^e in the numerator; e = 1 for one self-energy insertion, 2 for a chain of two);
  * the one-loop bubble with powers n_i + e_i eps (Feynman parameters, Gamma functions; e = 0 reproduces
    gr_lib.bubble), normalisation GN(e1,e2) expanded in zeta values;
  * the UV pole K of an inner loop that contains a dressed line (a two-loop subgraph with its one-loop
    subdivergence already subtracted inside the dressing), from the exact large-r tail;
  * the bookkeeping of the exponent j of s^{-j eps} (hard, soft) and of (-p^2)^{-j' eps} (soft), and the
    lemma weight 1/(1+j) with the exact normalisation e^{eps gE}/Gamma(1-eps) kept (needed when c_j has
    double poles).
Conventions: those of gr_lib (Minkowski, d = 4 - 2 eps, measure e^{eps gE} d^dk/(i pi^{d/2}) per loop,
s = mu^2 = -qhat^2 set to 1, M = -q^2 = mu^2 - qbar^2).
"""
import os, sys, itertools, functools
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'trackJ4c'))
import gr_lib as G
from gr_lib import (eps, xi, dl, lam, tt, Lp, gx, d, nh, I, qq, qr, qp, rr, rp, pp, Hqq, Hqr, Hrr,
                    uq, up, uw, hu, hw, xF, Term, build, gauge, reroute, reroute_map, normsign, _box, _hatf,
                    bdot, hdot, NAMES0, _sym)

EX = sp.Symbol('EX')
EO = int(os.environ.get('J4D_EO', '5'))          # Laurent truncation order in eps
ZS = {k: sp.Symbol('z%d' % k) for k in range(2, 10)}
z2, z3, z4, z5 = ZS[2], ZS[3], ZS[4], ZS[5]


# ------------------------------------------------------------------ Laurent helpers
def _edeg(t):
    for f in sp.Mul.make_args(t):
        if f == eps: return 1
        if f.is_Pow and f.base == eps: return int(f.exp)
    return 0

def trunc(e, n=EO):
    e = sp.expand(e)
    if not e.has(eps): return e
    return sp.Add(*[t for t in sp.Add.make_args(e) if _edeg(t) <= n])

@functools.lru_cache(maxsize=None)
def lser(f, n=EO):
    """Laurent polynomial of an eps-rational expression (no other symbols needed) to eps^n."""
    f = sp.sympify(f)
    if not f.has(eps): return f
    return sp.expand(sp.series(f, eps, 0, n + 1).removeO())

def mul(a, b, n=EO):
    return trunc(sp.expand(a*b), n)

def coeffs(e, lo=-6, hi=0):
    e = sp.expand(e)
    return {k: e.coeff(eps, k) for k in range(lo, hi + 1)}

def pole_part(e):
    e = sp.expand(e)
    return sp.Add(*[t for t in sp.Add.make_args(e) if _edeg(t) < 0])

@functools.lru_cache(maxsize=None)
def gser(num, den, ngam=1, n=EO):
    """e^{ngam eps gE} prod_num Gamma(1+a eps)/prod_den Gamma(1+a eps), as a series in eps with zeta symbols.
    The gamma_E terms must cancel (checked)."""
    assert sum(num) - sum(den) == ngam, (num, den, ngam)
    ex = 0
    for k in range(2, n + 1):
        ex += (-1)**k*ZS[k]*eps**k/k*(sum(sp.Integer(a)**k for a in num) - sum(sp.Integer(a)**k for a in den))
    s = sp.Integer(1); term = sp.Integer(1)
    for m in range(1, n + 1):
        term = trunc(sp.expand(term*ex/m), n)
        s += term
    return trunc(s, n)

def GNser(e1, e2):
    """normalisation of the bubble with powers (n1 + e1 eps, n2 + e2 eps), measure e^{eps gE}, as a series."""
    return gser((1 + e1 + e2, -(1 + e1), -(1 + e2)), (-(2 + e1 + e2), e1, e2))

GSYM = {}
def GN(e1, e2):
    """the same as an opaque symbol (substituted by subs_norm at the end; keeps zeta values out of the algebra)."""
    key = (e1, e2)
    if key not in GSYM:
        GSYM[key] = sp.Symbol('GN%d%d' % key)
    return GSYM[key]

def subs_norm(e, n=EO):
    """replace the GN symbols by their series and truncate."""
    e = sp.expand(e)
    syms = [g for g in GSYM.values() if e.has(g)]
    if not syms:
        return trunc(e, n)
    P = sp.Poly(e, *syms)
    out = 0
    for mon, c in P.terms():
        f = sp.Integer(1)
        for g, k in zip(syms, mon):
            key = [kk for kk, v in GSYM.items() if v == g][0]
            for _ in range(k):
                f = trunc(sp.expand(f*GNser(*key)), n)
        out += trunc(sp.expand(c*f), n)
    return trunc(out, n)

NORM = gser((), (-1,))                 # e^{eps gE}/Gamma(1-eps): the hat-mode measure (lemma)
NU = sp.expand(trunc(NORM*lser(1/(1 - eps))))   # e^{eps gE}/Gamma(2-eps): radial UV normalisation

def gr(n, z):
    """Gamma(n+z)/Gamma(1+z) for integer n, symbolic z."""
    r = sp.Integer(1)
    if n >= 1:
        for i in range(1, n): r *= (i + z)
    else:
        for i in range(n, 1): r /= (i + z)
    return r

def binom_s(a, j):
    """binomial(a, j) for symbolic a (polynomial)."""
    r = sp.Integer(1)
    for i in range(j): r *= (a - i)
    return sp.expand(r/sp.factorial(j))


# ------------------------------------------------------------------ one-loop bubble with eps powers
@functools.lru_cache(maxsize=None)
def _radial_g(n1, n2, e1, e2, mm, rx, A, B, cm):
    """rational coefficient (without GN) for <w^A hw^B> x^rx, A+B = mm, times the hat factor of cm."""
    c = sp.rf(2, A)*sp.rf(nh/2, B)/sp.rf(d/2, mm)
    val = (-1)**(n1 + n2 + mm)*sp.rf(d/2, mm)
    val *= gr(n1 + n2 - mm - 2, (1 + e1 + e2)*eps)*gr(rx + 2 + mm - n1, -(1 + e1)*eps)*gr(2 + mm - n2, -(1 + e2)*eps)
    val /= gr(rx + 4 + 2*mm - n1 - n2, -(2 + e1 + e2)*eps)*gr(n1, e1*eps)*gr(n2, e2*eps)
    return lser(sp.factor(c*val*_hatf(cm)))

def bubble_g(num, n1, e1, n2, e2, a, b):
    """int [e^{eps gE} d^d r/(i pi^{d/2})] num /((r^2)^n1 ((r+E)^2)^n2) (-r^2)^{-e1 eps} (-(r+E)^2)^{-e2 eps},
    E = a q + b p (q d-dim, p 4D).  Returns dict e -> coeff, meaning coeff (-E^2)^{e - (1+e1+e2) eps},
    with GN(e1,e2) included."""
    if (n1 <= 0 and e1 == 0) or (n2 <= 0 and e2 == 0):
        return {}
    Eq_ = a*qq + b*qp; Ep_ = a*qp + b*pp; EE = a*a*qq + 2*a*b*qp + b*b*pp
    sub = {qr: uq - xF*Eq_, rp: up - xF*Ep_, rr: uw - 2*xF*(a*uq + b*up) + xF**2*EE,
           Hqr: hu - xF*a*Hqq, Hrr: hw - 2*xF*a*hu + xF**2*a*a*Hqq}
    sh = sp.expand(sp.sympify(num).xreplace(sub))
    if sh == 0: return {}
    gens = [uq, up, uw, hu, hw, xF]
    P = sp.Poly(sh, *gens)
    out = {}
    gn = GN(e1, e2)
    for (i, j, k_, m, n, rx), c in P.terms():
        if (i + j) % 2 or m % 2: continue
        mb = (i + j)//2 + k_
        bar = _box(i, j, k_, mb)
        cm = m//2
        Bh = cm + n
        mm = mb + Bh
        e = 2 + mm - n1 - n2
        out[e] = out.get(e, 0) + sp.expand(c*bar*Hqq**cm)*_radial_g(n1, n2, e1, e2, mm, rx, mb, Bh, cm)
    res = {}
    for e, v in out.items():
        v = sp.expand(trunc(v)*gn)
        if v != 0: res[e] = v
    return res


# ------------------------------------------------------------------ UV pole of an inner loop (forest K)
def uv_pole_g(num, n1, e1, n2, e2, a):
    """MS pole (exact Laurent pole part) of the UV region of
    int num/((r^2)^n1 ((r + a q)^2)^n2) (-r^2)^{-e1 eps} (-(r+aq)^2)^{-e2 eps}: the degree -4 (-2(e1+e2)eps)
    part of the large-r expansion, d-dim angular average (bar and hat), radial integral over |r_E| > 1:
    e^{eps gE}/(Gamma(2-eps) (1+e1+e2) eps).  The coefficient num may carry eps poles (dressed line):
    the pole part is taken of the full product.  Returns a polynomial in qq, pq, pp, Hqq (and eps^-k)."""
    num = sp.expand(num)
    if num == 0: return sp.Integer(0)
    X1 = 2*a*(qr + Hqr); X0 = a*a*(qq + Hqq)
    def rdeg(t):
        dg = 0
        for f in sp.Mul.make_args(t):
            b, x = (f.base, int(f.exp)) if f.is_Pow else (f, 1)
            if b in (qr, rp, Hqr): dg += x
            elif b in (rr, Hrr): dg += 2*x
        return dg
    groups = {}
    for t in sp.Add.make_args(num):
        groups.setdefault(rdeg(t), []).append(t)
    res = 0
    for D0, ts in groups.items():
        part = sp.Add(*ts)
        for j in range(0, 3*(n1 + n2) + 6):
            i = 2*(n1 + n2 + j) - 4 - D0
            if i < 0 or i > j: continue
            g = sp.expand(binom_s(-n2 - e2*eps, j)*sp.binomial(j, i)*X1**i*X0**(j - i)*part)
            g = g.xreplace({qr: uq, rp: up, rr: uw, Hqr: hu, Hrr: hw})
            if g == 0: continue
            P = sp.Poly(g, uq, up, uw, hu, hw)
            for (i1, j1, k1, m1, n_), c in P.terms():
                if (i1 + j1) % 2 or m1 % 2: continue
                mb = (i1 + j1)//2 + k1; cm = m1//2; Bh = cm + n_
                av = lser(sp.factor(_box(i1, j1, k1, mb)*_hatf(cm)*sp.rf(2, mb)*sp.rf(nh/2, Bh)/sp.rf(d/2, mb + Bh)
                                    / Hqq**0))
                res += sp.expand(c*Hqq**cm)*av
    res = subs_norm(res)
    tot = mul(res, NU*lser(1/((1 + e1 + e2)*eps)))
    return pole_part(tot)


# ------------------------------------------------------------------ outer 4D fixed-mode integral
def outer_acc(acc, poly, c, j, mult=1):
    """accumulate int d^D qbar/(i pi^{D/2}) poly(qq,pq,pp) M^{-c - j eps} into acc[(R, i, c, j)]."""
    poly = sp.expand(poly)
    if poly == 0: return
    P = sp.Poly(poly, qq, qp)
    for (R, k_), co in P.terms():
        if k_ % 2: continue
        i = k_//2
        key = (R + i, i, c, j)
        acc[key] = acc.get(key, 0) + mult*co*pp**i

@functools.lru_cache(maxsize=None)
def _outer_val(R, i, c, j):
    D = 4 - 2*dl
    ang = sp.factorial2(2*i - 1) if i > 0 else sp.Integer(1)
    for r_ in range(i): ang = ang/(D + 2*r_)
    val = (-1)**R*ang
    for r_ in range(R): val *= (2 - dl + r_)
    val *= gr(c - R - 2, j*eps + dl)/gr(c, j*eps)
    if j == 0:
        s = sp.series(val, dl, 0, 1).removeO()
        return sp.factor(s.coeff(dl, 0)), sp.factor(s.coeff(dl, -1))
    return lser(sp.factor(val.subs(dl, 0))), sp.Integer(0)

def outer_eval(acc):
    """returns {j: value}, {j: delta residue}."""
    fin, res = {}, {}
    for (R, i, c, j), co in acc.items():
        f0, r0 = _outer_val(R, i, c, j)
        fin[j] = fin.get(j, 0) + mul(co, lser(f0))
        if r0 != 0: res[j] = res.get(j, 0) + mul(co, lser(r0))
    return {j: trunc(v) for j, v in fin.items()}, {j: trunc(v) for j, v in res.items()}


# ------------------------------------------------------------------ splitting by the EX marker
def split_ex(terms, exm):
    """terms whose numerators contain EX^e -> list of (Term, e, exmom) with the marker stripped."""
    out = []
    for T in terms:
        num = sp.expand(T.num)
        P = sp.Poly(num, EX)
        for (e,), c in P.terms():
            if c != 0:
                out.append((Term(T.c, c, dict(T.dens), T.tag), e))
    return out

def lines_of(T, e, exm):
    """list of (mom, int power, eps power): integer denominators of T plus the dressed line."""
    L = {m: [pw, 0] for m, pw in T.dens.items()}
    if e:
        k = normsign(exm)
        L.setdefault(k, [0, 0])[1] += e
    return [(m, v[0], v[1]) for m, v in L.items()]

def taylor_g(X, Y, n, order):
    """(1 + t X + t^2 Y)^(-n) to t^order for symbolic n: list of (poly in t, j) meaning (base)^(-j) extra."""
    out = []
    for jj in range(order + 1):
        c = binom_s(-n, jj)
        pj = sp.expand((tt*X + tt**2*Y)**jj)
        pj = sum(pj.coeff(tt, q_)*tt**q_ for q_ in range(order + 1))
        if pj != 0: out.append((sp.expand(c*pj), jj))
    return out


# ------------------------------------------------------------------ hard region
def hard_g(terms, order, exm):
    """terms: rerouted Terms (num may contain EX^e); exm: rerouted dressed-line momentum or None.
    Returns {'c': {j: c_j} (all hard pieces: two-loop bubble and forest counterterm and outer-only),
             'ct': {j: forest-counterterm part}, 'dres': delta residues}."""
    acc_b, acc_k = {}, {}
    for T0, e in split_ex(terms, exm):
        lines = lines_of(T0, e, exm)
        num = sp.expand(T0.c*T0.num.xreplace({qp: tt*qp, rp: tt*rp, pp: tt**2*pp}))
        facs = []
        for m, pw, ee in lines:
            cq, cr, cp = m
            if cr == 0:
                assert abs(cq) == 1
                lst = taylor_g(2*cq*cp*qp, cp*cp*pp, pw + ee*eps, order)
                facs.append([(pl, pw + jj, ee, 'out') for pl, jj in lst])
            else:
                if cr < 0: cq, cr, cp = -cq, -cr, -cp
                assert cr == 1
                lst = taylor_g(2*cp*(rp + cq*qp), cp*cp*pp, pw + ee*eps, order)
                facs.append([(pl, pw + jj, ee, ('in', cq)) for pl, jj in lst])
        for combo in itertools.product(*facs):
            pl = num; nq = 0; jout = 0; ins = {}
            for f in combo:
                pl = pl*f[0]
                if f[3] == 'out':
                    nq += f[1]; jout += f[2]
                else:
                    a_ = f[3][1]
                    o = ins.setdefault(a_, [0, 0]); o[0] += f[1]; o[1] += f[2]
            pl = sp.expand(pl).coeff(tt, order)
            if pl == 0: continue
            sgn = (-1)**nq
            if not ins:
                outer_acc(acc_k, pl.xreplace({Hqq: -1}), nq, jout, sgn)
                continue
            als = sorted(ins)
            if len(als) == 1:
                continue
            assert len(als) == 2, als
            a1, a2 = als
            (n1, e1), (n2, e2) = ins[a1], ins[a2]
            sub = {rr: rr - 2*a1*qr + a1*a1*qq, qr: qr - a1*qq, rp: rp - a1*qp,
                   Hrr: Hrr - 2*a1*Hqr + a1*a1*Hqq, Hqr: Hqr - a1*Hqq}
            pl2 = sp.expand(pl.xreplace(sub))
            a = a2 - a1
            assert abs(a) == 1
            for ee_, co in bubble_g(pl2, n1, e1, n2, e2, a, 0).items():
                outer_acc(acc_b, sp.expand(co.xreplace({Hqq: -1})), nq - ee_, 1 + e1 + e2 + jout, sgn)
            K = uv_pole_g(pl2, n1, e1, n2, e2, a)
            if K != 0:
                outer_acc(acc_k, sp.expand(-K.xreplace({Hqq: -1})), nq, jout, sgn)
    cb, rb = outer_eval(acc_b); ck, rk = outer_eval(acc_k)
    c = {}
    for D_ in (cb, ck):
        for j, v in D_.items(): c[j] = trunc(c.get(j, 0) + v)
    return {'c': c, 'ct': ck, 'bub': cb, 'dres': (rb, rk)}


# ------------------------------------------------------------------ soft regions
def soft_g(terms, order, exm):
    """soft regions (one inner loop soft, r ~ p ~ lambda): for each shift r -> r - alpha q making >= 2 inner
    lines with distinct p-offsets q-independent.  Returns {alpha: ({(jout, jsoft): value}, {lower powers})},
    value = coefficient of s^{-jout eps} (-p^2)^{-jsoft eps} at lambda^order."""
    regions = {}
    for T0, e in split_ex(terms, exm):
        lines = lines_of(T0, e, exm)
        outer = [(m, pw, ee) for m, pw, ee in lines if m[1] == 0]
        inner = []
        for m, pw, ee in lines:
            if m[1] == 0: continue
            cq, cr, cp = m
            if cr < 0: cq, cr, cp = -cq, -cr, -cp
            inner.append((cq, cp, pw, ee))
        for al in sorted(set(x[0] for x in inner)):
            soft = [x for x in inner if x[0] == al]
            if len(set(x[1] for x in soft)) < 2:
                continue
            regions.setdefault(al, []).append((T0, outer, inner))
    result = {}
    for al, lst in regions.items():
        acc = {}; accl = {}
        for T0, outer, inner in lst:
            sub = {rr: rr - 2*al*qr + al*al*qq, qr: qr - al*qq, rp: rp - al*qp,
                   Hrr: Hrr - 2*al*Hqr + al*al*Hqq, Hqr: Hqr - al*Hqq}
            num = sp.expand(T0.c*T0.num.xreplace(sub))
            num = sp.expand(num.xreplace({qr: lam*qr, rp: lam**2*rp, rr: lam**2*rr, qp: lam*qp, pp: lam**2*pp,
                                          Hrr: lam**2*Hrr, Hqr: lam*Hqr}))
            nsoft = sum(x[2] for x in inner if x[0] == al)
            K = order + 2*nsoft - 4
            if K < 0: continue
            def tr_l(e_):
                e_ = sp.expand(e_)
                return sum(e_.coeff(lam, k_)*lam**k_ for k_ in range(K + 1))
            hardf = {(0, 0): sp.Integer(1)}
            def mult(hardf, facs):
                new = {}
                for (n0, j0), h0 in hardf.items():
                    for f0, n_, j_ in facs:
                        key = (n0 + n_, j0 + j_)
                        new[key] = new.get(key, 0) + tr_l(h0*f0)
                return new
            for m, pw, ee in outer:
                cq, _, cp = m
                hardf = mult(hardf, [(pl.xreplace({tt: lam}), pw + jj, ee)
                                     for pl, jj in taylor_g(2*cq*cp*qp, cp*cp*pp, pw + ee*eps, K)])
            soft = {}
            for (c, cp, pw, ee) in inner:
                if c == al:
                    o = soft.setdefault(cp, [0, 0]); o[0] += pw; o[1] += ee
                else:
                    a = c - al
                    assert abs(a) == 1
                    X = 2*a*(qr + cp*qp + Hqr); Y = rr + 2*cp*rp + cp*cp*pp + Hrr
                    hardf = mult(hardf, [(pl.xreplace({tt: lam}), pw + jj, ee)
                                         for pl, jj in taylor_g(X, Y, pw + ee*eps, K)])
            bs = sorted(soft)
            assert len(bs) == 2, bs
            b1, b2 = bs
            (n1, e1), (n2, e2) = soft[b1], soft[b2]
            numk = {k_: num.coeff(lam, k_) for k_ in range(K + 1)}
            for (nq, jo), h0 in hardf.items():
                hk = {k_: sp.expand(h0).coeff(lam, k_) for k_ in range(K + 1)}
                for kpow in range(max(0, K - 2), K + 1):
                    co = sp.expand(sum(numk[a_]*hk[kpow - a_] for a_ in range(kpow + 1)))
                    if co == 0: continue
                    tot = 4 - 2*nsoft + kpow
                    co2 = sp.expand(co.xreplace({rr: rr - 2*b1*rp + b1*b1*pp, qr: qr - b1*qp, rp: rp - b1*pp}))
                    for ee_, v in bubble_g(co2, n1, e1, n2, e2, 0, b2 - b1).items():
                        v = sp.expand(v.xreplace({Hqq: -1})*(-pp)**ee_*(-1)**nq)
                        js = 1 + e1 + e2
                        tgt = acc if tot == order else accl.setdefault(tot, {})
                        tgt.setdefault(js, {})
                        outer_acc(tgt[js], v, nq, jo)
        val = {}
        for js, a_ in acc.items():
            f, r_ = outer_eval(a_)
            for jo, v in f.items(): val[(jo, js)] = v
            assert all(sp.expand(x) == 0 for x in r_.values()), r_
        low = {}
        for tot, D_ in accl.items():
            for js, a_ in D_.items():
                f, _ = outer_eval(a_)
                for jo, v in f.items():
                    if sp.expand(v) != 0: low[(tot, jo, js)] = v
        result[al] = (val, low)
    return result


# ------------------------------------------------------------------ direct one-loop d-dim at p (no site)
def direct_one_g(terms, exm):
    """terms in the graph basis with k the only loop momentum; returns {jsoft: value}, value the coefficient
    of (-p^2)^{-jsoft eps} (pp powers kept)."""
    out = {}
    for T0, e in split_ex(terms, exm):
        sub = {_sym('kk'): rr, _sym('kp'): rp, _sym('Hkk'): Hrr}
        num = sp.expand(T0.c*T0.num.xreplace(sub))
        soft = {}
        for m, pw, ee in lines_of(T0, e, exm):
            ck, cl, cp = m
            assert cl == 0 and abs(ck) == 1
            if ck < 0: cp = -cp
            o = soft.setdefault(cp, [0, 0]); o[0] += pw; o[1] += ee
        bs = sorted(soft)
        if len(bs) == 1: continue
        b1, b2 = bs
        (n1, e1), (n2, e2) = soft[b1], soft[b2]
        num = sp.expand(num.xreplace({rr: rr - 2*b1*rp + b1*b1*pp, rp: rp - b1*pp}))
        for ee_, v in bubble_g(num, n1, e1, n2, e2, 0, b2 - b1).items():
            js = 1 + e1 + e2
            out[js] = trunc(out.get(js, 0) + v*(-pp)**ee_)
    return out


# ------------------------------------------------------------------ lemma and logs
def lemma(cdict, weights='rule'):
    """-sum_j c_j/(1+j) (rule) or -sum_j c_j (literal), times e^{eps gE}/Gamma(1-eps)."""
    s = 0
    for j, c in cdict.items():
        w = sp.Rational(1, 1 + j) if weights == 'rule' else 1
        s += -w*c
    return mul(NORM, subs_norm(s))

def with_L(e, js):
    """multiply by (-p^2)^{-js eps} = exp(-js eps L)."""
    ex = sum((-js*eps*Lp)**k/sp.factorial(k) for k in range(0, EO + 4))
    return trunc(sp.expand(trunc(e)*ex))

def fin(e, n=0):
    """truncate to eps^n and collect."""
    e = sp.expand(e)
    return sp.expand(sum(e.coeff(eps, k)*eps**k for k in range(-6, n + 1)))

def nice(e, n=0):
    e = fin(e, n)
    return sp.collect(e, [eps, Lp], sp.factor)

def z4red(e):
    return sp.expand(sp.sympify(e).subs(z4, sp.Rational(2, 5)*z2**2))

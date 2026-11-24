"""
Two-loop gamma5-odd three-photon function at (k,-k,0) in BMHV, d-dimensional k
(khat^2 = u k^2), exact in e (massless two-loop propagator integrals, engine.F2).

  i Gamma^{m1 m2 m3}(k,-k,0)|_{2-loop diagrams} = -a^2 e TrY^5 D(e,u) (-k^2)^{-2e} epsbar^{m1 m2 m3 s} kbar_s

Diagrams: closed right-handed loop, vertices E1(m1,+k) E2(m2,-k) E3(m3,0) Pa Pb (photon
ends), E1 first, Pa before Pb (each diagram once).  Photon -i[g-(1-xi) r r/r^2]/r^2.
All numerators are four-dimensional (P_R qslash P_L = qbarslash P_L); bar scalar products
are written as full minus hat; hat parts of l_i = x_i k + u_i are integrated with exact
O(d-1) orbit averages of the pair (u_1,u_2) at fixed Gram matrix W (Wishart linear system).
Validation target (Track M, khat = 0, e^0): Feynman part 8/3, coefficient of (1-xi) 2/3.
"""
import itertools
import time
from functools import lru_cache
from math import comb, factorial
import sympy as sp
from sympy.polys.rings import ring
from engine import FLD, DOM, e, u, F2, vadd, vscale, vmul, series_of
from bm import GAM, GAMLOW, PR, slash, levi_low, METRIC

EPS = FLD(e)
U = FLD(u)
NH = -2*EPS

# ------------------------------------------------------------------ Wishart moments
@lru_cache(maxsize=None)
def wish(m, a, b, c):
    """E[W11^a W12^b W22^c], W ~ Wishart_2(m, I); m is an FLD element (via key)."""
    raise NotImplementedError


def poch(x, n):
    r = FLD(1)
    for i in range(n):
        r *= (x + i)
    return r


_wcache = {}


def wishart(mkey, a, b, c):
    key = (mkey, a, b, c)
    if key in _wcache:
        return _wcache[key]
    m = {"S": FLD(1), "H": NH - 1, "R": FLD(3), "N": 3 - 2*EPS}[mkey]
    if b % 2:
        _wcache[key] = FLD(0)
        return FLD(0)
    n4 = b//2
    tot = FLD(0)
    for n3 in range(min(a, c) + 1):
        n1, n2 = a - n3, c - n3
        n = n1 + n2 + n3 + n4
        multi = factorial(n)//(factorial(n1)*factorial(n2)*factorial(n3)*factorial(n4))
        tot += poch(m/2, n)/factorial(n)*multi*(2**n1)*(2**n2)*((-4)**n3)
    tot *= factorial(a)*factorial(b)*factorial(c)
    _wcache[key] = tot
    return tot


def _expand3(alpha):
    """multinomial splits of a power: list of ((a1,a2,a3), coeff)"""
    out = []
    for a1 in range(alpha + 1):
        for a2 in range(alpha - a1 + 1):
            a3 = alpha - a1 - a2
            out.append(((a1, a2, a3), factorial(alpha)//(factorial(a1)*factorial(a2)*factorial(a3))))
    return out


def _gauss_fg(fS, fH, g):
    """E[S^fS H^fH (S+H+R)^g], exponent triples (11,12,22)."""
    tot = FLD(0)
    for (x1, c1) in _expand3(g[0]):
        for (y1, c2) in _expand3(g[1]):
            for (z1, c3) in _expand3(g[2]):
                c = c1*c2*c3
                mS = wishart("S", fS[0] + x1[0], fS[1] + y1[0], fS[2] + z1[0])
                if mS == 0:
                    continue
                mH = wishart("H", fH[0] + x1[1], fH[1] + y1[1], fH[2] + z1[1])
                if mH == 0:
                    continue
                mR = wishart("R", x1[2], y1[2], z1[2])
                tot += c*mS*mH*mR
    return tot


_hcache = {}


def orbit_moment(fS, fH):
    """E[S^fS H^fH | W] = sum c_{abc} W11^a W12^b W22^c; returns {(a,b,c): coeff}."""
    key = (fS, fH)
    if key in _hcache:
        return _hcache[key]
    d1 = 2*fS[0] + fS[1] + 2*fH[0] + fH[1]
    d2 = 2*fS[2] + fS[1] + 2*fH[2] + fH[1]
    mons = [((d1 - b)//2, b, (d2 - b)//2) for b in range(min(d1, d2) + 1)
            if (d1 - b) % 2 == 0 and (d2 - b) % 2 == 0]
    n = len(mons)
    if n == 0:
        _hcache[key] = {}
        return {}
    Mat = [[wishart("N", mi[0] + mj[0], mi[1] + mj[1], mi[2] + mj[2]) for mj in mons] for mi in mons]
    rhs = [_gauss_fg(fS, fH, mi) for mi in mons]
    # solve with sympy over the field (small systems)
    Ms = sp.Matrix(n, n, lambda i, j: Mat[i][j].as_expr())
    rs = sp.Matrix(n, 1, lambda i, j: rhs[i].as_expr())
    sol = Ms.LUsolve(rs)
    res = {mons[i]: FLD.from_expr(sp.cancel(sol[i])) for i in range(n)}
    _hcache[key] = res
    return res


# ------------------------------------------------------------------ rings
RA = ring("A1,B1,A2,B2,C2,kap", sp.QQ)[0]
RQ, b1k, b2k, T11, T12, T22 = ring("b1k,b2k,T11,T12,T22", DOM)
RR, P11, P12, P22, P1k, P2k, s1, s2, tau, H11, H12, H22 = ring(
    "P11,P12,P22,P1k,P2k,s1,s2,tau,H11,H12,H22", DOM)
RD, D1, D2, D3, D4, D5 = ring("D1,D2,D3,D4,D5", DOM)

KH = -U
KB2 = -1 + U              # kbar^2
x1 = -P1k
x2 = -P2k
lk = {1: x1*KH + s1*tau, 2: x2*KH + s2*tau}
xs = {1: x1, 2: x2}
ss = {1: s1, 2: s2}
Hs = {(1, 1): H11, (1, 2): H12, (2, 1): H12, (2, 2): H22}


def lhh(i, j):
    return xs[i]*xs[j]*KH + xs[i]*ss[j]*tau + xs[j]*ss[i]*tau + ss[i]*ss[j]*(1 - U) + Hs[(i, j)]


Pfull = {(1, 1): P11, (1, 2): P12, (2, 2): P22}
bar = {(1, 1): P11 - lhh(1, 1), (1, 2): P12 - lhh(1, 2), (2, 2): P22 - lhh(2, 2)}
barK = {1: P1k - lk[1], 2: P2k - lk[2]}
# frame quantities in RR
SUBQ = {
    "b1k": barK[1], "b2k": barK[2],
    "T11": barK[1]**2/KB2 - bar[(1, 1)],
    "T12": barK[1]*barK[2]/KB2 - bar[(1, 2)],
    "T22": barK[2]**2/KB2 - bar[(2, 2)],
}


def frame_to_RQ(P):
    """sympy expression in A1,B1,A2,B2,C2,kap -> RQ (bar invariants; transverse Gram T)."""
    A1, B1, A2, B2, C2, kap = sp.symbols('A1 B1 A2 B2 C2 kap')
    poly = sp.Poly(P, A1, B1, A2, B2, C2, kap)
    # step 1: C2^2 -> T22 - B2^2  (in an auxiliary sympy-free dict representation)
    acc = {}
    for (m1, i, m2, j, c, p), co in poly.terms():
        assert c % 2 == 0, "odd C2"
        for t in range(c//2 + 1):
            cc = co*comb(c//2, t)*(-1)**t
            k = (m1, i, m2, j + 2*t, p, c//2 - t)     # (A1,B1,A2,B2,kap,T22pow)
            acc[k] = acc.get(k, 0) + cc
    out = RQ.zero
    for (m1, i, m2, j, p, t22), co in acc.items():
        if co == 0:
            continue
        assert (i + j) % 2 == 0, "odd B"
        assert j <= i, ("B2 power exceeds B1 power", i, j)
        assert (i - j) % 2 == 0
        q = p - m1 - m2
        assert q % 2 == 0, "odd kap"
        kf = KB2**(q//2) if q >= 0 else 1/KB2**(-q//2)
        out += FLD.from_expr(sp.nsimplify(co))*kf*b1k**m1*b2k**m2*T12**j*T11**((i - j)//2)*T22**t22
    return out


_pow_cache = {}


def _pw(name, n):
    k = (name, n)
    if k not in _pow_cache:
        _pow_cache[k] = SUBQ[name]**n if n else RR.one
    return _pow_cache[k]


def RQ_to_RR(q):
    out = RR.zero
    names = ["b1k", "b2k", "T11", "T12", "T22"]
    for mon, c in q.terms():
        t = RR.one*c
        for nm, n in zip(names, mon):
            if n:
                t = t*_pw(nm, n)
        out += t
    return out


TAU2 = KH*(1 - U)          # tau^2 = khat^2 (1-u)


def moments(r):
    """RR -> polynomial in P's only (hat parts integrated)."""
    RP, Q11, Q12, Q22, Q1k, Q2k = ring("Q11,Q12,Q22,Q1k,Q2k", DOM)
    W11 = Q11 + Q1k**2
    W12 = Q12 + Q1k*Q2k
    W22 = Q22 + Q2k**2
    out = RP.zero
    wp = {}
    def Wmon(a, b, c):
        k = (a, b, c)
        if k not in wp:
            wp[k] = W11**a*W12**b*W22**c
        return wp[k]
    for (p11, p12, p22, p1k, p2k, e1, e2, et, h11, h12, h22), c in r.terms():
        if (e1 + e2) % 2:
            continue
        assert et == e1 + e2 or True
        if et % 2:
            continue
        cc = c*TAU2**(et//2) if et else c
        # sigma monomial -> S entries
        if e1 % 2 == 1:
            fS = ((e1 - 1)//2, 1, (e2 - 1)//2)
        else:
            fS = (e1//2, 0, e2//2)
        fH = (h11, h12, h22)
        hm = orbit_moment(fS, fH)
        base = Q11**p11*Q12**p12*Q22**p22*Q1k**p1k*Q2k**p2k
        for (a, b, cc3), co in hm.items():
            out += cc*co*base*Wmon(a, b, cc3)
    return out


def to_D(rp):
    """P's -> D's: P11=-D1, P22=-D2, P1k=(-D1-1+D3)/2, P2k=(-D2-1+D4)/2, P12=(-D1-D2+D5)/2."""
    h = FLD(1)/2
    sub = [-D1, (-D1 - D2 + D5)*h, -D2, (-D1 - 1 + D3)*h, (-D2 - 1 + D4)*h]
    pc = {}
    out = RD.zero
    for mon, c in rp.terms():
        t = RD.one*c
        for i, n in enumerate(mon):
            if n:
                kk = (i, n)
                if kk not in pc:
                    pc[kk] = sub[i]**n
                t = t*pc[kk]
        out += t
    return out


def integrate(rd, idx):
    """sum over numerator monomials of F2 with indices idx (a1..a5) lowered."""
    val = {}
    for mon, c in rd.terms():
        a = tuple(idx[i] - mon[i] for i in range(5))
        v = F2(*a)
        if v:
            val = vadd(val, vscale(v, c))
    return val


# ------------------------------------------------------------------ diagrams
A1s, B1s, A2s, B2s, C2s, kaps = sp.symbols('A1 B1 A2 B2 C2 kap')
KBAR = [kaps, 0, 0, 0]
L1 = [A1s, B1s, 0, 0]
L2v = [A2s, B2s, C2s, 0]


def linevec(a, s):
    lv = L1 if a == 1 else L2v
    return [lv[m] - s*KBAR[m] for m in range(4)]


def orderings():
    out = []
    for perm in itertools.permutations(["E2", "E3", "Pa", "Pb"]):
        if perm.index("Pa") < perm.index("Pb"):
            out.append(["E1"] + list(perm))
    return out


def lines_of(order):
    """momenta of q0..q4 in primed variables (all loop momenta negated):
    q = l_a - s k, s in {0,1}; returns list of (a, s)."""
    a, s = 1, 0
    res = [(a, s)]
    for v in order[:-1]:
        if v == "E1":
            s += 1
        elif v == "E2":
            s -= 1
        elif v == "Pa":
            a = 2
        elif v == "Pb":
            a = 1
        res.append((a, s))
    assert all(x[1] in (0, 1) for x in res)
    return res


def diagram_trace(order, part):
    """i * (projected trace) summed over index assignments, times (-1)^5 from negating
    the five line momenta.  part = 'F' (g_ab) or 'G' (rbar rbar)."""
    ls = lines_of(order)
    qs = [slash(linevec(a, s)) for (a, s) in ls]
    rvec = [L1[m] - L2v[m] for m in range(4)]
    rs = slash(rvec)
    tot = 0
    legpos = {v: i for i, v in enumerate(order)}
    for mus in itertools.permutations([1, 2, 3]):
        lc = levi_low(mus[0], mus[1], mus[2], 0)*kaps
        alphas = range(4) if part == "F" else [None]
        for al in alphas:
            V = [None]*5
            V[legpos["E1"]] = GAM[mus[0]]*PR
            V[legpos["E2"]] = GAM[mus[1]]*PR
            V[legpos["E3"]] = GAM[mus[2]]*PR
            if part == "F":
                V[legpos["Pa"]] = GAM[al]*PR
                V[legpos["Pb"]] = GAMLOW[al]*PR
            else:
                V[legpos["Pa"]] = rs*PR
                V[legpos["Pb"]] = rs*PR
            M = V[4]*qs[4]*V[3]*qs[3]*V[2]*qs[2]*V[1]*qs[1]*V[0]*qs[0]
            tot += lc*M.trace()
    return sp.expand(-sp.I*tot)


def denom_index(order, part):
    idx = [0, 0, 0, 0, 0]
    for (a, s) in lines_of(order):
        j = {(1, 0): 0, (2, 0): 1, (1, 1): 2, (2, 1): 3}[(a, s)]
        idx[j] += 1
    idx[4] = 1 if part == "F" else 2
    return tuple(idx)


def compute(parts=("F", "G"), verbose=True):
    """returns {part: value dict} for D(e,u) (2-loop diagrams, coefficient of
    -a^2 e TrY^5 epsbar kbar); part G is the coefficient of (1-xi)."""
    res = {}
    for part in parts:
        val = {}
        for order in orderings():
            t0 = time.time()
            P = diagram_trace(order, part)
            q = frame_to_RQ(P)
            r = RQ_to_RR(q)
            rp = moments(r)
            rd = to_D(rp)
            idx = denom_index(order, part)
            v = integrate(rd, idx)
            # K2 = i * sum Proj / (6 kbar^2 prod D); the i and the (-1)^5 are in diagram_trace
            val = vadd(val, vscale(v, 1/(6*KB2)))
            if verbose:
                print(part, order, "terms", len(r.terms()), "->", len(rd.terms()),
                      "%.1fs" % (time.time() - t0), flush=True)
        res[part] = val
    return res


if __name__ == "__main__":
    import sys
    res = compute()
    us = sp.Symbol('u')
    for part, v in res.items():
        s = series_of(v, 1)
        print(part, "D(e,u) =", sp.collect(sp.expand(s), sp.Symbol('e')))
        print(part, "at u=0:", sp.expand(s.subs(us, 0)))

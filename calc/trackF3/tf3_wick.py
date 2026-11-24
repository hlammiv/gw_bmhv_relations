"""Track F3: exact transverse matrix elements of theory B by coherent-state Wick contraction (written from scratch).

Transverse space: n oscillators a_j and n fermionic modes psi_j (forms),
    DD = sqrt(2w) (psi^dag.a + psi.a^dag),  H = DD^2 = 2w (N_B + N_F),  c_j = psi_j^dag - psi_j,
    E(v) = exp(i khat.xhat) = exp(i v.(a + a^dag)),  v = khat / sqrt(2w)   ("kappa units").
A chain is a product of elements, written left to right:
    ('E', vec)            displacement E(v); vec is a dict over the abstract vectors 'l' (loop, ell = lhat/sqrt(2w)) and
                          'k' (external, kap = khat_e/sqrt(2w)), e.g. {'l': -1}
    ('H', uB, uF)         evolution: a^dag -> uB a^dag, psi^dag -> uF psi^dag  (e^{-tH}: uB = uF = e^{-2wt};
                          (-1)^F: uB = 1, uF = -1)
    ('op', kind, idx)     kind in 'a', 'ad', 'p', 'pd'; idx = ('n', name) (summed index) or ('v', vec) (contracted with vec)
<0| chain |0> = W0 * sum over Wick contractions, where W0 = exp(logW) is the displaced-Gaussian amplitude, every
uncontracted boson operator takes its classical value (a: ket value z, a^dag: bra value w), every contraction
a(left) a^dag(right) or psi(left) psi^dag(right) gives delta times the product of uB (uF) between them, and all
fermion operators must be contracted (signed).  Index loops give n.  Checked against explicit matrices in c1.
The loop integral over lhat in n dimensions is Gaussian: gauss_average() returns
    (4pi)^(n/2) sig^(n/2) int d^n lhat/(2pi)^n e^{-s lhat^2} <0|chain|0>,      sig = s + (1 - prod u)/2w,
as a sympy expression in the symbols below.
"""
import itertools
from functools import reduce
import sympy as sy

n, w, kk, sig, s = sy.symbols('n w kk sig s', real=True)   # kk = kap.kap = khat_e^2/(2w)
ll, lk = sy.symbols('ll lk', real=True)                     # ell.ell, ell.kap  (before the Gaussian average)
I = sy.I
DOT = {('l', 'l'): ll, ('l', 'k'): lk, ('k', 'l'): lk, ('k', 'k'): kk}


def vdot(v1, v2):
    return sy.expand(sum(c1 * c2 * DOT[(a, b)] for a, c1 in v1.items() for b, c2 in v2.items()))


def vadd(v1, v2, c=1):
    out = dict(v1)
    for a, x in v2.items():
        out[a] = sy.expand(out.get(a, 0) + c * x)
    return {a: x for a, x in out.items() if x != 0}


def vscale(v, c):
    return {a: sy.expand(c * x) for a, x in v.items() if sy.expand(c * x) != 0}


# ----------------------------------------------------------------------------------------------------------------
# operator building blocks: a "factor" is a list of (coeff, [elements]); a chain is a list of factors (product)
_cnt = itertools.count()
def fresh():
    return ('n', f'j{next(_cnt)}')

def E(vec):          return [(1, [('E', vec)])]
def Hev(u):          return [(1, [('H', u, u)])]
def parity():        return [(1, [('H', 1, -1)])]
def one():           return [(1, [])]
def op(kind, idx):   return [(1, [('op', kind, idx)])]

def c(idx):
    """c_idx = psi^dag - psi"""
    return [(1, [('op', 'pd', idx)]), (-1, [('op', 'p', idx)])]

def DD():
    j = fresh()
    r = sy.sqrt(2 * w)
    return [(r, [('op', 'pd', j), ('op', 'a', j)]), (r, [('op', 'p', j), ('op', 'ad', j)])]

def lin(*terms):
    """linear combination of factors: lin((c1, F1), (c2, F2), ...)"""
    out = []
    for cf, F in terms:
        out += [(cf * x, els) for x, els in F]
    return out

def expand_chain(factors):
    terms = [(1, [])]
    for F in factors:
        terms = [(c1 * c2, e1 + e2) for c1, e1 in terms for c2, e2 in F if c1 * c2 != 0]
    return terms


# ----------------------------------------------------------------------------------------------------------------
def _contract_indices(facs):
    """facs: list of (slot, slot) with slot = ('n', name) or ('v', vec). Returns sympy scalar."""
    facs = list(facs)
    coef = sy.Integer(1)
    while True:
        # find a named index
        pos = None
        for i, (x, y) in enumerate(facs):
            if x[0] == 'n' or y[0] == 'n':
                pos = i; break
        if pos is None:
            break
        x, y = facs.pop(pos)
        if x[0] != 'n':
            x, y = y, x
        name = x[1]
        if y == x:                      # delta_jj
            coef *= n; continue
        # find partner occurrence
        for i2, (x2, y2) in enumerate(facs):
            if x2 == x:
                facs[i2] = (y, y2); break
            if y2 == x:
                facs[i2] = (x2, y); break
        else:
            raise ValueError('index %s appears once' % name)
    for x, y in facs:
        coef *= vdot(x[1], y[1])
    return sy.expand(coef)


def wick_chain(els):
    """<0| els |0> / W0 (sympy, in ll, lk, kk, n, symbols in H elements), and logW."""
    N = len(els)
    # ket values (right -> left)
    z = {}; logW = sy.Integer(0); ketval = {}
    for i in range(N - 1, -1, -1):
        e = els[i]
        if e[0] == 'E':
            v = e[1]
            logW += -vdot(v, v) / 2 + I * vdot(v, z)
            z = vadd(z, vscale(v, I))
        elif e[0] == 'H':
            z = vscale(z, e[1])
        elif e[1] == 'a':
            ketval[i] = z
    wv = {}; braval = {}
    for i in range(N):
        e = els[i]
        if e[0] == 'E':
            wv = vadd(wv, vscale(e[1], I))
        elif e[0] == 'H':
            wv = vscale(wv, e[1])
        elif e[1] == 'ad':
            braval[i] = wv
    def uprod(i, j, which):
        return reduce(lambda x, y: x * y, [els[m][which] for m in range(i + 1, j) if els[m][0] == 'H'], sy.Integer(1))
    bos = [i for i, e in enumerate(els) if e[0] == 'op' and e[1] in ('a', 'ad')]
    fer = [i for i, e in enumerate(els) if e[0] == 'op' and e[1] in ('p', 'pd')]
    # fermion pairings (all contracted)
    def fpairings(lst):
        if not lst:
            yield 1, []
            return
        first = lst[0]
        for k in range(1, len(lst)):
            sgn = (-1) ** (k - 1)
            rest = lst[1:k] + lst[k + 1:]
            for s2, pr in fpairings(rest):
                yield sgn * s2, [(first, lst[k])] + pr
    total = sy.Integer(0)
    if len(fer) % 2:
        return total, logW
    fsum = []
    for sgn, prs in fpairings(fer):
        ok = all(els[i][1] == 'p' and els[j][1] == 'pd' for i, j in prs)
        if not ok:
            continue
        cf = sgn * reduce(lambda x, y: x * y, [uprod(i, j, 2) for i, j in prs], sy.Integer(1))
        fsum.append((cf, [(els[i][2], els[j][2]) for i, j in prs]))
    if not fsum:
        return total, logW
    # boson: partial matchings a(left) - ad(right)
    def bmatch(lst):
        if not lst:
            yield 1, [], []
            return
        first = lst[0]; rest = lst[1:]
        # first uncontracted
        for cf, prs, unc in bmatch(rest):
            yield cf, prs, [first] + unc
        if els[first][1] == 'a':
            for k, j in enumerate(rest):
                if els[j][1] == 'ad':
                    rest2 = rest[:k] + rest[k + 1:]
                    for cf, prs, unc in bmatch(rest2):
                        yield cf * uprod(first, j, 1), [(first, j)] + prs, unc
    for bcf, bprs, bunc in bmatch(bos):
        bf = [(els[i][2], els[j][2]) for i, j in bprs]
        for i in bunc:
            val = ketval[i] if els[i][1] == 'a' else braval[i]
            if not val:
                bf = None; break
            bf.append((els[i][2], ('v', val)))
        if bf is None:
            continue
        for fcf, ff in fsum:
            total += bcf * fcf * _contract_indices(bf + ff)
    return sy.expand(total), sy.expand(logW)


def chain_value(factors):
    """sum over expanded terms: returns list of (poly, logW) grouped by logW"""
    groups = {}
    for cf, els in expand_chain(factors):
        val, logW = wick_chain(els)
        if val != 0:
            groups[logW] = sy.expand(groups.get(logW, 0) + cf * val)
    return groups


# ----------------------------------------------------------------------------------------------------------------
def _dfact(m):   # (m)!! for odd m >= -1
    r = 1
    while m > 1:
        r *= m; m -= 2
    return r


def gauss_average(groups, photon_s=True, extra_poly=1):
    """(4pi)^(n/2) sig^(n/2) int d^n lhat/(2pi)^n e^{-s lhat^2} <0|chain|0>; extra_poly multiplies the polynomial
    (e.g. ll from the gauge part).  Result in terms of sig (A = 2 w sig), kk, n and the H-symbols."""
    A_ = sy.Symbol('A_'); out = sy.Integer(0)
    for logW, poly in groups.items():
        logW = sy.expand(logW)
        a0 = -logW.coeff(ll); b0 = logW.coeff(lk); c0 = sy.expand(logW - logW.coeff(ll) * ll - b0 * lk)
        assert sy.expand(c0.diff(ll)) == 0 and sy.expand(c0.diff(lk)) == 0
        Atot = a0 + 2 * w * s if photon_s else a0
        bb = b0 / (2 * A_)                  # shift ell = bb kap + y
        P = sy.Poly(sy.expand(poly * extra_poly), ll, lk)
        y2, yk = sy.symbols('y2 yk')
        res = sy.Integer(0)
        for (i, j), cf in P.terms():
            # ll = bb^2 kk + 2 bb yk + y2 ;  lk = bb kk + yk
            term = sy.expand((bb**2 * kk + 2 * bb * yk + y2)**i * (bb * kk + yk)**j)
            Q = sy.Poly(term, y2, yk)
            for (aa, m), c2 in Q.terms():
                if m % 2:
                    continue
                cc = m // 2
                mom = sum(sy.binomial(aa, jj) * _dfact(2 * cc + 2 * jj - 1) *
                          reduce(lambda x, y: x * y, [(n - 1 + 2 * ii) for ii in range(aa - jj)], sy.Integer(1))
                          for jj in range(aa + 1))
                res += cf * c2 * mom * kk**cc / (2 * A_)**(aa + cc)
        expo = c0 + b0**2 * kk / (4 * A_)
        res = sy.expand(res.subs(A_, 2 * w * sig), power_exp=False)
        res = res * sy.exp(sy.factor(sy.expand(expo.subs(A_, 2 * w * sig))))
        out += res
    return out

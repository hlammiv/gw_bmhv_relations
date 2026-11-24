"""Track J4d: one-loop-by-one-loop engine for the three-loop test of the subtracted mode rule (B9, J4).

Scope: Ward-violation graphs (and their forest counterterm graphs) in which every loop, integrated innermost
first, has at most two distinct propagator momenta ("insertion type"): bubble chains, rainbows, and (at p = 0,
i.e. in the hard region of the rule) crossed graphs, with one-loop photon self-energy insertions.  Every loop
is then a Gamma-function expression.

Conventions (as calc/trackJ4c, calc/refJ4): Minkowski, d = 4 - 2 ep, measure e^{ep gE} d^dk/(i pi^{d/2}) per
loop (loop factor i), vertex i gbar^a, fermion i vbar-slash/v^2, photon -i[gbar - (1-xi) vbar vbar/v^2]/v^2,
closed right-handed loop -1/2 tr4 (P_R), Ward insertion on a fermion line v: -i vhat^2 gbar^mu/(v^2)^2.
BMHV right-handed numerators are four-dimensional, so every numerator is a polynomial in BAR dot products;
hat momenta enter through the d-dim denominators and through vhat^2 = v^2 - vbar^2 (direct) or
vhat^2 = -mu^2 = -s (rule, outer loop).  Projections P1 = tr[gbar_mu X^mu]/(16 i) = x + y/4,
P2 = tr[pbar-slash p_mu X^mu]/(4 i pbar^2) = x + y.

Data: integrand = dict  (eg, gk, dens) -> {mono: LS}
  eg    number of e^{ep gE} factors,  gk  tuple (k, n): prod Gamma(1 + k ep)^n,
  dens  tuple (momentum, n, j): prod (-M^2)^{-(n + j ep)}, momentum = integer tuple over the basis,
  mono  exponent tuple over the bar dot products of the basis (i <= j),
  LS    truncated Laurent series in ep with Gaussian-rational coefficients (powers <= NORD).
xi is a number in every run (general xi by interpolation in the drivers).  The truncation order NORD is checked
by re-running with a larger value.

One-loop step: two distinct denominators (-(v+R1)^2)^{-a}, (-(v+R2)^2)^{-b}; Feynman parameter x (y = 1-x),
v = w - y R1 - x R2, isotropic average of bar monomials in d = 4 + n dimensions,
  < prod_{i=1}^{2a'} (wbar.u_i) (wbar^2)^{a2} > = (w^2)^A (A+1)!/(2^{a'} (a'+1)!) / (d/2)_A  sum_pairings prod u.u,
A = a' + a2 (4-dim sphere average times the radial ratio Gamma(2+A)Gamma(d/2)/(Gamma(2)Gamma(d/2+A))), then
  int (w^2)^A/(-w^2 + D)^N = (-1)^A Gamma(A + d/2) Gamma(N - A - d/2)/(Gamma(d/2) Gamma(N)) D^{d/2 + A - N},
and a Beta function in x; Gamma(A + d/2)/(Gamma(d/2)(d/2)_A) = 1 cancels identically.
"""
import os, sys, subprocess, itertools, functools, re
from collections import defaultdict
import sympy as sp
from sympy import QQ_I

HERE = os.path.dirname(os.path.abspath(__file__))
FW = os.path.join(HERE, 'fw')
FORM = os.path.expanduser('~/opt/form/bin/form')
HDR = open(os.path.join(HERE, '..', 'trackM4', 'form_hdr.txt')).read().strip()
NORD = int(os.environ.get('J4D_NORD', '6'))

ep, xi, dl = sp.symbols('ep xi delta')
gE, Lp = sp.symbols('gE L')                  # Euler gamma, L = ln(-p^2)
ZS = {k: sp.Symbol('z%d' % k) for k in range(2, 14)}
I = sp.I
Q0, Q1, QI = QQ_I(0), QQ_I(1), QQ_I(0, 1)


def qq(x):
    """sympy number / int -> QQ_I."""
    if isinstance(x, type(Q0)): return x
    return QQ_I.from_sympy(sp.nsimplify(sp.sympify(x)))


# ------------------------------------------------------------------ truncated Laurent series
class LS:
    __slots__ = ('c',)
    def __init__(self, c=None):
        self.c = c if c is not None else {}
    @staticmethod
    def const(x):
        x = qq(x)
        return LS({0: x}) if x != Q0 else LS()
    @staticmethod
    def from_sympy(e):
        e = sp.expand(sp.sympify(e))
        out = {}
        for t in sp.Add.make_args(e):
            if t == 0: continue
            k = _edeg(t)
            co = t/ep**k
            if co.has(ep): raise ValueError('from_sympy: %s' % t)
            if k <= NORD:
                out[k] = out.get(k, Q0) + qq(co)
        return LS({k: v for k, v in out.items() if v != Q0})
    def __add__(self, o):
        c = dict(self.c)
        for k, v in o.c.items():
            s = c.get(k, Q0) + v
            if s == Q0: c.pop(k, None)
            else: c[k] = s
        return LS(c)
    def __neg__(self):
        return LS({k: -v for k, v in self.c.items()})
    def __sub__(self, o):
        return self + (-o)
    def __mul__(self, o):
        if not isinstance(o, LS):
            o = qq(o)
            if o == Q0: return LS()
            return LS({k: v*o for k, v in self.c.items()})
        c = {}
        for k1, v1 in self.c.items():
            for k2, v2 in o.c.items():
                k = k1 + k2
                if k > NORD: continue
                c[k] = c.get(k, Q0) + v1*v2
        return LS({k: v for k, v in c.items() if v != Q0})
    __rmul__ = __mul__
    def iszero(self):
        return not self.c
    def low(self):
        return min(self.c) if self.c else None
    def to_sympy(self):
        return sp.Add(*[QQ_I.to_sympy(v)*ep**k for k, v in self.c.items()])


def ls_lin(i, k, power):
    """(i + k ep)^power as LS (power = +-1)."""
    if power == 1:
        return LS({kk: v for kk, v in ((0, qq(i)), (1, qq(k))) if v != Q0})
    if i == 0:
        return LS({-1: qq(sp.Rational(1, k))})
    c = {}
    r = qq(sp.Rational(1, i)); f = qq(sp.Rational(-k, i))
    term = r
    for m in range(0, NORD + 8):
        if m <= NORD: c[m] = term
        term = term*f
    return LS(c)


@functools.lru_cache(maxsize=None)
def gconv(n, k):
    """Gamma(n + k ep) = LS * Gamma(1 + k ep)  (k != 0); k == 0: factorial (n >= 1). returns (LS, k or None)."""
    if k == 0:
        if n >= 1: return LS.const(sp.factorial(n - 1)), None
        raise ZeroDivisionError('Gamma(%d) pole' % n)
    r = LS.const(1)
    if n >= 1:
        for i in range(1, n): r = r*ls_lin(i, k, 1)
    else:
        for i in range(n, 1): r = r*ls_lin(i, k, -1)
    return r, k


@functools.lru_cache(maxsize=None)
def ginv(n, k):
    """1/Gamma(n + k ep) = LS / Gamma(1 + k ep)."""
    if k == 0:
        if n >= 1: return LS.const(sp.Rational(1, sp.factorial(n - 1))), None
        raise ZeroDivisionError
    r = LS.const(1)
    if n >= 1:
        for i in range(1, n): r = r*ls_lin(i, k, -1)
    else:
        for i in range(n, 1): r = r*ls_lin(i, k, 1)
    return r, k


@functools.lru_cache(maxsize=None)
def gam_factor(num, den):
    rat = LS.const(1); gk = []
    for (n, k) in num:
        r, kk = gconv(n, k); rat = rat*r
        if kk is not None: gk.append((kk, 1))
    for (n, k) in den:
        r, kk = ginv(n, k); rat = rat*r
        if kk is not None: gk.append((kk, -1))
    return rat, tuple(gk)


def merge_gk(*gks):
    g = defaultdict(int)
    for gg in gks:
        for k, n in gg: g[k] += n
    return tuple(sorted((k, n) for k, n in g.items() if n != 0))


# ------------------------------------------------------------------ basis and dots
class Basis:
    def __init__(self, names):
        self.names = list(names)
        self.n = len(names)
        self.pairs = [(i, j) for i in range(self.n) for j in range(i, self.n)]
        self.pidx = {p: a for a, p in enumerate(self.pairs)}
        self.np = len(self.pairs)
    def e(self, i):
        return tuple(1 if j == i else 0 for j in range(self.n))
    def idx(self, nm):
        return self.names.index(nm)
    def dname(self, i, j):
        a, b = sorted([self.names[i], self.names[j]])
        return 'DD' + a + 'X' + b
    def pi(self, i, j):
        return self.pidx[(min(i, j), max(i, j))]
    def unit(self, i, j, e=1):
        m = [0]*self.np; m[self.pi(i, j)] = e; return tuple(m)
    def zero(self):
        return (0,)*self.np


def norm_mom(M):
    for c in M:
        if c != 0:
            return tuple(M) if c > 0 else tuple(-x for x in M)
    raise ValueError('zero momentum')


def mkdens(dens):
    dd = defaultdict(lambda: [0, 0])
    for M, n, j in dens:
        M = norm_mom(M)
        dd[M][0] += n; dd[M][1] += j
    return tuple(sorted((M, v[0], v[1]) for M, v in dd.items() if v != [0, 0]))


def addmono(m1, m2):
    return tuple(a + b for a, b in zip(m1, m2))


def T_add(T, key, mono, c):
    if c.iszero(): return
    d = T.setdefault(key, {})
    if mono in d:
        s = d[mono] + c
        if s.iszero(): del d[mono]
        else: d[mono] = s
    else:
        d[mono] = c


def T_merge(*Ts):
    out = {}
    for T in Ts:
        for key, d in T.items():
            for mono, c in d.items(): T_add(out, key, mono, c)
    return out


def T_scale(T, c):
    out = {}
    for key, d in T.items():
        for mono, v in d.items(): T_add(out, key, mono, v*c)
    return out


def T_nterms(T):
    return sum(len(d) for d in T.values())


# ------------------------------------------------------------------ pairings (integer polynomials)
@functools.lru_cache(maxsize=None)
def pairsum(ms, nb):
    """ms: sorted tuple of basis indices (with repetition). sum over perfect matchings of prod D(u,u'),
    as dict mono -> int (mono over the pair list of a basis of size nb)."""
    B = Basis(['v%d' % i for i in range(nb)])
    if not ms: return {B.zero(): 1}
    f = ms[0]; rest = ms[1:]
    out = defaultdict(int)
    seen = defaultdict(int)
    for u in rest: seen[u] += 1
    for u, mult in seen.items():
        r = list(rest); r.remove(u)
        sub = pairsum(tuple(r), nb)
        um = B.unit(f, u)
        for mono, c in sub.items():
            out[addmono(mono, um)] += mult*c
    return dict(out)


# ------------------------------------------------------------------ substitution of the loop momentum
@functools.lru_cache(maxsize=None)
def subst_expand(mono, v, R1, R2, nb):
    """Expand the bar monomial `mono` after v -> w - y R1 - x R2.  Returns tuple of
    (Wexps over u != v, a2, ix, jy, other mono, int coefficient)."""
    B = Basis(['v%d' % i for i in range(nb)])
    us = [u for u in range(nb) if u != v]
    W = {u: sp.Symbol('W%d' % u) for u in us}
    Ww, x, y = sp.symbols('Wsq xF yF')
    Dsym = {(i, j): sp.Symbol('P%d_%d' % (i, j)) for (i, j) in B.pairs}
    V0 = [-y*R1[i] - x*R2[i] for i in range(nb)]
    def D(i, j): return Dsym[(min(i, j), max(i, j))]
    expr = sp.Integer(1)
    for a, e in enumerate(mono):
        if not e: continue
        i, j = B.pairs[a]
        if i == v and j == v:
            sub = Ww + 2*sum(V0[u]*W[u] for u in us) + sum(V0[a1]*V0[b1]*D(a1, b1) for a1 in us for b1 in us)
        elif i == v or j == v:
            u = j if i == v else i
            sub = W[u] + sum(V0[a1]*D(a1, u) for a1 in us)
        else:
            sub = D(i, j)
        expr *= sub**e
    gens = [Ww] + [W[u] for u in us] + [x, y] + [Dsym[p] for p in B.pairs]
    P = sp.Poly(sp.expand(expr), *gens)
    out = []
    for m, c in P.terms():
        a2 = m[0]; wex = m[1:1 + len(us)]; ix, jy = m[1 + len(us)], m[2 + len(us)]
        other = tuple(m[3 + len(us):])
        out.append((tuple(wex), a2, ix, jy, other, int(c)))
    return tuple(out)


@functools.lru_cache(maxsize=None)
def loop_factor(n1, j1, n2, j2, A, ix, jy):
    """Gamma(-e) Gamma(b+i+e) Gamma(a+j+e) / (Gamma(a) Gamma(b) Gamma(N+i+j+2e)), e = d/2 + A - N."""
    return gam_factor(
        num=((n1 + n2 - A - 2, j1 + j2 + 1), (2 + A + ix - n1, -1 - j1), (2 + A + jy - n2, -1 - j2)),
        den=((n1, j1), (n2, j2), (4 + 2*A + ix + jy - n1 - n2, -2 - j1 - j2)))


def integrate(T, B, vname):
    v = B.idx(vname); nb = B.n
    us = [u for u in range(nb) if u != v]
    out = {}
    for (eg, gk, dens), num in T.items():
        dv = [(M, n, j) for (M, n, j) in dens if M[v] != 0]
        rest = [(M, n, j) for (M, n, j) in dens if M[v] == 0]
        if len(dv) < 2: continue                      # scaleless
        if len(dv) > 2: raise ValueError('more than two denominators in loop %s: %s' % (vname, dv))
        lines = []
        for (M, n, j) in dv:
            if abs(M[v]) != 1: raise ValueError('coefficient of loop momentum != 1')
            if M[v] == -1: M = tuple(-x for x in M)
            if j == 0 and n <= 0: raise ValueError('non-positive integer power on a loop line: %s' % ((M, n, j),))
            lines.append((M, n, j))
        (M1, n1, j1), (M2, n2, j2) = lines
        R1 = tuple(M1[i] - (1 if i == v else 0) for i in range(nb))
        R2 = tuple(M2[i] - (1 if i == v else 0) for i in range(nb))
        P = tuple(R1[i] - R2[i] for i in range(nb))
        if not any(P): raise ValueError('equal momenta not merged')
        for mono, c in num.items():
            for (wex, a2, ix, jy, other, ic) in subst_expand(mono, v, R1, R2, nb):
                deg = sum(wex)
                if deg % 2: continue
                a1 = deg // 2; A = a1 + a2
                ms = []
                for u, e in zip(us, wex): ms += [u]*e
                ps = pairsum(tuple(ms), nb)
                k0 = sp.factorial(A + 1)/(2**a1*sp.factorial(a1 + 1))*(-1)**A*ic
                rat, gl = loop_factor(n1, j1, n2, j2, A, ix, jy)
                key = (eg + 1, merge_gk(gk, gl), mkdens(rest + [(P, n1 + n2 - A - 2, j1 + j2 + 1)]))
                cc = c*rat*qq(k0)
                for pm, pc in ps.items():
                    T_add(out, key, addmono(other, pm), cc*pc)
    return out


# ------------------------------------------------------------------ eps expansion
def lngamma_series(k, order):
    s = -gE*k*ep
    for m in range(2, order + 1):
        s += (-1)**m*ZS[m]*(k*ep)**m/m
    return s


@functools.lru_cache(maxsize=None)
def expser(eg, gk, logs, nexp):
    ex = eg*gE*ep
    for k, n in gk: ex += n*lngamma_series(k, nexp)
    for (j, ell) in logs: ex += -j*ep*ell
    return sp.expand(sp.series(sp.exp(ex), ep, 0, nexp + 1).removeO())


def _edeg(t):
    for f in sp.Mul.make_args(t):
        if f == ep: return 1
        if f.is_Pow and f.base == ep: return int(f.exp)
    return 0


def trunc_sym(e, order):
    e = sp.expand(e)
    return sp.Add(*[t for t in sp.Add.make_args(e) if _edeg(t) <= order])


def expand_ls(c, eg, gk, logs, order, extra=None):
    """sympy Laurent polynomial of (LS c) * extra * prod Gamma(1+k ep)^n e^{eg gE ep} e^{-ep sum j ell}, to
    ep^order.  extra: optional sympy Laurent polynomial (lowest power read off)."""
    lo = c.low()
    if lo is None: return sp.Integer(0)
    lo2 = 0
    if extra is not None:
        extra = sp.expand(extra)
        if extra == 0: return sp.Integer(0)
        lo2 = min(_edeg(t) for t in sp.Add.make_args(extra))
    if order - lo2 > NORD:
        raise ValueError('truncation order NORD=%d too small (need %d)' % (NORD, order - lo2))
    nexp = max(0, order - lo - lo2)
    E = expser(eg, tuple(gk), tuple(logs), nexp)
    cs = c.to_sympy()
    r = cs*E if extra is None else cs*E*extra
    return trunc_sym(r, order)


def pole_part(e):
    e = sp.expand(e)
    return sp.Add(*[t for t in sp.Add.make_args(e) if _edeg(t) < 0])


# ------------------------------------------------------------------ K operation (MS pole of a subgraph)
def Kop(T):
    """pole part of every term at fixed external momenta, including e^{eg ep gE}, Gamma's and
    (-M^2)^{-j ep} -> e^{-j ep ln(-M^2)}; logs, gE must cancel. Returns integrand with integer powers only."""
    groups = defaultdict(lambda: defaultdict(int))
    ells = {}
    for (eg, gk, dens), num in T.items():
        logs = []; dint = []
        for (M, n, j) in dens:
            if j:
                if M not in ells: ells[M] = sp.Symbol('ell%d' % len(ells))
                logs.append((j, ells[M]))
            dint.append((M, n, 0))
        key = (0, (), mkdens(dint))
        for mono, c in num.items():
            groups[key][mono] += pole_part(expand_ls(c, eg, gk, logs, -1))
    out = {}
    for key, d in groups.items():
        for mono, v in d.items():
            v = sp.expand(v)
            if v == 0: continue
            if any(v.has(s) for s in ells.values()) or v.has(gE) or any(v.has(z) for z in ZS.values()):
                raise ValueError('non-local or transcendental pole in K: %s' % v)
            T_add(out, key, mono, LS.from_sympy(v))
    return out


# ------------------------------------------------------------------ outer 4D fixed-mode integral (rule)
@functools.lru_cache(maxsize=None)
def _outer0(a, n):
    """Gamma(a+2-dl)Gamma(n-a-2+dl)/(Gamma(2-dl)Gamma(n)) = R(dl) Gamma(1+dl) (1+O(dl)); residue and finite part
    of the rational R at dl = 0 (the Gamma(1+dl) s^{-dl} factor is common and drops once residues cancel)."""
    R = sp.gamma(a + 2 - dl)*sp.gamma(n - a - 2 + dl)/(sp.gamma(2 - dl)*sp.gamma(n)*sp.gamma(1 + dl))
    R = sp.gammasimp(R)
    s = sp.expand(sp.series(R, dl, 0, 1).removeO())
    return s.coeff(dl, -1), s.coeff(dl, 0)


def outer4(T, B, qname, spow_extra=1):
    """int d^4qbar/(i pi^2) at fixed mu, -q^2 = mu^2 - qbar^2.  T: mono only qq, dens only on e_q.
    Returns dict (j, eg, gk) -> LS: coefficient c_j of s^{-j ep}; the integer s power (2 + a - n + spow_extra,
    spow_extra = 1 for the site factor -qhat^2 = s) is checked to vanish."""
    q = B.idx(qname); eq = B.e(q); iq = B.pi(q, q)
    out = {}; res0 = LS(); fin0 = LS()
    for (eg, gk, dens), num in T.items():
        if len(dens) != 1 or dens[0][0] != eq:
            raise ValueError('outer: dens %s' % (dens,))
        _, n, j = dens[0]
        for mono, c in num.items():
            if any(e for a_, e in enumerate(mono) if a_ != iq): raise ValueError('outer: mono %s' % (mono,))
            a = mono[iq]
            if 2 + a - n + spow_extra != 0: raise ValueError('outer: s power %d' % (2 + a - n + spow_extra))
            if j != 0:
                rat, gl = gam_factor(num=((n - a - 2, j),), den=((n, j),))
                assert merge_gk(gl) == ()
                key = (j, eg, gk)
                out[key] = out.get(key, LS()) + c*rat*qq((-1)**a*sp.factorial(a + 1))
            else:
                if eg or gk: raise ValueError('j = 0 term with Gamma factors')
                r, f = _outer0(a, n)
                res0 = res0 + c*qq((-1)**a*r); fin0 = fin0 + c*qq((-1)**a*f)
    if not res0.iszero():
        raise ValueError('outer j=0: delta pole does not cancel: %s' % res0.to_sympy())
    if not fin0.iszero():
        out[(0, 0, ())] = out.get((0, 0, ()), LS()) + fin0
    return out


# ------------------------------------------------------------------ FORM traces
_trace_cache = {}
def form_traces(exprs, B, tag='t'):
    """FORM product strings (traces g_(1,..) [g_(2,..) ...] and tensors in 4-dim vectors B.names) ->
    dict mono -> int."""
    todo = [e for e in dict.fromkeys(exprs) if (e, tuple(B.names)) not in _trace_cache]
    if todo:
        os.makedirs(FW, exist_ok=True)
        idx = set()
        for e in todo:
            for m in re.findall(r'\b(a\d+|mu)\b', e): idx.add(m)
        nl = max([int(x) for e in todo for x in re.findall(r'g_\((\d+),', e)] + [1])
        lines = [HDR, 'Off statistics;', 'Dimension 4;', 'Vectors ' + ','.join(B.names) + ';']
        if idx: lines.append('Indices ' + ','.join(sorted(idx)) + ';')
        lines.append('Symbols ' + ','.join(B.dname(i, j) for i, j in B.pairs) + ';')
        for i, e in enumerate(todo):
            lines.append('Local T%d = %s;' % (i, e))
        for l in range(1, nl + 1): lines.append('trace4,%d;' % l)
        lines.append('contract;')
        for i, j in B.pairs:
            lines.append('id %s.%s = %s;' % (B.names[i], B.names[j], B.dname(i, j)))
        lines += ['.sort', 'Format nospaces;', 'Format 250;', 'Print;', '.end']
        fn = os.path.join(FW, 'tr_%s.frm' % tag)
        open(fn, 'w').write('\n'.join(lines) + '\n')
        res = subprocess.run([FORM, '-q', fn], capture_output=True, text=True, cwd=FW)
        if res.returncode != 0:
            print(res.stdout[-3000:], res.stderr[-3000:]); raise RuntimeError('FORM failed')
        out = {}; cur = None; buf = ''
        syms = [sp.Symbol(B.dname(i, j)) for i, j in B.pairs]
        loc = {s.name: s for s in syms}
        for ln in res.stdout.splitlines():
            ln = ln.strip()
            if not ln: continue
            if cur is None and re.match(r'^T\d+=', ln):
                cur = int(ln[1:ln.index('=')]); buf = ln[ln.index('=') + 1:]
            elif cur is not None:
                buf += ln
            if cur is not None and buf.endswith(';'):
                out[cur] = sp.sympify(buf[:-1].replace('^', '**'), locals=loc); cur = None; buf = ''
        for i, e in enumerate(todo):
            ex = sp.expand(out.get(i, sp.Integer(0)))
            d = {}
            if ex != 0:
                P = sp.Poly(ex, *syms)
                for m, c in P.terms(): d[tuple(m)] = int(c)
            _trace_cache[(e, tuple(B.names))] = d
    return [_trace_cache[(e, tuple(B.names))] for e in exprs]


# ------------------------------------------------------------------ diagram builder
def fvec(B, M, ind):
    parts = ['(%d)*%s(%s)' % (c, n, ind) for c, n in zip(M, B.names) if c]
    return '(' + '+'.join(parts) + ')'

def fslash(B, M, line):
    parts = ['(%d)*g_(%d,%s)' % (c, line, n) for c, n in zip(M, B.names) if c]
    return '(' + '+'.join(parts) + ')'

def fdot(B, M1, M2):
    parts = []
    for c1, n1 in zip(M1, B.names):
        for c2, n2 in zip(M2, B.names):
            if c1 and c2: parts.append('(%d)*%s.%s' % (c1*c2, n1, n2))
    return '(' + '+'.join(parts) + ')'


class Diagram:
    """Product of trace strings and tensors with a coefficient (LS) and denominators; sums kept as branches."""
    def __init__(self, B):
        self.B = B
        self.branches = [(LS.const(1), {}, [], [])]

    def _app(self, opts):
        nb = []
        for (c, strs, fac, dd) in self.branches:
            for (c2, line, s, d2) in opts:
                c2 = c2 if isinstance(c2, LS) else LS.const(c2)
                if c2.iszero(): continue
                s2 = {k: list(v) for k, v in strs.items()}
                f2 = list(fac)
                if line is None:
                    if s: f2.append(s)
                else:
                    s2.setdefault(line, []).append(s)
                nb.append((c*c2, s2, f2, dd + list(d2)))
        self.branches = nb
        return self

    def vertex(self, line, ind):
        return self._app([(I, line, 'g_(%d,%s)' % (line, ind), [])])

    def prop(self, line, M):
        # i Mbar-slash/M^2 = -i Mbar-slash/(-M^2)
        return self._app([(-I, line, fslash(self.B, M, line), [(M, 1, 0)])])

    def raw(self, line, s, coef=1, dens=()):
        return self._app([(coef, line, s, list(dens))])

    def kin_ct(self, line, M, c):
        """kinetic counterterm i c Mbar-slash (coefficient c: number or LS)."""
        cc = (c*LS.const(I)) if isinstance(c, LS) else c*I
        return self._app([(cc, line, fslash(self.B, M, line), [])])

    def missing_vertex(self, line, c, proj='mu'):
        """own Ward violation of a kinetic counterterm without vertex partner: -i c gbar^mu."""
        cc = (c*LS.const(-I)) if isinstance(c, LS) else -c*I
        return self._app([(cc, line, 'g_(%d,%s)' % (line, proj), [])])

    def site(self, line, M, mode, proj='mu'):
        """Ward insertion -i vhat^2 gbar^mu/(v^2)^2 on the line of momentum M.
        direct: vhat^2 = v^2 - vbar^2:  i gbar/(-v^2) + i vbar^2 gbar/(-v^2)^2.
        rule:   vhat^2 = -s:            i s gbar/(-v^2)^2 (the s is the caller's spow_extra = 1)."""
        g = 'g_(%d,%s)' % (line, proj)
        if mode == 'direct':
            return self._app([(I, line, g, [(M, 1, 0)]), (I, line, g + '*' + fdot(self.B, M, M), [(M, 2, 0)])])
        return self._app([(I, line, g, [(M, 2, 0)])])

    def photon(self, a, b, M, xi_):
        """-i[gbar - (1-xi) M M/M^2]/M^2 = i gbar/(-M^2) + i (1-xi) M M/(-M^2)^2."""
        gx = 1 - sp.nsimplify(xi_)
        o = [(I, None, 'd_(%s,%s)' % (a, b), [(M, 1, 0)])]
        if gx != 0:
            o.append((I*gx, None, fvec(self.B, M, a) + '*' + fvec(self.B, M, b), [(M, 2, 0)]))
        return self._app(o)

    def factor(self, c):
        c = c if isinstance(c, LS) else LS.const(c)
        self.branches = [(c0*c, s, f, d) for (c0, s, f, d) in self.branches]
        return self

    def terms(self, tag='d'):
        exprs = []
        for (c, strs, fac, dd) in self.branches:
            parts = []
            for line in sorted(strs): parts += strs[line]
            parts += fac
            exprs.append('*'.join(parts) if parts else '1')
        trs = form_traces(exprs, self.B, tag)
        out = {}
        for (c, strs, fac, dd), tr in zip(self.branches, trs):
            key = (0, (), mkdens(dd))
            for mono, ic in tr.items():
                T_add(out, key, mono, c*ic)
        return out


# ------------------------------------------------------------------ final expansion
def expand_p(T, B, pname, order=0, extra=0):
    """after all loops: dens only on p (4-dim external), mono only pp; pbar^2 = p^2 = -(-p^2).
    The result must carry (-p^2)^{extra - j ep}.  Returns sympy Laurent polynomial with L = ln(-p^2)."""
    p = B.idx(pname); ep_ = B.e(p); ip = B.pi(p, p)
    tot = 0
    for (eg, gk, dens), num in T.items():
        n = j = 0
        for (M, n_, j_) in dens:
            if M != ep_: raise ValueError('expand_p: dens %s' % (dens,))
            n, j = n_, j_
        for mono, c in num.items():
            if any(e for a_, e in enumerate(mono) if a_ != ip): raise ValueError('expand_p: mono')
            a = mono[ip]
            if a - n != extra: raise ValueError('dimension check failed: %d %d' % (a, n))
            tot += expand_ls(c*qq((-1)**a), eg, gk, [(j, Lp)] if j else [], order)
    return sp.expand(tot)


def zred(e):
    return sp.expand(sp.sympify(e).subs(ZS[4], sp.Rational(2, 5)*ZS[2]**2))


def ser_str(e, lo=-4, hi=0):
    e = sp.expand(e)
    parts = []
    for k in range(lo, hi + 1):
        c = sp.factor(e.coeff(ep, k))
        if c != 0: parts.append('(%s)*ep^%d' % (c, k))
    return ' + '.join(parts) if parts else '0'

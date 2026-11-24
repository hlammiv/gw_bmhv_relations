"""Track L4: generic two-loop diagram builder on top of the Track L2 propagator engine (calc/trackL2: engine.py,
algebra.py, common2.py) and the Track L3 helpers (integ, dressings in calc/trackL3/ghostsector.py).

Conventions (Peskin, Minkowski, D = -q^2 is the engine denominator):
  fermion propagator  i qslash/q^2 = -i qslash/D          factor -i, numerator qslash, one power of D(q)
  gluon propagator    -i P/q^2 = i [g + (1-xi) qq/D]/D     factor  i (numerator expanded by integ)
  ghost propagator    i/q^2 = -i/D                         factor -i
  fermion vertex      i g gamma^mu T^a  (BMHV: gammabar P_R; the whole open line is then 4-dim algebra)
  three-gluon         g f^{abc} V(mu k, nu p, rho q) (Peskin, all incoming) = algebra.v3
  four-gluon          -i g^2 [f^{abe}f^{cde}(..) + f^{ace}f^{bde}(..) + f^{ade}f^{bce}(..)] (Peskin)
  ghost vertex        -g f^{abc} p_out^mu (a outgoing ghost, b gluon, c incoming ghost)
  Rbar c psi vertex   from Rbar s psi, s psi = i g c T P_R psi (its overall sign cancels against the tree)
  each loop           i a  (measure d^dk/(2pi)^d = (i/16pi^2) x engine measure)
Counterterm vertices (one loop, 2004.14398 eq. SingularCT1Loop + FiniteCT1Loop), each "coefficient x tree vertex".
Colour: computed numerically with explicit SU(N) generators (N = 2..5, Tr T^a T^b = delta/2) by a full einsum
contraction, then fitted exactly to the basis {C2^2, C2 CA, CA^2} (two loops) or {C2, CA} (one loop); the fit is
over-determined (4 values of N, 3 unknowns) and the residual is asserted to vanish.
"""
import sys
import os
import site
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'trackL3'))
sys.path.insert(0, os.path.join(HERE, '..', 'trackL2'))
sys.path.append(site.getusersitepackages())
from fractions import Fraction
import copy
import numpy as np
import sympy as sp
from flint import fmpq as Q
from common2 import A, ONE, GX, Kv, Lv, Pv, KP, LP, idx, vec, vneg, num, Res, sE, sL, sXi, cl, h11, xi
from algebra import vadd
from engine import Rat, fmpq_poly
from ghostsector import integ, dressings, line_of, FAM

I = sp.I
R = sp.Rational
INV_EPS = Rat(fmpq_poly([1]), fmpq_poly([0, 1]))
_ctr = [1000]


def new_idx():
    _ctr[0] += 1
    return idx(_ctr[0])


_lab = [0]


def new_lab():
    _lab[0] += 1
    return 'l%d' % _lab[0]


def xp(c0, c1=0):
    """ring element c0 + c1 xi (rationals)"""
    c0, c1 = R(c0), R(c1)
    return ONE * Q(int(c0.p), int(c0.q)) + xi * Q(int(c1.p), int(c1.q))


# ===================================================================== colour
def sun(N):
    """generators T[a] (N x N), Tr T^a T^b = delta/2, and f[a,b,c] (real)"""
    Ts = []
    for i in range(N):
        for j in range(i + 1, N):
            m = np.zeros((N, N), complex); m[i, j] = m[j, i] = 0.5; Ts.append(m)
            m = np.zeros((N, N), complex); m[i, j] = -0.5j; m[j, i] = 0.5j; Ts.append(m)
    for k in range(1, N):
        m = np.zeros((N, N), complex)
        for i in range(k):
            m[i, i] = 1
        m[k, k] = -k
        m *= 1 / np.sqrt(2 * k * (k + 1))
        Ts.append(m)
    T = np.array(Ts)
    f = -2j * (np.einsum('aij,bjk,cki->abc', T, T, T) - np.einsum('bij,ajk,cki->abc', T, T, T))
    return T, f.real


_SUN = {N: sun(N) for N in (2, 3, 4, 5)}
LET = 'abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ'


def colour_value(chain, fs, ext, N, closing=True):
    """chain: list of adjoint labels of the T's along the open line (left to right); fs: list of label triples (f);
       deltas already merged.  ext: external adjoint label (closed with T^ext: Tr[T^ext X]).  Returns
       C with X = C T^ext (C = Tr[T^ext X]/(n_adj/2) summed over ext)."""
    T, f = _SUN[N]
    nadj = T.shape[0]
    labs = sorted(set(chain) | {l for t in fs for l in t} | ({ext} if ext else set()), key=str)
    L = {l: LET[n] for n, l in enumerate(labs)}
    mats = LET[len(labs):]
    ops, subs = [], []
    # closed trace Tr[T^ext T^chain0 ... ]  (ext None: colour singlet, C = Tr X / N)
    seq = ([ext] if ext else []) + list(chain)
    for n, l in enumerate(seq):
        i, j = mats[n], mats[(n + 1) % len(seq)]
        subs.append(L[l] + i + j)
        ops.append(T)
    for t in fs:
        subs.append(''.join(L[l] for l in t))
        ops.append(f)
    val = np.einsum(','.join(subs) + '->', *ops, optimize='greedy')
    return val / (nadj / 2) if ext else val / N


class UF:
    def __init__(self):
        self.p = {}

    def find(self, x):
        self.p.setdefault(x, x)
        while self.p[x] != x:
            self.p[x] = self.p[self.p[x]]
            x = self.p[x]
        return x

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            # keep external labels as representatives
            if rb in ('a', 'b'):
                ra, rb = rb, ra
            self.p[rb] = ra


def basis_vals(N, deg):
    C2 = Fraction(N * N - 1, 2 * N)
    CA = Fraction(N)
    if deg == 1:
        return [C2, CA]
    return [C2 * C2, C2 * CA, CA * CA]


BASIS = {1: ['C2', 'CA'], 2: ['C2^2', 'C2CA', 'CA^2']}


def ratc(x, tol=1e-9):
    fr = Fraction(x).limit_denominator(100000)
    assert abs(float(fr) - x) < tol, (x, fr)
    return sp.Rational(fr.numerator, fr.denominator)


def fit_colour(vals, deg):
    """vals: dict N -> complex; returns list of sympy complex rationals (coefficients of the basis)"""
    Ns = sorted(vals)
    M = np.array([[float(b) for b in basis_vals(N, deg)] for N in Ns])
    out = []
    for part in (lambda z: z.real, lambda z: z.imag):
        y = np.array([part(vals[N]) for N in Ns])
        c, res, rk, sv = np.linalg.lstsq(M, y, rcond=None)
        assert np.max(np.abs(M @ c - y)) < 1e-9, ('colour fit failed', vals)
        out.append([ratc(x) for x in c])
    return [out[0][k] + I * out[1][k] for k in range(len(M[0]))]


# ===================================================================== diagram
class Dg:
    """items: line items ('V', idx, lab) fermion-gluon vertex; ('X', idx) external gluon on the line (colour 'a');
       ('P', vec) fermion propagator; ('K', vec) kinetic-counterterm numerator; ('R', lab) Rbar c psi vertex.
       gl: gluon propagators dicts {e1, e2, q, l1, l2} (q flows into e1; colour delta(l1, l2)).
       gh: ghost propagators {q, lf, lt} (q along the ghost flow from vertex 'lf' to vertex 'lt').
       v3: three-gluon vertices {legs: [(idx, incoming momentum, lab)] x3, t}.
       gv: ghost vertices {i, pout, lo, lg, li}.
       x4: Lorentz expressions from four-gluon vertices; f4: their colour f-triples.
       dens: momenta (one power each, all propagators).  fac: sympy constant.  ct: list of (colour scalars, ring
       poly in xi, Rat or None) to be summed (default one term: no counterterm)."""

    def __init__(self, name, loops):
        self.name = name
        self.loops = loops
        self.items, self.gl, self.gh, self.v3, self.gv, self.x4, self.f4, self.dens = [], [], [], [], [], [], [], []
        self.fac = sp.Integer(1)
        self.ct = [((), ONE, None)]
        self.sym = sp.Integer(1)

    def copy(self, suffix):
        d = Dg(self.name + suffix, self.loops)
        d.items = list(self.items)
        d.gl = [dict(g) for g in self.gl]
        d.gh = [dict(g) for g in self.gh]
        d.v3 = [dict(v, legs=list(v['legs'])) for v in self.v3]
        d.gv = [dict(g) for g in self.gv]
        d.x4 = list(self.x4)
        d.f4 = list(self.f4)
        d.dens = list(self.dens)
        d.fac = self.fac
        d.ct = list(self.ct)
        return d

    # ---------------------------------------------------------------- colour
    def colour(self, ext, deg):
        uf = UF()
        for g in self.gl:
            uf.union(g['l1'], g['l2'])
        for g in self.gh:
            uf.union(g['lf'], g['lt'])
        chain = []
        for it in self.items:
            if it[0] == 'V':
                chain.append(uf.find(it[2]))
            elif it[0] == 'X':
                chain.append(uf.find('a'))
            elif it[0] == 'R':
                chain.append(uf.find(it[1]))
        fs = [tuple(uf.find(l) for l in (v['legs'][0][2], v['legs'][1][2], v['legs'][2][2])) for v in self.v3]
        fs += [tuple(uf.find(l) for l in (v['lo'], v['lg'], v['li'])) for v in self.gv]
        fs += [tuple(uf.find(l) for l in t) for t in self.f4]
        ex = uf.find(ext) if ext else None
        vals = {}
        for N in (2, 3, 4, 5):
            vals[N] = colour_value(chain, fs, ex, N)
        return vals

    # ---------------------------------------------------------------- Lorentz
    def lorentz(self):
        ex = []
        for v in self.v3:
            (i1, k1, _), (i2, k2, _), (i3, k3, _) = v['legs']
            ex.append(A.v3(v.get('t', 'D'), (i1, k1), (i2, k2), (i3, k3)))
        for g in self.gv:
            ex.append(A.pair('D', g['i'], g['pout']))
        ex += self.x4
        return ex

    def line_elems(self):
        out = []
        for it in self.items:
            if it[0] in ('V', 'X'):
                out.append(it[1])
            elif it[0] in ('P', 'K'):
                out.append(it[1])
        return out

    def glines(self):
        return [(g['e1'], g['e2'], g['q']) for g in self.gl]


# ===================================================================== operations (each returns a list of diagrams)
def ins_ext_fermion(d, pos, mu):
    it = d.items[pos]
    assert it[0] == 'P'
    e = d.copy('|xF%d' % pos)
    e.items[pos:pos + 1] = [it, ('X', mu), it]
    e.dens.append(it[1])
    e.fac *= (I) * (-I)          # vertex i, extra propagator -i
    return [e]


def ins_ext_gluon(d, gi, mu):
    g = d.gl[gi]
    e = d.copy('|xG%d' % gi)
    al, be = new_idx(), new_idx()
    n1, n2 = new_lab(), new_lab()
    q = g['q']
    e.gl[gi:gi + 1] = [dict(e1=g['e1'], e2=al, q=q, l1=g['l1'], l2=n1), dict(e1=be, e2=g['e2'], q=q, l1=n2, l2=g['l2'])]
    e.v3.append(dict(legs=[(mu, (), 'a'), (al, vneg(q), n1), (be, q, n2)], t='D'))
    e.dens.append(q)
    e.fac *= I                   # extra gluon propagator i; three-gluon vertex g f V -> factor 1
    return [e]


def ins_ext_ghost(d, hi, mu):
    h = d.gh[hi]
    e = d.copy('|xC%d' % hi)
    n1, n2 = new_lab(), new_lab()
    e.gh[hi:hi + 1] = [dict(q=h['q'], lf=h['lf'], lt=n1), dict(q=h['q'], lf=n2, lt=h['lt'])]
    e.gv.append(dict(i=mu, pout=h['q'], lo=n2, lg='a', li=n1))
    e.dens.append(h['q'])
    e.fac *= (-1) * (-I)         # ghost vertex -g f p, extra ghost propagator -i
    return [e]


def ins_ext_v3(d, vi, mu):
    """three-gluon vertex -> four-gluon vertex with the external gluon (a, mu) as first leg"""
    v = d.v3[vi]
    (i1, _, c1), (i2, _, c2), (i3, _, c3) = v['legs']
    out = []
    g = lambda x, y: A.pair('D', x, y)
    terms = [((c1, c2, c3), A.add(A.mul(g(mu, i2), g(i1, i3)), A.smul(A.mul(g(mu, i3), g(i1, i2)), -1))),
             ((c2, c1, c3), A.add(A.mul(g(mu, i1), g(i2, i3)), A.smul(A.mul(g(mu, i3), g(i1, i2)), -1))),
             ((c3, c1, c2), A.add(A.mul(g(mu, i1), g(i2, i3)), A.smul(A.mul(g(mu, i2), g(i1, i3)), -1)))]
    for n, ((x, y, z), lor) in enumerate(terms):
        e = d.copy('|x4V%d.%d' % (vi, n))
        del e.v3[vi]
        ee = new_lab()
        e.f4 += [('a', x, ee), (y, z, ee)]
        e.x4.append(lor)
        e.fac *= -I              # -i g^2 replaces g f V
        out.append(e)
    return out


def all_ext_insertions(d, mu):
    out = []
    for p, it in enumerate(d.items):
        if it[0] == 'P':
            out += ins_ext_fermion(d, p, mu)
    for gi in range(len(d.gl)):
        out += ins_ext_gluon(d, gi, mu)
    for hi in range(len(d.gh)):
        out += ins_ext_ghost(d, hi, mu)
    for vi in range(len(d.v3)):
        out += ins_ext_v3(d, vi, mu)
    return out


# ---- one-loop counterterms (2004.14398): coefficients as lists of (colour scalars, xi-poly, Rat)
def ct_kin(sc):
    """kinetic: -xi C2/eps (singular, 4-dim in BMHV) + [B] (5+xi)/6 C2 (finite, 4-dim)"""
    t = [(('C2',), xp(0, -1), INV_EPS)]
    if sc == 'B':
        t.append((('C2',), xp(R(5, 6), R(1, 6)), None))
    return t


def ct_vtx(sc):
    """fermion-gluon: -xi C2/eps - (3+xi)/4 CA/eps"""
    return [(('C2',), xp(0, -1), INV_EPS), (('CA',), xp(R(-3, 4), R(-1, 4)), INV_EPS)]


CT_GG = [(('CA',), xp(R(13, 6), R(-1, 2)), INV_EPS)]          # S_GG (d-dim)
CT_GGG = [(('CA',), xp(R(17, 12), R(-3, 4)), INV_EPS)]        # S_GGG (d-dim)
CT_CC = [(('CA',), xp(R(3, 4), R(-1, 4)), INV_EPS)]           # S_cbarc
CT_CGC = [(('CA',), xp(0, R(-1, 2)), INV_EPS)]                # S_cbarGc


def ct_R(sc):
    t = [(('CA',), xp(0, R(-1, 2)), INV_EPS)]
    if sc == 'B':
        t.append((('CA',), xp(0, R(-1, 4)), None))           # finite -xi C_A/4 (S_Rbar c psi)
    return t


def with_ct(e, terms):
    assert len(e.ct) == 1 and e.ct[0][0] == ()
    e.ct = terms
    return e


def ct_kin_on(d, pos, sc):
    it = d.items[pos]
    assert it[0] == 'P'
    e = d.copy('|kin%d' % pos)
    e.items[pos:pos + 1] = [it, ('K', it[1]), it]
    e.dens.append(it[1])
    e.fac *= I * (-I)            # vertex i c qslash, extra propagator -i
    return [with_ct(e, ct_kin(sc))]


def ct_vtx_on(d, pos, sc):
    assert d.items[pos][0] in ('V', 'X')
    e = d.copy('|vct%d' % pos)
    return [with_ct(e, ct_vtx(sc))]


def ct_gg_on(d, gi, sc):
    g = d.gl[gi]
    e = d.copy('|gct%d' % gi)
    al, be = new_idx(), new_idx()
    n = new_lab()
    q = g['q']
    e.gl[gi:gi + 1] = [dict(e1=g['e1'], e2=al, q=q, l1=g['l1'], l2=n), dict(e1=be, e2=g['e2'], q=q, l1=n, l2=g['l2'])]
    tr = A.add(A.smul(A.mul(A.pair('D', q, q), A.pair('D', al, be)), -1), A.mul(A.pair('D', al, q), A.pair('D', be, q)))
    e.x4.append(tr)
    e.dens.append(q)
    e.fac *= I * I               # extra gluon propagator i, vertex i c (-q^2 g + q q)
    return [with_ct(e, CT_GG)]


def ct_ggg_on(d, vi, sc):
    e = d.copy('|3ct%d' % vi)
    return [with_ct(e, CT_GGG)]


def ct_cc_on(d, hi, sc):
    e = d.copy('|cct%d' % hi)
    e.fac *= -1                  # S (i c q^2) S = -c S
    return [with_ct(e, CT_CC)]


def ct_cgc_on(d, vi, sc):
    e = d.copy('|cgct%d' % vi)
    return [with_ct(e, CT_CGC)]


def ct_R_on(d, sc):
    e = d.copy('|Rct')
    return [with_ct(e, ct_R(sc))]


def all_cts(d, sc, R_vertex=False):
    out = []
    for p, it in enumerate(d.items):
        if it[0] == 'P':
            out += ct_kin_on(d, p, sc)
        if it[0] in ('V', 'X'):
            out += ct_vtx_on(d, p, sc)
    for gi in range(len(d.gl)):
        out += ct_gg_on(d, gi, sc)
    for vi in range(len(d.v3)):
        out += ct_ggg_on(d, vi, sc)
    for hi in range(len(d.gh)):
        out += ct_cc_on(d, hi, sc)
    for vi in range(len(d.gv)):
        out += ct_cgc_on(d, vi, sc)
    if R_vertex:
        out += ct_R_on(d, sc)
    return out


# ===================================================================== evaluation
def ty(sc):
    return 4 if sc == 'B' else 'D'


def run_series(factors, d):
    """integrate one numerator (list of algebra expressions) for diagram d -> {ct-term index: sympy series}"""
    r = integ(factors, d.dens, d.glines(), d.loops)
    out = []
    for (cs, poly, rat) in d.ct:
        x = r * rat if rat is not None else r
        out.append((cs, sp.expand(intexp(x.series(0)) * poly_sympy(poly))))
    return out


def intexp(x):
    """sympify turns the flint fmpz exponents of the engine into Floats once numpy is loaded; restore integers"""
    x = x.replace(lambda e: e.is_Pow and e.exp.is_Float, lambda e: e.base ** int(e.exp))
    assert not x.atoms(sp.Float), x
    return sp.expand(x)


def poly_sympy(p):
    """ring element in xi (and eps) -> sympy"""
    from common2 import G as _G
    from engine import IX, NAMES
    tot = 0
    for mon, c in p.terms():
        for i, e in enumerate(mon):
            assert int(e) == 0 or NAMES[i] in ('xi', 'eps')
        tot += sp.Rational(int(c.p), int(c.q)) * sXi ** int(mon[IX['xi']]) * sE ** int(mon[IX['eps']])
    return tot


def colour_coeffs(d, ext, cs, deg):
    """exact colour coefficients (list over the basis) of diagram d times counterterm colour scalars cs"""
    vals = d.colour(ext, deg - len(cs))
    for N in vals:
        for s in cs:
            vals[N] = vals[N] * (Fraction(N * N - 1, 2 * N) if s == 'C2' else N)
    return fit_colour({N: complex(v) for N, v in vals.items()}, deg)


def accumulate(tot, key_basis, coeffs, ser, fac):
    for b, c in zip(key_basis, coeffs):
        if c == 0:
            continue
        w = sp.expand(c * fac)
        assert sp.im(w) == 0, ('complex colour x constant', w)
        tot[b] = sp.expand(tot.get(b, 0) + w * ser)

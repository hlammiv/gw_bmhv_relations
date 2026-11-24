"""refL4 (referee of Track L4): graph-based two-loop diagram builder.

Independent of calc/trackL2, trackL3, trackL4.  Engine: eng/ = copy of calc/refL3/eng (itself a copy of the
calc/refL2b engine: Feynman-parameter / triangle-rule integrals, Wishart average for BMHV), nothing else imported.

A diagram is a graph: typed vertices with named legs, internal edges, external legs.  Momenta are routed
automatically (linear solve of momentum conservation, then a search over loop-momentum substitutions until every
propagator is in the engine family k, l, k-p, l-p, k-l).  Colour: explicit SU(N) generators (N = 2..5), full
numerical contraction, exact fit to the Casimir basis.

Feynman rules (Peskin, Minkowski), couplings stripped, as in calc/refL3/rules.py:
  fermion propagator i qslash/q^2, fermion-gluon vertex i gamma^mu T^a (P_R; BMHV: gammabar),
  gluon -i[g - (1-xi) q q/q^2]/q^2, three-gluon f^{abc}[g^{mu nu}(k1-k2)^rho + cyc] (incoming),
  four-gluon -i[f^{abe}f^{cde}(g^{mu rho}g^{nu sigma}-g^{mu sigma}g^{nu rho}) + f^{ace}f^{bde}(g^{mu nu}g^{rho sigma}
  - g^{mu sigma}g^{nu rho}) + f^{ade}f^{bce}(g^{mu nu}g^{rho sigma}-g^{mu rho}g^{nu sigma})],
  ghost propagator i/q^2, ghost vertex -f^{abc} p_out^mu (a outgoing ghost, b gluon, c incoming ghost),
  Rbar vertex (Rbar s psi, s psi ~ c^a T^a P_R psi): constant common to tree and loops, set to 1.
  counterterm vertices: kinetic i c qslash, gluon i c(-q^2 g + q q), ghost i c q^2, vertex CTs c x tree vertex.
"""
import sys
import os
import itertools
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "eng"))
from fractions import Fraction as Fr
import numpy as np
import sympy as sp
from algebra import (T, prod, trace, gluon_prop, three_gluon, gg_ct, new_idx, dvec, K, Lv, P, pconst)
from driver import compute, ep
from expand import xi, L

FAM = [K, Lv, (1, 0, -1), (0, 1, -1), (1, -1, 0)]
FAMSET = set(FAM) | {tuple(-x for x in v) for v in FAM}

LEGS = {"qqg": ("fin", "fout", "g"), "ggg": ("g1", "g2", "g3"), "gggg": ("g1", "g2", "g3", "g4"),
        "ccg": ("cin", "cout", "g"), "R": ("fin", "cin"), "kct": ("fin", "fout"), "gct": ("g1", "g2"),
        "cct": ("cin", "cout")}
GLUON_LEGS = {"g", "g1", "g2", "g3", "g4"}


class Graph:
    def __init__(self, name, nloop):
        self.name = name
        self.nloop = nloop
        self.verts = {}          # name -> dict(type=..., bar=False)
        self.edges = []          # (kind, (v1, leg1), (v2, leg2)); f/c: arrow v1 -> v2 (v1 out-leg, v2 in-leg)
        self.ext = {}            # (v, leg) -> (incoming momentum symbol name, colour label or None)
        self.const = Fr(1)       # symmetry factor x (-1)^(ghost loops)
        self.ct = None           # list of (colour scalar 'C2'/'CA', sympy coef in xi, singular?)
        self.mu = None           # Lorentz index of the external gluon

    def copy(self, suffix=""):
        g = Graph(self.name + suffix, self.nloop)
        g.verts = {k: dict(v) for k, v in self.verts.items()}
        g.edges = list(self.edges)
        g.ext = dict(self.ext)
        g.const = self.const
        g.ct = self.ct
        g.mu = self.mu
        return g

    def v(self, name, typ, **kw):
        self.verts[name] = dict(type=typ, **kw)
        return name

    def e(self, kind, a, b):
        self.edges.append((kind, a, b))

    def check(self):
        used = {}
        for n, (kind, a, b) in enumerate(self.edges):
            for x in (a, b):
                assert x not in used, (self.name, x)
                used[x] = n
        for x in self.ext:
            assert x not in used, (self.name, x)
            used[x] = "ext"
        for vn, vd in self.verts.items():
            for leg in LEGS[vd["type"]]:
                assert (vn, leg) in used, (self.name, vn, leg)


# ---------------------------------------------------------------- momentum routing
_k, _l, _p = sp.symbols("k_ l_ p_")


EXTMOM = {"p": _p, "mp": -_p, "0": 0}


def route(g, extmom=None):
    extmom = extmom or EXTMOM
    """extmom: dict symbol-name -> sympy expr in p_.  Returns list of edge momenta (tuples (ck, cl, cp))."""
    Q = sp.symbols("Q0:%d" % len(g.edges))
    eqs = []
    for vn in g.verts:
        s = 0
        for n, (kind, a, b) in enumerate(g.edges):
            if b[0] == vn:
                s += Q[n]
            if a[0] == vn:
                s -= Q[n]
        for (v, leg), (m, _) in g.ext.items():
            if v == vn:
                s += extmom[m]
        eqs.append(s)
    sol = sp.solve(eqs, Q, dict=True)
    assert len(sol) == 1
    sol = sol[0]
    free = [q for q in Q if q not in sol]
    assert len(free) == g.nloop, (g.name, free)
    exprs = [sp.expand(sol.get(q, q)) for q in Q]
    rng = (-1, 0, 1)
    if g.nloop == 1:
        cands = [(a * _k + c * _p,) for a in (-1, 1) for c in rng]
    else:
        cands = []
        for a1, b1, c1, a2, b2, c2 in itertools.product(rng, repeat=6):
            if a1 * b2 - a2 * b1 != 0:
                cands.append((a1 * _k + b1 * _l + c1 * _p, a2 * _k + b2 * _l + c2 * _p))
    for cand in cands:
        sub = dict(zip(free, cand))
        vecs = []
        ok = True
        for ex in exprs:
            e2 = sp.expand(ex.subs(sub))
            vv = (int(e2.coeff(_k)), int(e2.coeff(_l)), int(e2.coeff(_p)))
            if vv not in FAMSET:
                ok = False
                break
            vecs.append(vv)
        if ok:
            if g.nloop == 1:
                assert all(v[1] == 0 for v in vecs)
            return vecs
    raise ValueError("no routing for %s" % g.name)


# ---------------------------------------------------------------- colour
def sun(N):
    Ts = []
    for i in range(N):
        for j in range(i + 1, N):
            m = np.zeros((N, N), complex); m[i, j] = m[j, i] = 0.5; Ts.append(m)
            m = np.zeros((N, N), complex); m[i, j] = -0.5j; m[j, i] = 0.5j; Ts.append(m)
    for kk in range(1, N):
        m = np.zeros((N, N), complex)
        for i in range(kk):
            m[i, i] = 1.0
        m[kk, kk] = -kk
        Ts.append(m / np.sqrt(2.0 * kk * (kk + 1)))
    T_ = np.array(Ts)
    # f^{abc} = -2 i Tr([T^a, T^b] T^c)
    f = -2j * (np.einsum("aij,bjk,cki->abc", T_, T_, T_) - np.einsum("bij,ajk,cki->abc", T_, T_, T_))
    assert np.max(np.abs(f.imag)) < 1e-12
    return T_, f.real


SUN = {N: sun(N) for N in (2, 3, 4, 5)}
LETTERS = "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"


class UF:
    def __init__(self):
        self.p = {}

    def f(self, x):
        self.p.setdefault(x, x)
        while self.p[x] != x:
            x = self.p[x]
        return x

    def u(self, a, b):
        a, b = self.f(a), self.f(b)
        if a != b:
            self.p[b] = a


def colour_value(chain, ftrip, fixed, mode, N):
    """chain: adjoint labels of T's along the fermion line (left to right); ftrip: f triples; fixed: labels set to
    adjoint component 0; mode 'V'/'RC': X = 2 Tr[T^0 M] (M = X T^0), 'SE': X = Tr M / N."""
    T_, f = SUN[N]
    nadj = T_.shape[0]
    labs = sorted(set(chain) | {x for t in ftrip for x in t})
    Lm = {x: LETTERS[i] for i, x in enumerate(labs)}
    mats = LETTERS[len(labs):]
    ops, subs = [], []
    n = len(chain) + (1 if mode != "SE" else 0)
    for i, x in enumerate(chain):
        subs.append(Lm[x] + mats[i] + mats[(i + 1) % n])
        ops.append(T_)
    if mode != "SE":
        subs.append(mats[len(chain)] + mats[0])
        ops.append(T_[0])
    for t in ftrip:
        subs.append("".join(Lm[x] for x in t))
        ops.append(f)
    for x in fixed:
        if x in Lm:
            e = np.zeros(nadj); e[0] = 1.0
            subs.append(Lm[x])
            ops.append(e)
    val = np.einsum(",".join(subs) + "->", *ops, optimize="greedy")
    return 2 * val if mode != "SE" else val / N


def basis(N, deg):
    C2, CA = Fr(N * N - 1, 2 * N), Fr(N)
    return [C2, CA] if deg == 1 else [C2 * C2, C2 * CA, CA * CA]


BNAMES = {1: ("C2", "CA"), 2: ("C2^2", "C2CA", "CA^2")}


def tofrac(x):
    fr = Fr(x).limit_denominator(10000)
    assert abs(float(fr) - x) < 1e-9, x
    return fr


def fit(vals, deg):
    Ns = sorted(vals)
    M = np.array([[float(b) for b in basis(N, deg)] for N in Ns])
    res = []
    for part in (np.real, np.imag):
        y = np.array([part(vals[N]) for N in Ns])
        c = np.linalg.lstsq(M, y, rcond=None)[0]
        assert np.max(np.abs(M @ c - y)) < 1e-9, ("colour fit", vals)
        res.append([tofrac(x) for x in c])
    return list(zip(res[0], res[1]))      # (real, imag) per basis element


# ---------------------------------------------------------------- terms
def fp(q):
    return [T(pconst(1), 1, [], [], dvec(q, 1))]


def build(g, extmom, kind, bm, ymbar=False):
    """returns list of pieces (terms, colour-spec); kind 'SE' / 'V1' / 'V2' / 'RC'"""
    g.check()
    qs = route(g)
    inc = {}          # (v, leg) -> incoming momentum tuple
    other = {}        # (v, leg) -> (v', leg') at the other end
    for n, (kd, a, b) in enumerate(g.edges):
        q = qs[n]
        inc[a] = tuple(-x for x in q)
        inc[b] = q
        other[a] = b
        other[b] = a
    pmap = {"p": (0, 0, 1), "mp": (0, 0, -1), "0": (0, 0, 0)}
    for leg, (m, _) in g.ext.items():
        inc[leg] = pmap[m]
    edge_of = {}
    for n, (kd, a, b) in enumerate(g.edges):
        edge_of[a] = n
        edge_of[b] = n
    idx = {}
    for vn, vd in g.verts.items():
        for leg in LEGS[vd["type"]]:
            if leg in GLUON_LEGS:
                idx[(vn, leg)] = g.mu if (vn, leg) in g.ext else new_idx("i")
    uf = UF()
    lab = lambda x: "%s.%s" % x
    for kd, a, b in g.edges:
        uf.u(lab(a), lab(b))
    for leg, (m, c) in g.ext.items():
        if c is not None:
            uf.u(c, lab(leg))
    for vn, vd in g.verts.items():
        if vd["type"] == "gct":
            uf.u(lab((vn, "g1")), lab((vn, "g2")))
        if vd["type"] == "cct":
            uf.u(lab((vn, "cin")), lab((vn, "cout")))
    C = lambda x: uf.f(lab(x))
    # fermion chain, left to right
    start = None
    for vn, vd in g.verts.items():
        if vd["type"] == "R" or ((vn, "fout") in g.ext):
            start = vn
    chain_el, chain_col, factors = [], [], []
    v = start
    while True:
        vd = g.verts[v]
        t = vd["type"]
        if t == "qqg":
            chain_el.append(("i", idx[(v, "g")]))
            chain_col.append(C((v, "g")))
            factors.append([T(pconst(1), 1)])
        elif t == "kct":
            chain_el.append(("s", inc[(v, "fin")]))
            factors.append([T(pconst(1), 1)])
        elif t == "R":
            chain_col.append(C((v, "cin")))
        if (v, "fin") in g.ext:
            break
        n = edge_of[(v, "fin")]
        kd, a, b = g.edges[n]
        assert kd == "f" and b == (v, "fin")
        chain_el.append(("s", qs[n]))
        factors.append(fp(qs[n]))
        v = a[0]
    ftrip = []
    pieces_extra = [[]]
    for vn, vd in g.verts.items():
        t = vd["type"]
        bar = bm and vd.get("bar", False)
        if t == "ggg":
            ls = [(vn, x) for x in ("g1", "g2", "g3")]
            factors.append(three_gluon(idx[ls[0]], inc[ls[0]], idx[ls[1]], inc[ls[1]], idx[ls[2]], inc[ls[2]],
                                       bar=bar))
            ftrip.append(tuple(C(x) for x in ls))
        elif t == "ccg":
            pout = tuple(-x for x in inc[(vn, "cout")])
            factors.append([T(pconst(-1), 0, [("v", pout, idx[(vn, "g")], bar)])])
            ftrip.append((C((vn, "cout")), C((vn, "g")), C((vn, "cin"))))
        elif t == "gct":
            q = inc[(vn, "g1")]
            factors.append(gg_ct(idx[(vn, "g1")], idx[(vn, "g2")], q, "Tbar" if bar else "T", pconst(1)))
        elif t == "cct":
            q = inc[(vn, "cin")]
            factors.append([T(pconst(1), 1, [], [(q, q, bar)])])
        elif t == "gggg":
            ls = [(vn, x) for x in ("g1", "g2", "g3", "g4")]
            a_, b_, c_, d_ = [C(x) for x in ls]
            m_, n_, r_, s_ = [idx[x] for x in ls]
            G = lambda x, y: ("g", x, y, bar)
            e_ = "e4." + vn
            alts = [((a_, b_, e_), (c_, d_, e_), [(1, [G(m_, r_), G(n_, s_)]), (-1, [G(m_, s_), G(n_, r_)])]),
                    ((a_, c_, e_), (b_, d_, e_), [(1, [G(m_, n_), G(r_, s_)]), (-1, [G(m_, s_), G(n_, r_)])]),
                    ((a_, d_, e_), (b_, c_, e_), [(1, [G(m_, n_), G(r_, s_)]), (-1, [G(m_, r_), G(n_, s_)])])]
            new = []
            for pe in pieces_extra:
                for f1, f2, lor in alts:
                    new.append(pe + [(f1, f2, [T(pconst(-c), 1, ed) for c, ed in lor])])   # -i x Lorentz
            pieces_extra = new
    for kd, a, b in g.edges:
        n = edge_of[a]
        if kd == "g":
            factors.append(gluon_prop(idx[a], idx[b], qs[n]))
        elif kd == "c":
            factors.append([T(pconst(1), 1, [], [], dvec(qs[n], 1))])
    # projector / normalisation
    if kind == "SE":
        el = [("s", P)] + chain_el
        proj = [T(pconst(Fr(1, 4)), -1, [], [], (0, 0, 0, 0, 0, 1))]
        mode = "SE"
    elif kind == "V1":
        el = [("i", g.mu)] + chain_el
        proj = [T(pconst(Fr(1, 4)), -1)]
        mode = "V"
    elif kind == "V2":
        el = [("s", P)] + chain_el
        proj = [T(pconst(Fr(1, 4)), -1, [("v", P, g.mu, bm)], [], (0, 0, 0, 0, 0, 1))]
        mode = "V"
    else:
        el = chain_el
        proj = [T(pconst(Fr(1, 4)), 0)]
        mode = "RC"
    c0 = g.const
    base = [trace(el, bm), [T(pconst(c0), g.nloop)], proj] + factors
    fixed = [x for x in ("a", "b") if any(c == x for (_, c) in g.ext.values())]
    fixed = [uf.f(x) for x in fixed]
    out = []
    for pe in pieces_extra:
        fx = list(ftrip)
        fac = list(base)
        for f1, f2, lor in pe:
            fx += [f1, f2]
            fac.append(lor)
        out.append((prod(*fac), dict(chain=chain_col, f=fx, fixed=fixed, mode=mode)))
    return out


def colour_coeffs(spec, deg):
    vals = {N: colour_value(spec["chain"], spec["f"], spec["fixed"], spec["mode"], N) for N in (2, 3, 4, 5)}
    return fit(vals, deg)


def times_scalar(c1, s):
    """one-loop colour (C2, CA) coefficients times scalar 'C2'/'CA' -> two-loop basis"""
    z = (Fr(0), Fr(0))
    if s == "C2":
        return [c1[0], c1[1], z]
    return [z, c1[0], c1[1]]


def evaluate(g, extmom, kind, bm, deg, ymbar=False):
    """returns dict basis-name -> sympy Laurent expansion up to eps^0 (CT coefficients included)"""
    upto = 1 if (g.ct and any(s for (_, _, s) in g.ct)) else 0
    tot = {}
    for terms, spec in build(g, extmom, kind, bm, ymbar):
        ip = terms[0].ip
        assert all((t.ip - ip) % 2 == 0 for t in terms)
        odd = ip % 2 == 1
        if odd:
            terms = prod(terms, [T(pconst(1), 1)])
        raw = compute(terms, bm, g.nloop, upto)
        if g.ct is None:
            cols = [(1, colour_coeffs(spec, deg))]
            vals = [raw]
        else:
            col1 = colour_coeffs(spec, deg - 1)
            cols, vals = [], []
            for s, coef, sing in g.ct:
                cols.append((1, times_scalar(col1, s)))
                vals.append(sp.expand(coef * (raw / ep if sing else raw)))
        for (_, cc), val in zip(cols, vals):
            val = sp.expand(sp.series(val, ep, 0, 1).removeO()) if g.ct else val
            for bname, (re_, im_) in zip(BNAMES[deg], cc):
                # true colour = re + i im ; computed integrand carries an extra i if odd
                if odd:
                    assert re_ == 0, (g.name, cc)
                    w = sp.Rational(im_.numerator, im_.denominator)     # (i im)/i
                else:
                    assert im_ == 0, (g.name, cc)
                    w = sp.Rational(re_.numerator, re_.denominator)
                if w != 0:
                    tot[bname] = sp.expand(tot.get(bname, 0) + w * val)
    return tot

"""refL4: topologies as graphs (no momentum routing by hand: build.route does it).

Fermion self-energy parents psibar(p) ... psi(p); vertex = zero-momentum external gluon inserted on every propagator
and every three-gluon vertex of the parents (derivative of the background-field self-energy, parent symmetry factor);
one-loop vertex graphs with one one-loop counterterm.
Rbar c psi: the ten 1PI two-loop graphs (enumeration: n_f fermion-line vertices, n_c ghost-line vertices, see report),
one-loop graph with each one-loop counterterm.
"""
import sys
import os
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from fractions import Fraction as Fr
import sympy as sp
from build import Graph, LEGS, xi, new_idx

LEGS["R"] = ("fin", "cin", "src")
R = sp.Rational


# ---------------------------------------------------------------- one-loop counterterm coefficients (units a)
def CT(name, sc):
    """list of (colour scalar, coefficient (sympy in xi), singular?) ; sc 'N' or 'B'"""
    if name == "kin":
        t = [("C2", -xi, True)]
        if sc == "B":
            t.append(("C2", (5 + xi) / 6, False))
        return t
    if name == "vtx":
        return [("C2", -xi, True), ("CA", -(3 + xi) / 4, True)]
    if name == "gg":
        return [("CA", R(13, 6) - xi / 2, True)]
    if name == "ggg":
        return [("CA", R(17, 12) - 3 * xi / 4, True)]
    if name == "cc":
        return [("CA", (3 - xi) / 4, True)]
    if name == "ccg":
        return [("CA", -xi / 2, True)]
    if name == "R":
        t = [("CA", -xi / 2, True)]
        if sc == "B":
            t.append(("CA", -xi / 4, False))
        return t
    raise ValueError(name)


# ---------------------------------------------------------------- self-energy parents
def line(g, names):
    """fermion line, names left (psibar) to right (psi): qqg vertices; edges right -> left"""
    for n in names:
        g.v(n, "qqg")
    for a, b in zip(names[1:], names[:-1]):
        g.e("f", (a, "fout"), (b, "fin"))
    g.ext[(names[0], "fout")] = ("mp", None)
    g.ext[(names[-1], "fin")] = ("p", None)


def se1():
    g = Graph("SE1", 1)
    line(g, ["F1", "F2"])
    g.e("g", ("F1", "g"), ("F2", "g"))
    return g


def se_rainbow():
    g = Graph("rainbow", 2)
    line(g, ["F1", "F2", "F3", "F4"])
    g.e("g", ("F1", "g"), ("F4", "g"))
    g.e("g", ("F2", "g"), ("F3", "g"))
    return g


def se_crossed():
    g = Graph("crossed", 2)
    line(g, ["F1", "F2", "F3", "F4"])
    g.e("g", ("F1", "g"), ("F3", "g"))
    g.e("g", ("F2", "g"), ("F4", "g"))
    return g


def se_gloop():
    g = Graph("gluonloop", 2)
    line(g, ["F1", "F2"])
    g.v("G1", "ggg"); g.v("G2", "ggg")
    g.e("g", ("F1", "g"), ("G1", "g1"))
    g.e("g", ("G2", "g1"), ("F2", "g"))
    g.e("g", ("G1", "g2"), ("G2", "g2"))
    g.e("g", ("G1", "g3"), ("G2", "g3"))
    g.const = Fr(1, 2)
    return g


def se_hloop():
    g = Graph("ghostloop", 2)
    line(g, ["F1", "F2"])
    g.v("Y1", "ccg"); g.v("Y2", "ccg")
    g.e("g", ("F1", "g"), ("Y1", "g"))
    g.e("g", ("Y2", "g"), ("F2", "g"))
    g.e("c", ("Y1", "cout"), ("Y2", "cin"))
    g.e("c", ("Y2", "cout"), ("Y1", "cin"))
    g.const = Fr(-1)
    return g


def se_3g():
    g = Graph("threegluon", 2)
    line(g, ["F1", "F2", "F3"])
    g.v("X", "ggg")
    g.e("g", ("F1", "g"), ("X", "g1"))
    g.e("g", ("F2", "g"), ("X", "g2"))
    g.e("g", ("F3", "g"), ("X", "g3"))
    return g


SE2 = [se_rainbow, se_crossed, se_gloop, se_hloop, se_3g]


# ---------------------------------------------------------------- operations
def _split(g, n, vname, typ, inleg, outleg, suffix):
    h = g.copy(suffix)
    kind, a, b = h.edges[n]
    h.v(vname, typ)
    h.edges[n] = (kind, a, (vname, inleg))
    h.edges.insert(n + 1, (kind, (vname, outleg), b))
    return h


def ext_insertions(g):
    """all zero-momentum external-gluon insertions; returns list of graphs (g.mu set)"""
    mu = new_idx("MU")
    out = []
    for n, (kind, a, b) in enumerate(g.edges):
        X = "X%d" % n
        if kind == "f":
            h = _split(g, n, X, "qqg", "fin", "fout", "|xf%d" % n)
            h.ext[(X, "g")] = ("0", "a")
        elif kind == "g":
            h = _split(g, n, X, "ggg", "g1", "g2", "|xg%d" % n)
            h.ext[(X, "g3")] = ("0", "a")
        else:
            h = _split(g, n, X, "ccg", "cin", "cout", "|xc%d" % n)
            h.ext[(X, "g")] = ("0", "a")
        h.mu = mu
        out.append(h)
    for vn, vd in g.verts.items():
        if vd["type"] == "ggg":
            h = g.copy("|x4%s" % vn)
            h.verts[vn] = dict(type="gggg")
            h.ext[(vn, "g4")] = ("0", "a")
            h.mu = mu
            out.append(h)
    return out


def ct_insertions(g, sc, ymbar=False):
    """all one-loop counterterm insertions into the one-loop graph g"""
    out = []
    for n, (kind, a, b) in enumerate(g.edges):
        if kind == "f":
            h = _split(g, n, "KC%d" % n, "kct", "fin", "fout", "|kin%d" % n)
            h.ct = CT("kin", sc)
        elif kind == "g":
            h = _split(g, n, "GC%d" % n, "gct", "g1", "g2", "|gct%d" % n)
            h.verts["GC%d" % n]["bar"] = ymbar
            h.ct = CT("gg", sc)
        else:
            h = _split(g, n, "CC%d" % n, "cct", "cin", "cout", "|cct%d" % n)
            h.verts["CC%d" % n]["bar"] = ymbar
            h.ct = CT("cc", sc)
        out.append(h)
    for vn, vd in g.verts.items():
        t = vd["type"]
        h = g.copy("|ct%s" % vn)
        if t == "qqg":
            h.ct = CT("vtx", sc)
        elif t == "ggg":
            h.ct = CT("ggg", sc)
            h.verts[vn]["bar"] = ymbar
        elif t == "ccg":
            h.ct = CT("ccg", sc)
            h.verts[vn]["bar"] = ymbar
        elif t == "R":
            h.ct = CT("R", sc)
        else:
            continue
        out.append(h)
    return out


# ---------------------------------------------------------------- Rbar c psi
def rc_graph(name, nloop, fl, gh, gluons, extra=None, const=1):
    """fl: fermion-line qqg vertices from psi (first) to Rbar; gh: ghost-line ccg vertices from c (first) to Rbar;
    gluons: list of (leg, leg) gluon edges; extra: list of (vertex, type)"""
    g = Graph(name, nloop)
    g.v("R", "R")
    for n in fl:
        g.v(n, "qqg")
    for n in gh:
        g.v(n, "ccg")
    for n, t in (extra or []):
        g.v(n, t)
    seq = fl + ["R"]
    for a, b in zip(seq[:-1], seq[1:]):
        g.e("f", (a, "fout"), (b, "fin"))
    seq = gh + ["R"]
    for a, b in zip(seq[:-1], seq[1:]):
        g.e("c", (a, "cout"), (b, "cin"))
    for a, b in gluons:
        g.e("g", a, b)
    g.const = Fr(const)
    return g


def rc_set(kin):
    """kin 1: Rbar(-p) c(0) psi(p);  kin 2: Rbar(-p) c(p) psi(0).  returns (one-loop graph, two-loop list)"""
    def fin(g):
        mc, mpsi = ("0", "p") if kin == 1 else ("p", "0")
        first_f = [v for v in g.verts if g.verts[v]["type"] == "qqg" and v.startswith("F")]
        # psi enters at the first fermion vertex of the list, c at the first ghost vertex
        g.ext[(g._f0, "fin")] = (mpsi, None)
        g.ext[(g._c0, "cin")] = (mc, "b")
        g.ext[("R", "src")] = ("mp", None)
        return g

    def mk(name, nloop, fl, gh, gluons, extra=None, const=1):
        g = rc_graph(name, nloop, fl, gh, gluons, extra, const)
        g._f0, g._c0 = fl[0], gh[0]
        return fin(g)

    g = lambda v, l="g": (v, l)
    one = mk("RC1", 1, ["Fa"], ["Ya"], [(g("Fa"), g("Ya"))])
    two = [
        mk("a2", 2, ["Fa", "Fb", "Fc"], ["Ya"], [(g("Ya"), g("Fa")), (g("Fb"), g("Fc"))]),
        mk("a3", 2, ["Fa", "Fb", "Fc"], ["Ya"], [(g("Ya"), g("Fb")), (g("Fa"), g("Fc"))]),
        mk("dl", 2, ["Fa", "Fb"], ["Ya", "Yb"], [(g("Fa"), g("Ya")), (g("Fb"), g("Yb"))]),
        mk("dc", 2, ["Fa", "Fb"], ["Ya", "Yb"], [(g("Fa"), g("Yb")), (g("Fb"), g("Ya"))]),
        mk("g1", 2, ["Fa"], ["Ya", "Yb", "Yc"], [(g("Fa"), g("Ya")), (g("Yb"), g("Yc"))]),
        mk("g2", 2, ["Fa"], ["Ya", "Yb", "Yc"], [(g("Fa"), g("Yb")), (g("Ya"), g("Yc"))]),
        mk("b", 2, ["Fa", "Fb"], ["Ya"], [(g("Fa"), g("X", "g1")), (g("Fb"), g("X", "g2")), (g("Ya"), g("X", "g3"))],
           extra=[("X", "ggg")]),
        mk("e", 2, ["Fa"], ["Ya", "Yb"], [(g("Fa"), g("X", "g1")), (g("Ya"), g("X", "g2")), (g("Yb"), g("X", "g3"))],
           extra=[("X", "ggg")]),
        mk("cg", 2, ["Fa"], ["Ya"], [(g("Fa"), g("G1", "g1")), (g("G2", "g1"), g("Ya")), (g("G1", "g2"), g("G2", "g2")),
                                     (g("G1", "g3"), g("G2", "g3"))], extra=[("G1", "ggg"), ("G2", "ggg")], const=Fr(1, 2)),
    ]
    h = rc_graph("cgh", 2, ["Fa"], ["Ya"], [(g("Fa"), g("H1")), (g("H2"), g("Ya"))], extra=[("H1", "ccg"), ("H2", "ccg")],
                 const=-1)
    h.e("c", ("H1", "cout"), ("H2", "cin"))
    h.e("c", ("H2", "cout"), ("H1", "cin"))
    h._f0, h._c0 = "Fa", "Ya"
    two.append(fin(h))
    return one, two

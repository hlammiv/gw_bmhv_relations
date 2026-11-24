"""
J13e diagrams (own routing and topologies; token language of hvsplit.py).

s -> d g*(Q): gluon outgoing Q (Q.Q = 1, 4-dim), sbar outgoing p_s, d incoming Q + p_s; p_s = 0 ('M0'), or first
derivative in p_s^rh ('M1', only the open s/d segment depends on p_s).  Euclidean rules: quark propagator
-i pslash/p^2 (p along the fermion flow, which runs right -> left in a string), gluon vertex +i gamma, gluon
propagator (delta - eta l l/l^2)/l^2, closed loop -1.  Couplings and colour applied by the callers.

Operators (P_L normalization, Gamma1 x Gamma2 with Gamma1 next to sbar):
  Q1 (open, colour crossed (sbar_a u_b)(ubar_b d_a)):  Gamma1 = gbar^mu P_L, Gamma2 = gbar_mu P_L   (VLL)
  Qt5 (open, colour crossed) = -2 (sbar P_R u)(ubar P_L d)  (4-dim Fierz image of Q5 = (sbar d)_L (ubar u)_R)
  Qt1 / Q5 (closed, (sbar d)(ubar u), colour singlet bilinears): Gamma_A = gbar^mu P_L, Gamma_B = gbar_mu P_L(sA)
     with P_L(sA) = (1 - sA g5)/2: sA = 1 is V-A (Qt1), sA = -1 is V+A (Q5)
In HV the operator index mu is four-dimensional ('4'); in NDR d-dimensional ('D').
"""
from hvsplit import run, ep, eta, sA
import sympy as sp

Q = {"Q": 1}


def G4(n):
    return ("g", n, "4")


def GD(n):
    return ("g", n, "D")


def S(v):
    return ("s", dict(v))


PL = ("PL", "1")
PR = ("PR", "1")


def ops(name, scheme):
    k = "4" if scheme == "HV" else "D"
    if name == "VLL":
        return [("g", "mu", k), PL], [("g", "mu", k), PL], "1"
    if name == "SLR":      # Qt5 = -2 (sbar P_R u)(ubar P_L d)
        return [PR], [PL], "(-2)"
    if name == "CL":       # closed: Gamma_A, Gamma_B
        return [("g", "mu", k), PL], [("g", "mu", k), ("PL", "sA")], "1"
    raise ValueError(name)


# -------------------------------------------------------------- projectors (Tr[Pi P_R M])
PROJ0 = {"PV": [([G4("al")], "1")], "PQ": [([S(Q)], "Q(al)")]}
PROJ1 = {
    "P1": [([G4("al")], "Q(rh)")],
    "P2": [([G4("rh")], "Q(al)")],
    "P3": [([S(Q)], "d_(al,rh)")],
    "P4": [([G4("rh"), G4("al"), S(Q)], "1"), ([S(Q), G4("al"), G4("rh")], "(-1)")],
    "P5": [([S(Q)], "Q(al)*Q(rh)")],
}


def withproj(pre, body):
    p = pre + [PR]
    return [("PROJ", len(p))] + p + body


def a0(pv, pq):
    """p_s = 0: M = A gbar^al P_L + B q^al qslash P_L;  PV = 8A + 2B, PQ = 2A + 2B (q^2 = 1)."""
    return (pv - pq) / 6, (4 * pq - pv) / 6


# -------------------------------------------------------------- one-loop penguins
def open_pen(X, Y, fac, proj, scheme, tag):
    """sbar X S(p1-Q) i g^al S(p1) Y d, phase (-i)^2 i = -i."""
    terms = []
    for pre, pf in PROJ0[proj]:
        line = withproj(pre, X + [S({"p1": 1, "Q": -1}), G4("al"), S({"p1": 1})] + Y)
        terms.append(("%s*%s" % (fac, pf), [line]))
    return -sp.I * run(terms, {"p1": 1, "p2": 1}, ["vx(Q,p2,-p1)", "vx(p1,-p2,-Q)"], scheme, 2, tag)


def closed_pen(X, Y, fac, proj, scheme, tag):
    """sbar X d (-1) Tr[Y S(p1) i g^al S(p1+Q)], phase (-i)^2 i (-1) = i."""
    terms = []
    for pre, pf in PROJ0[proj]:
        l1 = withproj(pre, X)
        l2 = [("CLOSED",)] + Y + [S({"p1": 1}), G4("al"), S({"p1": 1, "Q": 1})]
        terms.append(("%s*%s" % (fac, pf), [l1, l2]))
    return sp.I * run(terms, {"p1": 1, "p2": 1}, ["vx(Q,p1,-p2)", "vx(p2,-p1,-Q)"], scheme, 2, tag)


# -------------------------------------------------------------- two-loop open insertion (Q1 / Qt5 type)
OPEN_TYPES = ["dBA", "dAB", "sBA", "sAB"]
# (line structure: same-line or cross-line vertex subgraph, sigma1 sigma2)
OPEN_INFO = {"dBA": ("cross", -1), "dAB": ("same", 1), "sBA": ("same", 1), "sAB": ("cross", -1)}
OPEN_TOPO = {
    "dBA": ({"p1": 1, "p2": 1, "p3": 1, "p4": 1, "p5": 1},
            ["vx(Q,-p3,-p2)", "vx(p3,p1,-p5)", "vx(p2,p4,-p1)", "vx(p5,-p4,-Q)"]),
    "dAB": ({"p1": 1, "p2": 1, "p3": 1, "p4": 1, "p5": 1},
            ["vx(Q,-p3,-p2)", "vx(p3,p1,-p5)", "vx(p4,-p1,-Q)", "vx(p5,p2,-p4)"]),
    "sBA": ({"p1": 1, "p2": 2, "p4": 1, "p5": 1},
            ["vx(Q,p1,-p2,-p5)", "vx(p2,p4,-p1)", "vx(p5,-p4,-Q)"]),
    "sAB": ({"p1": 1, "p2": 2, "p4": 1, "p5": 1},
            ["vx(Q,p1,-p2,-p5)", "vx(p4,-p1,-Q)", "vx(p5,p2,-p4)"]),
}


def open_body(t, G1, G2, seg):
    """string without projector; seg = tokens replacing the open s/d segment propagator."""
    side, order = t[0], t[1:]
    if order == "BA":
        u = [S({"p1": 1}), GD("nu"), S({"p1": 1, "p2": -1}), G4("al"), S({"p1": 1, "p2": -1, "Q": 1})]
    else:
        u = [S({"p1": 1}), G4("al"), S({"p1": 1, "Q": 1}), GD("nu"), S({"p1": 1, "Q": 1, "p2": -1})]
    if side == "d":
        return G1 + u + G2 + seg + [GD("nu")]
    return [GD("nu")] + seg + G1 + u + G2


def open_bare(t, opname, proj, scheme, depth=3):
    G1, G2, ofac = ops(opname, scheme)
    side = t[0]
    K = {"Q": 1, "p2": -1} if side == "d" else {"p2": 1}
    Kden = "p3.p3" if side == "d" else "p2.p2"
    Kvec = "(Q(rh)-lb2(rh))" if side == "d" else "lb2(rh)"
    if proj in PROJ0:
        prs, segs = PROJ0[proj], [([S(K)], "1")]
    else:
        prs, segs = PROJ1[proj], [([G4("rh")], "1"), ([S(K)], "(-2)*%s/%s" % (Kvec, Kden))]
    terms = []
    for pre, pf in prs:
        for seg, sf in segs:
            body = open_body(t, G1, G2, seg)
            terms.append(("%s*%s*%s" % (ofac, pf, sf), [withproj(pre, body)]))
            bodyX = [S({"p2": 1}) if x == GD("nu") else x for x in body]
            terms.append(("%s*%s*%s*(-eta)/p2.p2" % (ofac, pf, sf), [withproj(pre, bodyX)]))
    dens, vxs = OPEN_TOPO[t]
    tag = "obare_%s_%s_%s_%s" % (t, opname, proj, scheme)
    return -sp.I * run(terms, dens, vxs, scheme, depth, tag)


def open_ct_structure(t, opname, scheme):
    G1, G2, ofac = ops(opname, scheme)
    r = [GD("ro"), GD("nu")]
    if t == "dBA":
        return G1 + r, G2 + r, ofac
    if t == "dAB":
        return G1, [GD("nu"), GD("ro")] + G2 + r, ofac
    if t == "sBA":
        return [GD("nu"), GD("ro")] + G1 + r, G2, ofac
    if t == "sAB":
        return [GD("nu"), GD("ro")] + G1, [GD("nu"), GD("ro")] + G2, ofac
    raise ValueError(t)


def open_pen_full(t, opname, proj, scheme):
    X, Y, f = open_ct_structure(t, opname, scheme)
    return open_pen(X, Y, f, proj, scheme, "openPF_%s_%s_%s_%s" % (t, opname, proj, scheme))


def open_pen_tree(opname, proj, scheme):
    G1, G2, f = ops(opname, scheme)
    return open_pen(G1, G2, f, proj, scheme, "openPQ_%s_%s_%s" % (opname, proj, scheme))


# -------------------------------------------------------------- two-loop closed insertion (Qt1 / Q5), J13b classes
CL_TYPES = [("d", "A"), ("d", "B"), ("s", "A"), ("s", "B")]
CL_SIG = {("d", "A"): -1, ("d", "B"): 1, ("s", "A"): 1, ("s", "B"): -1}       # sigma1 sigma2
CL_SAME = {("d", "A"): True, ("d", "B"): False, ("s", "A"): False, ("s", "B"): True}   # same-order cross-line


def cl_topo(side, orient):
    if side == "d":
        dens = {"p1": 1, "p2": 1, "p3": 1, "p4": 1, "p5": 1}
        vxs = (["vx(Q,-p3,-p2)", "vx(p3,p4,-p1)", "vx(p2,p5,-p4)", "vx(p1,-p5,-Q)"] if orient == "A" else
               ["vx(Q,-p3,-p2)", "vx(p3,p4,-p5)", "vx(p2,p5,-p1)", "vx(p1,-p4,-Q)"])
    else:
        dens = {"p1": 1, "p2": 2, "p4": 1, "p5": 1}
        vxs = (["vx(Q,p4,-p1,-p2)", "vx(p2,p5,-p4)", "vx(p1,-p5,-Q)"] if orient == "A" else
               ["vx(Q,p4,-p5,-p2)", "vx(p2,p5,-p1)", "vx(p1,-p4,-Q)"])
    return dens, vxs


def cl_loop(orient, GB):
    if orient == "A":
        return [("CLOSED",)] + GB + [S({"p1": 1, "Q": -1, "p2": 1}), GD("nu"), S({"p1": 1, "Q": -1}), G4("al"), S({"p1": 1})]
    return [("CLOSED",)] + GB + [S({"p1": 1, "Q": -1}), G4("al"), S({"p1": 1}), GD("nu"), S({"p1": 1, "p2": -1})]


def cl_bare(side, orient, proj, scheme="HV", depth=3):
    GA, GB, f = ops("CL", scheme)
    K = {"Q": 1, "p2": -1} if side == "d" else {"p2": 1}
    Kden = "p3.p3" if side == "d" else "p2.p2"
    Kvec = "(Q(rh)-lb2(rh))" if side == "d" else "lb2(rh)"
    if proj in PROJ0:
        prs, segs = PROJ0[proj], [([S(K)], "1")]
    else:
        prs, segs = PROJ1[proj], [([G4("rh")], "1"), ([S(K)], "(-2)*%s/%s" % (Kvec, Kden))]
    terms = []
    for pre, pf in prs:
        for seg, sf in segs:
            op = GA + seg + [GD("nu")] if side == "d" else [GD("nu")] + seg + GA
            lp = cl_loop(orient, GB)
            terms.append(("%s*%s" % (pf, sf), [withproj(pre, op), lp]))
            opX = [S({"p2": 1}) if x == GD("nu") else x for x in op]
            lpX = [S({"p2": 1}) if x == GD("nu") else x for x in lp]
            terms.append(("%s*%s*(-eta)/p2.p2" % (pf, sf), [withproj(pre, opX), lpX]))
    dens, vxs = cl_topo(side, orient)
    return sp.I * run(terms, dens, vxs, scheme, depth, "cbare_%s%s_%s_%s" % (side, orient, proj, scheme))


def cl_pen_full(side, orient, proj, scheme="HV"):
    GA, GB, f = ops("CL", scheme)
    X = GA + [GD("ro"), GD("nu")] if side == "d" else [GD("nu"), GD("ro")] + GA
    Y = GB + [GD("ro"), GD("nu")] if orient == "A" else [GD("nu"), GD("ro")] + GB
    return closed_pen(X, Y, f, proj, scheme, "clPF_%s%s_%s_%s" % (side, orient, proj, scheme))


def cl_pen_tree(proj, scheme="HV"):
    GA, GB, f = ops("CL", scheme)
    return closed_pen(GA, GB, f, proj, scheme, "clPQ_%s_%s" % (proj, scheme))


# -------------------------------------------------------------- two-gluon L x A class (four-quark, IR rearranged)
# momentum Q in at q (h1), out at sbar (operator point O); d and qbar at zero momentum.
# gluon from h1 carries l2 (index na), gluon from h2 carries Q - l2 (index nb, same momentum as the q propagator).
LA_TYPES = ["A", "B"]
LA_TOPO = {
    "A": ({"p1": 1, "p2": 1, "p3": 2, "p4": 1, "p5": 1},
          ["vx(Q,-p2,-p3)", "vx(p2,p4,-p1)", "vx(p3,p5,-p4)", "vx(p1,-p5,-Q)"]),
    "B": ({"p1": 1, "p2": 1, "p3": 2, "p4": 1, "p5": 1},
          ["vx(Q,-p2,-p3)", "vx(p3,p4,-p1)", "vx(p2,p5,-p4)", "vx(p1,-p5,-Q)"]),
}


def la_uline(c):
    if c == "A":
        return [S({"p1": 1}), GD("na"), S({"p1": 1, "p2": -1}), GD("nb"), S({"p1": 1, "Q": -1})]
    return [S({"p1": 1}), GD("nb"), S({"p1": 1, "Q": -1, "p2": 1}), GD("na"), S({"p1": 1, "Q": -1})]


QLINE = [GD("nb"), S({"Q": 1, "p2": -1}), GD("na")]
PQV = {"V": [G4("ka")], "A": [("g5",), G4("ka")]}


def _gauge_variants(lines):
    """Feynman + gauge parts of the two gluons: na (momentum p2), nb (momentum p3 = Q - p2)."""
    out = []
    for ga in (0, 1):
        for gb in (0, 1):
            L2 = []
            for L in lines:
                M = []
                for x in L:
                    if ga and x == GD("na"):
                        M.append(S({"p2": 1}))
                    elif gb and x == GD("nb"):
                        M.append(S({"Q": 1, "p2": -1}))
                    else:
                        M.append(x)
                L2.append(M)
            f = ("*(-eta)/p2.p2" if ga else "") + ("*(-eta)/p3.p3" if gb else "")
            out.append((f, L2))
    return out


def la_open(c, opname, qproj, scheme, depth=2):
    """open insertion (Q1 / Qt5): sbar G1 [u-line] G2 d  x  qbar [q-line] q, phase (-i)^4 i^4 = 1."""
    G1, G2, f = ops(opname, scheme)
    s_line = [("PROJ", 2), G4("ka"), PR] + G1 + la_uline(c) + G2
    qp = PQV[qproj]
    q_line = [("PROJ", len(qp))] + qp + QLINE
    terms = [("%s%s" % (f, gf), L) for gf, L in _gauge_variants([s_line, q_line])]
    dens, vxs = LA_TOPO[c]
    return run(terms, dens, vxs, scheme, depth, "la_open_%s_%s_%s_%s" % (c, opname, qproj, scheme))


def la_closed(c, qproj, scheme="HV", depth=2):
    """closed insertion (Qt1 / Q5): sbar G_A d x (-1)Tr[G_B u-loop] x qbar [q-line] q, phase -1."""
    GA, GB, f = ops("CL", scheme)
    s_line = [("PROJ", 2), G4("ka"), PR] + GA
    loop = [("CLOSED",)] + GB + la_uline(c)
    qp = PQV[qproj]
    q_line = [("PROJ", len(qp))] + qp + QLINE
    terms = [("1%s" % gf, L) for gf, L in _gauge_variants([s_line, loop, q_line])]
    dens, vxs = LA_TOPO[c]
    return -run(terms, dens, vxs, scheme, depth, "la_closed_%s_%s_%s" % (c, qproj, scheme))

"""
J13b diagrams: closed-loop insertion of Qt1 = (sbar d)_{V-A} (ubar u)_{V-A} into the s -> d g* vertex at two loops,
its one-loop counterterm diagrams, and the one-loop calibration penguins.

Kinematics: gluon outgoing Q (Q.Q = 1, four-dimensional), sbar outgoing p_s, d incoming Q + p_s; p_s = 0 for the
'M0' projections, first derivative in p_s (index rh) for the 'M1' projections.
Operator vertex: open string Gamma_A = g^mu P_L, loop string Gamma_B = g_mu P_L; opt '4': four-dimensional mu
(gbar_mu P_L, the operators of trackK2/BJLW HV), opt 'D': d-dimensional mu.
Two-loop class (complete for the colour-singlet u loop, see the note): internal gluon l2 = p2 from the open line
(side 'd': between the operator and the incoming d; side 's': between the operator and sbar) to the u loop;
orientation 'A': internal gluon vertex right after Gamma_B in the trace, 'B': right before.
"""
from engine import run, ep, eta, sA
import sympy as sp

Q = {"Q": 1}


def mu_tokens(opt):
    if opt == "4":
        return ("m4a", "m4b", "LINK(m4a,m4b)")
    return ("mu", "mu", "1")


# projectors: name -> (prefix tokens on the open line, FORM factor); used with the gluon index 'al'
# L-chirality projection Tr[Pi P_R M]; the P_R is merged with the operator vertex by chain() (one gamma5 per trace).
PROJ0 = {
    "PV": ([("g", "be")], "LINK(al,be)"),
    "PQ": ([("s", Q)], "Q(al)"),
}
PROJ1 = {
    "P1": [([("g", "be")], "LINK(al,be)*Q(rh)")],
    "P2": [([("g", "be")], "Q(al)*LINK(rh,be)")],
    "P3": [([("s", Q)], "LINK(al,rh)")],
    "P4": [([("g", "be1"), ("g", "be2"), ("s", Q)], "LINK(rh,be1)*LINK(al,be2)"),
           ([("s", Q), ("g", "be2"), ("g", "be1")], "(-1)*LINK(rh,be1)*LINK(al,be2)")],
    "P5": [([("s", Q)], "Q(al)*Q(rh)")],
}


def chain(pre, op):
    """Tr[Pi P_R op] with op = gbar_mu P_L ... (operator next to sbar):  P_R gbar_mu P_L = gbar_mu P_L;
    op = ... gbar_mu P_L (operator next to d), Pi odd and four-dimensional: Tr[Pi P_R X P_L] = Tr[Pi P_R X]."""
    if len(op) >= 2 and op[0][0] == "g" and op[0][1] == "m4a" and op[1] == ("PL", 1):
        return pre + op
    if len(op) >= 2 and op[-2][0] == "g" and op[-2][1] == "m4a" and op[-1] == ("PL", 1):
        return pre + [("PR", 1)] + op[:-1]
    raise ValueError("operator vertex not at an end of the open line")
# Larin variant: vector projections only (no gamma5 in the projector), every index d-dimensional
PROJ0L = {"PV": ([("g", "be")], "d_(al,be)"), "PQ": ([("s", Q)], "Q(al)")}


def loop_tokens(orient, mB):
    G = [("g", mB), ("PL", "sA")]
    if orient == "A":   # Tr[G_B S(p4=p1-Q+p2) g^nup S(p5=p1-Q) g^al S(p1)]
        return G + [("s", {"p1": 1, "Q": -1, "p2": 1}), ("g", "nup"), ("s", {"p1": 1, "Q": -1}), ("g", "al"),
                    ("s", {"p1": 1})]
    return G + [("s", {"p1": 1, "Q": -1}), ("g", "al"), ("s", {"p1": 1}), ("g", "nup"), ("s", {"p1": 1, "p2": -1})]


def topo(side, orient):
    if side == "d":
        dens = {"p1": 1, "p2": 1, "p3": 1, "p4": 1, "p5": 1}
        vxs = (["vx(Q,-p3,-p2)", "vx(p3,p4,-p1)", "vx(p2,p5,-p4)", "vx(p1,-p5,-Q)"] if orient == "A" else
               ["vx(Q,-p3,-p2)", "vx(p3,p4,-p5)", "vx(p2,p5,-p1)", "vx(p1,-p4,-Q)"])
    else:
        dens = {"p1": 1, "p2": 2, "p4": 1, "p5": 1}
        vxs = (["vx(Q,p4,-p1,-p2)", "vx(p2,p5,-p4)", "vx(p1,-p5,-Q)"] if orient == "A" else
               ["vx(Q,p4,-p5,-p2)", "vx(p2,p5,-p1)", "vx(p1,-p4,-Q)"])
    return dens, vxs


def open_tokens(side, mA, deriv):
    """open line without projector. deriv: None (p_s = 0) or 1 / 2 (the two terms of dS/dp_s^rh)."""
    K = {"Q": 1, "p2": -1} if side == "d" else {"p2": 1}
    Kden = "p3.p3" if side == "d" else "p2.p2"
    Kvec = "(Q(rh)-p2(rh))" if side == "d" else "p2(rh)"
    if deriv is None:
        prop, fac = [("s", K)], "1"
    elif deriv == 1:
        prop, fac = [("g", "rh")], "1"
    else:
        prop, fac = [("s", K)], "(-2)*%s/%s" % (Kvec, Kden)
    if side == "d":
        return [("g", mA), ("PL", 1)] + prop + [("g", "nu")], fac
    return [("g", "nu")] + prop + [("g", mA), ("PL", 1)], fac


def bare(side, orient, opt, proj, scheme="HV", depth=3):
    """two-loop bare diagram, Dirac part times phase.  phase: open (-i)(i)=1, loop (-i)^3 (i)^2 (-1) = i."""
    mA, mB, lk = mu_tokens(opt)
    dens, vxs = topo(side, orient)
    lp = loop_tokens(orient, mB)
    terms = []
    pr_list = ([PROJ0[proj]] if proj in PROJ0 else PROJ1[proj]) if scheme == "HV" else [PROJ0L[proj]]
    derivs = [None] if proj in PROJ0 else [1, 2]
    for pre, pfac in pr_list:
        for dv in derivs:
            op, ofac = open_tokens(side, mA, dv)
            # Feynman part: nup = nu
            lpF = [("g", "nu") if t == ("g", "nup") else t for t in lp]
            terms.append(("%s*%s*%s" % (pfac, ofac, lk), chain(pre, op) if scheme == "HV" else pre + op, lpF))
            # gauge part: -eta l2_nu l2_nup / l2^2
            opX = [("s", {"p2": 1}) if t == ("g", "nu") else t for t in op]
            lpX = [("s", {"p2": 1}) if t == ("g", "nup") else t for t in lp]
            terms.append(("%s*%s*%s*(-eta)/p2.p2" % (pfac, ofac, lk), chain(pre, opX) if scheme == "HV" else pre + opX, lpX))
    tag = "bare_%s%s_%s_%s_%s" % (side, orient, opt, proj, scheme)
    return sp.I * run(terms, dens, vxs, scheme, depth, tag)


SIG = {("d", "A"): (-1, 1), ("d", "B"): (-1, -1), ("s", "A"): (1, 1), ("s", "B"): (1, -1)}
CFOUR = {("d", "A"): 16, ("d", "B"): 4, ("s", "A"): 4, ("s", "B"): 16}


def ct_structure(side, orient, opt):
    """UV strings of the vertex subgraph: l-slash -> g(ro) on both lines (pole: sigma1 sigma2/(4 ep) X (x) Y)."""
    mA, mB, lk = mu_tokens(opt)
    X = [("g", mA), ("PL", 1), ("g", "ro"), ("g", "nu")] if side == "d" else [("g", "nu"), ("g", "ro"), ("g", mA), ("PL", 1)]
    Y = [("g", mB), ("PL", "sA"), ("g", "ro"), ("g", "nu")] if orient == "A" else [("g", "nu"), ("g", "ro"), ("g", mB), ("PL", "sA")]
    return X, Y, lk


def pen(X, Y, lk, proj, scheme, tag, depth=2):
    """closed one-loop penguin of the structure X (x) Y: Tr[Y S(p1) g^al S(p1+Q)] (-1), phase (-i)^2 (i) (-1) = i."""
    pre, pfac = PROJ0[proj] if scheme == "HV" else PROJ0L[proj]
    lp = Y + [("s", {"p1": 1}), ("g", "al"), ("s", {"p1": 1, "Q": 1})]
    terms = [("%s*%s" % (pfac, lk), chain(pre, X) if scheme == "HV" else pre + X, lp)]
    dens = {"p1": 1, "p2": 1}
    vxs = ["vx(Q,p1,-p2)", "vx(p2,-p1,-Q)"]
    return sp.I * run(terms, dens, vxs, scheme, depth, tag, nloops=1)


def pen_full(side, orient, opt, proj, scheme="HV"):
    X, Y, lk = ct_structure(side, orient, opt)
    return pen(X, Y, lk, proj, scheme, "penF_%s%s_%s_%s_%s" % (side, orient, opt, proj, scheme))


def pen_tree(opt, proj, scheme="HV"):
    mA, mB, lk = mu_tokens(opt)
    return pen([("g", mA), ("PL", 1)], [("g", mB), ("PL", "sA")], lk, proj, scheme, "penQ_%s_%s_%s" % (opt, proj, scheme))


def open1(opt, proj, scheme="HV", nopl=False):
    """one-loop open penguin of Q2 = (sbar u)(ubar d): sbar G_A S(p1-Q) i g^al S(p1) G_B d, phase (-i)^2 i = -i."""
    mA, mB, lk = mu_tokens(opt)
    pre, pfac = PROJ0[proj] if scheme == "HV" else PROJ0L[proj]
    # Tr[Pi P_R gbar_mu P_L X g^mu P_L] = Tr[Pi gbar_mu P_L X g^mu]  (cyclic P_L, P_L Pi P_R = Pi P_R, P_R gbar P_L = gbar P_L)
    op = pre + [("g", mA), ("PL", 1), ("s", {"p1": 1, "Q": -1}), ("g", "al"), ("s", {"p1": 1}), ("g", mB)]
    terms = [("%s*%s" % (pfac, lk), op, None)]
    dens = {"p1": 1, "p2": 1}
    vxs = ["vx(Q,p2,-p1)", "vx(p1,-p2,-Q)"]
    return -sp.I * run(terms, dens, vxs, scheme, 2, "open1_%s_%s_%s" % (opt, proj, scheme), nloops=1)


def ndr_open1(proj):
    """NDR reference for the one-loop open penguin: anticommuting gamma5 moved to the right, P_L^2 = P_L, so the
    string is G^mu S g^al S G_mu P_L with all indices d-dimensional; vector projection only (Larin engine, no g5)."""
    pre, pfac = PROJ0L[proj]
    op = pre + [("g", "mu"), ("s", {"p1": 1, "Q": -1}), ("g", "al"), ("s", {"p1": 1}), ("g", "mu")]
    terms = [("%s*(1/2)" % pfac, op, None)]
    dens = {"p1": 1, "p2": 1}
    vxs = ["vx(Q,p2,-p1)", "vx(p1,-p2,-Q)"]
    return -sp.I * run(terms, dens, vxs, "LARIN", 2, "open1ndr_%s" % proj, nloops=1)

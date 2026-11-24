"""
Referee J13b: independent recomputation of the two-loop closed-loop (AVV) penguin of
Qt1 = (sbar gbar_mu P_L d)(ubar gbar^mu P_L u) into s -> d g*(Q), HV (BMHV), any covariant gauge.

Own conventions (Euclidean):  S(k) = -i kslash/k^2 (phase kept in python), quark-gluon vertex i gamma,
gluon propagator (delta - eta l l / l^2)/l^2, closed loop -1.  gamma5 = (1/24) eps_{abcd} g^a g^b g^c g^d,
eps four-dimensional, traces d-dimensional (FORM tracen).  Every four-dimensional index occurs once in the
Dirac strings; the eps tensors and every cross-object four-dimensional metric are number-labelled
placeholders (EPSN(j), DBN(j)) until all traces are done and every loop vector carrying a four-dimensional
index has been renamed to its bar vector pb_i.  Bar moments: barw.py (Wishart method).

Momenta: k = p1 (u loop), l = p2 (internal gluon), Q outgoing gluon (Q.Q = 1, four-dimensional),
d incoming Q + p, sbar outgoing p; p -> 0 and the first p derivative (index rD, four-dimensional).
Orientation A: Tr[G_B S(k) g^al S(k+Q) g^nu S(k+Q-l)];  orientation B: Tr[G_B S(k) g^nu S(k-l) g^al S(k-l+Q)].
Side d: sbar G_A S(Q+p-l) g^nu d;  side s: sbar g^nu S(p+l) G_A d.
"""
import os, sys, subprocess, json, hashlib, re
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import barw  # noqa: E402

FORM = os.path.expanduser("~/opt/form/bin/form")
FORCER = os.path.expanduser("~/opt/src/forcer")
WORK = os.path.join(HERE, "fw")
os.makedirs(WORK, exist_ok=True)
HDR = open(os.path.join(HERE, "..", "trackM4", "form_hdr.txt")).read().strip().split("\n")
ep, eta, sA = sp.symbols("ep eta sA")

N4 = 80
IDX4 = ["a%d" % i for i in range(1, N4 + 1)] + ["m1", "m2", "aP", "aL", "rP", "rD"]


class Ctx:
    def __init__(self):
        self.na = 0
        self.eps = []      # list of index 4-tuples
        self.db = []       # list of index pairs

    def g5(self, L):
        idx = ["a%d" % (self.na + i) for i in range(1, 5)]
        self.na += 4
        assert self.na <= N4
        self.eps.append(idx)
        return "EPSN(%d)*g_(%d,%s)/24" % (len(self.eps), L, ",".join(idx))

    def link(self, x, y):
        self.db.append((x, y))
        return "DBN(%d)" % len(self.db)


def sl(L, v):
    """slash of a linear combination given as string 'p1+Q-p2' -> sum of g_(L,..)"""
    terms = re.findall(r"([+-]?)(\w+)", v)
    return "(" + "".join("%sg_(%d,%s)" % (s if s else "+", L, nm) for s, nm in terms) + ")"


def bmtab(maxdeg=4):
    """FORM table of bar moments in terms of T11,T12,T22 with n = 3-2ep, k = 3."""
    lines = ["CTable BMT(0:%d,0:%d,0:%d);" % (maxdeg, maxdeg, maxdeg)]
    nn = 3 - 2 * ep
    for a in range(maxdeg + 1):
        for b in range(maxdeg + 1 - a):
            for c in range(maxdeg + 1 - a - b):
                mom = barw.moment(a, b, c)
                parts = []
                for (x, y, z), co in mom.items():
                    co = sp.factor(co.subs({barw.kdim: 3, barw.n: nn}))
                    num, den = sp.fraction(sp.together(co))
                    parts.append("rat(%s,%s)*T11^%d*T12^%d*T22^%d" % (sp.expand(num), sp.expand(den), x, y, z))
                lines.append("Fill BMT(%d,%d,%d) = %s;" % (a, b, c, "+".join(parts)))
    return "\n".join(lines).replace("**", "^")


_TAB = {}


def program(exprs, dens, vxs, tag, depth, hv=True):
    """exprs: dict name -> (Ctx, FORM string with traces 1 (open) and 2 (loop))."""
    if "t" not in _TAB:
        _TAB["t"] = bmtab()
    o = list(HDR) + ["#include- forcer.h", "Off Statistics;",
                     "S D,eta,sA,X1,X2,T11,T12,T22,tb11,tb12,tb22,VXD,x1,x2,x3;", "Dimension D;", "V pb1,pb2;",
                     "I %s;" % ",".join(x + "=4" for x in IDX4), "I nu,ro,mu,aN,bN,ix;",
                     "Set S4: %s;" % ",".join(IDX4), "CF EPSN,DBN,TB;", _TAB["t"]]
    for nm, (cx, s) in exprs.items():
        o.append("L %s = (%s)*VXD;" % (nm, s))
    o += ["tracen,2;", ".sort", "tracen,1;", ".sort",
          "id p1(ix?S4) = pb1(ix);", "id p2(ix?S4) = pb2(ix);", ".sort"]
    # placeholders: identical numbering in every expression is NOT guaranteed -> per-expression ids
    for nm, (cx, s) in exprs.items():
        o.append("if (expression(%s));" % nm)
        for j, idx in enumerate(cx.eps, 1):
            o.append("  id EPSN(%d) = e_(%s);" % (j, ",".join(idx)))
        for j, (x, y) in enumerate(cx.db, 1):
            o.append("  id DBN(%d) = d_(%s,%s);" % (j, x, y))
        o.append("endif;")
    o += ["contract;", ".sort",
          "id pb1.pb1 = X1^2 + tb11;", "id pb1.pb2 = X1*X2 + tb12;", "id pb2.pb2 = X2^2 + tb22;",
          "id pb1.Q = X1;", "id pb2.Q = X2;", "id p1.Q = X1;", "id p2.Q = X2;", "id Q.Q = 1;",
          "id pb1.p1 = ALARM1;", "id pb1.p2 = ALARM2;", "id pb2.p1 = ALARM3;", "id pb2.p2 = ALARM4;",
          ".sort", "PolyRatFun rat;", "id D = rat(4-2*ep,1);",
          "multiply TB(0,0,0);", "repeat id tb11*TB(x1?,x2?,x3?) = TB(x1+1,x2,x3);",
          "repeat id tb12*TB(x1?,x2?,x3?) = TB(x1,x2+1,x3);", "repeat id tb22*TB(x1?,x2?,x3?) = TB(x1,x2,x3+1);",
          "id TB(x1?,x2?,x3?) = BMT(x1,x2,x3);", ".sort",
          "id T11 = p1.p1 - X1^2;", "id T12 = p1.p2 - X1*X2;", "id T22 = p2.p2 - X2^2;",
          "id X1 = p1.Q;", "id X2 = p2.Q;",
          "id VXD = %s;" % "*".join(["1/p%s.p%s^%d" % (p[1:], p[1:], k) for p, k in dens.items()] + vxs), ".sort",
          "PolyRatFun;", "#call Forcer(msbarexpand=%d,keepzeta2)" % depth, "id Q.Q = 1;", "B ep,eta,sA;", ".sort"]
    for nm in exprs:
        o.append('#write <%s_%s.res> "(%%E)", %s' % (tag, nm, nm))
    o.append(".end")
    return "\n".join(o)


def parse(txt):
    txt = txt.replace("\n", "").replace(" ", "").replace("^", "**")
    loc = {"ep": ep, "eta": eta, "sA": sA, "z2": sp.pi ** 2 / 6, "z3": sp.zeta(3), "z4": sp.pi ** 4 / 90,
           "z5": sp.zeta(5), "i_": sp.I}
    return sp.expand(sp.sympify(txt, locals=loc))


def run(exprs, dens, vxs, tag, depth):
    prog = program(exprs, dens, vxs, tag, depth)
    h = hashlib.md5(prog.encode()).hexdigest()[:10]
    cache = os.path.join(WORK, "%s_%s.json" % (tag, h))
    if os.path.exists(cache):
        d = json.load(open(cache))
        return {k: sp.sympify(v, locals={"ep": ep, "eta": eta, "sA": sA}) for k, v in d.items()}
    fn = os.path.join(WORK, tag + ".frm")
    open(fn, "w").write(prog)
    r = subprocess.run([FORM, "-q", "-p", FORCER, "-t", WORK, tag + ".frm"], cwd=WORK,
                       capture_output=True, text=True, stdin=subprocess.DEVNULL)
    out = {}
    for nm in exprs:
        rf = os.path.join(WORK, "%s_%s.res" % (tag, nm))
        if not os.path.exists(rf):
            raise RuntimeError("FORM failed %s:\n%s" % (tag, (r.stdout + r.stderr)[-4000:]))
        out[nm] = parse(open(rf).read())
        os.remove(rf)
    if "ALARM" in (r.stdout + str(out)):
        raise RuntimeError("ALARM in " + tag)
    json.dump({k: str(v) for k, v in out.items()}, open(cache, "w"))
    return out


# ---------------------------------------------------------------- building blocks
def PL(cx, L, s="1"):
    return "(gi_(%d)-(%s)*%s)/2" % (L, s, cx.g5(L))


def proj0(cx, name):
    """p^0 projectors on trace 1: PV = gbar_aP (aP linked to the gluon index aL), PQ = Qslash Q^aL."""
    if name == "PV":
        return "g_(1,aP)", cx.link("aP", "aL")
    return "g_(1,Q)", "Q(aL)"


def proj1(cx, j):
    """O(p) projectors R_j^{al rho} (al <-> aL, rho <-> rD)."""
    if j == 1:
        return "g_(1,aP)", cx.link("aP", "aL") + "*Q(rD)"
    if j == 2:
        return "g_(1,rP)", cx.link("rP", "rD") + "*Q(aL)"
    if j == 3:
        return "g_(1,Q)", cx.link("aL", "rD")
    if j == 4:
        return "(g_(1,aP,rP,Q)-g_(1,Q,rP,aP))", cx.link("aP", "aL") + "*" + cx.link("rP", "rD")
    if j == 5:
        return "g_(1,Q)", "Q(aL)*Q(rD)"


def loop_str(cx, orient, gauge):
    G = "g_(2,m2)*" + PL(cx, 2, "sA")
    nu = "g_(2,p2)" if gauge else "g_(2,nu)"
    if orient == "A":
        return G + "*g_(2,p1)*g_(2,aL)*%s*%s*%s" % (sl(2, "p1+Q"), nu, sl(2, "p1+Q-p2"))
    return G + "*g_(2,p1)*%s*%s*g_(2,aL)*%s" % (nu, sl(2, "p1-p2"), sl(2, "p1-p2+Q"))


def open_str(cx, side, gauge, deriv):
    """open line (trace 1, after the projector). deriv: None, 1 (gamma^rD / K^2) or 2 (-2 Kslash K^rD / K^4)."""
    nu = "g_(1,p2)" if gauge else "g_(1,nu)"
    K = "Q-p2" if side == "d" else "p2"
    if deriv is None:
        prop, fac = sl(1, K), "1"
    elif deriv == 1:
        prop, fac = "g_(1,rD)", "1"
    else:
        prop = sl(1, K)
        fac = "(-2)*(%s)" % ("(Q(rD)-p2(rD))" if side == "d" else "p2(rD)")
    GA = "g_(1,m1)*" + PL(cx, 1)
    if side == "d":
        return GA + "*" + prop + "*" + nu, fac
    # side s: Tr[Pi g^nu S G_A P_L]  (= Tr[Pi P_R g^nu S G_A P_L])
    return nu + "*" + prop + "*" + GA, fac


def topo(side, orient, deriv):
    if side == "d":
        dens = {"p1": 1, "p2": 1, "p3": 1, "p4": 1, "p5": 1}
        if deriv == 2:          # -2 Kslash K^rho / K^4 ; deriv 1 (gamma^rho / K^2) keeps the power
            dens["p3"] = 2
        if orient == "A":
            vxs = ["vx(Q,-p2,-p3)", "vx(p1,p3,-p5)", "vx(p5,p2,-p4)", "vx(p4,-p1,-Q)"]
        else:
            vxs = ["vx(Q,-p2,-p3)", "vx(p1,p3,-p5)", "vx(p4,p2,-p1)", "vx(p5,-p4,-Q)"]
    else:
        dens = {"p1": 1, "p2": 2, "p4": 1, "p5": 1}
        if deriv == 2:
            dens["p2"] = 3
        if orient == "A":
            vxs = ["vx(Q,p1,-p5,-p2)", "vx(p5,p2,-p4)", "vx(p4,-p1,-Q)"]
        else:
            vxs = ["vx(Q,p1,-p5,-p2)", "vx(p4,p2,-p1)", "vx(p5,-p4,-Q)"]
    return dens, vxs


def bare(side, orient):
    """returns dict proj -> Dirac/integral part (without the overall phase i and colour 1/2).
    Feynman part + gauge part -eta l l / l^2 (extra 1/p2.p2 written in the numerator)."""
    res = {}
    # p^0
    exprs = {}
    for P in ("PV", "PQ"):
        terms = []
        for gauge in (False, True):
            cx = Ctx()
            pre, pf = proj0(cx, P)
            os_, of = open_str(cx, side, gauge, None)
            ls = loop_str(cx, orient, gauge)
            g = "*(-eta)/p2.p2" if gauge else ""
            terms.append((cx, "%s*%s*%s*%s*%s*%s%s" % (cx.link("m1", "m2"), pf, of, pre, os_, ls, g)))
        # merge contexts: both terms must share placeholder numbering -> separate expressions
        exprs[P + "F"] = terms[0]
        exprs[P + "G"] = terms[1]
    dens, vxs = topo(side, orient, None)
    r = run(exprs, dens, vxs, "b0_%s%s" % (side, orient), 2)
    for P in ("PV", "PQ"):
        res[P] = r[P + "F"] + r[P + "G"]
    # O(p): two derivative terms have different denominators -> separate runs
    for dv in (1, 2):
        exprs = {}
        for j in range(1, 6):
            for gauge in (False, True):
                cx = Ctx()
                pre, pf = proj1(cx, j)
                os_, of = open_str(cx, side, gauge, dv)
                ls = loop_str(cx, orient, gauge)
                g = "*(-eta)/p2.p2" if gauge else ""
                exprs["R%d%s" % (j, "G" if gauge else "F")] = (cx, "%s*%s*%s*%s*%s*%s%s" % (cx.link("m1", "m2"), pf, of, pre, os_, ls, g))
        dens, vxs = topo(side, orient, dv)
        r = run(exprs, dens, vxs, "b1_%s%s_%d" % (side, orient, dv), 2)
        for j in range(1, 6):
            res["R%d" % j] = res.get("R%d" % j, 0) + r["R%dF" % j] + r["R%dG" % j]
    return res


PEN_DENS = {"p1": 1, "p2": 1}
PEN_VX = ["vx(Q,p1,-p2)", "vx(p2,-p1,-Q)"]


def pen(Xfun, Yfun, tag):
    """closed one-loop penguin  Tr1[Pi X] * Tr2[Y kslash g^aL (k+Q)slash]  (phase i applied by caller)."""
    exprs = {}
    for P in ("PV", "PQ"):
        cx = Ctx()
        pre, pf = proj0(cx, P)
        X = Xfun(cx)
        Y = Yfun(cx)
        exprs[P] = (cx, "%s*%s*%s*%s*%s*g_(2,p1)*g_(2,aL)*%s" % (cx.link("m1", "m2"), pf, pre, X, Y, sl(2, "p1+Q")))
    return run(exprs, PEN_DENS, PEN_VX, tag, 2)


def ct_struct(side, orient):
    """X (open, trace 1) and Y (loop, trace 2, in trace order before S(k)) of the collapsed vertex."""
    def X(cx):
        GA = "g_(1,m1)*" + PL(cx, 1)
        return (GA + "*g_(1,ro)*g_(1,nu)") if side == "d" else ("g_(1,nu)*g_(1,ro)*" + GA)

    def Y(cx):
        GB = "g_(2,m2)*" + PL(cx, 2, "sA")
        return ("g_(2,nu)*g_(2,ro)*" + GB) if orient == "A" else (GB + "*g_(2,ro)*g_(2,nu)")
    return X, Y


def treeX(cx):
    return "g_(1,m1)*" + PL(cx, 1)


def treeY(cx):
    return "g_(2,m2)*" + PL(cx, 2, "sA")


def open1(scheme):
    """one-loop open Q2: sbar G S(k) g^al S(k+Q) G d ;  phase -i applied by caller."""
    exprs = {}
    for P in ("PV", "PQ"):
        cx = Ctx()
        if scheme == "HV":
            pre, pf = proj0(cx, P)
            # Tr[Pi P_R gbar_m1 P_L k g^aL (k+Q) gbar_m2 P_L] = Tr[Pi gbar_m1 P_L k g^aL (k+Q) gbar_m2]
            s = "%s*%s*g_(1,m1)*%s*g_(1,p1)*g_(1,aL)*%s*g_(1,m2)*%s" % (pf, pre, PL(cx, 1), sl(1, "p1+Q"), cx.link("m1", "m2"))
        else:
            # NDR: anticommuting gamma5, P_L moved to the right, gamma5-odd trace dropped; d-dim projector
            pre = "g_(1,aN)" if P == "PV" else "g_(1,Q)*Q(aN)"
            s = "(1/2)*%s*g_(1,mu)*g_(1,p1)*g_(1,aN)*%s*g_(1,mu)" % (pre, sl(1, "p1+Q"))
        exprs[P] = (cx, s)
    return run(exprs, PEN_DENS, PEN_VX, "open1_" + scheme, 2)

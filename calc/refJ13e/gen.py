"""
Referee J13e: independent engine (own code; only barw.py copied from the earlier referee code calc/refJ13b).

BMHV algebra by explicit bar/hat splitting done in PYTHON (sign bookkeeping of moving every hat object to
the right end of its trace), then FORM: bar part trace4 (g5_ allowed anywhere), hat part tracen in nn = d-4
dimensions, Tr_d[B H] = Tr_4[B] Tr_n[H] / 4.  External gluon index aL, derivative index rD and operator
index m1 are four-dimensional (they are only ever contracted with four-dimensional projectors / operators).
Internal gluon indices and loop-momentum slashes are d-dimensional and are split.

Kinematics/topologies (Forcer): identical scalar graphs for the open and the closed insertion;
k = p1 (u), l = p2 (internal gluon), Q outgoing gluon (Q.Q = 1, 4-dim), d in Q+p, sbar out p.
Euclidean: S(k) = -i kslash/k^2, vertex i gamma, gluon (delta - eta l l/l^2)/l^2; phases are applied in python.
"""
import os, sys, subprocess, json, hashlib, itertools
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import barw  # noqa: E402

FORM = os.environ.get("RJ_FORM", os.path.expanduser("~/opt/form/bin/form"))
FORCER = os.environ.get("RJ_FORCER", os.path.expanduser("~/opt/src/forcer"))
WORK = os.path.join(HERE, "fw")
os.makedirs(WORK, exist_ok=True)
HDR = open(os.environ.get("RJ_HDR", os.path.join(HERE, "..", "trackM4", "form_hdr.txt"))).read().strip().split("\n")
ep, eta = sp.symbols("ep eta")

LOOPV = ("p1", "p2")


# ------------------------------------------------------------------ tokens
def B(x):            # fixed bar gamma (4-dim index or 4-dim vector)
    return ("b", x)


def S(combo):        # d-dim slash, combo e.g. {"p1":1,"Q":1,"p2":-1}
    return ("s", dict(combo))


def I(label):        # d-dim gamma with a contracted index label
    return ("i", label)


PL = ("L", "(gi_(%d)-g5_(%d))/2")
PR = ("L", "(gi_(%d)+g5_(%d))/2")
G5 = ("L", "g5_(%d)")


def _barstr(line, combo):
    t = []
    for v, c in combo.items():
        nm = "pb" + v[1:] if v in LOOPV else v
        t.append("%+d*g_(%d,%s)" % (c, line, nm))
    return "(" + "".join(t) + ")"


def _hatstr(line, combo):
    t = ["%+d*g_(%d,ph%s)" % (c, line, v[1:]) for v, c in combo.items() if v in LOOPV]
    return "(" + "".join(t) + ")" if t else None


def split_traces(traces, labels):
    """traces: list of token lists (each a d-dim trace).  Returns FORM string: sum over bar/hat assignments.
    trace j uses spin lines 2j+1 (bar, trace4) and 2j+2 (hat, tracen)."""
    slots = []   # (trace, pos) of s tokens with a hat part
    for j, tr in enumerate(traces):
        for k, t in enumerate(tr):
            if t[0] == "s" and any(v in LOOPV for v in t[1]):
                slots.append((j, k))
    terms = []
    for hs in itertools.product((0, 1), repeat=len(slots)):
        hset = {slots[i] for i in range(len(slots)) if hs[i]}
        for hl in itertools.product((0, 1), repeat=len(labels)):
            lab = dict(zip(labels, hl))
            fac = []
            sign = 1
            ok = True
            for j, tr in enumerate(traces):
                lb, lh = 2 * j + 1, 2 * j + 2
                bars, hats = [], []
                nbar_right = 0
                kinds = []
                for k, t in enumerate(tr):
                    if t[0] == "b":
                        kinds.append(("B", "g_(%d,%s)" % (lb, t[1])))
                    elif t[0] == "L":
                        kinds.append(("N", t[1] % (lb, lb)))
                    elif t[0] == "s":
                        if (j, k) in hset:
                            kinds.append(("H", _hatstr(lh, t[1])))
                        else:
                            kinds.append(("B", _barstr(lb, t[1])))
                    elif t[0] == "i":
                        if lab[t[1]]:
                            kinds.append(("H", "g_(%d,h%s)" % (lh, t[1])))
                        else:
                            kinds.append(("B", "g_(%d,b%s)" % (lb, t[1])))
                # sign: each hat passes all bar gammas to its right
                for k, (kd, s) in enumerate(kinds):
                    if kd == "H":
                        nb = sum(1 for kd2, _ in kinds[k + 1:] if kd2 == "B")
                        sign *= (-1) ** nb
                bars = [s for kd, s in kinds if kd in ("B", "N")]
                hats = [s for kd, s in kinds if kd == "H"]
                if len(hats) % 2:
                    ok = False
                    break
                fac.append("*".join(bars) if bars else "gi_(%d)" % lb)
                fac.append("*".join(hats) if hats else "gi_(%d)" % lh)
                fac.append("(1/4)")
            if ok:
                terms.append(("+" if sign > 0 else "-") + "*".join(fac))
    return "\n  ".join(terms)


# ------------------------------------------------------------------ bar moments
def bmtab(maxdeg):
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
MAXDEG = 4


def program(exprs, dens, vxs, tag, depth, nlines):
    if "t" not in _TAB:
        cf = os.path.join(WORK, "bmt%d.txt" % MAXDEG)
        if os.path.exists(cf):
            _TAB["t"] = open(cf).read()
        else:
            _TAB["t"] = bmtab(MAXDEG)
            open(cf, "w").write(_TAB["t"])
    o = list(HDR) + ["#include- forcer.h", "Off Statistics;",
                     "S D,nn,eta,X1,X2,T11,T12,T22,tb11,tb12,tb22,VXD,x1,x2,x3;", "Dimension D;",
                     "V pb1,pb2,ph1,ph2;",
                     "I aL=4,rD=4,m1=4,m2=4,bnu=4,bro=4,bsi=4;", "I hnu=nn,hro=nn,hsi=nn;",
                     "CF TB;", "S ALARMEPS;", _TAB["t"]]
    for nm, s in exprs.items():
        o.append("L %s = (\n  %s)*VXD;" % (nm, s))
    for ln in range(1, nlines + 1):
        o.append(("trace4,%d;" if ln % 2 else "tracen,%d;") % ln)
        o.append(".sort")
    o += ["contract;", ".sort",
          "if (count(e_,1)); multiply ALARMEPS; endif;",
          "id pb1.pb1 = X1^2 + tb11;", "id pb1.pb2 = X1*X2 + tb12;", "id pb2.pb2 = X2^2 + tb22;",
          "id ph1.ph1 = T11 - tb11;", "id ph1.ph2 = T12 - tb12;", "id ph2.ph2 = T22 - tb22;",
          "id pb1.Q = X1;", "id pb2.Q = X2;", "id Q.Q = 1;",
          ".sort", "PolyRatFun rat;", "id D = rat(4-2*ep,1);", "id nn = rat(-2*ep,1);",
          "multiply TB(0,0,0);", "repeat id tb11*TB(x1?,x2?,x3?) = TB(x1+1,x2,x3);",
          "repeat id tb12*TB(x1?,x2?,x3?) = TB(x1,x2+1,x3);", "repeat id tb22*TB(x1?,x2?,x3?) = TB(x1,x2,x3+1);",
          "id TB(x1?,x2?,x3?) = BMT(x1,x2,x3);", ".sort",
          "id T11 = p1.p1 - X1^2;", "id T12 = p1.p2 - X1*X2;", "id T22 = p2.p2 - X2^2;",
          "id X1 = p1.Q;", "id X2 = p2.Q;",
          "id VXD = %s;" % "*".join(["1/p%s.p%s^%d" % (p[1:], p[1:], k) for p, k in dens.items()] + vxs), ".sort",
          "PolyRatFun;", "#call Forcer(msbarexpand=%d,keepzeta2)" % depth, "id Q.Q = 1;", "B ep,eta;", ".sort"]
    for nm in exprs:
        o.append('#write <%s_%s.res> "(%%E)", %s' % (tag, nm, nm))
    o.append(".end")
    return "\n".join(o)


def parse(txt):
    txt = txt.replace("\n", "").replace(" ", "").replace("^", "**")
    loc = {"ep": ep, "eta": eta, "z2": sp.pi ** 2 / 6, "z3": sp.zeta(3), "z4": sp.pi ** 4 / 90,
           "z5": sp.zeta(5), "i_": sp.I}
    return sp.expand(sp.sympify(txt, locals=loc))


def run(exprs, dens, vxs, tag, depth, nlines):
    prog = program(exprs, dens, vxs, tag, depth, nlines)
    h = hashlib.md5(prog.encode()).hexdigest()[:10]
    cache = os.path.join(WORK, "%s_%s.json" % (tag, h))
    if os.path.exists(cache):
        d = json.load(open(cache))
        return {k: sp.sympify(v, locals={"ep": ep, "eta": eta}) for k, v in d.items()}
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
        raise RuntimeError("ALARM in " + tag + str(out))
    json.dump({k: str(v) for k, v in out.items()}, open(cache, "w"))
    return out


# ------------------------------------------------------------------ projectors (first trace)
def proj0(P):
    """returns (tokens to put first in trace 1, scalar factor string)."""
    if P == "PV":
        return [B("aL")], "1"
    return [B("Q")], "Q(aL)"


def proj1(j):
    return {1: ([B("aL")], "Q(rD)"), 2: ([B("rD")], "Q(aL)"), 3: ([B("Q")], "d_(aL,rD)"),
            5: ([B("Q")], "Q(aL)*Q(rD)")}[j]


# R4 = gbar_aL gbar_rD Qslash - Qslash gbar_rD gbar_aL : two terms -> handled by caller
R4 = [([B("aL"), B("rD"), B("Q")], 1), ([B("Q"), B("rD"), B("aL")], -1)]


# ------------------------------------------------------------------ diagram pieces
GA = [B("m1"), PL]     # gbar^mu P_L  (both operator vertices carry the same 4-dim index m1)


def chain(orient, gauge):
    """u chain between the two operator vertices (or inside the closed trace after Gamma_B)."""
    nu = S({"p2": 1}) if gauge else I("nu")
    if orient == "A":
        return [S({"p1": 1}), B("aL"), S({"p1": 1, "Q": 1}), nu, S({"p1": 1, "Q": 1, "p2": -1})]
    return [S({"p1": 1}), nu, S({"p1": 1, "p2": -1}), B("aL"), S({"p1": 1, "p2": -1, "Q": 1})]


def sdline(side, gauge, deriv):
    """returns (tokens, scalar factor) of the s- or d-side propagator + gluon vertex."""
    nu = S({"p2": 1}) if gauge else I("nu")
    K = {"Q": 1, "p2": -1} if side == "d" else {"p2": 1}
    if deriv is None:
        prop, fac = [S(K)], "1"
    elif deriv == 1:
        prop, fac = [B("rD")], "1"
    else:
        prop, fac = [S(K)], "(-2)*(%s)" % ("(Q(rD)-pb2(rD))" if side == "d" else "pb2(rD)")
    if side == "d":
        return prop + [nu], fac
    return [nu] + prop, fac


def topo(side, orient, deriv):
    if side == "d":
        dens = {"p1": 1, "p2": 1, "p3": 1, "p4": 1, "p5": 1}
        if deriv == 2:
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


def two_loop_traces(mode, side, orient, gauge, deriv, ptoks, gA=None, gB=None):
    """mode 'open': one trace  Pi [s-side] G1 chain G2 [d-side];
       mode 'closed': Pi [s-side] GA [d-side]  x  Tr[GB chain]."""
    gA = gA or GA
    gB = gB or GA
    sd, fac = sdline(side, gauge, deriv)
    if mode == "open":
        if side == "d":
            tr = [ptoks + gA + chain(orient, gauge) + gB + sd]
        else:
            tr = [ptoks + sd + gA + chain(orient, gauge) + gB]
    else:
        if side == "d":
            tr = [ptoks + gA + sd, gB + chain(orient, gauge)]
        else:
            tr = [ptoks + sd + gA, gB + chain(orient, gauge)]
    return tr, fac


def bare(mode, side, orient, gB=None, gA=None, tagx=""):
    """dict proj -> Dirac/integral part (no phase, no colour).  gB: chirality of the second vertex."""
    labels = ["nu"]
    nl = 2 if mode == "open" else 4
    res = {}
    exprs = {}
    for P in ("PV", "PQ"):
        for gauge in (False, True):
            pt, pf = proj0(P)
            tr, of = two_loop_traces(mode, side, orient, gauge, None, pt, gA=gA, gB=gB)
            g = "*(-eta)/p2.p2" if gauge else ""
            exprs[P + ("G" if gauge else "F")] = "(%s)*(%s)*(%s)%s" % (pf, of, split_traces(tr, [] if gauge else labels), g)
    dens, vxs = topo(side, orient, None)
    r = run(exprs, dens, vxs, "%s_b0_%s%s%s" % (mode, side, orient, ("" if gB is None else "R") + tagx), 2, nl)
    for P in ("PV", "PQ"):
        res[P] = r[P + "F"] + r[P + "G"]
    for dv in (1, 2):
        exprs = {}
        for j in range(1, 6):
            for gauge in (False, True):
                g = "*(-eta)/p2.p2" if gauge else ""
                if j == 4:
                    parts = []
                    for pt, sg in R4:
                        tr, of = two_loop_traces(mode, side, orient, gauge, dv, pt, gA=gA, gB=gB)
                        parts.append("(%d)*(%s)*(%s)" % (sg, of, split_traces(tr, [] if gauge else labels)))
                    s = "+".join(parts)
                else:
                    pt, pf = proj1(j)
                    tr, of = two_loop_traces(mode, side, orient, gauge, dv, pt, gA=gA, gB=gB)
                    s = "(%s)*(%s)*(%s)" % (pf, of, split_traces(tr, [] if gauge else labels))
                exprs["R%d%s" % (j, "G" if gauge else "F")] = "(%s)%s" % (s, g)
        dens, vxs = topo(side, orient, dv)
        r = run(exprs, dens, vxs, "%s_b1_%s%s_%d%s" % (mode, side, orient, dv, ("" if gB is None else "R") + tagx), 2, nl)
        for j in range(1, 6):
            res["R%d" % j] = res.get("R%d" % j, 0) + r["R%dF" % j] + r["R%dG" % j]
    return res


PEN_DENS = {"p1": 1, "p2": 1}
PEN_VX = ["vx(Q,p1,-p2)", "vx(p2,-p1,-Q)"]
C1 = [S({"p1": 1}), B("aL"), S({"p1": 1, "Q": 1})]


def pen(mode, X, Y, labels, tag):
    """one-loop penguin of the operator (sbar X u)(ubar Y d) [open] or (sbar X d)(ubar Y u) [closed]."""
    exprs = {}
    for P in ("PV", "PQ"):
        pt, pf = proj0(P)
        if mode == "open":
            tr = [pt + X + C1 + Y]
            nl = 2
        else:
            tr = [pt + X, Y + C1]
            nl = 4
        exprs[P] = "(%s)*(%s)" % (pf, split_traces(tr, labels))
    return run(exprs, PEN_DENS, PEN_VX, "%s_pen_%s" % (mode, tag), 2, nl)


def gram():
    """Gram matrix Tr[R_i S_j P_L] computed with the same FORM trace4 (S_j = R_j with reversed order)."""
    Sj = {1: "Q(rD)*g_(1,aL)", 2: "Q(aL)*g_(1,rD)", 3: "d_(aL,rD)*g_(1,Q)",
          4: "(g_(1,Q,aL,rD)-g_(1,rD,aL,Q))", 5: "Q(aL)*Q(rD)*g_(1,Q)"}
    Rj = {1: "Q(rD)*g_(1,aL)", 2: "Q(aL)*g_(1,rD)", 3: "d_(aL,rD)*g_(1,Q)",
          4: "(g_(1,aL,rD,Q)-g_(1,Q,rD,aL))", 5: "Q(aL)*Q(rD)*g_(1,Q)"}
    o = list(HDR) + ["Off Statistics;", "I aL=4,rD=4;", "V Q;"]
    for i in range(1, 6):
        for j in range(1, 6):
            o.append("L G%d%d = %s*%s*(gi_(1)-g5_(1))/2;" % (i, j, Rj[i], Sj[j]))
    o += ["trace4,1;", "contract;", "id Q.Q=1;", ".sort"]
    for i in range(1, 6):
        for j in range(1, 6):
            o.append('#write <gram_G%d%d.res> "(%%E)", G%d%d' % (i, j, i, j))
    o.append(".end")
    fn = os.path.join(WORK, "gram.frm")
    open(fn, "w").write("\n".join(o))
    subprocess.run([FORM, "-q", "gram.frm"], cwd=WORK, capture_output=True, stdin=subprocess.DEVNULL)
    G = sp.zeros(5)
    for i in range(5):
        for j in range(5):
            G[i, j] = parse(open(os.path.join(WORK, "gram_G%d%d.res" % (i + 1, j + 1))).read())
    return G

"""
J13b engine: Dirac strings with HV (BMHV) or Larin gamma5, FORM tracen + bar moments + Forcer.

HV gamma5 = (1/24) eps_{abcd} g^a g^b g^c g^d with a four-dimensional Euclidean eps (gamma5 = g1 g2 g3 g4),
all other gammas d-dimensional.  The traces are ordinary d-dimensional traces (FORM tracen); every index
attached to the four-dimensional eps, to the external gluon, to the projector or to the p_s derivative is an
"I4" index.  An I4 index never appears twice inside one trace (FORM would contract it with d-dimensional
algebra), and no I4 index may be reachable by FORM's automatic substitutions before the bar renaming: the
four-dimensional eps of each gamma5 and every cross-trace four-dimensional metric are therefore carried by
number-labelled placeholders E4N(1,2,3,4), LINKN(k) (no index arguments), so after the traces every I4 index occurs
exactly once in a term.  Then every loop vector carrying an I4 index is renamed to its bar vector lb_i, the
placeholders become e_ and d_, and FORM contracts; lb_i.l_j = lb_i.lb_j, lb_i.Q = l_i.Q.  Bar moments (calc/refM3b/barmom.py,
checked there against Wick moments) turn lb_i.lb_j into full dot products: lb_i.lb_j = X_i X_j + tb_ij.
Larin: the same, but the eps indices are d-dimensional, no renaming (eps.eps contracted in d dimensions).

Euclidean rules: propagator -i pslash/p^2, gluon vertex +i gamma, gluon propagator (delta - eta l l/l^2)/l^2,
closed loop -1.  These phases are tracked in python (complex factor `ph`).  Couplings, colour factors and the
operator normalization are applied by the callers.  Q is four-dimensional, Q.Q = 1.  Line momenta: Forcer vectors
p1..p5; the independent loop momenta are l1 = p1, l2 = p2.
"""
import os, re, sys, subprocess, json, hashlib
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "refM3b"))
import barmom  # noqa: E402

FORM = os.path.expanduser("~/opt/form/bin/form")
FORCER = os.path.expanduser("~/opt/src/forcer")
WORK = os.path.join(HERE, "fw")
os.makedirs(WORK, exist_ok=True)
HDR = [h for h in open(os.path.join(HERE, "form_hdr.txt")).read().split("\n") if h.strip()]
ep, eta, sA = sp.symbols("ep eta sA")

I4 = ["al", "be", "be1", "be2", "rh", "m4a", "m4b"] + ["e%d" % i for i in range(1, 25)]
ID = ["mu", "nu", "nup", "ro"]


class Fresh:
    def __init__(self):
        self.n = 0

    def g5idx(self):
        r = ["e%d" % (self.n + i) for i in range(1, 5)]
        self.n += 4
        assert self.n <= 24
        return r


def slash(v, L):
    return "(" + "+".join("(%s)*g_(%d,%s)" % (c, L, k) for k, c in sorted(v.items())) + ")"


def string(tokens, L, fr):
    """tokens: ('g', idx) | ('s', {vec: coeff}) | ('g5', ) | ('PL', s) | ('PR', s)
    ('PL', s) = (1 - s*g5)/2 with s a FORM symbol/number (s = 1 is the chiral projector, sA tags the axial part)."""
    out = []
    for t in tokens:
        if t[0] == "g":
            out.append("g_(%d,%s)" % (L, t[1]))
        elif t[0] == "s":
            out.append(slash(t[1], L))
        elif t[0] in ("g5", "PL", "PR"):
            a = fr.g5idx()
            g5 = "E4N(%s)*g_(%d,%s)/24" % (",".join(x[1:] for x in a), L, ",".join(a))
            if t[0] == "g5":
                out.append(g5)
            else:
                sg = "-" if t[0] == "PL" else "+"
                out.append("(1/2)*(gi_(%d)%s(%s)*%s)" % (L, sg, t[1], g5))
        else:
            raise ValueError(t)
    return "*".join(out) if out else "gi_(%d)" % L


def lin(v):
    return "(" + "+".join("(%s)*%s" % (c, k) for k, c in sorted(v.items())) + ")"


_BM = {}


def bmtable():
    if "t" not in _BM:
        _BM["t"] = barmom.table(5, os.path.join(WORK, "bm5.txt"))
    return _BM["t"]


def program(terms, dens, vxs, scheme, depth, tag, nloops):
    """terms: list of (FORM factor string, open tokens or None, loop tokens or None)  summed;
    open tokens go on trace line 1 (projector included), loop tokens on line 2."""
    hv = scheme == "HV"
    fr = Fresh()
    pieces = []
    links = {}

    def linkn(m):
        key = (m.group(1), m.group(2))
        if key not in links:
            links[key] = len(links) + 1
        return "LINKN(%d)" % links[key]
    for fac, op, lp in terms:
        fac = re.sub(r"LINK\((\w+),(\w+)\)", linkn, fac)
        fr.n = 0
        s = [fac]
        if lp is not None:
            s.append(string(lp, 2, fr))
        if op is not None:
            s.append(string(op, 1, fr))
        pieces.append("(" + "*".join(s) + ")")
    o = list(HDR) + ["#include- forcer.h"]
    o += ["S D,eta,sA,VXD,X1,X2,X3,L11,L12,L13,L22,L23,L33,tb11,tb12,tb13,tb22,tb23,tb33,T11,T12,T13,T22,T23,T33;",
          "S b16,b4;", "Dimension D;", "V lb1,lb2,lb3;"]
    if hv:
        o += ["I %s;" % ",".join(x + "=4" for x in I4), "I %s;" % ",".join(ID + ["w1", "w2", "w3", "w4"]), "Set S4: %s;" % ",".join(I4)]
    else:   # LARIN: every index d-dimensional, eps.eps contracted in d dimensions
        o += ["I %s;" % ",".join(I4 + ID + ["w1", "w2", "w3", "w4"])]
    o += ["CF E4N, LINKN;", bmtable() if hv else "",
          "L F = (%s)*VXD;" % "+".join(pieces),
          "tracen,2;", ".sort"]
    ren = []
    if hv:
        ren = ["id p1(w1?S4) = lb1(w1);", "id p2(w1?S4) = lb2(w1);"]
    o += ren + [".sort", "tracen,1;", ".sort"] + ren + [".sort",
                                                      ] + \
        ["id E4N(%d,%d,%d,%d) = e_(e%d,e%d,e%d,e%d);" % ((4 * j + 1, 4 * j + 2, 4 * j + 3, 4 * j + 4) * 2) for j in range(6)] + \
        ["id LINKN(%d) = d_(%s,%s);" % (c, a, b) for (a, b), c in links.items()] + [
                                                      "contract;", ".sort"]
    if hv:
        o += ren + ["contract;", ".sort",
                    "id lb1.p1 = lb1.lb1;", "id lb2.p2 = lb2.lb2;", "id lb1.p2 = lb1.lb2;", "id lb2.p1 = lb1.lb2;",
                    "id lb1.Q = p1.Q;", "id lb2.Q = p2.Q;", "id Q.Q = 1;", ".sort", "PolyRatFun rat;",
                    "id D = rat(4-2*ep,1);",
                    "id lb1.lb1 = X1*X1 + tb11;", "id lb1.lb2 = X1*X2 + tb12;", "id lb2.lb2 = X2*X2 + tb22;",
                    "id p1.Q = X1;", "id p2.Q = X2;", ".sort",
                    "multiply tb11*tb12*tb13*tb22*tb23*tb33;",
                    "id tb11^n1?*tb12^n2?*tb13^n3?*tb22^n4?*tb23^n5?*tb33^n6? = BM(n1-1,n2-1,n3-1,n4-1,n5-1,n6-1);",
                    ".sort",
                    "id T11 = L11 - X1*X1;", "id T12 = L12 - X1*X2;", "id T22 = L22 - X2*X2;",
                    "id T13 = 0;", "id T23 = 0;", "id T33 = 0;",
                    "id L11 = p1.p1;", "id L12 = p1.p2;", "id L22 = p2.p2;", "id X1 = p1.Q;", "id X2 = p2.Q;"]
    else:
        o += ["id Q.Q = 1;", ".sort", "PolyRatFun rat;", "id D = rat(4-2*ep,1);"]
    o += ["id Q.Q = 1;", "id VXD = %s;" % "*".join(["1/p%d.p%d^%d" % (int(p[1:]), int(p[1:]), k)
                                                     for p, k in dens.items()] + vxs), ".sort",
          "PolyRatFun;", "#call Forcer(msbarexpand=%d,keepzeta2)" % depth, "id Q.Q = 1;", "B ep,eta,sA;", ".sort",
          '#write <%s.res> "(%%E)", F' % tag, ".end"]
    return "\n".join(x for x in o if x != "")


def parse(txt):
    txt = txt.replace("\n", "").replace(" ", "").replace("Q.Q", "1").replace("^", "**")
    loc = {"ep": ep, "eta": eta, "sA": sA, "z2": sp.pi ** 2 / 6, "z3": sp.zeta(3), "z4": sp.pi ** 4 / 90,
           "z5": sp.zeta(5), "i_": sp.I}
    return sp.sympify(txt, locals=loc)


def run(terms, dens, vxs, scheme, depth, tag, nloops=2):
    prog = program(terms, dens, vxs, scheme, depth, tag, nloops)
    h = hashlib.md5(prog.encode()).hexdigest()[:10]
    cache = os.path.join(WORK, "%s_%s.json" % (tag, h))
    if os.path.exists(cache):
        return sp.sympify(json.load(open(cache))["r"], locals={"ep": ep, "eta": eta, "sA": sA})
    fn = os.path.join(WORK, tag + ".frm")
    open(fn, "w").write(prog)
    r = subprocess.run([FORM, "-q", "-p", FORCER, "-t", WORK, tag + ".frm"], cwd=WORK,
                       capture_output=True, text=True, stdin=subprocess.DEVNULL)
    resf = os.path.join(WORK, tag + ".res")
    if not os.path.exists(resf):
        raise RuntimeError("FORM failed %s:\n%s" % (tag, (r.stdout + r.stderr)[-3000:]))
    res = sp.expand(parse(open(resf).read()))
    os.remove(resf)
    json.dump({"r": str(res)}, open(cache, "w"))
    return res

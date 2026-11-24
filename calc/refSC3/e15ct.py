"""Referee SC3: the counterterm classes X2 (two-loop graphs x one-loop CT) and X1 (one-loop graph x two-loop CT and
CT pairs) of the T6 part of the three-loop BMHV photon, general xi.  Own generator (flow along the trace order),
own two-vector bar moments (mom2.py), own assembly.  Normalization convention F = sum (1/2) Tr4[...] with
propagators qbar-slash/q^2, photon Feynman dbar/k^2, gauge -(1-xi) kbar kbar/k^4; F_T = (A-B)/3, B = Q.Pi.Q.
Kinetic CT on segment s: (-c_k) qbar_s^2/q_s^2; vertex CT: c_v.  Inputs c_v, c_k, c_v'', c_k'' as in Papers I/II."""
import itertools, json, os, subprocess, sys
import sympy as sp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mom2

HERE = os.path.dirname(os.path.abspath(__file__))
FORM = os.path.expanduser("~/opt/form/bin/form")
FORCER = os.path.expanduser("~/opt/src/forcer")
FW = os.path.join(HERE, "fw"); RES = os.path.join(HERE, "res")
HDR = open(os.path.join(HERE, "..", "trackM4", "form_hdr.txt")).read().strip().replace("WorkSpace 10M", "WorkSpace 60M")
ep, xi = sp.symbols("ep xi")
INF = {"E1": (0, 0, 1), "E2": (0, 0, -1), "Pa": (0, 1, 0), "Pb": (0, -1, 0)}   # (l, k, Q)


def tables(maxd=6):
    out = ["CTable,sparse,BM(3);"]
    for d in range(maxd + 1):
        for a in range(d + 1):
            for b in range(d + 1 - a):
                c = d - a - b
                v = sp.together(mom2.moment(a, b, c))
                nu, de = sp.fraction(v)
                P = sp.Poly(sp.expand(nu), mom2.T11, mom2.T12, mom2.T22)
                terms = []
                for (x, y, z), co in P.terms():
                    cn, cd = sp.fraction(sp.together(co / de))
                    terms.append("rat(%s,%s)*T11^%d*T12^%d*T22^%d" % (sp.expand(cn), sp.expand(cd), x, y, z))
                out.append("Fill BM(%d,%d,%d) = %s;" % (a, b, c, "+".join(terms).replace("**", "^")))
    return "\n".join(out)


TAB = None


def program(seq, part, ins, tag):
    global TAB
    if TAB is None:
        TAB = tables()
    n = len(seq)
    m = {0: (1, 0, 0)}
    for i in range(n - 1):
        m[i + 1] = tuple(a + b for a, b in zip(m[i], INF[seq[i + 1]]))
    assert tuple(a + b for a, b in zip(m[n - 1], INF[seq[0]])) == m[0]
    two = "Pa" in seq

    def bv(i):
        a, b, g = m[i]
        t = []
        if a: t.append("(%d)*lb" % a)
        if b: t.append("(%d)*kb" % b)
        if g: t.append("(%d)*qq" % g)
        return "(" + "+".join(t) + ")"
    sym = {i: "p%d" % (i + 1) for i in range(n)}
    pk = "p%d" % (n + 1)
    vx = []
    for j in range(n):
        e = {"E1": "Q", "E2": "-Q", "Pa": pk, "Pb": "-" + pk}[seq[j]]
        vx.append("vx(%s,-%s,%s)" % (sym[(j - 1) % n], sym[j], e))
    pw = {i: 1 for i in range(n)}
    insf = []
    for s in ins:
        pw[s] += 1
        a, b, g = m[s]
        vv = [(a, "lb"), (b, "kb"), (g, "qq")]
        insf.append("(" + "+".join("(%d)*%s.%s" % (c1 * c2, v1, v2) for c1, v1 in vv for c2, v2 in vv if c1 and c2) + ")")
    den = "*".join("1/%s.%s^%d" % (sym[i], sym[i], pw[i]) for i in range(n))
    exprs = []
    for proj in ("A", "B"):
        f = []
        for i in range(n):
            v = seq[i]
            if v in ("E1", "E2"):
                f.append("g_(1,mu1)" if proj == "A" else "g_(1,qq)")
            else:
                f.append("g_(1,al)" if part == "F" else "g_(1,kb)")
            f.append("g_(1,%s)" % bv(i).strip("()").replace("*lb", "*lb").split("+")[0] if False else "")
        # build chain properly
        ch = []
        for i in range(n):
            v = seq[i]
            if v in ("E1", "E2"):
                ch.append("g_(1,mu1)" if proj == "A" else "g_(1,qq)")
            else:
                ch.append("g_(1,al)" if part == "F" else "g_(1,kb)")
            a, b, g = m[i]
            t = []
            if a: t.append("(%d)*g_(1,lb)" % a)
            if b: t.append("(%d)*g_(1,kb)" % b)
            if g: t.append("(%d)*g_(1,qq)" % g)
            ch.append("(" + "+".join(t) + ")")
        w = ("1/%s.%s" % (pk, pk) if part == "F" else "(-1)/%s.%s^2" % (pk, pk)) if two else "1"
        exprs.append((proj, "*".join(ch), "*".join([w] + insf)))
    o = [HDR, "#include- forcer.h", "V lb,kb,qq;", "S VXD,X1,X2,tb11,tb12,tb22,T11,T12,T22,n1,n2,n3;",
         "I mu1=4,al=4;", TAB]
    for proj, ch, w in exprs:
        o.append("L K%s = 1/2*%s*%s*VXD;" % (proj, ch, w))
    o += ["trace4,1;", "contract;", ".sort", "PolyRatFun rat;",
          "id qq.qq = 1;", "id lb.qq = X1;", "id kb.qq = X2;",
          "id lb.lb = X1^2+tb11;", "id lb.kb = X1*X2+tb12;", "id kb.kb = X2^2+tb22;", ".sort",
          "multiply tb11*tb12*tb22;", "id tb11^n1?*tb12^n2?*tb22^n3? = BM(n1-1,n2-1,n3-1);", ".sort",
          "id T11 = %s.%s-X1^2;" % (sym[0], sym[0]), "id T12 = %s.%s-X1*X2;" % (sym[0], pk),
          "id T22 = %s.%s-X2^2;" % (pk, pk), "id X1 = %s.Q;" % sym[0], "id X2 = %s.Q;" % pk,
          "id VXD = %s*%s;" % (den, "*".join(vx)), ".sort", "PolyRatFun;",
          "#call Forcer(msbarexpand=6,keepzeta2)", "B ep;", ".sort", "Format nospaces;", "Format 250;"]
    for proj, _, _ in exprs:
        o.append('#write <%s_%s.res> "(%%E)", K%s' % (tag, proj, proj))
    o.append(".end")
    return "\n".join(o)


def run(seq, part, ins, tag):
    cache = os.path.join(RES, tag + ".json")
    if os.path.exists(cache):
        d = json.load(open(cache)); return sp.sympify(d["T"]), sp.sympify(d["B"])
    open(os.path.join(FW, tag + ".frm"), "w").write(program(seq, part, ins, tag))
    r = subprocess.run([FORM, "-p", FORCER, "-q", "-t", FW, tag + ".frm"], cwd=FW, capture_output=True, text=True)
    val = {}
    for proj in "AB":
        fn = os.path.join(FW, "%s_%s.res" % (tag, proj))
        if not os.path.exists(fn):
            raise RuntimeError(tag + r.stdout[-3000:] + r.stderr[-1000:])
        val[proj] = sp.sympify(open(fn).read().replace("\\\n", "").replace("\n", "").replace(" ", "").replace("^", "**"),
                               locals={"ep": ep})
        os.remove(fn)
    T, B = sp.expand((val["A"] - val["B"]) / 3), sp.expand(val["B"])
    json.dump({"T": str(T), "B": str(B)}, open(cache, "w"))
    return T, B


def tr(x, n=0):
    x = sp.expand(x)
    return sum(x.coeff(ep, k) * ep**k for k in range(-6, n + 1))


if __name__ == "__main__":
    O2 = [["E1"] + list(p) for p in itertools.permutations(["E2", "Pa", "Pb"]) if p.index("Pa") < p.index("Pb")]
    assert len(O2) == 3
    cv = -xi / ep; ck = cv + (5 + xi) / 6
    cv2 = xi**2 / (2 * ep**2) + (9 * (1 + xi) - xi**2) / (12 * ep)
    ck2 = cv2 - xi * (17 + 3 * xi) / (24 * ep) - (3 * xi**2 + 519 * xi + 4558) / sp.Integer(1440)
    res = {}
    for comp in (0, 1):
        X2 = 0
        for i, s in enumerate(O2):
            for part in "FG":
                w = 1 if part == "F" else (1 - xi)
                G = run(s, part, (), "x2_%d_%s" % (i, part))[comp]
                Gs = [run(s, part, (k,), "x2_%d_%s_s%d" % (i, part, k))[comp] for k in range(4)]
                X2 += w * (-ck * sum(Gs) + 4 * cv * G)
        O1 = ["E1", "E2"]
        f0 = run(O1, "F", (), "x1_0")[comp]
        fs = [run(O1, "F", (k,), "x1_s%d" % k)[comp] for k in (0, 1)]
        fss = [run(O1, "F", kk, "x1_s%d%d" % kk)[comp] for kk in ((0, 0), (1, 1), (0, 1))]
        X1 = (-ck2 * (fs[0] + fs[1]) + 2 * cv2 * f0 + ck**2 * sum(fss) - 2 * cv * ck * (fs[0] + fs[1]) + cv**2 * f0)
        X2, X1 = tr(X2), tr(X1)
        nm = ["transverse", "longitudinal"][comp]
        print("==", nm)
        print("  one-loop bare f0:", sp.factor(tr(f0, 0)))
        for name, X in (("X2", X2), ("X1", X1)):
            print("  %s poles [1/ep^3,1/ep^2,1/ep]:" % name, [sp.factor(X.coeff(ep, k)) for k in (-3, -2, -1)])
        # log coefficients of the poles: X2 scales (Q^2)^(-2ep), X1 (Q^2)^(-ep): the L/ep terms
        print("  L-dependent 1/ep^2,1/ep from X2+X1 (X2*(-2L ep) + X1*(-L ep) + L^2 terms):",
              [sp.factor(sp.expand(-2 * X2.coeff(ep, -3) * 0 + (-2) * X2.coeff(ep, -2) - X1.coeff(ep, -2))),
               ])
        res[nm] = (X2, X1)
    json.dump({k: [str(a), str(b)] for k, (a, b) in res.items()}, open(os.path.join(RES, "x21.json"), "w"))

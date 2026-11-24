"""Referee J5 engine (independent of calc/trackJ5): transverse photon self-energy of chiral QED, one outer Weyl loop,
optionally an explicit inner Weyl bubble on the internal photon (genuine three-loop graphs, no analytic bubble).
BMHV: 4-dim traces of barred momenta, vbar_i.vbar_j = v_i.v_j - h_ij, hat moments from hatmom.py (rank -2ep).
NDR: d-dim traces.   Euclidean rules: propagator pslash/p^2, vertex gamma, photon P/k^2, P = delta - cc k k/k^2,
cc = 1 - xi; each closed fermion loop beyond the outer one gives (-1); Weyl projector 1/2 per loop.
Then  T (coefficient of -1/4 F^2) receives  + a^L (charges) F_T,  F_T = (A - B)/3 (BMHV) or /(d-1) (NDR),
A = delta_{mu nu} Pi^{mu nu}-type trace, B = Q.Pi.Q  (Q.Q = 1).  Calibrated at one loop in run.py.
"""
import os, subprocess, json, sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
FORM = os.path.expanduser("~/opt/form/bin/form")
FORCER = os.path.expanduser("~/opt/src/forcer")
FW = os.path.join(HERE, "fw")
HDR = [l for l in open(os.path.join(HERE, "..", "trackM4", "form_hdr.txt")).read().split("\n") if l.strip()]
ep = sp.Symbol('ep'); cc = sp.Symbol('cc')
ORD = {0: ["E1", "E2", "a", "b"], 1: ["E1", "a", "E2", "b"], 2: ["E1", "a", "b", "E2"]}


def add(m1, m2, s=1):
    r = dict(m1)
    for k, v in m2.items():
        r[k] = r.get(k, 0) + s * v
    return {k: v for k, v in r.items() if v}


def momenta(seq):
    """p_i: outer fermion line from vertex i to vertex i+1 (1-based), p_n = v1."""
    n = len(seq)
    infl = {"E1": {"Q": 1}, "E2": {"Q": -1}, "a": {"v2": -1}, "b": {"v2": 1}}
    p = {n: {"v1": 1}}
    cur = {"v1": 1}
    for i in range(1, n + 1):
        cur = add(cur, infl[seq[i - 1]])
        if i < n: p[i] = cur
        else: assert cur == {"v1": 1}
    return p


def program(scheme, L, seq, kind="gen", ins=None):
    """kind: gen | ctp (photon c.t., coefficient of 1/ep, units a TrY^2) | ctf (photon c.t., finite part).
    ins: outer segment carrying qbar^2/q^2 (BMHV) or 1 (NDR) (extra denominator)."""
    bm = scheme == "BMHV"
    n = len(seq)
    p = momenta(seq)
    if bm:
        nm = {"v1": "v1", "v2": "v2", "v3": "v3", "Q": "kb"}
    else:
        nm = {"v1": "p%d" % n, "v2": "p5", "v3": "p7", "Q": "Q"}

    def sl(line, m):
        return "(" + "+".join("(%d)*g_(%d,%s)" % (c, line, nm[k]) for k, c in sorted(m.items())) + ")"

    def dot(m):
        return "(" + "+".join("(%d)*%s.%s" % (ca * cb, nm[a], nm[b]) for a, ca in m.items() for b, cb in m.items()) + ")"
    K = nm["v2"]
    exprs = {}
    for proj in "AB":
        f = []
        for i in range(1, n + 1):
            v = seq[i - 1]
            if v in ("E1", "E2"):
                f.append("g_(1,mu)" if proj == "A" else "g_(1,%s)" % nm["Q"])
            else:
                f.append("g_(1,%s)" % ("al" if v == "a" else "be"))
            f.append(sl(1, p[i]))
        e = "1/2*" + "*".join(f)
        if L >= 2:
            if kind == "gen" and L == 2:
                e += "*(d_(al,be)-cc*%s(al)*%s(be)*iK)" % (K, K)
            else:
                e += "*(d_(al,alp)-cc*%s(al)*%s(alp)*iK)*(d_(be,bep)-cc*%s(be)*%s(bep)*iK)" % (K, K, K, K)
                if kind == "gen":      # explicit inner Weyl loop, p7 = v3 (c->d), p8 = v3 - v2 (d->c)
                    e += "*(-1)*1/2*g_(2,alp)*%s*g_(2,bep)*%s" % (sl(2, {"v3": 1}), sl(2, {"v3": 1, "v2": -1}))
                elif kind == "ctp":
                    if bm:
                        e += "*(2/3*(%s.%s*d_(alp,bep)-%s(alp)*%s(bep))+1/3*h22*d_(alp,bep))" % (K, K, K, K)
                    else:
                        e += "*(2/3*(%s.%s*d_(alp,bep)-%s(alp)*%s(bep)))" % (K, K, K, K)
                elif kind == "ctf":
                    assert bm
                    e += "*(1/3*%s.%s*d_(alp,bep))" % (K, K)
        if ins:
            e += "*" + (dot(p[ins]) if bm else "1")
        exprs[proj] = e + "*VXD"
    # Forcer graph
    pw = {i: 1 for i in range(1, n + 1)}
    if ins: pw[ins] += 1
    vx = []
    for i in range(1, n + 1):
        v = seq[i - 1]; prev = i - 1 if i > 1 else n
        third = {"E1": "Q", "E2": "-Q", "a": "-p5", "b": ("p6" if (L == 3 and kind == "gen") else "p5")}[v]
        vx.append("vx(p%d,-p%d,%s)" % (prev, i, third))
    den = "*".join("1/p%d.p%d^%d" % (i, i, k) for i, k in pw.items())
    if L == 3 and kind == "gen":
        vx += ["vx(p5,p8,-p7)", "vx(p7,-p8,-p6)"]
        den += "*1/p5.p5*1/p6.p6*1/p7.p7*1/p8.p8"
    elif L >= 2:
        den += "*1/p5.p5" if kind == "gen" else "*1/p5.p5^2"
    o = list(HDR) + ["#include- forcer.h", "S cc,iK,VXD,DD;"]
    if bm:
        o += ["V v1,v2,v3,kb;", "S X1,X2,X3,L11,L12,L13,L22,L23,L33,h11,h12,h13,h22,h23,h33,T11,T12,T13,T22,T23,T33;",
              "I mu=4,al=4,be=4,alp=4,bep=4;", open(os.path.join(FW, "hm5.txt")).read()]
    else:
        o += ["Dimension DD;", "I mu,al,be,alp,bep;", "Dimension 4;"]
    for pr in "AB":
        o.append("L E%s = %s;" % (pr, exprs[pr]))
    if bm:
        o += ["trace4,1;"] + (["trace4,2;"] if (L == 3 and kind == "gen") else []) + ["contract;", ".sort", "PolyRatFun rat;"]
        for i in range(1, 4):
            for j in range(i, 4):
                o.append("id v%d.v%d = L%d%d - h%d%d;" % (i, j, i, j, i, j))
            o.append("id v%d.kb = X%d;" % (i, i))
        o += ["id kb.kb = 1;", ".sort", "multiply h11*h12*h13*h22*h23*h33;",
              "id h11^n1?*h12^n2?*h13^n3?*h22^n4?*h23^n5?*h33^n6? = HM(n1-1,n2-1,n3-1,n4-1,n5-1,n6-1);", ".sort"]
        fv = {1: "p%d" % n, 2: "p5", 3: "p7"}
        for i in range(1, 4):
            for j in range(i, 4):
                o.append("id T%d%d = L%d%d - X%d*X%d;" % (i, j, i, j, i, j))
        for i in range(1, 4):
            for j in range(i, 4):
                o.append("id L%d%d = %s.%s;" % (i, j, fv[i], fv[j]))
            o.append("id X%d = %s.Q;" % (i, fv[i]))
    else:
        o += ["tracen,1;"] + (["tracen,2;"] if (L == 3 and kind == "gen") else []) + ["contract;", ".sort", "PolyRatFun rat;",
              "id DD = rat(4-2*ep,1);", "id Q.Q = 1;"]
    o += ["id iK = 1/p5.p5;", "id VXD = %s*%s;" % (den, "*".join(vx)), ".sort", "PolyRatFun;",
          "#call Forcer(msbarexpand=%d,keepzeta2)" % (4 if L == 3 else 5), "B ep,cc;", ".sort", "Format nospaces;", "Format 255;"]
    return o


def run(tag, scheme, L, seq, kind="gen", ins=None):
    """returns F_T as a sympy expression in ep, cc (and z3,...)"""
    cache = os.path.join(FW, tag + ".json")
    if os.path.exists(cache):
        return sp.sympify(json.load(open(cache))["FT"]), sp.sympify(json.load(open(cache))["B"])
    o = program(scheme, L, seq, kind, ins)
    for pr in "AB":
        o.append('#write <%s_%s.res> "(%%E)", E%s' % (tag, pr, pr))
    o.append(".end")
    open(os.path.join(FW, tag + ".frm"), "w").write("\n".join(o))
    r = subprocess.run([FORM, "-p", FORCER, "-q", "-t", FW, tag + ".frm"], cwd=FW, capture_output=True, text=True)
    val = {}
    for pr in "AB":
        fn = os.path.join(FW, "%s_%s.res" % (tag, pr))
        if not os.path.exists(fn):
            raise RuntimeError(tag + "\n" + r.stdout[-3000:] + r.stderr[-1000:])
        txt = open(fn).read().replace("\n", "").replace(" ", "").replace("\\", "").replace("^", "**")
        val[pr] = sp.sympify(txt, locals={"ep": ep, "cc": cc})
        os.remove(fn)
    nrm = 3 if scheme == "BMHV" else (3 - 2 * ep)
    FT = sp.expand(sp.series(sp.expand((val["A"] - val["B"])) / nrm, ep, 0, 3).removeO()) if scheme != "BMHV" else sp.expand((val["A"] - val["B"]) / 3)
    json.dump({"FT": str(FT), "B": str(val["B"])}, open(cache, "w"))
    return FT, val["B"]

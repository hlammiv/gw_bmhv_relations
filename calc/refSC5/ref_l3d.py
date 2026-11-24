"""Referee SC5: independent recomputation of one three-loop class of the J13c singlet chain
(J5 quark loop with 4 quark-gluon vertices, one internal gluon dressed by a ghost bubble = SC5 class L3d),
plus the rule checks that fix its normalization: L1 (LO), L2a C_F part (must be pole-free, finite 4),
gluon self-energy (gluon + ghost bubble, transversality and Z_3 pole).

Written from scratch by the referee; imports nothing from calc/track*.  Graphs enumerated by hand
(slot assignments on the quark loop), Feynman rules derived here:
  Euclidean, weight e^{-S}, D = d + i g A, vertex = -(coefficient in S);  g and 1/(16 pi^2) absorbed in a.
  quark prop  -i p/ /p^2 (p along fermion flow), quark vertex -i gamma_mu (colour T^a)
  gluon prop  (delta - eta k k/k^2)/k^2   (eta = Larin xi: 0 Feynman, 1 Landau)
  ghost bubble inserted in a gluon line: Pi^{cd}_{mu nu}(k) = -C_A delta^{cd} int q1_mu q2_nu/(q1^2 q2^2)
     (loop sign, (i q)(i q) from d cbar, f^{cab} f^{dba} = -C_A delta^{cd}: product -C_A)
  three-gluon vertex  i f^{a1a2a3} sum_sigma sgn(sigma) (k_{s1})_{mu_{s2}} delta_{mu_{s1} mu_{s3}}  (k incoming)
  Larin projector: eps(J5) x eps_{mu mu1 mu2 l} Q_l -> antisymmetrized gamma(mu1) gamma(mu2) gamma(Q); (D-3) dropped.
usage: python3 -I ref_l3d.py run | sum
"""
import itertools, os, subprocess, sys, json
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
FW = os.path.join(HERE, "fw")
FORM = os.path.expanduser("~/opt/form/bin/form")
FORCER = os.path.expanduser("~/opt/src/forcer")
HDR = open(os.path.join(HERE, "..", "trackM4", "form_hdr.txt")).read().strip().replace("WorkSpace 10M", "WorkSpace 100M")
ep, eta = sp.symbols("ep eta")
z2, z3, z4, z5 = sp.symbols("z2 z3 z4 z5")

import sympy.combinatorics  # noqa

def VJ():
    o = ["mu1", "mu2", "Q"]
    s = ""
    for p in itertools.permutations(range(3)):
        sg = sympy.combinatorics.Permutation(list(p)).signature()
        s += ("+" if sg > 0 else "-") + "g_(1,%s,%s,%s)" % tuple(o[i] for i in p)
    return "(" + s + ")"

def glu(k, a, b):
    return "(d_(%s,%s)-eta*%s(%s)*%s(%s)/%s.%s)" % (a, b, k, a, k, b, k, k)

def quark_loop(nslots, att):
    """att[s] = (index, incoming momentum string) for slot s = 1..n (fermion-flow order after J).
    returns numerator string (incl. loop sign), line list, vx list. Lines q0 (merged through J, power 2), q1..q_{n-1}."""
    lines = [("q0", 2)] + [("q%d" % s, 1) for s in range(1, nslots)]
    # trace against flow: VJ S(q0) G_n S(q_{n-1}) ... G_1 S(q0)
    tr = [VJ(), "(-i_)*g_(1,q0)"]
    for s in range(nslots, 0, -1):
        tr.append("(-i_)*g_(1,%s)" % att[s][0])
        tr.append("(-i_)*g_(1,%s)" % ("q%d" % (s - 1) if s > 1 else "q0"))
    vx = []
    for s in range(1, nslots + 1):
        qin = "q%d" % (s - 1)
        qout = "q%d" % s if s < nslots else "q0"
        vx.append("vx(%s,-%s,%s)" % (qin, qout, att[s][1]))
    return "(-1)*" + "*".join(tr), lines, vx

def job_L1(order):
    a = {order[0]: ("mu1", "Q"), order[1]: ("mu2", "-Q")}
    num, lines, vx = quark_loop(2, a)
    return num, lines, vx, ["mu1", "mu2"]

def internal_graphs():
    """all 12 placements: (s_E1, s_E2, s_i, s_j) with s_i < s_j the internal-gluon endpoints"""
    out = []
    for e1, e2 in itertools.permutations(range(1, 5), 2):
        i, j = sorted(set(range(1, 5)) - {e1, e2})
        out.append((e1, e2, i, j))
    return out

def job_L2a(g):
    e1, e2, i, j = g
    a = {e1: ("mu1", "Q"), e2: ("mu2", "-Q"), i: ("xi", "-k1"), j: ("xj", "k1")}
    num, lines, vx = quark_loop(4, a)
    num += "*" + glu("k1", "xi", "xj")
    return num, lines + [("k1", 1)], vx, ["mu1", "mu2", "xi", "xj"]

def job_L3d(g):
    """internal gluon v_i -(k1)-> G1 ; ghost bubble a: G2->G1, b: G1->G2 ; G2 -(k2)-> v_j.
    Pi-hat_{mu nu} = q1_mu q2_nu with q1 = -b (at G1, index nu1), q2 = -a (at G2, index nu2); -C_A applied later."""
    e1, e2, i, j = g
    a = {e1: ("mu1", "Q"), e2: ("mu2", "-Q"), i: ("xi", "-k1"), j: ("xj", "k2")}
    num, lines, vx = quark_loop(4, a)
    num += "*" + glu("k1", "xi", "nu1") + "*" + glu("k2", "nu2", "xj") + "*gb(nu1)*ga(nu2)"
    vx += ["vx(k1,ga,-gb)", "vx(-k2,-ga,gb)"]
    return num, lines + [("k1", 1), ("k2", 1), ("ga", 1), ("gb", 1)], vx, ["mu1", "mu2", "xi", "xj", "nu1", "nu2"]

def v3(i, k):
    """3g vertex Lorentz part (without i f): i = 3 indices, k = 3 incoming momenta (strings)"""
    terms = []
    for p in itertools.permutations(range(3)):
        sg = sympy.combinatorics.Permutation(list(p)).signature()
        terms.append("%s%s*d_(%s,%s)" % ("+" if sg > 0 else "-", mom(k[p[0]], i[p[1]]), i[p[0]], i[p[2]]))
    return "(" + "".join(terms) + ")"

def mom(k, idx):
    # k like "Q", "-r", "-s": return k(idx)
    if k.startswith("-"):
        return "(-%s(%s))" % (k[1:], idx)
    return "%s(%s)" % (k, idx)

def job_SEglu():
    """(1/2) * (i)^2 C_A * V3(A) V3(B) D(r) D(s); A: ext al (Q in), legs r,s out; B: ext be (-Q in), r,s in."""
    VA = v3(["al", "r1", "s1"], ["Q", "-rr", "-ss"])
    VB = v3(["be", "r2", "s2"], ["-Q", "rr", "ss"])
    num = "(-1/2)*%s*%s*%s*%s" % (VA, VB, glu("rr", "r1", "r2"), glu("ss", "s1", "s2"))
    return num, [("rr", 1), ("ss", 1)], ["vx(Q,-rr,-ss)", "vx(-Q,rr,ss)"], ["al", "be", "r1", "r2", "s1", "s2"]

def job_SEgh():
    """ghost bubble, -C_A q1_al q2_be, colour C_A factored: coefficient -1; G1 (al, Q in): vx(Q,a,-b), q1=-b, q2=-a"""
    num = "(-1)*gb(al)*ga(be)"
    return num, [("ga", 1), ("gb", 1)], ["vx(Q,ga,-gb)", "vx(-Q,-ga,gb)"], ["al", "be"]

def form(tag, num, lines, vx, idx, depth=3, proj=None):
    cache = os.path.join(FW, tag + ".json")
    if os.path.exists(cache):
        return sp.sympify(json.load(open(cache))["v"], locals=dict(ep=ep, eta=eta, z2=z2, z3=z3, z4=z4, z5=z5, I=sp.I))
    vecs = sorted({l for l, _ in lines})
    o = [HDR, "#include- forcer.h", "V %s;" % ",".join(vecs), "S D,eta,VXD;", "Dimension D;", "I %s;" % ",".join(idx)]
    body = num + ("*" + proj if proj else "")
    o += ["L F = %s*VXD;" % body]
    if "g_(" in body:
        o += ["tracen,1;"]
    o += ["contract;", "id D = 4-2*ep;", ".sort"]
    den = "*".join("1/%s.%s^%d" % (l, l, p) for l, p in lines)
    o += ["id VXD = %s*%s;" % (den, "*".join(vx)), ".sort", "#call Forcer(msbarexpand=%d,keepzeta2)" % depth,
          "id Q.Q = 1;", "B ep,eta;", ".sort", "Format nospaces;", "Format 250;", '#write <%s.res> "(%%E)", F' % tag, ".end"]
    open(os.path.join(FW, tag + ".frm"), "w").write("\n".join(o))
    r = subprocess.run([FORM, "-p", FORCER, "-q", "-t", FW, tag + ".frm"], cwd=FW, capture_output=True, text=True,
                       stdin=subprocess.DEVNULL)
    fn = os.path.join(FW, tag + ".res")
    if not os.path.exists(fn):
        raise RuntimeError(tag + r.stdout[-3000:] + r.stderr[-2000:])
    t = open(fn).read().replace("\\\n", "").replace("\n", "").replace(" ", "").replace("^", "**").replace("i_", "I")
    v = sp.expand(sp.sympify(t, locals=dict(ep=ep, eta=eta, z2=z2, z3=z3, z4=z4, z5=z5, I=sp.I)))
    os.remove(fn)
    json.dump({"v": str(v)}, open(cache, "w"))
    return v

def run(which):
    res = {}
    if which in ("small", "all"):
        res["L1"] = sum(form("L1_%d%d" % o, *job_L1(o)) for o in ((1, 2), (2, 1)))
        for pn, pj in (("dd", "d_(al,be)"), ("QQ", "Q(al)*Q(be)")):
            res["SEglu" + pn] = form("SEglu" + pn, *job_SEglu(), proj=pj)
            res["SEgh" + pn] = form("SEgh" + pn, *job_SEgh(), proj=pj)
        res["L2aCF"] = sum(form("L2a_%d%d%d%d" % g, *job_L2a(g)) for g in internal_graphs())
    if which in ("l3d", "all"):
        res["L3dhat"] = 0
        for g in internal_graphs():
            res["L3dhat"] += form("L3d_%d%d%d%d" % g, *job_L3d(g))
            print("done", g, flush=True)
    return res

def report():
    r = run("all")
    L10 = r["L1"].subs(ep, 0)
    print("L1 =", sp.factor(L10), " full:", sp.series(sp.expand(r["L1"] / L10), ep, 0, 2))
    # gluon self-energy (C_A factored out): Pi_{mu nu} = Pi_T (Q^2 d - Q Q) [+ non-transverse]
    for nm in ("glu", "gh"):
        dd, QQ = r["SE" + nm + "dd"], r["SE" + nm + "QQ"]
        print("SE %s: dd pole %s, QQ pole %s" % (nm, sp.expand(dd).coeff(ep, -1), sp.expand(QQ).coeff(ep, -1)))
    dd = sp.expand(r["SEgludd"] + r["SEghdd"]); QQ = sp.expand(r["SEgluQQ"] + r["SEghQQ"])
    print("SE total: QQ projection =", sp.simplify(QQ), "; Pi_T pole = dd pole/(D-1) at D=4:", sp.factor(dd.coeff(ep, -1) / 3),
          " [expect 5/3 + eta/2]")
    x = sp.expand(r["L2aCF"] / L10)
    print("L2a C_F part / L1(0): poles", [sp.factor(x.coeff(ep, k)) for k in (-2, -1)], " finite", sp.factor(x.coeff(ep, 0)),
          " [expect 0, 4]")
    y = sp.expand(-r["L3dhat"] / L10)      # C_F C_A coefficient: -C_A from Pi, C_F from the quark trace (all 12 graphs)
    for k in (-3, -2, -1, 0):
        print("L3d C_F C_A / L1(0), ep^%d: %s" % (k, sp.factor(y.coeff(ep, k))))
    yD = sp.expand(sp.series(y * (1 - 2 * ep), ep, 0, 1).removeO())
    print("with (D-3)/(D-3)|_4 kept (J13c normalization): pole", sp.factor(yD.coeff(ep, -1)), " finite", sp.factor(yD.coeff(ep, 0)))

if __name__ == "__main__":
    if sys.argv[1] == "run":
        run(sys.argv[2])
    else:
        report()

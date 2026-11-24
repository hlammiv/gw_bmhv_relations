"""
J13 diagram engine: Euclidean QED Feynman graphs -> one FORM+Forcer program per graph.

Conventions (Euclidean, every index D-dimensional, Larin's prescription):
  fermion propagator  -i k/ /k^2 (k along the fermion arrow); photon vertex -i gamma_al;
  photon propagator  (d_ab - eta k_a k_b/k^2)/k^2   (eta = 1 - xi' = Larin's xi);
  closed fermion loop -1;  operator insertions enter with +1.
  J5^mu (Larin)  ->  E^mu = e_(mu,a,b,c) g_(a,b,c)    (constant factors irrelevant, fixed at LO)
  K^mu = 4 eps A d A  at q = 0: two legs, incoming k1 (index nu), k2 (index sig):
         V = 4 i e_(mu,nu,rho,sig) (k2 - k1)_rho
  quark-line projectors and gluon projector e_(mu,mu1,mu2,Q) are D-dimensional; e_ e_ contracted
  by FORM in D dimensions (determinant of D-dim metrics), as in Larin / Chen 2304.13814.
Couplings: a diagram with n photon propagators carries a^n relative to the LO factor
(the overall e^2/16pi^2 of the photon matrix elements is dropped).  MS-bar loop measure (Forcer).

A graph is given by
  loops : list of cyclic vertex lists, trace order Tr[G_v1 S_1 G_v2 S_2 ... G_vn S_n],
          S_i flowing from v_{i+1} to v_i
  lines : list of open fermion lines (vertex list), string order  G_v1 S_1 ... S_{n-1} G_vn,
          fermion enters at v_n and leaves at v_1 (the external spinor indices are projected)
  phot  : list of (u, v) internal photon propagators (orientation u -> v)
  verts : dict v -> type in {'J','K','A1','A2','x','qin','qout'}; ext momentum: A1/qin +Q, A2/qout -Q
          (or as given in 'ext')
"""
import json
import os
import subprocess
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
FORM = os.path.expanduser("~/opt/form/bin/form")
FORCER = os.path.expanduser("~/opt/src/forcer")
WORK = os.path.join(HERE, "fw")
RES = os.path.join(HERE, "results")
os.makedirs(WORK, exist_ok=True)
os.makedirs(RES, exist_ok=True)
HDR = open(os.path.join(HERE, "form_hdr.txt")).read().strip()


class UF:
    def __init__(self):
        self.p = {}

    def f(self, x):
        self.p.setdefault(x, x)
        while self.p[x] != x:
            x = self.p[x]
        return x

    def u(self, a, b):
        self.p[self.f(a)] = self.f(b)


def program(g, tag, proj, msbar):
    verts = g["verts"]
    ext = g.get("ext", {})
    phot = g.get("phot", [])
    loops = g.get("loops", [])
    lines = g.get("lines", [])
    edges = {}
    for k, (u, v) in enumerate(phot):
        edges["ph%d" % k] = (u, v)
    allstr = [("loop", s) for s in loops] + [("line", s) for s in lines]
    for sid, (kind, seq) in enumerate(allstr):
        n = len(seq)
        for i in range(n if kind == "loop" else n - 1):
            edges["f%d_%d" % (sid, i)] = (seq[(i + 1) % n], seq[i])
    uf = UF()
    for e in edges:
        uf.f(e)
    zero = [v for v, t in verts.items() if t in ("J", "JV", "JR", "JL", "K") and v not in ext]
    for v in zero:
        inc = [e for e, (a, b) in edges.items() if b == v]
        out = [e for e, (a, b) in edges.items() if a == v]
        if not inc and not out:
            continue
        assert len(inc) == 1 and len(out) == 1, (v, inc, out)
        uf.u(inc[0], out[0])
    classes = {}
    for e in sorted(edges):
        classes.setdefault(uf.f(e), []).append(e)
    sym, pw = {}, {}
    for j, r in enumerate(sorted(classes)):
        s = "p%d" % (j + 1)
        for e in classes[r]:
            sym[e] = s
        pw[s] = len(classes[r])
    assert len(pw) <= 11
    vxs = []
    for v, t in verts.items():
        if v in zero:
            continue
        m = [sym[e] for e, (a, b) in edges.items() if b == v]
        m += ["-" + sym[e] for e, (a, b) in edges.items() if a == v]
        em = ext.get(v, {"A1": "Q", "A2": "-Q", "qin": "Q", "qout": "-Q"}.get(t, "0"))
        if em != "0":
            m.append(em)
        vxs.append("vx(%s)" % ",".join(m))
    fac = ["(-1)"] * len(loops)
    strs = []
    for sid, (kind, seq) in enumerate(allstr):
        li = sid + 1
        n = len(seq)
        el = []
        for i in range(n):
            v = seq[i]
            t = verts[v]
            if t == "J":
                el.append("e_(mu,jj1,jj2,jj3)*g_(%d,jj1,jj2,jj3)" % li)
            elif t == "JR":   # gamma^mu g5hat, g5hat = e_(h1..h4) g_(h1..h4) (D-dim, constants dropped)
                el.append("g_(%d,mu)*e_(hh1,hh2,hh3,hh4)*g_(%d,hh1,hh2,hh3,hh4)" % (li, li))
            elif t == "JL":   # -g5hat gamma^mu
                el.append("(-1)*e_(hh1,hh2,hh3,hh4)*g_(%d,hh1,hh2,hh3,hh4)*g_(%d,mu)" % (li, li))
            elif t == "JV":
                el.append("g_(%d,mu)" % li)
            elif t == "A1":
                el.append("(-i_)*g_(%d,mu1)" % li)
            elif t == "A2":
                el.append("(-i_)*g_(%d,mu2)" % li)
            elif t == "x":
                ks = [k for k, (a, b) in enumerate(phot) if a == v or b == v]
                assert len(ks) == 1, v
                k = ks[0]
                el.append("(-i_)*g_(%d,%s%d)" % (li, "al" if phot[k][0] == v else "be", k))
            elif t in ("qin", "qout"):
                pass
            else:
                raise ValueError(t)
            if kind == "loop" or i < n - 1:
                el.append("(-i_)*g_(%d,%s)" % (li, sym["f%d_%d" % (sid, i)]))
        strs.append((li, kind, "*".join(el)))
    phnum = []
    for k, (u, v) in enumerate(phot):
        r = sym["ph%d" % k]
        phnum.append("(d_(al%d,be%d)-eta*%s(al%d)*%s(be%d)/%s.%s)" % (k, k, r, k, r, k, r, r))
    kfac = []
    for vK, t in verts.items():
        if t != "K":
            continue
        inc = [k for k, (u, v) in enumerate(phot) if v == vK]
        out = [k for k, (u, v) in enumerate(phot) if u == vK]
        if inc:
            k1, k2 = inc[0], out[0]
            r = sym["ph%d" % k1]
            kfac.append("4*i_*e_(mu,be%d,rhoK,al%d)*(-2)*%s(rhoK)" % (k1, k2, r))
        else:
            kfac.append("4*i_*e_(mu,mu1,rhoK,mu2)*(-2)*Q(rhoK)")
    expr = fac + [s for li, kind, s in strs] + phnum + kfac + [g.get("sym", "1")]
    ln = [li for li, kind, s in strs if kind == "line"]
    den = ["1/%s.%s^%d" % (p, p, m) for p, m in pw.items()]
    nph = max(1, len(phot))
    out = [HDR, "#include- forcer.h", "S D,eta,PPINV;", "Dimension D;",
           "I mu,mu1,mu2,jj1,jj2,jj3,rhoK,nuP,kk1,kk2,kk3,hh1,hh2,hh3,hh4,%s;" % ",".join(
               "al%d,be%d" % (k, k) for k in range(nph)),
           "S VXDEN;"]
    projs = proj if ln else {"PG": "e_(mu,mu1,mu2,nuP)*Q(nuP)"}
    for pn, pr in projs.items():
        prs = pr.replace("LINE", str(ln[0]) if ln else "0")
        out.append("L %s = %s*%s*VXDEN;" % (pn, "*".join(expr), prs))
    for li in range(len(allstr), 0, -1):
        out.append("tracen,%d;" % li)
    out += ["contract;", "id PPINV = 1/Q.Q;", "id D = 4-2*ep;", ".sort"]
    if den or vxs:
        out += ["id VXDEN = %s;" % "*".join(den + vxs), ".sort"]
        out += ["#call Forcer(msbarexpand=%d,keepzeta2)" % msbar]
    else:
        out += ["id VXDEN = 1;", "id Q.Q = 1;"]
    out += ["B ep,eta;", ".sort"]
    for pn in projs:
        out.append('#write <%s_%s.res> "%s = (%%E);", %s' % (tag, pn, pn, pn))
    out.append(".end")
    return "\n".join(out), list(projs)


def parse(txt):
    txt = txt.replace("\n", "").replace(" ", "").replace("Q.Q", "1").replace("order", "1")
    rhs = txt.split("=", 1)[1].rstrip(";").replace("^", "**")
    loc = {"ep": sp.Symbol("ep"), "eta": sp.Symbol("eta"), "z2": sp.pi**2/6, "z3": sp.zeta(3),
           "z4": sp.pi**4/90, "z5": sp.zeta(5), "z6": sp.pi**6/945, "z7": sp.zeta(7), "i_": sp.I}
    return sp.sympify(rhs, locals=loc)


def run(g, tag, proj=None, msbar=4, verbose=False):
    resf = os.path.join(RES, tag + ".json")
    if os.path.exists(resf):
        d = json.load(open(resf))
        return {k: sp.sympify(v, locals={"ep": sp.Symbol("ep"), "eta": sp.Symbol("eta")})
                for k, v in d["res"].items()}
    prog, pnames = program(g, tag, proj or {}, msbar)
    fn = os.path.join(WORK, tag + ".frm")
    open(fn, "w").write(prog)
    r = subprocess.run(["nice", "-n", "19", FORM, "-q", "-p", FORCER, "-t", WORK, tag + ".frm"],
                       cwd=WORK, capture_output=True, text=True, stdin=subprocess.DEVNULL)
    res = {}
    for pn in pnames:
        f = os.path.join(WORK, "%s_%s.res" % (tag, pn))
        if not os.path.exists(f):
            raise RuntimeError("FORM failed %s:\n%s" % (tag, (r.stdout + r.stderr)[-3000:]))
        res[pn] = sp.expand(parse(open(f).read()))
        os.remove(f)
    json.dump({"graph": g, "res": {k: str(v) for k, v in res.items()}}, open(resf, "w"))
    if verbose:
        print(tag, res, flush=True)
    return res

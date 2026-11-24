"""
Referee pipeline (independent of calc/trackM3: no import, own diagram generation, own moments,
own counterterm bookkeeping).  BMHV, right-handed loop, three-photon function at (k,-k,0), k
four-dimensional (u = 0).  EVERYTHING EUCLIDEAN: FORM vectors are the Forcer momenta, Q.Q = 1.

Numerator of an ordering V_1..V_n (V_1 = E1):  (1/2) Tr4[ G(V_1) qb_1 G(V_2) qb_2 ... G(V_n) qb_n g5 ]
contracted with e_(mu1,mu2,mu3,Q); q_n = l1, q_{i-1} = q_i + p_in(V_i); qb = bar part.
Photon (Euclidean): [delta - (1-xi) r r / r^2]/r^2 -> F: g_(al)..g_(al)/D ; G: -(1-xi) rb..rb / D^2.
Bar dot products: lb_i.lb_j = x_i x_j + tb_ij, lb_i.Q = x_i = l_i.Q, tb moments by barmom (rank 3 in
the N = d-1 transverse space), T_ij = l_i.l_j - x_i x_j.
Normalisation: with Euclidean numerators AND denominators the Minkowski phases give one
L-independent constant (derivation in the report), so K_L = C * FORM_L with C fixed at L = 1 and
NO further sign: the L = 2 blob is then a prediction.
Kinetic counterterm insertion on segment s:  x (-c) qb_s^2 / q_s^2 ; vertex insertion: x c.
"""
import itertools, os, re, subprocess, json, sys
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import barmom

FORM = os.path.expanduser("~/opt/form/bin/form")
FORCER = os.path.expanduser("~/opt/src/forcer")
WORK = os.path.join(HERE, "fw")
os.makedirs(WORK, exist_ok=True)
ep, xi = sp.symbols('ep xi')


def diagrams(L):
    """distinct cyclic orderings: E1 first; photons unlabeled, endpoints unordered."""
    labs = ["E2", "E3"] + [(j, s) for j in range(L - 1) for s in "ab"]
    seen = set(); out = []
    for perm in itertools.permutations(labs):
        seq = ["E1"] + list(perm)
        best = None
        for pj in itertools.permutations(range(L - 1)):
            for sw in itertools.product([0, 1], repeat=L - 1):
                img = []
                for v in seq:
                    if isinstance(v, tuple):
                        j, s = v; jj = pj[j]
                        s2 = s if not sw[j] else ("b" if s == "a" else "a")
                        img.append("P%d%s" % (jj, s2))
                    else:
                        img.append(v)
                t = tuple(img)
                if best is None or t < best:
                    best = t
        if best not in seen:
            seen.add(best); out.append(list(best))
    return out


def inflow(v):
    if v == "E1": return {"Q": 1}
    if v == "E2": return {"Q": -1}
    if v == "E3": return {}
    j = int(v[1]); return {"l%d" % (j + 2): (1 if v[2] == "a" else -1)}


def addm(a, b):
    c = dict(a)
    for k, v in b.items():
        c[k] = c.get(k, 0) + v
    return {k: v for k, v in c.items() if v}


BARV = {"l1": "lb1", "l2": "lb2", "l3": "lb3", "Q": "kb"}


def slash(m):
    return "(" + "+".join("(%d)*g_(1,%s)" % (c, BARV[k]) for k, c in sorted(m.items())) + ")"


def bardot(m):
    """qbar.qbar of a momentum combination, in FORM vectors lb/kb."""
    t = []
    for a, ca in m.items():
        for b, cb in m.items():
            t.append("(%d)*%s.%s" % (ca * cb, BARV[a], BARV[b]))
    return "(" + "+".join(t) + ")"


_TAB = {}


def bmtable():
    if "t" not in _TAB:
        _TAB["t"] = barmom.table(5, os.path.join(WORK, "bm5.txt"))
    return _TAB["t"]


def program(L, seq, tag, depth, parts, ins=(), phw=None, exins=False):
    """parts: list of tuples of 'F'/'G' per photon.  ins: list of segment indices (1..n) carrying a
    kinetic insertion qb^2/q^2 (repeats allowed).  phw: override for photon 0: FORM expression in
    the symbols RR (= rbar slash pair marker handled below), see dressed parts."""
    n = len(seq)
    q = [None] * (n + 1)
    q[n] = {"l1": 1}
    for i in range(n, 1, -1):
        q[i - 1] = addm(q[i], inflow(seq[i - 1]))
    assert addm(q[1], inflow(seq[0])) == q[n]
    # lines
    lab = [None] * (n + 1); pw = {}; nl = 0
    for i in range(1, n + 1):
        if i >= 2 and seq[i - 1] == "E3":
            lab[i] = lab[i - 1]; pw[lab[i]] += 1; continue
        nl += 1; lab[i] = "p%d" % nl; pw[lab[i]] = 1
    ph = {}
    for j in range(L - 1):
        nl += 1; ph["l%d" % (j + 2)] = "p%d" % nl   # photon denominators come with the weight w
    vec = {"l1": lab[n], "Q": "Q", **ph}
    vxs = []
    for i in range(1, n + 1):
        v = seq[i - 1]
        if v == "E3":
            continue
        m = [lab[i], "-" + lab[i - 1 if i > 1 else n]]
        fl = inflow(v)
        if fl:
            (k, c), = fl.items(); m.append(("" if c > 0 else "-") + vec[k])
        vxs.append("vx(%s)" % ",".join(m))
    insfac = []
    for s in ins:
        pw[lab[s]] += 1; insfac.append(bardot(q[s]))
    exprs = []
    for pt in parts:
        f = []
        for i in range(1, n + 1):
            v = seq[i - 1]
            if v in ("E1", "E2", "E3"):
                f.append("g_(1,mu%s)" % v[1])
            else:
                j = int(v[1])
                if pt[j] == "F":
                    f.append("g_(1,al%d)" % j)
                else:
                    f.append("g_(1,lb%d)" % (j + 2))
            f.append(slash(q[i]))
        w = []
        for j in range(L - 1):
            r = ph["l%d" % (j + 2)]
            if phw is not None and j == 0:
                w.append(phw[pt[j]].format(r=r))
            elif pt[j] == "F":
                w.append("1/%s.%s" % (r, r))
            else:
                w.append("(-1)/%s.%s^2" % (r, r))
        exprs.append(("".join(pt) or "0", "*".join(f), "*".join(w + insfac) or "1"))
    den = "*".join("1/%s.%s^%d" % (p, p, k) for p, k in pw.items())
    o = ["#-", "#: WorkSpace 100M", "#: MaxTermSize 2M", "#: LargeSize 300M", "#: SmallSize 30M",
         "#: ScratchSize 200M", "#: TermsInSmall 300K",
         "#include- forcer.h", "V lb1,lb2,lb3,kb;", "S VXD,X1,X2,X3,L11,L12,L13,L22,L23,L33;",
         "S tb11,tb12,tb13,tb22,tb23,tb33,T11,T12,T13,T22,T23,T33,DR;",
         "I mu1=4,mu2=4,mu3=4,al0=4,al1=4;", bmtable()]
    for nm, f, w in exprs:
        o.append("L K%s = 1/2*%s*g5_(1)*e_(mu1,mu2,mu3,kb)*VXD*%s;" % (nm, f, w))
    o += ["trace4,1;", "contract;", ".sort", "PolyRatFun rat;"]
    for i in range(1, 4):
        for j in range(i, 4):
            o.append("id lb%d.lb%d = X%d*X%d + tb%d%d;" % (i, j, i, j, i, j))
        o.append("id lb%d.kb = X%d;" % (i, i))
    o += ["id kb.kb = 1;", ".sort",
          "multiply tb11*tb12*tb13*tb22*tb23*tb33;",
          "id tb11^n1?*tb12^n2?*tb13^n3?*tb22^n4?*tb23^n5?*tb33^n6? = BM(n1-1,n2-1,n3-1,n4-1,n5-1,n6-1);",
          ".sort"]
    for i in range(1, 4):
        for j in range(i, 4):
            o.append("id T%d%d = L%d%d - X%d*X%d;" % (i, j, i, j, i, j))
    names = ["l1"] + list(ph)
    for a in range(len(names)):
        for b in range(a, len(names)):
            o.append("id L%d%d = %s.%s;" % (a + 1, b + 1, vec[names[a]], vec[names[b]]))
        o.append("id X%d = %s.Q;" % (a + 1, vec[names[a]]))
    exs = ("*ex(%s)" % ph["l2"]) if exins else ""
    o += ["id VXD = %s*%s%s;" % (den, "*".join(vxs), exs), ".sort", "PolyRatFun;",
          "#call Forcer(msbarexpand=%d,keepzeta2)" % depth, "B ep;", ".sort"]
    for nm, _, _ in exprs:
        o.append('#write <%s_%s.res> "(%%E)", K%s' % (tag, nm, nm))
    o.append(".end")
    return "\n".join(o)


def run(L, seq, tag, depth, parts, **kw):
    cache = os.path.join(WORK, tag + ".json")
    if os.path.exists(cache):
        return {tuple(k) if k != "0" else (): sp.sympify(v) for k, v in json.load(open(cache)).items()}
    prog = program(L, seq, tag, depth, parts, **kw)
    open(os.path.join(WORK, tag + ".frm"), "w").write(prog)
    r = subprocess.run([FORM, "-p", FORCER, "-q", "-t", WORK, tag + ".frm"], cwd=WORK,
                       capture_output=True, text=True)
    res = {}
    for pt in parts:
        nm = "".join(pt) or "0"
        fn = os.path.join(WORK, "%s_%s.res" % (tag, nm))
        if not os.path.exists(fn):
            raise RuntimeError(tag + r.stdout[-3000:] + r.stderr[-1000:])
        txt = open(fn).read().replace("\n", "").replace(" ", "").replace("^", "**")
        res[pt] = sp.sympify(txt, locals={"ep": ep})
        os.remove(fn)
    json.dump({("".join(k) or "0"): str(v) for k, v in res.items()}, open(cache, "w"))
    return res

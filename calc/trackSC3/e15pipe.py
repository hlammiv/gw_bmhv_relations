"""SC3 item (2), engine.  ADAPTED COPY of calc/trackJ5/pipe.py (the J5 worker's engine; independent of the referee's
calc/refJ5).  Changes made for SC3:
  * the bar-moment table is NOT the referee's calc/refM3b/barmom.py: it is the sequential-frame table of
    calc/trackSC3/mom.py (own derivation; identical, entry by entry, to the old table: mom.out);
  * run() returns the transverse F_T = (A-B)/3 [(A-B)/(d-1) in NDR] AND the longitudinal B = Q.Pi.Q;
  * results are cached in res/ (kept), FORM scratch in fw/; WorkSpace raised to 40M for three loops.
The T6 graph list, the counterterm classes and their assembly are in e15_t6.py (written for SC3).
---- original docstring of calc/trackJ5/pipe.py ----

Track J5 pipeline: transverse photon self-energy of abelian chiral QED (one right-handed Weyl loop with the two
external photons on it), BMHV or NDR, FORM 4.3.1 + Forcer, single-threaded.

Conventions (derivation in derivation/trackH/trackJ5_beta3.tex, Sec. 3):
  Minkowski rules: vertex i e Y gbar^mu P_R, fermion propagator i qslash/q^2, photon -i P/k^2 with
  P = g - (1-xi) k k/k^2, closed loop -1.  Then for an L-loop graph with one fermion loop
      Pi^{mu nu} = - a^L (charges) F,   F = sum_orderings int_E (1/2) Tr4[...] * weights / denominators,
  where int_E is Forcer's Euclidean measure (MS-bar, e^{ep gamma} per loop) and every Minkowski dot product has been
  replaced by the Euclidean one (allowed because the projected quantity is dimensionless: the signs cancel, the
  measures give i^L, and i^L (-i)^(L-1) i^0 ... = i combine with the vertex/propagator phases to the overall -1).
  Transverse part, external momentum Q four-dimensional, Q.Q = 1:
      BMHV: Pi_T = (gbar.Pi - Q.Pi.Q)/3,     NDR: Pi_T = (g.Pi - Q.Pi.Q)/(d-1),
  and the form factor of -(1/4)F^2 is T = 1 - Pi_T, so a graph contributes  dT = + a^L (charges) F_T.
  BMHV numerators: P_R qslash gbar P_R = qbar-slash gbar P_R, so the open strings are four-dimensional (trace4);
  bar dot products lb_i.lb_j = X_i X_j + tb_ij, X_i = l_i.Q, and tb moments from the rank-3 table of
  calc/refM3b/barmom.py (E[tb...] in terms of T_ij = l_i.l_j - X_i X_j).  NDR: d-dimensional trace (tracen).
Insertions: kinetic counterterm c_k psibar i dbarslash P_R psi on segment s -> factor (-c_k) qbar_s^2/q_s^2
(NDR: -c_k); vertex counterterm (c_v x tree vertex) -> factor c_v.  These factors are applied in the callers.
Dressed photon 0: weight (P X P)/k^4 between gbar^alpha .. gbar^beta with X = x1 kbar kbar + x2 gbar; the caller
passes FORM monomials for the 'F' (gbar..gbar) and 'G' (kbarslash..kbarslash) parts, and ex(p) = ep G(1,1) (p^2)^-ep.
"""
import itertools, os, subprocess, json, sys
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mom                                      # SC3 sequential-frame table

FORM = os.path.expanduser("~/opt/form/bin/form")
FORCER = os.path.expanduser("~/opt/src/forcer")
WORK = os.path.join(HERE, "fw")
RES = os.path.join(HERE, "res")
os.makedirs(WORK, exist_ok=True); os.makedirs(RES, exist_ok=True)
ep, xi = sp.symbols('ep xi')
HDR = open(os.path.join(HERE, "..", "trackM4", "form_hdr.txt")).read().split("\n")
HDR = [h.replace("WorkSpace 10M", "WorkSpace 40M") for h in HDR if h.strip()]


def diagrams(L):
    """distinct cyclic orderings of E1, E2 and L-1 unlabeled photons (endpoints unordered); E1 first."""
    labs = ["E2"] + [(j, s) for j in range(L - 1) for s in "ab"]
    seen, out = set(), []
    for perm in itertools.permutations(labs):
        seq = ["E1"] + list(perm)
        best = None
        for pj in itertools.permutations(range(L - 1)):
            for sw in itertools.product([0, 1], repeat=L - 1):
                img = []
                for v in seq:
                    if isinstance(v, tuple):
                        j, s = v
                        s2 = s if not sw[j] else ("b" if s == "a" else "a")
                        img.append("P%d%s" % (pj[j], s2))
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
    j = int(v[1]); return {"l%d" % (j + 2): (1 if v[2] == "a" else -1)}


def addm(a, b):
    c = dict(a)
    for k, v in b.items():
        c[k] = c.get(k, 0) + v
    return {k: v for k, v in c.items() if v}


def segments(seq):
    n = len(seq)
    q = [None] * (n + 1)
    q[n] = {"l1": 1}
    for i in range(n, 1, -1):
        q[i - 1] = addm(q[i], inflow(seq[i - 1]))
    assert addm(q[1], inflow(seq[0])) == q[n]
    return q


_TAB = {}


def bmtable():
    if "t" not in _TAB:
        _TAB["t"] = mom.build(5, 3)
    return _TAB["t"]


def program(L, seq, tag, depth, parts, scheme, ins=(), phw=None, exins=False):
    """parts: tuples of 'F'/'G' per photon. ins: segments with a kinetic insertion qbar^2/q^2 (BMHV) or 1 (NDR).
    phw: dict part -> FORM weight for photon 0 with {r} = its line momentum (overrides 1/r^2, -1/r^4)."""
    bm = scheme == "BMHV"
    n = len(seq)
    q = segments(seq)
    lab, pw = [None] * (n + 1), {}
    for i in range(1, n + 1):
        lab[i] = "p%d" % i; pw[lab[i]] = 1
    nl = n; ph = {}
    for j in range(L - 1):
        nl += 1; ph["l%d" % (j + 2)] = "p%d" % nl
    vec = {"l1": lab[n], "Q": "Q", **ph}
    V = {"l1": "lb1", "l2": "lb2", "l3": "lb3", "Q": "kb"} if bm else {"l1": "lf1", "l2": "lf2", "l3": "lf3", "Q": "Q"}

    def slash(m):
        return "(" + "+".join("(%d)*g_(1,%s)" % (c, V[k]) for k, c in sorted(m.items())) + ")"

    def dot(m):
        return "(" + "+".join("(%d)*%s.%s" % (ca * cb, V[a], V[b]) for a, ca in m.items() for b, cb in m.items()) + ")"
    vxs = []
    for i in range(1, n + 1):
        v = seq[i - 1]
        mm = [lab[i], "-" + lab[i - 1 if i > 1 else n]]
        (k, c), = inflow(v).items()
        mm.append(("" if c > 0 else "-") + vec[k])
        vxs.append("vx(%s)" % ",".join(mm))
    insfac = []
    for s in ins:
        pw[lab[s]] += 1
        if bm:
            insfac.append(dot(q[s]))
        else:
            insfac.append("(%s)" % dot(q[s]))
    exprs = []
    for pt in parts:
        for proj in ("A", "B"):
            f = []
            for i in range(1, n + 1):
                v = seq[i - 1]
                if v in ("E1", "E2"):
                    f.append("g_(1,mu1)" if proj == "A" else "g_(1,%s)" % ("kb" if bm else "Q"))
                else:
                    j = int(v[1])
                    f.append("g_(1,al%d)" % j if pt[j] == "F" else "g_(1,%s)" % V["l%d" % (j + 2)])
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
            exprs.append(("".join(pt) or "0", proj, "*".join(f), "*".join(w + insfac) or "1"))
    den = "*".join("1/%s.%s^%d" % (p, p, k) for p, k in pw.items())
    o = list(HDR) + ["#include- forcer.h"]
    if bm:
        o += ["V lb1,lb2,lb3,kb;", "S VXD,X1,X2,X3,L11,L12,L13,L22,L23,L33;",
              "S tb11,tb12,tb13,tb22,tb23,tb33,T11,T12,T13,T22,T23,T33;",
              "I mu1=4,al0=4,al1=4;", bmtable()]
    else:
        o += ["V lf1,lf2,lf3;", "S VXD,DD;", "Dimension DD;", "I mu1,al0,al1;", "Dimension 4;"]
    for nm, proj, f, w in exprs:
        o.append("L K%s%s = 1/2*%s*VXD*%s;" % (nm, proj, f, w))
    if bm:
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
        for a_ in range(len(names)):
            for b_ in range(a_, len(names)):
                o.append("id L%d%d = %s.%s;" % (a_ + 1, b_ + 1, vec[names[a_]], vec[names[b_]]))
            o.append("id X%d = %s.Q;" % (a_ + 1, vec[names[a_]]))
    else:
        o += ["tracen,1;", "contract;", ".sort", "PolyRatFun rat;", "id DD = rat(4-2*ep,1);"]
        names = ["l1"] + list(ph)
        for a_ in range(len(names)):
            for b_ in range(a_, len(names)):
                o.append("id lf%d.lf%d = %s.%s;" % (a_ + 1, b_ + 1, vec[names[a_]], vec[names[b_]]))
            o.append("id lf%d.Q = %s.Q;" % (a_ + 1, vec[names[a_]]))
        o += ["id Q.Q = 1;"]
    exs = ("*ex(%s)" % ph["l2"]) if exins else ""
    o += ["id VXD = %s*%s%s;" % (den, "*".join(vxs), exs), ".sort", "PolyRatFun;",
          "#call Forcer(msbarexpand=%d,keepzeta2)" % depth, "B ep;", ".sort"]
    for nm, proj, _, _ in exprs:
        o.append('#write <%s_%s%s.res> "(%%E)", K%s%s' % (tag, nm, proj, nm, proj))
    o.append(".end")
    return "\n".join(o)


def run(L, seq, tag, depth, parts, scheme="BMHV", **kw):
    """returns {part: (F_T, B)}: F_T = (A - B)/3 (BMHV) or (A - B)/(d-1) (NDR), B = Q.Pi.Q (longitudinal)."""
    cache = os.path.join(RES, tag + ".json")
    if os.path.exists(cache):
        return {tuple(k) if k != "0" else (): (sp.sympify(v[0]), sp.sympify(v[1])) for k, v in json.load(open(cache)).items()}
    prog = program(L, seq, tag, depth, parts, scheme, **kw)
    open(os.path.join(WORK, tag + ".frm"), "w").write(prog)
    r = subprocess.run([FORM, "-p", FORCER, "-q", "-t", WORK, tag + ".frm"], cwd=WORK,
                       capture_output=True, text=True)
    res = {}
    for pt in parts:
        nm = "".join(pt) or "0"
        val = {}
        for proj in ("A", "B"):
            fn = os.path.join(WORK, "%s_%s%s.res" % (tag, nm, proj))
            if not os.path.exists(fn):
                raise RuntimeError(tag + r.stdout[-3000:] + r.stderr[-1000:])
            txt = open(fn).read().replace("\\\n", "").replace("\n", "").replace(" ", "").replace("^", "**")
            val[proj] = sp.sympify(txt, locals={"ep": ep})
            os.remove(fn)
        if scheme == "BMHV":
            ft = sp.expand((val["A"] - val["B"]) / 3)
        else:
            ft = sp.expand(sp.series(sp.expand(val["A"] - val["B"]) / (3 - 2 * ep), ep, 0, 4).removeO())
        res[pt] = (ft, sp.expand(val["B"]))
    json.dump({("".join(k) or "0"): [str(v[0]), str(v[1])] for k, v in res.items()}, open(cache, "w"))
    return res


def trunc(x, n=0):
    return sp.expand(sp.series(sp.expand(x), ep, 0, n + 1).removeO())

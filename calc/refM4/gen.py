"""
Referee recomputation (refM4) of the Kreimer-scheme Y^2 TrY^5 fermion-photon vertex.
Independent of calc/trackM4: own graph enumeration, own slot rule (from hep-ph/9401354 App. C),
own absolute normalization (no fitted constant), factorized route (two-loop blob by FORM+Forcer,
outer one-loop analytic with exact Gamma functions, see outer.py).

Conventions (all derived here):
  L = psibar i dslash P_R psi + e Y psibar Aslash P_R psi (vertex i e Y gamma^mu P_R),
  fermion prop i pslash/p^2, photon prop -i[g-(1-xi)kk/k^2]/k^2, closed loop -1.
  Minkowski -> Euclidean: each loop measure gives i; the integrand is homogeneous with mass
  dimension D_m, all scalar products flip sign, giving (-1)^(D_m/2) (= +1 for every quantity here).
  FORM algebra = Euclidean formal algebra (eps.eps = +det), gamma5 = (1/24) eps_{abcd} g^a g^b g^c g^d.
  x is convention independent: x ~ c^2 (eps.eps), see report.

Loop (blob): vertices in charge-flow order v_0..v_{n-1}; propagator j runs v_j -> v_{j+1}.
Dirac string (against charge flow): g(v_{n-1}) S(P_{n-2}) g(v_{n-2}) ... g(v_0) S(P_{n-1}).
Vertex factor g^mu P_R: P_R sits to the RIGHT of g(v) in the string.  Collecting all P_R with
anticommuting gamma5: gamma5 at the slot right of a vertex has sign +1, left of a vertex -1.
Momenta injected into the loop: G1: +Q, G2: -Q, E: 0, A1: +l, A2: -l  (l = internal photon).
Outer: open line emits k at V1 (photon to G1) and reabsorbs it at V2 (photon from G2):
  string gamma^{a2} (pslash - kslash) gamma^{a1} P_R.
"""
import itertools, os, sys

FW = os.path.join(os.path.dirname(os.path.abspath(__file__)), "fw")
HDR = """#-
#: WorkSpace 10M
#: MaxTermSize 300K
#: LargeSize 30M
#: SmallSize 5M
#: SmallExtension 10M
#: TermsInSmall 100K
#: SubLargeSize 5M
#: SubSmallSize 1M
#: SubSmallExtension 2M
#: SubTermsInSmall 10K
#: ScratchSize 10M
#: HideSize 10M
#: Threads 1
"""

IDX = {"G1": "ZA1", "G2": "ZA2", "E": "ZMU", "A1": "ZRHO", "A2": "ZSIG"}


def graphs(labels):
    """Distinct directed cyclic orders, rotation fixed by G1 first; A's identical (first A -> A1)."""
    rest = [l for l in labels if l != "G1"]
    seen, out = set(), []
    for perm in itertools.permutations(rest):
        if perm in seen:
            continue
        seen.add(perm)
        seq, na = ["G1"], 0
        for x in perm:
            if x == "A":
                na += 1
                seq.append("A%d" % na)
            else:
                seq.append(x)
        out.append(seq)
    return out


def qin(lbl):
    return {"G1": "Q", "G2": "-Q", "E": None, "A1": "pl", "A2": "-pl"}[lbl]


def build(seq):
    """Line vectors, vx list, denominators, string objects, slot bookkeeping."""
    n = len(seq)
    # assign vectors to propagators j (v_j -> v_{j+1}); merge across E (zero momentum)
    lid = [None]*n
    nxt = 1
    start = (seq.index("E") + 0) if "E" in seq else 0
    # walk starting just after E so that merging is simple
    order = [(start + t) % n for t in range(n)]
    for j in order:
        if seq[j] == "E" and lid[(j-1) % n] is not None:
            lid[j] = lid[(j-1) % n]
        elif seq[j] == "E":
            lid[j] = None  # fill later
        else:
            lid[j] = "p%d" % nxt
            nxt += 1
    for j in range(n):
        if lid[j] is None:
            lid[j] = lid[(j-1) % n]
    photon = "p%d" % nxt if "A1" in seq else None
    vxs = []
    for j, lbl in enumerate(seq):
        if lbl == "E":
            continue
        fin, fout = lid[(j-1) % n], lid[j]
        q = qin(lbl).replace("pl", photon) if photon else qin(lbl)
        vxs.append("vx(%s,%s,-%s)" % (fin, q, fout))
    dens = "*".join("1/%s.%s" % (lid[j], lid[j]) for j in range(n))
    # string objects
    objs = []
    for i in range(n):
        v = n-1-i
        objs.append(("V", seq[v]))
        objs.append(("S", lid[(v-1) % n]))
    return lid, photon, vxs, dens, objs


def slot_of(objs, lbl, side):
    """slot index t = position before object t.  left of vertex: t = its index; right: t+1."""
    for t, (k, x) in enumerate(objs):
        if k == "V" and x == lbl:
            return t if side == "L" else (t+1) % len(objs)
    raise KeyError(lbl)


def sign_of(objs, t):
    return -1 if objs[t][0] == "V" else +1   # before a vertex = left of vertex -> P_L -> -1


def prescriptions(seq, objs):
    """Return dict name -> {slot: weight} (weights include the P_R sign of each slot)."""
    n = len(seq)
    ext = [l for l in ("G1", "G2", "E") if l in seq]
    pres = {}

    def add(name, slots):
        d = pres.setdefault(name, {})
        for t, w in slots:
            d[t] = d.get(t, 0) + w*sign_of(objs, t)

    for e in ext:
        j = seq.index(e)
        prev, nxt_ = seq[(j-1) % n], seq[(j+1) % n]
        # vertex slot (ignores forests)
        add("vert_"+e, [(slot_of(objs, e, "L"), 0.5), (slot_of(objs, e, "R"), 0.5)])
        # Kreimer maximal forest of e: one-loop vertex correction if A e A' consecutive
        if prev.startswith("A") and nxt_.startswith("A"):
            # charge-flow block prev, e, nxt ; in the string nxt is leftmost, prev is rightmost
            L, R = slot_of(objs, nxt_, "L"), slot_of(objs, prev, "R")
        else:
            L, R = slot_of(objs, e, "L"), slot_of(objs, e, "R")
        add("kre_"+e, [(L, 0.5), (R, 0.5)])
        add("kplus_"+e, [(L, 1.0)])
        add("kI_"+e, [(R, 1.0)])
        add("kIfar_"+e, [(L, 0.5), ((R+1) % len(objs), 0.5)])
    if "A1" in seq:
        # referee variants: Kreimer-type slots for the INTERNAL (also axial) vertices A1, A2
        for a in ("A1", "A2"):
            j = seq.index(a)
            prev, nxt_ = seq[(j-1) % n], seq[(j+1) % n]
            other = "A2" if a == "A1" else "A1"
            if seq[(j+2) % n] == other and nxt_ in ("G1", "G2", "E"):      # a e other (charge flow)
                L, R = slot_of(objs, other, "L"), slot_of(objs, a, "R")
            elif seq[(j-2) % n] == other and prev in ("G1", "G2", "E"):    # other e a
                L, R = slot_of(objs, a, "L"), slot_of(objs, other, "R")
            elif nxt_ == other:                                               # self-energy a other
                L, R = slot_of(objs, other, "L"), slot_of(objs, a, "R")
            elif prev == other:
                L, R = slot_of(objs, a, "L"), slot_of(objs, other, "R")
            else:
                L, R = slot_of(objs, a, "L"), slot_of(objs, a, "R")
            add("kreint_"+a, [(L, 0.5), (R, 0.5)])
        add("int", [(slot_of(objs, "A1", "L"), 0.25), (slot_of(objs, "A1", "R"), 0.25),
                    (slot_of(objs, "A2", "L"), 0.25), (slot_of(objs, "A2", "R"), 0.25)])
    return pres


def gstr(o):
    k, x = o
    if k == "V":
        return IDX[x]
    return x


def write_form(tag, seq, depth):
    lid, photon, vxs, dens, objs = build(seq)
    n2 = len(objs)
    exprs = []
    topo = "*".join(vxs)
    phot = ""
    if photon:
        phot = "*1/%s.%s*PH" % (photon, photon)
    for t in range(n2):
        rot = objs[t:] + objs[:t]
        s = "g_(1,ZE1,ZE2,ZE3,ZE4," + ",".join(gstr(o) for o in rot) + ")"
        exprs.append("L T%d = 1/24*e_(ZE1,ZE2,ZE3,ZE4)*e_(ZA1,ZA2,ZMU,Q)*%s*%s%s*%s;" % (t, s, dens, phot, topo))
    s = "g_(1," + ",".join(gstr(o) for o in objs) + ")"
    exprs.append("L EV = %s*%s%s*%s;" % (s, dens, phot, topo))   # even part (Furry check), unprojected trace with mu free -> contract with Q? keep: project on Q(mu)
    exprs[-1] = exprs[-1].replace("L EV = ", "L EV = Q(ZA1)*Q(ZA2)*Q(ZMU)*")
    body = HDR + "#include- forcer.h\nS dd,xi;\nDimension dd;\nI ZA1,ZA2,ZMU,ZRHO,ZSIG,ZE1,ZE2,ZE3,ZE4;\n"
    body += "\n".join(exprs) + "\n"
    if photon:
        body += "id PH = d_(ZRHO,ZSIG) - (1-xi)*%s(ZRHO)*%s(ZSIG)/%s.%s;\n" % (photon, photon, photon, photon)
    body += "tracen,1;\nContract;\n.sort\nDimension 4;\n"
    body += "#call Forcer(msbarexpand=%d,keepzeta2)\nB ep,xi;\nFormat nospaces;\nFormat 255;\nP +s;\n.end\n" % depth
    # PH must be declared
    body = body.replace("S dd,xi;", "S dd,xi,PH;")
    fn = os.path.join(FW, tag + ".frm")
    with open(fn, "w") as f:
        f.write(body)
    return fn, objs


if __name__ == "__main__":
    os.makedirs(FW, exist_ok=True)
    which = sys.argv[1]
    if which == "tri":
        gs = graphs(["G1", "G2", "E"])
        depth = 3
    else:
        gs = graphs(["G1", "G2", "E", "A", "A"])
        depth = 4
    for i, seq in enumerate(gs):
        fn, objs = write_form("%s_%02d" % (which, i), seq, depth)
        print(i, seq, os.path.basename(fn))

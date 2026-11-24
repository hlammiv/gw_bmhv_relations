"""SC3 item (3): G12 single-code pieces.  No import of calc/trackJ13 or calc/refJ13.

(a) Quenched (no n_f) part of Larin's lhs <A J5(0) A> in QED through three loops: the a^2 coefficient -6.
    One fermion loop with the operator J (zero momentum), the two external photons A1 (+Q), A2 (-Q) and 0, 1, 2
    internal photons: 2, 12, 90 graphs.  Euclidean rules: S = -i k/ /k^2, vertex -i gamma, photon
    (d_ab - eta k_a k_b/k^2)/k^2, loop -1; a^n for n internal photons; Forcer MS-bar measure.
    DIFFERENT from both existing codes in the treatment of the epsilon tensors: Larin's vertex
    eps^{mu abc} g_a g_b g_c and the projector eps_{mu mu1 mu2 nu} Q^nu are contracted by hand,
        eps^{mu abc} eps_{mu mu1 mu2 nu} = (D-3) det[delta],
    so the operator vertex becomes (D-3) x the antisymmetrized product g_[mu1 g_mu2 Q/], and FORM never sees a
    Levi-Civita symbol: plain D-dimensional traces (tracen).  The common factor (D-3) is dropped; it cancels in the
    normalized quantity because the quenched sums L2, L3a have no poles.
    Calibration (two-code/Larin): L2(ep^0)/L1(ep^0) = 4.  Test: L3a(ep^0)/L1(ep^0) = -6, eta-independent, no poles.
(b) Furry zero of the 24 two-loop-chain graphs (J loop with one external photon, joined by two photons to a second
    loop carrying the other external photon): the 24 graphs are 12 pairs differing by the orientation of the
    three-photon loop; for each pair the SUM OF THE INTEGRANDS (same line momenta, both loops traced in D
    dimensions, photon numerators at general eta, Larin vertex with FORM's e_) is checked to vanish identically
    before any integration.  (trackJ13 integrated the 24 graphs and found 0 for the sum.)
usage: python3 -I g12.py run L1|L2|L3a [lo hi] ;  python3 -I g12.py furry ;  python3 -I g12.py sum
"""
import itertools, json, os, subprocess, sys
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
FORM = os.path.expanduser("~/opt/form/bin/form")
FORCER = os.path.expanduser("~/opt/src/forcer")
FW = os.path.join(HERE, "fw"); RES = os.path.join(HERE, "res")
os.makedirs(FW, exist_ok=True); os.makedirs(RES, exist_ok=True)
HDR = open(os.path.join(HERE, "..", "trackM4", "form_hdr.txt")).read().strip().replace("WorkSpace 10M", "WorkSpace 40M")
ep, eta = sp.symbols("ep eta")


def graphs(nph):
    labs = ["A1", "A2"] + ["P%d%s" % (j, s) for j in range(nph) for s in "ab"]
    out = []
    for perm in itertools.permutations(labs):
        pos = {v: i for i, v in enumerate(perm)}
        if any(pos["P%da" % j] > pos["P%db" % j] for j in range(nph)):
            continue
        if any(pos["P%da" % j] > pos["P%da" % (j + 1)] for j in range(nph - 1)):
            continue
        out.append(["J"] + list(perm))
    return out


def inflow(v):
    if v == "J": return {}
    if v == "A1": return {"Q": 1}
    if v == "A2": return {"Q": -1}
    return {"r%s" % v[1]: (1 if v[2] == "a" else -1)}


def add(a, b):
    z = dict(a)
    for k, v in b.items():
        z[k] = z.get(k, 0) + v
    return {k: v for k, v in z.items() if v}


def program(seq, depth):
    n = len(seq); nph = (n - 3) // 2
    prev = lambda i: i - 1 if i > 1 else n
    # line i sits to the right of V_i; m_{i-1} = m_i + inflow(V_i); V_1 = J so lines n and 1 coincide
    names = {i: "p%d" % i for i in range(1, n)}
    names[n] = names[1]
    ph = {j: "p%d" % (n + j) for j in range(nph)}
    vx = []
    for i in range(2, n + 1):
        v = seq[i - 1]
        (k, c), = inflow(v).items()
        e = ("" if c > 0 else "-") + ("Q" if k == "Q" else ph[int(k[1])])
        vx.append("vx(%s,-%s,%s)" % (names[i], names[prev(i)], e))
    perms = [((0, 1, 2), 1), ((1, 2, 0), 1), ((2, 0, 1), 1), ((1, 0, 2), -1), ((0, 2, 1), -1), ((2, 1, 0), -1)]
    objs = ["mu1", "mu2", "Q"]
    VJ = "(" + "".join("%+d*g_(1,%s,%s,%s)" % (sg, objs[p[0]], objs[p[1]], objs[p[2]]) for p, sg in perms) + ")"
    f = ["(-1)"]
    for i in range(1, n + 1):
        v = seq[i - 1]
        if v == "J": f.append(VJ)
        elif v == "A1": f.append("(-i_)*g_(1,mu1)")
        elif v == "A2": f.append("(-i_)*g_(1,mu2)")
        else: f.append("(-i_)*g_(1,%s%s)" % ("al" if v[2] == "a" else "be", v[1]))
        f.append("(-i_)*g_(1,%s)" % names[i])
    for j in range(nph):
        f.append("(d_(al%d,be%d)-eta*%s(al%d)*%s(be%d)/%s.%s)" % (j, j, ph[j], j, ph[j], j, ph[j], ph[j]))
    pw = {}
    for i in range(1, n + 1):
        pw[names[i]] = pw.get(names[i], 0) + 1
    for j in range(nph):
        pw[ph[j]] = 1
    den = "*".join("1/%s.%s^%d" % (s, s, k) for s, k in pw.items())
    idx = ["mu1", "mu2"] + ["al%d,be%d" % (j, j) for j in range(nph)]
    o = [HDR, "#include- forcer.h", "S D,eta,VXD;", "Dimension D;", "I %s;" % ",".join(idx),
         "L F = %s*VXD;" % "*".join(f), "tracen,1;", "contract;", "id D = 4-2*ep;", ".sort",
         "id VXD = %s*%s;" % (den, "*".join(vx)), ".sort",
         "#call Forcer(msbarexpand=%d,keepzeta2)" % depth, "B ep,eta;", ".sort", "Format nospaces;", "Format 250;"]
    return o


def run(seq, tag, depth):
    cache = os.path.join(RES, tag + ".json")
    if os.path.exists(cache):
        return sp.sympify(json.load(open(cache))["v"], locals={"I": sp.I})
    o = program(seq, depth)
    o += ['#write <%s.res> "(%%E)", F' % tag, ".end"]
    open(os.path.join(FW, tag + ".frm"), "w").write("\n".join(o))
    r = subprocess.run([FORM, "-p", FORCER, "-q", "-t", FW, tag + ".frm"], cwd=FW, capture_output=True, text=True,
                       stdin=subprocess.DEVNULL)
    fn = os.path.join(FW, tag + ".res")
    if not os.path.exists(fn):
        raise RuntimeError(tag + "\n" + r.stdout[-3000:] + r.stderr[-1500:])
    txt = open(fn).read().replace("\\\n", "").replace("\n", "").replace(" ", "").replace("^", "**").replace("Q.Q", "1").replace("i_", "I")
    v = sp.expand(sp.sympify(txt, locals={"I": sp.I}))
    os.remove(fn)
    json.dump({"seq": seq, "v": str(v)}, open(cache, "w"))
    return v


CLS = {"L1": (0, 5), "L2": (1, 5), "L3a": (2, 4)}


def total(cls, lo=0, hi=None):
    nph, depth = CLS[cls]
    gs = graphs(nph)
    hi = len(gs) if hi is None else hi
    return sum(run(gs[i], "g12_%s_%02d" % (cls, i), depth) for i in range(lo, hi)), len(gs)


def furry():
    """12 pairs: (assignment of A1/A2 to the loops) x (3! orderings on the J loop); pair = two orientations of
    the three-photon loop written with the SAME line momenta (t' = -t - r0 - r1)."""
    o = [HDR, "Off statistics;", "S D,eta,iR0,iR1;", "Dimension D;", "I mu,mu1,mu2,j1,j2,j3,nu,al0,be0,al1,be1;",
         "V Q,t,l,r0;"]
    names = []
    for A, B in (("A1", "A2"), ("A2", "A1")):
        qA = {"A1": "Q", "A2": "-Q"}[A]
        iA = {"A1": "mu1", "A2": "mu2"}[A]; iB = {"A1": "mu1", "A2": "mu2"}[B]
        for pi, perm in enumerate(itertools.permutations([A, "x0", "x1"])):
            # J loop: Tr[J S(m1) V S(m2) V S(m3) V S(m4)], m4 = l = m1 (J at zero momentum), photons r0, r1 leave it
            seq = ["J"] + list(perm)
            sA = 1 if qA == "Q" else -1
            R1 = {"Q": sA, "r0": -1}                      # r1 = (momentum of A) - r0 by conservation on the J loop
            infl = {A: {"Q": sA}, "x0": {"r0": -1}, "x1": {k: -c for k, c in R1.items()}, "J": {}}
            m = {4: {"l": 1}}
            for i in (4, 3, 2):
                m[i - 1] = add(m[i], infl[seq[i - 1]])
            assert m[1] == {"l": 1}
            sl = lambda mm: "(" + "+".join("(%d)*g_(1,%s)" % (c, k) for k, c in mm.items()) + ")"
            f = ["(-1)", "e_(mu,j1,j2,j3)*g_(1,j1,j2,j3)", "(-i_)*" + sl(m[1])]
            for i in (2, 3, 4):
                v = seq[i - 1]
                ix = iA if v == A else ("al0" if v == "x0" else "al1")
                f += ["(-i_)*g_(1,%s)" % ix, "(-i_)*" + sl(m[i])]
            jl = "*".join(f)
            # three-photon loop, vertices B (momentum -qA... conservation fixes it), y0 (+r0), y1 (+r1)
            sl2 = lambda mm: "(" + "+".join("(%d)*g_(2,%s)" % (c, k) for k, c in mm.items()) + ")"
            m1 = add({"t": 1, "r0": 1}, R1); m2 = add({"t": 1}, R1); m3 = {"t": 1}
            neg = lambda mm: {k: -c for k, c in mm.items()}
            o1 = "(-1)*(-i_)*g_(2,%s)*(-i_)*%s*(-i_)*g_(2,be0)*(-i_)*%s*(-i_)*g_(2,be1)*(-i_)*%s" % (iB, sl2(m1), sl2(m2), sl2(m3))
            o2 = "(-1)*(-i_)*g_(2,%s)*(-i_)*%s*(-i_)*g_(2,be1)*(-i_)*%s*(-i_)*g_(2,be0)*(-i_)*%s" % (iB, sl2(neg(m3)), sl2(neg(m2)), sl2(neg(m1)))
            phn = ("(d_(al0,be0)-eta*r0(al0)*r0(be0)*iR0)*(d_(al1,be1)-eta*((%d)*Q(al1)-r0(al1))*((%d)*Q(be1)-r0(be1))*iR1)" % (sA, sA))
            pr = "e_(mu,mu1,mu2,nu)*Q(nu)"
            nm = "%s%d" % (A, pi)
            names.append(nm)
            o.append("L G1%s = %s*%s*%s*%s;" % (nm, jl, o1, phn, pr))
            o.append("L G2%s = %s*%s*%s*%s;" % (nm, jl, o2, phn, pr))
    o += ["tracen,2;", "tracen,1;", "contract;", ".sort", "Format nospaces;"]
    for nm in names:
        o.append("L S%s = G1%s + G2%s;" % (nm, nm, nm))
    o.append(".sort")
    for nm in names:
        o += ["#$na = termsin_(G1%s);" % nm, "#$nb = termsin_(G2%s);" % nm, "#$nc = termsin_(S%s);" % nm,
              '#write <furry.res> "%s `$na\' `$nb\' `$nc\'"' % nm]
    o.append(".end")
    fn = os.path.join(FW, "furry.res")
    if os.path.exists(fn): os.remove(fn)
    open(os.path.join(FW, "furry.frm"), "w").write("\n".join(o))
    r = subprocess.run([FORM, "-q", "-t", FW, "furry.frm"], cwd=FW, capture_output=True, text=True, stdin=subprocess.DEVNULL)
    if not os.path.exists(fn):
        raise RuntimeError(r.stdout[-3000:] + r.stderr[-1500:])
    print("Furry check, integrand level (D-dim traces, general eta, Larin vertex), 12 pairs = 24 graphs:")
    print("  pair      terms(graph 1)  terms(graph 2)  terms(sum)")
    ok = True
    for ln in open(fn):
        nm, a_, b_, c_ = ln.split()
        print("  %-8s %10s %14s %12s" % (nm, a_, b_, c_))
        ok &= (c_ == "0" and a_ != "0")
    print("  all 12 pair sums vanish identically:", ok)


if __name__ == "__main__":
    what = sys.argv[1]
    if what == "run":
        cls = sys.argv[2]
        lo = int(sys.argv[3]) if len(sys.argv) > 3 else 0
        hi = int(sys.argv[4]) if len(sys.argv) > 4 else None
        t, n = total(cls, lo, hi)
        print(cls, n, "graphs; range", lo, hi, "done", flush=True)
    elif what == "furry":
        furry()
    else:
        T = {}
        for cls in ("L1", "L2", "L3a"):
            t, n = total(cls)
            T[cls] = sp.expand(t)
            print("%s: %d graphs" % (cls, n))
        c = T["L1"].coeff(ep, 0)
        print("L1(ep^0) =", c, " (trackJ13's L1(ep^0) = -288 I with the factor D-3 kept; it is 1 at ep = 0; ratio:", sp.simplify(-288 * sp.I / c), ")")
        for cls in ("L2", "L3a"):
            X = T[cls]
            print("%s: poles [1/ep^3,1/ep^2,1/ep] =" % cls, [sp.simplify(X.coeff(ep, k)) for k in (-3, -2, -1)],
                  "; eta-free at ep^0:", not sp.expand(X.coeff(ep, 0)).has(eta), "; eta-free (all computed orders):", not X.has(eta))
            print("    %s(ep^0)/L1(ep^0) =" % cls, sp.nsimplify(sp.simplify(X.coeff(ep, 0) / c)))
        print("targets: L2/L1 = 4 (Larin 4 C_F; two codes),  L3a/L1 = -6 (Larin's C_F^2 term; was single-code)")
        print("Z_5^s quenched: (1 + 4a - 6a^2)^-1 = 1 - 4a + 22 a^2  (the two-code Z_5^ns on quark states), i.e. no quenched O(a^2) term on the rhs")

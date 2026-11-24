"""SC5 item (1): second code for the J13c singlet C_F C_A pieces (Larin hep-ph/9302240, gluon states).

Written from scratch; imports nothing from calc/trackJ13c, calc/refJ13c, calc/trackJ13, calc/trackSC3.

  lhs:  <A(Q) J5^mu(0) A(-Q)>, one quark loop carrying Larin's J5 (eps^{mu a b c} g_a g_b g_c) at zero momentum.
  rhs:  <A(Q) K^mu(0) A(-Q)>, K^mu = eps^{mu n r s}(A^a_n d_r A^a_s + g/3 f^{abc} A^a_n A^b_r A^c_s).
  Projector eps_{mu m1 m2 l} Q^l (m1, m2 = indices of the external gluons A(Q), A(-Q)), D-dimensional.
  DIFFERENT FROM THE WORKER in the following implementation choices:
   * graphs: perfect matchings of labelled gluon legs (quark-loop slots fixed by position, 3g/4g/K legs, ghost loop
     with fixed orientation), filtered with explicit bridge / articulation-point tests (networkx-free), grouped by
     a canonical form under the leg-relabelling group; weight = orbit size / |group| (Wick), not 1/|Aut|.
   * colour: explicit SU(N) matrices (generalized Gell-Mann), N = 2..5, einsum contraction, fitted to the
     homogeneous basis in (C_F, C_A) with one value of N held out as a check.
   * Feynman rules (Euclidean, e^{-S}): D = d - i g A (opposite sign of g to the worker), derived here:
        quark propagator -i p/ /p^2, quark vertex +i g gamma_a T^a,
        gluon (delta - xi k k/k^2)/k^2 (Larin's xi: 0 Feynman, 1 Landau), ghost 1/k^2,
        3g  +i g f^{abc}[d_ab (k1-k2)_c + d_bc (k2-k3)_a + d_ca (k3-k1)_b]   (k incoming),
        ghost -i g f^{abc} p_mu (a = antighost leg, p incoming through the antighost leg, c = ghost leg),
        4g  -(g^2/4) sum_{S4} f^{s1 s2 e} f^{s3 s4 e} d_{s1 s3} d_{s2 s4},
        K2  +i d^{ab} eps_{mu a r b}(k2-k1)_r,  K3  +2 g f^{abc} eps_{mu a b c}  (F = dA - dA + g f A A, dK = eps F F/4).
   * epsilon tensors never reach FORM: eps(operator) x eps(projector) is contracted by hand,
        eps_{mu a b c} eps_{mu m1 m2 l} Q_l -> (D-3) sum_perm sgn <a,o1><b,o2><c,o3>,  o = (m1, m2, Q),
     the common (D-3) dropped (it cancels in the minimal-subtraction finite parts, every term carries it).
usage:  python3 -I singlet.py count | colour | run CLASS [lo hi] | sum
"""
import itertools, json, os, subprocess, sys
from fractions import Fraction
import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
FORM = os.path.expanduser("~/opt/form/bin/form")
FORCER = os.path.expanduser("~/opt/src/forcer")
FW = os.path.join(HERE, "fw"); RES = os.path.join(HERE, "res")
os.makedirs(FW, exist_ok=True); os.makedirs(RES, exist_ok=True)
HDR = open(os.path.join(HERE, "..", "trackM4", "form_hdr.txt")).read().strip().replace("WorkSpace 10M", "WorkSpace 100M")
ep, eta, CF, CA = sp.symbols("ep eta cF cA")
Z = {k: sp.Symbol(k) for k in ("z2", "z3", "z4", "z5")}

# ---------------------------------------------------------------- classes
# name: (kind, nq, n3, ngh, n4, nK, loops, depth)   kind: lhs (J5 quark loop), rhs (K operator), se (gluon self-energy)
CLASSES = {
    "SE3": ("se", 0, 2, 0, 0, 0, 1, 3), "SEH": ("se", 0, 0, 2, 0, 0, 1, 3),
    "L1": ("lhs", 2, 0, 0, 0, 0, 1, 4),
    "L2a": ("lhs", 4, 0, 0, 0, 0, 2, 4), "L2b": ("lhs", 3, 1, 0, 0, 0, 2, 4), "L2c": ("lhs", 2, 2, 0, 0, 0, 2, 4),
    "L2d": ("lhs", 2, 0, 2, 0, 0, 2, 4), "L2e": ("lhs", 2, 0, 0, 1, 0, 2, 4),
    "L3a": ("lhs", 6, 0, 0, 0, 0, 3, 3), "L3b": ("lhs", 5, 1, 0, 0, 0, 3, 3), "L3c": ("lhs", 4, 2, 0, 0, 0, 3, 3),
    "L3d": ("lhs", 4, 0, 2, 0, 0, 3, 3), "L3e": ("lhs", 4, 0, 0, 1, 0, 3, 3),
    "R0": ("rhs", 0, 0, 0, 0, 2, 0, 0), "R1a": ("rhs", 0, 2, 0, 0, 2, 1, 4), "R1b": ("rhs", 0, 1, 0, 0, 3, 1, 4),
    "R1c": ("rhs", 0, 0, 0, 1, 2, 1, 4),
}


def legs_of(nq, n3, ngh, n4, nK):
    L = [("Q", i, 0) for i in range(1, nq + 1)]
    L += [("G", j, s) for j in range(n3) for s in range(3)]
    L += [("H", j, 0) for j in range(ngh)]
    L += [("F", 0, s) for s in range(4 * n4)]
    L += [("K", 0, s) for s in range(nK)]
    return L + [("E", 1, 0), ("E", 2, 0)]


def matchings(legs):
    if not legs:
        yield []
        return
    a = legs[0]
    for i in range(1, len(legs)):
        rest = legs[1:i] + legs[i + 1:]
        for m in matchings(rest):
            yield [(a, legs[i])] + m


def group(nq, n3, ngh, n4, nK):
    """leg-relabelling maps (dicts); |group| = n3! 6^n3 * ngh (rotations) * 24^n4 * nK!"""
    els = []
    for gp in itertools.permutations(range(n3)):
        for sl in itertools.product(list(itertools.permutations(range(3))), repeat=n3):
            for r in range(max(ngh, 1)):
                for fp in (itertools.permutations(range(4)) if n4 else [()]):
                    for kp in itertools.permutations(range(nK)):
                        m = {}
                        for j in range(n3):
                            for s in range(3):
                                m[("G", j, s)] = ("G", gp[j], sl[j][s])
                        for j in range(ngh):
                            m[("H", j, 0)] = ("H", (j + r) % ngh, 0)
                        for s in range(len(fp)):
                            m[("F", 0, s)] = ("F", 0, fp[s])
                        for s in range(nK):
                            m[("K", 0, s)] = ("K", 0, kp[s])
                        els.append(m)
    return els


def canon(match, G):
    best = None
    for g in G:
        key = tuple(sorted(tuple(sorted((g.get(a, a), g.get(b, b)))) for a, b in match))
        if best is None or key < best:
            best = key
    return best


def vtx(leg):
    return (leg[0], leg[1])


def build(match, nq, ngh, nK):
    """edges: list of (type, tail_vertex, head_vertex, tail_leg, head_leg). External legs recorded separately."""
    edges, ext = [], {}
    for a, b in match:
        if a[0] == "E" and b[0] == "E":
            return None
        if a[0] == "E":
            ext[a[1]] = b; continue
        if b[0] == "E":
            ext[b[1]] = a; continue
        if vtx(a) == vtx(b):
            return None                                   # self-loop at one vertex: massless tadpole
        edges.append(("g", vtx(a), vtx(b), a, b))
    if nq:
        seq = [("J", 0)] + [("Q", i) for i in range(1, nq + 1)] + [("J", 0)]
        for i in range(len(seq) - 1):
            edges.append(("q", seq[i], seq[i + 1], None, None))
    for j in range(ngh):
        edges.append(("h", ("H", j), ("H", (j + 1) % ngh), None, None))
    return edges, ext


def connected(vs, es):
    vs = set(vs)
    if not vs:
        return True
    adj = {v: set() for v in vs}
    for (u, w) in es:
        if u in vs and w in vs:
            adj[u].add(w); adj[w].add(u)
    start = next(iter(vs)); seen = {start}; st = [start]
    while st:
        x = st.pop()
        for y in adj[x]:
            if y not in seen:
                seen.add(y); st.append(y)
    return seen == vs


def components(vs, es):
    vs = set(vs); comps = []
    while vs:
        start = next(iter(vs)); seen = {start}; st = [start]
        while st:
            x = st.pop()
            for (u, w) in es:
                for (p, q) in ((u, w), (w, u)):
                    if p == x and q in vs and q not in seen:
                        seen.add(q); st.append(q)
        comps.append(seen); vs -= seen
    return comps


def valid(edges, ext):
    V = set()
    for e in edges:
        V.add(e[1]); V.add(e[2])
    for k in (1, 2):
        V.add(vtx(ext[k]))
    es = [(e[1], e[2]) for e in edges]
    if not connected(V, es):
        return "disconnected"
    for i in range(len(es)):                          # 1PI: no bridge
        if not connected(V, es[:i] + es[i + 1:]):
            return "1PR"
    v1, v2 = vtx(ext[1]), vtx(ext[2])
    if v1 == v2:
        return "scaleless"
    for v in V:                                       # momentum-free piece hanging on one vertex
        if v[0] == "J":
            continue
        rest = V - {v}
        for c in components(rest, [x for x in es if v not in x]):
            if v1 not in c and v2 not in c:
                return "scaleless"
    return "ok"


def generate(cls):
    kind, nq, n3, ngh, n4, nK, loops, depth = CLASSES[cls]
    legs = legs_of(nq, n3, ngh, n4, nK)
    G = group(nq, n3, ngh, n4, nK)
    orbits, stats, nmatch = {}, {}, 0
    for m in matchings(legs):
        nmatch += 1
        b = build(m, nq, ngh, nK)
        if b is None:
            stats["E1E2/tadpole"] = stats.get("E1E2/tadpole", 0) + 1; continue
        v = valid(*b) if loops > 0 else ("ok" if b[0] == [] else "loop")
        stats[v] = stats.get(v, 0) + 1
        if v != "ok":
            continue
        key = canon(m, G)
        orbits[key] = orbits.get(key, 0) + 1
    out = [(list(k), Fraction(c, len(G))) for k, c in sorted(orbits.items())]
    return out, stats, nmatch, len(G)


# ---------------------------------------------------------------- colour (explicit SU(N))
def sun(N):
    T = []
    for i in range(N):
        for j in range(i + 1, N):
            m = np.zeros((N, N), complex); m[i, j] = m[j, i] = 0.5; T.append(m)
            m = np.zeros((N, N), complex); m[i, j] = -0.5j; m[j, i] = 0.5j; T.append(m)
    for k in range(1, N):
        m = np.zeros((N, N), complex)
        for i in range(k):
            m[i, i] = 1
        m[k, k] = -k
        T.append(m / np.sqrt(2 * k * (k + 1)))
    T = np.array(T)
    f = -2j * (np.einsum("aij,bjk,cki->abc", T, T, T) - np.einsum("bij,ajk,cki->abc", T, T, T))
    return T, f.real


_SUN = {N: sun(N) for N in (2, 3, 4, 5)}
LET = "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ"


def seq_contract(ops, subs):
    """contract operands pairwise in the given order (quark chain first), summing labels no longer needed"""
    cur, cs = ops[0], subs[0]
    for k in range(1, len(ops)):
        nxt, ns = ops[k], subs[k]
        later = set("".join(subs[k + 1:]))
        keep = "".join(dict.fromkeys(c for c in cs + ns if c in later or (cs + ns).count(c) == 1 and False))
        # labels to keep: those appearing later; labels internal to (cur, nxt) only are summed
        keep = "".join(dict.fromkeys(c for c in cs + ns if c in later))
        cur = np.einsum(cs + "," + ns + "->" + keep, cur, nxt)
        cs = keep
    # remaining repeated labels inside cur (e.g. a trace) are already summed by einsum
    return complex(np.sum(cur)) if cs == "" else complex(np.einsum(cs + "->", cur))


def colour_value(match, cls, N, ch4=0):
    """contracted colour of the graph (external adjoint indices set equal and summed), ch4 = 4g channel."""
    kind, nq, n3, ngh, n4, nK, loops, depth = CLASSES[cls]
    T, f = _SUN[N]
    lab = {}; nl = [0]
    def new():
        nl[0] += 1; return LET[nl[0] - 1]
    x = new()
    for a, b in match:
        if a[0] == "E":
            lab[b] = x
        elif b[0] == "E":
            lab[a] = x
        else:
            l = new(); lab[a] = l; lab[b] = l
    ops, subs = [], []
    if nq:                                            # Tr[T(Qn) ... T(Q1)]
        fl = [new() for _ in range(nq)]
        for k, i in enumerate(range(nq, 0, -1)):
            ops.append(T); subs.append(lab[("Q", i, 0)] + fl[k] + fl[(k + 1) % nq])
    for j in range(n3):
        ops.append(f); subs.append("".join(lab[("G", j, s)] for s in range(3)))
    if ngh:
        gl = [new() for _ in range(ngh)]               # gl[j] = ghost edge H_j -> H_{j+1}
        for j in range(ngh):
            ops.append(f); subs.append(gl[(j - 1) % ngh] + lab[("H", j, 0)] + gl[j])
    if n4:
        e = new()
        pr = [((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))][ch4]
        ops += [f, f]
        subs += [lab[("F", 0, pr[0][0])] + lab[("F", 0, pr[0][1])] + e, lab[("F", 0, pr[1][0])] + lab[("F", 0, pr[1][1])] + e]
    if nK == 2:
        ops.append(np.eye(len(T))); subs.append(lab[("K", 0, 0)] + lab[("K", 0, 1)])
    elif nK == 3:
        ops.append(f); subs.append("".join(lab[("K", 0, s)] for s in range(3)))
    val = seq_contract(ops, subs)
    NA = N * N - 1
    return val / (NA * 0.5 if kind == "lhs" else NA)


def colour_fit(match, cls, ch4=0):
    kind, nq, n3, ngh, n4, nK, loops, depth = CLASSES[cls]
    o = loops - 1 if kind == "lhs" else loops
    mons = [CF ** i * CA ** (o - i) for i in range(o, -1, -1)]
    def m_at(N):
        return [float(mm.subs({CF: sp.Rational(N * N - 1, 2 * N), CA: N})) for mm in mons]
    Ns = (2, 3, 4, 5)
    A = np.array([m_at(N) for N in Ns]); b = np.array([colour_value(match, cls, N, ch4) for N in Ns])
    sol = np.linalg.lstsq(A.astype(complex), b, rcond=None)[0]       # over-determined: >= 1 value of N held out
    res = np.max(np.abs(A @ sol - b))
    assert res < 1e-9, ("colour fit failed", cls, match, res)
    def rat(z):
        return sp.Rational(Fraction(z).limit_denominator(1000).numerator, Fraction(z).limit_denominator(1000).denominator)
    return {mm: rat(s.real) + sp.I * rat(s.imag) for mm, s in zip(mons, sol)}


# ---------------------------------------------------------------- Lorentz part -> FORM
def vec(lin):
    """linear combination [(c, name)] -> list"""
    return lin


def vcomp(lin, idx):
    return "(" + "".join("%+d*%s(%s)" % (c, n, idx) for c, n in lin) + ")"


def vdot(lin, n2):
    return "(" + "".join("%+d*%s.%s" % (c, n, n2) for c, n in lin) + ")"


PERMS = [((0, 1, 2), 1), ((1, 2, 0), 1), ((2, 0, 1), 1), ((1, 0, 2), -1), ((0, 2, 1), -1), ((2, 1, 0), -1)]
OBJ = ["mu1", "mu2", "Q"]


def pairing(x, o):
    if x[0] == "i":
        return ("Q(%s)" % x[1]) if o == "Q" else ("d_(%s,%s)" % (x[1], o))
    return vdot(x[1], "Q") if o == "Q" else vcomp(x[1], o)


def E3(a, b, c):
    """eps_{mu a b c} eps_{mu mu1 mu2 l} Q_l / (D-3)"""
    return "(" + "".join("%s%s*%s*%s" % ("+" if sg > 0 else "-", pairing(a, OBJ[p[0]]), pairing(b, OBJ[p[1]]), pairing(c, OBJ[p[2]]))
                         for p, sg in PERMS) + ")"


VJ = "(" + "".join("%sg_(1,%s,%s,%s)" % ("+" if sg > 0 else "-", OBJ[p[0]], OBJ[p[1]], OBJ[p[2]]) for p, sg in PERMS) + ")"


def lorentz(match, cls, ch4=0):
    """FORM expression (numerator * VXD) and the vx/denominator replacement, for one graph."""
    kind, nq, n3, ngh, n4, nK, loops, depth = CLASSES[cls]
    edges, ext = build(match, nq, ngh, nK)
    # index names of legs
    idx = {}
    for k, l in ext.items():
        idx[l] = "mu%d" % k
    cnt = [0]
    def newi():
        cnt[0] += 1; return "ixq%d" % cnt[0]
    for e in edges:
        for l in (e[3], e[4]):
            if l is not None and l not in idx:
                idx[l] = newi()
    # momentum lines; merge J (and K2 with both legs internal) into one line of power 2
    lines = []          # [name, power]
    emom = {}           # edge position -> line name (momentum along tail->head)
    nm = [0]
    def newp():
        nm[0] += 1; return "p%d" % nm[0]
    jin = jout = None
    for n, e in enumerate(edges):
        if e[0] == "q" and e[2] == ("J", 0): jin = n
        if e[0] == "q" and e[1] == ("J", 0): jout = n
    kin = kout = None
    if nK == 2 and ("K", 0, 0) not in ext.values() and ("K", 0, 1) not in ext.values():
        for n, e in enumerate(edges):
            if e[0] == "g" and ("K", 0, 0) in (e[3], e[4]): kin = n
            if e[0] == "g" and ("K", 0, 1) in (e[3], e[4]): kout = n
        # orient: K leg0 is head of edge kin, K leg1 is tail of edge kout
        e = edges[kin]
        if e[4] != ("K", 0, 0):
            edges[kin] = (e[0], e[2], e[1], e[4], e[3])
        e = edges[kout]
        if e[3] != ("K", 0, 1):
            edges[kout] = (e[0], e[2], e[1], e[4], e[3])
    for n, e in enumerate(edges):
        if n in (jout, kout):
            continue
        p = newp(); emom[n] = p
        lines.append([p, 2 if n in (jin, kin) else 1])
    if jout is not None: emom[jout] = emom[jin]
    if kout is not None: emom[kout] = emom[kin]
    # incoming momentum at each internal leg
    kin_leg = {}
    for n, e in enumerate(edges):
        if e[0] == "g":
            kin_leg[e[4]] = [(1, emom[n])]
            kin_leg[e[3]] = [(-1, emom[n])]
    kin_leg[ext[1]] = [(1, "Q")]; kin_leg[ext[2]] = [(-1, "Q")]
    f = []
    sign = 1
    # quark loop
    if nq:
        sign *= -1
        qe = {e[2]: n for n, e in enumerate(edges) if e[0] == "q"}    # head vertex -> edge
        tr = [VJ]
        # Tr[J S(p into J) V_Qn S(p into Qn) ... V_Q1 S(p into Q1)]
        tr.append("(-i_)*g_(1,%s)" % emom[qe[("J", 0)]])
        for i in range(nq, 0, -1):
            tr.append("(i_)*g_(1,%s)" % idx[("Q", i, 0)])
            tr.append("(-i_)*g_(1,%s)" % emom[qe[("Q", i)]])
        f += tr
    # gluon propagators
    for n, e in enumerate(edges):
        if e[0] != "g":
            continue
        p = emom[n]; a, b = idx[e[3]], idx[e[4]]
        f.append("(d_(%s,%s)-eta*%s(%s)*%s(%s)/%s.%s)" % (a, b, p, a, p, b, p, p))
    # 3g vertices
    for j in range(n3):
        I = [idx[("G", j, s)] for s in range(3)]; k = [kin_leg[("G", j, s)] for s in range(3)]
        def diff(x, y):
            return [(c, nme) for c, nme in x] + [(-c, nme) for c, nme in y]
        f.append("(i_)*(d_(%s,%s)*%s+d_(%s,%s)*%s+d_(%s,%s)*%s)" % (
            I[0], I[1], vcomp(diff(k[0], k[1]), I[2]), I[1], I[2], vcomp(diff(k[1], k[2]), I[0]),
            I[2], I[0], vcomp(diff(k[2], k[0]), I[1])))
    # ghost loop
    if ngh:
        sign *= -1
        he = {e[2]: n for n, e in enumerate(edges) if e[0] == "h"}
        for j in range(ngh):
            p = emom[he[("H", j)]]
            f.append("(-i_)*%s(%s)" % (p, idx[("H", j, 0)]))
    # 4g vertex, colour channel ch4: the terms of -(1/4) sum_S4 whose colour is +-[f f]_{ch4}
    if n4:
        pr = [((0, 1), (2, 3)), ((0, 2), (1, 3)), ((0, 3), (1, 2))][ch4]
        I = [idx[("F", 0, s)] for s in range(4)]
        terms = []
        for s in itertools.permutations(range(4)):
            p1, p2 = (s[0], s[1]), (s[2], s[3])
            # colour f^{s0 s1 e} f^{s2 s3 e}: bring to canonical order of the channel
            cand = None
            for (A, B) in ((p1, p2), (p2, p1)):
                if set(A) == set(pr[0]) and set(B) == set(pr[1]):
                    sg = (1 if A == pr[0] else -1) * (1 if B == pr[1] else -1)
                    cand = sg
            if cand is None:
                continue
            terms.append("%sd_(%s,%s)*d_(%s,%s)" % ("+" if cand > 0 else "-", I[s[0]], I[s[2]], I[s[1]], I[s[3]]))
        f.append("(-1/4)*(" + "".join(terms) + ")")
    # K vertex
    if nK == 2:
        I = [idx[("K", 0, s)] for s in range(2)]; k = [kin_leg[("K", 0, s)] for s in range(2)]
        rho = [(c, nme) for c, nme in k[1]] + [(-c, nme) for c, nme in k[0]]
        f.append("(i_)*" + E3(("i", I[0]), ("v", rho), ("i", I[1])))
    elif nK == 3:
        I = [idx[("K", 0, s)] for s in range(3)]
        f.append("2*" + E3(("i", I[0]), ("i", I[1]), ("i", I[2])))
    if kind == "se":
        f.append("PROJ")
    num = "(%d)*" % sign + "*".join(f)
    # vx and denominators (J and merged K2 are not vertices)
    vxs = []
    V = {}
    for n, e in enumerate(edges):
        for end, sg in ((e[2], 1), (e[1], -1)):
            if end == ("J", 0) or (end == ("K", 0) and nK == 2):
                continue
            V.setdefault(end, []).append("%s%s" % ("" if sg > 0 else "-", emom[n]))
    V.setdefault(vtx(ext[1]), []).append("Q"); V.setdefault(vtx(ext[2]), []).append("-Q")
    # the pair (edge into J, edge out of J) shares one momentum: drop the duplicate from the vertices
    for v, ms in V.items():
        vxs.append("vx(%s)" % ",".join(ms))
    den = "*".join("1/%s.%s^%d" % (p, p, pw) for p, pw in lines) if lines else "1"
    idxs = sorted(set(idx.values()) | {"mu1", "mu2"})
    return num, den, "*".join(vxs), idxs


def form_run(tag, num, den, vxs, idxs, loops, depth, proj=None):
    cache = os.path.join(RES, tag + ".json")
    if os.path.exists(cache):
        return sp.sympify(json.load(open(cache))["v"], locals={"I": sp.I, **Z, "ep": ep, "eta": eta})
    o = [HDR, "#include- forcer.h", "S D,eta,VXD;", "Dimension D;", "I %s;" % ",".join(idxs)]
    if proj is not None:
        num = num.replace("PROJ", proj)
    o += ["L F = %s*VXD;" % num]
    if "g_(1" in num:
        o += ["tracen,1;"]
    o += ["contract;", "id D = 4-2*ep;", ".sort"]
    if loops > 0:
        o += ["id VXD = %s*%s;" % (den, vxs), ".sort", "#call Forcer(msbarexpand=%d,keepzeta2)" % depth]
    else:
        o += ["id VXD = 1;", "id Q.Q = 1;"]
    o += ["B ep,eta;", ".sort", "Format nospaces;", "Format 250;", '#write <%s.res> "(%%E)", F' % tag, ".end"]
    open(os.path.join(FW, tag + ".frm"), "w").write("\n".join(o))
    r = subprocess.run([FORM, "-p", FORCER, "-q", "-t", FW, tag + ".frm"], cwd=FW, capture_output=True, text=True,
                       stdin=subprocess.DEVNULL)
    fn = os.path.join(FW, tag + ".res")
    if not os.path.exists(fn):
        raise RuntimeError(tag + "\n" + r.stdout[-3000:] + r.stderr[-1500:])
    txt = open(fn).read().replace("\\\n", "").replace("\n", "").replace(" ", "").replace("^", "**").replace("Q.Q", "1").replace("i_", "I")
    v = sp.expand(sp.sympify(txt, locals={"I": sp.I, **Z, "ep": ep, "eta": eta}))
    os.remove(fn)
    json.dump({"v": str(v)}, open(cache, "w"))
    return v


def plan(cls):
    """list of jobs (tag, match, weight, colour dict, ch4) with nonzero colour in the needed monomials"""
    kind, nq, n3, ngh, n4, nK, loops, depth = CLASSES[cls]
    gs, stats, nm, gsize = generate(cls)
    jobs = []
    for gi, (m, w) in enumerate(gs):
        for ch in (range(3) if n4 else [0]):
            col = colour_fit(m, cls, ch)
            if kind == "lhs" and loops == 3:
                need = any(col[mm] != 0 for mm in (CF ** 2, CF * CA))
            else:
                need = any(c != 0 for c in col.values())
            jobs.append(dict(tag="%s_%03d_%d" % (cls, gi, ch), m=m, w=w, col=col, ch=ch, need=need))
    return jobs, stats, nm, gsize


def run_cls(cls, lo=0, hi=None, proj=None):
    kind, nq, n3, ngh, n4, nK, loops, depth = CLASSES[cls]
    jobs = plan(cls)[0]
    hi = len(jobs) if hi is None else hi
    out = []
    for jb in jobs[lo:hi]:
        if not jb["need"]:
            continue
        num, den, vxs, idxs = lorentz(jb["m"], cls, jb["ch"])
        if kind == "se":
            vals = {}
            for pn, ps in (("dd", "d_(mu1,mu2)"), ("QQ", "Q(mu1)*Q(mu2)")):
                vals[pn] = form_run(jb["tag"] + pn, num, den, vxs, idxs, loops, depth, ps)
            out.append((jb, vals))
        else:
            out.append((jb, form_run(jb["tag"], num, den, vxs, idxs, loops, depth)))
        print("  done", jb["tag"], flush=True)
    return out


if __name__ == "__main__":
    what = sys.argv[1]
    if what == "count":
        for cls in CLASSES:
            jobs, stats, nm, gsize = plan(cls)
            ng = len({j["tag"][:-2] for j in jobs})
            nneed = len({j["tag"][:-2] for j in jobs if j["need"]})
            print("%-4s %s: %d matchings, |group| = %d, filter %s ; classes %d (weights sum %s), with needed colour %d"
                  % (cls, CLASSES[cls][:6], nm, gsize, stats, ng, sum((j["w"] for j in jobs if j["ch"] == 0), Fraction(0)), nneed))
            cen = {}
            for j in jobs:
                key = str(sum(c * mm for mm, c in j["col"].items())) + ("" if not CLASSES[cls][4] else " [4g ch%d]" % j["ch"])
                cen[key] = cen.get(key, 0) + 1
            print("      colour census:", cen)
    elif what == "run":
        cls = sys.argv[2]
        lo = int(sys.argv[3]) if len(sys.argv) > 3 else 0
        hi = int(sys.argv[4]) if len(sys.argv) > 4 else None
        run_cls(cls, lo, hi)
        print(cls, lo, hi, "finished", flush=True)

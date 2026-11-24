"""
Referee recomputation for Track M7 (J7): two-loop gamma5-odd d-type three-gauge-boson function of chiral
Yang-Mills in BMHV at (p1,p2,p3) = (-p, p, 0), general xi.  Written from scratch; imports no worker code.

Method (deliberately different from calc/trackM7 where possible):
  * Minkowski Peskin-Schroeder Feynman rules with every factor of i tracked explicitly (no D-form).
  * d-dimensional gluon sector; the fermion vertex gammabar^mu P_R is coupled to d-dim gluon indices through an
    explicit projector tensor GB(f4, x_d) (FORM), instead of renaming momenta after contraction.
  * Fermion chain: between two P_R vertices P_R kslash P_L = kbarslash P_L, so the chain is 4-dim.  Kinetic
    insertions: chiral  kbar.kbar * kbarslash  (operator psibar i dbarslash P_R psi), or, as a variant,
    Dirac (kbar^2 - khat^2) kbarslash (operator psibar i dbarslash psi, both chiralities).
  * hat parts: kbar.kbar = k.k - H11 etc.; H-monomials averaged over O(d-1) (transverse to p) by an exact
    pairing (Brauer) linear solve in sympy, projector of rank m = d-4.
  * Integrals: Forcer (Ruijl-Ueda-Vermaseren), Euclidean, MSbar measure e^{eps gamma}/pi^{d/2} per loop with
    zeta2 kept; graph topology given to Forcer directly (2-valent vertices contracted), no fixed line basis.
  * Colour: explicit generators of SU(3), SU(4), SU(5) in fundamental and symmetric/antisymmetric two- and
    three-index irreps; decomposition C = x dtil_R + y f; x fitted as alpha C2(R) + beta C_A over all reps.
Output: fw/diagrams.json (numerators, colour, topology), consumed by rint.py.
"""
import itertools
import json
import os
import subprocess
import sys
from fractions import Fraction

import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
FW = os.path.join(HERE, "fw", os.environ.get("REFM7_KIN", "main"))
os.makedirs(FW, exist_ok=True)
FORM = os.path.expanduser("~/opt/form/bin/form")
HDR = open(os.path.join(HERE, "..", "trackM4", "form_hdr.txt")).read().strip()   # buffer settings only

K, LL, P = sp.symbols("k l p")
PEXT = {1: -P, 2: P, 3: 0}          # incoming external momenta
if os.environ.get("REFM7_KIN") == "cyc":
    PEXT = {1: 0, 2: -P, 3: P}      # cyclic image: Bose-symmetry / kinematic-artefact test


# ============================================================ colour
def gellmann(N):
    """generalized Gell-Mann /2: fundamental generators of SU(N), Tr T^a T^b = delta/2."""
    T = []
    for i in range(N):
        for j in range(i + 1, N):
            m = np.zeros((N, N), complex); m[i, j] = m[j, i] = 0.5; T.append(m)
            m = np.zeros((N, N), complex); m[i, j] = -0.5j; m[j, i] = 0.5j; T.append(m)
    for r in range(1, N):
        m = np.zeros((N, N), complex)
        for i in range(r):
            m[i, i] = 1
        m[r, r] = -r
        T.append(m/np.sqrt(2*r*(r + 1)))
    return np.array(T)


def tensor_rep(T, r, kind):
    """generators on Sym^r or Alt^r of C^N."""
    N = T.shape[1]
    idx = list(itertools.product(range(N), repeat=r))
    vecs = []
    if kind == "S":
        combos = list(itertools.combinations_with_replacement(range(N), r))
    else:
        combos = list(itertools.combinations(range(N), r))
    for c in combos:
        v = np.zeros([N]*r, complex)
        for perm in itertools.permutations(range(r)):
            pos = tuple(c[q] for q in perm)
            sgn = 1
            if kind == "A":
                sgn = np.linalg.det(np.eye(r)[list(perm)])
            v[pos] += sgn
        v = v.reshape(-1)
        vecs.append(v/np.linalg.norm(v))
    U = np.array(vecs).T
    out = []
    for a in range(T.shape[0]):
        big = np.zeros((N**r, N**r), complex)
        for s in range(r):
            m = np.array([[1.0]])
            for q in range(r):
                m = np.kron(m, T[a] if q == s else np.eye(N))
            big += m
        out.append(U.conj().T @ big @ U)
    return np.array(out)


def structure_constants(T):
    n = T.shape[0]
    f = np.zeros((n, n, n))
    for a in range(n):
        for b in range(n):
            com = T[a] @ T[b] - T[b] @ T[a]
            for c in range(n):
                f[a, b, c] = np.real(-2j*np.trace(com @ T[c]))
    return f


REPS = []
for N in (3, 4):          # SU(5) dropped: colour contraction memory under the 2 GB limit
    TF = gellmann(N)
    f = structure_constants(TF)
    cands = [("F", TF)]
    if N == 3:      # higher irreps only for SU(3) (cost of the colour contractions)
        cands += [("S2", tensor_rep(TF, 2, "S")), ("A2", tensor_rep(TF, 2, "A")), ("S3", tensor_rep(TF, 3, "S"))]
    if N == 4:
        cands += [("S2", tensor_rep(TF, 2, "S"))]
    for name, T in cands:
        # checks: algebra, Casimir proportional to identity
        com = np.einsum("aij,bjk->abik", T, T) - np.einsum("bij,ajk->abik", T, T)
        assert np.allclose(com, 1j*np.einsum("abc,cik->abik", f, T)), (N, name)
        C2m = np.einsum("aij,ajk->ik", T, T)
        c2 = np.real(C2m[0, 0])
        assert np.allclose(C2m, c2*np.eye(T.shape[1]))
        dt = 0.5*(np.einsum("aij,bjk,cki->abc", T, T, T) + np.einsum("aij,cjk,bki->abc", T, T, T))
        if np.max(np.abs(dt)) < 1e-8:
            continue                       # real representation: dtil = 0
        REPS.append(dict(N=N, name=name, T=T, f=f, C2=c2, CA=float(N), dt=dt))
print("colour reps used:", [(r["N"], r["name"], r["T"].shape[1], round(r["C2"], 4)) for r in REPS])


# ============================================================ diagrams
class Diag:
    """loop: list of vertex items in Dirac-trace order; line i runs from V_{i+1} to V_i (momentum q_i).
       items: ('x', j) external leg j; ('e', e) fermion end of gluon edge e; ('K',) kinetic insertion.
       gedges: e -> (endA, endB), end = ('f', e) for the fermion end, or ('g', v) for gluon vertex v;
       momentum r_e flows from A to B.  gverts: v -> ('3'|'4', [legs]), leg = ('e', e) or ('x', j)."""

    def __init__(self, cls, label, loop, gedges=None, gverts=None, sym=1, n4sub=None):
        self.cls, self.label, self.loop = cls, label, loop
        self.gedges = gedges or {}
        self.gverts = gverts or {}
        self.sym = sym
        self.n4sub = n4sub



def class0(kin=False):
    out = []
    for perm in itertools.permutations([("x", 2), ("x", 3)]):
        base = [("x", 1)] + list(perm)
        if not kin:
            out.append(Diag(0, "T" + "".join(str(v[1]) for v in base), base))
        else:
            for pos in range(1, 4):
                lp = base[:pos] + [("K",)] + base[pos:]
                out.append(Diag(0, "KIN" + "".join(str(v[1]) if v[0] == "x" else "K" for v in lp), lp))
    return out


def class1():
    out = []
    for perm in itertools.permutations([("e2", 0), ("x", 1), ("x", 2), ("x", 3)]):
        lp = [("e", 0)] + [("e", 1) if v == ("e2", 0) else v for v in perm]
        # edge 0: end A at the first position, end B at the second; two distinct edge ids needed for the ends
        out.append(lp)
    res = []
    for lp in out:
        # represent a gluon with both ends on the loop by edge ids 0 (end A) and 1 (end B) joined via 2-valent
        # bookkeeping: use a single edge with ends ('f',0) and ('f',1)
        res.append(Diag(1, "C1_" + "".join(("A" if v == ("e", 0) else "B") if v[0] == "e" else str(v[1]) for v in lp),
                        lp, gedges={0: ("fA", "fB")}, sym=Fraction(1, 2)))
    return res


def class2():
    out = []
    for kx in (1, 2, 3):
        i, j = [x for x in (1, 2, 3) if x != kx]
        for perm in itertools.permutations([("e", 2), ("x", i), ("x", j)]):
            lp = [("e", 1)] + list(perm)
            out.append(Diag(2, "C2_k%d_" % kx + "".join("DE"[v[1] - 1] if v[0] == "e" else str(v[1]) for v in lp),
                            lp, gedges={1: (("f", 1), ("g", 0)), 2: (("f", 2), ("g", 0))},
                            gverts={0: ("3", [("e", 1), ("e", 2), ("x", kx)])}, sym=Fraction(1, 2)))
    return out


def class3():
    out = []
    for i in (1, 2, 3):
        j, kx = [x for x in (1, 2, 3) if x != i]
        for s in (0, 1):
            lp = [("x", i), ("e", 1), ("e", 2)] if s == 0 else [("x", i), ("e", 2), ("e", 1)]
            for sub in (0, 1, 2):
                out.append(Diag(3, "C3_i%d_s%d_w%d" % (i, s, sub), lp,
                                gedges={1: (("f", 1), ("g", 0)), 2: (("f", 2), ("g", 0))},
                                gverts={0: ("4", [("e", 1), ("e", 2), ("x", j), ("x", kx)])},
                                sym=Fraction(1, 2), n4sub=sub))
    return out


def class4():
    out = []
    for i in (1, 2, 3):
        o = [x for x in (1, 2, 3) if x != i]
        for (j, kx) in ((o[0], o[1]), (o[1], o[0])):
            for s in (0, 1):
                lp = [("x", i), ("e", 1), ("e", 2)] if s == 0 else [("x", i), ("e", 2), ("e", 1)]
                out.append(Diag(4, "C4_i%d_j%d_s%d" % (i, j, s), lp,
                                gedges={1: (("f", 1), ("g", 0)), 3: (("g", 0), ("g", 1)), 2: (("f", 2), ("g", 1))},
                                gverts={0: ("3", [("e", 1), ("x", j), ("e", 3)]),
                                        1: ("3", [("e", 3), ("x", kx), ("e", 2)])},
                                sym=Fraction(1, 2)))
    return out


# class 1 needs edge-end bookkeeping: both ends of edge 0 on the fermion loop.  Rewrite generically:
def fix_class1(d):
    lp = d.loop
    # ends: ('e',0) is end A, ('e',1) is end B of the same gluon edge 0
    d.loop = [("e", 0) if v == ("e", 0) else (("e", "0B") if v == ("e", 1) else v) for v in lp]
    d.gedges = {0: (("f", 0), ("f", "0B"))}
    return d


# routing / topology handle the class-1 special end via generic code below
def route_generic(d):
    n = len(d.loop)
    q = sp.symbols("q0:%d" % n)
    r = {e: sp.Symbol("r%d" % e) for e in d.gedges}

    def endpos(end):
        return end

    eqs = []
    for i, it in enumerate(d.loop):
        inc = q[i] - q[(i - 1) % n]
        if it[0] == "x":
            inc += PEXT[it[1]]
        elif it[0] == "e":
            tag = it[1]
            for e, (A, B) in d.gedges.items():
                if A == ("f", tag):
                    inc += -r[e]
                if B == ("f", tag):
                    inc += r[e]
        eqs.append(inc)
    for v, (kind, legs) in d.gverts.items():
        inc = 0
        for lg in legs:
            if lg[0] == "x":
                inc += PEXT[lg[1]]
            else:
                e = lg[1]
                A, B = d.gedges[e]
                inc += r[e] if B == ("g", v) else -r[e]
        eqs.append(inc)
    unk = list(q) + [r[e] for e in sorted(d.gedges)]
    sol = sp.solve(eqs, unk, dict=True)[0]
    free = [u for u in unk if u not in sol]
    nloop = 1 if d.cls == 0 else 2
    assert len(free) == nloop, (d.label, free)
    sub = {free[0]: K}
    if nloop == 2:
        sub[free[1]] = LL
    val = {u: (sp.expand(sol[u].subs(sub)) if u in sol else sub[u]) for u in unk}
    # check conservation
    for eq in eqs:
        assert sp.expand(eq.subs(val)) == 0
    d.qm = [val[x] for x in q]
    d.rm = {e: val[r[e]] for e in d.gedges}


def node_of(d, end):
    if end[0] == "f":
        pos = [i for i, it in enumerate(d.loop) if it == ("e", end[1])][0]
        return "V%d" % pos
    return "G%d" % end[1]


def topology_generic(d):
    n = len(d.loop)
    segs = [("V%d" % ((i + 1) % n), "V%d" % i, d.qm[i]) for i in range(n)]
    for e, (A, B) in d.gedges.items():
        segs.append((node_of(d, A), node_of(d, B), d.rm[e]))
    for s in segs:
        if s[2] == 0:
            return None                        # (does not occur)
    lines, segc = [], []
    for t, h, m in segs:
        mc = None
        for j, L in enumerate(lines):
            if sp.expand(m - L) == 0:
                mc = (j, 1)
            elif sp.expand(m + L) == 0:
                mc = (j, -1)
        if mc is None:
            lines.append(m)
            mc = (len(lines) - 1, 1)
        j, s = mc
        segc.append((t, h, j) if s == 1 else (h, t, j))
    d.lines = lines
    ext_node = {}
    for i, it in enumerate(d.loop):
        if it[0] == "x":
            ext_node[it[1]] = "V%d" % i
    for v, (kind, legs) in d.gverts.items():
        for lg in legs:
            if lg[0] == "x":
                ext_node[lg[1]] = "G%d" % v
    qin = ext_node[[j for j in (1, 2, 3) if PEXT[j] == P][0]]
    qout = ext_node[[j for j in (1, 2, 3) if PEXT[j] == -P][0]]
    if qin == qout:
        return None
    # merge segments through 2-valent nodes without external flow (equal momentum by conservation)
    inc = {}
    for si, (t, h, j) in enumerate(segc):
        inc.setdefault(t, []).append(si); inc.setdefault(h, []).append(si)
    parent = list(range(len(segc)))

    def find(u):
        while parent[u] != u:
            parent[u] = parent[parent[u]]
            u = parent[u]
        return u
    for nd, ss in inc.items():
        if len(ss) == 2 and nd not in (qin, qout):
            s1, s2 = ss
            assert segc[s1][2] == segc[s2][2], (d.label, nd)
            if find(s1) == find(s2):
                return None            # closed loop of one momentum: tadpole
            parent[find(s1)] = find(s2)
    groups = {}
    for si in range(len(segc)):
        groups.setdefault(find(si), []).append(si)
    glist = list(groups.values())
    gmom, power, ends = [], [], []
    for g in glist:
        tails = [segc[s][0] for s in g]
        heads = [segc[s][1] for s in g]
        st = [t for t in tails if t not in heads]
        en = [h for h in heads if h not in tails]
        if not st:
            return None
        gmom.append(segc[g[0]][2]); power.append(len(g)); ends.append((st[0], en[0]))
    d.gmom, d.power = gmom, power
    nodes = sorted(set([a for a, b in ends] + [b for a, b in ends]))
    if qin not in nodes or qout not in nodes:
        raise RuntimeError("Q vertex not a node in %s" % d.label)
    vx = []
    for nd in nodes:
        moms = []
        for j, (a, b) in enumerate(ends):
            if a == nd:
                moms.append("-p%d" % (j + 1))
            if b == nd:
                moms.append("p%d" % (j + 1))
        if nd == qin:
            moms.append("Q")
        if nd == qout:
            moms.append("-Q")
        if len(moms) < 3:
            raise RuntimeError("degree<3 vertex %s in %s: %s" % (nd, d.label, moms))
        vx.append("vx(%s)" % ",".join(moms))
    d.vx = "*".join(vx)
    for nd in nodes:
        tot = 0
        for j, (a, b) in enumerate(ends):
            if a == nd:
                tot -= lines[gmom[j]]
            if b == nd:
                tot += lines[gmom[j]]
        if nd == qin:
            tot += P
        if nd == qout:
            tot -= P
        assert sp.expand(tot) == 0, (d.label, nd, tot)
    nloop = 1 if d.cls == 0 else 2
    Ps = sp.symbols("p1:%d" % (len(glist) + 1))
    target = [K] if nloop == 1 else [K, LL]
    d.kl = None
    for combo in itertools.combinations(range(len(glist)), nloop):
        s = sp.solve([sp.Eq(Ps[j], lines[gmom[j]].subs(P, sp.Symbol("Q"))) for j in combo], target, dict=True)
        if s and all(t in s[0] for t in target):
            d.kl = {str(t): str(sp.expand(s[0][t])) for t in target}
            break
    assert d.kl is not None
    return d


# ============================================================ FORM numerators
def fv(m, idx=None, bar=False):
    """FORM text of momentum m = a k + b l + c p (sympy) as vector component or slash argument list."""
    m = sp.expand(m)
    c = [m.coeff(K), m.coeff(LL), m.coeff(P)]
    names = ("kb", "lb", "p") if bar else ("k", "l", "p")
    parts = ["(%s)*%s%s" % (ci, nm, "" if idx is None else "(%s)" % idx) for ci, nm in zip(c, names) if ci != 0]
    return "(" + "+".join(parts) + ")" if parts else "0"


def fdot(m1, m2, bar):
    names = ("kb", "lb", "p") if bar else ("k", "l", "p")
    c1 = [sp.expand(m1).coeff(x) for x in (K, LL, P)]
    c2 = [sp.expand(m2).coeff(x) for x in (K, LL, P)]
    t = ["(%s)*%s.%s" % (a*b, n1, n2) for a, n1 in zip(c1, names) for b, n2 in zip(c2, names) if a*b != 0]
    return "+".join(t) if t else "0"


def fslash(m):
    m = sp.expand(m)
    c = [m.coeff(K), m.coeff(LL), m.coeff(P)]
    parts = ["(%s)*g_(1,%s)" % (ci, nm) for ci, nm in zip(c, ("kb", "lb", "p")) if ci != 0]
    return "(" + "+".join(parts) + ")"


def line_id(d, m):
    for j, L in enumerate(d.lines):
        if sp.expand(m - L) == 0 or sp.expand(m + L) == 0:
            return j
    raise RuntimeError


def form_expr(d, kinvariant):
    """Minkowski numerator: gluon tensors (d-dim) x Dirac chain (4-dim) x g5 x e_(m1,m2,m3,p).
       Propagator numerators: fermion qslash (denominator q^2 kept outside), gluon g - om r r / r^2 (the
       extra 1/r^2 tagged by symbol Xj = 1/(q_j^2) of the line j).  All i's, g's, signs are outside."""
    glu = []
    idxd, idx4 = set(), set(["m1", "m2", "m3"])

    def gidx(e, end):
        return "x%s%s" % (e, end)
    for e, (A, B) in d.gedges.items():
        r = d.rm[e]
        iA, iB = gidx(e, "A"), gidx(e, "B")
        idxd.update([iA, iB])
        j = line_id(d, r)
        glu.append("(d_(%s,%s)-om*X%d*%s*%s)" % (iA, iB, j + 1, fv(r, iA), fv(r, iB)))
        for end, X in (("A", A), ("B", B)):
            if X[0] == "f":
                f4 = "f%s%s" % (e, end)
                idx4.add(f4)
                glu.append("GB(%s,%s)" % (f4, gidx(e, end)))
    vterms = []
    for v, (kind, legs) in sorted(d.gverts.items()):
        ids, qs = [], []
        for lg in legs:
            if lg[0] == "x":
                y = "y%d" % lg[1]
                idxd.add(y)
                glu.append("GB(m%d,%s)" % (lg[1], y))
                ids.append(y)
                qs.append(PEXT[lg[1]])
            else:
                e = lg[1]
                A, B = d.gedges[e]
                end = "B" if B == ("g", v) else "A"
                ids.append(gidx(e, end))
                qs.append(d.rm[e] if end == "B" else -d.rm[e])
        if kind == "3":
            a, b, c = ids
            ka, kb_, kc = qs
            glu.append("(d_(%s,%s)*%s+d_(%s,%s)*%s+d_(%s,%s)*%s)" % (
                a, b, fv(ka - kb_, c), b, c, fv(kb_ - kc, a), c, a, fv(kc - ka, b)))
        else:
            a, b, c, dd = ids
            g_ = lambda u, w: "d_(%s,%s)" % (u, w)
            # PS: -i g^2 [ f^{abe}f^{cde}(g^{ac}g^{bd}-g^{ad}g^{bc}) + f^{ace}f^{bde}(g^{ab}g^{cd}-g^{ad}g^{bc})
            #              + f^{ade}f^{bce}(g^{ab}g^{cd}-g^{ac}g^{bd}) ]   (Lorentz labels = leg labels)
            W = {0: "(%s*%s-%s*%s)" % (g_(a, c), g_(b, dd), g_(a, dd), g_(b, c)),
                 1: "(%s*%s-%s*%s)" % (g_(a, b), g_(c, dd), g_(a, dd), g_(b, c)),
                 2: "(%s*%s-%s*%s)" % (g_(a, b), g_(c, dd), g_(a, c), g_(b, dd))}[d.n4sub]
            glu.append(W)
    chain = []
    n = len(d.loop)
    extra = "1"
    for i, it in enumerate(d.loop):
        if it[0] == "x":
            chain.append("g_(1,m%d)" % it[1])
        elif it[0] == "e":
            tag = it[1]
            f4 = None
            for e, (A, B) in d.gedges.items():
                if A == ("f", tag):
                    f4 = "f%sA" % e
                if B == ("f", tag):
                    f4 = "f%sB" % e
            chain.append("g_(1,%s)" % f4)
        elif it[0] == "K":
            # S(q_{i-1}) K S(q_i) with q_{i-1} = q_i: chain kbar kbar kbar -> kbar^2 kbar (chiral) or
            # (kbar^2 - khat^2) kbar = (2 kbar^2 - k^2) kbar (Dirac insertion)
            q = d.qm[i]
            assert sp.expand(q - d.qm[(i - 1) % n]) == 0
            extra = "(%s)" % fdot(q, q, True) if kinvariant == "chiral" else \
                "(2*(%s)-(%s))" % (fdot(q, q, True), fdot(q, q, False))
            continue          # the propagator slash of line i-1 equals that of line i: one slash kept
        chain.append(fslash(d.qm[i]))
    return "*".join(glu) if glu else "1", "*".join(chain), extra, idxd, idx4


def run_form(diags, tag, kinvariant="chiral"):
    exprs, idxd, idx4 = [], set(), set()
    for n_, d in enumerate(diags):
        g, c, extra, a, b = form_expr(d, kinvariant)
        idxd |= a; idx4 |= b
        exprs.append(("E%d" % n_, g, c, extra))
    L = [HDR, "Symbols om,dim,X1,...,X8;", "Indices %s;" % ",".join(sorted(idx4))]
    if idxd:
        L.append("Indices %s;" % ",".join("%s=dim" % x for x in sorted(idxd)))
    L += ["Vectors k,l,p,kb,lb;", "Tensor GB;"]
    for nm, g, c, extra in exprs:
        L.append("L %s = %s*%s*%s*g5_(1)*e_(m1,m2,m3,p);" % (nm, g, extra, c))
    L += ["repeat;", "id GB(f1?,k) = kb(f1);", "id GB(f1?,l) = lb(f1);", "id GB(f1?,p) = p(f1);",
          "id GB(f1?,x1?)*GB(f2?,x1?) = d_(f1,f2);", "endrepeat;", ".sort",
          "if (count(GB,1)>0) exit \"GB left\";",
          "trace4,1;", "contract;", ".sort",
          "Format Mathematica;", "Format nospaces;", "Print;", ".end"]
    # declare f1,f2,x1 wildcard names used above as generic indices
    L.insert(3, "Indices f1,f2;")
    L.insert(4, "Indices x1=dim;")
    src = os.path.join(FW, "num_%s.frm" % tag)
    open(src, "w").write("\n".join(L) + "\n")
    out = subprocess.run([FORM, "-q", "-l", src], cwd=FW, capture_output=True, text=True)
    if out.returncode != 0:
        print(out.stdout[-4000:])
        raise RuntimeError("FORM failed " + tag)
    res, cur = {}, None
    for line in out.stdout.splitlines():
        s = line.strip()
        if not s:
            continue
        head = s.split("=")[0].strip()
        if "=" in s and head in [e[0] for e in exprs]:
            cur = head
            res[cur] = s.split("=", 1)[1]
        elif cur:
            res[cur] += s
    return {d.label: res.get("E%d" % n_, "0").strip().rstrip(";") for n_, d in enumerate(diags)}


# ============================================================ colour of a diagram
def colour(d, R):
    T, f = R["T"], R["f"]
    lab = {}

    def L(key):
        if key not in lab:
            lab[key] = "ABCDEFGHIJKLMNOP"[len(lab)]
        return lab[key]
    ext = {j: L(("x", j)) for j in (1, 2, 3)}
    items = [it for it in d.loop if it[0] != "K"]
    # sequential product along the trace; open adjoint labels kept as leading axes, repeated ones summed
    n = T.shape[1]
    S = np.eye(n, dtype=complex)
    open_ = []
    for it in items:
        if it[0] == "x":
            a = ext[it[1]]
        else:
            tag = it[1]
            ee = [e for e, (A, B) in d.gedges.items() if A == ("f", tag) or B == ("f", tag)][0]
            a = L(("g", ee))
        S = np.moveaxis(np.tensordot(S, T, axes=([-1], [1])), -3, -2)   # (..., a, i, k)
        open_.append(a)
        if open_.count(a) == 2:
            i1 = open_.index(a); i2 = len(open_) - 1
            S = np.trace(S, axis1=i1, axis2=i2)
            open_ = [x for x in open_ if x != a]
    S = np.trace(S, axis1=-2, axis2=-1)
    subs, ops = ["".join(open_)], [S]
    for v, (kind, legs) in sorted(d.gverts.items()):
        ls = [ext[lg[1]] if lg[0] == "x" else L(("g", lg[1])) for lg in legs]
        if kind == "3":
            subs.append("".join(ls)); ops.append(f)
        else:
            e = L(("4", v))
            a, b, c, dd = ls
            pr = {0: ((a, b), (c, dd)), 1: ((a, c), (b, dd)), 2: ((a, dd), (b, c))}[d.n4sub]
            subs.append(pr[0][0] + pr[0][1] + e); ops.append(f)
            subs.append(pr[1][0] + pr[1][1] + e); ops.append(f)
    return np.einsum(",".join(subs) + "->" + ext[1] + ext[2] + ext[3], *ops, optimize="optimal")


def colour_fit(d):
    xs, ys, rows = [], [], []
    for R in REPS:
        C = colour(d, R)
        x = np.sum(C*R["dt"].conj())/np.sum(np.abs(R["dt"])**2)
        y = np.sum(C*R["f"])/np.sum(R["f"]**2)
        res = np.max(np.abs(C - x*R["dt"] - y*R["f"]))
        assert res < 1e-9, (d.label, res)
        xs.append(x); ys.append(y/1.0); rows.append([R["C2"], R["CA"]])
    A = np.array(rows)
    if d.cls == 0:
        assert max(abs(x - 1) for x in xs) < 1e-9, (d.label, xs)
        return 1.0, 0.0, [complex(y) for y in ys]
    sol, *_ = np.linalg.lstsq(A.astype(complex), np.array(xs), rcond=None)
    resid = np.max(np.abs(A @ sol - np.array(xs)))
    assert resid < 1e-9, (d.label, resid)
    # f part: (y) depends on rep only through normalisation; record the SU(3) fundamental value, and
    # fit y = gamma * I2(R) ... not needed: we only need that sum over diagrams of y*L vanishes rep by rep
    return complex(sol[0]), complex(sol[1]), [complex(y) for y in ys]


def frac(z):
    z = complex(z)
    re, im = Fraction(z.real).limit_denominator(1000), Fraction(z.imag).limit_denominator(1000)
    assert abs(float(re) - z.real) < 1e-9 and abs(float(im) - z.imag) < 1e-9, z
    return [str(re), str(im)]


def main():
    import faulthandler; faulthandler.dump_traceback_later(240, repeat=True)
    groups = {"T": class0(False), "KIN": class0(True), "C1": [fix_class1(x) for x in class1()],
              "C2": class2(), "C3": class3(), "C4": class4()}
    out = []
    for tag, ds in groups.items():
        keep = []
        for d in ds:
            route_generic(d)
            if topology_generic(d) is None:
                print("scaleless:", d.label)
                d.vx = None
            keep.append(d)
        print("group", tag, flush=True)
        nums = run_form(keep, tag, "chiral")
        print("form done", tag, flush=True)
        numsD = run_form(keep, tag + "D", "dirac") if tag == "KIN" else {}
        for d in keep:
            al, be, ys = colour_fit(d)
            nf = sum(1 for it in d.loop if it[0] in ("x", "e"))     # fermion vertices
            nprop = len(d.loop) - (1 if any(it[0] == "K" for it in d.loop) else 0)
            nfp = len(d.loop)                                       # fermion propagators (K adds one)
            ent = dict(cls=d.cls, label=d.label, alpha=frac(al), beta=frac(be), fparts=[frac(y) for y in ys],
                       sym=str(d.sym), nfv=nf, nfp=nfp, ngp=len(d.gedges),
                       n3=sum(1 for v in d.gverts.values() if v[0] == "3"),
                       n4=sum(1 for v in d.gverts.values() if v[0] == "4"),
                       nkin=sum(1 for it in d.loop if it[0] == "K"),
                       vx=d.vx, lines=[str(x) for x in getattr(d, "lines", [])],
                       power=getattr(d, "power", []), gmom=getattr(d, "gmom", []), kl=getattr(d, "kl", None),
                       num=nums[d.label], numD=numsD.get(d.label))
            out.append(ent)
            print("%-18s alpha=%s beta=%s f(SU3F)=%s vx=%s pow=%s" % (d.label, ent["alpha"], ent["beta"],
                                                                     ent["fparts"][0], d.vx, ent["power"]))
    json.dump(out, open(os.path.join(FW, "diagrams.json"), "w"), indent=0)
    print("diagrams:", len(out))


if __name__ == "__main__":
    main()

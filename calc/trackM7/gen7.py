"""
Track M7: the gamma5-odd three-gauge-boson function of a chiral Yang-Mills theory in BMHV at two loops,
at the special point (p, -p, 0), general xi, colour structure by colour structure.

Model (2004.14398 = BMIS, conventions = Peskin-Schroeder): right-handed fermions in a (possibly reducible)
representation R, D = d - i g T^a G^a, F = dG - dG + g f G G.  BMHV: d-dimensional fermion kinetic term,
vertex  i g T^a gammabar^mu P_R.  Between two P_R vertices only kbar-slash survives, so every Dirac string
is four-dimensional; the gluon sector (propagators, 3g and 4g vertices) is d-dimensional.

Feynman rules in "D-form" (D_j = -q_j^2 > 0 for spacelike q, as in calc/trackM/m_engine.wl):
  fermion  -i qbar-slash / D,  gluon  i [g + (1-xi) r r / D_r] / D_r,  fermion vertex i g gammabar T,
  3g vertex g f^{abc} V(abc),  4g vertex -i g^2 W4,  closed loop -1,  measure per loop  i/16pi^2 * Int_n.
Relative to the one-loop prefactor i g^3/16pi^2 (one loop = -Sum Int tr/Prod D) the two-loop classes are
(prefactor i g^5/(16pi^2)^2, derived in trackM_nonabelian_odd.tex Sec. 2):
  class 1 (one gluon exchanged inside the loop)         + (1/2) Sum_labelled  C * tr * N
  class 2 (two gluons from the loop to a 3g vertex)      + (i/2) Sum_labelled  C * tr * N N V
  class 3 (triangle, two gluons to a 4g vertex)          + (1/2) Sum_labelled  C * tr * N N W4
  class 4 (triangle, two gluons and a 3g-3g chain)       - (1/2) Sum_labelled  C * tr * N N N V V
  counterterm insertions                                 - Sum { c' * (vertices) + c * (kinetic) } tr
The factor 1/2 is the double counting of the two labelled internal endpoints (D,E) (class 4: D<->E together
with V1<->V2).  C = colour factor, evaluated numerically for SU(3) reps 3, 6 (fit) and 10 (check), and
decomposed as C = (alpha C2(R) + beta C_A) dtil_R + (f part), dtil_R = Tr_R(T^a{T^b,T^c})/2.

Output: fw/terms.m (Mathematica list of entries {class, label, alpha, beta, yf, factor, base, numerator}),
read by eval7.wl (integrals with the Track M engine).
"""
import itertools
import os
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
WORK = os.path.join(HERE, "fw")
os.makedirs(WORK, exist_ok=True)
FORM = os.path.expanduser("~/opt/form/bin/form")
HDR = open(os.path.join(HERE, "..", "trackM4", "form_hdr.txt")).read().strip()

# ------------------------------------------------------------------ momenta: tuples (ck, cl, cp)
P_EXT = {1: (0, 0, -1), 2: (0, 0, 1), 3: (0, 0, 0)}     # incoming momentum of external leg j
BASIS = {(1, 0, 0): 1, (1, 0, 1): 2, (0, 1, 0): 3, (0, 1, 1): 4, (1, -1, 0): 5}


def madd(a, b, s=1):
    return tuple(x + s*y for x, y in zip(a, b))


def mneg(a):
    return tuple(-x for x in a)


def basis_index(m):
    if m in BASIS:
        return BASIS[m]
    if mneg(m) in BASIS:
        return BASIS[mneg(m)]
    return None


def fvec(m, idx=None, bar=False):
    """FORM expression of momentum m (as vector in a dot/slash) or its component m(idx)."""
    names = ("kb", "lb", "p") if bar else ("k", "l", "p")
    parts = []
    for c, n in zip(m, names):
        if c:
            parts.append("(%d)*%s%s" % (c, n, "" if idx is None else "(%s)" % idx))
    if not parts:
        return "0"
    return "(" + "+".join(parts) + ")"


def fslash(m):
    parts = ["(%d)*g_(1,%s)" % (c, n) for c, n in zip(m, ("kb", "lb", "p")) if c]
    return "(" + "+".join(parts) + ")"


# ------------------------------------------------------------------ diagram description
class Diagram:
    """seq: Dirac-string order of the fermion-loop vertices; each item one of
         ('ext', j) | ('int', e, end) | ('K',)
       edges: e -> (endA, endB), end = ('f', position) or ('g', vertex id)
       gverts: id -> ('3' | '4', [legs]), leg = ('edge', e, end) or ('ext', j)."""

    def __init__(self, cls, label, seq, edges=None, gverts=None, factor=1, ct=None):
        self.cls, self.label, self.seq = cls, label, seq
        self.edges = edges or {}
        self.gverts = gverts or {}
        self.factor = factor
        self.ct = ct

    # unknowns: ('S', i) fermion line between V_i and V_{i+1} (flows V_{i+1} -> V_i), ('r', e) edge A -> B
    def unknowns(self):
        return [("S", i) for i in range(len(self.seq))] + [("r", e) for e in sorted(self.edges)]

    def equations(self):
        """list of (dict unknown -> coefficient, constant) with sum coef*u + const = 0."""
        n = len(self.seq)
        eqs = []
        for i, v in enumerate(self.seq):
            co = {("S", i): 1}
            co[("S", (i - 1) % n)] = co.get(("S", (i - 1) % n), 0) - 1
            const = (0, 0, 0)
            if v[0] == "ext":
                const = P_EXT[v[1]]
            elif v[0] == "int":
                e, end = v[1], v[2]
                co[("r", e)] = co.get(("r", e), 0) + (1 if end == "B" else -1)
            eqs.append((co, const))
        for g, (kind, legs) in self.gverts.items():
            co, const = {}, (0, 0, 0)
            for leg in legs:
                if leg[0] == "ext":
                    const = madd(const, P_EXT[leg[1]])
                else:
                    e, end = leg[1], leg[2]
                    co[("r", e)] = co.get(("r", e), 0) + (1 if end == "B" else -1)
            eqs.append((co, const))
        return eqs

    def route(self):
        """find line momenta in +-BASIS satisfying conservation (brute force over two chords)."""
        unk = self.unknowns()
        eqs = self.equations()
        cands = list(BASIS) + [mneg(b) for b in BASIS]
        for u1, u2 in itertools.combinations(unk, 2):
            for m1 in cands:
                for m2 in cands:
                    val = {u1: m1, u2: m2}
                    changed = True
                    ok = True
                    while changed and ok:
                        changed = False
                        for co, const in eqs:
                            free = [u for u in co if co[u] != 0 and u not in val]
                            if len(free) == 1:
                                u = free[0]
                                s = const
                                for w, c in co.items():
                                    if w != u and c:
                                        s = madd(s, val[w], c)
                                # co[u]*x + s = 0
                                c = co[u]
                                assert c in (1, -1)
                                val[u] = mneg(s) if c == 1 else s
                                changed = True
                            elif not free:
                                s = const
                                for w, c in co.items():
                                    if c:
                                        s = madd(s, val[w], c)
                                if s != (0, 0, 0):
                                    ok = False
                                    break
                    if not ok or len(val) != len(unk):
                        continue
                    if all(basis_index(val[u]) is not None for u in unk):
                        # final full check
                        for co, const in eqs:
                            s = const
                            for w, c in co.items():
                                if c:
                                    s = madd(s, val[w], c)
                            assert s == (0, 0, 0)
                        return val
        raise RuntimeError("no routing for %s" % self.label)

    def build(self):
        val = self.route()
        self.mom = val
        base = [0]*5
        for u in self.unknowns():
            base[basis_index(val[u]) - 1] += 1
        self.base = base
        n = len(self.seq)
        # gluon-side FORM tensor
        gl = []
        for e, (A, B) in sorted(self.edges.items()):
            r = val[("r", e)]
            iA = ("f%d%s" % (e, "A")) if A[0] == "f" else ("g%d%s" % (e, "A"))
            iB = ("f%d%s" % (e, "B")) if B[0] == "f" else ("g%d%s" % (e, "B"))
            gl.append("(d_(%s,%s)+om*X%d*%s*%s)" % (iA, iB, basis_index(r), fvec(r, iA), fvec(r, iB)))
        self.vterms = [("1", 1)]   # (FORM factor, colour-term id) per gluon-vertex expansion term
        vfac = []
        for g, (kind, legs) in sorted(self.gverts.items()):
            ids, qs = [], []
            for leg in legs:
                if leg[0] == "ext":
                    ids.append("m%d" % leg[1])
                    qs.append(P_EXT[leg[1]])
                else:
                    e, end = leg[1], leg[2]
                    ids.append("g%d%s" % (e, end))
                    r = val[("r", e)]
                    qs.append(r if end == "B" else mneg(r))
            if kind == "3":
                i1, i2, i3 = ids
                q1, q2, q3 = qs
                V = "(d_(%s,%s)*%s+d_(%s,%s)*%s+d_(%s,%s)*%s)" % (
                    i1, i2, fvec(madd(q1, q2, -1), i3), i2, i3, fvec(madd(q2, q3, -1), i1),
                    i3, i1, fvec(madd(q3, q1, -1), i2))
                vfac.append([(V, None)])
            else:
                i1, i2, i3, i4 = ids
                g_ = lambda a, b: "d_(%s,%s)" % (a, b)
                W = [("(%s*%s-%s*%s)" % (g_(i1, i3), g_(i2, i4), g_(i1, i4), g_(i2, i3)), 0),
                     ("(%s*%s-%s*%s)" % (g_(i1, i2), g_(i3, i4), g_(i1, i4), g_(i2, i3)), 1),
                     ("(%s*%s-%s*%s)" % (g_(i1, i2), g_(i3, i4), g_(i1, i3), g_(i2, i4)), 2)]
                vfac.append(W)
        # combine (at most one 4g vertex)
        terms = [("", None)]
        for opts in vfac:
            terms = [((t + "*" if t else "") + o, (c if oc is None else oc)) for t, c in terms for o, oc in opts]
        self.subterms = terms
        self.glue = "*".join(gl) if gl else "1"
        # Dirac string
        fac = []
        for i, v in enumerate(self.seq):
            if v[0] == "ext":
                fac.append("g_(1,m%d)" % v[1])
            elif v[0] == "int":
                fac.append("g_(1,f%d%s)" % (v[1], v[2]))
            elif v[0] == "K":
                fac.append(fslash(val[("S", i)]))
                base[basis_index(val[("S", i)]) - 1] += 0  # line already counted twice (S_{i-1}, S_i)
            fac.append(fslash(val[("S", i)]))
        self.chain = "*".join(fac)
        return self


# ------------------------------------------------------------------ diagram classes
def class1():
    out = []
    for perm in itertools.permutations([("int", 0, "B"), ("ext", 1), ("ext", 2), ("ext", 3)]):
        seq = [("int", 0, "A")] + list(perm)
        pa = 0
        pb = seq.index(("int", 0, "B"))
        out.append(Diagram(1, "c1_" + "".join(str(v[1]) if v[0] == "ext" else v[2] for v in seq), seq,
                           edges={0: (("f", pa), ("f", pb))}, factor=sp_half()))
    return out


def sp_half():
    return 0.5


def class2():
    out = []
    for k in (1, 2, 3):
        i, j = [x for x in (1, 2, 3) if x != k]
        for perm in itertools.permutations([("int", 2, "A"), ("ext", i), ("ext", j)]):
            seq = [("int", 1, "A")] + list(perm)
            pD = 0
            pE = seq.index(("int", 2, "A"))
            out.append(Diagram(2, "c2_k%d_" % k + "".join(str(v[1]) if v[0] == "ext" else "DE"[v[1] - 1] for v in seq),
                               seq, edges={1: (("f", pD), ("g", 0)), 2: (("f", pE), ("g", 0))},
                               gverts={0: ("3", [("edge", 1, "B"), ("edge", 2, "B"), ("ext", k)])},
                               factor=0.5j))
    return out


def class3():
    out = []
    for i in (1, 2):          # i = 3 (zero momentum on the triangle): no momentum through any line, scaleless
        j, k = [x for x in (1, 2, 3) if x != i]
        for s in (0, 1):
            seq = [("ext", i), ("int", 1, "A"), ("int", 2, "A")] if s == 0 else [("ext", i), ("int", 2, "A"), ("int", 1, "A")]
            pD = seq.index(("int", 1, "A"))
            pE = seq.index(("int", 2, "A"))
            out.append(Diagram(3, "c3_i%d_s%d" % (i, s), seq,
                               edges={1: (("f", pD), ("g", 0)), 2: (("f", pE), ("g", 0))},
                               gverts={0: ("4", [("edge", 1, "B"), ("edge", 2, "B"), ("ext", j), ("ext", k)])},
                               factor=0.5))
    return out


def class4():
    out = []
    for i in (1, 2, 3):
        others = [x for x in (1, 2, 3) if x != i]
        for (j, k) in (tuple(others), tuple(reversed(others))):
            for s in (0, 1):
                seq = [("ext", i), ("int", 1, "A"), ("int", 2, "A")] if s == 0 else [("ext", i), ("int", 2, "A"), ("int", 1, "A")]
                pD = seq.index(("int", 1, "A"))
                pE = seq.index(("int", 2, "A"))
                out.append(Diagram(4, "c4_i%d_j%d_s%d" % (i, j, s), seq,
                                   edges={1: (("f", pD), ("g", 0)), 3: (("g", 0), ("g", 1)), 2: (("f", pE), ("g", 1))},
                                   gverts={0: ("3", [("edge", 1, "B"), ("ext", j), ("edge", 3, "A")]),
                                           1: ("3", [("edge", 3, "B"), ("ext", k), ("edge", 2, "B")])},
                                   factor=-0.5))
    return out


def oneloop(kin=False):
    out = []
    for perm in itertools.permutations([("ext", 2), ("ext", 3)]):
        seq0 = [("ext", 1)] + list(perm)
        if not kin:
            out.append(Diagram(0, "t_" + "".join(str(v[1]) for v in seq0), seq0, factor=-1))
        else:
            for pos in range(1, 4):
                seq = seq0[:pos] + [("K",)] + seq0[pos:]
                out.append(Diagram(0, "kin_" + "".join(str(v[1]) if v[0] == "ext" else "K" for v in seq), seq,
                                   factor=-1))
    return out


# ------------------------------------------------------------------ colour (numerical SU(3))
def su3_fund():
    lam = np.zeros((8, 3, 3), dtype=complex)
    lam[0][0, 1] = lam[0][1, 0] = 1
    lam[1][0, 1] = -1j; lam[1][1, 0] = 1j
    lam[2][0, 0] = 1; lam[2][1, 1] = -1
    lam[3][0, 2] = lam[3][2, 0] = 1
    lam[4][0, 2] = -1j; lam[4][2, 0] = 1j
    lam[5][1, 2] = lam[5][2, 1] = 1
    lam[6][1, 2] = -1j; lam[6][2, 1] = 1j
    lam[7] = np.diag([1, 1, -2])/np.sqrt(3)
    return lam/2


def sym_rep(T, r):
    """generators on Sym^r(C^3)."""
    n = T.shape[1]
    basis = sorted(set(tuple(sorted(c)) for c in itertools.product(range(n), repeat=r)))
    dim = len(basis)
    # orthonormal symmetric basis vectors in (C^n)^{otimes r}
    vecs = []
    for b in basis:
        v = np.zeros([n]*r, dtype=complex)
        for perm in set(itertools.permutations(b)):
            v[perm] = 1
        v = v.reshape(-1)
        vecs.append(v/np.linalg.norm(v))
    U = np.array(vecs).T            # (n^r, dim)
    out = np.zeros((8, dim, dim), dtype=complex)
    for a in range(8):
        big = np.zeros((n**r, n**r), dtype=complex)
        for s in range(r):
            ops = [np.eye(n)]*r
            ops[s] = T[a]
            m = ops[0]
            for o in ops[1:]:
                m = np.kron(m, o)
            big += m
        out[a] = U.conj().T @ big @ U
    return out


TF = su3_fund()
FABC = np.zeros((8, 8, 8))
for a in range(8):
    for b in range(8):
        for c in range(8):
            FABC[a, b, c] = np.real(-2j*np.trace((TF[a] @ TF[b] - TF[b] @ TF[a]) @ TF[c]))
REPS = {"3": TF, "6": sym_rep(TF, 2), "10": sym_rep(TF, 3)}
C2 = {"3": 4/3, "6": 10/3, "10": 6.0}
CA = 3.0


def dtil(T):
    return 0.5*(np.einsum("aij,bjk,cki->abc", T, T, T) + np.einsum("aij,cjk,bki->abc", T, T, T))


DT = {r: dtil(T) for r, T in REPS.items()}
LET = "pqrstuvwxyz"


def colour_tensor(d, sub, T):
    """C^{a1 a2 a3} for diagram d (sub = colour-term id of a 4g vertex or None)."""
    # adjoint labels: externals a,b,c; edge e -> 'e<n>'
    adj = {}
    def lab(key):
        if key not in adj:
            adj[key] = "ABCDEFGHIJ"[len(adj)]
        return adj[key]
    ext_lab = {1: lab(("ext", 1)), 2: lab(("ext", 2)), 3: lab(("ext", 3))}
    ops, subs = [], []
    # trace
    fl = [LET[i] for i in range(len(d.seq))]
    for i, v in enumerate(d.seq):
        if v[0] == "ext":
            al = ext_lab[v[1]]
        elif v[0] == "int":
            al = lab(("edge", v[1]))
        else:
            continue
        subs.append(al + fl[i] + fl[(i + 1) % len(d.seq)])
        ops.append(T)
    # kinetic insertions carry identity in colour (string closes because K does not consume an index)
    if any(v[0] == "K" for v in d.seq):
        # rebuild with K as identity: contract flavour indices around K
        ops, subs = [], []
        seq = [v for v in d.seq if v[0] != "K"]
        fl = [LET[i] for i in range(len(seq))]
        for i, v in enumerate(seq):
            al = ext_lab[v[1]]
            subs.append(al + fl[i] + fl[(i + 1) % len(seq)])
            ops.append(T)
    for g, (kind, legs) in sorted(d.gverts.items()):
        ls = [ext_lab[l[1]] if l[0] == "ext" else lab(("edge", l[1])) for l in legs]
        if kind == "3":
            subs.append("".join(ls)); ops.append(FABC)
        else:
            e = lab(("4g", g))
            l1, l2, l3, l4 = ls
            pair = {0: ((l1, l2), (l3, l4)), 1: ((l1, l3), (l2, l4)), 2: ((l1, l4), (l2, l3))}[sub]
            subs.append(pair[0][0] + pair[0][1] + e); ops.append(FABC)
            subs.append(pair[1][0] + pair[1][1] + e); ops.append(FABC)
    out = ext_lab[1] + ext_lab[2] + ext_lab[3]
    return np.einsum(",".join(subs) + "->" + out, *ops, optimize=True)


def decompose(d, sub):
    xs, ys, res = {}, {}, 0.0
    for r, T in REPS.items():
        C = colour_tensor(d, sub, T)
        D = DT[r]
        x = np.sum(C*D)/np.sum(D*D)
        y = np.sum(C*FABC)/np.sum(FABC*FABC)
        res = max(res, np.max(np.abs(C - x*D - y*FABC)))
        xs[r], ys[r] = x, y
    M = np.array([[C2["3"], CA], [C2["6"], CA]])
    alpha, beta = np.linalg.solve(M, np.array([xs["3"], xs["6"]]))
    chk = abs(alpha*C2["10"] + beta*CA - xs["10"])
    return alpha, beta, ys["3"], res, chk


# ------------------------------------------------------------------ FORM
def form_numerators(diags, tag):
    """one FORM program, one expression per (diagram, subterm); returns dict name -> Mathematica string."""
    idx4, idxd = set(["m1", "m2", "m3"]), set()
    for d in diags:
        for e, (A, B) in d.edges.items():
            for end, X in (("A", A), ("B", B)):
                (idx4 if X[0] == "f" else idxd).add("%s%d%s" % ("f" if X[0] == "f" else "g", e, end))
    lines = [HDR,
             "Symbols dim,om,X1,X2,X3,X4,X5,kk,kl,ll,kp,lp,pp,KBB,KBLB,LBLB;",
             "Indices %s;" % ",".join(sorted(idx4)),
             ("Indices %s;" % ",".join("%s=dim" % i for i in sorted(idxd))) if idxd else "",
             "Vectors k,l,p,kb,lb;", "Indices mu;"]
    names = []
    for n, d in enumerate(diags):
        for s, (vt, cid) in enumerate(d.subterms):
            nm = "G%dS%d" % (n, s)
            names.append((nm, d, cid))
            lines.append("L %s = %s%s;" % (nm, d.glue, ("*" + vt) if vt else ""))
    lines += ["id k.k = kk;", "id k.l = kl;", "id l.l = ll;", "id k.p = kp;", "id l.p = lp;", "id p.p = pp;",
              "id k(mu?) = kb(mu);", "id l(mu?) = lb(mu);", ".sort"]
    for nm, d, cid in names:
        lines.append("L N%s = %s*%s*g5_(1)*e_(m1,m2,m3,p);" % (nm, nm, d.chain))
    lines += ["trace4,1;", "contract;",
              "id kb.kb = KBB;", "id kb.lb = KBLB;", "id lb.lb = LBLB;", "id kb.p = kp;", "id lb.p = lp;",
              "id p.p = pp;", ".sort"]
    for nm, d, cid in names:
        lines.append("Drop %s;" % nm)
    lines += ["Format Mathematica;", "Format nospaces;", "Print;", ".end"]
    src = os.path.join(WORK, "%s.frm" % tag)
    open(src, "w").write("\n".join(lines) + "\n")
    out = subprocess.run([FORM, "-q", "-l", src], cwd=WORK, capture_output=True, text=True)
    if out.returncode != 0:
        print(out.stdout[-3000:], out.stderr[-3000:])
        raise RuntimeError("FORM failed for %s" % tag)
    txt = out.stdout
    res = {}
    cur = None
    for line in txt.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith("N") and "=" in line and line.split("=")[0].strip() in ("N" + nm for nm, _, _ in names):
            cur = line.split("=")[0].strip()[1:]
            res[cur] = line.split("=", 1)[1]
        elif cur is not None:
            res[cur] += line
    for k in res:
        res[k] = res[k].strip().rstrip(";")
    return names, res


def cplx(z, tol=1e-9):
    z = complex(z)
    from fractions import Fraction
    re_, im_ = Fraction(z.real).limit_denominator(10000), Fraction(z.imag).limit_denominator(10000)
    assert abs(float(re_) - z.real) < tol and abs(float(im_) - z.imag) < tol, z
    s = "(%s/%s)" % (re_.numerator, re_.denominator)
    if im_:
        s = "(%s + I*%s/%s)" % (s, im_.numerator, im_.denominator)
    return s


def main():
    groups = {"one": oneloop(False), "kin": oneloop(True), "c1": class1(), "c2": class2(), "c3": class3(),
              "c4": class4()}
    entries = []
    log = []
    for tag, diags in groups.items():
        for d in diags:
            d.build()
        names, res = form_numerators(diags, tag)
        for nm, d, cid in names:
            if d.cls == 0:
                a, b, yf, r, chk = 1.0, 0.0, 0.0, 0.0, 0.0
                # one loop: colour Tr(T T T) -> dtil coefficient 1 (checked below)
                a3, b3, yf, r, chk = decompose(d, None)
                # for one loop C = dtil + f-part: alpha C2 + beta CA = 1 must hold -> alpha=0? no: x=1 const
                a, b = 1.0, 0.0
                x3 = a3*C2["3"] + b3*CA
                assert abs(x3 - 1) < 1e-9, (d.label, x3)
            else:
                a, b, yf, r, chk = decompose(d, cid)
            assert r < 1e-9 and chk < 1e-9, (d.label, r, chk)
            num = res.get(nm, "0")
            log.append("%-22s sub=%s base=%s alpha=%s beta=%s fpart=%s" % (d.label, cid, d.base, cplx(a), cplx(b), cplx(yf)))
            entries.append("{%d,\"%s\",%s,%s,%s,%s,{%s},%s}" % (d.cls, d.label + ("_w%s" % cid if cid is not None else ""),
                                                             cplx(a), cplx(b), cplx(yf), cplx(d.factor),
                                                             ",".join(map(str, d.base)), num if num else "0"))
    open(os.path.join(WORK, "terms.m"), "w").write("terms7={\n" + ",\n".join(entries) + "};\n")
    print("\n".join(log))
    print("entries:", len(entries))


if __name__ == "__main__":
    main()

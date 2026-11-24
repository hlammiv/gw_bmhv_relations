"""
J13c: QCD graph generator + FORM/Forcer program writer for Larin's singlet-current chain (hep-ph/9302240).

Generates every 1PI graph (no self-loops, no scaleless vacuum pieces) for
   lhs:  <A^a_mu1(Q) J5^mu(0) A^b_mu2(-Q)>   with ONE quark loop (the J5 loop; n_f-independent part)
   rhs:  <A^a_mu1(Q) K^mu(0)  A^b_mu2(-Q)>   with NO quark loop  (n_f-independent part)
at a given loop order, from the vertex multiset, by enumerating all Wick contractions of labelled legs
and grouping them into isomorphism classes; weight of a class = (#contractions)/(order of the vertex
relabelling group) = 1/|Aut| [standard].  Colour: explicit SU(N) tensors, N = 2..6, fitted exactly to
the monomials in C_F, C_A (fit residual asserted to vanish).

Euclidean conventions (identical to calc/trackJ13/gen.py for the abelian part):
  S = psibar Dslash psi + 1/4 F^2 + 1/(2 xi_L) (dA)^2 + dcbar.Dc,  D = d + i g A^a T^a, weight e^{-S}
  F^a = dA - dA + s g f^{abc} A^b A^c with s = -1;  (Dc)^a = dc^a + s g f^{abc} A^b c^c
  quark propagator -i kslash/k^2, quark-gluon vertex -i gamma_al T^a          (g = 1, a^L per L loops)
  gluon propagator (d_ab - eta k_a k_b/k^2)/k^2,  eta = 1 - xi_L = Larin's xi
  ghost propagator 1/k^2, vertex  -i s f^{a b c} p_mu  (a: cbar leg, b: gluon mu, c: c leg; p = momentum
       entering through the cbar leg)
  3-gluon (all momenta k incoming):  i s f^{abc} [d_{al be}(k1-k2)_ga + d_{be ga}(k2-k3)_al + d_{ga al}(k3-k1)_be]
  4-gluon  -[f^{abe}f^{cde}(d_ac d_bd - d_ad d_bc) + f^{ace}f^{bde}(d_ab d_cd - d_ad d_bc)
             + f^{ade}f^{bce}(d_ab d_cd - d_ac d_bd)]
  -1 per quark loop and per ghost loop.
  J5^mu (Larin): e_(mu,a,b,c) g_(a,b,c)   (normalization fixed at LO, as in calc/trackJ13)
  K^mu = 4 eps(A dA + (s/3) g f AAA) (Larin eq. k with g -> s g, so that dK = eps F F in these
       conventions): 2-leg 4 i e_(mu,al,rho,be)(k_be - k_al)_rho,  3-leg 8 s f^{abc} e_(mu,al,be,ga).
"""
import itertools
import json
import os
import subprocess
from fractions import Fraction

import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
FORM = os.path.expanduser("~/opt/form/bin/form")
FORCER = os.path.expanduser("~/opt/src/forcer")
WORK = os.path.join(HERE, "fw")
RES = os.path.join(HERE, "results")
os.makedirs(WORK, exist_ok=True)
os.makedirs(RES, exist_ok=True)
HDR = open(os.path.join(HERE, "form_hdr.txt")).read().strip()
S_SIGN = -1

SLOTS = {"J": ("qi", "qo"), "q": ("qi", "qo", "g"), "G": ("g0", "g1", "g2"), "H": ("cb", "c", "g"),
         "F": ("g0", "g1", "g2", "g3"), "K2": ("g0", "g1"), "K3": ("g0", "g1", "g2"), "A1": ("g",),
         "A2": ("g",)}


def gluon_slots(t):
    return [s for s in SLOTS[t] if s[0] == "g"]


# ----------------------------------------------------------------------------------------- enumeration
def matchings(items):
    if not items:
        yield []
        return
    a = items[0]
    for i in range(1, len(items)):
        rest = items[1:i] + items[i + 1:]
        for m in matchings(rest):
            yield [(a, items[i])] + m


def group_elements(vt):
    """relabelling group: permutations of same-type G/H/F vertices and leg permutations of G, F, K2, K3
    (their Feynman rules are the fully symmetrized ones)."""
    blocks = []
    for t in ("G", "H", "F", "K2", "K3"):
        names = [v for v in vt if vt[v] == t]
        if not names:
            continue
        legperms = [dict(zip(SLOTS[t], p)) for p in itertools.permutations(SLOTS[t])] if t != "H" \
            else [{s: s for s in SLOTS[t]}]
        blocks.append((names, legperms))
    out = []

    def rec(k, cur):
        if k == len(blocks):
            out.append(dict(cur))
            return
        names, legperms = blocks[k]
        for perm in itertools.permutations(names):
            for lps in itertools.product(legperms, repeat=len(names)):
                m = dict(cur)
                for v, w, lp in zip(names, perm, lps):
                    for s in SLOTS[vt[v]]:
                        m[(v, s)] = (w, lp[s])
                rec(k + 1, m)
    rec(0, {})
    return out


def connectivity_ok(vt, edges, ext_at):
    """connected, 1PI, no scaleless pieces. edges: list of (u, v) internal; ext_at: set of vertices
    carrying an external leg."""
    V = [v for v in vt if vt[v] not in ("A1", "A2")]

    def comps(vs, es):
        adj = {v: set() for v in vs}
        for a, b in es:
            if a in adj and b in adj:
                adj[a].add(b)
                adj[b].add(a)
        seen, out = set(), []
        for s in vs:
            if s in seen:
                continue
            c, st = set(), [s]
            while st:
                x = st.pop()
                if x in c:
                    continue
                c.add(x)
                st += list(adj[x] - c)
            seen |= c
            out.append(c)
        return out
    if len(comps(V, edges)) != 1:
        return False
    for k in range(len(edges)):
        if len(comps(V, edges[:k] + edges[k + 1:])) != 1:
            return False
    for v in V:
        rest = [w for w in V if w != v]
        for c in comps(rest, [e for e in edges if v not in e]):
            if not (c & ext_at):
                return False
    return True


def enumerate_graphs(side, nq, nG=0, nH=0, nF=0, K="K2"):
    """side 'lhs' (J5 loop with nq quark-gluon vertices), 'rhs' (operator K = 'K2' or 'K3', nq = 0),
    'se' (gluon self-energy, check) or 'ns' (open quark line through J at q = 0, no external gluons:
    the non-singlet vertex <psi J psibar>, every position of J on the line).
    Returns list of dicts {vt, qseq, line, gl (gluon pairs of legs), gh (ghost pairs), weight}."""
    if side == "ns":
        out = []
        if nq == 0:
            return [{"vt": {"J": "J"}, "qseq": ["J"], "line": True, "gl": [], "gh": [], "weight": "1"}]
        for k in range(1, nq):
            vt = {"J": "J"}
            qs = ["q%d" % i for i in range(1, nq + 1)]
            qseq = qs[:k] + ["J"] + qs[k:]
            for v in qs:
                vt[v] = "q"
            out += _enum(side, vt, qseq, True, nG, nH, nF)
        return out
    vt = {"A1": "A1", "A2": "A2"}
    qseq = []
    if side == "lhs":
        vt["J"] = "J"
        qseq = ["J"] + ["q%d" % i for i in range(1, nq + 1)]
        for v in qseq[1:]:
            vt[v] = "q"
    elif side == "rhs":
        assert nq == 0
        vt["K"] = K
    else:               # 'se': 1PI gluon two-point function (check of the gluon/ghost rules)
        assert nq == 0
    return _enum(side, vt, qseq, False, nG, nH, nF)


def _enum(side, vt, qseq, line, nG, nH, nF):
    vt = dict(vt)
    for t, n in (("G", nG), ("H", nH), ("F", nF)):
        for i in range(1, n + 1):
            vt["%s%d" % (t, i)] = t
    gl_legs = [(v, s) for v in vt for s in gluon_slots(vt[v]) if vt[v] not in ("J",)]
    gl_legs = [l for l in gl_legs if vt[l[0]] != "q" or l[1] == "g"]
    Hs = [v for v in vt if vt[v] == "H"]
    grp = group_elements(vt)
    classes = {}
    qedges = [(qseq[(i + 1) % len(qseq)], qseq[i]) for i in range(len(qseq) - (1 if line else 0))] if qseq else []
    for gperm in itertools.permutations(range(len(Hs))):
        if any(gperm[i] == i for i in range(len(Hs))):
            continue
        # ghost propagator: from H_{gperm[i]} (c leg) to H_i (cbar leg)
        gh = [(Hs[gperm[i]], Hs[i]) for i in range(len(Hs))]
        ncyc = 0
        seen = set()
        for i in range(len(Hs)):
            if i in seen:
                continue
            ncyc += 1
            j = i
            while j not in seen:
                seen.add(j)
                j = gperm[j]
        for m in matchings(gl_legs):
            bad = False
            ext_at = {qseq[0], qseq[-1]} if line else set()
            edges = list(qedges) + list(gh)
            for a, b in m:
                if a[0] == b[0]:
                    bad = True
                    break
                ta, tb = vt[a[0]], vt[b[0]]
                if ta in ("A1", "A2") and tb in ("A1", "A2"):
                    bad = True
                    break
                if ta in ("A1", "A2"):
                    ext_at.add(b[0])
                elif tb in ("A1", "A2"):
                    ext_at.add(a[0])
                else:
                    edges.append((a[0], b[0]))
            if bad or not connectivity_ok(vt, edges, ext_at):
                continue
            best = None
            for g in grp:
                def mp(l):
                    return g.get(l, l)
                key = (tuple(sorted(tuple(sorted((mp(a), mp(b)))) for a, b in m)),
                       tuple(sorted((g.get((u, "c"), (u, "c"))[0], g.get((w, "cb"), (w, "cb"))[0])
                                    for u, w in gh)))
                if best is None or key < best:
                    best = key
            if best not in classes:
                classes[best] = [0, (list(m), list(gh)), ncyc]
            classes[best][0] += 1
    out = []
    for key, (cnt, (m, gh), ncyc) in sorted(classes.items()):
        w = Fraction(cnt, len(grp)) * (-1) ** ncyc * (-1 if side == "lhs" else 1)
        out.append({"vt": vt, "qseq": qseq, "line": line, "gl": [[list(a), list(b)] for a, b in m],
                    "gh": [list(x) for x in gh], "weight": str(w)})
    return out


# ----------------------------------------------------------------------------------------------- colour
def sun(N):
    T = []
    for i in range(N):
        for j in range(i + 1, N):
            M = np.zeros((N, N), complex)
            M[i, j] = M[j, i] = 0.5
            T.append(M)
            M = np.zeros((N, N), complex)
            M[i, j] = -0.5j
            M[j, i] = 0.5j
            T.append(M)
    for k in range(1, N):
        M = np.zeros((N, N), complex)
        for i in range(k):
            M[i, i] = 1
        M[k, k] = -k
        T.append(M / np.sqrt(2 * k * (k + 1)))
    T = np.array(T)
    f = -2j * (np.einsum("aij,bjk,cki->abc", T, T, T) - np.einsum("bij,ajk,cki->abc", T, T, T))
    return T, f.real


_SUN = {}


def colour_numeric(g, N, f4=None):
    """colour factor of graph g in SU(N), divided by the LO colour (T_F (N^2-1) lhs, N^2-1 rhs).
    f4: dict F-vertex -> structure 1/2/3."""
    if N not in _SUN:
        _SUN[N] = sun(N)
    T, f = _SUN[N]
    vt = g["vt"]
    letters = iter("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ")
    lab = {}
    for a, b in g["gl"]:
        a, b = tuple(a), tuple(b)
        if vt[a[0]] in ("A1", "A2") or vt[b[0]] in ("A1", "A2"):
            continue
        x = next(letters)
        lab[a] = lab[b] = x
    xe = next(letters)
    for a, b in g["gl"]:
        a, b = tuple(a), tuple(b)
        if vt[a[0]] in ("A1", "A2"):
            lab[b] = xe
        if vt[b[0]] in ("A1", "A2"):
            lab[a] = xe
    ops, subs = [], []
    # quark loop: trace in qseq order (J = identity)
    qs = g["qseq"]
    if qs:
        qi = [next(letters) for _ in qs]
        for i, v in enumerate(qs):
            if vt[v] == "J":
                ops.append(np.eye(N))
            else:
                ops.append(T)
            nxt = qi[(i + 1) % len(qs)]
            subs.append(qi[i] + nxt if vt[v] == "J" else lab[(v, "g")] + qi[i] + nxt)
    # ghost legs: colour letter per ghost propagator
    for u, w in g["gh"]:      # c leg of u -- cbar leg of w
        x = next(letters)
        lab[(u, "c")] = lab[(w, "cb")] = x
    for v, t in vt.items():
        if t == "G" or t == "K3":
            ops.append(f)
            subs.append("".join(lab[(v, s)] for s in SLOTS[t]))
        elif t == "H":
            ops.append(f)
            subs.append(lab[(v, "cb")] + lab[(v, "g")] + lab[(v, "c")])
        elif t == "K2":
            ops.append(np.eye(N * N - 1))
            subs.append(lab[(v, "g0")] + lab[(v, "g1")])
        elif t == "F":
            s = f4[v]
            l0, l1, l2, l3 = (lab[(v, "g%d" % k)] for k in range(4))
            e = next(letters)
            pair = {1: (l0 + l1, l2 + l3), 2: (l0 + l2, l1 + l3), 3: (l0 + l3, l1 + l2)}[s]
            ops += [f, f]
            subs += [pair[0] + e, pair[1] + e]
    val = np.einsum(",".join(subs) + "->", *ops, optimize="greedy")
    lo = 0.5 * (N * N - 1) if qs else (N * N - 1.0)
    return complex(val) / lo


def colour_exact(g, N, f4=None):
    """exact colour factor (sympy number) in SU(N) divided by the LO colour, by birdtracks:
    f^{abc} = -2i tr([T^a,T^b]T^c), T^a_ij T^a_kl = (1/2)(d_il d_kj - d_ij d_kl/N)  (T_F = 1/2)."""
    vt = g["vt"]
    cnt = itertools.count()
    lab = {}
    par = {}

    def new():
        x = next(cnt)
        par[x] = x
        return x

    def fnd(x):
        while par[x] != x:
            x = par[x]
        return x
    for a, b in g["gl"]:
        a, b = tuple(a), tuple(b)
        if vt[a[0]] in ("A1", "A2") or vt[b[0]] in ("A1", "A2"):
            continue
        lab[a] = lab[b] = new()
    xe = new()
    for a, b in g["gl"]:
        a, b = tuple(a), tuple(b)
        if vt[a[0]] in ("A1", "A2"):
            lab[b] = xe
        if vt[b[0]] in ("A1", "A2"):
            lab[a] = xe
    for u, w in g["gh"]:
        lab[(u, "c")] = lab[(w, "cb")] = new()
    traces = []         # fixed traces (quark loop)
    fs = []             # f^{abc} label triples
    qs = g["qseq"]
    if qs:
        traces.append([lab[(v, "g")] for v in qs if vt[v] != "J"])
    for v, t in vt.items():
        if t in ("G", "K3"):
            fs.append(tuple(lab[(v, s)] for s in SLOTS[t]))
        elif t == "H":
            fs.append((lab[(v, "cb")], lab[(v, "g")], lab[(v, "c")]))
        elif t == "K2":
            par[fnd(lab[(v, "g0")])] = fnd(lab[(v, "g1")])
        elif t == "F":
            l0, l1, l2, l3 = (lab[(v, "g%d" % k)] for k in range(4))
            e = new()
            pr = {1: ((l0, l1), (l2, l3)), 2: ((l0, l2), (l1, l3)), 3: ((l0, l3), (l1, l2))}[f4[v]]
            fs += [pr[0] + (e,), pr[1] + (e,)]
    total = sp.Integer(0)
    for choice in itertools.product((0, 1), repeat=len(fs)):
        coef = sp.Integer(1)
        trs = [list(t) for t in traces]
        for (a, b, c), ch in zip(fs, choice):
            coef *= -2 * sp.I * (1 if ch == 0 else -1)
            trs.append([a, b, c] if ch == 0 else [b, a, c])
        # T nodes
        nodes = []          # (adjoint root, trace id, position)
        for ti, t in enumerate(trs):
            for pi, x in enumerate(t):
                nodes.append((fnd(x), ti, pi))
        byadj = {}
        for k, (x, ti, pi) in enumerate(nodes):
            byadj.setdefault(x, []).append(k)
        pairs = list(byadj.values())
        assert all(len(p) == 2 for p in pairs), pairs
        # fundamental indices: node k has row 2k, col 2k+1; col(k) = row(next in trace)
        succ = {}
        for ti, t in enumerate(trs):
            ks = [k for k, (x, tj, pi) in enumerate(nodes) if tj == ti]
            for i, k in enumerate(ks):
                succ[k] = ks[(i + 1) % len(ks)]
        for terms in itertools.product((0, 1), repeat=len(pairs)):
            p2 = list(range(2 * len(nodes)))

            def f2(x):
                while p2[x] != x:
                    x = p2[x]
                return x

            def un(a, b):
                p2[f2(a)] = f2(b)
            for k in succ:
                un(2 * k + 1, 2 * succ[k])
            c = coef
            for (t1, t2), tt in zip(pairs, terms):
                if tt == 0:
                    un(2 * t1, 2 * t2 + 1)
                    un(2 * t2, 2 * t1 + 1)
                    c *= sp.Rational(1, 2)
                else:
                    un(2 * t1, 2 * t1 + 1)
                    un(2 * t2, 2 * t2 + 1)
                    c *= -sp.Rational(1, 2) / N
            loops = len(set(f2(x) for x in range(2 * len(nodes))))
            total += c * sp.Integer(N) ** loops
        if not nodes:
            used = set(fnd(x) for x in lab.values())
            total = coef * (N * N - 1) ** len(used) * N ** sum(1 for t in trs if not t)
        elif any(not t for t in trs):
            raise ValueError("empty trace next to non-empty ones")
    lo = N if g.get("line") else (sp.Rational(N * N - 1, 2) if qs else sp.Integer(N * N - 1))
    return sp.nsimplify(total / lo)


def colour_poly(g, f4=None, deg=None):
    """exact homogeneous polynomial in cF, cA of degree deg (lhs: L-1, rhs: L)."""
    cF, cA = sp.symbols("cF cA")
    mons = [cF ** i * cA ** (deg - i) for i in range(deg + 1)]
    Ns = list(range(2, 3 + deg + 2))
    rows, vals_ = [], []
    for N in Ns:
        vals = {cF: sp.Rational(N * N - 1, 2 * N), cA: N}
        rows.append([m.subs(vals) for m in mons])
        vals_.append(colour_exact(g, N, f4))
    xs = sp.symbols("x0:%d" % len(mons))
    sol = sp.solve([sum(x * r for x, r in zip(xs, row)) - v for row, v in zip(rows, vals_)], xs, dict=True)
    assert len(sol) == 1 and len(sol[0]) == len(mons), (sol, vals_)
    poly = sum(sol[0][x] * m for x, m in zip(xs, mons))
    return sp.expand(poly)


# ----------------------------------------------------------------------------------------- FORM program
def program(g, tag, depth, deg, proj="e_(mu,mu1,mu2,nuP)*Q(nuP)"):
    vt, qs = g["vt"], g["qseq"]
    edges = {}     # name -> (u, v, kind, legs)
    legidx = {}
    ext_mom = {}
    k = 0
    for a, b in g["gl"]:
        a, b = tuple(a), tuple(b)
        if vt[a[0]] in ("A1", "A2") or vt[b[0]] in ("A1", "A2"):
            e, x = (a, b) if vt[a[0]] in ("A1", "A2") else (b, a)
            legidx[x] = "mu1" if vt[e[0]] == "A1" else "mu2"
            ext_mom[x] = "Q" if vt[e[0]] == "A1" else "-Q"
            continue
        # orientation: through a 2-leg K, one in one out
        if vt[a[0]] == "K2" and a[1] == "g0":
            a, b = b, a
        if vt[b[0]] == "K2" and b[1] == "g1":
            a, b = b, a
        name = "g%d" % k
        k += 1
        edges[name] = (a[0], b[0], "g", (a, b))
        legidx[a] = "i%sa" % name
        legidx[b] = "i%sb" % name
    for i, (u, w) in enumerate(g["gh"]):
        edges["h%d" % i] = (u, w, "h", ((u, "c"), (w, "cb")))
    m = len(qs)
    line = g.get("line", False)
    for i in range(m - (1 if line else 0)):
        edges["f%d" % i] = (qs[(i + 1) % m], qs[i], "f", None)
    # merge through zero-momentum 2-point operator vertices
    par = {e: e for e in edges}

    def fnd(x):
        while par[x] != x:
            x = par[x]
        return x
    for v, t in vt.items():
        if t in ("J", "K2"):
            inc = [e for e, d in edges.items() if d[1] == v]
            out = [e for e, d in edges.items() if d[0] == v]
            if not inc and not out:
                continue
            assert len(inc) == 1 and len(out) == 1, (v, inc, out, g)
            par[fnd(inc[0])] = fnd(out[0])
    cls = {}
    for e in sorted(edges):
        cls.setdefault(fnd(e), []).append(e)
    sym, pw = {}, {}
    for j, r in enumerate(sorted(cls)):
        for e in cls[r]:
            sym[e] = "p%d" % (j + 1)
        pw["p%d" % (j + 1)] = len(cls[r])
    assert len(pw) <= 11

    def inmom(v, slot):
        """momentum entering vertex v through leg slot, as list of (sign, symbol)."""
        if (v, slot) in ext_mom:
            return [(-1 if ext_mom[(v, slot)][0] == "-" else 1, "Q")]
        for e, (u, w, kind, legs) in edges.items():
            if kind == "f":
                continue
            if legs[0] == (v, slot):
                return [(-1, sym[e])]
            if legs[1] == (v, slot):
                return [(1, sym[e])]
        raise KeyError((v, slot))

    def comp(lst, idx, sgn=1):
        return "(" + "".join("%s%s(%s)" % ("+" if s * sgn > 0 else "-", p, idx) for s, p in lst) + ")"

    def lin(*terms):
        out = []
        for c, lst in terms:
            out += [(c * s, p) for s, p in lst]
        return out
    vxs = []
    for v, t in vt.items():
        if t in ("A1", "A2", "J", "K2"):
            continue
        mm = [sym[e] for e, d in edges.items() if d[1] == v] + ["-" + sym[e] for e, d in edges.items() if d[0] == v]
        for s in SLOTS[t]:
            if (v, s) in ext_mom:
                mm.append(ext_mom[(v, s)])
        if line and v == qs[0]:
            mm.append("-Q")
        if line and v == qs[-1]:
            mm.append("Q")
        vxs.append("vx(%s)" % ",".join(mm))
    fac = []
    f4slots = []
    for v, t in vt.items():
        if t == "G":
            i0, i1, i2 = (legidx[(v, s)] for s in SLOTS[t])
            k0, k1, k2 = (inmom(v, s) for s in SLOTS[t])
            fac.append("(%d*i_)*(d_(%s,%s)*%s+d_(%s,%s)*%s+d_(%s,%s)*%s)" % (
                S_SIGN, i0, i1, comp(lin((1, k0), (-1, k1)), i2), i1, i2, comp(lin((1, k1), (-1, k2)), i0),
                i2, i0, comp(lin((1, k2), (-1, k0)), i1)))
        elif t == "H":
            fac.append("(%d*i_)*%s" % (-S_SIGN, comp(inmom(v, "cb"), legidx[(v, "g")])))
        elif t == "F":
            i0, i1, i2, i3 = (legidx[(v, s)] for s in SLOTS[t])
            f4slots.append(v)
            fac.append("(-1)*(CF4%s1*(d_(%s,%s)*d_(%s,%s)-d_(%s,%s)*d_(%s,%s))+CF4%s2*(d_(%s,%s)*d_(%s,%s)-d_(%s,%s)*d_(%s,%s))"
                       "+CF4%s3*(d_(%s,%s)*d_(%s,%s)-d_(%s,%s)*d_(%s,%s)))" % (
                           v, i0, i2, i1, i3, i0, i3, i1, i2, v, i0, i1, i2, i3, i0, i3, i1, i2,
                           v, i0, i1, i2, i3, i0, i2, i1, i3))
        elif t == "K2":
            i0, i1 = legidx[(v, "g0")], legidx[(v, "g1")]
            k0, k1 = inmom(v, "g0"), inmom(v, "g1")
            fac.append("4*i_*e_(mu,%s,rhoK,%s)*%s" % (i0, i1, comp(lin((1, k1), (-1, k0)), "rhoK")))
        elif t == "K3":
            fac.append("(%d)*e_(mu,%s,%s,%s)" % (8 * S_SIGN, *(legidx[(v, s)] for s in SLOTS[t])))
    for e, (u, w, kind, legs) in edges.items():
        if kind == "g":
            p = sym[e]
            fac.append("(d_(%s,%s)-eta*%s(%s)*%s(%s)/%s.%s)" % (legidx[legs[0]], legidx[legs[1]], p,
                                                               legidx[legs[0]], p, legidx[legs[1]], p, p))
    tr = []
    for i, v in enumerate(qs):
        if vt[v] == "J":
            tr.append("g_(1,mu)" if g.get("op") == "V" else "e_(mu,jj1,jj2,jj3)*g_(1,jj1,jj2,jj3)")
        else:
            tr.append("(-i_)*g_(1,%s)" % legidx[(v, "g")])
        if not (line and i == m - 1):
            tr.append("(-i_)*g_(1,%s)" % sym["f%d" % i])
    # colour
    if f4slots:
        assert len(f4slots) == 1
        v = f4slots[0]
        col = {s: colour_poly(g, {v: s}, deg) for s in (1, 2, 3)}
        colstr = "1"
        csub = ["id CF4%s%d = %s;" % (v, s, str(col[s]).replace("**", "^").replace("I", "i_")) for s in (1, 2, 3)]
    else:
        col = colour_poly(g, None, deg)
        colstr = "(%s)" % str(col).replace("**", "^").replace("I", "i_")
        csub = []
    w = Fraction(g["weight"])
    expr = ["(%d/%d)" % (w.numerator, w.denominator), colstr] + tr + fac
    den = ["1/%s.%s^%d" % (p, p, n) for p, n in pw.items()]
    nidx = sorted(set(legidx.values()) - {"mu1", "mu2"})
    out = [HDR, "#include- forcer.h", "S D,eta,cF,cA,PPINV%s;" % "".join(",CF4%s%d" % (v, s) for v in f4slots for s in (1, 2, 3)),
           "Dimension D;", "I mu,mu1,mu2,jj1,jj2,jj3,rhoK,nuP,kk1,kk2,kk3%s;" % "".join("," + x for x in nidx), "S VXDEN;",
           "L PG = %s*%s*VXDEN;" % ("*".join(expr), proj)]
    out += csub
    if qs:
        out.append("tracen,1;")
    out += ["contract;", "id PPINV = 1/Q.Q;", "id D = 4-2*ep;", ".sort"]
    if den or vxs:
        out += ["id VXDEN = %s;" % "*".join(den + vxs), ".sort", "#call Forcer(msbarexpand=%d,keepzeta2)" % depth]
    else:
        out += ["id VXDEN = 1;", "id Q.Q = 1;"]
    out += ["B ep,eta,cF,cA;", ".sort", '#write <%s.res> "PG = (%%E);", PG' % tag, ".end"]
    return "\n".join(out)


def parse(txt):
    txt = txt.replace("\n", "").replace(" ", "").replace("Q.Q", "1")
    rhs = txt.split("=", 1)[1].rstrip(";").replace("^", "**")
    loc = {"ep": sp.Symbol("ep"), "eta": sp.Symbol("eta"), "cF": sp.Symbol("cF"), "cA": sp.Symbol("cA"),
           "z2": sp.pi ** 2 / 6, "z3": sp.zeta(3), "z4": sp.pi ** 4 / 90, "z5": sp.zeta(5),
           "z6": sp.pi ** 6 / 945, "z7": sp.zeta(7), "i_": sp.I}
    return sp.sympify(rhs, locals=loc)


def run(g, tag, depth, deg, keep=False, proj="e_(mu,mu1,mu2,nuP)*Q(nuP)"):
    resf = os.path.join(RES, tag + ".json")
    if os.path.exists(resf):
        d = json.load(open(resf))
        return sp.sympify(d["res"], locals={s: sp.Symbol(s) for s in ("ep", "eta", "cF", "cA")})
    prog = program(g, tag, depth, deg, proj)
    fn = os.path.join(WORK, tag + ".frm")
    open(fn, "w").write(prog)
    r = subprocess.run([FORM, "-q", "-p", FORCER, "-t", WORK, tag + ".frm"], cwd=WORK, capture_output=True,
                       text=True, stdin=subprocess.DEVNULL)
    f = os.path.join(WORK, "%s.res" % tag)
    if not os.path.exists(f):
        raise RuntimeError("FORM failed %s:\n%s" % (tag, (r.stdout + r.stderr)[-3000:]))
    res = sp.expand(parse(open(f).read()))
    os.remove(f)
    if not keep:
        os.remove(fn)
    json.dump({"graph": g, "res": str(res)}, open(resf, "w"))
    return res

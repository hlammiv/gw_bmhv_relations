"""
J13d: QCD graph generator + FORM/Forcer program writer for the full colour structure of Larin's
singlet-current chain (hep-ph/9302240) at a^2: lhs <A J5 A> three loops (all colour: C_F^2, C_F C_A,
C_A^2, C_F n_f, C_A n_f), rhs <A K A> two loops, gluon self-energy two loops (Z_3), and the
quark-state pieces (<psi J5 psibar> pure-singlet, <psi K psibar>).

New with respect to calc/trackJ13c/qcdgen.py (whose Feynman rules, colour code and program writer are
reused, generalized to several fermion chains):
  * graphs are enumerated at VERTEX level (degree-constrained multigraphs: each labelled multigraph
    once) instead of leg-level Wick contractions, and grouped into isomorphism classes by a canonical
    form (colour refinement + permutations inside refined cells).  Weight of a class
        w = sum_{labelled M in class} 1/prod_e m_e!  /  |G|,
    |G| = nG! nH! nF! * m  (m = rotations of an extra quark loop of m vertices; the J loop, the open
    line and the operator are labelled by position), times (-1) per closed quark and ghost loop.
    This is 1/|Aut| of the leg-level graph [standard; checked against the J13c counts].
  * an extra closed quark loop (n_f) and an open quark line (quark states).

Euclidean conventions = calc/trackJ13c/qcdgen.py (D = d + i g A^a T^a, s = -1 sign of the non-abelian
terms, quark propagator -i kslash/k^2, vertex -i gamma T, gluon (d - eta k k/k^2)/k^2 with
eta = Larin's xi, ghost 1/k^2, vertex -i s f p, 3- and 4-gluon vertices as there; Larin's J5 at q = 0;
K = 4 eps(A dA + s/3 g f AAA)).
"""
import itertools
import json
import math
import os
import subprocess
from fractions import Fraction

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
DEG = {"A1": 1, "A2": 1, "J": 0, "q": 1, "G": 3, "H": 1, "F": 4, "K2": 2, "K3": 3}
SLOTS = {"J": (), "q": ("g",), "G": ("g0", "g1", "g2"), "H": ("g",), "F": ("g0", "g1", "g2", "g3"),
         "K2": ("g0", "g1"), "K3": ("g0", "g1", "g2"), "A1": ("g",), "A2": ("g",)}
SYMSLOT = {"G", "F", "K2", "K3"}


# ------------------------------------------------------------------------------------------ enumeration
def multigraphs(names, deg, forbid):
    """all labelled loopless multigraphs with the given degrees (each once), as sorted edge lists."""
    names = list(names)
    rem = [deg[v] for v in names]
    n = len(names)
    out = []

    def rec(edges, last):
        try:
            i = next(k for k in range(n) if rem[k] > 0)
        except StopIteration:
            out.append(list(edges))
            return
        start = last[1] if last is not None and last[0] == i else i + 1
        for j in range(start, n):
            if rem[j] == 0 or (names[i], names[j]) in forbid:
                continue
            rem[i] -= 1
            rem[j] -= 1
            edges.append((i, j))
            rec(edges, (i, j) if rem[i] > 0 else None)
            edges.pop()
            rem[i] += 1
            rem[j] += 1
    if sum(rem) % 2 == 0:
        rec([], None)
    return [[(names[a], names[b]) for a, b in e] for e in out]


def derangement_cycles(n):
    for p in itertools.permutations(range(n)):
        if any(p[i] == i for i in range(n)):
            continue
        seen, nc = set(), 0
        for i in range(n):
            if i in seen:
                continue
            nc += 1
            j = i
            while j not in seen:
                seen.add(j)
                j = p[j]
        yield p, nc


def build_vertices(spec):
    """spec keys: ext 'gg'|'qq'|'se'; op None|'J'|'K2'|'K3'; jloop k (q vertices on a closed J loop) or
    None; line n (q vertices on the open line, 'qq' only); jpos (J position on the open line, 1..n-1)
    or None; yloop m (extra closed quark loop) ; nG, nH, nF."""
    vt, chains, fixed = {}, [], []
    if spec["ext"] in ("gg", "se"):
        vt["A1"] = "A1"
        vt["A2"] = "A2"
        fixed += ["A1", "A2"]
    if spec.get("line") is not None:
        seq = ["l%d" % i for i in range(1, spec["line"] + 1)]
        if spec.get("jpos") is not None:
            seq = seq[:spec["jpos"]] + ["J"] + seq[spec["jpos"]:]
            vt["J"] = "J"
        for v in seq:
            if v != "J":
                vt[v] = "q"
        chains.append((seq, False))
        fixed += seq
    if spec.get("jloop"):
        seq = ["J"] + ["q%d" % i for i in range(1, spec["jloop"] + 1)]
        vt["J"] = "J"
        for v in seq[1:]:
            vt[v] = "q"
        chains.append((seq, True))
        fixed += seq
    if spec.get("op") in ("K2", "K3"):
        vt["K"] = spec["op"]
        fixed.append("K")
    ys = []
    if spec.get("yloop"):
        ys = ["y%d" % i for i in range(1, spec["yloop"] + 1)]
        for v in ys:
            vt[v] = "q"
        chains.append((ys, True))
    mov = {}
    for t, key in (("G", "nG"), ("H", "nH"), ("F", "nF")):
        mov[t] = ["%s%d" % (t, i) for i in range(1, spec.get(key, 0) + 1)]
        for v in mov[t]:
            vt[v] = t
    return vt, chains, fixed, ys, mov


def connectivity_ok(vt, edges, ext_at):
    V = [v for v in vt if vt[v] not in ("A1", "A2")]
    if not V:
        return False
    adj0 = {v: [] for v in V}
    for k, (a, b) in enumerate(edges):
        adj0[a].append((b, k))
        adj0[b].append((a, k))

    def comps(skipv=None, skipe=None):
        seen, out = set(), []
        for s in V:
            if s in seen or s == skipv:
                continue
            c, st = set(), [s]
            while st:
                x = st.pop()
                if x in c:
                    continue
                c.add(x)
                for y, k in adj0[x]:
                    if k != skipe and y != skipv and y not in c:
                        st.append(y)
            seen |= c
            out.append(c)
        return out
    if len(comps()) != 1:
        return False
    for k in range(len(edges)):
        if len(comps(skipe=k)) != 1:
            return False
    for v in V:
        for c in comps(skipv=v):
            if not (c & ext_at):
                return False
    return True


def canon_key(vt, fixed, movable, gedges, ghedges, qedges):
    """canonical form of the multigraph: colour refinement, then all permutations inside the cells of
    movable vertices; key = min over those relabellings."""
    verts = sorted(vt)
    col = {v: ("F:" + v) if v in fixed else ("T:" + vt[v]) for v in verts}
    nb = {v: [] for v in verts}
    for a, b in gedges:
        nb[a].append(("g", b))
        nb[b].append(("g", a))
    for a, b in ghedges:          # c of a -> cbar of b
        nb[a].append(("h>", b))
        nb[b].append(("h<", a))
    for a, b in qedges:
        nb[a].append(("q>", b))
        nb[b].append(("q<", a))
    for _ in range(4):
        sig = {v: (col[v], tuple(sorted((k, col[w]) for k, w in nb[v]))) for v in verts}
        ranks = {s: "%03d" % i for i, s in enumerate(sorted(set(repr(x) for x in sig.values())))}
        new = {v: ranks[repr(sig[v])] for v in verts}
        if len(set(new.values())) == len(set(col.values())):
            col = new
            break
        col = new
    # fixed vertices keep their names (they are unique); movable get cell-ordered labels
    mov = [v for v in verts if v not in fixed]
    cells = {}
    for v in mov:
        cells.setdefault(col[v], []).append(v)
    cell_keys = sorted(cells)
    best = None
    for perms in itertools.product(*[itertools.permutations(cells[c]) for c in cell_keys]):
        lab = {v: v for v in fixed}
        for c, p in zip(cell_keys, perms):
            for i, v in enumerate(p):
                lab[v] = "~%s.%d" % (c, i)
        key = (tuple(sorted(tuple(sorted((lab[a], lab[b]))) for a, b in gedges)),
               tuple(sorted((lab[a], lab[b]) for a, b in ghedges)),
               tuple(sorted((lab[a], lab[b]) for a, b in qedges)),
               tuple((c, len(cells[c]), vt[cells[c][0]]) for c in cell_keys))
        if best is None or key < best:
            best = key
    return best


def enumerate_graphs(spec):
    vt, chains, fixed, ys, mov = build_vertices(spec)
    qedges = []
    for seq, closed in chains:
        n = len(seq)
        for i in range(n - (0 if closed else 1)):
            qedges.append((seq[(i + 1) % n], seq[i]))        # fermion flow seq[i+1] -> seq[i]
    gl_names = [v for v in vt if DEG[vt[v]] > 0]
    forbid = {("A1", "A2"), ("A2", "A1")}
    Hs = mov["H"]
    classes = {}
    ext_line = set()
    for seq, closed in chains:
        if not closed:
            ext_line |= {seq[0], seq[-1]}
    for mg in multigraphs(gl_names, {v: DEG[vt[v]] for v in gl_names}, forbid):
        mult = {}
        for e in mg:
            mult[e] = mult.get(e, 0) + 1
        wgt = Fraction(1, math.prod(math.factorial(m) for m in mult.values()))
        ext_at = set(ext_line)
        inner = []
        for a, b in mg:
            if vt[a] in ("A1", "A2"):
                ext_at.add(b)
            elif vt[b] in ("A1", "A2"):
                ext_at.add(a)
            else:
                inner.append((a, b))
        for gp, ncyc in (derangement_cycles(len(Hs)) if Hs else [((), 0)]):
            gh = [(Hs[gp[i]], Hs[i]) for i in range(len(Hs))]
            edges = inner + gh + [e for e in qedges if e[0] != e[1]]
            if not connectivity_ok(vt, edges, ext_at):
                continue
            key = canon_key(vt, set(fixed) | set(), [v for v in vt if v not in fixed],
                            mg, gh, qedges)
            if key not in classes:
                classes[key] = [Fraction(0), mg, gh, ncyc]
            classes[key][0] += wgt
    grp = math.factorial(len(mov["G"])) * math.factorial(len(Hs)) * math.factorial(len(mov["F"])) * \
        (len(ys) if ys else 1)
    nql = sum(1 for seq, closed in chains if closed)
    out = []
    for key, (acc, mg, gh, ncyc) in sorted(classes.items(), key=lambda kv: repr(kv[0])):
        w = acc / grp * (-1) ** (ncyc + nql)
        # leg-level representative
        nxt = {v: 0 for v in vt}
        gl = []
        for a, b in mg:
            sa, sb = SLOTS[vt[a]][nxt[a]], SLOTS[vt[b]][nxt[b]]
            nxt[a] += 1
            nxt[b] += 1
            gl.append([[a, sa], [b, sb]])
        out.append({"vt": vt, "chains": [[list(s), c] for s, c in chains], "gl": gl,
                    "gh": [list(x) for x in gh], "weight": str(w), "spec": spec})
    return out


# ------------------------------------------------------------------------------------------------ colour
def colour_exact(g, N, f4=None):
    """exact SU(N) colour factor / LO colour (birdtracks, T_F = 1/2), several fermion chains (closed:
    trace; open line: trace / N, i.e. projection on delta_ij)."""
    vt = g["vt"]
    cnt = itertools.count()
    lab, par = {}, {}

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
    traces = []
    for seq, closed in g["chains"]:
        traces.append([lab[(v, "g")] for v in seq if vt[v] == "q"])
    fs = []
    for v, t in vt.items():
        if t in ("G", "K3"):
            fs.append(tuple(lab[(v, s)] for s in SLOTS[t]))
        elif t == "H":
            fs.append((lab[(v, "cb")], lab[(v, "g")], lab[(v, "c")]))
        elif t == "K2":
            par[fnd(lab[(v, "g0")])] = fnd(lab[(v, "g1")])
        elif t == "F":
            l0, l1, l2, l3 = (lab[(v, s)] for s in SLOTS[t])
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
        if any(not t for t in trs):
            # empty trace = N (closed loop without generators); only for the tree of an open line
            nempty = sum(1 for t in trs if not t)
            trs = [t for t in trs if t]
            emptyfac = sp.Integer(N) ** nempty
        else:
            emptyfac = 1
        nodes = []
        for ti, t in enumerate(trs):
            for pi, x in enumerate(t):
                nodes.append((fnd(x), ti, pi))
        if not nodes:
            used = set(fnd(x) for x in lab.values())
            total += coef * emptyfac * (N * N - 1) ** len(used)
            continue
        byadj = {}
        for k, (x, ti, pi) in enumerate(nodes):
            byadj.setdefault(x, []).append(k)
        pairs = list(byadj.values())
        assert all(len(p) == 2 for p in pairs), pairs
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
            c = coef * emptyfac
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
    ext = g["spec"]["ext"]
    if ext == "qq":
        lo = sp.Integer(N)
    elif g["spec"].get("jloop"):
        lo = sp.Rational(N * N - 1, 2)
    else:
        lo = sp.Integer(N * N - 1)
    return sp.nsimplify(total / lo)


def colour_poly(g, deg, f4=None):
    """exact homogeneous polynomial of degree deg in cF, cA (T_F = 1/2 numeric)."""
    cF, cA = sp.symbols("cF cA")
    mons = [cF ** i * cA ** (deg - i) for i in range(deg + 1)]
    Ns = list(range(2, 2 + deg + 3))
    rows, vals_ = [], []
    for N in Ns:
        vals = {cF: sp.Rational(N * N - 1, 2 * N), cA: N}
        rows.append([m.subs(vals) for m in mons])
        vals_.append(colour_exact(g, N, f4))
    xs = sp.symbols("x0:%d" % len(mons))
    sol = sp.solve([sum(x * r for x, r in zip(xs, row)) - v for row, v in zip(rows, vals_)], xs, dict=True)
    assert len(sol) == 1 and len(sol[0]) == len(mons), (sol, vals_, g)
    return sp.expand(sum(sol[0][x] * m for x, m in zip(xs, mons)))


def colour_deg(g, L):
    """degree in (cF, cA) of the normalized colour of an L-loop graph: L-1 for J-loop graphs, L for
    pure-gauge/open-line graphs, minus 1 per extra closed loop carrying an explicit n_f."""
    s = g["spec"]
    d = L - (1 if s.get("jloop") and s["ext"] != "qq" else 0)
    if s.get("yloop"):
        d -= 1
    if s["ext"] == "qq" and s.get("jloop"):
        d -= 1
    return d


def has_nf(g):
    s = g["spec"]
    return bool(s.get("yloop")) or (s["ext"] == "qq" and bool(s.get("jloop")))


# ------------------------------------------------------------------------------------------ FORM program
def program(g, tag, depth, deg, proj):
    vt = g["vt"]
    chains = g["chains"]
    edges = {}
    legidx, ext_mom = {}, {}
    k = 0
    for a, b in g["gl"]:
        a, b = tuple(a), tuple(b)
        if vt[a[0]] in ("A1", "A2") or vt[b[0]] in ("A1", "A2"):
            e, x = (a, b) if vt[a[0]] in ("A1", "A2") else (b, a)
            legidx[x] = "mu1" if vt[e[0]] == "A1" else "mu2"
            ext_mom[x] = "Q" if vt[e[0]] == "A1" else "-Q"
            continue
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
    lineends = {}
    for ci, (seq, closed) in enumerate(chains):
        m = len(seq)
        for i in range(m - (0 if closed else 1)):
            edges["f%d_%d" % (ci, i)] = (seq[(i + 1) % m], seq[i], "f", None)
        if not closed:
            lineends = {"out": seq[0], "in": seq[-1]}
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
        if lineends and v == lineends["out"]:
            mm.append("-Q")
        if lineends and v == lineends["in"]:
            mm.append("Q")
        vxs.append("vx(%s)" % ",".join(mm))
    fac, f4slots = [], []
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
    traces = []
    for ci, (seq, closed) in enumerate(chains):
        L = ci + 1
        traces.append(L)
        m = len(seq)
        for i, v in enumerate(seq):
            if vt[v] == "J":
                tr.append("e_(mu,jj1,jj2,jj3)*g_(%d,jj1,jj2,jj3)" % L)
            else:
                tr.append("(-i_)*g_(%d,%s)" % (L, legidx[(v, "g")]))
            if closed or i < m - 1:
                tr.append("(-i_)*g_(%d,%s)" % (L, sym["f%d_%d" % (ci, i)]))
    if f4slots:
        assert len(f4slots) <= 2
        colstr = "1"
        csub = []
        if len(f4slots) == 1:
            v = f4slots[0]
            for s in (1, 2, 3):
                c = sp.sympify(g["colour"][s - 1]) if "colour" in g else colour_poly(g, deg, {v: s})
                csub.append("id CF4%s%d = %s;" % (v, s, fstr(c)))
        else:
            v1, v2 = f4slots
            for s1 in (1, 2, 3):
                for s2 in (1, 2, 3):
                    c = sp.sympify(g["colour"][3 * (s1 - 1) + s2 - 1]) if "colour" in g else \
                        colour_poly(g, deg, {v1: s1, v2: s2})
                    csub.append("id CF4%s%d*CF4%s%d = %s;" % (v1, s1, v2, s2, fstr(c)))
    else:
        colstr = "(%s)" % fstr(sp.sympify(g["colour"]) if "colour" in g else colour_poly(g, deg))
        csub = []
    w = Fraction(g["weight"])
    expr = ["(%d/%d)" % (w.numerator, w.denominator), colstr] + tr + fac
    den = ["1/%s.%s^%d" % (p, p, n) for p, n in pw.items()]
    nidx = sorted(set(legidx.values()) - {"mu1", "mu2"})
    out = [HDR, "#include- forcer.h",
           "S D,eta,cF,cA,PPINV%s;" % "".join(",CF4%s%d" % (v, s) for v in f4slots for s in (1, 2, 3)),
           "Dimension D;", "I mu,mu1,mu2,jj1,jj2,jj3,rhoK,nuP,kk1,kk2,kk3%s;" % "".join("," + x for x in nidx),
           "S VXDEN;", "L PG = %s*%s*VXDEN;" % ("*".join(expr), proj)]
    out += csub
    for L in traces:
        out.append("tracen,%d;" % L)
    out += ["contract;", "id PPINV = 1/Q.Q;", "id D = 4-2*ep;", ".sort"]
    if den or vxs:
        out += ["id VXDEN = %s;" % "*".join(den + vxs), ".sort", "#call Forcer(msbarexpand=%d,keepzeta2)" % depth]
    else:
        out += ["id VXDEN = 1;", "id Q.Q = 1;"]
    out += ["B ep,eta,cF,cA;", ".sort", '#write <%s.res> "PG = (%%E);", PG' % tag, ".end"]
    return "\n".join(out)


def fstr(x):
    return str(x).replace("**", "^").replace("I", "i_")


def parse(txt):
    txt = txt.replace("\n", "").replace(" ", "").replace("Q.Q", "1")
    rhs = txt.split("=", 1)[1].rstrip(";").replace("^", "**")
    loc = {"ep": sp.Symbol("ep"), "eta": sp.Symbol("eta"), "cF": sp.Symbol("cF"), "cA": sp.Symbol("cA"),
           "z2": sp.pi ** 2 / 6, "z3": sp.zeta(3), "z4": sp.pi ** 4 / 90, "z5": sp.zeta(5),
           "z6": sp.pi ** 6 / 945, "z7": sp.zeta(7), "i_": sp.I}
    return sp.sympify(rhs, locals=loc)


def run_local(prog_text, tag, keep=False):
    fn = os.path.join(WORK, tag + ".frm")
    open(fn, "w").write(prog_text)
    r = subprocess.run([FORM, "-q", "-p", FORCER, "-t", WORK, tag + ".frm"], cwd=WORK, capture_output=True,
                       text=True, stdin=subprocess.DEVNULL)
    f = os.path.join(WORK, "%s.res" % tag)
    if not os.path.exists(f):
        raise RuntimeError("FORM failed %s:\n%s" % (tag, (r.stdout + r.stderr)[-3000:]))
    txt = open(f).read()
    os.remove(f)
    if not keep:
        os.remove(fn)
    return txt

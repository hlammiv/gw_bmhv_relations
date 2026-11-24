"""Referee J13d: own graph generator, Feynman rules, colour and FORM/Forcer driver.
Written from scratch by the referee; imports nothing from calc/track*.

Euclidean, weight e^{-S}, D = d + i g A T (so F^a = dA - dA - g f^{abc} A^b A^c), vertex = -(coefficient in S),
operator insertions = +(coefficient in O).  g = 1; each loop = one power of a (Forcer MSbar measure).
  quark prop      -i p/ /p^2           (p along fermion flow)
  quark vertex    -i gamma_mu T^a
  gluon prop      (d_mn - eta k_m k_n/k^2)/k^2   (eta = Larin's xi; 0 Feynman)
  3-gluon vertex  i f^{a1a2a3} sum_pi sgn(pi) (k_{pi1})_{mu_{pi2}} d_{mu_{pi1} mu_{pi3}}   (k incoming)
  J5 at zero momentum, Larin projector eps_{l r n s} Q_n eps_{s abc}  ->  sum_pi sgn g(v_pi1) g(v_pi2) g(v_pi3),
       v = (mu1, mu2, Q)   [uniform constant (i/6)(D-3)(sign) dropped]
  K_s = 4 eps_{s abc}(A_a d_b A_c - (1/3) f A_a A_b A_c)   (the -1/3 belongs to this sign of g)
       K2 (zero momentum, legs (m1,k),(m2,-k)):  -8 i  Asym(m1, k, m2)
       K3:                                       -8 f^{a1a2a3} Asym(m1, m2, m3)
     Asym(x,y,z) = sum_pi sgn v_pi1(x) v_pi2(y) v_pi3(z)   (same uniform eps-eps replacement as J5)
Graph weights: labelled loopless multigraphs on canonical fermion labels, weight 1/(m_Y nG! prod m_e!),
summed over the orbit of (Y-loop rotations x 3g-vertex permutations); (-1) per closed quark loop.
"""
import itertools, os, subprocess, json, math
from fractions import Fraction
import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
FW = os.path.join(HERE, "fw")
FORM = os.environ.get("RJ_FORM", os.path.expanduser("~/opt/form/bin/form"))
FORCER = os.environ.get("FORMPATH", os.path.expanduser("~/opt/src/forcer"))
_hdr = os.path.join(HERE, "form_hdr.txt")
if not os.path.exists(_hdr):
    _hdr = os.path.join(HERE, "..", "trackM4", "form_hdr.txt")
HDR = open(_hdr).read().strip()
ep, eta, nf, CF, CA = sp.symbols("ep eta nf CF CA")
z2, z3, z4, z5 = sp.symbols("z2 z3 z4 z5")
LOC = dict(ep=ep, eta=eta, z2=z2, z3=z3, z4=z4, z5=z5, I=sp.I)


def psign(p):
    s = 1
    p = list(p)
    for i in range(len(p)):
        for j in range(i + 1, len(p)):
            if p[i] > p[j]:
                s = -s
    return s


# ------------------------------------------------------------------ graphs
def nodes_of(spec):
    """spec: dict(op, nJ, Y (list of loop lengths, at most 1), nG, K (None|'K2'|'K3'))"""
    nd = [("E1", 1), ("E2", 1)]
    nd += [("J%d" % i, 1) for i in range(1, spec["nJ"] + 1)]
    for c, m in enumerate(spec["Y"]):
        nd += [("Y%d_%d" % (c, i), 1) for i in range(1, m + 1)]
    nd += [("G%d" % i, 3) for i in range(1, spec["nG"] + 1)]
    if spec.get("K"):
        nd += [(spec["K"], 2 if spec["K"] == "K2" else 3)]
    return nd


def multigraphs(nd):
    n = len(nd)
    rem = [d for _, d in nd]
    out = []

    def rec(edges):
        u = next((i for i in range(n) if rem[i] > 0), None)
        if u is None:
            out.append(tuple(edges))
            return
        cands = [v for v in range(u + 1, n) if rem[v] > 0]

        def dist(ci, left, acc):
            if left == 0:
                for v, m in acc:
                    rem[v] -= m
                rem[u] -= sum(m for _, m in acc)
                rec(edges + [(u, v) for v, m in acc for _ in range(m)])
                for v, m in acc:
                    rem[v] += m
                rem[u] += sum(m for _, m in acc)
                return
            if ci == len(cands):
                return
            v = cands[ci]
            for m in range(min(left, rem[v]), -1, -1):
                dist(ci + 1, left - m, acc + ([(v, m)] if m else []))
        dist(0, rem[u], [])
    rec([])
    return out


def fermion_edges(spec, nd):
    idx = {nm: i for i, (nm, _) in enumerate(nd)}
    fe = []  # (from, to) using node names; 'op' node
    if spec["op"]:
        k = spec["nJ"]
        seq = ["op"] + ["J%d" % i for i in range(1, k + 1)]
        for a, b in zip(seq, seq[1:] + ["op"]):
            fe.append((a, b))
    for c, m in enumerate(spec["Y"]):
        seq = ["Y%d_%d" % (c, i) for i in range(1, m + 1)]
        for a, b in zip(seq, seq[1:] + seq[:1]):
            fe.append((a, b))
    return fe


def is_1pi(spec, nd, edges):
    names = [nm for nm, _ in nd]
    internal = [nm for nm in names if nm not in ("E1", "E2")] + (["op"] if spec["op"] else [])
    E = []
    for u, v in edges:
        a, b = names[u], names[v]
        if a in ("E1", "E2") and b in ("E1", "E2"):
            return False
        if a in ("E1", "E2") or b in ("E1", "E2"):
            continue
        E.append((a, b))
    E += fermion_edges(spec, nd)
    if not internal:
        return False

    def connected(es):
        adj = {x: set() for x in internal}
        for a, b in es:
            adj[a].add(b); adj[b].add(a)
        seen = {internal[0]}; st = [internal[0]]
        while st:
            x = st.pop()
            for y in adj[x]:
                if y not in seen:
                    seen.add(y); st.append(y)
        return len(seen) == len(internal)
    if not connected(E):
        return False
    for i in range(len(E)):
        if not connected(E[:i] + E[i + 1:]):
            return False
    return True


def loops(spec, nd, edges):
    names = [nm for nm, _ in nd]
    I = sum(1 for u, v in edges if names[u] not in ("E1", "E2") and names[v] not in ("E1", "E2"))
    I += len(fermion_edges(spec, nd))
    V = len(nd) - 2 + (1 if spec["op"] else 0)
    return I - V + 1


def relabellings(spec, nd):
    names = [nm for nm, _ in nd]
    idx = {nm: i for i, nm in enumerate(names)}
    rots = [[]]
    for c, m in enumerate(spec["Y"]):
        rots = [r + [(c, s)] for r in rots for s in range(m)]
    gperm = list(itertools.permutations(range(1, spec["nG"] + 1)))
    maps = []
    for r in rots:
        for gp in gperm:
            mp = list(range(len(names)))
            for c, s in r:
                m = spec["Y"][c]
                for i in range(1, m + 1):
                    mp[idx["Y%d_%d" % (c, i)]] = idx["Y%d_%d" % (c, (i - 1 + s) % m + 1)]
            for i, j in enumerate(gp, start=1):
                mp[idx["G%d" % i]] = idx["G%d" % j]
            maps.append(mp)
    return maps


def canon(edges, maps):
    best = None
    for mp in maps:
        e = tuple(sorted(tuple(sorted((mp[u], mp[v]))) for u, v in edges))
        if best is None or e < best:
            best = e
    return best


def classes(spec, L):
    nd = nodes_of(spec)
    maps = relabellings(spec, nd)
    mY = 1
    for m in spec["Y"]:
        mY *= m
    cl = {}
    for e in multigraphs(nd):
        if not is_1pi(spec, nd, e):
            continue
        if loops(spec, nd, e) != L:
            continue
        w = Fraction(1, mY * math.factorial(spec["nG"]))
        cnt = {}
        for x in e:
            cnt[x] = cnt.get(x, 0) + 1
        for v in cnt.values():
            w /= math.factorial(v)
        c = canon(e, maps)
        if c not in cl:
            cl[c] = [e, Fraction(0)]
        cl[c][1] += w
    return nd, [(rep, w) for rep, w in cl.values()]


# ------------------------------------------------------------------ amplitude
def build(spec, nd, edges, proj=None):
    """returns (numerator string, lines [(sym,power)], vx list, index list, colour description)"""
    names = [nm for nm, _ in nd]
    legs = {nm: [] for nm in names}   # node -> list of (index, incoming momentum string, colour index)
    lines, num, idxs = [], [], ["mu1", "mu2"]
    colour = []   # tensors: ('T', loopid, [adj indices in matrix order]) etc
    cnt = [0]

    def newline():
        cnt[0] += 1
        return "p%d" % cnt[0]

    # gluon edges
    Kname = spec.get("K")
    gl = [(names[u], names[v]) for u, v in edges]
    ext = {}
    internal_g = []
    for a, b in gl:
        if a in ("E1", "E2"):
            ext[b] = ext.get(b, []) + [a]
        elif b in ("E1", "E2"):
            ext[a] = ext.get(a, []) + [b]
        else:
            internal_g.append((a, b))
    for v, es in ext.items():
        for E in es:
            if E == "E1":
                legs[v].append(("mu1", "Q", "ce"))
            else:
                legs[v].append(("mu2", "-Q", "ce"))
    k2legs = []
    for n_e, (a, b) in enumerate(internal_g):
        ia, ib, c = "ia%d" % n_e, "ib%d" % n_e, "c%d" % n_e
        idxs += [ia, ib]
        if Kname == "K2" and b == "K2":
            k2legs.append((a, ia, ib, c))
            continue
        if Kname == "K2" and a == "K2":
            k2legs.append((b, ib, ia, c))
            continue
        p = newline()
        lines.append((p, 1))
        num.append("(d_(%s,%s)-eta*%s(%s)*%s(%s)*%s.%s^-1)" % (ia, ib, p, ia, p, ib, p, p))
        legs[a].append((ia, "-" + p, c))
        legs[b].append((ib, p, c))
    if Kname == "K2":
        if len(k2legs) == 2:
            (u, iu, iku, cu), (v, iv, ikv, cv) = k2legs
            p = newline()
            lines.append((p, 2))
            num.append("(d_(%s,%s)-eta*%s(%s)*%s(%s)*%s.%s^-1)" % (iu, iku, p, iu, p, iku, p, p))
            num.append("(d_(%s,%s)-eta*%s(%s)*%s(%s)*%s.%s^-1)" % (ikv, iv, p, ikv, p, iv, p, p))
            legs[u].append((iu, "-" + p, cu))
            legs[v].append((iv, p, cv))
            num.append("(-8*i_)*%s" % asym(iku, p, ikv, mom=True))
            colour.append(("d", [cu, cv]))
        elif len(k2legs) == 0:   # tree: K2 attached to E1 and E2
            num.append("(-8*i_)*%s" % asym("mu1", "Q", "mu2", mom=True))
            colour.append(("d", ["ce", "ce"]))
        else:
            raise ValueError("K2 with one internal leg")
    # fermion lines
    tr_id = 0
    if spec["op"]:
        tr_id += 1
        k = spec["nJ"]
        f0 = newline(); lines.append((f0, 2))
        fl = [f0] + [newline() for _ in range(1, k)]   # fl[i] : J_i -> J_{i+1} (i>=1), fl[0] : J_k -> op -> J_1
        for p in fl[1:]:
            lines.append((p, 1))
        for i in range(1, k + 1):
            pin = fl[i - 1] if i > 1 else f0
            pout = fl[i] if i < k else f0
            legs["J%d" % i].append((None, "%s,-%s" % (pin, pout), None))
        s = ["(%s)" % op_rule(tr_id), "(-i_)*g_(%d,%s)" % (tr_id, f0)]
        tcol = []
        for i in range(k, 0, -1):
            ix, _, c = [l for l in legs["J%d" % i] if l[0] is not None][0]
            s.append("(-i_)*g_(%d,%s)" % (tr_id, ix)); tcol.append(c)
            s.append("(-i_)*g_(%d,%s)" % (tr_id, fl[i - 1] if i > 1 else f0))
        num.append("(-1)*" + "*".join(s))
        colour.append(("tr", tcol))
    for cyc, m in enumerate(spec["Y"]):
        tr_id += 1
        yl = [newline() for _ in range(m)]   # yl[i-1] : Y_i -> Y_{i+1}
        for p in yl:
            lines.append((p, 1))
        for i in range(1, m + 1):
            pin = yl[i - 2] if i > 1 else yl[m - 1]
            pout = yl[i - 1]
            legs["Y%d_%d" % (cyc, i)].append((None, "%s,-%s" % (pin, pout), None))
        s, tcol = [], []
        for i in range(m, 0, -1):
            ix, _, c = [l for l in legs["Y%d_%d" % (cyc, i)] if l[0] is not None][0]
            s.append("(-i_)*g_(%d,%s)" % (tr_id, ix)); tcol.append(c)
            s.append("(-i_)*g_(%d,%s)" % (tr_id, yl[i - 2] if i > 1 else yl[m - 1]))
        num.append("(-1)*" + "*".join(s))
        colour.append(("tr", tcol))
    # gluon vertices
    for nm in names:
        if nm.startswith("G"):
            L = legs[nm]; assert len(L) == 3
            num.append("(i_)*" + v3([l[0] for l in L], [l[1] for l in L]))
            colour.append(("f", [l[2] for l in L]))
        if nm == "K3":
            L = legs[nm]; assert len(L) == 3
            num.append("(-8)*" + asym(L[0][0], L[1][0], L[2][0]))
            colour.append(("f", [l[2] for l in L]))
    # vx
    vx = []
    for nm in names:
        if nm in ("E1", "E2", "K2"):
            continue
        ms = []
        for l in legs[nm]:
            ms += l[1].split(",")
        if nm.startswith("J") or nm.startswith("Y"):
            pass
        vx.append("vx(%s)" % ",".join(ms))
    if proj:
        num.append(proj)
    return "*".join(num) if num else "1", lines, vx, idxs, colour, tr_id


def asym(x, y, z, mom=False):
    """sum_pi sgn v_pi1(x) v_pi2(y) v_pi3(z), v = (mu1, mu2, Q); y may be a momentum (mom=True)"""
    v = ["mu1", "mu2", "Q"]
    t = []
    for p in itertools.permutations(range(3)):
        a, b, c = [v[i] for i in p]

        def comp(w, ix, ismom):
            if ismom:   # w . ix with ix a momentum string
                if w == "Q":
                    return "Q.%s" % ix
                return "%s(%s)" % (ix, w)
            if w == "Q":
                return "Q(%s)" % ix
            return "d_(%s,%s)" % (w, ix)
        t.append(("+" if psign(p) > 0 else "-") + "%s*%s*%s" % (comp(a, x, False), comp(b, y, mom), comp(c, z, False)))
    return "(" + "".join(t) + ")"


def op_rule(tr):
    v = ["mu1", "mu2", "Q"]
    t = []
    for p in itertools.permutations(range(3)):
        t.append(("+" if psign(p) > 0 else "-") + "g_(%d,%s,%s,%s)" % (tr, v[p[0]], v[p[1]], v[p[2]]))
    return "".join(t)


def mom(k, ix):
    if k.startswith("-"):
        return "(-%s(%s))" % (k[1:], ix)
    return "%s(%s)" % (k, ix)


def v3(I, K):
    t = []
    for p in itertools.permutations(range(3)):
        t.append(("+" if psign(p) > 0 else "-") + "%s*d_(%s,%s)" % (mom(K[p[0]], I[p[1]]), I[p[0]], I[p[2]]))
    return "(" + "".join(t) + ")"


# ------------------------------------------------------------------ colour
def gens(N):
    T = []
    for i in range(N):
        for j in range(i + 1, N):
            m = np.zeros((N, N), complex); m[i, j] = m[j, i] = .5; T.append(m)
            m = np.zeros((N, N), complex); m[i, j] = -.5j; m[j, i] = .5j; T.append(m)
    for k in range(1, N):
        m = np.zeros((N, N), complex); m[:k, :k] = np.eye(k); m[k, k] = -k
        T.append(m / np.sqrt(2 * k * (k + 1)))
    T = np.array(T)
    # f^{abc} = -2 i tr([T^a,T^b] T^c)
    f = -2j * (np.einsum("aij,bjk,cki->abc", T, T, T) - np.einsum("bij,ajk,cki->abc", T, T, T))
    assert np.max(np.abs(f.imag)) < 1e-12
    return T, f.real


_G = {}


def colour_value(colour, N):
    if N not in _G:
        _G[N] = gens(N)
    T, f = _G[N]
    nA = N * N - 1
    letters = {}
    alph = iter("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ")

    def L(c):
        if c not in letters:
            letters[c] = next(alph)
        return letters[c]
    ops, subs = [], []
    for typ, ix in colour:
        if typ == "tr":
            if len(ix) == 0:
                ops.append(np.array(float(N))); subs.append("")
                continue
            fund = [next(alph) for _ in ix]
            for n, c in enumerate(ix):
                ops.append(T); subs.append(L(c) + fund[n] + fund[(n + 1) % len(ix)])
        elif typ == "f":
            ops.append(f); subs.append("".join(L(c) for c in ix))
        elif typ == "d":
            ops.append(np.eye(nA)); subs.append("".join(L(c) for c in ix))
    v = np.einsum(",".join(subs) + "->", *ops, optimize="greedy")
    return complex(v) / nA


def colour_fit(colour, monos):
    """fit Sum_e colour / (N^2-1) to linear combination of monomials in CF, CA (exact rationals)"""
    A, b = [], []
    for N in (2, 3, 4):
        cf, ca = (N * N - 1) / (2 * N), N
        A.append([float(m.subs({CF: cf, CA: ca})) for m in monos])
        b.append(colour_value(colour, N))
    b = np.array(b)
    out = 0
    for part, fac in ((b.real, 1), (b.imag, sp.I)):
        sol, *_ = np.linalg.lstsq(np.array(A), part, rcond=None)
        assert np.max(np.abs(np.array(A) @ sol - part)) < 1e-9, (colour, sol)
        out += fac * sum(sp.Rational(Fraction(x).limit_denominator(1000)) * m for x, m in zip(sol, monos))
    return sp.expand(out)


# ------------------------------------------------------------------ FORM
def form(tag, num, lines, vx, idx, ntr, depth=3):
    os.makedirs(FW, exist_ok=True)
    cache = os.path.join(FW, tag + ".json")
    if os.path.exists(cache):
        return sp.sympify(json.load(open(cache))["v"], locals=LOC)
    vecs = sorted({l for l, _ in lines} | {"Q"})
    o = [HDR, "#include- forcer.h", ("V %s;" % ",".join(v for v in vecs if v != "Q")) if len(vecs) > 1 else "", "S D,eta,nf,VXD;",
         "Dimension D;", "I %s;" % ",".join(idx)]
    o += ["L F = %s*VXD;" % num]
    for t in range(1, ntr + 1):
        o += ["tracen,%d;" % t]
    o += ["contract;", ".sort", "id D = 4-2*ep;", ".sort"]
    if lines:
        den = "*".join("1/%s.%s^%d" % (l, l, p) for l, p in lines)
        o += ["id VXD = %s*%s;" % (den, "*".join(vx)), ".sort", "#call Forcer(msbarexpand=%d,keepzeta2)" % depth]
    else:
        o += ["id VXD = 1;"]
    o += ["id Q.Q = 1;", "B ep,eta,nf;", ".sort", "Format nospaces;", "Format 250;",
          '#write <%s.res> "(%%E)", F' % tag, ".end"]
    open(os.path.join(FW, tag + ".frm"), "w").write("\n".join(o) + "\n")
    r = subprocess.run([FORM, "-p", FORCER, "-q", "-t", FW, tag + ".frm"], cwd=FW, capture_output=True,
                       text=True, stdin=subprocess.DEVNULL)
    fn = os.path.join(FW, tag + ".res")
    if not os.path.exists(fn):
        raise RuntimeError(tag + r.stdout[-3000:] + r.stderr[-2000:])
    t = open(fn).read().replace("\\\n", "").replace("\n", "").replace(" ", "").replace("^", "**").replace("i_", "I")
    v = sp.expand(sp.sympify(t, locals=dict(LOC, nf=sp.Integer(1))))
    os.remove(fn)
    json.dump({"v": str(v)}, open(cache, "w"))
    return v

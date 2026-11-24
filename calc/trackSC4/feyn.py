"""SC4: independent graph generator + Feynman rules + FORM/Forcer emitter for the BM chiral gauge theory
(right-handed fermion, barred gamma^mu P_R gauge vertex, d-dim kinetic term and d-dim Yang-Mills), BMHV and NDR.
Nothing is imported from calc/trackL*/refL*.

Differences in method from trackL7 (Wick-pairing enumeration, fixed kite routing, Fierz colour, Minkowski) and refL7
(hand-written graphs):
  * graphs: topology first (multigraphs with the given degree sequence, canonical form under internal-vertex
    permutations, 1PI), then field assignment by backtracking over edges, then vertex labels (tree / counterterm);
    symmetry factor 1/|Aut| from an explicit automorphism count; sign (-1)^(fermion loops + ghost loops);
  * momenta: two chord edges carry k1, k2, the rest by tree peeling; 2-valent momentum nodes (counterterm insertions,
    zero-momentum external legs) are merged and each graph is passed to Forcer with its own vx() topology;
  * colour: explicit SU(N) generator matrices (numpy), N = 2..5, fitted to C2^i CA^j (S2);
  * Euclidean Feynman rules derived from S_E (weight e^{-S}); vertex rule = -delta^n S;
  * hat moments from hatavg.py (nested-sphere / Dirichlet derivation).

Euclidean action (g stripped, a = g^2/16pi^2 per loop, Forcer MSbar normalization):
  S = psibar dslash psi - i psibar gbar^mu T^a P_R psi G^a_mu + 1/4 F^2 + 1/(2 xi) (dG)^2 + dcbar.(D c) + Rbar (i c^a T^a P_R psi)
  F = dG - dG + f G G;  (D c)^a = d c^a + f^{acb} G^c c^b.
Rules: fermion prop -i qslash/q^2 (q along the arrow), vertex +i gbar^mu T^a; gluon prop [delta-(1-xi)qq/q^2]/q^2;
  3-gluon (all incoming) +i f^{a1a2a3}[d12 (q1-q2)_3 + d23 (q2-q3)_1 + d31 (q3-q1)_2]; 4-gluon from S4 by permutations;
  ghost prop 1/q^2, ghost vertex +i f^{a_out a_g a_in} q_out^mu; Rbar vertex -i T^a P_R.
Functions are ratios to the tree rule (Gamma/Gamma_tree): tree rules  psibar psi: -i pslash; psibar G psi: +i gbar T;
  cbar c: -p^2;  Rbar c psi: -i T.  A counterterm vertex is coefficient x tree rule (adds 'coefficient' to the ratio).
"""
import os, sys, re, itertools, subprocess
from fractions import Fraction as Fr
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
FORM = os.path.expanduser('~/opt/form/bin/form')
FORCER = os.path.expanduser('~/opt/src/forcer')
FW = os.path.join(HERE, 'fw')
HDR = open(os.path.join(HERE, '..', 'trackM4', 'form_hdr.txt')).read()

LEGS = {'F': ('fb', 'f', 'g'), 'Fv': ('fb', 'f', 'g'), '3': ('g', 'g', 'g'), '3c': ('g', 'g', 'g'),
        '3s': ('g', 'g', 'g'), '4': ('g', 'g', 'g', 'g'), 'C': ('cb', 'c', 'g'), 'Cv': ('cb', 'c', 'g'),
        'R': ('src', 'f', 'c'), 'Rv': ('src', 'f', 'c'), 'Fk': ('fb', 'f'), 'Gg': ('g', 'g'), 'Gs': ('g', 'g'),
        'Ck': ('cb', 'c')}
CTP = {'Fv', '3c', 'Cv', 'Rv', 'Fk', 'Gg', 'Ck'}
CTS = {'Gs', '3s'}
BYLEGS = {}
for t, l in LEGS.items():
    BYLEGS.setdefault(tuple(sorted(l)), []).append(t)
ALLOWED = {}
for k in BYLEGS:
    ALLOWED.setdefault(len(k), []).append(k)
EXTLEG = {'ei': 'f', 'eo': 'fb', 'eg': 'g', 'eh': 'g', 'ek': 'g', 'ci': 'c', 'co': 'cb', 'eR': 'src'}
EXTLAB = {'eo': 'O', 'ei': 'I', 'eg': 'X', 'eh': 'Y', 'ek': 'Z', 'ci': 'U', 'co': 'Y', 'eR': 'R'}


# ------------------------------------------------------------------ topologies
def topologies(E, degs):
    """multigraphs: nodes 0..E-1 external (degree 1), E.. internal with degrees degs (sorted); no self loops,
    no external-external edges; connected; 1PI (no internal bridge).  Returns canonical edge lists."""
    V = len(degs)
    N = E + V
    seen = set()
    out = []
    perms = []
    groups = {}
    for i, d in enumerate(degs):
        groups.setdefault(d, []).append(E + i)
    gl = list(groups.values())
    for combo in itertools.product(*[itertools.permutations(g) for g in gl]):
        mp = list(range(N))
        for g, pm in zip(gl, combo):
            for x, y in zip(g, pm):
                mp[x] = y
        perms.append(mp)

    def canon(edges):
        best = None
        for mp in perms:
            t = tuple(sorted(tuple(sorted((mp[u], mp[v]))) for u, v in edges))
            if best is None or t < best:
                best = t
        return best

    rem0 = list(degs)

    def attach_ext(j, rem, edges):
        if j == E:
            fill(E, E + 1, rem, edges)
            return
        for i in range(V):
            if rem[i] > 0:
                rem[i] -= 1
                edges.append((j, E + i))
                attach_ext(j + 1, rem, edges)
                edges.pop()
                rem[i] += 1

    pairs = [(i, j) for i in range(V) for j in range(i + 1, V)]

    def fill(_a, _b, rem, edges, k=0):
        if k == len(pairs):
            if any(rem):
                return
            c = canon(edges)
            if c in seen:
                return
            if not connected(N, c) or not onepi(N, E, c):
                return
            seen.add(c)
            out.append(list(c))
            return
        i, j = pairs[k]
        # remaining pairs involving i after this one: if i is the last chance, force
        mx = min(rem[i], rem[j])
        for mlt in range(mx + 1):
            rem[i] -= mlt
            rem[j] -= mlt
            # prune: node i has no later pairs with index > j? pairs ordered by i then j: after the last j for i
            ok = True
            if j == V - 1 and rem[i] != 0:
                ok = False
            if ok:
                for _ in range(mlt):
                    edges.append((E + i, E + j))
                fill(_a, _b, rem, edges, k + 1)
                for _ in range(mlt):
                    edges.pop()
            rem[i] += mlt
            rem[j] += mlt

    attach_ext(0, rem0, [])
    return out


def connected(N, edges, skip=None, drop_node=None):
    adj = {i: set() for i in range(N) if i != drop_node}
    for k, (u, v) in enumerate(edges):
        if k == skip or u == drop_node or v == drop_node:
            continue
        adj[u].add(v)
        adj[v].add(u)
    start = next(iter(adj))
    seen = {start}
    st = [start]
    while st:
        x = st.pop()
        for y in adj[x]:
            if y not in seen:
                seen.add(y)
                st.append(y)
    return len(seen) == len(adj)


def onepi(N, E, edges):
    for k, (u, v) in enumerate(edges):
        if u < E or v < E:
            continue
        if not connected(N, edges, skip=k):
            return False
    return True


# ------------------------------------------------------------------ field graphs
class Graph:
    pass


def field_graphs(ext, L, nct, cls):
    """all labelled field graphs for external list ext (names from EXTLEG), L loops, nct counterterm vertices.
    cls 'P': no closed fermion loop, counterterms from CTP; 'S': one closed fermion loop and no counterterm, or no
    fermion loop and one counterterm from CTS."""
    E = len(ext)
    target = 2 * L - 2 + E
    res = []
    seenc = set()
    for n4 in range(0, target // 2 + 1):
        n3 = target - 2 * n4
        for n2 in range(0, nct + 1):
            degs = [2] * n2 + [3] * n3 + [4] * n4
            for top in topologies(E, degs):
                for g in assign_fields(ext, degs, top):
                    for lab in labellings(g, nct, cls):
                        key, aut = canon_field(lab)
                        if key in seenc:
                            continue
                        seenc.add(key)
                        lab.aut = aut
                        if not good_class(lab, cls):
                            continue
                        res.append(lab)
    return res


def assign_fields(ext, degs, top):
    E = len(ext)
    V = len(degs)
    nodes_deg = {E + i: d for i, d in enumerate(degs)}
    edges = []           # (tail, head, kind)
    counts = {v: [] for v in nodes_deg}
    fixed = []
    internal = []
    for (u, v) in top:
        if u < E:
            fixed.append((u, v))
        else:
            internal.append((u, v))
    for (u, v) in fixed:
        lk = EXTLEG[ext[u]]
        counts[v].append(lk)
        if lk == 'f':
            edges.append((u, v, 'f'))
        elif lk == 'fb':
            edges.append((v, u, 'f'))
        elif lk == 'c':
            edges.append((u, v, 'c'))
        elif lk == 'cb':
            edges.append((v, u, 'c'))
        elif lk == 'src':
            edges.append((u, v, 's'))
        else:
            edges.append((u, v, 'g'))

    def feasible(v):
        c = sorted(counts[v])
        for al in ALLOWED.get(nodes_deg[v], []):
            # c must be a sub-multiset of al
            rest = list(al)
            ok = True
            for x in c:
                if x in rest:
                    rest.remove(x)
                else:
                    ok = False
                    break
            if ok:
                return True
        return False

    for v in nodes_deg:
        if not feasible(v):
            return []
    out = []
    opts = [('g', 'g', 'g'), ('f', 'fb', 'f'), ('f', 'f', 'fb'), ('c', 'cb', 'c'), ('c', 'c', 'cb')]

    def rec(k):
        if k == len(internal):
            for v in nodes_deg:
                if tuple(sorted(counts[v])) not in BYLEGS:
                    return
            out.append(list(edges))
            return
        u, v = internal[k]
        for kind, lu, lv in opts:
            counts[u].append(lu)
            counts[v].append(lv)
            if feasible(u) and feasible(v):
                if kind == 'g':
                    edges.append((u, v, 'g'))
                elif lu in ('fb', 'cb'):
                    edges.append((u, v, kind))
                else:
                    edges.append((v, u, kind))
                rec(k + 1)
                edges.pop()
            counts[u].pop()
            counts[v].pop()

    rec(0)
    gs = []
    for ed in out:
        g = Graph()
        g.ext = list(ext)
        g.E = E
        g.nodes = list(nodes_deg)
        g.edges = ed
        legs = {v: [] for v in g.nodes}
        for (t, h, k) in ed:
            if k == 'g':
                if t in legs:
                    legs[t].append('g')
                if h in legs:
                    legs[h].append('g')
            elif k == 'f':
                if t in legs:
                    legs[t].append('fb')
                if h in legs:
                    legs[h].append('f')
            elif k == 'c':
                if t in legs:
                    legs[t].append('cb')
                if h in legs:
                    legs[h].append('c')
            else:
                legs[h].append('src')
        g.legkinds = {v: tuple(sorted(l)) for v, l in legs.items()}
        gs.append(g)
    return gs


def labellings(g, nct, cls):
    cands = [BYLEGS[g.legkinds[v]] for v in g.nodes]
    ctset = CTP if cls == 'P' else CTS
    out = []
    for choice in itertools.product(*cands):
        cts = [t for t in choice if t in CTP or t in CTS]
        if len(cts) != nct or any(t not in ctset for t in cts):
            continue
        h = Graph()
        h.__dict__.update(g.__dict__)
        h.type = dict(zip(g.nodes, choice))
        out.append(h)
    return out


def canon_field(g):
    """canonical key under relabellings of the internal nodes (type blocks in sorted type order); |Aut| =
    #(relabellings giving the same edge multiset) x prod(multiplicity!) of identical parallel edges"""
    groups = {}
    for v in g.nodes:
        groups.setdefault(g.type[v], []).append(v)
    types = sorted(groups)
    blocks = []
    nxt = g.E
    for t in types:
        blocks.append((groups[t], list(range(nxt, nxt + len(groups[t])))))
        nxt += len(groups[t])

    def mapped(mp):
        t_ = []
        for (u, v, k) in g.edges:
            a, b = mp.get(u, u), mp.get(v, v)
            if k == 'g':
                a, b = min(a, b), max(a, b)
            t_.append((a, b, k))
        return tuple(sorted(t_))
    keys = []
    for combo in itertools.product(*[itertools.permutations(tg) for _, tg in blocks]):
        mp = {}
        for (src, _), pm in zip(blocks, combo):
            for a, b in zip(src, pm):
                mp[a] = b
        keys.append(mapped(mp))
    best = min(keys)
    cnt = keys.count(keys[0])
    mult = {}
    for e in keys[0]:
        mult[e] = mult.get(e, 0) + 1
    fac = 1
    for e, k in mult.items():
        for j in range(2, k + 1):
            fac *= j
    return (tuple(g.ext), tuple(types), tuple(len(groups[t]) for t in types), best), cnt * fac


def fermion_line(g):
    """open line, list of nodes from the psibar end (eo or R vertex) to the psi end (ei)"""
    nxt = {}      # node -> node behind it along the line (following against the arrow): f-edge (t -> h): h's predecessor t
    for (t, h, k) in g.edges:
        if k == 'f':
            nxt[h] = t
    start = None
    for (t, h, k) in g.edges:
        if k == 'f' and g.ext[h] == 'eo' if h < g.E else False:
            start = t
    if start is None:
        for v in g.nodes:
            if g.type[v] in ('R', 'Rv'):
                start = v
    if start is None:
        return []
    line = [start]
    cur = start
    while True:
        prv = nxt.get(cur)
        if prv is None:
            return None
        if prv < g.E:
            return line
        line.append(prv)
        cur = prv
        if len(line) > 30:
            return None


def fermion_loops(g):
    online = set(fermion_line(g) or [])
    nxt = {}
    for (t, h, k) in g.edges:
        if k == 'f':
            nxt[h] = t
    loops = []
    seen = set()
    for v in g.nodes:
        if v in online or v in seen or 'f' not in g.legkinds[v]:
            continue
        cyc = [v]
        cur = nxt[v]
        while cur != v:
            if cur < g.E or cur in online:
                return None
            cyc.append(cur)
            cur = nxt[cur]
        seen.update(cyc)
        loops.append(cyc)
    return loops


def ghost_loops(g):
    nxt = {}
    for (t, h, k) in g.edges:
        if k == 'c':
            nxt[t] = h
    n = 0
    seen = set()
    for v in g.nodes:
        if v in seen or v not in nxt:
            continue
        cyc = [v]
        cur = nxt[v]
        while cur != v and cur >= g.E and cur in nxt and cur not in cyc:
            cyc.append(cur)
            cur = nxt[cur]
        if cur == v:
            n += 1
            seen.update(cyc)
    return n


def good_class(g, cls):
    hasf = any(x in ('ei', 'eo') for x in g.ext)
    line = fermion_line(g) if hasf or 'eR' in g.ext else []
    if line is None:
        return False
    loops = fermion_loops(g)
    if loops is None:
        return False
    nct = sum(1 for v in g.nodes if g.type[v] in CTP or g.type[v] in CTS)
    if cls == 'P':
        return len(loops) == 0
    if nct == 0:
        return len(loops) == 1 and all(g.type[v] == 'F' for v in loops[0])
    return len(loops) == 0


# ------------------------------------------------------------------ momenta
def vadd(*vs):
    out = {}
    for v in vs:
        for k, c in v.items():
            out[k] = out.get(k, 0) + c
    return {k: c for k, c in out.items() if c != 0}


def vneg(v):
    return {k: -c for k, c in v.items()}


def route(g, extmom, L):
    """extmom: external name -> momentum flowing INTO the graph through that external.  Edge momentum flows
    tail -> head.  Chords carry k1 (, k2)."""
    mom = {}
    for i, (t, h, k) in enumerate(g.edges):
        if t < g.E:
            mom[i] = dict(extmom[g.ext[t]])
        elif h < g.E:
            mom[i] = vneg(extmom[g.ext[h]])
    ie = [i for i in range(len(g.edges)) if i not in mom]
    for chords in itertools.combinations(ie, L):
        tree = [g.edges[i] for i in ie if i not in chords]
        if len(tree) != len(g.nodes) - 1:
            continue
        # spanning tree check
        idx = {v: j for j, v in enumerate(g.nodes)}
        if not connected(len(g.nodes), [(idx[t], idx[h]) for (t, h, k) in tree]):
            continue
        m = dict(mom)
        for c, kk in zip(chords, ['k1', 'k2'][:L]):
            m[c] = {kk: 1}
        while len(m) < len(g.edges):
            prog = False
            for v in g.nodes:
                unk = [i for i, (t, h, k) in enumerate(g.edges) if i not in m and v in (t, h)]
                if len(unk) != 1:
                    continue
                tot = {}
                for i, (t, h, k) in enumerate(g.edges):
                    if i in m:
                        if h == v:
                            tot = vadd(tot, m[i])
                        if t == v:
                            tot = vadd(tot, vneg(m[i]))
                u = unk[0]
                m[u] = tot if g.edges[u][0] == v else vneg(tot)
                prog = True
                break
            if not prog:
                break
        if len(m) < len(g.edges):
            continue
        for v in g.nodes:
            tot = {}
            for i, (t, h, k) in enumerate(g.edges):
                if h == v:
                    tot = vadd(tot, m[i])
                if t == v:
                    tot = vadd(tot, vneg(m[i]))
            assert tot == {}, (v, tot)
        return m
    raise RuntimeError('no routing')


def ext_in(g, mom, i):
    """momentum flowing into the graph through external edge i"""
    t, h, k = g.edges[i]
    return mom[i] if t < g.E else vneg(mom[i])


def reduce_lines(g, mom):
    """merge internal edges into momentum lines through 2-valent momentum nodes.  Returns (lid, lmom, lend, vx)
    or None if the integral is scaleless."""
    ie = [i for i, (t, h, k) in enumerate(g.edges) if t >= g.E and h >= g.E]
    pin = pout = None
    deg = {v: 0 for v in g.nodes}
    for i, (t, h, k) in enumerate(g.edges):
        if t < g.E or h < g.E:
            q = ext_in(g, mom, i)
            v = h if t < g.E else t
            if q == {'p': 1}:
                pin = v
                deg[v] += 1
            elif q == {'p': -1}:
                pout = v
                deg[v] += 1
            else:
                assert q == {}, q
    assert pin is not None and pout is not None
    if pin == pout:
        return None
    for i in ie:
        t, h, k = g.edges[i]
        deg[t] += 1
        deg[h] += 1
    used = set()
    lid, lmom, lend = {}, [], []
    for start in g.nodes:
        if deg[start] == 2:
            continue
        for e0 in ie:
            if e0 in used or start not in g.edges[e0][:2]:
                continue
            # walk the chain
            cur, e, q = start, e0, None
            chain = []
            while True:
                t, h, k = g.edges[e]
                mt = mom[e] if t == cur else vneg(mom[e])
                if q is None:
                    q = mt
                assert mt == q, 'line momentum mismatch'
                chain.append(e)
                used.add(e)
                nxt = h if t == cur else t
                if t == h:
                    return None
                cur = nxt
                if deg[cur] != 2:
                    break
                nx = [x for x in ie if x not in used and cur in g.edges[x][:2]]
                if not nx:
                    return None
                e = nx[0]
            if cur == start:
                return None
            for x in chain:
                lid[x] = len(lmom)
            lmom.append(q)
            lend.append((start, cur))
    assert len(used) == len(ie)
    vnodes = [v for v in g.nodes if deg[v] >= 3]
    idx = {v: j for j, v in enumerate(vnodes)}
    ced = [(idx[a], idx[b]) for a, b in lend] + [(idx[pin], idx[pout])]
    if len(vnodes) > 2:
        for v in range(len(vnodes)):
            if not connected(len(vnodes), ced, drop_node=v):
                return None
    vx = []
    for v in vnodes:
        args = []
        if v == pin:
            args.append('Q')
        if v == pout:
            args.append('-Q')
        for n_, (a, b) in enumerate(lend):
            if b == v:
                args.append('p%d' % (n_ + 1))
            if a == v:
                args.append('-p%d' % (n_ + 1))
        vx.append('vx(%s)' % ','.join(args))
    return lid, lmom, lend, '*'.join(vx)


# ------------------------------------------------------------------ colour (explicit SU(N))
_gen = {}


def sun(N):
    if N in _gen:
        return _gen[N]
    T = []
    for j in range(N):
        for k in range(j + 1, N):
            M = np.zeros((N, N), complex); M[j, k] = M[k, j] = 0.5; T.append(M)
            M = np.zeros((N, N), complex); M[j, k] = -0.5j; M[k, j] = 0.5j; T.append(M)
    for l in range(1, N):
        M = np.zeros((N, N), complex)
        for j in range(l):
            M[j, j] = 1
        M[l, l] = -l
        T.append(M / np.sqrt(2 * l * (l + 1)))
    T = np.array(T)
    f = -2j * (np.einsum('aij,bjk,cki->abc', T, T, T) - np.einsum('bij,ajk,cki->abc', T, T, T))
    assert np.allclose(f.imag, 0)
    _gen[N] = (T, f.real)
    return _gen[N]


def rationalize(x, tol=1e-9):
    out = []
    for part in (x.real, x.imag):
        fr = Fr(part).limit_denominator(100000)
        assert abs(float(fr) - part) < tol, ('colour not rational', x)
        out.append(fr)
    return tuple(out)


# ------------------------------------------------------------------ helpers for FORM strings
def cs(c):
    c = Fr(c)
    return '(%d)' % c.numerator if c.denominator == 1 else '(%d/%d)' % (c.numerator, c.denominator)


FULL = {'k1': 'k1', 'k2': 'k2', 'p': 'p'}
HAT = {'k1': 'h1', 'k2': 'h2', 'p': 'hp'}
BARV = {'k1': 'K1', 'k2': 'K2', 'p': 'PB'}


def vstr(q, idx, names=FULL):
    if not q:
        return '0'
    return '(' + '+'.join('%s*%s(%s)' % (cs(c), names[k], idx) for k, c in sorted(q.items())) + ')'


def vdot(a, b, names=FULL):
    t = ['%s*%s.%s' % (cs(ca * cb), names[ka], names[kb]) for ka, ca in a.items() for kb, cb in b.items()]
    return '(' + '+'.join(t) + ')' if t else '0'


def slash(q, line, bm):
    """slashed momentum on Dirac line `line` (FG / FL): BMHV barred via the 4-dim vectors"""
    if not q:
        return '0'
    nm = BARV if bm else FULL
    return '(' + '+'.join('%s*%s(%s)' % (cs(c), line, nm[k]) for k, c in sorted(q.items())) + ')'


# ------------------------------------------------------------------ counterterm coefficients (units a; cC2, cCA, cS2
# stand for the colour factor of the counterterm).  Singular parts are checked against this code's own one-loop poles
# (ctcheck.py); finite parts are BM 2004.14398's choices (checked: Ward / ST identity, transversality).
KAPPA_GS = 1          # normalization of the S2 GG counterterm structure (fixed by ctcheck.py)


def ct_coeff(t, bm):
    if t == 'Fk':
        return '(cC2*(-xi*epi%s))' % ('+5/6+xi/6' if bm else '')
    if t == 'Fv':
        return '(cC2*(-xi*epi)+cCA*(-3/4-xi/4)*epi)'
    if t == 'Gg':
        return '(cCA*(13/6-xi/2)*epi)'
    if t == '3c':
        return '(cCA*(17/12-3/4*xi)*epi)'
    if t == 'Ck':
        return '(cCA*(3/4-xi/4)*epi)'
    if t == 'Cv':
        return '(cCA*(-xi/2)*epi)'
    if t == 'Rv':
        return '(cCA*(-xi/2*epi%s))' % ('-xi/4' if bm else '')
    if t == '3s':
        return '(cS2*((-2/3)*epi%s))' % ('+1/6' if bm else '')
    raise ValueError(t)


OPTS = {'no_ev': False, 'sw': False}        # sensitivity switches (evanescent S2 ct off; SW convention)


# ------------------------------------------------------------------ build one graph
class Built:
    pass


def incident(g, v):
    return [i for i, (t, h, k) in enumerate(g.edges) if v in (t, h)]


def four_gluon_terms(ix, labs):
    """-delta^4 S4, S4 = 1/4 f^{abe} f^{cde} G^a_mu G^b_nu G^c_mu G^d_nu: list of (colour pairs, sign, lorentz)"""
    acc = {}
    for sg in itertools.permutations(range(4)):
        A, B, C, Dd = sg
        # colour f^{A B e} f^{C D e}, lorentz d(A,C) d(B,D), coefficient -1/4
        sign = 1
        p1, p2 = (A, B), (C, Dd)
        if p1[0] > p1[1]:
            p1 = (p1[1], p1[0]); sign = -sign
        if p2[0] > p2[1]:
            p2 = (p2[1], p2[0]); sign = -sign
        if p1 > p2:
            p1, p2 = p2, p1
        key = (p1, p2)
        lor = tuple(sorted([tuple(sorted((A, C))), tuple(sorted((B, Dd)))]))
        acc.setdefault(key, {})
        acc[key][lor] = acc[key].get(lor, 0) + Fr(-sign, 4)
    out = []
    for key, d in sorted(acc.items()):
        terms = ['%s*d_(%s,%s)*d_(%s,%s)' % (cs(c), ix[l[0][0]], ix[l[0][1]], ix[l[1][0]], ix[l[1][1]])
                 for l, c in sorted(d.items()) if c != 0]
        out.append((key, '(' + '+'.join(terms) + ')'))
    return out


def build(g, extmom, L, bm, func):
    """returns Built: .terms = list of (colour tensor spec, FORM numerator without projector), .den mapping etc."""
    mom = route(g, extmom, L)
    red = reduce_lines(g, mom)
    if red is None:
        return None
    lid, lmom, lend, vx = red
    cnt = [0]

    def new(pref):
        cnt[0] += 1
        return '%s%d' % (pref, cnt[0])
    # gauge indices at gluon-edge ends
    gix = {}
    for i, (t, h, k) in enumerate(g.edges):
        if k != 'g':
            continue
        for end in (t, h):
            if end >= g.E:
                gix[(i, end)] = new('zi')
    # colour labels
    lab = {}
    for i, (t, h, k) in enumerate(g.edges):
        lab[i] = 'c%d' % i
        if t < g.E or h < g.E:
            nm = g.ext[t] if t < g.E else g.ext[h]
            lab[i] = EXTLAB[nm]
    fac = []
    for i, (t, h, k) in enumerate(g.edges):
        if t < g.E or h < g.E:
            continue
        dn = 'den%d' % (lid[i] + 1)
        q = mom[i]
        if k == 'g':
            it, ih = gix[(i, t)], gix[(i, h)]
            fac.append('(d_(%s,%s)-(1-xi)*%s*%s*%s)*%s' % (it, ih, vstr(q, it), vstr(q, ih), dn, dn))
        elif k == 'c':
            fac.append(dn)
    col = []          # list of (tensor name, labels)
    multi = None      # four-gluon: list of (colour extra, lorentz)
    for v in g.nodes:
        ty = g.type[v]
        inc = incident(g, v)
        if ty in ('3', '3c', '3s'):
            es = [i for i in inc if g.edges[i][2] == 'g']
            ixs = [gix[(i, v)] for i in es]
            qs = [mom[i] if g.edges[i][1] == v else vneg(mom[i]) for i in es]
            col.append(('f', [lab[i] for i in es]))
            if ty == '3s' and bm:
                gb = lambda x, y: '(d_(%s,%s)-gh(%s,%s))' % (x, y, x, y)
                qb = lambda q, x: '(%s-%s)' % (vstr(q, x), vstr(q, x, HAT))
            else:
                gb = lambda x, y: 'd_(%s,%s)' % (x, y)
                qb = lambda q, x: vstr(q, x)
            fac.append('i_*(%s*%s+%s*%s+%s*%s)' % (
                gb(ixs[0], ixs[1]), qb(vadd(qs[0], vneg(qs[1])), ixs[2]),
                gb(ixs[1], ixs[2]), qb(vadd(qs[1], vneg(qs[2])), ixs[0]),
                gb(ixs[2], ixs[0]), qb(vadd(qs[2], vneg(qs[0])), ixs[1])))
            if ty != '3':
                fac.append(ct_coeff(ty, bm))
        elif ty == '4':
            es = [i for i in inc if g.edges[i][2] == 'g']
            ixs = [gix[(i, v)] for i in es]
            labs = [lab[i] for i in es]
            e4 = 'q%d' % v
            multi = [(('ff', [labs[p1[0]], labs[p1[1]], e4, labs[p2[0]], labs[p2[1]]]), lor)
                     for (p1, p2), lor in four_gluon_terms(ixs, labs)]
        elif ty in ('C', 'Cv'):
            ecb = [i for i in inc if g.edges[i][2] == 'c' and g.edges[i][0] == v][0]
            ec = [i for i in inc if g.edges[i][2] == 'c' and g.edges[i][1] == v][0]
            eg = [i for i in inc if g.edges[i][2] == 'g'][0]
            col.append(('f', [lab[ecb], lab[eg], lab[ec]]))
            fac.append('i_*%s' % vstr(mom[ecb], gix[(eg, v)]))
            if ty == 'Cv':
                fac.append(ct_coeff(ty, bm))
        elif ty == 'Ck':
            ecb = [i for i in inc if g.edges[i][2] == 'c' and g.edges[i][0] == v][0]
            ec = [i for i in inc if g.edges[i][2] == 'c' and g.edges[i][1] == v][0]
            col.append(('d', [lab[ecb], lab[ec]]))
            q = mom[ecb]
            fac.append('(-1)*%s*%s' % (vdot(q, q), ct_coeff(ty, bm)))
        elif ty in ('Gg', 'Gs'):
            es = [i for i in inc if g.edges[i][2] == 'g']
            ia, ib = gix[(es[0], v)], gix[(es[1], v)]
            col.append(('d', [lab[es[0]], lab[es[1]]]))
            q = mom[es[0]]
            if ty == 'Gg':
                fac.append('(-1)*(%s*d_(%s,%s)-%s*%s)*%s' % (vdot(q, q), ia, ib, vstr(q, ia), vstr(q, ib), ct_coeff(ty, bm)))
            elif bm:
                gbar = '(d_(%s,%s)-gh(%s,%s))' % (ia, ib, ia, ib)
                qh2 = vdot(q, q, HAT)
                qb2 = '(%s-%s)' % (vdot(q, q), qh2)
                qba = '(%s-%s)' % (vstr(q, ia), vstr(q, ia, HAT))
                qbb = '(%s-%s)' % (vstr(q, ib), vstr(q, ib, HAT))
                Tb = '(%s*%s-%s*%s)' % (gbar, qb2, qba, qbb)
                tf = '0' if OPTS['sw'] else '5/6'
                ce = '0' if OPTS['no_ev'] else '1/3'
                fac.append('(%d)*cS2*((2/3*epi-%s)*%s+(%s)*epi*%s*%s+(1/3)*%s*%s)' % (
                    KAPPA_GS, tf, Tb, ce, gbar, qh2, gbar, qb2))
            else:
                fac.append('(%d)*cS2*(2/3)*epi*(%s*d_(%s,%s)-%s*%s)' % (KAPPA_GS, vdot(q, q), ia, ib, vstr(q, ia), vstr(q, ib)))
    # Dirac line
    line = []
    lines4 = []
    jcount = [0]

    def newJ():
        jcount[0] += 1
        return 'zJ%d' % jcount[0]

    def vert(v, fn):
        ty = g.type[v]
        inc = incident(g, v)
        if ty in ('F', 'Fv'):
            eg = [i for i in inc if g.edges[i][2] == 'g'][0]
            efb = [i for i in inc if g.edges[i][2] == 'f' and g.edges[i][0] == v][0]
            ef = [i for i in inc if g.edges[i][2] == 'f' and g.edges[i][1] == v][0]
            col.append(('T', [lab[eg], lab[efb], lab[ef]]))
            iv = gix[(eg, v)]
            if bm:
                J = newJ()
                s_ = 'i_*%s(%s)*BP(%s,%s)' % (fn, J, J, iv)
            else:
                s_ = 'i_*%s(%s)' % (fn, iv)
            if ty == 'Fv':
                s_ += '*' + ct_coeff(ty, bm)
            return s_
        if ty in ('R', 'Rv'):
            ef = [i for i in inc if g.edges[i][2] == 'f' and g.edges[i][1] == v][0]
            ec = [i for i in inc if g.edges[i][2] == 'c' and g.edges[i][1] == v][0]
            col.append(('T', [lab[ec], 'R', lab[ef]]))
            return '(-i_)' + ('*' + ct_coeff(ty, bm) if ty == 'Rv' else '')
        if ty == 'Fk':
            ef = [i for i in inc if g.edges[i][2] == 'f' and g.edges[i][1] == v][0]
            efb = [i for i in inc if g.edges[i][2] == 'f' and g.edges[i][0] == v][0]
            col.append(('d', [lab[efb], lab[ef]]))
            return '(-i_)*%s*%s' % (slash(mom[ef], fn, bm), ct_coeff(ty, bm))
        raise ValueError(ty)

    fl = fermion_line(g) if any(x in ('ei', 'eo', 'eR') for x in g.ext) else []
    for pos, v in enumerate(fl):
        line.append(vert(v, 'FG'))
        if pos < len(fl) - 1:
            e = [i for i, (t, h, k) in enumerate(g.edges) if k == 'f' and t == fl[pos + 1] and h == v][0]
            line.append('(-i_)*%s*den%d' % (slash(mom[e], 'FG', bm), lid[e] + 1))
    loops = fermion_loops(g)
    for lp in loops:
        for pos, v in enumerate(lp):
            line.append(vert(v, 'FL'))
            nxtv = lp[(pos + 1) % len(lp)]
            e = [i for i, (t, h, k) in enumerate(g.edges) if k == 'f' and t == nxtv and h == v][0]
            line.append('(-i_)*%s*den%d' % (slash(mom[e], 'FL', bm), lid[e] + 1))
        line.append('(-1/2)')
    sign = (-1) ** ghost_loops(g)
    B = Built()
    B.g, B.mom, B.lid, B.lmom, B.vx = g, mom, lid, lmom, vx
    B.L = L
    B.weight = Fr(sign, g.aut)
    B.pref = '*'.join(fac) if fac else '1'
    B.line = '*'.join(line) if line else '1'
    B.col = col
    B.multi = multi
    B.floop = len(loops)
    B.nct = sum(1 for v in g.nodes if g.type[v] in CTP or g.type[v] in CTS)
    # external gluon index (vertex function)
    B.iext = None
    B.gix_ext = {}
    for i, (t, h, k) in enumerate(g.edges):
        if k == 'g' and (t < g.E or h < g.E):
            B.iext = gix[(i, h if t < g.E else t)]
            B.gix_ext[i] = B.iext
    B.maxJ = jcount[0]
    B.maxi = cnt[0]
    # chord lines for k1, k2
    B.kmap = {}
    for kk in ('k1', 'k2')[:L]:
        for l, q in enumerate(lmom):
            if q == {kk: 1}:
                B.kmap[kk] = (l, 1)
            elif q == {kk: -1} and kk not in B.kmap:
                B.kmap[kk] = (l, -1)
        assert kk in B.kmap, ('chord not a line', lmom)
    B.nlines = len(lmom)
    return B


_PATHS = {}


def _path(spec, ops):
    key = (spec, tuple(o.shape for o in ops))
    if key not in _PATHS:
        _PATHS[key] = np.einsum_path(spec, *ops, optimize=('optimal' if len(ops) <= 8 else 'greedy', 10 ** 8))[0]
    return _PATHS[key]


def colour_value(B, N, extra=None):
    """exact colour factor (complex Fraction pair) of the graph normalized to the tree structure"""
    T, f = sun(N)
    specs = list(B.col) + ([extra] if extra else [])
    letters = {}

    def L_(x):
        if x not in letters:
            letters[x] = 'abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ'[len(letters)]
        return letters[x]
    ops, subs = [], []
    dmerge = {}
    for nm, labs in specs:
        if nm == 'd':
            dmerge[labs[1]] = labs[0]

    def rep(x):
        while x in dmerge:
            x = dmerge[x]
        return x
    for nm, labs in specs:
        labs = [rep(x) for x in labs]
        if nm == 'T':
            ops.append(T); subs.append(''.join(L_(x) for x in labs))
        elif nm == 'f':
            ops.append(f); subs.append(''.join(L_(x) for x in labs))
        elif nm == 'ff':
            ops.append(f); subs.append(''.join(L_(x) for x in labs[:3]))
            ops.append(f); subs.append(''.join(L_(x) for x in labs[3:4] + labs[4:5] + labs[2:3]))
    func = B.func
    free = {'V': 'XOI', 'R': 'URI', 'S': 'OI', 'G': 'UY', 'GG': 'XY', 'GGG': 'XYZ', 'CGC': 'YXU'}[func]
    # externals appearing: map through merges
    outl = ''.join(L_(rep(x)) for x in free)
    if len(set(outl)) < len(outl):       # externals merged (two-point counterterm on an external line: not 1PI)
        raise RuntimeError('merged externals')
    M = np.einsum(','.join(subs) + '->' + outl, *ops, optimize=_path(','.join(subs) + '->' + outl, ops)) if ops else None
    nadj = N * N - 1
    if func in ('V', 'R'):
        val = np.einsum('xoi,xio->', M, T) / (Fr(N * N - 1, 2 * N) * N).__float__()
    elif func == 'S':
        val = np.trace(M) / N
    elif func in ('G', 'GG'):
        val = np.trace(M) / nadj
    elif func == 'GGG':
        val = np.einsum('xyz,xyz->', M, f) / np.einsum('xyz,xyz->', f, f)
    elif func == 'CGC':
        val = np.einsum('yzx,yzx->', M, f) / np.einsum('xyz,xyz->', f, f)
    return rationalize(complex(val))


def basis(deg, floop):
    if floop:
        return [(deg - 1 - j, j, 1) for j in range(deg)]
    return [(deg - j, j, 0) for j in range(deg + 1)]


def fit_colour(B, extra=None):
    deg = B.L + B.nct - B.nct      # colour degree of the graph itself (counterterm colour via cC2, cCA, cS2)
    deg = B.L
    bs = basis(deg, B.floop)
    Ns = (2, 3, 4, 5)
    vals = [colour_value(B, N, extra) for N in Ns]

    def bv(N, b):
        C2, CA, S2 = Fr(N * N - 1, 2 * N), Fr(N), Fr(1, 2)
        return C2 ** b[0] * CA ** b[1] * S2 ** b[2]
    out = []
    import sympy as sp
    for part in (0, 1):
        M = sp.Matrix([[sp.Rational(bv(N, b).numerator, bv(N, b).denominator) for b in bs] for N in Ns])
        y = sp.Matrix([sp.Rational(v[part].numerator, v[part].denominator) for v in vals])
        sol = (M.T * M).LUsolve(M.T * y)
        assert M * sol - y == sp.zeros(len(Ns), 1), ('colour fit failed', vals)
        out.append(sol)
    return [(b, out[0][j] + sp.I * out[1][j]) for j, b in enumerate(bs)]


# ------------------------------------------------------------------ FORM program
def form_program(exprs, B, bm, outfile, hdr=HDR, scan=False):
    maxJ = max(1, B.maxJ + 2)
    maxi = max(1, B.maxi + 2)
    L = [hdr.rstrip(), '#include- forcer.h',
         'S xi,epi,Dd,cC2,cCA,cS2,hk11,hk12,hk22,hk1p,hk2p,F11,F12,F22,F1p,F2p,G11,G12,G22,X11,X12,X22,v1,v2;',
         'S lam(:2);', 'S den1,...,den9;', 'CF BP,gh(symmetric);', 'NF FG,FL;',
         'V k1,k2,p,h1,h2,hp,K1,K2,PB;', 'Dimension Dd;',
         'I %s,zw1,zw2,zw3;' % ','.join('zi%d' % j for j in range(1, maxi + 1)),
         'I %s,zW1=4,zW2=4;' % ','.join('zJ%d=4' % j for j in range(1, maxJ + 1))]
    if bm:
        L.append('#include- hattab.h')
    else:
        L.append('CF HT;')
    for nm, s_ in exprs:
        L.append('L %s = %s;' % (nm, s_))
    L.append('.sort')
    if bm:
        vecs = ['k1', 'k2', 'p', 'h1', 'h2', 'hp']
        hatof = {'k1': 'h1', 'k2': 'h2', 'p': 'hp', 'h1': 'h1', 'h2': 'h2', 'hp': 'hp'}
        hsym = {('h1', 'h1'): 'hk11', ('h1', 'h2'): 'hk12', ('h2', 'h2'): 'hk22', ('h1', 'hp'): 'hk1p',
                ('h2', 'hp'): 'hk2p', ('hp', 'hp'): 'lam^2'}

        def hd(x, y):
            a_, b_ = sorted((hatof[x], hatof[y]), key=lambda z: ['h1', 'h2', 'hp'].index(z))
            return hsym[(a_, b_)]
        R = ['repeat;', ' id gh(zw1?,zw1?) = Dd-4;', ' id gh(zw1?,zw2?)*gh(zw2?,zw3?) = gh(zw1,zw3);',
             ' id BP(zW1?,zw1?)*BP(zW2?,zw1?) = d_(zW1,zW2);', ' id BP(zW1?,zw1?)*gh(zw1?,zw2?) = 0;']
        for x in vecs:
            R.append(' id gh(%s,zw1?) = %s(zw1);' % (x, hatof[x]))
        for x, y in itertools.combinations_with_replacement(vecs, 2):
            R.append(' id gh(%s,%s) = %s;' % (x, y, hd(x, y)))
        R.append('endrepeat;')
        for x in vecs:
            for y in vecs:
                if x in ('h1', 'h2', 'hp') or y in ('h1', 'h2', 'hp'):
                    R.append('id %s.%s = %s;' % (x, y, hd(x, y)))
        for x, bx in (('k1', 'K1'), ('k2', 'K2'), ('p', 'PB')):
            R.append('id BP(zW1?,%s) = %s(zW1);' % (x, bx))
        for x in ('h1', 'h2', 'hp'):
            R.append('id BP(zW1?,%s) = 0;' % x)
        L += R
        L.append('.sort')
        L.append('#$bad = 0;\nif (count(BP,1,gh,1,h1,1,h2,1,hp,1)) $bad = 1;\n.sort\n'
                 '#if `$bad\' != 0\n#message LEFTOVER-BP\n#terminate\n#endif')
    L.append('id FG(?a) = g_(1,?a);\nid FL(?a) = g_(2,?a);\ntracen,2;\ntracen,1;\n.sort')
    if bm:
        L.append('id K1.K1 = F11-hk11; id K1.K2 = F12-hk12; id K2.K2 = F22-hk22; id K1.PB = F1p-hk1p; '
                 'id K2.PB = F2p-hk2p; id PB.PB = 1-lam^2;')
    L.append('id k1.k1 = F11; id k1.k2 = F12; id k2.k2 = F22; id k1.p = F1p; id k2.p = F2p; id p.p = 1;')
    L.append('id Dd = 4-2*ep;\n.sort')
    if bm:
        L.append('id hk11 = lam^2*F1p^2 + 2*lam*F1p*v1 + X11;\nid hk12 = lam^2*F1p*F2p + lam*(F1p*v2+F2p*v1) + X12;\n'
                 'id hk22 = lam^2*F2p^2 + 2*lam*F2p*v2 + X22;\nid hk1p = lam^2*F1p + lam*v1;\nid hk2p = lam^2*F2p + lam*v2;\n.sort')
        if scan:
            L.append('if (count(lam,1) == 1) discard;\nMultiply X11*X12*X22*v1*v2;\n'
                     'id X11^n1?*X12^n2?*X22^n3?*v1^n4?*v2^n5? = HTN(n1-1,n2-1,n3-1,n4-1,n5-1);\n'
                     'id HTN(?a) = HTN(?a)*TAG;\n'
                     'B HTN;\n.sort\nCollect TAGF;\nid TAGF(?a) = 1;\n.sort\nPrint +s;\n.end')
            return '\n'.join(L).replace('CF BP,gh(symmetric);', 'CF BP,gh(symmetric),HTN,TAGF;\nS TAG;').replace('#include- hattab.h', '') + '\n'
        L.append('if (count(lam,1) == 1) discard;\nMultiply X11*X12*X22*v1*v2;\n'
                 'id X11^n1?*X12^n2?*X22^n3?*v1^n4?*v2^n5? = HT(n1-1,n2-1,n3-1,n4-1,n5-1);\n'
                 'id G11 = F11 - F1p^2;\nid G12 = F12 - F1p*F2p;\nid G22 = F22 - F2p^2;\n.sort')
    # map to Forcer momenta of this graph
    def kdot(a_, b_):
        la, sa = B.kmap[a_]
        if b_ == 'p':
            return '%s*p%d.Q' % ('' if sa == 1 else '-', la + 1)
        lb, sb = B.kmap[b_]
        return '%s*p%d.p%d' % ('' if sa * sb == 1 else '-', la + 1, lb + 1)
    mp = ['id F11 = %s;' % kdot('k1', 'k1').lstrip('*'), 'id F1p = %s;' % kdot('k1', 'p').lstrip('*')]
    if B.L == 2:
        mp += ['id F12 = %s;' % kdot('k1', 'k2').lstrip('*'), 'id F22 = %s;' % kdot('k2', 'k2').lstrip('*'),
               'id F2p = %s;' % kdot('k2', 'p').lstrip('*')]
    mp = [x.replace('= -*', '= -') for x in mp]
    L.append('\n'.join(mp))
    L.append('\n'.join('id den%d^n? = p%d.p%d^-n;' % (j + 1, j + 1, j + 1) for j in range(B.nlines)))
    L.append('Multiply %s;' % B.vx)
    L.append('.sort')
    L.append('#$bad = 0;\nif (match(HT(?a))||count(k1,1,k2,1,p,1,K1,1,K2,1,PB,1,X11,1,X12,1,X22,1,v1,1,v2,1,'
             'hk11,1,hk12,1,hk22,1,hk1p,1,hk2p,1,G11,1,G12,1,G22,1,F11,1,F12,1,F22,1,F1p,1,F2p,1,'
             'den1,1,den2,1,den3,1,den4,1,den5,1,den6,1,den7,1,den8,1,den9,1)) $bad = 1;\n.sort\n'
             '#if `$bad\' != 0\n#message LEFTOVER\n#terminate\n#endif')
    L.append('Dimension 4;')
    L.append('#call Forcer(msbarexpand=4,keepzeta2)\nB ep;\n.sort\nFormat nospaces;\nFormat 250;')
    for nm, _ in exprs:
        L.append('#write <%s> "%s=%%E;", %s' % (outfile, nm, nm))
    L.append('.end')
    return '\n'.join(L) + '\n'


def run_form(prog, tag):
    os.makedirs(FW, exist_ok=True)
    fn = os.path.join(FW, tag + '.frm')
    out = os.path.join(FW, tag + '.res')
    if os.path.exists(out) and os.path.exists(fn) and open(fn).read() == prog and os.path.exists(out + '.ok'):
        return open(out).read()
    open(fn, 'w').write(prog)
    if os.path.exists(out):
        os.remove(out)
    env = dict(os.environ, OMP_NUM_THREADS='1')
    r = subprocess.run([FORM, '-q', '-p', FORCER + ':' + HERE, tag + '.frm'], cwd=FW, capture_output=True, text=True, env=env)
    open(os.path.join(FW, tag + '.log'), 'w').write(r.stdout + r.stderr)
    if r.returncode != 0 or not os.path.exists(out):
        sys.stderr.write(r.stdout[-3000:] + r.stderr[-2000:])
        raise RuntimeError('FORM failed: ' + tag)
    open(out + '.ok', 'w').write('ok')
    return open(out).read()


def run_form_log(prog, tag):
    os.makedirs(FW, exist_ok=True)
    open(os.path.join(FW, tag + '.frm'), 'w').write(prog)
    env = dict(os.environ, OMP_NUM_THREADS='1')
    r = subprocess.run([FORM, '-p', FORCER + ':' + HERE, tag + '.frm'], cwd=FW, capture_output=True, text=True, env=env)
    if r.returncode != 0:
        sys.stderr.write(r.stdout[-3000:])
        raise RuntimeError('FORM failed: ' + tag)
    return r.stdout


def parse(res):
    import sympy as sp
    loc = {s_: sp.Symbol(s_) for s_ in ('ep', 'xi', 'z2', 'z3', 'z4', 'z5', 'epi', 'cC2', 'cCA', 'cS2', 'lam')}
    out = {}
    for stmt in res.replace('\n', '').replace(' ', '').split(';'):
        if not stmt:
            continue
        nm, ex = stmt.split('=', 1)
        out[nm] = sp.sympify(ex.replace('^', '**').replace('i_', 'I'), locals=loc)
    return out

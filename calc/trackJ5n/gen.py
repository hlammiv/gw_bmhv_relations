"""Track J5n (non-abelian three-loop beta, n_f^2 colours): copy of calc/trackL9/gen.py with
  (i)   gluon-line dressing: G.dress = {edge index: (t1, t2, ...)} replaces the propagator D by D X_t1 D X_t2 D ...,
        X_b = renormalization-free one-loop fermion bubble (S2), X_s = BM's one-loop S2 GG counterterm ('Gs' rule);
        the bubble carries Forcer's insertion ex(line) (ex = ep G(1,1) (k^2)^-ep, so G_r = ex/ep), see dress_rule();
  (ii)  G.ct3s = set of '3' nodes evaluated with the '3s' rule (BM's one-loop S2 GGG counterterm);
  (iii) CTOVER: override of the counterterm coefficient strings (two-loop fermion counterterms on a one-loop graph);
  (iv)  form_program maps EXD<i> to ex(p<i>) (merged into one ex(...) with multiplicities).
Everything else is unchanged.
Original L9 header:
Track L9 (GG4): copy of calc/trackL8/gen.py extended to
  func 'GGGE': three-gluon vertex at (p,-p,0) with d-dimensional external indices and p = pbar + phat (BMHV), projected
         on the 19 rank-3 structures needed for the split cubic operators f (d_X^mu G^a_Y^nu) G^b_Y^nu G^c_X^mu
         (X, Y = bar/hat); see PROJ below.
  func 'RGC', 'RGC2': BRST-source vertex rho^alpha G^nu c (colour f^{XYZ}: X = rho, Y = gluon, Z = ghost), obtained from
         the cbar G c graphs by replacing, at the vertex of the external antighost, -f p_out^alpha by -f g^{alpha .}
         (the antighost equation at diagram level: Gamma_cbarGc^nu = p_alpha Gamma_rhoGc^{alpha nu});
         RGC: rho(p) G(0) c(p);  RGC2: rho(p) G(p) c(0).
  'CGC': the cbar G c vertex itself at cbar(p) G(0) c(p) (check of the identity above).
  class 'Q' now admits ghost vertices when the external legs contain a ghost line.
Original L8 header:
Track L8 (GG3): copy of calc/trackL7/gen.py extended to external gluons:
  func 'GG' (gluon two-point, externals eg(p), eg2(-p)) and 'GGG' (three-gluon vertex at (p,-p,0), externals
  eg(p), eg2(-p), eg3(0)); colour modes 'GG' (X^{ab} = c delta^{ab}) and 'GGG' (X^{abc} = c f^{abc}, extracted by
  contracting with f^{abc} / (C_A N_A)), full basis C2^(deg-k) CA^k (times S2 for a closed fermion loop);
  class cls = 'Q': exactly one closed fermion loop with tree vertices, or one closed fermion loop carrying one
  one-loop fermion counterterm (Fk kinetic incl. BM's finite (5+xi)/6 C2 in BMHV, Fv vertex), or no fermion loop and
  one S2 gluon counterterm (Gs, 3s); this is the complete set of two-loop S2 contributions to purely gluonic
  functions (no ghost loop can accompany a fermion loop at two loops);
  phat expansion to O(eta^2) (lam(:4)) with exact sqrt(eta(1-eta)) -> lam - lam^3/2 and fourth isotropic moments
  E[t_i t_j t_k t_l | h] = (h_ij h_kl + h_ik h_jl + h_il h_jk)/(m(m+2)) (needed for the Ghat dhat dhat Ghat structure).
Original L7 header:
Track L7 (J9b): copy of calc/trackL6/gen.py extended to
  (i)  an external momentum with an evanescent part, p = pbar + phat, eta = phat^2/p^2, expanded to O(eta)
       (BMHV only; NDR is O(d) covariant and does not see phat), see FORM program below and hat-moment notes;
  (ii) the S2 colours (one closed fermion loop at two loops; BM's one-loop S2 counterterms 'Gs' (GG) and '3s'
       (GGG), copied from calc/refL5/gen.py, which reproduced E10/E11), class cls = 'S'; cls = 'P' is the
       pure-gauge set of Track L6 (no closed fermion loop).
Closed fermion loop: (-1) x Tr, P_R -> 1/2 (gamma5-odd half dropped: the two orientations of the triangle then give
exactly the f^{abc} part, the d^{abc} part is the anomaly and is absent for an anomaly-free representation).

Original L6 header:
diagram generator (brute-force Wick contractions) + FORM/Forcer emitter for one- and two-loop
propagator-type functions of a chiral non-abelian gauge theory in the pure-gauge colours (no closed fermion loop):
  psibar psi,  psibar G psi (two kinematics),  cbar c.
Schemes: NDR (d-dim algebra, anticommuting gamma5: P_R drops out of the open line) and BMHV with barred gamma P_R
fermion vertices (open line = 4-dim algebra with barred momenta) and d-dimensional Yang-Mills vertices.

Nothing is imported from calc/trackL*, calc/refL*.  The diagram list, symmetry factors and signs are NOT put in by
hand: all Wick pairings of the vertex legs are enumerated, classified by graph isomorphism, and the weight of a
class is (#pairings)/(prod n_type! x prod leg-symmetry); 1PI and connectedness are tested on the graph.

Feynman rules (Peskin, Minkowski; g stripped; colour separately):
  fermion propagator  i qslash/q^2              fermion vertex   i gamma^mu T^a
  gluon propagator    -i [g - (1-xi) q q/q^2]/q^2
  three-gluon vertex  f^{abc}[g^{mu nu}(k-p)^rho + g^{nu rho}(p-q)^mu + g^{rho mu}(q-k)^nu]   (all incoming)
  four-gluon vertex   -i [f^{abe}f^{cde}(g^{mu rho}g^{nu sigma}-g^{mu sigma}g^{nu rho}) + (b<->c) + (b<->d)-type]
  ghost propagator    i/q^2                     ghost vertex     -f^{abc} p_out^mu (a out-ghost, b gluon, c in-ghost)
  closed ghost loop   -1;   each loop  i x (Euclidean MSbar integral),  a = g^2/16pi^2
  one-loop counterterm vertices = coefficient x tree vertex (BM 2004.14398, pure-gauge colours):
     Fk  psibar psi   -xi C2/eps  [+ (5+xi)/6 C2 finite in BMHV]         (barred, P_R in BMHV)
     Fv  psibar G psi -xi C2/eps - (3+xi)/4 CA/eps
     Gg  GG           (13/6 - xi/2) CA/eps  x i(-q^2 g + q q)             (d-dim)
     3c  GGG          (17/12 - 3xi/4) CA/eps                              (d-dim)
     Ck  cbar c       (3/4 - xi/4) CA/eps   x i q^2
     Cv  cbar G c     -xi/2 CA/eps
"""
import os, sys, re, itertools, subprocess
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
FORM = os.environ.get('J5N_FORM', os.path.expanduser('~/opt/form/bin/form'))
FORCER = os.environ.get('J5N_FORCER', os.path.expanduser('~/opt/src/forcer'))
FW = os.path.join(HERE, 'fw')

# ------------------------------------------------------------------ vertex types
#          legs                      coupling  leg-symmetry
VT = {'F':  (['fb', 'f', 'g'],        1, 1),
      '3':  (['g', 'g', 'g'],         1, 6),
      '4':  (['g', 'g', 'g', 'g'],    2, 24),
      'C':  (['cb', 'c', 'g'],        1, 1),
      'Fk': (['fb', 'f'],             0, 1),
      'Fv': (['fb', 'f', 'g'],        1, 1),
      'Gg': (['g', 'g'],              0, 2),
      '3c': (['g', 'g', 'g'],         1, 6),
      'Ck': (['cb', 'c'],             0, 1),
      'Cv': (['cb', 'c', 'g'],        1, 1),
      'R':  (['f', 'c'],              1, 1),      # Rbar s psi source vertex (Rbar external, momentum leaves there)
      'Rv': (['f', 'c'],              1, 1),
      'Gs': (['g', 'g'],              0, 2),      # S2 part of BM's one-loop GG counterterm (singular, evanescent, finite)
      '3s': (['g', 'g', 'g'],         1, 6),      # S2 part of BM's one-loop GGG counterterm
      '4s': (['g', 'g', 'g', 'g'],    2, 24),     # S2 singular part of BM's GGGG counterterm: -(2/3 ep) S2 x (barred) tree
      '4t': (['g', 'g', 'g', 'g'],    2, 24)}     # BM's finite quartic (g^2/12) Tr_R[T^a T^b T^c T^d] Gbar.Gbar Gbar.Gbar
CTP = ('Fk', 'Fv', 'Gg', '3c', 'Ck', 'Cv', 'Rv')
CTS = ('Gs', '3s')
CT = CTP + CTS + ('4s', '4t')
SRC = ('R', 'Rv')
EXT = {'eo': 'f', 'ei': 'fb', 'eg': 'g', 'eg2': 'g', 'eg3': 'g', 'co': 'c', 'ci': 'cb'}
EXTG = {'eg': 'muext', 'eg2': 'nuext', 'eg3': 'rhoext'}
CTQ = ('Fk', 'Fv', 'Gs', '3s', '4s', '4t')     # leg type carried by the external node
MATCH = {'f': 'fb', 'fb': 'f', 'g': 'g', 'c': 'cb', 'cb': 'c'}


def contents(extern, loops, nct, cls='P'):
    """all multisets of vertices with the right power of g, exactly nct counterterm vertices
    (cls 'P': pure-gauge counterterms; cls 'S': only the S2 counterterms)"""
    ctset = CTP if cls == 'P' else (CTQ if cls == 'Q' else CTS)
    E = len(extern)
    rfun = 'eo' not in extern and 'ei' in extern          # Rbar c psi: exactly one source vertex
    gpow = E - 2 + 2 * (loops + nct)      # a counterterm vertex counts like its tree vertex + one loop
    if rfun:
        gpow += 1
    tree = ['F', '3', '4', 'C']
    out = []
    for nf in range(0, gpow + 1):
        for n3 in range(0, gpow + 1):
            for n4 in range(0, gpow // 2 + 1):
                for ncg in range(0, gpow + 1):
                    base = {'F': nf, '3': n3, '4': n4, 'C': ncg}
                    w = nf + n3 + 2 * n4 + ncg
                    if 'ei' not in extern and nf and cls == 'P':
                        continue
                    if cls == 'Q' and ncg and 'co' not in extern:   # no ghost line can accompany a fermion loop in gluonic functions
                        continue
                    for cts in itertools.combinations_with_replacement(ctset, nct):
                        wc = sum(VT[c][1] for c in cts)
                        if 'eo' in extern and nf + cts.count('Fv') < 2:
                            continue
                        if 'ei' not in extern and ('Fv' in cts or 'Fk' in cts) and cls != 'Q':
                            continue
                        nsrc = 1 if (rfun and 'Rv' not in cts) else 0
                        if rfun and cts.count('Rv') > 1:
                            continue
                        if not rfun and 'Rv' in cts:
                            continue
                        if w + nsrc + wc + 2 * nct != gpow:
                            continue
                        if cls == 'Q':              # prune contents that cannot give one closed fermion loop
                            nfl = nf + cts.count('Fk') + cts.count('Fv')
                            if any(t in ('Gs', '3s', '4s', '4t') for t in cts):
                                if nfl:
                                    continue
                            elif nfl < 2 or (nct == 0 and nf < 2):
                                continue
                        c = dict(base)
                        if nsrc:
                            c['R'] = 1
                        for t in cts:
                            c[t] = c.get(t, 0) + 1
                        out.append({k: v for k, v in c.items() if v})
    return out


class Graph:
    pass


def enumerate_graphs(extern, content, loops, cls='P'):
    """returns list of Graph (one representative pairing per isomorphism class, with weight)"""
    nodes = [(e, e) for e in extern]
    for t in sorted(content):
        for n in range(content[t]):
            nodes.append(('%s#%d' % (t, n), t))
    names = [n for n, _ in nodes]
    ntype = dict(nodes)
    legs = []
    for n, t in nodes:
        if t in EXT:
            legs.append((n, 0, EXT[t]))
        else:
            for li, lt in enumerate(VT[t][0]):
                legs.append((n, li, lt))
    nint = len(nodes) - len(extern)
    if len(legs) % 2:
        return []
    I = len(legs) // 2 - len(extern)
    if I - nint + 1 != loops:
        return []
    for typ in ('f', 'c'):
        if sum(1 for l in legs if l[2] == typ) != sum(1 for l in legs if l[2] == MATCH[typ]):
            return []
    # permutation group of identical internal vertices
    groups = {}
    for n, t in nodes:
        if t not in EXT:
            groups.setdefault(t, []).append(n)
    gl = [groups[t] for t in sorted(groups)]
    perms = []
    for combo in itertools.product(*[itertools.permutations(g) for g in gl]):
        mp = {e: e for e in extern}
        for g, pm in zip(gl, combo):
            for a, b in zip(g, pm):
                mp[a] = b
        perms.append(mp)

    def key_of(pairs):
        best = None
        for mp in perms:
            ed = []
            for (a, b) in pairs:
                la, lb = legs[a], legs[b]
                if la[2] == 'g':
                    x, y = sorted((mp[la[0]], mp[lb[0]]))
                    ed.append(('g', x, y))
                else:
                    if la[2] in ('f', 'c'):          # orient from the bar leg to the unbarred one
                        la, lb = lb, la
                    ed.append((lb[2], mp[la[0]], mp[lb[0]]))
            ed = tuple(sorted(ed))
            if best is None or ed < best:
                best = ed
        return best

    classes = {}

    def rec(free, pairs):
        if not free:
            k = key_of(pairs)
            if k in classes:
                classes[k][0] += 1
            else:
                classes[k] = [1, list(pairs)]
            return
        a = free[0]
        for b in free[1:]:
            if legs[b][2] != MATCH[legs[a][2]] or legs[b][0] == legs[a][0]:
                continue
            if legs[a][0] in extern and legs[b][0] in extern:
                continue
            rest = [x for x in free if x != a and x != b]
            pairs.append((a, b))
            rec(rest, pairs)
            pairs.pop()

    rec(list(range(len(legs))), [])
    norm = Fr(1)
    for t, g in groups.items():
        f = 1
        for i in range(2, len(g) + 1):
            f *= i
        norm *= f * VT[t][2] ** len(g)
    out = []
    for k, (cnt, pairs) in sorted(classes.items()):
        G = Graph()
        G.extern, G.content, G.loops, G.key = list(extern), dict(content), loops, k
        G.ntype = ntype
        G.weight = Fr(cnt) / norm
        G.edges = []
        for (a, b) in pairs:
            la, lb = legs[a], legs[b]
            kind = 'g' if la[2] == 'g' else ('f' if la[2] in ('f', 'fb') else 'c')
            if la[2] in ('f', 'c'):
                la, lb = lb, la            # a = bar-leg side: arrow a -> b
            if kind == 'g' and lb[0] in extern:
                la, lb = lb, la            # external gluon: a = eg / eg2 / eg3
            G.edges.append(dict(kind=kind, a=(la[0], la[1]), b=(lb[0], lb[1])))
        G.cls = cls
        if good(G, cls):
            out.append(G)
    return out


def internal_edges(G):
    return [e for e in G.edges if e['a'][0] not in G.extern and e['b'][0] not in G.extern]


def connected(nodes, edges):
    nodes = list(nodes)
    if not nodes:
        return True
    seen = {nodes[0]}
    stack = [nodes[0]]
    while stack:
        x = stack.pop()
        for e in edges:
            for u, v in ((e['a'][0], e['b'][0]), (e['b'][0], e['a'][0])):
                if u == x and v not in seen:
                    seen.add(v)
                    stack.append(v)
    return len(seen) == len(nodes)


def good(G, cls='P'):
    allnodes = list(G.ntype)
    if not connected(allnodes, G.edges):
        return False
    for e in internal_edges(G):                      # 1PI
        if not connected(allnodes, [x for x in G.edges if x is not e]):
            return False
    nfv = sum(1 for n, t in G.ntype.items() if t in ('F', 'Fk', 'Fv'))
    online = [n for n in fermion_line(G) if G.ntype[n] not in SRC] if 'ei' in G.extern else []
    if cls == 'P':
        # no closed fermion loop: every fermionic vertex must lie on the open line
        if nfv:
            if 'ei' not in G.extern:
                return False
            if len(online) != nfv:
                return False
        return True
    if cls == 'Q':
        loops_f = fermion_loops(G)
        if loops_f and loops_f[0] == ['bad']:
            return False
        if sum(len(l) for l in loops_f) != nfv:
            return False
        cts = [t for t in G.ntype.values() if t in CT]
        if not cts:
            return len(loops_f) == 1 and all(G.ntype[n] == 'F' for n in loops_f[0])
        if len(cts) != 1:
            return False
        if cts[0] in ('Fk', 'Fv'):
            return len(loops_f) == 1
        return len(loops_f) == 0
    # cls 'S': exactly one closed fermion loop (no counterterm) or none (one S2 counterterm vertex)
    if 'ei' in G.extern and not fermion_line(G):
        return False
    loops_f = fermion_loops(G)
    if loops_f and loops_f[0] == ['bad']:
        return False
    if sum(len(l) for l in loops_f) + len(online) != nfv:
        return False
    nct = sum(1 for t in G.ntype.values() if t in CT)
    if nct == 0:
        return len(loops_f) == 1 and all(G.ntype[n] == 'F' for n in loops_f[0])
    return len(loops_f) == 0


def fermion_loops(G):
    """closed fermion loops: lists of nodes in Dirac order (same walking rule as fermion_line)"""
    online = set(fermion_line(G)) if 'ei' in G.extern else set()
    nxt = {}
    for e in G.edges:
        if e['kind'] == 'f':
            nxt[e['b'][0]] = e['a'][0]
    seen = set()
    out = []
    for n, t in G.ntype.items():
        if t not in ('F', 'Fk', 'Fv') or n in online or n in seen:
            continue
        cyc = [n]
        cur = nxt.get(n)
        while cur is not None and cur != n and cur not in G.extern and len(cyc) < 20:
            cyc.append(cur)
            cur = nxt.get(cur)
        if cur != n:
            return [['bad']]
        seen.update(cyc)
        out.append(cyc)
    return out


def source_node(G):
    s = [n for n, t in G.ntype.items() if t in SRC]
    return s[0] if s else None


def fermion_line(G):
    """list of (node, momentum-edge leaving towards the next node) from the psibar end (eo) to the psi end (ei)"""
    line = []
    cur = 'eo'
    if 'eo' not in G.extern:
        cur = source_node(G)
        line.append(cur)
    while True:
        e = [x for x in G.edges if x['kind'] == 'f' and x['b'][0] == cur]
        if not e:
            return []
        n = e[0]['a'][0]
        if n == 'ei':
            return line
        line.append(n)
        cur = n
        if len(line) > 20:
            return []


def ghost_loops(G):
    nxt = {}
    for e in G.edges:
        if e['kind'] == 'c':
            nxt[e['a'][0]] = e['b'][0]
    n = 0
    seen = set()
    for s in list(nxt):
        if s in seen or s in G.extern:
            continue
        cur = s
        path = []
        while cur in nxt and cur not in path and cur not in G.extern:
            path.append(cur)
            cur = nxt[cur]
        if cur == s:
            n += 1
            seen.update(path)
    return n


# ------------------------------------------------------------------ momenta
def V(**kw):
    return {k: Fr(v) for k, v in kw.items() if v != 0}


def vadd(*vs):
    out = {}
    for v in vs:
        for k, c in v.items():
            out[k] = out.get(k, 0) + c
    return {k: c for k, c in out.items() if c != 0}


def vneg(v):
    return {k: -c for k, c in v.items()}


def vsub(a, b):
    return vadd(a, vneg(b))


P = V(p=1)
FAM = {2: [V(k1=1), V(p=1, k1=-1), V(k2=1), V(p=1, k2=-1), V(k1=1, k2=-1)], 1: [V(k1=1), V(p=1, k1=-1)]}


def fam_index(v, loops):
    for i, f in enumerate(FAM[loops]):
        if v == f or v == vneg(f):
            return i + 1
    return None


def route(G, extmom):
    """assign momenta (flowing a -> b) to all edges; internal ones inside the propagator family"""
    mom = {}
    for i, e in enumerate(G.edges):
        for end in ('a', 'b'):
            if e[end][0] in G.extern:
                mom[i] = extmom[e[end][0]]
    ie = [i for i, e in enumerate(G.edges) if i not in mom]
    inodes = [n for n in G.ntype if n not in G.extern]
    src = source_node(G)
    sink = {src: extmom['src']} if src else {}
    cands = FAM[G.loops] + [vneg(f) for f in FAM[G.loops]]
    for chords in itertools.combinations(ie, G.loops):
        tree = [G.edges[i] for i in ie if i not in chords]
        if len(tree) != len(inodes) - 1 or not connected(inodes, tree):
            continue
        for assign in itertools.product(cands, repeat=G.loops):
            if G.loops == 2:      # the two chord momenta must be independent loop momenta
                det = assign[0].get('k1', 0) * assign[1].get('k2', 0) - assign[0].get('k2', 0) * assign[1].get('k1', 0)
                if det == 0:
                    continue
            m = dict(mom)
            for c, a in zip(chords, assign):
                m[c] = a
            ok = True
            while len(m) < len(G.edges) and ok:
                progress = False
                for n in inodes:
                    unk = [i for i, e in enumerate(G.edges) if i not in m and n in (e['a'][0], e['b'][0])]
                    if len(unk) != 1:
                        continue
                    tot = vneg(sink.get(n, {}))
                    for i, e in enumerate(G.edges):
                        if i in m:
                            if e['b'][0] == n:
                                tot = vadd(tot, m[i])
                            if e['a'][0] == n:
                                tot = vsub(tot, m[i])
                    u = unk[0]
                    m[u] = vneg(tot) if G.edges[u]['b'][0] == n else tot
                    if fam_index(m[u], G.loops) is None:
                        ok = False
                    progress = True
                    break
                if not progress:
                    ok = False
            if not ok:
                continue
            # verify conservation everywhere
            for n in inodes:
                tot = vneg(sink.get(n, {}))
                for i, e in enumerate(G.edges):
                    if e['b'][0] == n:
                        tot = vadd(tot, m[i])
                    if e['a'][0] == n:
                        tot = vsub(tot, m[i])
                assert tot == {}, (n, tot)
            if all(fam_index(m[i], G.loops) is not None for i in ie):
                return m
    raise RuntimeError('no routing for %s' % (G.key,))


# ------------------------------------------------------------------ colour
def _contract(traces, N, memo):
    """product of traces of fundamental generators, every adjoint label occurring exactly twice; exact Fierz
    reduction  T^a_ij T^a_kl = (d_il d_jk - d_ij d_kl / N)/2.  traces: tuple of tuples of labels."""
    traces = tuple(sorted(traces))
    if traces in memo:
        return memo[traces]
    pos = None
    for ti, t in enumerate(traces):
        if t:
            pos = (ti, 0)
            break
    if pos is None:
        val = Fr(N) ** len(traces)
        memo[traces] = val
        return val
    ti, _ = pos
    t = traces[ti]
    a = t[0]
    rest = [x for k, x in enumerate(traces) if k != ti]
    if a in t[1:]:
        k = t.index(a, 1)
        A, B = t[1:k], t[k + 1:]
        val = Fr(1, 2) * (_contract(tuple(rest + [A, B]), N, memo) - _contract(tuple(rest + [A + B]), N, memo) / N)
    else:
        tj = [k for k, x in enumerate(rest) if a in x][0]
        u = rest[tj]
        k = u.index(a)
        Bm = u[k + 1:] + u[:k]
        A = t[1:]
        rest2 = [x for kk, x in enumerate(rest) if kk != tj]
        val = Fr(1, 2) * (_contract(tuple(rest2 + [A + Bm]), N, memo) - _contract(tuple(rest2 + [A, Bm]), N, memo) / N)
    memo[traces] = val
    return val


def colour_value(chain, fs, mode, N, loopchains=()):
    """exact colour factor (re, im) as Fractions.  mode 'V','R': X^X = c T^X (external label 'X'); 'S': X = c 1;
    'G': X^{ab} = c delta^{ab}.  f^{abc} = -2i (Tr[T^a T^b T^c] - Tr[T^b T^a T^c])."""
    nadj = N * N - 1
    seq = tuple((['X'] if mode in ('V', 'R') else []) + list(chain))
    base = [seq] if (seq or mode not in ('G', 'GG', 'GGG')) else []
    if mode == 'GGG':
        fs = list(fs) + [('X', 'Y', 'Z')]          # contract with f^{XYZ}
    base += [tuple(lc) for lc in loopchains]          # closed fermion loops: one fundamental trace each
    memo = {}
    tot = Fr(0)
    nf = len(fs)
    for mask in range(2 ** nf):
        tr = list(base)
        sign = 1
        for n, (a, b, c) in enumerate(fs):
            if mask >> n & 1:
                tr.append((b, a, c))
                sign = -sign
            else:
                tr.append((a, b, c))
        tot += sign * _contract(tuple(tr), N, memo)
    tot *= Fr(2) ** nf                      # (-2i)^nf = 2^nf (-i)^nf
    ph = [(1, 0), (0, -1), (-1, 0), (0, 1)][nf % 4]
    if mode in ('V', 'R'):
        tot /= Fr(nadj, 2)
    elif mode == 'S':
        tot /= N
    elif mode == 'GGG':
        tot /= N * nadj                 # f^{abc} f^{abc} = C_A N_A
    else:
        tot /= nadj
    return (tot * ph[0], tot * ph[1])


def basis_vals(N, deg, mode):
    C2, CA = Fr(N * N - 1, 2 * N), Fr(N)
    if mode == 'G':
        return [CA ** deg]
    return [C2 ** (deg - k) * CA ** k for k in range(deg + 1)]


def basis_names(deg, mode):
    if mode == 'G':
        return ['CA^%d' % deg]
    return ['C2^%d*CA^%d' % (deg - k, k) for k in range(deg + 1)]


def fit_colour(chain, fs, mode, deg, loopchains=()):
    """exact coefficients (re, im) over the basis C2^(deg-k) CA^k (mode 'G': CA^deg), from N = 2..5 (over-determined).
    With a closed fermion loop (one fundamental flavour, S2 = 1/2) the value is divided by S2 and fitted with degree
    deg-1; the basis names then carry '*S2'."""
    Ns = (2, 3, 4, 5)
    vals = [colour_value(chain, fs, mode, N, loopchains) for N in Ns]
    if loopchains:
        assert len(loopchains) == 1
        vals = [(2 * a, 2 * b) for a, b in vals]
        deg -= 1
    import sympy as sp
    out = []
    for part in (0, 1):
        nb = len(basis_vals(2, deg, mode))
        M = sp.Matrix([[sp.Rational(b.numerator, b.denominator) for b in basis_vals(N, deg, mode)] for N in Ns])
        y = sp.Matrix([sp.Rational(v[part].numerator, v[part].denominator) for v in vals])
        c = M[:nb, :].LUsolve(y[:nb, :])
        assert (M * c - y) == sp.zeros(len(Ns), 1), ('colour fit failed', chain, fs, vals)
        out.append([Fr(int(x.p), int(x.q)) for x in c])
    return list(zip(out[0], out[1]))      # (re, im) per basis element


# ------------------------------------------------------------------ FORM strings
def cs(c):
    c = Fr(c)
    return '(%d)' % c.numerator if c.denominator == 1 else '(%d/%d)' % (c.numerator, c.denominator)


FULL = {'k1': 'KK1', 'k2': 'KK2', 'p': 'p'}
BAR = {'k1': 'kb1', 'k2': 'kb2', 'p': 'pb'}


def vidx(v, i):
    if not v:
        return '0'
    return '(' + '+'.join('%s*%s(%s)' % (cs(c), FULL[k], i) for k, c in sorted(v.items())) + ')'


def vslash(v, bm, line=1):
    names = BAR if bm else FULL
    if not v:
        return '0'
    return '(' + '+'.join('%s*g_(%d,%s)' % (cs(c), line, names[k]) for k, c in sorted(v.items())) + ')'


def vbidx(v, i):
    """barred momentum with a d-dim index: PBAR(i, full vector)"""
    if not v:
        return '0'
    return '(' + '+'.join('%s*PBAR(%s,%s)' % (cs(c), i, FULL[k]) for k, c in sorted(v.items())) + ')'


def vbdot(a, b):
    t = ['%s*%s.%s' % (cs(ca * cb), BAR[ka], BAR[kb]) for ka, ca in a.items() for kb, cb in b.items()]
    return '(' + '+'.join(t) + ')' if t else '0'


def vdot(a, b):
    t = ['%s*%s.%s' % (cs(ca * cb), FULL[ka], FULL[kb]) for ka, ca in a.items() for kb, cb in b.items()]
    return '(' + '+'.join(t) + ')' if t else '0'


CTOVER = {}


def ct_coeff(t, bm):
    if t in CTOVER:
        return CTOVER[t][1 if bm else 0]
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
    if t == '3s':          # refL5 ggg_ct: times f V (NDR) or f Vbar (BMHV)
        return '(cS2*((-2/3)*epi%s))' % ('+1/6' if bm else '')
    raise ValueError(t)


def dress_rule(t, q, ia, ib, di, bm):
    """two-point insertion X^{ia ib}(q) on a gluon line (Feynman-rule convention of 'Gs': vertex = i Pi), units a S2.
    'b': one-loop right-handed fermion bubble, exact in d:
         BMHV  X = -i S2 G_r [(2-d) qbar qbar + gbar (d/2 qbar^2 + qhat^2)]/(d-1)
         NDR   X = -i S2 G_r (d-2)/(d-1) (q^2 g - q q)
       with G_r = G(1,1)(-q^2)^-ep = ex(line)/ep.  The relative normalization is fixed by the pole cancellation against
       'Gs' (checked in check_dress.py) and the absolute one against the explicit two-loop graphs of calc/trackL8.
    's': BM's one-loop S2 GG counterterm, identical to the 'Gs' vertex rule below."""
    if t == 'b':
        if bm:
            qb2 = vbdot(q, q)
            qh2 = '(%s-%s)' % (vdot(q, q), vbdot(q, q))
            return ('(-i_)*cS2*epi*EXD%d*rat(1,3-2*ep)*((-2+2*ep)*%s*%s+PBAR(%s,%s)*((2-ep)*%s+%s))'
                    % (di, vbidx(q, ia), vbidx(q, ib), ia, ib, qb2, qh2))
        return ('(-i_)*cS2*epi*EXD%d*rat(2-2*ep,3-2*ep)*(%s*d_(%s,%s)-%s*%s)'
                % (di, vdot(q, q), ia, ib, vidx(q, ia), vidx(q, ib)))
    if t == 's':
        if bm:
            Tb = '(PBAR(%s,%s)*%s-%s*%s)' % (ia, ib, vbdot(q, q), vbidx(q, ia), vbidx(q, ib))
            tf = '0' if os.environ.get('L7_SW') else '5/6'
            return 'i_*cS2*((2/3*epi-%s)*%s+(1/3)*epi*PBAR(%s,%s)*(%s-%s)+(1/3)*PBAR(%s,%s)*%s)' % (
                tf, Tb, ia, ib, vdot(q, q), vbdot(q, q), ia, ib, vbdot(q, q))
        return 'i_*cS2*(2/3)*epi*(%s*d_(%s,%s)-%s*%s)' % (vdot(q, q), ia, ib, vidx(q, ia), vidx(q, ib))
    raise ValueError(t)


# ---------------------------------------------------------------- J5n: compact dressed gluon line
_DL = {}


def _dl_tensor(seq, bm):
    """D X_t1 D X_t2 ... D as a combination of the structures
       'g' g^{ab}, 'gb' gbar^{ab}, (x,y) x^a y^b with x, y in {'k', 'kb'}  (k = line momentum, kb = its barred part);
    coefficients are sympy expressions in den (= 1/q^2, Minkowski), QB2 (= qbar^2), xi, ep, epi, EX (insertion),
    R3 (= 1/(3-2ep)), cS2, I.  Contraction rules: k.k = 1/den, k.kb = kb.kb = QB2 (NDR: kb = k, gb = g)."""
    import sympy as sp
    den, QB2, xi_, ep_, epi_, EX, R3, cS2_ = sp.symbols('den QB2 xi ep epi EX R3 cS2')
    I = sp.I
    Q2 = 1 / den
    if not bm:
        QB2 = Q2
    c = 1 - xi_

    def dot(x, y):
        return Q2 if (x == 'k' and y == 'k') else QB2

    def barv(x):
        return 'kb' if bm else 'k'

    def mul(A, B):
        out = {}
        def add(k, v):
            out[k] = out.get(k, 0) + v
        for ka, va in A.items():
            for kb_, vb in B.items():
                v = va * vb
                if ka == 'g':
                    add(kb_, v)
                elif kb_ == 'g':
                    add(ka, v)
                elif ka == 'gb' and kb_ == 'gb':
                    add('gb', v)
                elif ka == 'gb':                     # gbar^{aj} y_j z^b
                    add((barv(kb_[0]), kb_[1]), v)
                elif kb_ == 'gb':                    # x^a y^j gbar_j^b
                    add((ka[0], barv(ka[1])), v)
                else:
                    add((ka[0], kb_[1]), v * dot(ka[1], kb_[0]))
        return {k: sp.expand(v) for k, v in out.items() if sp.expand(v) != 0}
    gb = 'gb' if bm else 'g'
    kb = 'kb' if bm else 'k'
    D = {'g': -I * den, ('k', 'k'): I * c * den ** 2}
    X = {}
    if bm:
        X['b'] = {(kb, kb): -I * cS2_ * epi_ * EX * R3 * (-2 + 2 * ep_),
                  gb: -I * cS2_ * epi_ * EX * R3 * ((2 - ep_) * QB2 + (Q2 - QB2))}
        tf = 0 if os.environ.get('L7_SW') else sp.Rational(5, 6)
        X['s'] = {gb: I * cS2_ * ((sp.Rational(2, 3) * epi_ - tf) * QB2 + sp.Rational(1, 3) * epi_ * (Q2 - QB2)
                                  + sp.Rational(1, 3) * QB2),
                  (kb, kb): -I * cS2_ * (sp.Rational(2, 3) * epi_ - tf)}
    else:
        X['b'] = {'g': -I * cS2_ * epi_ * EX * R3 * (2 - 2 * ep_) * Q2, ('k', 'k'): I * cS2_ * epi_ * EX * R3 * (2 - 2 * ep_)}
        X['s'] = {'g': I * cS2_ * sp.Rational(2, 3) * epi_ * Q2, ('k', 'k'): -I * cS2_ * sp.Rational(2, 3) * epi_}
    T = dict(D)
    for t in seq:
        T = mul(mul(T, X[t]), D)
    return T


def _form_coef(v, di):
    import sympy as sp
    v = sp.expand(v)
    txt = sp.sstr(v)
    txt = txt.replace('**', '^').replace('I', 'i_')
    txt = re.sub(r'\bden\b', 'den%d' % di, txt)
    txt = re.sub(r'\bEX\b', 'EXD%d' % di, txt)
    txt = re.sub(r'R3\^(\d+)', lambda m: 'rat(1,(3-2*ep)^%s)' % m.group(1), txt)
    txt = txt.replace('R3', 'rat(1,3-2*ep)')
    return txt


def dressed_line(seq, q, ia, ib, di, bm):
    key = (tuple(seq), bm, os.environ.get('L7_SW'))
    if key not in _DL:
        _DL[key] = _dl_tensor(seq, bm)
    T = _DL[key]
    vec = {'k': lambda i: vidx(q, i), 'kb': lambda i: vbidx(q, i)}
    parts = []
    for k, v in T.items():
        if k == 'g':
            st = 'd_(%s,%s)' % (ia, ib)
        elif k == 'gb':
            st = 'PBAR(%s,%s)' % (ia, ib)
        else:
            st = '%s*%s' % (vec[k[0]](ia), vec[k[1]](ib))
        coef = _form_coef(v, di).replace('QB2', vbdot(q, q) if bm else vdot(q, q))
        parts.append('(%s)*%s' % (coef, st))
    return '(' + '+'.join(parts) + ')'


class Built:
    pass


GHV = ('RGC', 'RGC2', 'CGC')


def cmode(func):
    """colour mode: the new vertices use the f^{XYZ} projection of GGG"""
    return 'GGG' if func in GHV + ('GGGE',) else func


def build(G, scheme, extmom, func):
    """func: 'V' vertex, 'S' fermion self-energy, 'G' ghost self-energy.  Returns Built with a list of terms
    (colour coefficient list over the basis, FORM numerator string without projector) and den powers."""
    bm = (scheme == 'B')
    mom = route(G, extmom)
    cnt = [0]

    def new(pref):
        cnt[0] += 1
        return '%s%d' % (pref, cnt[0])

    # indices of gluon legs, colour labels of edges
    gidx = {}
    col = {}
    for i, e in enumerate(G.edges):
        lab = 'E%d' % i
        if e['a'][0] in ('eg', 'ci', 'co') or e['b'][0] in ('eg', 'ci', 'co'):
            lab = 'X'
        if func == 'GGG' and (e['a'][0] in ('eg2', 'eg3') or e['b'][0] in ('eg2', 'eg3')):
            lab = {'eg2': 'Y', 'eg3': 'Z'}[e['a'][0] if e['a'][0] in ('eg2', 'eg3') else e['b'][0]]
        if func == 'GG' and (e['a'][0] == 'eg2' or e['b'][0] == 'eg2'):
            lab = 'X'
        if func in GHV:
            for end in ('a', 'b'):
                if e[end][0] in ('co', 'eg', 'ci'):
                    lab = {'co': 'X', 'eg': 'Y', 'ci': 'Z'}[e[end][0]]
        if func == 'GGGE' and (e['a'][0] in ('eg2', 'eg3') or e['b'][0] in ('eg2', 'eg3')):
            lab = {'eg2': 'Y', 'eg3': 'Z'}[e['a'][0] if e['a'][0] in ('eg2', 'eg3') else e['b'][0]]
        for end in ('a', 'b'):
            col[e[end]] = lab
        if e['kind'] == 'g':
            if e['a'][0] in EXTG:
                gidx[e['b']] = EXTG[e['a'][0]]
            else:
                gidx[e['a']] = new('ix')
                gidx[e['b']] = new('ix')
    # two-point counterterm vertices are colour-diagonal: identify the labels of their two edges
    for n, t in G.ntype.items():
        if t in ('Gg', 'Ck', 'Gs'):
            l0, l1 = col[(n, 0)], col[(n, 1)]
            keep, drop = (l0, l1) if l0 in ('X', 'Y', 'Z') else (l1, l0)
            for k in col:
                if col[k] == drop:
                    col[k] = keep
    dens = {}
    fac = ['i_^%d' % G.loops]
    nprop = 0
    for i, e in enumerate(G.edges):
        if e['a'][0] in G.extern or e['b'][0] in G.extern:
            continue
        r = mom[i]
        di = fam_index(r, G.loops)
        nprop += 1
        if e['kind'] == 'g':
            ia, ib = gidx[e['a']], gidx[e['b']]
            seq = getattr(G, 'dress', {}).get(i, ())
            if not seq:
                fac.append('(-i_)*(d_(%s,%s)-(1-xi)*%s*%s*den%d)*den%d' % (ia, ib, vidx(r, ia), vidx(r, ib), di, di))
            elif not os.environ.get('J5N_CHAIN'):
                fac.append(dressed_line(seq, r, ia, ib, di, bm))
            else:
                ends = [ia]
                for _ in seq:
                    ends += [new('ix'), new('ix')]
                ends.append(ib)
                for k in range(len(seq) + 1):
                    a_, b_ = ends[2 * k], ends[2 * k + 1]
                    fac.append('(-i_)*(d_(%s,%s)-(1-xi)*%s*%s*den%d)*den%d' % (a_, b_, vidx(r, a_), vidx(r, b_), di, di))
                    if k < len(seq):
                        fac.append(dress_rule(seq[k], r, ends[2 * k + 1], ends[2 * k + 2], di, bm))
        elif e['kind'] == 'c':
            fac.append('i_*den%d' % di)
        # fermion propagators are put on the line below

    def edge_of(node, leg):
        for i, e in enumerate(G.edges):
            if e['a'] == (node, leg):
                return i, 'a'
            if e['b'] == (node, leg):
                return i, 'b'
        raise KeyError((node, leg))

    def incoming(node, leg):
        i, end = edge_of(node, leg)
        return mom[i] if end == 'b' else vneg(mom[i])

    fs = []                 # colour f-triples common to all terms
    terms4 = None           # four-gluon vertex: list of (extra f-triples, lorentz string)
    for n, t in G.ntype.items():
        if t == '3' and n in getattr(G, 'ct3s', ()):
            t = '3s'
        if t in ('3', '3c'):
            ids = [gidx[(n, l)] for l in range(3)]
            ks = [incoming(n, l) for l in range(3)]
            fs.append(tuple(col[(n, l)] for l in range(3)))
            fac.append('(d_(%s,%s)*%s+d_(%s,%s)*%s+d_(%s,%s)*%s)' % (
                ids[0], ids[1], vidx(vsub(ks[0], ks[1]), ids[2]),
                ids[1], ids[2], vidx(vsub(ks[1], ks[2]), ids[0]),
                ids[2], ids[0], vidx(vsub(ks[2], ks[0]), ids[1])))
            if t == '3c':
                fac.append(ct_coeff(t, bm))
        elif t == '3s':
            ids = [gidx[(n, l)] for l in range(3)]
            ks = [incoming(n, l) for l in range(3)]
            fs.append(tuple(col[(n, l)] for l in range(3)))
            if bm:     # barred tree structure (refL5: f Vbar)
                fac.append('(PBAR(%s,%s)*%s+PBAR(%s,%s)*%s+PBAR(%s,%s)*%s)' % (
                    ids[0], ids[1], vbidx(vsub(ks[0], ks[1]), ids[2]),
                    ids[1], ids[2], vbidx(vsub(ks[1], ks[2]), ids[0]),
                    ids[2], ids[0], vbidx(vsub(ks[2], ks[0]), ids[1])))
            else:
                fac.append('(d_(%s,%s)*%s+d_(%s,%s)*%s+d_(%s,%s)*%s)' % (
                    ids[0], ids[1], vidx(vsub(ks[0], ks[1]), ids[2]),
                    ids[1], ids[2], vidx(vsub(ks[1], ks[2]), ids[0]),
                    ids[2], ids[0], vidx(vsub(ks[2], ks[0]), ids[1])))
            fac.append(ct_coeff(t, bm))
        elif t == 'Gs':
            # S2 part of BM's one-loop GG counterterm (refL5 gg_ct), units a S2:
            #   NDR  i (2/3)/ep T,  T = g q^2 - q q
            #   BMHV i [ (2/3/ep - 5/6) Tbar + (1/3)/ep gbar qhat^2 + (1/3) gbar qbar^2 ]
            i0, e0 = edge_of(n, 0)
            q = mom[i0]
            ia, ib = gidx[(n, 0)], gidx[(n, 1)]
            if bm:
                Tb = '(PBAR(%s,%s)*%s-%s*%s)' % (ia, ib, vbdot(q, q), vbidx(q, ia), vbidx(q, ib))
                ce = '0' if os.environ.get('L7_NO_CTE') else '(1/3)'      # sensitivity test: evanescent ct off
                tf = '0' if os.environ.get('L7_SW') else '5/6'    # SW (2312.11291) convention: no transverse finite term
                fac.append('i_*cS2*((2/3*epi-%s)*%s+%s*epi*PBAR(%s,%s)*(%s-%s)+(1/3)*PBAR(%s,%s)*%s)' % (tf,
                    Tb, ce, ia, ib, vdot(q, q), vbdot(q, q), ia, ib, vbdot(q, q)))
            else:
                fac.append('i_*cS2*(2/3)*epi*(%s*d_(%s,%s)-%s*%s)' % (vdot(q, q), ia, ib, vidx(q, ia), vidx(q, ib)))
        elif t in ('4', '4s'):
            assert terms4 is None
            m_, n_, r_, s_ = [gidx[(n, l)] for l in range(4)]
            a_, b_, c_, d_ = [col[(n, l)] for l in range(4)]
            ee = 'Q%s' % n
            gname = 'PBAR' if (t == '4s' and bm) else 'd_'
            g = lambda x, y: '%s(%s,%s)' % (gname, x, y)
            terms4 = [([(a_, b_, ee), (c_, d_, ee)], [], '(-i_)*(%s*%s-%s*%s)' % (g(m_, r_), g(n_, s_), g(m_, s_), g(n_, r_))),
                      ([(a_, c_, ee), (b_, d_, ee)], [], '(-i_)*(%s*%s-%s*%s)' % (g(m_, n_), g(r_, s_), g(m_, s_), g(n_, r_))),
                      ([(a_, d_, ee), (b_, c_, ee)], [], '(-i_)*(%s*%s-%s*%s)' % (g(m_, n_), g(r_, s_), g(m_, r_), g(n_, s_)))]
            if t == '4s':
                fac.append('(cS2*(-2/3)*epi)')
        elif t == '4t':
            # BM 2004.14398 eq. (FiniteCT1Loop): (g^2/16pi^2) g^2 Tr_R[T^a T^b T^c T^d]/12 Gbar^a.Gbar^b Gbar^c.Gbar^d;
            # vertex i (1/12) sum_{sigma in S4} Tr[T^s0 T^s1 T^s2 T^s3] gbar^{s0 s1} gbar^{s2 s3}  (BMHV only)
            assert terms4 is None
            ids = [gidx[(n, l)] for l in range(4)]
            cl = [col[(n, l)] for l in range(4)]
            terms4 = []
            for sg in itertools.permutations(range(4)):
                terms4.append(([], [[cl[sg[0]], cl[sg[1]], cl[sg[2]], cl[sg[3]]]],
                               '(1/12)*i_*PBAR(%s,%s)*PBAR(%s,%s)' % (ids[sg[0]], ids[sg[1]], ids[sg[2]], ids[sg[3]])))
            if not bm:
                terms4 = []
        elif t in ('C', 'Cv'):
            # legs: 0 cb (ghost leaves), 1 c (ghost enters), 2 gluon
            i0, end0 = edge_of(n, 0)
            assert end0 == 'a'
            pout = mom[i0]
            fs.append((col[(n, 0)], col[(n, 2)], col[(n, 1)]))
            if func in ('RGC', 'RGC2') and G.edges[i0]['b'][0] == 'co':
                fac.append('(-1)*d_(rhoext,%s)' % gidx[(n, 2)])       # rho^alpha f G_alpha c  (antighost equation)
            else:
                fac.append('(-1)*%s' % vidx(pout, gidx[(n, 2)]))
            if t == 'Cv':
                fac.append(ct_coeff(t, bm))
        elif t == 'Ck':
            i0, _ = edge_of(n, 0)
            q = mom[i0]
            fac.append('i_*%s*%s' % (vdot(q, q), ct_coeff(t, bm)))
        elif t == 'Gg':
            i0, e0 = edge_of(n, 0)
            q = mom[i0]
            ia, ib = gidx[(n, 0)], gidx[(n, 1)]
            fac.append('i_*(-%s*d_(%s,%s)+%s*%s)*%s' % (vdot(q, q), ia, ib, vidx(q, ia), vidx(q, ib), ct_coeff(t, bm)))
    # fermion line
    chain = []
    line = []
    lidx = []
    if 'ei' in G.extern:
        nodes = fermion_line(G)
        for pos, n in enumerate(nodes):
            t = G.ntype[n]
            i_in, _ = edge_of(n, 0 if t in SRC else 1)   # edge entering through the psi leg (momentum along the arrow)
            if t in SRC:
                chain.append(col[(n, 1)])
                line.append('gi_(1)' + ('*' + ct_coeff(t, bm) if t == 'Rv' else ''))
            elif t in ('F', 'Fv'):
                gi = gidx[(n, 2)]
                if bm:
                    m = new('lm')
                    lidx.append(m)
                    line.append('i_*g_(1,%s)*PBAR(%s,%s)' % (m, m, gi))
                else:
                    line.append('i_*g_(1,%s)' % gi)
                chain.append(col[(n, 2)])
                if t == 'Fv':
                    line.append(ct_coeff(t, bm))
            elif t == 'Fk':
                line.append('i_*%s*%s' % (vslash(mom[i_in], bm), ct_coeff(t, bm)))
            if pos < len(nodes) - 1:
                q = mom[i_in]
                line.append('i_*%s*den%d' % (vslash(q, bm), fam_index(q, G.loops)))
    # closed fermion loops (cls 'S'): Dirac line 2, (-1) x (1/2) [P_R, odd part dropped]
    loopchains = []
    lfac = []
    for lp in (fermion_loops(G) if getattr(G, 'cls', 'P') in ('S', 'Q') else []):
        lc = []
        for n in lp:
            t = G.ntype[n]
            assert t in ('F', 'Fv', 'Fk')
            i_in, _ = edge_of(n, 1)
            q = mom[i_in]
            if t == 'Fk':
                lfac.append('i_*%s*%s' % (vslash(q, bm, 2), ct_coeff(t, bm)))
            else:
                gi = gidx[(n, 2)]
                if bm:
                    m = new('lm')
                    lfac.append('i_*g_(2,%s)*PBAR(%s,%s)' % (m, m, gi))
                else:
                    lfac.append('i_*g_(2,%s)' % gi)
                lc.append(col[(n, 2)])
                if t == 'Fv':
                    lfac.append(ct_coeff(t, bm))
            lfac.append('i_*%s*den%d' % (vslash(q, bm, 2), fam_index(q, G.loops)))
        lfac.append('(-1/2)')
        loopchains.append(lc)
    if lfac:
        line.append('*'.join(lfac))
    sign = (-1) ** ghost_loops(G)
    B = Built()
    B.G = G
    B.mom = mom
    B.nloops = G.loops
    B.pref = '(%s)*(%s)' % (cs(G.weight * sign), '*'.join(fac))
    B.line = '*'.join(line) if line else '1'
    nct = sum(1 for t in G.ntype.values() if t in CT)
    deg = G.loops                      # colour degree of the diagram itself (counterterm scalars via cC2, cCA)
    B.terms = []
    haslc = bool(loopchains)
    grouped = {}
    for extra_f, extra_lc, lor in (terms4 if terms4 is not None else [([], [], '1')]):
        dg = deg + (1 if extra_lc else 0)          # an explicit Tr_R carries one more colour factor (S2 x ...)
        cf = fit_colour(chain, fs + extra_f, cmode(func), dg, loopchains + extra_lc)
        haslc = bool(loopchains + extra_lc)
        # L9: terms with the same Lorentz structure (the 24 permutations of BM's finite quartic vertex give only 3
        # distinct PBAR pairings) are merged by adding their colour coefficients (exact)
        prs = re.findall(r'PBAR\((\w+),(\w+)\)', lor) if lor.startswith('(1/12)') else None
        key = ('4t', tuple(sorted(tuple(sorted(p_)) for p_ in prs))) if prs else ('x', len(grouped), lor)
        if key in grouped:
            old_cf = grouped[key][0]
            grouped[key] = ([(a[0] + b_[0], a[1] + b_[1]) for a, b_ in zip(old_cf, cf)], grouped[key][1])
        else:
            if prs:
                lor = '(1/12)*i_*' + '*'.join('PBAR(%s,%s)' % p_ for p_ in key[1])
            grouped[key] = (cf, lor)
    B.terms = list(grouped.values())
    B.basis = basis_names(deg - (1 if loopchains else 0), cmode(func))
    if haslc:
        B.basis = [b + '*S2' for b in B.basis]
    B.nct = nct
    B.label = describe(G, mom)
    return B


def describe(G, mom):
    def vs(v):
        return '+'.join('%s%s' % ('' if c == 1 else ('-' if c == -1 else str(c)), k) for k, c in sorted(v.items())) or '0'
    cont = ','.join('%s%s' % (t, '' if n == 1 else 'x%d' % n) for t, n in sorted(G.content.items()))
    ed = ' '.join('%s:%s>%s[%s]' % (e['kind'], e['a'][0], e['b'][0], vs(mom[i])) for i, e in enumerate(G.edges))
    return '{%s} w=%s  %s' % (cont, G.weight, ed)


# ------------------------------------------------------------------ FORM program
HDR = open(os.path.join(HERE, '..', 'trackM4', 'form_hdr.txt')).read()
HDR = re.sub(r'#: WorkSpace \S+', '#: WorkSpace ' + os.environ.get('J5N_WS', '40M'), HDR)   # J5n: 10M overflows


LAMORD = 2       # truncation order in lam = sqrt(eta); 4 for the GG hat-hat structures, 0 for phat = 0
EPMAX = 1        # ep order kept by parse()
MSBAR = 4        # Forcer msbarexpand depth


def exmap(nden):
    """EXD<i>^n -> ex(p<i>,..,p<i>) (n times), all merged into one ex(...)"""
    out = []
    for i in range(1, nden + 1):
        for n in (3, 2, 1):
            out.append('id EXD%d^%d = ex(%s);' % (i, n, ','.join(['p%d' % i] * n)))
    out.append('repeat;\n id ex(?a)*ex(?b) = ex(?a,?b);\nendrepeat;')
    return '\n'.join(out)


def form_program(exprs, scheme, nloops, outfile, hdr=HDR):
    """exprs: list of (name, string).
    BMHV with p = pbar + phat (L7).  Euclidean dot products (p^2 = 1): F_ij = k_i.k_j, F_ip = k_i.p = alpha_i,
    eta = lam^2 = phat^2/p^2.  Write k_i = alpha_i p + x_i, x_i orthogonal to p, isotropic in the (d-1)-dim
    complement with Gram G_ij = F_ij - F_ip F_jp.  Inside that complement the m = d-4 dimensional subspace
    H_old = H' + w (w = unit vector in the (pbar, phat) plane orthogonal to p, H' = hat space orthogonal to phat)
    plays the role of the old hat space: h_ij = x_i.x_j restricted to H_old has the Track-L5/L6 conditional moments
    HM (hatmom.h).  With t_i = x_i.w,  w.uhat = sqrt(1-eta):
        khat_i.khat_j = h_ij - eta t_i t_j + eta a_i a_j + sqrt(eta(1-eta)) (a_i t_j + a_j t_i)
        khat_i.phat   = eta a_i + sqrt(eta(1-eta)) t_i ,   phat^2 = eta,   pbar^2 = 1 - eta
    and, given h, x restricted to H_old is isotropic there:  E[t_i t_j | h] = h_ij / m  (odd moments vanish).
    Truncation at O(eta): lam(:2) with sqrt(eta(1-eta)) -> lam (the correction is O(lam^3))."""
    bm = (scheme == 'B')
    body = '\n'.join('L %s = %s;' % (nm, s) for nm, s in exprs)
    js = sorted(set(re.findall(r'\bix\d+\b', body)), key=lambda s: int(s[2:]))
    ms = sorted(set(re.findall(r'\blm\d+\b', body)), key=lambda s: int(s[2:]))
    L = [hdr.rstrip(), '#include- forcer.h',
         'S xi,epi,dd,cC2,cCA,cS2,F11,F12,F22,F1p,F2p,G11,G12,G22,h11,h12,h22,H11,H12,H22,Hp1,Hp2,t1,t2;',
         'S lam(:%d);' % max(LAMORD, 0),
         '#include- hatmom.h', 'S den1,...,den5,EXD1,...,EXD5;', 'V KK1,KK2,kb1,kb2,p,pb,ph;', 'CF PBAR;',
         'I wq1,wq2,wq3;', 'I muext=dd,nuext=dd,rhoext=dd%s;' % ''.join(',%s=dd' % j for j in js)]
    if bm:
        L.append('I muprj=4%s;' % ''.join(',%s=4' % m for m in ms))
        L.append('Set L4: muprj%s;' % ''.join(',%s' % m for m in ms))
    else:
        L.append('I muprj=dd;')
    L.append(body)
    if bm:
        bar = {'KK1': 'kb1', 'KK2': 'kb2', 'p': 'pb', 'ph': None}
        vv = []
        for x, bx in bar.items():
            for y, by in bar.items():
                vv.append('id PBAR(%s,%s) = %s;' % (x, y, '0' if (bx is None or by is None) else '%s.%s' % (bx, by)))
        vi = []
        for x, bx in bar.items():
            vi.append('id PBAR(wq1?L4,%s) = %s;' % (x, '0' if bx is None else '%s(wq1)' % bx))
            vi.append('id PBAR(%s,wq1?L4) = %s;' % (x, '0' if bx is None else '%s(wq1)' % bx))
        L.append('repeat;\n id PBAR(wq1?,wq3?)*PBAR(wq2?,wq3?) = PBAR(wq1,wq2);\n'
                 ' id PBAR(wq1?,wq3?)*PBAR(wq3?,wq2?) = PBAR(wq1,wq2);\n'
                 ' id PBAR(wq3?,wq1?)*PBAR(wq3?,wq2?) = PBAR(wq1,wq2);\n'
                 ' id PBAR(wq1?,wq1?) = 4;\nendrepeat;')
        L.append('\n'.join(vv))
        L.append('id PBAR(wq1?L4,wq2?L4) = d_(wq1,wq2);')
        L.append('\n'.join(vi))
        L.append('.sort')
        L.append('#$bad = 0;\nif (count(PBAR,1)) $bad = 1;\n.sort\n#if `$bad\' != 0\n#message LEFTOVERPBAR\n#terminate\n#endif')
        L.append('trace4,1;\ntrace4,2;')
    else:
        L.append('tracen,1;\ntracen,2;')
    L.append('.sort')
    if bm:
        L.append('id KK1.kb1 = kb1.kb1; id KK1.kb2 = kb1.kb2; id KK2.kb1 = kb1.kb2; id KK2.kb2 = kb2.kb2;\n'
                 'id KK1.pb = kb1.pb; id KK2.pb = kb2.pb; id p.kb1 = kb1.pb; id p.kb2 = kb2.pb; id p.pb = pb.pb;\n'
                 'id ph.kb1 = 0; id ph.kb2 = 0; id ph.pb = 0;')
        L.append('id kb1.kb1 = -(F11-H11); id kb1.kb2 = -(F12-H12); id kb2.kb2 = -(F22-H22); '
                 'id kb1.pb = -(F1p-Hp1); id kb2.pb = -(F2p-Hp2); id pb.pb = -(1-lam^2);')
        L.append('id KK1.ph = -Hp1; id KK2.ph = -Hp2; id p.ph = -lam^2; id ph.ph = -lam^2;')
    L.append('id KK1.KK1 = -F11; id KK1.KK2 = -F12; id KK2.KK2 = -F22; id KK1.p = -F1p; id KK2.p = -F2p; id p.p = -1;')
    L.append('id dd = 4-2*ep;')
    L.append('.sort')
    if bm:
        sq = '(lam-lam^3/2)' if LAMORD >= 3 else 'lam'        # sqrt(eta(1-eta)) = lam sqrt(1-lam^2)
        L.append(('id H11 = h11 + lam^2*(F1p^2-t1^2) + 2*SQ*F1p*t1;\n'
                  'id H12 = h12 + lam^2*(F1p*F2p-t1*t2) + SQ*(F1p*t2+F2p*t1);\n'
                  'id H22 = h22 + lam^2*(F2p^2-t2^2) + 2*SQ*F2p*t2;\n'
                  'id Hp1 = lam^2*F1p + SQ*t1;\nid Hp2 = lam^2*F2p + SQ*t2;\n.sort').replace('SQ', sq))
        if LAMORD >= 4:
            # E[t_i t_j t_k t_l | h] = (h_ij h_kl + h_ik h_jl + h_il h_jk) / (m (m+2)),  m = -2 ep
            q = 'rat(1,(-2*ep)*(2-2*ep))'
            L.append('id t1^4 = 3*h11^2*%s;\nid t1^3*t2 = 3*h11*h12*%s;\nid t1^2*t2^2 = (h11*h22+2*h12^2)*%s;\n'
                     'id t1*t2^3 = 3*h12*h22*%s;\nid t2^4 = 3*h22^2*%s;\n.sort' % (q, q, q, q, q))
        L.append('id t1^2 = h11*rat(-1,2*ep);\nid t2^2 = h22*rat(-1,2*ep);\nid t1*t2 = h12*rat(-1,2*ep);\n'
                 'id t1 = 0;\nid t2 = 0;\n.sort')
    L.append('Multiply h11*h12*h22;\nid h11^n1?*h12^n2?*h22^n3? = HM(n1-1,n2-1,n3-1);')
    L.append('id G11 = F11 - F1p^2; id G12 = F12 - F1p*F2p; id G22 = F22 - F2p^2;\n.sort')
    if nloops == 2:
        L.append('id F11 = p1.p1; id F12 = p1.p3; id F22 = p3.p3; id F1p = p1.Q; id F2p = p3.Q;')
        L.append('id den1^n? = (-1)^n*p1.p1^-n; id den2^n? = (-1)^n*p2.p2^-n; id den3^n? = (-1)^n*p3.p3^-n; '
                 'id den4^n? = (-1)^n*p4.p4^-n; id den5^n? = (-1)^n*p5.p5^-n;')
        L.append('Multiply vx(Q,-p1,-p2)*vx(p1,-p3,-p5)*vx(p2,p5,-p4)*vx(p3,p4,-Q);')
        L.append(exmap(5))
    else:
        L.append('id F11 = p1.p1; id F1p = p1.Q;')
        L.append('id den1^n? = (-1)^n*p1.p1^-n; id den2^n? = (-1)^n*p2.p2^-n;')
        L.append('Multiply vx(Q,-p1,-p2)*vx(p1,p2,-Q);')
        L.append(exmap(2))
    L.append('.sort')
    L.append('#$bad = 0;\nif (match(HM(?a))||count(EXD1,1,EXD2,1,EXD3,1,EXD4,1,EXD5,1,KK1,1,KK2,1,kb1,1,kb2,1,p,1,pb,1,ph,1,h11,1,h12,1,h22,1,G11,1,G12,1,G22,1,'
             'H11,1,H12,1,H22,1,Hp1,1,Hp2,1,t1,1,t2,1,'
             'F11,1,F12,1,F22,1,F1p,1,F2p,1,den1,1,den2,1,den3,1,den4,1,den5,1)) $bad = 1;\n.sort\n'
             '#if `$bad\' != 0\n#message LEFTOVER\n#terminate\n#endif')
    L.append('#call Forcer(msbarexpand=%d,keepzeta2%s)\nB ep;' % (MSBAR, (',polyratfunexpand=' + os.environ['J5N_PRFE']) if os.environ.get('J5N_PRFE') else '') + '\n.sort\nFormat nospaces;\nFormat 250;')
    for nm, _ in exprs:
        L.append('#write <%s> "%s=%%E;", %s' % (outfile, nm, nm))
    L.append('.end')
    return '\n'.join(L) + '\n'


def run_form(prog, tag):
    os.makedirs(FW, exist_ok=True)
    fn = os.path.join(FW, tag + '.frm')
    open(fn, 'w').write(prog)
    out = os.path.join(FW, tag + '.res')
    if os.path.exists(out):
        os.remove(out)
    env = dict(os.environ, OMP_NUM_THREADS='1')
    fj = os.path.join(HERE, 'forcer_j5n')            # J5n: patched forcer.h first (see forcer_j5n/forcer.h)
    ln = os.path.join(fj, 'forcer')
    if os.path.lexists(ln) and not os.path.exists(ln):
        os.remove(ln)
    if not os.path.exists(ln):
        os.symlink(os.path.join(FORCER, 'forcer'), ln)
    r = subprocess.run([FORM, '-q', '-p', fj + ':' + FORCER + ':' + HERE, tag + '.frm'], cwd=FW, capture_output=True, text=True,
                       env=env)
    open(os.path.join(FW, tag + '.log'), 'w').write(r.stdout + r.stderr)
    if r.returncode != 0 or not os.path.exists(out):
        sys.stderr.write(r.stdout[-3000:] + r.stderr[-2000:])
        raise RuntimeError('FORM failed: ' + tag)
    return open(out).read()


def truncate_ep(ex, nmax):
    """drop the top-level brackets ep^n*(...) with n > nmax from a FORM expression printed with 'B ep'"""
    terms, depth, start = [], 0, 0
    for i, ch in enumerate(ex):
        if ch == '(':
            depth += 1
        elif ch == ')':
            depth -= 1
        elif ch in '+-' and depth == 0 and i > start and ex[i - 1] not in '^*(':
            terms.append(ex[start:i])
            start = i
    terms.append(ex[start:])
    keep = []
    for t in terms:
        mm = re.match(r'^[+-]?ep(\^(-?\d+))?\*', t)
        power = 0
        if mm:
            power = int(mm.group(2)) if mm.group(2) else 1
        elif re.match(r'^[+-]?ep(\^(-?\d+))?$', t):
            mm2 = re.match(r'^[+-]?ep(\^(-?\d+))?$', t)
            power = int(mm2.group(2)) if mm2.group(2) else 1
        if power <= nmax:
            keep.append(t)
    return ''.join(keep) if keep else '0'


def parse(res):
    import sympy as sp
    loc = {s: sp.Symbol(s) for s in ('ep', 'xi', 'z2', 'z3', 'z4', 'z5', 'epi', 'cC2', 'cCA', 'cS2', 'lam')}
    out = {}
    for stmt in res.replace('\n', '').replace(' ', '').split(';'):
        if not stmt:
            continue
        nm, ex = stmt.split('=', 1)
        ex = truncate_ep(ex, EPMAX)
        out[nm] = sp.sympify(ex.replace('^', '**').replace('i_', 'I'), locals=loc)
    return out


PROJ = {'V': {'P1': '(1/i_)*(1/4)*g_(1,muprj)*%s', 'P2': '(1/i_)*(-1/4)*g_(1,%P)*p(muext)',
              'P3': '(1/i_)*(-1/4)*g_(1,%P)*ph(muext)'},
        'S': {'P1': '(i_/4)*g_(1,%P)'},
        'G': {'P1': '(i_)'},
        'R': {'P1': '(1/4)*gi_(1)'},
        # gluon two-point: projections of the sum of diagrams X^{mu nu} = i Pi^{mu nu} (no i removed here)
        'GG': {'Pgb': 'PBAR(muext,nuext)', 'Pgh': '(d_(muext,nuext)-PBAR(muext,nuext))', 'Pbb': '(p(muext)-ph(muext))*(p(nuext)-ph(nuext))',
               'Phh': 'ph(muext)*ph(nuext)', 'Pbh': '(p(muext)-ph(muext))*ph(nuext)', 'Phb': 'ph(muext)*(p(nuext)-ph(nuext))'},
        # three-gluon vertex at (p,-p,0): X^{mu nu rho} f^{abc}, barred external indices in BMHV
        'GGG': {'Q1': '%G(muext,nuext)*p(rhoext)', 'Q2': '%G(muext,rhoext)*p(nuext)', 'Q3': '%G(nuext,rhoext)*p(muext)',
                'Q4': 'p(muext)*p(nuext)*p(rhoext)'}}
GBMHVONLY = ('Pgh', 'Phh', 'Pbh', 'Phb')
# rho^alpha(p) G^mu c vertex (alpha = rhoext, gluon index muext): same six projections as GG
PROJ['RGC'] = {'Pgb': 'PBAR(rhoext,muext)', 'Pgh': '(d_(rhoext,muext)-PBAR(rhoext,muext))',
               'Pbb': '(p(rhoext)-ph(rhoext))*(p(muext)-ph(muext))', 'Phh': 'ph(rhoext)*ph(muext)',
               'Pbh': '(p(rhoext)-ph(rhoext))*ph(muext)', 'Phb': 'ph(rhoext)*(p(muext)-ph(muext))'}
PROJ['RGC2'] = PROJ['RGC']
# cbar(p) G^mu(0) c(p): Gamma^mu = cb pbar^mu + ch phat^mu
PROJ['CGC'] = {'Pb': '(p(muext)-ph(muext))', 'Ph': 'ph(muext)'}
# GGG at (p,-p,0), d-dim external indices (mu, nu, rho) = (muext, nuext, rhoext); metric type Y, vector type X:
#   A_XY = g_Y(mu,nu) v_X(rho), B1_XY = g_Y(mu,rho) v_X(nu), B2_XY = g_Y(nu,rho) v_X(mu), V_abc = v_a(mu) v_b(nu) v_c(rho)
#   g_b = gbar, g_h = ghat, v_b = pbar, v_h = phat.  Sectors by the number of phat's: n=0 (A,B1,B2 _bb,_bh; V_bbb),
#   n=1 (A,B1,B2 _hb,_hh; V_bbh, V_bhb, V_hbb), n=2 (V_hhb, V_hbh, V_bhh); V_hhh (n=3) is not needed at O(eta).
_GT = {'b': 'PBAR(%s,%s)', 'h': '(d_(%s,%s)-PBAR(%s,%s))'}
_VT = {'b': '(p(%s)-ph(%s))', 'h': 'ph(%s)'}


def _g(t, a, b):
    return _GT[t] % ((a, b) if t == 'b' else (a, b, a, b))


def _v(t, a):
    return _VT[t] % ((a, a) if t == 'b' else (a,))


GGGE_STRUCT = {}
for _X in 'bh':
    for _Y in 'bh':
        GGGE_STRUCT['A%s%s' % (_X, _Y)] = (('g', _Y, 0, 1), ('v', _X, 2))
        GGGE_STRUCT['B1%s%s' % (_X, _Y)] = (('g', _Y, 0, 2), ('v', _X, 1))
        GGGE_STRUCT['B2%s%s' % (_X, _Y)] = (('g', _Y, 1, 2), ('v', _X, 0))
for _abc in ('bbb', 'bbh', 'bhb', 'hbb', 'hhb', 'hbh', 'bhh'):
    GGGE_STRUCT['V' + _abc] = tuple(('v', _abc[i], i) for i in range(3))
_IDX = ('muext', 'nuext', 'rhoext')
PROJ['GGGE'] = {}
for _k, _st in GGGE_STRUCT.items():
    PROJ['GGGE'][_k] = '*'.join(_g(f[1], _IDX[f[2]], _IDX[f[3]]) if f[0] == 'g' else _v(f[1], _IDX[f[2]]) for f in _st)



def projector(func, pn, scheme):
    """BMHV: the external Dirac structure is barred (pbar); P3 projects on phat^mu pbar-slash (BMHV only)"""
    s = PROJ[func][pn]
    if func == 'GG' and scheme == 'N':
        return s.replace('PBAR', 'd_').replace('-ph(muext)', '').replace('-ph(nuext)', '')
    if func == 'GGG':
        return s.replace('%G', 'PBAR' if scheme == 'B' else 'd_')
    if func == 'CGC' and scheme == 'N':          # J5n: NDR cbar G c (d-dim, no phat)
        return {'Pb': 'p(muext)'}[pn]
    if func in ('GGGE', 'RGC', 'RGC2', 'CGC'):
        assert scheme == 'B'
        return s
    if '%s' in s:
        s = s % ('PBAR(muprj,muext)' if scheme == 'B' else 'd_(muprj,muext)')
    return s.replace('%P', 'pb' if scheme == 'B' else 'p')


def projs(func, scheme):
    if func == 'GG':
        return [k for k in PROJ[func] if scheme == 'B' or k not in GBMHVONLY]
    if func in ('GGGE', 'RGC', 'RGC2', 'CGC'):
        sel = os.environ.get('L9_PROJ')            # optional subset (comma separated) for chunked runs
        return [k for k in PROJ[func] if not sel or k in sel.split(',')]
    return [k for k in PROJ[func] if scheme == 'B' or k != 'P3']

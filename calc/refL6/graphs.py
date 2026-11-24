"""refL6 graph generator (own code; nothing imported from calc/trackL*, calc/refL*).

Graphs are built from labelled half-edge matchings (fermion line = ordering of the fermion vertices, ghosts = bijection
of ghost half-edges, gluons = perfect matching), de-duplicated with networkx (VF2) isomorphism, and weighted by
1/|Aut|, |Aut| = (# node automorphisms fixing the externals) x prod (parallel-edge multiplicity)!.  Self-loops
(scaleless) are not generated.  Only 1PI connected graphs with all fermion vertices on the open line.
"""
import itertools
from fractions import Fraction as Fr
import networkx as nx
from networkx.algorithms import isomorphism as iso
import sympy as sp

# vertex type: (half-edge kinds, g power, is counterterm)
VT = {'F': (('fin', 'fout', 'g'), 1, False),
      'Fv': (('fin', 'fout', 'g'), 1, True),
      'Fk': (('fin', 'fout'), 0, True),
      '3': (('g', 'g', 'g'), 1, False),
      '3c': (('g', 'g', 'g'), 1, True),
      '4': (('g', 'g', 'g', 'g'), 2, False),
      'C': (('cout', 'cin', 'g'), 1, False),      # cout = antighost leg (ghost line leaves), cin = ghost leg
      'Cv': (('cout', 'cin', 'g'), 1, True),
      'Ck': (('cout', 'cin'), 0, True),
      'Gg': (('g', 'g'), 0, True)}
EXTK = {'Xpsi': 'fout', 'Xpsibar': 'fin', 'Xg': 'g', 'Xc': 'cout', 'Xcb': 'cin'}
FERM = ('F', 'Fv', 'Fk')


def contents(externals, loops, nct, maxn=6):
    """vertex multisets: loops = topological loops, nct counterterm vertices"""
    E = len(externals)
    gp = E - 2 + 2 * loops          # counterterm vertices count like their tree vertices
    types = list(VT)
    out = []
    nfext = 1 if 'Xpsi' in externals else 0
    ngext = 1 if 'Xc' in externals else 0

    def rec(i, cur):
        if i == len(types):
            c = {t: n for t, n in cur.items() if n}
            if sum(n for t, n in c.items() if VT[t][2]) != nct:
                return
            if sum(VT[t][1] * n for t, n in c.items()) != gp:
                return
            legs = sum(len(VT[t][0]) * n for t, n in c.items()) + E
            if legs % 2:
                return
            I = legs // 2 - E
            V = sum(c.values())
            if I - V + 1 != loops:
                return
            nf = sum(n for t, n in c.items() if t in FERM)
            if nfext and nf == 0:
                return
            if not nfext and nf:
                return
            out.append(c)
            return
        t = types[i]
        for n in range(0, maxn + 1):
            cur[t] = n
            if sum(VT[x][1] * cur[x] for x in cur) > gp:
                break
            if sum(cur[x] for x in cur if VT[x][2]) > nct:
                break
            rec(i + 1, cur)
        cur[t] = 0

    rec(0, {})
    return out


class Graph:
    pass


def _build_nx(nodes, edges):
    G = nx.DiGraph()
    for n, t in nodes.items():
        G.add_node(n, t=(t if t not in EXTK else n))
    for (kind, u, v, hu, hv) in edges:
        if kind == 'g':
            for a, b in ((u, v), (v, u)):
                if not G.has_edge(a, b):
                    G.add_edge(a, b, c={})
                G[a][b]['c']['g'] = G[a][b]['c'].get('g', 0) + 1
        else:
            if not G.has_edge(u, v):
                G.add_edge(u, v, c={})
            G[u][v]['c'][kind] = G[u][v]['c'].get(kind, 0) + 1
            if not G.has_edge(v, u):
                G.add_edge(v, u, c={})
    return G


def _nm(a, b):
    return a['t'] == b['t']


def _em(a, b):
    return a['c'] == b['c']


def connected_after(nodes, edges, skip=None):
    adj = {n: set() for n in nodes}
    for i, (k, u, v, hu, hv) in enumerate(edges):
        if i == skip:
            continue
        adj[u].add(v)
        adj[v].add(u)
    start = next(iter(nodes))
    seen = {start}
    st = [start]
    while st:
        x = st.pop()
        for y in adj[x]:
            if y not in seen:
                seen.add(y)
                st.append(y)
    return len(seen) == len(nodes)


def enumerate_graphs(externals, content):
    nodes = {x: x for x in externals}
    for t in sorted(content):
        for n in range(content[t]):
            nodes['%s_%d' % (t, n)] = t
    halves = {}
    for n, t in nodes.items():
        kinds = (EXTK[t],) if t in EXTK else VT[t][0]
        for li, k in enumerate(kinds):
            halves.setdefault(k, []).append((n, li))
    if len(halves.get('fin', [])) != len(halves.get('fout', [])):
        return []
    if len(halves.get('cin', [])) != len(halves.get('cout', [])):
        return []
    if len(halves.get('g', [])) % 2:
        return []
    # fermion line orderings
    fverts = [n for n, t in nodes.items() if t in FERM]
    flines = []
    if fverts:
        for perm in itertools.permutations(fverts):
            seq = ['Xpsi'] + list(perm) + ['Xpsibar']
            ed = []
            for a, b in zip(seq[:-1], seq[1:]):
                ha = 0 if a == 'Xpsi' else 1          # fout leg index of internal fermion vertex = 1
                hb = 0 if b == 'Xpsibar' else 0       # fin leg index = 0
                ed.append(('f', a, b, ha, hb))
            flines.append(ed)
    else:
        flines = [[]]
    couts = halves.get('cout', [])
    cins = halves.get('cin', [])
    clist = []
    for perm in itertools.permutations(range(len(cins))):
        ed = []
        ok = True
        for i, j in enumerate(perm):
            u, hu = couts[i]
            v, hv = cins[j]
            if u == v:
                ok = False
                break
            ed.append(('c', u, v, hu, hv))
        if ok:
            clist.append(ed)
    gh = halves.get('g', [])

    def matchings(lst):
        if not lst:
            yield []
            return
        a = lst[0]
        for i in range(1, len(lst)):
            b = lst[i]
            if a[0] == b[0]:
                continue
            if a[0] in EXTK and b[0] in EXTK:
                continue
            rest = lst[1:i] + lst[i + 1:]
            for m in matchings(rest):
                yield [(a, b)] + m

    reps = []          # (nxgraph, edges)
    buckets = {}
    for fe in flines:
        for ce in clist:
            for gm in matchings(gh):
                edges = list(fe) + list(ce) + [('g', a[0], b[0], a[1], b[1]) for a, b in gm]
                # externals must not be joined directly; connected; 1PI
                if any(u in EXTK and v in EXTK for (_, u, v, _, _) in edges):
                    continue
                if not connected_after(nodes, edges):
                    continue
                bad = False
                for i, (k, u, v, hu, hv) in enumerate(edges):
                    if u in EXTK or v in EXTK:
                        continue
                    if not connected_after(nodes, edges, skip=i):
                        bad = True
                        break
                if bad:
                    continue
                G = _build_nx(nodes, edges)
                h = nx.weisfeiler_lehman_graph_hash(nx.Graph(G), node_attr=None) + str(sorted(
                    (G.nodes[n]['t'], G.degree(n)) for n in G))
                found = False
                for (G2, e2) in buckets.get(h, []):
                    if iso.DiGraphMatcher(G, G2, node_match=_nm, edge_match=_em).is_isomorphic():
                        found = True
                        break
                if not found:
                    buckets.setdefault(h, []).append((G, edges))
                    reps.append((G, edges))
    out = []
    for G, edges in reps:
        naut = sum(1 for _ in iso.DiGraphMatcher(G, G, node_match=_nm, edge_match=_em).isomorphisms_iter())
        mult = 1
        cnt = {}
        for (k, u, v, hu, hv) in edges:
            key = (k, u, v) if k != 'g' else (k,) + tuple(sorted((u, v)))
            cnt[key] = cnt.get(key, 0) + 1
        for c in cnt.values():
            mult *= sp.factorial(c)
        g = Graph()
        g.nodes, g.edges, g.externals = dict(nodes), list(edges), list(externals)
        g.weight = Fr(1, int(naut * mult))
        g.content = dict(content)
        out.append(g)
    return out


def ghost_loops(g):
    nxt = {}
    for (k, u, v, hu, hv) in g.edges:
        if k == 'c':
            nxt[u] = v
    seen = set()
    n = 0
    for s in nxt:
        if s in seen or s in EXTK:
            continue
        path = [s]
        cur = nxt[s]
        while cur in nxt and cur not in path and cur not in EXTK:
            path.append(cur)
            cur = nxt[cur]
        if cur == s:
            n += 1
        seen.update(path)
    return n


# ------------------------------------------------------------------ momenta
k1, k2, P = sp.symbols('k1 k2 P')


def route(g, inject):
    """inject: {external node: momentum flowing INTO the diagram through that leg (sympy in P)}.
    returns list of momenta (sympy linear in k1, k2, P) per edge, along the edge orientation u -> v"""
    internal = [n for n in g.nodes if n not in EXTK]
    ie = [i for i, e in enumerate(g.edges) if e[1] not in EXTK and e[2] not in EXTK]
    # spanning tree of the internal graph
    T = nx.Graph()
    T.add_nodes_from(internal)
    tree, chords = [], []
    uf = {n: n for n in internal}

    def find(x):
        while uf[x] != x:
            uf[x] = uf[uf[x]]
            x = uf[x]
        return x
    for i in ie:
        _, u, v, _, _ = g.edges[i]
        ru, rv = find(u), find(v)
        if ru != rv:
            uf[ru] = rv
            tree.append(i)
        else:
            chords.append(i)
    loops = len(chords)
    mom = {}
    for i, e in enumerate(g.edges):
        if e[1] in EXTK:
            mom[i] = inject[e[1]]
        elif e[2] in EXTK:
            mom[i] = -inject[e[2]]          # momentum along u -> external = outflow = - inflow
    ks = [k1, k2][:loops]
    for c, kk in zip(chords, ks):
        mom[c] = kk
    unk = {i: sp.Symbol('q%d' % i) for i in tree}
    for i in tree:
        mom[i] = unk[i]
    eqs = []
    for n in internal:
        tot = 0
        for i, e in enumerate(g.edges):
            if e[2] == n:
                tot += mom[i]
            if e[1] == n:
                tot -= mom[i]
        eqs.append(tot)
    sol = sp.solve(eqs, list(unk.values()), dict=True)
    assert len(sol) == 1, 'routing'
    sol = sol[0]
    out = [sp.expand(sp.sympify(mom[i]).subs(sol)) for i in range(len(g.edges))]
    for n in internal:      # conservation check
        tot = 0
        for i, e in enumerate(g.edges):
            if e[2] == n:
                tot += out[i]
            if e[1] == n:
                tot -= out[i]
        assert sp.expand(tot) == 0
    # rank check: internal momenta span the loop momenta
    if loops:
        M = sp.Matrix([[sp.expand(out[i]).coeff(kk) for kk in ks] for i in ie])
        assert M.rank() == loops, 'routing rank'
    return out, loops

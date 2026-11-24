"""SC6 graph generator (own construction; nothing imported from other tracks).

Construction ("one cycle with beads"), proved in derivation/trackSC2/secondcodes_batch5.tex, Sec. 2:
  * a 1PI one-loop graph with external gluons is ONE cycle of beads, every bead carrying its external legs directly
    (gluon cycle: V3 [1 ext], V4 [2 ext], counterterm beads Gs [0], V3s [1], V4s, V4t [2]; ghost cycle: C [1];
    fermion cycle: F, Fv [1], Fk [0]);
  * a 1PI two-loop graph with exactly one closed fermion loop becomes, after contracting the fermion cycle to a
    blob B, a bridgeless one-loop graph, i.e. again one cycle of beads with exactly one bead B (B carries any number
    of external legs and two cycle legs); for a cycle of length 1 the two cycle legs of B are joined by one gluon
    (the internal gluon of the fermion loop).  Ghosts cannot appear (a ghost line needs its own loop), and no
    S2 counterterm of the ghost sector exists at one loop.
  The blob is expanded into F vertices in every directed cyclic order of its legs.  Every graph is generated
  (with repetitions), reduced to a canonical form by brute-force relabelling of the internal nodes, and weighted by
  1/|Aut| with |Aut| = (# type-preserving node permutations fixing the edge multiset) x prod(parallel gluon edges)!.
Momentum routing onto the Forcer kite family {k1, p-k1, k2, p-k2, k1-k2} (two loops) or {k1, p-k1} (one loop) by
search over chords; graphs with no p-dependent line are scaleless and dropped.
Colour: explicit SU(N) tensors (fundamental representation for the fermion, generalized Gell-Mann generators,
f^{abc} = -2i Tr([T^a,T^b]T^c)), contracted numerically with numpy for N = 2..6 and fitted to a colour basis.
"""
import itertools
from fractions import Fraction as Fr
import numpy as np

GLUE = {'V3': 1, 'V4': 2, 'Gs': 0, 'V3s': 1, 'V4s': 2, 'V4t': 2}
CTBEADS = ('Gs', 'V3s', 'V4s', 'V4t')


class Graph:
    def __init__(self, nodes, edges):
        self.nodes = list(nodes)          # node types; externals 'E1','E2','E3'
        self.edges = list(edges)          # (kind, u, v); kind 'g' undirected, 'f'/'c' directed u -> v

    def key(self):
        return canonical(self)[0]


def _perm_groups(nodes):
    groups = {}
    for i, t in enumerate(nodes):
        groups.setdefault(t, []).append(i)
    return groups


def _relabel(edges, mp):
    out = []
    for (k, u, v) in edges:
        u2, v2 = mp[u], mp[v]
        if k == 'g' and u2 > v2:
            u2, v2 = v2, u2
        out.append((k, u2, v2))
    return tuple(sorted(out))


def canonical(G):
    """canonical edge tuple (nodes sorted by type, then best permutation) and |Aut|"""
    order = sorted(range(len(G.nodes)), key=lambda i: G.nodes[i])
    types = [G.nodes[i] for i in order]
    base = {old: new for new, old in enumerate(order)}
    edges = _relabel(G.edges, base)
    groups = _perm_groups(types)
    glist = list(groups.values())
    best, naut = None, 0
    ident = None
    for combo in itertools.product(*[itertools.permutations(g) for g in glist]):
        mp = {}
        for g, pg in zip(glist, combo):
            for a_, b_ in zip(g, pg):
                mp[a_] = b_
        e2 = _relabel(edges, mp)
        if ident is None:
            ident = _relabel(edges, {i: i for i in range(len(types))})
        if e2 == ident:
            naut += 1
        if best is None or e2 < best:
            best = e2
    # parallel gluon edges
    mult = {}
    for e in ident:
        if e[0] == 'g':
            mult[e] = mult.get(e, 0) + 1
    fac = 1
    for v in mult.values():
        for j in range(2, v + 1):
            fac *= j
    return (tuple(types), best), naut * fac


# ---------------------------------------------------------------------------------------------- construction
def _ext_assignments(exts, counts):
    """all ways to give each bead its externals (ordered beads, counts per bead)"""
    out = []
    for perm in itertools.permutations(exts):
        pos, ok, asg = 0, True, []
        for cnt in counts:
            asg.append(tuple(sorted(perm[pos:pos + cnt])))
            pos += cnt
        out.append(tuple(asg))
    return sorted(set(out))


def _add(nodes, t):
    nodes.append(t)
    return len(nodes) - 1


def gluon_cycle(exts, beads, extasg):
    """beads: list of bead types (one may be 'B'); extasg: externals per bead.  Returns list of Graphs."""
    k = len(beads)
    results = []
    # blob orders
    bpos = [i for i, t in enumerate(beads) if t == 'B']
    assert len(bpos) <= 1
    if bpos:
        ib = bpos[0]
        bext = list(extasg[ib])
        legs = ['y'] + bext
        orders = [('x',) + tuple(o) for o in itertools.permutations(legs)]
    else:
        orders = [None]
    for order in orders:
        nodes = []
        edges = []
        enode = {}
        for e in exts:
            enode[e] = _add(nodes, e)
        bead_node = {}
        Fx = Fy = None
        for i, t in enumerate(beads):
            if t == 'B':
                fn = {}
                for leg in order:
                    fn[leg] = _add(nodes, 'F')
                r = len(order)
                for j in range(r):
                    edges.append(('f', fn[order[j]], fn[order[(j + 1) % r]]))
                for e in extasg[i]:
                    edges.append(('g', min(enode[e], fn[e]), max(enode[e], fn[e])))
                Fx, Fy = fn['x'], fn['y']
                bead_node[i] = None
            else:
                n = _add(nodes, t)
                bead_node[i] = n
                for e in extasg[i]:
                    edges.append(('g', min(enode[e], n), max(enode[e], n)))
        # cycle edges: bead i -> bead i+1; for the blob, x leg connects to the previous bead, y to the next
        if k == 1:
            assert beads[0] == 'B'
            edges.append(('g', min(Fx, Fy), max(Fx, Fy)))
        else:
            for i in range(k):
                j = (i + 1) % k
                a_ = bead_node[i] if beads[i] != 'B' else Fy
                b_ = bead_node[j] if beads[j] != 'B' else Fx
                edges.append(('g', min(a_, b_), max(a_, b_)))
        results.append(Graph(nodes, edges))
    return results


def directed_cycle(exts, beads, extasg, kind):
    """fermion ('f') or ghost ('c') cycle, beads in flow order"""
    nodes, edges, enode = [], [], {}
    for e in exts:
        enode[e] = _add(nodes, e)
    ids = []
    for i, t in enumerate(beads):
        n = _add(nodes, t)
        ids.append(n)
        for e in extasg[i]:
            edges.append(('g', min(enode[e], n), max(enode[e], n)))
    k = len(beads)
    for i in range(k):
        edges.append((kind, ids[i], ids[(i + 1) % k]))
    return Graph(nodes, edges)


def generate(exts, cls):
    """cls: 'YM1' one-loop pure gauge (gluon + ghost); 'F1' one-loop fermion loop; 'CT1' one-loop with one S2
    counterterm (gluon cycle with one Gs/V3s/V4s/V4t bead, or fermion cycle with one Fk/Fv bead);
    'S2' two-loop with one fermion loop."""
    E = len(exts)
    raw = []
    if cls in ('YM1', 'CT1', 'S2'):
        pool = ['V3', 'V4'] + (list(CTBEADS) if cls == 'CT1' else []) + (['B'] if cls == 'S2' else [])
        for k in range(1, E + 2):
            for beads in itertools.product(pool, repeat=k):
                nB = beads.count('B')
                nct = sum(beads.count(t) for t in CTBEADS)
                if cls == 'S2' and nB != 1:
                    continue
                if cls == 'CT1' and nct != 1:
                    continue
                if k == 1 and beads[0] != 'B':
                    continue                     # gluon tadpoles: scaleless
                fixed = sum(GLUE[t] for t in beads if t != 'B')
                if cls == 'S2':
                    nb_ext = E - fixed
                    if nb_ext < 0:
                        continue
                    counts = [GLUE[t] if t != 'B' else nb_ext for t in beads]
                else:
                    if fixed != E:
                        continue
                    counts = [GLUE[t] for t in beads]
                for asg in _ext_assignments(exts, counts):
                    raw += gluon_cycle(exts, list(beads), asg)
    if cls == 'YM1':
        for k in range(2, E + 1):
            if k != E:
                continue
            for asg in _ext_assignments(exts, [1] * k):
                raw.append(directed_cycle(exts, ['C'] * k, asg, 'c'))
    if cls in ('F1', 'CT1'):
        fpool = ['F'] if cls == 'F1' else ['F', 'Fv', 'Fk']
        for k in range(2, E + 2):
            for beads in itertools.product(fpool, repeat=k):
                nct = beads.count('Fv') + beads.count('Fk')
                if cls == 'F1' and nct:
                    continue
                if cls == 'CT1' and nct != 1:
                    continue
                counts = [0 if t == 'Fk' else 1 for t in beads]
                if sum(counts) != E:
                    continue
                for asg in _ext_assignments(exts, counts):
                    raw.append(directed_cycle(exts, list(beads), asg, 'f'))
    uniq = {}
    for G in raw:
        (key, naut) = canonical(G)
        if key not in uniq:
            uniq[key] = (G, Fr(1, naut))
    return [(G, w) for (G, w) in uniq.values()]


# ---------------------------------------------------------------------------------------------- routing
EXTMOM = {'E1': {'p': 1}, 'E2': {'p': -1}, 'E3': {}}


def vadd(*vs):
    out = {}
    for v in vs:
        for k, c in v.items():
            out[k] = out.get(k, 0) + c
    return {k: c for k, c in out.items() if c}


def vscale(v, s):
    return {k: c * s for k, c in v.items() if c * s}


FAM2 = {1: {'k1': 1}, 2: {'p': 1, 'k1': -1}, 3: {'k2': 1}, 4: {'p': 1, 'k2': -1}, 5: {'k1': 1, 'k2': -1}}
FAM1 = {1: {'k1': 1}, 2: {'p': 1, 'k1': -1}}


def fam_of(q, L):
    fam = FAM2 if L == 2 else FAM1
    for j, f in fam.items():
        if q == f or q == vscale(f, -1):
            return j
    return None


def route(G):
    """returns (L, list of momenta per edge (in the stored direction), list of family index per internal edge)"""
    ext = {i for i, t in enumerate(G.nodes) if t.startswith('E')}
    internal = [i for i, (k, u, v) in enumerate(G.edges) if u not in ext and v not in ext]
    inodes = [i for i in range(len(G.nodes)) if i not in ext]
    L = len(internal) - len(inodes) + 1
    lm = ['k1', 'k2'][:L]
    for chords in itertools.permutations(internal, L):
        tree = [e for e in internal if e not in chords]
        for signs in itertools.product((1, -1), repeat=L):
            for shifts in itertools.product((0, 1, -1), repeat=L):
                mom = {}
                for e, ext_ in enumerate(G.edges):
                    k, u, v = ext_
                    if u in ext:
                        mom[e] = EXTMOM[G.nodes[u]]
                    elif v in ext:
                        mom[e] = vscale(EXTMOM[G.nodes[v]], -1)
                for j, e in enumerate(chords):
                    mom[e] = vadd({lm[j]: signs[j]}, {'p': shifts[j]} if shifts[j] else {})
                ok = _solve_tree(G, mom, tree, inodes)
                if not ok:
                    continue
                fams = {}
                good = True
                for e in internal:
                    f = fam_of(mom[e], L)
                    if f is None:
                        good = False
                        break
                    fams[e] = f
                if good:
                    return L, mom, fams
    raise RuntimeError('no routing')


def _solve_tree(G, mom, tree, inodes):
    todo = set(tree)
    changed = True
    while todo and changed:
        changed = False
        for n in inodes:
            unknown = [e for e in todo if n in (G.edges[e][1], G.edges[e][2])]
            if len(unknown) != 1:
                continue
            e0 = unknown[0]
            tot = {}
            for e, (k, u, v) in enumerate(G.edges):
                if e == e0 or e not in mom:
                    continue
                if v == n:
                    tot = vadd(tot, mom[e])
                if u == n:
                    tot = vadd(tot, vscale(mom[e], -1))
            k, u, v = G.edges[e0]
            # conservation: incoming total + (into n via e0) = 0
            mom[e0] = vscale(tot, -1) if v == n else tot
            todo.discard(e0)
            changed = True
    if todo:
        return False
    for n in inodes:
        tot = {}
        for e, (k, u, v) in enumerate(G.edges):
            if v == n:
                tot = vadd(tot, mom[e])
            if u == n:
                tot = vadd(tot, vscale(mom[e], -1))
        if tot:
            return False
    return True


def scaleless(G, mom, fams):
    return all('p' not in mom[e] for e in fams)


# ---------------------------------------------------------------------------------------------- colour
_gen = {}


def generators(N):
    if N in _gen:
        return _gen[N]
    Ts = []
    for i in range(N):
        for j in range(i + 1, N):
            M = np.zeros((N, N), complex); M[i, j] = M[j, i] = 0.5; Ts.append(M)
            M = np.zeros((N, N), complex); M[i, j] = -0.5j; M[j, i] = 0.5j; Ts.append(M)
    for l in range(1, N):
        M = np.zeros((N, N), complex)
        for i in range(l):
            M[i, i] = 1
        M[l, l] = -l
        M *= 1 / np.sqrt(2 * l * (l + 1))
        Ts.append(M)
    T = np.array(Ts)                              # (NA, N, N)
    f = -2j * (np.einsum('aij,bjk,cki->abc', T, T, T) - np.einsum('bij,ajk,cki->abc', T, T, T))
    assert np.allclose(f.imag, 0)
    f = f.real
    _gen[N] = (T, f)
    return T, f


def colour_value(net, ext_labels, proj, N):
    """net: list of ('f', (l1,l2,l3)) | ('tr', (l1,...,ln)) | ('delta', (l1,l2)); labels are strings.
    proj: 'GG' -> contract ext with delta/NA; 'GGG' -> with f/(CA NA)."""
    T, f = generators(N)
    NA = N * N - 1
    letters = {}
    pool = iter('abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ')

    def L(x):
        if x not in letters:
            letters[x] = next(pool)
        return letters[x]

    ops, subs = [], []
    for kind, labs in net:
        if kind == 'f':
            ops.append(f); subs.append(''.join(L(x) for x in labs))
        elif kind == 'delta':
            ops.append(np.eye(NA)); subs.append(''.join(L(x) for x in labs))
        elif kind == 'tr':
            n = len(labs)
            fl = ['@fund%d_%d' % (id(labs), j) for j in range(n)]
            for j in range(n):
                ops.append(T); subs.append(L(labs[j]) + L(fl[j]) + L(fl[(j + 1) % n]))
        else:
            raise ValueError(kind)
    if proj == 'GG':
        ops.append(np.eye(NA) / NA); subs.append(L(ext_labels[0]) + L(ext_labels[1]))
    else:
        ops.append(f / (N * NA)); subs.append(''.join(L(x) for x in ext_labels))
    expr = ','.join(subs) + '->'
    path = np.einsum_path(expr, *ops, optimize=('greedy', 1e10))[0]
    val = np.einsum(expr, *ops, optimize=path)
    val = complex(val)
    return val


BASES = {'S2': lambda N: [0.5], 'CA': lambda N: [N], 'C2S2,CAS2': lambda N: [(N * N - 1) / (2 * N) * 0.5, N * 0.5],
         'CA2': lambda N: [N * N]}


def fit_colour(net, ext_labels, proj, bases):
    Ns = [2, 3, 4, 5, 6]
    vals = [colour_value(net, ext_labels, proj, N) for N in Ns]
    if max(abs(v.imag) for v in vals) > 1e-9:
        # imaginary colour (e.g. Tr[TTT] f): keep as i * real
        im = True
        vals_r = [v.imag for v in vals]
        assert max(abs(v.real) for v in vals) < 1e-9
    else:
        im = False
        vals_r = [v.real for v in vals]
    if max(abs(v) for v in vals_r) < 1e-11:
        return {}, im
    for bname in bases:
        A = np.array([BASES[bname](N) for N in Ns])
        sol, res, rk, sv = np.linalg.lstsq(A, np.array(vals_r), rcond=None)
        resid = np.max(np.abs(A @ sol - np.array(vals_r)))
        if resid < 1e-9:
            cf = [Fr(x).limit_denominator(2000) for x in sol]
            chk = np.max(np.abs(A @ np.array([float(x) for x in cf]) - np.array(vals_r)))
            if chk < 1e-9:
                names = bname.split(',')
                return {names[i]: cf[i] for i in range(len(names)) if cf[i] != 0}, im
    raise RuntimeError('colour fit failed: %s' % vals_r)

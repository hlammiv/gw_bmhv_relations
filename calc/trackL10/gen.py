"""Track L10 (GG5): independent generator for the two-loop BMHV three-gluon vertex in the S2 colours, written from
scratch (nothing imported from calc/trackL*/refL*).  Purpose: second code for the mixed-index evanescent
counterterms M_bh = (dbar G~hat) Ghat Gbar and M_hb = (dhat G~bar) Gbar Ghat of E21/L9, with two kinematics.

Method (differs from L9 = phat-expansion to O(eta) with Wishart hat moments and linear systems over 19 structures):
  * external momenta purely barred, p = pbar; an evanescent momentum enters only linearly, as t*e (t^2 = 0):
        K1: legs (p + t e, -p - t e, 0)          K2: legs (p, -p - t e, t e)
    e = ph (hat vector) for M_hb, M_hh;  e = qb (barred, orthogonal to p) for M_bh in K2.
  * external hatted indices are projected with the hat metric GH or contracted with e itself; pairs of e are
    averaged exactly:  (ph.a)(ph.b) -> h ahat.bhat/m,   (qb.a)(qb.b) -> hq (abar.bbar - a.p b.p/p^2)/(nb-1);
  * loop hat components by orthogonal Weingarten calculus (moments.py), m = d-4 and nb = d-m kept as independent
    symbols mh, dd-mh until the analysis;
  * the fermion loop: (-1) x (1/2) [P_R -> 1/2, gamma5-odd part is pure d^{abc} after summing orientations and
    drops out of the f^{abc} projection] x d-dim tracen of gamma^{j} PB(j,i) and (kslash - khslash);
  * colour: explicit SU(N) fundamental tensors, N = 2..5, fitted on S2 C_A, S2 C2 (fermion loop) or C_A
    (Yang-Mills loop with an S2 counterterm); fit checked on the extra N.
Feynman rules (Minkowski, couplings stripped; standard Peskin-type conventions):
  gluon propagator -i[g - (1-xi) q q/q^2]/q^2;  fermion propagator i qslash/q^2 (numerator barred by P_R);
  three-gluon f^{abc}[g^{12}(k1-k2)^3 + cyclic] (incoming k);  four-gluon -i[f^{12e}f^{34e}(g13 g24 - g14 g23)+...];
  fermion vertex i gammabar^mu T^a;  each loop i x (Euclidean MSbar integral), a = g^2/16pi^2.
BM (2004.14398) one-loop S2 counterterms, units a S2 (model definition, as stated in trackL_gauge_evanescent.tex):
  Gs  i[(2/(3ep) - cT) Tbar + ce/(3ep) gbar qhat^2 + (1/3) gbar qbar^2],  Tbar = gbar qbar^2 - qbar qbar,
      BM: cT = 5/6, ce = 1 (kept symbolic here);
  3s  (-2/(3ep) + c3) x barred tree cubic, BM c3 = 1/6;   4s  -2/(3ep) x barred tree quartic;
  4t  c4 (i/12) sum_{S4} Tr_R[T T T T] gbar gbar  (BM's finite quartic, c4 = 1);  c3, c4 symbolic (GG5 revision)
  Fv  (-xi C2 - (3+xi)/4 C_A)/ep x barred fermion vertex;  Fk  (-xi/ep + (5+xi)/6) C2 x i qbarslash.
"""
import itertools, os, pickle, sys
from fractions import Fraction as Fr
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))

# name: (legs, g-power incl. +2 for a counterterm, leg symmetry, is_ct)
VT = {'F': (('fb', 'f', 'g'), 1, 1, 0),
      '3': (('g', 'g', 'g'), 1, 6, 0),
      '4': (('g', 'g', 'g', 'g'), 2, 24, 0),
      'Gs': (('g', 'g'), 2, 2, 1),
      '3s': (('g', 'g', 'g'), 3, 6, 1),
      '4s': (('g', 'g', 'g', 'g'), 4, 24, 1),
      '4t': (('g', 'g', 'g', 'g'), 4, 24, 1),
      'Fv': (('fb', 'f', 'g'), 3, 1, 1),
      'Fk': (('fb', 'f'), 2, 1, 1),
      'C': (('fb', 'f', 'g'), 1, 1, 0)}     # ghost vertex (one-loop check only): legs cbar (out), c (in), gluon
BARRED = ('F', 'Fv', '3s', '4s', '4t')      # vertices whose gluon indices are barred
S2CT = ('Gs', '3s', '4s', '4t')
FCT = ('Fv', 'Fk')
EXTN = ('E1', 'E2', 'E3')


# ------------------------------------------------------------------ contents and Wick enumeration
def contents(power):
    out = []
    tree = ('F', '3', '4')
    for nF in range(0, 6):
        for n3 in range(0, 6):
            for n4 in range(0, 3):
                base = nF + n3 + 2 * n4
                for ct in (None,) + S2CT + FCT:
                    w = base + (VT[ct][1] if ct else 0)
                    if w != power:
                        continue
                    c = {}
                    for t, n in (('F', nF), ('3', n3), ('4', n4)):
                        if n:
                            c[t] = n
                    nfl = nF + (1 if ct in FCT else 0)
                    if ct is None and nF < 2:
                        continue
                    if ct in S2CT and nF:
                        continue
                    if ct in FCT and nfl < 2 and ct == 'Fv':
                        continue
                    if ct == 'Fk' and nF < 1:
                        continue
                    if ct:
                        c[ct] = 1
                    out.append(c)
    return out


class Graph:
    pass


def enumerate_graphs(content, loops):
    nodes = list(EXTN)
    ntype = {e: 'E' for e in EXTN}
    for t in sorted(content):
        for i in range(content[t]):
            n = '%s_%d' % (t, i)
            nodes.append(n)
            ntype[n] = t
    legs = [(e, 0, 'g') for e in EXTN]
    for n in nodes[3:]:
        for li, lt in enumerate(VT[ntype[n]][0]):
            legs.append((n, li, lt))
    ng = sum(1 for l in legs if l[2] == 'g')
    if ng % 2 or sum(1 for l in legs if l[2] == 'f') != sum(1 for l in legs if l[2] == 'fb'):
        return []
    nint = len(nodes) - 3
    I = len(legs) // 2 - 3
    if I - nint + 1 != loops:
        return []
    groups = {}
    for n in nodes[3:]:
        groups.setdefault(ntype[n], []).append(n)
    gl = [groups[t] for t in sorted(groups)]
    perms = []
    for combo in itertools.product(*[itertools.permutations(g) for g in gl]):
        mp = {e: e for e in EXTN}
        for g, pm in zip(gl, combo):
            mp.update(dict(zip(g, pm)))
        perms.append(mp)
    gleg = [i for i, l in enumerate(legs) if l[2] == 'g']
    fleg = [i for i, l in enumerate(legs) if l[2] == 'f']
    fbleg = [i for i, l in enumerate(legs) if l[2] == 'fb']
    classes = {}

    def canon(gp, fp):
        best = None
        for mp in perms:
            ed = []
            for a, b in gp:
                x, y = sorted((mp[legs[a][0]], mp[legs[b][0]]))
                ed.append(('g', x, y))
            for a, b in fp:          # a: psi leg (arrow enters), b: psibar leg (arrow leaves): arrow b -> a
                ed.append(('f', mp[legs[b][0]], mp[legs[a][0]]))
            ed = tuple(sorted(ed))
            if best is None or ed < best:
                best = ed
        return best

    def gmatch(free, acc, out):
        if not free:
            out.append(list(acc))
            return
        a = free[0]
        for j in range(1, len(free)):
            b = free[j]
            if legs[a][0] == legs[b][0]:
                continue                       # self-loop: scaleless
            if legs[a][0] in EXTN and legs[b][0] in EXTN:
                continue
            acc.append((a, b))
            gmatch(free[1:j] + free[j + 1:], acc, out)
            acc.pop()

    gms = []
    gmatch(gleg, [], gms)
    for fperm in itertools.permutations(fbleg):
        fp = list(zip(fleg, fperm))
        if any(legs[a][0] == legs[b][0] for a, b in fp):
            continue
        for gp in gms:
            k = canon(gp, fp)
            if k in classes:
                classes[k][0] += 1
            else:
                classes[k] = [1, gp, fp]
    norm = 1
    for t, g in groups.items():
        f = 1
        for i in range(2, len(g) + 1):
            f *= i
        norm *= f * VT[t][2] ** len(g)
    out = []
    for k, (cnt, gp, fp) in sorted(classes.items()):
        G = Graph()
        G.content = dict(content)
        G.loops = loops
        G.ntype = dict(ntype)
        G.weight = Fr(cnt, norm)
        G.edges = []
        for a, b in gp:
            la, lb = legs[a], legs[b]
            if lb[0] in EXTN:
                la, lb = lb, la
            G.edges.append(('g', (la[0], la[1]), (lb[0], lb[1])))
        for a, b in fp:
            G.edges.append(('f', (legs[b][0], legs[b][1]), (legs[a][0], legs[a][1])))   # from psibar-leg to psi-leg
        if good(G):
            out.append(G)
    return out


def connected(nodes, edges):
    nodes = list(nodes)
    seen = {nodes[0]}
    st = [nodes[0]]
    adj = {}
    for _, a, b in edges:
        adj.setdefault(a[0], []).append(b[0])
        adj.setdefault(b[0], []).append(a[0])
    while st:
        x = st.pop()
        for y in adj.get(x, []):
            if y not in seen:
                seen.add(y)
                st.append(y)
    return len(seen) == len(nodes)


def good(G):
    nodes = list(G.ntype)
    if not connected(nodes, G.edges):
        return False
    internal = [e for e in G.edges if e[1][0] not in EXTN and e[2][0] not in EXTN]
    for e in internal:
        if not connected(nodes, [x for x in G.edges if x is not e]):
            return False
    # exactly the intended class: S2 counterterm graphs have no fermion; others have exactly one fermion loop
    floops = fermion_loops(G)
    nf = sum(1 for t in G.ntype.values() if t in ('F', 'Fv', 'Fk'))
    if nf and (len(floops) != 1 or len(floops[0]) != nf):
        return False
    return True


def fermion_loops(G):
    """loops as lists of nodes in Dirac order (against the arrow): after node A comes the node B whose psibar leg
    feeds A's psi leg (arrow B -> A)"""
    prev = {}
    for k, a, b in G.edges:
        if k == 'f':
            prev[b[0]] = a[0]          # arrow a -> b: in Dirac order b is followed by a
    seen = set()
    out = []
    for n in prev:
        if n in seen:
            continue
        cyc = [n]
        seen.add(n)
        x = prev[n]
        while x != n:
            cyc.append(x)
            seen.add(x)
            x = prev[x]
        out.append(cyc)
    return out


# ------------------------------------------------------------------ momentum routing
_RCACHE = {}


def route(G, kin):
    key = (id(G), kin)
    if key not in _RCACHE:
        _RCACHE[key] = _route(G, kin)
    return _RCACHE[key]


def _route(G, kin):
    """edge momenta as dicts over {'k1','k2','P','E'}; kin 'K1': ext (P+E, -P-E, 0), 'K2': (P, -P-E, E).
    The E = 0 parts are mapped onto the family den1 k1, den2 k1-P, den3 k2, den4 k2-P, den5 k1-k2."""
    import sympy as sp
    ext = {'K1': {'E1': {'P': 1, 'E': 1}, 'E2': {'P': -1, 'E': -1}, 'E3': {}},
           'K2': {'E1': {'P': 1}, 'E2': {'P': -1, 'E': -1}, 'E3': {'E': 1}},
           'K0': {'E1': {'P': 1}, 'E2': {'P': -1}, 'E3': {}}}[kin]
    P, E, l1, l2 = sp.symbols('P E l1 l2')
    eint = [i for i, e in enumerate(G.edges) if e[1][0] not in EXTN]
    qs = {i: sp.Symbol('q%d' % i) for i in eint}
    eqs = []
    for n in G.ntype:
        if n in EXTN:
            continue
        s = 0
        for i, (k, a, b) in enumerate(G.edges):
            if a[0] in EXTN and b[0] == n:
                d = ext[a[0]]
                s += d.get('P', 0) * P + d.get('E', 0) * E
            elif i in qs:
                if b[0] == n:
                    s += qs[i]
                if a[0] == n:
                    s -= qs[i]
        eqs.append(s)
    sol = sp.solve(eqs, list(qs.values()), dict=True)[0]
    free = [q for q in qs.values() if q not in sol]
    assert len(free) == G.loops, (len(free), G.loops)
    base = {}
    for i, q in qs.items():
        ex = sol.get(q, q)
        if G.loops == 2:
            ex = ex.subs({free[0]: l1, free[1]: l2}, simultaneous=True)
        else:
            ex = ex.subs({free[0]: l1})
        base[i] = sp.expand(ex)
    k1, k2 = sp.symbols('k1 k2')
    if G.loops == 2:
        fam = {}
        for s in (1, -1):
            fam[s * k1] = (1, s); fam[s * (k1 - P)] = (2, s); fam[s * k2] = (3, s); fam[s * (k2 - P)] = (4, s)
            fam[s * (k1 - k2)] = (5, s)
        rng = (-1, 0, 1)
        cands = []
        for a, b, c, d in itertools.product(rng, repeat=4):
            if abs(a * d - b * c) != 1:
                continue
            for c1, c2 in itertools.product(rng, repeat=2):
                cands.append({l1: a * k1 + b * k2 + c1 * P, l2: c * k1 + d * k2 + c2 * P})
    else:
        fam = {k1: (1, 1), -k1: (1, -1), k1 - P: (2, 1), P - k1: (2, -1)}
        cands = [{l1: s * k1 + c * P} for s in (1, -1) for c in (-1, 0, 1)]
    for cd in cands:
        ok = True
        res = {}
        for i, ex in base.items():
            e0 = sp.expand(ex.subs(cd).subs(E, 0))
            if e0 not in fam:
                ok = False
                break
            full = sp.expand(ex.subs(cd))
            res[i] = (fam[e0][0], {str(s): int(full.coeff(s)) for s in (k1, k2, P, E) if full.coeff(s) != 0})
        if ok:
            return res
    raise RuntimeError('no routing')


# ------------------------------------------------------------------ colour
_TCACHE = {}


def su_n(N):
    if N in _TCACHE:
        return _TCACHE[N]
    T = []
    for i in range(N):
        for j in range(i + 1, N):
            M = np.zeros((N, N), complex); M[i, j] = M[j, i] = 0.5; T.append(M)
            M = np.zeros((N, N), complex); M[i, j] = -0.5j; M[j, i] = 0.5j; T.append(M)
    for k in range(1, N):
        M = np.zeros((N, N), complex)
        for i in range(k):
            M[i, i] = 1
        M[k, k] = -k
        T.append(M / np.sqrt(2 * k * (k + 1)))
    T = np.array(T)
    f = np.real(-2j * np.einsum('aij,bjk,cki->abc', T, T, T) + 2j * np.einsum('bij,ajk,cki->abc', T, T, T))
    _TCACHE[N] = (T, f)
    return T, f


def contract(subs, ops):
    """full contraction of a tensor network (every label appears exactly twice): greedy pairwise tensordot,
    always merging the pair with the smallest result"""
    T = [(list(s), o) for s, o in zip(subs, ops)]
    while len(T) > 1:
        best = None
        for i in range(len(T)):
            for j in range(i + 1, len(T)):
                sh = set(T[i][0]) & set(T[j][0])
                if not sh:
                    continue
                rest = [x for x in T[i][0] if x not in sh] + [x for x in T[j][0] if x not in sh]
                size = 1
                for x in T[i][0]:
                    if x not in sh:
                        size *= T[i][1].shape[T[i][0].index(x)]
                for x in T[j][0]:
                    if x not in sh:
                        size *= T[j][1].shape[T[j][0].index(x)]
                if best is None or size < best[0]:
                    best = (size, i, j, sorted(sh), rest)
        if best is None:          # disconnected pieces: multiply scalars
            (si, oi), (sj, oj) = T[0], T[1]
            T = [(si + sj, np.multiply.outer(oi, oj))] + T[2:]
            continue
        _, i, j, sh, rest = best
        (si, oi), (sj, oj) = T[i], T[j]
        # self-traces inside one operand are not expected (each label once per operand)
        ax_i = [si.index(x) for x in sh]
        ax_j = [sj.index(x) for x in sh]
        r = np.tensordot(oi, oj, axes=(ax_i, ax_j))
        T = [t for k, t in enumerate(T) if k not in (i, j)] + [(rest, r)]
    s, o = T[0]
    assert not s, s
    return complex(o)


def colour_value(N, fs, traces, ext=('a', 'b', 'c')):
    """fs: list of label triples (f^{xyz}); traces: list of label lists (Tr[T^x T^y ...]); contract the external
    labels with f^{abc}/(C_A N_A)"""
    T, f = su_n(N)
    letters = {}
    pool = iter('defghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ')

    def L(x):
        if x not in letters:
            letters[x] = next(pool)
        return letters[x]
    ops = []
    subs = []
    for tr in fs:
        subs.append(''.join(L(x) for x in tr)); ops.append(f.astype(complex))
    for tr in traces:
        # Tr[T^x1 ... T^xn]: chain of matrices
        idx = [L(('_m', id(tr), i)) for i in range(len(tr) + 1)]
        for i, x in enumerate(tr):
            ops.append(T)
            subs.append(L(x) + idx[i] + (idx[i + 1] if i + 1 < len(tr) else idx[0]))
    subs.append(''.join(L(x) for x in ext)); ops.append(f.astype(complex))
    val = contract(subs, ops)
    NA = N * N - 1
    return val / (N * NA)


def rationalize(z, tol=1e-9):
    re = Fr(z.real).limit_denominator(10000)
    im = Fr(z.imag).limit_denominator(10000)
    assert abs(float(re) - z.real) < tol and abs(float(im) - z.imag) < tol, z
    return re, im


_FCACHE = {}


def fit_colour(fs, traces, kind):
    key = (tuple(map(tuple, fs)), tuple(map(tuple, traces)), kind)
    if key not in _FCACHE:
        _FCACHE[key] = _fit_colour(fs, traces, kind)
    return _FCACHE[key]


def _fit_colour(fs, traces, kind):
    """kind 'FL': S2 (alpha C_A + beta C2) [two-loop fermion graphs], 'F1': S2 x number [one-loop fermion loop],
    'YM': C_A x number [YM loop with an S2 counterterm], 'T': tree.  Returns list of (symbol, (re, im))."""
    vals = {N: colour_value(N, fs, traces) for N in (2, 3, 4, 5)}
    S2 = 0.5
    if kind == 'FL':
        A = np.array([[S2 * N, S2 * (N * N - 1) / (2 * N)] for N in (2, 3)], complex)
        x = np.linalg.solve(A, np.array([vals[2], vals[3]]))
        for N in (4, 5):
            pred = x[0] * S2 * N + x[1] * S2 * (N * N - 1) / (2 * N)
            assert abs(pred - vals[N]) < 1e-9, ('colour fit', vals)
        return [('cCA', rationalize(x[0])), ('cC2', rationalize(x[1]))]
    if kind == 'F1':
        x = vals[2] / S2
        for N in (3, 4, 5):
            assert abs(x * S2 - vals[N]) < 1e-9, ('colour fit F1', vals)
        return [('1', rationalize(x))]
    if kind == 'YM':
        x = vals[2] / 2
        for N in (3, 4, 5):
            assert abs(x * N - vals[N]) < 1e-9, ('colour fit YM', vals)
        return [('cCA', rationalize(x))]
    if kind == 'T':
        x = vals[2]
        for N in (3, 4, 5):
            assert abs(x - vals[N]) < 1e-9
        return [('1', rationalize(x))]
    raise ValueError(kind)


def fit_colour_4t(fs, traces4, kind):
    """4t: the trace is the explicit Tr_R of the counterterm (S2-type); one Yang-Mills loop: basis S2 (a C_A + b C2)"""
    return fit_colour(fs, traces4, 'FL')


# ------------------------------------------------------------------ FORM expression of one graph
ETYPE = {'h': 'hat', 'b': 'bar'}


def _terms(v):
    return sorted(v.items())


def full_idx(v, i):
    t = []
    for k, c in _terms(v):
        t.append('%+d*%s(%s)' % (c, {'k1': 'k1', 'k2': 'k2', 'P': 'p', 'E': 't*e'}[k], i))
    return '(' + ''.join(t) + ')' if t else '0'


def bar_idx(v, i, et):
    t = []
    for k, c in _terms(v):
        if k in ('k1', 'k2'):
            t.append('%+d*(%s(%s)-%sh(%s))' % (c, k, i, k, i))
        elif k == 'P':
            t.append('%+d*p(%s)' % (c, i))
        elif k == 'E' and et == 'b':
            t.append('%+d*t*e(%s)' % (c, i))
    return '(' + ''.join(t) + ')' if t else '0'


def _vecs(v, which, et):
    """list of (coef, FORM vector name) for the full / barred / hat part"""
    out = []
    for k, c in _terms(v):
        if k in ('k1', 'k2'):
            if which in ('full', 'bar'):
                out.append((c, k))
            if which in ('bar',):
                out.append((-c, k + 'h'))
            if which == 'hat':
                out.append((c, k + 'h'))
        elif k == 'P':
            if which in ('full', 'bar'):
                out.append((c, 'p'))
        elif k == 'E':
            if which == 'full' or (which == 'bar' and et == 'b') or (which == 'hat' and et == 'h'):
                out.append((c, 't*e'))
    return out


def dot(a, b, which, et):
    t = []
    for ca, xa in _vecs(a, which, et):
        for cb, xb in _vecs(b, which, et):
            ta = xa.startswith('t*'); tb = xb.startswith('t*')
            xa_ = xa[2:] if ta else xa; xb_ = xb[2:] if tb else xb
            pre = '*t' * (ta + tb)
            t.append('%+d%s*%s.%s' % (ca * cb, pre, xa_, xb_))
    return '(' + ''.join(t) + ')' if t else '0'


def slash_bar(v, et):
    t = []
    for c, x in _vecs(v, 'bar', et):
        if x.startswith('t*'):
            t.append('%+d*t*g_(1,%s)' % (c, x[2:]))
        else:
            t.append('%+d*g_(1,%s)' % (c, x))
    return '(' + ''.join(t) + ')' if t else '0'


def frs(x):
    x = Fr(x)
    return '%d' % x.numerator if x.denominator == 1 else '%d/%d' % (x.numerator, x.denominator)


def den_str(di, q, et):
    """1/q^2 with q = q0 + t beta e (t^2 = 0): Dn*(1 - 2 t beta e.q0 Dn);  e.p = 0"""
    beta = q.get('E', 0)
    if not beta:
        return 'D%d' % di
    q0 = {k: c for k, c in q.items() if k != 'E'}
    ed = []
    for c, x in _vecs(q0, 'full', et):
        if x != 'p':
            ed.append('%+d*e.%s' % (c, x))
    if not ed:
        return 'D%d' % di
    return 'D%d*(1-2*t*(%d)*(%s)*D%d)' % (di, beta, ''.join(ed), di)


def vneg(v):
    return {k: -c for k, c in v.items()}


def vsub(a, b):
    r = dict(a)
    for k, c in b.items():
        r[k] = r.get(k, 0) - c
    return {k: c for k, c in r.items() if c}


EXTMOM = {'K1': {'E1': {'P': 1, 'E': 1}, 'E2': {'P': -1, 'E': -1}, 'E3': {}},
          'K2': {'E1': {'P': 1}, 'E2': {'P': -1, 'E': -1}, 'E3': {'E': 1}},
          'K0': {'E1': {'P': 1}, 'E2': {'P': -1}, 'E3': {}}}


def colour_kind(G):
    hasf = any(t in ('F', 'Fv', 'Fk') for t in G.ntype.values())
    if '4t' in G.ntype.values():
        return '4t'
    if hasf:
        return 'FL' if (G.loops == 2) else 'F1'
    if G.loops == 0:
        return 'T'
    return 'YM'


def build(G, kin, et, proj, hatlegs):
    """FORM string for graph G (sum over its colour-Lorentz terms, colour coefficients fitted), or None if it
    vanishes trivially.  kin: K0/K1/K2; et: type of e ('h' hat, 'b' barred-perp, None);
    proj: dict leg -> FORM projector string with indices mu1, mu2, mu3; hatlegs: legs projected on hat."""
    for k, a, b in G.edges:
        if a[0] in EXTN and a[0] in hatlegs and G.ntype[b[0]] in BARRED:
            return None
    mom = route(G, kin) if G.loops else {}
    cnt = [0]

    def ni():
        cnt[0] += 1
        return 'jx%d' % cnt[0]
    extidx = {'E1': 'mu1', 'E2': 'mu2', 'E3': 'mu3'}
    gidx, col, edgemom = {}, {}, {}
    for i, (k, a, b) in enumerate(G.edges):
        if a[0] in EXTN:
            col[b] = {'E1': 'a', 'E2': 'b', 'E3': 'c'}[a[0]]
            gidx[b] = extidx[a[0]]
            edgemom[i] = EXTMOM[kin][a[0]]
        else:
            lab = 'x%d' % i
            col[a] = col[b] = lab
            if k == 'g':
                gidx[a] = ni(); gidx[b] = ni()
            edgemom[i] = mom[i][1]
    for n, t in G.ntype.items():
        if t == 'Gs':
            l0, l1 = col[(n, 0)], col[(n, 1)]
            keep, drop = (l0, l1) if l0 in 'abc' else (l1, l0)
            for kk in col:
                if col[kk] == drop:
                    col[kk] = keep

    def incoming(node, leg):
        for i, (k, a, b) in enumerate(G.edges):
            if b == (node, leg):
                return edgemom[i]
            if a == (node, leg):
                return vneg(edgemom[i])
        raise KeyError((node, leg))

    fac = ['(%s)' % frs(G.weight), 'i_^%d' % G.loops]
    for i, (k, a, b) in enumerate(G.edges):
        if a[0] in EXTN or k != 'g':
            continue
        q = edgemom[i]
        ds = den_str(mom[i][0], q, et)
        ia, ib = gidx[a], gidx[b]
        fac.append('(-i_)*(d_(%s,%s)-(1-xi)*%s*%s*%s)*%s' % (ia, ib, full_idx(q, ia), full_idx(q, ib), ds, ds))
    fs, traces, quart = [], [], None
    for n, t in sorted(G.ntype.items()):
        if t in ('3', '3s'):
            ids = [gidx[(n, l)] for l in range(3)]
            ks = [incoming(n, l) for l in range(3)]
            fs.append(tuple(col[(n, l)] for l in range(3)))
            if t == '3':
                g = lambda x, y: 'd_(%s,%s)' % (x, y)
                v = lambda vv, i: full_idx(vv, i)
            else:
                g = lambda x, y: 'PB(%s,%s)' % (x, y)
                v = lambda vv, i: bar_idx(vv, i, et)
            fac.append('(%s*%s+%s*%s+%s*%s)' % (g(ids[0], ids[1]), v(vsub(ks[0], ks[1]), ids[2]),
                                                g(ids[1], ids[2]), v(vsub(ks[1], ks[2]), ids[0]),
                                                g(ids[2], ids[0]), v(vsub(ks[2], ks[0]), ids[1])))
            if t == '3s':
                fac.append('(-2/3*epi+c3)')
        elif t in ('4', '4s'):
            ids = [gidx[(n, l)] for l in range(4)]
            cl = [col[(n, l)] for l in range(4)]
            gn = 'd_' if t == '4' else 'PB'
            G_ = lambda x, y: '%s(%s,%s)' % (gn, ids[x], ids[y])
            e_ = 'q_' + n
            quart = [([(cl[0], cl[1], e_), (cl[2], cl[3], e_)], [], '(-i_)*(%s*%s-%s*%s)' % (G_(0, 2), G_(1, 3), G_(0, 3), G_(1, 2))),
                     ([(cl[0], cl[2], e_), (cl[1], cl[3], e_)], [], '(-i_)*(%s*%s-%s*%s)' % (G_(0, 1), G_(2, 3), G_(0, 3), G_(1, 2))),
                     ([(cl[0], cl[3], e_), (cl[1], cl[2], e_)], [], '(-i_)*(%s*%s-%s*%s)' % (G_(0, 1), G_(2, 3), G_(0, 2), G_(1, 3)))]
            if t == '4s':
                fac.append('(-2/3*epi)')
        elif t == '4t':
            ids = [gidx[(n, l)] for l in range(4)]
            cl = [col[(n, l)] for l in range(4)]
            byp = {}
            for sg in itertools.permutations(range(4)):
                pr = tuple(sorted((tuple(sorted((sg[0], sg[1]))), tuple(sorted((sg[2], sg[3]))))))
                byp.setdefault(pr, []).append([cl[s] for s in sg])
            quart = [([], trs, 'c4*(i_/12)*PB(%s,%s)*PB(%s,%s)' % (ids[pr[0][0]], ids[pr[0][1]], ids[pr[1][0]], ids[pr[1][1]]))
                     for pr, trs in sorted(byp.items())]
        elif t == 'Gs':
            q = incoming(n, 0)
            ia, ib = gidx[(n, 0)], gidx[(n, 1)]
            qbqb = dot(q, q, 'bar', et)
            qhqh = dot(q, q, 'hat', et)
            Tb = '(PB(%s,%s)*%s-%s*%s)' % (ia, ib, qbqb, bar_idx(q, ia, et), bar_idx(q, ib, et))
            fac.append('i_*((2/3*epi-cT)*%s+ce/3*epi*PB(%s,%s)*%s+1/3*PB(%s,%s)*%s)' % (Tb, ia, ib, qhqh, ia, ib, qbqb))
    fl = fermion_loops(G)
    if fl and G.ntype[fl[0][0]] == 'C':
        # ghost loop (Peskin): vertex -f^{a b c} p_out^mu (a outgoing ghost, b gluon, c incoming), propagator i/q^2,
        # closed loop -1
        for n in fl[0]:
            for i, (k, a, b) in enumerate(G.edges):
                if k == 'f' and a == (n, 0):
                    pout = edgemom[i]
                if k == 'f' and b == (n, 1):
                    fac.append('i_*%s' % den_str(mom[i][0], edgemom[i], et))
            fs.append((col[(n, 0)], col[(n, 2)], col[(n, 1)]))
            fac.append('(-1)*%s' % full_idx(pout, gidx[(n, 2)]))
        fac.append('(-1)')
        fl = []
    ffac = []
    if fl:
        trc = []
        for n in fl[0]:
            t = G.ntype[n]
            for i, (k, a, b) in enumerate(G.edges):
                if k == 'f' and b == (n, 1):
                    qin, din = edgemom[i], mom[i][0]
            if t == 'Fk':
                ffac.append('i_*%s*(-xi*epi+5/6+xi/6)*cC2' % slash_bar(qin, et))
            else:
                j = ni()
                ffac.append('i_*g_(1,%s)*PB(%s,%s)' % (j, j, gidx[(n, 2)]))
                trc.append(col[(n, 2)])
                if t == 'Fv':
                    ffac.append('((-xi*cC2-(3+xi)/4*cCA)*epi)')
            ffac.append('i_*%s*%s' % (slash_bar(qin, et), den_str(din, qin, et)))
        ffac.append('(-1/2)')
        traces.append(trc)
    kind = colour_kind(G)
    terms = []
    for extra_f, extra_tr, lor in (quart if quart is not None else [([], [], '1')]):
        if kind == '4t':
            acc = None
            for tr in extra_tr:
                cf = fit_colour(fs + extra_f, traces + [tr], 'FL')
                acc = cf if acc is None else [(s, (x[0] + y[1][0], x[1] + y[1][1])) for (s, x), y in zip(acc, cf)]
            cf = acc
        else:
            cf = fit_colour(fs + extra_f, traces, kind)
        cstr = '+'.join('(%s+i_*(%s))*%s' % (frs(re), frs(im), s) for s, (re, im) in cf if re or im)
        if cstr:
            terms.append('(%s)*%s' % (cstr, lor))
    if not terms:
        return None
    pj = '*'.join(proj[l] for l in ('E1', 'E2', 'E3'))
    return {'head': '(%s)*(%s)' % (pj, '+'.join(terms)), 'ferm': ffac, 'fac': order_factors(pj, ffac, fac)}


def order_factors(pj, ffac, fac):
    """greedy order: next factor = the one sharing most indices with what is already multiplied in"""
    import re as _re
    idx = lambda s_: set(_re.findall(r'\b(?:jx\d+|mu\d)\b', s_))
    have = idx(pj) | set().union(*[idx(f) for f in ffac]) if ffac else idx(pj)
    rest = list(fac)
    out = []
    while rest:
        best = max(range(len(rest)), key=lambda i: (len(idx(rest[i]) & have), -len(idx(rest[i]) - have)))
        f = rest.pop(best)
        out.append(f)
        have |= idx(f)
    return out


def all_graphs(cache=os.path.join(HERE, 'graphs.pkl')):
    """two-loop S2 graphs, one-loop graphs with one S2 or fermion counterterm, one-loop graphs, tree"""
    if os.path.exists(cache):
        return pickle.load(open(cache, 'rb'))
    out = {'l2': [], 'ct': [], 'l1': [], 'l0': []}
    for c in contents(5):
        L = 1 if any(t in S2CT + FCT for t in c) else 2
        gs = enumerate_graphs(c, L)
        out['ct' if L == 1 else 'l2'].extend(gs)
        print('content', c, 'loops', L, 'graphs', len(gs), flush=True)
    for c in ({'3': 3}, {'3': 1, '4': 1}, {'F': 3}, {'C': 3}):
        out['l1'].extend(enumerate_graphs(c, 1))
    out['l0'] = enumerate_graphs({'3': 1}, 0)
    pickle.dump(out, open(cache, 'wb'))
    return out


if __name__ == '__main__':
    sys.path.insert(0, HERE)
    import gen as _g            # pickle the Graph class of the importable module
    gs = _g.all_graphs()
    for k, v in gs.items():
        print(k, len(v), 'sum weights', sum(g.weight for g in v))

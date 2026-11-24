"""
Referee recomputation of the gamma5-odd three-photon function at (k,-k,0) in BMHV with a
d-dimensional k (u = khat^2/k^2), one and two loops, by a method different from the author's:

  * loop momenta l_a = x_a k + t_a (t_a orthogonal to the FULL k); tensor integrals over the t_a
    are done covariantly in N = d-1 dimensions with the O(N) Weingarten function (pairings);
  * the BMHV bar projection is applied afterwards: gbar.(g - k k/k^2).gbar = gbar - kbar kbar/k^2,
    kbar^2 = k^2 (1-u).  No hat/bar splitting of loop momenta and no Wishart system is used;
    u enters ONLY through kbar^2/k^2.
  * Dirac traces: explicit 4x4 numerical matrices in a frame kbar = e_0, homogeneity in kbar restored.

Normalisation (re-derived): i Gamma = -a^L e TrY^(2L+1) K_L eps^{m1 m2 m3 s} kbar_s, with
  K_1 = i sum_orient  Int[dl] Proj /(-6 kbar^2 prod D),
  K_2 = (1/2) i sum_{24 orderings} IntInt Proj{g, (1-xi) r r/D5} /(+6 kbar^2 prod D D5),
Proj = eps_{m1 m2 m3 s} kbar^s Tr[... P_R], propagator numerators qslash (factor -i taken out).
"""
import itertools
from fractions import Fraction
from functools import lru_cache
import numpy as np
import sympy as sp
from sympy.polys.rings import ring
from ref_engine import FLD, e, u, F2, G1, vadd, vscale

# ---------------------------------------------------------------- Dirac matrices (own)
s0 = np.eye(2); sx = np.array([[0, 1], [1, 0]]); sy = np.array([[0, -1j], [1j, 0]]); sz = np.array([[1, 0], [0, -1]])
Z2 = np.zeros((2, 2))
GU = [np.block([[Z2, s0], [s0, Z2]])] + [np.block([[Z2, s], [-s, Z2]]) for s in (sx, sy, sz)]
GU = [g.astype(complex) for g in GU]
ETA = [1, -1, -1, -1]
G5 = 1j*GU[0]@GU[1]@GU[2]@GU[3]
PR = (np.eye(4) + G5)/2
assert abs(np.trace(G5@GU[0]@GU[1]@GU[2]@GU[3]) + 4j) < 1e-12


def levi_low(a, b, c, d):
    return -int(sp.LeviCivita(a, b, c, d))     # eps^{0123}=+1


def slash(v):
    return sum(GU[m]*ETA[m]*v[m] for m in range(4))


E0 = [1, 0, 0, 0]
UNIT = [[1 if i == j else 0 for i in range(4)] for j in range(4)]


def dot4(v, w):
    return sum(ETA[m]*v[m]*w[m] for m in range(4))


# ---------------------------------------------------------------- pairings and Weingarten
def pairings(items):
    items = list(items)
    if not items:
        yield []
        return
    a = items[0]
    for i in range(1, len(items)):
        rest = items[1:i] + items[i+1:]
        for p in pairings(rest):
            yield [(a, items[i])] + p


def _loops(p1, p2, n):
    adj = {i: [] for i in range(n)}
    for a, b in p1 + p2:
        adj[a].append(b); adj[b].append(a)
    seen, cnt = set(), 0
    for s in range(n):
        if s in seen:
            continue
        cnt += 1
        stack = [s]
        while stack:
            x = stack.pop()
            if x in seen:
                continue
            seen.add(x)
            stack.extend(adj[x])
    return cnt


NDIM = 3 - 2*FLD(e)        # transverse dimension d-1


@lru_cache(maxsize=None)
def weingarten(n):
    """pairings of range(n) and Wg = G^{-1}, G_{s,t} = N^{loops}."""
    P = list(pairings(list(range(n))))
    m = len(P)
    Ns = sp.Symbol("N")
    G = sp.Matrix(m, m, lambda i, j: Ns**_loops(P[i], P[j], n))
    W = G.inv()
    W = [[FLD.from_expr(sp.together(W[i, j]).subs(Ns, 3 - 2*sp.Symbol("e"))) for j in range(m)] for i in range(m)]
    return P, W


RX, X1, X2, T11, T12, T22 = ring("X1,X2,T11,T12,T22", FLD.to_domain())
XV = {1: X1, 2: X2}
TV = {(1, 1): T11, (1, 2): T12, (2, 1): T12, (2, 2): T22}


# ---------------------------------------------------------------- Dirac value of a pattern
def dirac_value(items, vec_of, dots):
    """items: trace order list: ('E',leg) | ('Alo',) | ('Aup',) | ('V',slot).
    vec_of: dict slot -> 4-vector (contravariant).  dots: list of (slot,slot) scalar factors.
    returns i*Proj (complex) with external indices mu_leg summed against eps_{m1 m2 m3 0}."""
    tot = 0
    sc = 1
    for (i, j) in dots:
        sc *= dot4(vec_of[i], vec_of[j])
    if sc == 0:
        return 0
    hasA = any(it[0] == 'Alo' for it in items)
    alphas = range(4) if hasA else [None]
    for mus in itertools.permutations([1, 2, 3]):
        lc = levi_low(mus[0], mus[1], mus[2], 0)
        for al in alphas:
            M = np.eye(4, dtype=complex)
            for it in items:
                if it[0] == 'E':
                    M = M@GU[mus[it[1]]]@PR
                elif it[0] == 'Alo':
                    M = M@(GU[al]*ETA[al])@PR
                elif it[0] == 'Aup':
                    M = M@GU[al]@PR
                elif it[1] >= 10:                      # photon vertex rbar-slash (G part)
                    M = M@slash(vec_of[it[1]])@PR
                else:
                    M = M@slash(vec_of[it[1]])
            tot += lc*np.trace(M)
    return 1j*tot*sc


def pattern_values(items, tslots, kslots, dots):
    """For given set of t-slots, returns {tau_index: {nsub: value}} summed over g/sub choices."""
    n = len(tslots)
    P, _ = weingarten(n)
    out = {}
    for ti, tau in enumerate(P):
        acc = {}
        for subs in itertools.product([0, 1], repeat=len(tau)):
            # subs[p]=1: pair p -> kbar kbar (factor -1/k^2 = +1 at k^2=-1)
            gpairs = [tau[p] for p in range(len(tau)) if subs[p] == 0]
            base = {s: E0 for s in kslots}
            for p in range(len(tau)):
                if subs[p]:
                    base[tslots[tau[p][0]]] = E0
                    base[tslots[tau[p][1]]] = E0
            val = 0
            for als in itertools.product(range(4), repeat=len(gpairs)):
                w = 1
                vec = dict(base)
                for (pa, pb), al in zip(gpairs, als):
                    vec[tslots[pa]] = UNIT[al]
                    vec[tslots[pb]] = UNIT[al]
                    w *= ETA[al]
                val += w*dirac_value(items, vec, dots)
            ns = sum(subs)
            acc[ns] = acc.get(ns, 0) + val
        out[ti] = acc
    return out


def to_frac(z):
    assert abs(z.imag) < 1e-9, z
    f = Fraction(int(round(float(z.real)*8)), 8)
    assert abs(float(f) - z.real) < 1e-9, z
    return f


def integrand(items, slots, dots, norm):
    """slots: {slot: list of options (kind, coeff RX)}; kind 'k' or ('t', a).
    Returns RX polynomial (coefficients in FLD, u via kbar^2 = -(1-u) at k^2=-1),
    multiplied by norm/kbar^2 (norm = 1/(+-6))."""
    W = 1 - FLD(u)
    KB2 = -W
    names = sorted(slots)
    cache = {}
    total = RX.zero
    for choice in itertools.product(*[slots[s] for s in names]):
        coef = RX.one
        tsl, labels, ksl = [], [], []
        for s, (kind, c) in zip(names, choice):
            coef = coef*c
            if kind == 'k':
                ksl.append(s)
            else:
                tsl.append(s); labels.append(kind[1])
        if coef == 0 or len(tsl) % 2:
            continue
        key = tuple(tsl)
        if key not in cache:
            cache[key] = pattern_values(items, tsl, ksl, dots)
        pv = cache[key]
        P, Wg = weingarten(len(tsl))
        # T_sigma
        Ts = []
        for sig in P:
            t = RX.one
            for (i, j) in sig:
                t = t*TV[(labels[i], labels[j])]
            Ts.append(t)
        nk = 1 + len(ksl) + 2*sum(1 for _ in dots if False)
        part = RX.zero
        for ti in range(len(P)):
            ctau = RX.zero
            for si in range(len(P)):
                if Wg[ti][si] != 0:
                    ctau += Ts[si]*Wg[ti][si]
            if ctau == 0:
                continue
            for ns, val in pv[ti].items():
                if val == 0:
                    continue
                # kbar count: projector 1 + k slots + 2 per sub (+ dot slots counted in ksl)
                ntot = 1 + len(ksl) + 2*ns
                assert ntot % 2 == 0
                fac = KB2**(ntot//2 - 1)*FLD.from_expr(sp.Rational(to_frac(val).numerator, to_frac(val).denominator))*norm
                part += ctau*fac
        total += coef*part
    return total


# ---------------------------------------------------------------- one loop: K and J
R1v, Y1, S1 = ring("x,T", FLD.to_domain())


def triangle():
    """returns (K, Q) value dicts; Q = sum over lines of the qbar^2/D_q insertion (so J = -3K - Q)."""
    Kval, Qval = {}, {}
    for perm in itertools.permutations([1, 2]):
        order = [0] + list(perm)                       # legs along fermion flow, E1 first
        mom = {0: 1, 1: -1, 2: 0}
        s, lines = 0, []                                # line i leaves vertex i
        for v in order:
            s += mom[v]
            lines.append(s)
        line_in0 = 0                                   # line entering v0 has s=0
        lines = [lines[0], lines[1]]                    # lines after v0, v1; line after v2 = entering v0
        S = {0: lines[0], 1: lines[1], 2: 0}            # slot i = line leaving vertex order[i]
        assert S[1] in (0, 1) and S[0] == 1
        # trace (against flow): V2 S(line1) V1 S(line0) V0 S(line2)
        items = [('E', order[2]), ('V', 1), ('E', order[1]), ('V', 0), ('E', order[0]), ('V', 2)]
        # q = l + s k -> l = -l', q = -((x - s)k + t)
        slots = {i: [('k', -(XV[1] - S[i])), (('t', 1), -RX.one)] for i in range(3)}
        idx = [sum(1 for i in range(3) if S[i] == 0), sum(1 for i in range(3) if S[i] == 1)]
        f = integrand(items, slots, [], FLD(1)/(-6))
        Kval = vadd(Kval, integrate1(f, idx))
        for ln in range(3):
            sl = dict(slots)
            sl[10] = slots[ln]; sl[11] = slots[ln]
            fq = integrand_dots(items, sl, [(10, 11)], FLD(1)/(-6))
            idq = list(idx); idq[S[ln]] += 1
            Qval = vadd(Qval, integrate1(fq, idq))
    return Kval, Qval


def integrand_dots(items, slots, dots, norm):
    """as integrand() but with scalar dot pairs among the slots (kbar counting includes them)."""
    W = 1 - FLD(u)
    KB2 = -W
    names = sorted(slots)
    cache = {}
    total = RX.zero
    for choice in itertools.product(*[slots[s] for s in names]):
        coef = RX.one
        tsl, labels, ksl = [], [], []
        for s, (kind, c) in zip(names, choice):
            coef = coef*c
            if kind == 'k':
                ksl.append(s)
            else:
                tsl.append(s); labels.append(kind[1])
        if coef == 0 or len(tsl) % 2:
            continue
        key = tuple(tsl)
        if key not in cache:
            cache[key] = pattern_values(items, tsl, ksl, dots)
        pv = cache[key]
        P, Wg = weingarten(len(tsl))
        Ts = []
        for sig in P:
            t = RX.one
            for (i, j) in sig:
                t = t*TV[(labels[i], labels[j])]
            Ts.append(t)
        part = RX.zero
        for ti in range(len(P)):
            ctau = RX.zero
            for si in range(len(P)):
                if Wg[ti][si] != 0:
                    ctau += Ts[si]*Wg[ti][si]
            if ctau == 0:
                continue
            for ns, val in pv[ti].items():
                if val == 0:
                    continue
                ntot = 1 + len(ksl) + 2*ns
                assert ntot % 2 == 0
                part += ctau*KB2**(ntot//2 - 1)*FLD.from_expr(sp.Rational(to_frac(val).numerator, to_frac(val).denominator))*norm
        total += coef*part
    return total


def integrate1(f, idx):
    """one loop: x = (D0 + 1 - D1)/2, T = l'^2 + x^2 = -D0 + x^2 (k^2=-1). integrals G1."""
    Rd, A0, A1 = ring("A0,A1", FLD.to_domain())
    xs = (A0 + 1 - A1)*FLD(1)/2
    sub = {0: xs, 2: -A0 + xs**2}
    out = Rd.zero
    for mon, c in f.terms():
        # mon exponents (X1,X2,T11,T12,T22)
        assert mon[1] == 0 and mon[3] == 0 and mon[4] == 0
        out += c*xs**mon[0]*sub[2]**mon[2]
    val = {}
    for (i0, i1), c in out.terms():
        g = G1(idx[0] - i0, 0, idx[1] - i1, 0)
        if g:
            val = vadd(val, vscale(g, c))
    return val


# ---------------------------------------------------------------- two loops
def lines_two(order):
    """order: list of 5 labels starting with 'E1'. returns list of (a, s) for the line leaving each vertex."""
    a, s, res = 1, 0, []
    seen_photon = 0
    for v in order:
        if v == 'E1':
            s += 1
        elif v == 'E2':
            s -= 1
        elif v in ('Pa', 'Pb'):
            seen_photon += 1
            a = 2 if seen_photon == 1 else 1
        res.append((a, s))
    assert res[-1] == (1, 0)
    assert all(x[1] in (0, 1) for x in res)
    return res


def two_loop(part, verbose=True):
    total = {}
    legs = {'E1': 0, 'E2': 1, 'E3': 2}
    for perm in itertools.permutations(['E2', 'E3', 'Pa', 'Pb']):
        order = ['E1'] + list(perm)
        ln = lines_two(order)        # ln[i] = line leaving order[i]; line entering order[0] = ln[4]
        # trace against flow: V4 S(ln3) V3 S(ln2) V2 S(ln1) V1 S(ln0) V0 S(ln4)
        items = []
        slots = {}
        first_ph = None
        for i in range(4, -1, -1):
            v = order[i]
            if v in legs:
                items.append(('E', legs[v]))
            else:
                if part == 'F':
                    # photon: gamma_alpha ... gamma^alpha
                    items.append(('Alo',) if first_ph is None else ('Aup',))
                    first_ph = True
                else:
                    sid = 10 + (0 if v == 'Pa' else 1)
                    items.append(('V', sid))
                    # r = l1 - l2 -> -(l1' - l2') = -((x1-x2)k + t1 - t2)
                    slots[sid] = [('k', -(X1 - X2)), (('t', 1), -RX.one), (('t', 2), RX.one)]
            j = i - 1 if i > 0 else 4
            items.append(('V', j))
            a, s = ln[j]
            slots[j] = [('k', -(XV[a] - s)), (('t', a), -RX.one)]
        f = integrand(items, slots, [], FLD(1)/6)
        idx = [0]*5
        for (a, s) in ln:
            idx[{(1, 0): 0, (2, 0): 1, (1, 1): 2, (2, 1): 3}[(a, s)]] += 1
        idx[4] = 1 if part == 'F' else 2
        v = integrate2(f, idx)
        total = vadd(total, vscale(v, FLD(1)/2))
        if verbose:
            print(part, order, "done", flush=True)
    return total


def integrate2(f, idx):
    Rd, D1, D2, D3, D4, D5 = ring("D1,D2,D3,D4,D5", FLD.to_domain())
    h = FLD(1)/2
    x1 = (D1 + 1 - D3)*h
    x2 = (D2 + 1 - D4)*h
    l11, l22, l12 = -D1, -D2, (D5 - D1 - D2)*h
    sub = [x1, x2, l11 + x1*x1, l12 + x1*x2, l22 + x2*x2]
    pw = {}
    out = Rd.zero
    for mon, c in f.terms():
        t = Rd.one*c
        for i, n in enumerate(mon):
            if n:
                if (i, n) not in pw:
                    pw[(i, n)] = sub[i]**n
                t = t*pw[(i, n)]
        out += t
    val = {}
    for mon, c in out.terms():
        a = tuple(idx[i] - mon[i] for i in range(5))
        v = F2(*a)
        if v:
            val = vadd(val, vscale(v, c))
    return val

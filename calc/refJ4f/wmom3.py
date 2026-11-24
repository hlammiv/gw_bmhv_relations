"""Referee J4f: rotation-averaged moments of projected Gram entries, by Wick pairings of Gaussian matrices.
Nothing here is taken from calc/trackJ4f (whose tables use projector equations / a single-vector average);
it is also a different method from calc/refJ4e/wmom.py (closed-form Wishart MGF, two vectors only).

Gaussian trick.  Let Z be an N x n matrix with iid rows N(0, Sigma).  Its law is O(N)-invariant, so conditional
on the Gram U = Z^T Z the orientation is Haar.  Any polynomial f of the rows of Z restricted to a fixed
coordinate block therefore has E[f] = E[table_f(U)].  Moments of Wishart matrices S = sum_{i<=m} x_i x_i^T:
  E[prod_t S_{a_t b_t}] = sum over perfect matchings pi of the 2n slots of m^{cycles} prod_{pairs} Sigma_{a a'}
(each S factor is a dimer joining its two slots; dimers + matching edges form cycles; each cycle sums one row
index).  With Sigma_aa = 1, Sigma_ab = rho_ab (no loss at fixed multidegree) matching the rho-monomials gives a
square linear system.

(1) table3(deg): n = 3 vectors (k,l,m perp to the 4-dim external p), block = 3 coordinates (bar perp):
    E[ prod T_ab^{e_ab} | U ] = sum_mu C_mu(N) U^mu ,  T = Gram of the block, i.e. a Wishart_3 sample.
(2) tabler(deg): n = 2 vectors (inner k,l perp to d-dim q), block = 3 coordinates (bar perp to q, Gram C)
    plus one more coordinate (the w direction, components y_a):
    E[ C^e  y_k^a y_l^b | U ] = sum_mu C_mu(N) U^mu ;  C ~ Wishart_3, (y y^T) ~ Wishart_1, independent.
"""
import itertools
from functools import lru_cache
import sympy as sp
from sympy.polys.matrices import DomainMatrix

m_ = sp.Symbol('m')


def matchings(slots):
    if not slots:
        yield []
        return
    a = slots[0]
    for i in range(1, len(slots)):
        b = slots[i]
        rest = slots[1:i] + slots[i + 1:]
        for mm in matchings(rest):
            yield [(a, b)] + mm


@lru_cache(None)
def _match_list(n2):
    return list(matchings(list(range(n2))))


@lru_cache(None)
def wishart(fac, nv):
    """fac: tuple of (a,b) pairs (vector labels 0..nv-1), one per S factor.  Returns dict
    (rho exponent tuple over pairs a<b) -> sympy Poly in m.   E_m[prod S_ab]."""
    labs = []
    for (a, b) in fac:
        labs += [a, b]
    n2 = len(labs)
    pairs = [(a, b) for a in range(nv) for b in range(a + 1, nv)]
    pidx = {p: i for i, p in enumerate(pairs)}
    out = {}
    for M in _match_list(n2):
        part = {}
        for (u, v) in M:
            part[u] = v; part[v] = u
        seen = [False] * n2
        cyc = 0
        for s0 in range(n2):
            if seen[s0]: continue
            cyc += 1
            s = s0
            while not seen[s]:
                seen[s] = True
                t = s ^ 1            # dimer partner (slots 2t, 2t+1)
                seen[t] = True
                s = part[t]
        e = [0] * len(pairs)
        for (u, v) in M:
            a, b = labs[u], labs[v]
            if a != b:
                e[pidx[(min(a, b), max(a, b))]] += 1
        e = tuple(e)
        out.setdefault(e, {}).setdefault(cyc, 0)
        out[e][cyc] += 1
    return {e: sp.Poly(sum(c * m_**k for k, c in d.items()), m_, domain='QQ') for e, d in out.items()}


def mono_to_fac(mono, nv):
    """mono: dict (a,b)->exponent with a<=b"""
    fac = []
    for (a, b), e in sorted(mono.items()):
        fac += [(a, b)] * e
    return tuple(fac)


def gram_monos(degs):
    """all Gram monomials (dict (a,b)->e) of multidegree degs"""
    nv = len(degs)
    offs = [(a, b) for a in range(nv) for b in range(a + 1, nv)]
    out = []
    rng = [range(0, min(degs[a], degs[b]) + 1) for (a, b) in offs]
    for es in itertools.product(*rng):
        rem = list(degs)
        for (a, b), e in zip(offs, es):
            rem[a] -= e; rem[b] -= e
        if any(x < 0 or x % 2 for x in rem): continue
        mono = {(a, a): rem[a] // 2 for a in range(nv) if rem[a]}
        for (a, b), e in zip(offs, es):
            if e: mono[(a, b)] = e
        out.append((es, mono))
    return out


def _solve(degs, rhs_list, N):
    """rhs_list: list of dict rho-exponent -> value (in QQ).  Returns list of dict mono-key -> C(N)."""
    nv = len(degs)
    ms = gram_monos(degs)
    zs = [es for es, _ in ms]
    K = sp.QQ.frac_field(N)
    cols = []
    for es, mono in ms:
        W = wishart(mono_to_fac(mono, nv), nv)
        cols.append([K.convert(W[z].as_expr().subs(m_, N)) if z in W else K.zero for z in zs])
    M = DomainMatrix([list(r) for r in zip(*cols)], (len(zs), len(zs)), K)
    Minv = M.inv()
    sols = []
    for rhs in rhs_list:
        b = DomainMatrix([[K.convert(rhs.get(z, 0))] for z in zs], (len(zs), 1), K)
        x = (Minv * b).to_Matrix()
        sols.append({tuple(sorted(mono.items())): sp.factor(x[i]) for i, (es, mono) in enumerate(ms) if x[i] != 0})
    return sols


def table3(degs, N, r=3):
    """direct table.  dict: target mono key -> {mu key -> C(N)}"""
    ms = gram_monos(degs)
    rhs = []
    for es, mono in ms:
        W = wishart(mono_to_fac(mono, len(degs)), len(degs))
        rhs.append({z: p.as_expr().subs(m_, r) for z, p in W.items()})
    sols = _solve(degs, rhs, N)
    return {tuple(sorted(mono.items())): s for (es, mono), s in zip(ms, sols)}


def tabler(cdeg, ya, yb, N):
    """rule table entry for one target: C-monomials of multidegree cdeg (2 vectors) times y_k^ya y_l^yb.
    returns dict: C-mono key -> {mu key -> coeff}"""
    if (ya + yb) % 2: return None
    c0 = ya % 2
    ymono = {}
    if (ya - c0) // 2: ymono[(0, 0)] = (ya - c0) // 2
    if (yb - c0) // 2: ymono[(1, 1)] = (yb - c0) // 2
    if c0: ymono[(0, 1)] = 1
    Wy = wishart(mono_to_fac(ymono, 2), 2)
    Ey = {z: p.as_expr().subs(m_, 1) for z, p in Wy.items()}
    degs = (cdeg[0] + ya, cdeg[1] + yb)
    rhs = []; keys = []
    for es, mono in gram_monos(cdeg):
        Wc = wishart(mono_to_fac(mono, 2), 2)
        Ec = {z: p.as_expr().subs(m_, 3) for z, p in Wc.items()}
        prod = {}
        for z1, v1 in Ec.items():
            for z2, v2 in Ey.items():
                z = tuple(a + b for a, b in zip(z1, z2))
                prod[z] = prod.get(z, 0) + v1 * v2
        rhs.append(prod); keys.append(tuple(sorted(mono.items())))
    sols = _solve(degs, rhs, N)
    return dict(zip(keys, sols))


if __name__ == '__main__':
    import numpy as np
    N = sp.Symbol('N')
    # 1. elementary values
    t = table3((2, 0, 0), N)
    print('E[T11] =', t)
    t = table3((2, 2, 0), N)
    for k, v in t.items(): print('  (2,2,0)', k, v)
    # 2. identity at rank = N
    ok = True
    for degs in [(2, 2, 2), (4, 2, 2), (3, 3, 2), (2, 2, 0), (4, 4, 0)]:
        T = table3(degs, N, r=5)
        for tk, row in T.items():
            for mk, c in row.items():
                v = sp.simplify(c.subs({N: 5}))
                if v != (1 if mk == tk else 0): ok = False
    print('rank = N identity (N=5):', ok)
    # 3. two-vector part against calc/refJ4e/wmom.py (independent method), text comparison of values only
    import importlib.util, os
    spec = importlib.util.spec_from_file_location('wmom_ref', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'refJ4e', 'wmom.py'))
    W2 = importlib.util.module_from_spec(spec); spec.loader.exec_module(W2)
    agree = 0; tot = 0
    for (dk, dl) in [(2, 2), (4, 2), (3, 3), (4, 4), (6, 2), (5, 3)]:
        A = W2.table(dk, dl, N, 3)
        B = table3((dk, dl, 0), N)
        for (a, b, c), row in A.items():
            tk = tuple(sorted({k: v for k, v in {(0, 0): a, (1, 1): b, (0, 1): c}.items() if v}.items()))
            for (al, be, ga), C in row.items():
                mk = tuple(sorted({k: v for k, v in {(0, 0): al, (1, 1): be, (0, 1): ga}.items() if v}.items()))
                tot += 1
                if sp.simplify(C - B[tk].get(mk, 0)) == 0: agree += 1
    print('two-vector entries equal to refJ4e/wmom (other method): %d / %d' % (agree, tot))
    # 4. Monte Carlo: three vectors, N = 7, rank 3
    rng = np.random.default_rng(5)
    Nn = 7
    V = rng.normal(size=(3, Nn))
    for degs in [(2, 2, 2), (4, 2, 2)]:
        T = table3(degs, N)
        def gram(X): return {(a, b): X[a] @ X[b] for a in range(3) for b in range(a, 3)}
        G = gram(V)
        ex = {tk: sum(float(c.subs(N, Nn)) * np.prod([G[k]**e for k, e in mk]) for mk, c in row.items()) for tk, row in T.items()}
        acc = {tk: 0.0 for tk in T}; S = 40000
        for _ in range(S):
            Q, _r = np.linalg.qr(rng.normal(size=(Nn, Nn)))
            P = (V @ Q)[:, :3]
            g = gram(P)
            for tk in T: acc[tk] += np.prod([g[k]**e for k, e in tk])
        worst = max(abs(acc[tk] / S - ex[tk]) / (abs(ex[tk]) + 1e-9) for tk in T)
        print('MC three vectors', degs, 'max rel dev %.3f' % worst)
    # 5. Monte Carlo for the rule table: N = 6 (d = 7), block 3 + w
    V = rng.normal(size=(2, 6))
    tests = [((2, 0), 0, 0), ((2, 2), 0, 0), ((0, 0), 2, 0), ((0, 0), 1, 1), ((2, 0), 1, 1), ((1, 1), 1, 1), ((2, 2), 2, 0), ((0, 0), 2, 2)]
    maxdev = 0
    for cdeg, ya, yb in tests:
        T = tabler(cdeg, ya, yb, N)
        G = {(0, 0): V[0] @ V[0], (1, 1): V[1] @ V[1], (0, 1): V[0] @ V[1]}
        S = 40000
        accs = {tk: 0.0 for tk in T}
        for _ in range(S):
            Q, _r = np.linalg.qr(rng.normal(size=(6, 6)))
            P = V @ Q
            c = P[:, :3]; y = P[:, 3]
            g = {(0, 0): c[0] @ c[0], (1, 1): c[1] @ c[1], (0, 1): c[0] @ c[1]}
            for tk in T: accs[tk] += np.prod([g[k]**e for k, e in tk]) * y[0]**ya * y[1]**yb
        for tk, row in T.items():
            ex = sum(float(cc.subs(N, 6)) * np.prod([G[k]**e for k, e in mk]) for mk, cc in row.items())
            dev = abs(accs[tk] / S - ex) / (abs(ex) + 0.05)
            maxdev = max(maxdev, dev)
    print('MC rule table (N=6, block 3+1): max rel dev %.3f' % maxdev)

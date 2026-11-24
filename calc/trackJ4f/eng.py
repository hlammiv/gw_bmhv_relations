"""Track J4f: cross-check path through the calc/trackJ4d engine (one loop at a time, exact Gamma functions,
its own bar/hat average at d-dimensional external momenta, numeric xi).  Only for insertion-type terms
(every loop, in some order, with at most two distinct denominators).  Independent of mom.py and Forcer."""
import os, sys, itertools
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'trackJ4d'))
import t3_lib as E
import t3_core as EC
import sympy as sp
sys.path.insert(0, HERE)
import fpipe as F


def _tup(m, names):
    return tuple(m.get(n, 0) for n in names)


def build(T, mode, proj, XI):
    loops, seg, phm = F.momenta(T, mode)
    if mode == 'rule':
        names = ['q'] + ['l%s' % p for p in loops]
        conv = lambda m: _tup({('q' if k == 'Q' else 'l%s' % k): v for k, v in m.items()}, names)
    else:
        names = ['l%s' % p for p in loops] + ['p']
        conv = lambda m: _tup({('p' if k == 'Q' else 'l%s' % k): v for k, v in m.items()}, names)
    B = E.Basis(names)
    D = E.Diagram(B)
    ind = 'mu' if proj == 'P1' else 'p'
    D.raw(1, 'g_(1,%s)' % ind)
    phidx = {p: ('a%d' % (2*i + 1), 'a%d' % (2*i + 2)) for i, p in enumerate(sorted(T.photons))}
    for i, x in enumerate(T.items):
        k = x[0]
        if k in ('V', 'VC'):
            ia, ib = T.photons[x[1]]
            D.vertex(1, phidx[x[1]][0] if i == ia else phidx[x[1]][1])
        elif k == 'KC':
            m = seg[i] if i < T.n - 1 else seg[i - 1]
            D.kin_ct(1, conv(m), 1)
        elif k == 'MV':
            D.missing_vertex(1, 1, ind)
        elif k == 'G':
            D.raw(1, 'g_(1,%s)' % ind)
        elif k == 'JV':
            D._app([(E.I, 1, 'g_(1,%s)' % ind, [])])
        if i < T.n - 1:
            if i == T.site: D.site(1, conv(seg[i]), mode, ind)
            else: D.prop(1, conv(seg[i]))
    for p, (ia, ib) in sorted(T.photons.items()):
        D.photon(phidx[p][0], phidx[p][1], conv(phm[p]), XI)
    return D, B, loops, names


def run(T, mode, XI, projs=('P1',), order=0):
    """rule: returns dict j -> c_j (sympy, ep^0); direct: (x, y) at ep^0.  Values with unit item coefficients."""
    res = {}
    for pj in projs:
        D, B, loops, names = build(T, mode, pj, XI)
        L = len(T.photons)
        D.factor(E.I**L/(16*E.I) if mode == 'rule' else E.I**L)
        T0 = D.terms(tag='e%s%s' % (mode, pj))
        inner = [n for n in names if n not in ('q', 'p')]
        done = None
        for perm in itertools.permutations(inner):
            try:
                Tx = T0
                for v in perm:
                    if any(M[B.idx(v)] != 0 for (eg, gk, dens) in Tx for (M, n, j) in dens):
                        Tx = E.integrate(Tx, B, v)
                done = Tx; break
            except ValueError as er:
                continue
        if done is None:
            raise ValueError('not of insertion type: %s' % T)
        if mode == 'rule':
            cj = EC.outer_to_cj({}, done, B, 'q')
            return {j: sp.sympify(v) for j, v in EC.cj_values(cj).items()}
        if pj == 'P1':
            res[pj] = E.expand_p(E.T_scale(done, E.qq(1/(16*E.I))), B, 'p', order, extra=0)
        else:
            res[pj] = sp.expand(-E.expand_p(E.T_scale(done, E.qq(1/(4*E.I))), B, 'p', order, extra=1))
    return EC.proj_xy(res['P1'], res['P2'])

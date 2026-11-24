"""refL10 graphs for Gamma^{mu nu rho}_{abc}(p, -p, 0) (legs 1,2,3), written by hand (no generator).
Each term: dict(form=<Lorentz FORM string incl. i_ factors>, col=<colour spec>, sym=<symmetry factor>,
                nloop=1|2, inner=None | ('bub'|'tri', sigma), s=<sign of p in the second outer denominator>)
Outer denominators: iDk = 1/k^2, iDq = 1/(k + s p)^2 (Minkowski, full d).  Inner: 1/(l^2)^a (l - sigma k)^2^b.
Colour spec: list of factors ('f',x,y,z) | ('T3',x,y,z) = Tr_R[T^x T^y T^z] | ('T2',x,y) = Tr_R[T^x T^y];
external colours 'a','b','c' (legs 1,2,3)."""
from feyn import Idx, metric, mom, V3, V4, prop, ct_gg, neg

K = {'k': 1}
P = {'p': 1}
Z = {}


def add(*qs):
    out = {}
    for q in qs:
        for k, v in q.items():
            out[k] = out.get(k, 0) + v
    return out


def den(q):
    """FORM symbol for 1/q^2 and sign s, q must be +-k or k + s p"""
    if q.get('k', 0) == 0:
        raise ValueError(q)
    sp = q.get('p', 0) * q['k']
    return ('iDk', 0) if sp == 0 else ('iDq', sp)


class Ctx:
    """bookkeeping of the second-denominator sign"""
    def __init__(self):
        self.s = 0

    def d(self, q):
        sym, s = den(q)
        if s:
            assert self.s in (0, s), (self.s, s)
            self.s = s
        return sym


def ext(proj):
    """external index objects for a projection"""
    if proj == 'A':     # ghat_{mu nu} p_rho
        return Idx('E1', 'hext'), Idx('E2', 'hext'), Idx('E3', 'pvec')
    if proj == 'B1':    # p_mu ghat_{nu rho}
        return Idx('E1', 'pvec'), Idx('E2', 'hext'), Idx('E3', 'hext')
    if proj == 'B2':    # ghat_{rho mu} p_nu
        return Idx('E1', 'hext'), Idx('E2', 'pvec'), Idx('E3', 'hext')
    raise ValueError(proj)


def tree(proj):
    E1, E2, E3 = ext(proj)
    return V3(E1, P, E2, neg(P), E3, Z)


def line(A, B, q, ctx, dress, tag):
    """gluon line A-B with momentum q; dress in (None,'bub','ct'); returns FORM string"""
    sym = ctx.d(q)
    if dress is None:
        return prop(A, B, q, sym)
    q = {k_: v for k_, v in q.items() if v != 0}
    assert q == K, q
    Ai, Bi = Idx('i' + tag, 'bar'), Idx('j' + tag, 'bar')
    if dress == 'bub':
        # i Pi^{Ai Bi}(k) = (-1)(1/2) * i^2 (vertices) * i^2 (props) * i (loop) * Tr[gb^Ai lb gb^Bi (lb - kb)]
        ins = '(-1)*(1/2)*(i_)^5*g_(1,b%s)*g_(1,lb)*g_(1,b%s)*(g_(1,lb)-g_(1,kb))' % ('i' + tag, 'j' + tag)
    else:
        ins = ct_gg(Ai, Bi, K)
    return '%s*%s*%s' % (prop(A, Ai, q, sym), ins, prop(Bi, B, q, sym))


def triangle(proj, dress=None, ct3=False, ghost=False):
    """YM triangle; dress = None or (line, 'bub'|'ct') with line in L31, L12, L23; ct3: S2 GGG CT at v3"""
    E1, E2, E3 = ext(proj)
    dl = dress[0] if dress else None
    q31 = add(K, {'p': -1}) if dl == 'L12' else K
    q12 = add(q31, P)
    q23 = q31
    ctx = Ctx()
    A1, A2, B2, B3 = (Idx(n) for n in ('a1', 'a2', 'b2', 'b3'))
    # (create C3, C1 only once: a 'full' Idx registers itself for the component sum)
    C3, C1 = (Idx('c3', 'bar'), Idx('c1', 'bar')) if ct3 else (Idx('c3'), Idx('c1'))
    col = [('f', 'a', 'e1', 'e2'), ('f', 'b', 'e2', 'e3'), ('f', 'c', 'e3', 'e1')]
    if ghost:
        raise ValueError
    v1 = V3(E1, P, A1, q31, A2, neg(q12))
    v2 = V3(E2, neg(P), B2, q12, B3, neg(q23))
    if ct3:
        v3 = '(-2/3/ep+c3)*' + V3(E3, Z, C3, q23, C1, neg(q31), comps=('b',))
    else:
        v3 = V3(E3, Z, C3, q23, C1, neg(q31))
    L31 = line(A1, C1, q31, ctx, dress[1] if dl == 'L31' else None, '31')
    L12 = line(A2, B2, q12, ctx, dress[1] if dl == 'L12' else None, '12')
    L23 = line(B3, C3, q23, ctx, dress[1] if dl == 'L23' else None, '23')
    form = '*'.join([v1, v2, v3, L31, L12, L23])
    nl = 1 + (1 if dress and dress[1] == 'bub' else 0)
    inner = ('bub', 1) if dress and dress[1] == 'bub' else None
    if dress or ct3:
        col = col + [('T2', 'S', 'S')]       # marker: S2 delta (fermion bubble / S2 counterterm), colour-diagonal
    return dict(form=form, col=col, sym=1, nloop=nl, inner=inner, s=ctx.s, i=1)


def ghost_tri(proj, orient):
    E1, E2, E3 = ext(proj)
    ctx = Ctx()
    if orient == 1:   # v3 -> v1 -> v2 -> v3, momenta k, k+p, k
        v1 = '(-1)*%s' % mom(add(K, P), E1)          # -f^{e2 a e1} (k+p)^mu
        v2 = '(-1)*%s' % mom(K, E2)                  # -f^{e3 b e2} k^nu
        v3 = '(-1)*%s' % mom(K, E3)                  # -f^{e1 c e3} k^rho
        col = [('f', 'e2', 'a', 'e1'), ('f', 'e3', 'b', 'e2'), ('f', 'e1', 'c', 'e3')]
        dens = [ctx.d(K), ctx.d(add(K, P)), ctx.d(K)]
    else:             # v3 -> v2 -> v1 -> v3, momenta k, k-p, k
        v2 = '(-1)*%s' % mom(add(K, {'p': -1}), E2)  # -f^{e2 b e3} (k-p)^nu
        v1 = '(-1)*%s' % mom(K, E1)                  # -f^{e1 a e2} k^mu
        v3 = '(-1)*%s' % mom(K, E3)                  # -f^{e3 c e1} k^rho
        col = [('f', 'e2', 'b', 'e3'), ('f', 'e1', 'a', 'e2'), ('f', 'e3', 'c', 'e1')]
        dens = [ctx.d(K), ctx.d(add(K, {'p': -1})), ctx.d(K)]
    form = '(-1)*' + '*'.join([v1, v2, v3] + ['i_*%s' % d for d in dens])
    return dict(form=form, col=col, sym=1, nloop=1, inner=None, s=ctx.s, i=1)


def quartic(proj, which, dress=None):
    """which = 'Q3': 4-vertex with legs 2,3, 3-vertex with leg 1;  'Q1': 4-vertex with legs 1,3, 3-vertex with leg 2.
    dress = None or (line X|Y, 'bub'|'ct').  Returns list of three terms (colour structures of the 4-vertex)."""
    E1, E2, E3 = ext(proj)
    dl = dress[0] if dress else None
    ctx = Ctx()
    X1, X4, Y1, Y4 = Idx('x1'), Idx('x4'), Idx('y1'), Idx('y4')
    if which == 'Q3':
        # X: v4 -> v1 carries qx; Y: v1 -> v4 carries qx + p
        qx = add(K, {'p': -1}) if dl == 'Y' else K
        qy = add(qx, P)
        v3 = V3(E1, P, X1, qx, Y1, neg(qy))
        legs4 = (E2, E3, X4, Y4)
        cl4 = ('b', 'c', 'e1', 'e2')
        col3 = ('f', 'a', 'e1', 'e2')
    else:
        # X: v4 -> v2 carries qx; Y: v2 -> v4 carries qx - p
        qx = add(K, P) if dl == 'Y' else K
        qy = add(qx, {'p': -1})
        v3 = V3(E2, neg(P), X1, qx, Y1, neg(qy))
        legs4 = (E1, E3, X4, Y4)
        cl4 = ('a', 'c', 'e1', 'e2')
        col3 = ('f', 'b', 'e1', 'e2')
    LX = line(X4, X1, qx, ctx, dress[1] if dl == 'X' else None, 'X')
    LY = line(Y1, Y4, qy, ctx, dress[1] if dl == 'Y' else None, 'Y')
    s4 = V4(*legs4)
    l1, l2, l3, l4 = cl4
    cols = [[('f', l1, l2, 'e9'), ('f', l3, l4, 'e9')],
            [('f', l1, l3, 'e9'), ('f', l2, l4, 'e9')],
            [('f', l1, l4, 'e9'), ('f', l2, l3, 'e9')]]
    nl = 1 + (1 if dress and dress[1] == 'bub' else 0)
    inner = ('bub', 1) if dress and dress[1] == 'bub' else None
    out = []
    for s, c in zip(s4, cols):
        col = [col3] + c
        if dress:
            col = col + [('T2', 'S', 'S')]
        out.append(dict(form='*'.join([v3, s, LX, LY]), col=col, sym=0.5, nloop=nl, inner=inner, s=ctx.s, i=1))
    return out


def vertex_graph(proj, orient):
    """two-loop graph: fermion triangle at leg 3 (A projection only); A line (e1) to v1, B line (e3) from v2,
    C line (e2) v1 -> v2.  orient 1: Tr[g^rho l g^x3 (l-k) g^x1 l], colour Tr[T^c T^e3 T^e1];
    orient 2: Tr[g^rho l g^x1 (l+k) g^x3 l], colour Tr[T^c T^e1 T^e3]."""
    assert proj == 'A'
    E1, E2, E3 = ext(proj)
    ctx = Ctx()
    A1, A2, B2, B3 = (Idx(n) for n in ('a1', 'a2', 'b2', 'b3'))
    X1, X3 = Idx('x1', 'bar'), Idx('x3', 'bar')
    q12 = add(K, P)
    v1 = V3(E1, P, A1, K, A2, neg(q12))
    v2 = V3(E2, neg(P), B2, q12, B3, neg(K))
    LA = prop(A1, X1, K, ctx.d(K))
    LC = prop(A2, B2, q12, ctx.d(q12))
    LB = prop(B3, X3, K, ctx.d(K))
    if orient == 1:
        tr = 'g_(1,p)*g_(1,lb)*g_(1,bx3)*(g_(1,lb)-g_(1,kb))*g_(1,bx1)*g_(1,lb)'
        colT = ('T3', 'c', 'e3', 'e1')
        inner = ('tri', 1)
    else:
        tr = 'g_(1,p)*g_(1,lb)*g_(1,bx1)*(g_(1,lb)+g_(1,kb))*g_(1,bx3)*g_(1,lb)'
        colT = ('T3', 'c', 'e1', 'e3')
        inner = ('tri', -1)
    fl = '(-1)*(1/2)*(i_)^3*(i_)^3*i_*' + tr     # loop sign, P_R, vertex i's, propagator i's, inner loop i
    form = '*'.join([v1, v2, LA, LC, LB, fl])
    col = [('f', 'a', 'e1', 'e2'), ('f', 'b', 'e2', 'e3'), colT]
    return dict(form=form, col=col, sym=1, nloop=2, inner=inner, s=ctx.s, i=1)


def expand(thunk):
    """sum over the barred/hat component choice of every full internal index (mismatched choices = 0)"""
    import itertools
    import feyn
    feyn.ASSIGN = None
    feyn.FULL.clear()
    base = thunk()
    names = sorted(feyn.FULL)
    forms = [[] for _ in base]
    for ch in itertools.product('bh', repeat=len(names)):
        feyn.ASSIGN = dict(zip(names, ch))
        for i, t in enumerate(thunk()):
            forms[i].append('(' + t['form'] + ')')
    feyn.ASSIGN = None
    for i, t in enumerate(base):
        t['form'] = '+'.join(forms[i])
    return base


def oneloop_YM(proj):
    th = [lambda: [triangle(proj)], lambda: [ghost_tri(proj, 1)], lambda: [ghost_tri(proj, 2)],
          lambda: quartic(proj, 'Q3'), lambda: quartic(proj, 'Q1')]
    return [t for f in th for t in expand(f)]


def twoloop_A():
    """all C_A S2 contributions to the A projection: Pi_R-dressed YM graphs, fermion-triangle graphs, GGG CT"""
    th = []
    for dr in ('bub', 'ct'):
        for L in ('L31', 'L12', 'L23'):
            th.append(lambda L=L, dr=dr: [triangle('A', dress=(L, dr))])
        for w in ('Q3', 'Q1'):
            for L in ('X', 'Y'):
                th.append(lambda w=w, L=L, dr=dr: quartic('A', w, dress=(L, dr)))
    th.append(lambda: [vertex_graph('A', 1)])
    th.append(lambda: [vertex_graph('A', 2)])
    th.append(lambda: [triangle('A', ct3=True)])
    return [t for f in th for t in expand(f)]

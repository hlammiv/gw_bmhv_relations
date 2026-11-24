"""Track J4d: graph skeletons, groups (Gamma, site) of the rule R_j, and their evaluation (rule / direct)."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from t3_core import *

UNIT = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
SOFT_ORDER = 3      # the soft factor multiplies hard factors with up to 1/ep^2 (checked: 3 vs 4 agree)


def vadd(*vs):
    return tuple(sum(x) for x in zip(*vs))

def vneg(v):
    return tuple(-x for x in v)


# ------------------------------------------------------------------ graphs (matrix order: outgoing end first)
def g_oneloop(k, l, p):
    s = vadd(p, vneg(k))
    return [('V', 'a2'), ('S', s, 's1'), ('V', 'a1')], [('a1', 'a2', k, 'k')]

def g_oneloop_kct(k, l, p, c):
    s = vadd(p, vneg(k))
    return [('V', 'a2'), ('S', s, 's3'), ('KCT', s, c), ('S', s, 's1'), ('V', 'a1')], [('a1', 'a2', k, 'k')]

def g_oneloop_mv(k, l, p, c):
    s = vadd(p, vneg(k))
    return [('V', 'a2'), ('S', s, 's3'), ('MV', c), ('S', s, 's1'), ('V', 'a1')], [('a1', 'a2', k, 'k')]

def g_rainbow(k, l, p):
    s1 = vadd(p, vneg(k)); s2 = vadd(p, vneg(k), vneg(l)); s3 = s1
    return ([('V', 'a2'), ('S', s3, 's3'), ('V', 'a4'), ('S', s2, 's2'), ('V', 'a3'), ('S', s1, 's1'), ('V', 'a1')],
            [('a1', 'a2', k, 'k'), ('a3', 'a4', l, 'l')])

def g_crossed(k, l, p):
    s1 = vadd(p, vneg(k)); s2 = vadd(p, vneg(k), vneg(l)); s3 = vadd(p, vneg(l))
    return ([('V', 'a4'), ('S', s3, 's3'), ('V', 'a2'), ('S', s2, 's2'), ('V', 'a3'), ('S', s1, 's1'), ('V', 'a1')],
            [('a1', 'a2', k, 'k'), ('a3', 'a4', l, 'l')])

GRAPHS = {'one': g_oneloop, 'rainbow': g_rainbow, 'crossed': g_crossed}

# rule routing at p = 0: (k, l) in terms of (q, r) such that the site line carries q
ROUTE = {('one', 's1'): ((-1, 0), (0, 0)), ('one', 's3'): ((-1, 0), (0, 0)),
         ('rainbow', 's1'): ((-1, 0), (0, 1)), ('rainbow', 's3'): ((-1, 0), (0, 1)),
         ('rainbow', 's2'): ((0, 1), (-1, -1)),
         ('crossed', 's1'): ((-1, 0), (0, 1)), ('crossed', 's3'): ((0, 1), (-1, 0)),
         ('crossed', 's2'): ((0, 1), (-1, -1))}


def build(B, elems, photons, site, mode, proj, XI, dress, cvals, mname='m'):
    """Diagram for an open line (with projector) and photons; site = label of the Ward-insertion line (or None
    when an 'MV' element carries the current); dress: photon label -> pieces ('b' or 'c')."""
    D = Diagram(B)
    D.raw(1, 'g_(1,%s)' % proj)
    for el in elems:
        if el[0] == 'V':
            D.vertex(1, el[1])
        elif el[0] == 'S':
            if el[2] == site: D.site(1, el[1], mode, proj)
            else: D.prop(1, el[1])
        elif el[0] == 'KCT':
            D.kin_ct(1, el[1], el[2])
        elif el[0] == 'MV':
            D.missing_vertex(1, el[1], proj)
        elif el[0] == 'G':                     # bare current vertex gbar^mu (soft factor)
            D.raw(1, 'g_(1,%s)' % proj)
        else:
            raise ValueError(el)
    for (a, b, M, lab) in photons:
        pcs = dress.get(lab, [])
        if pcs:
            photon_chain(D, a, b, M, XI, pcs, [mname], cvals)
        else:
            D.photon(a, b, M, XI)
    return D


def branches_for(dress):
    """list of (branch name, dress dict with pieces, ct unit vector index or None)."""
    if not dress: return [('plain', {}, None)]
    (lab, _), = dress.items()
    out = [('b', {lab: ['b']}, None)]
    for i in range(3):
        out.append(('c%d' % i, {lab: ['c']}, i))
    return out


def run_steps(TL, B, steps, cv):
    """TL: list of (T, ct index or None) branches.  Steps: ('int', v), ('ctval',) (multiply the unit-structure
    counterterm branches by their values), ('K',) = (1 - K) on the current subgraph.  Once 'ctval' has been
    applied the branches are merged (so a K after 'ctval' acts on bubble + counterterm together: nested forest)."""
    TL = list(TL); merged = False
    for st in steps:
        if st[0] == 'int':
            v = st[1]
            TL = [((integrate(T, B, v) if any(M[B.idx(v)] != 0 for (eg, gk, dens) in T for (M, n, j) in dens) else T), ci)
                  for (T, ci) in TL]
        elif st[0] == 'K':
            TL = [(T_merge(T, T_scale(Kop(T), qq(-1))), ci) for (T, ci) in TL]
        elif st[0] == 'ctval':
            TL = [(T_merge(*[(T_scale(T, cv[ci]) if ci is not None else T) for (T, ci) in TL]), None)]
            merged = True
        else:
            raise ValueError(st)
    if not merged:
        TL = [(T_merge(*[(T_scale(T, cv[ci]) if ci is not None else T) for (T, ci) in TL]), None)]
    return TL[0][0]


def group_rule(graph, site, XI, cv, dress=None, steps=(), extra_elems=None):
    """hard region of the group (graph, site) at p = 0: returns cj (j, eg, gk) -> [(LS, None)] for P1 = x."""
    dress = dress or {}
    B = Basis(['q', 'r', 'm'])
    kc, lc = ROUTE[(graph, site)]
    k = (kc[0], kc[1], 0); l = (lc[0], lc[1], 0); p = (0, 0, 0)
    elems, photons = (extra_elems(k, l, p) if extra_elems else GRAPHS[graph](k, l, p))
    TL = []
    for (bn, dr, ci) in branches_for(dress):
        cvb = UNIT[ci] if ci is not None else cv
        D = build(B, elems, photons, site, 'rule', 'mu', XI, dr, cvb)
        D.factor(qq(I**len(photons)/(16*I)))
        TL.append((D.terms(tag='R%s%s%s' % (graph, site, bn)), ci))
    T = run_steps(TL, B, steps, cv)
    return outer_to_cj({}, T, B, 'q')


def group_direct(graph, site, XI, cv, dress=None, steps=(), elems_fn=None, nloops=None, order=0):
    """direct d-dim evaluation at p != 0: returns (x, y) sympy (with L)."""
    dress = dress or {}
    B = Basis(['k', 'l', 'm', 'p'])
    k, l, m, p = B.e(0), B.e(1), B.e(2), B.e(3)
    elems, photons = (elems_fn(k, l, p) if elems_fn else GRAPHS[graph](k, l, p))
    nl = nloops if nloops is not None else len(photons)
    out = {}
    for pj in ('P1', 'P2'):
        proj = 'mu' if pj == 'P1' else 'p'
        TL = []
        for (bn, dr, ci) in branches_for(dress):
            cvb = UNIT[ci] if ci is not None else cv
            D = build(B, elems, photons, site, 'direct', proj, XI, dr, cvb)
            D.factor(I**nl)
            TL.append((D.terms(tag='D%s%s%s%s' % (graph, site, bn, pj)), ci))
        st = list(steps) + [('int', 'm'), ('int', 'l'), ('int', 'k')]
        tot = run_steps(TL, B, st, cv)
        if pj == 'P1':
            out[pj] = expand_p(T_scale(tot, qq(1/(16*I))), B, 'p', order, extra=0)
        else:
            out[pj] = sp.expand(-expand_p(T_scale(tot, qq(1/(4*I))), B, 'p', order, extra=1))
    return proj_xy(out['P1'], out['P2'])


# ------------------------------------------------------------------ factorised soft region of a rainbow inner site
def soft_hard_factor(XI, cv, dress_l):
    """hard subgraph at zero soft momenta: [gbar_a4 site(q) gbar_a3] photon l = -q (dressed or not),
    H^mu = h(s) gbar^mu, h = tr[gbar_mu H^mu]/16.  Returns cj-like dict (j, eg, gk) -> LS."""
    B = Basis(['q', 'r', 'm'])
    q = (1, 0, 0); mq = (-1, 0, 0)
    elems = [('V', 'a4'), ('S', q, 's2'), ('V', 'a3')]
    photons = [('a3', 'a4', mq, 'l')]
    dress = {'l': ['b']} if dress_l else {}
    TL = []
    for (bn, dr, ci) in branches_for(dress):
        cvb = UNIT[ci] if ci is not None else cv
        D = build(B, elems, photons, 's2', 'rule', 'mu', XI, dr, cvb)
        D.factor(qq(I/16))
        TL.append((D.terms(tag='H%s' % bn), ci))
    T = run_steps(TL, B, [('int', 'm')], cv)
    return outer4(T, B, 'q')


def soft_factor(XI, cv, dress_k):
    """soft one-/two-loop graph: [gbar_a2 S(p-k) gbar^mu S(p-k) gbar_a1] photon k (dressed or not), at p.
    Returns (x_S, y_S) sympy Laurent (with L), normalised like X (P1 = tr/(16 i))."""
    def el(k, l, p):
        s = vadd(p, vneg(k))
        return [('V', 'a2'), ('S', s, 'sa'), ('G',), ('S', s, 'sb'), ('V', 'a1')], [('a1', 'a2', k, 'k')]
    return group_direct('one', None, XI, cv, {'k': ['b']} if dress_k else {}, (), elems_fn=el, nloops=1, order=SOFT_ORDER)


def soft_region_cj(XI, cv, inner_dressed, outer_dressed):
    """factorised leading soft region of the rainbow group with the site on the inner line: c_j = h_j * S.
    Returns (cj_x, cj_y) for the lemma."""
    h = soft_hard_factor(XI, cv, inner_dressed)
    xS, yS = soft_factor(XI, cv, outer_dressed)
    cjx, cjy = {}, {}
    for key, c in h.items():
        cj_add(cjx, key, c, xS); cj_add(cjy, key, c, yS)
    return cjx, cjy, h, (xS, yS)

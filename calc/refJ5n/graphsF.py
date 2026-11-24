"""Referee J5n: explicit multi-loop graphs (two-loop skeletons, their bubble/counterterm insertions, two-triangle graph).
Own enumeration (see report): contributions to T (= -P.M), V (= Q.M/(i g f Q^2) piece), units a^n, colour included."""
import sympy as sp
from engF import Graph, comp, dotf, slash, add, ep, L, xi
CA, C2, S2 = sp.symbols('CA C2 S2')
I = sp.I
Qd = {'Q': 1}
Z = {}


def neg(m): return {k: -v for k, v in m.items()}


def proj_T(g, mu, nu):
    if g.bm:
        g.fac.append('(dbar(%s,%s)-Q(%s)*Q(%s))/3' % (mu, nu, mu, nu))
    else:
        g.fac.append('(d_(%s,%s)-Q(%s)*Q(%s))*INV3' % (mu, nu, mu, nu))


def V3str(g, m, n, r, k1, k2, k3, bar):
    def sub(a, b): return add((1, a), (-1, b))
    if bar:
        D = lambda a, b: 'dbar(%s,%s)' % (a, b)
    else:
        D = lambda a, b: 'd_(%s,%s)' % (a, b)
    return '(%s*%s+%s*%s+%s*%s)' % (D(m, n), comp(sub(k1, k2), r, bar), D(n, r), comp(sub(k2, k3), m, bar),
                                     D(r, m), comp(sub(k3, k1), n, bar))


def lam3s(g):
    return '((-2/3*IEP+1/6))' if g.bm else '((-2/3*IEP))'


def Xs(g, r, s, q):
    """BM one-loop S2 GG counterterm vertex (-S_ct''), indices r,s, momentum q"""
    if g.bm:
        qbqb = dotf(q, q, True); qq = dotf(q, q)
        return ('((2/3*IEP-5/6)*(%s*dbar(%s,%s)-%s*%s)+(%s-%s)*IEP/3*dbar(%s,%s)+1/3*%s*dbar(%s,%s))'
                % (qbqb, r, s, comp(q, r, True), comp(q, s, True), qq, qbqb, r, s, qbqb, r, s))
    return '2/3*IEP*(%s*d_(%s,%s)-%s*%s)' % (dotf(q, q), r, s, comp(q, r), comp(q, s))


def gluon_line(g, u, v, mu_u, mu_v, q, ins, lbub='l3'):
    """gluon from vertex u (index mu_u) to v (index mu_v), momentum q flowing u->v; ins None|'b'|'s'"""
    if ins is None:
        p = g.prop(u, v, q)
        g.gluon(mu_u, mu_v, q, p)
        return p
    if ins == 's':
        p = g.prop(u, v, q, 2)
        r, s = g.idx(), g.idx()
        g.gluon(mu_u, r, q, p)
        g.fac.append(Xs(g, r, s, q)); g.coef *= S2
        g.gluon(s, mu_v, q, p)
        return p
    # explicit bubble R (u side), S (v side)
    R, S = u + 'R', u + 'S'
    r, s = g.idx(), g.idx()
    p1 = g.prop(u, R, q)
    g.gluon(mu_u, r, q, p1)
    x, pn = g.fermion_loop([R, S], {R: q, S: neg(q)}, lbub, {R: r, S: s}, S2)
    g.setloop(lbub, pn[-1])
    p2 = g.prop(S, v, q)
    g.gluon(s, mu_v, q, p2)
    return p1


def T_F(scheme, s1, s2):
    g = Graph(scheme, 3)
    mu, nu, b1, b2, c1, c2 = [g.idx() for _ in range(6)]
    k = {'l3': 1}
    o1 = ['A1', 'B1', 'C1'] if s1 > 0 else ['A1', 'C1', 'B1']
    o2 = ['A2', 'B2', 'C2'] if s2 > 0 else ['A2', 'C2', 'B2']
    inf1 = {'A1': Qd, 'B1': k, 'C1': neg(add((1, Qd), (1, k)))}
    inf2 = {'A2': neg(Qd), 'B2': neg(k), 'C2': add((1, Qd), (1, k))}
    x1, pn1 = g.fermion_loop(o1, inf1, 'l1', {'A1': mu, 'B1': b1, 'C1': c1}, 1)
    g.setloop('l1', pn1[-1])
    x2, pn2 = g.fermion_loop(o2, inf2, 'l2', {'A2': nu, 'B2': b2, 'C2': c2}, 1)
    g.setloop('l2', pn2[-1])
    pg = g.prop('B2', 'B1', k); g.gluon(b2, b1, k, pg); g.setloop('l3', pg)
    pg2 = g.prop('C1', 'C2', add((1, Qd), (1, k))); g.gluon(c1, c2, add((1, Qd), (1, k)), pg2)
    proj_T(g, mu, nu)
    g.qin, g.qout = 'A1', 'A2'
    g.coef *= -1 * sp.Rational(1, 2) * (-sp.Rational(1, 4) * s1 * s2) * CA * S2 ** 2    # T = -P.M ; weight 1/2 ; colour
    return g


def T_box(scheme, order, ins=None):
    """order: cyclic order of 'M','N','A','B' (trace order); internal gluon B->A momentum l2"""
    nl = 2 if ins is None or ins == 's' else 3
    g = Graph(scheme, nl)
    mu, nu, ia, ib = [g.idx() for _ in range(4)]
    k = {'l2': 1}
    inf = {'M': Qd, 'N': neg(Qd), 'A': k, 'B': neg(k)}
    pos = {v: i for i, v in enumerate(order)}
    adjacent = (abs(pos['A'] - pos['B']) % 2) == 1
    col = C2 * S2 if adjacent else (C2 - CA / 2) * S2
    x, pn = g.fermion_loop(order, inf, 'l1', {'M': mu, 'N': nu, 'A': ia, 'B': ib}, col)
    g.setloop('l1', pn[-1])
    p = gluon_line(g, 'B', 'A', ib, ia, k, ins)
    g.setloop('l2', p)
    proj_T(g, mu, nu)
    g.qin, g.qout = 'M', 'N'
    g.coef *= -1 * sp.Rational(1, 2)           # T = -P.M ; weight 1/2 over directed cycles
    return g


def T_tri(scheme, s, ins=None, line='B', s3=False):
    nl = 2 + (1 if ins == 'b' else 0)
    g = Graph(scheme, nl)
    mu, nu, ib, ic, xb, xc = [g.idx() for _ in range(6)]
    k = {'l2': 1}
    kc = add((1, Qd), (-1, k))
    order = ['A', 'B', 'C'] if s > 0 else ['A', 'C', 'B']
    inf = {'A': Qd, 'B': neg(k), 'C': neg(kc)}
    # colour: triangle f-part (i/2) s S2 ; 3g i f ; f f = CA
    x, pn = g.fermion_loop(order, inf, 'l1', {'A': mu, 'B': ib, 'C': ic}, (I / 2) * s * S2 * I * CA)
    g.setloop('l1', pn[-1])
    pb = gluon_line(g, 'B', 'X', ib, xb, k, ins if line == 'B' else None)
    g.setloop('l2', pb)
    gluon_line(g, 'C', 'X', ic, xc, kc, ins if line == 'C' else None)
    v3 = V3str(g, nu, xb, xc, neg(Qd), k, kc, s3 and g.bm)
    g.fac.append(v3 if not s3 else lam3s(g) + '*' + v3)
    if s3: g.coef *= S2
    proj_T(g, mu, nu)
    g.qin, g.qout = 'A', 'X'
    g.coef *= -1 * sp.Rational(1, 2) * 2       # x2: mirror graph (triangle on the nu side) is equal by mu<->nu, Q->-Q
    return g


def V_tri(scheme, s, ins=None, line='B'):
    nl = 2 + (1 if ins == 'b' else 0)
    g = Graph(scheme, nl)
    mu, ib, ic, r1, r2 = [g.idx() for _ in range(5)]
    k = {'l2': 1}
    order = ['A', 'B', 'C'] if s > 0 else ['A', 'C', 'B']
    inf = {'A': Z, 'B': neg(k), 'C': k}
    # colour: (i/2) s S2 x (ghost/tree i) x kappa_V,  kappa_V = -CA/2
    x, pn = g.fermion_loop(order, inf, 'l1', {'A': mu, 'B': ib, 'C': ic}, (I / 2) * s * S2 * I * (-CA / 2))
    g.setloop('l1', pn[-1])
    pb = gluon_line(g, 'B', 'G1', ib, r1, k, ins if line == 'B' else None)
    g.setloop('l2', pb)
    gluon_line(g, 'G2', 'C', r2, ic, k, ins if line == 'C' else None)
    g.prop('G1', 'G2', add((1, Qd), (1, k)))
    g.fac.append(comp(add((1, Qd), (1, k)), r1) + '*Q(%s)*Q(%s)' % (r2, mu))
    g.qin, g.qout = 'G1', 'G2'
    return g


def T_bubble(scheme, kin_line=None):
    """one-loop fermion bubble; kin_line: put the kinetic insertion -kappa qb^2/q^2 on that propagator (0 or 1)"""
    g = Graph(scheme, 1)
    mu, nu = g.idx(), g.idx()
    x, pn = g.fermion_loop(['M', 'N'], {'M': Qd, 'N': neg(Qd)}, 'l1', {'M': mu, 'N': nu}, S2)
    g.setloop('l1', pn[-1])
    if kin_line is not None:
        u, v, mom, pw = g.props[pn[kin_line] - 1]
        g.props[pn[kin_line] - 1] = (u, v, mom, 2)
        g.fac.append(dotf(mom, mom, g.bm))
    proj_T(g, mu, nu)
    g.qin, g.qout = 'M', 'N'
    g.coef *= -1
    return g


# ---------------- pure-gauge one-loop skeletons with explicit insertions (classes A, B, C) ----------------
def gluon_chain(g, u, v, mu_u, mu_v, q, ins, bubs):
    """gluon u->v, momentum q, insertions ins (tuple of 'b'/'s'); explicit bubbles take loop names from bubs (list, consumed)"""
    cur_u, cur_i = u, mu_u
    first = None
    g.nchain = getattr(g, 'nchain', 0) + 1
    tagc = 'c%d' % g.nchain
    for n, t in enumerate(ins):
        r, s = g.idx(), g.idx()
        if t == 's':
            # gluon segment then 2-point counterterm vertex node W (2-valent, merged later)
            W = '%s_%s_%s_w%d' % (u, v, tagc, n)
            p = g.prop(cur_u, W, q); g.gluon(cur_i, r, q, p)
            g.fac.append(Xs(g, r, s, q)); g.coef *= S2
            first = first or p
            cur_u, cur_i = W, s
        else:
            R, S = '%s_%s_%s_R%d' % (u, v, tagc, n), '%s_%s_%s_S%d' % (u, v, tagc, n)
            p = g.prop(cur_u, R, q); g.gluon(cur_i, r, q, p)
            first = first or p
            lb = bubs.pop(0)
            x, pn = g.fermion_loop([R, S], {R: q, S: neg(q)}, lb, {R: r, S: s}, S2)
            g.setloop(lb, pn[-1])
            cur_u, cur_i = S, s
    p = g.prop(cur_u, v, q); g.gluon(cur_i, mu_v, q, p)
    return first or p


def nloops_of(ins_all):
    return 1 + sum(1 for t in ins_all if t == 'b')


def T_gl(scheme, ins1=(), ins2=(), s3=(False, False)):
    g = Graph(scheme, nloops_of(ins1 + ins2))
    mu, nu, a1, a2, c1, c2 = [g.idx() for _ in range(6)]
    k = {'l1': 1}; k2 = add((1, Qd), (-1, k))
    bubs = ['l2', 'l3']
    p = gluon_chain(g, 'X1', 'X2', a1, a2, k, ins1, bubs)
    g.setloop('l1', p if not ins1 else p)
    gluon_chain(g, 'X1', 'X2', c1, c2, k2, ins2, bubs)
    for bar, (m, i1, i2, ks) in zip([x and g.bm for x in s3], [(mu, a1, c1, (Qd, neg(k), neg(k2))), (nu, a2, c2, (neg(Qd), k, k2))]):
        v3 = V3str(g, m, i1, i2, ks[0], ks[1], ks[2], bar)
        if bar or s3[0 if m == mu else 1]:
            v3 = lam3s(g) + '*' + v3; g.coef *= S2
        g.fac.append(v3)
    proj_T(g, mu, nu)
    g.qin, g.qout = 'X1', 'X2'
    g.coef *= sp.Rational(1, 2) * CA
    return g


def Gt_g(scheme, ins=()):
    g = Graph(scheme, nloops_of(ins))
    m, n = g.idx(), g.idx()
    k = {'l1': 1}; q = add((1, Qd), (-1, k))
    p = g.prop('Y2', 'Y1', k); g.setloop('l1', p)
    gluon_chain(g, 'Y2', 'Y1', n, m, q, ins, ['l2', 'l3'])
    g.fac.append('Q(%s)*l1(%s)' % (m, n))
    g.qin, g.qout = 'Y2', 'Y1'
    g.coef *= -CA
    return g


def V_exg(scheme, ins=()):
    g = Graph(scheme, nloops_of(ins))
    r, s, mu = g.idx(), g.idx(), g.idx()
    k = {'l1': 1}; q = add((1, Qd), (-1, k))
    p = g.prop('A', 'B', k); g.setloop('l1', p)
    g.prop('B', 'C', k)
    gluon_chain(g, 'A', 'C', r, s, q, ins, ['l2', 'l3'])
    g.fac.append('l1(%s)*l1(%s)*Q(%s)*Q(%s)' % (r, mu, s, mu))
    g.qin, g.qout = 'A', 'C'
    g.coef *= CA / 2
    return g


def V_3gg(scheme, ins1=(), ins2=(), s3=False):
    g = Graph(scheme, nloops_of(ins1 + ins2))
    r1, s1, r2, s2, mu = [g.idx() for _ in range(5)]
    k = {'l1': 1}; q = add((1, Qd), (-1, k))
    p = g.prop('A', 'C', k); g.setloop('l1', p)
    bubs = ['l2', 'l3']
    gluon_chain(g, 'A', 'X', r1, s1, q, ins1, bubs)
    gluon_chain(g, 'X', 'C', s2, r2, q, ins2, bubs)
    v3 = V3str(g, mu, s1, s2, Z, q, neg(q), s3 and g.bm)
    g.fac.append(v3 if not s3 else lam3s(g) + '*' + v3)
    if s3: g.coef *= S2
    g.fac.append('l1(%s)*Q(%s)*Q(%s)' % (r1, r2, mu))
    g.qin, g.qout = 'A', 'C'
    g.coef *= CA / 2
    return g

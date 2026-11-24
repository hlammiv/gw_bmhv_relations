"""SC6 Feynman rules -> FORM/Forcer programs (own code; only the FORM buffer header calc/trackM4/form_hdr.txt is
shared with other tracks).

Conventions (Peskin, Minkowski, coupling g stripped, a = g^2/16pi^2 per loop):
  gluon propagator  -i[g - (1-xi) q q/q^2]/q^2      fermion propagator i qslash/q^2 (q along the arrow)
  ghost propagator  i/q^2                           ghost vertex -f^{a_out b c_in} q_out^mu
  fermion vertex    i gamma^mu T^a P_R  (BMHV: i gammabar^mu T^a P_R)
  V3  f^{abc}[g^{mn}(k-p)^r + g^{nr}(p-q)^m + g^{rm}(q-k)^n]  (incoming momenta)
  V4  -i[f^{abe}f^{cde}(g^{mr}g^{ns}-g^{ms}g^{nr}) + f^{ace}f^{bde}(g^{mn}g^{rs}-g^{ms}g^{nr})
         + f^{ade}f^{bce}(g^{mn}g^{rs}-g^{mr}g^{ns})]
  closed fermion loop: (-1) Tr[...] with P_R -> 1/2 (gamma5-odd part dropped).  BMHV lemma (proved in the note):
     gammabar^mu P_R kslash gammabar^nu P_R = gammabar^mu kbarslash gammabar^nu P_R,
  so a BMHV fermion loop is (1/2) Tr_4 of barred gammas and barred momenta; NDR: (1/2) Tr_d.
  closed ghost loop (-1).  Each loop: Wick rotation i x (Euclidean integral in Forcer's MSbar normalization).
One-loop counterterm vertices (BM 2004.14398 choices as used throughout the repository, KS/L P_R kinetic term):
  Fk  i c qslash (barred in BMHV),  c = -xi C2/ep  [+ (5+xi)/6 C2 finite, BMHV]
  Fv  c x i gamma^mu T^a,            c = -xi C2/ep - (3+xi)/4 CA/ep
  Gs  NDR i S2 (2/3ep)(g q^2 - q q);  BMHV i S2[(2/3ep - 5/6) Tbar + (1/3ep) gbar qhat^2 + (1/3) gbar qbar^2],
      Tbar = gbar qbar^2 - qbar qbar
  V3s (-2/3ep [+1/6 BMHV]) S2 x tree V3 (barred in BMHV);  V4s -2/3ep S2 x tree V4 (barred in BMHV)
  V4t (BMHV only) i/12 sum_{sigma in S4} Tr_R[T^s0 T^s1 T^s2 T^s3] gbar^{s0 s1} gbar^{s2 s3}
Barred objects: tensor Gb(a4, x) (a4 4-dim, x d-dim) = gbar projector; rules Gb(a,k)=kbar(a), Gb(a,x)Gb(b,x)=d(a,b).
Momentum modes: 'taylor' (BMHV GG: p = pbar + phat, Forcer external Q = pbar, lines with p Taylor expanded in
phat to second order; hat quantities averaged with hatmom.h); 'bar' (p = pbar, phat = 0); 'ndr'.
"""
import os, re, subprocess, sys
from fractions import Fraction as Fr
import gen

HERE = os.path.dirname(os.path.abspath(__file__))
FORM = os.path.expanduser('~/opt/form/bin/form')
FORCER = os.path.expanduser('~/opt/src/forcer')
FW = os.path.join(HERE, 'fw')
HDR = open(os.path.join(HERE, '..', 'trackM4', 'form_hdr.txt')).read()
EXTIDX = {'E1': 'muext', 'E2': 'nuext', 'E3': 'rhoext'}
EXTCOL = {'E1': 'A', 'E2': 'B', 'E3': 'C'}


def cs(c):
    c = Fr(c)
    return '(%d)' % c.numerator if c.denominator == 1 else '(%d/%d)' % (c.numerator, c.denominator)


class Ctx:
    def __init__(self, mode):
        self.mode = mode            # 'ndr', 'bar', 'taylor'
        self.bm = mode != 'ndr'
        self.n4 = 0
        self.idx4 = []
        self.idxd = set(['muext', 'nuext', 'rhoext'])

    def new4(self, pre='b'):
        self.n4 += 1
        s = '%s%d' % (pre, self.n4)
        self.idx4.append(s)
        return s

    # vectors
    def vec(self, q, I):
        t = []
        for k, c in sorted(q.items()):
            if k == 'p':
                t.append('%s*(pb(%s)+ph(%s))' % (cs(c), I, I) if self.mode == 'taylor' else '%s*pb(%s)' % (cs(c), I))
            else:
                t.append('%s*%s(%s)' % (cs(c), k, I))
        return '(' + '+'.join(t) + ')' if t else '0'

    def vecb(self, q, b):
        """barred vector with a 4-dim index b"""
        t = []
        for k, c in sorted(q.items()):
            t.append('%s*%s(%s)' % (cs(c), 'pb' if k == 'p' else 'kb' + k[1], b))
        return '(' + '+'.join(t) + ')' if t else '0'

    def slash(self, q):
        t = []
        for k, c in sorted(q.items()):
            if self.bm:
                t.append('%s*g_(2,%s)' % (cs(c), 'pb' if k == 'p' else 'kb' + k[1]))
            else:
                t.append('%s*g_(2,%s)' % (cs(c), 'pb' if k == 'p' else k))
        return '(' + '+'.join(t) + ')' if t else '0'

    def comps(self, q, barred=False):
        out = []
        for k, c in q.items():
            if k == 'p':
                if barred or self.mode != 'taylor':
                    out.append(('pb', c))
                else:
                    out.append(('pb', c)); out.append(('ph', c))
            else:
                out.append(('kb' + k[1] if barred else k, c))
        return out

    def dot(self, q, r, barred=False):
        A, B = self.comps(q, barred), self.comps(r, barred)
        t = ['%s*%s.%s' % (cs(ca * cb), va, vb) for va, ca in A for vb, cb in B]
        return '(' + '+'.join(t) + ')' if t else '0'

    def gbar(self, I, J):
        b = self.new4()
        return 'Gb(%s,%s)*Gb(%s,%s)' % (b, I, b, J)

    def gmet(self, I, J, barred):
        return self.gbar(I, J) if barred else 'd_(%s,%s)' % (I, J)

    def vecI(self, q, I, barred):
        if not barred:
            return self.vec(q, I)
        b = self.new4()
        return 'Gb(%s,%s)*%s' % (b, I, self.vecb(q, b))


def v3_lorentz(ctx, I, K, barred):
    g = lambda x, y: ctx.gmet(x, y, barred)
    v = lambda q, x: ctx.vecI(q, x, barred)
    return '(%s*%s+%s*%s+%s*%s)' % (g(I[0], I[1]), v(gen.vadd(K[0], gen.vscale(K[1], -1)), I[2]),
                                    g(I[1], I[2]), v(gen.vadd(K[1], gen.vscale(K[2], -1)), I[0]),
                                    g(I[2], I[0]), v(gen.vadd(K[2], gen.vscale(K[0], -1)), I[1]))


def ct_coef(t, bm):
    if t == 'Fk':
        return '(C2*(-xi*epi%s))' % ('+5/6+xi/6' if bm else '')
    if t == 'Fv':
        return '(C2*(-xi)*epi+CA*(-3/4-xi/4)*epi)'
    if t == 'V3s':
        return '(S2*(-2/3*epi%s))' % ('+1/6' if bm else '')
    if t == 'V4s':
        return '(S2*(-2/3)*epi)'
    raise ValueError(t)


def graph_terms(G, w, mode):
    """-> dict with the factors of the graph attached to nodes and edges (None if the graph vanishes)"""
    ctx = Ctx(mode)
    L, mom, fams = gen.route(G)
    ext = {i for i, t in enumerate(G.nodes) if t.startswith('E')}
    # endpoint indices and colour labels
    idx = {}
    col = {}
    for e, (k, u, v) in enumerate(G.edges):
        if u in ext:
            idx[(e, v)] = EXTIDX[G.nodes[u]]; col[e] = EXTCOL[G.nodes[u]]
        elif v in ext:
            idx[(e, u)] = EXTIDX[G.nodes[v]]; col[e] = EXTCOL[G.nodes[v]]
        else:
            col[e] = 'c%d' % e
            if k == 'g':
                idx[(e, u)] = 'x%da' % e; idx[(e, v)] = 'x%db' % e
                ctx.idxd.add('x%da' % e); ctx.idxd.add('x%db' % e)

    def inc(n):
        """incident edges of node n with incoming momentum"""
        out = []
        for e, (k, u, v) in enumerate(G.edges):
            if v == n:
                out.append((e, k, 'in', mom[e]))
            if u == n:
                out.append((e, k, 'out', gen.vscale(mom[e], -1)))
        return out

    pre = [cs(w), 'i_^%d' % L]
    nodefac = {}
    edgefac = {}
    net = []
    multi = None            # V4-type node: list of (extra colour net, lorentz)
    multinode = None
    for e, (k, u, v) in enumerate(G.edges):
        if e not in fams:
            continue
        j = fams[e]
        D = 'Dn%d' % j
        q = mom[e]
        if k == 'g':
            Ia, Ib = idx[(e, u)], idx[(e, v)]
            edgefac[e] = '(-i_)*(d_(%s,%s)+(1-xi)*%s*%s*%s)*(-%s)' % (Ia, Ib, ctx.vec(q, Ia), ctx.vec(q, Ib), D, D)
        elif k == 'c':
            edgefac[e] = 'i_*(-%s)' % D
    nghost = 0
    for n, t in enumerate(G.nodes):
        if t.startswith('E') or t in ('F', 'Fv', 'Fk'):
            continue
        legs = inc(n)
        fac = nodefac.setdefault(n, [])
        if t in ('V3', 'V3s'):
            I = [idx[(e, n)] for (e, k, d, q) in legs]
            K = [q for (e, k, d, q) in legs]
            net.append(('f', tuple(col[e] for (e, k, d, q) in legs)))
            if t == 'V3':
                fac.append(v3_lorentz(ctx, I, K, False))
            else:
                fac.append(v3_lorentz(ctx, I, K, ctx.bm))
                fac.append(ct_coef(t, ctx.bm))
        elif t in ('V4', 'V4s'):
            assert multi is None
            I = [idx[(e, n)] for (e, k, d, q) in legs]
            c = [col[e] for (e, k, d, q) in legs]
            bar = (t == 'V4s' and ctx.bm)
            g = lambda x, y: ctx.gmet(x, y, bar)
            ee = 'q%d' % n
            m_, n_, r_, s_ = I
            multinode = n
            multi = [([('f', (c[0], c[1], ee)), ('f', (c[2], c[3], ee))],
                      '(-i_)*(%s*%s-%s*%s)' % (g(m_, r_), g(n_, s_), g(m_, s_), g(n_, r_))),
                     ([('f', (c[0], c[2], ee)), ('f', (c[1], c[3], ee))],
                      '(-i_)*(%s*%s-%s*%s)' % (g(m_, n_), g(r_, s_), g(m_, s_), g(n_, r_))),
                     ([('f', (c[0], c[3], ee)), ('f', (c[1], c[2], ee))],
                      '(-i_)*(%s*%s-%s*%s)' % (g(m_, n_), g(r_, s_), g(m_, r_), g(n_, s_)))]
            if t == 'V4s':
                fac.append(ct_coef(t, ctx.bm))
        elif t == 'V4t':
            assert multi is None
            if not ctx.bm:
                return None
            I = [idx[(e, n)] for (e, k, d, q) in legs]
            c = [col[e] for (e, k, d, q) in legs]
            import itertools
            multinode = n
            multi = []
            for sg in itertools.permutations(range(4)):
                multi.append(([('tr', tuple(c[s] for s in sg))],
                              '(1/12)*i_*%s*%s' % (ctx.gbar(I[sg[0]], I[sg[1]]), ctx.gbar(I[sg[2]], I[sg[3]]))))
        elif t == 'Gs':
            (e0, k0, d0, q0), (e1, k1, d1, q1) = legs
            I0, I1 = idx[(e0, n)], idx[(e1, n)]
            q = q0
            net.append(('delta', (col[e0], col[e1])))
            if ctx.bm:
                b1, b2 = ctx.new4(), ctx.new4()
                Tb = '(%s*%s-Gb(%s,%s)*%s*Gb(%s,%s)*%s)' % (ctx.gbar(I0, I1), ctx.dot(q, q, True), b1, I0,
                                                          ctx.vecb(q, b1), b2, I1, ctx.vecb(q, b2))
                fac.append('i_*S2*((2/3*epi-5/6)*%s+(1/3)*epi*%s*(%s-%s)+(1/3)*%s*%s)' % (
                    Tb, ctx.gbar(I0, I1), ctx.dot(q, q), ctx.dot(q, q, True), ctx.gbar(I0, I1), ctx.dot(q, q, True)))
            else:
                fac.append('i_*S2*(2/3)*epi*(%s*d_(%s,%s)-%s*%s)' % (ctx.dot(q, q), I0, I1, ctx.vec(q, I0), ctx.vec(q, I1)))
        elif t == 'C':
            gl = [x for x in legs if x[1] == 'g']
            cin = [x for x in legs if x[1] == 'c' and x[2] == 'in'][0]
            cout = [x for x in legs if x[1] == 'c' and x[2] == 'out'][0]
            (eg, _, _, _) = gl[0]
            qout = mom[cout[0]]
            fac.append('(-1)*%s' % ctx.vec(qout, idx[(eg, n)]))
            net.append(('f', (col[cout[0]], col[eg], col[cin[0]])))
            nghost = 1
        else:
            raise ValueError(t)
    if nghost:
        pre.append('(-1)')
    # fermion cycle
    fnodes = [n for n, t in enumerate(G.nodes) if t in ('F', 'Fv', 'Fk')]
    if fnodes:
        nxt = {}
        for e, (k, u, v) in enumerate(G.edges):
            if k == 'f':
                nxt[u] = (v, e)
        start = fnodes[0]
        cyc = [start]
        while True:
            v, e = nxt[cyc[-1]]
            if v == start:
                break
            cyc.append(v)
        # trace order: V1 S(r->1) Vr S(r-1 -> r) ... V2 S(1->2)
        incoming = {}
        for e, (k, u, v) in enumerate(G.edges):
            if k == 'f':
                incoming[v] = e
        order = [cyc[0]] + cyc[:0:-1]
        chain = []
        trc = []
        for n in order:
            t = G.nodes[n]
            ein = incoming[n]
            if t in ('F', 'Fv'):
                eg = [e for e, (k, u, v) in enumerate(G.edges) if k == 'g' and n in (u, v)][0]
                I = idx[(eg, n)]
                if ctx.bm:
                    a4 = ctx.new4('a')
                    chain.append('i_*g_(2,%s)*Gb(%s,%s)' % (a4, a4, I))
                else:
                    chain.append('i_*g_(2,%s)' % I)
                trc.append(col[eg])
                if t == 'Fv':
                    chain.append(ct_coef('Fv', ctx.bm))
            else:
                chain.append('i_*%s*%s' % (ctx.slash(mom[ein]), ct_coef('Fk', ctx.bm)))
            chain.append('i_*%s*(-Dn%d)' % (ctx.slash(mom[ein]), fams[ein]))
        pre.append('(-1/2)')
        chainfac = '*'.join(chain)
        net.append(('tr', tuple(trc)))
    else:
        chainfac = None
    return dict(L=L, pre=pre, nodefac=nodefac, edgefac=edgefac, chain=chainfac, fnodes=fnodes, multi=multi,
                multinode=multinode, net=net, ctx=ctx, G=G)


PROJ = {
    ('GG', 'ndr'): {'Pgb': 'd_(muext,nuext)', 'Pbb': 'pb(muext)*pb(nuext)'},
    ('GG', 'bar'): {'Pgb': 'Gb(c1,muext)*Gb(c1,nuext)', 'Pbb': 'pb(muext)*pb(nuext)'},
    ('GG', 'taylor'): {'Pgb': 'Gb(c1,muext)*Gb(c1,nuext)', 'Pbb': 'pb(muext)*pb(nuext)',
                       'Pgh': '(d_(muext,nuext)-Gb(c1,muext)*Gb(c1,nuext))', 'Phh': 'ph(muext)*ph(nuext)',
                       'Pbh': 'pb(muext)*ph(nuext)', 'Phb': 'ph(muext)*pb(nuext)'},
    ('GGG', 'ndr'): {'Q1': 'd_(muext,nuext)*pb(rhoext)', 'Q2': 'd_(muext,rhoext)*pb(nuext)',
                     'Q3': 'd_(nuext,rhoext)*pb(muext)', 'Q4': 'pb(muext)*pb(nuext)*pb(rhoext)'},
    ('GGG', 'bar'): {'Q1': 'Gb(c1,muext)*Gb(c1,nuext)*pb(rhoext)', 'Q2': 'Gb(c1,muext)*Gb(c1,rhoext)*pb(nuext)',
                     'Q3': 'Gb(c1,nuext)*Gb(c1,rhoext)*pb(muext)', 'Q4': 'pb(muext)*pb(nuext)*pb(rhoext)'}}
LAMORD = {'Pgb': 2, 'Pbb': 2, 'Pgh': 2, 'Phh': 4, 'Pbh': 2, 'Phb': 2}


def colour_str(cdict, im):
    sym = {'S2': 'S2', 'CA': 'CA', 'C2S2': 'C2*S2', 'CAS2': 'CA*S2', 'CA2': 'CA^2'}
    t = ['%s*%s' % (cs(v), sym[k]) for k, v in cdict.items()]
    s = '(' + '+'.join(t) + ')'
    return s + ('*i_' if im else '')


BASIS_FOR = {'YM1': ['CA'], 'F1': ['S2'], 'CT1': ['S2', 'CA', 'C2S2,CAS2'], 'S2': ['C2S2,CAS2']}


def order_factors(T):
    """BFS from the external legs: each node factor is followed by the propagators to already visited nodes,
    so that FORM contracts indices step by step (one Multiply + .sort per factor)."""
    G = T['G']
    ext = [i for i, t in enumerate(G.nodes) if t.startswith('E')]
    adj = {}
    for e, (k, u, v) in enumerate(G.edges):
        adj.setdefault(u, []).append((v, e)); adj.setdefault(v, []).append((u, e))
    visited, done_e, seq = set(ext), set(), []
    queue = [v for x in sorted(ext) for (v, e) in adj[x]]
    chain_done = False
    while queue:
        n = queue.pop(0)
        if n in visited:
            continue
        group = [n]
        if n in T['fnodes']:
            if not chain_done:
                seq.append(('chain', T['chain']))
                chain_done = True
            group = list(T['fnodes'])
        else:
            for f in T['nodefac'].get(n, []):
                seq.append(('node', f))
            if T['multinode'] == n:
                seq.append(('multi', None))
        visited |= set(group)
        for g in group:
            for (v, e) in adj[g]:
                if e in T['edgefac'] and e not in done_e and v in visited:
                    seq.append(('edge', T['edgefac'][e])); done_e.add(e)
            for (v, e) in adj[g]:
                if v not in visited:
                    queue.append(v)
    for e, f in T['edgefac'].items():
        if e not in done_e:
            seq.append(('edge', f))
    return seq


def graph_program(func, cls, mode, G, w, tag):
    """FORM program for one graph and all projections; returns (L, program, expression names) or None"""
    exts = ['E1', 'E2'] if func == 'GG' else ['E1', 'E2', 'E3']
    T = graph_terms(G, w, mode)
    if T is None:
        return None
    ctx = T['ctx']
    extl = [EXTCOL[e] for e in exts]
    bases = BASIS_FOR[cls]
    if cls == 'CT1':        # explicit colour of the graph: Tr_R[T^4] vertex -> C2S2, CAS2; fermion loop -> S2; gluon loop -> CA
        if 'V4t' in G.nodes:
            bases = ['C2S2,CAS2']
        elif any(t in ('F', 'Fv', 'Fk') for t in G.nodes):
            bases = ['S2']
        else:
            bases = ['CA']
    if T['multi'] is None:
        cd, im = gen.fit_colour(T['net'], extl, func, bases)
        if not cd:
            return None
        colour = colour_str(cd, im)
        multif = None
    else:
        pieces = {}
        for extra, lor in T['multi']:
            cd, im = gen.fit_colour(T['net'] + extra, extl, func, bases)
            if cd:
                pieces.setdefault(lor, []).append(colour_str(cd, im))
        if not pieces:
            return None
        colour = '1'
        multif = '(' + '+'.join('(%s)*(%s)' % ('+'.join(cl), lor) for lor, cl in pieces.items()) + ')'
    proj = PROJ[(func, mode)]
    names = []
    init = []
    for pn, ps in proj.items():
        nm = 'X%s' % pn
        names.append(nm)
        init.append('L %s = %s*%s*%s;' % (nm, '*'.join(T['pre']), colour, ps))
    mults = []
    for kind, f in order_factors(T):
        mults.append(multif if kind == 'multi' else f)
    prog = form_program(init, mults, ctx.idx4 + ['c1'], ctx.idxd, mode, T['L'], tag + '.res', names)
    return T['L'], prog, names


def form_program(init, mults, idx4, idxd, mode, L, outfile, names):
    bm = mode != 'ndr'
    hdr = HDR.replace('WorkSpace 10M', 'WorkSpace 20M')
    lines = [hdr.rstrip(), '#include- forcer.h',
             'S xi,epi,dd,C2,CA,S2,eta,F11,F12,F22,F1p,F2p,G11,G12,G22,H11,H12,H22,U1,U2;',
             ('S lam(:4);' if mode == 'taylor' else 'S lam;'),
             'S Dn1,...,Dn5,den1,...,den5,wn,wn1,...,wn5;', 'V k1,k2,kb1,kb2,pb,ph;', 'T Gb;', 'I wa,wb,wx;',
             'I %s;' % ','.join('%s=dd' % x for x in sorted(idxd))]
    if bm:
        lines.append('I %s;' % ','.join('%s=4' % x for x in sorted(set(idx4))))
    if bm:
        lines.append('#include- hatmom.h')
    lines += init
    lines.append('.sort')
    for f in mults:
        lines.append('Multiply %s;\n.sort' % f)
    # Taylor expansion of the p-dependent lines (before any hat averaging)
    if mode == 'taylor':
        lines.append('id Dn2 = den2*(1-(lam^2*eta-2*lam*U1)*den2+(lam^2*eta-2*lam*U1)^2*den2^2);')
        lines.append('id Dn4 = den4*(1-(lam^2*eta-2*lam*U2)*den4+(lam^2*eta-2*lam*U2)^2*den4^2);')
        lines.append('id Dn1 = den1; id Dn3 = den3; id Dn5 = den5;')
    else:
        lines.append('id Dn1 = den1; id Dn2 = den2; id Dn3 = den3; id Dn4 = den4; id Dn5 = den5;')
    lines.append('.sort')
    if bm:
        lines.append('repeat;\n id Gb(wa?,k1) = kb1(wa); id Gb(wa?,k2) = kb2(wa); id Gb(wa?,kb1) = kb1(wa);\n'
                     ' id Gb(wa?,kb2) = kb2(wa); id Gb(wa?,pb) = pb(wa); id Gb(wa?,ph) = 0;\n'
                     ' id Gb(wa?,wx?)*Gb(wb?,wx?) = d_(wa,wb);\nendrepeat;\n.sort')
        lines.append('#$bad = 0;\nif (count(Gb,1)) $bad = 1;\n.sort\n#if `$bad\' != 0\n#message LEFTOVER-Gb\n#terminate\n#endif')
        lines.append('trace4,2;\n.sort')
    else:
        lines.append('tracen,2;\n.sort')
    if bm:
        lines.append('id kb1.kb1 = -(F11-H11); id kb1.kb2 = -(F12-H12); id kb2.kb2 = -(F22-H22);\n'
                     'id k1.kb1 = -(F11-H11); id k1.kb2 = -(F12-H12); id k2.kb1 = -(F12-H12); id k2.kb2 = -(F22-H22);\n'
                     'id kb1.pb = -F1p; id kb2.pb = -F2p; id k1.pb = -F1p; id k2.pb = -F2p; id pb.pb = -1;')
        if mode == 'taylor':
            lines.append('id k1.ph = -lam*U1; id k2.ph = -lam*U2; id ph.ph = -lam^2*eta; id pb.ph = 0;'
                         ' id kb1.ph = 0; id kb2.ph = 0;')
    else:
        lines.append('id k1.pb = -F1p; id k2.pb = -F2p; id pb.pb = -1;')
    lines.append('id k1.k1 = -F11; id k1.k2 = -F12; id k2.k2 = -F22;\nid dd = 4-2*ep;\n.sort')
    lines.append('#$bad = 0;\nif (count(k1,1,k2,1,kb1,1,kb2,1,pb,1,ph,1)) $bad = 1;\n.sort\n'
                 '#if `$bad\' != 0\n#message LEFTOVER-VEC\n#terminate\n#endif')
    if bm:
        lines.append('Multiply H11*H12*H22*U1*U2;\n'
                     'id H11^wn1?*H12^wn2?*H22^wn3?*U1^wn4?*U2^wn5? = HT(wn1-1,wn2-1,wn3-1,wn4-1,wn5-1);\n.sort')
        lines.append('#$bad = 0;\nif (match(HT(?a))) $bad = 1;\n.sort\n#if `$bad\' != 0\n#message LEFTOVER-HT\n#terminate\n#endif')
        lines.append('id G11 = F11-F1p^2; id G12 = F12-F1p*F2p; id G22 = F22-F2p^2;\n.sort')
    if L == 2:
        lines.append('id F11 = p1.p1; id F12 = p1.p3; id F22 = p3.p3; id F1p = p1.Q; id F2p = p3.Q;')
        lines.append('id den1^wn? = p1.p1^-wn; id den2^wn? = p2.p2^-wn; id den3^wn? = p3.p3^-wn; '
                     'id den4^wn? = p4.p4^-wn; id den5^wn? = p5.p5^-wn;')
        lines.append('Multiply vx(Q,-p1,-p2)*vx(p1,-p3,-p5)*vx(p2,p5,-p4)*vx(p3,p4,-Q);')
    else:
        lines.append('id F11 = p1.p1; id F1p = p1.Q;')
        lines.append('id den1^wn? = p1.p1^-wn; id den2^wn? = p2.p2^-wn;')
        lines.append('Multiply vx(Q,-p1,-p2)*vx(p1,p2,-Q);')
    lines.append(('id lam = 1;\n' if mode == 'taylor' else '') + '.sort')
    lines.append('#$bad = 0;\nif (count(F11,1,F12,1,F22,1,F1p,1,F2p,1,den1,1,den2,1,den3,1,den4,1,den5,1,'
                 'H11,1,H12,1,H22,1,U1,1,U2,1,G11,1,G12,1,G22,1)) $bad = 1;\n.sort\n'
                 '#if `$bad\' != 0\n#message LEFTOVER-SCALAR\n#terminate\n#endif')
    lines.append('#call Forcer(msbarexpand=4,keepzeta2)\nB ep;\n.sort\nFormat nospaces;\nFormat 250;')
    for nm in names:
        lines.append('#write <%s> "%s=%%E;", %s' % (outfile, nm, nm))
    lines.append('.end')
    return '\n'.join(lines) + '\n'


def run_form(prog, tag):
    os.makedirs(FW, exist_ok=True)
    fn = os.path.join(FW, tag + '.frm')
    open(fn, 'w').write(prog)
    out = os.path.join(FW, tag + '.res')
    if os.path.exists(out):
        os.remove(out)
    env = dict(os.environ, OMP_NUM_THREADS='1')
    r = subprocess.run([FORM, '-q', '-p', FORCER + ':' + HERE, tag + '.frm'], cwd=FW, capture_output=True,
                       text=True, env=env)
    open(os.path.join(FW, tag + '.log'), 'w').write(r.stdout + r.stderr)
    if r.returncode != 0 or not os.path.exists(out):
        sys.stderr.write(r.stdout[-3000:] + r.stderr[-2000:])
        raise RuntimeError('FORM failed: ' + tag)
    return open(out).read()


def parse(res, epmax=2):
    import sympy as sp
    loc = {s: sp.Symbol(s) for s in ('ep', 'xi', 'z2', 'z3', 'z4', 'z5', 'epi', 'C2', 'CA', 'S2', 'eta')}
    out = {}
    for stmt in res.replace('\n', '').replace(' ', '').split(';'):
        if not stmt:
            continue
        nm, ex = stmt.split('=', 1)
        e = sp.sympify(ex.replace('^', '**').replace('i_', 'I'), locals=loc)
        ep = loc['ep']
        e = sp.expand(e.subs(loc['epi'], 1 / ep) * ep ** 8)
        P = sp.Poly(e, ep)
        tot = 0
        for (k,), c in P.terms():
            if k - 8 <= epmax:
                tot += c * ep ** (k - 8)
        out[nm] = sp.expand(tot)
    return out

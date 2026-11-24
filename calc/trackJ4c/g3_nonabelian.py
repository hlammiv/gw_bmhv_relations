#!/usr/bin/env python3
"""Track J4c, g3: new case.  Non-abelian two-loop fermion Ward violation, colour C_F C_A, general xi.

Model: right-handed fermions in a representation R of SU(N) (BMHV, all fermion-line numerators 4D, gauge sector
d-dim), plus an external colour-singlet abelian current B coupled as Bbar_mu psibar gb^mu P_R psi (a spectator
U(1)_R; it couples only to the open fermion line).  The object is the B Ward violation at zero B momentum,
  X^mu = -d Sigma/d p_mu + Gamma_B^mu(p,p) = x gb^mu P_R + y pbar^mu pbar-slash/pbar^2 P_R,
whose two-loop C_F C_A part is computed (i) by the automatic grouping rule (this file) and (ii) directly with
the massless two-loop engine of calc/trackH (g4_direct.wl, reads g3_export.m).  Scheme: MS-bar singular
counterterms (all automatically = minus the MS poles of the subgraphs), one-loop finite counterterm only
c_f C_F psibar i dbar-slash P_R psi (zero-momentum placement); no finite gauge-vertex counterterm.
Colour: rainbow C_F^2, crossed C_F^2 - C_F C_A/2, triple-gluon graph (i/2) C_A C_F (P&S rules: quark
vertex i g gb t^a, three-gluon g f^{abc}[g(k1-k2) + ...], all momenta incoming), gluon/ghost loop C_A.
Orientation: gluons attach to the chain at a1,a2,a3 in matrix order t^{a1}t^{a2}t^{a3}, connected to
three-gluon slots 0,1,2 with incoming momenta (l, k-l, -k); f^{a1a2a3} t^{a1}t^{a2}t^{a3} = (i/2) C_A C_F.
Reversed leg order gives -(i/2) C_F C_A and flips the Lorentz structure, same product (referee refJ4c).
The C_F C_A part of the crossed class is -1/2 times the abelian crossed groups (g1).
"""
import sys, os, time, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gr_lib import *
T0 = time.time()
def say(*a): print(*a, flush=True)
K_, L_ = (1, 0, 0), (0, 1, 0)
KP, LP, KL = (1, 0, 1), (0, 1, 1), (1, -1, 0)
mneg = lambda m: tuple(-x for x in m)
def proj_x(v1, v2): return sp.expand((4*v1 - v2)/3), sp.expand(4*(v2 - v1)/3)

# ================================================================= d-dim tensor contraction (gauge loop)
def contract(factors):
    """factors: list of ('g',x,y) | ('v',mom,x); every index twice. Returns sympy scalar."""
    f = list(factors); val = sp.Integer(1)
    while True:
        gi = next((i for i, t in enumerate(f) if t[0] == 'g'), None)
        if gi is None: break
        _, x, y = f.pop(gi)
        if x == y: val *= d; continue
        for i, t in enumerate(f):
            if t[0] == 'g':
                if t[1] == y: f[i] = ('g', x, t[2]); break
                if t[2] == y: f[i] = ('g', t[1], x); break
            elif t[2] == y: f[i] = ('v', t[1], x); break
        else:
            raise ValueError('dangling index')
    byidx = {}
    for t in f: byidx.setdefault(t[2], []).append(t[1])
    for x, ms in byidx.items():
        assert len(ms) == 2
        val *= ddot(ms[0], ms[1])
    return sp.expand(val)

def V3(slots, moms):
    """three-gluon Lorentz structure g_{01}(k0-k1)_2 + g_{12}(k1-k2)_0 + g_{20}(k2-k0)_1 as list of factor lists."""
    out = []
    for (i, j, k_) in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
        diff = tuple(a - b for a, b in zip(moms[i], moms[j]))
        out.append([('g', slots[i], slots[j]), ('v', diff, slots[k_])])
    return out

def blob(v, l1, kappa):
    """gauge-loop self-energy integrand of external momentum v (incoming at slot 'A', outgoing at 'B'), lines
    l1 (vertex1 -> vertex2) and v - l1.  Returns list of (P_g, P_q, dens) with P_g = g_AB Pi^AB, P_q = v_A v_B Pi^AB,
    Pi = amputated integrand without the loop factor i, colour C_A stripped.  kappa: ghost-loop normalisation."""
    l2 = tuple(a - b for a, b in zip(v, l1))
    out = []
    V1 = V3(('A', 'c', 'e'), (v, mneg(l1), mneg(l2)))
    V2 = V3(('B', 'c2', 'e2'), (mneg(v), l1, l2))
    for o1 in (('g',), ('v',)):
        for o2 in (('g',), ('v',)):
            const = sp.Rational(1, 2)
            dens = {}
            pf = []
            if o1[0] == 'g': const *= -I; pf.append(('g', 'c', 'c2')); add_den(dens, l1, 1)
            else: const *= I*gx; pf += [('v', l1, 'c'), ('v', l1, 'c2')]; add_den(dens, l1, 2)
            if o2[0] == 'g': const *= -I; pf.append(('g', 'e', 'e2')); add_den(dens, l2, 1)
            else: const *= I*gx; pf += [('v', l2, 'e'), ('v', l2, 'e2')]; add_den(dens, l2, 2)
            Pg = 0; Pq = 0
            for a in V1:
                for b in V2:
                    Pg += contract(a + b + pf + [('g', 'A', 'B')])
                    Pq += contract(a + b + pf + [('v', v, 'A'), ('v', v, 'B')])
            out.append((sp.expand(const*Pg), sp.expand(const*Pq), dens))
    # ghost loop: kappa * l1_A (l1 - v)_B / (l1^2 (l1-v)^2)
    dens = {}; add_den(dens, l1, 1); add_den(dens, l2, 1)
    lm = tuple(-x for x in l2)          # l1 - v
    out.append((sp.expand(kappa*ddot(l1, lm)), sp.expand(kappa*ddot(v, l1)*ddot(v, lm)), dens))
    return out

def blob_line(e1, e2, v, terms, colour=1):
    """effective gauge line between fermion vertices: -(-i)^2 D.Pi.D -> options (metric, vector)."""
    c_ = gx
    v2 = ddot(v, v)
    opts = []
    for Pg, Pq, dn in terms:
        dm = dict(dn); add_den(dm, v, 3)
        opts.append(('metric', -colour/(d - 1), dm, sp.expand(Pg*v2 - Pq)))
        dv = dict(dn); add_den(dv, v, 4)
        opts.append((('vector', v), -colour/(d - 1), dv, sp.expand(d*Pq - v2*Pg - (d - 1)*(2*c_ - c_**2)*Pq)))
    return (e1, e2, opts)

# ================================================================= [1] one-loop checks
say('[1] one-loop inputs and checks (all from the same Feynman rules):')
S1p = build([(1, [('P',), ('V', 'a1'), ('S', KP), ('V', 'a2')], False)], [(('f', 'a1'), ('f', 'a2'), gauge(K_))], {}, I, ['none'])['none']
sig = direct_oneloop([Term(t.c/I/I/(4*pp), t.num, t.dens) for t in S1p])
say('    Sigma pole -> delta_2 = %s/eps (x C_F)   [-xi/eps]' % (-pole(sig)))
T = build([(1, [('V', 'a1'), ('I', KP), ('V', 'a2')], False)], [(('f', 'a1'), ('f', 'a2'), gauge(K_))], {}, I, ['P1'])['P1']
cf = sp.factor(-hard(reroute([Term(t.c/(16*I), t.num, t.dens) for t in T], KP), 0)['c0one'])
say('    c_f = x^(1) =', cf, '(x C_F)')
# vertex at zero gluon momentum: abelian graph (colour C_F - C_A/2) and non-abelian graph (colour (i/2) C_A, included)
Va = build([(1, [('V', 'a1'), ('S', KP), ('V', 'mu'), ('S', KP), ('V', 'a2')], False)], [(('f', 'a1'), ('f', 'a2'), gauge(K_))], {}, I, ['P1'])['P1']
va = pole(direct_oneloop([Term(t.c/(16*I), t.num, t.dens) for t in Va]))
Vn = build([(1, [('V', 'a1'), ('S', KP), ('V', 'a2')], False)],
           [(('f', 'a1'), ('t', 'T', 0), gauge(K_)), (('f', 'a2'), ('t', 'T', 1), gauge(K_)), (('x', 'mu'), ('t', 'T', 2), [('metric', 1, {}, 1)])],
           {'T': [K_, mneg(K_), (0, 0, 0)]}, I*I/2, ['P1'])['P1']
vn = pole(direct_oneloop([Term(t.c/(16*I), t.num, t.dens) for t in Vn]))
say('    vertex poles (coefficient of i gb t, x eps): abelian graph %s per (C_F - C_A/2) [xi]; non-abelian graph %s per C_A [3(1+xi)/4]' % (va, vn))
z1CA = sp.factor(-(-va/2 + vn))
say('    => C_A part of Z_1F - 1: %s/eps   [standard -(3+xi)/4]' % z1CA)
# gauge-loop self-energy at one loop, external v = p: transversality fixes the ghost normalisation kappa
kap = sp.Symbol('kappa')
bl = blob((0, 0, 1), K_, kap)
Pg = direct_oneloop([Term(1, a, c) for a, b, c in bl]); Pq = direct_oneloop([Term(1, b, c) for a, b, c in bl])
sol = sp.solve(sp.expand(ser(Pq, 1)).coeff(eps, 0), kap) if Pq.has(kap) else []
say('    v.Pi.v (gluon + kappa ghost) at O(eps^0) vanishes for kappa =', sol)
kappa = sol[0]
Pq1 = ser(Pq.subs(kap, kappa), 2); Pg1 = Pg.subs(kap, kappa)
say('    transversality with that kappa, through O(eps^2): v.Pi.v =', Pq1)
piv = sp.expand(Pg1/((d - 1)*pp))          # Pi = (v^2 g - v v) pi ; pi in units F1 (-p^2)^-eps
pi_pole = pole(piv)
# chiral abelian fermion loop, same conventions: 4D projections g and pbar pbar
Fg = build([(2, [('V', 'a1'), ('S', K_), ('V', 'a2'), ('S', (1, 0, -1))], True)], [(('f', 'a1'), ('f', 'a2'), [('metric', 1, {}, 1)])], {}, 1, ['none'])['none']
Fq = build([(2, [('V', 'a1'), ('S', K_), ('V', 'a2'), ('S', (1, 0, -1))], True)], [(('f', 'a1'), ('f', 'a2'), [(('vector', (0, 0, 1)), 1, {}, 1)])], {}, 1, ['none'])['none']
fg = direct_oneloop(Fg); fq = direct_oneloop(Fq)
Bf = pole(sp.expand((4*fq - pp*fg)/(3*pp**2)))     # coefficient of pbar pbar, 4D projection
Bg = -pi_pole
say('    gauge loop pi pole = %s/eps; ratio of pbar pbar poles gauge-loop/chiral-fermion-loop = %s   [-(13-3xi)/4 for Z_3 = 1 + ((13/6 - xi/2) C_A - (2/3) T_chiral)/eps]' % (pi_pole, sp.factor(Bg/Bf)))

# ================================================================= [2] groups
gl_T = [(('f', 'a1'), ('t', 'T', 0), gauge(L_)), (('f', 'a2'), ('t', 'T', 1), gauge(KL)), (('f', 'a3'), ('t', 'T', 2), gauge(K_))]
tri = {'T': [L_, KL, mneg(K_)]}
chain_T = [('V', 'a1'), ('S', LP), ('V', 'a2'), ('S', KP), ('V', 'a3')]
gl_G = [blob_line(('f', 'a1'), ('f', 'a2'), K_, blob(K_, L_, kappa))]
chain_G = [('V', 'a1'), ('S', KP), ('V', 'a2')]
chain_R = [('V', 'a1'), ('S', (1, 0, 1)), ('V', 'a3'), ('S', (1, 1, 1)), ('V', 'a2'), ('S', (0, 1, 1)), ('V', 'a4')]
gl_R = [(('f', 'a1'), ('f', 'a2'), gauge(K_)), (('f', 'a3'), ('f', 'a4'), gauge(L_))]

def insertions(items):
    return [(it[1], items[:i] + [('I', it[1])] + items[i + 1:]) for i, it in enumerate(items) if it[0] == 'S']

export = []
def run(name, chain, gl, trip, coef, colour_label):
    res = 0
    for m, ch in insertions(chain):
        B = build([(1, ch, False)], gl, trip, coef, ['P1', 'P2'])
        t1 = [Term(t.c/(16*I), t.num, t.dens) for t in B['P1']]
        t2 = [Term(t.c/(4*I), t.num, t.dens) for t in B['P2']]
        r1 = reroute(t1, m); r2 = reroute(t2, m)
        h = hard(r1, 0)
        c0, c1 = h['c0ct'] + h['c0one'], h['c1']
        rule = ser(NORM*(-c0 - c1/2))
        s1 = soft_regions(r1, 0); s2 = soft_regions(r2, 2)
        sx = 0; sy = 0
        for al in set(s1) | set(s2):
            a1 = s1.get(al, (0, 0, {})); a2 = s2.get(al, (0, 0, {}))
            xs, ys = proj_x(with_log(-a1[0]), with_log(sp.expand(-a2[0]/pp)))
            sx += xs; sy += ys
            say('      soft region alpha=%s: x = %s, y = %s ; lower-power pieces %s' % (al, nice(xs), nice(ys),
                [(k_, sp.factor(v[0])) for k_, v in list(a1[2].items()) + list(a2[2].items())]))
        say('  %-8s j=%-10s c0 = %s\n%30s c1 = %s\n%30s pole(c0+c1) = %s ; rule x = %s ; soft x = %s ; delta-res %s  (%.0fs)' % (
            name, str(m), nice(ser(c0)), '', nice(ser(c1)), '', sp.factor(ser(eps*(c0 + c1)).coeff(eps, 0)), nice(rule), nice(sx),
            [sp.factor(r) for r in h['dres']], time.time() - T0))
        export.append((name, m, t1, t2, sp.expand(rule + sx)))
        res += rule + sx
    return sp.expand(res)

say('\n[2] groups (Gamma, j) in colour C_F C_A (coefficient):')
xT = run('T', chain_T, gl_T, tri, I**2*I/2, 'CACF')
xG = run('G', chain_G, gl_G, {}, I**2, 'CACF')
xC = run('crossed', chain_R, gl_R, {}, I**2, 'CF^2 (abelian)')
xC_CA = sp.expand(-xC/2)
say('\n[3] x[C_F C_A]: crossed (-1/2 x abelian crossed) = %s\n                 triple-gluon T = %s\n                 gauge-loop G = %s' % (nice(xC_CA), nice(xT), nice(xG)))
xtot = sp.expand(xC_CA + xT + xG)
say('    TOTAL x[C_F C_A] (rule) = %s' % nice(xtot))
say('    abelian crossed groups check: %s   [g1: -xi(5+xi)/(6eps) - (23xi^2+69xi+358)/180]' % nice(xC))

# ================================================================= [4] export for the direct massless check (g4_direct.wl)
vct = -vn/eps  # non-abelian vertex counterterm per C_A (coefficient of i gb t)
def mstr(e):
    return str(sp.expand(e)).replace('**', '^').replace('epsilon', 'eps')
fam = {(1, 0, 0): 1, (1, 0, 1): 2, (0, 1, 0): 3, (0, 1, 1): 4, (1, -1, 0): 5}
def mterms(terms):
    out = []
    for t in terms:
        a = [0]*5; sg = 1
        for m, pw in t.dens.items():
            a[fam[m] - 1] += pw; sg *= (-1)**pw
        out.append('{%s, {%s}}' % (mstr(sg*t.c*t.num), ','.join(map(str, a))))
    return '{' + ',\n '.join(out) + '}'
lines = ['(* generated by g3_nonabelian.py *)']
ctdef = {}
# Lagrangian counterterm graphs: T insertion on S(KP): vertex ct at a1 ; on S(LP): vertex ct at a3 ; G: gauge ct
ctdef[('T', KP)] = ([('V', 'a1'), ('I', KP), ('V', 'a3')], [(('f', 'a1'), ('f', 'a3'), gauge(K_))], I*vct)
ctdef[('T', LP)] = ([('V', 'a1'), ('I', (1, 0, 1)), ('V', 'a3')], [(('f', 'a1'), ('f', 'a3'), gauge(K_))], I*vct)   # relabel l -> k
# gauge counterterm: (-i D/v^2)(i Pi_ct)(-i D/v^2), Pi_ct = -(pi_pole/eps)(v^2 g - v v)  ->  i(pi_pole/eps)(gbar/v^2 - vbar vbar/v^4)
ctdef[('G', KP)] = ([('V', 'a1'), ('I', KP), ('V', 'a2')], [(('f', 'a1'), ('f', 'a2'),
                     [('metric', I*pi_pole/eps, {K_: 1}, 1), (('vector', K_), -I*pi_pole/eps, {K_: 2}, 1)])], I)
for i, (name, m, t1, t2, rule) in enumerate([e for e in export if e[0] != 'crossed']):
    ch, gl, cc = ctdef[(name, m)]
    B = build([(1, ch, False)], gl, {}, cc, ['P1', 'P2'])
    c1 = [Term(t.c/(16*I), t.num, t.dens) for t in B['P1']]; c2 = [Term(t.c/(4*I), t.num, t.dens) for t in B['P2']]
    lines.append('grp[%d] = {"%s %s", %s, %s, %s, %s, %s};' % (i, name, str(m), mterms(t1), mterms(t2), mterms(c1), mterms(c2), mstr(rule)))
lines.append('ngrp = %d;' % len([e for e in export if e[0] != 'crossed']))
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'g3_export.m'), 'w').write('\n'.join(lines) + '\n')
say('\n[4] exported %d groups to g3_export.m (vertex ct per C_A = %s, gauge-loop pi pole = %s/eps)' % (len([e for e in export if e[0] != 'crossed']), vct, pi_pole))
say('done in %.0fs' % (time.time() - T0))

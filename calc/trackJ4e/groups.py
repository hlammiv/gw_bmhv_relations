#!/usr/bin/env python3
"""Track J4e: direct d-dim (Forcer) evaluation, at p != 0, of every group (Gamma, site) of x[Y^4], x[Y^4 TrY^2]
(three loops: rainbow and crossed, inner or outer photon dressed by Pi_R = b - K b + F), of the finite and
no-site counterterm graphs, and of the counterterm constants they need.  Everything is generated here:
  K-constants (MS poles of subgraphs, momentum independent, evaluated at 4-dim external momentum Q):
    kS1, kS2: -K of the one-loop / Pi_R-dressed (nested) fermion self-energy:  K[A_Sigma] = kS sbar-slash
    kV1, kV2: same for the vertex subgraph (photon across the current-type vertex), at zero photon momentum:
              K[A_V^a] = kV gbar^a  (the coefficient of pbar^a pbar-slash/pbar^2 is checked to have no pole)
    the L-independence of every pole is checked (subdivergences cancel).
  x1 = x^(1) (one loop, direct) and X2 = x^(2)[Y^2 TrY^2] (two loops, direct), checked against Paper II;
  c_f^(1) = x1, c_f^(2) = [X2]_{ep^0}; T2 uses X2 truncated at ep^0 (pole + finite), as in Paper II's scheme.
A group's direct value = graph with Pi_R  - kappa x (reduced graph with -K inserted)  for the one fermion
subgraph that avoids the site (nested if it contains the dressed photon, disjoint otherwise); s2 groups have none.
Usage:  python3 -I groups.py cal | two | kconst | three [group names...] | extras | sum
Results cached per FORM run in fw/pc_*.json, per stage in fw/stage_*.json.
"""
import os, sys, json, re
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fpipe import *

K_, L_, P_ = {'k': 1}, {'l': 1}, {'p': 1}
def mom(**c): return {v: c.get(v, 0) for v in ('k', 'l', 'p') if c.get(v, 0)}
PK = mom(p=1, k=-1); PKL = mom(p=1, k=-1, l=-1); PL = mom(p=1, l=-1)


def stage_file(nm): return os.path.join(FW, 'stage_%s.json' % nm)
def save(nm, d): json.dump({k: [str(x) for x in v] if isinstance(v, (list, tuple)) else str(v) for k, v in d.items()}, open(stage_file(nm), 'w'), indent=1)
def load(nm):
    d = json.load(open(stage_file(nm)))
    return {k: [sp.sympify(x, locals={'L': L}) for x in v] if isinstance(v, list) else sp.sympify(v, locals={'L': L}) for k, v in d.items()}


# ------------------------------------------------------------------ graph skeletons (outgoing end first)
def rainbow(site):
    m = {'S1': PK, 'S2': PKL, 'S3': PK}
    el = [('V', 'a2'), ('S3',), ('V', 'a4'), ('S2',), ('V', 'a3'), ('S1',), ('V', 'a1')]
    return [(('SITE' if e[0] == site else 'S'), e[0], m[e[0]]) if len(e) == 1 else e for e in el]

def crossed(site):
    m = {'S1': PK, 'S2': PKL, 'S3': PL}
    el = [('V', 'a4'), ('S3',), ('V', 'a2'), ('S2',), ('V', 'a3'), ('S1',), ('V', 'a1')]
    return [(('SITE' if e[0] == site else 'S'), e[0], m[e[0]]) if len(e) == 1 else e for e in el]

def two_loop(graph, site, dress):
    """dress: None, or ('k'|'l')."""
    el = rainbow(site) if graph == 'rain' else crossed(site)
    ph = [('a1', 'a2', K_, 'K', 'R' if dress == 'k' else None), ('a3', 'a4', L_, 'L', 'R' if dress == 'l' else None)]
    return dict(topo='rain' if graph == 'rain' else 'cross', elems=el, photons=ph, nloops=2)

def one_loop(elems, dress_k):
    return dict(topo='one', elems=elems, photons=[('a1', 'a2', K_, 'K', 'R' if dress_k else None)], nloops=1)

def reduced(graph, site, dress_k):
    """reduced graph after contracting the fermion subgraph that avoids `site` (unit-coefficient insertion)."""
    if graph == 'rain':
        if site == 'S1': el = [('V', 'a2'), ('S', 'S', PK), ('SL', PK), ('SITE', 'S', PK), ('V', 'a1')]
        else:            el = [('V', 'a2'), ('SITE', 'S', PK), ('SL', PK), ('S', 'S', PK), ('V', 'a1')]
    else:   # crossed: vertex counterterm at the far end; for S3 the remaining loop is relabelled l -> k
        if site == 'S1': el = [('G', 'a2'), ('SITE', 'S', PK), ('V', 'a1')]
        else:            el = [('V', 'a2'), ('SITE', 'S', PK), ('G', 'a1')]
    return one_loop(el, dress_k)


# ------------------------------------------------------------------ calibration and constants
def x_oneloop():
    return xy(run_piece(one_loop([('V', 'a2'), ('SITE', 'S', PK), ('V', 'a1')], False), acc=3, name='x1'))

def x_twoloop_vp():
    return xy(run_piece(one_loop([('V', 'a2'), ('SITE', 'S', PK), ('V', 'a1')], True), acc=2, name='X2'))

def kconst():
    out = {}
    for nm, dr in (('S1', False), ('S2', True)):
        P = run_piece(one_loop([('V', 'a2'), ('S', 'S', PK), ('V', 'a1')], dr), acc=1, name='Sigma' + nm)
        A = sp.expand(I*P['P2'])                 # A_Sigma = A pbar-slash
        out['k' + nm] = A
    for nm, dr in (('V1', False), ('V2', True)):
        P = run_piece(one_loop([('V', 'a2'), ('S', 'S', PK), ('CV',), ('S', 'S', PK), ('V', 'a1')], dr), acc=1, name='Vert' + nm)
        x, y = xy(P)
        out['k' + nm] = sp.expand(I*x); out['k' + nm + '_c2'] = sp.expand(I*y)
    return out


# ------------------------------------------------------------------ the group list
TWO = [('Rb s1', 'rain', 'S1', None, 'S1'), ('Rb s3', 'rain', 'S3', None, 'S1'), ('Rb s2', 'rain', 'S2', None, None),
       ('Cr s1', 'cross', 'S1', None, 'V1'), ('Cr s3', 'cross', 'S3', None, 'V1'), ('Cr s2', 'cross', 'S2', None, None)]
THREE = [('R_i s1', 'rain', 'S1', 'l', 'S2'), ('R_i s3', 'rain', 'S3', 'l', 'S2'), ('R_i s2', 'rain', 'S2', 'l', None),
         ('R_o s1', 'rain', 'S1', 'k', 'S1'), ('R_o s3', 'rain', 'S3', 'k', 'S1'), ('R_o s2', 'rain', 'S2', 'k', None),
         ('X_l s1', 'cross', 'S1', 'l', 'V2'), ('X_l s3', 'cross', 'S3', 'l', 'V1'), ('X_l s2', 'cross', 'S2', 'l', None),
         ('X_k s1', 'cross', 'S1', 'k', 'V1'), ('X_k s3', 'cross', 'S3', 'k', 'V2'), ('X_k s2', 'cross', 'S2', 'k', None)]
# for the reduced graph of a crossed group with site S3 the remaining photon is l: dressed iff dress == 'l'
def red_dressed(graph, site, dress):
    if dress is None: return False
    if graph == 'rain': return dress == 'k'
    return (dress == 'k') if site == 'S1' else (dress == 'l')


def eval_group(row, KC):
    name, graph, site, dress, sub = row
    full = run_piece(two_loop(graph, site, dress), acc=0, name=name + ' full')
    P = dict(full)
    if sub is not None:
        kap = KC['k' + sub]
        assert sp.expand(kap - pole(kap)) == 0
        red = run_piece(reduced(graph, site, red_dressed(graph, site, dress)), acc=2, name=name + ' red')
        for pj in P: P[pj] = trunc(sp.expand(P[pj] - kap*red[pj]), 0)
    return xy(P)


def extras(KC, cf1, X2, three=True):
    cf2 = sp.expand(X2).coeff(ep, 0)
    X2t = trunc(X2, 0)
    seg = lambda s1: ([('V', 'a2'), ('S', 'S', PK), ('SL', PK), ('SITE', 'S', PK), ('V', 'a1')] if s1 else
                      [('V', 'a2'), ('SITE', 'S', PK), ('SL', PK), ('S', 'S', PK), ('V', 'a1')])
    mv = [('V', 'a2'), ('S', 'S', PK), ('MV',), ('S', 'S', PK), ('V', 'a1')]
    out = {}
    def add(nm, spec, c):
        P = run_piece(spec, acc=2, name=nm)
        out[nm] = xy({pj: trunc(sp.expand(c*v), 0) for pj, v in P.items()})
    if not three:
        add('cf Fdef s1', one_loop(seg(True), False), I*cf1)
        add('cf Fdef s3', one_loop(seg(False), False), I*cf1)
        add('cf Fmis', one_loop(mv, False), -I*cf1)
        return out
    add('F1 s1', one_loop(seg(True), True), I*cf1)
    add('F1 s3', one_loop(seg(False), True), I*cf1)
    add('F2 s1', one_loop(seg(True), False), I*cf2)
    add('F2 s3', one_loop(seg(False), False), I*cf2)
    add('T1', one_loop(mv, True), -I*cf1)
    add('T2', one_loop(mv, False), -I*X2t)
    return out


# ------------------------------------------------------------------ worker (J4d) rule values, read as data
def j4d_rule(path=os.path.join(HERE, '..', 'trackJ4d', 't3_y4t2.out')):
    out = {}; cur = None
    for ln in open(path):
        m = re.match(r'^  (\S+ s\d)\s+hard c_j', ln)
        if m: cur = m.group(1); continue
        m = re.match(r'^\s+rule x = (.*) ;  y = (.*) ;  xi=7', ln)
        if m and cur:
            f = lambda s: sp.sympify(s.replace('^', '**').replace('z2', 'zeta2'), locals={'L': L, 'xi': xi, 'ep': ep})
            out[cur] = (f(m.group(1)), f(m.group(2))); cur = None
    return out


def z2fix(e):
    return sp.expand(sp.sympify(e).subs({sp.Symbol('z2'): sp.Symbol('zeta2'), sp.Symbol('z3'): sp.Symbol('zeta3')}))


if __name__ == '__main__':
    what = sys.argv[1] if len(sys.argv) > 1 else 'cal'
    if what == 'cal':
        x1, y1 = x_oneloop()
        say('x^(1) =', show(x1, -1, 3), '; y =', show(y1, -1, 3))
        say('  x^(1) - (5+xi)/6 through ep^0:', sp.simplify(trunc(x1, 0) - (5 + xi)/6), '; L-dependence of x^(1):', sp.expand(x1).has(L))
        X2, Y2 = x_twoloop_vp()
        tgt = (153 + 4*xi + 3*xi**2)/(720*ep) + (1221 - 92*xi + 471*xi**2)/sp.Integer(43200)
        say('x^(2)[Y^2 TrY^2] =', show(X2, -2, 2), '; y =', show(Y2, -2, 0))
        say('  through ep^0 minus Paper II:', sp.simplify(trunc(X2, 0) - tgt))
        KC = kconst()
        for k_, v in KC.items():
            say('  %s:' % k_, show(v, -2, 1), ' ; pole L-free:', not pole(v).has(L))
        KC = {k_: pole(v) for k_, v in KC.items()}
        save('cal', dict(x1=trunc(x1, 3), y1=y1, X2=trunc(X2, 2), Y2=Y2, **KC))
    elif what == 'two':
        C = load('cal'); cf1 = trunc(C['x1'], 0)
        tot = [0, 0]; res = {}
        for row in TWO:
            x, y = eval_group(row, C); res[row[0]] = (x, y)
            say('  %-7s direct x =' % row[0], show(x, -2, 0), '; y =', show(y, -2, 0))
            tot[0] += x; tot[1] += y
        for k_, (x, y) in extras(C, cf1, C['X2'], three=False).items():
            say('  %-10s x =' % k_, show(x, -2, 0), '; y =', show(y, -2, 0)); tot[0] += x; tot[1] += y; res[k_] = (x, y)
        tgt = -xi*(17 + 3*xi)/(24*ep) - (3*xi**2 + 519*xi + 4558)/sp.Integer(1440)
        say('  TOTAL x[Y^4] (direct, all groups) =', show(tot[0], -2, 0), '; y =', sp.simplify(tot[1]))
        say('  minus Paper II:', sp.simplify(sp.expand(tot[0]) - tgt))
        save('two', {k_: list(v) for k_, v in res.items()})
    elif what == 'three':
        C = load('cal')
        names = sys.argv[2:] or [r[0] for r in THREE]
        res = {}
        for row in THREE:
            if row[0] not in names: continue
            x, y = eval_group(row, C); res[row[0]] = (x, y)
            say('  %-7s direct x =' % row[0], show(x, -2, 0), '; y =', show(y, -2, 0))
            save('three_' + row[0].replace(' ', '_'), {row[0]: [x, y]})
    elif what == 'extras':
        C = load('cal'); cf1 = trunc(C['x1'], 0)
        res = extras(C, cf1, C['X2'], three=True)
        for k_, (x, y) in res.items():
            say('  %-6s x =' % k_, show(x, -2, 0), '; y =', show(y, -2, 0))
        save('extras3', {k_: list(v) for k_, v in res.items()})
    elif what == 'sum':
        R = j4d_rule()
        tot = [0, 0]; allok = True
        for row in THREE:
            d = load('three_' + row[0].replace(' ', '_'))[row[0]]
            x, y = [z2fix(v) for v in d]
            xr, yr = R[row[0]]
            dx, dy = sp.simplify(x - xr), sp.simplify(y - yr)
            allok &= (dx == 0 and dy == 0)
            say('  %-7s direct x =' % row[0], show(x, -2, 0)); say('          direct y =', show(y, -2, 0))
            say('          direct - rule(J4d):  x', dx, ';  y', dy)
            tot[0] += x; tot[1] += y
        E = load('extras3')
        for k_, (x, y) in E.items():
            tot[0] += z2fix(x); tot[1] += z2fix(y)
        say('  every group: direct = rule (J4d) identically in xi:', allok)
        tx = sp.expand(tot[0])
        say('  TOTAL x[Y^4 TrY^2] (direct, second route) =', show(tx, -2, 0), '; y =', sp.simplify(tot[1]))
        tgtJ = (-xi*(7*xi**2 + 12*xi + 341)/(2160*ep**2) - (9397*xi**3 + 38902*xi**2 + 16231*xi + 543870)/(388800*ep)
                + (96029*xi**3 - 2395885*xi**2 - 4451809*xi - 83968335)/sp.Integer(81648000))
        say('  minus J4d general-xi rule total:', sp.simplify(tx - tgtJ))
        tg1 = -sp.Rational(1, 6)/ep**2 - sp.Rational(169, 108)/ep - sp.Rational(10, 9)
        say('  xi = 1 minus Paper II:', sp.simplify(tx.subs(xi, 1) - tg1))

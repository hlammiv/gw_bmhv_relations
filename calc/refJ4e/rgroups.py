"""Referee J4e: groups of x[Y^4] (two loops) and x[Y^4 TrY^2] (three loops) evaluated directly with rpipe.
Usage: python3 -I rgroups.py cal | two | three [names] | extras | sum
"""
import os, sys, json, re
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rpipe import *

VX = {'one': 'vx(Q,-p1,-p2)*vx(p2,p1,-Q)',
      'cross': 'vx(Q,-p1,-p3)*vx(p3,-p2,-p4)*vx(p4,p1,-p5)*vx(p5,p2,-Q)',
      'rain': 'vx(Q,-p1,-p3)*vx(p3,-p2,-p4)*vx(p4,p2,-p5)*vx(p5,p1,-Q)'}
K = {'k': 1}; Lm = {'l': 1}
PK = {'p': 1, 'k': -1}; PKL = {'p': 1, 'k': -1, 'l': -1}; PL = {'p': 1, 'l': -1}


def kinds(dr):
    return [None] if not dr else ['b', 'ct']


def runR(chain, photons_spec, vx, nloops, acc, name, projs=('P1', 'P2')):
    """photons_spec: list of (i1,i2,mom,den,dressed?) ; dressed photons expanded into b + ct pieces"""
    tot = None
    choices = [kinds(ph[4]) for ph in photons_spec]
    for ch in itertools.product(*choices):
        phs = [tuple(ph[:4]) + (c,) for ph, c in zip(photons_spec, ch)]
        P = run(Piece(chain, phs, vx, nloops), acc=acc, name=name + '/' + ''.join(str(c) for c in ch), projs=projs)
        tot = P if tot is None else {k: sp.expand(tot[k] + P[k]) for k in P}
    return tot


def one(chain, dr, acc, name, projs=('P1', 'P2')):
    return runR(chain, [('a1', 'a2', K, 'p1', dr)], VX['one'], 1, acc, name, projs)


def site_chain(graph, site):
    if graph == 'rain':
        m = {'S1': (PK, 'p3'), 'S2': (PKL, 'p4'), 'S3': (PK, 'p5')}
        order = [('V', 'a2'), 'S3', ('V', 'a4'), 'S2', ('V', 'a3'), 'S1', ('V', 'a1')]
    else:
        m = {'S1': (PK, 'p3'), 'S2': (PKL, 'p4'), 'S3': (PL, 'p5')}
        order = [('V', 'a4'), 'S3', ('V', 'a2'), 'S2', ('V', 'a3'), 'S1', ('V', 'a1')]
    out = []
    for e in order:
        if isinstance(e, str):
            out.append(('SITE' if e == site else 'S',) + m[e])
        else:
            out.append(e)
    return out


def full(graph, site, dress, acc, name):
    ph = [('a1', 'a2', K, 'p1', dress == 'k'), ('a3', 'a4', Lm, 'p2', dress == 'l')]
    return runR(site_chain(graph, site), ph, VX[graph], 2, acc, name)


ONE_SITE = [('V', 'a2'), ('SITE', PK, 'p2'), ('V', 'a1')]


def kconsts():
    out = {}
    for nm, dr in (('S1', False), ('S2', True)):
        P = one([('V', 'a2'), ('S', PK, 'p2'), ('V', 'a1')], dr, 1, 'Sig' + nm, projs=('P2',))
        out['k' + nm] = sp.expand(I*P['P2'])
    for nm, dr in (('V1', False), ('V2', True)):
        P = one([('V', 'a2'), ('S', PK, 'p2'), ('CV',), ('S', PK, 'p2'), ('V', 'a1')], dr, 1, 'Ver' + nm)
        x, y = xy(P)
        out['k' + nm] = sp.expand(I*x); out['k' + nm + '_y'] = sp.expand(I*y)
    return out


def reduced(graph, site, dress):
    """(chain, dressed?) of the one-loop reduced graph, unit insertion ('SL' or 'G')"""
    if graph == 'rain':
        ch = ([('V', 'a2'), ('S', PK, 'p2'), ('SL', PK), ('SITE', PK, 'p2'), ('V', 'a1')] if site == 'S1' else
              [('V', 'a2'), ('SITE', PK, 'p2'), ('SL', PK), ('S', PK, 'p2'), ('V', 'a1')])
        return ch, dress == 'k'
    if site == 'S1':   # vertex subgraph {l,S2,S3} at a2 contracted; photon k remains
        return [('G', 'a2'), ('SITE', PK, 'p2'), ('V', 'a1')], dress == 'k'
    # site S3: subgraph {k,S1,S2} at a3 contracted; photon l remains (relabelled k)
    return [('V', 'a2'), ('SITE', PK, 'p2'), ('G', 'a1')], dress == 'l'


def subname(graph, site, dress):
    if site == 'S2': return None
    if graph == 'rain': return 'kS2' if dress == 'l' else 'kS1'
    if site == 'S1': return 'kV2' if dress == 'l' else 'kV1'
    return 'kV2' if dress == 'k' else 'kV1'


def group(graph, site, dress, KC, name):
    P = full(graph, site, dress, 0, name + ' full')
    sn = subname(graph, site, dress)
    if sn:
        kap = KC[sn]
        ch, dr = reduced(graph, site, dress)
        R = one(ch, dr, 2, name + ' red')
        P = {k: trunc(sp.expand(P[k] - kap*R[k]), 0) for k in P}
    return xy(P)


ST = os.path.join(HERE, 'fw')
def save(nm, d): json.dump({k: [str(v) for v in val] for k, val in d.items()}, open(os.path.join(ST, 'st_' + nm + '.json'), 'w'), indent=1)
def load(nm): return {k: [sp.sympify(v, locals={'L': L, 'ep': ep, 'xi': xi}) for v in val] for k, val in json.load(open(os.path.join(ST, 'st_' + nm + '.json'))).items()}

TWO = [('Rb s1', 'rain', 'S1', None), ('Rb s2', 'rain', 'S2', None), ('Rb s3', 'rain', 'S3', None),
       ('Cr s1', 'cross', 'S1', None), ('Cr s2', 'cross', 'S2', None), ('Cr s3', 'cross', 'S3', None)]
THREE = [('X_l s2', 'cross', 'S2', 'l'), ('X_l s3', 'cross', 'S3', 'l'), ('X_l s1', 'cross', 'S1', 'l'),
         ('X_k s2', 'cross', 'S2', 'k'), ('X_k s1', 'cross', 'S1', 'k'), ('X_k s3', 'cross', 'S3', 'k'),
         ('R_i s2', 'rain', 'S2', 'l'), ('R_o s2', 'rain', 'S2', 'k'), ('R_i s1', 'rain', 'S1', 'l'),
         ('R_o s1', 'rain', 'S1', 'k'), ('R_i s3', 'rain', 'S3', 'l'), ('R_o s3', 'rain', 'S3', 'k')]


def extras(cf1, X2, three=True):
    cf2 = sp.expand(X2).coeff(ep, 0); X2t = trunc(X2, 0)
    seg1 = [('V', 'a2'), ('S', PK, 'p2'), ('SL', PK), ('SITE', PK, 'p2'), ('V', 'a1')]
    seg3 = [('V', 'a2'), ('SITE', PK, 'p2'), ('SL', PK), ('S', PK, 'p2'), ('V', 'a1')]
    mv = [('V', 'a2'), ('S', PK, 'p2'), ('MV',), ('S', PK, 'p2'), ('V', 'a1')]
    out = {}
    def a(nm, ch, dr, c):
        P = one(ch, dr, 2, nm)
        out[nm] = list(xy({k: trunc(sp.expand(c*v), 0) for k, v in P.items()}))
    if not three:
        a('cf Fdef s1', seg1, False, I*cf1); a('cf Fdef s3', seg3, False, I*cf1); a('cf Fmis', mv, False, -I*cf1)
    else:
        a('F1 s1', seg1, True, I*cf1); a('F1 s3', seg3, True, I*cf1)
        a('F2 s1', seg1, False, I*cf2); a('F2 s3', seg3, False, I*cf2)
        a('T1', mv, True, -I*cf1); a('T2', mv, False, -I*X2t)
    return out


if __name__ == '__main__':
    w = sys.argv[1]
    if w == 'cal':
        x1, y1 = xy(one(ONE_SITE, False, 3, 'x1'))
        say('x1 =', show(x1, -1, 3), '; y1 =', show(y1, -1, 1))
        X2, Y2 = xy(one(ONE_SITE, True, 2, 'X2'))
        say('X2 =', show(X2, -2, 2), '; Y2 =', show(Y2, -2, 1))
        tgt = (153 + 4*xi + 3*xi**2)/(720*ep) + (1221 - 92*xi + 471*xi**2)/sp.Integer(43200)
        say('  X2 - PaperII through ep^0:', sp.simplify(trunc(X2, 0) - tgt), ';  x1 - (5+xi)/6 at ep^0:', sp.simplify(trunc(x1, 0) - (5 + xi)/6))
        KC = kconsts()
        for k, v in KC.items(): say('  %s =' % k, show(v, -2, 1), '; pole has L:', pole(v).has(L))
        d = {'x1': [trunc(x1, 3), y1], 'X2': [trunc(X2, 2), Y2]}
        for k, v in KC.items(): d[k] = [pole(v), v]
        save('cal', d)
    else:
        C = load('cal'); KC = {k: v[0] for k, v in C.items() if k.startswith('k')}
        cf1 = trunc(C['x1'][0], 0); X2 = C['X2'][0]
        if w == 'two':
            tot = [0, 0]; res = {}
            for (nm, g, s, d) in TWO:
                x, y = group(g, s, d, KC, nm); res[nm] = [x, y]
                say('  %-7s x =' % nm, show(x, -2, 0), '; y =', show(y, -2, 0)); tot[0] += x; tot[1] += y
            for k, (x, y) in extras(cf1, X2, three=False).items():
                say('  %-10s x =' % k, show(x, -2, 0), '; y =', show(y, -2, 0)); tot[0] += x; tot[1] += y; res[k] = [x, y]
            tgt = -xi*(17 + 3*xi)/(24*ep) - (3*xi**2 + 519*xi + 4558)/sp.Integer(1440)
            say('  TOTAL x[Y^4] =', show(tot[0], -2, 0), '; y =', sp.simplify(tot[1]), ';  minus Paper II:', sp.simplify(sp.expand(tot[0]) - tgt))
            save('two', res)
        elif w == 'three':
            names = sys.argv[2:]
            for (nm, g, s, d) in THREE:
                if names and nm not in names: continue
                x, y = group(g, s, d, KC, nm)
                say('  %-7s x =' % nm, show(x, -2, 0), '; y =', show(y, -2, 0))
                save('three_' + nm.replace(' ', '_'), {nm: [x, y]})
        elif w == 'extras':
            r = extras(cf1, X2, three=True)
            for k, (x, y) in r.items(): say('  %-6s x =' % k, show(x, -2, 0), '; y =', show(y, -2, 0))
            save('extras3', r)

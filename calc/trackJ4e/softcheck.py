#!/usr/bin/env python3
"""Track J4e: second evaluation of the leading soft regions of R_i s2 and R_o s2 and of soft + T1, soft + T2.
  soft(R_i s2) = H_eff[dressed] * S(p),       T2 = -i x^(2) S(p)          (S: bare one-loop graph, unit current)
  soft(R_o s2) = H_eff[bare]    * S_R(p),     T1 = -i c_f^(1) S_R(p)      (S_R: Pi_R-dressed one-loop graph)
H_eff = e^{ep gE}/Gamma(1-ep)(-h0 - h1/2) from hardfac.wl (Mathematica, closed form, independent of all other
code); S, S_R and x^(2), c_f from the Forcer pipeline (fpipe.py).  Compared with J4d's soft-region numbers
(read as data from calc/trackJ4d/t3_y4t2.out).  Also: direct(Forcer) - soft(here) = J4d's hard-region part.
"""
import os, sys, re
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from groups import *

def mread(tag):
    for ln in open(os.path.join(HERE, 'hardfac.out')):
        if ln.startswith('PY %s = ' % tag):
            return sp.sympify(ln.split('=', 1)[1], locals={'ep': ep, 'xi': xi, 'z2': sp.Symbol('z2')})
    raise KeyError(tag)

def j4d_soft(path=os.path.join(HERE, '..', 'trackJ4d', 't3_y4t2.out')):
    out = {}; cur = None
    for ln in open(path):
        m = re.match(r'^  (\S+ s\d)\s+hard c_j', ln)
        if m: cur = m.group(1)
        m = re.match(r'^\s+soft-region contribution after the lemma: x = (.*) ; y = (.*)$', ln)
        if m and cur:
            f = lambda s: sp.sympify(s.replace('^', '**'), locals={'L': L, 'xi': xi, 'ep': ep})
            out[cur] = (f(m.group(1)), f(m.group(2)))
    return out

C = load('cal'); cf1 = trunc(C['x1'], 0); X2t = trunc(C['X2'], 0)
mv = [('V', 'a2'), ('S', 'S', PK), ('MV',), ('S', 'S', PK), ('V', 'a1')]
S = xy(run_piece(one_loop(mv, False), acc=2, name='S'))
SR = xy(run_piece(one_loop(mv, True), acc=2, name='S_R'))
He = mread('Heff1'); Hb = mread('HeffBare1')
say('soft factor S (bare, unit current): x =', show(S[0], -1, 1), '; y =', show(S[1], -1, 1))
say('   its pole: x', sp.factor(S[0].coeff(ep, -1)), ' (J4d mechanism: -i xi; here x-projection of the unit-current graph)')
say('soft factor S_R (Pi_R dressed): x =', show(SR[0], -1, 0), '; y =', show(SR[1], -1, 0))
say('H_eff(dressed, Mathematica) =', show(He, -1, 1))
say('   [H_eff]_{<=0} - i x^(2) (Forcer x^(2)) =', sp.simplify(trunc(He, 0) - I*X2t))
say('H_eff(bare) - i c_f^(1) =', show(sp.expand(Hb - I*cf1), -1, 2))
J = j4d_soft()
res = {}
for nm, H, Sv, ct, Tn in (('R_i s2', He, S, X2t, 'T2'), ('R_o s2', Hb, SR, cf1, 'T1')):
    sx = trunc(sp.expand(H*Sv[0]), 0); sy = trunc(sp.expand(H*Sv[1]), 0)
    tx = trunc(sp.expand(-I*ct*Sv[0]), 0); ty = trunc(sp.expand(-I*ct*Sv[1]), 0)
    jx, jy = J[nm]
    say('==== %s' % nm)
    say('  soft (here) x =', show(sx, -2, 0), ';  y =', show(sy, -2, 0))
    say('  soft (here) - soft (J4d):  x', sp.simplify(sp.expand(sx - jx).subs(sp.Symbol('z2'), sp.Symbol('z2'))), ';  y', sp.simplify(sy - jy))
    say('  soft + %s:  x =' % Tn, sp.factor(sp.expand(sx + tx)), ';  y =', sp.factor(sp.expand(sy + ty)))
    say('  soft + %s through ep^1 (not truncated):' % Tn, show(sp.expand(trunc(sp.expand(H*Sv[0]), 1) - I*ct*Sv[0]), -1, 1))
    res[nm] = (sx, sy)
save('soft', {k: list(v) for k, v in res.items()})

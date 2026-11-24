#!/usr/bin/env python3
"""Track J4d, t5 (referee revision 1): mechanism of the finite local remainder soft(R_i s2) + T2.
The R_i s2 soft region is S(p) * Heff with Heff = e^{ep gE}/Gamma(1-ep) [-h0 - h1/2] (lemma on the two-loop hard
factor), S = x-projection of the one-loop soft graph at p (pole -i/ep, local).  T2 = -x^(2) S with x^(2) truncated at
ep^0.  Claim: [Heff]_{ep^0-truncated} = i x^(2), hence soft + T2 = [Heff]_{ep^1} * [S]_{ep^-1} + O(ep): a local
number, the insertion of the O(ep) (evanescent) part of the two-loop counterterm into the divergent one-loop graph.
Compares that product with the cached soft + T2 of t3_y4t2.py (fw/t3_xi<v>_N6.txt).
Usage: python3 -I t5_t2_remainder.py [xi values]  (default 0 1 2 3)"""
import os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from t3_groups import *
import t3_y4t2

XIS = [int(a) for a in sys.argv[1:]] or [0, 1, 2, 3]
cv, _ = photon_counterterms()
res = {}
for XI in XIS:
    h = soft_hard_factor(XI, cv, True)
    H1 = lemma({k: [(c, None)] for k, c in h.items()}, order=1)        # e^{ep gE}/Gamma(1-ep)(-h0-h1/2) to ep^1
    d = json.load(open(os.path.join(FW, 't3_xi%s_N6.txt' % XI)))
    r = [x for x in d['three'] if x['name'] == 'R_i s2'][0]
    xS = sp.sympify(r['soft_S'], locals=t3_y4t2.LOC)[0]
    X2 = t3_y4t2.S(d['X2'])
    soft = t3_y4t2.S(r['x_soft']); T2 = t3_y4t2.S(d['ex3']['T2'][0])
    Hs = sp.series(H1, ep, 0, 2).removeO()
    h_le0 = sp.expand(sum(Hs.coeff(ep, k)*ep**k for k in (-2, -1, 0)))
    h_1 = Hs.coeff(ep, 1)
    s_m1 = sp.expand(xS).coeff(ep, -1)
    pred = sp.expand(zred(h_1*s_m1))
    got = sp.expand(zred(soft + T2))
    print('xi =', XI, ': [Heff]_{<=0} - i x^(2) =', sp.simplify(zred(h_le0 - I*X2)),
          '; [Heff]_{ep^1} =', zred(h_1), '; [S]_{-1} =', s_m1,
          '; predicted remainder =', pred, '; soft+T2 (t3) =', got, '; diff =', sp.simplify(pred - got))
    res[XI] = got
if len(res) >= 4:
    print('general xi (interpolated):', sp.factor(interp_xi({k: res[k] for k in sorted(res)[:4]})))

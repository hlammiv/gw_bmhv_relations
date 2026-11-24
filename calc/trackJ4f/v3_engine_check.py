#!/usr/bin/env python3
"""Track J4f, v3: cross-check of the FORM/Forcer pipeline (with the r-dependent bar-moment table) against the
independent one-loop-at-a-time engine of calc/trackJ4d, term by term, for every Y^6 forest term that is of
insertion type (rule hard region at p = 0: c_j; direct at p != 0: x, y), at xi = 2 (gx = -1).
Terms that are not of insertion type (kite inner parts) are skipped and counted."""
import sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from y6_terms import *
import eng
T0 = time.time()
XI = int(os.environ.get('J4F_XICHK', '2'))
mode_direct = 'direct' in sys.argv[1:]
nok = nbad = nskip = 0
seen = set()
for T in A_groups():
    for Tm in forest_terms(T):
        k = Tm.key()
        if k in seen: continue
        seen.add(k)
        L = len(Tm.photons)
        try:
            if mode_direct:
                xe, ye = eng.run(Tm, 'direct', XI, ('P1', 'P2'))
            else:
                ce = eng.run(Tm, 'rule', XI)
        except ValueError as er:
            nskip += 1; continue
        if mode_direct:
            r, _ = run_term(Tm, 'direct', ['P1', 'P2'], L)
            xf, yf = direct_xy(r, L)
            d = [sp.simplify(sp.expand(sp.sympify(xf).subs(gx, 1 - XI)) - sp.expand(xe)),
                 sp.simplify(sp.expand(sp.sympify(yf).subs(gx, 1 - XI)) - sp.expand(ye))]
        else:
            rr_ = run_term(Tm, 'rule', ['P1'], max(L - 1, 0))
            cf = {}
            if rr_ is not None:
                res, nin = rr_
                cf = {nin: rule_cj(res['P1'], nin, 0)}
            d = []
            for j in set(cf) | set(ce):
                a = sp.expand(sp.sympify(cf.get(j, 0)).subs(gx, 1 - XI))
                b = sp.expand(sp.sympify(ce.get(j, 0)).subs(sp.Symbol('z2'), Z[2]))
                d.append(sp.simplify(a - b))
        if all(x == 0 for x in d): nok += 1
        else:
            nbad += 1; say('MISMATCH', T.name, k, d)
say('%s: %d terms agree, %d differ, %d not of insertion type (skipped)  [%.0fs]' % (
    'direct' if mode_direct else 'rule hard region', nok, nbad, nskip, time.time() - T0))

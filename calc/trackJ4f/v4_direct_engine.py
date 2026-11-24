#!/usr/bin/env python3
"""Track J4f, v4: direct d-dim evaluation at p != 0 of every Y^6 group whose forest terms are all of insertion
type, through the independent calc/trackJ4d engine (exact Gamma functions, its own bar/hat averages, its own
traces), at xi = XI; compared with the rule value of y6_rule (FORM/Forcer).  This tests the weights, the soft
regions found by the automatic scan (region completeness) and the lemma group by group, with a direct side that
shares neither the moment tables nor Forcer with the rule side (it shares the term generation: Feynman rules,
forests, counterterm values)."""
import sys, os, time, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from y6_terms import *
import eng
T0 = time.time()
XI = int(os.environ.get('J4F_XICHK', '2'))
LOC = {'ep': ep, 'xi': xi, 'L': Lp, **{z.name: z for z in Z.values()}}
R = json.load(open(os.path.join(FW, 'y6_rule.json')))
OUT = os.path.join(FW, 'v4b_xi%d.json' % XI)
done = json.load(open(OUT)) if os.path.exists(OUT) else {}
nok = nbad = nskip = 0
for T in A_groups():
    if T.name in done:
        d = done[T.name]
    else:
        X = 0; Y = 0; ok = True
        for Tm in forest_terms(T):
            cf = sp.expand(val(Tm.coef).subs(gx, 1 - XI))
            if cf == 0: continue
            try:
                xe, ye = eng.run(Tm, 'direct', XI, ('P1', 'P2'), order=npole(cf))
            except ValueError:
                ok = False; break
            X += cf*sp.sympify(xe); Y += cf*sp.sympify(ye)
        d = dict(ok=ok, x=str(ser(sp.expand(X), 0)) if ok else '', y=str(ser(sp.expand(Y), 0)) if ok else '')
        done[T.name] = d; json.dump(done, open(OUT, 'w'), indent=0)
    if not d['ok']:
        nskip += 1; continue
    xr = sp.expand(sp.sympify(R[T.name]['x'], locals=LOC).subs(xi, XI))
    yr = sp.expand(sp.sympify(R[T.name]['y'], locals=LOC).subs(xi, XI))
    dx = sp.simplify(sp.sympify(d['x'], locals=LOC) - xr); dy = sp.simplify(sp.sympify(d['y'], locals=LOC) - yr)
    good = dx == 0 and dy == 0
    nok += good; nbad += (not good)
    say('%-12s engine direct - rule (xi=%d): x %s ; y %s ; soft regions in the rule: %d' % (T.name, XI, dx, dy, len(R[T.name]['softs'])))
say('groups of insertion type: %d agree, %d differ; %d groups not of insertion type at p != 0  [%.0fs]' % (nok, nbad, nskip, time.time() - T0))

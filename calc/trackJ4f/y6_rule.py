#!/usr/bin/env python3
"""Track J4f, y6_rule: x[Y^6] at three loops by the subtracted mode rule with the algorithmic grouping R_j.

Every group (graph, site) of the ten three-loop graphs: forests of divergent 1PI subgraphs avoiding the site
(overlapping vertex subgraphs never in one forest), counterterm values generated (groups.kval), hard region at
p = 0 with the two inner loops at d-dimensional q (Forcer + the r-dependent bar-moment table, mom.py), the
automatic scan of leading soft regions (proper 1PI self-energy segments containing the site), the lemma with
weights 1/(1+j).  (H2) at large s is checked group by group (pole-free sum_j c_j s^{-j ep}).  The c_f^(1),
c_f^(2), x^(2) terms (B, B', M1, F2, T2 in y6_terms.py) are computed directly at p != 0.
Output: fw/y6_rule.json (all group values, general xi) and the printed summary.
Usage: python3 -I y6_rule.py [A|B|all]"""
import sys, os, time, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from y6_terms import *
T0 = time.time()
OUT = os.path.join(FW, 'y6_rule.json')


def S(e):
    return str(sp.expand(e))


LOC = {'ep': ep, 'xi': xi, 'L': Lp, **{z.name: z for z in Z.values()}}
def S_(e):
    return sp.sympify(e, locals=LOC)


def main(which):
    res = json.load(open(OUT)) if os.path.exists(OUT) else {}
    if which in ('A', 'all'):
        for T in A_groups():
            if T.name in res:
                r = res[T.name]
                say('%-16s x = %s ; y = %s ; soft regions %d ; (H2) poles %s  [cached]' % (
                    T.name, nice(S_(r['x'])), nice(S_(r['y'])), len(r['softs']), S_(r['H2']) == 0))
                continue
            t = time.time()
            R = group_rule(T)
            fin = finiteness(R)
            res[T.name] = dict(x=S(subs_xi(R['x'])), y=S(subs_xi(R['y'])), xlit=S(subs_xi(R['xlit'])),
                               cjh={str(j): S(subs_xi(c)) for j, c in R['cjh'].items()},
                               cjsx={str(j): S(subs_xi(c)) for j, c in R['cjsx'].items()},
                               softs=[list(map(str, s)) for s in R['softs']], H2=S(subs_xi(fin)),
                               nforest=len(forest_terms(T)), sec=time.time() - t)
            json.dump(res, open(OUT, 'w'), indent=0)
            say('%-16s x = %s ; y = %s ; soft regions %d ; (H2) poles %s  [%.0fs]' % (
                T.name, nice(subs_xi(R['x'])), nice(subs_xi(R['y'])), len(R['softs']), subs_xi(fin) == 0, time.time() - t))
    if which in ('B', 'all'):
        for T in B_terms() + M_terms() + F2T2_terms():
            if T.name in res:
                say('%-16s (direct) x = %s ; y = %s  [cached]' % (T.name, nice(S_(res[T.name]['x'])), nice(S_(res[T.name]['y']))))
                continue
            t = time.time()
            xd, yd = group_direct(T)
            res[T.name] = dict(x=S(subs_xi(xd)), y=S(subs_xi(yd)), sec=time.time() - t)
            json.dump(res, open(OUT, 'w'), indent=0)
            say('%-16s (direct) x = %s ; y = %s  [%.0fs]' % (T.name, nice(subs_xi(xd)), nice(subs_xi(yd)), time.time() - t))
    say('done (%.0fs)' % (time.time() - T0))


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else 'all')

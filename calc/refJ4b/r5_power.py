#!/usr/bin/env python3
"""refJ4b r5: (H2)/power-term checks.  Reuses the function definitions of r1_rule.py (referee's own code).
(a) group V+Sa+Sb (hard) + ct defects: poles of the p^6/mu^2 coefficient (should vanish if the only
    non-finite part of G at fixed mu is the exact mu^2 p^2 power, apart from IR poles of the hard region
    that would have to cancel against subleading soft regions);
(b) one-loop ct defects: delta-residues at p^4 and p^6 (the outer 4D log divergence must sit only in mu^2 p^2)."""
src = open('r1_rule.py').read()
exec(src[:src.index('# ================= one-loop inputs')])
cs = -xi/e; cf = (5 + xi)/6
Dd = 4 - 2*dl
defs = {
    'V':  [(h*TR['Vg'], 1, 1, 1, 1, 1), (-gx*h*TR['Vx'], 1, 1, 1, 1, 2)],
    'Sa': [(h*TR['Sag'], 2, 1, 1, 0, 1), (-gx*h*TR['Sax'], 2, 1, 1, 0, 2)],
    'Sb': [(h*TR['Sbg'], 1, 2, 0, 1, 1), (-gx*h*TR['Sbx'], 1, 2, 0, 1, 2)],
}
tot = 0
for nm, lst in defs.items():
    s6 = sp.cancel(-sp.Rational(1, 2)*sum(hard(*it, order=6) for it in lst)/pp**3)
    c = ser(s6)
    say('p^6 hard %-3s : %s   [%.0fs]' % (nm, nice(c), time.time() - T0))
    tot += c
for order in (4, 6):
    Ia = fixed1(h*4*pp, 1, 1, order, Dd); Ib = fixed1(h*h*4*pp, 1, 2, order, Dd); Ic = fixed1(h*h*4*pp, 2, 1, order, Dd)
    for lab, cc, k3 in [('c_s', cs, -1), ('c_f', cf, -3)]:
        x = sp.cancel(-sp.Rational(1, 2)*cc*(k3*Ia + Ib + Ic)/pp**(order//2))
        res = sp.factor(sp.limit(dl*x, dl, 0)); fin = sp.factor(sp.limit(x - res/dl, dl, 0))
        say('ct %s p^%d: delta-residue %s ; finite %s' % (lab, order, res, fin))
        if order == 6: tot += ser(fin)
say('p^6 group (V+Sa+Sb hard + ct):', nice(tot))

#!/usr/bin/env python3
"""Track J4f, v2: validation of the FORM/Forcer pipeline at two loops: x[Y^4] by the rule R_j (groups of the
rainbow and crossed graphs, every site, hard region with the inner loop at d-dim q through the new bar-moment
table, automatic soft-region scan) and directly, plus c_f F_def and c_f F_mis; against the J4d/J4c group table
and Paper II  -xi(17+3xi)/(24ep) - (3xi^2+519xi+4558)/1440."""
import sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from groups import *
T0 = time.time()
cf1 = sp.Symbol('cf1'); SYMV[cf1] = 1 - gx/6
REF = {  # calc/trackJ4d/t3_y4t2.out (two-loop part), J4c table
    'crossed s0': -xi*(xi + 5)/(12*ep) + (23*xi**2 + 834*xi - 617)/sp.Integer(2880),
    'crossed s1': -(69*xi**2 + 462*xi + 749)/sp.Integer(480),
    'rainbow s0': xi*(3*xi + 13)/(48*ep) + (69*xi**2 - 3*xi - 226)/sp.Integer(2880),
    'rainbow s1': xi*(xi + 5)/(12*ep) - (60*Lp*xi**2 + 300*Lp*xi - 153*xi**2 - 769*xi - 308)/sp.Integer(360),
}
REF['crossed s2'] = REF['crossed s0']; REF['rainbow s2'] = REF['rainbow s0']
tot = 0; totd = 0; ok = True
for D in chord_diagrams(2):
    nm = 'crossed' if D.photons['k0'] == (0, 2) else 'rainbow'
    for s in range(3):
        T = with_site(D, s, '%s s%d' % (nm, s))
        R = group_rule(T)
        xd, yd = group_direct(T)
        x = subs_xi(R['x']); y = subs_xi(R['y']); xd = subs_xi(xd); yd = subs_xi(yd)
        d1 = sp.simplify(x - xd); d2 = sp.simplify(y - yd); d3 = sp.simplify(x - REF[T.name])
        ok &= (d1 == 0 and d2 == 0 and d3 == 0)
        say('%-11s rule x = %s ; y = %s' % (T.name, nice(x), nice(y)))
        say('            direct - rule: x %s, y %s ;  rule - J4d: %s ; soft regions: %s' % (d1, d2, d3, R['softs']))
        say('            (H2) poles of sum_j c_j s^{-j ep}:', subs_xi(finiteness(R)))
        tot += x; totd += xd
one = chord_diagrams(1)[0]
FD = Term([('V', 'k0'), ('KC', 'cf1'), ('V', 'k0')], one.photons and {'k0': (0, 2)}, None, cf1)
for s in (0, 1):
    xd, yd = group_direct(with_site(FD, s))
    say('cf Fdef s%d (direct) x = %s ; y = %s' % (s, nice(subs_xi(xd)), nice(subs_xi(yd))))
    tot += subs_xi(xd); totd += subs_xi(xd)
FM = Term([('V', 'k0'), ('MV', 'cf1'), ('V', 'k0')], {'k0': (0, 2)}, None, cf1)
xd, yd = group_direct(FM)
say('cf Fmis    (direct) x = %s ; y = %s' % (nice(subs_xi(xd)), nice(subs_xi(yd))))
tot += subs_xi(xd); totd += subs_xi(xd)
tgt = -xi*(17 + 3*xi)/(24*ep) - (3*xi**2 + 519*xi + 4558)/sp.Integer(1440)
say('TOTAL rule x =', nice(tot), ';  - Paper II =', sp.simplify(tot - tgt), ';  direct total - Paper II =', sp.simplify(totd - tgt))
say('all groups: direct = rule = J4d:', ok)
say('done (%.0fs)' % (time.time() - T0))

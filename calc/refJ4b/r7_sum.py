#!/usr/bin/env python3
"""refJ4b r7: assemble the Forcer results (r3_direct.res, r4_full.res) into N."""
import re, sympy as sp
ep, xi, cs, cf, z2, z3 = sp.symbols('ep xi cs cf z2 z3')
def load(fn):
    t = open(fn).read().replace('\n', '').replace(' ', '')
    return {k: sp.sympify(v.replace('^', '**'), locals=dict(ep=ep, xi=xi, cs=cs, cf=cf, z2=z2, z3=z3))
            for k, v in re.findall(r'(\w+)=\((.*?)\);', t)}
R = load('r3_direct.res'); F = load('r4_full.res')
fin = lambda x: sp.factor(sp.expand(sp.series(x, ep, 0, 1).removeO()))
two = sum(R[k] for k in ['VG', 'VX', 'SAG', 'SAX', 'SBG', 'SBX'])
ct = (-xi/ep)*R['CTS'] + (5 + xi)/6*R['CTF']
print('direct two-loop defect diagrams V+Sa+Sb  =', fin(two), '  (claimed (47xi-29)/144; diff', sp.simplify(fin(two) - (47*xi - 29)/144), ')')
for g in [('V', 'VG', 'VX'), ('Sa', 'SAG', 'SAX'), ('Sb', 'SBG', 'SBX')]:
    print('   %-3s' % g[0], sp.collect(sp.expand(R[g[1]] + R[g[2]]), ep, sp.factor))
print('direct one-loop ct defects =', fin(ct), ' [c_s part', fin((-xi/ep)*R['CTS']), ', c_f part', fin((5 + xi)/6*R['CTF']), ']')
print('N1 with hat insertion =', fin(R['N1H']), ' ; N1 without defect identity =', fin(R['N1T']))
Nd = fin(two + ct)
print('N direct (defect form) =', Nd, '  minus (17+5xi)/48 =', sp.simplify(Nd - (17 + 5*xi)/48))
twoF = F['FV'] + F['FSa'] + F['FSb']
ctF = F['FCT'].subs({cs: -xi/ep, cf: (5 + xi)/6})
print('full two-loop p.Pi.p (no defect identity) =', fin(twoF), ' ; full ct =', fin(ctF), ' ; N =', fin(twoF + ctF))

#!/usr/bin/env python3
"""Track J4c, g2: automatic grouping on the photon two-point function, N = p_mu p_nu Pi^{mu nu}/pbar^4.

Input: the three two-loop graphs V, Sa, Sb of the chiral fermion loop with the defect identity applied at the
external vertex mu (element 'D': S(k) pslash S(k+p) -> khat^2 pslash/(k^2 (k+p)^2), [P] in J4/J4b, verified end
to end with Forcer in calc/refJ4b), the one-loop graph, and the one-loop graphs with the finite kinetic
counterterm c_f.  Routing, forest counterterms (own MS pole of the inner loop), soft-region scan, the p^4
Taylor order (the mu^2 p^2 power term is not computed: it is an exact power P, dropped), and the lemma are
automatic.  Target: Paper II N = (17+5 xi)/48 (finite counterterm (5 xi+17)/96).
"""
import sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gr_lib import *
T0 = time.time()
def say(*a): print(*a, flush=True)

K_, L_ = (1, 0, 0), (0, 1, 0)
KP, LP, Q = (1, 0, 1), (0, 1, 1), (1, -1, 0)

def Pi_terms(chain, gl, nloops):
    T = build([(1, chain, True)], gl, {}, I**nloops, ['none'])['none']
    return [Term(t.c/I, t.num, t.dens) for t in T]     # amputated graph = i Pi

# one loop (defect form) and the fixed-mode constant
one = [('D', K_, KP), ('P',)]
h1 = hard(reroute(Pi_terms(one, [], 1), K_), 4)
N1 = sp.factor(-h1['c0one']/pp**2)
say('[1] one loop: fixed-mode c0 =', sp.factor(h1['c0one']/pp**2), '  N1 = -c0 =', N1, '  [J4b/Paper I: -1/3]')
# direct d-dim one loop (no defect identity): p.Pi.p / p^4
one_d = [('P',), ('S', KP), ('P',), ('S', K_)]
v = direct_oneloop(Pi_terms(one_d, [], 1))
say('    direct d-dim one loop (no defect identity): N1 =', nice(with_log(v/pp**2)))

# c_f from the open-line one-loop fixed-mode constant (as in g1)
PK = (1, 0, 1)
T = build([(1, [('V', 'a1'), ('I', PK), ('V', 'a2')], False)], [(('f', 'a1'), ('f', 'a2'), gauge(K_))], {}, I, ['P1'])['P1']
cf = sp.factor(-hard(reroute([Term(t.c/(16*I), t.num, t.dens) for t in T], PK), 0)['c0one'])
say('    c_f =', cf)

gph = [(('f', 'a3'), ('f', 'a4'), gauge(Q))]
graphs = {
 'V':  [('D', K_, KP), ('V', 'a3'), ('S', LP), ('P',), ('S', L_), ('V', 'a4')],
 'Sa': [('D', K_, KP), ('P',), ('S', K_), ('V', 'a3'), ('S', L_), ('V', 'a4')],
 'Sb': [('D', K_, KP), ('S', KP), ('V', 'a3'), ('S', LP), ('V', 'a4'), ('P',)],
}
say('\n[2] groups (Gamma, mu); q = k (the defect lines), p^4 coefficient /pbar^4:')
c0t = 0; c1t = 0; Nr = 0; Nl = 0
for nm, ch in graphs.items():
    TT = reroute(Pi_terms(ch, gph, 2), K_)
    h = hard(TT, 4)
    c0 = sp.expand(h['c0ct']/pp**2); c1 = sp.expand(h['c1']/pp**2)
    sr = soft_regions(TT, 4)
    cs_ = sum(sp.expand(vv[0]/pp**2) for vv in sr.values())
    rule = ser(NORM*(-c0 - c1/2)) + with_log(-cs_)
    Nr += rule; Nl += ser(NORM*(-c0 - c1)) + with_log(-cs_)
    say('  %-3s c1 = %s\n      c0(forest ct) = %s ; pole(c0+c1) = %s ; delta-res %s' % (
        nm, nice(ser(c1)), nice(ser(c0)), sp.factor(ser(eps*(c0 + c1)).coeff(eps, 0)), [sp.factor(r) for r in h['dres']]))
    for al, vv in sr.items():
        say('      soft region alpha=%s: c0 = %s ; lower-power pieces %s' % (al, nice(with_log(vv[0]/pp**2)),
            [(k_, sp.factor(w[0])) for k_, w in vv[2].items()]))
    say('      rule contribution = %s   (%.0fs)' % (nice(rule), time.time() - T0))

say('\n[3] finite counterterm graphs (c_f on either loop line), direct d-dim, no defect identity:')
cfg = [[('P',), ('S', KP), ('K', KP, cf), ('S', KP), ('P',), ('S', K_)],
       [('P',), ('S', KP), ('P',), ('S', K_), ('K', K_, cf), ('S', K_)]]
Ncf = 0
for ch in cfg:
    Ncf += with_log(direct_oneloop(Pi_terms(ch, [], 1))/pp**2)
say('    N_cf =', nice(Ncf), '   [J4b direct c_f part: (5+xi)/9]')
N = sp.expand(Nr + Ncf)
say('\n[4] RULE N =', nice(N), '  target (17+5xi)/48 ; difference', sp.simplify(N - (17 + 5*xi)/48))
say('    literal (weight 1) N =', nice(Nl + Ncf), '  [J4: (31+11xi)/72]')
say('done in %.0fs' % (time.time() - T0))

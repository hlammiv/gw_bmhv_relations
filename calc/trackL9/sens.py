"""L9 sensitivity of the rho G c poles (C_A S2) to BM's one-loop S2 GG counterterm (runs by sens.sh).
Reuses analysis.py's decomposition.  Prints barred and hatted poles for BM, _sw (transverse finite 5/6 -> 0) and
_nocte (evanescent singular GG counterterm off), and the shifts."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
import analysis as A
xi, ep = A.xi, A.ep
OK = []
res = {}
for k, kin in (('RGCBQ', 'k1'), ('RGC2BQ', 'k2')):
    for var in ('', '_sw', '_nocte'):
        D = A.load(k + var)
        o = A.rgc_decompose({q: A.cc(x, A.CA * A.S2) for q, x in D['two'].items()}, 0)
        Fb, Fh = A.pole(-o['cb0']), A.pole(-o['ch0'])
        loc = all(A.pole(o[q]) == 0 for q in ('cb1', 'ch1', 'dbb0', 'dhh0', 'dbh0', 'dhb0')) and not (Fb.has(A.L) or Fh.has(A.L))
        res[(kin, var)] = (Fb, Fh)
        print('%s %-7s Fbar poles %s | Fhat poles %s | local at O(eta): %s' % (kin, var or 'BM', A.show(Fb), A.show(Fh), loc))
        OK.append(loc if var != '_nocte' else not loc)   # expected: without the evanescent GG ct the L/ep subdivergence
                                                          # of the hatted part is not subtracted (non-local pole)
for kin in ('k1', 'k2'):
    for var in ('_sw', '_nocte'):
        db = sp.factor(sp.expand(res[(kin, var)][0] - res[(kin, '')][0]))
        dh = sp.factor(sp.expand(res[(kin, var)][1] - res[(kin, '')][1]))
        print('%s shift %-7s: dFbar %s ; dFhat %s' % (kin, var, db, dh))
for var in ('_sw', '_nocte'):
    same = all(sp.expand(res[('k1', var)][i] - res[('k2', var)][i]) == 0 for i in (0, 1))
    print('kinematics independence of poles, %s: %s' % (var, same)); OK.append(same if var == '_sw' else not same)
dsw = [sp.expand(res[(k, '_sw')][1] - res[(k, '')][1]) for k in ('k1', 'k2')]
print('CHECK hatted rho G c poles independent of the transverse finite GG term (both kinematics):', dsw == [0, 0]); OK.append(dsw == [0, 0])
print('%d checks, %d pass (nocte checks pass when locality FAILS, as expected)' % (len(OK), sum(OK)))

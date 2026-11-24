#!/usr/bin/env python3
"""Track J4f, v5: external check of the generated singular counterterms (the forest K-values) against Paper II
(2312.11291, Eqs. Ssct_1-Loop, Ssct_2-Loop), general xi.  The forest insertion of a subgraph is -c_pole, i.e. the
counterterm action coefficient of psibar i dbar-slash P_R psi (kinetic, self-energy blobs) and of the vertex
(vertex blobs at zero photon momentum).  Two loops, Y^4: sum over the two-loop self-energy diagrams (rainbow,
crossed; their R-bar includes the one-loop counterterm insertions) and the one-loop self-energy with the finite
c_f^(1) insertion; vertex: every insertion of the zero-momentum photon into these.
Paper II:  kinetic = xi^2/(2ep^2) + (9(1+xi) - xi^2)/(12 ep) - xi(17+3xi)/(24 ep)   (invariant + breaking),
           vertex  = xi^2/(2ep^2) + (9(1+xi) - xi^2)/(12 ep)                          (invariant part only)."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from y6_terms import *
one = chord_diagrams(1)[0]
c1 = kval(Term(one.items, one.photons))
v1 = kval(insert(Term(one.items, one.photons), 0, ('JV',), 1))
say('one loop: kinetic counterterm -c =', nice(subs_xi(-c1)), '; vertex -c =', nice(subs_xi(-v1)), '(Paper II: -xi/ep both)')
kin = 0; ver = 0
for D in chord_diagrams(2):
    kin += -kval(Term(D.items, D.photons))
    for s in range(3):
        ver += -kval(insert(Term(D.items, D.photons), s, ('JV',), 1))
Tk = insert(Term(one.items, one.photons), 0, ('KC', 'cf1'), 1)
kin += -val(SYMV[cf1])*kval(Tk)
for s in range(2):
    ver += -val(SYMV[cf1])*kval(insert(Tk, s, ('JV',), 1))
kin = subs_xi(kin); ver = subs_xi(ver)
inv = xi**2/(2*ep**2) + (9*(1 + xi) - xi**2)/(12*ep)
brk = -xi*(17 + 3*xi)/(24*ep)
say('two loops, Y^4: kinetic =', nice(kin), ' ; - Paper II =', sp.simplify(kin - inv - brk))
say('                vertex  =', nice(ver), ' ; - Paper II =', sp.simplify(ver - inv))

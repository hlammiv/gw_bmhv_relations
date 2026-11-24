"""Referee, part C(a): one-loop penguin insertion, Dirac algebra of the quark loop, HV versus NDR.
Massless loop  X^al = int_k kslash gamma^al (kslash + qslash) / (k^2 (k+q)^2)
             = B0 { [ d qslash g^al qslash - q^2 g_rho g^al g^rho ] / (4(d-1))  -  qslash g^al qslash / 2 },   B0 = 1/eps + ...
(own derivation: k^rho -> -q^rho/2, k^rho k^sig -> (d q^rho q^sig - q^2 g^{rho sig})/(4(d-1)), from scalelessness of
tadpoles).  q and the gluon index al are four-dimensional (amputated gluon leg); q = e_3, q^2 = 1.
Insertions of (V-A)x(V-A) and (V-A)x(V+A):
   open  NDR :  g^mu X g_mu P_L  (mu over d dims; P's moved to the right)      [LR: g^mu P_L X g_mu P_R -> 0]
   open  HV  :  gbar^mu P_L X gbar_mu P_L                                      [LR: gbar^mu P_L X gbar_mu P_R]
   closed    :  Tr[ g^mu P X ] (x) g_mu P_L ;  gamma5-odd and gamma5-even parts of the trace separately.
Everything is multiplied by (d-1) before interpolation in n.
"""
from fractions import Fraction as Fr
import numpy as np, sympy as sp
from rk_alg import Alg, rat, interp, nS

def run(al):
    pts = {k: {} for k in ('openNDR', 'openHV', 'openHV_LR', 'openNDR_LR', 'trV', 'trA', 'openHV_dA', 'openNDR_ax')}
    for D0 in (4, 6, 8, 10, 12):
        A = Alg(D0); g = A.g; q = g[3]; n0 = D0 - 4; d = D0
        X = (d * q @ g[al] @ q - sum(g[r] @ g[al] @ g[r] for r in range(D0))) / 4 - (d - 1) * q @ g[al] @ q / 2     # (d-1) X / B0
        tgt = g[al] @ A.PL
        proj = lambda M, T=None: rat(A.tr(M @ np.linalg.inv(g[al])) * 2)       # coefficient of g^al P_L (P_L halves the trace)
        ndr = sum(g[mu] @ X @ g[mu] for mu in range(D0)) @ A.PL
        hv = sum(g[mu] @ A.PL @ X @ g[mu] @ A.PL for mu in range(4))
        hvLR = sum(g[mu] @ A.PL @ X @ g[mu] @ A.PR for mu in range(4))
        assert np.allclose(hv, hv @ A.PL) and np.allclose(ndr @ A.PR, 0)
        # residual: is the result exactly  c * g^al P_L ?
        for M in (ndr, hv):
            c = A.tr(M @ np.linalg.inv(g[al])) * 2
            assert np.allclose(M, c * tgt), "open insertion not proportional to gbar^al P_L"
        pts['openNDR'][n0] = proj(ndr); pts['openHV'][n0] = proj(hv)
        pts['openHV_LR'][n0] = rat(np.abs(hvLR).max()); pts['openNDR_LR'][n0] = Fr(0)
        pts['trV'][n0] = rat(4 * A.tr(g[al] @ X) / 2)            # Tr[g^al P_L X], gamma5-even part (Tr 1 = 4)
        pts['trA'][n0] = rat(4 * A.tr(g[al] @ A.g5 @ X) / 2)     # gamma5-odd part
    return {k: sp.factor(interp(v) / (nS + 3)) for k, v in pts.items() if k in ('openNDR', 'openHV', 'openHV_LR', 'trV', 'trA')}

for al, lab in ((0, 'al perp q'), (3, 'al par q')):
    r = run(al)
    print(f"{lab}: open NDR {r['openNDR']} | open HV {r['openHV']} | open LR (HV) {r['openHV_LR']} | closed Tr, g5-even {r['trV']} , g5-odd {r['trA']}")
    if al == 0:
        ratio = sp.simplify(r['openNDR'] / r['openHV'])
        print("   open NDR / open HV =", ratio, "= 1 - eps ;   open HV / ( - closed Tr[g P_L X] ) =", sp.simplify(r['openHV'] / (-r['trV'])))
        assert sp.simplify(ratio - (1 + nS / 2)) == 0 and sp.simplify(r['openHV'] + r['trV']) == 0 and r['trA'] == 0 and r['openHV_LR'] == 0
    else:
        assert all(v == 0 for v in r.values())
print("""Result (referee): the author's penguin statement is reproduced.
  * gamma5-odd closed trace: 0;  closed insertion: no gamma5 or index-range dependence -> same in HV and NDR.
  * open (V-A)x(V-A): NDR = (1 - eps) x HV, both transverse; HV open = Fierz image of the closed one (incl. loop sign).
  * open (V-A)x(V+A): 0 in both.
  Consequence: <O>^NDR - <O>^HV = - (pole coefficient of the open penguin) per open contraction.
  Cross-check not used by the author: Di Noi et al shifts.dat has  alphaOqu8 <- WCOqq1[fl1, mif2, mif1, fl1] KroneckerDelta[mif3, mif4]
  with +g3^2/(24 Pi^2) = +(2/3) a_s and NO closed-contraction term WCOqq1[.., fl1, fl1]; with the LO anomalous dimension
  gamma(Q2 -> octet (V-A)xV) = 4/3 [i.e. the familiar (-2/9, 2/3, -2/9, 2/3); from memory] the pole is -(2/3)/eps and
  NDR - HV = +2/3: sign and size agree.""")

"""Referee recomputation of track D part 1 (bilinears).  Run: python3 ref_d1.py"""
import sys
import numpy as np
import sympy as sp
from ref_engine import (G4, G5, ONE, PS, PDIR, integral, vertex, ser, xi, eps, d, n)

K = ('k', 'f'); KB = ('k', 'b'); KH = ('k', 'h')
half = sp.Rational(1, 2)


def pf(e):
    s = ser(e, 1)
    return sp.simplify(s.coeff(eps, -1)), sp.simplify(s.coeff(eps, 0))


for mu, lab in ((0, 'mu perp p'), (PDIR, 'mu || p')):
    gm = G4[mu]; BA = gm @ G5; BV = gm
    V = vertex([K, gm, K], BV)
    print(f"\n=== currents, {lab} ===")
    print("V pole, finite:", pf(V))
    ops = {
        'A_HV  (gbar g5)':            ([K, gm @ G5, K], 1),
        'A_R   (free hat)':           ([K, gm, K, G5], -1),
        'A_L   (free check)':         ([G5, K, gm, K], 1),
        'A_sym (g g5 (1-RD/2))':      ([K, gm @ G5, KB], 1),
    }
    r = {}
    for name, (inner, sgn) in ops.items():
        r[name] = sgn * vertex(inner, BA)
        print(f"{name:26s}: delta = {sp.simplify(ser(r[name] - V, 1))}")
    VGW = vertex([K, gm, KB], BV)
    print("V_GW - V                  :", sp.simplify(ser(VGW - V, 1)))
    print("A_sym - V_GW  ('half')    :", sp.simplify(ser(r['A_sym (g g5 (1-RD/2))'] - VGW, 1)))
    # decomposition of the HV defect: propagator half vs gluon-vertex half (Feynman gauge + gauge part)
    # g5 kslash g_al - kslash g_al g5  =  -2 (kbar ghat_al + khat gbar_al) g5
    t_glu = -2 * (integral([('i', 'a', 'f'), K, gm, KB, ('i', 'a', 'h'), G5], 2, 1, BA)
                  - (1 - xi) * integral([('l', 'f'), K, gm, KB, ('l', 'h'), G5], 2, 2, BA))
    t_prop = -2 * (integral([('i', 'a', 'f'), K, gm, KH, ('i', 'a', 'b'), G5], 2, 1, BA)
                   - (1 - xi) * integral([('l', 'f'), K, gm, KH, ('l', 'b'), G5], 2, 2, BA))
    print("HV defect split: evanescent-gluon-vertex part =", sp.simplify(ser(t_glu, 1)),
          "; evanescent-propagator part =", sp.simplify(ser(t_prop, 1)))
    # naive covariantisation R' = 2 Dhat_A (D_A^2)^-1 (scalar covariant Laplacian) -- see report.
    # Lambda[g^mu g5 (1 - R' D_A)] - Lambda[A_cov] = int g^al kslash g^mu g5 E_al pslash /(K^2 L p^2),
    # E_al = even-in-gbar part of kslash [lslash, g_al] = (X + g5 X g5)/2 ; gauge part vanishes ([l,l]=0).
    tot = 0
    for g5wrap in (False, True):
        for sign, tail in ((1, [K, ('l', 'f'), ('i', 'a', 'f')]), (-1, [K, ('i', 'a', 'f'), ('l', 'f')])):
            t = [G5] + tail + [G5] if g5wrap else tail
            tot += half * sign * integral([('i', 'a', 'f'), K, gm @ G5] + t + [PS], 2, 1, BA)
    print("R' (scalar-Laplacian) covariant hat: delta' =", sp.simplify(ser(tot, 1)),
          "  [exact in d:", sp.factor(sp.gammasimp(sp.simplify(tot))), "]")

print("\n=== densities ===")
S = vertex([K, K], ONE)
print("S pole, finite:", pf(S))
ops = {'P_HV': ([K, G5, K], 1), 'P_R': ([K, K, G5], -1), 'P_GW': ([K, G5, KB], 1)}
r = {k: s * vertex(i, G5) for k, (i, s) in ops.items()}
SGW = vertex([K, KB], ONE)
for k in r:
    print(f"{k}: delta = {sp.simplify(ser(r[k] - S, 1))}")
print("S_GW - S:", sp.simplify(ser(SGW - S, 1)), "; P_GW - S_GW ('half'):", sp.simplify(ser(r['P_GW'] - SGW, 1)))
tot = 0
for g5wrap in (False, True):
    for sign, tail in ((1, [K, ('l', 'f'), ('i', 'a', 'f')]), (-1, [K, ('i', 'a', 'f'), ('l', 'f')])):
        t = [G5] + tail + [G5] if g5wrap else tail
        tot += half * sign * integral([('i', 'a', 'f'), K, G5] + t + [PS], 2, 1, G5)
print("R' (scalar-Laplacian) covariant hat, pseudoscalar: delta' =", sp.simplify(ser(tot, 1)))

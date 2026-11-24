"""Referee side-computation: what if the quark-gluon vertex is gbar^al (only 4-dim gluon components couple,
as in BMHV chiral gauge theories)?  Then the 'evanescent gluon vertex half' is absent by construction.
Gluon propagator still d-dimensional: [delta_ab - (1-xi) l_a l_b/l^2]/l^2, contracted with gbar^a, gbar^b."""
import sympy as sp
from ref_engine import G4, G5, ONE, PDIR, integral, ser, xi, eps

K = ('k', 'f'); KB = ('k', 'b')


def vertex_bar(inner, basis):
    I1 = integral([('i', 'al', 'b')] + inner + [('i', 'al', 'b')], 2, 1, basis)
    I2 = integral([('l', 'b')] + inner + [('l', 'b')], 2, 2, basis)
    return I1 - (1 - xi) * I2


for mu, lab in ((0, 'mu perp p'), (PDIR, 'mu || p')):
    gm = G4[mu]
    V = vertex_bar([K, gm, K], gm)
    s = ser(V, 1)
    print(f"\n{lab}: V(bar-coupled) pole = {sp.simplify(s.coeff(eps, -1))}, finite = {sp.simplify(s.coeff(eps, 0))}")
    AHV = vertex_bar([K, gm @ G5, K], gm @ G5)
    AS = vertex_bar([K, gm @ G5, KB], gm @ G5)
    VGW = vertex_bar([K, gm, KB], gm)
    print("  A_HV - V g5   :", sp.simplify(ser(AHV - V, 1)))
    print("  A_sym - V_GW  :", sp.simplify(ser(AS - VGW, 1)), " (exactly 0 expected)")
    print("  V_GW - V      :", sp.simplify(ser(VGW - V, 1)))

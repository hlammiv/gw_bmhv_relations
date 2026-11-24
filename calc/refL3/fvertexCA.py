"""refL3: C_A S_2 part of the fermion-gluon vertex at zero gluon momentum, general xi, BMHV and NDR.
Graphs: abelian-type (colour C2 - CA/2: its C_A part is -1/2 x the C2 S2 graph of fermion.py), non-abelian graph
(two gluons into a three-gluon vertex with the external G(0)) with either gluon dressed, three-gluon vertex replaced by
the fermion triangle, three-gluon counterterm, two-point counterterms.  Colour f^{bcd} T^d T^c = -(i/2) C_A T^b.
"""
import sys, os, pickle
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
from fractions import Fraction as Fr
from rules import *
from driver import compute, ep
from expand import xi, L
from fermion import vert, fin, EXT_V1, EXT_V2

ZERO = (0, 0, 0)
COLNA = [T(pconst(Fr(-1, 2)), 1)]     # -(i/2), per C_A


def gl(mu, nu, q, bm, mode):
    return gluon_prop(mu, nu, q) if mode is None else dressed(mu, nu, q, bm, mode)


def nonab(bm, which, mode_c=None, mode_d=None, v3="tree", v3coef=None):
    al, be, mu, nu, rho = [new_idx(x) for x in ("al", "be", "mu", "nu", "rho")]
    q = vsub(P, K)
    if which == 1:
        el = [("i", mu), ("i", be), ("s", q), ("i", al)]
        ext = EXT_V1
    else:
        el = [("s", P), ("i", be), ("s", q), ("i", al)]
        ext = EXT_V2(mu, bm)
    if v3 == "tree":
        V = three_gluon(mu, ZERO, nu, K, rho, vneg(K))
    elif v3 == "ct":
        V = three_gluon(mu, ZERO, nu, K, rho, vneg(K), bar=bm, coef=v3coef)
    else:
        mom = ((Lv, vsub(Lv, K), Lv), (vsub(Lv, K), Lv, vsub(Lv, K)))
        V = triangle(mu, ZERO, nu, K, rho, vneg(K), bm, mom)
    return prod(trace(el, bm), fp(q), vtx(2), gl(al, nu, K, bm, mode_c), gl(rho, be, K, bm, mode_d), V, COLNA,
                ext, wick(1))


def Aof(fn, bm, nloop, sg):
    up = 1 if sg else 0
    x1 = compute(fn(1), bm, nloop, up)
    x2 = compute(fn(2), bm, nloop, up)
    if sg:
        x1, x2 = x1 / ep, x2 / ep
    dm1 = 3 if bm else 3 - 2 * ep
    D = 4 if bm else 4 - 2 * ep
    return fin((x1 - x2) / dm1), fin(x1 - D * (x1 - x2) / dm1)


def run(bm, pr):
    tag = "BMHV" if bm else "NDR"
    A = B = 0
    rows = []
    rows.append(("dress c", Aof(lambda w: nonab(bm, w, mode_c="bub"), bm, 2, False)))
    rows.append(("dress d", Aof(lambda w: nonab(bm, w, mode_d="bub"), bm, 2, False)))
    rows.append(("triangle", Aof(lambda w: nonab(bm, w, v3="tri"), bm, 2, False)))
    for kind, c, sg in gg_cts(bm):
        rows.append(("GGct c %s" % kind, Aof(lambda w: nonab(bm, w, mode_c=("ct", kind, c)), bm, 1, sg)))
        rows.append(("GGct d %s" % kind, Aof(lambda w: nonab(bm, w, mode_d=("ct", kind, c)), bm, 1, sg)))
    for c, sg in ggg_cts(bm):
        rows.append(("GGGct", Aof(lambda w: nonab(bm, w, v3="ct", v3coef=c), bm, 1, sg)))
    # abelian-type graph, C_A part = -1/2 of the C2 graph
    ab = Aof(lambda w: vert(bm, w, "bub"), bm, 2, False)
    abA, abB = ab
    for kind, c, sg in gg_cts(bm):
        a_, b_ = Aof(lambda w: vert(bm, w, ("ct", kind, c)), bm, 1, sg)
        abA += a_; abB += b_
    rows.append(("abelian-type x(-1/2)", (sp.expand(-abA / 2), sp.expand(-abB / 2))))
    for nm, (a_, b_) in rows:
        pr(tag, nm, " A:", sp.collect(a_, [ep, L]), "  B:", sp.collect(b_, [ep, L]))
        A += a_; B += b_
    A, B = sp.expand(A), sp.expand(B)
    pr(tag, "TOTAL A:", sp.collect(A, [ep, L]), "  B:", sp.collect(B, [ep, L]))
    return A, B


if __name__ == "__main__":
    out = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "fvertexCA.out"), "w")
    def pr(*a):
        s = " ".join(str(x) for x in a)
        print(s, flush=True); out.write(s + "\n")
    # one-loop NDR C_A part (renormalised finite part), for the composition term
    a1, b1 = Aof(lambda w: nonab(False, w), False, 1, False)
    ab1 = Aof(lambda w: vert(False, w), False, 1, False)
    F1A = sp.expand(a1 - ab1[0] / 2)
    F1B = sp.expand(b1 - ab1[1] / 2)
    pr("one-loop NDR C_A: A =", sp.collect(F1A, [ep, L]), " B =", sp.collect(F1B, [ep, L]))
    AN, BN = run(False, pr)
    AB, BB = run(True, pr)
    F1 = F1A.coeff(ep, 0)
    comp = sp.expand(sp.Rational(5, 6) * (-F1 + xi * sp.diff(F1, xi)))
    pr("composition (2 z_g1 + z_xi1 xi d_xi) F_N1 =", comp)
    dA = sp.expand(AB.coeff(ep, 0) - AN.coeff(ep, 0) - comp)
    G1 = F1B.coeff(ep, 0)
    compB = sp.expand(sp.Rational(5, 6) * (-G1 + xi * sp.diff(G1, xi)))
    pr("composition on B =", compB)
    dB = sp.expand(BB.coeff(ep, 0) - BN.coeff(ep, 0) - compB)
    pr("Delta_psiGpsi[C_A S_2] A:", sp.factor(dA), "   B (must be 0 up to composition):", sp.factor(dB))
    zgG = sp.Rational(-1, 3456) * (60 * xi**2 - 243 * xi + 1775)
    Kc = sp.factor(sp.expand(0 - dA + zgG))
    pr("K[C_A S_2] = 0 - Delta + (z_g+z_G/2) =", Kc, " at xi=1:", Kc.subs(xi, 1))
    pickle.dump({"AN": str(AN), "AB": str(AB), "dA": str(dA)}, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "fvertexCA.pkl"), "wb"))

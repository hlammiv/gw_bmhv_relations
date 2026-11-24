"""
Fermion self-energy and fermion-photon vertex at zero photon momentum, one-loop topology,
with (i) the tree photon (one loop, structure Y^2) and (ii) the photon dressed with the
renormalised one-loop self-energy Pi_R (two loops, structure Y^2 TrY^2).  BMHV, general xi,
external p four-dimensional, -p^2 = 1.

  i Gamma_2 = i pbarslash P_R [1 + c_kin + a^n s],    loop: s pbarslash = - int[dl] N w / D_{p+l}
  i Gamma_3 = i e Y [gbar^mu (1 + c_vert + a^n x) + a^n y pbar^mu pbarslash/pbar^2] P_R,
                                               loop: x gbar + y .. = - int[dl] N^mu w / D_{p+l}^2
  N = gbar^a (pbar+lbar)slash gbar^b w_ab,  N^mu = gbar^a (pbar+lbar)slash gbar^mu (pbar+lbar)slash gbar^b w_ab,
  photon factor i w_ab:  tree w = [gbar + (1-xi) lbar lbar/D_l]/D_l,  dressed w = -P pi P/D_l^2.
Ward identity (vector-like): x = s.  BMHV counterterms: c^sing = -Pole, finite kinetic
c_fin = (x - s)|_finite (restores x + c_vert = s + c_kin).
Expected: (i) s, x poles xi/e, x - s = (5+xi)/6 (Paper I/II one-loop); (ii) Paper II Eq. Ssct_2-Loop,
Sfct_2-Loop TrY^2 (Y^2) entries.
"""
import os
import sys
import itertools
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import common  # noqa: F401  (paths)
import sympy as sp
from sympy.polys.rings import ring
from bm import GAM, GAMLOW, PR, slash, METRIC, R1, L2, LK, U2, UK, FLD, loop1
from engine import vadd, vscale, vmul, G, series_of

EPS = FLD.gens[0]
DD = 4 - 2*EPS
A, B, pi_ = sp.symbols('A B pi_')
pbar = [pi_, 0, 0, 0]
lbar = [A, B, 0, 0]


def _to_ring(P):
    """poly in A,B,pi_ (lbar=(A,B,0,0), pbar=(pi,0,0,0), pi^2 = pbar^2 = -1) -> R1:
    lbar.pbar = LK (p four-dimensional), lbar^2 = L2 - U2."""
    P = sp.Poly(sp.expand(P), A, B, pi_)
    out = R1.zero
    from math import comb
    lb2 = L2 - U2
    for (i, j, m), c in P.terms():
        assert j % 2 == 0
        c = FLD.from_expr(sp.nsimplify(c))
        jj = j//2
        # B^2 = A^2 - lbar^2 ; A = LK/pi
        for t in range(jj + 1):
            n = i + 2*t
            mm = m - n
            assert mm % 2 == 0, (i, j, m)
            coef = c*comb(jj, t)*(-1)**(jj - t)*FLD(-1)**((mm//2) % 2 if mm >= 0 else (-mm//2) % 2)
            out += coef*LK**n*lb2**(jj - t)
    return out


def traces(tensor):
    """tensor: 'g' (gbar_ab) or 'll' (lbar_a lbar_b).  Returns R1 polynomials
    (sig, T1, T2):  sig = Tr[pslash N]/(2 pbar^2) = s, T1 = Tr[g_mu N^mu] = 8x+2y, T2 = Tr[pslash N^mu] p_mu/pbar^2 = 2(x+y)."""
    q = [pbar[m] + lbar[m] for m in range(4)]
    qs = slash(q)
    ps = slash(pbar)
    ls = slash(lbar)
    if tensor == 'g':
        pairs = [(GAM[a], GAMLOW[a]) for a in range(4)]
    else:
        pairs = [(ls, ls)]
    sig = 0
    T1 = 0
    T2 = 0
    for (Va, Vb) in pairs:
        N = Va*qs*Vb*PR
        sig += (ps*N).trace()
        for mu in range(4):
            Nmu = Va*qs*GAM[mu]*qs*Vb*PR
            T1 += (GAMLOW[mu]*Nmu).trace()
            T2 += (ps*Nmu).trace()*METRIC[mu]*pbar[mu]
    # pbar^2 = pi^2 -> -1
    sig = sp.expand(sig/(2*(-1)))
    T2 = sp.expand(T2/(-1))
    return _to_ring(sig), _to_ring(sp.expand(T1)), _to_ring(T2)


# photon weights as lists of (R1 poly, power of D_l, eps-coefficient of the D_l power, value-dict prefactor)
lb2 = L2 - U2
lf2 = L2
lh2 = U2
I0 = G(1, 0, 1, 0)
ONEV = {(): FLD(1)}


def tree_weights():
    return {"g": [(R1.one, 1, 0, ONEV)], "ll1": [(R1.one, 2, 0, ONEV)]}


def dressed_weights():
    P1 = [(R1.one*(-(2 - DD)/(DD - 1)), 0, 1, I0), (R1.one*(-FLD(2)/(3*EPS)), 0, 0, ONEV)]
    P2 = [((-1/(DD - 1))*(DD/2*lb2 + lh2), 0, 1, I0),
          ((1/(3*EPS))*(2*lb2 + lh2) + FLD(1)/3*lb2, 0, 0, ONEV)]

    def pm(Aa, poly, dm):
        return [(p*poly, m + dm, c, v) for (p, m, c, v) in Aa]
    W = {}
    W["g"] = pm(P2, R1.one*(-1), 2)
    W["ll0"] = pm(P1, R1.one*(-1), 2)
    W["ll1"] = pm(pm(P1, lb2, 0) + P2, R1.one*(-2), 3)
    W["ll2"] = pm(pm(P1, lb2*lb2, 0) + pm(P2, lb2, 0), R1.one*(-1), 4)
    return W


def compute(W):
    """returns {name: (s, x, y)} value dicts."""
    trg = traces('g')
    trl = traces('ll')
    out = {}
    for name, pieces in W.items():
        tr = trg if name == 'g' else trl
        s = {}
        T1 = {}
        T2 = {}
        for (poly, m, c, pref) in pieces:
            # loop1: int[dl] numer/(D_l^pl D_{l+p}^plk), numer in R1 with KH = 0
            vs = loop1(-tr[0]*poly, (m, c), (1, 0), FLD(0))
            v1 = loop1(-tr[1]*poly, (m, c), (2, 0), FLD(0))
            v2 = loop1(-tr[2]*poly, (m, c), (2, 0), FLD(0))
            s = vadd(s, vmul(vs, pref))
            T1 = vadd(T1, vmul(v1, pref))
            T2 = vadd(T2, vmul(v2, pref))
        x = vscale(vadd(T1, T2, -1), FLD(1)/6)
        y = vadd(vscale(T2, FLD(1)/2), x, -1)
        out[name] = (s, x, y)
    return out


def combine(res, xi):
    """sum over gauge pieces: name 'g' and 'll0' have weight 1, 'll1' (1-xi), 'll2' (1-xi)^2."""
    w = {"g": 1, "ll0": 1, "ll1": (1 - xi), "ll2": (1 - xi)**2}
    tot = [0, 0, 0]
    for name, vals in res.items():
        for i in range(3):
            tot[i] += w[name]*sp.expand(series_of(vals[i], 1))
    return [sp.expand(t) for t in tot]


if __name__ == "__main__":
    xi = sp.Symbol('xi')
    es = sp.Symbol('e')
    for label, W in (("one loop (tree photon), units a Y^2", tree_weights()),
                     ("two loops, photon dressed with Pi_R, units a^2 Y^2 TrY^2", dressed_weights())):
        s, x, y = combine(compute(W), xi)
        print(label)
        print("  s =", sp.collect(s, es, sp.factor))
        print("  x =", sp.collect(x, es, sp.factor))
        print("  y =", sp.factor(y.coeff(es, 0)), "(e^0)")
        print("  x - s =", sp.collect(sp.expand(x - s), es, sp.factor))
        cs = -sum(s.coeff(es, -n)*es**(-n) for n in (1, 2))
        cv = -sum(x.coeff(es, -n)*es**(-n) for n in (1, 2))
        cf = sp.factor(sp.expand(x - s).coeff(es, 0))
        print("  counterterms: c_kin^sing =", sp.factor(cs), "  c_vert^sing =", sp.factor(cv),
              "  c_kin^fin =", cf)
    print("Paper II (TrY^2 Y^2): c_vert = c_inv = -(24xi^2-3xi-1)/(180e),"
          " c_kin = c_inv + (153+4xi+3xi^2)/(720e), c_fin = (471xi^2-92xi+1221)/43200")

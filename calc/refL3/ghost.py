"""refL3: ghost/source sector, C_A S_2 at two loops, general xi, BMHV and NDR.
Functions (normalised to tree): ghost self-energy cbar c; cbar^a(p) G^b_mu(p) c^c(0) (contracted with p_mu/p^2);
zeta^a(-p) c^b(p) c^c(0).
"""
import sys, os, pickle
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
from fractions import Fraction as Fr
from rules import *
from driver import compute, ep
from expand import xi, L

PROJ_P = lambda mu: [T(pconst(1), 0, [("v", P, mu, False)], [], (0, 0, 0, 0, 0, 1))]   # p_mu / p^2
PROJ_SE = [T(pconst(1), -1, [], [], (0, 0, 0, 0, 0, 1))]                            # 1/(i p^2)

# colour factors relative to the tree colour structure (from SU(2) epsilon contraction, C_A = 2)
CA = sp.Symbol("C_A")
COL = {"A": -CA / 2, "B": -CA / 2, "Z": CA / 2, "SE": -CA}
TREE = {"A": -1, "B": -1, "Z": 1, "SE": 1}   # tree normalisation (ghost vertex carries -1)


def gl(mu, nu, q, bm, mode):
    if mode is None:
        return gluon_prop(mu, nu, q)
    return dressed(mu, nu, q, bm, mode)


def skel_A(bm, mode=None):
    al, be, mu = new_idx("al"), new_idx("be"), new_idx("mu")
    return prod(ghv(vsub(K, P), al), ghp(vsub(K, P)), ghv(K, mu), ghp(K), ghv(P, be),
                gl(al, be, vsub(K, P), bm, mode), PROJ_P(mu), wick(1))


def skel_B(bm, mode_d=None, mode_h=None, v3="tree", v3coef=None):
    al, be, mu, nu, rho = [new_idx(x) for x in ("al", "be", "mu", "nu", "rho")]
    if v3 == "tree":
        V = three_gluon(mu, P, nu, vneg(K), rho, vsub(K, P))
    elif v3 == "ct":
        V = three_gluon(mu, P, nu, vneg(K), rho, vsub(K, P), bar=bm, coef=v3coef)
    elif v3 == "tri":
        mom = ((vneg(Lv), vsub(K, Lv), vsub(P, Lv)), (vsub(Lv, P), vsub(Lv, K), Lv))
        V = triangle(mu, P, nu, vneg(K), rho, vsub(K, P), bm, mom)
    return prod(ghv(K, al), ghp(K), ghv(P, be), gl(nu, al, K, bm, mode_d), gl(rho, be, vsub(K, P), bm, mode_h),
                V, PROJ_P(mu), wick(1))


def skel_Z(bm, mode=None):
    al, be = new_idx("al"), new_idx("be")
    return prod(ghv(vsub(P, K), al), ghp(vsub(P, K)), ghv(K, be), ghp(K), gl(al, be, K, bm, mode), wick(1))


def skel_SE(bm, mode=None):
    al, be = new_idx("al"), new_idx("be")
    return prod(ghv(vsub(P, K), al), ghp(vsub(P, K)), ghv(P, be), gl(al, be, K, bm, mode), PROJ_SE, wick(1))


def fin(e, upto=0):
    return sp.expand(sp.series(sp.expand(e), ep, 0, upto + 1).removeO())


def two_loop_S2(name, bm):
    """sum of C_A S_2 two-loop contributions (bubble diagrams + one-loop CT insertions), units a^2 C_A S_2"""
    col = COL[name] / CA / TREE[name]
    tot = 0
    def add(terms, nloop, sing=False):
        nonlocal tot
        if sing:
            v = compute(terms, bm, nloop, upto=1) / ep
        else:
            v = compute(terms, bm, nloop)
        tot += fin(v)
    if name == "A":
        add(skel_A(bm, "bub"), 2)
        for kind, c, s in gg_cts(bm):
            add(skel_A(bm, ("ct", kind, c)), 1, s)
    elif name == "Z":
        add(skel_Z(bm, "bub"), 2)
        for kind, c, s in gg_cts(bm):
            add(skel_Z(bm, ("ct", kind, c)), 1, s)
    elif name == "SE":
        add(skel_SE(bm, "bub"), 2)
        for kind, c, s in gg_cts(bm):
            add(skel_SE(bm, ("ct", kind, c)), 1, s)
    elif name == "B":
        add(skel_B(bm, mode_d="bub"), 2)
        add(skel_B(bm, mode_h="bub"), 2)
        add(skel_B(bm, v3="tri"), 2)
        for kind, c, s in gg_cts(bm):
            add(skel_B(bm, mode_d=("ct", kind, c)), 1, s)
            add(skel_B(bm, mode_h=("ct", kind, c)), 1, s)
        for c, s in ggg_cts(bm):
            add(skel_B(bm, v3="ct", v3coef=c), 1, s)
    return sp.expand(col * tot)


def one_loop(name):
    col = COL[name] / CA / TREE[name]
    f = {"A": skel_A, "B": skel_B, "Z": skel_Z, "SE": skel_SE}[name]
    v = compute(f(False), False, 1)
    return sp.expand(col * fin(v))


if __name__ == "__main__":
    out = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "ghost.out"), "w")
    def pr(*a):
        s = " ".join(str(x) for x in a)
        print(s, flush=True); out.write(s + "\n")
    res = {}
    for nm in ("SE", "Z", "A", "B"):
        o = one_loop(nm)
        res[(nm, 1)] = o
        pr("one-loop", nm, "units a C_A:", sp.collect(o, [ep, L]))
    pr("one-loop cbarGc total:", sp.factor(sp.expand(res[("A", 1)] + res[("B", 1)]).coeff(ep, -1)), "/eps (expect xi/2)")
    for bm in (False, True):
        for nm in ("SE", "Z", "A", "B"):
            v = two_loop_S2(nm, bm)
            res[(nm, "B" if bm else "N")] = v
            pr("two-loop", "BMHV" if bm else "NDR", nm, ":", sp.collect(v, [ep, L]))
    pickle.dump({k: str(v) for k, v in res.items()}, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "ghost.pkl"), "wb"))

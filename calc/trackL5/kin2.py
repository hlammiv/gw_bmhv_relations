"""Track L5, task 2: second-kinematics checks of Track L3 on an engine different from the one that produced them.

Track L3 (calc/trackL3/ghostsector.py) computed the second ghost kinematics cbar(p) G(0) c(p) and zeta(0) c(p) c(-p)
on the calc/trackL2 engine (Schwinger / dimension-shift).  Here they are redone on the calc/refL2b engine (eng/ = copy
of calc/refL4/eng: Feynman-parameter / triangle-rule integrals, Wishart average for BMHV), with new skeletons.
The fermion-gluon vertex, whose C2 S2 and C_A S2 parts fix K, was computed by L3 and refL3 only at zero gluon momentum
psibar(p) G(0) psi(p); here it is also computed at psibar(p) G(p) psi(0) (zero incoming fermion momentum).

Each function is computed in BOTH kinematics with the same building blocks, so kinematics 1 reproduces the refL3 /
trackL3 numbers (code validation) and kinematics 2 is the new check.  Building blocks (Feynman rules, fermion
bubble, triangle, BM S2 counterterms) are those of calc/refL3/rules.py (copied to rules.py).  Skeletons are new.

Conventions: Peskin; a = g^2/16pi^2; Delta^(2) = [F_B - F_N - (2 z_g + z_xi xi d_xi + Delta^(1)) F_N^(1)]_fin
- (Delta^(1))^2/2 with z_g^(1) = -5/12 S2, z_xi^(1) = 5/6 S2; Delta^(1) has no S2 part.  Run: python3 -I kin2.py
"""
import sys, os, pickle, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import sympy as sp
from fractions import Fraction as Fr
from rules import *
from driver import compute, ep
from expand import xi, L

R = sp.Rational
ZERO = (0, 0, 0)
MKP = vsub(K, P)          # k - p
PMK = vsub(P, K)          # p - k


def fin(e, upto=0):
    return sp.expand(sp.series(sp.expand(e), ep, 0, upto + 1).removeO())


def gl(mu, nu, q, bm, mode):
    return gluon_prop(mu, nu, q) if mode is None else dressed(mu, nu, q, bm, mode)


# =====================================================================================  ghost sector
PROJ_P = lambda mu: [T(pconst(1), 0, [("v", P, mu, False)], [], (0, 0, 0, 0, 0, 1))]   # p_mu / p^2
# colour / tree factors relative to the tree colour structure (graph topology fixes them; same in both kinematics)
COLG = {"A": R(-1, 2) / -1, "B": R(-1, 2) / -1, "Z": R(1, 2)}   # (colour / C_A) / tree


def ghA(kin, bm, mode=None):
    """ghost line with an internal gluon spanning the external-gluon vertex"""
    al, be, mu = new_idx("al"), new_idx("be"), new_idx("mu")
    if kin == 1:      # cbar(p) G(p) c(0): ghost 0 -> K-P -> K -> P, internal gluon P-K... (momentum K-P)
        return prod(ghv(MKP, al), ghp(MKP), ghv(K, mu), ghp(K), ghv(P, be), gl(al, be, MKP, bm, mode), PROJ_P(mu), wick(1))
    # cbar(p) G(0) c(p): ghost p -> P-K -> P-K -> P, internal gluon K
    return prod(ghv(PMK, al), ghp(PMK), ghv(PMK, mu), ghp(PMK), ghv(P, be), gl(al, be, K, bm, mode), PROJ_P(mu), wick(1))


def ghB(kin, bm, mode_d=None, mode_h=None, v3="tree", v3coef=None):
    """ghost line emitting two gluons that meet at a three-gluon vertex with the external gluon (index mu)"""
    al, be, mu, nu, rho = [new_idx(x) for x in ("al", "be", "mu", "nu", "rho")]
    if kin == 1:      # legs mu: p, nu: -k, rho: k-p ; ghost internal K ; gluons K (to al), K-P (to be)
        km, kn, kr = P, vneg(K), MKP
        qn, qr = K, MKP
        tri = ((vneg(Lv), vsub(K, Lv), vsub(P, Lv)), (vsub(Lv, P), vsub(Lv, K), Lv))
    else:             # legs mu: 0, nu: p-k, rho: k-p ; ghost internal K ; both gluons K-P
        km, kn, kr = ZERO, PMK, MKP
        qn, qr = MKP, MKP
        tri = ((vsub(Lv, K), vsub(Lv, P), vsub(Lv, K)), (vsub(Lv, P), vsub(Lv, K), vsub(Lv, P)))
    if v3 == "tree":
        V = three_gluon(mu, km, nu, kn, rho, kr)
    elif v3 == "ct":
        V = three_gluon(mu, km, nu, kn, rho, kr, bar=bm, coef=v3coef)
    else:
        V = triangle(mu, km, nu, kn, rho, kr, bm, tri)
    return prod(ghv(K, al), ghp(K), ghv(P, be), gl(nu, al, qn, bm, mode_d), gl(rho, be, qr, bm, mode_h), V,
                PROJ_P(mu), wick(1))


def ghZ(kin, bm, mode=None):
    """zeta c c: the two ghosts from the zeta vertex exchange a gluon (momentum K)"""
    al, be = new_idx("al"), new_idx("be")
    if kin == 1:      # zeta(-p) c(p) c(0)
        return prod(ghv(PMK, al), ghp(PMK), ghv(K, be), ghp(K), gl(al, be, K, bm, mode), wick(1))
    # zeta(0) c(p) c(-p)
    return prod(ghv(PMK, al), ghp(PMK), ghv(MKP, be), ghp(MKP), gl(al, be, K, bm, mode), wick(1))


def gh_two(name, kin, bm):
    col = COLG[name]
    tot = 0
    def add(terms, nloop, sing=False):
        nonlocal tot
        v = compute(terms, bm, nloop, upto=1 if sing else 0)
        tot += fin(v / ep if sing else v)
    if name in ("A", "Z"):
        f = ghA if name == "A" else ghZ
        add(f(kin, bm, "bub"), 2)
        for kind, c, s in gg_cts(bm):
            add(f(kin, bm, ("ct", kind, c)), 1, s)
    else:
        add(ghB(kin, bm, mode_d="bub"), 2)
        add(ghB(kin, bm, mode_h="bub"), 2)
        add(ghB(kin, bm, v3="tri"), 2)
        for kind, c, s in gg_cts(bm):
            add(ghB(kin, bm, mode_d=("ct", kind, c)), 1, s)
            add(ghB(kin, bm, mode_h=("ct", kind, c)), 1, s)
        for c, s in ggg_cts(bm):
            add(ghB(kin, bm, v3="ct", v3coef=c), 1, s)
    return sp.expand(col * tot)


def gh_one(name, kin):
    f = {"A": ghA, "B": ghB, "Z": ghZ}[name]
    return sp.expand(COLG[name] * fin(compute(f(kin, False), False, 1)))


# =====================================================================================  fermion-gluon vertex
EXT_V1 = [T(pconst(Fr(1, 4)), -1)]                                                   # tr(gamma_mu ..)/(4 i)
EXT_V2 = lambda mu, bm: [T(pconst(Fr(1, 4)), -1, [("v", P, mu, bm)], [], (0, 0, 0, 0, 0, 1))]
COLNA = [T(pconst(Fr(-1, 2)), 1)]     # f^{a x y} T^y T^x = -(i/2) C_A T^a, per C_A


def fvab(kin, bm, which, mode=None):
    """abelian-type vertex graph, colour T^x T^a T^x = (C2 - C_A/2) T^a (colour stripped)"""
    a, b, mu = new_idx("a"), new_idx("b"), new_idx("mu")
    if kin == 1:      # psibar(p) G(0) psi(p): p -> P-K -> P-K -> P, gluon K
        q1, q2 = PMK, PMK
    else:             # psibar(p) G(p) psi(0): 0 -> -K -> P-K -> P, gluon K
        q1, q2 = PMK, vneg(K)
    head = [("i", mu)] if which == 1 else [("s", P)]
    el = head + [("i", b), ("s", q1), ("i", mu), ("s", q2), ("i", a)]
    ext = EXT_V1 if which == 1 else EXT_V2(mu, bm)
    return prod(trace(el, bm), fp(q1), fp(q2), vtx(3), gl(a, b, K, bm, mode), ext, wick(1))


def fvna(kin, bm, which, mode_c=None, mode_d=None, v3="tree", v3coef=None):
    """non-abelian vertex graph: gluon c (at the incoming end, leg nu) and gluon d (outgoing end, leg rho) meet the
    external gluon (leg mu) at a three-gluon vertex; colour -(i/2) C_A"""
    al, be, mu, nu, rho = [new_idx(x) for x in ("al", "be", "mu", "nu", "rho")]
    if kin == 1:      # fermion P-K, gluons K (in at al... ) as calc/refL3/fvertexCA.py
        q, qc, qd = PMK, K, K
        km, kn, kr = ZERO, K, vneg(K)
        tri = ((Lv, vsub(Lv, K), Lv), (vsub(Lv, K), Lv, vsub(Lv, K)))
    else:             # psi(0) + gluon c (K) -> fermion K ; K + gluon d (P-K) -> P ; legs mu: p, nu: -k, rho: k-p
        q, qc, qd = K, K, MKP
        km, kn, kr = P, vneg(K), MKP
        tri = ((vneg(Lv), vsub(K, Lv), vsub(P, Lv)), (vsub(Lv, P), vsub(Lv, K), Lv))
    head = [("i", mu)] if which == 1 else [("s", P)]
    el = head + [("i", be), ("s", q), ("i", al)]
    ext = EXT_V1 if which == 1 else EXT_V2(mu, bm)
    if v3 == "tree":
        V = three_gluon(mu, km, nu, kn, rho, kr)
    elif v3 == "ct":
        V = three_gluon(mu, km, nu, kn, rho, kr, bar=bm, coef=v3coef)
    else:
        V = triangle(mu, km, nu, kn, rho, kr, bm, tri)
    return prod(trace(el, bm), fp(q), vtx(2), gl(al, nu, qc, bm, mode_c), gl(rho, be, qd, bm, mode_d), V, COLNA,
                ext, wick(1))


def AB(fn, bm, nloop, sg=False):
    """A, B of Gamma^mu = A gammabar^mu + B p^mu pslash/p^2 from the two projections"""
    up = 1 if sg else 0
    x1 = compute(fn(1), bm, nloop, up)
    x2 = compute(fn(2), bm, nloop, up)
    if sg:
        x1, x2 = x1 / ep, x2 / ep
    dm1 = 3 if bm else 3 - 2 * ep
    D = 4 if bm else 4 - 2 * ep
    return fin((x1 - x2) / dm1), fin(x1 - D * (x1 - x2) / dm1)


def fv_two(kin, bm):
    """two-loop S2 parts: returns {'C2S2': (A, B), 'CAS2': (A, B)}"""
    abA = abB = 0
    def acc(r):
        nonlocal abA, abB
        abA += r[0]; abB += r[1]
    acc(AB(lambda w: fvab(kin, bm, w, "bub"), bm, 2))
    for kind, c, sg in gg_cts(bm):
        acc(AB(lambda w: fvab(kin, bm, w, ("ct", kind, c)), bm, 1, sg))
    naA = naB = 0
    rows = [AB(lambda w: fvna(kin, bm, w, mode_c="bub"), bm, 2),
            AB(lambda w: fvna(kin, bm, w, mode_d="bub"), bm, 2),
            AB(lambda w: fvna(kin, bm, w, v3="tri"), bm, 2)]
    for kind, c, sg in gg_cts(bm):
        rows.append(AB(lambda w: fvna(kin, bm, w, mode_c=("ct", kind, c)), bm, 1, sg))
        rows.append(AB(lambda w: fvna(kin, bm, w, mode_d=("ct", kind, c)), bm, 1, sg))
    for c, sg in ggg_cts(bm):
        rows.append(AB(lambda w: fvna(kin, bm, w, v3="ct", v3coef=c), bm, 1, sg))
    for a_, b_ in rows:
        naA += a_; naB += b_
    return {"C2S2": (sp.expand(abA), sp.expand(abB)),
            "CAS2": (sp.expand(naA - abA / 2), sp.expand(naB - abB / 2))}


def fv_one(kin, bm):
    """one-loop vertex: {'C2': (A, B), 'CA': (A, B)} (poles kept)"""
    ab = AB(lambda w: fvab(kin, bm, w), bm, 1)
    na = AB(lambda w: fvna(kin, bm, w), bm, 1)
    return {"C2": ab, "CA": (sp.expand(na[0] - ab[0] / 2), sp.expand(na[1] - ab[1] / 2))}


def main():
    t0 = time.time()
    res = {}
    for kin in (1, 2):
        for nm in ("A", "B", "Z"):
            res[("gh1", nm, kin)] = gh_one(nm, kin)
            for bm in (False, True):
                res[("gh2", nm, kin, bm)] = gh_two(nm, kin, bm)
            print("ghost", nm, "kin", kin, "done %.0f s" % (time.time() - t0), flush=True)
        for bm in (False, True):
            res[("fv1", kin, bm)] = fv_one(kin, bm)
            res[("fv2", kin, bm)] = fv_two(kin, bm)
            print("vertex kin", kin, "BMHV" if bm else "NDR", "done %.0f s" % (time.time() - t0), flush=True)
    pickle.dump({k: (str(v) if not isinstance(v, dict) else {c: tuple(str(x) for x in t) for c, t in v.items()})
                 for k, v in res.items()}, open(os.path.join(HERE, "kin2.pkl"), "wb"))
    print("total %.0f s" % (time.time() - t0))


if __name__ == "__main__":
    main()

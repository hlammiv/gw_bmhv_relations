"""refL3: C2 S2 parts at two loops, general xi, BMHV and NDR:
  fermion self-energy s (Gamma = pslash(1+s)), fermion-gluon vertex at zero gluon momentum (A of A gammabar^mu + B p^mu pslash/p^2),
  gluon self-energy T, N (I = i[T(pp - p^2 g) + N pp]) -- the abelian ('photon') part.
"""
import sys, os, pickle
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
from fractions import Fraction as Fr
from rules import *
from driver import compute, ep
from expand import xi, L

def fin(e, upto=0):
    return sp.expand(sp.series(sp.expand(e), ep, 0, upto + 1).removeO())


def gl(mu, nu, q, bm, mode):
    return gluon_prop(mu, nu, q) if mode is None else dressed(mu, nu, q, bm, mode)

EXT_F = [T(pconst(Fr(1, 4)), -1, [], [], (0, 0, 0, 0, 0, 1))]   # tr(pslash ..)/(4 i p^2)
EXT_V1 = [T(pconst(Fr(1, 4)), -1)]                              # tr(gamma_mu ..)/(4 i)
EXT_V2 = lambda mu, bm: [T(pconst(Fr(1, 4)), -1, [("v", P, mu, bm)], [], (0, 0, 0, 0, 0, 1))]


def se(bm, mode=None):
    a, b = new_idx("a"), new_idx("b")
    q = vsub(P, K)
    el = [("s", P), ("i", b), ("s", q), ("i", a)]
    return prod(trace(el, bm), fp(q), vtx(2), gl(a, b, K, bm, mode), EXT_F, wick(1))


def vert(bm, which, mode=None):
    a, b, mu = new_idx("a"), new_idx("b"), new_idx("mu")
    q = vsub(P, K)
    if which == 1:
        el = [("i", mu), ("i", b), ("s", q), ("i", mu), ("s", q), ("i", a)]
        ext = EXT_V1
    else:
        el = [("s", P), ("i", b), ("s", q), ("i", mu), ("s", q), ("i", a)]
        ext = EXT_V2(mu, bm)
    return prod(trace(el, bm), fp(q, 2), vtx(3), gl(a, b, K, bm, mode), ext, wick(1))


def ext_gluon(bm, mu, nu, which):
    if which == "P1":
        return [T(pconst(1), -1, [("g", mu, nu, bm)], [], (0, 0, 0, 0, 0, 1))]
    return [T(pconst(1), -1, [("v", P, mu, bm), ("v", P, nu, bm)], [], (0, 0, 0, 0, 0, 2))]


def ph_se_k(bm, which):
    mu, nu, r, s = [new_idx(x) for x in "mnrs"]
    el = [("i", mu), ("s", vsub(K, P)), ("i", nu), ("s", K), ("i", r), ("s", Lv), ("i", s), ("s", K)]
    return prod(trace(el, bm), fp(vsub(K, P)), fp(K, 2), fp(Lv), vtx(4), gluon_prop(r, s, vsub(K, Lv)), FLOOP,
                ext_gluon(bm, mu, nu, which), wick(2))


def ph_se_kp(bm, which):
    mu, nu, r, s = [new_idx(x) for x in "mnrs"]
    el = [("i", mu), ("s", vsub(K, P)), ("i", r), ("s", vsub(Lv, P)), ("i", s), ("s", vsub(K, P)), ("i", nu), ("s", K)]
    return prod(trace(el, bm), fp(vsub(K, P), 2), fp(K), fp(vsub(Lv, P)), vtx(4), gluon_prop(r, s, vsub(K, Lv)), FLOOP,
                ext_gluon(bm, mu, nu, which), wick(2))


def ph_vx(bm, which):
    mu, nu, r, s = [new_idx(x) for x in "mnrs"]
    el = [("i", mu), ("s", vsub(K, P)), ("i", s), ("s", vsub(Lv, P)), ("i", nu), ("s", Lv), ("i", r), ("s", K)]
    return prod(trace(el, bm), fp(K), fp(Lv), fp(vsub(Lv, P)), fp(vsub(K, P)), vtx(4), gluon_prop(r, s, vsub(K, Lv)),
                FLOOP, ext_gluon(bm, mu, nu, which), wick(2))


def ph_ct(bm, which, kind, c):
    """one-loop fermion loop with a fermion counterterm: kind 'kinK','kinKP' (i c qslash on that line), 'vtx' (both)"""
    mu, nu = new_idx("m"), new_idx("n")
    if kind == "kinK":
        el = [("i", mu), ("s", vsub(K, P)), ("i", nu), ("s", K), ("s", K), ("s", K)]
        fac = [fp(vsub(K, P)), fp(K, 2), [T(c, 1)], vtx(2)]
    elif kind == "kinKP":
        el = [("i", mu), ("s", vsub(K, P)), ("s", vsub(K, P)), ("s", vsub(K, P)), ("i", nu), ("s", K)]
        fac = [fp(vsub(K, P), 2), fp(K), [T(c, 1)], vtx(2)]
    else:
        el = [("i", mu), ("s", vsub(K, P)), ("i", nu), ("s", K)]
        fac = [fp(vsub(K, P)), fp(K), vtx(2), [T(pmul(c, pconst(2)), 0)]]
    return prod(trace(el, bm), *fac, FLOOP, ext_gluon(bm, mu, nu, which), wick(1))


def TN(fn, bm, nloop, upto=0, sing=False):
    Nv = compute(fn("P2"), bm, nloop, upto)
    X = compute(fn("P1"), bm, nloop, upto)
    if sing:
        Nv, X = Nv / ep, X / ep
    dm1 = 3 if bm else 3 - 2 * ep
    return fin((Nv - X) / dm1), fin(Nv)


def run(bm, pr):
    tag = "BMHV" if bm else "NDR"
    res = {}
    # ---- self-energy, C2 S2
    s = fin(compute(se(bm, "bub"), bm, 2))
    for kind, c, sg in gg_cts(bm):
        v = compute(se(bm, ("ct", kind, c)), bm, 1, upto=1 if sg else 0)
        s += fin(v / ep if sg else v)
    res["se"] = sp.expand(s)
    # ---- vertex, C2 S2 (abelian-type graph, colour C2 - CA/2 -> C2 coefficient 1)
    def A_of(mode, nloop, sg):
        up = 1 if sg else 0
        x1 = compute(vert(bm, 1, mode), bm, nloop, up)
        x2 = compute(vert(bm, 2, mode), bm, nloop, up)
        if sg:
            x1, x2 = x1 / ep, x2 / ep
        dm1 = 3 if bm else 3 - 2 * ep
        return fin((x1 - x2) / dm1), fin(x1 - 4 * (x1 - x2) / dm1 if bm else x1 - (4 - 2 * ep) * (x1 - x2) / dm1)
    A, B = A_of("bub", 2, False)
    for kind, c, sg in gg_cts(bm):
        a_, b_ = A_of(("ct", kind, c), 1, sg)
        A += a_; B += b_
    res["vA"], res["vB"] = sp.expand(A), sp.expand(B)
    # ---- gluon self-energy C2 S2
    Tt, Nt = 0, 0
    for nm, f in (("se_k", ph_se_k), ("se_kp", ph_se_kp), ("vx", ph_vx)):
        t_, n_ = TN(lambda w: f(bm, w), bm, 2)
        pr(tag, "photon", nm, "T:", sp.collect(t_, [ep, L]))
        Tt += t_; Nt += n_
    cts = [("kinK", poly_xi(0, -1), True), ("kinKP", poly_xi(0, -1), True), ("vtx", poly_xi(0, -1), True)]
    if bm:
        cts += [("kinK", poly_xi(Fr(5, 6), Fr(1, 6)), False), ("kinKP", poly_xi(Fr(5, 6), Fr(1, 6)), False)]
    for kind, c, sg in cts:
        t_, n_ = TN(lambda w: ph_ct(bm, w, kind, c), bm, 1, 1 if sg else 0, sg)
        pr(tag, "photon CT", kind, "sing" if sg else "fin", "T:", sp.collect(t_, [ep, L]), " N:", sp.collect(n_, [ep, L]))
        Tt += t_; Nt += n_
    res["T"], res["N"] = sp.expand(Tt), sp.expand(Nt)
    for k, v in res.items():
        pr(tag, k, ":", sp.collect(v, [ep, L]))
    return res


def one_loop_vertex():
    x1 = compute(vert(False, 1), False, 1)
    x2 = compute(vert(False, 2), False, 1)
    return fin((x1 - x2) / (3 - 2 * ep))


if __name__ == "__main__":
    out = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "fermion.out"), "w")
    def pr(*a):
        s = " ".join(str(x) for x in a)
        print(s, flush=True); out.write(s + "\n")
    pr("NDR one-loop vertex A (colour C2-CA/2):", sp.collect(one_loop_vertex(), [ep, L]))
    R = {"N": run(False, pr), "B": run(True, pr)}
    for k in R["N"]:
        d = sp.factor(sp.expand(R["B"][k] - R["N"][k]).coeff(ep, 0))
        pr("B-N finite", k, ":", d)
    pickle.dump({s: {k: str(v) for k, v in d.items()} for s, d in R.items()},
                open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "fermion.pkl"), "wb"))

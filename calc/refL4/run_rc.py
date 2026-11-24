"""refL4: two-loop Rbar(-p) c psi function, kinematics 1 = c(0), psi(p) and 2 = c(p), psi(0); NDR and BMHV.
Colours C2CA, CA^2 (graphs of diagrams.rc_set) and C_A S_2 (fermion-loop dressing of the one-loop gluon line,
bubble rule and S_2 gluon counterterms as in calc/refL3/rules.py, copied here).  Writes rc.pkl."""
import sys
import os
import time
import pickle
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from fractions import Fraction as Fr
import sympy as sp
import build
from build import evaluate, ep, xi, L, T, prod, trace, gluon_prop, gg_ct, new_idx, dvec, pconst, K, Lv, P
from algebra import vsub, vneg
from driver import compute
from diagrams import rc_set, ct_insertions


# ---- from calc/refL3/rules.py (fermion bubble, BM S_2 gluon counterterms)
def fp(q):
    return [T(pconst(1), 1, [], [], dvec(q, 1))]


FLOOP = [T(pconst(Fr(-1, 2)), 0)]


def bubble(a, b, q, bm):
    if q == K:
        f1, f2 = Lv, vsub(Lv, K)
    elif q == vsub(K, P):
        f1, f2 = vsub(Lv, P), vsub(Lv, K)
    else:
        raise ValueError(q)
    el = [("i", a), ("s", f1), ("i", b), ("s", f2)]
    return prod(trace(el, bm), fp(f1), fp(f2), [T(pconst(1), 2)], FLOOP, [T(pconst(1), 1)])


def gg_cts(bm):
    if bm:
        return [("Tbar", pconst(Fr(-2, 3)), True), ("evan", pconst(Fr(-1, 3)), True),
                ("Tbar", pconst(Fr(5, 6)), False), ("GddG", pconst(Fr(1, 6)), False)]
    return [("T", pconst(Fr(-2, 3)), True)]


_orig_gluon = build.gluon_prop


def dressed_eval(g, bm):
    """C_A S_2 part: the single gluon edge of the one-loop graph dressed; returns sympy (units a^2 C_A S_2)"""
    col = None
    total = 0
    modes = [("bub", None, False)] + [(("ct", k, c), None, s) for k, c, s in gg_cts(bm)]
    for mode, _, sing in modes:
        def gp(mu, nu, q, mode=mode):
            if q not in (K, vsub(K, P)):
                q = vneg(q)
            a, b = new_idx("x"), new_idx("y")
            ins = bubble(a, b, q, bm) if mode == "bub" else gg_ct(a, b, q, mode[1], mode[2])
            return prod(_orig_gluon(mu, a, q), ins, _orig_gluon(b, nu, q))
        build.gluon_prop = gp
        try:
            pieces = build.build(g, None, "RC", bm)
        finally:
            build.gluon_prop = _orig_gluon
        assert len(pieces) == 1
        terms, spec = pieces[0]
        cc = build.colour_coeffs(spec, 1)            # (C2, CA) of the one-loop graph
        assert cc[0] == (0, 0)
        re_, im_ = cc[1]
        if terms[0].ip % 2:
            terms = prod(terms, [T(pconst(1), 1)])
            w = sp.Rational(im_.numerator, im_.denominator); assert re_ == 0
        else:
            w = sp.Rational(re_.numerator, re_.denominator); assert im_ == 0
        nl = 2 if mode == "bub" else 1
        v = compute(terms, bm, nl, 1 if sing else 0)
        if sing:
            v = v / ep
        total += sp.expand(sp.series(sp.expand(w * v), ep, 0, 1).removeO())
    return sp.expand(total)


def main():
    t0 = time.time()
    res = {}
    for kin in (1, 2):
        for sc in ("N", "B"):
            bm = sc == "B"
            one, two = rc_set(kin)
            r = dict(one=evaluate(one, None, "RC", bm, 1), per={})
            for g in two + ct_insertions(one, sc):
                r["per"][g.name] = evaluate(g, None, "RC", bm, 2)
            r["CAS2"] = dressed_eval(rc_set(kin)[0], bm)
            res[(kin, sc)] = r
            print("kin", kin, sc, "%.0fs" % (time.time() - t0), flush=True)
            for n, v in r["per"].items():
                print("   ", n, {c: sp.collect(x, [ep, L]) for c, x in v.items()})
            print("    CAS2", sp.collect(r["CAS2"], [ep, L]), flush=True)
    pickle.dump(res, open(os.path.join(HERE, "rc.pkl"), "wb"))
    print("total %.0fs" % (time.time() - t0))


if __name__ == "__main__":
    main()

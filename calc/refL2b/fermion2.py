"""Two-loop fermion self-energy, C2^2 and C2*CA, general xi, BMHV and NDR (sub-renormalised with one-loop CTs)."""
import sys, os, time, pickle
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
from fractions import Fraction as Fr
from diagrams import *
from driver import compute, show, ep, lau
from expand import xi, L

def run(bm):
    t0 = time.time()
    tag = "BMHV" if bm else "NDR"
    out = {}
    rb = compute(fermion_rainbow(bm), bm, 2)
    cr = compute(fermion_crossed(bm), bm, 2)
    g3 = compute(fermion_3g(bm), bm, 2)
    ym = compute(fermion_glue_ym(bm), bm, 2)
    one = lambda ins, c: compute(fermion_oneloop(bm, ins, c), bm, 1, upto=1)
    # counterterms (coefficients in units a; 1/eps applied afterwards)
    kin_s = one("kin", poly_xi(0, -1)) / ep                   # -xi C2/eps
    vtx_s_C2 = one("vtx", poly_xi(0, -1)) / ep                # -xi C2/eps
    vtx_s_CA = one("vtx", poly_xi(Fr(-3, 4), Fr(-1, 4))) / ep # -(3+xi)/4 CA/eps
    glu_s_CA = one("glue", poly_xi(Fr(13, 6), Fr(-1, 2))) / ep # +(13-3xi)/6 CA/eps
    kin_f = one("kin", poly_xi(Fr(5, 6), Fr(1, 6))) if bm else 0  # BM finite (5+xi)/6 C2 (kinetic dbar P_R)
    parts = {"C2^2": [("rainbow", rb), ("crossed", cr), ("CT kin sing", kin_s), ("CT vtx sing", vtx_s_C2),
                      ("CT kin fin", kin_f)],
             "C2CA": [("crossed", -cr / 2), ("three-gluon", g3), ("YM insertion", ym), ("CT vtx sing", vtx_s_CA),
                      ("CT gluon sing", glu_s_CA)]}
    res = {}
    for col, lst in parts.items():
        tot = 0
        for name, e in lst:
            e = sp.expand(sp.series(sp.expand(e), ep, 0, 1).removeO()) if e != 0 else 0
            tot += e
            show("%s %s %s" % (tag, col, name), e)
        tot = sp.expand(tot)
        show("%s %s TOTAL" % (tag, col), tot)
        res[col] = tot
    print("time", time.time() - t0, flush=True)
    return res

if __name__ == "__main__":
    R = {"NDR": run(False), "BMHV": run(True)}
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "fermion2.pkl"), "wb") as fh:
        pickle.dump({k: {c: str(v) for c, v in d.items()} for k, d in R.items()}, fh)

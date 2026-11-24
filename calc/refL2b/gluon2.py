"""Two-loop gluon self-energy, C_A S_2 part, general xi, BMHV and NDR (sub-renormalised with one-loop CTs)."""
import sys, os, time, pickle
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
from fractions import Fraction as Fr
from diagrams import *
from driver import compute, show, ep
from expand import xi, L

def TN(fn, bm, nloop, upto=0):
    N = compute(fn("P2"), bm, nloop, upto)
    X = compute(fn("P1"), bm, nloop, upto)
    dm1 = 3 if bm else 3 - 2 * ep
    T = sp.expand(sp.series((N - X) / dm1, ep, 0, upto + 1).removeO())
    return T, sp.expand(N)

def run(bm):
    tag = "BMHV" if bm else "NDR"
    t0 = time.time()
    rows = []
    rows.append(("(i) abelian vertex-type", TN(lambda w: gluon_class_i(bm, w), bm, 2)))
    print("  t", time.time() - t0, flush=True)
    rows.append(("(ii) triangle+3g", TN(lambda w: gluon_class_ii(bm, w), bm, 2)))
    print("  t", time.time() - t0, flush=True)
    rows.append(("(iii) gluon loop+bubble", TN(lambda w: gluon_class_iii(bm, w), bm, 2)))
    print("  t", time.time() - t0, flush=True)
    sing = lambda TNp: tuple(sp.expand(sp.series(sp.expand(x / ep), ep, 0, 1).removeO()) for x in TNp)
    rows.append(("(v) CA vertex CT", sing(TN(lambda w: gluon_class_v(bm, w, poly_xi(Fr(-3, 4), Fr(-1, 4))), bm, 1, 1))))
    if bm:
        rows.append(("(vi) GG sing 4-dim", sing(TN(lambda w: gluon_class_vi(bm, w, "Tbar", pconst(Fr(-2, 3))), bm, 1, 1))))
        rows.append(("(vi) GG sing evanescent", sing(TN(lambda w: gluon_class_vi(bm, w, "evan", pconst(Fr(-1, 3))), bm, 1, 1))))
        a = TN(lambda w: gluon_class_vi(bm, w, "Tbar", pconst(Fr(5, 6))), bm, 1)
        b = TN(lambda w: gluon_class_vi(bm, w, "GddG", pconst(Fr(1, 6))), bm, 1)
        rows.append(("(vi) GG finite", (a[0] + b[0], a[1] + b[1])))
        rows.append(("(vii) GGG sing", sing(TN(lambda w: gluon_class_vii(bm, w, pconst(Fr(-2, 3)), True), bm, 1, 1))))
        rows.append(("(vii) GGG finite", TN(lambda w: gluon_class_vii(bm, w, pconst(Fr(1, 6)), True), bm, 1)))
    else:
        rows.append(("(vi) GG sing", sing(TN(lambda w: gluon_class_vi(bm, w, "T", pconst(Fr(-2, 3))), bm, 1, 1))))
        rows.append(("(vii) GGG sing", sing(TN(lambda w: gluon_class_vii(bm, w, pconst(Fr(-2, 3)), False), bm, 1, 1))))
    Tt = Nt = 0
    for name, (T, N) in rows:
        show("%s T %s" % (tag, name), T)
        show("%s N %s" % (tag, name), N)
        Tt += T
        Nt += N
    Tt, Nt = sp.expand(Tt), sp.expand(Nt)
    show("%s T TOTAL" % tag, Tt)
    show("%s N TOTAL" % tag, Nt)
    print("time", time.time() - t0, flush=True)
    return {"T": Tt, "N": Nt}

if __name__ == "__main__":
    R = {"NDR": run(False), "BMHV": run(True)}
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "gluon2.pkl"), "wb") as fh:
        pickle.dump({k: {c: str(v) for c, v in d.items()} for k, d in R.items()}, fh)

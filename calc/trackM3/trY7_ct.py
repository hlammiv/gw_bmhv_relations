"""
Item 1b: Tr Y^7 part of the three-loop three-photon function at (k,-k,0), u = 0: the counterterm
graphs (everything except the genuine three-loop diagrams, which need three-loop propagator
integrals and are NOT computed here).  BMHV, general xi.  Units: coefficient of -a^3 e TrY^7 eps kbar.

  X2 = two-loop TrY^5 graphs with one one-loop fermion counterterm (scales (-k^2)^(-2e)):
       5 c_v D2 - c_k (5 D2 + J2) ,  J2 = sum over the 5 fermion lines of D2 with qhat^2/D_q on the line,
  X1 = one-loop triangle with two one-loop counterterms, or one two-loop counterterm ((-k^2)^(-e)):
       3 c_v^2 K - 3 c_v c_k (3K + J) + c_k^2 (6K + 4J + J11 + J2d)  -  c4_k (3K+J) + 3 c4_v K,
  one loop: c_v = -xi/e, c_k = -xi/e + (5+xi)/6  (Paper I/II);
  two loops (Y^4): c4_v = xi^2/(2e^2) + (9(1+xi)-xi^2)/(12e),
                   c4_k = c4_v - xi(17+3xi)/(24e) - (3xi^2+519xi+4558)/1440   (Paper II).
Locality of K3 (= the local breaking A3) and the absence of a 1/e^3 in the genuine graphs X3 imply
  X1^(-2) = X2^(-2) = 0,   X2^(-1) = -2 X1^(-1)            (tests of the counterterm graphs),
and then X3 = -(X1 + X2) at O(e^-1), O(e^0) with X3^(-1) = X1^(-1); Adler-Bardeen: K3 = 0.
"""
import os
import sys
import time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from common import load_twoloop_u0, at_u0, FLD, e, vadd, vscale, vdump, vload
import sympy as sp
from engine import series_of
import triangle as T
from bm import loop1

tl = load_twoloop_u0()


def _one(args):
    order, part = args
    P = tl.diagram_trace(order, part)
    r = tl.RQ_to_RR(tl.frame_to_RQ(P))
    idx = list(tl.denom_index(order, part))
    out = {"D": tl.integrate(tl.to_D(tl.moments(r)), idx), "J": {}}
    jmap = {(1, 0): 0, (2, 0): 1, (1, 1): 2, (2, 1): 3}
    for (a, s) in tl.lines_of(order):
        h = tl.lhh(a, a)                       # qhat^2 = lhat_a^2 (khat = 0)
        rd = tl.to_D(tl.moments(r*h))
        id2 = list(idx)
        id2[jmap[(a, s)]] += 1                 # / D_q
        out["J"] = vadd(out["J"], tl.integrate(rd, id2))
    return part, {k: vdump(v) for k, v in out.items()}


def blob_and_J(nproc=3):
    import multiprocessing as mpc
    jobs = [(o, p) for o in tl.orderings() for p in ("F", "G")]
    with mpc.get_context("fork").Pool(nproc) as pool:
        parts = pool.map(_one, jobs, chunksize=1)
    res = {("D", "F"): {}, ("D", "G"): {}, ("J", "F"): {}, ("J", "G"): {}}
    for part, out in parts:
        for k in ("D", "J"):
            res[(k, part)] = vadd(res[(k, part)], vscale(vload(out[k]), 1/(6*tl.KB2)))
    return res


def triangle_double():
    """J11 = <sum_{j<k} h_j h_k>, J2d = <sum_j h_j^2> for the one-loop triangle at u = 0."""
    J11, J2d = {}, {}
    for order in T.ORDERINGS:
        P, s = T.proj_trace(order)
        N = T.to_ring(sp.expand(sp.I*P))
        pl, plk = T.lines_denoms(s)
        norm = 1/(-6*T.KBAR2)
        for a in range(3):
            for b in range(a, 3):
                Nq = N*T.qhat2(s[a])*T.qhat2(s[b])
                dpl = (s[a] == 0) + (s[b] == 0)
                dplk = (s[a] == 1) + (s[b] == 1)
                v = loop1(Nq, (pl + dpl, 0), (plk + dplk, 0), T.KH)
                if a < b:
                    J11 = vadd(J11, vscale(v, norm))
                else:
                    J2d = vadd(J2d, vscale(v, norm))
    return at_u0(J11), at_u0(J2d)


if __name__ == "__main__":
    t0 = time.time()
    es, xi = sp.symbols('e xi')
    res = blob_and_J()
    ser = {k: sp.expand(series_of(v, 2)) for k, v in res.items()}
    D2 = ser[("D", "F")] + (1 - xi)*ser[("D", "G")]
    J2 = ser[("J", "F")] + (1 - xi)*ser[("J", "G")]
    print("D2(u=0) =", sp.collect(D2, es), "\nJ2(u=0) =", sp.collect(J2, es), flush=True)
    Kv, Jv = T.compute()
    K = sp.expand(series_of(at_u0(Kv), 4))
    J = sp.expand(series_of(at_u0(Jv), 4))
    J11v, J2dv = triangle_double()
    J11 = sp.expand(series_of(J11v, 4))
    J2d = sp.expand(series_of(J2dv, 4))
    print("K =", K, "\nJ =", J, "\nJ11 =", J11, "\nJ2d =", J2d)
    cv = -xi/es
    cf = (5 + xi)/6
    ck = cv + cf
    c4v = xi**2/(2*es**2) + (9*(1 + xi) - xi**2)/(12*es)
    c4k = c4v - xi*(17 + 3*xi)/(24*es) - (3*xi**2 + 519*xi + 4558)/1440
    X2 = 5*cv*D2 - ck*(5*D2 + J2)
    X1 = 3*cv**2*K - 3*cv*ck*(3*K + J) + ck**2*(6*K + 4*J + J11 + J2d) - c4k*(3*K + J) + 3*c4v*K

    def trunc(x):
        return sp.expand(sp.series(sp.expand(x), es, 0, 1).removeO())
    X2 = trunc(X2)
    X1 = trunc(X1)
    for name, X in (("X2", X2), ("X1", X1)):
        print(name, ":")
        for n in (-3, -2, -1, 0):
            print("   e^%d:" % n, sp.factor(X.coeff(es, n)))
    print("checks (must vanish): X1^(-2) =", sp.factor(X1.coeff(es, -2)), ";  X2^(-2) =",
          sp.factor(X2.coeff(es, -2)), ";  X2^(-1) + 2 X1^(-1) =",
          sp.factor(sp.expand(X2.coeff(es, -1) + 2*X1.coeff(es, -1))))
    print("prediction for the genuine three-loop TrY^7 graphs X3 at -k^2 = 1, u = 0:")
    print("   X3^(-2) = 0,  X3^(-1) = X1^(-1) =", sp.factor(X1.coeff(es, -1)))
    print("   X3^(0) = -(X1 + X2)^(0) =", sp.collect(sp.expand(-(X1 + X2).coeff(es, 0)), xi),
          "  (Adler-Bardeen: K3[TrY^7] = 0)")
    print("time %.0fs" % (time.time() - t0))

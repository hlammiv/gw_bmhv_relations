"""J5 calibration at two loops: Tr Y^4 part of the renormalized transverse photon form factor, general xi, both
schemes; BMHV with the counterterms of 2109.11042 / 2312.11291 (Papers I/II).  Targets (index E4, E5, E13):
BMHV transverse pole 2(2+xi)/9 removed by S^2_sct, finite c.t. (5xi+17)/48, and
T_B^ren - T_N^ren = (199 - 61 xi)/216,  identical L terms.
Outputs the pieces used by threeloop.py (fw/twoloop.json)."""
import os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pipe as M, sympy as sp
ep, xi = M.ep, M.xi
L = sp.Symbol('L')     # L = ln(Q^2/mu^2)


def scale(x, j):       # (Q^2)^{-j ep} -> exp(-j ep L), truncated at ep^0
    return M.trunc(sp.expand(x * sp.series(sp.exp(-j * ep * L), ep, 0, 5).removeO()), 0)


out = {}
for sch in ("BMHV", "NDR"):
    G = {("F",): 0, ("G",): 0}
    for i, s in enumerate(M.diagrams(2)):
        r = M.run(2, s, "g2_%s_%d" % (sch, i), 4, [("F",), ("G",)], scheme=sch)
        for k in G: G[k] += r[k]
    F0 = M.run(1, ["E1", "E2"], "t1_" + sch, 5, [()], scheme=sch)[()]
    Fs = [M.run(1, ["E1", "E2"], "k1_%s_%d" % (sch, s), 5, [()], scheme=sch, ins=(s,))[()] for s in (1, 2)]
    cv = -xi / ep
    ck = cv + ((5 + xi) / sp.Integer(6) if sch == "BMHV" else 0)
    gen = M.trunc(G[("F",)] + (1 - xi) * G[("G",)], 1)
    ins = M.trunc(-ck * (Fs[0] + Fs[1]) + 2 * cv * F0, 1)
    out[sch] = {"G_F": str(G[("F",)]), "G_G": str(G[("G",)]), "F0": str(F0), "Fs1": str(Fs[0]), "Fs2": str(Fs[1])}
    bare = sp.expand(scale(gen, 2) + scale(ins, 1))
    print("====", sch)
    print("  genuine  :", [sp.factor(gen.coeff(ep, n)) for n in (-2, -1, 0)])
    print("  c.t. ins.:", [sp.factor(ins.coeff(ep, n)) for n in (-2, -1, 0)])
    print("  sum, poles: 1/ep^2", sp.factor(bare.coeff(ep, -2)), "; 1/ep", sp.factor(bare.coeff(ep, -1)))
    if sch == "BMHV":
        ct = -sp.Rational(2, 9) * (2 + xi) / ep + (5 * xi + 17) / sp.Integer(48)
    else:
        ct = -bare.coeff(ep, -1).subs(L, 0) / ep        # MS-bar two-loop Z_A (NDR: the xi-independent pole)
        print("  NDR two-loop photon pole (T_ct):", sp.factor(ct * ep))
    ren = sp.expand(bare + ct)
    print("  renormalized T^(2)/T4:", sp.collect(sp.expand(ren), [ep, L], sp.factor))
    out[sch]["ren"] = str(ren)
d = sp.expand(sp.sympify(out["BMHV"]["ren"]) - sp.sympify(out["NDR"]["ren"]))
print("T_B - T_N (two loops, units a^2 T4):", sp.factor(d), "  [E5: (199 - 61 xi)/216]")
json.dump(out, open(os.path.join(M.WORK, "twoloop.json"), "w"))

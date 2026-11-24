"""Referee J5 driver.  python3 -I run.py one|two|three SCHEME|sum
Units: a^L x charges.  xi = 1 - cc."""
import sys, json, os, sympy as sp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import eng
from eng import ep, cc, ORD
xi, L = sp.symbols('xi L')
R = sp.Rational
z3 = sp.Symbol('z3')

def tr(x, n=0):
    x = sp.expand(x)
    return sum(x.coeff(ep, k) * ep**k for k in range(-6, n + 1))

def scale(x, j, n=0):
    return tr(sp.expand(x * sum((-j * ep * L)**k / sp.factorial(k) for k in range(0, 7))), n)

def tox(e):
    return sp.expand(sp.expand(e).subs(cc, 1 - xi))

def oneloop(sch):
    F0 = eng.run("o1_%s" % sch, sch, 1, ["E1", "E2"])[0]
    if sch == "NDR":                 # kinetic insertion = q^2/q^2 = 1
        return F0, [F0, F0]
    Fs = [eng.run("o1_%s_s%d" % (sch, s), sch, 1, ["E1", "E2"], ins=s)[0] for s in (1, 2)]
    return F0, Fs

what = sys.argv[1]
if what == "one":
    for sch in ("BMHV", "NDR"):
        F0, Fs = oneloop(sch)
        print(sch, "F0 =", tr(F0, 1), "\n   Fs1 =", tr(Fs[0], 1), "\n   Fs2 =", tr(Fs[1], 1))
        ct = -R(2, 3) / ep - (R(1, 3) if sch == "BMHV" else 0)
        print("   renormalized T1/T2 =", sp.expand(scale(F0, 1) + ct))
if what == "two":
    out = {}
    for sch in ("BMHV", "NDR"):
        F0, Fs = oneloop(sch)
        G = sum(eng.run("g2_%s_%d" % (sch, k), sch, 2, ORD[k])[0] for k in ORD)
        G = tox(tr(G, 0))
        cv = -xi / ep
        ck = cv + ((5 + xi) / 6 if sch == "BMHV" else 0)
        ins = tr(-ck * (Fs[0] + Fs[1]) + 2 * cv * F0, 0)
        bare = sp.expand(scale(G, 2) + scale(ins, 1))
        print("==", sch); print("  genuine:", [sp.factor(G.coeff(ep, n)) for n in (-2, -1, 0)])
        print("  ct ins :", [sp.factor(ins.coeff(ep, n)) for n in (-2, -1, 0)])
        print("  poles  :", [sp.factor(bare.coeff(ep, n)) for n in (-2, -1)])
        ct = (-R(2, 9) * (2 + xi) / ep + (5 * xi + 17) / 48) if sch == "BMHV" else -1 / ep
        ren = sp.expand(bare + ct)
        print("  renormalized T2/T4:", sp.collect(ren, L, sp.factor))
        out[sch] = ren
    print("T_B - T_N (two loops, /T4):", sp.factor(out["BMHV"] - out["NDR"]))
    json.dump({k: str(v) for k, v in out.items()}, open(os.path.join(eng.FW, "two.json"), "w"))
if what == "three":
    sch = sys.argv[2]
    if sch in ("BMHV", "NDR"):
        res = {}
        for k in ORD:
            res["X3_%d" % k] = eng.run("x3_%s_%d" % (sch, k), sch, 3, ORD[k])
            print("done X3", k, flush=True)
            res["Xp_%d" % k] = eng.run("xp_%s_%d" % (sch, k), sch, 2, ORD[k], kind="ctp")
            if sch == "BMHV":
                res["Xf_%d" % k] = eng.run("xf_%s_%d" % (sch, k), sch, 2, ORD[k], kind="ctf")
            print("done X2", k, flush=True)
    else:
        tw = {k: sp.sympify(v) for k, v in json.load(open(os.path.join(eng.FW, "two.json"))).items()}
        logs = {}; poles = {}
        for sch in ("BMHV", "NDR"):
            F0, Fs = oneloop(sch)
            X3 = tox(tr(sum(eng.run("x3_%s_%d" % (sch, k), sch, 3, ORD[k])[0] for k in ORD), 0))
            X2 = sum(eng.run("xp_%s_%d" % (sch, k), sch, 2, ORD[k], kind="ctp")[0] for k in ORD) / ep
            if sch == "BMHV":
                X2 += sum(eng.run("xf_%s_%d" % (sch, k), sch, 2, ORD[k], kind="ctf")[0] for k in ORD)
                cpv = -(24 * xi**2 - 3 * xi - 1) / (180 * ep)                       # 2312.11291 (Ssct_2-Loop), read by referee
                cpk = cpv + (153 + 4 * xi + 3 * xi**2) / (720 * ep) + (471 * xi**2 - 92 * xi + 1221) / sp.Integer(43200)
                X1 = tr(-cpk * (Fs[0] + Fs[1]) + 2 * cpv * F0, 0)
            else:
                X1 = sp.Integer(0)
            X2 = tox(tr(X2, 0))
            print("==", sch)
            for nm, X in (("X3", X3), ("X2", X2), ("X1", X1)):
                print("  %s poles:" % nm, [sp.factor(sp.expand(X).coeff(ep, n)) for n in (-3, -2, -1)])
            bare = sp.expand(scale(X3, 3) + scale(X2, 2) + scale(X1, 1))
            for n in (-3, -2, -1):
                c = bare.coeff(ep, n)
                print("  1/ep^%d: L-dependent part" % (-n), sp.factor(c - c.subs(L, 0)), "; local", sp.factor(c.subs(L, 0)))
            fin = bare.coeff(ep, 0)
            logs[sch] = [sp.factor(fin.coeff(L, k)) for k in (1, 2, 3)]
            poles[sch] = [bare.coeff(ep, n).subs(L, 0) for n in (-2, -1)]
            print("  logs L^1, L^2, L^3:", logs[sch])
        print("== BMHV - NDR logs:", [sp.simplify(x - y) for x, y in zip(logs["BMHV"], logs["NDR"])])
        b0, b1 = -R(2, 3), -2
        tN, tB = tw["NDR"].subs(L, 0), tw["BMHV"].subs(L, 0)
        print("  NDR  b2[T2T4] = L1 + b0 t20 =", sp.simplify(logs["NDR"][0] + b0 * tN), "; L2 vs -b0 b1/2:", logs["NDR"][1], -b0 * b1 / 2)
        print("  BMHV b2[T2T4] = L1 + b0 t20B - b0 xi d_xi t20B =", sp.factor(sp.expand(logs["BMHV"][0] + b0 * tB - b0 * xi * sp.diff(tB, xi))))
        print("  BMHV without the beta_xi term:", sp.factor(sp.expand(logs["BMHV"][0] + b0 * tB)))
        print("  xi=1 needed T_ct:", [-p.subs(xi, 1) for p in poles["BMHV"]], " 2312.11291: -10/81,", R(-61, 1620) + R(79, 1080))
        # longitudinal part Q.Pi.Q (B projection): renormalized BMHV must be cancelled by Abar^{3,break}/ep + F^{3,break}
        if True:
            F0b = eng.run("o1_BMHV", "BMHV", 1, ["E1", "E2"])[1]
            Fsb = [eng.run("o1_BMHV_s%d" % s, "BMHV", 1, ["E1", "E2"], ins=s)[1] for s in (1, 2)]
            B3 = sum(eng.run("x3_BMHV_%d" % k, "BMHV", 3, ORD[k])[1] for k in ORD)
            B2 = sum(eng.run("xp_BMHV_%d" % k, "BMHV", 2, ORD[k], kind="ctp")[1] for k in ORD) / ep + sum(eng.run("xf_BMHV_%d" % k, "BMHV", 2, ORD[k], kind="ctf")[1] for k in ORD)
            B1 = -cpk * (Fsb[0] + Fsb[1]) + 2 * cpv * F0b if False else None
            cpv = -(24 * xi**2 - 3 * xi - 1) / (180 * ep)
            cpk = cpv + (153 + 4 * xi + 3 * xi**2) / (720 * ep) + (471 * xi**2 - 92 * xi + 1221) / sp.Integer(43200)
            B1 = -cpk * (Fsb[0] + Fsb[1]) + 2 * cpv * F0b
            bl = sp.expand(scale(tox(tr(B3, 0)), 3) + scale(tox(tr(B2, 0)), 2) + scale(tr(B1, 0), 1))
            print("  longitudinal Q.Pi.Q (units a^3 T2T4; contribution to 'T-like' sign):")
            for n in (-3, -2, -1, 0):
                print("     ep^%d:" % n, sp.factor(bl.coeff(ep, n)), " at xi=1:", sp.nsimplify(bl.coeff(ep, n).subs(xi, 1)))

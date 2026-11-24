"""Referee J5: three-loop T2T4 constants: z_A^(3)[T2T4](xi) = T_B^(3) - T_N^(3) (both fully renormalized; BMHV with the
finite counterterm F(xi) that restores transversality, NDR MS-bar), from the cached runs of run.py."""
import sys, os, json, sympy as sp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import eng
from eng import ep, cc, ORD
xi, L = sp.symbols('xi L'); R = sp.Rational
def tr(x, n=0):
    x = sp.expand(x); return sum(x.coeff(ep, k) * ep**k for k in range(-6, n + 1))
def tox(e): return sp.expand(sp.expand(e).subs(cc, 1 - xi))
fin = {}
for sch in ("BMHV", "NDR"):
    for comp in (0, 1):
        F0 = eng.run("o1_%s" % sch, sch, 1, ["E1", "E2"])[comp]
        X3 = sum(eng.run("x3_%s_%d" % (sch, k), sch, 3, ORD[k])[comp] for k in ORD)
        X2 = sum(eng.run("xp_%s_%d" % (sch, k), sch, 2, ORD[k], kind="ctp")[comp] for k in ORD) / ep
        X1 = 0
        if sch == "BMHV":
            Fs = [eng.run("o1_BMHV_s%d" % s, sch, 1, ["E1", "E2"], ins=s)[comp] for s in (1, 2)]
            X2 += sum(eng.run("xf_%s_%d" % (sch, k), sch, 2, ORD[k], kind="ctf")[comp] for k in ORD)
            cpv = -(24 * xi**2 - 3 * xi - 1) / (180 * ep)
            cpk = cpv + (153 + 4 * xi + 3 * xi**2) / (720 * ep) + (471 * xi**2 - 92 * xi + 1221) / sp.Integer(43200)
            X1 = -cpk * (Fs[0] + Fs[1]) + 2 * cpv * F0
        tot = tox(tr(X3 + X2 + X1, 0))
        fin[(sch, comp)] = tot.coeff(ep, 0)
        if comp == 1 and sch == "NDR":
            print("NDR longitudinal (must vanish):", [sp.simplify(tot.coeff(ep, n)) for n in (-2, -1, 0)])
# BMHV: T^ren const = (A-B)/3 bare const + F_ct,  F_ct = -(B const)  [transversality];  (A-B)/3 = T + c_bar
zA3 = sp.expand(fin[("BMHV", 0)] - fin[("BMHV", 1)] - fin[("NDR", 0)])
print("F^{3,break}_AA[T2T4](xi) = -(B const) =", sp.factor(-fin[("BMHV", 1)]), "; xi=1:", (-fin[("BMHV", 1)]).subs(xi, 1))
print("NDR three-loop constant t30[T2T4] =", fin[("NDR", 0)])
print("z_A^(3)[T2T4](xi) =", sp.collect(zA3, xi), "\n   numerically:", [sp.N(zA3.coeff(xi, k).subs({sp.Symbol('z3'): sp.zeta(3), sp.Symbol('z2'): sp.zeta(2), sp.Symbol('z4'): sp.zeta(4)}), 8) for k in (0, 1, 2, 3)])
print("   degree in xi:", sp.degree(zA3, xi), "; zeta-free?", not zA3.has(sp.Symbol('z3')))

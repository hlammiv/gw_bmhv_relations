"""Track L5, task 1: the C2^2, C2 C_A, C_A^2 parts of z_psi^(2) as conversion constants, from the L4 vertex data.

Inputs (no new diagrams):
  * Delta_psiGpsi, Delta_psipsi from calc/refL4/Kres.pkl (referee engine), compared with the trackL4 table
    (trackL_colour_K.tex, calc/trackL4/analysis4.out); both codes agree.
  * S2 parts from Track L3 (trackL_twoloop_conv.tex; two-code with calc/refL3) and calc/trackL5/kin2 (second kinematics).
Conversion equations (exponential form, n_X = non-invariant finite coefficient on monomial X, s' = z_g + z_G/2):
    Delta_psipsi + n_kin = z_psi ,   Delta_psiGpsi + n_V = z_psi + s' ,   K = n_V - n_kin  (invariant).
  KS/L form (n_V = 0):      z_psi = Delta_psiGpsi - s'
  vertex form (n_kin = 0):  z_psi = Delta_psipsi          (the E12 / trackL_twoloop_conv.tex Sec. 5 entries)
  linear form (Track H, 1 + s_B = (1 + z)(1 + s_N)): z_lin^(2) = z_exp^(2) + (z^(1))^2/2  (only C2^2 changes)
Run: python3 -I zpsi.py"""
import os, pickle
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
xi = sp.Symbol("xi")
R = sp.Rational
out = open(os.path.join(HERE, "zpsi.out"), "w")
OK = []


def pr(*a):
    s = " ".join(str(x) for x in a)
    print(s); out.write(s + "\n")


def check(label, cond):
    OK.append((label, bool(cond)))
    pr("  [%s] %s" % ("PASS" if cond else "FAIL", label))


kr = pickle.load(open(os.path.join(HERE, "..", "refL4", "Kres.pkl"), "rb"))
kr = {k: {c: sp.sympify(str(v), locals={"xi": xi}) for c, v in d.items()} for k, d in kr.items()}
# trackL4 (trackL_colour_K.tex table)
DV4 = {"C2^2": -(127 * xi**2 + 626 * xi + 14767) / R(2880), "C2CA": (30073 + 4545 * xi - 42 * xi**2) / R(3456),
       "CA^2": -(73 * xi**2 + 994 * xi + 8853) / R(7680)}
DS4 = {"C2^2": -(121 * xi**2 - 412 * xi + 5651) / R(2880), "C2CA": (66229 + 12762 * xi - 591 * xi**2) / R(17280), "CA^2": 0}
for c in DV4:
    check("%s: Delta_psiGpsi, Delta_psipsi of refL4 = trackL4" % c,
          sp.expand(kr["DV"][c] - DV4[c]) == 0 and sp.expand(kr["DS"][c] - DS4[c]) == 0)
# S2 parts (L3, two-code; vertex also in the second kinematics, calc/trackL5/analysis_kin2.out)
DV = dict(DV4, **{"C2S2": -(552 * xi**2 + 471 * xi + 17977) / R(10800), "CAS2": -(2019 * xi**2 - 5363 * xi + 28144) / R(86400)})
DS = dict(DS4, **{"C2S2": -(2679 * xi**2 + 1792 * xi + 55129) / R(43200), "CAS2": 0})
sprime = {"C2^2": 0, "C2CA": 0, "CA^2": 0, "C2S2": 0, "CAS2": -(60 * xi**2 - 243 * xi + 1775) / R(3456)}
z1 = (7 + 5 * xi) / 6
E12 = {"C2^2": -(121 * xi**2 - 412 * xi + 5651) / R(2880), "C2S2": -(2679 * xi**2 + 1792 * xi + 55129) / R(43200),
       "C2CA": (66229 + 12762 * xi - 591 * xi**2) / R(17280), "CAS2": 0}
Kpub = {"C2^2": (3 * xi**2 + 519 * xi + 4558) / R(1440), "C2CA": -(381 * xi**2 + 9963 * xi + 84136) / R(17280),
        "CA^2": (73 * xi**2 + 994 * xi + 8853) / R(7680), "C2S2": (16779 + 92 * xi - 471 * xi**2) / R(43200),
        "CAS2": (519 * xi**2 + 712 * xi - 16231) / R(86400)}
pr("=== z_psi^(2) (units a^2 x colour), exponential form")
pr("%-5s | %-40s | %-40s | %-28s" % ("col", "KS/L form (n_V = 0)", "vertex form (n_kin = 0) = E12", "K = n_V - n_kin"))
zKS, zV, Kc = {}, {}, {}
for c in ("C2^2", "C2CA", "CA^2", "C2S2", "CAS2"):
    zKS[c] = sp.factor(sp.expand(DV[c] - sprime[c]))
    zV[c] = sp.factor(DS[c])
    Kc[c] = sp.factor(sp.expand(DS[c] - DV[c] + sprime[c]))
    pr("%-5s | %-40s | %-40s | %-28s" % (c, zKS[c], zV[c], Kc[c]))
    pr("       xi=1: %s | %s | %s ;  xi=0: %s | %s | %s" % (zKS[c].subs(xi, 1), zV[c].subs(xi, 1), Kc[c].subs(xi, 1),
                                                         zKS[c].subs(xi, 0), zV[c].subs(xi, 0), Kc[c].subs(xi, 0)))
    check("%s: K = published L3/L4 value" % c, sp.expand(Kc[c] - Kpub[c]) == 0)
    if c in E12:
        check("%s: E12 entry = vertex-form z_psi (= Delta_psipsi)" % c, sp.expand(E12[c] - zV[c]) == 0)
        check("%s: E12 entry differs from the KS/L-form z_psi by exactly K" % c, sp.expand(E12[c] - zKS[c] - Kc[c]) == 0)
pr("=== linear form and Track H (trackH.tex eq. for z_psi, E5): Y^4 <-> C2^2, Y^2 Tr Y^2 <-> C2 S2")
zlin = sp.factor(sp.expand(zKS["C2^2"] + z1**2 / 2))
pr("   KS/L form, linear: z_psi[C2^2] = %s  (Track H Y^4: (873xi^2+2174xi-12807)/2880)" % zlin)
check("C2^2 KS-form z_psi + (z1)^2/2 = Track H Y^4 entry at all xi", sp.expand(zlin - (873 * xi**2 + 2174 * xi - 12807) / R(2880)) == 0)
d = sp.factor(sp.expand(zKS["C2S2"] - (-(552 * xi**2 + 471 * xi + 4477) / R(10800))))
pr("   C2S2 KS-form minus Track H Y^2TrY^2 entry = %s (the symmetric one-loop convention difference of L3 Sec. 4)" % d)
check("C2S2 difference to Track H is the constant -5/4", d == R(-5, 4))
pr("=== summary: %d checks, %d failed" % (len(OK), sum(1 for _, o in OK if not o)))

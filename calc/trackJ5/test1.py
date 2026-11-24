"""J5 calibration: one-loop photon, both schemes, against the closed forms
   BMHV F_T = G(1,1) (d/2)/(d-1),  NDR F_T = G(1,1) (d-2)/(d-1)   (derived by hand, trackJ5_beta3.tex Sec. 3),
and the renormalized one-loop T (Paper I counterterms): both = T2 (-2/3 L + 10/9).
Also the kinetic-insertion one-loop pieces used later."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pipe as M, sympy as sp
ep = M.ep
z2 = sp.Symbol('z2')
d = 4 - 2 * ep
G11 = sp.exp(ep * sp.EulerGamma) * sp.gamma(ep) * sp.gamma(1 - ep)**2 / sp.gamma(2 - 2 * ep)
import mpmath as mp
mp.mp.dps = 30
zs = {sp.Symbol('z%d' % k): mp.zeta(k) for k in range(2, 8)}
def G11n(e):
    return mp.exp(e * mp.euler) * mp.gamma(e) * mp.gamma(1 - e)**2 / mp.gamma(2 - 2 * e)
e0 = mp.mpf('0.001')
for sch, fac in (("BMHV", lambda e: (2 - e) / (3 - 2 * e)), ("NDR", lambda e: (2 - 2 * e) / (3 - 2 * e))):
    r = M.run(1, ["E1", "E2"], "t1_" + sch, 5, [()], scheme=sch)[()]
    print(sch, "F_T =", sp.collect(M.trunc(r, 1), ep))
    num = sp.lambdify(ep, r.subs(zs), "mpmath")(e0)
    print("   closed form check at ep = 1e-3: rel. diff", mp.nstr((num - G11n(e0) * fac(e0)) / num, 5))

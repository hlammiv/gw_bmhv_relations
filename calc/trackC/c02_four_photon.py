"""Track C, check 2: local part of the one-loop four-gauge-boson function.

Zero external momenta, common IR regulator m^2 in all denominators (numerators massless), so
that only the UV-local part is probed.  The DIFFERENCE between two schemes has an integrand
proportional to lhat^2, hence is (eps) x (UV pole): finite, local and independent of the IR
regulator.
  B : sum over 6 orderings of  -tr[g^mu P_R lsl g^nu P_R lsl g^rho P_R lsl g^sig P_R lsl]/(l^2-m^2)^4
  V : same with a single P_R (vector-like covariant form)
  QED_massive: genuine massive QED (mass in numerators too): must vanish identically at zero
      momentum by gauge invariance (validates the engine and the claim that V is invariant).
Claims tested:
  i(Gamma_V - Gamma_B)^{mu nu rho sig}/(e^4 Y^4) = (2/3)(g g + g g + g g)  [units i/16pi^2],
  which is exactly the vertex of  S_fct  contains  e^4 Y^4/(12*16pi^2) (Abar^2)^2  of 2109.11042;
  the gamma5-odd parts vanish; V = QED/2;  B == V with S -> S_chi at integrand level
  (so V - B is the part of V containing 2 or 4 factors of R/2).
NOTE: with this (non-invariant) IR regulator V itself is not zero; only V - B is meaningful.
"""
import itertools
import sympy as sp
from bmhv_engine import *

m2 = sp.Symbol('m2', positive=True)
msym = sp.Symbol('m', positive=True)
lsl = slash(lvec())

def amp(scheme, idx):
    mu = idx[0]
    tot = 0
    for perm in itertools.permutations(idx[1:]):
        gs = [g_up(mu)] + [g_up(i) for i in perm]
        if scheme == 'B':
            M = ONE
            for g in gs:
                M = M*g*PR*lsl
        elif scheme == 'V':
            M = gs[0]*PR*lsl
            for g in gs[1:]:
                M = M*g*lsl
        elif scheme == 'Vchi':     # V with every propagator replaced by its gamma5-odd part S_chi
            lb = slash(lvec()[:4] + [0, 0])
            M = gs[0]*PR*lb
            for g in gs[1:]:
                M = M*g*lb
        elif scheme == 'Vodd':
            M = gs[0]*G5*lsl
            for g in gs[1:]:
                M = M*g*lsl
        elif scheme == 'QED':
            M = ONE
            for g in gs:
                M = M*g*lsl
        elif scheme == 'QEDm':
            M = ONE
            for g in gs:
                M = M*g*(lsl + msym*ONE)
        tot += -tr(M)
    return tot

def integ(N, Delta=m2):
    return expand_eps(loop_integrate(N, 4, Delta), 0)

gb = lambda a, b: ETA[a] if a == b else 0
sym = lambda i: gb(i[0], i[1])*gb(i[2], i[3]) + gb(i[0], i[2])*gb(i[1], i[3]) + gb(i[0], i[3])*gb(i[1], i[2])

tests = [(0, 0, 0, 0), (1, 1, 1, 1), (0, 0, 1, 1), (1, 1, 2, 2), (0, 1, 0, 1), (0, 1, 2, 3), (0, 0, 0, 1)]
for idx in tests:
    B = integ(amp('B', idx)); V = integ(amp('V', idx)); Q = integ(amp('QED', idx))
    odd = sp.expand(amp('Vodd', idx))
    Qm = sp.simplify(expand_eps(loop_integrate(amp('QEDm', idx), 4, msym**2), 0))
    d = sp.simplify(V - B)
    print(idx, " B =", sp.simplify(B), " V =", sp.simplify(V), " V-B =", d, " massiveQED =", Qm, " odd integrand =", odd)
    assert sp.simplify(V - Q/2) == 0
    assert odd == 0
    assert Qm == 0
    assert sp.simplify(d - sp.Rational(2, 3)*sym(idx)) == 0
    # integrand level: B is exactly the R-independent part of V, so V - B = terms with 2 or 4 R's
    assert sp.expand(amp('B', idx) - amp('Vchi', idx)) == 0
print("[identity] B == V with S -> S_chi at integrand level;  [QED identity] massive QED vanishes\n[TEST vs 2109.11042] i(Gamma_V - Gamma_B)/(e^4 Y^4) = (2/3)(gg+gg+gg): equals the (Abar^2)^2 counterterm vertex 8*(1/12) = 2/3.  OK")

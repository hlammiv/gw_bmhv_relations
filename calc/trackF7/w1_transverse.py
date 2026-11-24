"""w1: closed forms of the two-loop (Khat = 0) transverse factors vs explicit truncated matrices; small- and
large-proper-time behaviour (power counting of the fermion subloop at fixed photon momentum).

(a) n = 1: W^EE_00, W^EE_11, W^cc_00(par), W^cc_11(par), with H insertions (DD^2, DD^3 in an arc), several (tA, tB)
(b) n = 2, kh along direction 1: orthogonal polarization c_2 (graded sign of the c_2 / DD_1 reordering);
    total sum_a for Feynman gauge
(c) small proper time: T = tA + tB -> 0 at fixed ratio: W^EE_00 -> exp(-kh^2 tA tB/T) (flat (4+n)-dim weight),
    W_{mA mB} = O(T^{-(mA+mB)/2}) with the flat coefficients, i.e. DD counts like a transverse loop momentum
(d) large proper time: W^EE_00 -> exp(-kh^2/2w) = |<0|E|0>|^2, transverse-polarization factors -> 0
"""
import os
import sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, '..', 'trackF4'))
import numpy as np
import sympy as sp
from tf4_common import Transverse
import tf7_transverse as TF

fails = []


def check(name, ok, info=''):
    print(('PASS ' if ok else 'FAIL ') + name + ('  ' + info if info else ''))
    if not ok:
        fails.append(name)


bf, tab = TF.derivative_table(2)
print('closed forms (u = e^{-2 w tA}, v = e^{-2 w tB}, lam = kh^2/2w):')
for k in ('W00', 'W11', 'C00par', 'C11par'):
    print(f'  {k} =', sp.factor(sp.simplify(bf[k])))
num = {key: sp.lambdify((TF.tA, TF.tB, TF.lam, TF.w, TF.n), e, 'numpy') for key, e in tab.items()}
numpar = {k: sp.lambdify((TF.tA, TF.tB, TF.lam, TF.w), TF.in_tau(bf[k]), 'numpy') for k in ('C00par', 'C11par')}

w = 0.8
# ---------------------------------------------------------------- (a) n = 1
tr = Transverse(1, 80, w)
kh = np.array([0.9])
lam = kh[0]**2 / (2 * w)
E, Es = tr.E(kh), tr.E(-kh)
D = tr.DD
H = np.diag(tr.Hdiag)
c = tr.c[0]
for (ta, tb) in ((0.4, 0.7), (1.1, 0.3), (0.25, 0.25)):
    hA, hB = tr.heat(ta), tr.heat(tb)
    for (mA, mB) in ((0, 0), (1, 1), (2, 0), (0, 2), (2, 2), (3, 1), (1, 3)):
        def Dp(m):
            M = np.eye(tr.dim, dtype=complex)
            j, e = divmod(m, 2)
            for _ in range(j):
                M = M @ H
            if e:
                M = M @ D
            return M
        ee = tr.str_(E @ Dp(mA) @ hA @ Es @ Dp(mB) @ hB)
        cc = tr.str_(c @ E @ Dp(mA) @ hA @ c @ Es @ Dp(mB) @ hB)
        eA, eB = mA % 2, mB % 2
        jA, jB = mA // 2, mB // 2
        ee_cl = num[(f'W{eA}{eB}', jA, jB)](ta, tb, lam, w, 1)
        cc_cl = num[(f'C{eA}{eB}', jA, jB)](ta, tb, lam, w, 1)
        check(f'(a) n=1 tA={ta} tB={tb} m=({mA},{mB}) EE', abs(ee - ee_cl) < 1e-9, f'{ee.real:.12f} vs {ee_cl:.12f}')
        check(f'(a) n=1 tA={ta} tB={tb} m=({mA},{mB}) cc', abs(cc - cc_cl) < 1e-9, f'{cc.real:.12f} vs {cc_cl:.12f}')
    # odd total DD count vanishes
    z = tr.str_(E @ D @ hA @ Es @ hB)
    check(f'(a) n=1 tA={ta} tB={tb} odd DD count = 0', abs(z) < 1e-12)

# ---------------------------------------------------------------- (b) n = 2
tr2 = Transverse(2, 15, w)
kh2 = np.array([0.9, 0.0])
E2, Es2 = tr2.E(kh2), tr2.E(-kh2)
D2 = tr2.DD
for (ta, tb) in ((0.6, 0.9), (1.2, 0.5)):
    hA, hB = tr2.heat(ta), tr2.heat(tb)
    for (mA, mB) in ((0, 0), (1, 1)):
        DA = D2 if mA else np.eye(tr2.dim)
        DB = D2 if mB else np.eye(tr2.dim)
        ee = tr2.str_(E2 @ DA @ hA @ Es2 @ DB @ hB)
        par = tr2.str_(tr2.c[0] @ E2 @ DA @ hA @ tr2.c[0] @ Es2 @ DB @ hB)
        orth = tr2.str_(tr2.c[1] @ E2 @ DA @ hA @ tr2.c[1] @ Es2 @ DB @ hB)
        ee_cl = num[(f'W{mA}{mB}', 0, 0)](ta, tb, lam, w, 2)
        par_cl = numpar[f'C{mA}{mB}par'](ta, tb, lam, w)
        tot_cl = num[(f'C{mA}{mB}', 0, 0)](ta, tb, lam, w, 2)
        check(f'(b) n=2 tA={ta} tB={tb} m=({mA},{mB}) EE (n-independent)', abs(ee - ee_cl) < 1e-8,
              f'{ee.real:.10f} vs {ee_cl:.10f}')
        check(f'(b) n=2 tA={ta} tB={tb} m=({mA},{mB}) c_par', abs(par - par_cl) < 1e-8, f'{par.real:.10f} vs {par_cl:.10f}')
        check(f'(b) n=2 tA={ta} tB={tb} m=({mA},{mB}) c_par + c_orth = closed sum_a', abs(par + orth - tot_cl) < 1e-8,
              f'{(par + orth).real:.10f} vs {tot_cl:.10f}  (orth alone {orth.real:+.10f})')

# ---------------------------------------------------------------- (c) small proper time
print('\n(c) small T at tA = 0.4 T, tB = 0.6 T (kh = 0.9, w = 0.8): ratio to flat (4+n)-dim values')
khs = 0.9**2
for T in (1e-1, 1e-2, 1e-3):
    ta, tb = 0.4 * T, 0.6 * T
    flat = np.exp(-khs * ta * tb / T)
    r00 = num[('W00', 0, 0)](ta, tb, lam, w, 1) / flat
    # flat W11: Str-weighted <(qhat + kh) . qhat>-type contraction; check scaling T * W11 -> const
    s11 = T * num[('W11', 0, 0)](ta, tb, lam, w, 1)
    s20 = T * num[('W00', 1, 0)](ta, tb, lam, w, 1)
    c00 = num[('C00', 0, 0)](ta, tb, lam, w, 1)
    c11 = T * num[('C11', 0, 0)](ta, tb, lam, w, 1)
    print(f'  T={T:.0e}: W00/flat = {r00:.10f}   T*W11 = {s11:.8f}   T*W_(2,0) = {s20:.8f}   '
          f'C00 = {c00:.8f}   T*C11 = {c11:.8f}')
T = 1e-4
ta, tb = 0.4 * T, 0.6 * T
check('(c) W00 -> flat weight exp(-kh^2 tA tB/T)', abs(num[('W00', 0, 0)](ta, tb, lam, w, 1) / np.exp(-khs * 0.24 * T) - 1) < 1e-6)
# power counting: W_{mA mB} must be O(T^{-(mA+mB)/2}) (DD counts like one power of loop momentum), i.e.
# T^{(mA+mB)/2} W bounded as T -> 0.  m = 2j + e per arc.
print('  T^{m/2} W_{mA mB} at T = 1e-3, 1e-4, 1e-5 (must stay bounded):')
for name in ('W00', 'W11', 'C00', 'C11'):
    eA = eB = int(name[1])
    for jA in range(3):
        for jB in range(3):
            m = 2 * jA + eA + 2 * jB + eB
            vals = [T0**(m / 2) * num[(name, jA, jB)](0.4 * T0, 0.6 * T0, lam, w, 1) for T0 in (1e-3, 1e-4, 1e-5)]
            ok = all(np.isfinite(vals)) and abs(vals[2]) <= 1.05 * max(abs(vals[1]), 1e-12) + 1e-9
            check(f'(c) {name}^({jA},{jB}) m={m}: T^(m/2) W bounded', ok, ', '.join(f'{x:+.6f}' for x in vals))

# ---------------------------------------------------------------- (d) large proper time
for name, target in (('W00', np.exp(-lam)), ('C00', 0.0), ('C11', 0.0), ('W11', 0.0)):
    val = num[(name, 0, 0)](30.0, 25.0, lam, w, 1)
    check(f'(d) {name} at tA, tB -> inf', abs(val - target) < 1e-10, f'{val:.3e} vs {target:.3e}')

print('\nall passed' if not fails else f'\nFAILED: {fails}')
sys.exit(1 if fails else 0)

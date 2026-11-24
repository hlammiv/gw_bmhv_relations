"""F5: cone hedgehog, phi = M (W = M r), real n: 0-form sector by shooting (no closed form used in the solver).

H0 = -Lap + M^2 - (n-1) M / r   (Q^dag Q on 0-forms).  Claims tested:
 1. zero mode exp(-M r) for every n (also 0<n<1 where the 1/r term is repulsive).
 2. bound states m^2/M^2 = 1 - (n-1)^2/(2 nr + 2 l + n - 1)^2 for n>1; first excited (nr=0,l=1): 4n/(n+1)^2.
 3. for 0 < n <= 1 there is no bound state other than the zero mode: gap = M (continuum threshold).
"""
import sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

M = 1.0
def shoot(E, n, l, rmax=60.0, r0=0.2, kmax=30):
    # R = r^l chi(r); chi'' + (2l+n-1)/r chi' = (M^2 - (n-1)M/r - E) chi.  Frobenius series to start:
    # a_k k (k+2l+n-2) = (M^2-E) a_{k-2} - (n-1) M a_{k-1}.   For n=1, l=0 the k=1 equation is 0=0; a_1=-M is
    # the n->1 limit (it is the cusp condition of the delta-function well -2M delta(s) of the 1D kink).
    a = [1.0]
    for k in range(1, kmax):
        den = k * (k + 2 * l + n - 2)
        if k == 1 and abs(den) < 1e-12:
            a.append(-M); continue
        a.append(((M * M - E) * (a[k - 2] if k >= 2 else 0.0) - (n - 1) * M * a[k - 1]) / den)
    y0 = [sum(c * r0**k for k, c in enumerate(a)), sum(c * k * r0**(k - 1) for k, c in enumerate(a) if k > 0)]
    rhs = lambda r, y: [y[1], -(2 * l + n - 1) * y[1] / r + (M * M - (n - 1) * M / r - E) * y[0]]
    sol = solve_ivp(rhs, [r0, rmax], y0, method='DOP853', rtol=1e-11, atol=1e-14)
    return sol.y[0, -1], sol

def levels(n, l, Emax=0.9, ngrid=90):
    Es = np.linspace(-0.2, Emax, ngrid)
    f = [shoot(E, n, l)[0] for E in Es]
    out = []
    for i in range(len(Es) - 1):
        if f[i] * f[i + 1] < 0:
            out.append(brentq(lambda E: shoot(E, n, l)[0], Es[i], Es[i + 1], xtol=1e-12))
    return out

ok = True
print("  n     l   levels found in (-0.2, 0.9) M^2 [shooting]     formula 1-(n-1)^2/(2nr+2l+n-1)^2")
for n in [4.0, 3.0, 2.5, 2.0, 1.5]:
    for l in [0, 1]:
        got = levels(n, l, Emax=0.9)
        exp_ = [1 - (n - 1)**2 / (2 * k + 2 * l + n - 1)**2 for k in range(12)]
        exp_ = [e for e in exp_ if e < 0.9]
        good = len(got) == len(exp_) and np.allclose(got, exp_, atol=2e-7); ok &= good
        print(f" {n:4.1f}   {l}   {np.array2string(np.array(got), precision=7)}   {np.array2string(np.array(exp_), precision=7)}  {'OK' if good else 'FAIL'}")
print("\n 0 < n <= 1: only the zero mode below threshold")
for n in [1.0, 0.75, 0.5, 0.25, 0.1]:
    got0 = levels(n, 0, Emax=0.9); got1 = levels(n, 1, Emax=0.9)
    good = len(got0) == 1 and abs(got0[0]) < 1e-8 and len(got1) == 0; ok &= good
    print(f"  n={n:4.2f}: l=0 levels {np.array2string(np.array(got0), precision=10)}  l=1 levels {got1}  {'OK' if good else 'FAIL'}")
print("\n gap (first excited 0-form level, l=1,nr=0) = 4n/(n+1)^2 M^2:", [round(4 * n / (n + 1)**2, 4) for n in (2, 3, 4)])
print("\nALL OK" if ok else "\nFAILURE")
sys.exit(0 if ok else 1)

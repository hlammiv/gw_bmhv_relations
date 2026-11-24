"""F4: propagator of the local O(n)-invariant field at the defect centre (harmonic hedgehog), real n.

Claim: the R-handed 0-form field at x_hat=0 has  <q qbar>(p) = P (-i pslash) g(p^2),
   g(p^2) = <0|(Q^dag Q + p^2)^{-1}|0> = (w/pi)^{n/2} /(4w) * Beta(p^2/(4w), 1-n/2),
and no gamma5-commuting part.  g has poles at p^2 = -4wj (zero mode j=0 with residue -> 1 as n->0, towers
with residues (n/2)_j/j! = O(n)); 1/(p^2 g) is analytic for |p^2| < 4w(1-n/2).
Test (independent of the mode sum): integrate the radial ODE
   -R'' - (n-1)R'/r + (w^2 r^2 - n w + p^2) R = 0
inward from large r, match at r=0.3 to the two Frobenius series  R = A u_0(r) + B u_{2-n}(r), and use the
flux normalisation  g = A / (B (n-2) Omega_n),  Omega_n = 2 pi^{n/2}/Gamma(n/2)  (continued in n).
"""
import sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import gamma as G, beta as Beta

def series(n, w, p2, s, r, kmax=14):
    """Frobenius solution r^s sum_k a_k r^(2k) of the radial ODE (s=0 or s=2-n); returns value and derivative."""
    a = [1.0, 0.0]  # a_0, a_{-1} placeholder
    coef = [1.0]
    for k in range(1, kmax):
        e = s + 2 * k
        prev2 = coef[k - 2] if k >= 2 else 0.0
        coef.append(((p2 - n * w) * coef[k - 1] + w * w * prev2) / (e * (e + n - 2)))
    val = sum(c * r**(s + 2 * k) for k, c in enumerate(coef))
    der = sum(c * (s + 2 * k) * r**(s + 2 * k - 1) for k, c in enumerate(coef))
    return val, der

def g_ode(n, w, p2, rmin=0.3, rmax=9.0):
    rhs = lambda r, y: [y[1], -(n - 1) * y[1] / r + (w * w * r * r - n * w + p2) * y[0]]
    sol = solve_ivp(rhs, [rmax, rmin], [1e-30, -np.sqrt(w * w * rmax**2 + p2) * 1e-30], method='DOP853', rtol=1e-13, atol=1e-60)
    R, dR = sol.y[0, -1], sol.y[1, -1]
    u1, d1 = series(n, w, p2, 0.0, rmin); u2, d2 = series(n, w, p2, 2.0 - n, rmin)
    A, B = np.linalg.solve(np.array([[u1, u2], [d1, d2]]), [R, dR])
    Om = 2 * np.pi**(n / 2) / G(n / 2)
    return A / (B * (n - 2) * Om)

def g_beta(n, w, p2):
    x = p2 / (4 * w)
    return (w / np.pi)**(n / 2) / (4 * w) * G(x) * G(1 - n / 2) / G(x + 1 - n / 2)

ok = True
print("    n     w    p^2      g(ODE)         g(Beta formula)    rel.diff     p^2*g")
for n in [1.5, 1.0, 0.5, 0.25, 0.1, -0.25, -0.5]:
    for w, p2 in [(1.0, 0.3), (1.0, 2.0), (0.7, 5.0)]:
        a, bq = g_ode(n, w, p2), g_beta(n, w, p2)
        rel = abs(a / bq - 1); good = rel < 1e-7; ok &= good
        print(f"  {n:5.2f}  {w:.1f}  {p2:.1f}   {a:.9f}    {bq:.9f}     {rel:.1e}    {p2*bq:.6f} {'OK' if good else 'FAIL'}")
print("\n n -> 0: p^2 g -> 1 (a free Weyl propagator; the heavy residues are O(n))")
for n in [0.1, 0.01, 0.001]:
    print(f"   n={n}: p^2 g(p^2=2,w=1) - 1 = {2*g_beta(n,1.0,2.0)-1:+.6f}")
print("\nALL OK" if ok else "\nFAILURE")
sys.exit(0 if ok else 1)

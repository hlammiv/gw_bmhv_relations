"""F7: Shamir/orbifold-type version: free BMHV kinetic term (no mass at all) on a transverse ball r <= r0=1
with absolute boundary conditions (normal components of the form-valued field vanish: for n=1 this is
P_L psi = 0 at both ends of an interval, the S^1/Z_2 orbifold condition).

Claims tested, n real:
 1. singlet 0-forms (weight 1): eigenvalues of -R'' - (n-1)R'/r with R'(1)=0 are {0} + {j_{n/2,k}^2}:
    one zero mode (constant profile), gap j_{n/2,1}^2 / r0^2.
 2. singlet 1-forms g(r) dr with g(1)=0 (the L-handed partners): {j_{n/2,k}^2}, no zero mode.
 3. l=1 0-forms (weight n): lowest eigenvalue from d/dr[r^{1-n/2} J_{n/2}(k r)] = 0 at r=1.
Method: polynomial Galerkin in r with the weak form; all matrix elements are rational functions of n
(int_0^1 r^{n-1+p} dr = 1/(n+p)), which is the continuation in n.  Bessel zeros from mpmath (independent).
"""
import sys
import mpmath as mp
mp.mp.dps = 60

def gal(n, basis_pow, centrifugal, dirichlet=False, N=14):
    # basis r^p (p in basis_pow); for Dirichlet at r=1 use r^p (1-r^2)
    n = mp.mpf(n)
    def mom(p): return 1 / (n + p)                 # int_0^1 r^{n-1} r^p dr   (continued in n)
    terms = []
    for p in basis_pow[:N]:
        terms.append([(1, p)] if not dirichlet else [(1, p), (-1, p + 2)])
    S = mp.zeros(N); K = mp.zeros(N)
    for i, ti in enumerate(terms):
        for j, tj in enumerate(terms):
            s = k = mp.mpf(0)
            for ci, pi in ti:
                for cj, pj in tj:
                    s += ci * cj * mom(pi + pj)
                    if pi + pj - 2 + n != 0:
                        k += ci * cj * (pi * pj + centrifugal(n)) * mom(pi + pj - 2)
            S[i, j] = s; K[i, j] = k
    ev = mp.eig(mp.inverse(S) * K, left=False, right=False)
    return sorted([mp.re(e) for e in ev])

ok = True
print("   n      E0(0-form)   gap(0-form,l=0)  j_{n/2,1}^2    min E(1-form singlet)   l=1 lowest   root of Neumann cond.")
for n in [3, 2, 1, 0.5, 0.1, 0.01, -0.5]:
    e0 = gal(n, [2 * k for k in range(20)], lambda n: 0)
    e1 = gal(n, [2 * k + 1 for k in range(20)], lambda n: n - 1, dirichlet=True)
    eN = gal(n, [2 * k + 1 for k in range(20)], lambda n: n - 1)
    nu = mp.mpf(n) / 2
    j1 = mp.besseljzero(nu, 1)**2 if nu >= 0 else mp.findroot(lambda k: mp.besselj(nu, k), mp.sqrt(e0[1]))**2  # nu<0: root of J_nu located from the Galerkin value
    f = lambda k: mp.diff(lambda r: r**(1 - nu) * mp.besselj(nu, k * r), 1)
    kN = mp.findroot(f, mp.sqrt(eN[0]))**2
    good = abs(e0[0]) < 1e-20 and abs(e0[1] / j1 - 1) < 1e-8 and abs(e1[0] / j1 - 1) < 1e-8 and abs(eN[0] / kN - 1) < 1e-8
    ok &= bool(good)
    print(f"  {n:5.2f}   {float(e0[0]):+.1e}    {float(e0[1]):.8f}     {float(j1):.8f}     {float(e1[0]):.8f}          {float(eN[0]):.8f}   {float(kN):.8f}  {'OK' if good else 'FAIL'}")
print("\nALL OK" if ok else "\nFAILURE")
sys.exit(0 if ok else 1)

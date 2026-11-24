"""Track J3: position-space translation of the 4D kernels, checked on plane waves (numerical, random vectors).

(1) kernel  (1/2) a eps_{mu nu rho s}(p-q)_s A_nu(p) A_rho(q)   <->   c eps_{mu nu rho s} A_nu F_rho s,  c = -i a/2
(2) curvature of a current P_mu = c eps A F:  delta_eta L_zeta - delta_zeta L_eta = -3c G,
    G = int eps_{mu nu rho s} eta_mu zeta_nu F_rho s,  L_eta = int eta.P
(3) curvature kernel  int eta_nu(p) zeta_mu(k) A_rho(q) B eps_{mu nu rho s} q_s   <->   -(i B/2) G
(4) divergence: d_mu (eps A_nu F_rho s) = (1/2) eps F F ; B7 link: consistent anomaly kernel from j* equals Track J's
    K^{RR} odd part -(2i/3) eps_{mu nu rho s} p1_rho p2_s (sterile partner).
"""
import numpy as np, itertools
rng = np.random.default_rng(3)
eps = np.zeros((4,) * 4)
for perm in itertools.permutations(range(4)):
    eps[perm] = np.linalg.det(np.eye(4)[list(perm)])
ok = True
def rep(name, x, y):
    global ok
    good = abs(x - y) < 1e-12 * max(1, abs(y)); ok &= good
    print(f"[{'PASS' if good else 'FAIL'}] {name}: {x:.6g} vs {y:.6g}")

F = lambda k, a: 1j * (np.outer(k, a) - np.outer(a, k))       # F_{rho s} of a e^{ikx}
for trial in range(3):
    p, q = rng.normal(size=4), rng.normal(size=4); k = -p - q
    a, b, e, z = (rng.normal(size=4) + 1j * rng.normal(size=4) for _ in range(4))
    aa = rng.normal() + 1j * rng.normal()
    # (1): cross term of A = a e^{ipx} + b e^{iqx}, coefficient of e^{i(p+q)x}, contracted with a random vector w
    w = rng.normal(size=4)
    ker = 0.5 * aa * np.einsum('m,mnrs,n,r,s->', w, eps, a, b, p - q) * 2     # both orderings of the two legs
    c = -1j * aa / 2
    pos = c * (np.einsum('m,mnrs,n,rs->', w, eps, a, F(q, b)) + np.einsum('m,mnrs,n,rs->', w, eps, b, F(p, a)))
    rep("(1) kernel -> c eps A F with c = -i a/2", pos, ker)
    # (2): eta = e e^{ipx}, zeta = z e^{ikx}, A = a e^{iqx}; integral picks total momentum zero
    cc = rng.normal() + 1j * rng.normal()
    d_eta_L_zeta = cc * (np.einsum('m,mnrs,n,rs->', z, eps, e, F(q, a)) + np.einsum('m,mnrs,n,rs->', z, eps, a, F(p, e)))
    d_zeta_L_eta = cc * (np.einsum('m,mnrs,n,rs->', e, eps, z, F(q, a)) + np.einsum('m,mnrs,n,rs->', e, eps, a, F(k, z)))
    G = np.einsum('m,n,mnrs,rs->', e, z, eps, F(q, a))
    rep("(2) curl(c eps A F) = -3c G", d_eta_L_zeta - d_zeta_L_eta, -3 * cc * G)
    # (3)
    B = rng.normal() + 1j * rng.normal()
    kerC = B * np.einsum('n,m,r,mnrs,s->', e, z, a, eps, q)
    rep("(3) curvature kernel B eps q -> -(i B/2) G", kerC, -1j * B / 2 * G)
    # (4) divergence of eps A F for A = a e^{ipx} + b e^{iqx}: cross term, i (p+q)_mu P_mu vs (1/2) eps F F cross term
    divP = 1j * np.einsum('m,mnrs,n,rs->', p + q, eps, a, F(q, b)) + 1j * np.einsum('m,mnrs,n,rs->', p + q, eps, b, F(p, a))
    FF = 0.5 * 2 * np.einsum('mnrs,mn,rs->', eps, F(p, a), F(q, b))
    rep("(4a) d.(eps A F) = (1/2) eps F F", divP, FF)

# (4b) B7 link.  From j3_4d.out: a = -(4/3)(yR^3 - yL^3).  Consistent anomaly G_cons = -(1/2) d.j*_odd (since G_cov = 3 G_cons)
# Delta[alpha] = int alpha d.j ;  per unit sterile partner the odd kernel multiplying alpha(-p-q) A_nu(p) A_rho(q):
avals = -4 / 3
for trial in range(2):
    p, q = rng.normal(size=4), rng.normal(size=4); a, b = rng.normal(size=4), rng.normal(size=4)
    # d.j*(P) with j*_mu = (1/2) K A A, both orderings -> K contracted with a,b once each ordering
    dj = 1j * np.einsum('m,mnrs,n,r,s->', p + q, eps, a, b, p - q) * avals * 0.5 * 2
    Gcons = -0.5 * dj
    # Track J: Delta^(2) = int alpha K^{RR}_{mu nu}(p1,p2) A_mu(p1) A_nu(p2), odd part -(2i/3) eps_{mu nu rho s} p1_rho p2_s,
    # ordered kernel, integrated over p1,p2 -> cross term of a e^{ipx} + b e^{iqx} counts both orderings
    trJ = (-2j / 3) * (np.einsum('mnrs,m,n,r,s->', eps, a, b, p, q) + np.einsum('mnrs,m,n,r,s->', eps, b, a, q, p))
    rep("(4b) consistent anomaly from j* (mode formula) = Track J kernel K^{RR}_odd", Gcons, trJ)
print("ALL PASS" if ok else "SOME FAILED")

"""refF5/f3: independent Feynman-gauge evaluation of D~_F(n) = Lambda_F(n; kk) - e^{-kk/2} Lambda_F(n; 0).

Written from scratch: own 4D algebra, own quadrature (rho x simplex, Duffy map), transverse factors from the tex
(verified against explicit matrices in f2).  Units i e^2 (4pi)^(-2-n/2):
  Lambda_F = - int ds dt1 dt2 rho^-2 e^-Delta sig^(-n/2) [ 2 <qs g qs'> T_gg00 - 2 g T_gg11 - <qs' g qs> T_cc00 + g T_cc11 ]
  q = p - l, q' = p' - l, l = l0 + y, l0 = (t1 p + t2 p')/rho, <y y> = 1/(2 rho):
  <qs g qs'> = Q1s g Q2s - g/rho,  Q1 = p - l0, Q2 = p' - l0.
Projection on 6 structures (gamma^mu, p^mu ps, p^mu p's, p'^mu ps, p'^mu p's, p's gamma^mu ps), residual printed.
"""
import numpy as np, time

def gammas():
    s0 = np.eye(2, dtype=complex); sx = np.array([[0, 1], [1, 0]], complex)
    sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1., -1.]).astype(complex); Z = np.zeros((2, 2), complex)
    return [np.block([[Z, -1j * s], [1j * s, Z]]) for s in (sx, sy, sz)] + [np.block([[Z, s0], [s0, Z]])]
G = gammas()
def sl(v): return sum(v[m] * G[m] for m in range(4))

def kin(p2, pp2, pdp):
    p = np.array([0, 0, 0, np.sqrt(p2)]); a = pdp / np.sqrt(p2); b = np.sqrt(pp2 - a * a)
    return p, np.array([0, b * 0.6, b * 0.8, a])

def T_factors(n, w, kk, s, t1, t2):
    u1, u2 = np.exp(-2 * w * t1), np.exp(-2 * w * t2)
    e1, e2 = -np.expm1(-2 * w * t1), -np.expm1(-2 * w * t2)
    d = e2 - e1                                   # = u1 - u2, stable
    sig = s + (-np.expm1(-2 * w * (t1 + t2))) / (2 * w)
    X = np.exp(-kk / 2 + kk * d**2 / (8 * w * sig))
    gg00 = X
    gg11 = X * (n * u1 * u2 / (2 * sig) + kk * u1 * u2 * d**2 / (8 * w * sig**2))
    cc00 = -n * u1 * u2 * X
    cc11 = X * (-2 * n * w * u1 * u2 - n**2 * u1**2 * u2**2 / (2 * sig) + 2 * w * kk * u1 * u2
                - kk * u1 * u2 * d**2 / (2 * sig) - n * kk * u1**2 * u2**2 * d**2 / (8 * w * sig**2))
    return sig, (gg00, gg11, cc00, cc11)

def basis(p, pp):
    P, PP = sl(p), sl(pp)
    return [[G[m] for m in range(4)], [p[m] * P for m in range(4)], [p[m] * PP for m in range(4)],
            [pp[m] * P for m in range(4)], [pp[m] * PP for m in range(4)], [PP @ G[m] @ P for m in range(4)]]

def dtilde(kv, w, kk, n, nr=96, nx=24, lr=(-14, 9), subtract=True):
    p, pp = kin(*kv); k2 = (pp - p) @ (pp - p)
    # rho grid: Gauss-Legendre panels in ln rho
    xg, wg = np.polynomial.legendre.leggauss(12)
    edges = np.linspace(lr[0] * np.log(10), lr[1] * np.log(10), nr // 12 + 1)
    V = np.concatenate([(b - a) / 2 * xg + (a + b) / 2 for a, b in zip(edges[:-1], edges[1:])])
    WV = np.concatenate([(b - a) / 2 * wg for a, b in zip(edges[:-1], edges[1:])])
    rho = np.exp(V); wr = WV * rho
    # simplex (xs, x1, x2): Duffy  x1 = A (1-B), x2 = A B, xs = 1 - A, jac = A
    xa, wa = np.polynomial.legendre.leggauss(nx); A = (xa + 1) / 2; WA = wa / 2
    AA, BB = np.meshgrid(A, A, indexing='ij'); JW = np.outer(WA, WA) * AA
    X1 = AA * (1 - BB); X2 = AA * BB; XS = 1 - AA
    res = [np.zeros((4, 4), complex) for _ in range(4)]
    # accumulate scalar integrals multiplying matrix structures:
    #   I_ab : coefficient multiplying (alpha^i beta^j) monomials in Q1 Q2 products; simpler to do mu-matrices directly
    P, PP = sl(p), sl(pp)
    for ir, r in enumerate(rho):
        s = XS * r; t1 = X1 * r; t2 = X2 * r
        Delta = (s * t1 * (p @ p) + s * t2 * (pp @ pp) + t1 * t2 * k2) / r
        sig, T = T_factors(n, w, kk, s, t1, t2)
        if subtract:
            _, T0 = T_factors(n, w, 0.0, s, t1, t2)
            T = [Ti - np.exp(-kk / 2) * T0i for Ti, T0i in zip(T, T0)]
        base = -wr[ir] * r**2 * JW * r**-2 * np.exp(-Delta) * sig**(-n / 2)
        # Q1 = p - l0 = (1 - x1) p - x2 p' ; Q2 = p' - l0 = -x1 p + (1 - x2) p'
        # Q1s g Q2s = sum of c_ij Ps/PPs g Ps/PPs with scalar coefficients
        cA = base * 2 * T[0]; cB = base * (-T[2]); cG = base * (-2 * T[1] + T[3] - 2 * T[0] / r + T[2] / r)
        a1, b1 = 1 - X1, -X2; a2, b2 = -X1, 1 - X2
        # 2 Q1s g Q2s T_gg00:  (a1 P + b1 PP) g (a2 P + b2 PP)
        # - Q2s g Q1s T_cc00:  (a2 P + b2 PP) g (a1 P + b1 PP)
        S = {}
        S['PgP'] = np.sum(cA * a1 * a2 + cB * a2 * a1); S['PgPP'] = np.sum(cA * a1 * b2 + cB * a2 * b1)
        S['PPgP'] = np.sum(cA * b1 * a2 + cB * b2 * a1); S['PPgPP'] = np.sum(cA * b1 * b2 + cB * b2 * b1)
        S['g'] = np.sum(cG)
        for m in range(4):
            res[m] += (S['g'] * G[m] + S['PgP'] * P @ G[m] @ P + S['PgPP'] * P @ G[m] @ PP
                       + S['PPgP'] * PP @ G[m] @ P + S['PPgPP'] * PP @ G[m] @ PP)
    B = basis(p, pp)
    Amat = np.array([np.concatenate([b[m].ravel() for m in range(4)]) for b in B]).T
    v = np.concatenate([res[m].ravel() for m in range(4)])
    c, *_ = np.linalg.lstsq(Amat, v, rcond=None)
    return c.real, np.max(np.abs(Amat @ c - v)), np.max(np.abs(c.imag))

def fmt(c): return '[' + ' '.join(f'{x:+.6f}' for x in c) + ']'
ok = True
def check(name, good):
    global ok
    ok &= bool(good); print(f"   {name}: {'OK' if good else 'FAIL'}", flush=True)

print("(1) reproduce the author's D~_F at kin (1,1.3,0.8), w = 1, kk = 1")
AUTH = {0.0: [-0.376656, +0.012579, -0.027170, -0.027170, +0.011968, +0.010822],
        -0.1: [-0.367489, +0.012319, -0.027073, -0.027073, +0.011694, +0.010967],
        0.1: [-0.388042, +0.012864, -0.027316, -0.027316, +0.012266, +0.010690]}
for n, ref in AUTH.items():
    c, rs, im = dtilde((1.0, 1.3, 0.8), 1.0, 1.0, n, nr=240, nx=56, lr=(-18, 16))
    c2, _, _ = dtilde((1.0, 1.3, 0.8), 1.0, 1.0, n, nr=360, nx=72, lr=(-24, 22))
    print(f"   n={n:+.1f}: mine {fmt(c)}  (finer grid dev {np.max(np.abs(c-c2)):.1e}, proj resid {rs:.1e})")
    print(f"           author {fmt(ref)}")
    check("agrees with author to 1e-5 (simplex-edge convergence of my Duffy grid is ~5e-6 at n != 0)", np.max(np.abs(c2 - np.array(ref))) < 1e-5)

print("\n(2) new kinematic point (p^2,p'^2,p.p') = (0.7,1.6,-0.2), omega = 0.2 and 2.5: D~_F(0)/kk as kk -> 0")
for w in (0.2, 2.5):
    rows = []
    for kk in (0.005, 0.02, 0.08, 1.0, 4.0, 12.0):
        c, rs, im = dtilde((0.7, 1.6, -0.2), w, kk, 0.0)
        rows.append((kk, c))
        print(f"   w={w} kk={kk:6.3f}: D~_F(0)/kk = {fmt(c/kk)}   |D~_F(0)| e^(kk/2) = {np.max(np.abs(c))*np.exp(kk/2):.4f}")
    r0, r1 = rows[0][1] / rows[0][0], rows[1][1] / rows[1][0]
    # linear-in-kk extrapolation of the ratio should be smooth: ratio(0.005) - ratio(0.02) ~ 0.015 * slope
    r2 = rows[2][1] / rows[2][0]
    lin = np.max(np.abs((r0 - r1) / 0.015 - (r1 - r2) / 0.06))
    check(f"D~_F(0) = kk * (c0 + c1 kk + ...): ratio smooth (2nd diff {lin:.1e} relative to |c0| {np.max(np.abs(r0)):.2f})",
          lin < 0.05 * max(1, np.max(np.abs(r0))))
print("\n(3) n-continuity of D~_F at the new point (w = 2.5, kk = 1)")
vals = [dtilde((0.7, 1.6, -0.2), 2.5, 1.0, n)[0] for n in (-0.2, -0.1, 0.0, 0.1, 0.2)]
d2 = np.max(np.abs(vals[1] - 2 * vals[2] + vals[3])); d1 = np.max(np.abs(vals[3] - vals[1]))
print(f"   n = -0.2..0.2 gamma^mu coeff: {[round(v[0], 6) for v in vals]};  2nd diff {d2:.1e}, 1st diff {d1:.1e}")
check("no pole in D~_F (smooth through n = 0)", d2 < 0.2 * d1 + 1e-6)
print("\nALL OK" if ok else "\nSOME FAILED")
raise SystemExit(0 if ok else 1)

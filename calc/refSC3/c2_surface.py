"""Referee SC3, item C2: the Ward-contracted local term of the 4D box under symmetric (spherical cutoff) integration
is a pure surface term, hence m- and p-independent (any kinematics, not only collinear).  Derivation in the report:
 Gamma4(p1,a,a,a) = i sum_{tau in S3} int [T1(tau) - T2(rot tau)],  T1(tau)(l) = T2(rot tau)(l + p_{tau1}),
 int_{|l|<L}[g(l+s) - g(l)] -> s.V,  V_mu = (2 pi^2/pi^2) <n_mu g3(n)>,  g3 = tr[a S0 a S0 a S0], S0 = -i nslash,
 sum over tau of p_{tau1} = 2(p2+p3+p4) = -2 p1   =>  Gamma4 = -2 i p1.V,  D = Gamma4/(3 p1.a a^2),  c = D/8.
Numerics here: exact angular quadrature on S^3 of the leading term, and the constant-field convention check."""
import numpy as np
s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.array([[1, 0], [0, -1]], complex)
Z = np.zeros((2, 2)); I2 = np.eye(2)
G = [np.block([[Z, -1j * s], [1j * s, Z]]) for s in (s1, s2, s3)] + [np.block([[Z, I2], [I2, Z]])]
for i in range(4):
    for j in range(4):
        assert np.allclose(G[i] @ G[j] + G[j] @ G[i], 2 * (i == j) * np.eye(4))
sl = lambda v: sum(v[i] * G[i] for i in range(4))

# quadrature on S^3
x, w = np.polynomial.legendre.leggauss(24)
chi = np.pi * (x + 1) / 2; wchi = w * np.pi / 2 * np.sin(chi)**2
ct, wct = np.polynomial.legendre.leggauss(24)
nph = 48; phi = 2 * np.pi * np.arange(nph) / nph; wph = np.full(nph, 2 * np.pi / nph)
pts, wts = [], []
for a_, wa in zip(chi, wchi):
    for c_, wc in zip(ct, wct):
        st = np.sqrt(1 - c_**2)
        for f_, wf in zip(phi, wph):
            pts.append([np.sin(a_) * st * np.cos(f_), np.sin(a_) * st * np.sin(f_), np.sin(a_) * c_, np.cos(a_)])
            wts.append(wa * wc * wf)
pts = np.array(pts); wts = np.array(wts)
print("S^3 area:", wts.sum(), " 2 pi^2 =", 2 * np.pi**2)
avg = lambda f: sum(wi * f(n) for n, wi in zip(pts, wts)) / wts.sum()

a = np.array([0.3, -0.5, 0.2, 0.7]); a2 = a @ a
# (1) convention: S = 1/(i lslash + m); constant field -1/4 tr[(S a)^4] averaged vs -m^4 a^4/(l^2+m^2)^4
for L, m in ((0.7, 1.0), (2.0, 0.5)):
    def f(n):
        S = np.linalg.inv(1j * sl(L * n) + m * np.eye(4)); X = S @ sl(a)
        return -0.25 * np.trace(X @ X @ X @ X)
    print("constant field |l|=%.1f m=%.1f: %.12f  closed form %.12f" % (L, m, avg(f).real, -m**4 * a2**2 / (L**2 + m**2)**4))
# (2) leading triangle term and its first moment
def g3(n):
    S0 = np.linalg.inv(1j * sl(n)); A = sl(a)
    return np.trace(A @ S0 @ A @ S0 @ A @ S0)
V = np.array([2 * avg(lambda n, mu=mu: n[mu] * g3(n)) for mu in range(4)])
print("V_mu / (a^2 a_mu) =", V / (a2 * a), "  (analytic: -2i)")
for p1 in (np.array([1.0, 0.7, -0.4, -1.3]), np.array([0.2, -1.1, 0.5, 0.3])):
    Gam = -2j * (p1 @ V)
    D = Gam / (3 * (p1 @ a) * a2)
    print("p1 =", p1, " D =", D, " c = D/8 =", D / 8)

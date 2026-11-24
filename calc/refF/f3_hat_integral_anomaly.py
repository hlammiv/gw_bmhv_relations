"""Referee F, script 3: the khat integral of the 4D two-point function, scale dependence, and the Jacobian.
Run: python3 f3_hat_integral_anomaly.py
(A) I(a) = (1/Gamma(a)) int_0^inf dt t^(a-1) F(t),  F = P(t) - P(m+^2)/2 - P(m-^2)/2   (transverse part, Track C units)
    with my own closed form for P;  claim: I = 1/(2a) + (1/2)(5/3 - ln p^2 lam^2) + gamma_E/2.
    Dimensional analysis: [lam] = mass^-2, [t] = mass^2, so the measure needs mu_DR^(-2a) and the log is
    ln(p^2 lam^2 mu_DR^2): the result DOES depend on c, mu through an ordinary renormalisation scale 1/(lam mu_DR).
(B) the longitudinal piece found in f2, (1/Gamma(a)) int dt t^(a-1) * const/(lam^2 t): no convergence strip.
(C) 4D Jacobian: A(a) = (1/Gamma(a)) int dt t^(a-1) [h(m+^2) - h(m-^2)]/sqrt(4g+1) with h from its Feynman-parameter
    definition (not the closed form of c07); limit a->0+; and the NON-uniformity at Q^2 -> 0.
(D) 2D Jacobian rebuilt from Pauli-Villars pieces: operator identity in a matrix model + my own 2D quadrature of the
    mass-term bubble; coefficient e/pi.
"""
import mpmath as mp, numpy as np
mp.mp.dps = 34

# ---------------------------------------------------------------- (A)
def P(p2, m2):
    r = m2/p2
    if r > mp.mpf(10)**5:      # large-mass series (the closed form cancels catastrophically)
        return -mp.log(m2) - 6*(1/(30*r) - 1/(280*r**2) + 1/(1890*r**3) - 1/(11088*r**4))
    b = mp.sqrt(1 + 4*r)
    return -mp.log(m2) - 6*(-mp.mpf(5)/18 + 2*r/3 + b*(1 - 2*r)/6*mp.log((b + 1)**2/(4*r)))
chk = -6*mp.quad(lambda x: x*(1 - x)*mp.log(mp.mpf('0.37') + x*(1 - x)*mp.mpf('1.9')), [0, 1])
assert abs(P(mp.mpf('1.9'), mp.mpf('0.37')) - chk) < mp.mpf(10)**-25
def masses(t, lam):
    g = lam**2*t**2; s = mp.sqrt(4*g + 1); wp = (2*g + 1 + s)/(2*g)
    return t*wp, t/wp, s
def F(t, p2, lam):
    mp2, mm2, _ = masses(t, lam)
    return P(p2, t) - P(p2, mp2)/2 - P(p2, mm2)/2
def hat(f, a, c_log, c0, T):
    """(1/Gamma(a)) int_0^inf t^(a-1) f; small-t asymptote c_log ln t + c0 integrated analytically on (0,T)."""
    ana = T**a*(c_log*(mp.log(T)/a - 1/a**2) + c0/a)
    u0 = mp.log(T)
    lo = mp.quad(lambda u: mp.exp(a*u)*(f(mp.exp(u)) - c_log*u - c0), mp.linspace(u0 - 120, u0, 25))
    hi = mp.quad(lambda u: mp.exp(a*u)*f(mp.exp(u)), mp.linspace(u0, u0 + 60, 25))
    return (ana + lo + hi)/mp.gamma(a)
def extrap(vals):
    tot = 0
    for i, (ai, vi) in enumerate(vals):
        w = 1
        for j, (aj, _) in enumerate(vals):
            if j != i: w *= (0 - aj)/(ai - aj)
        tot += w*vi
    return tot
print("(A) transverse part, khat integral")
res = {}
for (p2, lam) in ((mp.mpf(1), mp.mpf(1)), (mp.mpf('2.5'), mp.mpf('0.3')), (mp.mpf(1), mp.mpf(10))):
    C0 = (mp.mpf(5)/3 - mp.log(p2))/2 - mp.log(lam**2)/2
    vals = [(a, hat(lambda t: F(t, p2, lam), a, -mp.mpf(1)/2, C0, 1/(100*lam)) - 1/(2*a)) for a in (mp.mpf('0.02'), mp.mpf('0.01'), mp.mpf('0.005'))]
    ext = extrap(vals); res[(p2, lam)] = ext
    print(f"   p2={p2} lam={lam}:  I - 1/(2a) at a=.02,.01,.005: {[mp.nstr(v, 9) for _, v in vals]}  -> a=0: {mp.nstr(ext, 9)};  (5/3 - ln p2 lam^2)/2 + gamma/2 = {mp.nstr(C0 + mp.euler/2, 9)}")
    assert abs(ext - C0 - mp.euler/2) < 1e-4
d = res[(mp.mpf(1), mp.mpf(10))] - res[(mp.mpf(1), mp.mpf(1))]
print(f"   lam: 1 -> 10 at fixed p2 changes the finite part by {mp.nstr(d, 8)}  = -ln(10) = {mp.nstr(-mp.log(10), 8)}:  NOT independent of c/mu^2.")
print("   Pole: +1/(2a), integral convergent for 0 < a < 3 (d > 4).  Origin: F ~ -(1/2) ln(lam^2 t) at t -> 0 is the logarithm")
print("   ln M_PV^2 of the heavy ghost, M_PV^2 = 1/(lam^2 t); the khat measure converts ln M_PV^2 into 1/a.  Both 1/(2a)|_{a>0}")
print("   and the usual 1/(2 eps)|_{eps>0} are +infinity: same physical sign, opposite residue as a function of d.")
t = mp.mpf('1e-3'); lam = mp.mpf(1)
mp2, mm2, _ = masses(t, lam)
print(f"   positivity at fixed t={t}, lam=1: light ghost m-^2 = {mp.nstr(mm2, 3)} << t.  For m-^2 << p^2 << t the running is")
for p2 in (mp.mpf('1e-6'), mp.mpf('1e-5')):
    dlog = (F(t, p2*mp.mpf('1.01'), lam) - F(t, p2, lam))/mp.log(mp.mpf('1.01'))
    print(f"      dF/dln p^2 at p^2={mp.nstr(p2, 3)}: {mp.nstr(dlog, 5)}   (a Weyl fermion gives -1/2; here the sign is that of a ghost: +1/2)")

# ---------------------------------------------------------------- (B)
print("(B) longitudinal (photon-mass) piece: const * (1/Gamma(a)) int dt t^(a-2)/lam^2")
for a in (mp.mpf('0.3'), mp.mpf('1.5')):
    lo = "diverges at t->0" if a <= 1 else "converges at t->0"; hi = "diverges at t->inf" if a >= 1 else "converges at t->inf"
    print(f"   a={a}: {lo}; {hi}")
print("   no strip of convergence: zero only by the scaleless-integral rule.  In the strip 0<a<1 where (A) is evaluated")
print("   it is a power divergence ~ M_PV^2 at t -> 0 (the quadratically divergent photon mass of a PV regulator that")
print("   satisfies sum c_i = 0 but not sum c_i M_i^2 = 0).")

# ---------------------------------------------------------------- (C)
print("(C) 4D Jacobian")
def h_def(Q2, m2):      # 2 m^2 int_0^1 dx int_0^{1-x} dy 1/(m^2 + x y Q^2)  (mass-term triangle, on-shell photons, Euclidean Q^2)
    return 2*m2*mp.quad(lambda x: mp.log(1 + x*(1 - x)*Q2/m2)/(x*Q2), [0, 1])
def h_c07(Q2, m2):
    r = m2/Q2; b = mp.sqrt(1 + 4*r); return r*mp.log((b + 1)**2/(4*r))**2
for (Q2, m2) in ((mp.mpf('1.7'), mp.mpf('0.2')), (mp.mpf('1.7'), mp.mpf(30)), (mp.mpf('0.01'), mp.mpf('0.2'))):
    print(f"   h from Feynman parameters {mp.nstr(h_def(Q2, m2), 12)}  vs closed form used in c07 {mp.nstr(h_c07(Q2, m2), 12)}")
    assert abs(h_def(Q2, m2) - h_c07(Q2, m2)) < mp.mpf(10)**-12
def hfast(Q2, m2):
    r = m2/Q2
    if r > mp.mpf(10)**8: return 1 - 1/(12*r) + 1/(90*r**2)
    return h_c07(Q2, m2)
def fJ(t, Q2, lam):
    mp2, mm2, s = masses(t, lam)
    return (hfast(Q2, mp2) - hfast(Q2, mm2))/s
for lam in (mp.mpf(1), mp.mpf('0.1')):
    Q2 = mp.mpf('1.7')
    vals = [(a, hat(lambda t: fJ(t, Q2, lam), a, mp.mpf(0), mp.mpf(1), 1/(100*lam))) for a in (mp.mpf('0.02'), mp.mpf('0.01'), mp.mpf('0.005'))]
    print(f"   lam={lam}, Q2=1.7: A(a) = {[mp.nstr(v, 8) for _, v in vals]} -> {mp.nstr(extrap(vals), 8)}  (claimed 1)")
    assert abs(extrap(vals) - 1) < 1e-4
print("   non-uniformity: integrand [h(m+)-h(m-)]/s at fixed t (lam=1) as Q^2 -> 0   (crossover at Q^2 ~ m-^2 = lam^2 t^3)")
for t in (mp.mpf('1e-2'), mp.mpf('1e-4')):
    row = [mp.nstr(fJ(t, Q2, mp.mpf(1)), 4) for Q2 in (mp.mpf(1), mp.mpf('1e-4'), mp.mpf('1e-8'), mp.mpf('1e-12'), mp.mpf('1e-16'), mp.mpf('1e-20'))]
    print(f"      t={mp.nstr(t, 2)}: Q^2 = 1, 1e-4, 1e-8, 1e-12, 1e-16, 1e-20 -> {row}")
print("   At Q^2 = 0 the integrand is identically 0 for every t > 0 (h = 1 for both ghosts): the space integral of the")
print("   density vanishes at every khat (f1: index(D') = 0).  The light ghost carries a compensating anomaly of range 1/m-.")

# ---------------------------------------------------------------- (D)
print("(D) 2D Jacobian from Pauli-Villars pieces")
sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.diag([1., -1.]).astype(complex); I2 = np.eye(2)
# (D1) operator identity, matrix model:  Tr[g5 R D'] = 2 Tr g5 - (2/s) Tr g5 [M2^2/(Lam+M2^2) - M1^2/(Lam+M1^2)],  Lam = -Dq^2
rng = np.random.default_rng(2); N = 8
b = rng.normal(size=(N, N)) + 1j*rng.normal(size=(N, N))
# make it g5-odd but with a g5-ODD-weighted spectrum: add a "field-strength"-like g5-even hermitian piece to Lam via non-normal Dq
c = rng.normal(size=(N, N)) + 1j*rng.normal(size=(N, N))
Dq0 = np.block([[np.zeros((N, N)), b], [c, np.zeros((N, N))]])                 # generic g5-odd (chiral-type), Lam_{++} = -b c, Lam_{--} = -c b
g50 = np.diag([1.]*N + [-1.]*N); Dq = np.kron(Dq0, sz); g5 = np.kron(g50, I2); gh = np.kron(np.eye(2*N), sx); one = np.eye(4*N)
m_, rho_ = 0.6, 0.9; s_ = np.sqrt(1 + 4*rho_**2*m_**4); M1 = (s_ - 1)/(2*rho_*m_); M2 = (s_ + 1)/(2*rho_*m_)
Dp = np.linalg.inv(Dq@np.linalg.inv(Dq@Dq - m_**2*one) + 1j*rho_*m_*gh); R = 2j*rho_*m_*gh
al = np.kron(np.diag(rng.normal(size=2*N)), I2)                                 # local weight alpha
Lam = -Dq@Dq
# with a weight alpha that does not commute with Lam the identity holds for alpha-weighted traces as well
lhs = np.trace(al@g5@R@Dp); rhs = 2*np.trace(al@g5) - (2/s_)*np.trace(al@g5@(M2**2*np.linalg.inv(Lam + M2**2*one) - M1**2*np.linalg.inv(Lam + M1**2*one)))
print(f"   (D1) Tr[alpha g5 R D'] - {{2 Tr[alpha g5] - (2/s) Tr alpha g5 [PV(M2) - PV(M1)]}} = {abs(lhs - rhs):.1e}")
assert abs(lhs - rhs) < 1e-9
# (D2) PV mass-term bubble in 2D by quadrature:  K(M) = int d^2k/(2pi)^2 (1/2)tr[g5 (i M ghat) S_M(k) g^2 S_M(k+q)],  q = (Q,0)
G1, G2, GH = np.kron(sx, I2), np.kron(sy, I2), np.kron(sz, sx); G5 = np.kron(sz, I2)
def Kbub(M, Q):
    x, w = np.polynomial.legendre.leggauss(48); x = (x + 1)/2; w = w/2
    sc = max(M, Q); edges = [0.0] + [sc*2.0**k for k in range(-4, 14)]
    r = np.concatenate([a + (b_ - a)*x for a, b_ in zip(edges[:-1], edges[1:])]); wr = np.concatenate([(b_ - a)*w for a, b_ in zip(edges[:-1], edges[1:])])
    nth = 96; th = 2*np.pi*(np.arange(nth) + 0.5)/nth
    Rg, Tg = np.meshgrid(r, th, indexing='ij'); W = ((wr*r)[:, None]*np.ones_like(Tg)*(2*np.pi/nth)/(2*np.pi)**2).ravel()
    k1 = (Rg*np.cos(Tg)).ravel() - Q/2; k2 = (Rg*np.sin(Tg)).ravel()
    S = lambda a1, a2: -1j*(a1[:, None, None]*G1[None] + a2[:, None, None]*G2[None] + M*GH[None])/(a1*a1 + a2*a2 + M*M)[:, None, None]
    X = (G5@(1j*M*GH))[None]@S(k1, k2)@G2[None]@S(k1 + Q, k2)
    return np.sum(W*np.trace(X, axis1=1, axis2=2)/2)
def h2(M, Q2):
    x, w = np.polynomial.legendre.leggauss(300); x = (x + 1)/2; w = w/2
    return np.sum(w*M*M/(M*M + x*(1 - x)*Q2))
Q = 0.8
ratios = [Kbub(M, Q)/(Q*h2(M, Q*Q)) for M in (0.05, 0.5, 3.0, 40.0)]
print(f"   (D2) K(M)/[Q h(M)] for M = 0.05, 0.5, 3, 40: {[f'{z:.8f}' for z in ratios]}   (|.| = 1/(2 pi) = {1/(2*np.pi):.8f})")
assert max(abs(abs(z) - 1/(2*np.pi)) for z in ratios) < 1e-6
print("        => (1/2)tr g5 M^2/(Lam+M^2) |_{O(A)} = (e/2pi) F12 h(M) up to the convention sign, h = int_0^1 dx M^2/(M^2+x(1-x)q^2)")
print("   (D3) assembled 2D density / [(e/pi) F12]:  [h(M2) - h(M1)]/s   (q^2 = 1, rho = 1 and rho = 0.05)")
for rho in (1.0, 0.05):
    row = []
    for m in (1e-4, 1e-2, 1.0, 1e2, 1e4):
        s = np.sqrt(1 + 4*rho**2*m**4); a1 = (s - 1)/(2*rho*m); a2 = (s + 1)/(2*rho*m)
        row.append((h2(a2, 1.0) - h2(a1, 1.0))/s)
    print(f"        rho={rho}: m = 1e-4, 1e-2, 1, 1e2, 1e4 -> {[f'{v:.6f}' for v in row]}")
print("        g(0+) = 1, g(inf) = 0 for every rho: coefficient e/pi, independent of c and mu.  CONFIRMED (q != 0).")
print("        At q = 0: h(M) = 1 for all M > 0, integrand 0 for every m (same non-uniformity as in 4D).")

"""Track E, script 3: the species sum rule in 2D for lattice Dirac operators D(p) = i gamma.v(p) + W(p).

Breaking operator of the naive axial rotation: X = psibar g5 (W psi) + (psibar W) g5 psi  (vertex g5 [W(p)+W(p+q)]).
T_nu(q) = - int_BZ d^2p/(2pi)^2 tr[ g5 (W(p)+W(p+q)) S(p) V_nu(p+q/2) S(p+q) ],  V_nu = d D / d p_nu
(the midpoint vertex is exact for nearest-neighbour hopping and correct to the order in q needed otherwise;
 the one-photon contact term of X is proportional to tr[g5 S] = 0).

Claim checked:   T_nu(q) -> (i/pi) eps_{nu lam} q_lam * c ,   c = - sum_{zeros z of v with W(z) != 0} chi_z      (q << masses)
                 chi_z = sign det (d v / d p)(z)   and, by Poincare-Hopf on the torus,  sum_{all zeros} chi_z = 0,
                 so  c = + sum_{massless zeros} chi_z .
Same conventions as script e2, where one continuum massive fermion (chi=+1) gave c = -1.
Also:  c = -2 N_sgn,  N_sgn = (1/4pi) int d^2p sgn(W) n.(d1 n x d2 n),  n = (v1, v2, W)/|(v, W)|   (hemisphere-covering number).
"""
import numpy as np

def mul(a, b):
    """product of 2x2 matrices stored as (a0, a1, a2, a3) = a0 + a.sigma"""
    a0, a1, a2, a3 = a; b0, b1, b2, b3 = b
    return (a0 * b0 + a1 * b1 + a2 * b2 + a3 * b3,
            a0 * b1 + b0 * a1 + 1j * (a2 * b3 - a3 * b2),
            a0 * b2 + b0 * a2 + 1j * (a3 * b1 - a1 * b3),
            a0 * b3 + b0 * a3 + 1j * (a1 * b2 - a2 * b1))

class Op:
    """D = i sigma_mu v_mu + W with v_mu = f(p_mu), W = m + sum_mu w(p_mu)."""
    def __init__(self, f, df, w, dw, m=0.0, name=""):
        self.f, self.df, self.w, self.dw, self.m, self.name = f, df, w, dw, m, name
    def vW(self, p1, p2):
        return self.f(p1), self.f(p2), self.m + self.w(p1) + self.w(p2)
    def S(self, p1, p2):
        v1, v2, W = self.vW(p1, p2); n = v1**2 + v2**2 + W**2
        return (W / n, -1j * v1 / n, -1j * v2 / n, 0 * v1)
    def V(self, nu, p1, p2):
        pn = p1 if nu == 0 else p2
        z = np.zeros_like(p1, dtype=complex)
        comp = [self.dw(pn) + z, z, z, z]
        comp[1 + nu] = 1j * self.df(pn) + z
        return tuple(comp)

def T(op, q, N):
    n = (np.arange(N) + 0.5) * 2 * np.pi / N - np.pi
    p1, p2 = np.meshgrid(n, n, indexing='ij')
    out = []
    for nu in range(2):
        Wsum = op.vW(p1, p2)[2] + op.vW(p1 + q[0], p2 + q[1])[2]
        prod = mul(mul(op.S(p1, p2), op.V(nu, p1 + q[0] / 2, p2 + q[1] / 2)), op.S(p1 + q[0], p2 + q[1]))
        out.append(-np.sum(Wsum * 2 * prod[3]) / N**2)       # tr[sigma3 M] = 2 M_3 ; int d^2p/(2pi)^2 = (1/N^2) sum
    return np.array(out)

def coeff(op, kq, N):
    """c from T_nu = (i/pi) eps_{nu lam} q_lam c, averaged over the two axis directions; also the 'wrong' components."""
    q = 2 * np.pi * kq / N
    Ta = T(op, np.array([q, 0.0]), N); Tb = T(op, np.array([0.0, q]), N)
    # eps_{01} = +1: q along 0 -> T_1 = (i/pi)(-q) c ;  q along 1 -> T_0 = (i/pi) q c
    c = 0.5 * ((Ta[1] / (-1j * q / np.pi)) + (Tb[0] / (1j * q / np.pi)))
    return c, max(abs(Ta[0]), abs(Tb[1]))

def nsgn(op, N):
    n = (np.arange(N) + 0.5) * 2 * np.pi / N - np.pi
    p1, p2 = np.meshgrid(n, n, indexing='ij')
    v1, v2, W = op.vW(p1, p2); z = np.zeros_like(p1)
    d1 = (op.df(p1), z, op.dw(p1)); d2 = (z, op.df(p2), op.dw(p2))
    det = (v1 * (d1[1] * d2[2] - d1[2] * d2[1]) - v2 * (d1[0] * d2[2] - d1[2] * d2[0]) + W * (d1[0] * d2[1] - d1[1] * d2[0]))
    dens = det / (v1**2 + v2**2 + W**2)**1.5
    return np.sum(np.sign(W) * dens) * (2 * np.pi / N)**2 / (4 * np.pi)

def zeros_1d(f, df):
    xs = np.linspace(-np.pi, np.pi, 200001)[:-1]; fx = f(xs); out = []
    for i in np.nonzero(np.sign(fx) * np.sign(np.roll(fx, -1)) <= 0)[0]:
        a, b = xs[i], xs[i] + 2 * np.pi / 200000
        for _ in range(60):
            c = 0.5 * (a + b)
            if np.sign(f(a)) * np.sign(f(c)) <= 0: b = c
            else: a = c
        z = 0.5 * (a + b)
        if not any(abs(np.angle(np.exp(1j * (z - y)))) < 1e-6 for y in out): out.append(z)
    return out

def species(op):
    zs = zeros_1d(op.f, op.df); tot = 0; massless = 0; massive = 0
    for a in zs:
        for b in zs:
            chi = int(np.sign(op.df(a) * op.df(b))); Wz = op.m + op.w(a) + op.w(b)
            tot += chi
            if abs(Wz) < 1e-9: massless += chi
            else: massive += chi
    return len(zs)**2, tot, massless, massive

naive_f = (np.sin, np.cos)
f2 = (lambda p: np.sin(p) + np.sin(2 * p), lambda p: np.cos(p) + 2 * np.cos(2 * p))
wil = lambda r: (lambda p: r * (1 - np.cos(p)), lambda p: r * np.sin(p))
w2 = (lambda p: 0.5 * (1 - np.cos(2 * p)), lambda p: np.sin(2 * p))
cases = [
    (Op(*naive_f, *wil(1.0), 0.0, "Wilson r=1, m=0"), 1),
    (Op(*naive_f, *wil(0.5), 0.0, "Wilson r=0.5, m=0"), 1),
    (Op(*naive_f, *wil(2.0), 0.0, "Wilson r=2, m=0"), 1),
    (Op(*naive_f, *wil(1.0), 0.5, "Wilson r=1, m=+0.5 (q<<m)"), 0),
    (Op(*naive_f, *wil(1.0), -0.5, "Wilson r=1, m=-0.5 (q<<|m|)"), 0),
    (Op(*f2, *wil(1.0), 0.0, "v=sin p+sin 2p, Wilson W, m=0"), 1),
    (Op(*f2, *w2, 0.0, "v=sin p+sin 2p, W=sum (1-cos 2p)/2"), 4),
    (Op(*naive_f, *w2, 0.0, "naive v, W=sum (1-cos 2p)/2 (4 massless doublers)"), 0),
]
N = 1536
print(f"{'operator':52s} zeros  sum chi  massless  massive   c(kq=8)   c(kq=16)   extrap    -2 N_sgn  expected")
for op, expect in cases:
    nz, tot, ml, mv = species(op)
    assert tot == 0, "Poincare-Hopf violated?!"
    assert ml == expect and mv == -expect
    c8, off8 = coeff(op, 8, N); c16, off16 = coeff(op, 16, N)
    cex = (4 * c8 - c16) / 3                      # remove the O(q^2) lattice artefact
    ns = nsgn(op, N)
    print(f"{op.name:52s} {nz:4d}   {tot:4d}    {ml:4d}     {mv:4d}    {c8.real:+.4f}   {c16.real:+.4f}   {cex.real:+.4f}   {-2*ns:+.4f}   {expect:+d}")
    assert abs(cex - expect) < 2e-2, (op.name, cex)
    assert abs(c8.imag) < 1e-8 and off8 < 1e-8
    assert abs(-2 * ns - expect) < 2e-2, (op.name, ns)
# m << q << 1: a light Wilson fermion behaves as massless: c -> 1 (the 2 m P term has not yet eaten the anomaly)
op = Op(*naive_f, *wil(1.0), 1e-4, "Wilson m=1e-4")
c8, _ = coeff(op, 8, N)
print(f"Wilson r=1, m=1e-4, q = {2*np.pi*8/N:.3f} >> m:  c = {c8.real:+.4f}  (-> +1)")
assert abs(c8 - 1) < 2e-2
print("e3: all assertions passed")

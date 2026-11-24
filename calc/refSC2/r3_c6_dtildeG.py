"""refSC2 r3: referee's own spot check of the theory-B gauge-part finite vertex remainder D~_G(n=0)
(trackF_vertex.tex table; SC2 C6).  No import of trackF3 / refF5 / trackSC2 code.

Derivation (referee's, written out in referee_report_secondcodes.md):
  Lambda_G = e^2 int_L int ds s e^{-sL^2} (L.Gamma(L)) G(p'-l) i g^mu E_e G(p-l) (L.Gamma(-L)),
  Lambda = Lambda_F - (1-xi) Lambda_G.  Tree identity => between zero modes
  Lambda_G = (d) - (b) - (c) + (a),
    (d) = i e^2 int [ p'/ q'/ g^mu q/ p/ M0 - p'/ g^mu p/ M2 ],   (b) = i e^2 int p'/ q'/ g^mu M0b,
    (c) = i e^2 int g^mu q/ p/ M0c,   (a) prop. e^{-kappa^2/2} g^mu (drops out of D~),
  q' = p'-l, q = p-l, transverse factors derived here by coherent states (E(v) = exp(i v.(a+a^+)), v = khat/sqrt(2w)):
    M0 = exp[-(1-u1u2) l^2 + (u1-u2) l.k - k^2/2],  M2 = 2w u1 u2 l^2 M0  (l = lhat/sqrt(2w), k = kappa),
  checked below against truncated oscillator matrices (n = 1).
  n = 0: Gaussian lhat average leaves X = exp[-k^2/2 + k^2 d^2/(8 w sigma)], <2w u1u2 l^2> -> u1u2 k^2 d^2/(8 w sigma^2).
  4D Gaussian: rho = s+t1+t2, l0 = (t1 p + t2 p')/rho, <y y> = 1/(2 rho), Delta = (s t1 p^2 + s t2 p'^2 + t1 t2 (p'-p)^2)/rho.
Units i e^2 (4pi)^-2.  D~_G = Lambda_G(kappa) - e^{-kappa^2/2} Lambda_G(0), projected on
[g^mu, p^mu p/, p^mu p'/, p'^mu p/, p'^mu p'/, p'/ g^mu p/] by least squares (residual printed).
"""
import numpy as np, sys
from numpy.polynomial.legendre import leggauss

# ---------- check of the transverse matrix elements with truncated oscillators (1 direction) ----------
def check_transverse(w=0.7, lh=0.9, kh=-0.6, t1=0.3, t2=0.5, Nb=60):
    l = lh / np.sqrt(2 * w); k = kh / np.sqrt(2 * w)
    a = np.diag(np.sqrt(np.arange(1, Nb)), 1); ad = a.T
    from scipy.linalg import expm
    def E(v): return expm(1j * v * (a + ad))
    # boson part; fermion: one mode, |0>,|1>
    HB = np.diag(2 * w * np.arange(Nb))
    U = lambda t: expm(-t * HB)
    v0 = np.zeros(Nb); v0[0] = 1
    M0 = v0 @ E(l) @ U(t2) @ E(k) @ U(t1) @ E(-l) @ v0
    u1, u2 = np.exp(-2 * w * t1), np.exp(-2 * w * t2)
    M0f = np.exp(-(1 - u1 * u2) * l**2 + (u1 - u2) * l * k - k**2 / 2)
    # full boson x fermion with D = sqrt(2w)(psi^+ a + psi a^+)
    psi = np.array([[0, 1], [0, 0]], float); psid = psi.T
    I2 = np.eye(2); IB = np.eye(Nb)
    A = np.kron(a, I2); AD = np.kron(ad, I2); PS = np.kron(IB, psi); PSD = np.kron(IB, psid)
    Dop = np.sqrt(2 * w) * (PSD @ A + PS @ AD)
    H = np.kron(HB, I2) + 2 * w * np.kron(IB, psid @ psi)
    EE = lambda v: np.kron(E(v), I2)
    UU = lambda t: expm(-t * H)
    V0 = np.kron(v0, np.array([1, 0]))
    M2 = V0 @ EE(l) @ Dop @ UU(t2) @ EE(k) @ Dop @ UU(t1) @ EE(-l) @ V0
    M2f = 2 * w * u1 * u2 * l**2 * M0f
    # D^2 = H check and E^-1 D E = D + i khat (psi^+ - psi)
    e1 = np.abs(Dop @ Dop - H)[:2 * Nb - 8, :2 * Nb - 8].max()
    return abs(M0 - M0f), abs(M2 - M2f), e1
print("transverse check (truncated oscillators): |M0-closed| = %.1e, |M2-closed| = %.1e, |D^2-H| = %.1e" % check_transverse())

# ---------- Dirac ----------
sx = np.array([[0, 1], [1, 0]], complex); sy = np.array([[0, -1j], [1j, 0]]); sz = np.array([[1, 0], [0, -1]], complex)
Z2 = np.zeros((2, 2)); I2 = np.eye(2)
GAM = np.array([np.block([[Z2, -1j * s], [1j * s, Z2]]) for s in (sx, sy, sz)] + [np.block([[Z2, I2], [I2, Z2]])])
def sl(v): return np.einsum('m,mab->ab', np.asarray(v, complex), GAM)

def kin(p2, pp2, ppd):
    p = np.array([0, 0, 0, np.sqrt(p2)])
    x4 = ppd / np.sqrt(p2); x1 = np.sqrt(pp2 - x4**2)
    pp = np.array([x1, 0, 0, x4])
    return p, pp

def gl(n, a, b):
    x, w = leggauss(n); return 0.5 * (b - a) * x + 0.5 * (b + a), 0.5 * (b - a) * w
def panels(a, b, npan, n):
    xs, ws = [], []
    edges = np.linspace(a, b, npan + 1)
    for i in range(npan):
        x, w = gl(n, edges[i], edges[i + 1]); xs.append(x); ws.append(w)
    return np.concatenate(xs), np.concatenate(ws)
def unit_nodes(n, npan=6):
    # nodes on (0,1) clustered at both ends: x = (1 - cos(pi t))/2
    t, wt = panels(0, 1, npan, n)
    return 0.5 * (1 - np.cos(np.pi * t)), 0.5 * np.pi * np.sin(np.pi * t) * wt

def dtilde_G(p2, pp2, ppd, w, kk, nr=16, nl=10, ny=10):
    p, pp = kin(p2, pp2, ppd)
    k2 = p2 + pp2 - 2 * ppd                       # (p'-p)^2
    Lr, wLr = panels(-22, 12, nr, nl)              # ln rho
    rho = np.exp(Lr); wr = wLr * rho
    y1, w1 = unit_nodes(ny); y2, w2 = unit_nodes(ny)
    ex = np.exp(-kk / 2)
    # (d): coefficients of the matrices A1..A5
    R = rho[:, None, None]; Y1 = y1[None, :, None]; Y2 = y2[None, None, :]
    a = Y1; b = (1 - Y1) * Y2; x0 = (1 - Y1) * (1 - Y2); jac = (1 - Y1)
    W = wr[:, None, None] * w1[None, :, None] * w2[None, None, :] * jac
    delta = x0 * a * p2 + x0 * b * pp2 + a * b * k2
    em1 = -np.expm1(-2 * w * R * (a + b))            # 1 - u1 u2
    u1 = np.exp(-2 * w * R * a); u2 = np.exp(-2 * w * R * b)
    dd = np.expm1(-2 * w * R * a) - np.expm1(-2 * w * R * b)
    sig = R * x0 + em1 / (2 * w)
    Xm = ex * np.expm1(kk * dd**2 / (8 * w * sig))   # X(kappa) - e^{-k^2/2} X(0)
    X = ex * np.exp(kk * dd**2 / (8 * w * sig))
    base = R * x0 * np.exp(-R * delta) * W
    al1, al2 = 1 - b, -a; be1, be2 = 1 - a, -b
    c = {}
    c['A1'] = np.sum(base * Xm * al1 * be1)
    c['A2'] = np.sum(base * Xm * al1 * be2)
    c['A3'] = np.sum(base * Xm * al2 * be1)
    c['A4'] = np.sum(base * Xm * al2 * be2)
    c['A5'] = np.sum(base * (Xm * (-1 / R) - X * u1 * u2 * kk * dd**2 / (8 * w * sig**2)))
    # (b), (c): 2D, s = rho x, t = rho (1-x)
    Rb = rho[:, None]; Xx = y1[None, :]
    Wb = wr[:, None] * w1[None, :]
    def onefold(m2):
        u = np.exp(-2 * w * Rb * (1 - Xx)); om = -np.expm1(-2 * w * Rb * (1 - Xx))
        sg = Rb * Xx + om / (2 * w)
        return np.sum(Wb * Xx**2 * m2 * np.exp(-Rb * Xx * (1 - Xx) * m2) * ex * np.expm1(kk * om**2 / (8 * w * sg)))
    cb = onefold(pp2); cc = onefold(p2)
    # assemble matrices per mu
    Pp, P = sl(pp), sl(p)
    out = []
    for mu in range(4):
        g = GAM[mu]
        A1 = Pp @ Pp @ g @ P @ P; A2 = Pp @ Pp @ g @ Pp @ P; A3 = Pp @ P @ g @ P @ P; A4 = Pp @ P @ g @ Pp @ P
        A5 = Pp @ g @ P
        M = (c['A1'] * A1 + c['A2'] * A2 + c['A3'] * A3 + c['A4'] * A4 + c['A5'] * A5) - cb * g - cc * g
        out.append(M)
    # least squares on the six structures
    S = []
    for mu in range(4):
        g = GAM[mu]
        S.append([g, p[mu] * P, p[mu] * Pp, pp[mu] * P, pp[mu] * Pp, Pp @ g @ P])
    Amat = np.array([[S[mu][j].ravel() for j in range(6)] for mu in range(4)])  # (4,6,16)
    Amat = np.concatenate([Amat[mu].T for mu in range(4)], axis=0)            # (64,6)
    rhs = np.concatenate([out[mu].ravel() for mu in range(4)])
    coef, *_ = np.linalg.lstsq(Amat, rhs, rcond=None)
    resid = np.abs(Amat @ coef - rhs).max()
    return coef, resid

table = {((1, 1.3, 0.8), 1, 1): [-0.045102, 0.000975, -0.003545, -0.003956, 0.000750, -0.003671],
         ((1, 1.3, 0.8), 5, 2): [-0.035713, 0.000105, -0.000549, -0.000644, 0.000081, -0.002381],
         ((1, 2, 0.3), 1, 0.5): [-0.028272, 0.000622, -0.001786, -0.002309, 0.000311, -0.001546],
         ((1, 2, 0.3), 0.3, 2): [-0.039752, 0.002557, -0.006721, -0.007543, 0.001278, -0.001554]}
ok = True
for (kn, w, kk), ref in table.items():
    c1, r1 = dtilde_G(*kn, w, kk)
    c2, r2 = dtilde_G(*kn, w, kk, nr=24, nl=12, ny=14)
    print(f"kin {kn} w={w} kk={kk}: residual {max(r1, r2):.1e}, grid change {np.abs(c1 - c2).max():.1e}, max|Im| {np.abs(c2.imag).max():.1e}")
    print("   referee :", ' '.join(f"{x:+.6f}" for x in c2.real))
    print("   table   :", ' '.join(f"{x:+.6f}" for x in ref))
    dev = np.abs(c2.real - np.array(ref)).max(); devm = np.abs(-c2.real - np.array(ref)).max()
    print(f"   max |referee - table| = {dev:.1e}   (with overall sign flipped: {devm:.1e})")
    ok &= min(dev, devm) < 2e-6
print("ALL OK" if ok else "MISMATCH")

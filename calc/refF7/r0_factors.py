"""refF7 / r0: referee's transverse factors vs explicit Fock matrices; worker's closed forms; point splitting; index.

(a) m0 and the three DD-pair supertraces from rf7_common.factors (generating-function derivation) vs explicit truncated
    Fock matrices, n = 1, several (t1,t2,t3), Khat != 0 and Khat = 0;
(b) n = 2, three non-collinear khat (incl. Khat = 0): explicit Jordan-Wigner product of two directions;
(c) the k-independent pair constant vanishes (n-independence);
(d) worker's printed closed forms (trackF_khat0.tex eq. m0, P12, P13, P23) vs the referee's factors, random points;
(e) small-T: m0 -> exp(-Khat^2/(4 w^2 T)) and P_pq -> -(Khat^2 - 2 Khat.khat_q')/(4w^2T^2) pattern;
(f) point splitting: translations T(delta) = exp(-i delta.phat) in place of E(khat) give the same m0, pairs as
    E(w delta);
(g) index: E_i = 1, Str[(-1)^F h1 h2 h3] = 1, with DD^2 inserted = 0; and a deformation H' = DD^2 + mu (-1)^F, or a
    massive copy H + M^2, shows what a PV partner outside the class would need.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from rf7_common import factors, Fock1

fails = []
def check(name, ok, info=''):
    print(('PASS ' if ok else 'FAIL ') + name + ('  ' + info if info else ''), flush=True)
    if not ok:
        fails.append(name)

rng = np.random.default_rng(11)

def explicit_n1(F, ks, ts):
    E = [F.E(k) for k in ks]
    h = [F.h(t) for t in ts]
    m0 = np.trace(F.P @ E[0] @ h[0] @ E[1] @ h[1] @ E[2] @ h[2])
    out = {}
    for (p, q) in ((1, 2), (1, 3), (2, 3)):
        X = [np.eye(F.D.shape[0])] * 3
        X = [F.D if i + 1 in (p, q) else np.eye(F.D.shape[0]) for i in range(3)]
        out[(p, q)] = np.trace(F.P @ E[0] @ X[0] @ h[0] @ E[1] @ X[1] @ h[1] @ E[2] @ X[2] @ h[2])
    return m0, out

# ---------------- (a) n = 1
for w in (0.7, 1.3):
    F = Fock1(260, w)
    for ks, ts in (([0.8, -0.3, 0.5], [0.3, 0.5, 0.2]), ([0.6, 0.4, -1.0], [0.25, 0.6, 0.35]),
                   ([1.1, 0.2, -0.4], [0.9, 0.1, 0.4])):
        m0x, px = explicit_n1(F, ks, ts)
        kh = np.array(ks)[:, None]
        m0, Pr, cst = factors(kh @ kh.T, w, *[np.array(t) for t in ts])
        dev = max(abs(m0 - m0x), max(abs(m0 * Pr[k] - px[k]) for k in Pr))
        check(f'(a) n=1 w={w} k={ks} t={ts}: m0, pairs vs Fock', dev < 1e-9,
              f'm0 {m0:.10f} vs {m0x.real:.10f}; P12 {m0*Pr[(1,2)]:.8f} vs {px[(1,2)].real:.8f}; dev {dev:.1e}')
        check(f'(c) pair constant vanishes', max(abs(c) for c in cst.values()) < 1e-12)

# ---------------- (b) n = 2, explicit two-direction product
def two_dir(Nb, w):
    a = np.diag(np.sqrt(np.arange(1, Nb)), 1); Ib = np.eye(Nb)
    x = (a + a.T) / np.sqrt(2 * w); ev, V = np.linalg.eigh(x)
    f = np.array([[0., 1.], [0., 0.]]); P = np.diag([1., -1.]); If = np.eye(2)
    kr = lambda *m: np.kron(np.kron(np.kron(m[0], m[1]), m[2]), m[3])   # b1 b2 f1 f2
    A1, A2 = kr(a, Ib, If, If), kr(Ib, a, If, If)
    Ps1, Ps2 = kr(Ib, Ib, f, If), kr(Ib, Ib, P, f)                      # Jordan-Wigner
    D = np.sqrt(2 * w) * (Ps1.T @ A1 + Ps1 @ A1.T + Ps2.T @ A2 + Ps2 @ A2.T)
    par = kr(Ib, Ib, P, P)
    nb = np.arange(Nb)
    lev = (np.kron(np.kron(np.kron(nb, np.ones(Nb)), np.ones(2)), np.ones(2)) + np.kron(np.kron(np.kron(np.ones(Nb), nb), np.ones(2)), np.ones(2))
           + np.kron(np.ones(Nb * Nb), np.kron(np.array([0, 1]), np.ones(2))) + np.kron(np.ones(Nb * Nb), np.kron(np.ones(2), np.array([0, 1]))))
    mask = (np.kron(np.kron(np.kron(nb, np.ones(Nb)), np.ones(2)), np.ones(2)) < 0.6 * Nb) & (np.kron(np.kron(np.kron(np.ones(Nb), nb), np.ones(2)), np.ones(2)) < 0.6 * Nb)
    def E(k):
        m1 = V @ np.diag(np.exp(1j * k[0] * ev)) @ V.T; m2 = V @ np.diag(np.exp(1j * k[1] * ev)) @ V.T
        return kr(m1, m2, If, If)
    def h(t):
        return np.diag(np.exp(-2 * w * t * lev) * mask)
    return D, par, E, h

w = 0.9
D, par, E2, h2 = two_dir(22, w)
Id = np.eye(D.shape[0])
for kh in (np.array([[0.5, 0.2], [-0.3, 0.4], [0.6, -0.1]]), np.array([[0.7, 0.1], [-0.2, 0.5], [-0.5, -0.6]])):
    ts = [0.9, 0.8, 1.0]
    E = [E2(k) for k in kh]; h = [h2(t) for t in ts]
    m0x = np.trace(par @ E[0] @ h[0] @ E[1] @ h[1] @ E[2] @ h[2])
    m0, Pr, cst = factors(kh @ kh.T, w, *[np.array(t) for t in ts])
    dev = abs(m0 - m0x)
    for (p, q) in Pr:
        X = [D if i + 1 in (p, q) else Id for i in range(3)]
        px = np.trace(par @ E[0] @ X[0] @ h[0] @ E[1] @ X[1] @ h[1] @ E[2] @ X[2] @ h[2])
        dev = max(dev, abs(m0 * Pr[(p, q)] - px))
    check(f'(b) n=2 Khat={kh.sum(0)}: m0 and pairs vs explicit 2-direction Fock', dev < 1e-8, f'm0 {m0:.10f} vs {m0x.real:.10f}, dev {dev:.1e}')

# ---------------- (d) worker's closed forms
def worker(G, w, t1, t2, t3):
    u1, u2, u3 = np.exp(-2 * w * t1), np.exp(-2 * w * t2), np.exp(-2 * w * t3)
    Q = u1 * u2 * u3; K2 = G.sum(); KK = G.sum(0)
    f12 = (1 - u1) * (1 - u2 * u3) / (1 - Q); f23 = (1 - u2) * (1 - u3 * u1) / (1 - Q); f13 = (1 - u3) * (1 - u1 * u2) / (1 - Q)
    m0 = np.exp(-(1 + Q) / (1 - Q) * K2 / (4 * w) + (G[0, 1] * f12 + G[1, 2] * f23 + G[0, 2] * f13) / (2 * w))
    P12 = -u1 * u2 * (u3 * (K2 - 2 * KK[1]) + G[0, 2] * (1 - u3)**2) / (1 - Q)**2
    P13 = +u1 * u3 * (u2 * (K2 - 2 * KK[0]) + G[1, 2] * (1 - u2)**2) / (1 - Q)**2
    P23 = -u2 * u3 * (u1 * (K2 - 2 * KK[2]) + G[0, 1] * (1 - u1)**2) / (1 - Q)**2
    return m0, {(1, 2): P12, (1, 3): P13, (2, 3): P23}
import mpmath as mp
import rf7_common as R
mp.mp.dps = 40
def referee_mp(G, w, ts):
    """referee's generating-function factors evaluated in 40-digit arithmetic (the double-precision version loses
    up to ~1e-7 relative in P through 1/T cancellations)."""
    oe, om = R.np.exp, R.np.expm1
    R.np.exp = lambda x: mp.exp(x); R.np.expm1 = lambda x: mp.expm1(x)
    try:
        return R.factors(np.array(G, dtype=object) * mp.mpf(1), mp.mpf(w), *[mp.mpf(t) for t in ts])
    finally:
        R.np.exp, R.np.expm1 = oe, om
worst = 0
for _ in range(200):
    n = rng.integers(1, 4)
    kh = rng.normal(size=(3, n)) * rng.uniform(0.1, 2)
    if rng.random() < 0.3:
        kh[2] = -kh[0] - kh[1]
    w = rng.uniform(0.3, 3)
    ts = rng.uniform(0.01, 2, size=3)
    G = kh @ kh.T
    a, Pa, _ = referee_mp(G, w, ts); b, Pb = worker(G, w, *ts)
    sc = 1e-6 * max(1.0, np.abs(G).max())
    worst = max(worst, float(abs(a / b - 1)), max(float(abs(Pa[k] - Pb[k])) / (abs(Pb[k]) + sc) for k in Pa))
check('(d) worker closed forms = referee factors in 40-digit arithmetic (200 random points, n = 1..3, incl. Khat = 0)', worst < 1e-12, f'max rel {worst:.1e}')

# ---------------- (e) small T
w = 1.0
kh = np.array([[0.5, 0.2, 0], [-0.3, 0.4, 0.1], [0.6, -0.1, 0.3]]); G = kh @ kh.T; K = kh.sum(0); K2 = K @ K
x = np.array([0.2, 0.5, 0.3])
for T in (1e-2, 1e-3, 1e-4):
    m0, Pr, _ = factors(G, w, *(x * T))
    lead = np.exp(-K2 / (4 * w**2 * T))
    pr = {(1, 2): -(K2 - 2 * K @ kh[1]), (1, 3): +(K2 - 2 * K @ kh[0]), (2, 3): -(K2 - 2 * K @ kh[2])}
    rp = max(abs(Pr[k] * 4 * w**2 * T**2 / pr[k] - 1) for k in pr)
    print(f'   T={T}: log m0 / (-K^2/4w^2T) - 1 = {np.log(m0) / (-K2 / (4 * w**2 * T)) - 1:.2e};  P_pq 4w^2T^2/pattern - 1 = {rp:.2e}')
check('(e) small-T: m0 -> exp(-Khat^2/4w^2T), P12,P13,P23 -> -(1-2w2), +(1-2w1), -(1-2w3) x Khat^2/4w^2T^2', rp < 1e-3)

# ---------------- (f) point splitting
w = 0.8
F = Fock1(260, w)
for d in ([0.9, -0.4, 0.3], [0.6, 0.5, -1.1]):
    ts = [0.35, 0.5, 0.3]
    Tm = [F.Tr(di) for di in d]; Em = [F.E(w * di) for di in d]; h = [F.h(t) for t in ts]
    for (p, q) in ((None, None), (1, 2), (1, 3), (2, 3)):
        X = [F.D if (i + 1) in (p, q) else np.eye(F.D.shape[0]) for i in range(3)]
        a = np.trace(F.P @ Tm[0] @ X[0] @ h[0] @ Tm[1] @ X[1] @ h[1] @ Tm[2] @ X[2] @ h[2])
        b = np.trace(F.P @ Em[0] @ X[0] @ h[0] @ Em[1] @ X[1] @ h[1] @ Em[2] @ X[2] @ h[2])
        check(f'(f) point splitting delta={d}, DD at {(p, q)}: Str with translations = Str with E(w delta)', abs(a - b) < 1e-8,
              f'{a:.10f} vs {b:.10f}')

# ---------------- (g) index and deformations
w = 1.0
F = Fock1(400, w)
for T in (0.1, 0.5, 2.0):
    h = F.h(T)
    s0 = np.trace(F.P @ h); s2 = np.trace(F.P @ F.D @ F.D @ h)
    check(f'(g) T={T}: Str[(-1)^F e^-TH] = 1, with DD^2 = 0', abs(s0 - 1) < 1e-10 and abs(s2) < 1e-6, f'{s0:.12f}, {s2:.2e}')
# deformation H' = DD^2 + w (-1)^F = DD'^2 of a shifted oscillator with index 0: Str vanishes identically (index principle)
lev = F.lev; par = np.diag(F.P)
vals = [np.sum(par * np.exp(-T * (2 * w * lev + w * par)) * F.mask) for T in (0.1, 1.0, 5.0)]
check("(g) H' = DD^2 + w(-1)^F (index-0 SUSY operator): Str = 0 for all T", np.abs(vals).max() < 1e-12, f'{np.abs(vals).max():.1e}')

print('\nFAILURES:', fails if fails else 'none')
raise SystemExit(1 if fails else 0)

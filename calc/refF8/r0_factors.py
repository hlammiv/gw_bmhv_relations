"""refF8 / r0: the referee's Wick-theorem transverse factors (rf8_common.Wick) against explicit truncated Fock matrices.
 (a) n = 1, N = 3 and N = 4: m0, all pairs, quartet (several t sets, omega, khat)
 (b) n = 2 (Jordan-Wigner), N = 4: m0, pairs, quartet (tests the multi-direction composition and its signs)
 (c) k-independent Wick terms sum to zero (Str[(-1)^F H^m e^{-beta H}] = 0)
 (d) small-T: log m0 / (-Khat^2/(4 omega^2 T)) -> 1  (N = 4); float64 vs longdouble noise of the quartet in the
     scaling region T ~ Khat^2/omega^2
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import itertools
from scipy.linalg import expm
from rf8_common import Wick

fails = []
def check(name, ok, info=''):
    print(('PASS ' if ok else 'FAIL ') + name + ('  ' + info if info else ''), flush=True)
    if not ok:
        fails.append(name)


class Fock:
    def __init__(self, Nb, om, n):
        e = 2 * om
        ab = np.diag(np.sqrt(np.arange(1, Nb)), 1)
        f = np.array([[0., 1.], [0., 0.]]); Pf = np.diag([1., -1.])
        Ib, I2 = np.eye(Nb), np.eye(2)
        a1 = np.kron(ab, I2); psi1 = np.kron(Ib, f); P1 = np.kron(Ib, Pf)
        x1 = (ab + ab.T) / np.sqrt(e)
        ev, V = np.linalg.eigh(x1)
        self.Ex = lambda k: np.kron(V @ np.diag(np.exp(1j * k * ev)) @ V.T, I2)
        lev1 = np.kron(np.arange(Nb), np.ones(2)) + np.kron(np.ones(Nb), [0, 1])
        I1 = np.eye(2 * Nb)
        self.n = n
        if n == 1:
            self.a = [a1]; self.psi = [psi1]; self.P = P1; self.lev = lev1; self.Id = I1
        else:
            self.a = [np.kron(a1, I1), np.kron(I1, a1)]
            self.psi = [np.kron(psi1, I1), np.kron(P1, psi1)]       # Jordan-Wigner
            self.P = np.kron(P1, P1)
            self.lev = np.kron(lev1, np.ones(2 * Nb)) + np.kron(np.ones(2 * Nb), lev1)
            self.Id = np.eye(4 * Nb * Nb)
        self.D = sum(np.sqrt(e) * (ps.T @ a + ps @ a.T) for ps, a in zip(self.psi, self.a))
        self.e = e

    def E(self, k):
        if self.n == 1:
            return self.Ex(k[0])
        return np.kron(self.Ex(k[0]), self.Ex(k[1]))

    def h(self, t):
        return np.diag(np.exp(-self.e * t * self.lev))

    def chain(self, t, kh, S):
        M = self.Id.astype(complex)
        for i in range(len(t)):
            M = M @ self.E(kh[i])
            if i in S:
                M = M @ self.D
            M = M @ self.h(t[i])
        return np.trace(self.P @ M)


def compare(fk, t, om, kh, N, label, tol):
    tt = [np.array([[ti]]) for ti in t]
    w = Wick(tt, om, kh)
    m0, P, P4 = w.factors()
    ref0 = fk.chain(t, kh, ())
    errs = [abs(m0[0, 0] - ref0) / abs(ref0)]
    for (p, q) in itertools.combinations(range(N), 2):
        r = fk.chain(t, kh, (p, q)) / ref0
        errs.append(abs(P[(p, q)][0, 0] - r) / (abs(r) + 1e-3))
    if N == 4:
        r = fk.chain(t, kh, (0, 1, 2, 3)) / ref0
        errs.append(abs(P4[0, 0] - r) / (abs(r) + 1e-3))
        q4 = (P4[0, 0], r)
    else:
        q4 = None
    check(f'{label}: m0, pairs' + (', quartet' if N == 4 else '') + ' = Fock', max(errs) < tol,
          f'max rel dev {max(errs):.1e}' + (f'; quartet {q4[0]:.6f} vs {q4[1]:.6f}' if q4 else ''))


rng = np.random.default_rng(7)
# (a) n = 1
for om in (0.7, 1.3):
    fk = Fock(70, om, 1)
    for trial in range(3):
        for N in (3, 4):
            t = rng.uniform(0.15, 0.6, N)
            kh = rng.normal(size=(N, 1)) * 0.9
            if trial == 2:
                kh[-1] = -kh[:-1].sum(0)          # Khat = 0
            compare(fk, t, om, kh, N, f'(a) n=1 N={N} om={om} trial {trial}' + (' (Khat=0)' if trial == 2 else ''), 1e-9)
# (b) n = 2
for trial in range(3):
    om = 1.0
    fk = Fock(18, om, 2)
    t = rng.uniform(0.3, 0.7, 4)
    kh = rng.normal(size=(4, 2)) * 0.7
    if trial == 2:
        kh[-1] = -kh[:-1].sum(0)
    compare(fk, t, om, kh, 4, f'(b) n=2 N=4 trial {trial}' + (' (Khat=0)' if trial == 2 else ''), 1e-8)

# (c) k-independent terms
t = [np.array([0.11, 0.5, 2.0]), np.array([0.3, 0.02, 1.0]), np.array([0.7, 0.4, 0.05]), np.array([0.2, 0.9, 0.3])]
w = Wick(t, 1.0, np.zeros((4, 1)))
m0, P, P4 = w.factors(keep_k_indep=True)
check('(c) k = 0 with k-independent Wick terms kept: pairs and quartet vanish (SUSY)',
      max(np.abs(P[pq]).max() for pq in P) < 1e-12 and np.abs(P4).max() < 1e-10,
      f'{max(np.abs(P[pq]).max() for pq in P):.1e}, {np.abs(P4).max():.1e}')

# (d) small T
kh = np.array([[0.3, -0.2], [0.1, 0.5], [-0.4, 0.25], [0.2, 0.1]])
K2 = (kh.sum(0)**2).sum()
x = np.array([0.1, 0.2, 0.3, 0.4])
for T in (1e-2, 1e-3, 1e-4):
    w = Wick([np.array([xi * T]) for xi in x], 1.0, kh)
    r = w.logm0()[0] / (-K2 / (4 * T)) - 1
    print(f'   T = {T:.0e}: log m0/(-Khat^2/4 omega^2 T) - 1 = {r:.2e}')
check('(d) UV weight exp(-Khat^2/4 omega^2 T) for N = 4', abs(r) < 1e-3)
for s in (1e-2, 3e-3, 1e-3):
    T = (s**2) * K2 / 4
    t64 = [np.array([xi * T]) for xi in x]
    tld = [np.array([xi * T], dtype=np.longdouble) for xi in x]
    _, P64, Q64 = Wick(t64, 1.0, s * kh).factors()
    _, Pld, Qld = Wick(tld, 1.0, (s * kh).astype(np.longdouble)).factors()
    print(f'   scaling region s = {s:.0e}, T = {T:.1e}: quartet float64 vs longdouble rel dev {abs(Q64[0] - Qld[0]) / abs(Qld[0]):.1e}, '
          f'pair {max(abs(P64[pq][0] - Pld[pq][0]) / abs(Pld[pq][0]) for pq in P64):.1e}; T^2 P4 = {complex(Qld[0] * T * T):.4f}')
print('\nFAILURES:', fails if fails else 'none')
raise SystemExit(1 if fails else 0)

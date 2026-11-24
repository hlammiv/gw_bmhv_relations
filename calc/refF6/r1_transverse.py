"""refF6 / r1: independent check of the transverse supertraces of theory B (referee code, no import of calc/trackF4).

Construction differs from the worker's: E = exp(i k xhat) is built by diagonalising the truncated position operator
(not from exact displacement matrix elements); fermions for n=2 by an explicit graded (Jordan-Wigner) product written here.
Level weights from mpmath Laguerre; Abel moments from a forward recurrence and compared with exact T-derivatives of S.

Checks
 (a) S(T) = Str[(-1)^F E e^{-TH}] = exp(-(k^2/4w) coth wT)                        n=1, n=2 (oblique k)
 (b) Str[(-1)^F E DD^2 e^{-TH}] = -S'(T);   Str[(-1)^F E DD e^{-TH}] = 0
 (c) R_a = Str[(-1)^F c_a E DD e^{-TH}] = -2i k_a S'/k^2  (n=2, oblique)
 (d) level weights c_N = e^{-lam/2} L_N^{(-1)}(lam)
 (e) PV conditions: Abel sums sum c_N N^j q^N for j=0,1,2 vs exact (-d/d(2wT))^j S  -> 0 as q->1; ordinary partial sums
 (f) two insertions with K = 0: Str[E(k) e^{-t1H} E(-k) e^{-t2H}] small-T: Q/(k^2 t1 t2/T) - 1 = O((wT)^2), i.e. the T->0
     weight is the flat (4+n)-dimensional one, omega independent through O(T)
 (g) K = 0 with DD insertions: Str[E(k) DD e^{-t1H} E(-k) DD e^{-t2H}], Str[E(k) DD^2 e^{-t1H} E(-k) e^{-t2H}] small T,
     dependence on omega at fixed k, t
"""
import numpy as np
import mpmath as mp

fails = []
def check(name, ok, info=''):
    print(('PASS ' if ok else 'FAIL ') + name + ('  ' + info if info else ''))
    if not ok:
        fails.append(name)


def one_dir(Nb, w):
    """single direction: boson (Nb levels) x fermion (2).  Returns dict of ungraded single-direction operators."""
    a = np.diag(np.sqrt(np.arange(1, Nb)), 1)
    x = (a + a.T) / np.sqrt(2 * w)
    ev, V = np.linalg.eigh(x)
    f = np.array([[0., 1.], [0., 0.]])     # psi lowers fermion number: basis (|0>,|1>)
    return dict(a=a, x_ev=ev, x_V=V, f=f, Nb=Nb, w=w)


class Trans:
    def __init__(self, n, Nb, w):
        self.n, self.w = n, w
        d = one_dir(Nb, w)
        self.d = d
        Ib, If = np.eye(Nb), np.eye(2)
        P = np.diag([1., -1.])
        # ordering of tensor factors: (b_1, ..., b_n, f_1, ..., f_n)
        def kr(ms):
            out = ms[0]
            for m in ms[1:]:
                out = np.kron(out, m)
            return out
        self.A, self.Psi = [], []
        for j in range(n):
            bs = [d['a'] if i == j else Ib for i in range(n)]
            fs = [d['f'] if i == j else (P if i < j else If) for i in range(n)]
            self.A.append(kr(bs + [If] * n))
            self.Psi.append(kr([Ib] * n + fs))
        self.par = kr([Ib] * n + [P] * n)
        self.DD = sum(np.sqrt(2 * w) * (self.Psi[j].T @ self.A[j] + self.Psi[j] @ self.A[j].T) for j in range(n))
        self.c = [self.Psi[j].T - self.Psi[j] for j in range(n)]
        NB = [np.diag(self.A[j].T @ self.A[j]) for j in range(n)]
        NF = [np.diag(self.Psi[j].T @ self.Psi[j]) for j in range(n)]
        self.lev = np.rint(sum(NB) + sum(NF)).astype(int)
        self.h = 2 * w * self.lev
        self.mask = np.all([NB[j] + NF[j] <= int(0.6 * Nb) for j in range(n)], axis=0)   # stay away from truncation edge
        self.kr = kr
        self.Nb = Nb

    def E(self, k):
        d = self.d
        mats = [d['x_V'] @ np.diag(np.exp(1j * k[j] * d['x_ev'])) @ d['x_V'].T for j in range(self.n)]
        return self.kr(mats + [np.eye(2)] * self.n)

    def heat(self, T):
        return np.diag(np.exp(-T * self.h) * self.mask)

    def Str(self, X):
        return np.trace(self.par @ X)


def S_cl(T, k2, w):
    return np.exp(-k2 / (4 * w) / np.tanh(w * T))


def Sp_cl(T, k2, w):
    return S_cl(T, k2, w) * k2 / 4 / np.sinh(w * T)**2


w = 0.8
for n, Nb, kh, Ts in ((1, 140, np.array([0.9]), (0.3, 0.7, 2.0)), (2, 30, np.array([0.7, -0.5]), (0.8, 2.0))):
    tr = Trans(n, Nb, w)
    k2 = float(kh @ kh)
    E = tr.E(kh)
    for T in Ts:
        h = tr.heat(T)
        s = tr.Str(E @ h)
        check(f'(a) n={n} T={T}: S', abs(s - S_cl(T, k2, w)) < 1e-9, f'{s.real:.12f} vs {S_cl(T, k2, w):.12f}')
        s1 = tr.Str(E @ tr.DD @ h)
        s2 = tr.Str(E @ tr.DD @ tr.DD @ h)
        check(f'(b) n={n} T={T}: Str[E DD^2 e]=-S\', Str[E DD e]=0', abs(s2 + Sp_cl(T, k2, w)) < 1e-8 and abs(s1) < 1e-10,
              f'{s2.real:.12f} vs {-Sp_cl(T, k2, w):.12f}')
        for a in range(n):
            Ra = tr.Str(tr.c[a] @ E @ tr.DD @ h)
            pred = -2j * kh[a] / k2 * Sp_cl(T, k2, w)
            check(f'(c) n={n} T={T}: R_{a}', abs(Ra - pred) < 1e-8, f'{Ra:.10f} vs {pred:.10f}')
            # also the other ordering (DD before c E): sign?
            Ra2 = tr.Str(tr.DD @ tr.c[a] @ E @ h)
            print(f'      ordering DD c_a E: {Ra2:.10f}  (= -R_a? {abs(Ra2 + pred) < 1e-8})')
    # (d) level weights
    lam = k2 / (2 * w)
    diagE = np.real(np.diag(tr.par @ E)) * tr.mask
    for N in range(6):
        cN = diagE[tr.lev == N].sum()
        cp = float(mp.e**(-lam / 2) * mp.laguerre(N, -1, lam))
        check(f'(d) n={n} c_{N}', abs(cN - cp) < 1e-9, f'{cN:+.9f} vs {cp:+.9f}')

# (e) Abel PV conditions, lam = 0.5, w = 1  (q = e^{-2T})
lam, wq = 0.5, 1.0
Nmax = 400000
L = np.zeros(Nmax + 1)
# L_N^{(-1)}: recurrence (N+1) L_{N+1} = (2N + alpha + 1 - x) L_N - (N + alpha) L_{N-1}, alpha = -1
L[0] = 1.0
L[1] = -lam            # L_1^{(-1)}(x) = -x
for N in range(1, Nmax):
    L[N + 1] = ((2 * N - lam) * L[N] - (N - 1) * L[N - 1]) / (N + 1)
c = np.exp(-lam / 2) * L
chk = [float(mp.e**(-lam / 2) * mp.laguerre(N, -1, lam)) for N in (10, 1000, 100000)]
check('(e) recurrence vs mpmath', all(abs(c[N] - v) < 1e-10 for N, v in zip((10, 1000, 100000), chk)))
Nn = np.arange(Nmax + 1, dtype=float)
k2q = 2 * wq * lam
for T in (0.05, 0.02, 0.01):
    q = np.exp(-2 * wq * T)
    m = [np.sum(c * Nn**j * q**Nn) for j in range(3)]
    # exact: sum c_N N^j q^N = (-1/(2w) d/dT)^j S(T)
    Tm = mp.mpf(T)
    Sf = lambda t: mp.e**(-(k2q / (4 * wq)) * mp.coth(wq * t))
    ex = [Sf(Tm), -mp.diff(Sf, Tm) / (2 * wq), mp.diff(Sf, Tm, 2) / (2 * wq)**2]
    print(f'   Abel T={T}: sum c q^N = {m[0]:+.3e} (exact {float(ex[0]):+.3e}), sum N c q^N = {m[1]:+.3e} ({float(ex[1]):+.3e}),'
          f' sum N^2 c q^N = {m[2]:+.3e} ({float(ex[2]):+.3e})')
    check(f'(e) Abel moments T={T} match exact', all(abs(m[j] - float(ex[j])) < 1e-9 * max(1, abs(float(ex[j]))) + 1e-12 for j in range(3)))
ps = np.cumsum(c)
print(f'   ordinary partial sums of c_N: N=10^3 {ps[1000]:+.3e}, 10^4 {ps[10000]:+.3e}, 10^5 {ps[100000]:+.3e}, 4x10^5 {ps[-1]:+.3e};'
      f'  |c_N| N^(3/4) at 10^5: {abs(c[100000])*1e5**0.75:.3f}')
psN = np.cumsum(c * Nn)
print(f'   ordinary partial sums of N c_N: 10^3 {psN[1000]:+.3e}, 10^5 {psN[100000]:+.3e}  (not convergent: Abel only)')
check('(e) c_0 = e^{-lam/2} (zero mode carries weight e^{-lam/2}, not 1)', abs(c[0] - np.exp(-lam / 2)) < 1e-15)

# (f) two insertions K = 0, n = 1, exact closed form vs matrices, small-T expansion
tr = Trans(1, 160, w)
def Q2(k, t1, t2, w):
    u1, u2 = np.exp(-2 * w * t1), np.exp(-2 * w * t2)
    return k**2 * (1 - u1) * (1 - u2) / (2 * w * (1 - u1 * u2))
for k, t1, t2 in ((0.8, 0.3, 0.5), (1.3, 1.0, 0.4)):
    num = tr.Str(tr.E([k]) @ tr.heat(t1) @ tr.E([-k]) @ tr.heat(t2))
    check(f'(f) K=0 two-E closed form k={k} t=({t1},{t2})', abs(num - np.exp(-Q2(k, t1, t2, w))) < 1e-9,
          f'{num.real:.10f} vs {np.exp(-Q2(k, t1, t2, w)):.10f}')
print('   (f) Q / (k^2 t1 t2 / T) - 1 at t1 = 0.3T, t2 = 0.7T:')
for ww in (0.5, 1.0, 2.0):
    row = []
    for T in (1e-1, 1e-2, 1e-3):
        t1, t2 = 0.3 * T, 0.7 * T
        row.append(Q2(1.0, t1, t2, ww) / (t1 * t2 / T) - 1)
    print(f'      w={ww}: ' + '  '.join(f'{v:+.3e}' for v in row) + f'   (ratio to (wT)^2 at T=1e-2: {row[1]/(ww*1e-2)**2:+.4f})')
check('(f) omega dependence of the K=0 weight starts at O((wT)^2)',
      abs(Q2(1.0, 3e-4, 7e-4, 1.0) / (3e-4 * 7e-4 / 1e-3) - 1) < 1e-6)

# (g) K = 0 with DD insertions, numerical, n = 1 (truncation fine for T >= 0.15)
print('   (g) K=0 with DD insertions (n=1, k = 0.9, t1 = t2 = T/2):')
for ww in (0.6, 1.2):
    tr = Trans(1, 220, ww)
    Ep, Em = tr.E([0.9]), tr.E([-0.9])
    for T in (0.4, 0.2):
        h1 = tr.heat(T / 2)
        g1 = tr.Str(Ep @ tr.DD @ h1 @ Em @ tr.DD @ h1)
        g2 = tr.Str(Ep @ tr.DD @ tr.DD @ h1 @ Em @ h1)
        g0 = tr.Str(Ep @ h1 @ Em @ h1)
        print(f'      w={ww} T={T}: Str[E DD e E* DD e] = {g1.real:+.6f}{g1.imag:+.1e}i,  Str[E DD^2 e E* e] = {g2.real:+.6f},'
              f'  Str[E e E* e] = {g0.real:.6f},  flat exp(-k^2 T/4) = {np.exp(-0.81*T/4):.6f}')

print('\nFAILURES:', fails if fails else 'none')
raise SystemExit(1 if fails else 0)

"""o1: transverse supertraces of theory B with explicit matrices (n = 1, 2), against closed forms.

(a) S(T) = Str[(-1)^F E(khat) e^{-TH}] = exp(-(khat^2/4w) coth wT), independent of n and of the direction of khat
(b) Str[(-1)^F E DD e^{-TH}] = 0 (odd number of DD), Str[(-1)^F E DD^2 e^{-TH}] = -S'(T)
(c) R_a(T) = Str[(-1)^F c_a E DD e^{-TH}] = -2i (khat_a/khat^2) S'(T), parallel to khat (n = 2, oblique khat)
(d) khat = 0: every level N >= 1 has zero supertrace with any function of DD^2 and with DD^2 inserted (exact pairing)
(e) level weights: per-level Str of E = c_N = e^{-lam/2} L_N^{(-1)}(lam); sum_N c_N q^N -> 0 for q -> 1 (Abel PV conditions)
(f) two insertions E(k1) e^{-t1 H} E(k2) e^{-t2 H}: closed form exp(-Q); small-T limit -> 1 when k1 + k2 = 0
    (net injected transverse momentum zero: UV not suppressed) and -> 0 otherwise
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from tf4_common import Transverse, S_closed, Sprime_closed, c_weights

fails = []


def check(name, ok, info=''):
    print(('PASS ' if ok else 'FAIL ') + name + ('  ' + info if info else ''))
    if not ok:
        fails.append(name)


w = 0.8
for n, Nb in ((1, 70), (2, 20)):
    tr = Transverse(n, Nb, w)
    kh = np.array([0.9, 0.0]) if n == 1 else np.array([0.7, -0.5])
    kh = kh[:n]
    k2 = float(kh @ kh)
    lam = k2 / (2 * w)
    E = tr.E(kh)
    for T in ((0.4, 1.0, 2.5) if n == 1 else (1.0, 2.5)):
        h = tr.heat(T)
        S_num = tr.str_(E @ h)
        S_cl = S_closed(T, lam, w)
        check(f'(a) n={n} T={T} S', abs(S_num - S_cl) < 1e-9, f'{S_num.real:.12f} vs {S_cl:.12f}')
        s1 = tr.str_(E @ tr.DD @ h)
        check(f'(b) n={n} T={T} Str[E DD e]=0', abs(s1) < 1e-10, f'{abs(s1):.1e}')
        s2 = tr.str_(E @ tr.DD @ tr.DD @ h)
        # DD^2 is spoiled only at the truncation edge, which heat() removes
        check(f'(b) n={n} T={T} Str[E DD^2 e]=-S\'', abs(s2 + Sprime_closed(T, lam, w)) < 1e-8,
              f'{s2.real:.12f} vs {-Sprime_closed(T, lam, w):.12f}')
        for a in range(n):
            Ra = tr.str_(tr.c[a] @ E @ tr.DD @ h)
            pred = -2j * kh[a] / k2 * Sprime_closed(T, lam, w)
            check(f'(c) n={n} T={T} R_{a}', abs(Ra - pred) < 1e-8, f'{Ra:.10f} vs {pred:.10f}')
    # (d) khat = 0: pairing
    E0 = tr.E(np.zeros(n))
    for T in ((0.6, 1.1) if n == 1 else (1.1, 1.6)):
        h = tr.heat(T)
        check(f'(d) n={n} T={T} Str[e]=1', abs(tr.str_(E0 @ h) - 1) < 1e-12)
        check(f'(d) n={n} T={T} Str[DD^2 e]=0', abs(tr.str_(tr.DD @ tr.DD @ h)) < 1e-10)
        if n == 2:
            for a in range(2):
                check(f'(d) n=2 T={T} Str[c_a DD e]=0 at khat=0', abs(tr.str_(tr.c[a] @ tr.DD @ h)) < 1e-10)
    # (e) level weights
    lev = np.round(tr.Hdiag / (2 * w)).astype(int)
    diagE = np.diag(tr.par @ E) * tr.keep
    cN = np.array([diagE[lev == N].sum() for N in range(8)])
    cpred = c_weights(lam, 7)
    check(f'(e) n={n} level weights c_N', np.allclose(cN, cpred, atol=1e-10),
          ' '.join(f'{x.real:+.6f}' for x in cN[:5]))

# (e') Abel sums of the closed-form weights (all moments vanish as q -> 1)
lam = 0.5
c = c_weights(lam, 12000)
N = np.arange(c.size)
ok = True
for q in (0.99, 0.997):
    s0 = np.sum(c * q**N)
    s1 = np.sum(c * N * q**N)
    print(f'     Abel: lam={lam} q={q}: sum c_N q^N = {s0:.3e}, sum N c_N q^N = {s1:.3e}  (exact S: {S_closed(-np.log(q)/2, lam, 1.0):.3e})')
    ok = ok and abs(s0) < 1e-10 and abs(s1) < 1e-8
check("(e') Abel sums of c_N and N c_N -> 0 (PV conditions)", ok)


# (e'') small lam: heavy weights spread to N ~ 1/lam (Mehler-Heine): c_N ~ -lam J_1(2 sqrt(N lam))/sqrt(N lam) e^{-lam/2}
from scipy.special import j1
lam = 1e-3
cN = c_weights(lam, 6000)
okMH = True
for N in (300, 1000, 3000, 6000):
    mh = -lam * j1(2 * np.sqrt(N * lam)) / np.sqrt(N * lam) * np.exp(-lam / 2)
    print(f'     lam=1e-3, N={N}: c_N = {cN[N]:+.6e}, Mehler-Heine {mh:+.6e}')
    okMH = okMH and abs(cN[N] - mh) < 0.02 * abs(mh) + 1e-8
check("(e'') heavy weights at N ~ 1/lam follow Mehler-Heine", okMH)

# (f) two insertions, n = 1: closed form (trackF.tex eq. for T_0 with (-1)^F) and the small-T limit
tr = Transverse(1, 90, w)
def Q2(ka, kb, t1, t2):
    # Str[(-1)^F E(ka) e^{-t1 H} E(kb) e^{-t2 H}]; trackF.tex: E'^dag = E(-k'), so k' = -kb
    kp = -kb
    u1, u2 = np.exp(-2 * w * t1), np.exp(-2 * w * t2)
    q = u1 * u2
    return ((ka**2 + kp**2) * (1 + q) - 2 * ka * kp * (u1 + u2)) / (4 * w * (1 - q))
for (ka, kb) in ((0.8, -0.8), (0.8, -0.3), (0.6, 0.4)):
    for (t1, t2) in ((0.3, 0.5), (1.0, 0.2)):
        num = tr.str_(tr.E(np.array([ka])) @ tr.heat(t1) @ tr.E(np.array([kb])) @ tr.heat(t2))
        cl = np.exp(-Q2(ka, kb, t1, t2))
        check(f'(f) two E: k=({ka},{kb}) t=({t1},{t2})', abs(num - cl) < 1e-9, f'{num.real:.10f} vs {cl:.10f}')
print('     small-T behaviour of the closed form (t1 = t2 = T/2):')
for (ka, kb) in ((0.8, -0.8), (0.8, -0.3)):
    vals = [np.exp(-Q2(ka, kb, T / 2, T / 2)) for T in (1e-1, 1e-2, 1e-3)]
    print(f'       k=({ka},{kb}), K=ka+kb={ka+kb:+.2f}:  ' + '  '.join(f'{v:.6f}' for v in vals))
check('(f) K=0: Str -> 1 as T -> 0', abs(np.exp(-Q2(0.8, -0.8, 5e-4, 5e-4)) - 1) < 1e-3)
check('(f) K!=0: Str -> 0 as T -> 0', np.exp(-Q2(0.8, -0.3, 5e-4, 5e-4)) < 1e-10)

print('\nFAILURES:', fails if fails else 'none')
raise SystemExit(1 if fails else 0)

"""refF11 fock_check: own truncated Fock matrices (n = 1) against the transverse factors used in ev.py:
W^EE, W^cc (closed forms + -d/dt for DD^2), odd-arc zeros, and the LL factors T_ij computed DIRECTLY with the
operators kh.c E and -kh.c E^dag (no commutator identity used).  DD = sqrt(2w)(psi^dag a + psi a^dag), c = psi^dag - psi,
x = (a + a^dag)/sqrt(2w), Str = Tr (-1)^F.
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.linalg import expm
import ev

NB = 90; w = 0.7; kh = 1.3
b = np.diag(np.sqrt(np.arange(1, NB)), 1)
f = np.array([[0., 1.], [0., 0.]])
A = np.kron(b, np.eye(2)); Ps = np.kron(np.eye(NB), f)
DD = np.sqrt(2 * w) * (Ps.T @ A + Ps @ A.T)
c = Ps.T - Ps
x = (A + A.T) / np.sqrt(2 * w)
Fp = np.kron(np.eye(NB), np.diag([1., -1.]))
E = expm(1j * kh * x); Ed = expm(-1j * kh * x)
H = 2 * w * np.diag(np.kron(np.arange(NB), np.ones(2)) + np.kron(np.ones(NB), np.array([0., 1.])))   # exact DD^2 = 2w(N_B + N_F)
# keep only states well below the cutoff via heat kernels (truncation acts at level ~NB)
fails = []
mp = np.linalg.matrix_power
for tA, tB in ((0.45, 0.8), (1.1, 0.35), (0.6, 0.6)):
    eA = expm(-tA * H); eB = expm(-tB * H)
    def Wn(V1, V2, a, b_):
        return np.trace(Fp @ V1 @ mp(DD, a) @ eA @ V2 @ mp(DD, b_) @ eB)
    for typ, V1, V2 in (('EE', E, Ed), ('cc', c @ E, c @ Ed)):
        for a in range(5):
            for b_ in range(5):
                num = Wn(V1, V2, a, b_)
                ref = ev.Wg(typ, a, b_, np.array(tA), np.array(tB), kh * kh, w, 1.0)
                err = abs(num - ref)
                if err > 1e-8 * max(1, abs(ref)):
                    fails.append((typ, a, b_, tA, tB, num, ref))
    V1T = kh * c @ E; V2T = -kh * c @ Ed
    for part, (V1, V2) in {(0, 0): (E, Ed), (1, 0): (V1T, Ed), (0, 1): (E, V2T), (1, 1): (V1T, V2T)}.items():
        for a in range(4):
            for b_ in range(4):
                num = Wn(V1, V2, a, b_)
                ref = ev.Tfac('LL', part, a, b_, np.array(tA), np.array(tB), kh * kh, w)
                if abs(num - ref) > 1e-8 * max(1, abs(ref)):
                    fails.append(('LL', part, a, b_, tA, tB, num, ref))
print('commutator check |kh c E + i[DD,E]| on low block:',
      np.abs((kh * c @ E + 1j * (DD @ E - E @ DD))[:40, :40]).max())
print('checks: 3 x (2 x 25 + 4 x 16) =', 3 * (50 + 64), ' failures:', len(fails))
for fl in fails[:10]:
    print('FAIL', fl)
sys.exit(1 if fails else 0)

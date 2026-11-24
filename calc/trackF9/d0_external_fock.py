"""d0 (Track F9): Fock-matrix algebra for the external-line delta-omega term (Lemma D1 of the note), n = 1, 2.
  (A1) X|0> = sqrt(w/2) F1, F1 = sum_a a_a^dag psi_a^dag |0>, H F1 = 4w F1, <F1|X|0> = n sqrt(w/2);
  (A2) -(1/w) DD H^{-1} X |0> = d|0_w>/dw: the zero mode of DD + (dw/w) X is |0_{w+dw}> (finite difference of the
       numerical zero mode of DD_w = c.d + (w/w0) X_{w0} in the fixed Fock basis of w0).
usage: python3 -I d0_external_fock.py
"""
import sys
import numpy as np

ok = True


def check(name, good, info=''):
    global ok
    ok &= bool(good)
    print(('PASS ' if good else 'FAIL ') + name + ('  ' + info if info else ''), flush=True)


# ------------------------------------------------------------------ (A1), (A2): Fock algebra
def build(n, NB, w):
    b = np.diag(np.sqrt(np.arange(1, NB)), 1)
    Ib, If = np.eye(NB), np.eye(2)
    f = np.array([[0., 1.], [0., 0.]]); Z = np.diag([1., -1.])

    def kl(ms):
        out = np.array([[1.]])
        for m in ms:
            out = np.kron(out, m)
        return out
    A, Psi = [], []
    for a in range(n):
        ob, of = [], []
        for c in range(n):
            ob += [b if c == a else Ib, If]
            of += [Ib, f if c == a else (Z if c < a else If)]
        A.append(kl(ob)); Psi.append(kl(of))
    DD = sum(np.sqrt(2 * w) * (P.T @ a + P @ a.T) for a, P in zip(A, Psi))
    X = sum(w * (a + a.T) / np.sqrt(2 * w) @ (P.T + P) for a, P in zip(A, Psi))
    H = 2 * w * (sum(a.T @ a for a in A) + sum(P.T @ P for P in Psi))
    return A, Psi, DD, X, H


w0 = 0.8
for n, NB in ((1, 60), (2, 24)):
    A, Psi, DD, X, H = build(n, NB, w0)
    vac = np.zeros(DD.shape[0]); vac[0] = 1.0
    F1 = sum(a.T @ P.T for a, P in zip(A, Psi)) @ vac
    Xv = X @ vac
    check(f'n={n} (A1) X|0> = sqrt(w/2) F1, H F1 = 4w F1, <F1|X|0> = n sqrt(w/2)',
          np.abs(Xv - np.sqrt(w0 / 2) * F1).max() < 1e-12 and np.abs(H @ F1 - 4 * w0 * F1).max() < 1e-12
          and abs(F1 @ Xv - n * np.sqrt(w0 / 2)) < 1e-12)
    pert = -(1 / w0) * DD @ Xv / (4 * w0)           # -(1/w) DD H^{-1} X|0>

    def zero_mode(wv):
        Dw = (DD - X) + (wv / w0) * X               # DD_w = c.d + (w/w0) X_{w0}, exact in the fixed Fock basis
        ev, U = np.linalg.eigh(Dw @ Dw)
        # the boson truncation adds spurious null vectors at the cutoff: take the null vector along the Fock vacuum
        null = U[:, ev < 1e-9]
        v = null @ (null.T @ vac)
        v /= np.linalg.norm(v)
        return v * np.sign(v[0]), np.linalg.norm(Dw @ v)
    h = 1e-3
    vp, e_p = zero_mode(w0 * (1 + h)); vm, e_m = zero_mode(w0 * (1 - h))
    fd = (vp - vm) / (2 * h * w0)
    check(f'n={n} (A2) -(1/w) DD H^-1 X|0> = d|0_w>/dw (finite difference of the numerical zero mode)',
          np.abs(fd - pert).max() < 1e-5 and max(abs(e_p), abs(e_m)) < 1e-8,
          f'max dev {np.abs(fd - pert).max():.1e}; |pert| = {np.linalg.norm(pert):.4f}; |DD_w v| {max(abs(e_p), abs(e_m)):.1e}')

print('\nALL OK' if ok else '\nFAILURE')
sys.exit(0 if ok else 1)

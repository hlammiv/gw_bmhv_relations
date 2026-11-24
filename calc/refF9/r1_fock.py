"""refF9 r1 (referee, independent of calc/trackF7 and calc/trackF4 code): transverse factors of the two-loop
Khat = 0 fermion loop of theory B from explicit truncated Fock matrices.

One direction: boson a (truncated at NB), fermion psi.  Multi-direction: Jordan-Wigner fermions.
  DD = sqrt(2w) sum_a (psi_a^dag a_a + psi_a a_a^dag),  H = DD^2,  c_a = psi_a^dag - psi_a,
  E(kh) = exp(i kh . xhat),  xhat_a = (a_a + a_a^dag)/sqrt(2w),  Str = Tr (-1)^F.
Checks the worker's closed forms (trackF_twoloop_odd.tex, Prop. 1):
  W^EE_00 = exp[-lam (1-u)(1-v)/(1-uv)], W^cc_00 = n (v-u)/(1-uv) W^EE_00, W_11 = 0 (EE and cc), lam = kh^2/2w,
and H-insertions as -d/dt (finite differences).  Also: level decomposition.  Arcs are functions of DD, so in the
DD eigenbasis  W[f_A, f_B] = sum_{mu,nu} M_{mu nu} f_A(mu) f_B(nu)  with M_{mu nu} = <nu|(-1)^F V1|mu><mu|V2|nu>.
W_11 = 0 for all t  <=>  M is even under mu -> -mu (at fixed nu) after summing degenerate states.
usage: python3 -I r1_fock.py
"""
import numpy as np
from scipy.linalg import expm, eigh

fails = []


def check(name, ok, info=''):
    print(('PASS ' if ok else 'FAIL ') + name + ('  ' + info if info else ''), flush=True)
    if not ok:
        fails.append(name)


def build(n, NB, w):
    b = np.diag(np.sqrt(np.arange(1, NB)), 1)          # boson annihilator
    Ib = np.eye(NB)
    f = np.array([[0., 1.], [0., 0.]])                  # fermion annihilator on (|0>,|1>)
    Z = np.diag([1., -1.])
    If = np.eye(2)
    # site ordering: (boson_1, fermion_1, boson_2, fermion_2, ...)
    def kron_list(ms):
        out = np.array([[1.]])
        for m in ms:
            out = np.kron(out, m)
        return out
    A, Psi = [], []
    for a in range(n):
        ops_b, ops_f = [], []
        for c in range(n):
            ops_b += [b if c == a else Ib, If]
            # JW: Z string on fermions of earlier directions
            fb = f if c == a else (Z if c < a else If)
            ops_f += [Ib, fb]
        A.append(kron_list(ops_b))
        Psi.append(kron_list(ops_f))
    dim = A[0].shape[0]
    DD = sum(np.sqrt(2 * w) * (P.conj().T @ a + P @ a.conj().T) for a, P in zip(A, Psi))
    NF = sum(P.conj().T @ P for P in Psi)
    F = np.diag(np.round(np.diag(NF)).astype(int) % 2 * -2 + 1).astype(float)    # (-1)^F
    NBop = sum(a.conj().T @ a for a in A)
    c = [P.conj().T - P for P in Psi]
    X = [(a + a.conj().T) / np.sqrt(2 * w) for a in A]
    return dict(A=A, Psi=Psi, DD=DD, F=F, c=c, X=X, NB=NBop, NF=NF, dim=dim)


def Eop(S, kh):
    G = sum(k * x for k, x in zip(kh, S['X']))
    return expm(1j * G)


def closed(tA, tB, lam, w, n):
    u, v = np.exp(-2 * w * tA), np.exp(-2 * w * tB)
    W = np.exp(-lam * (1 - u) * (1 - v) / (1 - u * v))
    return W, n * (v - u) / (1 - u * v) * W


w = 0.7
import sys
CASES = ((1, 60, ((0.35, 0.8), (1.3, 0.4), (0.6, 0.6))), (2, 16, ((0.9, 1.2), (1.5, 0.8))))
if len(sys.argv) > 1:
    CASES = [c for c in CASES if c[0] == int(sys.argv[1])]
for n, NB, TT in CASES:
    S = build(n, NB, w)
    DD, F = S['DD'], S['F']
    # truncation: H = DD^2 equals 2w(NB+NF) only below the cutoff; restrict heat kernels to the low part by large tA,tB
    Hex = 2 * w * (S['NB'] + S['NF'])
    kh = np.array([1.1] + [0.0] * (n - 1))
    lam = kh @ kh / (2 * w)
    E, Ei = Eop(S, kh), Eop(S, -kh)
    def heat(t):
        return np.diag(np.exp(-t * np.diag(Hex)))
    def Str(M):
        return np.trace(F @ M)
    # sanity: DD^2 = Hex away from the truncation edge
    lowmask = np.diag(Hex) < 2 * w * (NB - 3)
    dd2 = (DD @ DD - Hex)[np.ix_(lowmask, lowmask)]
    check(f'n={n}: DD^2 = 2w(N_B+N_F) below cutoff', np.abs(dd2).max() < 1e-9)
    for (tA, tB) in TT:
        hA, hB = heat(tA), heat(tB)
        Wc, Ccl = closed(tA, tB, lam, w, n)
        ee = Str(E @ hA @ Ei @ hB)
        cc = sum(Str(ca @ E @ hA @ ca @ Ei @ hB) for ca in S['c'])
        check(f'n={n} t=({tA},{tB}) W^EE_00', abs(ee - Wc) < 1e-8, f'{ee.real:.10f} vs {Wc:.10f}')
        check(f'n={n} t=({tA},{tB}) W^cc_00 (sum_a)', abs(cc - Ccl) < 1e-8, f'{cc.real:.10f} vs {Ccl:.10f}')
        ee11 = Str(E @ DD @ hA @ Ei @ DD @ hB)
        cc11 = sum(Str(ca @ E @ DD @ hA @ ca @ Ei @ DD @ hB) for ca in S['c'])
        check(f'n={n} t=({tA},{tB}) W^EE_11 = 0', abs(ee11) < 1e-8, f'{abs(ee11):.1e}')
        check(f'n={n} t=({tA},{tB}) W^cc_11 = 0', abs(cc11) < 1e-8, f'{abs(cc11):.1e}')
        ee31 = Str(E @ DD @ DD @ DD @ hA @ Ei @ DD @ hB)
        check(f'n={n} t=({tA},{tB}) W^EE_31 = 0', abs(ee31) < 1e-7, f'{abs(ee31):.1e}')
        # H insertions = -d/dt of the closed form
        h = 1e-4
        for (mA, mB) in ((2, 0), (0, 2), (2, 2)):
            MA = DD @ DD if mA else np.eye(S['dim'])
            MB = DD @ DD if mB else np.eye(S['dim'])
            ee2 = Str(E @ MA @ hA @ Ei @ MB @ hB)
            cc2 = sum(Str(ca @ E @ MA @ hA @ ca @ Ei @ MB @ hB) for ca in S['c'])
            def fd(i):
                def g(a, b):
                    return closed(a, b, lam, w, n)[i]
                dA = (lambda a, b: -(g(a + h, b) - g(a - h, b)) / (2 * h)) if mA else g
                dB = (lambda a, b: -(dA(a, b + h) - dA(a, b - h)) / (2 * h)) if mB else dA
                return dB(tA, tB)
            check(f'n={n} t=({tA},{tB}) m=({mA},{mB}) EE vs -d/dt', abs(ee2 - fd(0)) < 1e-5, f'{ee2.real:.7f} vs {fd(0):.7f}')
            check(f'n={n} t=({tA},{tB}) m=({mA},{mB}) cc vs -d/dt', abs(cc2 - fd(1)) < 1e-5, f'{cc2.real:.7f} vs {fd(1):.7f}')
    # ---- level decomposition: eigenbasis of DD restricted to low levels
    ev, U = eigh(DD)
    keep = np.abs(ev) ** 2 < 2 * w * min(NB - 4, 8) + 1e-9
    # project on low-H subspace consistently: use exact Hex eigenvalue to group
    Ul = U[:, keep]
    mu = ev[keep]
    Fl = Ul.conj().T @ F @ Ul
    El = Ul.conj().T @ E @ U     # rows: low states; we need <nu|F E|mu><mu|Ei|nu> with mu,nu low
    Ell = Ul.conj().T @ E @ Ul
    Eill = Ul.conj().T @ Ei @ Ul
    FE = Ul.conj().T @ F @ E @ Ul
    M = (FE.T * Eill).real    # M[mu,nu] = <nu|F E|mu> <mu|Ei|nu>
    M = FE.T * Eill
    # evenness: sum over degenerate states with eigenvalue +m vs -m
    levels = np.round(mu ** 2 / (2 * w)).astype(int)
    sg = np.sign(np.round(mu, 9))
    maxdev = 0.0
    for NA in range(0, 5):
        for NBl in range(0, 5):
            blk = {}
            for sa in (-1, 0, 1):
                for sb in (-1, 0, 1):
                    ia = (levels == NA) & (sg == sa)
                    ib = (levels == NBl) & (sg == sb)
                    if ia.any() and ib.any():
                        blk[(sa, sb)] = M[np.ix_(ia, ib)].sum()
            if NA > 0:
                for sb in set(k[1] for k in blk):
                    maxdev = max(maxdev, abs(blk.get((1, sb), 0) - blk.get((-1, sb), 0)))
            if NBl > 0:
                for sa in set(k[0] for k in blk):
                    maxdev = max(maxdev, abs(blk.get((sa, 1), 0) - blk.get((sa, -1), 0)))
    check(f'n={n}: EE level weights even in each arc mass sign (levels<5)', maxdev < 1e-8, f'max dev {maxdev:.1e}')
print('\nall passed' if not fails else f'\nFAILED: {fails}')
raise SystemExit(1 if fails else 0)

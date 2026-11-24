"""R1 (referee 3): brute-force check of the transverse traces T0, Str, T1 of trackF.tex Sec. 6.1 at n = 1, 2.

Independent of calc/trackF/h1: no Fock basis, no Jordan-Wigner.  Real-space periodic grid with spectral (Fourier)
derivative, gamma-matrix representation of the 2n real Clifford generators c_a (c^2=-1), h_a (h^2=+1),
    DD = sum_a c_a d_a + w x_a h_a      (real symmetric),      H = DD^2,
heat kernels from a dense eigendecomposition of DD itself (so H = 2w(N_B+N_F) is not assumed; the level multiplicities are output).
The index-0 lattice artefacts (spurious wrong-chirality sector) are removed by an exact projector, see below.
Claims:  T0  = Tr[E e1 E'^+ e2]        = coth^n(wT) exp(-Q)
         Str = Tr[G E e1 E'^+ e2]      = exp(-Q)            (G = grading, +1 on the zero mode)
         T1  = Tr[E DD e1 E'^+ DD e2]  = T0 (2wq/(1+q)) { 2n/(1-q) + [2(u1+u2) ka.kb - (1+q)(ka^2+kb^2)]/(1-q)^2 }
generic khat != khat' (oblique at n = 2).
"""
import sys, numpy as np

def closed(n, w, kh, khp, t1, t2):
    T = t1 + t2; q = np.exp(-2*w*T); u1 = np.exp(-2*w*t1); u2 = np.exp(-2*w*t2)
    Q = ((kh@kh + khp@khp)*(1+q) - 2*(kh@khp)*(u1+u2))/(4*w*(1-q))
    T0 = ((1+q)/(1-q))**n*np.exp(-Q)
    ka, kb = kh/np.sqrt(2*w), khp/np.sqrt(2*w)
    T1 = T0*(2*w*q/(1+q))*(2*n/(1-q) + (2*(u1+u2)*(ka@kb) - (1+q)*(ka@ka+kb@kb))/(1-q)**2)
    return T0, np.exp(-Q), T1

def dmat(N, L):
    """Fourier spectral first-derivative matrix, N even, period L (real antisymmetric)."""
    j = np.arange(N); d = j[:, None] - j[None, :]
    with np.errstate(divide='ignore', invalid='ignore'):
        D = 0.5*(-1.0)**d/np.tan(np.pi*d/N)
    D[d == 0] = 0.0
    return D*(2*np.pi/L)

sx = np.array([[0, 1.], [1, 0]]); sz = np.diag([1., -1.]); isy = np.array([[0, 1.], [-1, 0]]); I2 = np.eye(2)
w = 0.8; ok = True
cases = [(1, 160, 40.0, np.array([0.9]), np.array([-0.6])),
         (1, 160, 40.0, np.array([1.3]), np.array([0.45])),
         (2, 40, 20.0, np.array([0.7, 0.3]), np.array([-0.2, 0.8])),
         (2, 40, 20.0, np.array([0.5, -0.9]), np.array([0.6, 0.35]))]
cache = {}
for n, N, L, kh, khp in cases:
    x1 = (np.arange(N) - N/2)*L/N; D1 = dmat(N, L)
    if n == 1:
        c = [isy]; h = [sz]; G = sx
        key = (1, N)
        if key not in cache:
            DD = np.kron(D1, c[0]) + w*np.kron(np.diag(x1), h[0])
            cache[key] = np.linalg.eigh(DD)
        X = [x1]
    else:
        c = [np.kron(isy, I2), np.kron(sx, isy)]; h = [np.kron(sz, I2), np.kron(sx, sz)]
        G = c[0]@h[0]@c[1]@h[1]
        IN = np.eye(N)
        key = (2, N)
        if key not in cache:
            DD = (np.kron(np.kron(D1, IN), c[0]) + np.kron(np.kron(IN, D1), c[1])
                  + w*np.kron(np.kron(np.diag(x1), IN), h[0]) + w*np.kron(np.kron(IN, np.diag(x1)), h[1]))
            assert abs(DD - DD.T).max() < 1e-12
            cache[key] = np.linalg.eigh(DD)
        X = [np.repeat(x1, N), np.tile(x1, N)]
    lam, V = cache[key]
    dS = len(c[0])
    # Clifford sanity
    for a in range(n):
        assert np.allclose(c[a]@c[a], -np.eye(dS)) and np.allclose(h[a]@h[a], np.eye(dS))
        assert np.allclose(G@c[a] + c[a]@G, 0) and np.allclose(G@h[a] + h[a]@G, 0)
    # keep modes that matter
    keep = lam**2 < 80.0
    lam_k = lam[keep]; Vk = V[:, keep]
    # A finite hermitian matrix odd under the grading has index 0, so each one-dimensional factor c_a d_a + w x_a h_a
    # carries one spurious null vector z_spur(x_a) of the wrong chirality c_a h_a = +1 (a delocalised lattice artefact; the
    # physical zero mode has c_a h_a = 2N_a - 1 = -1).  For n = 2 it comes with a whole spurious tower (z_spur in one direction
    # times oscillator states in the other).  P_a = 1 - |z_spur><z_spur|_a (1 + c_a h_a)/2 commutes with DD (DD_b, b != a,
    # commutes with c_a h_a and anticommutes with DD_a), so the physical sector is the range of P = prod_a P_a and
    # Tr_phys[E f(DD) E'^+ g(DD)] = Tr[(P E P) f (P E'^+ P) g].
    if (N, 'z') not in cache:
        l1, V1 = np.linalg.eigh(np.kron(D1, isy) + w*np.kron(np.diag(x1), sz))
        nul = V1[:, abs(l1) < 1e-9]; assert nul.shape[1] == 2
        prof = nul.reshape(N, 2, 2)                                  # (x, spinor, mode)
        assert np.allclose((isy@sz)@np.array([1., -1.]), np.array([1., -1.]))      # (1,-1) is the c h = +1 spinor
        zs = np.einsum('xsm,s->xm', prof, np.array([1., -1.])/np.sqrt(2))  # wrong-chirality component (c h = +1)
        u, sv, vt = np.linalg.svd(zs, full_matrices=False); assert abs(sv[0]-1) < 1e-9 and sv[1] < 1e-9
        cache[(N, 'z')] = u[:, 0]
    zsp = cache[(N, 'z')]
    def Pphys(M):
        m = M.shape[1]; A = M.reshape((N,)*n + (dS, m)).copy()
        for a in range(n):
            Pi = (np.eye(dS) + c[a]@h[a])/2
            comp = np.tensordot(zsp, A, axes=([0], [a]))             # contract x_a with z_spur -> axes (other x, spinor, m)
            comp = np.einsum('st,...tm->...sm', Pi, comp)
            A = A - np.moveaxis(np.multiply.outer(zsp, comp), 0, a)
        return A.reshape(M.shape)
    dS = len(c[0])
    Vk = Pphys(Vk); nspur = int(round(Vk.shape[1] - np.sum(Vk*Vk)))
    ph = sum(kh[a]*X[a] for a in range(n)); php = sum(khp[a]*X[a] for a in range(n))
    Ed = np.repeat(np.exp(1j*ph), dS); Epd = np.repeat(np.exp(-1j*php), dS)        # E, E'^dagger (diagonal)
    Gap = lambda M: (M.reshape(len(ph), dS, -1).transpose(0, 2, 1) @ G.T).transpose(0, 2, 1).reshape(M.shape)   # (1 x G) M
    # matrices in the eigenbasis
    Em = Vk.T @ (Ed[:, None]*Vk); Epm = Vk.T @ (Epd[:, None]*Vk); GEm = Vk.T @ Gap(Ed[:, None]*Vk)
    nrm = np.sum(Vk*Vk, axis=0)
    # spectrum check: lam^2 in 2w * integers, zero mode unique, grading of the zero mode
    nulls = np.where(abs(lam_k) < 1e-9)[0]; g0 = sum((Vk[:, i] @ Gap(Vk[:, [i]]))[0] for i in nulls)   # = grading of the one physical zero mode
    r2zero = sum(Vk[:, i] @ (np.repeat(sum(Xa**2 for Xa in X), dS)*Vk[:, i]) for i in nulls)
    order = np.argsort(lam_k**2); cum = np.cumsum(nrm[order]); low = np.array([np.sum(nrm[np.abs(lam_k**2/(2*w) - j) < 1e-6]) for j in range(5)])
    sgnG = np.sign(g0)
    dev = np.zeros(3)
    for t1, t2 in [(0.9, 0.5), (0.5, 1.3), (0.6, 0.6), (1.1, 0.25)]:
        e1 = np.exp(-t1*lam_k**2); e2 = np.exp(-t2*lam_k**2)
        T0b = np.einsum('ij,j,ji,i->', Em, e1, Epm, e2)
        Strb = sgnG*np.einsum('ij,j,ji,i->', GEm, e1, Epm, e2)
        T1b = np.einsum('ij,j,ji,i->', Em, lam_k*e1, Epm, lam_k*e2)
        T0, St, T1 = closed(n, w, kh, khp, t1, t2)
        dev = np.maximum(dev, [abs(T0b/T0 - 1), abs(Strb/St - 1), abs(T1b/T1 - 1)])
    good = bool(np.all(dev < 1e-7)); ok &= good
    print(f"n={n} khat={kh} khat'={khp}: physical multiplicities of levels DD^2/2w = 0..4: {np.round(low, 6)}; spurious states projected out (lam^2<80): {nspur}; zero mode <r^2>={r2zero:.6f} (n/2w={n/(2*w):.6f}), <0|G|0>={g0:+.6f}")
    print(f"    max rel dev  T0 {dev[0]:.1e}   Str {dev[1]:.1e}   T1 {dev[2]:.1e}   {'OK' if good else 'FAIL'}")
print("\nALL OK" if ok else "\nFAILURE"); sys.exit(0 if ok else 1)

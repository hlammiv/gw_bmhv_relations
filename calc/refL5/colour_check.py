"""refL5: explicit SU(N) check of the colour factors used by hand in gen.py / run_gluon.py (fundamental rep,
Tr T^a T^b = delta/2 = S2 delta)."""
import numpy as np
def sun(N):
    Ts = []
    for i in range(N):
        for j in range(i + 1, N):
            m = np.zeros((N, N), complex); m[i, j] = m[j, i] = .5; Ts.append(m)
            m = np.zeros((N, N), complex); m[i, j] = -.5j; m[j, i] = .5j; Ts.append(m)
    for k in range(1, N):
        m = np.zeros((N, N), complex); m[:k, :k] = np.eye(k); m[k, k] = -k; Ts.append(m / np.sqrt(2 * k * (k + 1)))
    T = np.array(Ts)
    f = -2j * np.einsum('aij,bjk,cki->abc', T, np.einsum('bij->bij', T), T) + 2j * np.einsum('bij,ajk,cki->abc', T, T, T)
    return T, f.real
ok = True
for N in (2, 3, 4, 5):
    T, f = sun(N); C2 = (N * N - 1) / (2 * N); CA = N; S2 = .5; na = N * N - 1
    ab = np.einsum('xij,ajk,xkl->ail', T, T, T)
    ok &= np.allclose(ab, (C2 - CA / 2) * T)
    na_ = np.einsum('axy,yij,xjk->aik', f, T, T)
    ok &= np.allclose(na_, -0.5j * CA * T)
    trf = np.einsum('aij,xjk,yki->axy', T, T, T)
    ok &= np.allclose(trf - np.einsum('aij,yjk,xki->axy', T, T, T), 1j * S2 * f)   # f-part: Tr(axy)-Tr(ayx) = i S2 f
    g1 = np.einsum('aij,xjk,bkl,xli->ab', T, T, T, T)
    ok &= np.allclose(g1, (C2 - CA / 2) * S2 * np.eye(na))
    g2 = np.einsum('aij,bjk,xkl,xli->ab', T, T, T, T)
    ok &= np.allclose(g2, C2 * S2 * np.eye(na))
print('colour factors (T^xT^aT^x, f^{axy}T^yT^x, triangle f-part, gluon C2S2 graphs) for N=2..5:', 'PASS' if ok else 'FAIL')

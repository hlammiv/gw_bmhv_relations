# Referee J13c: explicit SU(N) colour factors of the two-loop quark self-energy / vertex topologies
# Peskin convention [T^a,T^b] = i f^{abc} T^c, tr T^a T^b = delta/2.
import numpy as np
def gens(N):
    T = []
    for i in range(N):
        for j in range(i+1, N):
            m = np.zeros((N, N), complex); m[i, j] = m[j, i] = 0.5; T.append(m)
            m = np.zeros((N, N), complex); m[i, j] = -0.5j; m[j, i] = 0.5j; T.append(m)
    for k in range(1, N):
        m = np.zeros((N, N), complex)
        for i in range(k): m[i, i] = 1
        m[k, k] = -k; m *= 1/np.sqrt(2*k*(k+1)); T.append(m)
    return np.array(T)
for N in (2, 3, 4):
    T = gens(N); n = len(T)
    f = np.zeros((n, n, n))
    for a in range(n):
        for b in range(n):
            c = T[a]@T[b] - T[b]@T[a]
            for e in range(n): f[a, b, e] = (np.trace(c@T[e])*2/1j).real
    CF = (N*N-1)/(2*N); CA = N
    R = sum(T[a]@T[b]@T[b]@T[a] for a in range(n) for b in range(n))
    X = sum(T[b]@T[a]@T[b]@T[a] for a in range(n) for b in range(n))
    V = sum(f[a, b, c]*T[c]@T[b]@T[a] for a in range(n) for b in range(n) for c in range(n))
    G = sum(f[a, c, d]*f[b, c, d]*T[a]@T[b] for a in range(n) for b in range(n) for c in range(n) for d in range(n))
    H = sum(f[d, a, c]*f[c, b, d]*T[b]@T[a] for a in range(n) for b in range(n) for c in range(n) for d in range(n))
    print(N, 'R/CF^2', R[0, 0]/CF**2, 'X/(CF(CF-CA/2))', X[0, 0]/(CF*(CF-CA/2)), 'T: f^{abc}T^cT^bT^a/(CA CF)', V[0, 0]/(CA*CF),
          'G/(CA CF)', G[0, 0]/(CA*CF), 'H/(CA CF)', H[0, 0]/(CA*CF))
# output (2026-11-21): R 1, X 1, T -0.5i, G 1, H -1 for N = 2, 3, 4

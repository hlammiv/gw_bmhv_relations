"""Track B, Sec. 9: the 'would it fail for another regulator?' test.

Lattice WILSON fermions (which famously do NOT have Luescher's symmetry in any useful sense) satisfy every
algebraic identity of step 1 once R is allowed to be nonlocal:  R_W := g5{g5,S_W},  ghat5 := g5(1 - R_W D_W).
4D lattice, 4x4 gammas, random U(1) links, Wilson parameter r = 1, small bare mass to avoid accidental zero modes.
Also: free R_W(p) = 2 W(p) / (sum_mu sin^2 p_mu + W(p)^2),  W = sum_mu (1 - cos p_mu)  -- the same resolvent form as
BMHV, R = 2 (i phat-slash)/( (i pbar-slash)^2 + (i phat-slash)^2 ), with the Wilson term in the role of i phat-slash.
"""
import numpy as np, itertools
from bmhv import clifford
rng = np.random.default_rng(2)
g = clifford(4); g5 = g[0] @ g[1] @ g[2] @ g[3]; L = 4
sites = list(itertools.product(range(L), repeat=4)); idx = {s: i for i, s in enumerate(sites)}; V = len(sites)
def wilson(theta, m0=0.05):
    D = np.zeros((V * 4, V * 4), complex)
    for s in sites:
        i = idx[s]; D[i*4:(i+1)*4, i*4:(i+1)*4] += (4 + m0) * np.eye(4)
        for mu in range(4):
            f = list(s); f[mu] = (f[mu] + 1) % L; f = idx[tuple(f)]; b = list(s); b[mu] = (b[mu] - 1) % L; b = idx[tuple(b)]
            D[i*4:(i+1)*4, f*4:(f+1)*4] += 0.5 * np.exp(1j * theta[mu][i]) * (g[mu] - np.eye(4))
            D[i*4:(i+1)*4, b*4:(b+1)*4] += 0.5 * np.exp(-1j * theta[mu][b]) * (-g[mu] - np.eye(4))
    return D
G5 = np.kron(np.eye(V), g5); I = np.eye(4 * V); nrm = lambda M: np.abs(M).max()
D = wilson(0.6 * rng.normal(size=(4, V))); S = np.linalg.inv(D); R = G5 @ (G5 @ S + S @ G5); gh = G5 @ (I - R @ D)
checks = {"GW: {g5,D_W} = D_W g5 R_W D_W": nrm(G5 @ D + D @ G5 - D @ G5 @ R @ D), "[R_W,g5]=0": nrm(R @ G5 - G5 @ R),
          "ghat5^2 = 1": nrm(gh @ gh - I), "D_W ghat5 = -g5 D_W": nrm(D @ gh + G5 @ D)}
for k, v in checks.items():
    print(f"  {k:40s} {v:.2e}"); assert v < 1e-9
blk = lambda M, s, t: M[idx[s]*4:(idx[s]+1)*4, idx[t]*4:(idx[t]+1)*4]
o = (0, 0, 0, 0)
print("  nonlocality of R_W: |R_W(0,x)| at x=(1,0,0,0),(2,0,0,0),(2,2,2,2):",
      ", ".join(f"{nrm(blk(R, o, x)):.3e}" for x in ((1, 0, 0, 0), (2, 0, 0, 0), (2, 2, 2, 2))), " (a GW operator would give R = a*delta)")
assert nrm(blk(R, o, (2, 2, 2, 2))) > 1e-6
# free field: closed form of R_W(p)
D0 = wilson(np.zeros((4, V)), m0=0.3); R0 = G5 @ (G5 @ np.linalg.inv(D0) + np.linalg.inv(D0) @ G5)
worst = 0
for nvec in itertools.product(range(L), repeat=4):
    p = 2 * np.pi * np.array(nvec) / L
    ph = np.array([np.exp(1j * p @ np.array(s)) for s in sites]) / np.sqrt(V)
    Rp = sum(np.conj(ph[i]) * ph[j] * R0[i*4:(i+1)*4, j*4:(j+1)*4] for i in (0,) for j in range(V)) * V   # translation invariance
    W = 0.3 + np.sum(1 - np.cos(p)); s2 = np.sum(np.sin(p) ** 2)
    worst = max(worst, nrm(Rp - 2 * W / (s2 + W * W) * np.eye(4)))
print(f"  free R_W(p) = 2W/(sin^2+W^2): max deviation {worst:.1e}"); assert worst < 1e-10
print("WILSON FERMIONS PASS THE STEP-1 'GW' TEST  =>  the test has no content without locality of R")

"""Referee J6d: (a) evanescent projection constants of the explicit-matrix per-line projection (compare worker's
b3_proj: HV tau = 1, NDR 4 + 3 nh crossed, 16 + 3 nh uncrossed); (b) W self-energy numerator, BMHV - NDR for the
LL fermion loop, explicit matrices, random momenta: should equal 2 khat^2 gbar^{mu nu} (with tr 1 -> 4)."""
import numpy as np, itertools, sys
sys.path.insert(0, '.')
import importlib.util
spec = importlib.util.spec_from_file_location('box_ref', './box_ref.py')
br = importlib.util.module_from_spec(spec); spec.loader.exec_module(br)   # referee's own module

def proj(env, A, B):
    G = env['G']; met = env['met']; norm = 2 ** ((env['D'] - 4) // 2)
    t1 = [np.trace(A @ G[l] @ env['PR']) / norm for l in range(4)]
    t2 = [np.trace(B @ G[l] @ env['PR']) / norm for l in range(4)]
    return sum(met[l] * t1[l] * t2[l] for l in range(4)) / 16

print('(a) projection constants (structure (x) structure, projected on gbar P_L (x) gbar P_L)')
for nh in (0, 2, 4, 6):
    env = br.setup(4 + nh); G = env['G']; met = env['met']; D = env['D']; PL = env['PL']
    unc = cr = hv = 0
    for a, r, m in itertools.product(range(D), repeat=3):
        w = met[a] * met[r] * met[m]
        if m < 4:
            # NDR-type, all D-dim, W index four-dim (as in the box: gammabar^mu from the W vertex is 4-dim in BMHV,
            # D-dim in NDR -> use D-dim for NDR)
            pass
        A = G[a] @ G[r] @ G[m] @ PL
        unc += w * proj(env, A, G[a] @ G[r] @ G[m] @ PL)
        cr += w * proj(env, A, G[m] @ G[r] @ G[a] @ PL)
    for a, b in itertools.product(range(4, D), repeat=2):
        hv += met[a] * met[b] * proj(env, G[a] @ G[b] @ G[0] @ PL, G[a] @ G[b] @ G[0] @ PL) / (met[0] * proj(env, G[0] @ PL, G[0] @ PL))
    print('  nh=%d: uncrossed %.6f  crossed %.6f  | sum_hat ghat^a ghat^b G (x) ghat_a ghat_b G / (G (x) G) = %.6f'
          % (nh, unc.real, cr.real, hv.real))
print('  expected (worker b3_proj): uncrossed 16 + 3 nh, crossed 4 + 3 nh, HV tau = 1 -> nh')

print('\n(b) W self-energy numerator  N_B - N_NDR, N = tr[gbar^mu P_L kslash gbar^nu P_L (kslash + pslash)] (BMHV),')
print('    NDR: (1/2) tr[gamma^mu kslash gamma^nu (kslash+pslash)] (D-dim, no gamma5); normalised to tr 1 = 4')
rng = np.random.default_rng(1)
for nh in (2, 4):
    env = br.setup(4 + nh); G = env['G']; D = env['D']; met = env['met']; PL = env['PL']
    norm = 2 ** ((D - 4) // 2)
    k = rng.normal(size=D); p = np.concatenate([rng.normal(size=4), np.zeros(nh)])
    ks = sum(met[i] * k[i] * G[i] for i in range(D)); kps = sum(met[i] * (k + p)[i] * G[i] for i in range(D))
    kh2 = sum(met[i] * k[i] ** 2 for i in range(4, D))
    maxdev = 0
    for mu, nu in itertools.product(range(4), repeat=2):
        NB = np.trace(G[mu] @ PL @ ks @ G[nu] @ PL @ kps) / norm
        NN = 0.5 * np.trace(G[mu] @ ks @ G[nu] @ kps) / norm
        expect = 2 * kh2 * (met[mu] if mu == nu else 0)   # 2 khat^2 g^{mu nu} (upper indices: g^{00}=1, g^{ii}=-1)
        # the gamma5-odd (epsilon) part of NB vanishes after integration; test the symmetric part only
        NBs = 0.5 * (NB + np.trace(G[nu] @ PL @ ks @ G[mu] @ PL @ kps) / norm)
        maxdev = max(maxdev, abs(NBs - NN - expect))
    print('  nh=%d: max |sym(N_B) - N_NDR - 2 khat^2 g^{mu nu}| = %.2e' % (nh, maxdev))

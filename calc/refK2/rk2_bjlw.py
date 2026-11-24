"""Referee check (Track K2 leftovers): independent recomputation of the one-loop HV - NDR finite
matrix for (V-A)x(V-A) and (V-A)x(V+A) using the BJLW single-trace (Fierz) projections
hep-ph/9211304 eqs. (4.3), (4.10), (4.11) DIRECTLY on the d-dimensional Dirac structures, in both
HV (4D gamma5 = g1g2g3g4, commuting with hats) and NDR (gamma5 = chirality of the D0-dim algebra,
anticommuting with everything).  No tau parameter is introduced: the projection itself defines
the physical part.  Explicit Euclidean Clifford algebra in D0 = 4, 6, 8, 10, 12 dims (Pauli tensor
products), polynomial fit in n = D0 - 4 on 4..10, held out 12.  Colour from explicit SU(N)
generators, N = 2..6.  Shares no code with calc/trackK, calc/trackK2.

Diagram bookkeeping (derived independently in the referee report): operator
psibar1 G_A psi2 psibar3 G_B psi4; gluon between legs (1,2),(3,4): a1,a2, sign +, structure
g^a g^b G g_b g_a; legs (1,3): g^a g^b G_A x g_a g_b G_B, sign -; (2,4): G_A g^b g^a x G_B g_b g_a,
sign -; (1,4): g^a g^b G_A x G_B g_b g_a, sign +; (2,3): G_A g^b g^a x g_a g_b G_B, sign +.
Finite scheme part = (1/4) * sign * colour * c1, structure = (c0 + c1 eps) tree + E, n = -2 eps.
"""
import numpy as np
from fractions import Fraction as Fr
import itertools

s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1., -1]).astype(complex)
I2 = np.eye(2, dtype=complex)

def kr(*ms):
    out = np.eye(1, dtype=complex)
    for m in ms: out = np.kron(out, m)
    return out

def clifford(D0):
    m = D0 // 2
    g = []
    for k in range(m):
        for s in (s1, s2):
            g.append(kr(*([s3] * k + [s] + [I2] * (m - k - 1))))
    return g

def setup(D0):
    g = clifford(D0)
    dim = g[0].shape[0]
    one = np.eye(dim, dtype=complex)
    for a in range(D0):
        for b in range(D0):
            assert np.allclose(g[a] @ g[b] + g[b] @ g[a], 2 * (a == b) * one)
    g5hv = g[0] @ g[1] @ g[2] @ g[3]
    chi = one.copy()
    for a in range(D0): chi = chi @ g[a]
    if not np.allclose(chi @ chi, one): chi = chi * 1j
    assert np.allclose(chi @ chi, one) and all(np.allclose(chi @ x, -x @ chi) for x in g)
    assert np.allclose(g5hv @ g5hv, one)
    return g, one, g5hv, chi

def structures(g, one, g5, chiA, chiB, kind):
    """Return dict diag -> list of (A,B) pairs for Gamma_A x Gamma_B = sum_mu g_mu P_chiA x g_mu P_chiB
    (kind 'V'), or P x P' (kind 'S').  chi = 'L' or 'R'."""
    PL = (one - g5) / 2; PR = (one + g5) / 2
    P = {'L': PL, 'R': PR}
    D0 = len(g)
    if kind == 'V':
        GA = [g[m] @ P[chiA] for m in range(4)]; GB = [g[m] @ P[chiB] for m in range(4)]
    else:
        GA = [P[chiA]]; GB = [P[chiB]]
    pairs = list(zip(GA, GB))
    out = {k: [] for k in ('tree', 'a1', 'a2', 'b', 'bp', 'c1', 'c2')}
    for A, B in pairs:
        out['tree'].append((A, B))
        for a in range(D0):
            for b in range(D0):
                ga, gb = g[a], g[b]
                out['a1'].append((ga @ gb @ A @ gb @ ga, B))
                out['a2'].append((A, ga @ gb @ B @ gb @ ga))
                out['b'].append((ga @ gb @ A, ga @ gb @ B))
                out['bp'].append((A @ gb @ ga, B @ gb @ ga))
                out['c1'].append((ga @ gb @ A, B @ gb @ ga))
                out['c2'].append((A @ gb @ ga, ga @ gb @ B))
    return out

def proj(pairs, Pb, Qd):
    """single-trace projection E_{ab,cd} Pb_{bc} Qd_{da} = Tr[A Pb B Qd]"""
    return sum(np.trace(A @ Pb @ B @ Qd) for A, B in pairs)

def coeffs(sector, scheme, D0):
    g, one, g5hv, chi = setup(D0)
    g5 = g5hv if scheme == 'HV' else chi
    # projectors of BJLW (their (V-A) = g(1-g5) = 2 g P_L)
    if sector == 'VLL':       # eq (4.3): gamma_tau (1+g5) x gamma^tau (1+g5); tau 4D in HV, D0-dim in NDR
        st = structures(g, one, g5, 'L', 'L', 'V')
        rng = range(4) if scheme == 'HV' else range(D0)
        def P(pairs):
            return sum(proj(pairs, g[t] @ (one + g5), g[t] @ (one + g5)) for t in rng)
    elif sector == 'VLR':     # eq (4.10): (1-g5) x (1+g5)
        st = structures(g, one, g5, 'L', 'R', 'V')
        def P(pairs):
            return proj(pairs, one - g5, one + g5)
    elif sector == 'SRL':     # eq (4.11): Qt6 ~ (sbar_L q_R)(qbar_R d_L) = sbar P_R q qbar P_L d ; projector g_tau(1+g5) x g^tau(1-g5)
        # literal index reading of (4.11) with Gamma1=(1+g5), Gamma2=(1-g5) annihilates the tree
        # (Tr[(1+g5) g(1+g5) (1-g5) g(1-g5)] = 0); the non-trivial reading has the lines swapped,
        # equivalently Gamma1 = P_L, Gamma2 = P_R with the projector as printed.
        st = structures(g, one, g5, 'L', 'R', 'S')
        rng = range(4) if scheme == 'HV' else range(D0)
        def P(pairs):
            return sum(proj(pairs, g[t] @ (one + g5), g[t] @ (one - g5)) for t in rng)
    t = P(st['tree'])
    assert abs(t) > 1e-9, (sector, scheme, t)
    return {k: (P(v) / t) for k, v in st.items() if k != 'tree'}

def fitpoly(vals):  # vals: dict n -> value, fit quadratic in n from n=0,2,4,6, check n=8
    ns = [0, 2, 4, 6]
    A = np.array([[n ** k for k in range(4)] for n in ns], float)
    y = np.array([vals[n] for n in ns])
    c = np.linalg.solve(A, y.real)
    assert np.allclose(y.imag, 0, atol=1e-9)
    pred = sum(c[k] * 8 ** k for k in range(4))
    assert abs(pred - vals[8].real) < 1e-7, ('held-out', pred, vals[8])
    return [Fr(x).limit_denominator(1000) for x in c]

# ---------------- colour
def sun(N):
    T = []
    for i in range(N):
        for j in range(i + 1, N):
            m = np.zeros((N, N), complex); m[i, j] = m[j, i] = 0.5; T.append(m)
            m = np.zeros((N, N), complex); m[i, j] = -0.5j; m[j, i] = 0.5j; T.append(m)
    for k in range(1, N):
        m = np.zeros((N, N), complex)
        for i in range(k): m[i, i] = 1
        m[k, k] = -k
        T.append(m / np.sqrt(2 * k * (k + 1)))
    for a in T: assert abs(np.trace(a @ a) - 0.5) < 1e-12
    return T

def colour(N):
    T = sun(N); d = np.eye(N)
    O = np.einsum('ij,kl->ijkl', d, d); Ot = np.einsum('il,kj->ijkl', d, d)
    legs = {
        'a1': (0, 1), 'a2': (2, 3), 'b': (0, 2), 'bp': (1, 3), 'c1': (0, 3), 'c2': (1, 2)}
    def act(C, leg, Ta):
        # leg 0: (T)_{i'i} C_{ijkl}; leg 1: C_{ijkl} T_{jj'}; leg 2: T_{k'k}; leg 3: C T_{ll'}
        if leg == 0: return np.einsum('ai,ijkl->ajkl', Ta, C)
        if leg == 1: return np.einsum('ijkl,ja->iakl', C, Ta)
        if leg == 2: return np.einsum('ak,ijkl->ijal', Ta, C)
        if leg == 3: return np.einsum('ijkl,la->ijka', C, Ta)
    basis = np.array([O.ravel(), Ot.ravel()]).T
    res = {}
    for dg, (p, q) in legs.items():
        for nm, C in (('O', O), ('Ot', Ot)):
            Cp = sum(act(act(C, p, Ta), q, Ta) for Ta in T)
            x, r, *_ = np.linalg.lstsq(basis, Cp.ravel(), rcond=None)
            assert np.allclose(basis @ x, Cp.ravel())
            res[(dg, nm)] = x.real
    return res

SIGN = {'a1': 1, 'a2': 1, 'b': -1, 'bp': -1, 'c1': 1, 'c2': 1}

if __name__ == '__main__':
    out = []
    def say(*a):
        s = ' '.join(str(x) for x in a); print(s); out.append(s)
    C = {}
    for sector in ('VLL', 'VLR', 'SRL'):
        for scheme in ('HV', 'NDR'):
            vals = {}
            for D0 in (4, 6, 8, 10, 12):
                vals[D0 - 4] = coeffs(sector, scheme, D0)
            C[(sector, scheme)] = {dg: fitpoly({n: vals[n][dg] for n in vals}) for dg in vals[0]}
            say(sector, scheme, 'projected coefficient c(n) = c0 + c1 n + c2 n^2 (+c3 n^3):',
                {dg: [str(x) for x in v] for dg, v in C[(sector, scheme)].items()})
    # ADM check (BJLW eq 3.2/3.3): pole of vertex b1 = (1/4) sum sign * c0 * colour ; gamma0 = -2[2 a1 + b1], a1 = -C_F
    for N in (2, 3, 4, 5, 6):
        col = colour(N); CF = (N * N - 1) / (2 * N)
        for sector in ('VLL', 'VLR', 'SRL'):
            rows = ('O', 'Ot')
            gam = np.zeros((2, 2)); dr = np.zeros((2, 2))
            for i, nm in enumerate(rows):
                for dg in SIGN:
                    c0 = float(C[(sector, 'HV')][dg][0])
                    gam[i] += -2 * (SIGN[dg] * c0 / 4 * col[(dg, nm)])
                    # HV - NDR finite: c1 (per eps) = -2 * (n-coefficient)
                    dc1 = -2 * (float(C[(sector, 'HV')][dg][1]) - float(C[(sector, 'NDR')][dg][1]))
                    dr[i] += SIGN[dg] * dc1 / 4 * col[(dg, nm)]
                gam[i, i] += -2 * 2 * (-CF)
            if sector == 'VLL':
                # BJLW basis (Q1,Q2) = (Ot,O) ; their gamma0 = [[-6/N,6],[6,-6/N]] ; Dr = [[2N-4/N,2],[2,2N-4/N]]
                perm = [1, 0]
                g_b = gam[np.ix_(perm, perm)]; d_b = dr[np.ix_(perm, perm)]
                ref_g = np.array([[-6 / N, 6], [6, -6 / N]]); ref_d = np.array([[2 * N - 4 / N, 2], [2, 2 * N - 4 / N]])
            elif sector == 'VLR':
                g_b, d_b = gam, dr
                ref_g = np.array([[6 / N, -6], [0, -6 * (N * N - 1) / N]]); ref_d = np.array([[2 * N - 8 / N, 6], [4, 4 * N - 8 / N]])
            else:
                # SRL with O = (sbar_a P_R q_a)(qbar_b P_L d_b) singlet, Ot crossed.  Fierz (4D, Fermi sign):
                # Q5 = (V-A)x(V+A) singlet (sbar d)(qbar q)  <->  -8 (sbar_L q_R)(qbar_R d_L) colour crossed
                # i.e. Qt5 (crossed SRL form), Qt6 = singlet SRL form.  Fierz image of (Q5,Q6) block = (Ot,O) order.
                perm = [1, 0]
                g_b = gam[np.ix_(perm, perm)]; d_b = dr[np.ix_(perm, perm)]
                ref_g = np.array([[6 / N, -6], [0, -6 * (N * N - 1) / N]]); ref_d = np.array([[2 * N - 8 / N, 6], [4, 4 * N - 8 / N]])
            say(f'N={N} {sector}: gamma0 =', np.round(g_b, 6).tolist(), 'BJLW', np.allclose(g_b, ref_g),
                '| Dr(HV-NDR) =', np.round(d_b, 6).tolist(), 'BJLW', np.allclose(d_b, ref_d))
    with open(__file__.replace('.py', '_output.txt'), 'w') as f:
        f.write('\n'.join(out) + '\n')

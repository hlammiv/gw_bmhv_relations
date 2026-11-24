"""refF11 tri: own massless one-loop Weyl triangle (odd part, proper-time / Feynman-parameter form, both orientations),
and its response to a kinetic-tensor deformation, for the absolute check of the worker's Prop. B1:
   c_EE(e, theta) = cos^2(theta) * 8 * d/ds [Gamma_tri(g_s p, g_s eps) / det g_s]_{s=0},  g_s = 1 + s e e^T.
Also computed: the same with g_s -> g_s^{-1} on the momenta (contravariant convention), to see which one matches.
F = 1/(16 pi^2) int d^2x [c0/Delta - c1 ln(Delta)/2] (int c1 = 0 checked), c0, c1 by exact Wick contraction.
usage: python3 -I tri.py
"""
import sys, os, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import ev

xg, wg = np.polynomial.legendre.leggauss(40)


def tri(p, eps):
    # rule on the 2-simplex via sector decomposition (corners: massless lines)
    Y, Wy = ev.sector(2, 30)
    tot = 0j; csum = 0j
    for perm in (('e2', 'e3'), ('e3', 'e2')):
        seq = ('e1',) + perm
        P = {'e1': p[0], 'e2': p[1], 'e3': p[2]}
        Q = np.cumsum([P[v] for v in seq], axis=0)
        Sl = lambda X: -1j * ev.slash(Q[None, :, :] - (X @ Q)[:, None, :])
        X = Y
        S_ = Sl(X)
        V = {v: ev.slash(eps[int(v[1]) - 1]) for v in seq}
        c0 = np.zeros(len(X), complex); c1 = np.zeros(len(X), complex)
        for opts in itertools.product('SL', repeat=3):
            L = [j for j in range(3) if opts[j] == 'L']
            if len(L) not in (0, 2):
                continue
            for mu in (range(4) if L else [0]):
                M = np.broadcast_to(ev.G5, (len(X), 4, 4))
                for j, v in enumerate(seq):
                    M = M @ V[v]
                    M = M @ (S_[:, j] if opts[j] == 'S' else -1j * ev.GAM[mu])
                t = 0.5 * np.einsum('pii->p', M)
                if L:
                    c1 += t
                else:
                    c0 += t
        D = np.zeros(len(X))
        for i in range(3):
            for j in range(i + 1, 3):
                D += X[:, i] * X[:, j] * ((Q[i] - Q[j]) @ (Q[i] - Q[j]))
        # s^2 = 1/(2T): int dT T^2 (16 pi^2 T^2)^-1 e^{-T D}[c0 + c1/(2T)] -> c0/D - (c1/2) ln D (+ const * c1)
        tot += (Wy * (c0 / D - 0.5 * c1 * np.log(D))).sum()
        csum += (Wy * c1).sum()
    return tot / (16 * np.pi ** 2), csum


if __name__ == '__main__':
    p, eps = ev.PEXT, ev.EPS
    v0, cs = tri(p, eps)
    print(f'triangle (both orientations): {v0:.8e}   int c1 = {abs(cs):.1e}')
    qr, _ = np.linalg.qr(np.random.default_rng(2026).normal(size=(4, 4)))
    FR = qr.T          # same rotated frame as run.py
    MIX = np.array([(FR[i] + FR[j]) / np.sqrt(2) for i in range(4) for j in range(i + 1, 4)])
    for name, dirs in (('std', np.eye(4)), ('rot', FR), ('mix', MIX)):
        for conv in ('g', 'ginv'):
            out = []
            for e in dirs:
                vals = []
                for s in (1e-3, -1e-3, 2e-3, -2e-3):
                    g = np.eye(4) + s * np.outer(e, e)
                    gp = g if conv == 'g' else np.linalg.inv(g)
                    vals.append(tri(p @ gp.T, eps @ g.T)[0] / np.linalg.det(g))
                d = (8 * (vals[0] - vals[1]) - (vals[2] - vals[3])) / (12e-3)
                out.append(8 * d)
            out = np.array(out)
            print(f'{name} conv={conv}: 8 d/ds = ' + ', '.join(f'{x.imag * 1e3:+.5f}' for x in out) +
                  f'  (x1e-3, imag; max|Re| {np.abs(out.real).max():.1e}; sum {out.imag.sum():+.2e})', flush=True)

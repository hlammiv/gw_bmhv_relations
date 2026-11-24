"""Referee check (Track K2 leftovers, J10 (2)): one-loop RI-(S)MOM -> MSbar(NDR) constants by a
method different from calc/trackK2/k2c_rismom.py (Feynman parameters there).  Here:
  * Euclidean 4D MOMENTUM-SPACE integration (hyperspherical Gauss-Legendre grid) of the
    UV-subtracted integrand  N_kin/(q_X^2 q_Y^2 k^2) - N_ref/(k^2+M^2)^3,  M = mu = 1;
  * the subtraction term N_ref (external momenta set to zero) is integrated analytically in
    d dims: Feynman part (1/4) X(d) Gamma(eps) -> finite (1/4) c1 [NDR/BMU: same line
    (2-d)^2 -> c1/c0 = -2 (V), -1 (S); same-order cross 16-4eps -> -1/4; reversed 4-8eps -> -2],
    Landau longitudinal part -(d/4)Gamma(eps) s*tree -> finite +s*tree/2;
  * explicit SU(3) generators for colour; both Wick contractions; projectors of 2411.19861
    eqs. (eq:proj), (eq:proj2) normalized to the tree.
Kinematics: d-quarks in with p1, s-quarks out with p2; SMOM p1^2=p2^2=(p1-p2)^2=1; MOM p1=p2.
Landau gauge.  Overall sign fixed by the vector-vertex UV pole (+C_F/eps, Feynman gauge).
"""
import sys
import numpy as np

I2 = np.eye(2); s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1, -1]).astype(complex)
G = [np.kron(s1, I2), np.kron(s2, I2), np.kron(s3, s1), np.kron(s3, s2)]
G = [g.astype(complex) for g in G]
for a in range(4):
    for b in range(4):
        assert np.allclose(G[a] @ G[b] + G[b] @ G[a], 2 * (a == b) * np.eye(4))
G5 = G[0] @ G[1] @ G[2] @ G[3]
ONE = np.eye(4, dtype=complex)
PL = (ONE - G5) / 2
Garr = np.array(G)

def slash(k):  # k (...,4) -> (...,4,4)
    return np.einsum('...m,mab->...ab', k, Garr)

# colour
def sun(N):
    T = []
    for i in range(N):
        for j in range(i + 1, N):
            m = np.zeros((N, N), complex); m[i, j] = m[j, i] = .5; T.append(m)
            m = np.zeros((N, N), complex); m[i, j] = -.5j; m[j, i] = .5j; T.append(m)
    for k in range(1, N):
        m = np.zeros((N, N), complex)
        for i in range(k): m[i, i] = 1
        m[k, k] = -k; T.append(m / np.sqrt(2 * k * (k + 1)))
    return T
NC = 3
T = sun(NC); dlt = np.eye(NC)
CF = (NC * NC - 1) / (2 * NC)

# legs: 0 = O1 (sbar, out, p2), 1 = I2 (d, in, p1), 2 = O3 (sbar, out, p2), 3 = I4 (d, in, p1)
OUT = {0: True, 1: False, 2: True, 3: False}
CONTR = {'dir': ((0, 1), (2, 3), +1), 'exc': ((0, 3), (2, 1), -1)}
PAIRS = [(0, 1), (2, 3), (0, 2), (1, 3), (0, 3), (1, 2)]

def colour_factor(contr, X, Y):
    """tree colour delta(line A) delta(line B), T^a at legs X, Y; projected with delta_{01} delta_{23}"""
    (oA, iA), (oB, iB), _ = CONTR[contr]
    C = np.zeros((NC,) * 4)
    for i in range(NC):
        for j in range(NC):
            idx = [0] * 4
            idx[oA] = i; idx[iA] = i; idx[oB] = j; idx[iB] = j
            C[tuple(idx)] += 1
    tot = 0
    for Ta in T:
        Cp = C.astype(complex)
        for leg in (X, Y):
            # outgoing leg: (T)_{i' i} C_{..i..} ; incoming: C_{..j..} T_{j j'}
            M = Ta if OUT[leg] else Ta.T
            Cp = np.moveaxis(np.tensordot(M, Cp, axes=([1], [leg])), 0, leg)
        tot += np.einsum('iijj->', Cp)
    return tot.real

def tree_colour(contr):
    (oA, iA), (oB, iB), _ = CONTR[contr]
    return NC * NC if contr == 'dir' else NC

def project(A, B, contr, proj, q):
    """A on line A, B on line B (arrays (...,4,4)); projector applied with pairing (0,1),(2,3)."""
    if proj == 'gmu':
        Vs = [G[n] for n in range(4)] + [G[n] @ G5 for n in range(4)]
        pairs = [(v, v) for v in Vs]
    else:
        qs = sum(q[m] * G[m] for m in range(4))
        pairs = [(qs, qs), (qs @ G5, qs @ G5)]
    tot = 0
    for v, w in pairs:
        if contr == 'dir':
            tot = tot + np.einsum('...ab,ba->...', A, v) * np.einsum('...ab,ba->...', B, w)
        else:
            # M_{abcd} = A_{ad} B_{cb};  sum (v)_{ba} (w)_{dc} A_{ad} B_{cb} = Tr[A w B v]
            tot = tot + np.einsum('...ad,dc,...cb,ba->...', A, w, B, v)
    return tot

GAMMA_OP = G  # operator gamma^mu, mu 4D, with P_L

def integrand(k, P, contr, X, Y, proj, q, ref=False):
    """returns projected (N_feyn, N_long) numerators (no denominators) and denominators"""
    (oA, iA), (oB, iB), _ = CONTR[contr]
    kin = {X: -k, Y: +k}       # gluon momentum entering at the vertex on leg
    def qint(leg):
        Pl = np.zeros_like(k) if ref else np.broadcast_to(P[leg], k.shape)
        return Pl - kin[leg] if OUT[leg] else Pl + kin[leg]
    qs = {leg: slash(qint(leg)) for leg in (X, Y)}
    den = None
    if not ref:
        qq = {leg: np.sum(qint(leg) ** 2, axis=-1) for leg in (X, Y)}
        den = qq[X] * qq[Y] * np.sum(k ** 2, axis=-1)
    def line(o, i, vX, vY):
        # returns list over mu of matrices  L_o (gamma_mu P_L) R_i
        mats = []
        for mu in range(4):
            Gm = GAMMA_OP[mu] @ PL
            L = np.broadcast_to(ONE, k.shape[:-1] + (4, 4))
            R = L
            if o == X: L = vX @ qs[X]
            if o == Y: L = vY @ qs[Y]
            if i == X: R = qs[X] @ vX
            if i == Y: R = qs[Y] @ vY
            mats.append(L @ Gm @ R)
        return mats
    def proj_all(vX, vY):
        LA = line(oA, iA, vX, vY); LB = line(oB, iB, vX, vY)
        return sum(project(LA[m], LB[m], contr, proj, q) for m in range(4))
    feyn = sum(proj_all(G[a], G[a]) for a in range(4))
    ks = slash(k)
    long_ = proj_all(ks, ks)
    return feyn, long_, den

def rtype(contr, X, Y):
    (oA, iA), (oB, iB), _ = CONTR[contr]
    sameline = ({X, Y} == {oA, iA}) or ({X, Y} == {oB, iB})
    if sameline: return -2.0
    return -0.25 if OUT[X] == OUT[Y] else -2.0

def grid(nr, na, nb, nphi):
    x, w = np.polynomial.legendre.leggauss(nr)
    t = (x + 1) / 2; wt = w / 2
    r = np.concatenate([t, 1 / t]); wr = np.concatenate([wt, wt / t ** 2])
    xa, wa = np.polynomial.legendre.leggauss(na); al = (xa + 1) * np.pi / 2; wal = wa * np.pi / 2
    xb, wb = np.polynomial.legendre.leggauss(nb); be = (xb + 1) * np.pi / 2; wbe = wb * np.pi / 2
    ph = 2 * np.pi * (np.arange(nphi) + 0.5) / nphi; wph = np.full(nphi, 2 * np.pi / nphi)
    R, A, B, F = np.meshgrid(r, al, be, ph, indexing='ij')
    W = np.einsum('i,j,k,l->ijkl', wr * r ** 3, wal * np.sin(al) ** 2, wbe * np.sin(be), wph)
    k = np.stack([R * np.cos(A), R * np.sin(A) * np.cos(B), R * np.sin(A) * np.sin(B) * np.cos(F),
                  R * np.sin(A) * np.sin(B) * np.sin(F)], axis=-1)
    return k.reshape(-1, 4), W.ravel() / np.pi ** 2

def four_quark(kinem, proj, ngrid, chunk=20000):
    p1 = np.array([1., 0, 0, 0])
    p2 = np.array([.5, np.sqrt(3) / 2, 0, 0]) if kinem == 'SMOM' else p1.copy()
    q = p1 - p2 if kinem == 'SMOM' else None
    if proj == 'qslash' and q is None: raise ValueError
    P = {0: p2, 1: p1, 2: p2, 3: p1}
    k, W = grid(*ngrid)
    # tree projection
    tree = 0
    for contr, ((oA, iA), (oB, iB), sg) in CONTR.items():
        A = [GAMMA_OP[m] @ PL for m in range(4)]
        tree += sg * tree_colour(contr) * sum(project(A[m], A[m], contr, proj, q) for m in range(4))
    loop_num = 0; ref_an = 0
    for contr, (_, _, sg) in CONTR.items():
        for X, Y in PAIRS:
            col = colour_factor(contr, X, Y) * sg
            # analytic ref pieces (k-independent): use one sample point
            k0 = np.array([[0.3, -0.7, 0.2, 0.5]]); k0n = np.sum(k0 ** 2)
            f0, l0, _ = integrand(k0, P, contr, X, Y, proj, q, ref=True)
            A_term = f0[0] / k0n          # 4D average of Feynman numerator /k^2 = X0/4 ... check below
            B_term = l0[0] / k0n ** 2
            # X0/4 = <N_feyn>/k^2 (4D angular average); N_feyn quadratic: average over 4 axes and
            # rely on exact averaging: <k_m k_n> = k^2 delta/4
            ax = np.eye(4)
            fav = 0
            for v in list(ax) + [(ax[0] + ax[1]) / np.sqrt(2)]:
                pass
            # exact average of a quadratic form over S^3 via the 8 points +-e_m:
            fs = integrand(np.vstack([ax, -ax]), P, contr, X, Y, proj, q, ref=True)[0]
            Xq = np.mean(fs)              # <N_feyn(k)> at |k| = 1 = X0/4
            ref_an += col * (rtype(contr, X, Y) * Xq + 0.5 * B_term)
            # numeric
            s = 0
            for c0 in range(0, len(W), chunk):
                kk = k[c0:c0 + chunk]; ww = W[c0:c0 + chunk]
                f, l, den = integrand(kk, P, contr, X, Y, proj, q)
                k2 = np.sum(kk ** 2, axis=-1)
                fr, lr, _ = integrand(kk, P, contr, X, Y, proj, q, ref=True)
                val = (f - l / k2) / den - (fr - lr / k2) / (k2 + 1) ** 3
                s += np.sum(ww * val)
            loop_num += col * s
    return (loop_num / tree).real, (ref_an / tree).real

def bilinear(kinem, Gam, proj, ngrid, rref, chunk=20000):
    """vertex psibar(p2) Gam psi(p1), gluon between the two legs; colour C_F"""
    p1 = np.array([1., 0, 0, 0])
    p2 = np.array([.5, np.sqrt(3) / 2, 0, 0]) if kinem == 'SMOM' else p1.copy()
    q = p1 - p2
    k, W = grid(*ngrid)
    def num(kk, ref):
        qo = (np.zeros_like(kk) if ref else p2) + kk   # out leg: P - kin, kin = -k at X=out
        qi = (np.zeros_like(kk) if ref else p1) + kk   # in leg: P + kin, kin = +k
        so, si = slash(qo), slash(qi)
        ks = slash(kk)
        def pr(M):
            if proj == 'tr':
                return np.einsum('...aa->...', M) / 4
            if proj == 'gmu':
                return np.einsum('...ab,ba->...', M, ONE) / 16
        res_f = 0; res_l = 0
        mus = range(4) if Gam == 'V' else [None]
        for mu in mus:
            Gm = ONE if mu is None else G[mu]
            Pm = ONE if mu is None else G[mu]
            if proj == 'qslash':
                Pm = sum(q[n] * G[n] for n in range(4)) * (q[mu] if mu is not None else 1) / np.dot(q, q)
            for a in range(4):
                M = G[a] @ so @ Gm @ si @ G[a]
                res_f = res_f + np.einsum('...ab,ba->...', M, Pm)
            M = ks @ so @ Gm @ si @ ks
            res_l = res_l + np.einsum('...ab,ba->...', M, Pm)
        tr = sum(np.trace((ONE if mu is None else G[mu]) @ (ONE if mu is None else (G[mu] if proj != 'qslash' else sum(q[n] * G[n] for n in range(4)) * q[mu] / np.dot(q, q)))) for mu in mus)
        den = None if ref else np.sum(qo ** 2, -1) * np.sum(qi ** 2, -1) * np.sum(kk ** 2, -1)
        return res_f / tr, res_l / tr, den
    ax = np.eye(4)
    Xq = np.mean(num(np.vstack([ax, -ax]), True)[0])
    k0 = np.array([[0.3, -0.7, 0.2, 0.5]]); k0n = np.sum(k0 ** 2)
    B_term = num(k0, True)[1][0] / k0n ** 2
    an = CF * (rref * Xq + 0.5 * B_term)
    s = 0
    for c0 in range(0, len(W), chunk):
        kk = k[c0:c0 + chunk]; ww = W[c0:c0 + chunk]
        f, l, den = num(kk, False); fr, lr, _ = num(kk, True)
        k2 = np.sum(kk ** 2, -1)
        s += np.sum(ww * ((f - l / k2) / den - (fr - lr / k2) / (k2 + 1) ** 3))
    return (CF * s).real, an.real, Xq.real

if __name__ == '__main__':
    ng = tuple(int(x) for x in sys.argv[1:5]) if len(sys.argv) > 4 else (24, 24, 24, 6)
    out = []
    def say(*a):
        s = ' '.join(str(x) for x in a); print(s, flush=True); out.append(s)
    say('grid (n_r per segment, n_alpha, n_beta, n_phi) =', ng)
    # calibration: vector vertex X0/4 = 1 (pole +C_F/eps per unit tree), scalar 4
    for kin in ('MOM', 'SMOM'):
        for Gam, proj, rref in (('S', 'tr', -1.0), ('V', 'gmu', -2.0), ('V', 'qslash', -2.0)):
            if kin == 'MOM' and proj == 'qslash': continue
            num, an, Xq = bilinear(kin, Gam, proj, ng, rref)
            say(f'bilinear {kin:4s} {Gam} proj={proj:6s}: pole coeff X0/4 = {Xq:.6f}; finite = numeric {num:.6f} + analytic {an:.6f} = {num + an:.6f}')
    say('expected: S MOM 4C_F = 5.333333; S SMOM C_F(4 - 3/2 C0) = 0.645519 (Sturm 0901.2599 eq. Csrim, xi=0); '
        'V SMOM gmu -C_F = -1.333333 (Sturm: C_q^{SMOM_gmu} = 1 + C_F a_s), qslash 0')
    lit = {('MOM', 'gmu'): 8 * np.log(2) - 14 / 3, ('SMOM', 'gmu'): 8 * np.log(2) - 8, ('SMOM', 'qslash'): 8 * np.log(2) - 6}
    for (kin, proj), v in lit.items():
        num, an = four_quark(kin, proj, ng)
        say(f'B_K {kin:4s} proj={proj:6s}: lambda1 = numeric {num:.6f} + analytic(ref+NDR scheme) {an:.6f} = {num + an:.6f};  2411.19861: {v:.6f}')
    with open(__file__.replace('.py', f'_output_{"_".join(map(str, ng))}.txt'), 'w') as f:
        f.write('\n'.join(out) + '\n')

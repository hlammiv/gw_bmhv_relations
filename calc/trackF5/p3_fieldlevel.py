"""p3: field-level transverse prescriptions for 4D external fields, several U(1)'s, and the non-abelian colour structure.

(a) Transverse-profile prescription: A_a(x) -> A_a(x) phi_{eps_a}(xhat), phi Gaussian of width 1/eps_a; leg momenta
    khat_i ~ N(0, eps_i^2) independently.  Ray-limit theorem (p2) => anomaly weights E[khat_i.Khat/Khat^2] =
    eps_i^2/sum_j eps_j^2 (Gaussian regression, any n > 1; symmetric integration otherwise).  Monte Carlo check (n = 3, 4).
(b) Vector + axial U(1) (one Dirac fermion = two right-handed species (V,A) = (1,1), (-1,1)), eps_V/eps_A -> 0 (or
    twist q_V = 0): computed triangles give V conserved, A anomaly of Bardeen form, ratio VV : AA = 3 : 1, and AVV
    coefficient 1/2pi^2; the difference from the symmetric prescription is the vertex of int eps V A dV (Bardeen term).
(c) One SM generation (right-handed-equivalent charges): hypercharge Y with d_YYY = 0, baryon number B with
    d_YYB = 1/2, d_YBB = d_BBB = 0.  q_Y = 0: Y conserved, B anomalous; symmetric prescription would break Y.
(d) Non-abelian: (i) a twist compatible with the Lie bracket (q_[a,b] = q_a + q_b, root grading of SU(3)) gives
    Khat = 0 on every non-vanishing trace: it cannot regulate.  (ii) with the uniform twist the colour-ordered limits
    are the proper-time values (p2 (9)); the two colour orientations have identical odd parts (at any khat), so the
    odd triangle is pure d^{abc} and all abelian statements carry over with Y^3 -> d^{abc}/2.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from tri5 import full, leg_divs, L_pred, w_pred
from tf5_common import EPS

fails = []
def check(name, ok, info=''):
    print(('PASS ' if ok else 'FAIL ') + name + ('  ' + info if info else ''), flush=True)
    if not ok:
        fails.append(name)

# ---------------------------------------------------------------- (a) profile weights
rng = np.random.default_rng(7)
for n in (3, 4):
    for eps in ((1.0, 1.0, 1.0), (1.0, 0.5, 2.0), (0.1, 0.1, 1.0)):
        Ns = 2_000_000
        kh = [rng.normal(scale=e, size=(Ns, n)) for e in eps]
        K = kh[0] + kh[1] + kh[2]
        K2 = np.einsum('ij,ij->i', K, K)
        est = np.array([np.mean(np.einsum('ij,ij->i', k, K) / K2) for k in kh])
        err = np.array([np.std(np.einsum('ij,ij->i', k, K) / K2) / np.sqrt(Ns) for k in kh])
        pred = np.array(eps)**2 / np.sum(np.array(eps)**2)
        ok = np.all(np.abs(est - pred) < 5 * err + 1e-4)
        check(f'(a) n={n} widths {eps}: E[w_i] = eps_i^2/sum eps^2', ok, f'MC {np.round(est, 4)} +- {np.round(err, 4)}, pred {np.round(pred, 4)}')

# ---------------------------------------------------------------- triangles
w = 1.0
k2 = np.array([0.3, -0.5, 0.2, 0.7]); k3 = np.array([-0.4, 0.1, 0.6, -0.2]); k1 = -k2 - k3
ORD = 20
Gs, (Gsa, _), (Gsb, _) = full(k1, k2, k3, np.zeros((3, 1)), w, ORD)
Csym = leg_divs(Gs, k1, k2, k3)[0][0]
s = 1e-3
G_one3, _, _ = full(k1, k2, k3, np.array([[0.0], [0.0], [s]]), w, ORD)       # leg 3 twisted only
G_unif, _, _ = full(k1, k2, k3, np.array([[s], [s], [s]]), w, ORD)

# (b) V, A.  species charges (V, A): (1, 1), (-1, 1)
spec = np.array([[1.0, 1.0], [-1.0, 1.0]])
def d(i, j, k):
    return np.sum(spec[:, i] * spec[:, j] * spec[:, k])
V, A = 0, 1
check('(b) d_VVV = d_VAA = 0, d_VVA = d_AAA = 2', d(V, V, V) == 0 and d(V, A, A) == 0 and d(V, V, A) == 2 and d(A, A, A) == 2)
G_VVA = d(V, V, A) * G_one3           # legs (V,k1),(V,k2),(A,k3); q_V = 0, q_A = s
G_AAA = d(A, A, A) * G_unif
cV, _ = leg_divs(G_VVA, k1, k2, k3)
cA, _ = leg_divs(G_AAA, k1, k2, k3)
print('   VVA leg anomalies / Csym:', np.round((cV / Csym).real, 5), '   AAA:', np.round((cA / Csym).real, 5))
check('(b) VVA: both vector legs conserved', np.abs(cV[:2]).max() < 1e-5 * abs(cV[2]))
check('(b) VVA: axial leg 6 Csym = i/2pi^2 (Dirac AVV)', abs(cV[2] / (1j / (2 * np.pi**2)) - 1) < 1e-5, f'{(cV[2]/(1j/(2*np.pi**2))).real:.7f}')
check('(b) AAA: 2 Csym on every leg', np.allclose(cA / Csym, 2, atol=1e-5))
# anomaly functional: delta_A Gamma = lam_A [cVV eps dV dV + cAA eps dA dA]; symmetry factors 1/2! (VVA), 1/3! (AAA)
cVV = 0.5 * cV[2]
cAA = (1 / 6) * 3 * cA[0]
check("(b) Bardeen ratio cVV : cAA = 3 : 1", abs(cVV / cAA - 3) < 5e-5, f'{(cVV/cAA).real:.6f}')
# difference from the symmetric prescription = Bardeen counterterm int eps^{mu nu rho sigma} V_mu A_nu d_rho V_sigma
diff = G_VVA - d(V, V, A) * Gs
# vertex of c * eps V_mu A_nu d_rho V_sigma for legs V(mu,k1), V(nu,k2), A(rho,k3): i c eps^{mu nu rho a}(k2 - k1)_a
vert = 1j * np.einsum('mxya,a->mxy', EPS, k2 - k1)
cfit = np.sum(diff * vert.conj()) / np.sum(np.abs(vert)**2)
resid = np.abs(diff - cfit * vert).max() / np.abs(diff).max()
check('(b) Bardeen-prescription minus symmetric = vertex of local eps V A dV', resid < 1e-4, f'c = {cfit:.6e} (= -2 Csym/i: {(-2*Csym/1j).real:.6e}), residual {resid:.1e}')

# (c) SM generation, right-handed-equivalent (Y, B)
sm = []
sm += [(-1 / 6, -1 / 3)] * 6      # Q_L
sm += [(2 / 3, 1 / 3)] * 3        # u_R
sm += [(-1 / 3, 1 / 3)] * 3       # d_R
sm += [(1 / 2, 0)] * 2            # L_L
sm += [(-1, 0)]                   # e_R
sm = np.array(sm)
dd = lambda a, b, c: np.sum(sm[:, a] * sm[:, b] * sm[:, c])
Y, B = 0, 1
print(f'   SM: d_YYY = {dd(Y,Y,Y):+.3f}, d_YYB = {dd(Y,Y,B):+.3f}, d_YBB = {dd(Y,B,B):+.3f}, d_BBB = {dd(B,B,B):+.3f}')
check('(c) d_YYY = 0, d_YYB = 1/2, d_YBB = d_BBB = 0', abs(dd(Y, Y, Y)) < 1e-12 and abs(dd(Y, Y, B) - 0.5) < 1e-12
      and abs(dd(Y, B, B)) < 1e-12 and abs(dd(B, B, B)) < 1e-12)
cYYB = leg_divs(dd(Y, Y, B) * G_one3, k1, k2, k3)[0] / Csym
cYYB_sym = leg_divs(dd(Y, Y, B) * Gs, k1, k2, k3)[0] / Csym
print('   YYB leg anomalies / Csym, q_Y = 0:', np.round(cYYB.real, 5), '  symmetric prescription:', np.round(cYYB_sym.real, 5))
check('(c) q_Y = 0: hypercharge legs conserved, B leg 3 d_YYB Csym', np.abs(cYYB[:2]).max() < 1e-5 and abs(cYYB[2] - 1.5) < 1e-5)
check('(c) symmetric prescription would put d_YYB Csym on the Y legs (gauge anomaly)', abs(cYYB_sym[0] - 0.5) < 1e-6)

# (d)(i) root grading of SU(3): basis E_alpha, H_1, H_2 in the fundamental; q(T) = alpha(T) (H: 0)
E = {}
for i in range(3):
    for j in range(3):
        if i != j:
            M = np.zeros((3, 3)); M[i, j] = 1
            E[(i, j)] = M
H1 = np.diag([1, -1, 0.]); H2 = np.diag([1, 1, -2.]) / np.sqrt(3)
gens = [(M, np.array([np.diag(H1)[i] - np.diag(H1)[j], np.diag(H2)[i] - np.diag(H2)[j]])) for (i, j), M in E.items()]
gens += [(H1, np.zeros(2)), (H2, np.zeros(2))]
# grading is compatible with the bracket: [T_a, T_b] has weight alpha_a + alpha_b
okb = True
for Ma, aa in gens:
    for Mb, ab in gens:
        C = Ma @ Mb - Mb @ Ma
        Hd = np.diag(H1), np.diag(H2)
        # weight of C: check [H, C] = (alpha_a + alpha_b)(H) C
        for h, comp in ((H1, 0), (H2, 1)):
            if np.abs(h @ C - C @ h - (aa + ab)[comp] * C).max() > 1e-12:
                okb = False
check('(d)(i) root grading is a Lie-algebra grading (q_[a,b] = q_a + q_b)', okb)
nz3 = nz4 = bad = 0
import itertools
for (Ma, a), (Mb, b), (Mc, c) in itertools.product(gens, repeat=3):
    if abs(np.trace(Ma @ Mb @ Mc)) > 1e-12:
        nz3 += 1
        bad += np.abs(a + b + c).max() > 1e-12
for (Ma, a), (Mb, b), (Mc, c), (Md, dw) in itertools.product(gens, repeat=4):
    if abs(np.trace(Ma @ Mb @ Mc @ Md)) > 1e-12:
        nz4 += 1
        bad += np.abs(a + b + c + dw).max() > 1e-12
check('(d)(i) every non-vanishing tr(T T T), tr(T T T T) has Khat = sum of weights = 0', bad == 0, f'{nz3} cubic and {nz4} quartic traces')

# (d)(ii) colour orientations: the odd parts of the two orientations are equal (charge conjugation), with or without
# transverse momenta, so the odd triangle is proportional to tr(T^a {T^b, T^c}) (d^{abc}) and the f-part vanishes
kh_gen = np.array([[0.5, 0.2, 0], [-0.3, 0.4, 0.1], [0.6, -0.1, 0.3]])
_, (Ga_, _), (Gb_, _) = full(k1, k2, k3, kh_gen, w, ORD)
dev = max(np.abs(Gsa - Gsb).max() / np.abs(Gsa).max(), np.abs(Ga_ - Gb_).max() / np.abs(Ga_).max())
check('(d)(ii) odd part of orientation (1,2,3) = orientation (1,3,2), at khat = 0 and at generic khat', dev < 1e-12, f'{dev:.1e}')

print('\nFAILURES:', fails if fails else 'none')
raise SystemExit(1 if fails else 0)

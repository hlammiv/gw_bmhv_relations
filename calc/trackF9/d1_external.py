"""d1 (Track F9): the external-line delta-omega term of the two-loop zero-mode exchange (C13: OPEN).

Counterterm graph: delta_omega X/omega inserted on an external zero-mode line a of the one-loop (vacuum-polarization)
exchange.  Its partner: the 1PR two-loop graph with the one-loop self-energy Sigma on the same external line.
Algebra (checked with Fock matrices, n = 1, 2, in d0_external_fock.py):
  (A1) X|0> is proportional to the singlet F1 = sum_a a_a^dag psi_a^dag |0>  (H = 4w on it), <F1|X|0> = n sqrt(w/2);
  (A2) -(1/w) DD H^{-1} X |0> = d|0_w>/dw: on shell the insertion G(p) (dw X/w)|0> is dw d/dw of the external
       profile (first-order zero mode of DD + dw X/w), checked against a finite difference of the numerical zero mode.
Hence  [Sigma + (dw/w) X]|0>  restricted to F1  =  c_R(n) X|0>,   c_R = -e^2 (4pi)^{-2-n/2} (2/n) [K_F(n) - K_F(0)],
finite at n -> 0 (K_F(0) = -3 exactly, K_F'(0) computed by refF4), and the two graphs sum to
       c_R(n) x w_a d/dw_a [one-loop exchange, delta Z3-renormalized]  =  finite x O(n).
Numbers computed here (the size of the term that each graph carries separately, analogue of F8's F_i):
  (N1) G_i = w_a d r_i / d w_a  (r_i = lim d_i/n of the vacuum-polarization remainder, at w_l = w_b = w), by central
       differences of F8/S3's exact n-derivative integrand (integrand copied from calc/trackF8/s3_domega_vp.py, which
       copied it from calc/trackF/h2_vacpol_folded.py); control: F_1(w = 1) of S3;
  (N2) the O(n) w_a-dependence of the reference part: w_a d/dw_a Dtilde = n/(8 w_a) e^z E_1(z) + O(n^2), z = A k^2,
       A = 1/4w_a + 1/4w_b  (Dtilde = int ds e^{-s k^2} (s + A)^{-n/2}).
usage: python3 -I d1_external.py
"""
import sys
import numpy as np
from scipy.special import roots_laguerre, exp1
from scipy.integrate import quad

ok = True


def check(name, good, info=''):
    global ok
    ok &= bool(good)
    print(('PASS ' if good else 'FAIL ') + name + ('  ' + info if info else ''), flush=True)


# ------------------------------------------------------------------ (N2)
k2 = 1.0
for wa, wb in ((1.0, 1.0), (0.3, 2.0)):
    Aab = 1 / (4 * wa) + 1 / (4 * wb)

    def Dt(nn, wa_):
        Aa = 1 / (4 * wa_) + 1 / (4 * wb)
        return quad(lambda s: np.exp(-s * k2) * (s + Aa) ** (-nn / 2), 0, np.inf, epsabs=1e-13, epsrel=1e-13)[0]
    nn, hh = 1e-3, 1e-3
    fdv = (Dt(nn, wa * np.exp(hh)) - Dt(nn, wa * np.exp(-hh))) / (2 * hh) / nn
    pred = np.exp(Aab * k2) * exp1(Aab * k2) / (8 * wa)
    check(f'(N2) w_a dDtilde/dw_a / n -> e^z E_1(z)/(8 w_a) at (w_a, w_b) = ({wa}, {wb})', abs(fdv - pred) < 2e-3 * pred,
          f'{fdv:.6f} vs {pred:.6f}')

# ------------------------------------------------------------------ (N1): F8/S3 integrand (copied unchanged)
def pieces(n, w, s1, s2, x, T, wa=None, wb=None):
    wa = w if wa is None else wa; wb = w if wb is None else wb
    t1 = x * T; t2 = (1 - x) * T
    u1 = np.exp(-2 * w * t1); u2 = np.exp(-2 * w * t2); q = u1 * u2
    omq = -np.expm1(-2 * w * T)
    b = (u1 + u2) / (4 * w * omq)
    cross = np.expm1(-2 * w * t1) * np.expm1(-2 * w * t2) / omq
    e1 = s1 + 1 / (4 * wa) + cross / (4 * w); e2 = s2 + 1 / (4 * wb) + cross / (4 * w)
    Delta = e1 * e2 + b * (e1 + e2)
    lnW = n * (np.log1p(q) - np.log(omq)) - 0.5 * n * np.log(Delta)
    dif = (np.expm1(-2 * w * t2) - np.expm1(-2 * w * t1)) / omq
    xi = b / (4 * Delta) * ((2 * x - 1) * dif - (u1 + u2) / (1 + q))
    S = s1 + s2
    A = 1 / (4 * wa) + 1 / (4 * wb)
    lnWref = n * np.log(2.0) - 0.5 * n * np.log(T) - 0.5 * n * np.log(S + A)
    xiref = -x * (1 - x) / (S + A)
    return lnW, xi, lnWref, xiref


NL = 32
sl, wl = roots_laguerre(NL)
hv = 0.125; vv = np.arange(-30.0, 30.0 + hv / 2, hv); xg = 1 / (1 + np.exp(-vv)); wx = xg * (1 - xg) * hv
hT = 0.1; Tg = np.exp(np.arange(-40.0, 14.0 + hT / 2, hT))
Xg = xg[:, None]; Tm = Tg[None, :]; M2 = Xg * (1 - Xg); eT = np.exp(-Tm * M2)


def r_deriv(wl_, wa, wb):
    r1 = r2 = 0.0
    for i, s1 in enumerate(sl):
        for j, s2 in enumerate(sl):
            lW, xi, lWr, xir = pieces(1.0, wl_, s1, s2, Xg, Tm, wa, wb)
            dl = lW - lWr
            f1 = eT * (-2 * M2 * dl + xi - xir); f2 = eT * dl * 2 * M2
            r1 += wl[i] * wl[j] * np.sum(wx[:, None] * f1) * hT; r2 += wl[i] * wl[j] * np.sum(wx[:, None] * f2) * hT
    return r1, r2


print('\n(N1) control: F_1 = w_l dr_1/dw_l at w = 1, step 0.1 (S3: +0.31448)')
rp = r_deriv(np.exp(0.1), 1.0, 1.0); rm = r_deriv(np.exp(-0.1), 1.0, 1.0)
F1c = (rp[0] - rm[0]) / 0.2
check('(N1) control F_1(w=1, h=0.1) = 0.31448', abs(F1c - 0.31448) < 2e-5, f'{F1c:+.5f}')
print('(N1) G_i = w_a dr_i/dw_a at w_l = w_b = w (central differences in ln w_a, steps 0.05 and 0.1, Richardson)')
res = []
for w in (0.3, 1.0, 5.0):
    out = []
    for hl in (0.05, 0.1):
        rp = r_deriv(w, w * np.exp(hl), w); rm = r_deriv(w, w * np.exp(-hl), w)
        out.append(((rp[0] - rm[0]) / (2 * hl), (rp[1] - rm[1]) / (2 * hl)))
    G1 = (4 * out[0][0] - out[1][0]) / 3; G2 = (4 * out[0][1] - out[1][1]) / 3
    res.append((w, G1, G2))
    z = k2 / (2 * w)
    print(f'  w/k^2 = {w:4.1f}:  G1 = {G1:+.5f} (h=.05: {out[0][0]:+.5f}, h=.1: {out[1][0]:+.5f})   G2 = {G2:+.5f}'
          f'   [reference-part slope e^z E_1(z)/(8w) = {np.exp(z) * exp1(z) / (8 * w):.5f}]', flush=True)
    check(f'(N1) w={w}: steps agree', abs(out[0][0] - out[1][0]) < 2e-2 * max(1e-2, abs(G1)))
# a <-> b symmetry at one point
rp = r_deriv(1.0, 1.0, np.exp(0.1)); rm = r_deriv(1.0, 1.0, np.exp(-0.1))
rp2 = r_deriv(1.0, np.exp(0.1), 1.0); rm2 = r_deriv(1.0, np.exp(-0.1), 1.0)
check('(N1) a <-> b symmetric', abs((rp[0] - rm[0]) - (rp2[0] - rm2[0])) < 1e-8, f'{(rp[0] - rm[0]) / 0.2:+.6f} vs {(rp2[0] - rm2[0]) / 0.2:+.6f}')
check('(N1) G_1 nonzero and not a single power of w (non-polynomial in k^2/w)',
      min(abs(r[1]) for r in res) > 1e-3 and abs(res[0][1] * res[2][1] / res[1][1] ** 2 - 1) > 0.02 or
      abs(np.log(abs(res[1][1] / res[0][1])) / np.log(1.0 / 0.3) - round(np.log(abs(res[1][1] / res[0][1])) / np.log(1.0 / 0.3))) > 0.05,
      ', '.join(f'w={r[0]}: {r[1]:+.4f}' for r in res))
print('\nALL OK' if ok else '\nFAILURE')
sys.exit(0 if ok else 1)

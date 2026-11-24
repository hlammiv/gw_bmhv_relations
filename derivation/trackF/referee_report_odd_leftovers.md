# Referee report: Track F10, J1 leftovers of the gamma5-odd sector of theory B

Note refereed: `derivation/trackF/trackF_odd_leftovers.tex`. Worker code: `calc/trackF10/`.
Referee code: `calc/refF12/`. It is written from scratch and imports nothing from `calc/track*` or `calc/ref*`. The worker's code was run only in separate processes, to get comparison numbers (`r5_rotation_worker.py`, `r6_factors_worker.py`).

## 1. Independent representation

`rc.py` uses a different representation from the worker's:

- **Transverse space.** The worker uses oscillator Wick "cyc" formulas. The referee works in position space instead:
  - h = -d^2 + w^2 x^2 - w + 2 w n_F;
  - e^{-tH} is the Mehler kernel;
  - the cyclic N-slot trace is an explicit Gaussian, evaluated in a zero-mode/Helmert basis with a Schur-complement inverse;
  - a and a^dag act as derivatives of the kernel;
  - moments follow from Isserlis' theorem with a complex mean.
- **Fermions.** All directions are explicit Jordan-Wigner matrices. Each odd operator is expanded into (direction, psi or psi^dag, boson factor) words, so there is no Koszul bookkeeping.
- **Dirac part.** Own gamma matrices, with traces built by explicit matrix products.
- **Quadrature.**
  - Feynman parameters: a partition of unity x_i^4 / sum_j x_j^4 with a Duffy map from each vertex, Gauss-Legendre with n points per collapsed coordinate. The worker uses barycentric subdivision.
  - Proper time: trapezoid rule in ln T.
  - Lebesgue simplex measure, prefactor 1/32 pi^2.

**Validation (`r0_fock.py`).** Against brute-force truncated Fock matrices, with E(khat) from expm on an enlarged space: 70 random (N = 3, 4; d = 1, 2; c and DD pattern) cases agree to 6.7e-16.

**Known weakness of the referee code.** The word expansion loses precision at small T in d >= 2: relative error of order eps/T^2 or worse (`r6_smallT.out`). This is harmless at Khat != 0, because m0 kills small T. At Khat = 0 with two transverse directions it limits the referee's planar triangle to about 1e-6 (Sec. 3).

## 2. Normalization

All numbers below are the referee's.

| quantity | result | source |
|---|---|---|
| 4D Bose-symmetric triangle in proper-time order | D_j/C = 0.99999998 on all legs, so \|C\| = 1/12 pi^2 to 2.4e-8 (n = 24) | `r2_khat0.out` |
| Covariant limit, one bulk leg, kappa -> 0 | F -> 1, i.e. \|k1.Gamma\| -> 3\|C\| = 1/4 pi^2. Fit with F(0) free: F(0) = 0.999999992 | `r3_internal.out` |
| Worker's F values at the worker's own kappa grid | 0.9222618, 0.4494944, 0.9916746, against the worker's 0.922262, 0.449494, 0.991675 | — |

The task also listed tau_tri = 2/(rho+2) and tau_box = 3/(rho+3) as normalization targets. They do not enter J1's claims and were not recomputed. L = C eps (k2 - k3) enters only through F, which is consistent.

## 3. Verdicts

### (a) Bulk-leg Ward identity of the odd box: CONFIRMED (two-code)

Same 4D momenta, omega = 1 and khat configurations as the worker. Contact triangles at n >= 20.

| config / row | referee \|k.A\|, \|khat.U\|, \|contact\| | WI rel. dev. (n) | worker |
|---|---|---|---|
| B1 leg 1, (K,4,4,4) | 6.0797e-3, 7.7118e-3, 6.3477e-3 | 2.6e-5 (12), 3.3e-7 (16), 1.2e-8 (20) | 6.080e-3, 7.712e-3, 6.348e-3; 1.0e-8 |
| B1 leg 2, (0^,K,4,4) | 4.6837e-3, 0, 4.6837e-3 | 1.4e-8 (20) | 4.684e-3 |
| B1x = B1 plus an empty orthogonal direction | identical to B1 to all printed digits | 3.3e-7 (16) | — (n-independence test, new) |
| B2 leg 1, (K,4,4,4) | 2.8461e-3, 3.7840e-3, 3.8539e-3 | 3.8e-7 (16), 1.8e-8 (20) | 2.846e-3, 3.784e-3, 3.854e-3 |
| B2 leg 1, (K,0^,4,4) [v = 2] | 1.1990e-3, 1.8681e-4, 1.2727e-3 | 4.1e-7 (16), 1.5e-8 (20) | 1.199e-3, 1.868e-4, 1.273e-3 |
| B3 leg 1, (K,4,1^,4) [v = 2] | 2.1754e-3, 2.3768e-5, 2.1965e-3 | 5.5e-6 (14), 1.6e-7 (18) | 2.2e-3, 2.4e-5 |
| B4 leg 1, (K,4,4,4), d = 3 | 2.3793e-3, 1.4195e-3, 2.6641e-3 | 1.1e-3 (8), 1.0e-4 (11); larger n not affordable | 2.4e-3, 1.4e-3; 8.3e-7 |

What this establishes:
- The deviations fall with the quadrature order in both codes, so the identity holds after the x and T integrals. The worker's "quadrature-limited" reading is correct.
- The worker's statement that for v = 2 rows the khat.U term is only 1-15% of k.A is confirmed (B2: 16%; B3: 1.1%). In B3 the v = 2 amplitude is tested to about 1.6e-7/0.011, i.e. 1.5e-5 relative.
- The non-abelian remark (colour dressing gives the Slavnov-Taylor identity) is standard and accepted as [P].

### (b) Khat = 0 triangle with bulk legs: D_j = C eps k k, independent of omega and khat: CONFIRMED (two-code, within the stated proper-time prescription)

`r2_khat0.out`, n = 24.

- **Collinear (q,-q,0) and (0,q,-q), one direction.** omega = 0.5, 1, 2 and q = 0.4, 1, 2. max\|D_j - D_j(khat = 0)\|/\|D_j(0)\| = 7.6e-8 (quadrature).
  - k.Gamma/C matches the worker to all four printed digits: 0.8940, 0.4873, -0.0578, 0.6107, 0.0346, 0.7434, 0.2362; and 0.8923, 0.4835, 0.6122, ...
  - dGamma matches too: 0.119, 0.580, 1.223, 0.445, ...
  - The worker's (0, q(0.6,0.8), -q(0.6,0.8)) row is a rotation of the referee's (0,q,-q) row.
- **Planar three bulk legs, two directions.** Five (omega, q) points. \|D_j/C - 1\| <= 7.4e-6. The deviation scales as q^2 (3.0e-7, 1.8e-6, 7.4e-6 at q = 0.4, 1, 2) and does not depend on omega. That is the referee's missing slice T < e^-12, needed because of the d = 2 precision issue of Sec. 1. It is not a physical effect.
- **Species sum.** One SM generation, omega_i = 0.5 to 1.6:
  - \|sum Y^3 Gamma\|/sum\|Y^3 Gamma\| = 9.1557e-2, identical to the worker;
  - defect 1.3e-10.

**New defect found in the worker's numbers (planar row).** The worker's code is not rotation-invariant at Khat = 0 in two directions (`r5_rotation.out`).

| khat configuration | worker's code: k_j.Gamma/C | referee's code: k_j.Gamma/C |
|---|---|---|
| unrotated, as in u2 | (0.647574, 0.689332, 0.424452) | (0.646560, 0.692868, 0.421923) |
| rotated by 0.7 rad, Khat = 1.1e-16 from rounding | (0.650850, 0.687416, 0.423092) | (0.646560, 0.692868, 0.421923) |
| rotated by 0.7 rad, Khat set exactly to 0 | (0.646563, 0.692871, 0.421924) | (0.646560, 0.692868, 0.421923) |

- The referee's code gives the same value for the original, rotated and reflected configurations, and it is stable in umin (-8, -10, -12) and n (16, 24).
- So the correct planar values are (0.6466, 0.6929, 0.4219). The worker's printed row (0.6476, 0.6893, 0.4245), and probably the planar dGamma values (0.586 against the referee's 0.588), are wrong by up to 3.6e-3. This is a rounding instability of the v = 0 Gram-form path: the T grid reaches e^-32, and a 1e-16 change in the Gram entries moves the result by 5e-3.
- D_j = C held to 1e-9 in all three worker runs. So the instability sits in a part that cancels from D_j and the claim survives. But the worker's quoted precisions (8.4e-12 for the planar row, and "non-eps residual") do not certify Gamma or the separate pieces in this configuration.
- The collinear rows are not affected: they agree between the two codes.

**Prescription.** D_j = (1,1,1) C is a statement about the triangle defined by x-before-T proper-time order with the e^{-T} subtraction of the 1/T term, whose x-integral vanishes. The note does state this in "Setting". It is not a property of the regulator: ray limits Khat -> 0 give Gamma_PT + L(w) instead (F5 Theorem 1). The Summary item (b) and Consequence (2) should repeat "in the proper-time prescription". The anomaly-free cancellation of the defect does not depend on this, because any species-independent prescription gives a defect proportional to sum Y^3.

### (c) Internal bulk legs

1. **One internal bulk leg, pointwise WIs: CONFIRMED (two-code).** `r3_internal.out`, omega = 1 and 2, kappa from 3e-6 to 3:
   - \|k1.Gamma + khat U\|/\|k1.Gamma\| = 2.7e-11;
   - 4D-leg WIs 1.7e-11.
   - At omega = 2 and kappa <= 3e-6 the referee's numbers break down: that is the referee's small-T rounding, not the worker's.
   - The "bridge / 1PR" topology statement is trivially correct [P].
2. **F = 1 + c_F kappa ln kappa, c_F = sum k^2/(48 omega^2): CONFIRMED (two-code), with a sharper check than the worker's.** Five-parameter fit on kappa from 1e-6 to 1e-2 with F(0) = 1 imposed, against the worker's 0.991 (fit of F^2):
   - omega = 1: A/c_F = 0.9991;
   - omega = 2: A/c_F = 0.9994 (fit range 1e-5 to 1e-2). This also confirms the 1/omega^2 scaling, which the worker did not test.
3. **U1U2 = (k.Gamma1)(k.Gamma2)/khat^2.** In one direction this is algebraically the same as the bulk WI (U = -k.Gamma/khat). It is not an independent [S] check at 4.3e-15. Retag it as [P], a corollary of item 1 (U parallel to khat by rotation covariance).
4. **The 1/n pole of the reducible exchange.**
   - The analytic chain is correct: h(kappa) = h0 F^2/(1 + kappa/k1^2), and <ln kappa>_n = psi(n/2) + ... ~ -2/n.
   - The coefficient -4 c_F h0 now rests on a two-code c_F.
   - The sign is consistent. The note's "-0.0286/n in units of h0/k1^2" equals the code's "+0.0286/n in units of lim_UU = -h0/k1^2".
   - The fold itself (remainders 0.143 to 0.201) was not recomputed: **UNVERIFIED** (single-code).
   - Physics remark for the note: this is not a UV pole. It says that the n -> 0 limit of the continued exchange does not exist for sum Y^3 != 0. The note's tag "reading [C]" is appropriate. The word "pole" should be accompanied by "divergence of the n -> 0 limit (transverse IR)".
5. **Anomaly-free exchange O(n) (<X>_n/n -> 0.1426): UNVERIFIED** (not recomputed).
6. **Two-internal-leg weights w_1(a,b;n): CONFIRMED as mathematics** (`r4_weights.out`, own 2D alpha quadrature):
   - n -> 0 closed form = direct v integral (0.5, 0.32395922, 0.17315865, 0.09804149);
   - n = 1: sqrt(a)/(sqrt(a) + sqrt(b)) exactly (0.36602540, 0.24025307, 0.16666667);
   - n = 0.5: 0.34053491, 0.19830793, 0.12226894, the same as the worker.
   - Their use inside a graph stays [C], as the note says.

### (d) n <= 1 profile averages

- **(d1) CONFIRMED (two-code).**
  - The skew-regulator limit rho_1 - p_K(0) E\|eta\| ln a = 0.581015 also follows in two lines, analytically. The referee's normalized quadrature gives 0.578896, 0.580804, 0.580994 at delta = 1e-2, 1e-3, 1e-4. The worker's finite-delta values differ (0.5709751 at 1e-2) because they are not normalized by P(allowed); the limit is the same.
  - Even regulator: 0.727446 at delta = 1e-2, the same as the worker.
  - The continuation argument E_n[w_i] = rho_i is correct [P].
- **(d2) UNVERIFIED** (not recomputed).
  - The changed pass criterion ("monotone, factor > 8") is acceptable only as a qualitative statement.
  - "Factor 11.3 against 16" from three points does not establish eps^2. The note's wording "consistent ... up to logarithms, not fitted" is honest, and should stay that weak.

## 4. Unstated limits or prescriptions

- **(b)** rests on x-before-T plus the e^{-T} subtraction (stated in "Setting"; restate it in the Summary).
- **The pole in (c)** rests on analytic continuation from n > 2 of an integral divergent at khat -> 0 for n <= 2. This is stated in Weakest point 4.
- **(d)** is an order-of-limits statement (eps -> 0 first). This is stated.
- **No hidden limit was found in (a).** The identity is exact at Khat != 0, and both codes converge to it.

## 5. Required revisions

1. **Sec. (b), table row "three bulk legs, planar" and the matching u2 output.** The k.Gamma/C values (0.6476, 0.6893, 0.4245) and the planar dGamma are numerically unstable in the worker's code: the result changes by up to 5e-3 under a rotation of the khat's, or under a 1e-16 change of Khat. Replace them with the rotation-stable values (0.6466, 0.6929, 0.4219) at omega = q = 1, or recompute with an exact-zero Khat and a rotated control. State that D_j is insensitive to this instability while Gamma is not. Add a rotation-invariance check to u2.
2. **Summary (b) and Consequence (2).** Add "in the proper-time (x-before-T) prescription". (1,1,1)C is a prescription value, not a regulator output.
3. **Retag "U1U2 = (k.Gamma1)(k.Gamma2)/khat^2 [S] to 4.3e-15"** as [P], a corollary of the pointwise bulk WI, not an independent computation.
4. **c_F.** Mention that the 1/omega^2 scaling is now checked (referee, omega = 2: A/c_F = 0.9994).
5. **The "1/n pole" wording.** Say explicitly that it is a divergence of the n -> 0 limit, from the transverse infrared, of the continued exchange for sum Y^3 != 0, not a UV pole. Keep "reading [C]".
6. **Weakest point 1** ("single code"). Update to two-code for (a), (b) (D_j), (c) items 1, 2 and 6, and (d1). Remain single-code: the fold and exchange numbers of (c) (items 4 and 5) and (d2).
7. **Optional.** The worker's u3 threshold change (kappa <= 20) is fine: the referee sees 2.6e-11 up to kappa = 3.

## 6. Index status (proposed; the referee did not edit the index)

- **C11c.**
  - Bulk-leg WIs: ESTABLISHED (two-code F10 + refF12) for one, two adjacent (including v = 2) and two opposite (v = 2) bulk legs, and n-independence with an empty extra direction. Four bulk legs, d = 3: consistent in two codes (magnitudes agree; the referee's deviation falls 1.1e-3 -> 1.0e-4 between n = 8 and 11, at the same rate as B1), confirmed only to 1e-4 by the referee.
  - Non-abelian = colour dressing: [P].
- **C11 (iii).** Unequal-omega boundary term at Khat = 0: COMPUTED, two-code: D_j = C eps k k independent of omega and khat (7.6e-8 collinear, 7e-6 planar referee; 1e-9 worker); defect of the anomaly-free sum 1.3e-10; amplitude sum 9.2e-2. Within the proper-time prescription; mechanism ARGUED.
- **C11 (iv).**
  - One internal leg: pointwise K.Gamma = 0 and 4D WIs two-code; F = 1 + c_F kappa ln kappa two-code (including the omega scaling).
  - Exchange limits (transverse projector, 1/n divergence for sum Y^3 != 0, anomaly-free O(n)): SINGLE-CODE; reading ARGUED.
  - Two-internal-leg weights: [P] (checked); their use in graphs ARGUED.
- **C11b caveat.** n = 1: even regulators and continuation give rho_i (two-code); the true-amplitude n = 1 average is SINGLE-CODE; 0 < n < 1 open.
- **J1.** Accept the worker's proposed removals and replacements. Add as a fix item, not as open physics: "F10 u2 planar Khat = 0 Gamma values rotation-unstable (5e-3); D_j unaffected". Add the opens "transversely polarized box ray limits" and "Khat = 0 box with bulk legs (omega dependence of the defect)".
- **Line-476 summary.** "(iii) COMPUTED two-code, prescription-dependent value, mechanism ARGUED".

## 7. Files

- `calc/refF12/rc.py` — common code
- `r0_fock.py`/`.out` — Fock check of the transverse factors
- `r1_box_wi.py` with `r1_box_wi_{B1,B1x_c0,B1x_c2,B2_c0,B2_c2,B3_c1,B4_c0}.out` — box WIs. B1x_c2 is a trivial zero: one c in an empty direction.
- `r2_khat0.py`/`.out` — Khat = 0 triangle
- `r3_internal.py`/`.out` — one internal bulk leg
- `r4_weights.py`/`.out` — two-internal-leg weights and (d1)
- `r5_*` and `r5_rotation.out` — rotation and umin tests; the worker's code was run in a separate process only
- `r6_*` and `r6_smallT.out` — pointwise factors, worker against referee, and the referee's d = 2 small-T rounding
- Run scripts: `run_r1.sh`, `run_r1b.sh`. Scratch: `fw/` (gitignored).

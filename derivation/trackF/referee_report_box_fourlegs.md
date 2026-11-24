# Referee report: J1c / Track F12, `derivation/trackF/trackF_box_fourlegs.tex`

Referee code: `calc/refF14/`. I wrote it from scratch. It imports nothing from `calc/track*` or `calc/ref*`, and I did not
run any worker module. All runs were on the desktop under the shared lock (one thread, nice 19, 2 GB). Each run took
2–20 min, so everything counted as cheap or medium. I queued three jobs on lenore (`F14_z4q2h15`, `F14_z4q1h15`,
`F14_b1h3`). They were still 26th–28th in a congested queue when the desktop runs had already given more than they
would, so I dequeued them and deleted their job directories before any of them started. No process of mine is left
on either machine.

## 1. What is independent here (a third representation)

The model is as stated in F4–F13: colour-ordered odd box, `G(q) = (-i qslash + DD) int dt e^{-t(q^2+H)}`,
`V^a = c_a E(khat)`, and `Delta_j = k_j.A + khat_j.U_j - contact_j` with the F11 contact terms. Every piece of the
evaluation is my own:

- **Transverse supertraces by the full thermal Wick theorem, for bosons and fermions alike.**
  - With `q = e^{-beta}`, `Z_B Z_F = (1-q)^{-1}(1-q) = 1` holds exactly. The weight `(-1)^F q^n = (-q)^n` is Gaussian, so fermions are contracted by a Pfaffian.
  - The ordered kernels are `<psi_X psi^+_Y> = +e^{-arc(X->Y)}/(1-q)`, `<psi^+_Y psi_X> = -e^{-arc(X->Y)}/(1-q)` and `<a_X a^+_Y> = e^{-arc(X->Y)}/(1-q)` in either order.
  - The E's enter through a Gaussian cumulant `Phi = K~^2 coth(beta/2)/2 - sum_{e<f} kappa_e kappa_f (1-e^{-d})(1-e^{-(beta-d)})/(1-q)` and through linear shifts of the a and a^+ insertions.
  - Directions are separated with a Koszul sign.
  - For comparison: F13's code (R) uses Fock-state paths plus a BCH kernel; the worker's code (W) uses closed "cyc" formulas.
- **Exact cancellation of the SUSY-enhanced powers.**
  - Every kernel is written as `z - D_XY`, with `z = 1/(1-q)` and `D` bounded, and each single-direction word sum is carried as a polynomial in `z`.
  - The exact degree of that polynomial is found once per pattern in exact rational arithmetic (`fractions`). The identically cancelling high powers are then dropped before the floating-point evaluation.
  - This was necessary. The plain floating-point word sum (`transverse_num`) is correct at moderate T: Fock-checked to 4e-14 (`t0_fock*.out`). At T = e^{-18}, however, it is wrong by O(1) in units of the physical term for |S| = 4 (`t2_symnum.out`: |sym − num|·T² = 2.2 against a true 2.5e-9). That error showed up as a spurious u_min dependence of the 4D reference, 48π²c1 = 0.9998 instead of 1, before the fix.
  - This affects only my own first implementation, which has a 1/β⁴ cancellation. R's Fock-path normalization has only 1/β³, which is harmless at R's u_min = −16.
- **Other components:**
  - Chiral (Weyl) Dirac matrices.
  - Feynman parameters in collapsed coordinates with tanh–sinh (double-exponential) nodes in every coordinate, keeping 1 − u exactly. Δ = ½Σx_i x_j|r_i − r_j|² and s_i = Σ_j x_j(r_i − r_j) are computed without cancellation. Convergence is controlled by the step h, not by a Gauss order.
  - Proper time: trapezoid in ln T on [−18, 22] (rays [−27, 22]), x summed at every T first.
  - Every leg's box is computed in its own rotated frame, not rotated by cyclicity. Cyclicity is then checked and agrees to 2e-9 at h = 0.2.
- **Validation:**
  - `t0_fock.py`: against explicit truncated Fock matrices with Jordan–Wigner signs across directions; d = 1, 2; N = 3, 4; all c/DD patterns; K̂ ≠ 0 and K̂ = 0. Worst deviation 1.2e-13 (d = 1, N = 3, 4 and d = 2, N = 3) and 4.1e-14 (d = 2, N = 4). `t0_fock.out` has no final RESULT line because that run hit the 1 h timeout during d = 2, N = 4; `t0_fock_B.out` covers d = 2, N = 4.
  - `t1_checks.py`: ∫dx C2 = 0 for the triangle T⁰ coefficient (1.8e-15) and C4 = 0 for the box (exact zero). These justify the e^{−T} subtraction in the S = {} triangle.
  - `t2_symnum.py`: the polynomial-in-z version against the plain version at moderate T, to 1e-13.
  - **K̂ ≠ 0 exact Ward identity** (`z4_G_h0.3.out`; four bulk legs, three directions, generic v with Σv ≠ 0): |Δ_j|/|Δ^4D| = 3.6, 8.5, 4.9, 9.9 × 10⁻⁷, while |k·A| = 2.09 and |k̂·U| = 1.45. This checks independently the c-vertex normalization, the Koszul signs and the signs and merged momenta of the contact terms, which in the worker's R drivers were "the same formulas typed twice".
  - **4D reference:** 48π²(c1, c2, c3) = (1.00000000, <1e-9, <1e-9) on all four legs at h = 0.2. This is my own normalization, not taken from W or R.

## 2. Claim-by-claim verdicts

### (1) Z4: four bulk legs, three directions, F11 momenta: Δ_j = Δ_j^4D = (1/48π²)εk_j on every leg — **CONFIRMED**

The entries are max_j |Δ_j − Δ_j^4D|/|Δ^4D|. The convergence study is in the tanh–sinh step h; the cost per point is 2, 7, 11 and 20 min.

| (ω, q) | h = 0.4 | h = 0.3 | h = 0.25 | h = 0.2 | pieces \|δk·A\|, \|k̂·U\|, \|A−A4D\|/\|A4D\| |
|---|---|---|---|---|---|
| (1, 2) (worst for W and R) | 1.1e-4 | 3.6e-6 | 1.4e-7 | **1.3e-8** | 2.431, 1.542, 0.913 |
| (1, 1) | 9.7e-5 | 3.3e-6 | 1.7e-7 | **4.2e-9** | 0.981, 0.611, 0.363 |
| (2, 1) | – | 8.3e-6 | – | – | 0.623, 0.407, 0.236 |
| (0.5, 1) | – | 2.1e-6 | – | – | 1.359, 0.817, 0.488 |

- **Fits:** 48π²(c1, c2, c3) = (1.000000, ≤6e-9, ≤6e-9) on every leg at h = 0.2, at both q = 1 and q = 2.
- **Pieces:** they agree with W and R to all three printed digits at all four points, so three codes now agree.
- **Cutoffs at q = 2, h = 0.25:**
  - du 0.2 → 0.1 changes nothing (1.38e-7 in both runs).
  - Raising u_min from −18 to −14 changes the result by 6e-7 ≈ e^{−14}. That is an O(T_min) tail, so there is no T⁰ or log remnant in the proper-time prescription.
- **Comparison with the worker:** the convergence is spectral (×30 per step), and the defect reaches 1e-8. That is two to three orders below W's order-12 value (2.9e-6) and R's n = 10 value (1.2e-5) at q = 2.

### (1') Y4: two directions, F13 momenta (R only in F12) — **CONFIRMED**, so now two codes

| (ω, q) | h = 0.3 | h = 0.25 | pieces |
|---|---|---|---|
| (1, 1) | 3.0e-6 | – | 0.910, 0.792, 0.306 |
| (0.5, 1.5) | 2.1e-6 | 2.9e-7 | 1.874, 1.612, 0.628 |

- The pieces equal F12's R values. R's 1.4–2.8e-4 at n = 8 is therefore R's quadrature level, as the worker says. It is not a property of these momenta.

### (2) Transversely polarized spectator with four bulk legs (Z4, ω = q = 1) — **CONFIRMED**

| case | h = 0.3 | h = 0.25 | \|k·A\|, \|k̂·U\|, \|contact\| |
|---|---|---|---|
| leg 1 contracted, leg 2 transverse (direction 3) | 8.4e-8 | 8.3e-9 | 0.099, 0.036, 0.071 |
| leg 3 contracted, leg 1 transverse (direction 1) | 3.1e-7 | 9.9e-9 | 0.193, 0.012, 0.188 |

The pieces equal W and R digit for digit.

### (2') Old F11 spectator rows Z1–Z3 with R — **UNVERIFIED by me**

I did not recompute them. The worker's R numbers are internally consistent: they are of the same size as W's and fall with order.

### (3) Box ray limits B1, B3, B4 — **CONFIRMED** (third code)

The table gives 48π²X_j at s = 0.01 and s = 0.001, with h = 0.3 and u_min = −27.

| ray / leg | s = 0.01 (mine) | F11/F12 | s = 0.001 (mine) | perp at 0.01 / 0.001 |
|---|---|---|---|---|
| B3 leg 1 | (−5.999365, −0.000042, −5.999316) | (−5.99937, −0.00004, −5.99932) | (−5.999991, −0.000001, −5.999991) | 8.17e-6 / 8.17e-8 (F11: 8.2e-6 / 8.2e-8) |
| B3 leg 3 | (−5.999357, −0.000051, −5.999419) | (−5.99936, −0.00005, −5.99942) | (−5.999991, −0.000001, −5.999992) | 8.42e-6 / 8.42e-8 |
| B4 leg 1 | (−5.999449, −0.000001, −5.999370) | (−5.99945, −0.00000, −5.99937) | (−5.999993, −0.000000, −5.999992) | 1.22e-5 / 1.22e-7 |
| B4 leg 3 | (−5.999524, −0.000126, −5.999528) | (−5.99952, −0.00013, −5.99953) | (−5.999993, −0.000001, −5.999993) | 1.50e-5 / 1.50e-7 |
| B1 leg 1 | (−5.999181, −0.000074, −5.999042) | (−5.99918, −0.00007, −5.99904) | (−5.999989, −0.000001, −5.999987) | 9.05e-6 / 9.05e-8 |
| B1 leg 4 | (−5.999048, +0.000123, −5.999048) | (−5.99905, +0.00012, −5.99905) | (−5.999987, +0.000002, −5.999987) | 1.26e-5 / 1.26e-7 |

- **Other legs:** B4 leg 2 and B1 legs 2 and 3 agree in the same way (`rays_B*.out`).
- **Convergence in h:** B3 at h = 0.25 reproduces h = 0.3 to 1e-6.
- **Ward-identity projection** 48π²(contact − k·A)/w_j at s = 0.001: within 3e-6 of X_j on all 9 leg–ray pairs. For example, B1 leg 4 gives (−5.999985, +0.000003, −5.999988).
- **Exact K̂ ≠ 0 Ward identity** along the rays: 1e-8 to 3e-7 relative to |k·A|.
- **Ray independence:** 48π²X_j → (−6, 0, −6) on all four rays is now three-code.
- **Remark:** what the worker calls "digit-for-digit agreement at s = 0.03" is physics, the genuine O(s²) approach, not shared quadrature error. All three codes reproduce it at s = 0.01 to 5–6 digits.

### (4) Triangle rays T2, T3 — **UNVERIFIED by me**

I did not recompute them. The worker's R outputs (`r2_T*_16.out`) were read and are consistent with F11.

### (5) Two transversely polarized legs (U2) — **UNVERIFIED by me**

I did not recompute these either. One point needs fixing in the note: at order 6 the W−R gap in |A⁰⁰| is 1.2e-4 to 2e-4 relative. The claim "R moves by 8e-5 from n = 6 to 8" supports reading this gap as the quadrature level. However, only the adjacent case was rerun at n = 8; the opposite case has a single order. The s² fall-off numbers agree with F11 only to 2 digits.

### (6) Mechanism (T → 0 boundary term) — remains **[C]**

My numbers do not test it beyond showing that Z4 holds, with u_min dependence O(T_min).

## 3. Required revisions (none changes a conclusion)

1. **State the per-step factor exactly.** Summary item 1 and Sec. 1 say "falling by a factor 5–12 per order step at every point". At q = 2, order 10 → 12 the factor is 4.8 (1.37e-5 → 2.87e-6). Say "4.8–12".
2. **Y4 is no longer single-code.** Update Y4 to "two-code (refF14: 3.0e-6 at (1,1) and 2.9e-7 at (0.5,1.5), h = 0.25)". Remove the "single-code (R)" tag in the claims table, and replace Weakest point 2's "single order" remark for (0.5, 1.5).
3. **Add the third code.** Add refF14 to the Z4, spectator and box-ray rows: an own thermal-Wick representation, tanh–sinh rule, 1e-8 at h = 0.2, the exact K̂ ≠ 0 WI check, and an independent 4D normalization. Weakest point 1 (R drivers re-typed by the same hand) is answered for Z4, Y4, the Z4 spectators and B1/B3/B4, because my drivers check the contact-term formulas independently through the exact K̂ ≠ 0 Ward identity. It is not answered for T2/T3, U2 or the Z1–Z3 spectator rows.
4. **Qualify the U2 opposite case.** In Sec. 2 "Two transverse legs", say that the n = 8 rerun was adjacent only. The opposite-pair W−R gap of 2e-4 is then attributed to quadrature by analogy, not by a convergence test.
5. **Optional: note the precision hazard.** Mention that at small T the transverse word sums have SUSY cancellations of order (1−q)^{−3} (R) or worse. A code that works at u_min ≪ −16 must cancel them exactly; see refF14 `rq.py`. It explains why u_min cannot simply be lowered in R or W.
6. **Optional: fix the run-split wording.** The note says "five points (W) / five points (R)". It should say that R ran all five points at n = 8 and only q = 2 at n = 10.

## 4. Proposed index status

- **C11, J1b/F11 update (a), four bulk legs:**
  - ESTABLISHED: three codes (W orders 6–12; R n = 8/10; refF14 h = 0.4–0.2 down to 1.3e-8 at q = 2 and 4.2e-9 at q = 1). Pieces identical in all three codes.
  - Y4 (two directions, F13 momenta): ESTABLISHED, two codes (R; refF14 to 3e-7).
  - Mechanism: ARGUED.
- **Zero defect with a transversely polarized spectator:** ESTABLISHED for the two Z4 cases (three codes, refF14 to 1e-8). The Z1–Z3 rows are two-code (W, R), with the R part not independently refereed. "ESTABLISHED (two codes)" is acceptable there given F13's earlier independent review of R's evaluator.
- **(b) Triangle rays T2, T3:** ESTABLISHED (two codes, W and R; R driver not refereed by refF14).
- **(c) Ray independence B1, B3, B4:** ESTABLISHED (three codes; refF14 reproduces 48π²X_j to 5–6 digits at s = 0.01 and the WI projection to 3e-6).
- **(d) Two transverse legs:** ESTABLISHED (two codes), with the caveat that the opposite case was tested at one R order only.
- **J1:** remove "K̂ = 0 box with four bulk legs; second code for rays B1/B3/B4 and two transverse legs" from Remaining. Mark it DONE (J1c/F12, 2026-11-23, refereed: `derivation/trackF/referee_report_box_fourlegs.md`, `calc/refF14`).
- **C11c (F10 update):** unchanged, as the worker says.

## 5. Files

Everything is in `calc/refF14/`.

- **Code:** `rq.py` (evaluator), `z4.py` (K̂ = 0 defects, spectators, K̂ ≠ 0 WI check `G`), `rays.py` (box rays).
- **Tests:** `t0_fock.py` (Fock-matrix check), `t1_checks.py` (exact ∫dx C2, C4), `t2_symnum.py` (polynomial-in-z against plain evaluation).
- **Run scripts:** `run1.sh` (lock wrapper), `run_local.sh` (all runs).
- **Outputs:** `*.out`.

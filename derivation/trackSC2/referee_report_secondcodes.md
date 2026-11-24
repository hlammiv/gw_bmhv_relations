# Referee report: Track SC2 second computations (secondcodes.tex)

Referee code: `calc/refSC2/` (no worker or existing module imported). Scripts and outputs:
`r1_c2_levelsum.py/.out`, `r1b_c2_levelsum_direct.py/.out` (C2), `r2_f6_s1_gauge.py/.out` (F6), `r3_c6_dtildeG.py/.out` (C6). J11 and C8 were checked by reading the sources and papers (read only).

## Verdicts

| item | worker claim | verdict |
|---|---|---|
| C2 | level sum first, no cutoff: the (a^2)^2 integrand "integrates to exactly zero", absolutely convergent | **REFUTED (argument); the conclusion survives only with an IR prescription for the zero mode.** The cutoff law is right up to a sign misprint in the tex |
| C6 | D~_G by Ward-identity reduction, 24 entries to 5e-7 | **CONFIRMED** (independent referee code, 4 points x 6 structures, to 6e-7) |
| C8 (a2) | L1 - A = xi/n + (3-xi)/2; the remainder sign is a convention | **CONFIRMED**; the sign really is a convention (rem_X = -rem_G); minor 5e-4 numerical difference |
| F6 (1-xi) | refM5 engine extended to the gauge part; H 2/3, q^2 13/24, S1 1/9, S2 -47/72 (s^2) | **CONFIRMED for S1 by a genuinely independent code**; H2 and S2 remain one code (shared engine) |
| J11/B7 | direct non-abelian a2 = kernels = CFV (A21)/(A22) non-eps = BM parity even | **CONFIRMED**; transcriptions checked against the TeX sources |

## C2 (theory A four-photon local term)

**The decisive step is wrong.** The script builds the t kernel with a Gaussian cutoff, K_eps(t) = -eps^2 t/(t+eps)^4. It then sets eps = 0 *before* the t integral, finds K = 0, and concludes that the level-summed integrand integrates to zero. But int_0^oo K_eps dt = -1/6 for every eps. So K_eps -> -(1/6) delta(t), not 0, and the eps -> 0 limit of the tower is -(1/6) w(0+) per Dirac, w = coth^n(wt).

The actual no-cutoff quantity is as follows (referee derivation; numbers in r1):
- Per level, F_k(u) = -m_k^4/(u+m_k^2)^4. The zero mode has F_0(u) = 0 pointwise for u > 0. Its proper-time representation int dt e^{-tu}(-t + u t^2 - u^2 t^3/6) is also identically 0 for u > 0.
- So the pointwise level sum is S(u) = sum_{k>=1} g_k F_k(u), with the zero mode contributing nothing. S is absolutely integrable for n < 0 (S ~ u^{n-2}).
- With weight (w - 1), the t-u Fubini swap *is* legal: (w-1) decays exponentially at large t and is bounded at small t. It gives
  **int u du S(u) = -int_0^oo ds (w(eps s) - 1) s/(1+s)^4 -> +1/6 per Dirac (+1/12 Weyl-equivalent), for every n < 0**. This equals -(1/6) x Abel-sum_{k>=1} g_k = -(1/6)(-1).
- The worker's zero comes from swapping the integrals with the full w, including the "1" (zero-mode) piece. That swap is not absolutely convergent at large t: the integrand goes like int dt/t. It assigns the zero mode the value -1/6, which is its m -> 0+ limit (IR-concentrated at u ~ m^2), not its massless integrand, which is 0.
- Numerics. The pointwise S(u) from the explicit level sum (K = 2e5) and from proper time with weight (w - 1) agree to 10 digits at u = 0.1, 1, 10 (n = -0.5, -0.3). The Abel sum of sum_{k>=1} g_k is -1. Direct u integral of the explicit level sum (r1b_c2_levelsum_direct.out, no proper time, no swap): **0.16666667 (n = -0.5), 0.16666666 (n = -0.3)**, against SC2's 0. The proper-time u integral in r1 has roundoff (0.155). At n = -1.5 the g_k grow and alternate (from the (1+q)^n factor), and r1b gives 0.1737. I leave that case numerically unsettled; the worker's own Gaussian law also misses by 20% there. The regime n -> 0- is settled.

**Consequence.** "Exact zero for every n < 0 without a cutoff" is false. The absolutely convergent sum-first integral is +1/12 (Weyl units), not 0. The total is zero only if the massless zero mode at exactly zero external momentum is given its IR value -1/12: zero mode defined as m -> 0 last, or by the same cutoff as the tower. That is the same assumption refFF made with the sharp cutoff. The Gaussian-cutoff run is therefore not an independent route: it uses the same proper-time swap for the zero mode (its "bare zero mode (any L) = -1/12" is the swapped value; the pointwise massless integrand with e^{-u/L^2} gives 0).

The conclusion "no (A^2)^2 counterterm" is still defensible, but by a different argument, which the note should give instead. Use the ln form, sum_k g_k ln((l+a)^2 + m_k^2), including the zero mode's ln((l+a)^2). Its IR is integrable, and the tower makes the a^4 surface term vanish like Lambda^{2n} for n < 0. Shift invariance l -> l - a then gives exactly 0. In the diagram form this is the statement that the zero mode's zero-momentum value must be taken IR-regulated (-1/12). The zero-momentum (A^2)^2 coefficient of the massless zero mode is IR-ambiguous. For that reason "the zero-momentum coefficient settles the counterterm question" needs the momentum-dependent amplitude, or at least the m -> 0-last prescription stated as an assumption.

**Cutoff law.** The .out has pi n(n^2-1)/(12 sin pi n) (L^2/w)^n, and I derive the same: -int ds (w s)^{-n} s/(1+s)^4 = -(1/6) Gamma(2-n)Gamma(2+n) = -pi n(1-n^2)/(6 sin pi n) per Dirac. The tex (Sec. 1, third bullet) has an extra minus sign: **-**pi n(n^2-1)/(12 sin pi n). With that sign the value at n = -0.5 would be +9.8e-3, not -9.8e-3, and the limit would be +1/12, not the -1/12 the text states. This is a misprint; the numbers are right.

## C6 (D~_G)

I derived the reduction independently. From the tree identity, Lambda_G = (d) - (b) - (c) + (a) between zero modes, and (a) is proportional to e^{-k^2/2} gamma^mu, so it drops out of D~. My derivation of the coherent-state factors is E(v) = exp(i v.(a+a^+)), M0 = exp[-(1-u1u2)l^2 + (u1-u2)l.k - k^2/2], M2 = 2w u1u2 l^2 M0. These were checked with truncated oscillator plus fermion matrices to 2e-16, together with D^2 = H. At n = 0 the l-hat Gaussian gives X and u1u2 k^2 d^2/(8w sigma^2).

(b) and (c) contribute only to gamma^mu (p'^2 and p^2 times a 2D integral). Own quadrature (ln rho panels, cosine-clustered simplex), own least-squares projection.

Result (r3): all 4 points x 6 structures agree with the trackF_vertex table to <= 5.9e-7. The grid change is <= 1.5e-6, the projection residual is 1e-17, and the overall sign is fixed (with the sign flipped the deviation is 6e-2 to 9e-2). The worker's reduction is a genuinely different method from trackF3's direct three-vertex Wick chain, and the numbers now have three codes. CONFIRMED.

## C8 (a2)

- Independence. The worker uses the same reference split as refF4/r3: g -> its large-Q power form, which is the Fourier image of h -> c1 t^{-n/2}. It evaluates in momentum space with G(a,b), and refF4 uses proper time and Feynman parameters. So the evaluation and the code are different, but the asymptotic split and the "remainder is O(n)" argument are the same. That is acceptable as a second computation of the closed form; it should be described as "same split, independent evaluation".
- Sign. In refF4/r3_a2_gauge.py the printed gauge quantity is "(L1-A)_xi/(1-xi)", i.e. the coefficient of (1-xi), with reference -1/n + 1/2. `full(...)[1]` has the same sign convention, so rem_X is the remainder of the (1-xi) coefficient, which is -L_G. The worker writes the total as -(1-xi)L_G with L_G = 1/n - 1/2. Hence rem_G = -rem_X: +1.216, +1.093, +1.049 against -1.2151, -1.0912, -1.0488. **This is a convention, not a discrepancy.** CONFIRMED.
- Minor. The Feynman remainder at n = -0.2 is -0.6864095 (worker) and -0.686045 (refF4). That is a 5e-4 relative difference, larger than the worker's own grid change (2e-5). It is immaterial for the O(n) statement, but the text should not call these "the referee's numbers" to more than 3 digits.

## F6 ((1-xi) part)

The worker states the limitation correctly: the second code is refM5's engine, so only the author's trackM5 code is independent of it.

**Referee's independent check of S1** (r2_f6_s1_gauge.py). It shares nothing with trackM5, refM5 or SC2: no FORM, no frames, no hat-moment tables. Explicit 4x4 Euclidean traces with componentwise Lorentz sums. Tensor reduction by my own Schwinger-parameter formula for one-loop massless tensor integrals in d dimensions, with indices restricted to 4D (that is exact for bar numerators). The S1 factorization is derived from the routing, and all 24 orderings (counting Pa <-> Pb) are enumerated. The valid S1 orderings come out as 16 of 24 = 8 of 12 graphs, as in M5.
- Validation: one-loop S1/(H0 s^2) = -0.500000000000 (M5: (2/3)qq / (4/3), qq = -s^2).
- **Two loops S1: (1-xi) coefficient / Feynman part = 0.083333333333 = 1/12**. Both parts are pole-free (|pole| < 4e-14). Three q directions and magnitudes were checked, and the s^2 scaling is exact. With the two-code Feynman entry -4/3 qq, this gives **(1-xi) S1 = -1/9 qq**, as in Track M5 and SC2. The photon gauge numerator enters through -rbar-slash (x) rbar-slash / r^2, i.e. independently of the worker's "kbar-slash ... kbar-slash/k^4" implementation.

H2 (13/24) and S2 (-47/72) were not recomputed independently. They remain trackM5 plus the shared-engine code (SC2/refM5). The cancellation 13/24 + 1/9 - 47/72 = 0 now involves one independently checked term.

## J11 / B7

- Gilkey form: a2 = E^2/2 + (1/6) nabla^2 E + (1/12) Omega^2, with omega = a/2 and E = b - d.omega - omega^2 for D_A^2 = d^2 + a.d + b. This is correct (Vassilevich 4.27 flat). The comparison with the diagrammatic kernels (kernels_d4.json, a different method) to 6e-16 on random non-abelian fields is the real content, and it cannot be accidental.
- CFV transcription, checked against papers/2205.10381 src paper.tex l.1296-1306. (A21): 4/3 DDD.A, +8i/3 [A_mu, D_nu V_mu nu], -2i/3 [A_mu nu, V_mu nu]. (A22): -8 A(D.A)A, -8/3 {D_mu A_nu + D_nu A_mu, A_mu A_nu}, +4/3 {D.A, A^2}. AVfs with +i[V,V] + i[A,A] and +i[V,A] + i[A,V]. CFV's D = d + iA (l.261), matching the code's DV X = dX + i[V,X]. All coefficients and signs agree.
- BM transcription, checked against papers/2004.14398 src l.2623-2704 (BonDeG, BonDeGG first line, BonDeGGG first line), with D = d - igGT (l.675), S2 delta = Tr TT (l.856), and A_R^{abcd} as printed. Redoing the contraction myself gives the three terms in the ratio (+1/3, -i/3, -1/3) x (d d^2 A, [A, d^2 A - 2 d d.A], d(AAA - A A_nu A + A_nu AA)) in the variables alpha = gc, A = -gG. That is the worker's expression times an overall -1. The relative signs, which are the content of the check, agree. The overall sign belongs to the J11 Minkowski -> Euclidean dictionary (two contractions, Delta_E = -i Delta_M), and it is fixed independently by the CFV check's A -> -A control (deviation 2.00). The relative sign of the quadratic term depends on A = -gG (BM's g sign). That is the I4 sign issue and is handled correctly here.
- CONFIRMED.

## Required revisions

1. C2: delete "Without a cutoff (eps = 0) it is identically zero ... exactly zero for every n < 0" and the corresponding .out line. Replace it with: the no-cutoff sum-first integral of the diagram integrand is +1/12 (Weyl units), n independent. Zero requires the zero mode's IR value -1/12 (m -> 0 last, or a common regulator). Give the shift-invariance argument for the ln form as the reason the IR value is the right one, and state the prescription as an assumption. Do not present the Gaussian run as cutoff-independent; it uses the same zero-mode prescription. Fix the sign of the cutoff law in the tex to +pi n(n^2-1)/(12 sin pi n) (equivalently -pi n(1-n^2)/(12 sin pi n)).
2. C2 "Dimension counting ... settles the counterterm question": add that for the massless zero mode the zero-momentum coefficient is IR-ambiguous, so the statement holds with the m -> 0-last prescription.
3. C8: describe the method as "same asymptotic split, independent momentum-space evaluation". Quote the refF4 remainders to 3 digits only (5e-4 difference).
4. F6: cite refSC2/r2 as an independent check of the S1 (1-xi) entry. Say that H2 and S2 (1-xi) are still shared-engine.
5. No change needed for C6 or J11.

## Proposed index status

- **C2**: Pi stays ESTABLISHED. Four-photon "no finite counterterm": keep it single-code in substance. Status "ESTABLISHED under the zero-mode IR prescription (m -> 0 last / common regulator; refFF sharp cutoff and SC2 Gaussian cutoff agree); the SC2 'no-cutoff exact zero' is wrong (the no-cutoff sum-first integral is +1/12; referee_report_secondcodes.md)". The shift-invariance argument should be added before calling it two-code.
- **C6**: drop "(D~_G SINGLE-CODE)". Add R: trackSC2/secondcodes.tex Sec. C6 and refSC2/r3 (three codes agree to 6e-7).
- **C8**: "(a2) general xi: two computations (refF4/r3 proper time; trackSC2/c8_a2 momentum space; same asymptotic split)". Sign of the gauge remainder: convention.
- **F6**: "(1-xi) part: trackM5 + shared-engine second code (trackSC2/f6_xi, refM5 engine); S1 (1-xi) entry independently confirmed (refSC2/r2, ratio to Feynman part = 1/12 exactly); H2, S2 (1-xi) not independently recomputed".
- **B7**: add "non-abelian a2 evaluated directly for general (R,L) (trackSC2/j11_a2): = kernels, = CFV (A21)/(A22) non-eps, = BM parity-even, to 1e-15; transcriptions refereed". **J11**: the "non-abelian a2 non-eps part evaluated directly" item is DONE. "Beyond one loop" stays open.

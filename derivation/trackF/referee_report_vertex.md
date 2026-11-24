# Referee report: `trackF_vertex.tex` (Track F3, theory-B zero-mode vertex at khat_e != 0)

Referee code is in `calc/refF5/` (`run_all.sh`). I wrote it from scratch. It does not import `calc/trackF2` or `calc/trackF3`. I compared against the author's printed numbers only. I did not modify any of the author's files.

| script | what it does | runtime |
|---|---|---|
| `f1_flat_uv.py` | **Analytic UV limit, derived independently.** As rho -> 0 the coefficient h(rho; n) is the *flat* (4+n)-dimensional integrand at zero external momentum. I evaluate it with explicit Jordan-Wigner Clifford matrices c_a for n = 1..6 and Gaussian tensor moments, fit it exactly as a polynomial in n, and do this for Feynman and gauge parts and for arbitrary charges (Y_R, Y_L, Y_LR). | 10 s |
| `f2_transverse_matrix.py` | Explicit-matrix Fock computation at n = 1 and n = 2 (oblique kappa), with direct Gauss-Hermite quadrature over lhat, of the four Feynman-gauge transverse factors printed in Sec. 2 of the note. Also checks the operator identity E^-1 DD E = DD + i khat.c. | 3 min |
| `f3_feynman_dtilde.py` | My own Feynman-part integrator: my own 4D Dirac algebra, quadrature on rho x simplex with a Duffy map (the author uses a log-proper-time tensor grid), my own projection. It computes D~_F(n) at the author's point and at a new point (p^2, p'^2, p.p') = (0.7, 1.6, -0.2), omega = 0.2 and 2.5, kappa^2 = 0.005 ... 12. | 10 min |

Note on the machine: the load average was about 38 on 20 cores during this review. Unthreaded numpy (`OMP_NUM_THREADS=1-2`) is about 100x faster than the default here.

## Verdict table

| # | claim | verdict | evidence |
|---|---|---|---|
| 1 | Pole = -(2 xi/n) gamma^mu e^{-kappa^2/2} = delta Z_2 x tree, so Z_1 = Z_2 at khat_e != 0; khat_e.Lambda^a has no pole | **CONFIRMED**, and exact (not only at sample points) | f1, independent: h_F(n) = 1 + n + n^2/4 and h_G(n) = 1 + (5/12) n + n^2/24 exactly (fit residual 1e-14). That gives h0_F = h0_G = 1 and h1_F = 1, h1_G = 5/12, as in the note. For the kappa dependence, see A1 below: an analytic small-rho expansion of the Feynman factors, plus the locality argument for the full vertex. The residue is exactly e^{-kappa^2/2} for all khat_e. |
| 2 | Bulk Ward identity K_M Lambda^M = E_e Sigma(p) - Sigma(p') E_e, exact at fixed L, needs khat_e.Lambda^a | **CONFIRMED** (as an identity); its role is **OVERSTATED as evidence** | f2 checks E^-1 DD E = DD + i khat.c to 7e-16. Given that identity and [Gamma(L), E_e] = 0, the Ward identity is the textbook Ward-Takahashi derivation: it holds because theory B with uniform charge is exactly gauge invariant. The integrated check (c2) is a check of the code, not of the physics. See A2. |
| 3 | No finite non-invariant restoring counterterm (c = 0) | **CONFIRMED** within scope (one loop, abelian, gamma5-even) | The conclusion follows from exact gauge invariance of the regulated theory plus invariant counterterms (delta_K, delta_c, delta_omega/delta_M are each gauge invariant). At khat_e = 0, which is where the n -> 0 exchange samples, the identity reduces *exactly* to the 4D identity k.Lambda_00 = Sigma_00(p) - Sigma_00(p'). The claim that the test "has power" is only partly demonstrated. See A2. |
| 4 | D~ = Lambda(khat_e) - e^{-kappa^2/2} Lambda(0) is finite, nonzero, non-polynomial, O(kappa^2) | **CONFIRMED**; "O(kappa^2)" is **true by construction** and not a finding | f3 reproduces the author's D~_F at (1,1.3,0.8), omega = 1, kappa^2 = 1: n = 0 to 1e-6 (all six structures), n = +-0.1 to 6e-6. At the new point the ratio D~_F(0)/kappa^2 converges as kappa^2 -> 0: gamma^mu coefficient -0.3107, -0.3084, -0.2995 (omega = 0.2) and -0.7241, -0.7188, -0.6980 (omega = 2.5) at kappa^2 = 0.005, 0.02, 0.08. D~_F is smooth through n = 0 (second difference 4e-3 against first difference 6e-2). See A3. |
| 5 | BMHV benchmark R -> (Y_R-Y_L)[Y_R^2 + Y_LR^2 - (1-xi)(Y_R-Y_LR)^2/6] gamma^mu; Y_LR = 0 gives (5+xi)/6 (Y_R-Y_L) Y_R^2 | **CONFIRMED**, including the cross term | f1, independent flat-UV derivation with 24 random charge sets and a general cubic fit: R_F = (Y_R-Y_L)(Y_R^2+Y_LR^2), R_G = (Y_R-Y_L)(Y_R-Y_LR)^2/6. Deviation from the author's form is 3e-14. h0 of the remainder is 0 (< 4e-14), so there is no pole at khat_e = 0. At (Y_R, Y_L, Y_LR) = (0.83, 0.37, 0.61) the flat limit gives R_F = 0.488060 and R_G = 0.003711, identical to the author's c4(c) UV numbers. See A4 for the routing check. |

No claim is wrong. The required changes below are about how claims 2-4 are presented, and about two small gaps.

## Details

### A1. Is the residue really e^{-kappa^2/2} for every khat_e? (attack (a), second half)

Yes. There are two independent arguments, and the second is a proof at one loop.

1. **Explicit small-rho expansion (Feynman part).** I verified the tex formulas against explicit matrices (f2: n = 1, 2, oblique kappa, agreement to all 12 printed digits). With s, t_i = O(rho):
   - d = u1 - u2 = 2 omega (t2 - t1) + O(rho^2) and sigma = rho + O(omega rho^2).
   - The exponent of X is -kappa^2/2 + kappa^2 omega (t2-t1)^2/(2 rho) = -kappa^2/2 + O(kappa^2 omega rho).
   - Every explicit kappa^2 term in the prefactors is O(omega) or O(omega^2 rho). Examples: gg11 has kappa^2 u1u2 d^2/(8 omega sigma^2) = O(omega), and cc11 has 2 omega kappa^2 u1u2 and kappa^2 d^2/(2 sigma) = O(omega^2 rho). The leading terms are O(1/rho).

   So h(rho -> 0) = e^{-kappa^2/2} x h(rho -> 0)|_{kappa=0}, with corrections O(omega rho) that are uniform in kappa (X <= e^{-kappa^2/4}, see A3). Both h0 and h1 therefore carry exactly e^{-kappa^2/2}.
2. **Locality.** The UV limit is the flat (4+n)-dimensional vertex. The scales omega and khat_e are soft: omega has dimension 2, and the khat_e dependence of the loop is polynomial at the UV. The pole is therefore the insertion of the bulk local counterterm delta_K Psibar gamma^mu A_mu Psi. Its zero-mode matrix element is <0|gamma^mu E_e|0> = gamma^mu e^{-kappa^2/2}. The non-polynomial e^{-kappa^2/2} comes from the external wavefunction overlap, not from the loop. f1 confirms that the flat-limit residue is pure gamma^mu with h0 = 1 in both parts.

Required change: replace the item "Weakest point 1" with this argument. The note's own Sec. 3.1 "Why" paragraph already contains it; it should be stated as a proof, not as power counting backed by samples.

### A2. Is the Ward identity the right one, or one that holds automatically? (attack (a), first half)

It is the full gauge Ward identity of the regulated theory. It holds automatically, because theory B with uniform charge (Y_L = Y_R = Y_LR, forced by gauge invariance of DD, as in the previous report's D5) is an exactly gauge-invariant (4+n)-dimensional theory with a gauge-neutral profile. That makes it the right identity, but it also means that "c = 0" follows from that symmetry and needs no computation. The integrated check at n = -1, -0.7 tests the code.

The identity is not blind to the BMHV-type breaking. It includes the transverse vertex. In flat space (f1), (-1)^F plays the role of gamma5 and anticommutes with c_a, so a mismatch is precisely a breaking of the identity. Two scope remarks are needed:
- The physically relevant 4D statement is the identity at **khat_e = 0**. There E_e = 1, khat_e.Lambda^a = 0 and the right side is exactly Sigma_00(p) - Sigma_00(p'), with no Sigma_J0 folding. The note should say explicitly that this is the 4D Ward identity of the zero-mode theory at every n. At khat_e != 0 the identity mixes in Sigma_J0 and the transverse probe. Those pieces matter only through O(n) x pole at higher order.
- The power of the test is shown with R (c4), not with the Ward-identity test (c2). R is constructed as the breaking. To support "the same code detects breaking", run c2 with Y_L != Y_R at khat_e = 0 and show that the left side minus the right side equals k_mu R^mu (finite n). This is optional, but it is the honest form of the sentence in Summary item 5.
- Exact gauge invariance with a chiral zero mode means that any anomaly must sit in the gamma5-odd sector or the tower (inflow). The scope "gamma5-even" is essential to claim 3 and should appear in the claim itself, not only in the limits list.

### A3. D~ = O(kappa^2): another kinematic point and omega (attack (c))

f3 gives the values in the table above. In addition:
- **The O(kappa^2) property is automatic.** Lambda depends on khat_e only through kappa^2 (transverse rotation invariance, rotation-invariant zero modes). It is analytic in kappa^2, because the exponent satisfies kappa^2 d^2/(8 omega sigma) <= kappa^2 (1-u1u2)/4 <= kappa^2/4, using sigma >= (1-u1u2)/2 omega and (1-u1u2)^2 - (u1-u2)^2 = (1-u1^2)(1-u2^2) >= 0. So X <= e^{-kappa^2/4} uniformly and the integrals converge uniformly. Also D~(kappa = 0) = 0 identically. The small-kappa^2 table checks numerics, not physics. What the exchange argument actually needs is (i) continuity in khat_e at n near 0 and (ii) the uniform Gaussian bound. Both follow from the inequality above. The note should state the inequality and drop "checked at one point" as a weakness.
- **Large kappa^2.** This was the note's "not sampled beyond 2". At kappa^2 = 12, D~_F(0) is 1e-3 to 1e-2 of its kappa^2 = 1 size. |D~_F| e^{kappa^2/2} grows only polynomially (4.5 and 10.3), consistent with the e^{-kappa^2/4} bound times a polynomial.
- I checked only the Feynman part independently. The gauge part D~_G is about 10% of D~_F at the author's points. It is covered by the same analyticity argument, and its numbers rest on the author's code (validated there by the gauge-part Ward identity and A^DR = xi A_F^DR).

### A4. Momentum routing and gauge-part signs, including the Y_R Y_LR cross term (attack (b))

I re-derived the routing. E(-lhat)|0> carries transverse momentum -lhat, so DD -> -i lhat.c on the internal line. The longitudinal vertex is L_M Gamma^M = i(lslash Y + Y_LR lhat.c). This is the assignment for which L.Gamma = D(p) - D(p - l) on the 0-form (f2 checks the sign of E^-1 DD E). With it, f1 reproduces h1_G = 5/12 and the cross term -(Y_R Y_LR)/3.

The routing is load-bearing. With the transverse sign flipped (f1 variant, not shipped):
- h1_G becomes 1/12;
- R_G becomes (Y_R - Y_L)(Y_R + Y_LR)^2/6 (0.158976 instead of 0.003711 at the c4 charges);
- the Y_LR = 0 BMHV value and R_F do not change.

So the BMHV benchmark at Y_LR = 0 cannot detect a routing error. The general-Y_LR form and the 5/12 can, and the author's values are the gauge-consistent ones. Required change: add this sentence to Sec. 5, because it is the real content of "the general-Y_LR form is new".

On novelty: the Y_LR dependence is new relative to 2411.02543 only in the sense that BMHV has no evanescent gauge vertex with an independent charge. I did not check the literature beyond that. The note should say the form is new in this regulator.

### A5. Does D~ != 0 spoil locality? (attack (d))

Not at one loop. In the exchange, int d^n khat_e g(khat_e) = (n/2) int dx x^{n/2-1} g -> g(0) + O(n). Since D~ is proportional to khat_e^2 times a bounded function, its contribution is O(n). The pole part times the O(n) folding cancels against the counterterm graph, because both have the form delta Z x tree. The author's statement is correct.

The two-loop caveat should be sharpened. A D~ that multiplies a **subdivergence** (for example a vacuum-polarization or self-energy pole on another line) is cancelled by the corresponding one-loop counterterm graph, which contains the same D~. Only an O(n) x (overall 1/n) combination can leave a non-local O(n^0) term, and that requires the two-loop overall divergence itself. Say "D~ can matter at two loops only through overall divergences" instead of "it would matter against a 1/n pole".

"Non-polynomial" is correct: D~_F(0)/kappa^2 drops by a factor of about 340 between kappa^2 = 0.005 and 12 (at both omega), and it depends on omega and on p, p'. Non-locality in khat_e is harmless, because the finite vertex is non-local in p, p' anyway.

## Required changes

1. **Claim 1 / Weakest point 1:** state the residue argument (A1) as the proof: analytic small-rho expansion plus bulk locality. Exactness for all khat_e is then established, not sampled.
2. **Claims 2-3:** say that the Ward identity and c = 0 follow from exact gauge invariance of theory B with uniform charge. State that the integrated check validates the code. State explicitly that at khat_e = 0 the identity is the 4D zero-mode Ward identity at every n. Move "gamma5-even" into the claim.
3. **Summary item 5 ("the test has power"):** either run the Ward-identity check with Y_L != Y_R (left minus right = k.R), or rephrase it as "the same integrand, with a mismatch, produces the BMHV remainder".
4. **Claim 4:** note that O(kappa^2) is automatic (analyticity in kappa^2 and D~(0) = 0 by definition). Add the bound X <= e^{-kappa^2/4}, which also covers kappa^2 > 2. Drop "checked at one point only" from the weak points, or cite this report's second kinematic point and omega = 0.2, 2.5 (Feynman part).
5. **Sec. 5:** add that the Y_LR = 0 benchmark is insensitive to the transverse routing sign, while h1_G = 5/12 and the -Y_R Y_LR/3 cross term are sensitive. A flipped sign would give 1/12 and (Y_R + Y_LR)^2/6.
6. **Sec. 3.2 / limits:** sharpen the two-loop caveat as in A5 (subdivergence x D~ cancels; only overall divergences matter).
7. Cosmetic: the n = -0.1 entry -0.367489 agrees with my independent value -0.367483 to 6e-6. The note's "grid stable to 3e-10" refers to n = 0 only and should say so.

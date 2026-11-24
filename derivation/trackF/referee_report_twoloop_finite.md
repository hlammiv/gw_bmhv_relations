# Referee report: J8b, two-loop finite part of the gamma5-even photon self-energy of theory B

Note: `derivation/trackF/trackF_twoloop_finite.tex`. Worker code: `calc/trackJ8b/`. Referee code (independent, no imports from the worker): `calc/refJ8b/`. Date: 2026-11-23.

## Verdict in one line

**CONFIRMED by a second code.** The central result holds: D_B(0;z) + D_C(z) = −2 (e²/16π²)² for the 4D-external photon self-energy, full tower, Feynman gauge. My converged numbers agree with −2 to ≤5e−6 at z = 0.1, 1, 3, 10 and at z = 1, ω = 2.

- The worker's quoted deviations (up to 7.6e−4) are their own quadrature error, not physics.
- Two numerical statements in the note are inaccurate and need correction: the n = −0.6 values, and the hidden ε systematic.
- The Ward check was not recomputed.

## What the referee code does (independent in method, not only in implementation)

| ingredient | worker | referee (`calc/refJ8b/`) |
|---|---|---|
| 4D traces | FORM, symbolic | explicit Euclidean 4×4 γ matrices plus Wick enumeration in Python (`ref_lib.trace_table`) |
| Gaussian (ℓ,k) | own | own sympy derivation per routing; det M and Q·det have positive coefficients |
| transverse factors | Lemma T plus Fock check | Lemma T re-checked against my own Fock/Jordan–Wigner code at n = 1, 2, including W(2,0) = −∂_{tA}W(0,0) (`ref_fock.py`, all to 1e−15, 2e−8 for the derivative); D² derivatives by sympy |
| subdivergence | 120 Hepp sectors, plus-subtraction on the sector variable | **no sectors**: subgraph D = photon ∪ arc(≤2 lines) gets the scale σ = ρτ (τ = sum of the outer parameters); plus-subtraction in ρ on (0,1), exact in n; crossed graph split into the hard regions t_A < t_B and t_A > t_B; overall variable u = p²Qτ |
| quadrature | Gauss–Legendre in Hepp variables | tanh-sinh / exp-sinh tensor grids (Nu, Nρ, Ns) |
| n → 0 | complex step | complex step (the same idea; it is exact) |
| one loop, D_C | own | own traces and quadrature (`ref_oneloop.py`) |

The referee scheme distributes finite parts between "bulk" and "boundary" differently from the worker's. For example, my bulk is exactly 4/9 (SE) and −44/9 (CR), i.e. −4 in the sum, against the worker's −2.4726. The per-graph Laurent coefficients (pole and finite part of each graph's z∂_zπ) are scheme-independent and are compared directly.

## Design audit

1. **Is the observable the right test?** Yes.
   - π^(2) depends on p and ω only through z = p²/ω, apart from ω^{n}-type prefactors that multiply the per-graph poles; these poles cancel in the sum.
   - So "ω-independent up to local terms" is equivalent to z∂_zπ_R^(2) being z-independent. Its value −2 is the scheme-independent two-loop β coefficient of one Weyl fermion (b1/b0 = 3e²/16π²; I re-derived this).
   - The run at ω = 2 and z = 1 checks the code's scaling, not independent physics. It is implied by z-scaling.
2. **D_C.**
   - I re-derived the formula independently. The 4D Feynman-gauge Σ_pole in the convention G → G + GΣG gives κ'(iq̸ + 4m), with κ' = +(2/n)e²/16π².
   - Then δω/ω = 3κ', the counterterm graph is 3κ'ω∂_ωΠ^(1), and D_C = −(6/n)z∂_z(z∂_zπ^(1)) → −6z∂_z r.
   - My own numerics reproduce r(z), z∂_z r and D_C at all five z to 8 digits, and D_C(n) at n = −0.6, −0.4, −0.2, −0.1 to 6 digits.
   - A finite change of δω is O(n), as the note says.
3. **What is tested.**
   - At n = 0 the integrand is the brane (4D zero-mode) integrand. In my scheme the bulk terms of theory B and the brane are bit-identical, and z- and ω-independent.
   - So the whole theory-B effect is −2∂_nG0, the boundary terms (subgraph pole) × (O(n) part of the reduced tower graph).
   - The test is sensitive to the coefficient of the X counterterm: replacing 3 by c shifts the sum by (c/3 − 1)D_C(z), which is z-dependent. The agreement constrains c = 3 to about 1e−5.
   - It tests only the combination of pole operators that enters this function. A separate non-covariant coefficient of c·∂̂ against iq̸ is not isolated. The note should say "the combination entering the 4D-external Π", not "(H) on all levels" without qualification.
4. **Face classification [C].** It is now supported by two independent subtraction schemes (Hepp versus subgraph-scale with region split) that agree. In addition:
   - At n = −0.6 my raw (unsubtracted) integral equals my subtracted value to 2e−7. That comparison is independent of the classification.
   - At n = 0 a missed divergent face would show as non-convergence under grid refinement. My grids converge geometrically: z = 1 gives −1.99984, −1.999995 and −1.999999 on grids 24, 32 and 44.
   - The classification stays [C] analytically and is well supported [S].
5. **A hidden systematic the worker's production cannot see.**
   - Both codes get g(0) by quadratic extrapolation from ε, 2ε, 4ε with ε = 1e−4.
   - In my variables this is visible at small z: at z = 0.1, CR_cc is 1.3434947 with ε = 1e−3, 1.3334387 with 1e−4 and 1.3333334 with 1e−6. The sum is off by +1.3e−2 at 1e−3 and +1.3e−4 at 1e−4, against +5e−6 at 1e−6.
   - The cause: at large outer proper time, g(ρ) varies on the scale ρ ~ 1/(ωτ), so the extrapolation must resolve the level spacing.
   - Grid refinement alone (the worker's (14,56) and (18,64) lenore production) cannot detect this, because ε is held fixed. The worker's Hepp variables may be less affected; their z = 0.1 error is −3.3e−4 at (8,32). But ε was never varied, so their ε error is unknown.

## Numbers (units (e²/16π²)², ω = 1 unless stated)

Converged referee values. Grids are (Nu,Nρ,Ns); g44 means (44,40,30) and g32 means (32,32,22).

| z | grid, ε | SE1_EE | SE1_cc | CR_EE | CR_cc | D_B(0) | D_C | sum + 2 |
|---|---|---|---|---|---|---|---|---|
| 0.1 | g32, 1e−6 | +4.629272 | −0.650513 | −11.387767 | +1.333333 | −2.096917 | +0.096922 | +4.9e−6 |
| 0.1 | g44, 1e−4 | +4.629267 | −0.650493 | −11.387777 | +1.333438 | −2.096790 | +0.096922 | +1.3e−4 (ε systematic) |
| 1 | g44, 1e−4 | +2.335035 | −0.528026 | −7.779193 | +1.333334 | −2.831842 | +0.831843 | +1.1e−6 |
| 1 | g32, 1e−6 | +2.335037 | −0.528027 | −7.779193 | +1.333333 | −2.831839 | +0.831843 | +3.6e−6 |
| 1, ω=2 | g32 | +1.872939 | −0.528026 | −6.854997 | +1.333334 | −2.831838 | +0.831843 | +4.5e−6 |
| 3 | g32 | +0.427090 | −0.354091 | −5.354786 | +1.333334 | −3.875454 | +1.875458 | +3.3e−6 |
| 10 | g32, 1e−6 | −2.294067 | −0.132289 | −1.686886 | +1.333333 | −5.206265 | +3.206268 | +3.0e−6 |
| brane, z=1 | g44 | +2.858095 | — | −7.716189 | — | −2.0000002 | 0 | −1.9e−7 |

- **Poles.** +2/3 per SE graph and −4/3 for CR; the sum is 6e−7 at g32 and below 1e−9 at g44. The cc poles are 0.
- **SE2 = SE1:** 2.335263 against 2.335236 (g24). ε = 1e−3 against 1e−4 at z = 1 changes SE1_EE by 2e−6.
- **Worker against referee:**
  - The worker's (8,32) D_B(0;1) = −2.832592 is off by 7.5e−4.
  - Their (10,40) value −2.831939 is off by 1.0e−4.
  - Their lenore (14,56) SE1_EE values agree with mine to 1–2e−5 at z = 0.1, 1 and 3 (2.33502 against 2.335035 at z = 1).
- **Finite n = −0.6, z = 1:** my D_B = −3.827704, with g32 and g44 subtracted and g32 raw all agreeing to 2e−7.
  - The worker quotes −3.829305 (subtracted) and −3.829084 (raw). Both are off by about 1.5e−3, so their mutual agreement to 2e−4 is fortuitous at that grid.
  - Per part, mine are SE1_EE +8.975752, SE1_cc −1.306568, CR_EE −22.324342 and CR_cc +3.158270.
  - S(−0.6) = −3.292443, against the worker's −3.294044.

Cost: the whole referee verification took about 1.5 CPU-hours locally. The worker's "≪ 1500 core-hours" is confirmed. The original 10²–10³ core-hour estimate in J8 was far too high.

## Verdicts per claim

1. **D_B(0;z) + D_C(z) = −2 at z = 0.1, 1, 3, 10 and at z = 1, ω = 2.** CONFIRMED, to ≤5e−6 with a second, method-independent code. The worker's residuals (≤7.6e−4) are quadrature error.
2. **Per-graph poles +2/3, +2/3, −4/3 and their cancellation (Z1 = Z2).** CONFIRMED.
3. **D_C = −6z∂_z r: formula, sign and values.** CONFIRMED. The formula and sign were re-derived; the values match to 8 digits.
4. **One loop z∂_zπ^(1) = −2/3 at n = 0.** CONFIRMED to 1e−11.
5. **Lemma T (transverse factors with D insertions) and W(a+2,b) = −∂_{tA}W(a,b).** CONFIRMED with my own Fock code at n = 1, 2. The non-integer-n extension rests on the direction-sum structure, which I argued independently.
6. **Brane corner −2.** CONFIRMED: −2.0000002.
7. **Bulk is z- and ω-independent and equals the brane bulk.** CONFIRMED structurally. In my scheme the bulks are identical to all digits. The worker's numerical value −2.4726 is specific to the sector scheme; I did not check it, and it is not meaningful on its own.
8. **The theory-B boundary minus the brane boundary equals −D_C, i.e. the bare graphs carry +6z∂_z r.** CONFIRMED, as an equivalent restatement of claims 1 and 6.
9. **Anatomy table (per-part finite parts at z = 1).** CONFIRMED to the worker's grid accuracy, about 6e−4. The converged values are in the table above.
10. **CR_cc = 4/3 at every z.** CONFIRMED numerically: 1.3333333 to 1.3333344 at z = 0.1, 1, 3, 10 with converged ε. It is an unexplained observation [S] with no proof.
11. **Direct against subtracted at n = −0.6 (−3.82908 against −3.82931).** The qualitative statement (subtraction formula correct at finite n) is CONFIRMED, but the quoted values are inaccurate: the converged value is −3.827704 and both of the worker's numbers are about 1.5e−3 too low. REFUTED as a precision statement.
12. **Finite-n S(n) and its extrapolation to −2.000 ± 0.006.** S(−0.6) disagrees with the worker by 1.6e−3, from their grid. The other n values are UNVERIFIED. This is weak evidence in any case and not needed.
13. **Ward identity p_μp_νΠ^{μν} → 0 at n = −1.2 (to 1e−3).** UNVERIFIED: not recomputed. It is single code, but no conclusion depends on it, since my result is independent.
14. **Cost (CPU-hours, not 10²–10³ core-hours).** CONFIRMED.
15. **Lenore production "refinements only, no conclusion depends on them".** CONFIRMED that no conclusion depends on them.
    - The production design is grid refinement at fixed ε = 1e−4, which cannot detect the ε systematic (see revision 2).
    - `j8_assemble.out` prints D_B and "sum+2" rows for partial lenore outputs (for example "+4.73, +6.73"). These look like results. The `missing` column flags them, but the rows should be suppressed.

## Required revisions

1. Replace the result table, or annotate it. With converged quadrature the residual is ≤5e−6 at every z (the referee's numbers). The worker's ≤7.6e−4 residuals are quadrature error. Say so, and cite the referee code as the second code.
2. **ε systematic.** Vary ε in the g(0) extrapolation (for example 1e−4, 1e−5, 1e−6) at z = 0.1, and at z = 1 for one run, in `j8_sectors.py`, and report the sensitivity. Fixed-ε grid refinement (the current lenore production) does not test this. In the referee code ε = 1e−4 leaves +1.3e−4 at z = 0.1.
3. Correct the n = −0.6 control:
   - the converged D_B(−0.6; z = 1) is −3.827704 and S(−0.6) = −3.292443;
   - the (8,32) subtracted and raw values are both off by about 1.5e−3;
   - the stated agreement to 2e−4 is accidental at that grid.
   Adjust the finite-n extrapolation statement accordingly, or drop it. It adds nothing beyond the n = 0 result.
4. State that the ω = 2 run checks the code's scaling (π depends on z only), not ω-independence as an independent physical test.
5. Label the bulk value −2.4726 as specific to the Hepp sector-plus scheme (another subtraction gives −4). Only the per-graph Laurent coefficients and the sum are scheme-independent.
6. Present "CR_cc = 4/3 at every z" as a numerical observation [S], confirmed by two codes, with no derivation.
7. Qualify what is tested:
   - the X counterterm coefficient (3κ') and the locality of the subgraph boundary terms, for the combination of pole operators entering the 4D-external photon self-energy;
   - Feynman gauge only;
   - k̂_e = 0 only.
   It does not separately test a non-covariant c·∂̂ coefficient.
8. In `j8_assemble.py`, suppress the D_B and sum columns when parts are missing.
9. Change "single code, not refereed" to "two codes (calc/trackJ8b Hepp sectors; calc/refJ8b subgraph-scale subtraction), refereed". The Ward check is still single code.

## Proposed index status

- **C13**: add the J8b update as **COMPUTED, two codes, refereed**:
  - D_B(0;z) + D_C(z) = −2 (e²/16π²)² to ≤5e−6 at z = 0.1, 1, 3, 10 and at ω = 2;
  - so π_R^(2) = −2 ln(p²/ω) + const for the 4D-external photon self-energy, full tower, Feynman gauge;
  - the bare graphs carry +6z∂_z r(z) (the F_i-type term), which the δω graph cancels.
  Move "F_i cancellation / two-loop locality" from ARGUED to COMPUTED for this function only. Exchange with external profiles, Σ/vertex and general ξ remain ARGUED.
- **C4 / F9(c)**: (H), X part, is **tested in integrated form** for the 4D-external Π, constraining the δω coefficient to 3κ' at about 1e−5. The separate c·∂̂ coefficient is not isolated.
- **J8**: "explicit two-loop finite part, 4D-external photon self-energy: DONE (J8b, refereed, two codes)". Remaining:
  - two-loop zero-mode Σ (and so the vertex);
  - k̂_e ≠ 0 exchange;
  - explicit general ξ;
  - three- and four-photon functions;
  - non-abelian;
  - non-harmonic.
  Ward-identity control: single code.
- **C12**: add the caveat that two-loop finite parts of 4D-external functions cost CPU-hours with the all-Gaussian parametric form. CONFIRMED.

## Referee files and lenore jobs

- Code is in `calc/refJ8b/`:
  - `ref_lib.py`: integrand, traces, transverse factors, quadrature rules;
  - `ref_int.py`: driver with subtraction;
  - `ref_int_raw.py`: direct integral, Re n < 0;
  - `ref_oneloop.py`: one loop, r, D_C (output in `ref_oneloop.out`);
  - `ref_fock.py`: own Fock check of Lemma T (output in `ref_fock.out`);
  - `ref_collect.py` and `ref_collect.sh`: tabulation;
  - `ref_submit.sh` and `ref_fetch.sh`: lenore.
- Local outputs are in `calc/refJ8b/out/*.json`, tabulated in `ref_collect.out`.
- Lenore jobs (`~/contin_gw_remote/jobs/RJ8b_*`) were queued; none had started when this was written, because the machine is saturated. They are refinements only, and the conclusions above do not depend on them.

| job | computes | est. time on lenore |
|---|---|---|
| RJ8b_z1_g56 | z = 1, grid (56,52,40) | ~3 h |
| RJ8b_z10_g56 | z = 10, (56,52,40) | ~3 h |
| RJ8b_z0.1_g44_e6 | z = 0.1, (44,40,30), ε = 1e−6 | ~1 h |
| RJ8b_z3_g44 | z = 3, (44,40,30) | ~1 h |
| RJ8b_z1w2_g44 | z = 1, ω = 2, (44,40,30) | ~1 h |
| RJ8b_z1_SE2eps_g32 | SE2 parts, ε = 1e−3, (32,32,22) | ~20 min |
| RJ8b_nm0.6_g44 | n = −0.6 subtracted, (44,40,30) | ~1 h |
| RJ8b_nm0.6raw_g44 | n = −0.6 direct, (44,40,30) | ~1 h |

Collection: `cd calc/refJ8b; ./ref_collect.sh`. This fetches the outputs into `lenore_out/` and appends rows to `ref_collect.out`, with D_B, D_C and the sum + 2.

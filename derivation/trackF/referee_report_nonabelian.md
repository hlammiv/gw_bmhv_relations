# Referee report: Track F6, non-abelian theory B (`trackF_nonabelian.tex`, `calc/trackF6na`)

Referee code: `calc/refF8/`. It imports nothing from `calc/trackF4`, `trackF5`, `trackF6na`, `refF6` or `refF7`.
Run with `OMP_NUM_THREADS=1 bash -c 'ulimit -v 2000000; nice -n 19 python3 -I <script>'`.

Independent method:
- **Transverse factors.** Derived from the thermal Wick theorem with periodic fermions from (−1)^F. The E's act as linear sources, DD = √(2ω)(ψ†a + ψa†). The k-independent Wick terms are dropped because they sum to Str[(−1)^F H^m e^{−βH}] = 0 (checked). This is not BCH and not the worker's two-path construction. The quartet loses about s⁻⁴·ε_mach in the scaling region, so I evaluate the factors in long double.
- **4D part.** Feynman parameters, with the ℓ-average done by explicit Wick pairing of γ's. The simplex rule is a partition of unity x_i²/Σx² times a Duffy collapse at each vertex (no barycentric subdivision). At K̂ = 0 the T integral is done in closed form.
- **Momenta.** Two new 4D momentum sets, P and R.

| script | outcome |
|---|---|
| `r0_factors.py` (8 min) | Wick factors vs explicit truncated Fock matrices: n = 1, N = 3, 4, ω = 0.7, 1.3, incl. K̂ = 0, max dev 4e-13; n = 2 (Jordan–Wigner), N = 4, m0 + pairs + quartet, ≤ 7e-14 (this tests the multi-direction graded composition and its +,−,+ signs). k-independent terms sum to 0 (6e-17). UV weight: log m0/(−K̂²/4ω²T) − 1 = 4.4e-5, 4.4e-7 at T = 1e-2, 1e-3 (N = 4). The (d) FAIL line is an underflow in my test at T = 1e-4, not physics. Float64 quartet error in the scaling region: 6e-7, 1.6e-4, 2.6e-3 at s = 1e-2, 3e-3, 1e-3. |
| `r1_box.py` (order 9) | PT triangle C/(i/12π²) = 1 (both sets); orientations equal; F(λ = 0.5) = 0.71861929 (F4); C4 ≡ 0 exactly; 4D box converges (order 7 vs 9: 4e-5, 2.5e-5); C-odd: A + A_rev = 4.5e-6, 7.7e-7 (4D) and 7.8e-5 (finite k̂, order 7). These residuals are quadrature: my rule is not symmetric under relabelling, and they shrink with order; three checks are marked FAIL only because of my tight tolerances. **Colour-ordered WI at K̂ ≠ 0 on a 4D leg**, three new configurations (3 directions; one bulk leg; near-cancelling 2 directions): 9.8e-5 → 1.9e-5, 3.7e-5 → 2.7e-6, 6.6e-5 → 6.5e-6 (order 7 → 9). This fixes the quartet sign and all pair terms independently. |
| `r2_bardeen.py` (order 14) | κ = −C/2 (D3 fit, residual 5e-16, momentum independent). A³α defect / (−(κ/2)εk₁) = 1.0000000 ± 1e-7 for **all 6 orderings, both sets** (residual 4e-7, 9e-8). Mixed AAB α at equal widths = symmetric BZ for G×U(1): ratio 1.0000001. |
| `r3_raylimits.py` (order 8) | box theorem, 6 new rays (n = 2, n = 4, leg 2 only, legs 1 and 3 only, collinear with negative w, near-cancelling V with w up to ±22.7), sets P and R, s = 1e-2, 3e-3, 1e-3: ε-coefficient measured/predicted = 1.000002–1.000004 (ordinary rays), 1.000036 (near-cancelling). Dev at s = 1e-2 → 3e-3 falls by 10.7–15.6 (s²: 11.1). Below that it hits my quadrature floor (2–7e-6). ω = 0.5, 2: same limit (3e-6, 2e-6). |
| `r4_mixed.py` | G×U(1) with true theory-B amplitudes on rays with w = rule weights, ρ ∈ {1, ∞, 0, ½, 2}: G- and B-anomalies, X_box(ρ), τ_box, τ_tri. **Still running when this report was written; see below.** |
| `r5_profileMC.py` | true-amplitude profile MC for the box (n = 3, ρ = 2). **Written but not run (time).** |

## Verdicts

1. **Construction: CONFIRMED (algebra), with the scope limits already stated.** The defect acts on form degree and commutes with g(x̄, x̂), so invariance is immediate. The colour-ordered WI holds at K̂ ≠ 0 on k̂ = 0 legs (r1(4), new configurations). Two things are not computed: the bulk-leg (k̂·U) WI and the gauge/ghost sector. Both are UNVERIFIED here, as in the note.
2. **Four-insertion factors: CONFIRMED.** Closed form, Gram-only, n-independent (n = 2 Fock), and the UV weight e^{−K̂²/4ω²T}. These follow by a different derivation.
3. **K̂ = 0 box: CONFIRMED.** C4 ≡ 0, the box is finite, and it is C-odd. All three are standard (Furry/C).
4. **Box theorem: CONFIRMED.** L_box = ε(w₂+w₄−w₁−w₃)/16π² to 4e-6 on new rays (two sets, n up to 4, ω ≠ 1). The rate is consistent with O(s²) to O(s² ln s), which my data cannot separate.
5. **Simple G: CONFIRMED** (c/c_pred = 1.0000000 ± 1e-7, all orderings, two sets, my own bookkeeping). **OVERCLAIM in framing.** The answer box, item 1 and Table rows present "the rule's anomaly is Bardeen's, WZ-consistent and unique" as a result. Once L_box(¼) = L_tri(⅓) = 0, the rule *is* the 4D symmetric proper-time functional. That functional's anomaly is the BZ form by the standard argument, and the note itself makes that argument: no local parity-odd terms exist for simple G. q4 and r2 therefore check the numerics and conventions, not new physics. Label it KNOWN plus a numerical check. Weak point 8 (the equal-width point is the symmetric BZ scheme) can be closed by an argument instead of memory. At equal widths the functional is a functional of 𝒜 = A + yB alone, and for a single connection ε tr(𝒜𝒜∂𝒜) is a total derivative and tr 𝒜⁴ = 0. Its anomaly is therefore the descent form for G×U(1). r2(c) confirms this numerically (1.0000001).
6. **G×U(1) mixed box: PARTLY CONFIRMED / UNVERIFIED with the true amplitude.**
   - The colour argument (only εfAAAB survives; GGBB and GBBB vanish) is correct.
   - The endpoint statements (ρ = ∞ conserves G, ρ = 0 conserves B, the endpoints differ by B∧ω₃) are consistent with my box-theorem coefficients and with the counterterm counting (two mixed structures, B∧tr AdA and B∧tr A³).
   - **τ_tri = 2/(ρ+2) and τ_box = 3/(ρ+3) are not computed results.** They are the identities τ = 1 − E[w_B], given affinity and Gaussian regression. q3 prints the formula for τ_tri and does not measure it. The ρ/((ρ+2)(ρ+3)) law is likewise forced by affinity plus the two endpoint zeros. Calling these ESTABLISHED by q3(4c) overstates the evidence: the only non-trivial content is affinity, the endpoint zeros, and the relative normalization of L_box to L_tri.
   - My true-amplitude test of this (r4, new ρ = ½, 2) had not finished when this report was due. Its output, when complete, is `calc/refF8/r4_mixed.out`.
   - The CS-transgression "prediction" is a restatement of the same overlap integrals (∫t, ∫t² along u = t^ρ), not an independent check.
7. **Profile non-covariance: CONFIRMED (algebra).** A → Aφ is the straight-line homotopy and is not covariant, and the merged-leg width mismatch (√2 ε) gives a local O(A³α) term. No numerical test of this term was made.

## Literature (arXiv/INSPIRE)

- Bardeen, Phys. Rev. 184 (1969) 1848; Bardeen–Zumino, NPB 244 (1984) 421; Mañes–Stora–Zumino, CMP 102 (1985) 157 (the triangle/homotopy formula for Bardeen counterterms); Harvey–Ruchayskiy hep-th/0007037; Naculich NPB 296 (1988); Golterman–Jansen–Kaplan hep-lat/9209003. All exist as cited.
- The normalization (consistent ∝ 1/24π², AdA − (i/2)A³, κ = −C/2) is confirmed by r2.
- **Missing prior art:** C. T. Hill, hep-th/0601154 ("Anomalies, Chern–Simons terms and chiral delocalization in extra dimensions"); also Hill–Zachos hep-th/0411157, Harvey–Hill–Hill 0712.1230. Hill shows that the 5D CS term, evaluated on gauge-field mode profiles, produces Bardeen's counterterm, with coefficients given by wave-function overlap integrals (c_nmk). The scheme then depends on the profiles. This is the same mechanism as the worker's "rule = choice of homotopy, τ = profile overlaps".
- Novelty should therefore be restricted to the hedgehog/continued-n realization and the specific Gaussian numbers. The profile-ratio interpolation as a concept is not new.

## Required revisions (by severity)

1. **(major)** Downgrade "τ_tri = 2/(ρ+2), τ_box = 3/(ρ+3), ρ/((ρ+2)(ρ+3)) ESTABLISHED by q3(4c)". State that they are the arithmetic of E[w] under affinity, and that the measured content is the endpoint zeros and the L_box/L_tri normalization. Do not call the CS-transgression reading an independent prediction: it reproduces the same overlap integrals.
2. **(major)** Cite Hill hep-th/0601154 (and Hill–Zachos, Harvey–Hill–Hill) for profile-overlap-determined Bardeen counterterms. Remove "new: the rule's (τ_tri, τ_box) curve" as a conceptual novelty.
3. **(moderate)** Simple G: present "anomaly = BZ, unique" as KNOWN for the 4D symmetric functional (to which the rule reduces), with q4 as a convention check. Replace weak point 8 with the single-connection argument above.
4. **(moderate)** The profile average for the box with the true amplitude is still untested (my r5 was not run). Keep it ARGUED in the table, not ESTABLISHED. Bulk-leg (k̂·U) box WIs: still not computed by either party.
5. **(minor)** Box theorem: corrections "O(s² ln s)" are not distinguished from O(s²) by either code at the box level. Write "O(s²) up to logs". Near-cancelling V converges more slowly (ε-coefficient off by 3.6e-5 at s = 1e-3, identical on both momentum sets, so it is momentum-independent, scaling-region quadrature).
6. **(minor, numerics)** Report the float64 cancellation in the quartet (relative error about s⁻⁴·1e-16, 1.6e-4 at s = 3e-3). State how q-scripts avoid it (stable variables) or quote the precision.

No number of the worker was found wrong.

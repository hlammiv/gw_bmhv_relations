# Referee report: J4w (task J4d), three-loop weights of the subtracted mode rule

Worker note: `derivation/trackB/trackB_threeloop_weights.tex`. Worker code: `calc/trackJ4d/`.
Referee code: `calc/refJ4d/` (`r1_chain.wl`, `r2_ro.wl`, outputs `r1_chain.out`, `r2_ro.out`). This is Mathematica (wolframscript) code written from scratch in Euclidean signature, with my own derivation of the integrand. No worker module was imported or read for the integrands.

## What I recomputed

**Own integrand.** I derived the integrand myself and did not use the worker's FORM traces.
- **Site identity:** the zero-momentum current on an open line gives `q̂²/(q²)² γ̄^ν γ̄^μ γ̄^ρ D_νρ`.
- **Bubble:** I recomputed the one-loop BMHV Weyl bubble with bar vertices, using my own Feynman-parameter algebra:
  `Π_eff = 2e^{εγ}Γ(ε)B(2−ε,2−ε)(k²)^{−ε}[2(ḡk̄²−k̄k̄) + ḡ(εk̄²+k̂²)/(1−ε)]`.
  - Its pole is `(1/3ε)[2T + ḡk̂²]` (Paper I ratio 2:1).
  - The restoring counterterm is `−⅓ḡk̄²`.
- **Fermion self-energy:** I recomputed the one-loop BMHV self-energy at d-dimensional q:
  `σ = e^{εγ}Γ(ε)(q²)^{−ε}[S0 + S1 q̄²/q²]`, with pole ξ/ε (checked).
- **Dressing:** D = D0 Σ(−Π_R D0)^m, and Σ is inserted as −Σ_eff S.
- **Calibration:** there is no fit. The overall constant is 1, and it gives x⁽¹⁾ = (5+ξ)/6 from both the direct and the rule evaluation.

**Two evaluations per group, both exact in ξ:**
- **Direct:** d-dimensional evaluation at p ≠ 0. These classes are of insertion type, so every term is a one-loop integral with non-integer powers. I evaluated these in closed form: Feynman parameters, Dirichlet bar/hat averages, Gamma and Beta functions. No Forcer was needed.
- **Rule:** p = 0, 4D outer loop at fixed s = q̂², δ-regulated monomial split (δ poles checked to cancel). G = Σ_w c_w s^{−wε}, then x = e^{εγ}/Γ(1−ε) · (−Σ c_w/(1+w)). The weights were implemented from the written rule only.

## Results (referee numbers)

| quantity | referee result | vs worker | vs Paper II |
|---|---|---|---|
| x⁽¹⁾ | (5+ξ)/6, direct = rule | = | – |
| x[Y²TrY²] (2 loops) | (153+4ξ+3ξ²)/(720ε) + (1221−92ξ+471ξ²)/43200, direct = rule, y = 0 | = | = (index B9) |
| Rb s1 (2-loop group of x[Y⁴]) | c₀ = −ξ(13+3ξ)/(24ε), c₁ = ξ(13+3ξ)/(24ε) + (226+3ξ−69ξ²)/1440; x = ξ(13+3ξ)/(48ε) + (69ξ²−3ξ−226)/2880, direct = rule | = | – |
| **Test A** x[Y²(TrY²)²] | (4ξ³+9ξ²+12ξ+1795)/(22680ε²) + (5756ξ³+2871ξ²−3312ξ+548385)/(9525600ε) + (6193804ξ³−1892061ξ²−3624408ξ−342476835)/4000752000; direct = rule identically in ξ; y = 0; no L | = (difference 0) | ξ = 1: 13/(162ε²) + 113/(1944ε) − 1993/23328, difference 0 |
| Test A c₀, c₁, c₂ | identical to the note, including the ζ₂ (π²) terms of c₁, c₂ | = | – |
| Test A, rule without e^{εγ}/Γ(1−ε) | differs by +ζ₂(4ξ³+9ξ²+12ξ+1795)/45360 | = | – |
| Test A, literal recipe (all weights 1) | (966204ξ³+3006819ξ²+5018352ξ+274155125)/666792000, pole-free (1651/3888 at ξ = 1) | = | – |
| Test A leading poles [c_j]_{ε⁻²} | ∝ (1, −2, 1); group −⅓[c₀] | = | – |
| **R_o s1** (3 loops, disjoint forests {Σ}, {b}, {Σ, b}) | c₀ = −ξ(ξ²+ξ+53)/(180ε²) − ξ(5ξ²+2ξ+23)/(180ε); c₁, c₂ as in the worker output; x = ξ(ξ²+ξ+53)/(540ε²) + (1789ξ³+254ξ²+13312ξ−3280)/(226800ε) − (89899ξ³+616664ξ²+10574642ξ+1513920)/95256000; direct = rule; y = 0 | = (general ξ, difference 0) | – |

Paper II coefficients checked by me in `papers/2312.11291_Stockinger/src/main.tex`, Eqs. BfermionBreak, AfermionBreak and FfermionBreak:
- Y²(TrY²)²: B = −13/162, A = −113/1944, F = +1993/23328.
- Y⁴TrY²: B = 1/6, A = 169/108, F = 10/9.

Both match the worker's transcription, with x = −B/ε² − A/ε − F. That sign convention is fixed by the two-loop case, which I reproduced.

## The lemma and the overlap attack

I re-derived the lemma. The derivation is:
- ∫dⁿq̂/π^{n/2} = (1/Γ(−ε))∫ds s^{−ε−1}.
- Split at s = 1.
- The pure-power pieces give G(0)/(−ε) and c_j/((1+j)ε).
- The prefactor −ε/Γ(1−ε) gives the stated formula.

The weight comes only from the s-exponent and does not depend on the pole order. The leading-pole corollary follows from Σ_j(−1)^j C(L−1,j)/(1+j) = 1/L.

**Counterexample search for 1/(1+j).** I looked for a case where the weight fails, in particular with overlapping inner subdivergences.
- In the hard region every forest term of the inner part is a massless integral at d-dimensional external q, homogeneous of degree −2ε × (number of uncontracted inner loops). This holds for disjoint, nested or overlapping inner subgraphs alike: for overlapping γ₁, γ₂ ⊂ γ₁₂ the forests {}, {γ_i}, {γ₁₂}, {γ_i, γ₁₂} give j = 2, 1, 0, 0.
- The outer 4D integral at fixed s then turns this into a pure s^{−jε}.
- So overlapping subgraphs cannot produce a non-integer exponent or a different weight. The 1/(1+j) structure cannot fail by that mechanism.

What overlap can threaten are the hypotheses instead: (H2) pointwise finiteness of the group under the restricted forest set R_j, and region completeness. I found no failure. Subgraphs that contain the site include the 4D outer loop and are power-suppressed by the q̂² = s factor and the extra propagator. Neither hypothesis is tested by any computation here, so the Y⁶ case remains open. **No counterexample found; none constructed.**

## Verdicts

1. **Three-loop form of G** (j ≤ 2, mixed terms (j, j')): CONFIRMED as a derivation given regions [P given C]. In both groups I computed (Test A, R_o s1) the hard region is the whole answer. For Test A this holds because at fixed s every line is massive (k̂ = q̂), so G is analytic in p. Soft-region mixed terms: UNVERIFIED by me.
2. **Lemma at any pole order; weights 1, ½, ⅓ = 1/L_H; no ¼:** CONFIRMED (re-derived [P]; computed in two groups with j = 0, 1, 2 [S, referee]).
3. **Normalisation e^{εγ}/Γ(1−ε) required:** CONFIRMED. Without it Test A is off by +ζ₂(4ξ³+…)/45360 and misses Paper II.
4. **Leading-pole corollary** (1, −2, 1), −a₀/3, finite term +ζ₂a₀/6: CONFIRMED. I re-derived it and it appears in Test A and in R_o s1.
5. **Test A, x[Y²(TrY²)²] at general ξ**, rule = direct, = Paper II at ξ = 1: CONFIRMED. The referee code is independent of the worker's integrand; the agreement is exact in ξ, in poles and finite part.
6. **Test B total x[Y⁴TrY²] = Paper II at ξ = 1:** UNVERIFIED independently. I confirmed the Paper II target values and one of the twelve groups (R_o s1, and by reversal symmetry R_o s3) at general ξ. The worker's total matching three external numbers (B, A, F) is strong evidence, but I did not re-add the other groups.
7. **Test B general-ξ value:** UNVERIFIED (single code, no external value). R_o s1/s3 (general ξ) are confirmed.
8. **Six rainbow groups, rule = direct:** R_o s1, s3 CONFIRMED (independent integrand, general ξ). R_i s1, s3 (nested), R_i s2 and R_o s2 (soft regions, mixed s^{−ε}(−p²)^{−ε} term, soft + T₁ = 0, soft + T₂ = local remainder): UNVERIFIED.
9. **Crossed groups:** UNVERIFIED. They are checked only through the worker's total.
10. **Two-loop validation:** CONFIRMED for x[Y²TrY²] (general ξ, = Paper II/index) and for the group Rb s1 of x[Y⁴] (c₀, c₁, x identical to the worker's).
11. **Region completeness** [C]: remains argued.

## Required revisions

1. Claims "soft + T₁ = 0 exactly" and "soft + T₂ = local remainder": the note tags these [P][S], but only the T₁ mechanism is argued. Tag the T₂ statement [S] only. Add one sentence explaining why a non-zero local finite remainder −ξ(5933ξ²+9884ξ+192183)/288000 (−13/18 at ξ = 1) is consistent with Paper II's scheme, which places the finite counterterm only in ψ̄i∂̸̄P_Rψ. As written, "which is part of the counterterm" is an assertion.
2. Fix the inconsistency in how the lemma is quoted:
   - The Summary and the worker report state ∫G = −Σc_j/(1+j), but the lemma contains G(0).
   - Say explicitly that G(0) = 0 for every group here, and why: the site factor s, and G(s) − G(0) = O(s ln s).
3. Prop. 1 calls the form of G "proved" but the proof sketch only covers leading-power soft regions. Its tag should read [P] for the hard region, with the soft-region statement [C] tied to region completeness.
4. Say in the Summary that the j ≤ 2 bound and the 1/L_H weight cannot be broken by overlapping inner subgraphs: hard-region homogeneity holds for any forest. Say also that what Y⁶ tests is (H2) finiteness of the restricted forest set and region completeness, not the weights. The current wording ("the test with genuinely overlapping subdivergences") suggests the weight itself is in question.
5. Weak point (5) in the worker report: the unlocked debug runs. They should not recur. This is not a scientific issue.
6. Optional but recommended: a second-code check of one nested group (R_i s1) and of one soft-region group (R_o s2, the simpler one), so that the mixed term is checked independently. Both are of insertion type except R_o s2.

## Index status

- **B9 (J4d update):** add as "refereed (J4d)":
  - three-loop form and weights 1/(1+j) = 1/L_H, normalisation e^{εγ}/Γ(1−ε) required, leading pole −⅓[c₀]: [P], hard region; regions [C];
  - x[Y²(TrY²)²] at general ξ: **ESTABLISHED**, two independent codes, rule = direct in both, = Paper II at ξ = 1;
  - x[Y⁴TrY²]: ξ = 1 total = Paper II (worker, externally anchored); general ξ single code; group R_o s1/s3 two codes.

  Replace "three-loop weights untested/[C]" by "three-loop weights tested (J4d, refereed); soft-region mixed terms and nested groups single code; Y⁶ (H2 for overlapping forests) open".
- **B5:** add the three-loop soft + T₁ = 0 and soft + T₂ = local remainder as **[S, single code, unrefereed by second code]**.
- **F9/E (Paper II external check):** Y²(TrY²)² three-loop breaking reproduced by two independent codes, poles and finite part (**ESTABLISHED**). Y⁴TrY² reproduced by the worker code at ξ = 1 (**single code**).
- **J4 open items:** Y⁶; direct check of the crossed groups; second code for the R_i and soft-region groups; region-completeness proof; C_A²; STI.
- **Claims map, B9 line:** "three-loop weights tested (J4d, refereed)".

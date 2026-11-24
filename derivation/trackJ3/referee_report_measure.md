# Referee report: Track J3, "continuum analogue of Lüscher's measure term in BMHV" (`trackJ3_measure.tex`)

Referee code: `calc/refJ3/` (r1_direct_dr.py, r2_direct_dr_2d.py, r3_divergence_fixes_current.py, with `.out` files).
Date: 2026-11-19.

## Summary verdict

All the numbers in the note are right. I checked them with a direct d-dimensional BMHV computation that shares no code or method with `calc/trackJ3`: no mode lemma, no heavy-mass Taylor expansion. That check also closes the note's weak point 1.

Three things are wrong or overstated, and they matter:

1. **B7 already determines j\*.** The note says B7 "fixes only the longitudinal part" and that the curvature lives in an undetermined transverse part. That is wrong. In 4D, at one loop and for the abelian case, a local current of mass dimension 3 is fixed by its divergence up to c ∂_νF_νμ, and that term has zero curl. So j\* and 𝔉_F follow from B7 plus the covariant anomaly. The computation is a consistency check, not new information.
2. **The decomposition is forced, not found.**
   - The even part is the definition of C_E, up to gauge-invariant terms.
   - The odd part is the unique Bardeen–Zumino polynomial.
   - Mixed-charge odd terms cannot exist (Bose symmetry).
   The "Ours" list overstates all three.
3. **The "no" is correct but immediate, and largely in HKS 1806.00349.**
   - The sharpest criterion is not gauge covariance. In Lüscher's construction L_η is real and enters as iL_η, so it changes only the phase (Im S_eff). It must also be pseudoscalar.
   - C_E is real and parity even. It sits in the modulus, which Lüscher's formulation fixes from D alone and keeps gauge invariant.
   - HKS (intro and footnote) already state the continuum version: DR and PV need finite counterterms (their "fake anomaly") even when the set is anomaly free. Covariant regularizations need none, because the BZ current vanishes for anomaly-free sets.

## (a) Independent recomputation (r1, r2)

**Method.**
- **BMHV loop.** Full d-dimensional loop with S = −i k̸/k² (k̸ = k̸̄ + k̸̂), vertices γ̄_μ Q, Q = Y_R P_R + Y_L P_L, and BMHV γ5.
- **j_F.** Σ_χ of a vector-like DR Dirac loop of charge Y_χ, with γ̄_μ P_χ at the current vertex only. The vector Ward identities on the legs then hold exactly by shift invariance, so this is a gauge-invariant regularization of the covariant current. It is unique in the odd sector and unique up to c∂F in the even sector.
- **Hat algebra.** All propagators share the same k̂, so k̸̂ X k̸̂ = (−1)^{#γ̄ in X} X k̂². This is reproduced exactly by k̸̂ → κγ5.
- **Integration.** Done exactly in d = 4 − 2ε: Feynman parameters, shift of k̄ only, and d-dimensional tensor reduction ⟨ℓ̄^{2j}(ℓ̂²)^n⟩ = sym(δ^j)/2^j · Γ(n−ε)/Γ(−ε) · (ℓ²)^{j+n}. The limit ε → 0 is taken exactly.
- **Locality.** The code asserts that the κ⁰ part of BMHV − j_F vanishes identically at integrand level. The whole difference is therefore O(ε) × UV pole, i.e. local, and no 4D integral is needed.
- **Control.** Moving P_χ from the current vertex to a leg changes the kernel, from −(4/3) to +(2/3) times ΔY₃ε(p−q) (r1 controls).

Results (units 1/16π² in 4D, 1/4π in 2D, the note's kernel conventions; ΔY₃ = Y_R³ − Y_L³):

| order | direct DR (referee) | note |
|---|---|---|
| A¹ | K\* = (1/3)(Y_R−Y_L)² p² δ_μν, all 16 components; no p_μp_ν, no odd part | same |
| A², all 64 components | K\* = −(4/3)ΔY₃ ε_μνρσ(p−q)_σ; no even part, no Y_R²Y_L or Y_RY_L² | a = −(4/3)ΔY₃ |
| A³ (constant fields) | K\* = (2/3)(Y_R−Y_L)⁴(δδ+δδ+δδ) | same |
| 2D, A¹ | K\* = −(Y_R−Y_L)²δ_μν + i(Y_R²−Y_L²)ε_μν | same |

Run time: 29 s (4D) and under 1 s (2D).

- **Curvature, by hand from the confirmed c = −ia/2.** Varying ∫η·cεAF gives δ_ηL\*_ζ − δ_ζL\*_η = −3c∫εηζF. With c = iΔY₃/(24π²), this gives 𝔉_F = +iΔY₃/(8π²)∫εηζF, as in Eq. (curv).
- **2D curvature.** 𝔉_F = (i/2π)(Y_R²−Y_L²)∫εηζ, as in the note.
- **Weak point 1 is resolved** at these orders: a true BMHV d-dimensional integral agrees with the mode formula.
- **F² remainder.** The "no F² remainder" statement also holds with a DR j_F that shares BMHV's μ. It remains scheme dependent (weak point 3 stands).

## (b) j_F = covariant current

**CONFIRMED, but the note's argument should be replaced by a stronger one.**
- In the abelian lattice theory the fermion part −Tr{δ_ηD P̂_− D⁻¹ P_+} is exactly gauge invariant. D and P̂ are covariant and η does not transform.
- Its continuum limit and j_cov regularize the same massless loop, so their difference is local, gauge invariant and of dimension 3.
- In 4D the only such current is ∂_νF_νμ, because ε_μνρσ∂_νF_ρσ ≡ 0. In 2D there is none.
- So j_F = j_cov + c∂F, with no appeal to the anomaly needed. The quotation of the covariant anomaly (hep-th/0102028 eq. 6.18, checked: −(1/128π²)d^{abc}εFF, "lattice representation of the covariant gauge anomaly") is then a consistency check rather than the argument.

## (c) The logic of the "no"

- **Labels.** The note's "(a) gauge covariant" is the label in hep-lat/0006014 §2.4. In the abelian paper hep-lat/9811032, gauge invariance is condition (b) of Thm 5.1. Lüscher also remarks (§4, item 3) that it follows from (4.2) together with integrability (3.12). Fix the labels.
- **Sharper criterion.** L_η = iΣ(v_j, δv_j) is real and enters as −iL_η (9811032 eq. 3.9), so the measure term affects only Im S_eff. The current must transform as an axial vector (9811032 §4 item 4; Thm 5.1 (b); 0006014 §5.1: "the imaginary part of the effective action should transform like a pseudoscalar").
- **Consequence for C_E.** −δC_E/δA is real and parity even, so it is excluded for any charges, before anomaly cancellation or gauge covariance enters. Lüscher's modulus is fixed by D: |det M|² is the vector-like determinant (Track A, check_gw_2d.py). BMHV's modulus is not gauge invariant, and that is exactly why C_E exists.
- **The "no" restates known facts:**
  - BMHV's parity-even counterterm is nonzero (Paper I, 2411.02543, B4/B7).
  - The measure term is a phase.
  - The only phase-type piece is BZ, which cancels for anomaly-free sets.
  - The (1,0)⊕(0,1) counterexample can be read off from the B7 coefficients, (Y_R−Y_L)² and (Y_R−Y_L)⁴ versus Y_R³−Y_L³.
  The answer is correct, but it is not a result.
- **Is condition (a) the right criterion?** It is correct, but it is the weakest of three. Reality (phase-only) and pseudoscalar transformation kill C_E outright. Gauge invariance kills it only for anomaly-free sums.
- **Comparison with 2D A5 (cross-track inconsistency).**
  - Track A §5 (trackA.tex l. 315–317) says that "a symmetric local piece c δ^{μρ} in the measure term is equally allowed, so a = 1 is an assignment."
  - By the argument above, a symmetric piece is not allowed. In Euclidean signature it would be an imaginary, parity-even term in W, which violates the pseudoscalar requirement, and the real cδ needed to shift a can never come from iL_η.
  - Within Lüscher's framework a = 1 is therefore forced: the modulus is half the vector-like determinant.
  - J3 claims to "reproduce Track A (A5)" without noting that its own logic overturns A5's "assignment" wording. One of the two must be revised; I recommend revising A5 to "forced by the reality and parity of the measure term".

## (d) Novelty

- **HKS 1806.00349, intro, l. 178–186 of the source.** It says that naive DR or PV regularization needs local finite counterterms "even when the theory is free from anomaly" (their "fake anomaly"). Covariant regularizations "give only the covariant anomaly", and the BZ current "vanishes when the theory is free from any gauge anomaly. Therefore one needs no counter term in anomaly-free cases." That is the J3 conclusion in continuum language: the finite counterterm is not BZ-type, and the covariant (fermion-part) current needs none. The note credits HKS only for "BZ cannot be the source". It must credit HKS for the conclusion itself.
- **Kanno–Sugimoto 2106.01591, App. "concov".**
  - G = G_cov + α(v) holds "up to surface terms and the gauge variation of local counterterms".
  - α(v), and the generalized BZ current P built from it, is a top form [Str(Dv e^{tdA+t²A²}A)]_D, i.e. ε-type.
  - KS therefore contain no parity-even analogue of C_E. They explicitly set such counterterms aside.
  - This settles the note's "Not checked" item: no overlap in the even sector. Their mass-dependent P is the analogue of the odd part only.
- **Bardeen–Zumino NPB244 and Leutwyler PLB152 (1985) 78.** Neither is on arXiv and neither is in `papers/`, so I did not read them. From memory, Leutwyler fixes the modulus from the gauge-invariant det(D†D) and adds a local polynomial (BZ-type) to restore integrability of the covariant variation, which is the same split as j_F + j\*. Treat this as UNVERIFIED and do not cite specific equations.
- **Curvature.** That the curvature of the determinant line bundle is local, gauge invariant and ∝ d_abc is textbook material (Atiyah–Singer, Alvarez-Gaumé–Ginsparg, Bismut–Freed, from memory). The note already labels it "known".
- **What is plausibly new:**
  - the explicit identification C_E = (BMHV's implicit measure current) − (Lüscher-admissible current) for general (Y_R, Y_L);
  - the observation that C_E depends on the pairing.
  Both are organizational.

## (e) Overclaims and errors

1. **WRONG**, Sec. "B7 language": "B7 fixes only this longitudinal part. The curvature lives in the transverse part of j\*, which B7 does not determine; it is computed here."
   - r3: in 4D, at one loop and for the abelian case, the conserved local currents of dimension 3 are only c∂_νF_νμ at O(A). There are none at O(A²), even with all eight Bose-symmetric tensors, parity even and odd, allowed. There are none at O(A³).
   - Hence the divergence ∫α∂·j\* = Δ_BMHV − ∫αG_cov determines j\* up to c∂F. That term has zero curl.
   - B7 plus the covariant anomaly therefore determine j\*, P^BZ and 𝔉_F completely.
2. **OVERCLAIM**, "Ours: ... showing that it splits exactly into −δC_E/δA and −P^BZ, with no mixed-charge odd terms and no transverse remainder."
   - The even part is the definition of C_E. W_BMHV,even + C_E is gauge invariant and so equals Σ_χ ½W_vec[Y_χ] up to invariant local terms.
   - The odd part is unique. No Bose-symmetric local odd term exists at O(A³), and the massless mixed-charge loops vanish.
   - "No transverse remainder" is scheme dependent.
   Rephrase as "consistency checks of the mode formula".
3. **OVERCLAIM / mis-attribution**: the main "No" and the counterexample. The content is in HKS (above) and in the B7 charge structure. Present it as a restatement in Lüscher's language with HKS credit, and add the reality/pseudoscalar argument.
4. **Mislabel**: "condition (a)" versus 9811032's Thm 5.1 (b). See (c).
5. **Inconsistency with A5**: see (c). The note says it "reproduces Track A (A5)" while its logic contradicts A5's "a = 1 is an assignment".
6. **Minor.**
   - "Conjecture B′ holds in 4D at the ... four-point level": only the constant-field four-point term was computed.
   - "No BMHV d-dimensional integral was computed here" (weak point 1) can now cite r1.
   - The "Not checked" Kanno–Sugimoto item can be closed, as in (d).

## Verdicts per claim

| claim | verdict |
|---|---|
| 1a. Definition j\* = j_BMHV − j_F, with j_F the covariant current | CONFIRMED. The identification argument should be replaced (see (b)). |
| 1b. BMHV satisfies integrability automatically | CONFIRMED but trivial: true of any regularized W. |
| 1c. ∂·j\* = [J_m]_{m⁰} − G_cov | CONFIRMED. "B7 fixes only the longitudinal part" is WRONG (r3). |
| 2. j\* = −δC_E/δA − P^BZ; coefficients 1/6, −1/12, −i/(24π²); no mixed-charge, no even cubic, no F² | CONFIRMED by direct DR (r1). OVERCLAIM as a finding: it is forced. "No F²" is scheme dependent. |
| 3. 𝔉_F = iΔY₃/(8π²)∫εηζF (4D); 2D j\* and 𝔉 | CONFIRMED (r1, r2, hand curl). Known in substance. |
| 4. BMHV counterterms are not the Lüscher measure term; C_E is what condition (a) forbids; counterexample (1,0)⊕(0,1) | CONFIRMED as a conclusion. OVERCLAIM as a result: tautological, essentially in HKS. The criterion is mislabeled and not the sharpest (reality and parity). |

## Required revisions, by severity

1. **(Major)** Delete or correct the "B7 fixes only the longitudinal part / curvature not determined by B7" passage. State that locality plus divergence fix j\* up to c∂F, so j\* and 𝔉_F are consequences of B7 and G_cov. Cite r3.
2. **(Major)** Credit HKS 1806.00349 for the continuum form of the "no". Rewrite "Ours" to say that the split is forced (even part = definition of C_E; odd part = unique BZ; mixed-charge terms excluded by Bose symmetry) and that the computation is a check.
3. **(Major)** Replace or augment the criterion. Lüscher's L_η is real and enters as iL_η, so it changes only the phase and must be pseudoscalar. The real, parity-even C_E is excluded for any charges. State plainly that the "no" is equivalent to "BMHV's modulus is not gauge invariant", which is known.
4. **(Medium)** Fix the condition labels for 9811032 versus 0006014.
5. **(Medium)** Resolve the conflict with A5. Under the reality/pseudoscalar argument a = 1 is forced, not assigned. Revise either the A5 index entry and trackA §5 wording, or J3. Do not claim J3 "reproduces A5" without this.
6. **(Minor)** Close weak point 1 with the direct DR check (r1) and the "Not checked" Kanno–Sugimoto item (no even-sector overlap). Restrict "four-point level" to constant fields. Upgrade the j\* numbers from SINGLE-CODE to ESTABLISHED (two independent methods).

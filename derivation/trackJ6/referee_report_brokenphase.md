# Referee report: J6b (broken-phase SM side of the beta-decay matching in BMHV)

Worker note: derivation/trackJ6/trackJ6_brokenphase.tex; worker code: calc/trackJ6b/.
Referee code (own, no worker imports): calc/refJ6b/r1_blocks.frm (+ .out), calc/refJ6b/r2_assemble.py (+ .out), calc/refJ6b/run_all.sh.

## What I recomputed and how it differs from the worker

- **Building blocks (r1_blocks.frm).** I wrote the UV extraction with the exact D-dimensional tensor formula,
  ∫ k^{μ1..μ2n}/(k²−m²)^{n+2} = i/(16π²) Γ(ε) Σ_pairings g / (2ⁿ (n+1)!).
  Each D-dim metric is split into ḡ + ĝ, bar–hat pairings vanish, and (k̂²)^m becomes n̂(n̂+2)…(n̂+2m−2). The worker used the k̄²/k̂² averaging instead.
  - NDR is computed with native D-dimensional FORM traces. The worker used the γ̂ = γ5⊗Γ̂ split for NDR too.
  - I derived the background-field three-gauge vertex from L_gf = −(1/2ξ)(D̄·Q)² with D̄Q^a = ∂Q^a + f^{axy}A^xQ^y. The extra term is f^{abc}[g_{αγ}p_{2β}/ξ_b − g_{αβ}p_{3γ}/ξ_c], which equals the worker's −g_{ρν}k_μ/ξ_b − g_{ρμ}k_ν/ξ_c for the routing (b,−k), (c,+k).
  - I fixed the i-factors and signs myself (Γ₂ = p̸(1−S), Γ_tri = i f^{abc}·T).
- **NDR pole checks.** They reproduce Z₂ = 1 − ξa/ε, Z₁ = Z₂ (abelian), Z_{1F}/Z_{2F} − 1 = −(3+ξ)/4 C_A (conventional) and Z_gZ_A^{1/2} = 1 (background field). All BMHV − NDR poles cancel.
- **Word-by-word comparison.** All 8 blocks (dS_{L,R}, dV_{L,R}, dT^{conv}_{L,R}, dT^{BF}_{L,R}) agree with c1_vertex.out in every tag monomial, at general ξ_b, ξ_c.
  - Examples: dS_L[LL] = −(1+2ξ)/3; dV_L[LaL] = (7+5ξ)/6; dT^{conv}_L[LL] = 7/6 + 5(ξ_b+ξ_c)/12; dT^{BF}_L[LL] = (1+ξ_b+ξ_c)/3.
  - So dT^{conv} − dT^{BF} = (10+ξ_b+ξ_c)/12.
- **Assembly (r2_assemble.py).** It differs from the worker's in four ways:
  - different fermion ordering;
  - the structure constants are solved from [T^a,T^b] = i f^{abc}T^c on T_L⊕T_R, not typed in;
  - it runs in two boson bases: the gauge basis (W1, W2, W3, B) and the mass basis;
  - the universality test checks that the full 8×8 Δ equals c·T_L^a, not just two entries.
  The E16 counterterm (κ, y) is implemented from the formulas in trackJ6_electroweak.tex eqs. (x) and (y). This is the same formula the worker used, so it is not independent of E16.
- **Mass independence.** Not recomputed numerically. Analytic argument: with massive or R_ξ boson denominators, the tensor-integral prefactor becomes (D/2)_{n−a}/[(D/2)_n 2ⁿ Γ(b)]·Γ(ε). At D = 4 this equals 1/(2ⁿ(n+1)!) for every split a+b = n+2. Its D-dependence and the finite (log) parts only multiply the O(ε) numerator difference. So BMHV − NDR does not depend on the masses [P]. IR finiteness at q = 0 with massless fermions and massive bosons holds: the self-energy is analytic at p² = 0.

## Verdicts

| # | Claim | Verdict | Referee numbers |
|---|---|---|---|
| 1 | Blocks and pole checks | **CONFIRMED** | identical word by word; poles as above |
| 2 | Mass / R_ξ independence of BMHV − NDR | **CONFIRMED** (analytic, [P]) | worker's 3-point numerical check not rerun |
| 3 | BF gauge, common ξ: Δ_L = Δ_R = 0, full 8×8, S0–S3 and generic c, W1 and W2 | **CONFIRMED** | 0 in both boson bases |
| 4 | O(α_s): regularized +8/3 g_s² (S1–S3), 2(5+ξ)/9 g_s² (S0); counterterm cancels; right-handed opposite sign | **CONFIRMED** | S1 gluon vertex sums to 2C_F, gluon SE difference 0; S0: C_F[(7+5ξ) − 2(1+2ξ)]/6 = C_F(5+ξ)/6 |
| 5 | S2 split: photon vertex −4/9 e², no photon SE difference, Wγ triangle (1+ξ)/2 e², ½(K_u−K_d) = (1+2ξ)/18 e², ½(K_ν−K_e) = −(1+2ξ)/6 e² | **CONFIRMED** | same; the S1→S2 shift adds up to (11ξ+4)/54 e² |
| 6 | Conventional gauge, common ξ: Δ_L/tree = g²/6[(5+ξ) + (c_Z−c_γ)(2+ξ)s_W²] on quarks and leptons, Δ_R = 0 | **CONFIRMED** | full matrix ∝ T_L^a (universal) |
| 7 | Separate ξ_W, ξ_Z, ξ_A, ξ_g (E16 with ξ→ξ_b): S0/S1 universal g²(10+ξ_W+ξ_Z+s_W²(ξ_A−ξ_Z))/12; S2/S3/generic: q − l = e²/9[c_γ(ξ_A−ξ_W) + c_Z(ξ_W−ξ_Z)] | **CONFIRMED** (numbers) | identical. New: the same q − l appears with the BF vertex and separate ξ's (BF Δ_L: quark −2e²X/9, lepton −e²X/3, X = the bracket). So the non-universality does not come from the conventional vertex. |
| 8 | KSW trace: i f^{abc}(dT^{conv}−dT^{BF}) = (5+ξ)/6 g² C_A/2 T_L^a; y_KSW gives Δ = 0 in conventional gauge for S0, S1, S3; S2 leaves −(2+ξ)/6 e² | **CONFIRMED** (arithmetic) | generic c: residue (c_Z−c_γ)(2+ξ)/6 e² |
| 8b | "Both coefficients are correct, each for its own Feynman rules" | **NOT ESTABLISHED** ([C], not [S]) | see revision 2 |
| 9 | SM side scheme independent in the β/μ ratio at one loop (S1: any gauge; all schemes: BF or conventional with common ξ) | **CONFIRMED** for vertex + WF + CT; boxes and W propagator [P], argued, standard | — |
| 10 | Same-line HV artefact is purely axial | **CONFIRMED in substance; normalization wrong by a factor 2** | own blocks with T_L = T_R = T̂ = Q: +2Q_uQ_d on LL, −2Q_uQ_d on RL; SE difference 0. Sum is 2Q_uQ_d ūγ̄(P_L−P_R)d = **−2Q_uQ_d A** with A = ūγ̄γ5d, not −2Q_uQ_d·A/2 |
| 11 | B_A = τ/24 − 19/18, B_B = τ/24 − 7/6; neither is physical; the SM side cannot choose | **CONFIRMED** (arithmetic redone: B(a) − Δr/4 and B(a) − (Δr − 2Q_uQ_d)/4; a drops out) | conditional on revisions 4 and 5 |
| 12 | Recommendation (B) | argued [C], acceptable as a convention | — |

## Attacks that did not break the result

- **μ-dependence.** Δr and every SM-side difference are constants, with no logs (checked: no L0/log terms survive). The scheme difference is μ-independent at one loop.
- **Chirality-flipped term on the SM side.** The regularized BMHV vertex induces ū_R W d_R couplings: photon +4/9 e² = −2Q_uQ_d e², gluon −8/3 g_s², plus Z terms. The right-handed counterterm removes them exactly (Δ_R = 0, all schemes and gauges). The SM side therefore produces no O_RL after restoration.
- **Boxes.** They are UV finite. The hat-index cross-line structures from the boxes are evanescent operators with finite coefficients and do not contribute at this order. With a dim-reg IR regulator the SM-box difference is non-zero but equals the LEFT UV piece, so the matching is unchanged. The argument is standard.

## Required revisions

1. **Factor 2 in the axial artefact** (note Sec. 6, third bullet, and the report). +2Q_uQ_d on O_LL and −2Q_uQ_d on O_RL add up to −2Q_uQ_d (ūγ̄γ5d)(ēγ̄P_Lν), not −2Q_uQ_d × (ūγ̄γ5d)/2. The companion statement "(A) removes −Q_uQ_d(V+A)" is correct, so the note is currently inconsistent with itself.
2. **The KSW interpretation must be tagged [C].** The q = 0 charged-current amplitude only shows that E16 leaves a residue ∝ T_L^a in conventional gauge and that the KSW-shifted y removes it.
   - A universal residue ∝ T_L^a cannot by itself tell a genuine breaking from a symmetric δg-type renormalization. Deciding which counterterm restores the ST identity in conventional gauge needs a Green function that separates them, for example the WWγ or WWZ vertex, or the W two-point function together with δg.
   - State also that "y_KSW" is y_E16 minus the SU(2) difference quoted in E16. KSW's full counterterm was not re-implemented, so this check depends on E16's KSW comparison.
3. **Specify "background-field gauge with a common ξ"** wherever BF Δ = 0 is claimed. With separate ξ's the BF result is also non-universal in S2/S3 (my BF4 rows), although that setup is not background invariant.
   - For conventional gauge with separate ξ's (a BRST-valid 't Hooft gauge), the interpretation can be sharpened. The NDR ratio is gauge independent, and the BMHV − NDR differences of boxes and W propagator vanish or cancel. So a ξ-dependent q − l means the BMHV amplitude with "E16, ξ→ξ_b" is gauge dependent. That prescription is therefore not a restoring counterterm. This holds given the argued box and propagator statements.
4. **State the muon-decay LEFT convention.** "Cancels against muon decay" and B^HV = B(a) − Δr/4 assume the HV muon operator has the same normalization as in NDR. This is true in the charge-retention form (ēγ̄P_Lμ)(ν̄_μγ̄P_Lν_e) used by 2306.03138, with the e–μ same-line artefact removed. That removal is forced: Q_e = Q_μ, so the e–μ current is a symmetry current and convention (B) is mandatory there. In the charge-exchange form the HV muon operator would pick up τ-dependent cross-line constants. Neither E18 nor J6b states this.
5. **Make the flipped-term convention explicit.** C_LL in (A) equals C_LL in a pure-MS̄ HV scheme with no finite LEFT counterterm, in which the flipped piece instead appears as a matching coefficient C_RL = +2Q_uQ_d α/4π × C_LL. Whether the flipped term goes into a counterterm or into C_RL does not change C_LL. Only the (B)-type removal of the LL artefact does. Say so, so that the A/B choice is seen as the only convention that affects C_β.
6. **Fix the E18 wording on the gluon.** E18's "SM counterterms ∓2C_F cancel the LEFT artefacts ±2C_F" should become J6b's correct statement: each side is restored separately, by the same chiral-symmetry counterterm structure, and nothing cancels across the threshold.
7. **Put the analytic mass-independence proof** (D = 4 value of the tensor prefactor independent of the mass split) in Sec. 3, next to the numerical check.
8. **Minor.** Boxes and the W two-point function stay [P]/argued. FORM was run unwrapped (< 1 s), as the worker did and as I did.

## Index status recommendations

- **E18:** replace "conditional on the argued scheme independence of the SM side" with "SM side computed scheme independent at one loop (J6b, two codes): BF gauge with common ξ gives Δ = 0; conventional gauge with common ξ gives a universal shift; S0/S1 universal for any ξ's; boxes and W propagator argued".
  - Add: the same-line artefact is −2Q_uQ_d (ūγ̄γ5d) (purely axial); (A) and (B) are LEFT conventions; (B) τ/24 − 7/6 is recommended [C].
  - Add the muon-operator convention (revision 4). Keep the B(a)-from-2306.03138 and G6 caveats.
  - Status: refereed.
- **E16:** the (5+ξ)/6 g² C_A/2 difference is traced at amplitude level [S, two codes]. It equals the BMHV − NDR part of the conventional-minus-BF triangle, and the KSW-shifted coefficient gives Δ = 0 with conventional rules. "Each is the correct counterterm for its gauge fixing" is [C] (revision 2).
- **E17:** add "K_q, K_ℓ enter the on-shell amplitude as ½(K_u−K_d), ½(K_ν−K_e) and are required for Δ = 0 [S, two codes]".
- **New E19 (J6b):** accept with the numbers above, refereed and two codes, including the separate-ξ non-universality e²/9[c_γ(ξ_A−ξ_W) + c_Z(ξ_W−ξ_Z)] for S2/S3. Interpretation as in revision 3.
- **J6:** done at one loop: broken-phase W vertex, C_A/2 trace (amplitude level), C_β^HV convention analysis.
  - Still open: BRST/ST-level discrimination of the KSW and E16 counterterms in conventional gauge; counterterms for S2/S3 with unequal ξ's; explicit boxes and W self-energy; scalars and Yukawas; two loops.

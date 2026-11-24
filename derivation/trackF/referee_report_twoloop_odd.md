# Referee report: Track F7, two-loop Tr Y⁵ three-photon function in theory B (`trackF_twoloop_odd.tex`, `calc/trackF7`)

Referee code: `calc/refF9/`. I wrote it from scratch and it imports nothing from `calc/trackF7` or `calc/trackF4`: no FORM, no closed-form W's, my own γ matrices, Fock/Jordan–Wigner matrices, Gaussian rule and simplex rules. All heavy runs used the shared lock, `nice -n 19`, `ulimit -v 2000000` and one thread.

| script | what | outcome |
|---|---|---|
| `r1_fock.py` (+`.out`, `r1_fock_n1.out`) | transverse factors from truncated Fock matrices, n = 1 (N_B = 60) and n = 2 with my own Jordan–Wigner (N_B = 16): W^EE_00, Σ_a W^cc_00, W_11 and W_31 (EE and cc), H insertions vs finite-difference −∂_t of the closed forms; level weights M_{μν} in the DD eigenbasis | 59/59 PASS |
| `pent.py` | evaluator. **Level picture**: with all k̂_e = 0 every operator inside an arc is a function of DD, so the theory-B loop at fixed K is Σ_{μν} M_{μν} P(μ,ν), where P is an ordinary 4D pentagon with signed mass μ on arc A and ν on arc B. The ℓ average is exact (degree-5 Gaussian rule at two scales), the T integral is analytic, and the x-dependence comes from an exact polynomial fit (residual ≤ 1e-13). Two simplex rules: barycentric+Duffy, and a "layer rule" with a = Σ_A x mapped logistically, which resolves the soft layers at large K | — |
| `r2_ward.py` (+`.out`) | pointwise WIs on all 3 legs: massless zero mode (= theory-B EE at k̂ = 0 exactly), massive and mixed signed level pairs, EE and cc vertex types, Duffy orders g = 3…9 | see 2 |
| `r3_softleg.py` (+`.out`) | Γ(p, −p−q, q) as q → 0: one loop vs two loops at fixed K (I stopped the final g = 7 repeat of the cc pair; the g = 5 cc row and the g = 5/7 EE rows are complete) | see 3, 4 |
| `r4_tail.py` (+`r4_*.out`) | large-K tail of the pure-4D part (EE, k̂ = 0) along the 4D axes, \|K\| = 4, 8, 16, 32; convergence check at λ = 8 | see 6 |
| `r5_domega.py` (+`.out`) | odd part of a K̂ = 0 triangle with one δω insertion (∂M/∂ω, not a function of DD) | PASS (≤ 3e-17) |

Cross-check of normalization: my value for the EE amplitude at k̂ = 0, at the worker's kinematics, is Γ/K² = +2.897131e-2 i (g = 9). The worker's t2 gives −2.89724e-2 i (order 5). The sign flip comes from my opposite momentum-routing convention (q_{j+1} = q_j + P_{j+1}), and the amplitude is odd in all momenta. At equal Duffy order (g = 3) my WI defects reproduce the worker's order-3 defects digit for digit (6.3e-4, 3.1e-3, 1.6e-3), so the two codes implement the same function.

## Verdicts

| # | claim | verdict | referee numbers |
|---|---|---|---|
| 1 | closed forms W^EE_00, W^cc_00 = n(v−u)/(1−uv)W^EE_00, W_11 = 0, DD² ↔ −∂_t; subloop degree −1 | **CONFIRMED** | n = 1 and n = 2 (JW) at five (t_A, t_B) pairs: closed forms to 1e-10, W_11^EE, W_11^cc, W_31^EE ≤ 1e-16, H insertions = −∂_t to 1e-7 (finite-difference limited). Level weights M_{μν} are even under μ → −μ in each arc to 1e-15, which is the content of W_11 = 0. Power counting (2j + m ≤ 4 ⇒ ∫dT T^{2−j−m/2} integrable) is right |
| 2 | vector WIs hold pointwise in K on all three legs, separately for EE and cc | **CONFIRMED, and stronger than stated**: they hold *per level pair* (μ, ν), for any weights, because each pair is a convergent 4D pentagon and every external vertex sits inside one arc. The worker's 2e-5…2e-3 is quadrature error, but the note's evidence (two orders, 3 → 5) is too thin to show it | |
| 3 | Γ₂(p,−p,0) = 0 for every K; k₂ᴮ = 0 for all ξ; no finite counterterm; counterterm graphs zero; rows 0/0/0 | **CONFIRMED for the Feynman part and the counterterms; ξ part UNVERIFIED (proof only)**; see §3–4, B, C | direct q → 0 scan at fixed K: Γ₂ → 0 linearly (extrapolated −0.023 Cε, EE zero mode; −3e-9 for a massive cc pair) while Γ₁ → −1.00 Cε |
| 4 | one-loop control C = i/12π² per leg, Γ₁(p,−p,0) = Cε(e₁,e₂,e₃,p) | **CONFIRMED** | leg defects = \|C\| on all three legs to 3e-5; Γ₁(p,−p−q,q) → 0.9967 Cε at η = 0.00625, linearly in η |
| 5 | one-loop L_box/τ theorems do not enter at two loops | **CONFIRMED** (argument). The only 1PI two-loop topology has one fermion loop with K̂ = k̂ − k̂ = 0; a two-loop graph with a triangle subloop carrying one internal bulk leg is one-particle reducible | — |
| 6 | OPEN: UV pole cancellation; the 3-design average at \|K\| = 4 is 0.69 of the mean | **REFUTED as evidence of non-cancellation**: the worker's large-K values are quadrature artefacts. With a layer-resolving rule the pure-4D cross-polytope average vanishes like (p/K)² | see 6 |

## 2. Ward identities: my convergence data

All values are |Σ_seq p_i·Γ| / max_seq |p_i·Γ_seq| for legs 1/2/3, Duffy order g per dimension (120 sub-simplices):

| level pair, type | g = 3 | g = 5 | g = 7 | g = 9 |
|---|---|---|---|---|
| (0,0) EE (theory-B EE at k̂ = 0) | 6.3e-4 / 3.1e-3 / 1.6e-3 | 4.3e-5 / 1.2e-4 / 1.0e-4 | 1.3e-6 / 4.8e-6 / 5.0e-6 | **3.8e-8 / 1.7e-7 / 1.9e-7** |
| (+1.2, −1.7) EE | 7.5e-5 / 1.9e-4 / 4.9e-5 | 1.1e-6 / 1.9e-6 / 1.1e-6 | **7.7e-9 / 1.7e-8 / 9.7e-9** | |
| (−1.2, +1.7) cc | 5.0e-4 / 1.1e-4 / 3.7e-4 | 1.9e-6 / 3.4e-7 / 1.2e-6 | **1.3e-8 / 1.7e-8 / 1.4e-8** | |
| (+1.2, 0) EE | 1.7e-3 / 2.3e-3 / 1.6e-3 | 6.9e-5 / 5.4e-4 / 4.1e-4 | 8.9e-7 / 5.1e-5 / 4.4e-5 | |
| (0, +1.2) cc | 1.7e-3 / 2.2e-3 / 1.8e-3 | 6.6e-5 / 8.0e-4 / 4.0e-4 | 7.5e-6 / 9.5e-5 / 5.4e-5 | |

The amplitudes are stable: (0,0) EE Γ/K² = 2.896944, 2.897241, 2.897137, 2.897131 (×1e-2 i) for g = 3, 5, 7, 9. The defects fall exponentially to 1e-8 when both arcs are massive or both massless. They fall only algebraically for mixed massless/massive pairs, because a corner of a massless line next to a massive arc is not smoothed by Duffy. The theory-B cc weights at k̂ = 0 sit entirely on pairs (N, N±1), and include (0, 1). This explains why the worker's cc defects (up to 2e-3 at order 5) are the worst. (0,0) cc vanishes identically (odd number of γ's), at 1e-13.

So: (a) 2e-3 was not evidence of exactness, but it is quadrature error, as claimed. (b) The WI does not depend on the closed forms, on W_11 = 0, or on any property of the weights M_{μν}. It needs only that the arcs are functions of DD, which is true because the external vertices carry E = 1 and no transverse operator. **Required revision:** state Proposition 2 in this level form (it is then a two-line theorem), and replace the order-3 vs order-5 table with a convergence sequence to ≥ 1e-6, or cite this report.

## 3–4. Why the one-loop coefficient is nonzero and the two-loop one vanishes

`r3_softleg.py`, momenta (p, −p−q, q), q = ηq̂, same p, k and polarizations as t2:

| η | one loop Γ₁/(Cε(e₁,e₂,e₃,p)) | one-loop leg defects / (Cε(e_j,e_l,p_j,p_l)) | two loop, EE zero mode, Γ₂/(K²Cε), g = 5 / g = 7 | two loop, cc pair (1.2, −1.7), Γ₂/K² (g = 5) |
|---|---|---|---|---|
| 0.4 | −0.3845 i | −1.00000 i (all three legs) | 1.1876 i / 1.1872 i | 8.84e-8 i |
| 0.2 | — | — | 1.4870 i / 1.5008 i | 8.37e-8 i |
| 0.1 | −0.8897 i | −1.00000 i | 0.8483 i / 0.8609 i | 4.16e-8 i |
| 0.05 | — | — | 0.4174 i / 0.4187 i | 1.93e-8 i |
| 0.025 | −0.9827 i | −1.00000 i | | |
| 0.00625 | −0.9967 i | −1.0000 i (±3e-5) | | |

Constant × ∫c₁ (the ln of the proper-time cutoff) ≤ 2e-15. Linear extrapolation to η = 0 from η = 0.1, 0.05: two loop **−0.023 Cε** (EE zero mode, g = 7) and **−3e-9** (cc pair, scale 4e-8), against **−1.00 Cε** at one loop. The phase −i relative to the worker's +i is my momentum convention.

The logic of Corollary 2 is right, and the contrast with one loop is consistent:
- One loop. The K̂ = 0 triangle is linearly divergent, and theory B does not regulate it (C11(ii)). The proper-time / Feynman-centering prescription is routing-independent and Bose-symmetric. It gives a finite surface term, so **p_i·Γ₁ = C ε(e_j,e_l,p_j,p_l) ≠ 0 on every leg**. The vector currents are *not* conserved at one loop; this is the anomaly (Tr Y³ ≠ 0 for a single Weyl species). Γ₁(p,−p,0) = Cε(e₁,e₂,e₃,p) is that defect read at q → 0: from q_ρΓ^{μνρ}(p,−p−q,q) = C ε^{μν}(p, −p−q) at O(q). So a nonzero C is not "consistent with vector conservation". It is the violation, and the note should say so in those words; the present parenthesis in Corollary 2 calls it "the anomaly" but leaves the logic implicit.
- Two loops at fixed K. The ℓ integral is a convergent pentagon (degree −1), so the shift that produces the one-loop surface term is legal. All three WIs hold exactly, and q_ρΓ^{μνρ}(K;p,−p,0) = 0 for all q forces Γ(K;p,−p,0) = 0, given continuity at q = 0. The distinguishing fact is the ℓ-degree at fixed K (−1 vs +1), nothing else.
- Robustness. Because the zero holds pointwise in K, it survives any linear definition of the K integral: residues of any 1/n poles and finite parts alike. k₂ᴮ = 0 therefore does not depend on item 6.

## B. Uniqueness / order of integration (Corollary 1)

The argument ("any other order differs by a local term excluded by Bose symmetry or by Prop. 2 on all legs") is circular for several U(1)s: Prop. 2 is a property of the ℓ-first order. A cleaner argument exists and should replace it. For Re n < −1 every region of the two-loop integral (fermion subloop −1, photon subgraphs n, overall 1 + n) is convergent. The (8+n)-dimensional integral is then absolutely convergent, Fubini makes the order irrelevant, the fixed-K WIs integrate to WIs of the full function, and the result continues analytically in n. This makes "unique" a theorem rather than a remark.

## C. Counterterms

- δZ₂: G D G = G, so the (−N + N)δZ₂ cancellation holds at the integrand level and for any prescription of the triangle. **Confirmed.**
- δω: the stated reason ("its insertion is ∝ DD or DD²") is **imprecise**. The δω insertion is ∂M/∂ω = x̂(ψ† + ψ) (DD = M + i p̂ c), which is not a function of DD and does not commute with H. The correct reason: everything else in the K̂ = 0 triangle is a function of DD and preserves the level, so only the level-diagonal part of x̂(ψ†+ψ) contributes, and that part is DD/(2ω); then pairing plus DD|0⟩ = 0. `r5_domega.py` verifies Str[(−1)^F X g(DD)] = 0 for four choices of g. **Conclusion confirmed; required revision: fix the argument.**
- The ξ part ("proved, not computed"): **UNVERIFIED**; I did not compute it either. Note that the bulk WI contracts one end of the photon, which would make the ξ part vanish pointwise in K, not merely satisfy the WIs (the telescoped boxes are log-divergent and the E-conjugation is unitary). If true, say so; that is a stronger and checkable statement. The "row" k₂ᴮ = 0 for all ξ should stay [P, not computed].

## 6. The open UV item: the worker's test failed for numerical reasons

`r4_tail.py`, pure-4D part (theory-B EE at k̂ = 0, i.e. a massless Weyl loop with a 4D Feynman-gauge photon). Entries are λ⁴Γ/K² for K = λe_i, with the layer rule (inner order 5, 64 nodes in τ = logit a). Γ(K) = Γ(−K), so the four +e_i suffice for the cross-polytope of S³:

| λ | e₁ | e₂ | e₃ | e₄ | average | mean\|·\| | ratio |
|---|---|---|---|---|---|---|---|
| 4 | +1.0962e-2 | −2.4457e-3 | −1.3719e-3 | −6.9677e-3 | **+4.42e-5** | 5.44e-3 | 0.0081 |
| 8 | +1.1689e-2 | −3.0788e-3 | −1.0861e-3 | −7.4745e-3 | **+1.23e-5** | 5.83e-3 | 0.0021 |
| 8 (order 6, 96 τ) | +1.1690e-2 | −3.0797e-3 | −1.0857e-3 | −7.4756e-3 | +1.22e-5 | 5.83e-3 | 0.0021 |
| 16 | +1.1876e-2 | −3.2455e-3 | −1.0117e-3 | −7.6059e-3 | **+3.19e-6** | 5.93e-3 | 0.0005 |
| 32 (80 τ) | +1.1923e-2 | −3.2878e-3 | −0.9929e-3 | −7.6391e-3 | **+8.00e-7** | 5.96e-3 | 0.0001 |

(All entries ×i; real parts ≤ 1e-12.) The layer rule reproduces the Duffy value at small K (λ⁴Γ/K² = 1.4819e-2 vs 1.4809e-2 at |k| = 0.846 along the worker's direction).

Findings:
1. **Pointwise, the tail is |K|⁻⁴ and does not cancel**. Each direction tends to a constant, and the SE and V classes separately to O(5e-2) constants (e.g. e₂: SE 6.07e-2, V −6.40e-2 at λ = 16). The worker's statement that the classes are separately log-divergent and that the sum does not cancel pointwise is confirmed. Contrary to t3, the classes do not fall beyond λ ≈ 4; that fall is quadrature loss, as the worker suspected.
2. **The cross-polytope average vanishes like (p/K)²**: 4.42e-5 → 1.23e-5 → 3.19e-6 → 8.0e-7, factors 3.6, 3.9, 4.0 per doubling. The averaged integrand is O(|K|⁻⁶), so after the angular integral the pure-4D part is UV-finite, as expected from Λ = −∂Σ/∂p and N − N. The worker's argument in Sec. 5 is correct for this part.
3. **The worker's |K| = 4 numbers are wrong at O(1)**. For the 4D EE axes, t4 gives (with my sign convention) +6.17, −7.43, −6.63, −11.32 (×1e-3), against mine: +10.96, −2.45, −1.37, −6.97. The worker's order-4 Duffy rule does not resolve the a ~ p²/K² layer at |K| = 4 either, not only at |K| ≥ 8. So the 0.69 and 0.61 ratios carry no information. **Required revision:** withdraw Sec. 5's "tested and not confirmed" paragraph and the t4 "expected fail", and re-run the tail test with a rule that resolves the layers (or quote these numbers).
4. Not settled by me: the cc part and directions with k̂ ≠ 0 at n = 1 (the full S⁴ average). These need the level sums with many levels (λ = k̂²/2ω ~ 8 at |K| = 4) and the cc tower (N, N±1), which decays only like a power. I did not do them. The 4D part was the one the worker flagged as contradicting known results, and it no longer does. For the n-dependent part the 3-design premise (tail of degree ≤ 2 in K̂ ∈ S^{3+n}) is plausible for the soft region, but the hard-region local O(p) term can depend on k² and k̂² separately, because ε is 4D only. A cross-polytope average is then not exact, and a test at n = 1 needs a higher design or the analytic soft/hard expansion. **Status of finiteness: 4D part supported numerically (|K|⁻⁶ after averaging); n-dependent part still open.**

Does the open item undermine (3)? No, for the reason in §3–4: the zero is pointwise in K. If the n-dependent poles did not cancel, theory B would need a counterterm whose one-loop insertions are not δZ₂ or δω, since those vanish. The two-loop function would then not be regulated in the sense claimed, and "k₂ᴮ = 0" would be a statement about a divergent function. So "Regulated: yes" in Summary item 7(i) is still conditional on the n-part.

## Required revisions (summary)

1. Prop. 2: restate per level pair (the arcs are functions of DD, so the WI is a 4D pentagon theorem for any M_{μν}); add a convergence sequence (my table) instead of the 3 → 5 pair; note why the cc defects converge slowest (mixed massless/massive pairs).
2. Corollary 2 / one-loop control: say plainly that C ≠ 0 is the one-loop violation of all three vector WIs, and that the only difference at two loops is the ℓ-degree at fixed K.
3. Corollary 1: replace the uniqueness argument by absolute convergence at Re n < −1 plus analytic continuation.
4. Counterterms (b): correct the δω argument (∂M/∂ω is not a function of DD; its level-diagonal part is DD/2ω).
5. ξ part: keep it as [P, not computed]; check whether it in fact vanishes pointwise.
6. Sec. 5 and t4/t3: the large-K numerics are unresolved-layer artefacts. Replace them with a layer-resolving rule; report that the pure-4D average falls like (p/K)² (my table); keep the cc / k̂ ≠ 0 part open and drop the "3-design is exact" premise for it.
7. Summary items 4, 6, 7(i): update accordingly. "Their sum does not cancel pointwise" stays; "the angular average was tested and not confirmed" goes.
8. Index (C11(iv)): k₂ᴮ = 0 pointwise in K → ESTABLISHED (two codes) for the Feynman part; ξ part ARGUED; finiteness: 4D part SUPPORTED (refF9 r4), n-part OPEN.

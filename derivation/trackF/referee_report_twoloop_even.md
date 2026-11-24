# Referee report: Track F8, the γ5-even sector of theory B at two loops (`trackF_twoloop_even.tex`, `calc/trackF8`)

Referee code: `calc/refF10/`. Written from scratch; imports nothing from `calc/trackF8` or other worker code. Own Fock/Jordan–Wigner matrices (fermions first, JW strings in the opposite order, displacement from the x-eigenbasis instead of `expm`), own Gauss–Hermite k̂ average, own quadratures (tanh–sinh in x, log-T trapezoid). All runs under the shared lock, `nice -n 19`, `ulimit -v 2000000`, one thread.

| script | what | outcome |
|---|---|---|
| `r1_weights.py` (+`.out`) | (a) W^EE_even, W^cc_even vs own Fock/JW traces, n = 1 (N_B = 80), n = 2 (N_B = 26), 8 (k̂,u,v) points; (b) n = 2 factorization into one-direction traces; (c) Taylor coefficients w_NM of the closed forms (polydisk FFT) at n = −0.5, −0.2, λ = 0, 1, 4: partial sums over N,M ≤ L and Σ\|w\| | (a,b) 40/40 PASS to 1e-12; (c) see §1 |
| `r2_surface.py` (+`.out`) | the level-summed surface term of the fixed-K bubble in momentum space, Λ → ∞: full tower, smooth level regulator e^{−ε(N+M)} removed, hard truncation; EE and cc | see §1 |
| `r3_sigma_split.py` (+`.out`; the one FAIL is the 3.4e-6 vs 3e-6 tolerance on R(0) at ω = 5, see §3) | ⟨ψ₁†0\|Σ̃(s,t)\|a₁†0⟩ vs the note's closed form (n = 1, 2), reversed element, whole low block symmetric/real, F2 control; residues from the UV limit; finite remainder R(0) computed **directly at n = 0** (no extrapolation) | see §3 |

(The recorded `r1_weights.out` ends in "SOME FAIL" because of a faulty test of mine — the L = 25 partial sum at λ = 0 is an exact parity zero; the script now compares with L = 50 but was not rerun (8 min). Every closed-form check passed. `r2_surface.out`: ALL PASS.)

## Verdicts

| # | claim | verdict |
|---|---|---|
| T1(a,b) | K_MΠ^{MN}_{(2)} = 0, p_μΠ^{μν}_{(2)}(p) = 0, Π(0) = 0 at every n; N_B ≡ 0 | **CONFIRMED (proof sound), with a corrected mechanism and premise** (§1, §2) |
| T1(c,d) | Λ(p,p) = −∂Σ/∂p two loops, off-forward bulk WI, Z1 = Z2 incl. finite parts | **CONFIRMED (argument)**; open-line part is integrand-level, closed-loop part as T1(a) |
| R(ii) | per-pair surface constant −8π²δ (EE), +4π²δ (cc); removed because the even weights "Abel-sum to zero" | **CONSTANTS CONFIRMED; the "sum of weights" statement is wrong as phrased** (§1): EE weights are only conditionally summable, cc weights are not summable at all (partial sums grow like L^{−n}); the correct mechanism is level-sum-first, where everything is absolutely convergent |
| S2 | closed-form even arc factors; ~(ωT)^{−n} | **CONFIRMED** (own Fock/JW, 1e-12) |
| S1 | residue −5 of ⟨ψ₁†\|Σ\|a₁†⟩ (Feynman) ⇒ α_c = 1, α_M = 4 | **CONFIRMED**, plus a gap closed (§3): the two measured elements are blind to X vs Y = ω x̂·c; the symmetry of Σ excludes Y |
| S1-ξ | α_c = ξ, α_M = 3+ξ | **ARGUED** (sound; not computed by either party) |
| S3 | F_i = ω∂r_i/∂ω ≠ 0, non-polynomial; cancels against the hard-subgraph region | numbers **UNVERIFIED** (not recomputed; recorded output is a FAIL run of an older script version); cancellation **plausible / standard**, but the note overclaims it as a "test"; external-line δω term missing (§4) |
| Sec. 3–4 | O(n) remainders meet 1/n only as pole × reduced graph; no non-local counterterm | **ARGUED**, not proved (locality of the overall divergence is assumed for Mehler-kernel integrals) |
| (e) | consistency with C3–C7, F7 | no contradiction; one tension with F7/C11(iv) wording on absolute convergence (§2) |

## 1. The surface term and the "Abel sum" (attack (a))

**Per-pair constants.** Correct. With a symmetric momentum cutoff, ∮ n^ρ∂^σL dS → −π²Aδ^{ρσ} for L → A/ℓ², A_EE = 8 (tr[γ^α ℓ̸ γ^α q̸] = −2·4ℓ·q with the −i's), A_cc = −4; independent of μ, ν, k. r2(iii) reproduces S_pair = −4π²A in the trace (−32π² EE, +16π² cc) for every single level pair.

**But the per-pair value is regulator language.** In proper time each pair gives exactly 0 (the ℓ integral of a total derivative of a Gaussian vanishes at fixed t_A, t_B), and the T integral then has the non-integrable T^{−1} that makes the two orders disagree. So "per level pair the identity fails" means "the momentum-cutoff value of a conditionally convergent integral". This should be said.

**The sum of the weights is not what the note says.** r1(c), Taylor coefficients of the closed forms:

| n, λ | EE: Σ_{N,M≤L} w at L = 50, 100, 200, 400 | Σ\|w\| at L = 400 | cc: Σ_{N,M≤L} w at L = 50 … 400 | Σ\|w\| (cc) at 400 |
|---|---|---|---|---|
| −0.5, 0 | +0.112, +0.080, +0.056, +0.040 | 31.9 | −5.61, −7.96, −11.27, −15.95 | 8511 |
| −0.5, 1 | +0.060, +0.043, +0.030, +0.022 | 67.8 | −4.29, −6.08, −8.62, −12.20 | 13973 |
| −0.5, 4 | +0.055, +0.039, +0.028, +0.019 | 116 | +2.23, +3.16, +4.48, +6.34 | 17839 |
| −0.2, 1 | +0.330, +0.291, +0.255, +0.223 | 24.6 | −0.35, −0.42, −0.50, −0.59 | 909 |

- The reason is the singularity of (1+uv)^n at uv = −1, not the one at uv = +1 that the note discusses: the diagonal coefficients alternate, |w_NN| ~ N^{−1−n} (EE) and ~ N^{−n} (cc: (1+x)^{n−1}).
- **EE**: for Re n < 0 the sum is never absolutely convergent (Σ\|w\| ~ L^{−n}). It converges conditionally to the Abel value 0, with partial sums ~ L^{n} (ratios 0.707 = 2^{−1/2} at n = −0.5, 0.87 ≈ 2^{−0.2} at n = −0.2).
- **cc**: the series **diverges**. The terms grow like N^{−n}, the partial sums oscillate with growing amplitude ~ L^{−n}, and Σ\|w\| ~ L^{1−n}. Only the Abel sum (= 0) exists.
- So "the sum of weights is 0" holds for cc only as an Abel sum, and for EE only conditionally. A sharp level truncation does not converge to a massless photon in the cc channel: its photon mass grows as the cut is removed.

**Does this invalidate Theorem 1? No.** The theory is defined with the level sum done first (Tr e^{−tH}, Mehler kernels), and in that order everything converges absolutely. At fixed K the fermion bubble in proper time is ∫dt_A dt_B W(u,v) × Gaussian, with W ≤ C(ωT)^{−Re n} at small T. The level-summed integrand L_tot(ℓ) then falls like ℓ^{−2+2n}, so the surface at |ℓ| = Λ vanishes like Λ^{2n}. r2 tests exactly this in momentum space, with nothing assumed about the order of the level sum and the ℓ integral:

Fixed K: \|k\| = 0.7, λ = 1, ω = 1. S(Λ) is the trace of the surface term. The per-pair value is P0 = −32π² = −315.83 for EE and +16π² = +157.91 for cc.

| test | EE | cc |
|---|---|---|
| (i) full tower, n = −0.5, S(Λ) at Λ = 10, 10², 10³, 10⁴, 10⁵ | −61.9, −6.30, −0.630, −0.0630, −0.0063 (×0.1000 per decade = 10^{2n}) | +15.5, +1.57, +0.157, +0.0157, +0.0016 |
| (i) n = −0.25 | ratio 0.3162 per decade = 10^{2n} | same |
| (i) n = +0.3 | grows ×3.981 per decade (the 1/n pole region) | grows ×3.981 per decade |
| (ii) smooth regulator e^{−ε(N+M)}, Λ → ∞, then ε = 0.3, 0.1, 0.03, 0.01 | S/P0 = 0.465, 0.300, 0.171, 0.0995 (= W(e^{−ε},e^{−ε}) to 2e-6; → 0 like ε^{1/2}) | S/P0 = 0.222, 0.149, 0.085, 0.050 → 0 |
| (iii) hard truncation N,M ≤ L = 0, 3, 10, 30 | S/P0 = Σ_kept w = 0.368, 0.194, 0.133, 0.077 (slowly → 0) | S/P0 = Σ_kept w = 0, +1.165, −1.865, −3.305 (**diverges**) |

All 32 r2 checks PASS. A fixed-K photon mass is absent for the full tower, and also when a smooth level regulator is removed. It is present, and divergent in the cc channel, for a hard level cut.

The mass-dependent decoupling of heavy pairs below their mass (S_pair(Λ) → 0 for Λ ≪ m_N) acts as a smooth level regulator of the alternating series. This is why the momentum-space limit agrees with the Abel value, and why a hard cut does not. So the physics conclusion stands: no photon mass, for Re n < 0 and then by continuation. The stated mechanism ("even weights Abel-sum to zero") is the wrong rationale for the cc channel and a weak one for EE.

**Required revision 1.** Rewrite Remark (ii) and Summary item 3. (1) The per-pair constant is a momentum-cutoff artefact; in proper time it is 0 per pair. (2) The level weights are not absolutely summable for any Re n < 0. EE is conditionally convergent; cc diverges and is Abel-summable only. (3) The identity holds because the level-summed fixed-K integrand is absolutely integrable in (t_A, t_B, ℓ) for Re n < 0 (∫dT T^{−1−n} at T → 0). Quote r1(c) and r2. "A truncated tower would give a photon mass" is right, and for the cc channel that mass does not even vanish as the truncation is removed.

## 2. The convergence premise (W3) and the "common strip" (attack (b))

- **Fixed K (what Theorem 1 uses):** sound. With all external k̂_e = 0 the ℓ integral is 4D. n enters only through W ~ (ωT)^{−n}, and each D insertion counts T^{−1/2}. With V vertices on the loop, absolute convergence at T → 0 needs Re n < V/2 − 2: Π(0) (V = 2 plus two derivatives) needs Re n < 0, the telescoped 3-vertex terms of p·Π need Re n < −1/2, and the 4-vertex loop needs Re n < 0. T → ∞ is fine for k ≠ 0, where the massless zero-mode pair is cut off by e^{−Tx(1−x)k²}. Since the identity is **pointwise zero in K**, its K integral is zero under any linear definition. This includes the continuation of radial k̂ integrals, so Theorem 1 does not need a common strip. The note should say this instead of listing (W3) as the "weakest point".
- **Caveat at k = 0 (measure zero, harmless):** at k = 0 (k̂ ≠ 0) the zero-mode pair is scaleless. ∫∂∂(8w₀₀/ℓ²) then has an IR surface term +32π²w₀₀ (trace) at ℓ → 0 that the tower does not cancel. So Π(0)(K) is discontinuous at k = 0. This does not matter for ∫d⁴k, but the statement "Π(0) = 0 for every K" should read "for every K with k ≠ 0", or Π(0) should be obtained as p → 0 of p_μΠ^{μν}(p) = 0.
- **Global strip:** the k̂ → 0 obstruction that the note (and F7 Corollary 1) worry about exists only in the momentum-space radial form, ∫dρ ρ^{n/2−1}f, which needs Re n > 0 when f(0) ≠ 0. In the Schwinger-parametric form the k̂ integrals are Gaussian (harmonic profile, coherent states), as in S1's (s+τ)^{−n/2}. Then k̂ → 0 becomes the large photon proper time s → ∞, with ∫ds s^{−2−n/2}, which converges for Re n > −2. Example: the raw one-loop K_FB converges on −2 < n < 0, which r3 and S1 both use. F7's UV counting (overall 1+n) and this IR bound give a plausible common parametric strip −2 < Re n < −1 for the even two-loop functions too. That is not proved here (both parties argued it), but it is not the k̂ → 0 problem.
- **Tension with F7 / C11(iv):** F7 and its referee state "absolute convergence of the (8+n)-dimensional integral at Re n < −1". Read literally in momentum space with d^n k̂ this is false, because the radial k̂ integral diverges at 0 for Re n ≤ 0. In the parametric sense it is plausible. The two notes should use the same wording: "absolutely convergent in the Schwinger-parametric representation (k̂ Gaussians in closed form) for −2 < Re n < −1 [argued]; the fixed-K identities hold pointwise and need no strip".

## 3. S1, independently (attack (c))

- r3(a): own Fock/JW at (n,s,t) = (1,1.3,0.45), (1,0.5,2.0), (2,1.6,0.5). ⟨F\|Σ̃\|B⟩ matches the note's closed form u√(2ω)(4π(s+τ))^{−n/2}[(4+(n−1)u)(1−y)+y] to ≤ 4e-9, and F2's ⟨F₁\|Σ̃\|0⟩ to ≤ 7e-9. Both are limited by my 20-node (n = 1) and 14-node (n = 2) Gauss–Hermite rules; the integrand at n = 2 agrees to 1e-10.
- Residues (analytic UV limit, which I re-derived): n·K_FB → −2∫₀¹[3−(1−x)]dx = **−5**, and K_F → −2∫₀¹[2−x]dx = **−3**, both to 1e-12. With ⟨F\|c·∂̂\|B⟩ = ⟨F\|X\|B⟩ = √(ω/2) and ⟨F₁\|c·∂̂\|0⟩ = −⟨F₁\|X\|0⟩, this gives α_c + α_M = 5 and α_M − α_c = 3, so **α_c = 1 = α_K, α_M = 4**. Confirmed.
- Finite remainder **directly at n = 0** (the n = 0 integrand of K_FB − K_ref is absolutely convergent; different quadrature, no extrapolation): R(0) = −2.0926677, −4.0438762, −7.5454254 at ω/p² = 0.3, 1, 5. This agrees with the worker's two-sided cubic extrapolations −2.0926624, −4.0438666, −7.5454001 to 2.5e-6, 2.4e-6 and 3.4e-6 relative. (r3 prints FAIL for the last value because my 3e-6 tolerance was tighter than either quadrature; the worker's own two sides differ by up to 1e-6. Their 8-digit values are good to about 1e-5.) So there is no hidden extra 1/n, for instance from the IR.
- **Gap found and closed.** Both measured elements (⟨ψ₁†0\|·\|a₁†0⟩ and ⟨F₁\|·\|0⟩) are taken between a fermion-empty state and a one-fermion state. There c = ψ†−ψ and c̄ = ψ†+ψ act identically, so they cannot tell X = ω x̂·c̄ from Y = ω x̂·c. r3 shows ⟨F\|Y\|B⟩ = ⟨F\|X\|B⟩ = +0.7071. A pole ∝ Y, a dimension-one bulk-local operator of the same background, would be invisible to S1. It is excluded because the D part of Σ is real symmetric: r3 finds ⟨B\|Σ̃\|F⟩ = ⟨F\|Σ̃\|B⟩ and max\|Σ̃ − Σ̃ᵀ\| ≤ 1e-16, max\|Im Σ̃\| ≤ 1e-17 on the whole N ≤ 4 block. Y is real antisymmetric (⟨B\|Y\|F⟩ = −0.7071), and iY is imaginary. The other dimension-one candidates built from the background are not polynomial in M(x̂) = ωx̂, so they are not local. **Required revision 2:** add this argument (or the reversed-element check) to Sec. 2; without it, "α_M = 4" is "α_M + α_Y = 4".
- ξ part: the uniform-shift argument is standard. Using K·V = −i[D E − E D], the longitudinal UV pole is (1−ξ)·D(p)·(UV pole of ∫d^{4+n}K/K⁴), and E†𝒟E = 𝒟 + ik̂·c is odd in k̂. I accept it as ARGUED. It should be tagged [P, not computed] in the table, as in F7.
- Scope: the elements test the pole operator on levels ≤ 2. "On every level" rests on the heat-kernel (small-proper-time) locality of the residue. That is a sound argument, but not a computation.

## 4. S3 and locality (attack (d))

- **Plausibility of the cancellation.** It is the standard DR mechanism. The counterterm graph is −δ_X X ⋆ (reduced graph at the same n); the hard-subgraph region of the two-loop graph is +(residue operator of Σ)/n ⋆ (same reduced graph); their O(n) × 1/n products cancel identically if, and only if, the residue operator of Σ is exactly δ_X X + δZ₂ D on the whole level space (S1 + revision 2 + the heat-kernel argument). Non-polynomiality of F_i does not threaten locality, because F_i never multiplies an uncancelled 1/n. **But "the cancellation is a real test that S1 passes at the level of the pole" (Sec. 4) is an overclaim: nothing was tested.** S3 shows only that the term being cancelled is non-zero. Reword it.
- **S3 numbers: UNVERIFIED.** I did not recompute them (the run takes 30 min on F's h2 integrand). The recorded `s3_domega_vp_run1.out` ends in **FAILURE** and comes from an earlier version of the script. Its labels do not match the current code, whose tolerance was loosened to 1% afterwards. The two failing checks are the comparisons with h2's linear extrapolations at ω/k² = 5 (0.7% off). The direct d_i/n at n = ±0.02 agrees to 6e-4, so the FAIL is plausibly an extrapolation bias, but the current script has never been run. **Required revision 3:** rerun `s3_domega_vp.py` as committed and record a passing output, or keep the S3 numbers tagged single-code with the FAIL disclosed (the note does disclose it).
- **Missing term.** With a common ω the δω counterterm acts on every line. That includes the external zero-mode lines of the exchange amplitude, whose profiles enter m_i^ref through A = 1/4ω_a + 1/4ω_b. So the counterterm graph is δω(∂_{ω_l} + ∂_{ω_a} + ∂_{ω_b}) of the (δZ₃-renormalized) one-loop exchange. C5 implies that the O(n⁰) renormalized exchange is ω_a-independent, so the ∂_{ω_a} terms are again (1/n)·O(n) = finite and non-polynomial, analogues of F_i on the external lines. Their partners are the two-loop graphs with the one-loop ⟨F₁\|Σ\|0⟩ mixing on the external zero-mode leg (C4). **Required revision 4:** list this row in the Sec. 4 table. It is probably fine by the same mechanism, but the note claims that only the loop-line δω term is "not cancelled within a one-loop structure", and that claim is incomplete.
- **Locality of the overall divergence** ("Why no remainder reaches a local term") is a region argument tagged [P]. For Mehler-kernel integrals without a BPHZ/forest theorem it is [C]/ARGUED, and C12 already says no IBP or forest machinery exists here. Retag it.

## 5. Consistency (attack (e))

- C3/C6: Theorem 1(c) is the two-loop extension of C3's integrand-level WI and C6's operator WI. Consistent.
- C4: S1 upgrades "split ARGUED" to "computed at ξ = 1 on level 1". Consistent with α_M − α_c = 3.
- C5: the claim that "the non-transverse part of the zero-mode exchange is the k̂² part of K²δ−KK × δZ₃ pole" is the refF3 A7 statement. Consistent.
- C7: the even sector needs only δZ₂, δω, δZ₃. Consistent, extended to two loops (argued).
- F7 / C11(iv): odd weights → 1 and even weights → 0 at T → 0. Consistent. The level-pair picture is the same (F7 referee). The only tension is the "absolute convergence at Re n < −1" wording (§2).
- BMHV comparison (N = (17+5ξ)/48 vs 0): fair as a statement about the even sector of a vector-like bulk, with C7's caveat that theory B is not a regularization of the chiral theory.

## Required revisions (summary)

1. Remark (ii), Summary 3, (W3): replace "even weights Abel-sum to zero" with the level-sum-first absolute-convergence argument. State that EE weights are conditionally summable, that cc weights diverge (Abel only), and that the per-pair constant is a cutoff artefact (0 per pair in proper time). Quote r1(c) and r2.
2. Sec. 2: add the X vs ω x̂·c blindness and its exclusion by the symmetry/reality of Σ (r3(b)).
3. Rerun S3 as committed. Reword "S3 is a real test" as "S3 shows that the cancelled term is non-zero".
4. Sec. 4 table: add the δω insertion on the external zero-mode lines (∂_{ω_a}, ∂_{ω_b}) and its partner graphs.
5. Theorem 1 / (W3): say that the fixed-K identities hold pointwise for k ≠ 0 and need no global strip. Note the k = 0 IR surface term of the scaleless zero-mode pair. Reword "absolute convergence" as parametric. Align with F7 Corollary 1.
6. Retag "no remainder reaches a local term" and the counterterm-structure section [C]/ARGUED. Keep the ξ split [P, not computed].

## Proposed index status

- New item (or C7 extension) **"Theory B even sector at two loops (F8)"**: Theorem 1 (K·Π = 0, p·Π = 0, Π(0) = 0 pointwise in K at every n; N_B ≡ 0; Λ = −∂Σ/∂p; Z1 = Z2): **ESTABLISHED as a proof** (referee-checked mechanism, with revision 1). No two-loop finite part computed.
- **C4**: split α_c = 1, α_M = 4 (ξ = 1): **ESTABLISHED** (two codes: trackF8 s1, refF10 r3; residue analytic; R(0) direct). General ξ: ARGUED. Add the X/Y caveat as resolved by symmetry.
- S2 closed forms: **ESTABLISHED** (two codes). Add: "level weights not absolutely summable; cc only Abel-summable; vanishing surface term from level-sum-first convergence (refF10 r2)".
- S3 F_i: **SINGLE-CODE** (recorded run FAIL at 0.7% vs linear extrapolation; rerun pending). Cancellation against the hard-subgraph region: **ARGUED** (standard). External-line δω term: OPEN (not listed).
- Two-loop counterterm locality / "no remainder reaches a local term": **ARGUED**.
- J8: two loops (even) partly done. Still open: two-loop finite part, the n → 0 limit as two-loop Weyl QED, non-abelian, non-harmonic profiles.

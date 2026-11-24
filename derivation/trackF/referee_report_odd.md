# Referee report: Track F4, γ5-odd sector of theory B at one loop (`trackF_odd.tex`, `calc/trackF4`)

Referee code: `calc/refF6/` (written from scratch; imports nothing from `calc/trackF4`). Run with
`OMP_NUM_THREADS=1 bash -c 'ulimit -v 2500000; nice -n 10 python3 -I <script>'`.

| script | what | outcome |
|---|---|---|
| `r1_transverse.py` (+`.out`, 13 min) | transverse supertraces from my own Fock matrices: E from diagonalising the truncated x̂, my own Jordan–Wigner product for n = 2; c_N from mpmath Laguerre; Abel moments from a 4×10⁵-term recurrence compared with exact T-derivatives of S; K̂ = 0 two-insertion weight and its small-T ω dependence | all PASS |
| `r2_triangle.py` (+`.out`, order 32; `r2_triangle_o24.out`) | full odd tensor rebuilt independently: chiral-basis γ's; loop-momentum average done by exact second differences (no hand-written contraction tensors); simplex by squared-coordinate quadrilateral maps; T integrals by adaptive `quad_vec`; S ≡ 1 case with an explicit proper-time cutoff ε (E₁), so the coefficient of ln ε is tested rather than dropped; a second momentum set and ω = 0.7 | all PASS |
| `r3_smallT_species.py` (+`.out`) | K̂ = 0 factors with DD and c insertions at small T for three values of ω; species sum | see below |

## Verdicts

| # | claim | verdict | referee numbers |
|---|---|---|---|
| 1 | odd part = ½tr₄[γ5…]·Str[(−1)^F…]; Str independent of n | **CONFIRMED** | S, −S′, R_a, c_N agree with the closed forms at n = 1 and n = 2 (oblique k̂ = (0.7, −0.5)) to 10⁻⁹–10⁻¹¹. I also find Str[(−1)^F D c_a E e^{−TH}] = −R_a exactly, so R_a needs the stated ordering (c_aE first); the triangle code is consistent with it, since the bulk WI holds to 5×10⁻¹² |
| 2 | k̂_e = 0: heavy levels cancel; odd part = bare Weyl zero mode for any n, ω, profile; the value comes from Bose symmetry and the proper-time order | **CONFIRMED as computation; the consequence is understated** (see A) | S ≡ 1 with a total-T cutoff ε: coefficient of ln ε after the x integral is 4×10⁻¹⁸ (Γ ~ 4×10⁻³); Γ(ε = 10⁻⁹) = Γ(10⁻¹³). Leg divergences C₁ = C₂ = C₃ = +0.0084434320 i = i/12π², on two momentum sets |
| 3a | PV tower c_N = e^{−λ/2}L_N^{(−1)}(λ), PV conditions in the Abel sense, UV finite | **CONFIRMED** (one wording issue) | c₀..c₅ match at n = 1, 2. Σc_N q^N, ΣN c_N q^N, ΣN²c_N q^N equal S, −S′/2ω, S″/4ω² to 10⁻⁹ and go to 0 (1.4×10⁻¹¹, −1.7×10⁻⁸, 2×10⁻⁵ at T = 0.01). Σc_N converges only conditionally (partial sum 3.7×10⁻³ at N = 4×10⁵, c_N ~ N^{−3/4}); ΣN c_N diverges. Wording: c₀ = e^{−λ/2} ≠ 1, so this is not PV in the usual sense, where the physical field has weight 1 |
| 3b | \|C_cov\| = 1/4π² = 3\|C\|; F(λ,k) closed form; F → 1 as k̂ → 0; F → e^{−k̂²/4ω} at small 4D momenta | **CONFIRMED** | F(set A, λ = 0.5) = 0.7186193, F(λ = 2) = 0.3125856, F(scale 0.1, λ = 1) = 0.6057900, all equal to the worker's table. Set B (ω = 0.7, λ = 0.3): F = 0.80621338, equal to 2∫Δ I₀ to 10⁻¹⁵; at scale 0.05, F/e^{−λ/2} = 0.99983. F(λ = 10⁻⁴) = 0.99985. Bulk WI per orientation 5×10⁻¹², 4D WIs on legs 2, 3 ≤ 2×10⁻¹¹, k̂·U = −k₁·Γ |
| 3c | L = (i/12π²)ε^{μνρσ}(k₂−k₃)_σ; moves (⅓,⅓,⅓) → (1,0,0) | **CONFIRMED** | fit L = ε(a k₂ + b k₃): a/C_sym = 0.99990, b/C_sym = −0.99985, residual 8×10⁻⁵ at λ = 10⁻⁴ (sets A and B). Leg divergences of L / C_sym = (2.000, −1, −1); of lim Γ: (3.000, 0, 0) |
| 3d | transverse current: Coulomb field of \|ψ₀\|², Callan–Harvey (n = 1), Goldstone–Wilczek (n = 2) | **CONFIRMED** (analytic check; the position-space signs are not tracked, as the note says) | ∂·j = −𝒜\|ψ₀\|² checked for the erf (n = 1) and (1−e^{−ωr²})x^a/2πr² (n = 2) forms; the GW current ε^{ab}∂_bθ is radial, as stated |
| 4 | anomaly-free charges: no odd restoring counterterm at one loop (as in BMHV); R(n) = O(n) | **CONFIRMED** (fold R(n) not recomputed) | ΣY³F_i(k̂ = 0.7) = +0.146722 C_cov (worker 0.147); +0.0329 at k̂ = 0.3. The common-ω and k̂_e = 0 cancellations are immediate |
| 4′ | K̂ = 0 with unequal ω_i: the T → 0 boundary term is ω-independent, so the defect is ∝ ΣY³ | **SUPPORTED, still [C]** | K̂ = 0 weight: Q/(k̂²t₁t₂/T) − 1 = −0.070 (ωT)² exactly, for ω = 0.5, 1, 2. With insertions (n = 1, k̂ = 1, ω = 0.15, 0.3, 0.6): the ω spread of Str[E e E* e] is 3.7×10⁻⁴, 4.9×10⁻⁵, 6.3×10⁻⁶ at T = 0.4, 0.2, 0.1 (∝ T³); of Str[E D² e E* e] and Str[cE D e E* e], 3.6×10⁻³, 9.7×10⁻⁴, 2.5×10⁻⁴ (∝ T², leading value → k̂²x₂², flat); Str[E D e E* D e] ≡ 0. The terms that can reach the T → 0 boundary therefore have ω-independent weights through the order that matters. A full K̂ = 0 two-bulk-leg triangle was not computed |
| 5 | for K̂ = 0 (incl. every loop with an internal bulk photon at both ends, e.g. the Track M Tr Y⁵ blob) "nothing regulates the odd part; neither n nor ω acts" | **OVERSTATED / WRONG for the two-loop application** (see B) | the weight is the flat (4+n)-dimensional e^{−k̂²t_it_j/T}, which depends on k̂ ω-independently through O((ωT)²) |
| 6 | "gauge invariance of theory B does not enforce ΣY³ = 0" (anomaly blindness) | **OVERSTATED** (see C) | — |
| (d) | signs and phases | **CONSISTENT** | the same phase +i throughout: C_sym = +i/12π², C_cov = 3C_sym with F > 0 (real), L has coefficient +C_sym on k₂ and −C_sym on k₃. Each orientation alone already gives leg divergences (½,½,½)C. Overall sign (loop sign, −ie³Y³, chirality) is not fixed in absolute terms; the note says so. Acceptable as long as only ratios are used |

## A. Key issue (a): what claim 2 implies

The computation is right: at k̂_e = 0 theory B gives the bare Weyl triangle exactly, for every n, ω and profile. That integrand is linearly divergent, and nothing in theory B fixes the shift term ε(ak₁ + bk₂ + ck₃). The total-T proper-time order (Feynman parameters before T) is a finite, routing-independent and Bose-symmetric prescription: I verified that the ln ε coefficient integrates to zero. For a single U(1), Bose symmetry makes the answer unique. But three facts must be stated plainly:

1. **Theory B is not a complete regulator of γ5-odd closed loops.** The K̂ = 0 one-loop odd triangle (all legs 4D, or the zero-transfer parts of bulk photons) is defined by an external prescription, not by the regulator. The note's "theory B gives the standard answer by default" and "In the Bose-symmetric k̂_e = 0 triangle it gives 1/12π² per leg" (Answer to (a)) say more than is true. Theory B gives nothing there; Bose symmetry gives the answer.
2. **Continuity does not fix it either.** The regulated neighbourhood does not approach the Bose-symmetric value. With k̂ → 0 on one leg the limit is (3,0,0)·C_sym (verified: 2.9996, 0, 0), i.e. the value at k̂ = 0 plus the local term L. The limit depends on which leg carries k̂; with several bulk legs it also depends on direction. The k̂_e = 0 point is a discontinuity of the regulated amplitude, and its value (⅓,⅓,⅓) is imposed.
3. Uniqueness holds only for one U(1) at one loop. With several U(1)s the Bardeen terms are not fixed; they cancel only because all species share one integrand (fine for Σ Y_aY_bY_c = 0). Non-abelian theories (box odd parts, consistency conditions) are not covered.

The note does say "not regulated" in item 2 and in weakest point 1, so this is not hidden. But `notes/results_summary.md` currently records only "the γ5-odd sector is unregulated" from earlier tracks. The new, sharper statement needs to go there prominently: the regulated K̂ ≠ 0 sector does not tend to the Bose-symmetric value as K̂ → 0, so the k̂_e = 0 triangle is a prescription.

## B. Claim 5 and the two-loop application

"K̂ = 0 ⇒ the weight tends to 1 as T → 0" is correct (r1(f)). But it concerns only the **fermion-loop momentum integral at fixed photon momenta**. For the case the note singles out, a fermion loop with an internal bulk photon attached at both ends (Track M Tr Y⁵ blob), the K̂ = 0 fermion subloop is:
- a pentagon (3 external + 2 internal vertices), which is UV convergent; or
- one with fewer vertices, whose odd part vanishes: ε contracted with too few independent momenta, or with the photon indices contracted.

Those integrals need no transverse damping. The divergent regions of the two-loop odd amplitude are the photon-containing subgraphs and the overall region. In those the internal photon is integrated with d⁴k dⁿk̂, and the fermion loop depends on k̂ through the flat (4+n)-dimensional weight e^{−k̂²t_it_j/T}. I verified this weight to be ω-independent up to relative corrections −0.070(ωT)². So n does act, in a DR-like way in which only the photon momentum is continued; it regulates these regions by ordinary analytic power counting (my argument, [C]).

Hence these sentences are wrong as written:
- Sec. 4: "On those, neither n nor ω acts on the odd part."
- BMHV paragraph: "the relevant odd subloop has K̂ = 0, where theory B does not regulate."

The two-loop Tr Y⁵ check in theory B is a well-posed regulated computation, not an unregulated one. Separately, odd triangle subgraphs with one internal bulk leg have K̂ = k̂_int ≠ 0. They are regulated, and at n → 0 they are sampled at k̂ → 0, where the non-Bose distribution (1,0,0) and the local term L enter. That is where the non-uniform limit matters beyond one loop, and it should be flagged.

## C. Anomaly blindness

For K̂ ≠ 0 there is no breaking, only inflow: confirmed (bulk WI 5×10⁻¹²). But U^a = −(k̂^a/k̂²)k₁·Γ is singular as k̂ → 0, and at K̂ = 0 the theory is unregulated. If ΣY³ ≠ 0, no prescription of the K̂ = 0 triangle conserves the 4D currents, which are the bulk Ward identities at k̂ = 0. So "theory B is exactly gauge invariant for any charges" holds only on the regulated K̂ ≠ 0 sector. ΣY³ = 0 is the condition for the K̂ = 0 sector to be definable gauge-invariantly at all. Call it a consistency condition of the unregulated sector, not "an extra requirement" (weakest point 6, summary item 7).

## Required changes

1. **Summary item 2, Sec. 2, "Answer to (a)":** state that theory B does not define the k̂_e = 0 (K̂ = 0) odd triangle. The Bose-symmetric value is imposed, not produced. The K̂ → 0 limit of the regulated amplitude is leg-dependent ((3,0,0)C for one bulk leg) and differs from it by L. Remove "gives the standard answer by default" and "theory B … gives 1/12π² per leg".
2. **Prominent limitation:** add to the summary, and to `notes/results_summary.md` under Track F: "Theory B is not a complete regulator of γ5-odd closed loops: the one-loop K̂ = 0 odd triangle needs an external (Bose-symmetric) prescription. Unique for one U(1); Bardeen terms open for several U(1)s (they cancel for anomaly-free charges); non-abelian not covered."
3. **Item 5, Sec. 4 last paragraph, BMHV comparison:** replace "neither n nor ω acts on the odd part" and "the relevant odd subloop has K̂ = 0, where theory B does not regulate". Say instead: K̂ = 0 fermion subloops in two-loop odd diagrams are UV-finite at fixed photon momentum (pentagon) or vanish; n acts through the internal photon's dⁿk̂ with a flat (4+n)-dimensional weight. The two-loop Tr Y⁵ test is regulated in theory B [C]. Add that triangle subgraphs with one internal bulk leg bring in L at n → 0.
4. **Items 6/7 and weakest point 6:** qualify anomaly blindness as in C.
5. **PV wording:** note c₀ = e^{−λ/2} ≠ 1, the conditional convergence of Σc_N, and that higher moments hold only in the Abel sense.
6. **Lemma 2:** state the ordering of R_a (Str[(−1)^F D c_aE e^{−TH}] = −R_a).
7. Optional: quote the ω-scaling of the K̂ = 0 weights (O((ωT)²) for m = 0, O(T²) spread for D² / cD insertions) as numerical support for item 4 of (b), which stays [C].

No numerical claim of the note was found wrong. Every number in the triangle table, the leg ratios, L, |C|, |C_cov| and the species sum were reproduced by independent code. The problems are in the statements about what the results imply (A, B, C).

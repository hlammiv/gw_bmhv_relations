# Referee report: Track M5, two-loop γ5-odd three-photon function at q ≠ 0 (F6)

Object: `derivation/trackM/trackM_twomom.tex`, code `calc/trackM5/`.
Referee code: `calc/refM5/` (FORM scratch `calc/refM5/fw/`, git-ignored). Nothing in `calc/trackM5` was imported or rerun. The only external inputs were FORM/Forcer and the published definitions of the prescriptions.

## Verdict in one paragraph

The computation is correct. My own Feynman-parameter evaluation of the exact one-loop triangle at finite q confirms the one-loop row at all q, not only through O(q²). My own region expansion uses a different averaging scheme. It reproduces the two-loop Feynman-part row region by region: H0 = 8/3, H2 = 19/12 qq, S1 = −4/3 qq, S2 = −1/4 qq, with no poles, no O(q) term and no ln q². It also reproduces the Kreimer reading at the q leg region by region: 4, 37/9 qq, −4/9(3L+1) qq, (4L−11)/3 qq. A Newton-polytope (asy-type) analysis finds exactly the worker's regions and no others. There are no collinear or p·q-scale regions, and q^{2−3ε} cannot occur.

The problems are wording and bookkeeping:
- an "8 of 12" miscount;
- region-wise poles are not reported in the Kreimer table;
- "the only fitted number" is false as written;
- the scope of "established" needs stating. It is an asymptotic expansion at q → 0 near p1² = p3², and for individual rows it does not prove locality at general momenta.

## Claim-by-claim

| # | Claim | Verdict | Referee number / method |
|---|---|---|---|
| 1 | Regions below O(q³) are H, S1 (q^{2−2ε}), S2 (q^{2−4ε}) | **CONFIRMED** (one count wrong) | `regions_polytope.py/.out`: lower facets of the Newton polytope of U·F, q → tq, all 14 orderings. The region vectors use only r ∈ {0, −2}, i.e. only hard and soft momenta (k² ~ q²); there are no k² ~ p·q or ultrasoft scalings. The region sets per ordering are identical to `trackM5/regions.out`, including the 4 orderings with q^{3−4ε}. q^{2−3ε} is impossible because L_s is an integer. **Error:** the tex says S1 is present in "10 of 12 two-loop orderings". It is 8 of 12; the 10 includes the two one-loop triangles. The 4 orderings without S1 are the self-energy-at-the-q-vertex ones, as the tex says. |
| 2a | One loop 4/3, constant | **CONFIRMED, stronger** | `oneloop_exact.py`: exact Feynman-parameter triangle with BMHV bar numerators and d-dim denominators, numerically integrated at 7 finite q up to \|q\| ≈ 3.6\|p\|. F = 4/3 to 10⁻¹⁰ at every point, no pole. The worker's O(ε) series (26/9 + …, including −2/3 qq L_q) is confirmed by `oneloop_scan.out`: exact minus series = O(t³ ln t) along q = t·(0.6, 0.8). |
| 2b | Kinetic −4; singular c.t. 4ξ/3; finite c.t. −(2/3)(5+ξ) | **CONFIRMED, exact for all q** | Analytic (report §A). In the same Feynman-parameter representation, Σ_lines (hat part of the kinetic insertion) = −ε T identically in d and q. So KIN = −(3+ε)T, the singular row −(ξ/ε)(3T+KIN) = ξT, and the finite row (5+ξ)/6·KIN. At ε⁰ these are −4, 4ξ/3 and −(2/3)(5+ξ) at every q. This explains the worker's "non-local O(ε) pieces cancel identically". It matches assemble.out at O(ε) term by term. |
| 2c | Two-loop Feynman part 8/3, constant; H2 + S1 + S2 = 0; both soft regions needed | **CONFIRMED** | `two_loop.py`, `assemble_mine.out`. Own pipeline, Euclidean. Averaging scheme: rank-2 bar moments over O(d−2) ⊥ the external plane, then a single-vector average over S^{d−2}; for S1, a factorized u- and w-average with analytic G functions. Same constant as one loop. Result: H0 = 8/3, H1 = 0, H2 = −19/12 s² (= 19/12 qq), S1 = +4/3 s² (= −4/3 qq), S2 = +1/4 s² (= −1/4 qq), total 8/3. No ε⁻¹, no L_q. The relative normalization came out as 8/3 with no extra factor, consistent with the worker's "+a". Pipeline validated on one loop against the exact triangle: 4/3, 26/9, −4a/3, ±2/3 s², and the full O(ε) q² terms. |
| 2d | (1−ξ) part 2/3, constant | **UNVERIFIED** (not recomputed) | The rows' arithmetic is consistent (−13/24 − 1/9 + 47/72 = 0). The total-row arithmetic in assemble.out also checks. Not recomputed by an independent code (it would need a rank-2 degree-3 moment). |
| 3 | Kreimer readings 4, −2, −2 and Bose average 0, constant through O(q²) at ε⁰; L_q cancels S1 ↔ S2 | **CONFIRMED for the E2 reading, Feynman part, one and two loops**; other legs and (1−ξ) **UNVERIFIED** | `kre.py`, `assemble_kre.out`. Own slots, Chen's γ̂5 with a plain FORM `tracen` (not the worker's 4-subset identity), own averages. One loop E2: 4 at ε⁰, and the full O(ε) series equals assembleK.out. Two loops E2, F part: H0 = 4, H2 = 37/9 qq, S1 = −4/9(3L+1) qq, S2 = (4L−11)/3 qq, total 4. **Reporting gap:** each region has a 1/ε pole that the tex table does not show: H2 −2/3 qq/ε, S1 +4/3 qq/ε, S2 −2/3 qq/ε, summing to 0. These poles are unavoidable, since an L_q at ε⁰ in a q^{−nε} region needs one. A consequence: the hand-chosen division by (1−ε)(1−2ε) shifts the ε⁰ region entries (e.g. H2 37/9) by −3× their poles, though not the totals. |
| 4 | One fitted normalization N₁; separate NK = 4 for Kreimer | **CONFIRMED as described, OVERCLAIM in wording** | Two constants are fitted (N₁, NK), plus the ε-dependent convention (1−ε)(1−2ε). §2 of the tex says "The only fitted number is N₁". It must say "N₁ for BMHV; NK for the Kreimer rows". The ε-dependent factor is harmless for totals at ε⁰ only because the region sums are finite. The +a two-loop/one-loop relation is effectively tested, because H0 = 8/3 reproduces Track M. |

## (d) Overclaims and scope

1. **"F6 upgraded to ESTABLISHED"** is acceptable only with its scope.
   - What is computed is an asymptotic expansion in q at fixed Euclidean p, with q at leg 2. It probes F(p1², p3², q²) near the line q² → 0, p3² − p1² = O(q). It does not probe general momenta where all three invariants are comparable.
   - F6 itself (K₂ = 𝒜₂) needs only the leading order. That order is established for every row, given the region completeness, which is now confirmed independently.
   - "𝒜 is the coefficient at general momenta" presupposes a local breaking. For the renormalized total this follows from the regularized quantum action principle, since the one-loop breaking is restored. For individual rows (bare graphs, Feynman or gauge part) no theorem gives locality. There, "constant through O(q²)" is evidence, not proof. The exception is the one-loop and counterterm rows, which I showed exact at all q.
2. **Answer paragraph:** "the Adler–Bardeen zero of F2 is a zero of the breaking, not only of the special-point coefficient". This is true for the total only via (QAP locality) + (leading region order). The O(q²) constancy is a non-trivial check, not the proof. The tex should say so; as written it implies the expansion proves it.
3. **"exhaustive enumeration"** is fine; I would add "confirmed by the Newton-polytope method".
4. **Weak point 4** ("No second code for the q ≠ 0 pieces") is now outdated for the one-loop row, the two-loop Feynman part and the Kreimer E2 Feynman part. It remains true for the (1−ξ) part and the Kreimer E1/E3 legs.
5. **Kreimer section:** it correctly says that the O(ε) blob, which drives F8, was not computed at q ≠ 0. That statement must stay. Nothing here moves F8's q ≠ 0 wording beyond [A].
6. **Typos/minor:**
   - "10 of 12" should be "8 of 12".
   - The Kreimer table must show the region poles, or say "poles cancel between regions; S1 and S2 each carry 1/ε".
   - The BMHV claim "every pole is zero region by region" is true. I find no ε⁻¹ in H2, S1 or S2 for the F part.

## Required revisions

R1. Change "10 of 12" to "8 of 12" in the regions table.

R2. In the Kreimer table, show or state the region poles (−2/3, +4/3, −2/3)·qq/ε for H2, S1, S2 at E2 (F part), and the corresponding ones for the gauge part. State that the (1−ε)(1−2ε) convention affects region entries but not totals.

R3. In §2, replace "The only fitted number is N₁" with "one fitted constant per scheme (N₁; NK for §5)".

R4. In the Answer and §6, state the logic: leading region order plus the QAP locality of the renormalized total gives F6 and the general-momentum zero. The O(q²) constancy is a check. For individual bare rows it is an asymptotic statement near q = 0 only.

R5. Cite the exact one-loop identity KIN = −(3+ε)T (ref §A). With it, the one-loop, kinetic and both counterterm rows are exact in q at ε⁰, and the "non-local O(ε) cancellation" is explained.

R6. Update weak point 4 to "independent recomputation: one loop exact; two-loop F part and Kreimer E2 F part by calc/refM5".

## Endorsed index wording

**F6.** K₂ = 𝒜₂ (the (p,−p,0) Taylor coefficient is the breaking).
- At two loops, the BMHV function was computed by an explicit small-q expansion by regions, through relative O(q²), for every row at general ξ: diagrams (Feynman, (1−ξ)), singular and finite counterterms.
- The regions are H, S1 (q^{2−2ε}, 8 of 12 orderings) and S2 (q^{2−4ε}, 6 of 12). They were enumerated by subgraphs and confirmed by the Newton-polytope method. Only hard and soft (k² ~ q²) scalings occur.
- In every row, F has no O(q) term, and its O(q²) Taylor term is cancelled by S1 + S2. Both soft regions are needed in the two-loop rows. There are no ln q² and no poles.
- One-loop, kinetic and counterterm rows are exact in q at ε⁰. A Feynman-parameter computation gives KIN = −(3+ε)T identically.
- Status: ESTABLISHED for the leading order (which is F6). Constancy through O(q²) is ESTABLISHED as an asymptotic statement.
- Locality at general momenta follows for the renormalized total from the quantum action principle. For individual bare rows it is not shown.
- N: derivation/trackM/trackM_twomom.tex. C: calc/trackM5. R: derivation/trackM/referee_report_twomom.md (calc/refM5: exact one-loop triangle; own region expansion of the two-loop Feynman part; polytope regions). The (1−ξ) part is single-code.

**F2 (append).** At q ≠ 0, the total two-loop TrY⁵ breaking is 0 through relative O(q²), row by row as at (p,−p,0). Each row is constant: 8/3, (2/3)(1−ξ), 4ξ/3, −(2/3)(5+ξ). Together with locality (QAP), the zero is a zero of the breaking at general momenta, not only of the special-point coefficient. [M5; refM5 for the one-loop, counterterm and Feynman rows.]

**F8 (caveat, replace "The q ≠ 0 statement rests on F6").** The two-loop Kreimer blob (final prescription) is constant through O(q²) at ε⁰:
- 4 at the q leg; 0 Bose-averaged; −2, −2 at the other legs (single-code for those legs).
- The region-wise 1/ε and ln q² cancel between S1 and S2. Referee check, q leg, Feynman part: calc/refM5.
- The three-loop vertex result itself is at q = 0. Its q ≠ 0 wording uses analyticity of the three-loop vertex, ARGUED and not computed. The O(ε) part of the blob at q ≠ 0 was not computed.

**F9 (caveat).** 𝒦₃ = 𝒜₃ uses the three-loop analogue of F6. It is ARGUED: the same region structure, tested at two loops (M5) but not computed at three loops.

## Appendix A: exact one-loop kinetic identity

Feynman parameters, measure e^{εγ}∫d^dk/π^{d/2}. Write the triangle as

T = ∫_simplex [Γ(1+ε) N₀ Δ^{−1−ε} + (Γ(ε)/2) N₂ Δ^{−ε}].

Here N₀ is the numerator at the shifted 4-dim momenta, and N₂ is the sum over line pairs with ℓ̄ℓ̄ → γ^α…γ_α (4-dim) and the factor 1/d included.

The kinetic insertion on line i is −k̄²k̸̄/k⁴ = −k̸̄/k² + k̂²k̸̄/k⁴. Use E[ℓ̂²] = (d−4)/d·ℓ² and E[ℓ̂² ℓ̄^αℓ̄^β] = (d−4) ḡ^{αβ}(ℓ²)²/(d(d+2)). Then the hat term on line i is

∫ α_i [−εΓ(1+ε) N₀ Δ^{−1−ε} − (Γ(1+ε)/2) N₂ Δ^{−ε}].

Summing over i (Σα_i = 1) gives −ε T exactly. Hence KIN = −3T − εT for all q and all ε.

## Files

- `calc/refM5/oneloop_exact.py`, `.out`: exact triangle at finite q.
- `calc/refM5/oneloop_scan.py`, `.out`: series convergence.
- `calc/refM5/regions_polytope.py`, `.out`: Newton-polytope regions.
- `calc/refM5/moments_check.py`, `.out`: MC check of own moment formulas.
- `calc/refM5/two_loop.py`, `assemble_mine.py`, `assemble_mine.out`, `run_D.log`: own BMHV region expansion (T and two-loop F part).
- `calc/refM5/kre.py`, `assemble_kre.py`, `assemble_kre.out`, `run_K.log`: own Kreimer E2 reading.
- `.gitignore`: added `calc/refM5/fw/`.

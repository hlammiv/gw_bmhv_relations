# Referee report: GG3 / Track L8, two-loop BMHV gauge sector at general ξ

**Worker:** `derivation/trackL/trackL_gauge_sector.tex`, `calc/trackL8/`
**Referee code:** `calc/refL8/` (run with `run_all.sh`, about 1.5 min CPU)

The referee code was written from scratch and imports nothing from the worker.

- **Own diagram generator.** Every distinct cyclic ordering of the insertions on the fermion loop is generated, with the first external leg fixed.
- **Own colour.** Colour factors come from explicit generator matrices: SU(2) spins 1/2, 1, 3/2 and the SU(3) fundamental. They are fitted to S₂(αC₂ + βC_A), and the residual is checked to be zero.
- **Own one-loop counterterms.** These are computed from my own one-loop fermion self-energy and vertex.
- **Own loop-momentum reduction.** The worker projects onto the hatted (d−4)-dimensional space. I project instead onto the *barred rank-3 space* inside the (d−1)-dimensional space orthogonal to p, using the Brauer/Weingarten formula with G_{πρ} = n^{cyc}. At p̂ ≠ 0 the barred form restricted to p⊥ is P₃ + η ŵŵ. Both moment sets pass a Monte-Carlo check (`moments.out`, `moments_w_check.out`).
- **Shared tools.** FORM 4.3.1 and Forcer are used. These are the only tools shared with the worker.

**Scope.** The C₂S₂ colour structure, complete, at general ξ:

- GG at p̂ = 0 and to O(p̂²);
- GGG at (p, −p, 0);
- BMHV and NDR.

`analysis.out`: 51 checks, all pass.

I did **not** recompute the C_AS₂ structures at ξ ≠ 1. For C_AS₂ I checked the worker's formulas against the KS and L TeX at ξ = 1, and checked the n₃ arithmetic.

## Own numbers (C₂S₂, units a², ratio to tree, BM one-loop counterterms)

**One-loop subgraphs.**

| Quantity | BMHV | NDR |
|---|---|---|
| Self-energy counterterm | −ξ/ε + (5+ξ)/6 | −ξ/ε |
| Vertex counterterm | −ξ/ε | −ξ/ε |
| [vertex − self-energy]_fin | −i(A−X)_fin = (5+ξ)/6 | 0 (exact Ward identity) |

So BM's finite fermion counterterm (5+ξ)/6 C₂ ψ̄i∂̸̄P_Rψ is re-derived here, including its sign.

**One-loop checks (S₂).**

- NDR T = (2/3)(1/ε − L) + 10/9.
- BMHV − NDR: T = 1/3 and N_B = −1/3. Adding BM's finite term gives 5/6 and 0.
- GGG: BMHV − NDR = 2/3 × tree, and F_C difference = 0. Adding BM's 1/6 gives 5/6 (E9).
- At p̂ ≠ 0: a₃ = (2/d)·a₁, giving pole 1/(3ε) and finite part 8/9 − L/3. An analytic tensor reduction agrees.

**GG two loops.**

| Quantity | Value |
|---|---|
| NDR T | 1/ε − 2L + 55/6 − 8ζ₃ (ξ-independent, N = 0) |
| BMHV T | pole 2(2+ξ)/(9ε); finite −2L − 8ζ₃ + (4205 − 167ξ)/432 |
| BMHV N | pole 0; finite (17+5ξ)/48 |
| Δ_T | (245 − 167ξ)/432 |
| N_fin | (17+5ξ)/48 |

**GG at p̂ ≠ 0, O(η).**

- a₃ (Ḡ□̂Ḡ): pole ξ/(6ε²) + (26ξ−43)/(72ε).
- a₃ finite part: −ξL²/6 + (13/36 − ξ/3)L + 20297ξ/7560 + (2/7 − 66ξ/35)ζ₃ − 3527/6048.
- The η part of the p̄p̄ coefficient is pole-free.
- a₁ and a₂ from this run equal the p̂ = 0 run.

**GGG (p, −p, 0).**

| Quantity | Value |
|---|---|
| NDR poles | 1/ε in F_A, F_B1, F_B2 (Z₁ = Z₃ in C₂S₂), ξ-independent; F_C = 4 |
| BMHV poles | (ξ+1)/(6ε) in the tree structure only; F_C pole-free |
| Δ_GGG | (99 − 53ξ)/144 in F_A, F_B1, F_B2; F_C remainder 0; no L or ζ₃ |

**n₃.**

- n₃^long = Δ_T − Δ_GGG = −(2ξ+13)/108.
- n₃^KS = n₃^long + N_fin = (37ξ+101)/432. At ξ = 1 this is 23/72, which is KS (4.19).

**Non-circular Slavnov–Taylor test (new).**

- *Why it is independent.* In the C₂S₂ colour the ghost dressing functions have no two-loop part, so the ST identity for p_μΓ^{μνρ}(p,−p,0) is linear: F_B2 = T and 2F_A − F_B1 + F_C = T + N.
- *NDR.* Both relations hold identically, including poles, L and ζ₃, at all ξ.
- *BMHV.* Demanding the identity of the renormalized functions fixes n₃ directly from GG and GGG: [T − F_B2]_fin = −(2ξ+13)/108 = n₃^long.
  - This uses no ghost-sector input (E12) and not the worker's conversion formula.
  - The second component holds with the same n₃.
  - It is therefore a genuine test of the worker's n₃ at general ξ in this colour.

## Verdicts

1. **GG C₂S₂ T, N, Δ_T, N_fin at general ξ (E10/E12 re-assembly): CONFIRMED.**
   - These were already two-code; this is a further independent code, with my numbers above.
   - The C_AS₂ T, N, Δ_T, N_fin were not recomputed by me. Their earlier two-code status (trackL2, refL2b) stands.
2. **GG C₂S₂ evanescent pole in Ḡ□̂Ḡ, ξ/(6ε²) + (26ξ−43)/(72ε): CONFIRMED** (independent barred-projection method).
   - The finite part agrees with the worker's `analysis.out`.
   - The TeX transcription of that finite part (note l.113) has the wrong overall sign on its non-log constant; see revision 1.
3. **C₂S₂ zeros of Ĝ□̄Ĝ, Ĝ□̂Ĝ, Ĝ∂̂∂̂Ĝ, Ḡ∂̄∂̂Ĝ [P]: CONFIRMED.**
   - The argument is correct: in C₂S₂ both external gluons sit on γ̄ vertices, and the fermion counterterms are k̸̄P_R and γ̄P_R.
   - The colour fit also shows that no C₂ part arises from graphs with a Yang–Mills vertex.
4. **GG C_AS₂ evanescent poles (five structures) at general ξ: UNVERIFIED at ξ ≠ 1.**
   - At ξ = 1 the worker's formulas, with the stated dictionary (a₁..a₇) = (2Y₁, −2Y₂, 2Y₃, 2Y₄, 2Y₅, −2Y₆, −Y₇) and KS = C_A·Y, reproduce every KS (4.2) entry. I checked this against the TeX: −7/8, 43/288; −13/18, 103/54; 11/36, −317/432; −1/3, 13/18; 5/4, −371/144.
   - The dictionary sign for the □-type structures is confirmed by my C₂S₂ transverse and Ḡ□̂Ḡ entries against KS.
   - The non-O(d)-covariance claim "at every ξ" holds as stated. The double and simple poles of a₄ − a₅ vanish at different ξ (149 and about 71.7).
5. **GGG C₂S₂ poles (ξ+1)/(6ε), Δ_GGG[C₂S₂], n₃^long[C₂S₂], n₃^KS[C₂S₂]: CONFIRMED,** including the direct ST determination described above.
6. **GGG C_AS₂ poles, Δ_GGG[C_AS₂], n₃[C_AS₂] at general ξ: UNVERIFIED at ξ ≠ 1.** What I did check:
   - the ξ = 1 values against the TeX: KS (4.10) gives −5/(4ε²) + 67/(288ε) per C_AS₂ unit; KS (4.19) gives 365/3456;
   - the L TeX: the L transverse GG term is −271/1152 C_AS₂ + 5/36 C₂S₂, its longitudinal sum gives N_fin/2 in both colours, and the n₃^long(1) relation holds;
   - the arithmetic n₃^long = (z_g + ½z_G) + z_G − Δ_GGG = (5392 − 1327ξ)/17280. The ξ² terms cancel, and n₃^KS = (4224 − 2399ξ)/17280.
   - The KS-normalised Y's in the summary follow correctly.
   - n₃[C_AS₂] at ξ ≠ 1 also inherits the E12 ghost input and the conversion formula. In C₂S₂ the direct ST test above removes both dependences; in C_AS₂ it does not.
7. **NDR Z₁/Z₃ = Z̃₁/Z̃₃:**
   - C₂S₂ part: CONFIRMED (Z₁ = Z₃, no ghost C₂S₂).
   - C_AS₂ part: UNVERIFIED by me. The simple pole 5/(4ε) of the worker's NDR C_AS₂ T does agree with the standard two-loop γ₃ term (−5 C_A T_F n_f for Dirac, halved for Weyl).
8. **S₂² has no two-loop graph; −25/72 is the exponential-form artefact: CONFIRMED** by counting graphs (½ × (5/6)²).
9. **The GGGG cost estimate and "GGGG not needed for the GG + c̄Gc (ψ̄Gψ) route" [C]: the argument is sound.** One-loop GG insertions of a GGGG counterterm are scaleless tadpoles, and the one-loop c̄Gc and ψ̄Gψ graphs have no four-gluon vertex. It remains an argument [C]. I did not check the cost estimate.
10. **λF̄² invariance of n₃, and "finite evanescent parts need no counterterm" [C]: acceptable as argued.**
    - λF̄² shifts Δ_T and Δ_GGG equally, so n₃ = Δ_T − Δ_GGG (+ ghost terms) is unchanged.
    - This is also visible in the KS − L difference, which is a single F̄² term (L's own text).

## Required revisions

1. **Note l.113, sign of the a₃[C₂S₂] finite constant.** The TeX prints −(81188ξ − 57024ξζ₃ + 8640ζ₃ − 17635)/30240. Both the worker's `analysis.out` and refL8 give +(81188ξ − 57024ξζ₃ + 8640ζ₃ − 17635)/30240, i.e. +20297ξ/7560 + (2/7 − 66ξ/35)ζ₃ − 3527/6048. Fix the sign.
2. **State the evidence split explicitly.** At general ξ, every C₂S₂ entry is now two-code (refL8): GG T, N, Ḡ□̂Ḡ, GGG poles, Δ_GGG, n₃. Every C_AS₂ entry with ξ ≠ 1 is still single-code: the five evanescent GG poles, the GGG poles, Δ_GGG and n₃. Replace the blanket "general-ξ values are SINGLE-CODE" accordingly.
3. **Add the C₂S₂ ST identity to the validation section.** The linear identity F_B2 = T, 2F_A − F_B1 + F_C = T + N in the C₂S₂ colour is a direct, non-circular test of n₃ at general ξ. In the worker's code it is a two-line check. It addresses the worker's own weak point 3 (n₃ as a one-function fit) in that colour.
   - The analogous C_AS₂ test needs the ghost dressing functions G and H at one loop. That would turn the C_AS₂ n₃ from a fit into a test, and the worker should either do it or say plainly that n₃[C_AS₂] at ξ ≠ 1 is a fit.
4. **Correct the "all ten S₂ evanescent entries" wording.** In the summary it means 6 non-zero entries plus 4 C₂S₂ zeros. Say so, as l.86 does, since KS lists only the six non-zero entries.
5. **Rephrase the BM-convention caveat (weak point 6).** It stays open, but the fermion finite counterterm (5+ξ)/6 is now independently re-derived, from the one-loop vertex − self-energy mismatch.

## Index status

- **E8 update (GG evanescent at general ξ):**
  - C₂S₂ (Ḡ□̂Ḡ pole, and the zeros of the four hatted structures): CONFIRMED, two-code (L8 + refL8).
  - C_AS₂ five structures: SINGLE-CODE at ξ ≠ 1, literature-checked at ξ = 1 (KS 4.2).
- **E10/E12:** add "C₂S₂ T, N, Δ_T, N_fin reproduced by calc/trackL8 and calc/refL8". The status is unchanged (already two-code).
- **New E21 (GGG at (p,−p,0), general ξ):** accept, with this split:
  - C₂S₂: two-code, plus the direct ST determination of n₃ (refL8). Values: n₃^long = −(2ξ+13)/108, n₃^KS = (37ξ+101)/432, Δ_GGG = (99−53ξ)/144, BMHV pole (ξ+1)/(6ε).
  - C_AS₂: SINGLE-CODE at ξ ≠ 1, literature-checked at ξ = 1 (KS 4.10, 4.19; L). Its n₃ depends on E12 and on the conversion formula.
  - Status: "C₂S₂ refereed (refL8); C_AS₂ refL8 UNVERIFIED".
- **J5/J9:** the proposed wording is fine, with two additions:
  - add "second code for C_AS₂ GG-evanescent and GGG at ξ ≠ 1" to the missing list;
  - keep "GGGG not needed for the two-point + c̄Gc route" as [C].
- **E13:** the λF̄² invariance of n₃ is acceptable as [C/P-level argument].

## Files

- **Code:** `calc/refL8/`
  - `moments.py`, `moments_w_check.py`, `colour.py`, `gen.py`, `run.py`, `run_eta.py`, `analysis.py`, `run_all.sh`
  - `.gitignore` covers `fw/` and `__pycache__/`
- **Outputs:** `calc/refL8/`
  - `analysis.out` (51/51 PASS), `run.out`, `run_eta.out`, `moments.out`, `moments_w_check.out`
  - `results.pkl`, `results_eta.pkl`
- No worker file was edited, nothing was committed, and no process of mine is left running.

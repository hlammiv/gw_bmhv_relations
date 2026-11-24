# Referee report: J5n, non-abelian three-loop β in BMHV vs NDR, S2² colours (trackJ5_nonabelian.tex, calc/trackJ5n)

Referee code: `calc/refJ5n/`. Nothing is imported from `calc/trackJ5n`. The worker's `analysis.out` and `res3_*.pkl` are read only as data, for comparison.

## What I recomputed

1. **Tier 1, own RG analysis of the worker's tables** (`rg_tables.py`, `rgformula.py`).
   - Own extraction of γ's and b's from the worker's renormalized T, G̃, V.
   - Own fit of the conversion a_N = a e^{2z_g}, ξ_N = ξ e^{z_T}, with field factors.
   - Own derivation, with sympy, of the two-coupling formula for b2B − b2N.
2. **Tier 2, independent recomputation of the complete C_A S2² colour.** Both schemes, symbolic ξ, all three functions (T, G̃, V), with all one- and two-loop C_A S2 lower orders needed for the RG.
   - Own Euclidean Feynman rules. These are calibrated against nothing from the worker; every one-loop function reproduces the table.
   - Own graph enumeration and own SU(3)-numerical colour factors. The vertex factors are κ_V = −C_A/2 for both one-loop ghost-vertex topologies and for the triangle–ghost graph.
   - Different method from the worker: every fermion bubble is an explicit fermion loop (genuine three-loop Forcer integrals). There is no analytic dressing, no compact dressed-line tensor, no `ex` insertion and no Forcer patch; stock Forcer is used throughout.
   - Own BMHV algebra:
     - Barred traces with free indices; the trace metric becomes `dbar`.
     - Contraction rules push the bar through every d-dimensional gauge object.
     - b_i·b_j = l_i·l_j − h_ij.
   - Own hat-moment table (`hm.py`): averages over a rank-(d−4) projector in d−1 dimensions, by matching on matchings. Checked against the exact Pochhammer formula for (k̂²)^n.
   - BM's one-loop S2 counterterms were taken from 2004.14398 itself: eqs. SingularCT1Loop and FiniteCT1Loop, i.e. −(2/3ε)S̄ − (1/3ε)½Ḡ∂̂²Ḡ + (S2/6)(5S_GG + S_GGG − ∫G∂²G).
   - Inputs taken from the index:
     - K[C_AS2] (E11).
     - The two-loop C_AS2 vertex counterterm. I treated this one as unknown and fixed it by three-loop locality.
   - One-loop analytic engine (`eng1.py`, Γ-functions with exact dressed lines). It was used for the one-loop ghost loop and to cross-check the FORM engine at one and two loops.

Compute: about 15 min single core locally under the shared lock, nice 19, below 2 GB. Lenore jobs were submitted but removed before they started: one had a bug, and the local runs finished first. Nothing is left running.

## Results (own numbers)

**Per-class bare sums, three loops, C_A S2² + C2 S2² (`compare_classes.out`).** Classes A, B, C, D, E, F of T, A of G̃, and A, B, D of V all equal the worker's, exactly as functions of ξ, L and ε, in both schemes. The only difference is the worker's overall normalization i for the gluon function (PT = i·T).
- This includes:
  - the two-triangle graph F;
  - the box and triangle skeletons D, including the C2 parts;
  - the BMHV hat-moment-heavy class A with two explicit bubbles.
- The two-loop pieces (box, triangle–3g, triangle–ghost, 3s, A2/B2 dressings) also agree exactly.

**Two-loop C_AS2 vertex counterterm from three-loop locality (new check).** Demanding that the non-local poles of T⁽³⁾[C_AS2²] cancel fixes it:
- BMHV: λ2 = −1/(4ε²) − (33ξ² − 241ξ − 1072)/(1440ε). This is exactly minus the L7 pole the worker used (E20, single-code until now).
- NDR: λ2 = −1/(4ε²) + 5/(24ε), equal to the worker's NDR input.

**Renormalized functions (`assemble.out`).**
- In both schemes the non-local poles cancel at every order (1, 2, 3) for T, G̃ and V.
- The local three-loop poles equal the note's table. For example, T BMHV is −1/(9ε³) − (18ξ³ + 331ξ² − 833ξ − 9203)/(9720ε²) + (40698ξ³ − 11119ξ² + 248527ξ − 7996068)/(4082400ε). V BMHV is ∝ ξ, and V NDR has no pole.
- Every renormalized function equals the worker's `analysis.out` entry. This covers T, G̃ and V at order 1 (C_A, S2), order 2 (C_AS2) and order 3 (C_AS2²), in both schemes: 24/24 EQUAL.

**RG from my own functions (`rg_own.out`).**
- b2B[C_AS2²] = 7723/2592 and b2N[C_AS2²] = 79/54 at every ξ, with all higher-log consistency checks passing.
- Without the β_ξ∂_ξ term:
  - b2 becomes (3360ξ² + 2929ξ + 7723)/2592 in BMHV and (40ξ² + 40ξ + 79)/54 in NDR;
  - the higher-log checks fail.
- So the gauge-parameter term is essential in both schemes, and the worker handles it correctly (β_ξ = −ξγ_T, longitudinal part at tree level).

**Conversion (`rg_own.out`).** My own fit to my own functions passes the all-log test. It gives the same constants as the worker:
- z_T⁽³⁾[C_AS2²] = −(1586718ξ³ − 45876826ξ² + 147905251ξ + 5260791765)/1714608000
- z_c⁽³⁾ = −(22298ξ³ + 16219ξ² + 5361ξ + 9712872)/23328000
- z_g⁽³⁾ = −(54989981ξ² − 483805274ξ − 13377167898)/6858432000
- z_g⁽²⁾[C_AS2] = −(431ξ + 3269)/3456, and the S2² entries are −25/72 and 25/144.

**RG formula.** My derivation gives b2B − b2N = 2b0c1² − 2b0c2(ξ) + 2b1c1 − γ_T⁽¹⁾ξ∂_ξc2, with γ_T⁽¹⁾ = 2γ_G⁽¹⁾.
- C_AS2²: 3931/2592. C2S2²: 835/648. These are the same numbers as the worker's.
- C_A²S2: (1293ξ² + 3879ξ + 71918)/10368 with only the S2 parts of b1. Adding b1's 34/3 C_A² part gives the worker's −26002 constant. Consistent.

**K[C_AS2] sensitivity (`rg_own_K0.out`, `assemble_K0.py`).** Setting K → 0 gives:
- b2B[C_AS2²] = (519ξ² + 712ξ + 176844)/64800 = 7723/2592 − (4/3)K. This is ξ-dependent.
- The conversion log test fails, with residual L·(−519ξ² − 712ξ + 16231)/64800 in T⁽³⁾.

So K enters the L¹ term of T⁽³⁾ and hence b2. Both the ξ-independence of b2 and its equality with the prediction test E11's K[C_AS2], including its ξ dependence. The note says the opposite (see revision 1).

**Tier 1 on the worker's tables (`rg_tables.out`).** I reproduce b2[C2S2²] = 1627/648 (BMHV) and 11/9 (NDR), and all conversion constants including z_g⁽³⁾[C2S2²] = −z_T⁽³⁾/2. This rests on the worker's C2S2² functions. I did not renormalize C2S2² myself, because the two-loop C2S2 kinetic and vertex poles and the BM-convention K[C2S2] in class G were not recomputed. Their class D and F inputs do agree with mine.

**KS-convention values.** The arithmetic checks: δb2 = (4/3)δA, with δz_g = −½N_fin. This gives +73/1620 for C_AS2² and −17/72 for C2S2², i.e. 737/324. These are derived from the formula, not computed.

## Verdicts

| Claim | Verdict |
|---|---|
| b2B[C_AS2²] = 7723/2592, b2N[C_AS2²] = 79/54, every ξ | CONFIRMED (independent second code) |
| b2B[C2S2²] = 1627/648, b2N = 11/9 | CONFIRMED by the RG formula and tier-1 re-analysis; the C2S2² functions themselves are UNVERIFIED by a second code (classes D and F agree; class G C2S2 and the renormalized T[C2S2²] are single-code; the abelian E15 limit is the existing independent check) |
| b2B − b2N equals the RG prediction from z_g⁽²⁾(ξ); ξ-dependence of z_g⁽²⁾[C_AS2] cancels | CONFIRMED (own formula, own functions) |
| Correct β_ξ∂_ξ handling | CONFIRMED (dropping it makes b2 ξ-dependent in both schemes and breaks the higher-log checks) |
| All L-dependence predicted by NDR + finite conversion (C_AS2²); new z⁽³⁾ | CONFIRMED (own fit on own functions) |
| Same for C2S2²; z_g⁽³⁾[C2S2²] = −z_T⁽³⁾/2 | CONFIRMED on the worker's functions only |
| Non-local poles cancel; three-loop pole table; V poles ∝ ξ; NDR V pole-free (C_AS2²) | CONFIRMED |
| Graph list complete (S2² colours; GGGG and two-loop C_AS2 gauge counterterms not needed) | CONFIRMED (independent enumeration, same list; class-by-class equality plus locality) |
| Dressing validation, compact tensor, Forcer patch | Not needed for the result: my explicit-loop code uses none of them and agrees exactly |
| "K only shifts constants of T; the log test does not check it" (weak point 2) | REFUTED: K enters L¹ and b2, giving δb2 = −(4/3)K; it is tested |
| ψ̄Gψ C_AS2 vertex pole (L7) "taken from earlier work" | Now independently reproduced by three-loop locality (η⁰, γ^μ part) |
| KS-convention b2B values | Arithmetic CONFIRMED; convention input [C], as stated |
| Cost estimate for the ξ(ξ+3) term | UNVERIFIED (estimate; plausible) |

## Required revisions

1. **Weak point 2 and the J5n report.** Replace "K only shifts constants of T, so the log test does not check it" with the correct statement. The kinetic finite counterterm inserted in the fermion bubble gives −(2/3)K per line times (1/ε − L + …). K therefore enters the L¹ coefficient of T⁽³⁾ and b2B (δb2 = −(4/3)K). Both the ξ-independence of b2B[C_AS2²] and the conversion log test check E11's K[C_AS2] at all ξ. This strengthens the result. Also fix "(it multiplies a pole-free combination)" in Sec. 4 of the note.
2. **Change the status.** The C_AS2² colour is now two-code, by the referee recomputation in `calc/refJ5n`: explicit fermion loops, own hat moments, stock Forcer. Update the "SINGLE-CODE throughout" line and Weak point 1. Keep SINGLE-CODE for the C2S2² renormalized functions and for class G in C2S2.
3. **Inputs paragraph (Sec. 3, class G).** Add that three-loop locality alone fixes the two-loop C_AS2 vertex counterterm, and that it equals the L7 value. That pole is therefore tested beyond "no non-local poles appeared".
4. **Notation.** State explicitly that the formula's γ_G⁽¹⁾ is half of γ_T⁽¹⁾ (the note's γ_T = μ d ln Z/dμ). A reader comparing Sec. 2 with the RG paragraph otherwise meets two normalizations.
5. **Minor.** The note's table has the C2S2² BMHV single pole (6317ξ² − 2014ξ − 176653)/(291600ε), while E15 has (6317ξ² − 2014ξ − 14653)/(291600ε). Add one sentence saying this difference comes from the BM vs Papers I/II one-loop set. I did not recompute either value.

## Proposed index status

- **New E22 (J5n).**
  - C_AS2² colour:
    - b2B = 7723/2592, b2N = 79/54, every ξ, equal to the RG prediction;
    - all logs predicted by the conversion;
    - z⁽³⁾ values;
    - locality and the pole table.
    - Status **ESTABLISHED** (two codes: calc/trackJ5n and calc/refJ5n). Shared: Forcer, BM's one-loop counterterm set, E11 K[C_AS2]; K and the L7 vertex pole are now tested by this computation.
  - C2S2² colour: b2B = 1627/648 (BM set), conversion and z⁽³⁾[C2S2²]. Status **SINGLE-CODE** for the functions (classes D and F two-code; RG algebra two-code; abelian limit via E15).
  - R: derivation/trackH/referee_report_J5_nonabelian.md (calc/refJ5n).
- **J5:** as the worker proposes ("S2² colours done (E22); ξ(ξ+3) term in C_A²S2, C2C_AS2 open; …"), with E22's C_AS2² part two-code.
- **E11:** add "K[C_AS2](ξ) tested at three loops: ξ-independence of b2B[C_AS2²] and the conversion log test require it, δb2 = −(4/3)K (E22)".
- **E20:** add "ψ̄Gψ C_AS2 two-loop pole (η⁰, γ^μ part) reproduced independently from three-loop locality (refJ5n)". This part becomes two-code.
- **E12:** add "the S2² entries −25/72 and 25/144 are required and sufficient for the E22 conversion" (CONFIRMED).
- **E13:** add the confinement of ξ(ξ+3) to C_A²S2 and C2C_AS2 (algebra CONFIRMED), and the computed cancellation in C_AS2² (ESTABLISHED).
- **E15:** add the cross-reference to E22 and the note on the one-loop set dependence (1627/648 with BM's set; arithmetic CONFIRMED).

## Files

`calc/refJ5n/`:
- engines: `eng1.py`, `graphs1.py`, `engF.py`, `graphsF.py`, `hm.py`, `colour.py`
- runs: `run2.py`, `run2b.py`, `run3.py`
- analysis: `assemble.py`, `assemble_K0.py`, `rg_tables.py`, `rg_own.py`, `rg_own_K0.py`, `rgformula.py`, `compare_classes.py`
- driver and support: `run_all.sh`, `lenore_submit.sh`, `form_hdr_ws.txt` (the small header with WorkSpace 40M; 10M overflows in BMHV)
- outputs: `*.out`, `R_own*.pkl`, `res2.pkl`, `res3_*.pkl`

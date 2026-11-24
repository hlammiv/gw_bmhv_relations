# Referee report: SC6 (second code for the E8 GG3 and E21 C_A S_2 gauge-sector entries)

Worker note: derivation/trackSC2/secondcodes_batch5.tex. Worker code: calc/trackSC6. Referee code: calc/refSC6 (own code; nothing imported from calc/trackSC6, calc/trackL8 or calc/refL8; only FORM, Forcer and calc/trackM4/form_hdr.txt are shared).

## What the referee did

1. **Third code for the E8 GG S_2 entries.** I wrote a new computation of the two-loop BMHV gluon two-point function in the S_2 colours.
   - Graphs: the 6 non-scaleless two-loop graphs and the 7 one-loop counterterm graphs, written out by hand with explicit momenta, weights and colour factors. The G4 colour factor −(i/2)C_A S_2 was checked numerically for SU(2), SU(3) and SU(4).
   - Feynman rules: Peskin conventions.
   - BMHV trace: a d-dimensional `tracen` with all indices open, with the metric then read as ḡ. This is a different implementation from the worker's 4-dim Gb(a4,x) tensor.
   - Kinematics: Taylor expansion in p̂ at Forcer momentum p̄. This is the same method as the worker; each line is expanded to δ⁴.
   - Hat moments: matched against the Wishart moment-generating function, E[H^α|G] from Δ^{-(n-m)/2} ∂^α Δ^{-m/2} = Σ c ∂^β Δ^{-n/2}, plus an O(m) average for U = k̂·p̂.
     - This is mathematically the same idea as the L5/L8 Wishart table, but implemented independently. It differs from the worker's Fischer-duality table.
     - Monte-Carlo test: 10 entries at (n,m) = (7,4), max |pull| 1.2 (calc/refSC6/moments.out).
   - Counterterms: taken directly from the BM 2004.14398 source, eqs. (SingularCT1Loop_NoScalarContrib) and (FiniteCT1Loop).
   - Output: calc/refSC6/ana.out, **41 PASS, 0 FAIL**.
2. **Independence audit** of calc/trackSC6 against calc/trackL8 and calc/refL8 (see below).
3. **Worker's GGG/n₃ chain.** I re-ran the worker's analysis.py from their cached pickles; the output is byte-identical to analysis.out. I also redid the n₃ arithmetic by hand. **I did not recompute GGG with my own code.**

## Referee numbers (calc/refSC6/ana.out), general ξ, symbolic

One loop:
- NDR bubble T = 2S₂/(3ε) − (2/3)L S₂ + 10/9 S₂, N = 0.
- BMHV bubble: the only pole is S₂/(3ε), in a3. The bubble alone has N = −S₂/3.
- With BM's GG counterterm, BMHV − NDR: T = 5/6 S₂, N = 0, and the a3 pole cancels.

Two loops (BMHV, two-loop graphs + one-loop counterterm graphs):

| entry | referee pole (C_A S₂) | equals SC6 / L8 |
|---|---|---|
| T (η⁰) | −(2ξ+3)/(6ε²) + (3ξ²−ξ+90)/(72ε) | yes |
| N (η⁰) | (4ξ+13)/(36ε); N_fin = −(73+67ξ)/1080 | yes (E10) |
| a3 Ḡ□̂Ḡ | −(31ξ+95)/(144ε²) + (360ξ²−3787ξ+4717)/(8640ε) | yes |
| a4 Ĝ□̄Ĝ | −(4ξ²−9ξ+109)/(144ε²) + (620ξ²+549ξ+15311)/(8640ε) | yes |
| a5 Ĝ□̂Ĝ | −(ξ²−2ξ−10)/(36ε²) + (155ξ²+218ξ−1958)/(2160ε) | yes |
| a6 Ĝ∂̂∂̂Ĝ | −(ξ−5)(ξ+2)/(36ε²) + (155ξ²+159ξ−1874)/(2160ε) | yes |
| a7 Ḡ∂̄∂̂Ĝ | −(ξ²+44)/(72ε²) + (49ξ²−99ξ+1163)/(864ε) | yes |

C₂S₂ entries:
- T pole: 2(ξ+2)/(9ε).
- N: pole 0, N_fin = (17+5ξ)/48.
- a3 pole: ξ/(6ε²) + (26ξ−43)/(72ε).
- a4..a7 are zero identically, poles and finite parts.

Structural checks:
- All poles are L-free.
- The non-local probe c_{p̄p̄} at O(η) is pole-free.
- c_{p̄p̂} = c_{p̂p̄}.

Finite parts: the finite O(p̂²) parts (L², L, ζ₃) of a3[C₂S₂] and a3..a7[C_AS₂] equal calc/trackL8/analysis.out after the conversion to a fixed-p² expansion (a3 → a3 − ∂_L a1, a5 → a5 − ∂_L a4). My fixed-p̄² finite parts also equal the SC6 values. For example, a4[C_AS₂] has L² coefficient (4ξ²−9ξ+109)/144, L coefficient −(100ξ³+400ξ²−1391ξ+18891)/4320, and constant (32000ξ³+39100ξ²−362731ξ+3704831)/518400.

So the E8 GG3 table is now reproduced by three codes: L8 (exact frame, Wishart), SC6 (bead-cycle generator, Fischer duality) and refSC6 (hand-written graphs, Wishart MGF matching).

## Independence audit

- **Imports and reads.** No module or data file of calc/trackL8, calc/refL8 or calc/trackSC4 is imported or read by calc/trackSC6. feyn.py reads only calc/trackM4/form_hdr.txt. L8 numbers appear only as typed-in comparison targets in analysis.py and count.py. The typed-in finite parts agree with calc/trackL8/analysis.out section (c); I checked them myself.
- **Copied code.** The only verbatim overlap with calc/trackL8/gen.py is about 24 boilerplate lines (FORM subprocess call, the `cs()` formatter, the `.res` parser). The physics code differs:
  - graph generation: bead cycles vs Wick pairings;
  - BMHV algebra: SC6's `Gb(a4,x)` does not occur in L8;
  - kinematics: Taylor at p̄ vs L8's exact frame with √(η(1−η));
  - hat moments: Fischer duality vs Wishart.
  - The overwritten 2026-11-21 files in old_attempt_20261121/ are not referenced by the current code.
- **Shared physics input.** BM's one-loop counterterms are shared. I checked every coefficient the worker uses against the BM source:
  - singular: −(2/3ε)S̄_GG,GGG,GGGG; −(S₂/3ε)∫½Ḡ∂̂²Ḡ; −ξC₂/ε for ψ̄ψ and ψ̄Gψ; −(3+ξ)/4 C_A/ε for ψ̄Gψ;
  - finite: (S₂/6)(5S̄_GG + S̄_GGG − ∫G∂²G) → Gs (−5/6 T̄ + 1/3 ḡ q̄²) and V3s +1/6; (5+ξ)/6 C₂ kinetic; quartic (1/12)Tr_R[T^aT^bT^cT^d] G^a·G^b G^c·G^d → i/12 Σ_σ Tr[σ] ḡḡ. This last form is correct because BM's (T_R)^{abcd} is the unsymmetrized trace, BM's line 3022.
  - BM vs SW: every code uses the BM convention. The SW (2312.11291) finite gluon counterterm would change finite S₂ constants (E10, E20), not the singular a3..a7 poles. Δ_GGG, Δ_T and n₃ are BM-convention numbers.
- **Not independent.** FORM/Forcer and the MSbar normalization, the a1..a7 basis, the BM counterterms, and E12's z_g + ½z_G (an input to n₃). The Taylor-in-p̂ method is shared between SC6 and refSC6, but L8's exact frame is not, so the expansion-point argument is tested by SC6 vs L8.

## Verdicts

1. **E8 GG3, C_AS₂ evanescent poles a3..a7 at general ξ, plus C₂S₂ a3 pole and zeros: CONFIRMED.** Recomputed by the referee (third code), identical in ξ, finite parts included.
2. **E8/E10 at p̂ = 0 (BMHV T and N poles, N_fin, both colours): CONFIRMED.** Recomputed. **Δ_T: UNVERIFIED by the referee**: I did not run NDR at two loops. It is already ESTABLISHED in E12/E10.
3. **SC6 graph census and generator: CONFIRMED** for GG. My hand enumeration gives the same 6 + 7 non-scaleless graphs and weights. The GGG census was not independently counted.
4. **E21 GGG poles (BMHV, NDR, both colours) and Δ_GGG[C_AS₂] = (673+9282ξ−900ξ²)/17280: CONFIRMED as two-code agreement (SC6 = L8), not recomputed by the referee.**
   - The worker's output is reproducible from their pickles.
   - The SC6 machinery (rules, counterterm transcription, BMHV algebra, colour code) has now been validated by a third code on GG.
   - The quartic counterterm, which enters only GGG, was validated by the worker's locality failure and fix and by my check of its normalization against BM.
5. **n₃^long[C_AS₂] = (5392−1327ξ)/17280 and n₃^KS[C_AS₂] = (4224−2399ξ)/17280: arithmetic CONFIRMED, content CONDITIONAL.**
   - My arithmetic: n₃^long = (z_g + ½z_G) + z_G^long − Δ_GGG with z_G^long = Δ_T = (747+337ξ−30ξ²)/864.
   - At ξ ≠ 1, n₃[C_AS₂] is fixed entirely by the conversion formula and three inputs: E12's z_g + ½z_G = Δ_c̄Gc − Δ_c̄c (two-code: trackL3, refL3, trackL5), Δ_T (two-code), and Δ_GGG (now two-code).
   - No identity tests it at ξ ≠ 1. The only tests are KS (4.19) at ξ = 1 and the C₂S₂ analogue, which the linear ST identity fixes directly. So the answer to the attack question is yes: n₃[C_AS₂] at ξ ≠ 1 is a determination built on E12, not a test.
   - The cancellation of ξ² in n₃ (−5/288 − 5/144 + 5/96 = 0) is an unexplained observation, not a prediction. The worker counts it as a PASS check.
6. **E20 C_AS₂ breaking pole: UNVERIFIED** (not attempted by the worker either).

No claim is REFUTED.

## Required revisions (worker note secondcodes_batch5.tex)

1. Line 32 says "the finite O(p̂²) parts are not compared", which contradicts line 49 and analysis.out (they are compared, and agree). Delete or correct it.
2. Line 15 says WorkSpace was raised to 50M and MaxTermSize to 600K. The code (feyn.py) raises WorkSpace to 20M only and leaves MaxTermSize at 300K, matching the report. Make the note match the code.
3. Throughout (lines 15, 29, 37, 38, 49, 59, 67, 68), "the worker" means Track L8, but the note is itself the worker's. Replace it with "Track L8" (calc/trackL8).
4. Line 32: the Taylor formula is written to δ². That is enough because every projection needs at most λ² beyond its explicit p̂'s, but the note's "truncated at λ⁴" reads as if δ³ and δ⁴ terms were kept. Add one sentence explaining why δ² suffices.
5. Relabel "n₃ linear in ξ (ξ² cancels)" in analysis.py/analysis.out and in the note as an observation, not a check. No identity predicts it.
6. In "What is computed": state that n₃[C_AS₂] at ξ ≠ 1 is not tested by any identity. It is fixed by E12's z_g + ½z_G (two-code: Δ_c̄Gc − Δ_c̄c from trackL3/refL3/trackL5), Δ_T and Δ_GGG through the conversion formula, which is tested only in C₂S₂ (linear ST) and at ξ = 1 (KS).
7. Cite calc/refSC6 (third code for the GG entries) in the summary table.

## Index status (proposed; not applied)

- **E8 (GG3 update):** C_AS₂ GG evanescent singular counterterms a3..a7 at general ξ → **ESTABLISHED (three codes: calc/trackL8, calc/trackSC6, calc/refSC6)**, including the finite O(p̂²) parts. C₂S₂ a3 and the four zeros: three codes.
- **E21:**
  - GGG poles (both colours, both schemes) and Δ_GGG[C_AS₂] → **ESTABLISHED (two codes: trackL8, trackSC6)**.
  - n₃^long, n₃^KS [C_AS₂] at ξ ≠ 1 → **ESTABLISHED as arithmetic from two-code inputs; ST content at ξ ≠ 1 ARGUED/[C]** (depends on E12 z_g + ½z_G and the conversion formula; tested only at ξ = 1 by KS and by the C₂S₂ analogue).
  - NDR Z₁/Z₃ = Z̃₁/Z̃₃: still SINGLE-CODE (L8).
- **J5, J9:** remove "a second code for the C_AS₂ GG-evanescent and GGG entries". Keep "second code for the C_AS₂ breaking pole (E20)", the GGG evanescent counterterms, the ghost–gluon/ρ-vertex evanescent counterterms, and "an ST test of n₃[C_AS₂] at ξ ≠ 1 (two-loop ghost functions)".
- References: N: derivation/trackSC2/secondcodes_batch5.tex. C: calc/trackSC6 (analysis.out 77 pass), calc/refSC6 (ana.out 41 pass). R: derivation/trackSC2/referee_report_secondcodes_batch5.md.

## Referee files

calc/refSC6/:
- moments.py → moments.h, moments.pkl, moments.out (MC check)
- gg.py (graphs, rules, FORM/Forcer)
- ana.py → ana.out, ref_results.pkl
- run_all.sh
- run_bm.out
- fw/ (FORM scratch and per-graph caches; git-ignored)

All runs were single-thread, niced, under the shared lock and below 2 GB. Total CPU was about 6 min. No processes are left running.

# Referee report: J13b (penguin insertions beyond one loop, HV vs NDR)

Worker note: `derivation/trackK/trackJ13b_penguins.tex`; worker code: `calc/trackJ13b/`.
Referee code: `calc/refJ13b/` (own code; no worker module and no `calc/refM3b/barmom.py` imported). It has three parts:
- `gen.py`/`main.py`: diagrams, FORM tracen + Forcer.
- `barw.py`: bar moments from Wishart generating functions, a different method from the worker's Wick moments.
- `lit_check.py`: literature relations. It reads BJLW's Table 5 and App. A directly from the TeX source, so it does not use the worker's transcription.

Outputs: `calc/refJ13b/main.out`, `calc/refJ13b/lit_check.out`. The heavy run was done under the shared flock (about 20 min, under 400 MB).

## What is independent

These choices differ from the worker's code:
- Own momentum routing and own Forcer topologies.
- Own orientation labels (my A = worker B).
- Own O(p_s) projector set: R4 = γ^αγ^ρq̸ − q̸γ^ργ^α, with Gram entry −48 where the worker has +48.
- On the s side, γ5 sits at the operator P_L instead of the projector P_R.
- Own derivation of the counterterm signs from the large-l limit of each subgraph.
- Own bar moments.

These are shared with the worker:
- The ε-tensor representation of BMHV γ5.
- Forcer.
- The τ convention of trackK2.

### A bug in my first run, and why it matters
My first run had an off-by-one error in the denominator power of the p_s-derivative terms. It produced
- O(p_s) double poles,
- a nonzero S5 pole,
- x(2) = 13/6.

Those are exactly the failures the worker's locality and RG checks are designed to catch. After the fix, every per-diagram number agrees with the worker to the last rational. The checks are therefore sensitive.

## Verdicts

| # | Claim | Verdict | Referee numbers |
|---|---|---|---|
| L1 | BJLW Eq. (2.12) holds on all 36 entries of the Q1..Q6 block (symbolic N, f), with Δr from Eqs. (3.8), (3.9), (3.13) and Δr = r_HV − r_NDR (Eq. 3.7a) | CONFIRMED | Residual matrix = 0, from TeX-parsed Table 5 and γ0. The wrong-sign control is nonzero. |
| L2 | Eqs. (5.9), (5.10) follow from (5.7) with Δ̃r_NDR = −P/3 in row 2 (Eq. 3.16) | CONFIRMED | Row 1 gives 2P; row 2 minus Eq. (5.10) = 0. |
| L3 | Q1 row of Table 5 = xP + 6C_F(1,0,−1,0); x_HV = 1, x_NDR = −7/3, y identical | CONFIRMED | y = 3(N²−1)/N in both schemes. |
| L4 | GH NLO and NNLO change-of-scheme formulas | CONFIRMED | The quotation of GH l.1458–1478 is exact. Both formulas are re-derived from Z0 = F Za with γ = −(dZ)Z⁻¹, using random matrices. |
| L5 | Ciuchini eq. fpfp: F_P^HV = 1 + 5ε/3, F_P^NDR = 1 + 2ε/3 | CONFIRMED (source and computation) | Text l.1579–1580. Recomputed: HV 2/3·(1/ε + 5/3), NDR 2/3·(1/ε + 2/3), NDR/HV = 1 − ε + O(ε³). |
| L6 | hep-ph/9304257 is Ciuchini–Franco–Martinelli–Reina, not BJL | CONFIRMED | TeX header and title. BJL in the old index line is a separate preprint (Ciuchini ref. `bjl`). |
| L7 | No two-loop finite Δr^(2) for penguins in BJLW, Ciuchini or GH | CONFIRMED for these three papers (not an exhaustive search) | See revision 2: GH do compute two-loop HV matrix elements of trace-evanescent insertions as a cross-check (l.2228–2249), but publish no HV Δr^(2). |
| L8 | "Ciuchini P-type = closed loops, F-type = Fierzed" | UNVERIFIED | Figures are not in the arXiv source. The text says only that P_i and F_i are Fierz-related. |
| C1 | One loop: closed HV = open HV exactly; Δr_{2P} = −1/3; unit = −3p1 = −2i | CONFIRMED | Same numbers: r_HV = −5/9, r_NDR = −2/9. |
| C2 | Completeness of the 4-diagram class (Tr T^a = 0, f^{abb} = 0) | CONFIRMED (argument re-done) | All other two-loop topologies have colour TrT^a, C_F TrT^a or f^{abc}Tr(T^bT^c), and these vanish. |
| C3 | Per-diagram bare p_s = 0 coefficients, O(p_s) coefficients, counterterms | CONFIRMED | Exact agreement for all four diagrams. Example: my (d,B) = worker (d,A): bare A = −29i/18 ε⁻², −707i/108 ε⁻¹, i(−13349 + 174π²)/648. |
| C4 | Furry cancellation, η independence (poles and finite part), transversality, bare/CT double pole = −1/2, double pole = (3/2)p1, E evanescent for penguins | CONFIRMED | All reproduced. |
| C5 | Summed O(p_s) pole only in S4 (V5), = i sA/2 | CONFIRMED | Same. This term carries +1 of x: with p_s = 0 alone (no V5 → V1), x(τ) = (2τ−4)/3, which is 0 at τ = 2. Matching BJLW's x = 1 therefore needs the on-shell projection. That makes it a nontrivial check of the projection. |
| C6 | γ^(1)_HV(τ)(Q̃1)\|_P = (2τ−1)/3·P; = 1·P at τ = 2 (BJLW Table 5 HV); x = 1/3 with the pure d-dim counterterm | CONFIRMED | x = −8b16/3 + 2b4/3 + 1/3, identical to the worker. |
| C7 | τ slope: x(τ) − x(2) = (2/3)(τ − 2) = [δr, γ0] | CONFIRMED | Checked analytically: δr_{Q̃1Q̃2} = τ − 2 times γ0_{Q̃2P} = 2/3. |
| C8 | r^(2)_HV(τ)(Q̃1)\|_P = 49/36 + 3ζ3/2 − 5τ/9; = 1/4 + 3ζ3/2 = 2.05309 at τ = 2 | CONFIRMED (as a number in the stated convention) | Same exact result. Extra analytic check: dr^(2)/dτ = δr_{Q̃1Q̃2}·r^(1)_HV(Q̃2→P) = 1·(−5/9). Unrenormalized d-dim-CT finite part = i(−29 − 54ζ3)/18. For comparison, without the on-shell projection r^(2) = 28/9 − 5τ/9. |
| C9 | "Direct two-loop confirmation of HV Fierz symmetry, which BJLW derived only from Δ̃r_HV = 0" | REFUTED as a novelty claim; the computation stands | Ciuchini et al. computed P- and F-type two-loop penguin diagrams in HV and state that Fierz-related "complete" diagrams give the same poles (l.1186–1189, 1886–1888), including LA parts. BJLW l.1290–1293 also say the closed-loop P^(1) diagrams pose no difficulty in HV. The worker's pole result is an independent re-derivation of a known statement. |
| C10 | "Naive NDR gives x = 0, inconsistent with BJLW's −1/3; explicit demonstration that naive NDR misses this class (new)" | Computation trivially CONFIRMED; novelty REFUTED | Anticommuting γ5 plus cyclicity forces Tr[γ5 γγγγ] = 0, so the class vanishes. BJLW (l.1490–1520, the U_σ ambiguity in diagrams 3, 4) and Ciuchini (l.1238–1251, Schoonschip prescription) already discuss this and fix the ambiguity so that NDR agrees with HV. The −1/3 is a prescription-dependent NDR value. A disagreement with naive NDR is expected, not a finding. |
| C11 | "In traditional-basis NDR the class is ill defined, so the continuum side must be HV or CMM + GH" | Overstated | GH define the traditional-basis NNLO scheme precisely: CMM in NDR, then a basis change with trace-evanescent operators (l.2080–2110). It is a well-defined scheme, not ill-defined. The correct statement is "naive NDR in the traditional basis is not a scheme for this class; use HV, or the GH traditional scheme defined via CMM". |
| C12 | Lattice side (NLO uses only the one-loop penguin with its O(ε) part; RBC-UKQCD practice; GW eye contractions carry the exact anomaly) | UNVERIFIED / argued | Marked [M] for RBC-UKQCD. This is fine as argued material. |

## Required revisions

1. **Novelty.** Restate the two novelty claims in the summary and Sec. 3:
   - (a) The pole result reproduces a statement already in Ciuchini et al. (HV Fierz symmetry of complete P/F penguin diagrams, including LA parts). Call it "independent re-derivation", not "first direct confirmation"; BJLW also note the P^(1) diagrams are tractable in HV.
   - (b) The ambiguity, or vanishing, of this class in NDR is known from BJLW Sec. 5.2 (U_σ, diagrams 3, 4) and Ciuchini Sec. "HV and NDR". Drop "explicit demonstration ... new".
2. **NNLO lattice statement (Sec. 4(ii)).** Replace "in traditional-basis NDR it is ill defined" with "naive NDR is not a scheme for this class; the traditional-basis NNLO scheme of GH is defined through CMM plus trace evanescents (GH l.2080–2110)". Also mention that GH cross-checked their trace-evanescent insertions in HV at two loops but give no HV Δr^(2).
3. **Status of r^(2).**
   - State prominently, not only in the caveats, that r^(2)_HV(τ) is not a scheme constant. It depends on the off-shell point (p_d² = q², p_s → 0) and on applying BJLW's local on-shell rules (V3 → −V1/2, V5 → V1) to non-local finite Taylor coefficients.
   - Without the projection the same calculation gives 28/9 − 5τ/9.
   - Quote both numbers, so that readers do not mistake 1/4 + 3ζ3/2 for a matching coefficient.
4. **Label "on-shell projected".** It is misleading for the finite part, because the kinematics are not on shell (p_d² ≠ 0). Say "p_s = 0 Taylor coefficients, with BJLW's on-shell reduction rules applied".
5. **Ciuchini P/F identification (L8).** Either source "P-type = closed loops" or drop the gloss; the figures are not in the source.
6. **Optional strengthening.** The note can add the analytic τ-slope check of r^(2): dr^(2)/dτ = δr_{Q̃1Q̃2}·r^(1)_HV(Q̃2→P) = −5/9. It also can add the sensitivity statement: the p_s = 0-only projection gives x(2) = 0, so the BJLW match depends on the V5 term.

## Index status

- **G10 Sources line.** Accept the correction "Ciuchini–Franco–Martinelli–Reina hep-ph/9304257", the fpfp sentence and "Δr^(2) not in print in BJLW/CFMR/GH". Add "GH: HV used only as a cross-check of trace-evanescent insertions". Mark the fpfp reproduction as two codes (worker + referee).
- **New G13 (two-loop closed-loop penguin, HV).**
  - Status: **ESTABLISHED (two codes: calc/trackJ13b, calc/refJ13b), KNOWN for the pole** (BJLW Table 5 HV Q1 row; HV Fierz symmetry of complete penguin diagrams: Ciuchini et al. l.1186–1189, 1886–1888).
  - The finite part r^(2)_HV(τ) = 49/36 + 3ζ3/2 − 5τ/9 is **two codes, convention-dependent (off-shell p_s = 0, BJLW on-shell rules applied to finite parts; 28/9 − 5τ/9 without them), not a scheme constant, no NDR partner**.
  - The "naive NDR = 0" remark is KNOWN (BJLW §5.2, CFMR), not new.
  - BJLW Eq. (2.12) on all 36 Q1..Q6 entries and GH NLO/NNLO formulas: two codes (worker + referee TeX-parsed check).
  - R: derivation/trackK/referee_report_J13b_penguins.md (calc/refJ13b).
- **J13 Remaining.** Accept the worker's text. Add "an RI-SMOM-kinematics (two-scale) version is needed before any lattice use of r^(2)".
- **G9 append.** Accept with wording: "NNLO: closed γ5-odd penguin loops require HV or the GH traditional scheme (CMM + trace evanescents); naive NDR is not a scheme for them (G13; known from BJLW §5.2, CFMR)."

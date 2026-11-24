# Referee report: Track K2 leftovers (J10)

Note reviewed: `derivation/trackK/trackK_leftovers.tex`. Code reviewed: `calc/trackK2/` (`k2engine.py`, `k2b_dr.py`, `k2c_rismom.py`, outputs).
Referee code: `calc/refK2/`. It imports nothing from `calc/trackK*` or `calc/refK*`.
- `rk2_bjlw.py` writes `rk2_bjlw_output.txt`.
- `rk2b_split.py` writes `rk2b_split_output.txt`.
- `rk3_smom.py` writes `rk3_smom_output_<grid>.txt`.

New source: `papers/0901.2599_Sturm/` (Sturm et al., fetched from arXiv), with a row added to `papers/index.csv`.

## Verdicts

| Claim | Verdict |
|---|---|
| (1) Cross-line HV structure and τ; τ = 2 blocks = BJLW (3.8), (3.9); SLR via Fierz | **Confirmed independently.** Minor wording issues (below). |
| (1b) Fierz symmetry: HV only at τ = 2; NDR(BMU) in VLL, VLR, not SLL/TLL | VLL/VLR/SLR part is consistent with my BJLW-projection run. SLL/TLL not re-checked: second-code-only claim. |
| (2) Full-momentum RI-(S)MOM: six NLO entries, MOM/SMOM scalar, C_q | **Confirmed** with a different method (4D momentum-space integration). Sturm value now sourced. The σ^(γμ) flag is correct. A second labelling inconsistency in 2411.19861 should be added. |
| (3) 2504.00112: no cross-line terms because cross-line prescriptions are equal | The argument is correct as a necessary condition. One quotation from `shifts.dat` is inaccurate, and the tension with Track K's "4D gluon vertex" finding is not discussed. Revise. |

## 1. BJLW comparison (hep-ph/9211304)

### Conventions, read in `src/9211304.tex`

- **Operator basis (Eq. 2.1, l. 395–412).**
  - Q1 = (s̄_α u_β)(ū_β d_α), colour-crossed, = Õ.
  - Q2 = singlet, = O.
  - Q5 = (s̄d)_{V−A}(q̄q)_{V+A}, singlet.
  - Q6 = crossed.
  - (V±A) = γ_μ(1±γ5).
  - The worker's ordering (Q1,Q2) = (Õ,O) and (Q5,Q6) = (O,Õ) is correct.
- **Definition of r̂.**
  - Eq. (2.14), l. 633: ⟨Q⟩ = [1 + (g²/16π²) r̂]⟨Q^(0)⟩. Rows are the inserted operator (l. 528–531), so the convention is the same as Track K.
  - Eq. (3.7a): Δr̂ = r̂_HV − r̂_NDR, current–current diagrams D1–D3 only.
- **Fierz statement.** l. 846–848: Δr̂ "does not depend on whether Q_i, or their Fierz conjugates Q̃_i, are inserted".
  - Q̃6 = −8(s̄_L q_R)(q̄_R d_L) (Eq. 2.3, l. 463).
  - The SLR block is therefore sourced through the Fierz statement, as the worker says.
- **HV with minimally subtracted currents.** l. 710–716. The 4C_F sits inside the diagonal: at N = 3, 2N − 4/N = 14/3 = 16/3 − 2/3. So the comparison is like for like.
- **Caveat on the 2-loop part.** hep-ph/9512380 (`heffps.tex` l. 451–470) says that the BBL review and "burasetal:92d" use γ^(1) − 2γ_J^(1), i.e. a non-minimal HV. Only BJLW (I) is minimal. The worker cites BJLW (I), which is correct, but the index entry for G7 should say which of the two Munich HV conventions each source uses.

### Independent recomputation (`rk2_bjlw.py`)

Method:
- No τ parameter is used. I applied BJLW's own single-trace projections, Eqs. (4.3), (4.10), (4.11), directly to the d-dimensional Dirac strings of all six one-loop diagrams.
- This was done in both schemes:
  - HV: γ5 = γ1γ2γ3γ4, which commutes with the hat matrices.
  - NDR: γ5 = chirality matrix of the D0-dimensional algebra, which anticommutes with all of them.
- Explicit Euclidean Clifford algebra for D0 = 4, 6, 8, 10, 12. Cubic fit on n = 0..6; n = 8 held out.
- Explicit SU(N) generators for N = 2..6.
- Diagram signs (a: +, same-order cross b, b′: −, reversed c1, c2: +) were rederived from momentum routing. They agree with the worker's.

Projected coefficients c(n) (structure / tree):

| sector | scheme | a (same line) | b, b′ (same order) | c1, c2 (reversed) |
|---|---|---|---|---|
| VLL | HV | 4 + n² | 16 + 2n − n² | 4 + n² |
| VLL | NDR | 4 + 4n + n² | 16 + 2n − n² | 4 + 4n + n² |
| VLR | HV | 4 + n² | 4 + 2n − n² | 16 + n² |
| VLR | NDR | 4 + 4n + n² | 4 − 2n − n² | 16 + 8n + n² |
| SLR | HV | 16 + n² | 4 + 2n − n² | 4 + n² |
| SLR | NDR | 16 + 8n + n² | 4 − 2n − n² | 4 + 4n + n² |

What the table shows:
- **The BW/BJLW projection is τ = 2 in every sector.** In HV the O(n) coefficient is 2 on b and 0 on c. This identifies τ directly from BJLW's own projector rather than by matching Δr.
- **The O(n) term comes from the hat–hat piece alone.** In the split run (`rk2b_split.py`, D0 = 6, 8), the mixed (one hat per line) strings project to exactly 0 even in the single-trace projection. The worker's derivation (§2) therefore holds for this projector as well.
- **BJLW's NDR projections equal BMU/Greek at O(ε) in all three sectors** (n = −2ε):
  - VLL: 16 − 4ε, 4 − 8ε.
  - VLR: 4 + 4ε, 16 − 16ε.
  - SLR: 4(1 + ε), 4(1 − 2ε).
  - These are exactly the `GREEK` entries in `k2engine.py`. The worker *asserted* this pairing; it is now checked.
- **One-loop ADMs.** For N = 2..6, Eqs. (3.2) and (3.3) come out as [[−6/N, 6], [6, −6/N]] and [[6/N, −6], [0, −6(N²−1)/N]]. This checks signs and colour.
- **Δr̂ for N = 2..6** in BJLW order:
  - VLL: [[2N − 4/N, 2], [2, 2N − 4/N]].
  - VLR: [[2N − 8/N, 6], [4, 4N − 8/N]].
  - SLR in (Õ,O) order equals the VLR block in (O,Õ) order (Fierz image). Converted to the worker's (O,Õ) order this is [[4N − 8/N, 4], [6, 2N − 8/N]], which is what the worker has.
  - All three match exactly.

Verdict:
- The "exact" agreement is genuine, not a convention coincidence.
- The non-diagonal entries 6 and 4 test the cross-line part, and the diagonal 2N − 8/N vs 4N − 8/N tests the ordering.
- This makes the VLR/SLR τ = 2 blocks **sourced (BJLW) and two-code**.

Small point for the note: printed literally, BJLW Eq. (4.11) contracts the projector so that the Q̃6 tree vanishes: Tr[(1+γ5)γ_τ(1+γ5)(1−γ5)γ^τ(1−γ5)] = 0. It must be read with the two lines swapped. A one-line remark should be added where the note cites (4.11) as part of the τ = 2 identification.

## 2. RI-(S)MOM (`rk3_smom.py`)

### Method

This is different from the worker's Feynman parametrization:
- Euclidean 4D momentum-space quadrature of N_kin/(q_X² q_Y² k²) − N_ref/(k²+1)³.
- N_ref is the zero-external-momentum numerator.
- The subtraction is integrated analytically in d dimensions. The NDR scheme enters only through the O(ε) coefficients of the reduced strings:
  - same line: (2−d)², ratio c1/c0 = −2 (V), −1 (S);
  - same-order cross: 16 − 4ε;
  - reversed cross: 4 − 8ε.
- The Landau longitudinal part is +s·tree/2.
- Both Wick contractions, explicit SU(3), and the projectors of 2411.19861 Eqs. (eq:proj), (eq:proj2), normalized to the tree.
- Overall sign is fixed by the vector-vertex pole. The scalar MOM result 4C_F is an independent check of normalization.

### Results, grid (16,16,16,6)

Quadrature error is about 1e-3 to 4e-3. The (32,32,32,6) grid was run for the bilinears only (`rk3_smom_output_32_32_32_6_partial.txt`): scalar MOM 5.333335, scalar SMOM 0.645656, vector SMOM γ_μ −1.333294, q̸ −0.000027, so the method converges. I stopped it before the four-quark part because it would have taken longer than an hour. The B_K numbers below are therefore checks at the 1e-3 level only.

| quantity | referee | worker / literature |
|---|---|---|
| scalar vertex, MOM, Landau | 5.33336 | 4C_F = 5.33333 |
| scalar vertex, SMOM | 0.6499 | C_F(4 − 3C0/2) = 0.645519 |
| vector vertex, SMOM, γ_μ proj. | −1.3318 | −C_F |
| vector vertex, SMOM, q̸ proj. | −0.0017 | 0 |
| vector vertex, MOM, γ_μ proj. | 0.00007 | 0 |
| B_K MOM, γ_μ (λ1) | 0.87869 | 8 ln2 − 14/3 = 0.878511 |
| B_K SMOM, γ_μ | −2.4511 | 8 ln2 − 8 = −2.454823 |
| B_K SMOM, q̸ | −0.4558 | 8 ln2 − 6 = −0.454823 |

The NDR scheme constant (the analytic part) is −14/3 here, not the worker's −6. That is expected: my split puts the C_F-type 1/d×(ε/2) pieces and the Landau part into the analytic term. Only the sums are comparable.

### Literature

The Sturm value, which the note tags \tagM, is now sourced from `papers/0901.2599_Sturm/src/RenConst_v2.tex`:
- **C_m.** l. 931, Eq. (Csrim): C_m^{RI/SMOM} = 1 − a_s C_F(4 + ξ − (3+ξ)C0/2). At ξ = 0 this is 1 − 0.645519 a_s. C0 is defined at l. 920.
- **Numerical C_P.** l. 999, Eq. (num): C_P = 1 + a_s C_F·0.4841391.
- **C_q, q̸ scheme.** l. 873: C_q^{RI/SMOM} = 1 − a_s C_F ξ, which is 1 in Landau gauge.
- **C_q, γ_μ scheme.** l. 1377: C_q^{RI/SMOM_γμ} = 1 − a_s C_F[−1 + ξ(…)/2], i.e. **1 + C_F a_s in Landau gauge**. This is the vertex-based γ_μ wave-function scheme.

This confirms the worker's C_q^{γμ} = 1 + C_F a_s and the resulting +2C_F between SMOM(γμ,γμ) and SMOM(γμ,q̸).

### The σ^(γμ) flag

Checked in `2411.19861/src/draft.tex`:
- **Their definition.** Eq. (RI-pt-gamma), l. 199–202, is σ = (1/16)Tr[γ^μ ∂S⁻¹/∂p^μ]. For S⁻¹ = p̸Σ_V(p²) this gives Σ_V + (p²/2)Σ_V′.
  - It depends only on p², so it is the same at MOM and SMOM kinematics.
  - At one loop in Landau gauge it equals 1 (Σ_V ∝ ξ).
- **What they actually use.** l. 2179 takes the NLO C_q^{γμ} from [BK] = 1012.4178, which is the vertex-based quantity.
- **Flag confirmed.** The table needs the vertex-based C_q^{γμ}. Their Eq. (RI-pt-gamma) would give SMOM(γμ,γμ) = SMOM(γμ,q̸) at NLO.
- **Second labelling inconsistency (add to the note).** l. 257–259 define RI-SMOM^{XY} with σ^{(X)} = 1 and λ^{(Y)} = 1, so X = wave-function projector. But Eq. (COsmom), l. 308–310, labels (l,s) with l = four-point projector. The table follows the (COsmom) labelling: (q̸,γμ) = 8 ln2 − 10/3 only works with four-point = q̸ and wave-function = γμ. The worker's reading of the table is right, but it contradicts the paper's own scheme definition. Only the RBC-style (COsmom) reading reproduces the numbers.

### HV at the SMOM point

The worker states honestly that this rests on the locality argument. That is acceptable; it is the standard one-loop statement. I did not compute it.

## 3. 2504.00112

### Line references

- **main.tex.**
  - The anticommutator is at l. 201–207, not "199–207"; close enough.
  - The substitution is at l. 225–229.
  - The Matchmakereft BMHV version is at l. 435.
  - "Strictly four-dimensional" is at l. 441.
- **Matchmakereft (`2112.10787/src/main.tex`).**
  - l. 448–456: no reduction of products of three or more γ matrices.
  - l. 2518–2525: E^{(3)}_{LL} = 4(4 − b_ev ε) etc.
  - `tab:e4quarksC` (l. 2944) states that γ^{μ1…μn} denotes the unsymmetrized product, i.e. the same-order string. This supports the worker's reading.

### Inaccurate quotation (must fix)

The note says "α_qu^(8) ∋ +g3²/(24π²) C_qu^(8) only". This is not what `shifts.dat` (l. 3047–3090) contains.
- **The octet diagonal has five terms of g3²/(24π²).** There are four extra terms of the form KroneckerDelta[MIF1, mif_k] WCOqu8[…MIF1…]/(24π²), one per quark leg.
- **Same in the singlet.** α_qu^(1) (l. 2969ff) has −g3²/(3π²) plus four leg terms of +g3²/(24π²), net −2C_F a_s.
- **These are the leg factors.** They correspond to α_Kq/2 per leg in Track K `k4_literature.py` l. 212 and were already reconciled there.
- **Effect on the argument.** The conclusion (no singlet↔octet cross term, and an octet diagonal fully accounted for by same-line plus legs) survives. The quotation must say "plus the four per-leg terms (Track K k4)".

### Argument

- **The necessary condition is correct.** I checked the colour identity: c1 + c2 − b − b′ = −[T^b,T^a]⊗[T^b,T^a] = N T^a⊗T^a for the octet row.
- **The sum-rule input is now verified.** x_b + x_c = −12 for VLL and VLR: −4 − 8 and +4 − 16 in the table above.
- **The note does not engage with Track K.** `trackK.tex` l. 124 and the index entry for G4 identify their BMHV as having a **four-dimensional gluon vertex**, based on α_Kq and the halved flip.
  - With a 4D gluon vertex, the consistently reduced BMHV cross-line strings are exactly four-dimensional, x′ = 0. The worker's argument shows this is excluded by the file.
  - Together the two findings say: their vertices are 4D, but their cross-line strings are *not* reduced with 4D algebra. Presumably the strings are mapped onto the same Green-basis element as the NDR strings, γ^μγ^νγ^λ⊗γ_μγ_νγ_λ with coefficient 4(4 − b_ev ε), which gives x′ = x.
  - In other words, the 2504.00112 BMHV is not algebraically consistent on these structures: γ̄γ̄γ̄⊗γ̄γ̄γ̄ = 16V exactly. It is a definition of a scheme pair at equal cross-line prescription.
  - The note should say this explicitly. It is a sharper and more useful statement than "most plausible mechanism", and it is still tagged \tagO for the unreleased code.
- **Scope caveat.** "For any NDR prescription obeying the exact d-dimensional sum rule" is essential. With Matchmakereft's free b_ev, c_ev, the NDR model need not obey the sum rule for the *coefficients assigned* to the two strings. Unless the reversed string is converted to same-order with the exact identity before matching, the sum rule is not guaranteed. Say this.

## 4. Other checks

- **τ = 0, 1 and Δr₅ agreement with `k3_output`.** Reported by the worker's script. I did not rerun SLL/TLL; that remains a second code (worker) plus the original code, with no literature source. The worker states this correctly.
- **dΔr/dτ universality.** Follows from my table (O(n) on b, c is τ·tree and (2−τ)·tree in all three sectors computed).
- **H16 / `trackK.tex` l. 144** ("no paper gives an HV–NDR translation for four-quark operators") is indeed false given BJLW (3.8), (3.9). Agree it should be updated.

## Required revisions

1. **2504.00112 quotation.** Correct the `shifts.dat` statement: the four per-leg MIF1 terms exist in α_qu^(1), α_qu^(8).
2. **2504.00112 discussion.** Connect §5 to Track K's 4D-gluon-vertex identification, state the resulting conclusion (cross-line strings not 4D-reduced in their BMHV), and add the sum-rule caveat for Matchmakereft's free b_ev, c_ev.
3. **2411.19861.** Add the second inconsistency: the scheme-definition labels (X = wave function) contradict Eq. (COsmom) and the table.
4. **Sturm value.** Replace \tagM by \tagS with `papers/0901.2599_Sturm` l. 931 (C_m), l. 873 and l. 1377 (C_q). Remove 0901.2599 from "not fetched".
5. **BJLW details.**
   - Add the one-line remark that Eq. (4.11) must be read with lines swapped.
   - Add that BJLW's NDR projections equal the BMU/Greek O(ε) coefficients in VLL, VLR, SLR (now checked, referee `rk2_bjlw`), replacing the bare assertion "agree with BMU at O(ε)".
6. **G7 sources.** Note that BJLW (I) is minimal HV, while the BBL review and burasetal:92d subtract 2γ_J.

None of these changes any number.

## Proposed index status

- **J10: CLOSED** after revisions 1–5.
- **G6:**
  - VLL and VLR/SLR at τ = 2: ESTABLISHED + KNOWN (BJLW (3.8), (3.9), l. 846–848; two codes plus referee projection code).
  - The τ dependence is universal (τ is the choice of projector; BJLW's single-trace projector is τ = 2, verified directly).
  - τ = 0, 1 non-VLL and Δr₅ VLL/VLR/SLR: two-code (Track K, K2).
  - SLL/TLL: two-code, unsourced.
- **New G11 (RI-(S)MOM NLO B_K, Landau, N = 3):**
  - ESTABLISHED (worker Feynman-parameter code plus referee momentum-space code) + KNOWN (2411.19861 table; Sturm 0901.2599 for C_m and C_q).
  - Caveat: 2411.19861's own σ^(γμ) definition and scheme labels are inconsistent with their table.
  - HV entries: by locality argument.
- **H16:** update as the worker proposes.
- **G10 / Di Noi:** replace "not understood" by "requires equal cross-line prescriptions; with their 4D gluon vertex this means the cross-line strings are not 4D-reduced in their BMHV (Green-basis mapping, code unreleased) [ARGUED + necessary condition checked]".

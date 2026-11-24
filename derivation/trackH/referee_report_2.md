# Second referee report on Track H (revised note: general xi, anomalous dimension, four-photon coefficient)

Under review: `derivation/trackH/trackH.tex` (revised), author code `calc/trackH/h5_general_xi.wl`, `h6_fourphoton.wl`.
Referee code: `calc/refH2/` (`c0_generator.wl`, `c1`–`c4`, `run_all.sh`), built on the round-1 referee engine
`calc/refH/ref_engine.wl`. No author file was edited. Everything confirmed in `referee_report.md` stays confirmed.
Paper I = 2109.11042 (`ChiralQEDv2.tex`), Paper II = 2312.11291 (`main.tex`), RGE paper = 2208.09006 (`2loop_RGE.tex`).
`a = e^2/16π^2`.

## 0. Verdicts

| # | Finding | Label |
|---|---|---|
| C1 | Four-photon coefficient: `c2(ξ) = −(5+ξ)/32` for all ξ, i.e. `−3/16` at ξ=1, by a method with no auxiliary mass and no "d-dim minus 4-dim" subtraction. Pure `(Ā²)²` tensor, no pole, no log. Agrees with Paper II, not with the `+3/8` of Paper I | CONFIRMED (and extended to general ξ) |
| C2 | The auxiliary-mass method is sound for this coefficient; the `z1` (4/3) term is principled, and its vanishing in the four-photon constant is demonstrated, not assumed. The note's justification is weaker than it could be | MINOR (presentation) |
| A1 | General-ξ two-point sector: `s_B`, `s_N` for both charge structures, the remainders, `z1`, both two-loop `z` constants reproduced for symbolic ξ by an independent engine; no logs remain | CONFIRMED |
| A2 | The general-ξ Ward violations `x(ξ)` were not recomputed by me; they rest on the author's code plus Paper II. The BMHV self-energy poles I computed equal the sum of Paper II's two kinetic poles for all ξ | CONFIRMED indirectly |
| B1 | `γ_ψ^(2)`: `−2/9` (BMHV) and `−1` (NDR) for `Y²TrY²`, `−3/2` for `Y⁴` in both, ξ independent; difference `7/9 = (2/3)(z1 − ξ z1')`. Arithmetic, signs, normalisation correct | CONFIRMED |
| B2 | Novelty claim "new relative to the papers in the folder" | OVERSTATED: `z1` itself is published in a paper in the folder (hep-th/9905076), and 2208.09006 itself tabulates 5/9 of the 7/9 |
| B3 | The identification "the −2/9 vs −1 difference is the finite scheme change" is not stated in any paper found (folder, 17 citing papers, web) | NEW as an identification; trivially implied by known statements |
| — | Mistake of mine during the work (a label clash in the first version of `c0_generator.wl`) was found and fixed before any number in this report was produced; see Sec. 5 | — |

No FATAL finding.

## 1. Claim C: the four-photon coefficient

### 1.1 What the two papers say (normalisation of the counterterm action)
- Paper I, `eq:Sfct1L` (l. 1548–1558): `S¹_fct = (ħ/16π²)∫d⁴x { −e²Tr(Y_R²)/6 Ā·∂̄²Ā + e⁴Tr(Y_R⁴)/12 (Ā²)² + (5+ξ)/6 e² Σ_j (Y_R^j)² iψ̄_j γ̄^μ∂̄_μ P_R ψ_j }`.
- Paper I, `eq:Sfct2L` (l. 2305–2318): `S²_fct = (ħ/16π²)² ∫d⁴x e⁴ { Tr(Y_R⁴) 11/48 Ā_μ∂̄²Ā^μ + 3e² Tr(Y_R⁶)/8 Ā_μĀ^μĀ_νĀ^ν − … }`, i.e. `+3/8`.
- Paper II, `Eq:Sfct_1-Loop` (l. 1152–1159): `S¹_fct = −(1/16π²)∫ [ … − (2e⁴/3) Tr(Y_R⁴) (1/8) Ā_μĀ^μĀ_νĀ^ν − … ]`, i.e. `+1/12`, same as Paper I.
- Paper II, `Eq:Sfct_2-Loop` (l. 1206–1214): `S²_fct = (1/(16π²)²)∫ [ (5ξ+17)/48 e⁴Tr(Y_R⁴) ½ Ā∂̄²Ā − (3e⁶Tr(Y_R⁶)/2) (5+ξ)/6 (1/8) Ā_μĀ^μĀ_νĀ^ν − e⁴( (3ξ²+519ξ+4558)/1440 Y_R⁴ − (471ξ²−92ξ+1221)/43200 Tr(Y_R²)Y_R² ) ψ̄ i∂̸̄ P_R ψ ]`, i.e. `−(5+ξ)/32`, `−3/16` at ξ=1.
- Paper II on the typo (l. 1171–1178): "In the limit ξ=1 we again find perfect agreement with Ref. [Paper I], up to the different sign convention in the covariant derivative and a typo in Ref. [Paper I] in the ghost-triple gauge boson term in the breaking of the Slavnov-Taylor identity and equivalently in the quartic gauge boson term of the finite symmetry-restoring counterterm action, cf. the last term in Eq. (2-Loop-STIBreaking) and the second term in Eq. (Sfct_2-Loop), respectively. In Ref. [Paper I], there is a factor of −1/2 missing, which we have corrected here."

Both papers write the operator as `(Ā²)²` with the same sign convention at one loop, so `+3/8` vs `−3/16` is a like-for-like disagreement.

### 1.2 Independent computation (`c0_generator.wl`, `c2_fourphoton*.wl`)
Different in every respect from `h6`: massless propagators, non-zero external momentum, no auxiliary mass, no NDR
companion, explicit 4×4 matrices with `P_R`, O(d−1) averaging, the round-1 integral engine.

Idea. In an abelian theory a zero-momentum photon is a pure gauge, so a gauge-invariant four-photon function vanishes
at `(p, −p, 0, 0)`. The renormalised BMHV function must therefore satisfy
`iΓ_loops^{μνρσ}(p,−p,0,0) + i·8c·S^{μνρσ} = 0`, `S = g^{μν}g^{ρσ} + g^{μρ}g^{νσ} + g^{μσ}g^{νρ}` (barred),
for the counterterm `c(Ā²)²`. The BMHV loop sum itself is the breaking; nothing has to be subtracted from it.
The kinematics is infrared safe (`p ≠ 0`), so general ξ comes for free.

Diagrams. Closed chiral loop with 6 vertices (4 external, 2 ends of the internal photon): all 120 cyclic orderings
with weight ½ (60 diagrams); one-loop diagrams (6 orderings) with the vertex counterterm on each of the 4 vertices
(`−ξ/ε`) and the kinetic counterterms on each line (`−ξ/ε` and `(5+ξ)/6`, four-dimensional form). Sign and
normalisation rules are derived in the header of `c0_generator.wl` and fixed by checks, not by the target:

| check | result |
|---|---|
| same generator, two-point function (`c1`) | one loop `N = −1/3`; two loops `1/8`, `−47/144 (1−ξ)`, `−ξ/3`, `(2/3)(5+ξ)/6`; `N(ξ) = (17+5ξ)/48` as in round 1 |
| same generator, QED with d-dimensional traces (`c4`) | two-loop four-photon function at `(p,−p,0,0)` vanishes identically in ε, Feynman part and `(1−ξ)` part separately, three projections. This verifies the premise (and the orderings, routing, integrals) |
| one-loop BMHV four-photon function | `−(2/3)S`, so `c1 = +1/12` = `eq:Sfct1L` / `Eq:Sfct_1-Loop` |

Six projections (`pppp`, `g12pp`, `ppg34`, `g13pp`, `g12g34`, `g13g24`) determine the six tensor coefficients
`{A1 g12g34, A2 (g13g24+g14g23), B1, B2, B3, E}` allowed by the symmetries.

Result (`c2_fourphoton.out`), units `a²e²Tr Y_R⁶`:

| piece | `{A1, A2, B1, B2, B3, E}` |
|---|---|
| genuine two-loop, Feynman part | `{−1/2, −1/2, 0, 0, 0, 0}` |
| genuine two-loop, coefficient of `(1−ξ)` | `{−17/36, −17/36, 0, 0, 0, 0}` |
| singular counterterms | `{−2ξ/3, −2ξ/3, 0, 0, 0, 0}` |
| finite counterterm `(5+ξ)/6` | `{4(5+ξ)/9, 4(5+ξ)/9, 0, 0, 0, 0}` |
| total | `{(5+ξ)/4, (5+ξ)/4, 0, 0, 0, 0}` |

`c2(ξ) = −A/8 = −(5+ξ)/32 = −(3/2)·(5+ξ)/6·(1/8)`: Paper II for all ξ; `−3/16` at ξ=1. No pole, no `ln(−p²)`, no
tensor other than `S`, in the total and in each of the four classes separately. Paper I's `+3/8` is excluded.
My pieces at ξ=1 are `1/16, 1/12, −1/3` (in units of `c`), not the author's `−5/48, −1/12, 0`; the decompositions
are not comparable (different regulator, and the author's pieces are V−B differences), only the sum is.
The factor `(5+ξ)/6`, which the note says it could not test, is confirmed.

### 1.3 Scrutiny of the auxiliary-mass method (`h6`)
I reran nothing of `h6`; the following is an analysis of its logic against what I computed.

1. Is "d-dimensional minus four-dimensional numerators with common massive denominators" a correct isolation of the
   breaking? Yes, with one qualification that the note found empirically and that has a clean origin. Infrared
   rearrangement is valid for a quantity that is an overall local term after all subdiagram local parts have been
   subtracted. `B − V` has evanescent numerators only, so its overall part is a polynomial in masses and momenta, and
   the dimensionless `A⁴` coefficient cannot depend on `m`. But the one-loop subdiagrams of B and V do not differ
   only by evanescent and breaking terms: the renormalised self-energy and vertex of B (with the finite counterterm)
   equal those of V plus the symmetric finite term `z1·(kinetic + vertex)`, `z1 = (7+5ξ)/6` (= 2 at ξ=1). This
   symmetric subdiagram difference is not subtracted. Inserted in the remaining closed loop it gives
   `z1 × (Σ_vertices − Σ_lines)`, which is identically zero for massless lines (field rescaling of a closed loop) and
   equals `z1 × m²∂/∂m²` of the one-loop function when the mass sits in the denominators only. That is the "4/3 term".
2. Is the 4/3 term principled? Yes: it is exactly item 1, and its form `z1(2·vertex + kinetic)_V` in `h6`
   (l. 91 and l. 141 of the script) is the right expression. It is not a fit: for the two-point function it is forced to
   be transverse (`m²∂_{m²}` of `ln m² (p²g − pp)`), it has no free coefficient, and it restores the massless value
   `1/(3ε) − 13/72` of the transverse difference, which I confirmed independently in round 1.
3. Is its vanishing in the four-photon constant demonstrated or assumed? Demonstrated twice. (a) `h6` evaluates
   `z1(kin + vert)_V` for `n=4` explicitly and prints 0. (b) Structurally: the term is `−ε × z1 ×` (one-loop
   coefficient) `+ z1 ×` (coefficient of the one-loop pole), and the one-loop four-photon function has no pole in
   either scheme. (c) My result does not use any of this and gives the same number.
4. Subdiagram counterterms. B: `−ξ/ε` kinetic and vertex, `(5+ξ)/6` kinetic; V: `−ξ/ε` kinetic and vertex.
   Complete for `Tr Y⁶`: no photon line exists at one loop, so no photon counterterm and no one-loop `A⁴` or `m²A²`
   counterterm can be inserted at this order.
5. Auxiliary-mass counterterm. None is needed here: the mass is in denominators only, the one-loop self-energy and
   vertex subdivergences have dimension 1 and 0 and cannot carry `m²` polynomially, and the only `m²` operator with
   photons, `m²Ā²`, has two fields. For the two-point function it is separated by dimension, as the note says. This
   argument would fail for a coefficient of dimension two or for diagrams with a photon subloop; the note should say so.
6. What remains a consistency argument: that `(B − V)` massive equals `(B − V)` massless for the local part. Items 1–5
   make this the standard statement about R-subtracted overall terms; the note presents it as tagged [C]. With the
   present independent result the tag can be removed for this coefficient.

Required changes: (i) state the origin of the `z1` term as in item 1 (or, cleaner, add the finite symmetric counterterm
`z1(kinetic+vertex)` to V, after which `V − B` needs no correction); (ii) quote the result as confirmed for general ξ by
the referee, `−(5+ξ)/32`; (iii) "validated on two cases but not proven" can be replaced by the argument plus the
independent check.

## 2. Claim B: the fermion anomalous dimension

### 2.1 What 2208.09006 computes and says
- Object: β functions and field anomalous dimensions of the BRST-restored BMHV theory with the counterterms of
  Paper I, from the RG equation `μ∂_μΓ = (−β_e e∂_e − β_ξ∂_ξ + Σ_φ γ_φ N_φ)Γ` (l. 1129), with `β_ξ = −2γ_A` (l. 1385).
  Method: Bonneau identities (algebraic renormalisation), cross-checked with "modified multiplicative renormalisation".
- Gauge: all two-loop inputs "in Feynman gauge ξ = 1" (l. 665, 2032, 2263, 2380); the ξ dependence of the one-loop
  finite counterterm is kept because `N_A` contains `ξ∂_ξ`.
- `eq:1loopRGE` (l. 1746–1753): `β_e^(1) = γ_A^(1) = γ_c^(1) = (ħe²/16π²)(2/3)Tr[Y_R²]`, `γ_ψ^(1) = (ħe²/16π²) ξ (Y_R^i)²`.
- `eq:2loopRGE` (l. 2580–2590): `β_e^(2) = γ_A^(2) = γ_c^(2) = (ħe²/16π²)² 2Tr[Y_R⁴]`,
  `γ_ψi^(2) = −(ħe²/16π²)² ( (2/9) Tr[Y_R²](Y_R^i)² + (3/2)(Y_R^i)⁴ )`.
- Comparison (l. 2616–2622), with Machacek–Vaughn (and Luo et al., Fonseca et al., Schienbein et al.), κ = 1/2:
  "we agree with their evaluation of γ_A^(2) and β_e^(2) … We also agree with the second contribution ∝ [C_2(F)]² … in
  their evaluation of γ_ψi^(2) (Eq. 4.4 of [MV]). However, we note that this *unphysical* anomalous dimension has a
  different coefficient associated to the S_2(F)C_2(F) ≡ Tr[Y_R²]Σ_j(Y_R^j)² structure: we obtain −2/9, instead of −1
  (κ = 1/2)."
- Conclusions (l. 2652): "the (non-physical) anomalous dimension for the chiral right-handed fermion fields, γ_ψi,
  differs slightly in one of its specific structures. Since it appears that these references … instead employed a
  'naive' treatment of the γ5 matrix, one may speculate about the validity of that latter treatment and its
  consequences at higher-loop orders, in particular for the Standard Model."
- No explanation is given. But the paper's own table (`tbl:RGE_contributions`, l. 2489–2525) decomposes the `Tr Y² Y²`
  coefficient as `2/9 (R_2) + 1/3 (R_3) − 8/9 (R_4) − 4/9 (−W_2) + 5/9 (−W_3) = −2/9`, where the row `−W_3` is the
  action of `−β_e e∂_e + γ_φ N_φ` on the finite counterterm, and the text (l. 2149) says of it: "Its gauge-dependent
  term … is of great importance, since the action of N_A generates, via ξ∂_ξ, an extra gauge-parameter-dependent
  contribution." `5/9 = (2/3)(c_f − ξc_f')` with `c_f = (5+ξ)/6`. So five ninths of the seven are already displayed
  there as the effect of the finite counterterm; the paper does not connect this to the comparison with the literature.

### 2.2 Independent rederivation
Scheme change. Two renormalisations of the same theory with `Γ^B_{ψψ̄} = (1 + z)Γ^N_{ψψ̄}` at equal `e`, `ξ`.
Convention: `[μ∂_μ + β_e e∂_e + β_ξ∂_ξ − 2γ_ψ]Γ_{ψψ̄} = 0`, `γ = ½ μ d ln Z/dμ`, `β_e = μ∂_μ e/e`; with
`Γ ∝ 1 + s`, `s^(1) = −aξY² L + …`, `L = ln(−p²/μ²)`, this gives `γ^(1) = +aξY²`, the convention of 2208.09006. Then
`2(γ_B − γ_N) = (β_e e∂_e + β_ξ∂_ξ) ln(1+z)`. With `z = a z1(ξ)Y² + O(a²)`, `β_e = (2/3)aTrY²`,
`β_ξ = −2γ_Aξ = −(4/3)aTrY² ξ`: `γ_B − γ_N = (2/3)(z1 − ξz1') a² Y²TrY²`, nothing in `Y⁴`.
`z1 = (7+5ξ)/6` gives `+7/9` for all ξ, and `−2/9 − (−1) = +7/9`. Sign and normalisation are right.
- Coupling redefinition: `e_B = e_N` at O(a) (the renormalised one-loop photon self-energies coincide, round 1), so it
  contributes to `γ_ψ` only at three loops. Same for ξ.
- Without the `ξ∂_ξ` term one would get `(2/3)z1(1) = 4/3`; the gauge-parameter running is essential, as claimed.

Direct check (`c3_selfenergy_xi.out`, symbolic ξ, independent engine): applying the RG equation to my own renormalised
two-point functions gives `γ^(2)[Y²TrY²] = −2/9` (BMHV), `−1` (NDR); `γ^(2)[Y⁴] = −3/2` in both; all free of `L` and of ξ
identically. The `L` coefficient of `s^(2)[Y²TrY²]` is `+1` in both schemes for all ξ.

### 2.3 Is the explanation airtight?
- Why `(7+5ξ)/6` and not `(5+ξ)/6`. `z1` is the difference of the renormalised one-loop two-point functions,
  `z1 = c_f + [s_B^(1) − s_N^(1)]_finite = (5+ξ)/6 + (1+2ξ)/3`: the symmetry-restoring counterterm plus the difference
  of the finite parts of the regularised self-energies (four-dimensional versus d-dimensional numerator algebra).
  Correspondingly `7/9 = 5/9 + 2/9` (`c3`, last line): `5/9` is the `−W_3` row of 2208.09006; the `2/9` is not a
  counterterm effect and must sit in the evanescent rows of that table (I did not map it row by row).
  The note's sentence "entirely the effect of the finite … field renormalization z1" is correct; a reader will take
  "finite counterterm" to mean `(5+ξ)/6` and get `5/9`, so the split must be stated.
- "Finite scheme change" although the counterterm is fixed by the Ward identity. Legitimate. The Ward identity fixes
  the finite counterterms only modulo symmetric finite counterterms (Paper I says so, l. 1582: "One can add any BRST-symmetric term to these finite counterterms", and in a commented line under
  `eq:Sfct2L`: "+ any BRST-symmetric term"); Papers I/II choose none. NDR with MS-bar poles (where it is defined:
  here, with `Tr Y³ = 0`) is another symmetric renormalisation of the same theory. Two symmetric renormalisations
  differ by a finite symmetric reparametrisation, here `z_ψ` and the photon shift. What cannot be said is that either
  value is "the" anomalous dimension; both are scheme and gauge-fixing dependent bookkeeping quantities.
- Photon sector. `β_e^(2) = γ_A^(2) = 2a²TrY⁴` in 2208.09006 equals half the QED value `4a²`, i.e. NDR; the `L`
  coefficients of `T_BMHV` and `T_NDR` are both `−2` (round 1). Agreement as required, since the schemes differ in the
  photon sector only at O(a²). Remark (inference, not computed): the O(a²) shift `(199−61ξ)/216` is gauge dependent,
  so with the minimal finite counterterms of Papers I/II the three-loop `β_e` of the BMHV coupling should differ from
  NDR by a ξ-dependent term `∝ β_ξ∂_ξ` of the shift. A note on B should not claim agreement of β beyond two loops.
- Scope. Abelian, right-handed, `Tr Y³ = 0`, no scalars. "NDR" is unambiguous at this order only because no
  γ5-odd trace survives in the two-point functions.

### 2.4 Novelty
Folder (TeX grep for "anomalous dimension", "2/9", `γ_ψ`, "scheme", citations of 2208.09006): 2312.11291 (l. 171),
2506.12253 (l. 150), 2303.09120 (l. 233, 6716), 2611.00141 (l. 164: "Further conceptual issues regarding
renormalisation-group β functions were addressed in Refs. …") cite the RGE paper generically; 2603.05059, 2607.08847,
2504.06080, 2407.07247, 2406.17013, Jegerlehner hep-th/0005255: no discussion of the `γ_ψ` difference. One paper in
the folder, missed by the note, is directly relevant:

- **Martín, Sánchez-Ruiz, hep-th/9905076** (`papers/hep-th-9905076_Martin/src/breitmaison.tex`, l. 6803–6850; read
  in source). They show that the BMHV theory with symmetry-restoring counterterms and the "naive" MS theory "are
  equivalent at the one-loop level, in the sense that they are related by finite BRS symmetric renormalizations of the
  fields and couplings", and give them: `ψ = (1 + (1/(4π)²) g² C_L [1 + (α'−1)5/12] P_L) ψ*`, `g = (1 + (5/48)(g²/(4π)²)) g*`,
  concluding "Hence, the beta function and anomalous dimensions of both renormalized theories are the same at the
  one-loop level." The field factor squared is `1 + a C (7+5α')/6`: the note's `z1 = (7+5ξ)/6`, gauge dependence
  included, published in 1999 for the non-abelian case. (I did not check which of the two fields carries the star,
  so I confirm the magnitude, not their sign convention.) The restriction "at the one-loop level" is the statement
  that the anomalous dimensions differ from two loops on.

Web/arXiv (search delegated to a sub-agent; arXiv IDs below verified through the arXiv API; "source" = LaTeX source
downloaded and keyword-searched with hits read in context, not read cover to cover):
- 2208.09006 v1–v3 (source): the discrepancy statement is unchanged through the published version (JHEP 03 (2023) 202).
- 17 INSPIRE records citing 2208.09006, among them 2303.09120, 2312.11291, 2406.17013, 2407.07247, 2504.06080,
  2506.12253, 2507.19589, 2602.03683, 2603.05059, 2610.38618, 2611.00141 (source): none comments on `−2/9` vs `−1`.
- Generic mechanism, stated: Schubert, Nucl. Phys. B323 (1989) 478 (abstract only): the equivalence of HV and naive
  schemes in the Yukawa model "arises … in a more intricate way for the RG functions, as beginning with two loops, the
  't Hooft-Veltman prescription demands the introduction of (d−4)-dimensional counterterms which lead to additional
  terms in the RG equation". Pernici, Raciti, Riva, hep-th/9912248 (source, l. 946–949, 1545–1547; ID verified by
  me): "In [Schubert] it was shown that the beta function at two loop in the MS BMHV scheme differs from the one in MS
  NDR scheme by a renormalization group transformation involving finite one-loop counterterms"; and, for their own
  two-loop β and γ functions with finite counterterms chosen to reproduce the NDR Green functions, "These formulae are
  in agreement with [Machacek–Vaughn]. No renormalization group transformation is needed, because the renormalization
  conditions are the same." Naterop, Stoffer 2310.13051 (source; ID verified by me): "It is well known that the finite
  renormalizations also affect NLL calculations through the two-loop RGEs" (operator coefficients; Buras–Weisz
  lineage). Herren, Thomsen 2104.07037 (source; ID verified by me): field anomalous dimensions are ambiguous (flavour
  rotations; not γ5).
- Not read: Schubert 1989 and Bos 1987 full texts, Buras–Weisz 1990, Trueman 1995; Chetyrkin–Zoller, Bednyakov et
  al., Davies et al., Poole–Thomsen (titles only). Google Scholar was not accessible.

Verdict on novelty. The specific sentence "the −2/9 of 2208.09006 and the −1 of Machacek–Vaughn are related by the
finite field renormalisation `z1 = (7+5ξ)/6` through `δγ = (2/3)(z1 − ξz1')`" was not found anywhere: **new as an
identification.** Every ingredient is published: `z1` (Martín–Sánchez-Ruiz 1999), the mechanism (Schubert 1989;
Pernici–Raciti–Riva 1999, who make exactly this point for Yukawa theories including agreement with Machacek–Vaughn
once the finite counterterms match NDR), and the `5/9` with its `ξ∂_ξ` origin (2208.09006 itself). So it is **trivially
implied by statements in the literature**, and its value is that it removes a published speculation about the Standard
Model RGEs. The note's "relative to the papers in `papers/` the explanation is a new observation" must be corrected to
acknowledge hep-th/9905076; "the mechanism is textbook, so novelty is limited to the identification" is fair.

## 3. Claim A: general ξ (`c3_selfenergy_xi.out`)
Independent engine (explicit matrices for BMHV, symbolic d-dimensional traces for NDR; momentum space), ξ symbolic,
gauge terms on every photon line including both sides of the vacuum-polarisation and photon-counterterm insertions:

| quantity | referee | author |
|---|---|---|
| `s_B^{R(1)}`, `s_N^{R(1)}`, `z1` | `(7+11ξ)/6 − ξL`, `ξ − ξL`, `(7+5ξ)/6` | same |
| `s_B(Y⁴)`, `s_N(Y⁴)` | difference from the note's expressions: 0, 0 | — |
| `s_B(Y²TrY²)`, `s_N(Y²TrY²)` | difference: 0, 0 | — |
| `s_B − s_N − z1 s_N^{R(1)}` (`Y⁴`) | `ξ(5ξ−1)/(24ε) + (879ξ²+3212ξ−3691)/2880`, no `L` | same |
| `s_B − s_N` (`Y²TrY²`) | `(93ξ²−16ξ+203)/(720ε) − (2679ξ²+1792ξ+19129)/43200`, no `L` | same |
| `z2(Y⁴)`, `z2(Y²TrY²)` | `(873ξ²+2174ξ−12807)/2880`, `−(552ξ²+471ξ+4477)/10800` | same |
| at ξ=0 / ξ=3 | `−1423/320`, `−4477/10800` / `131/240`, `−5429/5400` | — |

"No logs remain" holds for all ξ, in both structures. The `z2` in my table use the finite Ward-violation constants of
Paper II (`Eq:Sfct_2-Loop`), which I did not recompute at ξ≠1; the author's code reproduces them, and my BMHV
self-energy poles equal minus the sum of the two kinetic poles of `Eq:Ssct_2-Loop` for all ξ in both structures
(`Y²TrY²`: `[−4(24ξ²−3ξ−1) + 153+4ξ+3ξ²]/720 = (157+16ξ−93ξ²)/720`), which ties my numbers to Paper II independently.
Photon: `N(ξ) = (17+5ξ)/48` reproduced again with the new generator (`c1`); `(199−61ξ)/216` was two codes already.
Status line "two-loop `z_ψ(ξ)`: one code for ξ≠1" can be upgraded to two codes for the self-energies.

## 4. What a short note on B would have to contain
1. Scope in the first sentence: abelian right-handed model, `Tr Y³ = 0`, no scalars, two loops; BMHV with the minimal
   finite counterterms of 2109.11042/2312.11291; "naive" means d-dimensional algebra with MS-bar poles, unambiguous at
   this order because the two-point functions contain no γ5-odd trace.
2. The statement: the two renormalised theories are related by `ψ_R → (1+z_ψ)^{1/2}ψ_R`, `z1 = (7+5ξ)/6`; hence
   `γ_B − γ_N = (2/3)(z1 − ξz1') a²Y²TrY² = 7/9`, ξ independent; `Y⁴`, `β_e`, `γ_A` unchanged at two loops. Conventions
   for `γ`, `β_ξ` spelled out; the role of `ξ∂_ξ` (4/3 without it).
3. The split `7/9 = 5/9 + 2/9` and its relation to the `−W_3` row of 2208.09006's table; do not attribute all of it to
   the counterterm `(5+ξ)/6`.
4. The direct check from Green functions in both schemes at general ξ (now two codes).
5. Citations and credit: Martín–Sánchez-Ruiz hep-th/9905076 for the one-loop finite renormalisation (compare their
   `1 + (α'−1)5/12`); Schubert 1989, Pernici–Raciti–Riva hep-th/9912248 for the mechanism and for agreement with
   Machacek–Vaughn when renormalisation conditions coincide; Bos 1987; Buras–Weisz 1990 for the two-loop
   scheme-conversion formula (to be read first: I cite it from memory); 2208.09006 for the result and its table;
   2312.11291 for general-ξ counterterms.
6. Caveats: `γ_ψ` is unphysical and gauge dependent in general; nothing is shown for non-abelian theories, Yukawa
   couplings, γ5-odd traces or three loops, so the remark answers the speculation of 2208.09006 only for the quantity
   that prompted it; with minimal finite counterterms the BMHV coupling differs from the NDR one by a gauge-dependent
   O(a²) shift, so three-loop β functions need not agree. Tone: a comment that closes a loose end, not a new result;
   the honest claim is "identification, apparently not stated before", after contacting the author of 2208.09006.

## 5. Referee's own errors and limits
- First version of `c0_generator.wl` substituted the internal Lorentz index (integers 1–4) before the external leg
  labels (also integers), so internal indices were overwritten by projection vectors. The two-point check passed
  anyway; the four-point run aborted, which exposed it. Fixed (legs are now `ext[i]`), all checks rerun; all numbers
  above are from the fixed version. A second slip (line continuation in `c3`, wrong `Y⁴` results at ξ≠1 with a
  non-local pole) was caught by that pole and fixed.
- Not checked: `h6` was not rerun; the Ward violations `x(ξ)` at ξ≠1; `p̂ ≠ 0`; the four-photon function at general
  momenta (only `(p,−p,0,0)`, `p̂ = 0`); the row-by-row mapping of the `2/9` onto 2208.09006's table; sign convention of
  hep-th/9905076; full texts listed in Sec. 2.4.
- Runtime: `c2` projections 3–5 min each; more than three kernels in parallel gave license errors here.

## 6. Minor
- Sec. "Is it known?" of the note: "It was first made by the referee" is internal history; drop from any external text.
- Sec. 7 of the note: quote Paper II's operator normalisation (`(1/8)Ā_μĀ^μĀ_νĀ^ν` with prefactor `−3e⁶TrY⁶/2 · (5+ξ)/6`).
- Weak point (2) can be reworded: the `z1` term is a consequence of unsubtracted symmetric subdiagram differences.
- Status table: four-photon "one code" → two methods, general ξ.

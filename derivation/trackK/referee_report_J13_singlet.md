# Referee report: J13 (singlet axial current, closed loops, penguins)

Note refereed: `derivation/trackK/trackJ13_singlet.tex`; code `calc/trackJ13/`.
Referee code (independent, no worker imports): `calc/refJ13/ref.py`, `calc/refJ13/analyze.py`; output `calc/refJ13/analyze.out`; raw results `calc/refJ13/res/*.json`.
Date: 2026-11-20.

## Verdict in one paragraph

The numbers of claim (a) are correct and now two-code for everything except the three-loop C_F² class. The "unresolved" gauge/projector dependence (a′) is **resolved: it is a worker error, not physics**. The worker compared *bare* axial and vector vertices and truncated at ε⁰; the one-loop difference Γ_A − Γ_V − 4 has an O(ε) remainder that must be multiplied by the 1/ε pole of Z_2 = 1 − (1−η)a/ε. With Z_2 included, Z_5^ns = 1 − 4a + a²(22 + 4/9 n_f) for all η and for both projectors. Larin's gauge-independence statement holds. Claim (b) is correct but is a Lorentz-covariance identity, not a finding. Claim (c) is a correct literature summary. The lattice section contains two overclaims.

## 1. Claim (a): QED images of Larin and independent recomputation

**Dictionary (read from `papers/hep-ph-9302240_Larin/src/main.tex`).** l.669–671: "C_A=0, C_F=1, n_f/2=n_f, α_s=α", i.e. n_f(QCD) → 2 n_f(QED) (T_F = 1/2). a = α_s/4π (l.144). The worker's images are right; there is no factor-2 slip:

| quantity | Larin (QCD) | QED image | worker | referee code |
|---|---|---|---|---|
| lhs, a | 4C_F (l.573) | 4 | 4 | 4, η-free |
| lhs, a², n_f | C_F n_f(−349/18 + 8ζ₃) | −349/9 + 16ζ₃ | same | −349/9 + 16ζ₃ |
| rhs, a², n_f | C_F n_f(−53/3 + 8ζ₃) | −106/3 + 16ζ₃ | same | −106/3 + 16ζ₃ |
| Z_MS^s, a²/ε | (5/3)C_F n_f | 10/3 n_f | same | 10/3 n_f (= −8/3 + 6) |
| Z_GJ, a/ε | 12C_F | 12 | 12 | 12 |
| Z_5^s, a² n_f | (31/18)C_F n_f | 31/9 n_f | same | 31/9 (= 4/9 + 3) |
| Z_5^ns, a² | 22C_F² + (2/9)C_F n_f | 22 + 4/9 n_f | Landau only | 22 + 4/9 n_f, all η |
| Z_MS^ns, a²/ε | −(4/3)C_F n_f | −8/3 n_f | same | −8/3 n_f |

**Referee computation.** Own FORM+Forcer generator: graphs are built by inserting the zero-momentum operator into every fermion propagator of a base graph (self-energy or vacuum-polarization type), a different enumeration from the worker's permutation/union-find. Graph counts agree: L2 12, VP 12, LbL 6, ⟨AKA⟩ box 6; quark vertex 1 + 6 + 1. Results (`analyze.out`):

- L1(0) = −288i, R0(0) = 48i, κ = −6. |L1(0)|/3! = |R0(0)|: the fitted constant is the ABJ coefficient with Larin's i/3!, so nothing is hidden in the fit.
- L2/L1(0) = 4 + ε(31/3 − 12ζ₃), η-free.
- VP class + coupling counterterm: no 1/ε², pole share −8/3, finite −4/9.
- LbL class: no 1/ε², 1/ε³; pole share +6; finite −115/3 + 16ζ₃.
- ⟨AKA⟩ box: Z_GJ = 12; finite −106/3 + 16ζ₃.
- Z_5^s n_f a² = 31/9; VP share 4/9, LbL + box share 3. Z^s/Z^ns = 1 + a² n_f(6/ε + 3) in QED = 1 + a_s² C_F n_f(3/ε + 3/2), equal to Chen's Z^{A5}_s (2304.13814 l.692).
- Pure-singlet two-loop quark graphs: pole −6/ε per flavour (both projectors).

**Not recomputed by the referee:** the 90 three-loop single-loop graphs (lhs a² no-n_f = −6, and hence the "22" on the photon side), the 24 Furry graphs, the η-independence of the three-loop C_F² class. The 22 is, however, now confirmed on the quark side by two codes in all gauges (Sec. 2), and Larin's QED remark (l.672–676: after Z_5^s only the triangle and LbL survive) requires −6 − 16 + 22 = 0, which is the worker's number.

**Verdict (a):** CORRECT. Status: two-code for all n_f terms, Z_GJ, L2, and the non-singlet constants; single-code for the three-loop C_F² lhs coefficient −6.

Minor: "with only the LO anomaly normalization as input" should also list Z_a (the QED β-function) and the mixing ansatz Z_{FF̃} = Z_a (Larin Eq. restr); the latter is checked only through the absence of a 1/ε² on the rhs.

## 2. Claim (a′): gauge and projector dependence of the non-singlet vertex. RESOLVED

**Cause.** `combine.py: zns` and `zns_proj.py` solve X = Z_5 Z_MS Γ_A^bare − Γ_V^bare = 0 order by order, truncated at ε⁰. Larin's Eq. (recep) is a statement about R-operated vertices: Z_2 (Z_5 Z_MS Γ_A^bare − Γ_V^bare) → 0. At order a, X₁ = z₁ + Γ_A1 − Γ_V1 is O(ε) but not zero; at order a² it is multiplied by Z_2^(1) = −(1−η)/ε. The worker dropped this finite term. It vanishes in Landau gauge (Z_2^(1) = 0 in QED), which is why only η = 1 reproduced Larin.

**Check from the worker's own numbers** (`zns.out`, Gram form factors; x = 1 − η):
- γ^μ form factor: O(ε) of Γ_A1 − Γ_V1 is 34/3 − 10η/3 = 8 + 10x/3. Correction x(8 + 10x/3) added to the worker's 22 − 8x − (10/3)x² gives 22.
- p^μ p̸ form factor: O(ε) of Γ_A1 − Γ_V1 is (16/3)(η−1). Correction +(16/3)x² cancels the worker's residual −(16/3)x².

**Independent calculation** (`calc/refJ13`, one- and two-loop vector and axial vertex at q = 0, general η, projections on γ^μ-type and p^μ p̸-type, each normalized to its tree):

| | worker-style (bare ratio) | renormalized (with Z_2) |
|---|---|---|
| P1, a² no n_f | −2η² + 12η + 12 = 22 − 8x − 2x² | 22 |
| P2, a² no n_f | 2η² + 4η + 16 = 22 − 8x + 2x² | 22 |
| a² n_f | 4/9 | 4/9 |
| Z_MS^ns pole | −8/3 n_f | −8/3 n_f |
| 1/ε², 1/ε at a² (no n_f) | 0, 0 | 0, 0 |

The left column reproduces the worker's numbers exactly, so the two engines agree on the bare vertices; the discrepancy is entirely the missing Z_2 cross term. The self-energy pole (`S1`) confirms Z_2^(1) = −(1−η)/ε.

**Larin's claim (l.247–248) holds**: Z_5^ns and Z_MS^ns are gauge independent through two loops in QED, and the matrix identity Z_5 Γ_A^R = Γ_V^R γ5 holds for both Lorentz structures (no residual in p^μ p̸). None of the three explanations suggested in the task (EOM/gauge-variant mixing, engine error, the worker's candidates (i), (ii)) is needed.

**Secondary points.**
- The n_f η-terms in `zns_proj.out` (8η/3 − 20/9 etc.) are, as the worker says, the missing ξ renormalization: with a₀(1−η₀) = a(1−η) the n_f part is 4/9 for all η (referee code).
- The Gram decomposition in `quark.py` uses the basis {ε^{μabc}γ_aγ_bγ_c, p^μ ε^{pabc}γ_aγ_bγ_c}. In D dimensions the Larin vertex ε^{μabc}Λ_{abc}(p) lies in the span of ε^{μabc}γ_aγ_bγ_c and ε^{μabp}γ_aγ_b p̸; the second basis element of the worker is not in that span (they agree only at D = 4). This is harmless for renormalized (finite) quantities, but finite parts of *bare* form factors with poles in that basis (e.g. the "−19" of the PS graphs, vs −21 and −27 for the two single projections) carry no meaning. Quote only poles for bare quantities, or use single projections.
- In QCD the same procedure needs Z_2^(2) only at a³; at two loops Z_2^(1) = −C_F(1−η)/ε suffices.

**Verdict (a′):** worker's "open" item is closed. Item 4 of the summary and Sec. 4 must be rewritten; the sentence "other gauges do not [reproduce Larin]" is false.

## 3. Claim (b): reading-point statement

- The 1 : 4 : 4 ratio holds **graph by graph** in the worker's own data (all 2 + 12 graphs; checked from `results/L1*`, `L2*` JSON). It is an identity: γ^μ ε^{h₁..h₄}γ_{h₁..h₄} = 4 ε^{μ h₂h₃h₄}γ_{h₂h₃h₄} + (rank-5 antisymmetric part), and after loop integration a two-photon amplitude depends only on α, β, p (and q), from which no rank-5 antisymmetric tensor can be built. Consequences:
  - it holds at any q, any loop order, for any graph with at most four independent external index/momentum carriers; "at q = 0" and "through ε⁵" are unnecessary qualifiers;
  - it is not evidence about the dynamics; the "to all orders computed" check tests only the trace engine;
  - in genuine BMHV with a four-dimensional external index μ, γ̄^μγ5 = −γ5γ̄^μ is an operator identity, so the three "readings" are the same operator. The statement is therefore Larin's equivalence (l.100–127) and should be presented as such.
- Sub-claim (ii) (no evanescent × pole from the closed J5 loop in the pure-singlet quark graphs) follows from the same identity applied to the subgraph (carriers α, β, k): correct.
- Sub-claim (iii) and Z_JK: consistent with Chen (2304.13814 eq. diff_1L: 4 n_f C_F against LO 4 n_f, i.e. relative C_F; Z_JK = −½ n_f C_F a_s² with tree ⟨AKA⟩ = 8 in his units). Literature plus F5; nothing new computed.
- "This is why Z^{A5}_s (Chen) equals Larin's Z^s/Z^ns": ARGUED. The worker computed on quark states only the pole (−6/ε); the finite 3/2 C_F n_f comes from the photon-state class split. The identification with Chen's quark-state definition rests on multiplicative renormalization of Larin's current, not on a quark-state ABJ computation (which would need the one-loop ⟨q|FF̃|q⟩). Say so.
- Furry statement for the vector singlet: fine in QED; the d^{abc} remark is correctly marked not done.

**Verdict (b):** CORRECT, TRIVIAL (identity). Proposed entry G13 should be downgraded to a remark under G12/F5, status "identity [P]" rather than "COMPUTED".

## 4. Lattice statements

- Citations check out: Lüscher hep-lat/9802011 l.605–617 (Jacobian −a tr{γ5 D}, vanishing for non-singlet); Kikukawa–Yamada hep-lat/9806013 l.947 (weak-coupling value = continuum anomaly).
- "Anomaly coefficient one-loop exact on the lattice by construction": acceptable as [P], with the caveat that the lattice identity relates the GW current to the *lattice* density q(x). Matching q_lat to Larin's (GG̃)_R (which mixes with ∂J through Z_GJ) and J_GW to (J5)_R involves the same finite factor z(g₀², aμ); the statement fixes the form of the identity, not that factor.
- **Overclaim 1 (G9 amendment).** G9 is a one-loop practitioner list. The singlet excess (3/2)C_F n_f a_s² is O(a_s²) and enters matching only together with the unknown two-loop lattice constant of Z^s/Z^ns. It may be recorded as "singlet: additional HV constant (3/2)C_F n_f a_s² at two loops, lattice counterpart not computed", not as an item on the same footing as 4C_F a_s. Also G9 says "2C_F a_s per chiral current"; the note's "4C_F a_s per current" refers to the axial current (A8) and should say so.
- **Overclaim 2 (K^μ).** "A gauge-invariant lattice current cannot match onto an operator with a K^μ admixture" is too strong. Chen's [J]_R = Z^{A5}_s J_B + Z_JK K^μ is, by construction, the renormalized current that satisfies the ABJ equation; its physical matrix elements agree with those of a correctly normalized gauge-invariant current. Matching is possible; what is true is that gauge-variant (RI-type, off-shell) intermediate conditions see the K^μ term, so the Larin route is simpler. Replace "cannot" by "is inconvenient: off-shell/gauge-fixed intermediate schemes pick up the Z_JK K^μ term".
- Existence of a local GW singlet axial current with exact anomalous WI is tagged [M]; a source exists (Kikukawa–Yamada, hep-lat/9808026) and should be fetched or the tag kept.
- γ_s = −6C_F n_f a_s² (Larin l.659) and "Z^s/Z^ns = 1 + O(g₀⁴) on the lattice" are fine as [S]/[M].

## 5. Claim (c): penguins

Read against `papers/hep-ph-9211304_Buras/src/9211304.tex`: P (l.799), vanishing rows and −1/3 P, −2/3 P, +1/3 P for Q₂, Q₃, Q₉ (l.916–943), Eq. (2.12) (l.613–619), compatibility test (l.1665–1668), no Tr[γ5γγγγ] at one loop (l.886–897). All as quoted. Literature only, as the worker states. "Δr^(2) not in print as far as the papers in hand show" is appropriately hedged.

## 6. Required revisions

1. Rewrite summary item 4 and Sec. 4: include Z_2 in the non-singlet condition; state Z_5^ns = 1 − 4a + a²(22 + 4/9 n_f), Z_MS^ns = 1 − (8/3)n_f a²/ε for all η and both projectors; remove "[open]" and the candidate explanations; fix `combine.py: zns`, `zns_proj.py`, `nsvar.py` (multiply by Z_2, and use a₀(1−η₀) = a(1−η)).
2. Remove or qualify finite parts of bare form factors in the {T1, T2} Gram basis (PS "−19").
3. Sec. (b): state the 1 : 4 : 4 ratio as an identity (rank-5 antisymmetry), valid at any q and graph by graph; drop "to all orders computed" as evidence.
4. State that the equality with Chen's Z^{A5}_s finite part is argued, not computed on quark states.
5. Lattice section: soften the K^μ sentence; move the (3/2)C_F n_f item to "two-loop, lattice constant unknown"; align wording with G9 (2C_F per chiral current).
6. List Z_a and Z_{FF̃} = Z_a among the inputs of (a).

## 7. Proposed index status

- **G12 (J13). Singlet axial current at two loops (QED/abelian part).** ESTABLISHED. TWO-CODE for: L2 = 4 (η-free), VP and LbL classes, ⟨AKA⟩ box, Z_MS^s n_f pole 10/3, Z_GJ = 12, Z_5^s n_f term 31/9, class split (VP = non-singlet shares −8/3, 4/9; LbL + box = 6/ε, 3), Z_5^ns = 22 + 4/9 n_f and Z_MS^ns in general covariant gauge with both projectors. SINGLE-CODE: three-loop C_F² lhs coefficient −6 (90 graphs), Furry zero. Not ours (Larin 1993; Chen 2023); ours: the class-by-class split. C_A terms not computed.
- **G13**: do not create as a separate COMPUTED entry; add to G12 or F5: "closed J5 loop with two vector legs: Larin / γ^μγ̂5 / −γ̂5γ^μ identical (rank-5 antisymmetry; identity)".
- **A8**: add "singlet normalized by the anomaly condition (G12)"; add "Larin's gauge independence of Z_5^ns confirmed at two loops in QED, general covariant gauge (requires Z_2; bare-ratio extraction is gauge dependent)".
- **G9**: add only the hedged two-loop singlet remark [ARGUED]; no "cannot match K^μ" statement.
- **G10**: amendment as proposed (BJLW Eq. (2.12), rows sourced) [KNOWN].
- **J13**: (a) done for the abelian part; the "open non-singlet gauge dependence" item is CLOSED (worker error, resolved here). Keep open: C_A terms, three-loop reading dependence of LbL (Chen's invisible-γ5), Δr^(2), quark-state check of the finite 3/2 C_F n_f.

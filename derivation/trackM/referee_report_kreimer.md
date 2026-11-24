# Referee report on `derivation/trackM/trackM_kreimer.tex` (Track M4, Kreimer test), 2026-11-19

Object: the claim that Kreimer's 1994 γ5 scheme (hep-ph/9401354), Bose-summed (i⁺+i_I)/2 reading points
outside maximal forests, leaves a finite, non-absorbable Ward/Slavnov–Taylor violation
x_const = 16ζ₃/3 − 34/9 ≈ 2.633 in the Y²TrY⁵ part of Γ^μ_{ψψ̄A}(p,p,0) of an anomaly-free chiral U(1).

Code: `calc/refM4/` (`run_all.sh`, about 4 min, one process, FORM 4.3.1 + Forcer, under 2 GB).
I used none of the worker's inputs: no `m_gen.wl` factors, no `sOut`, no fitted constant, no trackM4 code.

**Bottom line.** The number is right. I reproduced every row of the worker's table, constants
included, by a different route with absolute normalization. The mechanism is also right.
"Counterexample to Kreimer's scheme" is defensible only as "counterexample to the literal §2/App. C
final prescription". It is not a counterexample to every reading of Kreimer: his own Fig. 18 clause
and his §3 argument ("one arbitrarily chosen reading point") both allow a choice that gives x = 0.
The literature section misses the closest prior art: Chen 2409.08099, Bednyakov–Pikelner 1508.02680
§3, Poole–Thomsen 1901.02749, and the review in 2603.05059. The novelty wording must change.

---

## 1. Independent recomputation: CONFIRMED (all rows, symbol for symbol)

### Method (differs from the worker's at every step)
- **Graph generation** (`gen.py`). I enumerated the distinct directed cyclic orders of
  {G1, G2, E, A, A} with G1 first and the two A's identical. That gives 12 graphs, each with
  symmetry factor 1. The worker uses 48 orderings with a ½ and fits the normalization.
  Internal photon momentum l runs A2 → A1. Zero-momentum lines are merged into one doubled
  propagator.
- **Feynman rules from scratch.**
  - Vertex i e Y γ^μ P_R, fermion propagator i p̸/p², photon propagator −i[g − (1−ξ)kk/k²]/k², and a
    factor −1 per closed loop.
  - Constant: (ie)⁷ · i⁶ · (−i)³ · (−1) = +e⁷.
  - Wick rotation: a factor i per loop, and (−1)^{D_m/2} = +1 for every projected scalar (D_m = −12).
  - Result: iΓ = −i e a³ F, so x = −κ F_{E1}, where F is the Euclidean value with
    e^{γε}d^dk/π^{d/2} per loop (Forcer `msbarexpand,keepzeta2`; checked: bubble = 1/ε + 2 + (4 − ζ₂/2)ε).
  - Signature independence: FORM's algebra is the Euclidean formal one (ε·ε = +det,
    γ5 = (1/24)εγγγγ, with γ5² = 1 checked). x ∝ c²(ε·ε) with c² ∝ 1/(ε·ε), so x does not depend on
    the signature or on the sign convention for ε. κ = 6 (E1^μ = κγ^μγ5 in 4D, `outer.frm`).
- **Slot rule, derived from Kreimer's App. C** (my own code; `prescriptions()` in `gen.py`).
  - Dirac string written against the charge flow. P_R sits to the right of each γ_v, so γ5 enters
    with sign +1 right of a vertex and −1 left of a vertex.
  - The maximal forest of an exterior vertex e is [A e A′] when the photon straddles e, and {e}
    otherwise.
  - i⁺ = slot left of the block in reading order; i_I = slot right of it.
  - Kreimer = ½(i⁺ + i_I); Bose = ⅓ Σ over G1, G2, E.
  - The rule is the same for both reading directions: the two slots flanking the block.
- **Route: factorized, not whole-graph.**
  - The two-loop blob at (k, −k, 0) has the exact D-dim covariant form ε^{a1a2μσ}k_σ f(k²): one ε,
    one vector, so no other structure exists.
  - Blob: FORM `tracen` (14 γ's, D-dim ε, γ5 → (1/24)εγγγγ at the slot) followed by Forcer at
    two loops, through O(ε). f̂ is the projection on ε_{a1a2μτ}k^τ.
  - Outer loop: done analytically. The open line γ^{a2}(p̸−k̸)γ^{a1} is projected on E1 and E2 with
    the D-dim Gram matrix (`outer.frm`), and the integrals are exact G-functions with
    (k²)^{−2ε} (`assemble.py`, checked against mpmath).
  - The outer kk gauge terms vanish exactly against ε^{a1a2μσ}k_σ.
- **Normalization tests, with no fit.**
  - One-loop QED vertex: pole +ξ/ε (expected; Z₁ = 1 − ξa/ε) (`checks.out`).
  - Closed-loop sign: the chiral vacuum polarization gives −(2/3)a/ε (checked analytically with the
    same rules).
  - Two-loop Y²TrY³ vertex read at leg 3: x = −3/ε + 6L − 19/2, y = −4. This is exactly the
    worker's *fitted* calibration point, so the fitted constant C = −i/6 was correct.
  - Furry: the even part sums to 0 over graphs.

### Results (`bl_assemble.out`, `bl_variants.out`). Columns: x pole (1/ε), L, x_const, y. No 1/ε² or 1/ε³ in any row.

| prescription | pole | L | x_const | y | worker |
|---|---|---|---|---|---|
| vertex slot, leg 3 | −8 | 24 | 24ζ₃ − 58 | −16 | same |
| vertex slot, Bose | −8/3 | 8 | 8ζ₃ − 58/3 | −16/3 | same |
| vertex slot, leg 1 or 2 | 0 | 0 | 0 | 0 | same |
| **Kreimer, leg 3** | −2 | 6 | **24ζ₃ − 25 + 2ξ** | −4 | same |
| **Kreimer, leg 1 = leg 2** | +1 | −3 | **41/6 − 4ζ₃ − ξ** | 2 | same |
| **Kreimer, Bose** | 0 | 0 | **16ζ₃/3 − 34/9** | 0 | same |
| i⁺ only / i_I only, Bose | 0 | 0 | 16ζ₃/3 − 34/9 | 0 | same |
| i_I at far end of leaving propagator, Bose (new) | 0 | 0 | 16ζ₃/3 − 34/9 | 0 | – |
| internal-photon vertex slots | 0 | 0 | 0 | 0 | same |
| Bose over all 5 axial couplings, internal ones with forest slots (new) | 0 | 0 | 16ζ₃/5 − 46/15 − 4ξ/5 | 0 | – |

Bose-averaged Kreimer blob (my normalization, including the ½ from P_R): f̂ = 0·ε⁰ + ε(32ζ₃/3 − 68/9).
The x_const is therefore entirely (O(ε) blob) × (outer pole), as the worker says. The sign differs
from the worker's quoted blob only by convention; x agrees.

The subdivergence counterterm graphs sum to zero for every slot rule [derived]. Every counterterm
graph reduces to the same triangle, read at the same leg, with weight 3δZ₁ − 3δZ₂ = 0. So bare = renormalized here.

## 2. Is this Kreimer's scheme? CONFIRMED for the literal final prescription; OVERCLAIM as stated for "the scheme"

- **Forest definition and Fig. 18.**
  - The two-loop blob is a power-counting-divergent (ω = 1) proper subgraph of the three-loop graph
    that contains the whole loop. That is exactly Kreimer's §4 Fig. 18 case: "The maximal forest
    contains the fermion loop. Any reading point which does not coincide with an exterior vertex or
    an incoming propagator of such a vertex is anomaly free."
  - Under that reading the allowed set includes the internal-photon vertices, which give **x ≡ 0**
    (the blob vanishes identically there through O(ε)). It also includes i_I-type slots, which give
    the nonzero x.
  - So the Fig. 18 reading is non-unique and contains a zero. The worker states this weak point but
    does not compute it. The paper must say plainly that one admissible-looking reading gives zero.
- **§3 versus §2.**
  - Kreimer's §3 argument for Fig. 11a uses "one arbitrarily chosen reading point" that stays fixed
    while the q = 0 photon moves. Every fixed slot I computed gives exactly 0: the vertex slot of G1
    or G2, and the internal vertex.
  - The nonzero result comes only from reading points that move with the insertion: the forest
    shifts at G1 and G2, plus the ⅓ weight at E.
  - The worker's sentence "The only zero is the reading point at the internal-photon vertices" is
    **WRONG as worded**. The bare vertex slots of G1 and G2 also give exactly 0, as the worker's own
    table shows. Correct statement: the only zeros are fixed reading points that do not move with
    the zero-momentum insertion. §2/App. C excludes all of them: inside a maximal forest for the
    screened graphs, not Bose symmetric, or not "determined by exterior couplings".
- **γ^μP_R as all-axial, and chiral variants.**
  - Treating every vertex as an axial coupling with a uniform ⅓ Bose sum is one reading.
  - A chirality-resolved reading is also possible: expand Π(1+γ5)/2, give each odd subset S of
    vertices weight 1/16, and read uniformly at the exterior axial vertices of S (internal ones if
    S has none). That puts 7/8 of the weight on the exterior legs, by symmetry still uniform, and
    1/8 on the internal vertices.
  - By linearity this gives x = (7/8)(16ζ₃/3 − 34/9) ≈ 2.30 with plain internal slots, or that value
    plus (1/8)(−2 − 2ξ), which is ξ-dependent, with forest-type internal slots.
  - Counting the internal vertices as axial couplings in the Bose sum gives a gauge-*dependent* x
    (table, last row). That is worse.
  - No chiral variant tried gives zero, except putting all weight on internal or fixed slots.
- **Full ST identity with Σ.**
  - The self-energy has no Y·TrY⁵ term at three loops (TrY³ = 0, and tadpoles vanish). So the
    q = 0 identity Γ^μ(p,p,0) = Y∂Σ/∂p_μ requires x = y = 0 for this charge structure. CONFIRMED.
  - Turning this into q_μΓ^μ ≠ Σ − Σ needs analyticity at q = 0 (index F6, ARGUED).
  - The violation is in x; y = 0 in the Bose row.
- **KKS 1990/92**: not obtained, UNVERIFIED (as in J14).

## 3. Removability: CONFIRMED (argued level)

- `local_terms.py`: the Bose-symmetrized ε^{μ1μ2μ3σ}(c·k)_σ vanishes. This is just ε AA∂A ≡ 0 for one
  abelian field, so no finite or evanescent (ε × local) three-photon counterterm exists. Correct.
- No lower-order counterterm carries TrY⁵: the fermion 2-point function has none below four loops,
  and the three-photon function has none, as just shown.
- A symmetric fermion term c_f ψ̄iD̸P_Rψ shifts the vertex and Σ together, so it cannot cancel x.
  This is the standard statement that symmetric counterterms preserve the identity. Correct.
- Charge redefinition: Y_f → Y_f(1 + a³xY_fTrY⁵) gives TrY′³ = 3a³x TrY⁴TrY⁵ ≠ 0. It changes the
  theory (non-universal, anomalous charges). Correct, argued.
- So the violation can only be removed by a finite non-symmetric counterterm a³x Y²TrY⁵ eψ̄A̸P_Rψ,
  as in BMHV. That contradicts the abstract's "does not modify the BRST identities at any loop orders".

## 4. Literature: effect NOT found in print; closest prior art MISSED by the worker

Sources were fetched into the scratchpad and treated as data.
- **Chen 2409.08099 (g5anchor).** This is the closest prior art and the worker does not cite it.
  - It reformulates Kreimer 1994 with anchor points at the ends of the maximal 1PI open VFF, the same
    as the forests here, plus the Bose E_Q average. The counterexample therefore applies to Chen's
    published prescription as well.
  - It explicitly says γ5-odd loops can sit inside overall-divergent amplitudes "contrary to what
    was expected in ref. [Kreimer:1993bh]".
  - It discusses *exactly this topology*, the CF-type correction to the fermion–gauge-boson vertex
    with the boson on the γ5-odd loop (its Fig. AxialVertexLoopGraphs(b)). It argues that this
    topology has no overall UV divergence, which agrees with our pole 0.
  - It also asserts that ε-suppressed pieces "drop in the 4-dimensional limit" for Case-A diagrams.
  - The worker's result shows that a vanishing pole is not enough. The finite O(ε) × pole remainder
    breaks the Ward identity.
  - Chen's assumption (l.390) is that the massless ε-parts of multi-gauge amplitudes are
    proportional to anomaly coefficients. TrY⁵ is not one. At (k, −k, 0) and O(ε⁰) the blob does
    vanish, so the assumption is not contradicted there, but the O(ε) part is TrY⁵ ≠ 0.
- **Bednyakov–Pikelner 1508.02680** (four-loop α_s with y_t, SM).
  - Reading-point ambiguity parametrized by R ∈ [1, 3]: types A/B/C for cutting at external or
    internal vertices.
  - "reading points at external vertices could spoil gauge invariance [KKS] ... finite parts of the
    (sum of) corresponding diagrams are not transverse if both Dirac traces are cut at the external
    vertices."
  - They advocate C (internal vertices).
  - So gauge-WI violations from external-vertex reading points in a non-anomalous Green function
    are already in print, at four loops.
- **Poole–Thomsen 1901.02749.** Weyl consistency conditions prove R = 3, "a reading whereby one cuts
  the traces at any of the internal vertices".
  - Structural parallel: here too, the bare internal or fixed vertex slots (G1, G2 and A are
    internal vertices of the full graph) give x = 0. The violation comes from the external-vertex
    weight (⅓ at E) and the forest shifts.
- **Davies et al. 1912.07624** (PRL 124, 071803). The task's ID 1910.08447 is an ATLAS paper.
  γ5 terms are fixed by Weyl-consistency relations; KKS is cited; there is no Kreimer-specific
  statement.
- **Jegerlehner–Tarasov hep-ph/0510308** (anomaly.tex) and hep-th/0602137: no reading-point or
  Kreimer discussion.
- **2603.05059** (thesis/review, 2026): "Kreimer's prescription is not fully self-consistent ...
  Ref. [BP] indicated that placing the reading points at external vertices can violate gauge
  invariance ... casting doubt on the symmetry-preserving properties". It cites
  Zoller:2015tha, BP, PT, Davies:2019onf, Davies:2021mnc, Herren:2021vdk, Chen:2023lus and
  Chen:2024zju.
- **Not found anywhere:** a three-loop, finite, ξ-independent Ward violation for Kreimer's literal
  Bose-summed forest prescription in an elementary vertex of an anomaly-free chiral U(1). Not
  checked: Zoller 2016, Davies:2021mnc, Herren:2021vdk, KKS.

**Verdict on novelty: OVERCLAIM as worded.**
- "First violation of a gauge Ward identity of a non-anomalous Green function in Kreimer's scheme"
  collides with BP 2015 §3 and the 2603.05059 summary.
- Defensible wording: "a three-loop, finite, gauge-independent Slavnov–Taylor violation produced by
  Kreimer's final (Bose-summed, forest-shifted) reading prescription, equivalently Chen's g5anchor,
  in the fermion–gauge vertex of an anomaly-free chiral U(1). It is a concrete instance of the
  external-vertex reading-point problem of BP/PT and of the Case-B loophole that Chen 2409.08099
  identifies but argues is harmless for this topology."

## Verdicts

| claim | verdict | basis |
|---|---|---|
| Kreimer-Bose x_const = 16ζ₃/3 − 34/9, no pole, no L, y = 0 | CONFIRMED | refM4, own normalization, factorized route |
| leg 3: −2/ε, L 6, 24ζ₃ − 25 + 2ξ, y −4 | CONFIRMED | refM4 |
| legs 1, 2: +1/ε, L −3, 41/6 − 4ζ₃ − ξ, y 2 | CONFIRMED | refM4 |
| all other F8 rows (vertex-slot, internal), i⁺ = i_I | CONFIRMED | refM4 |
| the fitted constant is right | CONFIRMED | two-loop −3/ε reproduced with no fit |
| 144/144 forest identification | CONFIRMED (implicitly) | my App. C rule reproduces every row; not re-run |
| D-dim ε = 4D ε for the Bose row | CONFIRMED (argument + f̂₀ = 0 computed) | 4D-ε not recomputed |
| "only zero is the internal-photon slot" | WRONG as worded | G1/G2 bare vertex slots also 0 |
| "Kreimer's equal Bose weights are the unique pole-free choice" | OVERCLAIM | fixed slots (G1, G2, int) are pole-free and give 0 |
| not removable by a symmetric counterterm; K^μ analogue ≡ 0; charge redefinition | CONFIRMED (argued) | |
| "counterexample to Kreimer's BRST claim" | CONFIRMED for the literal §2/App. C prescription; OVERCLAIM for "the scheme" | Fig. 18 and §3 fixed-reading-point readings give 0 |
| novelty | OVERCLAIM | BP 2015, PT 2019, Chen 2409.08099, 2603.05059 |

## Required revisions, by severity
1. **(Major) Literature.**
   - Add Chen 2409.08099: the same prescription, the same topology, and its "no overall divergence"
     argument for it.
   - Add BP 1508.02680 §3 (external-vertex reading points break transversality), PT 1901.02749
     (internal-vertex cut forced), 2603.05059, and the correct Davies ID 1912.07624.
   - Rewrite "New here" and the suggested wording as in §4 above. State that the result also falsifies
     the implicit claim in Chen 2409.08099 that this CF-type vertex topology is harmless at the
     finite level.
2. **(Major) Scope of "Kreimer's scheme".**
   - State in the abstract and result paragraph that the counterexample is to the literal §2/App. C
     final prescription.
   - Report that the Fig. 18 reading (blob as the maximal forest) admits internal-vertex reading
     points with x ≡ 0, and that Kreimer's own §3 fixed-reading-point argument gives 0 for every
     fixed slot.
   - The precise statement is an internal inconsistency between §2 (moving, Bose-summed points) and
     §3 (fixed point).
3. **(Moderate)** Correct "the only zero is the internal-photon slot" to "the only zeros are fixed
   slots (internal vertex, bare G1/G2 vertex)". Correct "unique pole-free combination" likewise.
4. **(Moderate)** Add the chirality-resolved variant (7/8 exterior + 1/8 internal: nonzero, and
   ξ-dependent with forest slots) and the all-five-axial Bose variant (ξ-dependent). This shows that
   no reasonable chiral reading rescues the scheme.
5. **(Minor)**
   - Record that the normalization constant is now derived, not just fitted (refM4 reproduces
     −3/ε at two loops from first principles).
   - Record that the counterterm graphs cancel identically (3δZ₁ − 3δZ₂), so bare = renormalized.
   - Keep the analyticity caveat (F6) explicit where q = 0 is turned into a statement about q_μΓ^μ.
6. **(Minor)** Weak point 4: the D-dim Gram projection matters only for rows with poles. The Bose row
   is projection-independent because f̂₀ = 0 (computed).

# Referee report: J9b / Track L7 (derivation/trackL/trackL_phat.tex, calc/trackL7)

Referee code: `calc/refL7/` (run_all.sh, about 2 min, under 200 MB, run under the shared lock). Nothing is imported from the worker's code or from trackL5/L6/refL5/refL6. I used only FORM 4.3.1 and Forcer.

## What I built independently

- **Feynman rules.** My own Euclidean rules (e^{-S}): vertex i γ̄^μ, propagator −i q̸/q², closed fermion loop (−1)·½tr₄.
  - Counterterm vertices are −δⁿ(δS).
  - Ratios to tree are F = G/(−i p̸̄) for ψ̄ψ, and G^μ = i(A γ̄^μ + B p̄^μ p̸̄/p² + C p̂^μ p̸̄/p²) for ψ̄Gψ.
- **Hat moments (`wg.py`).** This is a different derivation from the worker's (h, t) conditional rule. I use no L5/L6 table.
  - Write k_a = α_a p + x_a. Average exactly over Haar O(d−1) on p^⊥ with the O(N) Weingarten calculus.
  - The Weingarten function is solved symbolically as a class function on pairings.
  - Invariants used: tr Â^k = (m−1) + (1−η)^k and v·Â^k·v = η(1−η)^{k+1}, with Â = Π P̂ Π and v = Π p̂.
  - The result is exact in η; I truncate at O(η).
  - Check: Monte Carlo at d = 8, η = 0.3, 4M samples, 13 monomials up to degree 6, all within 1.5σ (`mc_check.out`).
- **Graphs and counterterms.**
  - Graphs written by hand: abelian rainbow, crossed, VP insertion and counterterm graphs.
  - Vertex graphs come from inserting the external photon on internal lines, in both kinematics, plus the external-vertex counterterm graph.
  - S₂ insertions into the ghost line and into R̄cψ in both kinematics.
  - Pure-gauge C₂C_A self-energy: the 3-gluon graph and an explicit d-dim YM gluon self-energy insertion. The YM gluon self-energy was computed exactly in d: transverse, pole (13/6 − ξ/2)C_A.
  - One-loop non-abelian vertex including the p̂^μ p̸̄ projector.
  - One-loop counterterms come from my own one-loop runs (singular part = −pole).
  - The finite kinetic counterterm (5+ξ)/6 is re-derived from the zero-momentum Ward identity (A − F = (5+ξ)/6).
  - The finite S₂ photon counterterm −⅓k̄²ḡ is re-derived from transversality.
  - Two counterterm conventions:
    - **SW:** 2312.11291 abelian, no transverse finite piece.
    - **BM:** 2004.14398 non-abelian, extra (5/6)S₂ S̄_GG. This is the worker's convention.
- **L-dependence.** All runs are at Q² = 1. L is restored by dimensional scaling (n-loop integral ∝ (Q²)^{−nε}), so locality including L/ε terms is checked (`ana_L.out`).

## Literature used

- 2312.11291 (Stöckinger–Weisswange), App. B: abelian two-loop singular and finite counterterms at **general ξ**.
- 2109.11042 (Paper I), at ξ = 1.
- KS 2504.06080 §4.1, at ξ = 1.
- BM 2004.14398: one-loop counterterms, and the remark after its "Alt" self-energies.

## Verdicts

1. **Structural claim [P]: no evanescent fermion-sector counterterms at any order in this model — CONFIRMED (argument correct), not new.**
   - The P_L X P_R argument with X built from barred γ's is sound, given three conditions:
     - right-handed barred interaction;
     - d-dim kinetic term;
     - no evanescent fermion counterterms chosen at lower orders. This is an induction that also excludes optional evanescent finite counterterms.
   - BM 2004.14398 makes the same point: with a symmetrized d-dim interaction a ψ̄∂̸̂P_Rψ counterterm would appear, with the chosen one it does not.
   - 2109.11042 states that the fermion functions get "only purely 4-dimensional right-handed corrections".
   - With Yukawas or scalars the argument does not apply; the worker says so.

2. **O(η) locality [S] — CONFIRMED for every function and colour I recomputed; UNVERIFIED for the rest.**

   Confirmed (my code). Every entry is pole-free at O(η), including L/ε, at symbolic ξ:

   | Function | Colours | Kinematics / structures |
   |---|---|---|
   | ψ̄ψ | C₂², C₂C_A, C₂S₂ (C_A², C_AS₂ are zero) | — |
   | ψ̄Gψ, A and B | C₂², C₂S₂ | both kinematics |
   | R̄cψ | C_AS₂ | both kinematics |
   | ghost | C_AS₂ | local poles |

   - The cancellation is non-trivial:
     - ψ̄ψ C₂²: 5/5 graphs have O(η) poles.
     - ψ̄ψ C₂C_A: 5/5.
     - vertex C₂²: 10/11 in each kinematics.
     - R̄cψ C_AS₂: 2/2.
   - Sensitivity check (`sens.out`): with the evanescent counterterm removed I get exactly the worker's −(7ξ²+6ξ+7)/(180ε) C₂S₂ in ψ̄ψ and −(2ξ+1)/(216ε) C_AS₂ in R̄c(p)ψ(0). The ghost difference also equals the worker's sens.out at L = 0.
   - One-loop non-abelian vertex: A₁, B₁, C₀ (the p̂^μ p̸̄ structure) in both kinematics equal the worker's numbers, including O(ε). So the 3-gluon vertex, the C projector and the ghost-gluon vertex with p̂ are checked at one loop.
   - **UNVERIFIED (still single-code):**
     - two-loop ψ̄Gψ in C₂C_A, C_A², C_AS₂ (non-abelian vertex graphs);
     - two-loop R̄cψ in C₂C_A and C_A², i.e. the pure-gauge locality of R̄cψ.

     The η machinery shared with these is now independently validated, so a systematic error is unlikely, but these numbers have not been recomputed.

3. **General-ξ η⁰ poles [S] — CONFIRMED where recomputed. The abelian rows are not new.**

   | Function | Colour | My pole | Literature |
   |---|---|---|---|
   | ψ̄ψ | C₂² | −ξ²/(2ε²) + (ξ−2)(5ξ+9)/(24ε) | = 2312.11291 |
   | ψ̄ψ | C₂S₂ | (93ξ²−16ξ−157)/(720ε) | = 2312.11291 |
   | ψ̄ψ | C₂C_A | −ξ(ξ+3)/(4ε²) − (3ξ²−36ξ−181)/(72ε) | = KS at ξ = 1 |
   | ψ̄Gψ (both kin.) | C₂² | −ξ²/(2ε²) + (ξ²−9ξ−9)/(12ε) | = 2312.11291 |
   | ψ̄Gψ (both kin.) | C₂S₂ | (24ξ²−3ξ−1)/(180ε) | = 2312.11291 |
   | ψ̄Gψ | B | no pole | — |
   | R̄cψ (both kin.) | C_AS₂ | ξ(9ξ−1)/(144ε) | ξ = 1 gives 1/18, = KS's S₂/9 at C_A = 2 |

   - In ψ̄ψ, 2312.11291 sums its invariant and breaking counterterms.
   - My one-loop R̄cψ pole ξC_A/(2ε) equals the singular part of KS's one-loop counterterm −ξC_A(1/(2ε) + 1/4).
   - The ψ̄Gψ C₂C_A/C_A²/C_AS₂ rows and the R̄cψ C₂C_A/C_A² rows are UNVERIFIED by me (η⁰ parts are two-code from L6).
   - **The note's "general ξ" framing is wrong for the abelian rows: C₂² and C₂S₂ are reproductions of 2312.11291 App. B, not new results.**

4. **Ghost Y ∝ (ξ²−1) [S] — CONFIRMED (now two codes).**
   - X pole (BM convention) = −1/(4ε²) + (9ξ²+175)/(288ε).
   - Y pole = (ξ²−1)[1/(144ε²) + 17/(1728ε)].
   - Y finite at L = 0 is −(311ξ²+1536ξ−4727)/20736, and the Y L¹ coefficient is (7ξ²+8ξ−31)/288. Both equal the worker's.
   - Y does not depend on the transverse finite convention. X does: the SW convention gives (9ξ²−5)/(288ε).
   - Sign: with the ghost line normalized by Z̃₃ = 1 + aC_A(3−ξ)/(4ε), my X has the worker's sign. At ξ = 1, C_A = 2, X equals KS's S₂ c̄□̄c magnitude.
   - Caveat the worker should state: this "evanescent two-loop ghost counterterm" is conditional on BM's one-loop choices (purely 4-dim finite counterterms, (S₂/3ε)Ḡ∂̂²Ḡ). Adding optional evanescent finite one-loop counterterms would change it.

5. **ST identity, S₂ colours [S] — C₂S₂ CONFIRMED; C_AS₂ UNVERIFIED.**
   - Abelian Ward identity at ψ̄(p)A(p)ψ(0), η⁰, kinetic counterterm needed = A + B − F (`ana_st.out`).
   - **SW convention:**
     - finite −(3ξ²+519ξ+4558)/1440 Y⁴ and +(471ξ²−92ξ+1221)/43200 TrY²Y²;
     - pole −ξ(3ξ+17)/(24ε) Y⁴ and +(3ξ²+4ξ+153)/(720ε) TrY²Y².
     - These equal 2312.11291's S_fct² and S_sct,break², both finite and breaking-pole parts, at all ξ.
   - **BM convention:** (471ξ²−92ξ−16779)/43200, i.e. minus the worker's/E11 K[C₂S₂].
   - The two conventions differ by a ξ-independent 5/12. This comes only from BM's transverse finite counterterm (5/6)S₂S̄_GG, which the abelian 2312.11291 does not use. The note should say this explicitly whenever K[C₂S₂] is compared with the abelian literature.

6. **Finite O(η) parts — CONFIRMED where recomputed.**
   - At L = 0, plus the L¹ terms, my numbers equal `analysis.out` (e) exactly for:
     - one-loop ψ̄ψ, vertex (both kinematics) and R̄cψ (both kinematics);
     - two-loop ψ̄ψ C₂², C₂C_A, C₂S₂;
     - two-loop vertex C₂², C₂S₂, A₁ and B₁, both kinematics;
     - two-loop R̄cψ C_AS₂, both kinematics.
   - Values include ζ₃ and use Forcer's MS-bar normalization.
   - The C₂S₂ entries need the BM transverse counterterm. With SW's convention the constants differ, e.g. ψ̄ψ: −(347ξ²+281ξ−1828)/5400.
   - Also: the one-loop BMHV amplitude in the 2109.11042 TeX (a commented block) gives O(η) = (ξ−1)/6. This agrees with both codes; that paper's draft "finite part" line is inconsistent with its own amplitude.

## Required revisions

1. Cite 2312.11291 App. B. State that the C₂² and C₂S₂ fermion-sector general-ξ poles (and the finite and breaking counterterms) are published and reproduced, not new. Restrict "general ξ, new" to:
   - C₂C_A and C_A² of ψ̄Gψ;
   - R̄cψ;
   - the C_AS₂ entries;
   - the ghost Y term.
2. Cite BM 2004.14398 (remark after the "Alt" self-energies) and 2109.11042 for the structural statement. Present item 1 as a known consequence of the right-handed barred interaction, with the induction assumption stated (no evanescent fermion counterterms at lower orders, including optional finite ones).
3. Ghost Y: say that it is conditional on BM's one-loop counterterm choices (4-dim finite counterterms, evanescent (S₂/3ε)Ḡ∂̂²Ḡ). Say that X, unlike Y, depends on the transverse finite convention (SW convention: X₁ = (9ξ²−5)/288).
4. Item 5 and E11: state that K[C₂S₂] differs from the abelian 2312.11291 value by 5/12, caused only by BM's (5/6)S₂S̄_GG. Do not mix the two conventions.
5. Tag status by colour: everything in the "Confirmed" table of verdict 2 is two-code. Pure-gauge two-loop ψ̄Gψ (C₂C_A, C_A²), C_AS₂ ψ̄Gψ, and pure-gauge R̄cψ at O(η) remain single-code.
6. Minor: in the weak-points section, "non-local poles" in sens.out for the ψ̄ψ and R̄cψ sensitivity runs are L-free. They are non-local only because p̂²/p² × p̸̄ is non-polynomial. Say so, since sens.out prints "L in poles: False".

## Proposed index status

- **E19 (new), J9b/L7:**
  - Structure: ESTABLISHED as a known statement (cite BM 2004.14398, 2109.11042).
  - O(η) locality and finite parts: ESTABLISHED (two codes, calc/refL7) for every entry in the "Confirmed" table of verdict 2, plus the one-loop non-abelian vertex including C₀. SINGLE-CODE for two-loop ψ̄Gψ C₂C_A/C_A²/C_AS₂ and R̄cψ C₂C_A/C_A².
  - Poles: C₂²/C₂S₂ rows are literature (2312.11291) reproduced by two codes; C₂C_A ψ̄ψ is two-code; R̄cψ C_AS₂ is two-code; the other non-abelian rows are η⁰ two-code from L6.
  - R: derivation/trackL/referee_report_phat.md (calc/refL7).
- **E8 ghost S₂ general ξ, X and Y:** ESTABLISHED (two codes), with the convention caveat of revision 3.
- **E14 / E11 update:** C₂S₂ ST violation = K + B confirmed (two codes, and equal to 2312.11291 in the SW convention, offset 5/12). C_AS₂ ST violation SINGLE-CODE.
- **J9:** ψ̄ψ and R̄cψ (C_AS₂) at p̂ ≠ 0 DONE (refereed). ψ̄Gψ abelian colours DONE. Still open:
  - pure-gauge R̄cψ and non-abelian ψ̄Gψ at O(η): second code;
  - ghost/ρ vertices;
  - gauge-sector evanescent counterterms at general ξ;
  - everything else as the worker lists.
- **J5:** the worker's statement (fermion-sector J9 input zero) is acceptable with the attribution of revision 2.

No worker files were edited, nothing was added to git, and the index was not edited. The FORM/python processes running on the machine under compute.lock (calc/trackJ13c, runs.py) belong to another agent; none of mine are left running.

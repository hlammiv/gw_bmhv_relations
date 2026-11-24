# Referee report: B9g / J4c, algorithmic grouping rule R_j

Worker note: `derivation/trackB/trackB_grouping_rule.tex`. Worker code: `calc/trackJ4c/`.
Referee code: `calc/refJ4c/`. It is written from scratch and imports nothing from `calc/trackJ4c` or from any other worker module.

- Run: `run_all.sh`, one locked job, about 1 min of CPU.
- Outputs: `r3_combine_d3.out`, `r3_combine_d4.out`, `r4_rule_G.out`.

## What I did

1. **Own integrand.** I wrote a new BMHV Dirac engine in FORM (`r1_lib.h`).
   - Bar and hat gammas form a graded tensor product. γ5 anticommutes with bar gammas and commutes with hat gammas; the hat gammas are moved to the right.
   - The trace is tr_bar · tr_hat / 4. A single leftover γ5 gives an ε tensor contracted with at most three vectors, so it vanishes.
   - Feynman rules are Peskin–Schroeder. The gluon, ghost and three-gluon parts use d-dimensional internal indices.
   - The Ward violation is built from its definition, W = V_B(p,p) − ∂A/∂p, with B and derivative insertions on every fermion propagator. The site factor is not used as input.
   - The counterterm 2-point line is generic: kinetic counterterm i(δ₂ + c_f) k̸̄ P_R, its B partner iδ₂, and the vertex's own derivative.
2. **Hat moments.** These come from my own isotropic-tensor pairing code (`r0_hattable.py`), on the transverse space of dimension d − 1 with the hat subspace of dimension d − 4. Its entries agree with the older refJ4b table, e.g. HR(1,1,0).
3. **Direct evaluation.** All two-loop graphs (rainbow, crossed, three-gluon, gluon + ghost loop) and the one-loop counterterm graphs were evaluated exactly at p ≠ 0 with Forcer.
   - Normalisation: MS-bar, e^{εγ} per loop, ζ₂ kept.
   - The log is restored from the (p²)^{−2ε} and (p²)^{−ε} scaling of the two kinds of graph.
   - Forcer expansion depths 3 and 4 give identical output.
4. **Counterterms generated, not typed in.**
   - δ₂ = −ξC_F/ε.
   - δ₁ = −[ξC_F + (3+ξ)C_A/4]/ε: the abelian-type graph gives ξ(C_F − C_A/2) and the non-abelian graph gives (3/4)(1+ξ)C_A.
   - Ghost sign: k·Π·k ∝ (κ − 1), so κ = 1 in my convention; with it, transversality holds through ε³.
   - Gauge-loop/chiral-fermion pole ratio = −(13 − 3ξ)/4, as standard.
   - c_f = x⁽¹⁾ = (5+ξ)/6 with y⁽¹⁾ = 0.
5. **The rule on one group.** I implemented R_j from the note's written description for the gauge-loop group G (`r4_rule_G.py`):
   - inner gluon + ghost self-energy exact in d at d-dimensional q;
   - forest counterterm −K;
   - soft-region scan (empty for this group);
   - 4D fixed-mode outer tadpoles;
   - the lemma −c₀ − c₁/2.

## Verdicts

| Claim | Verdict | My numbers |
|---|---|---|
| Abelian fermion reproduced (Y⁴) | CONFIRMED (direct, independent) | x[C_F²] = −ξ(17+3ξ)/(24ε) − (3ξ²+519ξ+4558)/1440, y = 0, no L, no ζ₂. Paper II − mine = 0. This calibrates my pipeline. |
| Y²TrY², photon N with no hand grouping | UNVERIFIED by me | Not recomputed. These are already ESTABLISHED as values (B9). What is new is only that the worker's automatic code reproduces them. |
| New total x[C_F C_A] | CONFIRMED | −(3ξ²+9ξ+110)/(72ε) + (4913+369ξ−12ξ²)/2160 (ξ = 1: −61/(36ε) + 527/216). Worker − mine = 0 identically in ξ; y = 0; no L; no ζ₂. |
| Three-gluon group, each of 2 sites | CONFIRMED | −(1+ξ)(5+ξ)/(16ε) + (209−76ξ−25ξ²)/288 for both sites; y = 0 |
| Gauge-loop group | CONFIRMED, direct and by my own implementation of the rule | Direct: −5(13−3ξ)/(72ε) + (45ξ²+219ξ−74)/432. Rule: c₀ = 5(13−3ξ)/(36ε), c₁ = −5(13−3ξ)/(36ε) − (45ξ²+219ξ−74)/216, pole(c₀+c₁) = 0, x = the same value. |
| Crossed C_A part (−½ × abelian crossed groups) | CONFIRMED | ξ(5+ξ)/(12ε) + (23ξ²+69ξ+358)/360 |
| One-loop Feynman-rule checks (δ₂, Z_{1F} C_A part −(3+ξ)/4, ghost fixed by transversality, Z₃ C_A part 13/6 − ξ/2) | CONFIRMED | As listed. My ghost sign convention gives κ = +1, theirs κ = −1: only the convention differs. |
| −K_γ = BMHV singular counterterm; bijection, including the C_F − C_A/2 / C_A/2 split of δ₁ | CONFIRMED | Holds by definition and by bookkeeping. Numerically, the per-group direct values with the split δ₁ reproduce the worker's groups. |
| Comparison with E14 (x ≠ K) | CONFIRMED (arithmetic) | K[C₂C_A](ξ=1) = −1181/216 and B = 1/36, so −(K+B) = 1175/216; x_fin = 527/216. The abelian limit x_fin[C_F²] = −K[C₂²] also holds. |
| Pointwise finiteness at two loops, ω′ < 0 [P] | CONFIRMED as an argument; no counterexample found | The proof is only sketched for the sub-region "subgraph containing j hard, rest soft" (see revision 2). |
| P-term for ω′ ≥ 0; H1 at non-exceptional p; uniqueness up to finite parts | CONFIRMED as arguments (not recomputed) | — |
| Region completeness | UNVERIFIED; correctly tagged [C] | The totals agree. |
| Own violation of singular counterterms = 0 | CONFIRMED in my direct code | With the bar kinetic counterterm δ₂ k̸̄ P_R and its B partner δ₂, the own violation is exactly −i c_f γ̄ P_R. The pair cancels for δ₂. |
| Soft + c_f F_mis = 0 | UNVERIFIED by me | Not reimplemented. My c_f F_mis pole is −ξ c_f/ε, which agrees with the worker's −ξ(5+ξ)/(6ε). |
| Three loops (weights 1, ½, ⅓) | UNVERIFIED; correctly tagged [C] | — |

### Attack on pointwise finiteness (no counterexample at two loops, non-exceptional p)

- **Tadpole subgraphs.** The four-gluon and ghost seagulls on a gluon line are p- and q-independent quadratic tadpoles. Their large-r expansion has no degree −4 term, so K = 0. This is consistent with DR = 0, and nothing is subtracted.
  - A log-divergent scaleless tadpole cannot be γ_j at two loops. γ_j always has q or p flowing through it.
- **Overlapping divergences.** For the crossed graph with the site on the middle line, both divergent vertex subgraphs contain j, so F_j = {∅}. At fixed mode their degree is −2 and the group is finite. The worker's c₀ = 0 there, and my direct crossed total agrees.
- **Exceptional momenta.** Here the prescription genuinely fails, and the worker restricts it correctly.
  - The worker's own hard-region (p = 0) value for the rainbow inner-site group has pole(c₀ + c₁) = ξ(5+ξ)/(6ε) ≠ 0 (worker number; I did not recompute it).
  - So at p = 0 the group is not finite.
  - The rule must not be applied to zero-momentum (E14-type) kinematics without the soft-region terms.
- **Three loops.** Subgraphs containing j with ω_γ ≥ 2 (photon-type) give unsubtracted log outer divergences. These are claimed to be exact powers [C]; untested.

## Required revisions

1. **State the scheme of the new number in the note and the index.**
   - Counterterm content: MS singular counterterms at d-dimensional external momenta, i.e. δ₁ with C_A part −(3+ξ)/(4ε), d-dimensional covariant gauge-loop δ₃, bar chiral δ₂ with its B partner.
   - The one-loop finite counterterm is c_f C_F ψ̄ i∂̸̄ P_R ψ only. There is no finite gauge-vertex counterterm (the index's n_V = 0 convention). Normalisation is MS-bar e^{εγ} per loop.
   - Say explicitly that x[C_F C_A] changes if a finite fermion–gauge vertex counterterm with a C_A part is used.
2. **Proposition "pointwise finiteness".** Add the sub-region argument to the two-loop proof: q̄ → ∞ with the complement of a subgraph γ ∋ j soft. Its degree is ω_γ − 2 < 0 for vertex- and self-energy-type γ. At present it appears only in the three-loop section. Keep [P] only with that sentence added.
3. **IR finiteness of the inner part.** Add the condition that no external leg of γ_j carries zero momentum. It holds here, but it is needed for the gauge-vertex STI object mentioned in J4.
4. **Weak point (1).** Can now say that an independent integrand (refJ4c: own Feynman rules, FORM/Forcer) reproduces every new group and the total.
5. **Colour sign.** The note says "(i/2)C_A C_F (P&S rules)" for the three-gluon graph. The sign depends on the leg orientation of f^{abc}. State the orientation; with mine (legs k, l, −k−l incoming, chain t^c t^b t^a) it is −(i/2)C_F C_A.
6. **Process.** The note should not claim lock compliance for the unlocked ~40 s debug runs. They are already disclosed in the report; keep that.

## Status for the index

- **B9.** The proposed replacement text is acceptable with revisions 1–3. Status:
  - "algorithmic grouping R_j: computed [S]";
  - Paper II Y⁴ reproduced (worker; Y⁴ also independently re-derived directly by refJ4c);
  - "new spectator-current x[C_F C_A] = −(3ξ²+9ξ+110)/(72ε) + (4913+369ξ−12ξ²)/2160 ESTABLISHED (two codes: J4c rule + Track H direct; refJ4c own-integrand Forcer direct, group by group)";
  - "rule independently re-implemented by the referee for the gauge-loop group only";
  - region completeness [C]; three loops [C].
  - Replace "SINGLE-CODE (worker), not refereed" with "refereed (calc/refJ4c)".
- **J4.** "General grouping prescription: DONE (J4c, refereed); non-abelian test DONE (C_F C_A spectator current, confirmed by refJ4c). Remaining: three-loop weights and mixed terms (TrY⁷-type), proof of region completeness, an independent re-implementation of the rule for the soft-region groups (T, Rr22), C_A², gauge-vertex STI object."
- **Summary line (B9).** "algorithmic grouping (J4c), abelian plus one non-abelian test, two loops [refereed]".
- **B5.** The optional sentence ("soft + c_f F_mis = 0 computed automatically") is fine, as worker-computed; the referee did not recompute it.

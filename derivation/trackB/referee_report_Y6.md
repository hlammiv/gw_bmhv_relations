# Referee report: J4y6, x[Y⁶] at three loops by the subtracted mode rule

- **Worker note:** `derivation/trackB/trackB_Y6.tex` (+ `trackB_Y6_appA.tex`)
- **Worker code:** `calc/trackJ4f/`
- **Referee code:** `calc/refJ4f/` (entry points `run_xi1.sh`, `run_rule_xi.sh`, `run_soft.sh <xi>`, `lenore_submit.sh`; FORM/Forcer results cached in `fw/`, group values in `fw/st_1/`, `fw/st_xi/`).

## Independence

Nothing in `calc/refJ4f/` imports or calls worker code. The worker's JSON value records (`y6_rule_values.json`, `y6_direct_xi1_values.json`) are read as data, by `compare.py` and `total_rule.py`, only to compare against. The FORM conventions (Feynman rules, the site factor, the Minkowski→Euclid translation, the projectors P1/P2) follow the earlier referee code `calc/refJ4e/rpipe.py`. I re-validated them here at one and two loops (`val2_xi.out`).

| Piece | Referee implementation (file) | Worker's | Different? |
|---|---|---|---|
| Three-vector rank-3 bar-moment table for the direct side | Wick pairings of Gaussian matrices plus Wishart matching (`wmom3.py`) | Projector equations | Yes |
| r-dependent table for the rule's inner loops at d-dimensional q | Same Gaussian method on the joint block, three bar-⊥ coordinates plus the w direction; no rank-3-in-(N−1) step and no single-vector average | App. A chain | Yes |
| Subgraph and forest enumeration, generated counterterms K R̄γ, locality checks | `gr.py` | — | Own code |
| Rule mode: p = 0, change of variables so the site momentum is q, outer lines contracted, 2-valent vertices merged, outer 4D integral, lemma | `rp.rule_piece` | — | Own code |
| Soft regions: every proper 1PI SE segment H of a forest term containing the site; h_H(s)·S(p) | `soft.py` | — | Own code |
| c_f/x^(2) terms B, B′, M1, F2, T2 | `y6.py others` | — | Own code |

Still shared with the worker: Forcer as the scalar integrator, and the definitions (Paper II's scheme: c_f at zero momentum, counterterms truncated at ε⁰, the Ward-violation projectors).

Checks of the moment tables (`wmom3.out` content printed by `python3 -I wmom3.py`):
- the rank = N identity;
- the two-vector entries equal `refJ4e/wmom.py` (closed-form Wishart MGF, another method), 29/29;
- Monte Carlo at N = 7 for three vectors, within 1–2 %;
- Monte Carlo of the rule table at N = 6 in an explicit 3 + 1 block, within 2 %.

## Cost

- **Local** (shared lock, one thread, 2 GB):
  - all 50 groups direct at ξ = 1: about 1.5 min in total (Forcer three-loop runs of about 2 s each);
  - all 50 groups by the rule with soft regions, at ξ = 1 and at symbolic ξ: about 1 h in total;
  - three general-ξ three-loop direct groups: about 11 min each, 0.8 GB.
- **Lenore:** ten general-ξ direct jobs, `J4y6ref_dir_<graph>`, one per graph with five sites each, about 10 core-hours estimated. They are **queued but had not started** when this report was written, because the queue is congested (see "Pending").

## Referee numbers

### Validation at one and two loops (`val2_xi.out`, general ξ)

- x^(1) = (5+ξ)/6 and y^(1) = −2(ξ−1)ε/3.
- K Σ₁ = K V₁ = iξ/ε.
- All six two-loop groups computed directly equal the refJ4e/J4d values. By my rule, five of them equal direct. The sixth, rainbow s1, has a soft region: its hard-only value differs from direct by exactly the soft region −c_f F_mis, as expected.
- x[Y⁴] = −ξ(3ξ+17)/(24ε) − (3ξ²+519ξ+4558)/1440, with y = 0. This is Paper II; the difference is 0.

### Generated two-loop counterterms (`fw/ct_xi.json`; δ = iκ)

**Kinetic.** Summed over rainbow, crossed and the one-loop SE with c_f^(1):
- δ = ξ²/(2ε²) − (5ξ²−ξ−18)/(24ε) = ξ²/(2ε²) − (ξ−2)(5ξ+9)/(24ε).

**Vertex.** Summed over all zero-momentum insertions:
- δ_v = ξ²/(2ε²) + (9+9ξ−ξ²)/(12ε).

Both equal Paper II's S²_sct (invariant part plus breaking −ξ(17+3ξ)/(24ε)). Every pole is L-free, and no vertex counterterm has a pole in the p̄p̄-slash structure.

### Overlapping-forest groups g051324 s0 and s4

The subgraphs avoiding the site are V(1,3), Σ_cr(1,4) and V(2,4); V(1,3) and V(2,4) overlap. There are four forest terms, {}, {V₁₃}, {Σ}, {V₂₄}. These are found by my enumeration, which also finds that overlaps occur only in these two of the 50 groups.

At ξ = 1:

| | x | y |
|---|---|---|
| direct (Forcer three-loop) | −2/(9ε²) + 7/(27ε) − 2/81 | 0 |
| rule (hard; no soft region exists) | −2/(9ε²) + 7/(27ε) − 2/81 | 0 |

The rule's large-s coefficients are:
- c₀ = 2/(3ε²) − 1/(3ε);
- c₁ = −4/(3ε²) − 2/(9ε) + (18ζ₂−97)/27;
- c₂ = 2/(3ε²) + 5/(9ε) − (36ζ₂−295)/54.

(H2): Σ c_j s^{−jε} is pole-free for every ln s.

At general ξ, direct (11 min locally) and rule agree identically in ξ, for both s0 and s4:
- x = −ξ²(3ξ+13)/(72ε²) + (81ξ³+953ξ²+1256ξ−1170)/(4320ε) + (51552ξ³ζ₃ + 2303283ξ³ + 579168ξ²ζ₃ + 9254075ξ² + 1396512ξζ₃ − 6094947ξ − 2027232ζ₃ − 6716811)/50803200;
- y = 0.

Both equal the worker's rule value. The crossed-SE counterterm with its overlapping vertex subtractions is
- K R̄ Σ_cr = i[−ξ²/ε² + (10ξ²+20ξ−18)/(24ε)] (= i(ε−2)/(2ε²) at ξ = 1).

### All 50 groups

**ξ = 1** (`compare_xi1.out`, `y6_total_rule_xi1.out`):
- Referee direct equals the worker's rule and the worker's direct for all 50 groups, in x and y including L, L², ζ₂ and ζ₃.
- Referee rule (hard + soft) equals referee direct for all 50.
- Hard-only, the rule equals direct for 39 groups. The other 11 are exactly the worker's soft groups.
- The referee soft scan finds **20 leading soft regions in 11 groups**, the worker's count and groups. Nine have a one-loop hard part (j = 0). Eleven have a hard crossed or rainbow two-loop H with a one-loop d-dimensional inner part (j = 1); these occur in g051324 s1–s3 and g051423 s1–s3.
- (H2): the large-s form, hard + soft, is pole-free in ln s and L for all 50 groups. Hard-only, it fails for exactly the 11 soft groups.

**General ξ** (`y6_rule_xi.out`, `y6_total_rule_xixi.out`):
- The referee rule (hard + soft) equals the worker's rule value identically in ξ, x and y, for **all 50 groups**.
- (H2) holds for all 50.
- Referee direct at general ξ, local so far: g051324 s0, s4 (overlapping) and g051324 s1 (kite with two soft regions, one of them j = 1). All three equal the rule identically in ξ.
- The other 47 are in the lenore jobs.

**The other terms at ξ = 1** (`y6_others_xi1.out`). Each equals the worker's value:

| term | x |
|---|---|
| B | −1/(2ε) + (120L−143)/36 (y = 20/3; the worker's note gives x only) |
| B′ | 3/2 |
| M1 | −1/(2ε²) + (12L−19)/(12ε) + (−72L²+324L+36ζ₂−287)/72 |
| F2 | 127/27 |
| T2 | 5/(6ε²) − (30L−217)/(36ε) + (15L²−217L−15ζ₂+561)/36 |

**Totals:**
- The sum of the 50 A groups is −(3L−8)/(18ε) + …, which is non-local, as stated.
- **Direct total at ξ = 1** = **rule total at ξ = 1** = 1/(3ε²) + 79/(18ε) + 775/54 + (58/9)ζ₃, with y = 0.
- I read Paper II myself (`papers/2312.11291_Stockinger/src/main.tex`, Eqs. BfermionBreak, AfermionBreak, FfermionBreak):
  - the (Y_R⁶)_ij coefficients are B = −1/3, A = −79/18, F = −775/54 − (58/9)ζ₃;
  - the breaking enters S³_sct as −(B/ε² + A/ε) ψ̄ i∂̸̄ P_R ψ and S³_fct as −F ψ̄ i∂̸̄ P_R ψ.
  - The sign map x = −B/ε² − A/ε − F is the one that reproduces the two-loop x^(2)[Y⁴] from S²_sct and S²_fct.
  - **Difference 0.**
- **Rule total at general ξ** = the worker's formula identically (difference 0).
- **Literal recipe** (all weights 1, referee code): x_lit − x = (3L−8)/(18ε) + (−6L²+194L+6ζ₂+928ζ₃−373)/72 at ξ = 1. The double pole agrees and the single pole is non-local, as the worker states.

## Verdicts

1. **x[Y⁶] at ξ = 1 = Paper II** (poles, rational part, ζ₃). **CONFIRMED.**
   - It is reproduced by the referee's direct sum, with no rule involved, and separately by the referee's rule.
   - The Paper II coefficients and sign map were read from the source.
2. **General-ξ x[Y⁶] formula.** **CONFIRMED as a second rule code.**
   - The referee rule (own moment table, own forests and counterterms, own soft regions) gives the worker's polynomial identically, group by group.
   - The direct check at general ξ is so far 3/50 referee groups, all equal, plus the worker's own 1/50.
   - It is still not externally anchored away from ξ = 1.
3. **Rule = direct, 50/50 at ξ = 1.** **CONFIRMED** by the referee's direct computation and the referee's rule.
   - The worker's 10/10 at ξ = 2 against the J4d engine was **not recomputed** at ξ = 2. It is implied by the referee rule = worker rule identity in ξ together with the 3 general-ξ direct groups only for those groups, so it is UNVERIFIED as stated.
4. **(H2) pointwise at large s for all 50 groups**, including the overlapping and kite groups. **CONFIRMED** [S].
   - The poles cancel between hard and soft for exactly the 11 soft groups.
   - The general three-loop argument remains [C]; nothing here proves it.
5. **Overlapping restricted subgraphs only in g051324 s0, s4.** **CONFIRMED.**
   - Rule = direct for these groups at ξ = 1 and at general ξ.
6. **20 soft regions in 11 groups; region completeness.** The count and groups are **CONFIRMED** by an independent scan.
   - Completeness is tested by rule = direct (50/50 at ξ = 1; 3 groups at general ξ, one of them with a j = 1 soft region). It remains [C].
7. **Generated two-loop counterterms = Paper II S²_sct at general ξ; one-loop −ξ/ε.** **CONFIRMED.**
8. **B, B′, M1, F2, T2 values; the A-sum non-locality; the literal-recipe single pole (3L−8)/(18ε).** **CONFIRMED** (ξ = 1).
9. **The bar-moment table at d-dimensional q (App. A).**
   - **Not checked** line by line as a derivation.
   - The *result* is CONFIRMED indirectly: a differently derived r-table in the referee rule reproduces every worker rule value at general ξ.
   - The [P] tag on the derivation should stay the worker's claim, unrefereed.
10. **The worker's general-ξ direct jobs J4f_dirg.** Not part of the report's verified content.
    - The lenore queue shows g021435, g021534 and g031425 *pending again*: they were re-queued after the first `done`.
    - The note's "1/50 done" status is the worker's.

No claim was refuted.

## Required revisions

1. **Status lines.** Replace "Not refereed" (header, Sec. "Status", weak point 6, Summary item 1) with "refereed (`referee_report_Y6.md`, referee code `calc/refJ4f/`)". Then:
   - **Summary item 1:** "single code" becomes "two codes for the rule (worker, referee) at general ξ; at ξ = 1 also an independent all-direct sum = Paper II".
2. **Summary item 3 / status table, "rule = direct".**
   - Add: "referee direct 50/50 at ξ = 1; referee rule (hard + soft) = referee direct 50/50 at ξ = 1".
   - Add: "general ξ: g051324 s0, s4, s1 and g031524 s0 (worker) direct = rule".
   - State that the remaining general-ξ direct groups are pending, in both the worker's and the referee's lenore jobs.
3. **Weak point 1.** Rule and direct share the term generation. Add that a second, independent term generation (referee) reproduces every group at ξ = 1 and every rule group at general ξ. What remains shared:
   - Forcer;
   - Paper II's scheme definitions (c_f placement, truncation at ε⁰, the projectors).
4. **App. A.** Keep [P] for the derivation as the worker's. Add: "the result is checked by a differently derived table (Gaussian/Wishart matching on the joint 3 + 1 block, `calc/refJ4f/wmom3.py`), through the agreement of all 50 rule groups at general ξ".
5. **Sec. "Cost".** The worker's direct jobs took about 55 min per group at ξ = 1 (the `sec` field of the JSON), most of it generating the moment table. The referee's pipeline does the same groups in about 2 s each, with a cached table. This is not an error, but it is worth stating that the cost is table generation, not Forcer.
6. **Lenore bookkeeping.** The worker's report says g021435, g021534 and g031425 general-ξ jobs were re-queued after OOM. On lenore these three appear in `pending` again, at the time of this report. Their result files must not be counted until collected; the note's "1/50 done" should be updated only from collected files.
7. **Optional.** The B class has y = 20/3 at ξ = 1, cancelling against the A groups and the other terms. Giving y for the classes, alongside x, in Sec. "The other terms" would make the y = 0 total checkable from the note.

## Status each index entry should get

- **B9, J4f update:**
  - x[Y⁶] by the rule at general ξ, with the worker's formula: **[S][R]**, two rule codes, identical in ξ.
  - At ξ = 1 = Paper II, including (58/9)ζ₃: **[S][R]**. Externally anchored, and also reproduced by an independent all-direct sum (referee).
  - Rule = direct: 50/50 at ξ = 1 **[S][R]**; general ξ 4/50 groups (3 referee, 1 worker), the rest pending.
  - (H2) pole-free at large s, all 50 groups **[S][R]**; the general argument **[C]**.
  - 20 soft regions in 11 groups **[S][R]**; region completeness **[C]**.
  - Bar-moment table at d-dimensional q: derivation [P] (worker, not refereed line by line); result **[S][R]** (indirect).
  - Generated two-loop counterterms = Paper II S²_sct at general ξ: **[S][R]**.
- **B9 caveats:** "Y⁶ tested (J4f + refJ4f; rule two codes; direct at general ξ partial)".
- **J4 open items:**
  - Remove "Y⁶ ((H2) for overlapping restricted forests, region completeness, ζ₃)" and "referee J4f".
  - Add "collect general-ξ direct Y⁶ jobs (J4f_dirg, J4y6ref_dir) on lenore".
  - Keep "region-completeness proof".
- **Paper II external-check line:** "Y⁶ three-loop fermion breaking reproduced at ξ = 1, poles and finite part including ζ₃ (J4f rule; refJ4f rule and all-direct)" **[S][R]**.

## Pending (lenore)

The jobs `J4y6ref_dir_<graph>` for all ten graphs (five sites each, general ξ, MEM_GB = 8, about 10–15 core-hours in total) sit in `~/contin_gw_remote/queue/pending` behind other jobs.

To collect:

```
rsync -a lenore_remote:contin_gw_remote/jobs/J4y6ref_dir_<g>/fw/st_xi/ calc/refJ4f/fw/st_xi/
cd calc/refJ4f && RJ_XI=xi python3 -I total_rule.py
```

`total_rule.py` prints rule − direct for every collected group and the direct total against the worker's formula. Nothing of mine runs locally.

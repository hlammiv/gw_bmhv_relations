# Referee report: Track J4, "subtracted two-loop mode rule" (derivation/trackB/trackB_twoloop_rule.tex)

Referee code: `calc/refJ4/` (Python/sympy plus FORM `trace4`). It does not use any Track H or Track J4 code: no term lists, no `trG`, no `wick1`, no `wick2`. I wrote my own Feynman rules in Minkowski signature. My one-loop counterterms are derived inside the script: δ_s comes from the pole of the computed one-loop self-energy, and c_f from the computed one-loop Ward defect. The one-loop d-dimensional tensor reduction uses Feynman parameters plus a 4D-projected symmetric integration (Laplacian formula). The fixed-mode outer 4D integral is my own, as is the region and lemma bookkeeping.
- `r1_rule.py` / `r1_rule.out`: fermion Y⁴ sector, general ξ, class by class.
- `r2_vp.py` / `r2_vp.out`: the Y²TrY² class (VP + photon counterterms). The one-loop photon counterterms are re-derived there, including the evanescent pole.
- Literature downloads (untrusted, read only): scratchpad `lit/<id>/`.

## Verdicts

| claim | verdict |
|---|---|
| 1. Generalized mode lemma | CONFIRMED (with two hypotheses that must be stated explicitly; see (a)) |
| 2. The rule as formulated | CONFIRMED for the abelian two-loop fermion sector; recipe incomplete as written (grouping and region steps are not algorithmic) |
| 3a. x[Y⁴] | CONFIRMED independently, pole and finite part, all ξ, and class by class |
| 3b. x[Y²TrY²] | CONFIRMED independently, pole and finite part, all ξ |
| 3c. photon N = (17+5ξ)/48 | UNVERIFIED independently (only the worker's single code, plus its own massless-engine check of the defect identity) |
| 3d. "These are the Paper II values" | CONFIRMED (2312.11291 Eqs. Ssct_2-Loop, Sfct_2-Loop; ξ=1 gives −127/36, 1/27, 11/48 of Paper I) |
| 4a. "Literal recipe misses by exactly c₁/2" | CONFIRMED but tautological (it is the definition of the two recipes) |
| 4b. "B5's −1/ε − 13/3 + L is c_f F_mis = −(soft region of the rainbow)" | WRONG |
| 5. Pole = ½ × (one-loop singular CT × heavy-mode constant) | OVERCLAIM. It is a restatement of pointwise finiteness plus the weight ½. Signs are inconsistent in the text. Rr22 is an exception. |

## (a) The lemma

The proof is correct. ∫dⁿq̂/π^{n/2} G = Γ(n/2)⁻¹∫₀^∞ ds s^{n/2−1}G(s). The two endpoint terms are −G(0)/ε and Σ c_j/(ε(1+j)). These come from integrals that converge in *different* half-planes of ε, which is a legitimate analytic continuation. Then 1/Γ(−ε) = −ε/Γ(1−ε). The exact statement is

  (e^{εγ}/π^{n/2})∫dⁿq̂ G = e^{εγ}/Γ(1−ε) · [G(0) − Σ_j c_j/(1+j) − ε R(ε)],

where R is the sum of the two subtracted integrals. I checked this on a toy with exactly known integrals, G = ε⁻¹[s/(1+s) − s(1+s)^{−1−ε}], which has c₀ = −c₁ = 1/ε. The exact value is −1/(2ε) + O(ε), which is the lemma's value.

Hypotheses that the text states too loosely:
1. **"G(0) finite" is not enough.** The derivation needs G(s) − G(0) = O(s^a) with a > 0 at small s, uniformly in ε, so that ∫₀¹ converges in a strip. G(0) = 0 alone does not guarantee this. For every Y⁴ class it does hold: each insertion line carries q̸̂γ̄q̸̂/(q²)², so G ∼ μ² ln μ at fixed p ≠ 0. The worker should state "G(s) − G(0) = O(s^a)", and say that it fails at exceptional momenta. This is the same caveat as B1.
2. **"O(ε)" needs R(ε) to be finite.** That requires the *whole* integrand to be finite pointwise *at every μ/p*, not just c₀ + c₁ to be pole-free. The two are not equivalent. In the photon case, the defect diagrams V + Sa + Sb leave a residual pole ∝ δ_s k̂²/k² at finite μ/p. It is cancelled only by the c_s counterterm-defect terms, whose μ⁰ coefficient happens to vanish. If those terms were dropped because "c₀ has no pole", R would have a 1/ε and the O(ε) claim would fail. The text's remark that "here the j = 1 group needs no explicit c₀ counterterm" is therefore misleading. The counterterm defects must stay in the group for the lemma to apply, even though their c_s part contributes nothing to c₀.
3. **Pointwise finiteness of each fermion group** (my check). For Rr11 + (c_s + c_f)F_def the inner self-energy pole is local (∝ q̸̄) and cancelled at integrand level by δ_s. For Cc11 + Cc22 + 2c_sX₁ the vertex subgraph pole is ∝ γ̄ and cancelled by the vertex counterterm (Z₁ = Z₂). CcKL and Rr22 have no UV subdivergence at fixed μ: their inner loops have four lines. Rr22's c₀ + c₁ carries a pole ξ(5+ξ)/6. That is the hard-region IR pole, and it cancels against the soft region's UV pole. So *Rr22 alone* is finite pointwise only together with its soft region; this is fine for the full G. My code prints pole(c₀ + c₁) = 0 for the other three groups and ξ(5+ξ)/6 for Rr22, matching the table.

Verdict: CONFIRMED as a lemma. Add hypotheses 1 and 2 verbatim.

## (b) Independent recomputation

### (b1) Y⁴, general ξ (`r1_rule.out`)
- Inputs reproduced first, from my own code: δ_s = −ξ/ε from the pole of the one-loop Σ(q) at d-dimensional q. The one-loop defect at fixed mode gives c₀ = −(5+ξ)/6, hence x⁽¹⁾ = c_f = (5+ξ)/6.
- Class results, in my normalization. These are identical to the worker's table, entry by entry (c₀, c₁, rule, literal).
  - Rr11 + (c_s + c_f)F_def: rule x = ξ(13+3ξ)/(24ε) − (1526+563ξ−9ξ²)/1440.
  - Rr22: rule x = −ξ(5+ξ)/(12ε) + (43ξ²+149ξ−42)/360.
  - Cc11 + Cc22 + 2c_sX₁: rule x = −ξ(5+ξ)/(6ε) + (23ξ²+834ξ−617)/1440.
  - CcKL: rule x = −(749+462ξ+69ξ²)/480.
- **Total: x[Y⁴] = −ξ(17+3ξ)/(24ε) − (3ξ²+519ξ+4558)/1440. target − rule = 0, identically in ξ.**
- Literal recipe: target − literal = ξ(3+ξ)/(24ε) + (3258−41ξ−57ξ²)/1440, as the worker states.
- So the fermion Y⁴ claim survives a fully independent implementation, including the dropped soft + F_mis pair. Shared-code risk (attack point 4) is removed for Y⁴.

### (b2) Y²TrY² (`r2_vp.out`)
- I derived my own one-loop vacuum polarization at d-dimensional q: Π = Aḡ + B q̄q̄. Its pole residues are A: (M − q̄²)/3 = −(2q̄² + q̂²)/3 (with M = −q²) and B: 2/3. The 4D non-transverse finite part is −q̄²ḡ/3. These give the counterterm A_ct = (2q̄² + q̂²)/(3ε) + q̄²/3 and B_ct = −2/(3ε), which is exactly the worker's `photonCT` (Paper I's −1/6, evanescent 1/(3ε) and −2/3 TrY² coefficients).
- VP + P_X: c₀ = −(153+4ξ+3ξ²)/(360ε) − (31+3ξ+6ξ²)/180 and c₁ = (153+4ξ+3ξ²)/(360ε) + (6219+812ξ+969ξ²)/21600. Both are identical to the worker's table.
- **Rule: x[Y²TrY²] = (153+4ξ+3ξ²)/(720ε) + (471ξ²−92ξ+1221)/43200; target − rule = 0.** Literal: −(2499+452ξ+249ξ²)/21600, as the worker states.

### (b3) Photon N
Not recomputed. It would need a separate Taylor-in-p machinery, and I spent the budget on (b1) and (b2). The claim rests on one code (j3_photon.wl, which reuses `trG`/`wick1`). The defect identity itself, q̸̄p̸̄(q̸̄+p̸̄)/(q²(q+p)²) = S̄(q) − S̄(q+p) + q̂²p̸̄/(q²(q+p)²), I re-derived by hand: it uses (q̄+p̄)² = (q+p)² − q̂², and it is correct. Status: UNVERIFIED (single code).

## (c) Soft regions

- **Completeness (power counting, my own).** At large μ every line that depends on the outer momentum carries mass μ. A soft region can therefore only make soft the inner lines that do not depend on q. It scales as (p/μ)^{4−w}, where w counts 1 per soft fermion and 2 per soft photon.
  - Rr11: one soft line (w = 1).
  - Cc11 and Cc22: photon l plus fermion p−l (w = 3).
  - CcKL: photon k plus fermion p−k (w = 3).
  - Rr22: photon k plus two fermions p−k (w = 4), which is leading.
  - "Photon only soft" regions are scaleless.
  - VP: w = 1.
  - So Rr22 has the only leading soft region in the fermion sector. CONFIRMED.
  - Supporting evidence: in my hard-only computation c₀ + c₁ is pole-free for every group except Rr22, so no other group carries an uncancelled IR pole that would signal a missed region.
- **Soft + c_f F_mis = 0.** Confirmed analytically, and the argument is cleaner than "[C]". In the soft region (k ∼ p) the hard subgraph is exactly the one-loop fixed-mode defect diagram at zero external momentum, with the photon also at mass μ. Its 4D value is c₀⁽¹⁾ = −c_f exactly: it is ε-independent because it is 4D at fixed μ and of leading power. After the lemma (weight 1) the region contributes +c_f × [one-loop d-dimensional integral with γ̄^μ at the counterterm position]. F_mis is −c_f times the *same* integral, since the missing vertex of the c_f kinetic counterterm enters as −i c_f γ̄^μ. They cancel identically in ε and p, including y and L. The worker can promote this from [C] to [P], using the same argument as for the one-loop x⁽¹⁾. My independent class total, which drops this pair, reproduces Paper II, so the cancellation is also verified numerically, in combination.
- **Caveat.** This "soft region cancels a counterterm" identity uses the fact that c_f was chosen to cancel x⁽¹⁾ at *zero* momentum with both lines massive. Any other finite-counterterm convention (e.g. Paper II's alternative placements, or E12's "vertex convention") would leave a residue. The rule as stated is therefore tied to the Paper I/II c_f placement, and the text should say so.

## (d) Novelty

Detailed sweep: PZZ 2001.11388; LPZZ 2007.03713 and 2107.10288 (the "2021 broken theories" paper; 2112.12114 is unrelated); Kosower–Pögel 2206.14445; FDF 1404.4783; 1705.01827; 1803.09764; Mastrolia–Peraro–Primo 1605.03157; Bern–Morgan; the BMHV papers 2109.11042, 2312.11291, 2407.07247 and 2504.06080; the Weißwange thesis 2603.05059.
- **Integrating the (−2ε)-dimensional components as masses at two loops:** done by Kosower–Pögel (μ_i² constant for the inner integral). Gnendiger et al. 1705.01827 announce it as a two-loop FDF programme (μ₁², μ₂², μ₁·μ₂). It is not new.
- **Two-loop rational/finite terms from one-loop counterterm insertions plus tadpoles:** this is exactly the content of the PZZ master formula R Ā₂ = A₂ + Σ(δZ₁ + δZ̃₁ + δR₁)A₁ + (δZ₂ + δR₂), with δR₂ from a one-loop-subtracted UV tadpole expansion. PZZ even isolate "q̃²/ε" subloop poles (δZ̃₁). The BMHV papers already use a tadpole decomposition for the divergent parts. Weißwange notes that the finite parts cannot be obtained that way, which is the gap the rule targets.
- **The explicit 1/(1+j) mode weight:** not found in any of these sources. It is elementary, though: ε∫dμ²(μ²)^{−1−(1+j)ε} ∝ 1/(1+j) is the same mechanism as the 1/L weighting of leading poles in the R-operation, i.e. 't Hooft's relation.
- **Assessment:** "Ours? partly" is right, but the text must cite PZZ eq. (1.2) and the δZ̃₁ terms, LPZZ, Kosower–Pögel and the 1705.01827 FDF outlook. It should position the rule as "a fixed-mode (4D massive tadpole) evaluation of the finite BMHV counterterms, with the leading-pole weight made explicit". It should not be presented as a new mechanism. The current sentence "not found in papers/ (weak negative evidence)" should be replaced by this positive list.

## (e) Overclaims and errors

1. **WRONG: summary item (iii) and Sec. "Soft regions" identify B5's "−1/ε − 13/3 + L" with c_f F_mis.**
   - Track H (`calc/trackH/h2_fermion2loop.wl`, l.58; `.out` l.9; refH r3) defines that number as c_f·(F_def + F_mis), i.e. "finite CT inserted in one-loop diagrams".
   - The worker's own j2 output gives c_f F_mis = −(5+ξ)ξ/(6ε) + … − (5+ξ)(7+11ξ)/36, which at ξ = 1 is −1/ε − 3 + L, not −13/3.
   - The missing −4/3 is c_f F_def. My code gives −(5+ξ)(13+3ξ)/72 → −4/3 at ξ = 1. It is the j = 0 piece of the Rr11 group, not a soft region.
   - Correct statement: "the F_mis part (−1/ε − 3 + L, y = 2) of B5's −1/ε − 13/3 + L is minus the soft region of Rr22; the remaining −4/3 is the heavy-mode constant of c_f F_def, which belongs to the Rr11 group."
   - Fix the summary, Sec. soft, the claim list in the task, and any index entry (B5/J4) that repeats it.
2. **Sign error in "Pole structure".** "the rule pole is −½[c₁]_pole = ½[c₀]_pole" is wrong. With x = −c₀ − c₁/2 and [c₀ + c₁]_pole = 0, the pole is +½[c₁]_pole = −½[c₀]_pole. The table confirms this: for Rr11, [c₁]/16 = ξ(13+3ξ)/(12ε) and rule = ξ(13+3ξ)/(24ε). Summary (ii) has the correct sign, so the two statements contradict each other.
3. **Claim 5 is an overclaim.** "Pole = ½ × (one-loop singular CT × one-loop heavy-mode constant)" is the identity [c₀ + c₁]_pole = 0 plus the weight ½. [c₀]_pole is by definition the counterterm diagram, so there is no new structural content beyond 't Hooft's relation. In Rr22 the pole is an IR pole of the hard region, ½c_s c_f, which arises only because Z₁ = Z₂ makes the F_mis UV pole equal c_s. In the photon case the CT defects have no pole at all. Keep [C], drop "structural formula", and state it as a corollary.
4. **"Nothing fitted" is true, but "no choice made" is not.** The grouping of counterterms with subgraphs, the decision to drop soft + F_mis, and the routing are made by hand with the answer known. Attack point (2) is correct and must be in the summary. As written the rule is not an algorithm: there is no prescription for which counterterm pieces (e.g. the c_s parts of the photon CT defects) must be kept for pointwise finiteness (see (a)2).
5. **"Exact rewriting of DR, so success is expected" (attack point 1) undercuts "What it buys (i) a shortcut".** At two loops the needed ingredients (one-loop massless bubbles, 4D tadpoles) are about as hard as the massless two-loop two-point integrals the Paper II authors use. No three-loop or non-abelian evidence exists. The three-loop weights 1, ½, ⅓ (attack point 6) are untested: there, nested and overlapping d-dimensional subloops give (μ²)^{−ε}, (μ²)^{−2ε} and mixed soft×hard terms ((μ²)^{−ε}(p²)^{−ε}), and the grouping problem of point 4 gets worse. "Shortcut" should be qualified.
6. **"Precise obstruction ... B5's 'one-loop μ² integral needed to O(ε)' are these weights."** This is only half right. The O(ε) tail of a one-loop CT diagram is not captured by the weights; it is the −εR remainder. It cancels only because the group is pointwise finite. Rephrase.
7. **Photon section.** "No counterterm term cancels it, so it is kept" is correct as bookkeeping. But "whether the ⅓ is the one-loop photon heavy-mode constant" is left [C]. Also the photon result is single-code: the status table says "(single code)" but the summary says "[S]" without qualification.
8. **Minor.** Lemma statement: the c_j "may contain poles" should say "at most simple poles, else the e^{εγ}/Γ(1−ε) normalization matters at O(ε⁰)". The index line in the header lists B4 and E4, while the task lists E5/F9.

## Required revisions, ranked by severity

1. Correct the B5 identification: −13/3 = −3 (F_mis, soft region) − 4/3 (c_f F_def). Fix it everywhere it is repeated.
2. State the lemma's real hypotheses: G − G(0) = O(s^a), and full pointwise finiteness at every μ/p (not just c₀ + c₁ pole-free). Make the photon group's dependence on keeping the c_s CT-defect terms explicit.
3. Novelty: cite and compare with PZZ (eq. 1.2, δZ̃₁, tadpole δR₂), LPZZ (2007.03713, 2107.10288), Kosower–Pögel 2206.14445 and the 1705.01827 two-loop FDF outlook. Present 1/(1+j) as the explicit form of the 't Hooft leading-pole weight. Drop the "weak negative evidence" phrasing.
4. Downgrade claim 5 from "structural formula" to a corollary, and fix the sign error in "Pole structure".
5. Mark the rule as non-algorithmic (hand grouping, hand region analysis, convention-dependent soft cancellation tied to the Paper I/II c_f placement). Qualify "shortcut".
6. Promote soft + F_mis = 0 from [C] to [P] (the exact factorization argument in (c)), and record the independent Y⁴ and Y²TrY² confirmation from `calc/refJ4`.
7. The photon N still needs a second code.

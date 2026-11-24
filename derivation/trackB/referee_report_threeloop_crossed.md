# Referee report: J4e, the three-loop Y⁴TrY² groups by a second route

- **Worker note:** `derivation/trackB/trackB_threeloop_crossed.tex`
- **Worker code:** `calc/trackJ4e/`
- **Referee code:** `calc/refJ4e/`, entry point `run_all.sh`, results cached in `fw/`, outputs `*.out`.

Nothing in the referee code is imported from `calc/trackJ4d`, `calc/trackJ4e` or `calc/refJ4d`. The J4d and J4e outputs were read as text only, by `compare.py`, to compare against.

**Cost.** Everything ran locally under the shared lock, single thread, inside the 2 GB ulimit:
- the main run took about 25 min (18 min of it in Forcer);
- a second pass for the rule took 4 min.

This is medium cost, so nothing was queued on lenore. No process of mine is left running.

## What I built independently

1. **Integrand generator** (`rpipe.py`, `rgroups.py`). Written from the Feynman rules, with my own derivation of the current site −i v̂² γ̄^μ/(v²)² = iγ̄^μ(1/D + v̄²/D²). The site is the bar-projected S·γ̄^μ·S minus the derivative of the P_R-sandwiched propagator.
2. **Bubble.** I did my own d-dimensional tensor reduction of the closed right-handed loop (two scaleless-integral identities, r·K written through denominators). Result:
   - iΠ_b = −i G₁₁ (−K²)^{−ε}/(3−2ε) [2(1−ε)(ḡK̄² − K̄K̄) + ḡ(εK̄² + K̂²)].
   - This equals the worker's form.
   - The pole is (i/3ε)(2T + ḡK̂²) (Paper I ratio 2:1), and the restoring term is (i/3)ḡK̄².
3. **Forcer `ex` normalisation, checked myself** (`fw/t0.frm` against `gser.py`). ex(K) = ε G(1,1)(K_E²)^{−ε}, whatever the power of the line.
   - Forcer's `msbarexpand=n` was calibrated on test integrals: the result is exact through ε^{n−L}, with L counting loops plus ex insertions and including any rational prefactor.
   - Every piece is run one order deeper than it needs. A run at depth +1 (`depthcheck.out`, X_l s1 and X_l s3, both pieces) is identical through ε⁰.
4. **Bar-moment table** (`wmom.py`). This uses a different method from the worker's projector equations.
   - Gaussian trick: an N×2 Gaussian matrix with covariance Σ is O(N)-invariant, so conditional on its Gram the orientation is Haar.
   - Wishart MGF: det(1−2ΘΣ)^{−m/2}, written in closed form.
   - The coefficients are then matched in Σ.
   - Checks (`wmom_check.out`): rank r = N gives the identity for bidegrees up to (8,4) and (6,6); r = 0 gives zero; E[(Pu·Pu)²] = r(r+2)/(N(N+2)); Monte Carlo at N = 7, r = 3, degrees 6 and 8, agrees to about 1%.
   - Used to total degree 12, which FORM shows is the maximum that occurs.
5. **Subgraph poles, x^(1), x^(2) and c_f** are all recomputed by this code (`cal.out`).
6. **An independent rule implementation for the two soft-region groups** (`rrule.py`). It uses no Forcer for the hard region and is a different engine from J4d's:
   - p = 0 integrand from FORM traces;
   - the inner d-dimensional k-loop at d-dimensional q by a Davydychev-type tensor formula, from my own Feynman-parameter derivation, with the {g^j q^{N−2j}} structures contracted with bar projectors by explicit enumeration (closed loop → 4, open chain → q̄²);
   - the outer 4D integral as Beta functions at s = 1;
   - the lemma −Σ c_j/(1+j) with e^{εγ}/Γ(1−ε);
   - soft regions as H_eff·S, with h₀, h₁ from 4D integrals and S from Forcer;
   - exact Laurent series of Gamma ratios (`gser.py`, checked against Forcer on G(1,1), εG₁₁G(1+ε,1) and εG₁₁G(2+ε,1)).

ξ is symbolic everywhere: there is no interpolation in the referee code.

## Results (referee numbers, units a³Y⁴TrY²)

### Validation

**One and two loops:**
- x^(1) = (5+ξ)/6, with y = O(ε).
- x^(2)[Y²TrY²] = (3ξ²+4ξ+153)/(720ε) + (471ξ²−92ξ+1221)/43200, which is Paper II at general ξ.

**Subgraph poles** (all L-free):

| constant | value |
|---|---|
| KΣ₁ = KV₁ | iξ/ε |
| KΣ₂ | i(93ξ²−16ξ−157)/(720ε) |
| KV₂ | i(24ξ²−3ξ−1)/(180ε) |
| second vertex structure | no pole |

**Two-loop x[Y⁴]**, all six groups direct (Cr s1, s2, s3 included):
- Cr s1 = Cr s3 = −ξ(ξ+5)/(12ε) + (23ξ²+834ξ−617)/2880.
- Cr s2 = −(69ξ²+462ξ+749)/480.
- Every group equals the J4d rule value.
- The total is −ξ(3ξ+17)/(24ε) − (3ξ²+519ξ+4558)/1440, with y = 0. This is Paper II; the difference is 0.

### The twelve three-loop groups, direct, referee code (`three.out`, `compare.out`)

| group | referee direct x (y) | − J4d rule | − J4e worker |
|---|---|---|---|
| X_l s1 = X_k s3 | −(1985ξ³+9578ξ²−7156ξ+5043)/(272160ε) + (124367ξ³+1720424ξ²−2501974ξ−996567)/114307200 (y = 0) | 0 | 0 |
| X_l s3 = X_k s1 | −ξ(3ξ²+4ξ+153)/(1080ε²) − (3742ξ³−544ξ²+5997ξ+20205)/(453600ε) + (793672ξ³+2405696ξ²+34850327ξ−4876695)/190512000 (y = 0) | 0 | 0 |
| X_l s2 = X_k s2 | −(26ξ³+83ξ²+4607ξ+15024)/(45360ε) − (228514ξ³+753637ξ²+2679793ξ+5731356)/19051200 (y = 0) | 0 | 0 |
| R_i s1 = R_i s3 | (947ξ³+3865ξ²−6119ξ−22213)/(181440ε) + (321505ξ³+967751ξ²+2651879ξ+5702065)/152409600 (y = 0) | 0 | 0 |
| R_i s2 | J4d's expression with L, L², ζ₂; y = −ξ(3ξ²+4ξ+153)/(360ε) + ξ(180Lξ²+240Lξ+9180L−831ξ²−388ξ−19581)/21600 | 0 | 0 |
| R_o s1 = R_o s3 | ξ(ξ²+ξ+53)/(540ε²) + (1789ξ³+254ξ²+13312ξ−3280)/(226800ε) − (89899ξ³+616664ξ²+10574642ξ+1513920)/95256000 (y = 0) | 0 | 0 |
| R_o s2 | (369ξ³+1721ξ²+2647ξ−2847)/(45360ε) + (3175200Lξ+15876000L+741ξ³−821111ξ²−5489697ξ−35959783)/19051200 (y = (ξ+5)/3) | 0 | 0 |

- All twelve groups were computed separately, including both members of each mirror pair. The mirror equalities come out of the computation; they were not put in.
- The six crossed groups have no L and y = 0.

**Finite and no-site graphs** (`extras.out`): F₁ (both segments), F₂ (both segments), T₁ and T₂ each equal J4d and the worker; the difference is 0.

### Two soft-region groups by the rule, referee code (`rule.out`)

**R_i s2**
- Hard: c₁ and c₂ equal J4d's c₁, c₂ identically, including the ζ₂ terms.
- Hard factor:
  - h₀ = −i(3ξ²+4ξ+153)/(360ε) − i(6ξ²+3ξ+31)/180;
  - h₁ = +i(3ξ²+4ξ+153)/(360ε) + i(969ξ²+812ξ+6219)/21600 + O(ε).
- H_eff = i(3ξ²+4ξ+153)/(720ε) + i(471ξ²−92ξ+1221)/43200 − i(5933ξ²+9884ξ+192183)ε/288000. So [H_eff]_{≤0} = i x^(2) exactly.
- Soft term equals J4d's soft term in x and y.
- Rule total equals the J4d rule and the referee direct value: the difference is 0 in x and y, L, L² and ζ₂ included.

**R_o s2**
- Hard: c₁ = (303ξ³+1555ξ²−3095ξ+2707)/(7560ε) − (82107ξ³−16658ξ²+502003ξ−277127)/1587600, and c₂ likewise; both equal J4d's.
- Hard factor: h₀ = −i(ξ+5)/6, h₁ = 0.
- Soft term equals J4d's.
- Rule equals the J4d rule and the referee direct value (difference 0).

**Remainders**
- soft(R_o s2) + T₁ = 0 through ε⁰, in x and y. At O(ε) it is **−ζ₂(ξ+5)(24ξ²−3ξ−1)ε/2160**, with y = 0. Mechanism: H_eff − ic_f = −iζ₂(ξ+5)ε²/12.
- soft(R_i s2) + T₂ = **−ξ(5933ξ²+9884ξ+192183)/288000**, with y = 0, at ε⁰.

### Total (`compare.out`)

Σ of the twelve referee-direct groups + F₁ + F₂ + T₁ + T₂:

x[Y⁴TrY²] = −ξ(7ξ²+12ξ+341)/(2160ε²) − (9397ξ³+38902ξ²+16231ξ+543870)/(388800ε) + (96029ξ³−2395885ξ²−4451809ξ−83968335)/81648000

- y = 0, no L, no ζ₂.
- The difference from the J4d/J4e total is 0.
- At ξ = 1 it is −1/(6ε²) − 169/(108ε) − 10/9, which is Paper II; the difference is 0.

### ξ interpolation (J4d)

- Every group value, computed at symbolic ξ in the referee code, is a polynomial of degree at most 3 in ξ (the maximum degree found is 3).
- This also follows from the structure: one bare and one dressed photon give at most three (1−ξ)K̄K̄ insertions.
- So J4d's four nodes ξ = 0, 1, 2, 3 determine each group exactly, and the check at ξ = 7 was redundant but consistent.
- The referee's symbolic values equal J4d's interpolated polynomials identically, group by group. **The interpolation is exact.**

## Verdicts

1. **(a) Six crossed groups: direct = rule, identically in ξ, L-free, y = 0.** CONFIRMED (referee direct, independent integrand and moment table; all six computed). The crossed groups now have three codes: the J4d rule, the J4e direct and the referee direct.
2. **Two-loop crossed groups Cr s1–s3: direct = rule; x[Y⁴] all-direct = Paper II.** CONFIRMED.
3. **(b) R_i s1, s3, R_i s2, R_o s2 direct = rule, including the L, L² and ζ₂ terms; R_o s1, s3 too.** CONFIRMED (referee direct). In addition, R_i s2 and R_o s2 were re-done **by the rule** with an independent implementation: hard c₁, c₂ and the soft terms equal J4d's, and rule = direct. So the hard-region c_j of these two groups are now two codes.
4. **Hard factors:** [H_eff]_{≤0} = i x^(2); H₁ = −i(5933ξ²+9884ξ+192183)/288000 (−13i/18 at ξ = 1); H_eff^bare = i(5+ξ)/6 (1 − ζ₂ε²/2 + …). CONFIRMED (third code, Gamma-function series, not Mathematica).
5. **soft + T₂ = −ξ(5933ξ²+9884ξ+192183)/288000 (y = 0) and soft + T₁ = 0 through ε⁰.** CONFIRMED, at symbolic ξ by an independent code.
6. **Correction of J4d's wording** ("soft + T₁ = 0 to all orders" is false; at O(ε) it is −ζ₂(ξ+5)(24ξ²−3ξ−1)ε/2160). CONFIRMED. The coefficient is exactly the worker's, and y = 0 at O(ε). The correction is right: J4d's "to all orders in ε" must be changed to "through ε⁰".
7. **(c) General-ξ x[Y⁴TrY²] by a second route.** CONFIRMED. There are now three routes (J4d rule, J4e all-direct, referee all-direct), all identical in ξ. ξ = 1 is Paper II.
8. **Validation claims** (x^(1), x^(2), KΣ, KV values, Z₁ = Z₂, no pole in the second vertex structure, J5 relation c_v + (3ξ²+4ξ+153)/(720ε) = −(93ξ²−16ξ−157)/(720ε)). CONFIRMED; I checked the arithmetic.
9. **J4d ξ interpolation exact.** CONFIRMED (degree ≤ 3 in ξ, symbolic-ξ agreement).
10. **Region completeness.** Still [C], as the worker says. It is now tested group by group for all twelve groups of this class, by two independent direct codes.

No claim was refuted.

## What is still shared (weak points that remain)

- **Definitions** are shared by all three codes:
  - the group/forest assignment (F inside Π_R, κ × reduced graph for the one subgraph that avoids the site);
  - the placement of c_f at zero momentum;
  - truncation of x^(2) at ε⁰ in T₂ (Paper II's scheme);
  - the restoring term F = (i/3)ḡK̄².
  An error common to all of these would cancel in direct = rule. Only ξ = 1 (Paper II) and the two-loop general-ξ values test them externally.
- **Forcer.** Both direct codes use Forcer as the scalar integrator, and both insert the bubble through `ex` with a closed-form numerator. My bubble derivation and ex check are my own, and the bubble/ex combination is tested externally by x^(2)[Y²TrY²] = Paper II at general ξ. But no three-loop direct value was computed with the bubble as an explicit loop. The rule side for R_i s2 and R_o s2 does not use Forcer for the hard region.
- **Crossed and nested groups.** For these the rule-side c_j are still single code (J4d). They are tested by two independent direct codes, so an error would have to be compensated exactly in every group to survive.
- **Overlapping subgraphs and region completeness** are untested in this class; they first appear in Y⁶.

## Required revisions

1. **Status lines.** Replace "Not refereed" (header, Sec. 5 weak point 6, the status table) with "refereed (`referee_report_threeloop_crossed.md`, referee code `calc/refJ4e/`)". Update the status table:
   - crossed groups: three codes;
   - R_i s1, s3, R_i s2, R_o s2, R_o s1, s3: two independent direct codes plus the rule;
   - R_i s2, R_o s2: rule re-done by the referee (hard c_j two codes);
   - general-ξ total: three routes.
2. **Weak point (2).** It says the hard-region c_j were not recomputed. Add that for the two soft-region groups the referee did recompute them (c₁, c₂ = J4d), and narrow the single-code statement to the crossed and nested groups.
3. **R_i s2 row of the results table.** Give the direct x explicitly, or reference the exact line in `sum.out`. "As J4d" is not a value in a table that claims equality.
4. **Summary item 5 / Sec. 4.** Add that y vanishes at O(ε) in soft + T₁ (checked). Keep the statement that the remainder is zero through ε⁰ only.
5. **Optional:** add a sentence on ξ-polynomial degree ≤ 3, so that J4d's interpolation from four ξ values is exact. The general-ξ values in J4d are then not an extrapolation.
6. **Code counts.** R_o s1, s3 now have four codes (J4d, refJ4d, J4e, refJ4e); the other rainbow groups three (J4d rule, J4e direct, refJ4e direct). Update the counts in the note.
7. **Procedural.** The housekeeping item (about 1 s of FORM outside the lock) needs no action beyond keeping runs locked.

## Index status

- **B9 (J4d update), referee-confirmed (J4e/refJ4e):**
  - all twelve Y⁴TrY² groups direct = rule, identically in ξ, by two independent direct codes (J4e, refJ4e); the six crossed groups L-free with y = 0;
  - R_i s2 and R_o s2 also by a second rule implementation (refJ4e);
  - two-loop crossed groups Cr s1–s3 direct = rule;
  - the general-ξ x[Y⁴TrY²] above: **ESTABLISHED (three routes: J4d rule, J4e all-direct, refJ4e all-direct; ξ = 1 = Paper II)**;
  - J4d's ξ interpolation exact (degree ≤ 3).
- **B5:**
  - soft(R_o s2) + T₁ = 0 through ε⁰, = −ζ₂(ξ+5)(24ξ²−3ξ−1)ε/2160 at O(ε) (y = 0);
  - soft(R_i s2) + T₂ = −ξ(5933ξ²+9884ξ+192183)/288000, y = 0;
  - remainder mechanism [H_eff]_{ε¹}[S]_{ε⁻¹} with H₁ = −i(5933ξ²+9884ξ+192183)/288000;
  - status **[S], two independent codes, refereed**.
  - Change "to all orders in ε" to "through ε⁰".
- **F9/E (Paper II check):**
  - x^(2)[Y²TrY²] and two-loop x[Y⁴] at general ξ reproduced by a further independent code (refJ4e);
  - Y⁴TrY² at ξ = 1 now by three routes (was single code at the J4d stage).
- **J4 open items:**
  - remove "direct check of the crossed groups" and "second code for R_i and soft-region groups";
  - keep: Y⁶ (overlapping forests: H2, region completeness), a second rule-side implementation for the crossed and nested hard c_j, a three-loop direct value with the bubble as an explicit loop (no `ex`), the region-completeness proof, C_A², STI.
- **Region completeness:** stays **[C]**, tested group by group in this class.

## Referee files (`calc/refJ4e/`)

| file | role |
|---|---|
| `run_all.sh` | full locked pipeline |
| `run_rule.sh` | second pass |
| `rpipe.py` | integrand generator, Forcer driver, moment table |
| `rgroups.py` | graphs, forests, κ constants, extras |
| `wmom.py` | Wishart moment table |
| `gser.py` | Gamma-ratio series |
| `rrule.py` | rule for R_i s2 and R_o s2 |
| `depthcheck.py` | Forcer depth stability |
| `compare.py` | comparison with J4d and J4e |
| outputs | `cal.out`, `two.out`, `three.out`, `extras.out`, `rule.out`, `depthcheck.out`, `wmom_check.out`, `compare.out` |

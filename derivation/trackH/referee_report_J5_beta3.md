# Referee report on J5: three-loop β_e of BMHV with minimal finite counterterms

Under review: `derivation/trackH/trackJ5_beta3.tex`, worker code `calc/trackJ5/` (`rg_predict.py`, `pipe.py`, `test1.py`,
`twoloop.py`, `threeloop.py`, outputs), which imports `calc/refM3b/barmom.py`.
Referee code: `calc/refJ5/` (`rg.py`, `hatmom.py`, `eng.py`, `run.py`, `const3.py`, `eng6.py`, `run6.py`; outputs `rg.out`,
`hatmom.out`, `two.out`, `three.out`, `six.out`). No worker file, `results_index.md` or `.gitignore` was edited; nothing committed.
Paper II = 2312.11291 (`papers/2312.11291_Stockinger/src/main.tex`, read only). `a = e²/16π²`,
`μ da/dμ = −2a²(b0 + b1 a + b2 a² + …)`, `T_n = Tr Y_R^n`, `L = ln(Q²/μ²)`, `T` = coefficient of `−¼F̄²` in `Γ_AA`.

## 0. Verdicts

| # | Claim | Verdict |
|---|---|---|
| 1 | General formula `b2B − b2N = 2b1c1 + 2b0c1² − 2b0c2(ξ) − 2γ_G⁽¹⁾ξ∂_ξc2`; abelian `b2B − b2N = b0(z_A⁽²⁾ − ξz_A⁽²⁾′) = b0 z_A⁽²⁾(0) = −199/324 T2T4` at every ξ; `b2B = T6 + 197/324 T2T4`; caveat (iv) of Track H and the abelian reading of J5 wrong | CONFIRMED (re-derived independently; one presentational caveat on λ(ξ), R1) |
| 2 | Abelian ξ-dependence starts at four loops, `−61/108 ξ T4²` | CONFIRMED (algebra); additionally the `T2²T4` coefficient is now known from my `z_A⁽³⁾[T2T4]` (Sec. 4) |
| 3 | Non-abelian `ξ(ξ+3)` term stands, ∝ C_A, coefficient `−C_A(ξ+3)ξ∂_ξz_g` | CONFIRMED as algebra from the trackL3 inputs; still UNTESTED by any three-loop computation |
| 4 | Direct three-loop `T2T4` test: non-local poles cancel, logs equal NDR's, NDR `11/9`, BMHV `197/324` at every ξ, ξ=1 poles = 2312.11291, new general-ξ poles | CONFIRMED by an independent computation, class by class (X3, X2, X1 identical); extended (longitudinal part and finite counterterm of 2312.11291 reproduced; `z_A⁽³⁾[T2T4]`) |
| 5 | Pole-only β is the wrong object | CONFIRMED (`(8/9)(2+ξ)a³T4` from the invariant pole vs the correct `4a³T4`) |
| e | `T6` part "insensitive", predicted equal to NDR | CONFIRMED BY COMPUTATION by the referee (Sec. 5): not computed by the worker |

No FATAL or MAJOR finding. Required revisions are presentational (Sec. 7).

## 1. RG bookkeeping (attack a) — `calc/refJ5/rg.py`, `rg.out`

Own derivation, no worker code: schemes N and B related by `a_N = a F(a,ξ)`, `ξ_N = ξ G(a,ξ)`; chain rule for both
couplings solved order by order with unknown coefficients for `β_B` and `β_ξ^B` (nothing assumed about `β_ξ^B`).

- General (`F = e^{2z_g}`, `z_g = c1 a + c2(ξ)a²`, `G` arbitrary, `γ_N = g1(ξ)a + …`): `b0B = b0`, `b1B = b1`,
  `b2B − b2N = 2b0c1² − 2b0c2 + 2b1c1 − 2ξ g1 c2′`; `β_ξ^B/ξ = −2g1 a + O(a²)`; `G` (z_ξ) drops out. Same as the worker and trackL3.
- Abelian (`F = e^{−z_A}`, `G = e^{z_A}`, `γ_N = −β_N/2a_N`): `b2B − b2N = b0(z2 − ξz2′)`,
  `b3B − b3N = 2b0 z3 − ξ(b0 z3′ + b1 z2′)`; `aξ` is RG invariant in B through the order computed. With `z2 = A + Bξ`,
  `z3 = d0 + d1ξ + d2ξ²`: `b2B − b2N = A b0`, `b3B − b3N = 2b0d0 + ξ(b0d1 − b1B)`. Numbers: `−199/324`, `197/324`, `−61/108 ξ T4²`.
- Sign/normalisation: `T = 1 − Π_T`, RG invariance of `a/T` gives `t11 = b0`, `t21 = b1`, `t22 = 0`, `t31 = b2 − b0 t20`,
  `t32 = −b0b1/2`, `t33 = 0`; with `b0 = −2/3 T2` the one-loop log is `−(2/3)L` (QED sign). Worker's conventions are consistent.
- Is the ξ-independent shift from a ξ-dependent `z_A` legitimate? Yes. With `κ = aξ` (RG invariant, Ward identity)
  `a_N = a(1 − Bκ a − A a²)`: at fixed κ this is an ordinary one-coupling redefinition with a constant "one-loop" coefficient `−Bκ`
  and a constant two-loop coefficient `−A`. One-coupling algebra then gives `b1B = b1`,
  `b2B − b2N = A b0 − B b1 κ + B² b0 κ²`, i.e. `A b0` at three loops, `−B b1 ξ` at four, `B² b0 ξ²` at five (`rg.out`), in agreement
  with the two-coupling result. Cross-check at the fixed point ξ = 0 (Landau gauge does not run): there `z_A = A` is a constant and
  the textbook formula gives `b0 A`. So `−199/324` is a genuine scheme change, consistent with two-loop universality.
  What would be wrong is to treat `z_A(ξ)` as a constant at fixed ξ ≠ 0 (that gives `b0 z_A(ξ)`, the `(197+61ξ)/324` of the
  "naive extraction") or to keep only the `β_ξ∂_ξ` term (caveat iv).
- `b2B` is well defined as the three-loop coefficient of the β function under which renormalized BMHV Green functions obey the
  RGE, but it is not a property of BMHV: it depends on the symmetric finite part chosen (`−199/324` for Paper I/II,
  `−245/648` for the longitudinal convention, and it shifts by `b0 λ(0)` if a constant is added to λ). The worker says this; keep it prominent.
- Non-abelian: `−2(b0 + γ_G⁽¹⁾) = −C_A(ξ+3)` with `b0 = 11/3 C_A − 2/3 S2`, `γ_G⁽¹⁾ = (−13/6 + ξ/2)C_A + 2/3 S2` (`rg.out`). The
  term vanishes at the fixed points ξ = 0 and ξ = −3 of the one-loop flow of ξ, as it must (there a fixed-ξ scheme is an ordinary scheme).

## 2. Literature value 11/9 (attack b)

Three-loop MS-bar QED (N Dirac flavours, `A = α/4π`): `μ² dA/dμ² = (4/3)N A² + 4N A³ − (2N + 44/9 N²)A⁴` (de Rafael–Rosner;
Gorishny–Kataev–Larin–Surguladze; abelian limit `C_A = 0, C_F = T = 1` of Tarasov–Vladimirov–Zharkov / Larin–Vermaseren
`β2 ⊃ 2C_F²Tn_f + 44/9 C_FT²n_f²`). In the convention here `b0 = −4/3 N`, `b1 = −4N`, `b2 = 2N + 44/9 N²`. A right-handed Weyl loop is
half a Dirac loop for the γ5-even part (the γ5-odd part cannot contribute: it is antisymmetric in the two indices of the inner
bubble, and a single ε-tensor integrates to zero for a one-loop-fermion graph), so `b0 = −2/3 T2`, `b1 = −2T4`,
`b2N = T6 + 11/9 T2T4` (44/9 × ¼). No local copy of the three-loop QED paper is in `papers/`; I quote it from memory and, more to
the point, reproduced both terms from scratch: `11/9` from the `T2T4` logs (Sec. 3) and `1` from the `T6` pole `−1/(3ε)` (Sec. 5).
The NDR three-loop constants also agree with the known QED ones: `t30[T2T4] = 152ζ3/9 − 3701/162` (Dirac, `(α/π)³N²`:
`−3701/2592 + 19/18 ζ3`) and `t30[T6] = −143/9 − 148ζ3/3 + 80ζ5` (`(α/π)³N`: `−143/288 − 37/24 ζ3 + 5/2 ζ5`), sign of `T = 1 − Π`.

## 3. Independent three-loop `T2T4` computation (attack c) — `eng.py`, `run.py`, `three.out`

Differences from the worker's pipeline (nothing imported from `calc/trackJ5` or `calc/refM3b`):
- the bubble is not inserted analytically: X3 is computed as genuine three-loop graphs with an explicit inner Weyl loop (two traces,
  Forcer three-loop topologies with a two-point insertion), so the worker's bubble formula `x1, x2` is tested, not reused;
- BMHV algebra in the hat formulation: `v̄_i·v̄_j = v_i·v_j − ĥ_ij`, hat moments from my own table (`hatmom.py`: rank `−2ε`
  projector in `N = 3 − 2ε`, own matching/weight code, exact field linear algebra; checks: `R = N` gives the identity, `R = 0`
  gives zero, complement identity bar = full − hat at degree 3 with symbolic `R, N`, the degree-2 weights by hand);
- `1 − ξ` kept as a symbol through FORM/Forcer (one run per graph instead of one per monomial);
- counterterm coefficients read by me from Paper II (`Eq:Ssct_1-Loop`, `Eq:Sfct_1-Loop`, `Eq:Ssct_2-Loop`, `Eq:Sfct_2-Loop`,
  l. 1143–1214): they agree with the worker's transcription (`c_v′ = −(24ξ²−3ξ−1)/180ε`,
  `c_k′ = c_v′ + (153+4ξ+3ξ²)/720ε + (471ξ²−92ξ+1221)/43200`; photon `−(2/3ε)(−¼F̄²)`, `−(1/3ε)½Ā∂̂²Ā`, `−⅓·½Ā∂̄²Ā`);
- signs fixed from Euclidean rules derived by me, calibrated at one loop (`10/9 − 2L/3` in both schemes).
Shared with the worker: Forcer, FORM 4.3.1, Paper II's counterterms. Run time: a few seconds per scheme, < 200 MB.

Calibration (`two.out`): two-loop `T4`: BMHV genuine `[0, −2(ξ−7)/9, −(535ξ+3456ζ3−5485)/432]`, insertions
`[0, 2(2ξ−5)/9, (23ξ−80)/27]`, pole `2(ξ+2)/9`; NDR pole `1`, constant `55/6 − 8ζ3`, log `−2L` in both;
`T_B − T_N = (199 − 61ξ)/216` exactly. Identical to the worker's `twoloop.out` and to E5.

Three loops, units `a³T2T4` (`three.out`), `[1/ε³, 1/ε², 1/ε]`:

| class | BMHV (referee) | NDR (referee) |
|---|---|---|
| X3 | `[0, −(3ξ²+4ξ+873)/1620, (4727ξ²−4144ξ+1555200ζ3−2341483)/291600]` | `[0, −4/9, 16(9ζ3−11)/27]` |
| X2 | `[0, (3ξ²+4ξ+513)/540, −(5257ξ²−3434ξ+518400ζ3−853073)/97200]` | `[0, 2/3, −(48ζ3−55)/9]` |
| X1 | `[0, −(3ξ²+4ξ+153)/540, (1929ξ²−908ξ−25821)/32400]` | 0 |
| non-local poles | 0 at every order | 0 |
| local `1/ε²` | `−(ξ+9)(3ξ−23)/1620` | `2/9` |
| local `1/ε` | `(6317ξ²−2014ξ−14653)/291600` | `−11/27` |
| `L¹, L², L³` | `22/3 − 16ζ3/3, −2/3, 0` | same |

Every entry equals the worker's `threeloop.out`. Consequences, recomputed: NDR `b2[T2T4] = L¹ + b0 t20 = 11/9`,
`L² = −b0b1/2`; BMHV `b2B[T2T4] = L¹ + b0 t20B − b0 ξ∂_ξ t20B = 197/324` at every ξ; without the `β_ξ∂_ξ` term `(61ξ+197)/324`.
ξ = 1: needed `T_ct = −10/(81ε²) + 23/(648ε)`; Paper II (l. 1045–1046, 1056, verified in the TeX):
`B^{3,inv}[T2T4] = −20/162 = −10/81`, `A^{3,inv} + Ā^{3,break} = −61/1620 + 79/1080 = 23/648`. Agreement.

Additional checks the worker did not make:
- Longitudinal part `Q·Π·Q` of the same graphs (BMHV; NDR: zero identically at every order, as it must): non-local poles
  cancel, no logs, pole `−(2ξ²+5ξ+704)/9720`, constant `−(3994ξ²−2075ξ−46172)/583200`. At ξ = 1: `−79/1080` and `+1639/21600`,
  i.e. exactly `−Ā^{3,break}[T2T4]` and `−F^{3,break}[T2T4]` of Paper II (`79/1080`, `−1639/21600`). So the split of the
  transverse pole into `A^{3,inv} = −61/1620` and `Ā^{3,break} = 79/1080` is confirmed separately, and Paper II's three-loop
  finite photon counterterm is reproduced in this structure. New at general ξ (referee, single code):
  `Ā^{3,break}[T2T4] = (2ξ²+5ξ+704)/9720`, `F^{3,break}[T2T4] = (3994ξ²−2075ξ−46172)/583200`,
  `A^{3,inv}[T2T4] = −(6377ξ²−1864ξ+6467)/291600`, `B^{3,inv}[T2T4] = (ξ+9)(3ξ−23)/1620`.
- What the log test is sensitive to: a change δ of the finite two-loop fermion counterterm shifts `L¹` by `+4δ/3` and leaves
  locality intact, so the ξ-independence of `L¹` tests the ξ-dependence of Paper II's `(471ξ²−92ξ+1221)/43200`; the
  `β_ξ∂_ξ` bookkeeping is tested by the ξ-independence of the extracted `b2B`. The test is not circular: `b2B` is extracted from
  BMHV data alone (`L¹`, `t20B(ξ)`) plus the abelian Ward identities (`a/T` and `aξ` RG invariant).

## 4. Three-loop conversion constant (new, referee; `const3.py`)

With the finite counterterm `F(ξ)` fixed by transversality, `T_B⁽³⁾ − T_N⁽³⁾` in the `T2T4` structure is a pure number, as the
worker's Sec. 2 requires (no `L`, and ζ3, ζ2 cancel):
`z_A⁽³⁾[T2T4] = −(83087ξ² − 61969ξ + 192617)/4374000`.
It is quadratic in ξ, as assumed in claim 2. Hence the `T2²T4` part of the four-loop ξ-term `ξ b0 d1` is
`−(2/3)(61969/4374000) ξ = −61969/6561000 ξ T2²T4` (the `T2T6` part is in Sec. 5).
Single code; proposed as SINGLE-CODE if indexed.

## 5. The `T6` part (attack e) — `eng6.py`, `run6.py`, `six.out`

The worker did not compute this structure (Sec. 5 of the note: "not run"). I did, in both schemes at symbolic ξ, because the
statement "b2B[T6] = b2N[T6]" otherwise rests only on the conversion theorem.
Graphs: 15 genuine three-loop orderings (one loop, two internal photons, `1−ξ` symbolic, up to `(1−ξ)²`); BMHV counterterm
graphs: the 3 two-loop orderings with a kinetic insertion `−c_k q̄²/q²` on each of the 4 segments and `c_v` at each of the 4 vertices;
the one-loop graph with the two-loop `Y⁴` counterterms (`c_v″ = ξ²/2ε² + (9(1+ξ)−ξ²)/12ε`,
`c_k″ = c_v″ − ξ(17+3ξ)/24ε − (3ξ²+519ξ+4558)/1440`, Paper II) and with two one-loop counterterms (same segment, different
segments, kinetic×vertex, vertex×vertex). Four-photon counterterm graphs are scaleless. NDR: all fermion counterterm insertions
cancel identically (`c_k = c_v`), only the genuine graphs remain. Hat table of degree 5 suffices. Cost: about 15 min single core
(two non-planar orderings dominate), RSS ≤ 0.35 GB; FORM `WorkSpace` had to be raised from the shared header's 10M to 40M.

Results, units `a³T6` (`six.out`), `[1/ε³, 1/ε², 1/ε]`:

| | BMHV | NDR |
|---|---|---|
| X3 (genuine) | `[0, −ξ(ξ+3)/54, −(31ξ²+4711ξ−4902)/3240]` | `[0, 0, −1/3]`, ξ-independent |
| X2 | `[0, ξ(ξ+3)/18, −(13ξ²−1453ξ+2875)/540]` | 0 |
| X1 | `[0, −ξ(ξ+3)/18, (83ξ²−1101ξ+5518)/1080]` | 0 |
| non-local poles | 0 | 0 |
| local poles | `−ξ(ξ+3)/54ε² + (70ξ²+352ξ+2103)/1620ε` | `−1/3ε` |
| `L¹, L², L³` | `1, 0, 0` at every ξ | `1, 0, 0` |
| longitudinal `Q·Π·Q` | pole `−ξ(ξ+5)/360ε`, no logs, constant `ξ²(86ζ3/1575 − 1921/151200) + ξ(128ζ3/315 − 3037/18144) − 22ζ3/315 + 82177/45360` | 0 identically |

- `b2N[T6] = L¹ = 1` (the `2N` of QED, from scratch) and `b2B[T6] = 1` at every ξ: the BMHV logs equal NDR's. The `T6` part is
  indeed untouched, now by computation. This also tests the one-loop finite fermion counterterm `(5+ξ)/6` at second order and
  Paper II's general-ξ two-loop `Y⁴` finite counterterm `(3ξ²+519ξ+4558)/1440` (a change δ of it would shift `L¹` by `−4δ/3`).
- ξ = 1 against Paper II (l. 1045–1062, verified in the TeX): needed `T_ct = 2/(27ε²) − 505/(324ε)`; Paper II
  `B^{3,inv}[T6] = 12/162 = 2/27`, `A^{3,inv} + Ā^{3,break} = −2552/1620 + 18/1080 = −505/324`. Longitudinal: pole `−1/60 = −Ā^{3,break}[T6]`
  (`18/1080`), constant `17621/10800 + 88ζ3/225 = −F^{3,break}[T6]` (`−(35242 + 8448ζ3)/21600`). All four numbers agree exactly.
  Together with Sec. 3 this reproduces every three-loop photon two-point coefficient of Paper II that is visible at four-dimensional
  external momentum (`B^{inv}`, `A^{inv}`, `Ā^{break}`, `F^{break}`, both charge structures); the evanescent `Ĉ, B̂, Â` are not tested.
- New at general ξ (referee, single code): `B^{3,inv}[T6] = ξ(ξ+3)/54`, `Ā^{3,break}[T6] = ξ(ξ+5)/360`,
  `A^{3,inv}[T6] = −(149ξ²+749ξ+4206)/3240`, `F^{3,break}[T6] = −`(longitudinal constant above);
  `z_A⁽³⁾[T6] = ξ²(192323/1360800 − 337ζ3/3150) − ξ(55123/680400 + 377ζ3/1575) − 7765333/1360800 − 1541ζ3/3150`
  (ζ5 cancels, ζ3 does not; quadratic in ξ). Four-loop ξ-term in `T2T6`: `b0 d1 ξ = (55123/1020600 + 754ζ3/4725) ξ`.
  With Sec. 4 the complete four-loop abelian ξ-dependence `ξ(b0d1 − b1B)` is fixed:
  `−61/108 ξ T4² − 61969/6561000 ξ T2²T4 + (55123/1020600 + 754ζ3/4725) ξ T2T6` (minimal Paper-II-type finite counterterms at three loops).

## 6. Caveat (iv), trackL3, E13 (attack d)

- `trackH.tex` l. 149, caveat (iv): "the three-loop β_e should differ by a ξ-dependent term ∝ β_ξ∂_ξ of the shift". This is wrong
  for the abelian theory, for the reason the worker gives: with `γ_A⁽¹⁾ = −b0` the two ξ-dependent terms of the trackL3 formula,
  `−2b0c2(ξ)` and `−2γ_A⁽¹⁾ξ c2′`, combine to `−2b0(c2 − ξc2′)`, ξ-independent for linear `c2`. (It was labelled "referee's
  inference, not computed"; it was an incomplete inference.)
- trackL3 itself (`trackL_twoloop_conv.tex` l. 136–140) is correct and already consistent with the abelian null result: its printed
  ξ-dependent part `ξ(ξ+3)[431/3456 C_A²S2 − 167/864 C2C_AS2]` (and the KS variant) carries an explicit `C_A` in every term. The error is
  only in the J5 index line, which attached "Track H caveat iv" (abelian) to the E13 non-abelian term, and in E6's caveat
  "three-loop β_e agreement not implied (J5)". E13's own statements (`∂_ξz_g⁽²⁾ ≠ 0` already in `C2S2`; `a_B` is a ξ-dependent
  parametrisation; the b2 term is convention-specific) stand. E13 should gain the remark that in the abelian theory the
  ξ-dependence of `a_B` is the one-loop-order rescaling by the RG invariant `aξ` and reaches β only at four loops.
- Non-abelian numbers re-derived from the E13 slopes: `−C_A ξ(ξ+3) ∂_ξz_g⁽²⁾` with `∂_ξz_g⁽²⁾ = −431/3456 C_AS2 + 167/864 C2S2`
  (longitudinal) or `−1619/17280 C_AS2 + 61/432 C2S2` (KS) gives the trackL3 brackets. Abelian link: `z_g = −z_A/2`,
  `∂_ξz_g[C2S2] = 61/432` (KS) ✓. This rests on `z_g⁽²⁾` being linear in ξ (E13 numbers, two codes) and is not tested at three loops.

## 7. Required revisions

R1 (minor). Sec. 1 item 1 and the table: "with λ(ξ) b2 is the same" holds for the normalisation `λ(0) = 0` used in trackL3; E13 fixes λ
only up to a constant, and a constant `λ0` shifts `b2B` by `b0 λ0`. Say so.
R2 (minor). Item 1: "T6 is NDR's" was a prediction in the note, not a result; cite the referee computation (Sec. 5) or mark it \tagC.
R3 (minor). Sec. 5, first bullet: "bar moments are needed to degree 6" is a miscount. The longest trace has 6 propagator and 4 gauge
momenta, i.e. degree 5; my `T6` run uses a degree-5 table. The cost estimate "1–3 h" is too high (about 15 min, Sec. 5).
R4 (minor). Add the one-coupling argument (`a_N = a(1 − Bκa − Aa²)`, κ = aξ) with its consequence `−Bb1ξ` at four and `B²b0ξ²` at five
loops, and the Landau-gauge cross-check; it is the cleanest answer to "why is a ξ-dependent z harmless".
R5 (minor). State what is shared between worker and referee computations (Forcer, Paper II counterterm values) and that the
2312.11291 comparison now includes the longitudinal pole and finite part.
R6 (wording). "Track H caveat (iv) and the abelian reading of J5 are wrong: they keep … but drop …" — trackL3's formula never dropped
it; the dropping happened in the Track H caveat and in the index wording. Say that.
R7 (optional). List the complete set of excluded three-loop `T2T4` graphs explicitly (two loops joined by two photons with one external
leg each ∝ (TrY³)²; the four-photon finite counterterm with two legs closed through a dressed photon: scaleless). I checked the
list; I found nothing missing.

## 8. Proposed index status

- J5: CLOSED for the abelian theory, ESTABLISHED (two codes for the `T2T4` part; RG algebra two derivations; `T6` part referee
  code only, SINGLE-CODE). Text as proposed by the worker, with: "T6 part computed by the referee (logs = NDR at general ξ,
  ξ = 1 poles = 2312.11291)". Remaining open: non-abelian `ξ(ξ+3)C_A[…]` untested.
- Track H caveat (iv) and E6 caveat: replace as the worker proposes; add an H-entry "caveat (iv) WRONG for the abelian theory".
- E13: add "∝ C_A, coefficient `−C_A(ξ+3)` = running of `aξ`; abelian: first at four loops (`−61/108 ξT4²`; referee, single code: `−61969/6561000 ξT2²T4 + (55123/1020600 + 754ζ3/4725)ξT2T6`)".
- New E-entry "three-loop `T2T4` photon at general ξ": poles and logs ESTABLISHED (two codes); `Ā`, `F`, `A^{inv}` split and
  `z_A⁽³⁾[T2T4]` SINGLE-CODE (referee). `T6` entry: see Sec. 5, SINGLE-CODE (referee).

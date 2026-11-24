# Referee report: Track L5, `trackL_gaps.tex` (code `calc/trackL5/`)

Referee code: `calc/refL5/` (`run_all.sh`, about 4 min, one process, `nice 19`, `ulimit -v 2 GB`).

**Engine and builder, independent of the worker.**
- Integrals: FORM 4.3.1 with Forcer, i.e. massless propagator IBP in genuine MS-bar (`keepzeta2`).
- BMHV hat components: a conditional-moment table E[ĥ₁₁ⁱĥ₁₂ʲĥ₂₂ˡ | G], derived here from Wishart moments (`hatmom.py`).
  - Checked by Monte Carlo at integer m (`hatmom_mc.py`).
  - Its degree-2 entries agree with an unrelated table in `calc/trackM3`.
- Diagram builder `gen.py`, written from Peskin rules. It shares nothing with `calc/trackL5`, `refL2b`, `refL3`, `refL4` or `trackL2–4`.
- Counterterms:
  - BM's S₂ two-point counterterms were re-derived analytically: the singular one including the evanescent ĥ² piece, and the finite one from the one-loop conversion z_G = 5/6.
  - The fermion C₂ counterterms were re-derived from my own one-loop self-energy (B−N = (1+2ξ)/3) and vertex.
- Colour: by hand, checked with explicit SU(N), N = 2…5 (`colour_check.py`).
- The d^{axy} (Furry) part of the triangle was checked to integrate to zero in both schemes and both kinematics (`furry_check.py`).

**Validation before attacking.** At ψ̄(p)G(0)ψ(p) the new engine reproduces every function of `calc/trackL3/fvertex.out` exactly, as full functions (poles, L, L², ζ₃, finite parts, both schemes, general ξ):
- one-loop C₂ and C_A, A and B;
- two-loop C₂S₂ and C_AS₂, A and B.

Nothing was fitted.

## Verdicts

| # | Claim | Verdict |
|---|---|---|
| 1 | E12 z_ψ = Δ_ψ̄ψ (vertex placement); KS/L z_ψ = Δ_ψ̄Gψ − s′ = E12 − K; the four KS/L values; "no further test" | **CONFIRMED**, with one **OVERCLAIM** in the wording ("only K is fixed"), see R1 |
| 2 | KS/L C₂² + (7+5ξ)²/72 = Track H Y⁴; C₂S₂ − Track H Y²TrY² = −5/4 | **CONFIRMED**. The −5/4 is now *derived* diagram by diagram (upgrade) |
| 3 | ψ̄(p)G(p)ψ(0): remainders = zero-gluon-momentum values, no IR issue | **CONFIRMED** on the independent engine (full functions identical to the worker's) |
| 4 | Ghost second kinematics reproduces κ | **CONFIRMED** at the level of outputs and arithmetic; **not recomputed** on my engine |
| 5 | Gluon C₂S₂: T_B − T_N = (245−167ξ)/432, N = (17+5ξ)/48 | **CONFIRMED** on the independent engine |

### Claim 1 (algebra, `zpsi_algebra.py`)

**Equations.** From Δ_ψ̄ψ + n_kin = z_ψ and Δ_ψ̄Gψ + n_V = z_ψ + s′:
- KS form (n_V = 0): z = Δ_ψ̄Gψ − s′, and n_kin = −K, with K = Δ_ψ̄ψ − Δ_ψ̄Gψ + s′.
- Vertex form (n_kin = 0): z = Δ_ψ̄ψ, and n_V = K.

So z_KS − z_vertex = −K identically.

**Values.** With the two-code inputs (Δ_ψ̄ψ from E10, K from E11/E14), the KS/L values are reproduced exactly. They are listed in the E12 text under Index changes.

**s′ = 0 in the pure-YM colours.** This holds: pure-YM graphs are identical in the two schemes, and z_{g,G}⁽¹⁾ ∝ S₂.

**"No further test" is correct.** At O(a²), z_ψ⁽²⁾ enters only tree-level 1PI functions with ψ legs:
- ψ̄ψ and ψ̄Gψ enter;
- R̄cψ does not, since it is ∝ z_g + ½z_c with R̄ scaled inversely;
- the extended-BRST (ξ) identity constrains z_g, not z_ψ.

The first genuine test is the three-loop scheme-change formula for γ_ψ.

The placement shift c∫ψ̄iD̸̄P_Rψ is BRST invariant. On p̂ = 0 right-handed functions it equals a ψ rescaling with R̄ inverse; the P_L and p̂ parts are sterile.

**Overclaim (R1).** The note says "only K ≡ n_V − n_kin is fixed … z_ψ is a one-function fit in any convention". But s′ itself depends on the ghost-sector placement: s′ = (Δ_c̄Gc + n_ρ) − (Δ_c̄c + n_c̄c), as in L4 Sec. "What is convention".
- Under L4's σ direction, K → K + σ, z_KS → z_KS − σ, and z_vertex is unchanged.
- So the KS/L column holds only in the full KS/L convention: n_V = n_ρ = n_c̄c = 0, n_ζ = κ, B as in E14.
- The C₂C_A row is tied to keeping B[C₂C_A] = ξ(33−17ξ)/576. With σ = C₂C_A ξ(33−17ξ)/576 that B is removed and z_KS[C₂C_A] moves by −σ.
- The vertex-form z_ψ (= E12) is invariant under both freedom directions.

This strengthens the worker's own remark that the KS/L z_ψ is "not a natural field conversion". It must be stated where E12 is rewritten.

### Claim 2

- Arithmetic is exact: −(127ξ²+626ξ+14767)/2880 + (7+5ξ)²/72 = (873ξ²+2174ξ−12807)/2880 = E5 Y⁴.
- KS/L C₂S₂ − E5 Y²TrY² = −13500/10800 = −5/4. This equals −5/6 (self-energy offset, E10) − 5/12 (K offset, L3 §4).

**"Explained" was only argued before.** E10 says "not derived diagram by diagram". I derived it in `run_se.py`. I recomputed the two-loop C₂S₂ fermion self-energy and the vertex with BM's finite GG counterterm, and again with its transverse (5/6)S₂ piece switched off, which is Paper I's photon convention. The results:
- BM convention: Δ_ψ̄ψ[C₂S₂] = −(2679ξ²+1792ξ+55129)/43200, Δ_ψ̄Gψ[C₂S₂] = −(552ξ²+471ξ+17977)/10800, K[C₂S₂] = (16779+92ξ−471ξ²)/43200. These are third-code confirmations of E10 and E11.
- Paper I convention: Δ_ψ̄ψ = −(2679ξ²+1792ξ+19129)/43200, which is exactly Track H's s_B − s_N finite part, −(…+94729)/43200 + 7/4. Δ_ψ̄Gψ = −(552ξ²+471ξ+4477)/10800, which is exactly Track H's z_ψ(Y²TrY²). K = −(471ξ²−92ξ+1221)/43200, which is −1/27 at ξ = 1, the abelian value.
- So the offsets −5/6, −5/4 and +5/12 come entirely from the transverse 5/6 insertion, at every ξ.

**E5's Y⁴ entry.** It now follows from the non-abelian data:
- Δ_ψ̄ψ[C₂²] is two-code (L2, refL2b);
- K[C₂²] is two-code (L4, refL4).

The worker cites only the K side. Both inputs are needed.

### Claim 3 (priority; `run_vertex.py 2`, `analysis_vertex.out`)

**Full functions.** The full two-loop functions at ψ̄(p)G(p)ψ(0) agree term by term with the worker's `analysis_kin2.out`. In units a²·colour, A γ̄^μ + B p^μp̸/p²:
- **NDR C₂S₂:** A = −L/3 + 41/36 − 1/(2ε); B = 4L/3 − 26/9.
- **BMHV C₂S₂:** A = −L/3 − (552ξ²+471ξ−12323)/10800 + (24ξ²−3ξ−1)/(180ε); B = 4L/3 − 41/9.
- **NDR C_AS₂:**
  - A = −L²/4 + L(2ξ²+31)/12 − (40ξ²+48ξ+288ζ₃+669)/144 − 5/(24ε) + 1/(4ε²);
  - B = −L(ξ²+9)/6 + (5ξ²+6ξ+36ζ₃+48)/18.
- **BMHV C_AS₂:**
  - A = −L²/4 + L(4ξ²+77)/24 − (44019ξ²+23437ξ+172800ζ₃+663544)/86400 + (33ξ²−241ξ−1072)/(1440ε) + 1/(4ε²);
  - B = −L(ξ²+9)/6 + (35ξ²+24ξ+144ζ₃+327)/72.

**One loop.** At this kinematics:
- NDR: A[C₂] = −ξL + ξ − 2 + ξ/ε, B[C₂] = 2; A[C_A] = −(3+ξ)L/4 − ξ²/4 − ξ/2 + 13/4 + (3+ξ)/(4ε), B[C_A] = ξ²/4 + ξ − 9/4.
- BMHV − NDR = (7+5ξ)/6 on A[C₂] only. So E9 holds here as well.

**Compositions** (2z_g⁽¹⁾ + z_ξ⁽¹⁾ξ∂_ξ)F_N⁽¹⁾:
- C₂S₂: 5/3 on A, −5/3 on B;
- C_AS₂: 5L/8 − 5ξ²/24 − 65/24 on A, 5ξ²/24 + 15/8 on B.

**Remainders.**
- Δ_ψ̄Gψ[C₂S₂] = −(552ξ²+471ξ+17977)/10800 and Δ_ψ̄Gψ[C_AS₂] = −(2019ξ²−5363ξ+28144)/86400. Both are identical to zero gluon momentum.
- The B remainders are 0, and the A remainders are free of L and ζ₃.
- The C₂S₂ composition, which is zero at q = 0, is nonzero here and cancels exactly. This is a genuine test.

**IR.** I find no IR problem.
- (a) The BMHV and NDR poles of A are identical in the two kinematics: C₂S₂ −1/(2ε) for NDR and (24ξ²−3ξ−1)/(180ε) for BMHV; C_AS₂ as listed above. One-loop poles are also equal. An IR divergence from the p = 0 fermion would add kinematics-dependent poles.
- (b) Power counting. At the zero-momentum vertex the adjacent gluon and fermion carry the same momentum k. The product is at worst k̸/k⁴ ~ k⁻³, with or without ξ terms. A bubble or counterterm dressing only adds (k²)^{−ε} or a k² × k⁻⁴ factor. This is integrable in 4D, so no IR pole arises.
- (c) The L-dependence cancels in Δ after a nonzero composition.

Status: two codes, both at symbolic ξ.

### Claim 4

I did not rerun the ghost sector on my engine. What I checked:
- The worker's second-kinematics functions agree with `calc/trackL3/ghostsector.out` (cGc_q0, zcc_q0) in both schemes:
  - c̄Gc: NDR L/2 − 29/24; BMHV L/2 − (41ξ²−81ξ+2112)/1152 + ξ(5ξ−9)/(96ε);
  - ζcc: NDR L/2 − 5/6; BMHV L/2 − 5(2ξ²+63)/216 + ξ²/(18ε).
- The composition −5/8 follows from F₁ = −ξL/2 + (ξ+3)/4 + ξ/(2ε).
- Remainders: ξ(81−41ξ)/1152 and −5ξ²/108.
- κ = Δ_c̄Gc − Δ_ζcc = ξ(37ξ+243)/3456.

So the ghost second kinematics is two-engine:
- trackL2 engine with the author's builder;
- refL2b engine with the worker's builder and refL3's `rules.py`.

### Claim 5 (`run_gluon.py`)

The C₂S₂ part of ⟨GG⟩ from my own graphs:
- the vertex-type fermion loop;
- two self-energy-insertion loops;
- the bubble with kinetic, finite and vertex counterterms.

Results:
- NDR T = −2L + 55/6 − 8ζ₃ + 1/ε, N = 0.
- BMHV T = −2L + (4205−167ξ)/432 − 8ζ₃ + 2(2+ξ)/(9ε), N = (17+5ξ)/48.
- Hence T_B − T_N = (245−167ξ)/432.
- One-loop bubble: NDR T = 2/(3ε) − 2L/3 + 10/9, N = 0; BMHV T = 13/9, N = −1/3. All as claimed.

The colour factors (1, −1/2), (1, 0), (1, 0) were checked with explicit SU(N).

I did not check the C_AS₂ part of the worker's assembly. It is already two-code (trackL2, refL2b).

The worker is right that E10's "not independently recomputed" was stale. `trackL3/gluon.out` and `refL3/fermion.out` both contain the BMHV C₂S₂ T and N.

## Required revisions (by severity)

1. **R1 (medium, conceptual).** In §2 replace "So only K ≡ n_V − n_kin = … is fixed" with "For a given ghost-sector placement (n_ρ, n_c̄c), only K … is fixed". Then add:
   - the σ direction of L4 shifts K by σ and z_KS by −σ;
   - z_vertex = Δ_ψ̄ψ is invariant;
   - the KS/L column means n_V = n_ρ = n_c̄c = 0, n_ζ = κ, B as in E14 (C₂C_A row tied to B[C₂C_A]).

   The same qualification must go into E12 (text below).
2. **R2 (medium, status).**
   - §3 "Status": the vertex second kinematics is no longer single-code; cite refL5 (FORM/Forcer, identical full functions).
   - §4 "four codes" overcounts: trackL5 and refL3 share the refL2b engine and the bubble/counterterm blocks. Say instead: four independent engines (Track H Mathematica, trackL2 engine, refL2b engine, refL5 FORM/Forcer).
3. **R3 (low).** §2 remark (Track H): replace "explained in L3 Sec. 4" with the derivation. Switching off the transverse 5/6 S₂ part of BM's finite GG counterterm reproduces Track H's Y²TrY² self-energy and z_ψ exactly at all ξ (refL5 `run_se.py`). For E5 Y⁴, cite both two-code inputs (Δ_ψ̄ψ[C₂²]: L2/refL2b; K[C₂²]: L4/refL4).
4. **R4 (low, scope).** State in §1 item 2 and §3 that the ψ̄(p)G(p)ψ(0) check covers only the S₂ colours. K[C₂²], K[C₂C_A], K[C_A²] beyond zero gluon momentum, and R̄cψ at p̂ ≠ 0, are not done.
5. **R5 (low).** §3: add the power-counting IR argument, so that the pole equality is not the only argument.

## Index changes

**E5**, Status line. Replace "two-loop z_ψ(ξ) at ξ ≠ 1 SINGLE-CODE" with:
> two-loop z_ψ(ξ) ESTABLISHED: the Y⁴ entry equals the E12 KS/L C₂² value + z₁²/2 (inputs two-code: Δ_ψ̄ψ[C₂²] trackL2/refL2b, K[C₂²] trackL4/refL4); the Y²TrY² entry and the Y²TrY² self-energy remainder were recomputed by refL5 (FORM/Forcer, Paper-I photon convention), exactly.

**E10**, Status line. Replace "Gluon C₂S₂ not independently recomputed in the non-abelian code (it equals Track H's abelian result)." with:
> Gluon C₂S₂ T, N (all ξ, both schemes): trackL3/gluon.py (trackL2 engine), refL3/fermion.py and trackL5/gluonS2.py (refL2b engine; L5 with explicit SU(N) colour in the C_AS₂ assembly), refL5 (FORM/Forcer) and Track H; four independent engines agree.

**E10**, Convention note. Replace the last sentence "The mapping of the 5/6 onto that insertion was not derived diagram by diagram." with:
> Derived diagram by diagram (refL5/run_se.py): with the transverse (5/6)S₂ part of BM's finite GG counterterm switched off, the C₂S₂ self-energy and vertex remainders become Track H's exactly; offsets −5/6 (ψ̄ψ), −5/4 (ψ̄Gψ, = z_ψ), +5/12 (K).

Add "R: referee_report_gaps.md (calc/refL5)".

**E11**, Status line. Replace it with:
> Status: ESTABLISHED (two codes at general ξ). Second kinematics: c̄(p)G(0)c(p), ζ(0)c(p)c(−p) on two engines (trackL3/ghostsector.py, trackL2 engine; trackL5/kin2.py, refL2b engine; identical full functions), κ(ξ) from them alone. ψ̄(p)G(p)ψ(0), S₂ colours, on two codes (trackL5, refL2b engine; refL5, FORM/Forcer; identical full functions): remainders = zero-gluon-momentum values, B remainders 0, poles equal in both kinematics (no IR effect of the zero-momentum fermion); K[C₂S₂], K[C_AS₂] also follow from the second kinematics. N: trackL_twoloop_conv.tex §§1–4; trackL_gaps.tex §3. C: calc/trackL3/, calc/trackL5/. R: referee_report_twoloop_conv.md (calc/refL3); referee_report_gaps.md (calc/refL5).

**E12**, main text. Replace from "z_ψ⁽²⁾ (non-symmetric counterterm on the vertex): …" to the end of the line with:
> z_ψ⁽²⁾ depends on where the non-invariant fermion counterterm sits (for a given ghost-sector placement only K = n_V − n_kin is fixed). KS/L convention (consistent with E11/E14: n_V = 0, kinetic −K, n_ρ = n_c̄c = 0, n_ζ = κ, B as E14): C₂² −(127ξ²+626ξ+14767)/2880, C₂C_A (30073+4545ξ−42ξ²)/3456, C_A² −(73ξ²+994ξ+8853)/7680, C₂S₂ −(552ξ²+471ξ+17977)/10800, C_AS₂ −(519ξ²+712ξ−16231)/86400 (ξ = 1: −97/18, 2161/216, −31/24, −95/54, 25/144). Vertex convention (n_kin = 0, n_V = K): z_ψ = Δ_ψ̄ψ: C₂² −(121ξ²−412ξ+5651)/2880, C₂S₂ −(2679ξ²+1792ξ+55129)/43200, C₂C_A (66229+12762ξ−591ξ²)/17280, C_A² = C_AS₂ = 0. The two differ by exactly K in every colour. The vertex-convention values are invariant under E14's σ trade; the KS/L ones shift by −σ (the C₂C_A row assumes B[C₂C_A] is kept). Check: KS/L C₂² + z₁²/2 = E5 Y⁴ at all ξ; KS/L C₂S₂ − E5 Y²TrY² = −5/4 (E10).

**E12**, Status line. Replace it with:
> Status: ESTABLISHED for the E11 entries and for all z_ψ entries (inputs Δ_ψ̄ψ, K two-code; conversion algebra and values checked by refL5). The z's are fits (one function, one constant) and convention dependent. z_ψ⁽²⁾ has no further test at this order: it enters only ψ̄ψ and ψ̄Gψ at tree level; the first test is the three-loop γ_ψ scheme-change formula. N: trackL_twoloop_conv.tex §5; trackL_gaps.tex §2. R: referee_report_gaps.md. Ours? yes.

**J9**. Replace it with:
> **J9. Track L.** Pure-YM colours (K[C₂²], K[C₂C_A], K[C_A²]) of the two-loop vertex beyond zero gluon momentum, and R̄cψ at p̂ ≠ 0 (the S₂ colours at ψ̄(p)G(p)ψ(0) are done, E11); scalars, Yukawas, reducible representations; p̂ ≠ 0; three loops.

That is, delete "independent non-abelian gluon C₂S₂" and "second-kinematics checks of L3 (single-code)". Also update J2's "Remaining" to point at the new J9 wording.

## Files

`calc/refL5/`:
- Engine and hat moments: `gen.py` (builder), `hatmom.py` / `hatmom.h` / `hatmom_mc.py`.
- Claims 1 and 2: `zpsi_algebra.py`.
- Claim 3: `run_vertex.py`, `analysis_vertex.py`.
- Claim 5 and one-loop checks: `run_gluon.py`.
- Self-energy and the −5/6, −5/4, 5/12 offsets: `run_se.py`.
- Colour and Furry checks: `colour_check.py`, `furry_check.py`.
- Driver: `run_all.sh`.
- FORM inputs and outputs: `work/`.

No worker file was edited.

# Referee report: Track L4, `trackL_colour_K.tex` (C₂², C₂C_A, C_A² parts of K; two-loop R̄cψ and B)

## How I checked it

All the new code is in `calc/refL4/`. `run_all.sh` runs everything in about 5 min, as a single process, using under 150 MB, with sympy and numpy. Nothing is imported from `calc/trackL2`, `calc/trackL3` or `calc/trackL4`.

- **Engine.** `eng/` is a copy of `calc/refL3/eng`, which is itself the `calc/refL2b` engine. The worker uses the trackL2 engine instead. This one uses:
  - Feynman-parameter and triangle-rule integrals;
  - a Wishart average for the barred/hatted split in BMHV;
  - its own Dirac traces by perfect matchings.
- **Builder (`build.py`, new).** Diagrams are typed graphs: qqg, ggg, gggg, ccg and R̄ vertices, plus counterterm vertices.
  - **Momentum routing is automatic.** Momentum conservation is solved linearly, then the code searches loop-momentum substitutions until every line is in the engine family {k, l, k−p, l−p, k−l}. No routing was written by hand, so none is shared with the worker.
  - **Colour.** My own SU(N) generators for N = 2…5, a full einsum contraction, and an exact fit to the Casimir basis with the residual asserted to vanish.
  - **Constants.** Peskin rules as in `calc/refL3/rules.py`. Every i, symmetry factor and ghost-loop sign comes from the rules. Nothing is fitted.
- **Diagrams (`diagrams.py`, new).**
  - Vertex: zero-momentum insertions into my own five SE parents, plus one-loop×CT graphs.
  - R̄cψ: the 1PI graphs from my own enumeration (see (c)), in **two kinematics**: R̄(−p)c(0)ψ(p), which is the worker's, and R̄(−p)c(p)ψ(0), which is new.
  - The C_AS₂ part of R̄cψ uses the fermion-bubble rule and the BM S₂ gluon counterterms copied from `calc/refL3/rules.py` (the earlier referee's code).
- **Literature read.**
  - BM 2004.14398 `1LoopRTheory.tex`, eqs. SingularCT1Loop and FiniteCT1Loop.
  - KS 2504.06080 `main.tex`: two-loop singular counterterms, eq. (4.6) and the vertex, plus eqs. (4.15)–(4.21).
  - L 2610.38618 `two_loop_analysis.tex`: S_fct^(2), 𝓑_R and 𝓚_R.
  - 2312.11291 `main.tex`, eq. Sfct_2-Loop.

**ξ is symbolic throughout** (η = 1−ξ), so every number below holds at general ξ. Values at ξ = 0, 1, 2 are quoted only for convenience. Total run time: vertex 75 s (NDR) + 89 s (BMHV); R̄cψ 8 s.

## Verdicts

| # | Claim | Verdict | My value |
|---|---|---|---|
| 1a | K[C₂²] = (3ξ²+519ξ+4558)/1440 | **CONFIRMED** | Same, at symbolic ξ. ξ = 0, 1, 2: 2279/720, 127/36, 701/180. It equals 2312.11291 eq. Sfct_2-Loop (−e⁴(3ξ²+519ξ+4558)/1440 Y⁴ ψ̄i∂̸̄P_Rψ; I checked the TeX). |
| 1b | K[C₂C_A] = −(381ξ²+9963ξ+84136)/17280 | **CONFIRMED** | Same. ξ = 0, 1, 2: −10517/2160, −1181/216, −52793/8640. Δ_ψ̄Gψ = (30073+4545ξ−42ξ²)/3456 and Δ_ψ̄ψ = (66229+12762ξ−591ξ²)/17280, both the same as the worker's. |
| 1c | K[C_A²] = (73ξ²+994ξ+8853)/7680 | **CONFIRMED** | Same. ξ = 0, 1, 2: 2951/2560, 31/24, 3711/2560. Δ_ψ̄ψ[C_A²] = 0. |
| 1d | ξ = 1 values = L 𝓚_R and KS | **CONFIRMED** | L: 127/36, −1181/216, 31/24. KS (SU(2)): −1181/108 = 2×(−1181/216) and 31/6 = 4×(31/24). |
| 1e | K = Δ_ψ̄ψ − Δ_ψ̄Gψ with z_g + ½z_G = 0 in these colours | **CONFIRMED** | This holds **because** BM's YM and ghost singular counterterms are d-dimensional (BM eq. SingularCT1Loop: S_GG, S_GGG, S_GGGG, S_c̄c, … unbarred; only the S₂ parts barred). See 4. |
| 1f | BMHV−NDR vertex poles ξ(ξ−9)/12ε, −(51ξ²+147ξ+706)/288ε, 0 | **CONFIRMED** | Same. |
| 2a | R̄cψ remainder local; B[C₂C_A] = ξ(33−17ξ)/576, B[C_A²] = ξ(27−11ξ)/384, B[C_AS₂] = −ξ(3ξ+277)/3456 | **CONFIRMED** | Same at symbolic ξ, **in both kinematics** (see (b)). ξ = 2: −1/288, 5/192, −283/1728. ξ = 1: 1/36, 1/24, −35/432 = L 𝓑_R = KS (1/18, 1/6, −35/216 with C_A = 2). |
| 2b | B[C₂²] = B[C₂S₂] = 0 | **CONFIRMED** | There are no such graphs at two loops (checked: the C₂² coefficient is identically 0). |
| 2c | B vanishes in Landau gauge | **CONFIRMED in the KS/L convention**, convention dependent in general | Δ_R̄cψ ∝ ξ also at ψ(0), where single graphs are **not** ∝ ξ (the NDR C_A² finite part has a ξ⁰ term (6−9ζ₃)/16). Under the σ trade of (d), B → B − σ, so B(0) = 0 is a property of the convention. |
| 2d | B[C_AS₂] + κ = 17ξ(ξ−1)/1728; Δ_R̄cψ[C_AS₂] − Δ_ζcc the same | **CONFIRMED** | Same. "ξ = 1 coincidence": B + κ also vanishes at ξ = 0. Better wording: "not an identity". |
| 2e | **K − B convention-invariant** | **WRONG** | Under the note's own σ trade, K → K+σ and **B → B−σ**, so K + B is invariant. The worker's own ρ̃-form example (K fixed, B → 17ξ(ξ−1)/1728) changes K − B by κ. Correct statement: see (d). |
| 2f | B[C₂C_A] unavoidable in every convention (representation argument) | **OVERCLAIM** | True for several representations, or for representation-blind (universal) conventions: B_R − B_R′ = (C₂(R)−C₂(R′))C_A·B[C₂C_A] is invariant. False for one irreducible representation, which is the setup of the track notes: there C₂(R) is a number, and σ = C₂C_A B[C₂C_A] is an allowed ghost-sector choice. |
| 2g | B[C_A²], B[C_AS₂] can be moved into the ghost sector | **CONFIRMED**, with correction | They can. "The trade also moves K and κ" holds for the σ trade (n_ρ, n_ζ). In the ρ̃-form trade (n_ρ = n_cc = −κ, n_ζ = 0), K does **not** move. |
| 3a | Vertex = zero-momentum insertions into SE skeletons + one-loop×CT, complete | **CONFIRMED** | Background-field derivative argument; my independent construction gives the same 28 two-loop + 12 CT graphs. |
| 3b | Ten R̄cψ graphs; graphs with external c or ψ at the R̄ vertex are 1PR | **CONFIRMED** | Same ten from my enumeration. Minor: the crossed ghost–fermion exchange `dc` vanishes identically by colour (all N). |
| 4 | Pure-YM one-loop counterterms d-dimensional in both schemes | **CONFIRMED, and stronger than a convention** | It is BM's prescription. With 4-dim (barred) YM counterterms instead, the BMHV−NDR remainders become **non-local** (L terms in C₂C_A and C_A²) and the KS poles fail. That alternative is not admissible without an extra evanescent YM counterterm. |

## (a) Independent recomputation

`analysis_vertex.out`: 32 checks, 0 failures. `analysis_rc.out`: 32 checks, 0 failures.

**Tests passed by my code, with nothing fitted:**
- NDR two-loop SE C₂² = Chetyrkin–Retey.
- NDR abelian Ward identity at two loops (A_vertex = s_SE, B = 2∂_L s), including finite parts.
- NDR vertex single poles = Larin–Vermaseren γ₁^(2)/2 for C₂², C₂C_A, C_A² at general ξ.
- Double poles = RG.
- BMHV vertex poles at ξ = 1 = KS for all three colours.
- The p^μ p̸ remainder vanishes, and every remainder is free of L, ζ₂, ζ₃.
- One loop: z₁ = (7+5ξ)/6, no C_A difference.
- R̄cψ one-loop BMHV−NDR = ξ/4 in **both** kinematics, cancelled by BM's finite −ξC_A/4 S_R̄cψ (FiniteCT1Loop, checked).
- NDR R̄cψ: C_A² single pole ξ(ξ+5)/16 (Chetyrkin), double pole = RG, no C₂C_A or C_AS₂ pole, in both kinematics.
- BMHV R̄cψ poles at ξ = 1 = KS (−5/8ε², −1/6ε, 1/18ε) in both kinematics.

**Every remainder agrees with trackL4 at symbolic ξ:**
- the vertex remainders Δ_ψ̄Gψ;
- the self-energy remainders Δ_ψ̄ψ;
- all three K;
- Δ_R̄cψ in C₂C_A, C_A² and C_AS₂;
- all B.

I also checked the literature transcriptions used as tests in both codes against the TeX: KS (4.6) R̄ singular CT, the KS vertex singular CT, and KS/L finite K and B. All are correct, including signs. KS's bracket equals +(poles), given the global −1/256π⁴.

## (b) Second R̄cψ kinematics, R̄(−p) c(p) ψ(0)

The individual graphs differ strongly from k_c = 0:
- NDR C₂C_A total: 0 instead of −ξ²/2.
- The NDR C_A² finite part has ξ⁰ and ζ₃ terms that are absent at k_c = 0.
- The gluon-CT graph is non-zero here.

Yet:
- **The BMHV−NDR poles are identical** in the two kinematics: ξ(ξ−5)/24ε, −3ξ(ξ+1)/16ε and ξ(9ξ−1)/144ε.
- **The finite remainders are identical**: Δ_R̄cψ = ξ(33−17ξ)/576 (C₂C_A), ξ(27−11ξ)/384 (C_A²), −ξ(63ξ+17)/1728 (C_AS₂).
- There is no composition term in either kinematics, since Δ^(1) = 0 and F_N^(1) = (ξ/2)(1/ε+1−L) is the same in both.

This is a genuine locality test of B. The ξ ∝ property of the remainder survives even though single graphs are no longer ∝ ξ. The note's statement that locality was "tested only by the absence of L" can now be upgraded.

## (c) Diagram sets

**Vertex.** Γ_ψ̄Gψ(p, 0, p) = ∂Σ(p; A_ext)/∂A_ext at A_ext = 0, with A_ext a constant background in the gauge-fixed action. At first order:
- V₃(A+A_ext) gives the gluon-line insertion;
- V₄(A+A_ext) gives (1/3!)Γ₄(ext,·,·,·), i.e. the 3-gluon → 4-gluon replacement;
- the fermion and ghost bilinears give the fermion- and ghost-line insertions.

Replacing each of the n V₃'s, with the parent weight 1/n!, gives the correct 1/(n−1)! weight, so the parent symmetry factor is right. Example: the gluon loop has 1/2 and two loop lines, giving weight 1. Tadpole parents are scaleless. A 1PR parent gives a 1PR vertex graph. Insertions into one-loop graphs give the CT set. One-loop four-gluon and ghost CTs do not enter the one-loop vertex, and the ext-vertex CT on the X position is included.

My graph count: 28 two-loop graphs (the worker's 34 pieces, with each four-gluon vertex split into 3) + 12 CT = 40, the worker's 46.

**R̄cψ.** Let n_f and n_c be the numbers of fermion-line and ghost-line vertices. Counting loops:
- propagator-only gluons: L = (n_f+n_c)/2;
- one ggg vertex: n_f+n_c = 3;
- two ggg vertices, or a two-vertex ghost loop: n_f+n_c = 2.

This gives exactly a2, a3 (3,1); dl, dc (2,2); g1, g2 (1,3); b (2,1); e (1,2); cg; cgh. The pairings dropped are a self-energy on an external leg (1PR) or tadpoles. Graphs with c_ext or ψ_ext at the R̄ vertex leave a two-point subgraph on the other leg, so they are 1PR. With S₂, a fermion loop can only dress the one-loop gluon. Counterterm graphs: 6 on RC1, including BM's finite −ξC_A/4. **No missing or double-counted graph.**

**Correct in the note but worth saying:** `dc` has colour exactly 0 (my colour code, N = 2…5). It is not in the worker's per-diagram output, so "ten graphs" means nine non-zero ones.

## (d) Theory

**Cohomology statement (no symmetric term moves R̄cψ against ζcc, ρ̃Gc, c̄Gc): CONFIRMED.**
- The only ghost-number −1, dimension ≤ 4 local functional containing R̄ is ∫R̄P_Rψ.
- Its b-variation is the counting operator N_ψ − N_R̄. It annihilates S_R̄cψ (+1 − 1 = 0).
- R̄cψ therefore moves only through L_g and ghost counting, both of which shift ζcc, ρ̃Gc and c̄Gc equally.

**"K − B invariant": WRONG.** Write the ST system after conversion, with n_X the non-invariant coefficient on monomial X:
- ψ̄ψ: Δ_ψ̄ψ + n_kin = z_ψ
- ψ̄Gψ: Δ_ψ̄Gψ + n_V = z_ψ + z_g + ½z_G
- R̄cψ: Δ_R + n_R = s
- ζcc: Δ_ζ + n_ζ = s
- c̄Gc: Δ_c̄Gc + n_ρ = s
- c̄c: Δ_c̄c + n_cc = ½(z_c − z_G)

Here s = z_g + ½z_c. In KS/L form, n_kin = −K, n_R = −B and n_V = 0. Eliminating the z's (`calc/refL4/invariants.py`):

  K = Δ_ψ̄ψ − Δ_ψ̄Gψ + Δ_c̄Gc − Δ_c̄c + n_ρ − n_cc,   B = Δ_R − Δ_c̄Gc − n_ρ,
  **K + B + n_cc = Δ_ψ̄ψ − Δ_ψ̄Gψ + Δ_R − Δ_c̄c** (invariant), while K − B shifts by 2n_ρ.

What this means for the note's text:
- The σ trade (n_ρ = σ, n_ζ → κ+σ) shifts K by +σ and B by **−σ**. The note's "B → B+σ" has the wrong sign, because B = Δ_R − s.
- The worker's own ρ̃-form example (n_ρ = n_cc = −κ, n_ζ = 0) leaves K unchanged and moves B to 17ξ(ξ−1)/1728, so K − B changes by κ. In that trade neither K − B nor K + B is invariant; only K + B + n_cc is.
- "The only freedom is a common shift σ" is incomplete: the n_cc (ρ̃∂c, c̄c) direction is a second freedom, and it is the one used in L3's ρ̃-form.
- Correct invariants (KS/L form, n_cc = 0):
  - K + B [C_A²] = (−147ξ² + 1534ξ + 8853)/7680;
  - K + B [C₂C_A] = −(891ξ² + 8973ξ + 84136)/17280.
  - At ξ = 1 these are 4/3 and −1175/216, matching L: 31/24 + 1/24 and −1181/216 + 1/36.
- The note's "Invariant combinations K − B = (293ξ²+454ξ+8853)/7680, (129ξ²−10953ξ−84136)/17280" is arithmetically K − B, but it is not invariant and should be replaced.

**Representation argument for B[C₂C_A]: OVERCLAIM as stated.**
- Ghost-sector coefficients are representation-blind: one number per theory.
- With several representations (as in KS and L, who sum over R_m), n_ζ and n_ρ are common, so B_R − B_R′ = C_A(C₂(R)−C₂(R′))·ξ(33−17ξ)/576 is convention independent. The C₂-dependent part of B cannot be removed for all representations at once. This is the correct content.
- For one irreducible representation, the stated setup of the Track L notes, C₂(R) is just a number. σ = C₂C_A·ξ(33−17ξ)/576 is then an admissible ghost-sector choice that removes B[C₂C_A], at the price of K → K+σ. "Required in every convention" must be restricted to several representations, or to conventions that are polynomial in group invariants arising from closed loops.

**Landau gauge: argued correctly for the KS/L (and ρ̃) conventions.** At k_c = 0 every R̄cψ, c̄Gc and ζcc graph, including the CT graphs, has the zero-momentum ghost at a c̄Ac vertex contracted with a gluon line, which gives exactly ξq^ν/q². So Δ_R, Δ_c̄Gc and Δ_ζ are ∝ ξ, and so is B. My ψ(0) kinematics confirms the remainder ∝ ξ without relying on that argument. But B itself is convention dependent (B → B − σ), so "B vanishes in Landau gauge" should be stated for the KS/L form. The convention-independent fact is that Δ_R, Δ_ζ and Δ_c̄Gc vanish at ξ = 0.

**d-dim YM counterterms (claim 4).** I reran BMHV with barred S_GG and S_GGG counterterms (`vertex_B_ymbar.out`, `analysis_vertex_ymbar.out`), keeping the NDR side unchanged. Results:
- C₂² is unchanged.
- C₂C_A and C_A² acquire non-local remainders: K[C₂C_A] picks up (13−3ξ)L/18, and Δ_ψ̄Gψ[C_A²] picks up L(ξ²−ξ+10)/12.
- The C₂C_A and C_A² KS pole checks fail.

So the d-dimensional choice is not just "supported by the KS pole match". It is BM's printed prescription, and it is the only one of the two that gives a local conversion. The note's remark "an evanescent YM convention would change C₂C_A, C_A² finite parts" should say it would make the remainder non-local unless a compensating evanescent counterterm is added.

## (e) Wording and overclaims (ranked by severity)

1. **(WRONG)** Sec. "What is convention" and "Invariant combinations". Required changes:
   - replace "K − B is invariant" by "K + B + n_cc is invariant (n_V = 0)";
   - fix the sign of the B shift;
   - replace the two "invariant" formulas by K + B;
   - add the n_cc direction (the ρ̃-form) as a second freedom;
   - in Results item 4, drop "the trade also moves K and κ", or qualify it.
2. **(OVERCLAIM)** "B[C₂C_A] is required in every convention" (Results item 4, Sec. free). Restrict it to several representations, or to representation-blind conventions; for one irreducible representation it can be traded into the ghost sector.
3. **(OVERCLAIM, mild)** "All of them vanish in Landau gauge": add "in the KS/L convention". The invariant statement is Δ_R(0) = Δ_c̄Gc(0) = Δ_ζ(0) = 0.
4. **(Update)** "Single-code at ξ ≠ 1" and "only the k_c = 0 kinematics" (Secs. 3, 4, attack list item 4) are now superseded:
   - K (all three colours) and B (C₂C_A, C_A², C_AS₂) are two-code at symbolic ξ;
   - B is confirmed in a second kinematics.
5. **(Wording)** Attack list item 2 ("an evanescent YM convention would change … finite parts"): it would make the remainders non-local; see (d).
6. **(Minor)** "B = −κ … a ξ = 1 coincidence": B + κ ∝ ξ(ξ−1) also vanishes at ξ = 0. Say "not an identity".
7. **(Minor)** "ten 1PI two-loop graphs": one (crossed ghost–fermion) has colour 0.
8. **(Minor)** The run-time statements are inconsistent: the note says ~2 h for the vertex and 25 min for R̄cψ, `run_all.sh` says 15 min and 10 min, and `rcpsi.out` shows 1401 s.

Numbers I did not recompute: Δ_c̄Gc[C_AS₂] and κ. Both are taken from Track L3, where they were already two-code (`calc/refL3`).

## Files

`calc/refL4/` contains:
- `build.py`, `diagrams.py`: builder and graphs;
- `run_vertex.py` → `vertex_{N,B,B_ymbar}.out/.pkl`;
- `analysis_vertex.py` → `analysis_vertex.out`, `analysis_vertex_ymbar.out`;
- `run_rc.py` → `rc.out/.pkl`;
- `analysis_rc.py` → `analysis_rc.out`;
- `invariants.py` → `invariants.out`;
- `test1.py`: one-loop smoke tests;
- `run_all.sh`.

I made no edits to the worker's files and no commits.

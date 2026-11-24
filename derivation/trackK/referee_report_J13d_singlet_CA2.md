# Referee report: J13d (singlet axial current at O(a_s^2), C_A^2 and C_A n_f; quark-state 3/2)

Note: derivation/trackK/trackJ13d_singlet_CA2.tex. Worker code: calc/trackJ13d/.
Referee code: calc/refJ13d/. It was written from scratch and imports nothing from calc/track*.
- rgen.py: generator, Feynman rules, colour, FORM/Forcer driver.
- rjobs.py: job sets.
- rassemble.py: renormalization and fits.
- Outputs: rassemble.out, run_small.log, run_L3.log.

All computations ran locally under the batch lock and took a few minutes. No lenore jobs remain: 6 were queued, then dequeued and deleted before they started, because the local run took about 2 minutes.

## What the referee computed independently

I recomputed the whole **n_f sector** of Larin's chain at general ξ, on both sides, and renormalized it independently.

**Generator.**
- It builds vertex-level labelled loopless multigraphs on canonical fermion labels.
- Each graph has weight 1/(m_Y · n_G! · ∏ m_e!), summed over the orbit of Y-loop rotations × 3g-vertex permutations. This is the same standard formula the worker uses, implemented separately.
- 1PI is tested with a bridge test.
- Colour uses explicit SU(N) matrices for N = 2, 3, 4, fitted to monomials, with one point held out as a check.
- The Feynman rules are Euclidean with D = ∂ + igA. K_σ carries −(1/3) g f AAA for this sign of g, which I re-derived from ∂K = εFF.

**Graph counts** (all colour non-zero). These agree class by class with the worker's count.out and diag.out.
- lhs one loop: 2. Two loops: J4 12, J3G1 6, J2G2 2.
- lhs three loops, n_f: J2Y2G2 6, J2Y3G1 8, J3Y2G1 12, J2Y4 6, J3Y3 12, J4Y2 12, total 56.
- Gluon self-energy: one loop (quark, gluon and ghost loops); two loops, n_f only (Y4 3, Y3G1 2, Y2G2 1).
- rhs: tree 1; one loop 3; two loops, n_f: K2Y2G2 3, K2Y3G1 4, K2Y4 3, K3Y2G1 2, K3Y3 2, total 14.

**Inputs.** The only inputs were Z_a (from β0, β1), Z_GG̃ = Z_a, and the LO anomaly relation, which normalizes the Z_GJ term. Z_3 was computed from my own self-energy. Z_MS^s at a¹ and a², and Z_GJ (both g_F and g_A), were fitted to the poles. The fitted Z_MS^s coefficients were allowed to depend on ξ, so that their ξ-independence is an output of the calculation, not an assumption.

### Results (rassemble.out)

| quantity | referee | worker | Larin (checked in papers/hep-ph-9302240_Larin/src/main.tex) |
|---|---|---|---|
| Z_3 one loop | C_A(5/3+ξ/2) − 2/3 n_f | same | — |
| Z_3 two loops, n_f part | C_A n_f[(5/6 − ξ/3)/ε² − 5/(4ε)] − C_F n_f/ε | same | (standard) |
| gluon SE, QQ projection | 0 (one loop; two-loop n_f graphs) | 0 | — |
| lhs a¹ | 4C_F + C_A(6+2ξ−ξ²/2); Z_MS^s a¹ = 0 | same | l.573 |
| lhs a², C_F n_f | −349/18 + 8ζ3 | same | l.576 |
| lhs a², C_A n_f | −343/24 − 12ζ3 + 22/9 ξ − 5/9 ξ² | same | l.578 |
| Z_MS^s a²/ε, C_F n_f | 5/3 (ξ-free output) | 5/3 | l.433 |
| Z_MS^s a²/ε, C_A n_f | 0 (ξ-free output); 1/ε² and 1/ε³ also 0 | 0 | l.432 (absent) |
| rhs a¹ | C_A(6+2ξ−ξ²/2), pole-free | same | l.614 |
| rhs a², C_F n_f | −53/3 + 8ζ3 | same | l.615 |
| rhs a², C_A n_f | −343/24 − 12ζ3 + 22/9 ξ − 5/9 ξ² | same | l.617 |
| Z_GJ | g_F = 12, g_A = 0 (forced by the C_A n_f pole); 1/ε² cancels | same | l.604 |
| Z_5^s, C_F n_f (= rhs − lhs) | 31/18 | 31/18 | l.634 |
| Z_5^s, C_A n_f | **0, identically in ξ** | 0 | l.634 (absent) |

Further checks:
- **ζ2 cancels.** It is present in the bare graphs (Forcer MSbar with keepzeta2) and absent from every renormalized number.
- **Abelian Ward-identity check.** The bare C_F n_f three-loop classes (J2Y4, J4Y2) are ξ-independent graph by graph-class.
- **Bare class values match the worker's.** The worker's diag.out values are my bare classes times (1 − 2ε), i.e. the worker keeps the (D−3) factor of ε·ε. This is an overall factor and is irrelevant after renormalization. Two classes checked explicitly at ξ = 0:
  - J2Y2G2 C_A n_f: mine [−28/9, −182/9, 14ζ2/3 − 96]. Times (1−2ε) this gives [−28/9, −14, −500/9 + 7π²/9], which is the worker's value.
  - J2Y4: mine C_A n_f pole 2/3 and finite 56/9 − 4ζ3; C_F n_f finite −121/6 + 8ζ3. Times (1−2ε) these become 44/9 − 4ζ3 and −85/6 + 8ζ3, the worker's values.

**Gauge independence as an output.** Three quantities came out ξ-free without being constrained to be:
- the Z_MS^s C_A n_f pole, which was fitted with ξ-dependence allowed;
- the cancellation of the 1/ε² poles;
- Z_5^s|_{C_A n_f} = rhs − lhs = 0 as a polynomial identity in ξ (degree 2, from a three-loop lhs and a two-loop rhs built from different graphs).

The finite lhs and rhs C_A n_f coefficients are separately ξ-dependent, and both equal Larin's polynomial.

**Larin quotes.** The worker's line citations were checked against the TeX source and are correct:
- l.432–433: Z_MS^s
- l.574–582: lhs
- l.597–604: Z_GG̃, Z_GJ
- l.612–622: rhs
- l.632–634: Z_5^s
- l.140–142 and l.230–236: Z_MS^ns and Z_5^ns, as used in the quark-state difference

The arithmetic (5/3 + 4/3)/ε + (31/18 − 2/9) = 3/ε + 3/2 checks.

The Chen quote is also correct (2304.13814, acg5.tex: Z^{A5}_s = 1 + a_s² n_f C_F(3/ε + 3/2), "agrees with the so-called pure singlet" constant). One caveat: in Chen it appears in the Kreimer/anticommuting-scheme discussion. The note should say "equals the pure-singlet constant quoted by Chen", not imply that it is a Larin-scheme constant of Chen's.

## Verdicts

1. **lhs and rhs C_A n_f at general ξ equal Larin's; Z_5^s|_{C_A n_f} = 0; Z_MS^s has no C_A n_f pole: CONFIRMED** by an independent second code. My numbers are in the table above.
2. **C_F n_f parts** (lhs −349/18 + 8ζ3, rhs −53/3 + 8ζ3, Z_MS^s 5/3, Z_5^s 31/18): **CONFIRMED** independently.
3. **Z_GJ = 12 C_F a/ε with zero C_A part (computed): CONFIRMED.** g_A = 0 is forced by the C_A n_f pole once my own Z_3^(2) and Z_GG̃ = Z_a are used.
4. **Z_3 two loops, n_f part: CONFIRMED** (independent computation).
   - The C_A² part (−25/12 + 5ξ/24 + ξ²/4)/ε² + (23/8 + 15ξ/16 − ξ²/8)/ε is **UNVERIFIED** by computation. It agrees with the standard result as I recall it (single pole 59/16 − 11/16 ξ_L − ξ_L²/8 with ξ_L = 1 − ξ), which is also a recollection, not a file in papers/.
5. **lhs and rhs C_A² at general ξ equal Larin's; Z_5^s|_{C_A²} = 0: UNVERIFIED** by a second code.
   - I did not recompute the 363 pure-gauge three-loop lhs graphs (ghosts, 4g vertices) or the pure-gauge two-loop rhs graphs.
   - The worker's claim is supported by internal evidence: exact agreement with Larin's degree-4 ξ polynomial including the ζ3ξ terms on two sides, and parameter-free cancellation of the rhs C_A² poles. Its status stays SINGLE-CODE.
   - What my code does show is that the shared machinery is sound: generator weights, 3g vertex, K2/K3 relative normalization, ξ-renormalization, and Z_3 in the n_f sector.
6. **Quark-state check of the finite 3/2 C_F n_f** (δ = C_F n_f(3/ε + 3/2) for both projections): **UNVERIFIED.** I did not recompute it. The comparison numbers taken from Larin and Chen are correctly quoted, and the arithmetic is correct.
7. **J13c/SC5/G12 regression numbers reproduced with the new generator:** consistent with my independent n_f classes. The C_F C_A classes were not re-checked here; refSC5 and refJ13c covered them earlier.

## Required revisions

1. In the note, state that the C_A n_f and C_F n_f parts of lhs, rhs, Z_3^(2), Z_MS^s and Z_GJ now have a second independent code (refJ13d), and that the C_A² parts, the C_A² part of Z_3^(2) and the quark-state δ remain single-code.
2. State explicitly that the worker's bare class numbers (diag.out, note Sec. 4) include the overall (1 − 2ε) = (D−3)/(D−3)|₄ factor, so that they can be compared with a code that drops it.
3. Fix the job-range inconsistency: the note header says lenore jobs J13d_L3_00–09, while the text and report say 00–13.
4. Chen citation: say "equals the pure-singlet constant Z^{A5}_s quoted by Chen (2304.13814), whose context is the anticommuting/Kreimer scheme". Do not present it as a Larin-scheme value of Chen's.
5. Mark the Z_3^(2) C_A² single pole as "quoted from memory, tested only by C_A² rhs finiteness" (already partly stated), and add a literature reference from papers/ if one is downloaded.
6. Optionally store the "two-line sympy" RG check of the Z_3 double pole. It is currently "not stored", and an unstored check cannot be cited as [S].

## Index status

- **G12, C_A n_f (and the C_F n_f rhs and Z_GJ):** replace OPEN/[ARGUED] with **CONFIRMED (two codes: trackJ13d, refJ13d)**: lhs = rhs = Larin at general ξ; Z_5^s|_{C_A n_f} = 0; Z_MS^s has no C_A n_f pole; Z_GJ = 12 C_F a/ε with g_A = 0 computed.
- **G12, C_A²:** **[S] SINGLE-CODE** (J13d). Agrees with Larin's degree-4 ξ polynomial on both sides; Z_5^s|_{C_A²} = 0. Keep a "second code for the C_A² pieces" item in J13.
- **G12, quark-state 3/2:** "computed on quark states (J13d), SINGLE-CODE, referee UNVERIFIED". Do not mark it CONFIRMED.
- **J13 open list:** remove "C_A n_f (lhs = rhs untested)". Replace "C_A² (lhs = rhs untested)" with "C_A² second code". Replace "quark-state check of 3/2" with "quark-state check second code".

# Referee report: J9 first part (Track L6), the two-loop psibar(p) G(p) psi(0) vertex in the pure-gauge colours

Worker note: `derivation/trackL/trackL_vertex_momentum.tex`; worker code: `calc/trackL6/`.
Referee code: `calc/refL6/` (run with `run_all.sh`; results in `analysis.out` (101/101 PASS) and `zcheck.out`).

## What was recomputed independently

No worker module was imported. Everything below was written from scratch in `calc/refL6/`:

- **Graphs** (`graphs.py`): labelled half-edge matchings, with duplicates removed by networkx VF2 isomorphism.
  - Weights are 1/|Aut|, with |Aut| = node automorphisms × (parallel-edge multiplicity)!. The worker instead counts pairings.
  - Momentum routing uses a union-find spanning tree plus a sympy linear solve. Conservation and the loop-momentum rank are asserted for every graph.
  - Counts agree with the worker: vertex 2 / 28 / 12, psibar psi 1 / 5 / 4, cbar c 1 / 5 / 4.
- **Forcer input**: each graph is passed as its own vx topology, with two-valent zero-momentum vertices merged into raised propagators and scaleless graphs dropped. The worker maps everything onto one fixed 5-line family instead.
- **Colour** (`colour.py`): explicit SU(N) generators for N = 2..6, contracted numerically, then an exact rational fit to C2², C2 CA, CA², with the over-determined fit checked. No colour algebra identities are used.
- **Hat moments** (`hat.py`): my own derivation, as conditional expectations given the transverse Gram matrix.
  - Method: Gaussian test-function identities with Wishart moments from the Bartlett decomposition.
  - Built to total degree 7.
  - Checked analytically against the one-vector moments, and by Monte Carlo at d = 9 up to degree 3 (agreement ≤ 0.7%, statistical).
- **Feynman rules** (Peskin) and the textbook MSbar one-loop Z's, written out in `build.py`. The one-loop poles are checked to cancel against them.
- **Forcer normalisation** was checked directly: bubble = 1/ε + 2 + ..., bubble² = 1/ε² + 4/ε + 12 − ζ2.

Computed: psibar psi (NDR, BMHV), cbar c, and the vertex in both kinematics and both schemes, at symbolic ξ, for all three colours (not only the C2² and C2 CA requested).

## Verdicts

**1. Δ_ψGψ at psibar(p)G(p)psi(0) equals E14 in all colours and at all ξ; it is local; the p^μ pslash remainder is 0; transverse = longitudinal. CONFIRMED.**

My numbers:
- C2²: −(127ξ²+626ξ+14767)/2880
- C2 CA: (30073+4545ξ−42ξ²)/3456
- CA²: −(73ξ²+994ξ+8853)/7680

In each colour Δ[A] = Δ[A+B], the B remainder is exactly 0, and there is no L, ζ2 or ζ3. My kin-2 full functions (A and B, one and two loops, both schemes, all colours, with L, ζ3 and poles) are identical to the worker's `res_V2N.pkl` and `res_V2B.pkl` (20/20).

Combining with my own Δ_ψ̄ψ:
- C2²: −(121ξ²−412ξ+5651)/2880
- C2 CA: (66229+12762ξ−591ξ²)/17280
- CA²: 0

This gives K = Δ_ψ̄ψ − Δ_ψGψ = E14 in every colour: (3ξ²+519ξ+4558)/1440, −(381ξ²+9963ξ+84136)/17280 and (73ξ²+994ξ+8853)/7680.

The bug-prone CA² transverse part has now been recomputed by a second code, with a different router, a different topology mapping and different colour handling. It agrees exactly.

**2. NDR two-loop ST identity (1+Π_c)(A+B) = (1+Σ)(1+R), exact with full functions. CONFIRMED,** with one input not independent of earlier work.
- From my own code: vertex, Σ and Π_c.
- R at c(p)psi(0) is taken from `calc/refL4/rc.pkl`. That is an earlier referee code, independent of the worker; I did not recompute R.
- The identity holds exactly, including L, L², ζ3, in all three colours at symbolic ξ. At one loop it holds in both schemes, BMHV with BM's finite counterterms.

**3. BMHV violation at nonzero gluon momentum = K+B of E14, a pure constant. CONFIRMED.**

My numbers:
- C2²: (3ξ²+519ξ+4558)/1440, which is 127/36 at ξ = 1
- C2 CA: −(891ξ²+8973ξ+84136)/17280, which is −1175/216 at ξ = 1
- CA²: (−147ξ²+1534ξ+8853)/7680, which is 4/3 at ξ = 1

The same caveat as in item 2 applies: R comes from refL4.

**4. Poles are the same in both kinematics (psi(0) is IR safe); BMHV poles at ξ = 1 equal KS. CONFIRMED.**
- Both schemes, all colours: the poles agree between kinematics, and B has no pole.
- BMHV − NDR poles: ξ(ξ−9)/(12ε), −(51ξ²+147ξ+706)/(288ε), and 0.
- I checked the ξ = 1 BMHV poles against the KS paper source myself (`papers/2504.06080_Kuhler/src/main.tex`, paragraph "Fermion-Gauge Boson Vertex", SU(2) with C_A = 2 inserted):
  - C2²: −1/(2ε²) − 17/(12ε)
  - C2 C_A: 2 × (−2/ε² + 10/(9ε))
  - C_A²: 4 × (−17/(8ε²) + 67/(48ε))
- All three match. The KS two-loop fermion self-energy poles also match my BMHV Σ at ξ = 1.
- I did not check the equation number "(4.10)".

**5. Validation of kin 1 against trackL4 and refL4. CONFIRMED independently.**
- My kin-1 vertex (A and B) and self-energy full functions are identical to `calc/trackL4/fvertex4.pkl`, in both schemes, all colours, at symbolic ξ (26/26).
- My kin-1 Δ values reproduce E14.

**6. NDR limit against the known QCD vertex renormalisation (Z_1F). CONFIRMED,** by exact identities rather than a literature table.
- Z_1F⁽²⁾ (my NDR vertex poles):
  - C2²: ξ²/(2ε²) + 3/(4ε)
  - C2 CA: ξ(ξ+3)/(2ε²) − (ξ²+8ξ+25)/(8ε)
  - CA²: (3ξ²+12ξ+53)/(32ε²) − (6ξ²+33ξ+95)/(96ε)
- **Slavnov–Taylor check, general ξ, both kinematics:** Z_1F/Z_2 = Z̃_1/Z̃_3 requires the C2² and C2 CA parts of (Z_1F/Z_2)⁽²⁾ to vanish. They vanish.
- **Landau gauge (ξ = 0), Taylor's theorem Z̃_1 = 1:** this requires Z_1F = Z_2/Z̃_3 exactly. It holds in all colours, using my own Z_2 and Z̃_3.
- **Implied two-loop Z̃_1:** CA²[ξ(2ξ+3)/(8ε²) − ξ(ξ+5)/(16ε)]. I recorded this but did not compare it with a printed table, because no Larin–Vermaseren or Chetyrkin paper is in `papers/`.
- **Literature tie-in:** my two-loop Z_2 poles are the standard ones, e.g. C2 CA −(25/8+ξ+ξ²/8)/ε.

**7. Locality, and the claim that the result "adds no new number" [C]. AGREE** as stated. It is argued rather than computed, which is correct for a [C] tag.

**8. Routing guard (`check_routing.py`). Not independently assessed (UNVERIFIED).**
- The guard is a rank test only. My code asserts the same property, so it adds nothing beyond that.
- The real protection is now the second code: an independent integrand built per graph and given to Forcer as its own topology agrees exactly.

## Required revisions

1. Tag kin 2 (vertex A and B, both schemes, all three colours, symbolic ξ) as two-code, citing `calc/refL6`. Remove "single code / pending referee" from the note and from the proposed E14 text.
2. In the ST-identity statements (items 2 and 3 of the note), say explicitly that R̄cψ at c(p)psi(0) is shared input from refL4 and trackL6: the two codes agree, but refL6 did not recompute it. Π_c is now two-code.
3. Point the KS comparison at the paper's "Fermion-Gauge Boson Vertex" divergent-counterterm equation, and state that the C_A = 2 (SU(2)) substitution is how the C2 C_A and C_A² entries are compared. The referee did not confirm the equation number (4.10).
4. Optional: add the NDR Z-factor checks to the note as extra validation of the kin-2 vertex poles at general ξ: the C2 colours of Z_1F/Z_2 vanish, and Z_1F = Z_2/Z̃_3 at ξ = 0.
5. Minor: the note's "What a referee should attack" item 1 is now answered and can be updated.

## Status per index entry

- **E14:** add the L6 update as proposed, with **[ESTABLISHED, two codes (trackL6, refL6)]** for kin 2:
  - Δ_ψGψ local, transverse = longitudinal = zero-momentum value, p^μ pslash remainder 0, all xi;
  - poles kinematics-independent and equal to KS at ξ = 1;
  - NDR ST identity exact;
  - BMHV violation = K+B. R̄cψ at c(p)psi(0) is two-code via trackL6 and refL4.
- **E11 / E12:** add the note that Δ_ψGψ in the pure-gauge colours is fixed at a hard gluon. ESTABLISHED; no change to the z_ψ values.
- **J2 / J9:** "pure-YM colours of the vertex beyond zero gluon momentum" is DONE (refereed). What remains of J9:
  - R̄cψ, psibar psi and psibar G psi at p̂ ≠ 0;
  - the vertex with all momenta nonzero;
  - scalars, Yukawas and reducible representations;
  - three loops.
- **Track L method caveat:** accept the statement that the ST identity is blind to transverse errors, and that kinematics independence of the poles and a second code are the needed checks.

## Files (refL6)

- `calc/refL6/`: `run_all.sh`, `graphs.py`, `colour.py`, `hat.py` (+ `hat7.log`, `hat3.log` with the MC check), `mkhat.py`, `build.py`, `run.py`, `analysis.py` (`analysis.out`), `zcheck.py` (`zcheck.out`), `res_*.pkl`, the per-run `.out` files, `count.out`.
- FORM scratch is in `calc/refL6/fw/`, excluded by `.gitignore`.

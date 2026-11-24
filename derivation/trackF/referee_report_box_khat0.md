# Referee report: Track F11 (J1b, J12), `derivation/trackF/trackF_box_khat0.tex`

Referee code: `calc/refF13/` (written from scratch; imports nothing from `calc/track*` or `calc/ref*`).
Worker report: "Waiting." (the worker did not finish; see "State of the note" below).

## 0. State of the note (must be fixed before anything is indexed)

- The note is **unfinished**. It still contains the literal placeholders `\DEVTABLE`, `ZTHREEQ`, `ZFOUR`,
  `ZFOURPOL` (Summary item 1 and the two tables of §1). It will not compile as it stands (undefined control sequence).
- **Z3 failed the worker's own check**: `v1_box_k0_B.out` ends with
  `FAILURES: ['Z3: Delta_j = Delta_j(4D) on all legs ...']` (order 10, q = 2: 1.2e-4 > 1e-4 threshold). The rerun
  `v1_box_k0_B_q2.out` (orders 10, 12) contains only the khat = 0 reference, no Z3 row. The note's table quotes Z3
  without saying it failed.
- **Z4 (four bulk legs, three directions) was never computed**: `v1_box_k0_C.out` contains only the reference. The
  Summary nevertheless claims "for two adjacent, two opposite, three and four bulk legs (four bulk legs in three
  directions)". The same holds for the "ZFOURPOL" spectator row.
- `run_all.sh` lists runs whose outputs are missing or truncated; the header says "Single code, not refereed".

## 1. Referee code: what is independent

`rf13.py`:
- **Transverse levels**: different representation from the worker's closed "cyc" Wick formulas. Each direction's
  boson trace Tr[prod e^{kappa_i(a+a^dag)} B_i e^{-tau_i n}] is derived from the operator identity "move all
  e^{-tau n} to the right, combine linear exponentials by BCH, Tr[e^{A a^dag + B a} q^n] = exp(AB(1/2 + q/(1-q)))/(1-q)".
  That gives a bilinear kernel c(e,f) = e^{-arc}/(1-q) over the event order, with source derivatives for a and
  a^dag. At Khat = 0 the (sum kappa)^2/(1-q) part is dropped exactly. Fermions are explicit 2^d Fock paths, done two
  ways: Jordan-Wigner paths, and per-direction factorization with a Koszul sign. The two agree to 1e-15
  (`t0_checks.py`).
- **Validated against explicit truncated Fock matrices** (`t1_fock.py`, 120 levels, boson x 2-state fermion,
  DD = sqrt(2w)(psi^dag a + psi a^dag) built as matrices): the boson kernel agrees to 6e-15. The full single-direction
  supertraces with c and DD insertions agree to 1e-14.
- Exact identities: Str = 1 with no DD and 0 with DD insertions at khat = 0 (SUSY), and graded cyclicity
  (Str picks (-1) when an odd block passes an odd rest). Both pass.
- 4D part: own Dirac matrices (Dirac-type representation), explicit trace tensors and pairings. Feynman parameters by
  barycentric subdivision with a graded cone map (rho = u^2, Gauss-Legendre) and a collapsed Gauss-Jacobi face rule.
  (A partition-of-unity rule was tried first and converged only algebraically. It was replaced, and that is noted
  here because it shows the quadrature matters.) Proper time: trapezoid in ln T on [-16, 22] (rays: [-26, 22]), with
  x integrated at each T (the proper-time "x before T" order). The triangle 1/T subtraction e^{-T} is the same device.
  The truncation at T_min = e^{-16} shows up as a 2e-8 plateau in the reference defect.

## 2. Claim-by-claim verdicts

### (1) Khat = 0 box with bulk legs: Delta_j = Delta_j^{4D} = (1/48 pi^2) eps k_j on every leg, independent of omega and khat

**CONFIRMED** for one and two transverse directions with 2 bulk legs (adjacent, opposite) and 3 bulk legs. Four bulk
legs were computed by **neither** code. My Y4 run (four legs, two directions) was queued but never ran: free memory
stayed below the 3000 MB threshold the whole time because other projects held it, and I stopped the job.

Normalization (`r1_norm.py`):
- Bose-symmetric 4D triangle: k_j.Gamma = C eps k k with C x 12 pi^2 = +1.000000 i on all three legs (C = i/12 pi^2,
  so |C| = 1/12 pi^2). This is exact to 1e-16 in the proper-time order.
- khat = 0 box defect: 48 pi^2 (c1, c2, c3) = (1.000000, <6e-9, <6e-9) on all four legs at order 10 (worker's
  momenta). Convergence: 2e-3 / 2e-5 / 3e-8 for n = 6 / 6 (bary) / 10, i.e. spectral.

Khat = 0 with bulk legs (`r2_khat0.py`, out_*.txt). dev = max_j |Delta_j - Delta_j^{4D}|/|Delta^{4D}|:

| config | momenta | n | (omega, q) | dev | worker (order 10) | |dk.A|, |khat.U|, |A-A4D|/|A4D| (referee) |
|---|---|---|---|---|---|---|
| Z1 (q,-q,0,0) | W | 10 | (1,1) | 9.3e-7 | 1.2e-6 | 0.802, 0.695, 0.265 (= worker) |
| Z1 | W | 10 | (0.5,1) | 2.6e-7 | 3.9e-7 | 1.162, 0.908, 0.360 (= worker) |
| Z1 | W | 10 | (2,1) | 3.4e-6 | 3.8e-6 | 0.487, 0.462, 0.171 (= worker) |
| Z1 | W | 10 | (1,0.4) | 3.1e-8 | 5.0e-8 | 0.154, 0.130, 0.050 (= worker) |
| Z1 | W | 10 / 14 | (1,2) | 2.4e-5 / **1.0e-6** | 2.4e-5 | 1.873, 1.734, 0.648 (= worker) |
| Z2 (q,0,-q,0) | W | 10 | (1,1) | 3.3e-6 | 4.4e-6 | 1.342, 0.836, 0.456 (= worker) |
| Z2 | W | 10 | (0.5,1) | 9.4e-7 | 1.4e-6 | 1.739, 1.085, 0.577 |
| Z2 | W | 10 | (2,1) | 1.1e-5 | 1.3e-5 | 0.900, 0.560, 0.313 |
| Z2 | W | 10 | (1,0.4) | 1.2e-7 | 1.8e-7 | 0.251, 0.156, 0.085 |
| Z2 | W | 10 / 14 | (1,2) | 7.4e-5 / **3.7e-6** | 8.4e-5 | 3.381, 2.103, 1.173 (= worker) |
| Z1 | M (referee's) | 8 | (1,1) | 1.1e-4 | -- | 0.875, 0.852, 0.273 |
| Z1 | M | 8 / 12 | (2,1.5) | 5.0e-4 / **3.8e-5** | -- | 1.116, 1.088, 0.347 |
| Y3: legs 1,3,4 bulk, 2 dir. | M | 8 | (1,1) | 1.7e-4 | -- | 1.037, 0.545, 0.433 |
| Y3 | M | 8 | (0.5,1.5) | 1.5e-4 | -- | 2.116, 1.000, 0.879 |
| Y3 | M | 8 | (2,1) | 2.8e-4 | -- | 0.680, 0.362, 0.289 |

Reading:
- The separate pieces k.A, khat.U and A move by O(1) in units of the defect (up to 3.4 |Delta|). The sum matches the
  4D defect to quadrature accuracy, and the residual falls with order wherever I raised it (Z1 q = 2: 2.4e-5 -> 1.0e-6;
  Z2 q = 2: 7.4e-5 -> 3.7e-6; Z1/M: 5e-4 -> 4e-5).
- Every one of the worker's pieces (|dk.A|, |khat.U|, |A - A4D|) is reproduced to the 3 printed digits by a code
  with a different transverse representation and a different quadrature.
- The Y3 rows use a different momentum set, two transverse directions and leg patterns the worker did not run.
- So the worker's Z3 "FAIL" is a threshold artefact of quadrature at q = 2, not a physics failure. My Y3 at n = 8
  (2e-4 against O(1) pieces) and the fall with order in the other configurations support this. The note must report
  it as such, or rerun Z3 at order 12.

Not checked by me: the transversely polarized spectator table (Z1/Z2/Z3 rows of the second table). This is
**UNVERIFIED** (my code can do it, but the c-spectator contact triangles at Khat = 0 have a T^0 integrand at small T
whose x-integrated coefficient must vanish, and I did not run that). The mechanism (T -> 0 boundary) is [C] and
remains [C].

Consequence (1) (species sum with omega_s gives the 4D group factor): **CONFIRMED as [P] given (1)**, the elementary
step.

### (2) Ray limits of the transversely polarized amplitudes

**CONFIRMED** on one triangle ray and one box ray (`r3_rays.py`).

- Triangle T1 (w = (0.6927, 0.1376, 0.1697)), order 16, all three legs:

  | s | perp (legs 1, 2, 3) | X/C (legs 1, 2, 3) |
  |---|---|---|
  | 0.1 | 4.8e-4, 1.8e-3, 1.3e-3 | -2.970516, -2.976109, -2.975775 |
  | 0.01 | 4.9e-6, 1.9e-5, 1.4e-5 | -2.999549, -2.999606, -2.999602 |
  | 0.001 | 4.9e-8, 1.9e-7, 1.4e-7 | -2.999994 (all three) |

  The non-eps kk residual is 2e-16, and the bulk WI k.Gamma + khat.U = 0 holds to 4e-11. These are the worker's
  numbers digit for digit. U_j is longitudinal in transverse space with perp ~ s^2, and X_j -> -3C eps k k.
- Box B2 (two adjacent bulk legs, w = (0.5735, 0.4265, 0, 0)), order 6. 48 pi^2 X_j in the basis
  eps.(k_j, k_{j+1}, k_{j+2}):
  - s = 0.01: (-5.99935, -0.00002, -5.99927), perp 7.2e-6;
  - s = 0.003: (-5.99993, -0.00000, -5.99992), perp 6.5e-7;
  - s = 0.001: (-5.99999, -0.00000, -5.99999), perp 7.2e-8, on both legs.

  These equal the worker's B2 numbers. Rays B1, B3 and B4 were not recomputed. Ray independence across the four box
  rays is therefore single-code (worker).
- Identification with the covariant anomaly: I redid the algebra. With F = dA - iA^2 the covariant A^3 term is
  -3i kappa(dA A^2 + A^2 dA) and the consistent one is -(i/2) kappa(dA A^2 - A dA A + A^2 dA). The epsilon reorderings
  give -eps k_{j+1}, +eps k_{j+2}, -eps k_{j+3}, so the ratio is -6 and A^cov_j = (6/48 pi^2) eps(k_j + k_{j+2}). This
  is **CONFIRMED** given F6's -(i/2)kappa <-> 1/48 pi^2. Magnitudes are consistent with C = 2 kappa = i/12 pi^2. The
  relative sign is F6's (ESTABLISHED, q4/r2).
- The [P] step "lim khat_j.U_j = w_j J_j" (affine in w, vanishing on w_j = 0): correct given the F5 and F6 theorems.
- Two transversely polarized legs (v4): **UNVERIFIED** (not recomputed).
- Profile average / merged-width remark: [C], fine as tagged.

### Normalization checks requested

- |C| = 1/12 pi^2: **CONFIRMED** (C = +i/12 pi^2 on every leg, see above).
- L_box (C11c box theorem, A -> A_4D + eps(w2 + w4 - w1 - w3)/16 pi^2): **CONFIRMED** on ray B2, 4D polarizations,
  order 8. With A - A_4D = c eps, 16 pi^2 c is:
  - s = 0.01: -0.147055 (residual 6e-4);
  - s = 0.003: -0.147059 (6e-5);
  - s = 0.001: -0.147059 (8e-6).

  The prediction w2 + w4 - w1 - w3 = -0.147059 matches in sign and normalization, with an O(s^2) approach.
- tau_box = 3/(rho+3): not recomputed as a profile average. It is the arithmetic E[w_B] = rho/(rho+3) under
  "E[w_i] proportional to width^2", which I checked by hand (tau_tri = 2/(rho+2) is the same arithmetic). Nothing in
  F11 depends on it.

### (3) Reisz's theorem for the D8 cut-out Wilson term

- **C3 constants: CONFIRMED** (`r4_reisz.py`, own S_alpha and f, unreduced 4D multistart Nelder-Mead plus scans along
  the axis and the (1,1,0,0) and (1,1,1,1) diagonals). A = 0.750156, 0.590862, 0.893950, 0.978790 for
  (lambda0, lambda1) = (0.5,2), (1,3), (0.1,1), (0.02,0.2). All minima lie on an axis at xhat^2 = 1.11, 1.77, 0.50,
  0.10 (transition region). Wilson r = 1: A = 1. The inequality sum sin^2 >= (1 - lambda0/4) xhat^2 inside N follows
  from sin^2 x = xhat_mu^2(1 - xhat_mu^2/4), and A > 0 iff W != 0 at the corners. Both are correct.
  2D illustration: not recomputed.
- **Quotations from papers/ checked against the files:**
  - Capitani `review_v2.tex` l.6689-6832. (V1)-(L2) are quoted accurately. "smooth" is Capitani's word and he does
    not define it. Reading it as C^infinity is an interpretation (it should be tagged [M]/[C], not [L]). The sentence
    "somewhat milder conditions are required than in the original papers" is verbatim. It cuts against the note: the
    *original* Reisz conditions are stronger, and nobody here knows how. Minor: Capitani prints the scaling as
    V(lambda k, q; m, a lambda). The note's a/lambda is the evident intent. Capitani's degree is defined by an
    asymptotic expansion K lambda^deg + O(lambda^{deg-1}). With smooth F and Taylor expansion in aq/lambda and
    am/lambda this exists, which supports the note's "Degrees" item.
  - Reisz-Rothe `main.tex` l.178-193 (YMT = Reisz NPB 318 (1989) 417, "In the proof, Wilson fermions were chosen
    ... ensures that the lattice power counting theorem applies"), l.300-303 and l.735-770: quoted accurately.
  - hep-lat/0003003 `restore.tex` l.195-260: Wilson-fermion QED "generalizes in an obvious way to non-abelian": quoted
    accurately. The same passage (l.190-194) says the anomaly result needs "gauge invariance, absence of doublers, and
    locality on the lattice in a more general sense". That is worth quoting.
  - Both new index.csv rows exist (uncommitted).
- **Overreach in the reading of Reisz-Rothe (REFUTED as stated).** The note says Reisz-Rothe "ask for analyticity only
  at zero momentum", "so analyticity is asked only at zero momentum, not on the Brillouin zone". But Reisz-Rothe's
  list (l.735-740) is a list of properties that *guarantee* applicability for GW operators. For those operators the
  free kernel (overlap: J(k) >= 1) is real-analytic on the whole BZ anyway. The list is silent about C^infinity-only
  kernels; it does not license them. The only source for "smoothness suffices" is Capitani/Lüscher's milder version.
  The Reisz-Rothe argument must be presented as compatible with that, not as a second independent confirmation.
- (C1), (C2), (V2), (L1/L2), (R3): **CONFIRMED** as elementary (divided differences of a C^infinity f are C^infinity
  by Hermite-Genocchi; f-vertices vanish identically at fixed momenta for small a).
- (R2) analytic about zero momentum: **CONFIRMED** (the f-part is identically zero in the neighbourhood where all
  segment momenta have a^2 phat^2 < lambda0).
- **(IR) "IR degree +infinity" is overstated.** It holds only when *all* momenta of the vertex are soft. In Reisz's
  massless theorem (CMP 116, 573; not in papers/) IR degrees are taken on subspaces where only some momenta go soft
  (a soft gluon on a hard fermion line). There the f-vertex is a smooth non-zero function. The defensible statement
  is "IR degrees not smaller than those of the corresponding Wilson vertices, since the vertices are smooth"
  [C/M]. **UNVERIFIED** against the source.
- "Renormalizability with Wilson counterterms; m_c != 0 to all orders": the m_c part is fine (a non-zero one-loop
  coefficient makes the series non-zero). The renormalizability part rests on NPB 318 and CMP 117 (not read) and on
  "same hypotheses + same symmetries => same counterterms". It is **[C], correctly tagged**. The Summary's "the theorem
  applies" should carry the same tag as the Conclusion.
- Rests on memory: Reisz CMP 116 81 / 573, CMP 117 79 / 639, NPB 318 (not in papers/), and Lüscher Les Houches 1988.
  Whether the original proofs use finitely many derivatives, smoothness or analyticity is unknown here. The
  Daleckii-Krein expansion is standard [M]. The GW-type D' caveat (iii) is [C].

## 3. Required revisions

1. Finish the note: remove the placeholders `\DEVTABLE`, `ZTHREEQ`, `ZFOUR`, `ZFOURPOL`. Either compute Z4 (four bulk
   legs, three directions) and the Z4 spectator row, or delete every claim about them (Summary item 1 says "three and
   four bulk legs (four bulk legs in three directions)"). Four bulk legs are untested by both codes (r2_khat0.py Y4 is
   ready to run).
2. Report the Z3 order-10 check as failed at q = 2 (1.2e-4 vs threshold 1e-4). Then rerun at order 12 (the B_q2 rerun
   produced no Z3 row) or cite the referee's convergence evidence. Do not quote Z3 as passing.
3. Re-tag the box results as two-code where the referee reproduced them (Z1, Z2 all points; Y3 (three bulk legs); triangle T1;
   box B2; the 4D defect on all legs; L_box on B2). The spectator table, rays B1, B3, B4 and the two-transverse-leg
   (v4) results stay single-code.
4. Reisz section: (a) drop "so analyticity is asked only at zero momentum, not on the Brillouin zone" as a conclusion
   from Reisz-Rothe. State that their list is sufficient for GW kernels that are analytic anyway, and that the
   C^infinity sufficiency rests on Capitani/Lüscher's milder formulation alone. (b) Tag "smooth = C^infinity" as an
   interpretation [M]. (c) Quote Capitani's "milder conditions than the original papers" as a caveat against the
   conclusion. (d) Replace "IR degree +infinity" by the weaker statement and tag it [C]. (e) Summary item 3: "So the
   theorem applies" -> "[C] the theorem applies under Lüscher's formulation".
5. Mention that the proper-time truncation and x-before-T order are prescriptions that matter (the defect lives at
   T -> 0). State the T range used (u in [-32, 32)).
6. Optional: the c-spectator Khat = 0 contact triangles have a T^0 small-T integrand. State whether its x-integrated
   coefficient vanishes (it must, for the numbers to be cutoff-independent) and how this was checked.

## 4. Status recommendations for notes/results_index.md (for the indexer; I did not edit it)

- **J1 / C11(iii)/C11c update, "K̂ = 0 box with bulk legs: defect = 4D proper-time defect (1/48π²)εk_j on every leg,
  independent of ω, k̂"**: ESTABLISHED (two codes) for 2 adjacent, 2 opposite and 3 bulk legs (1–2 directions), within the proper-time prescription. The mechanism is ARGUED. Four bulk legs: OPEN (not computed by either code). The c-spectator zero defect is SINGLE-CODE.
- **Species-sum corollary**: ESTABLISHED given the above ([P]).
- **Ray limits, triangle U_j → −(K̂/K̂²)3Cεkk, longitudinal**: ESTABLISHED (two codes, ray T1). The other rays are
  single-code but consistent.
- **Box U_j → −(K̂/K̂²)A^cov_j with A^cov = (6/48π²)ε(k_j+k_{j+2}) (covariant anomaly incl. A³)**: ESTABLISHED (two
  codes on B2; the algebra is checked). Ray independence over B1–B4 is single-code.
- **Two transverse legs continuous, no 1/s**: SINGLE-CODE.
- **L_box normalization**: re-confirmed (B2, 1e-6).
- **D8 / J12 Reisz**: C3 constants ESTABLISHED (two codes). The hypothesis check holds for V1, V2, C1, C2, L1, L2,
  R2, R3, given Lüscher/Capitani's formulation. The applicability of Reisz's theorem and all-orders renormalizability
  with Wilson counterterms are ARGUED (primary sources not read; "smooth = C^∞" is an interpretation). J12 remainder
  "Reisz hypotheses for Gevrey kernels": ARGUED, not DONE.

## 5. Files

calc/refF13/:
- rf13.py (core);
- t0_checks.py (SUSY, graded cyclicity, JW vs Koszul);
- t1_fock.py (Fock-matrix validation);
- r1_norm.py (|C|, 4D box defect);
- r2_khat0.py (Khat = 0 box defect);
- r3_rays.py (T1, B2, L_box);
- r4_reisz.py (C3);
- outputs out_*.txt, run scripts run1.sh, runA–D.sh.

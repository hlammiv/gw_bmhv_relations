# Referee report on `derivation/trackB/trackB.tex`

Date: 2026-11-17. Referee code: `calc/refB/` (`ref_anomaly.py`, `ref_z5.py`, `ref_structure.py`, each with a `.out` log). The author's files were not modified.

## Verdict in one paragraph

No fatal error. Every equation I recomputed is correct, including the two numbers the author flagged as weakest: the anomaly coefficient with its sign, and Z5 = 1 - alpha/pi. The negative verdict ("the BMHV GW relation is contentless as it stands") is right for the pair (D_A, R_A = g5{g5,S_A}), but it is stated more broadly than the evidence supports. The author's own Pauli-Villars observation extends to arbitrary backgrounds as a GW relation with an R that is ultralocal in the physical directions, and Wilson fermions do not satisfy that one. I show below why this still cannot produce Z5. The "positive, structural" result (tower of massive modes, PV representation) is the known mu^2 / FDF representation of dimensional regularization and is presented without citation.

## What I ran

| Item | Result |
|---|---|
| Author's six scripts, rerun in a scratch copy | all exit 0, all final "PASSED" lines reproduced |
| `ref_anomaly.py`: Minkowski triangle with the evanescent insertion, own gamma matrices, n = 2, 4 | d.j5 = +(e^2/2pi^2) E.B |
| `ref_z5.py`: operator insertion (route A) and Larin's vertex definition (route B), n = 2, 4, 6 fitted, n = 8 predicted | both give Z5 = 1 - alpha/pi |
| `ref_structure.py`: lemma outside its hypotheses, PV sign, generalised operator D', blocking | see findings below |

Do the author's scripts test the claims or restate them?

- `check_operator_identities.py`, `check_wilson_tautology.py`: these verify identities that hold for any invertible matrix. They are correct algebra checks and carry no physics, which the author says.
- `check_anomaly.py`: parts A and C are real tests (pointwise trace reduction with explicit matrices; closed form against the two-step integral). Part E is a restatement: `X` is typed in by hand as `-2*(-1/32pi^2)*(ie/2)^2*4*epsFF` and then asserted equal to the target.
- `check_z5.py`: step 1 tests the gamma contractions. The prefactors of A, B, C are typed by hand and the final assert compares that hand product with alpha/pi, so the sign and normalisation were not tested by the script. They are now (finding C3).
- `check_measure_lemma.py`: real numerical tests, but only for bounded and logarithmic g.
- `check_blocking_pv.py`: real tests; part (ii) uses a hat-momentum set that is symmetric by construction, which is the whole content of the cancellation.

## FATAL

None.

## MAJOR

### M1. Claim 4 is correct in substance but the lattice side is asserted from memory and the comparison is stated unfairly in the summary

The summary says the one-loop result is "a local non-evanescent, non-anomalous breaking that an exact GW symmetry with local R would forbid". Two problems.

1. As worded this is false for a generic local current. What lattice GW protects is the Noether current of the symmetry, because the breaking of the naive transformation has the form a psibar D g5 D psi with ultralocal R, so both factors of D peel onto the external legs and leave contact terms only. A generic local lattice current such as psibar(x) gamma_mu g5 psi(x) is not protected and does need a finite Z_A (this last statement is from my memory, not from a paper in `papers/`). The fair comparison is therefore: Noether current of the naive transformation, lattice-GW versus BMHV. That comparison does come out the way the author says, because psibar gbar^mu g5 psi is the Noether current of the naive transformation on the BMHV action and it needs Z5. The verdict section says this correctly ("not of the form D(local)D"); the summary and consequence 2 do not.
2. The lattice evidence is not in the note. The Kikukawa-Yamada paper in `papers/` is hep-lat/9806013 (weak-coupling expansion and the U(1) anomaly); it does not construct the conserved non-singlet current. The author's "hep-lat/9808026, cited from memory" cannot be checked from the folder. The statement actually needed is in P. Hasenfratz, hep-lat/9802007, "Lattice QCD without tuning, mixing and current renormalization", which Luscher cites (ref. [HasenfratzNeu]) but which is not in `papers/`. What the folder does support, from Luscher hep-lat/9802011:
   - the GW identity "protects the quark masses from additive renormalizations";
   - "In perturbation theory the one-particle irreducible diagrams are chirally invariant in the ordinary sense, because the internal fermion lines represent the propagation of psi+chi and the vertices are manifestly invariant. Non-symmetric counterterms are hence not needed to renormalize the theory."

   The second quote is the cleanest lattice statement to set against Eq. (Z5), and it should be quoted.

Does the finite local breaking "falsify" A3? It restates the textbook fact that BMHV needs Z5. A3 was never formulated sharply enough to be falsified. The precise statement that the computation supports is: ultralocal R implies breaking insertions are contact terms (zero at separated points, no counterterm); evanescent R implies breaking insertions are local operator insertions with calculable, generally nonzero coefficients (Bonneau). That is a clean and correct result. It should be presented as that, not as a new "kill".

### M2. "Cannot fail for any regulator" is too strong: there is a GW relation that BMHV satisfies and Wilson fermions do not

The author found the PV operator with local R = 2/m for 4D backgrounds and wrote (open point 5) that the candidate exists "only for 4D backgrounds". That is not so. Define, for an arbitrary d-dimensional background,

    D' = Dhat_A S_A Dbar_A = Dbar_A S_A Dhat_A,    D'^{-1} = Dbar_A^{-1} + Dhat_A^{-1}.

Then {g5, D'^{-1}} = g5 R' with R' = 2 Dhat_A^{-1}, exactly, with no assumption {Dbar,Dhat} = 0. R' commutes with g5, is gauge covariant, depends on the field only through Ahat, and is ultralocal in xbar because Dhat_A contains no 4D derivative. In a 4D background and at fixed phat it reduces to the author's 2/m after the rotation U. Also det D_A = det Dbar det Dhat / det D', and the Luscher Jacobian of D' is 2Tr[alpha g5] - Tr[alpha{g5,D}S], the same number as before. All of this is verified on g5-graded random matrices with non-anticommuting Dbar, Dhat in `ref_structure.py` part (3), residuals 1e-13.

The Wilson analogue is R'_W = 2 W^{-1}, an inverse Laplacian, nonlocal in the physical directions. So this version of the test distinguishes BMHV from Wilson fermions, and the Wilson argument in the verdict section does not exclude it.

Why it still does not rescue Conjecture A (my assessment, algebra checked, no loop computed):

- The chirally symmetric part of D'^{-1} is Dbar_A^{-1}, not the g5-odd part of S_A. Open fermion lines propagate with S_A, so the exact Luscher symmetry of D' says nothing about them.
- D' is nonlocal, and its "massless partner" det Dbar_A is a 4D-kinetic operator on d-dimensional fields, whose loops are scaleless. The BMHV field enters as the ghost. This is the same structure as W_BMHV = - int dmu W_PV.
- So it organises fermion determinants only. Z5 lives on open lines with photons carrying khat (M4).

The verdict should be narrowed to: "the relation with R_A is contentless; a GW relation with xbar-ultralocal R exists for the determinant, equivalent to the PV/mu^2 representation, and constrains nothing on open fermion lines."

### M3. The tower / Pauli-Villars representation is known and is not cited

Proposition "modes", Lemma 1 and Eq. (PVrep) are the standard representation of the (-2 eps)-dimensional loop-momentum components as a mass mu^2 integrated with a d^{-2eps} mu measure:

- Bern and Morgan (ref. `Bern:1995db` in `papers/1705.01827_Gnendiger/src/02_fdf.tex`): powers of mu^2 in the numerator become integrals in shifted dimensions, "responsible for the rational terms of one-loop amplitudes". This is corollary (a) of Prop. "oneloop".
- The same file, FDF section: the (-2 eps) gamma matrices are represented as "proportional to gamma^5_[4]", with kslash_[-2eps] kslash_[-2eps] = -mu^2 and selection rules. This is the author's Gamma = g5 x sigma twisted mass and the rotation U.
- The anomaly as the phat^2 term of the triangle is 't Hooft and Veltman 1972 (cited in the review 2303.09120 only for DReg itself).

The summary's parenthesis "(and already known in substance)" is not enough; the note presents this under "Positive, structural" with status [P,S] and no reference. Cite and relabel [L] plus a check.

The summary sentence "Hence BMHV at one loop is a Pauli-Villars subtraction at infinite mass" has no qualifier. It is proven only for 4D-convergent integrands (the author says so three sections later). Clancy-Kaplan-Singh say of the same operator: "The operator D_PV is not fully regulated, but the phase of its determinant is" (2309.08542, sec. "The Pauli-Villars solution"). The qualifier belongs in the summary.

### M4. The mode-by-mode GW/PV structure cannot give Z5, for a concrete reason

In `ref_z5.py` I split the result by diagram:

- Diagram A (fermion-bilinear vertex 2i g5 khat-slash): at fixed khat^2 = s the 4D integral converges, and A = -(2-n) x 2ie^2 g5 q x int dmu [s I3(s)], which by the lemma is minus the decoupling limit of a 4D triangle with a heavy fermion and a heavy photon of the same mass and a 2m g5 insertion. Route C reproduces 32 pi^2 s I3(s) -> 1. This is exactly half of the answer.
- Diagrams B and C (the psibar-Ahat-psi vertices of the operator): each is n times a logarithmically divergent 4D integral. They have no fixed-mass 4D meaning. They carry the other half.

So the PV picture accounts for 1/2 of Z5 - 1 only after one adds a photon tower of mass |khat| (which is not a Pauli-Villars regulator of anything; it is the d-dimensional photon), and the remaining 1/2 comes from the n epsilon-scalar components hitting a pole. With dynamical photons phat is not conserved along a fermion line, the mass operator Dhat_A does not commute with Dbar_A, and D_A is not block diagonal in the mode index. One can rewrite all of Z5 as large-mass asymptotic data of 4D diagrams (finding m2 gives the rule), but that is FDF, i.e. DR again, with no symmetry argument.

Where the lead is worth one test: fermion-loop-induced counterterms with 4D external fields (track A / Conjecture B territory). There the rule "breaking = minus the s^0 coefficient of the large-mass expansion of the massive-mode loop" is a concrete recipe. The author's Pi^RR = e^2 k^2/(24 pi^2) is one instance. It is a computational shortcut, not a derivation from a symmetry.

### M5. Statements carried by the verdict that are not computed

- Consequence 1 of the Z5 section (two-loop structure) is inferred, as the author admits.
- Blocking: "The anomaly sits in the leftover determinant det(D_A + alpha B^+B)" is asserted with no calculation and carries no status label. It is true at alpha -> infinity. At finite alpha it depends on how the transformation is split between the sectors (see m5).

## MINOR

### m1. Sign in the mode-by-mode Jacobian statement
The displayed equation is right. The sentence after it ("each hat-mode of BMHV carries the Luscher Jacobian of the PV operator") is not: J_BMHV-mode(m) = 2Tr[alpha g5] - J_PV(m), the complement, verified in `ref_structure.py` part (2) (for example m = 2: J_PV = +0.2488, BMHV mode = -0.2488 with Tr[alpha g5] = 0). The sign is restored only by the measure together with W_BMHV = - int dmu W_PV. In the 4D continuum at fixed m the term 2Tr[alpha g5] is an unregulated trace, which is the same statement as Clancy et al.'s "not fully regulated".

### m2. Lemma 1: hypotheses and the general rule
The lemma is correct as stated. Exact conditions that are actually needed: g continuous at s = 0 with g(s) - g(0) = O(s^delta'), and an asymptotic expansion at large s. The general rule, checked with exact Mellin continuations in `ref_structure.py` part (1):

    int dmu g  ->  g(0) - [coefficient of s^0 at large s] - c1 (1/eps + ln 4pi - gamma_E),

and pure powers s^a and s^a ln s with a != 0 drop out. Examples: (1+s)^(1/2) gives 1; s^2/(1+s) gives 1; s^3/(1+s)^2 gives 2; s ln(1+s) gives -1. "g(0) - g(infinity)" is the bounded special case, so "massless minus infinitely heavy mode" is not the right slogan for power-divergent integrands. The rule fails if g is singular at s = 0: 1/(s(1+s)) gives -1. That is the exceptional-momentum caveat. In particular at exactly zero external momenta s I3(s) is constant and the anomaly integral is scaleless and vanishes, so the non-exceptional condition should be stated next to Eq. (Xf), not only in Prop. "oneloop".

### m3. Prop. "R0" item 3: "to all orders" is vacuous
Tr[alpha g5 R0 D_A] is exactly linear in A, and both terms vanish at the spinor-trace level (tr g5 = 0, tr[g5 phat pbar] = 0, tr[g5 ghat gamma^mu] = 0) before any loop integral. The appeal to a scaleless integral is unnecessary. The conclusion is right.

### m4. Consistency with track A
Consistent. Track A: "the anomaly ... sits in the local Jacobian" and Prop. "Tautology" (g5 R D = S{g5,D}). Track B Eq. (JacX) is the same identity. One sharpening both tracks miss: by cyclicity alone, -Tr K for K = alpha ghat5 equals Tr[g5 (dslash alpha) S_A] = - int alpha d<j5>, so version II of the Ward identity reads d<j5> = d<j5> until the right-hand side is evaluated as X. "The anomaly sits in the Jacobian" is a labelling. Track B's "bookkeeping choice" is the accurate wording and track A's item (ii) should be read that way.

### m5. Blocking (claim 5)
The calculation is right. Three comments.
- R_eff = 2/alpha from the kernel is how the original Ginsparg-Wilson construction works; it is not a defect of BMHV. The informative part is B R_A B^+ = 0.
- That vanishing is an SO(n) statement: any hat-rotation-invariant, spinor-trivial B gives it. It is robust within that class and that class is the natural one. A kernel odd in phat needs a preferred hat vector.
- Missed identification: since B S_A B^+ -> Dbar_A^{-1}, D_eff = alpha Dbar/(Dbar + alpha) = D_PV(alpha) (`ref_structure.py` part (4)). Blocking BMHV onto 4D fields returns the PV-GW operator of Eq. (PVrep) with M = alpha. This ties claims 3 and 5 together and should be said.

### m6. Anomaly sign and the textbook comparison
The sign can be fixed and is correct (C2). The Peskin-Schroeder quotation matches my result if epsilon is defined through tr[g^mu g^nu g^rho g^sigma g5] = -4i eps^{mu nu rho sigma} with g5 = i g^0 g^1 g^2 g^3, which my matrices give with eps^{0123} = +1. I could not check the book's stated epsilon sign. Quote the result as +(e^2/2pi^2) E.B to avoid the issue.

### m7. Larin's current
Larin defines the current through the epsilon tensor (his Eq. (adc)), not as psibar gbar^mu g5 psi. They agree at this order; say so.

### m8. Zero-mode remark
Unverified, labelled [C] by the author. Fine as a remark.

## CONFIRMED

### C1. Claim 1 (gauged GW, resolvent form, tower)
R_A = g5{g5,S_A} = 2 g5 S_A g5 Dhat_A S_A, ghat5 = -S_A g5 D_A, the resolvent form in 4D backgrounds, the rotation U, failure of R0 at O(e), vanishing of the R0 Jacobian. Hand-checked; author's scripts rerun. The global deformed symmetry gives -S g5 + S g5 = 0 on the propagator: no constraint at all, which supports "pure equation-of-motion symmetry".

### C2. Claim 3 (anomaly coefficient and sign)
`ref_anomaly.py`, Minkowski, metric (+,-,-,-), L = psibar i gamma^mu (d_mu + ieA_mu) psi, g5 = i g^0 g^1 g^2 g^3, j5^mu = psibar gbar^mu g5 psi:

    d_mu j5^mu = +(e^2/2pi^2) E.B
               = -(e^2/16pi^2) eps^{mu nu rho sigma} F_{mu nu} F_{rho sigma}   with eps^{0123} = +1
               = +(e^2/16pi^2) eps^{mu nu rho sigma} F_{mu nu} F_{rho sigma}   with eps^{0123} = -1  (= (e^2/8pi^2) F Ftilde in that convention).

Ratios to E.B are 1.0000000000 for six random plane-wave pairs at n = 2 and n = 4. The magnitude is the standard one. The sign is the physical one: Landau-level counting for a right-handed Weyl fermion gives dN_R/dt = e^2 E.B/(4pi^2) per unit volume. The form requested for comparison, +(e^2/16pi^2) eps F F, holds with eps^{0123} = -1.

Inputs done by hand in my calculation: the Wick rotation (Minkowski integral = i J_E) and J_E -> -1/(32pi^2), which I checked analytically and by a hat-first numerical route (32pi^2 J_E = -1.162, -1.044, -1.014 at eps = 0.1, 0.03, 0.01).

The author's Euclidean -(e^2/16pi^2) eps F F with g5 = g1g2g3g4 maps to the same physical sign under the continuation that takes the author's action to the Minkowski one above (gamma_j^E = -i gamma^j, hence g5^E = -g5^M). That continuation is my hand calculation, not a script.

### C3. Claim 4 (the number)
`ref_z5.py`. Fitted contraction coefficients: cA = n(n-2), cB = -n, cC = n, vertex difference -8n; all four predicted correctly at n = 8.

- Route A: A = ie^2/(8pi^2) g5 q, B = -ie^2/(8pi^2) g5 p, C = +ie^2/(8pi^2) g5 p'; sum = (alpha/pi) i g5 qslash. Agrees with the author diagram by diagram.
- Route B (Larin's condition Z5 Lambda_A = Lambda_V g5): Lambda_A - Lambda_V g5 = (alpha/pi) gbar^mu g5, so Z5 = 1 - alpha/pi.
- Larin, hep-ph/9302240, `papers/hep-ph-9302240_Larin/src/main.tex`, Eq. (z5): "Z_5^{ns} = 1 + a(-4C_F) + a^2(22C_F^2 - (107/9)C_F C_A + (2/9)C_F n_f)", with "a = alpha_s/(4pi) = g^2/(16pi^2)" and the QED limit "C_A = 0, C_F = 1, ..., alpha_s = alpha". Hence 1 - alpha/pi. The author's memory was right.

### C4. Claim 2 (Schwinger-Dyson)
Eq. (JacX) and <J_def> = <j5>: correct, short proofs valid.

### C5. PV operator
m Dbar/(Dbar+m) has inverse 1/m + Dbar^{-1}, so {g5, D_PV^{-1}} = (2/m) g5 exactly; residual 1e-14.

### C6. Wilson tautology and Prop. "oneloop"
Correct. c_1 = -eps/2, c_2 = -eps/6 and Pi^RR = e^2 k^2/(24pi^2) rechecked by hand.

## What the author must fix

1. Narrow the verdict as in M2 and add D' with R' = 2 Dhat_A^{-1}, or explain why it is excluded. Remove "only for 4D backgrounds" from open point 5.
2. Rewrite the claim-4 comparison in terms of the Noether current of the naive transformation and the form of the breaking operator; quote Luscher; obtain hep-lat/9802007 and verify the Kikukawa-Yamada reference, or drop it.
3. Cite Bern-Morgan, FDF (1705.01827 is in `papers/`) and 't Hooft-Veltman for the tower / PV representation; relabel it as known; put the convergence qualifier in the summary.
4. State the diagram split of Z5 (half PV-like, half epsilon-scalar pole) as the reason the PV structure does not extend.
5. Fix the sentence in m1; state the general lemma and the non-exceptional condition (m2).
6. Replace "sign fixed only self-consistently" by the Minkowski statement in C2, and "quoted from memory" by Larin's Eq. (z5).
7. Label or compute the blocking statement about the leftover determinant; add D_eff = D_PV(alpha).
8. In the script appendix, say that part E of `check_anomaly.py` and the final assert of `check_z5.py` are hand assemblies.

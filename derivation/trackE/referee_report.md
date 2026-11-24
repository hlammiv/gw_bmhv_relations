# Referee report: Track E (`derivation/trackE/trackE.tex`, scripts `calc/trackE/`)

Referee code: `calc/refE/r1_clifford.py`, `r2_lemma.py`, `r3_species.py`, `r4_hamiltonian.py`, `r5_R.py` (all run; outputs quoted below).
Author scripts: `run_all.sh` rerun, exit code 0, 4m35s, all assertions pass.
Attributions were checked against the TeX sources in `papers/`.

## Summary

Nothing in the note is computationally wrong. Every formula I recomputed holds. The problems are in what the formulas are said to mean:

- The central lemma is integration by parts, and its physics content (evanescent numerator times UV behaviour gives a local term) is textbook. It does not prove Conjecture A in any case where Conjecture A is in doubt.
- The "classification by locality of R" depends on how the regulator is packaged into an operator. With the author's own Lemma 2 it contradicts itself (M1 below). This is the most serious finding.
- "NDR doublers" and the "continuum Nielsen-Ninomiya analogue" are a relabelling and a tautology respectively, outside the Pauli-Villars class where the sum rule is the 1949 PV condition.
- The Hamiltonian section is correct and correctly attributed, but its two "new" remarks are a lattice f-sum rule and a relative translation of two decoupled Majorana fields.

No FATAL error. Five MAJOR findings, all of overstatement or internal inconsistency.

| Headline claim | Verdict |
|---|---|
| 1. NDR = taste-non-singlet gamma5, "NDR doublers" | Algebra confirmed; interpretation overstated; integer-d realization already in Jegerlehner |
| 2. BMHV = massless minus PV(M=inf); proves Conjecture A at one loop | Lemma correct but elementary and known in substance; "proves Conjecture A" overstated; false for log-divergent amplitudes |
| 3. Continuum NN sum rule | Theorem only for PV (where it is known); otherwise definition/tautology; 2D lattice formula confirmed but does not test the continuum statement |
| 4. Hamiltonian side | Commutators and -1/pi confirmed; Yamaoka identification confirmed (I verified it; the author's script does not); already known; continuous Onsager family true but trivial |
| 5. Dictionary | PV R=2/M confirmed and correctly attributed; "local vs non-local R" classification is packaging-dependent and inconsistent with claim 2 |

---

## Claim 1: integer-dimension model, "NDR doublers"

**CONFIRMED (algebra).** Prop. 1 items 1-4 are correct. `e1` genuinely tests them (null-space dimension, all 4-gamma traces, pointwise AVV numerator). My independent code in a different basis (`r1_clifford.py`) reproduces: AVV integrand with G = g5 x Gch vanishes to 1e-16 in d=6, 8.

**MAJOR 1.1. The Gch eigenspaces are not species.** The evanescent kinetic term i g5 x (phat.Gamma) anticommutes with 1 x Gch, so the Gch eigenspaces are not invariant subspaces of D. `r1`: `||[D, 1xGch]|| = 5.7 (d=6), 12.4 (d=8)`. In the mass eigenbasis (eigenvectors of tau, masses +mu and -mu, which is the basis Sec. 3 of the note itself uses for the "tower"), Gch is purely off-diagonal: `||diag blocks|| ~ 1e-16, ||off-diag|| = 1.0`. So the NDR gamma5 is a species-*changing* vertex between the +mu and -mu modes, and the loop vanishes because it contains one such vertex. That is not "half the tastes have flipped chirality, exactly as Gamma[P(n)Psi] = (-1)^sigma(n) [P(n)Psi]": naive doublers are D-invariant sectors at distinct momenta on which the exact U(1) is diagonal with charges +-1. The sentence "the two eigenspaces of Gch ... at every loop momentum" is true only as the trace identity tr(g5 x P+ ...) = tr(g5 x P- ...) = (1/2) BMHV integrand (verified), not as a statement about propagating species. Sections 2 and 3 of the note use two incompatible "species" bases without saying so.

**MAJOR 1.2. The analogy is not specific to naive fermions.** Item 4 ("a matrix anticommuting with an invertible matrix is traceless") holds for any non-anomalous flavour-non-singlet axial generator, e.g. tau3 g5 for two continuum flavours. What makes Nielsen-Ninomiya a theorem is that a compact Brillouin zone *forces* the doublers (Poincare-Hopf). The note concedes in (O)(i)-(iii) that none of this survives: no topology, no physical species, 2^k continued to 1. What remains is "the exact symmetry of the regulated theory is traceless in an internal space", which is the definition of a non-anomalous symmetry. "Structural conclusion 1: NDR <-> naive/staggered [P]" should carry status [A]; the [P] applies only to Prop. 1. The staggered parallel (taste-singlet current anomalous and not exactly conserved <-> BMHV; non-singlet exact <-> NDR) is the apt part and could be kept as a remark.

**MAJOR 1.3. Faithfulness to NDR.** NDR is a set of formal rules which, with cyclicity, force every g5-odd trace to vanish for non-integer d. The integer-d model has `|tr(G g^1...g^d)| = 8 (d=6), 16 (d=8)` (`r1`), so it agrees with NDR only for traces with fewer than d gamma matrices carrying independent directions. The script's "pointwise vanishing" in d=6 with six gammas works only because external momenta and indices are four-dimensional, so the three hatted slashes are collinear. With a d-dimensional internal gauge line it would fail in d=6. The note says this in "Weakest points (c)" but the abstract-level sentence "NDR and BMHV regulate with the same kinetic operator and differ only in which chirality matrix sits in the vertices" is stated without the restriction. It is also incomplete for chiral gauge theories, where the BMHV vertex is gbar^mu P_L and the NDR vertex is the full gamma^mu P_L.

**MINOR 1.4. Prior art.** The integer D=2n realization of the 't Hooft-Veltman algebra, with g5 the product of the four physical gammas, is in Jegerlehner hep-th/0005255, Sec. "Non-existence of a chirally invariant DR" (`axial.tex` l. 418ff). The statement that the D-dimensional chirality matrix anticommutes with everything and has vanishing 4-gamma trace is standard. Only the "taste" vocabulary is new.

**CONFIRMED.** "The DR no-go is purely algebraic" is correct and is the standard statement ((d-4) t = 0).

## Claim 2: Lemma 2, "BMHV = massless minus PV at infinite mass", Conjecture A

**CONFIRMED (lemma).** I checked it independently by explicit subtraction (`r2_lemma.py`), not by the Beta-function formula the author uses:

| G(t) | G(0)-G(inf) | numerics at abs(kappa) = .02, .005, .00125 |
|---|---|---|
| exp(-t) | +1 | +1.00000, +1.00000, +1.00000 |
| sqrt(t/(1+t)) | -1 | -0.98491, -0.99602, -0.99899 |
| (2/pi) atan t | -1 | -1.01178, -1.00290, -1.00072 |
| log(1+t)/(1+t) | 0 | +0.03379, +0.00828, +0.00206 |
| t^2/(1+t) (linear growth) | +1 | +1.01195, +1.00291, +1.00072 |
| sqrt(1+t)-sqrt(t)+2+3 sqrt(t) (t^(1/2) growth) | +1 | +1.00106, +0.99993, +0.99996 |
| 1/log(e+t) (decay slower than any power) | +1 | +0.92067, +0.97631, +0.99374 |
| log(1+t) | n/a | -49.4, -199.4: a 1/kappa pole |

Precise conditions: G(t) -> G(0) with G-G(0) integrable against dt/t at 0; G = sum of positive powers (times logs allowed) + G_inf + o(1) at infinity; no bare log t term at either end. The stated O(t^-delta) is stronger than needed (last convergent row).

**MINOR 2.1. The lemma is integration by parts.** (1/Gamma(kappa)) int t^(kappa-1) G = -(1/Gamma(kappa+1)) int t^kappa G'(t) dt -> G(0) - G(inf). It is the kappa -> 0 form of the Frullani integral. The half-page split-at-1 proof can be replaced by this line. It should not be advertised as a result ("Candidates for a paper section (2)").

**CONFIRMED, with a missing hypothesis: it also holds for a full gamma5-even amplitude.** I tested the complete 2D vacuum polarization, which the author did not. The fixed-mu 2D integral is only conditionally convergent and must be done by symmetric integration; then Pi(m) = (1/2pi)[delta + 2(qq - q^2 delta) J(m)], G(inf) = delta/(2pi) is nonzero (non-decoupling), and G(0)-G(inf) = -(1/pi) delta + qq/(pi q^2), identical to the direct d = 2+2kappa result (`r2`, sympy assertion passes). So "massless minus PV(M=inf)" is right here, but the lemma as written does not say that conditionally convergent inner integrals are to be integrated symmetrically. That needs stating, since it is where the 1/(2pi) surface term of script (G) sits.

**MAJOR 2.2. False as an unqualified statement.** "By Lemma 2, BMHV at one loop *is* PV at M=inf" (structural conclusion 3) and "BMHV = massless fermion minus a PV fermion at M=inf" fail whenever the fixed-mu integral is log divergent, e.g. the 4D vacuum polarization: `r2` shows the continuation behaving as 1/(6 kappa) (-8.52 at kappa=-0.02, -33.5 at -0.005). There BMHV has a pole and a renormalization scale, while one PV field does not even render the amplitude finite. More generally the DR measure kills *every* moment, int d^(2kappa)phat (phat^2)^alpha = 0, i.e. it imposes all PV conditions sum c_i M_i^(2n) = 0 at once, which a single PV field does not. I checked that for one fermion loop in 4D with a convergent fixed-mu integral, power growth cannot occur by dimensional analysis, so within the author's restricted class the identification is literally true; but then the a_alpha clause of the lemma is never used and the scope is exactly "finite one-loop amplitudes of a single fermion loop with 4D external legs". The headline must say that.

**MAJOR 2.3. "Proves Conjecture A at one loop" does not follow in any non-trivial sense.**
- What is shown: a one-loop integral with an evanescent numerator and no log gives the mu^0 term of a large-mass expansion, a polynomial of degree equal to the superficial degree of divergence. That is the textbook fact (phat^2 times 1/epsilon times polynomial residue) which motivated Conjecture A in `gw_bmhv.tex`. Restating it in PV language proves nothing new.
- Conjecture A is about insertions of the *non-local* R = -2i phat-slash/p^2 "inside any loop". The cases in which non-locality could matter (subdivergences, internal d-dimensional gauge lines, log mu terms, two loops) are precisely those excluded under [O]. The note says so in "Weakest points (a)" ("that is where Conjecture A actually lives"), which contradicts "Candidates (2): ...which proves the one-loop case of Conjecture A".
- G(0)=0 fails at exceptional kinematics (q -> 0, massless thresholds); only q -> 0 is mentioned.

**MINOR 2.4. Prior art.** phat^2 -> mu^2 with gamma5 (FDF) is in Gnendiger et al. `02_fdf.tex` l. 85-140, correctly cited. Treating the (-2 epsilon)-dimensional momentum as a mass and integrating over it is the Bern-Morgan mu^2-integral technique; the anomaly from the phat^2 term is 't Hooft-Veltman's original computation. I did not search beyond `papers/`. The author's phrase "may be new" for the sum-rule reading should become "I have not found it stated".

**MINOR 2.5. Script quality.** `e2(D)` compares typed-in closed forms with each other, not integrals. `e2(E)` compares absolute values only (sign and phase of the 4D numerator are unchecked). `e2(B)` tests the lemma only on t^a/(t+m^2)^b plus one numerical case.

## Claim 3: species sum rule

**CONFIRMED (2D lattice formula).** I recomputed with independent explicit-matrix code (`r3_species.py`, N=768):

| operator | extrapolated c | -sum over massive zeros of chi |
|---|---|---|
| Wilson r=1 | +1.0000 | +1 |
| v = sin p + sin 2p, W = sum (1-cos 2p)/2 | +3.9977 | +4 |
| naive v, W = 1 - cos p1 cos p2 (non-separable; new) | +2.0000 | +2 |
| naive v, W = cos p1 + cos p2 (masses of both signs; new) | -2.0000 | -2 |
| sheared v = (sin p1, sin p2 + 0.5 sin p1), Wilson W (new) | +0.9999 | +1 |

The author's eight cases are all separable (v_mu = f(p_mu), W = m + sum w(p_mu)); my three extra cases remove that restriction and the formula survives. The author's numbers reproduce.

**MAJOR 3.1. The formula does not test the continuum sum rule.** Prop. 3 is the 2D version of the Karsten-Smit statement (Wilson-term insertion = minus the anomaly of the massive doublers), on a compact Brillouin zone where sum chi = 0 is automatic. The proposed "continuum NN analogue" concerns non-compact regulators. No script tests it beyond one PV fermion (`e2(C)`).

**MAJOR 3.2. The sum rule is a tautology outside the PV class, and the table conflates two different cancellations.**
- Rows 2-3 (PV, DR): all species have the same chi = +1 and the rule reads sum c_i = 0. That is the Pauli-Villars finiteness condition for the leading divergence, not a statement about chirality. For DR it is the definition int d^(2kappa)phat 1 = 0.
- Row 4 (NDR, naive): all c_i = 1 and the chi_i cancel among *massless* species. Here the anomaly of the intended single fermion is lost, not recovered. "The anomaly of the light sector is recovered iff (sum rule)" is true for this row only after redefining "light sector" to include all tastes, at which point the statement is "a regulated theory with an exact symmetry has zero total anomaly".
- The note itself says it is a theorem "only inside the class of four-dimensional species with v=p (the standard PV argument)". In that class it is known.

**MAJOR 3.3. The author's higher-derivative example shows the species count is ill-defined.** For N=1, 1/(i pslash (1+p^2/Lambda^2)) = 1/(i pslash) - (1/2)[1/(i pslash + Lambda) + 1/(i pslash - Lambda)]. Counted by propagator poles the weights are (1, -1/2, -1/2), the sum rule *holds*, and yet the loop is unregulated and the anomaly is not produced (the vertices grow). Counted by real zeros of v there is one species, the rule is violated, and the operator is local with exact gamma5. So the rule is not sufficient under one counting and not necessary under the other. The note presents this example as showing only that "the surface term is not a winding number"; it is more damaging than that.

**MINOR 3.4.** `e2(G)` evaluates a contour integral of an analytically known logarithmic derivative; it restates (2N+1)/(2 pi). The first equality of Prop. 3 has no proof (admitted). The second equality (degree theory) is correct; I rederived the sgn(W) weighting.

## Claim 4: Hamiltonian side

**CONFIRMED (commutators).** Independent L=6 construction from Pauli strings (`r4_hamiltonian.py`): [q^V_j, q^A_{j'+1/2}] = i(delta_{j,j'} h^b - delta_{j-1,j'} h^a): True. CPS's [q^V_j, qtilde^A_{j'+1/2}] = (i/2)(delta - delta) h: True, and it matches `chiraldraft.tex` l. 319-324 verbatim. [Q_V,Q_A] = i(H_b - H_a) = -sum(c c + c^dag c^dag): True, matching CPS l. 288-292. G_1 = H_b - H_a: True. Q_A integer spectrum, [Q_V, Qtilde_A] = 0: True.

**CONFIRMED (-1/pi).** <h> = -0.636620 at L=4096 = -2/pi, so <h^a> = <h^b> = -1/pi and <[q^V, qtilde^A]> = -(i/pi)(delta - delta). CPS do quote d/dt Q^A = -(1/pi) int E (l. 508) and the Wilson-line footnote (l. 502).

**MINOR 4.1. "The c-number of the Schwinger term is the vacuum energy density of the lattice" is true only for the nearest-neighbour Hamiltonian.** The operator in the commutator is the nearest-neighbour hopping operator whatever H is. Deforming H -> H + g H_3 (which preserves Q_V, Q_A, Qtilde_A; CPS App. B) leaves the densities unchanged. `r4`: for g = 0.2, 0.5, 1.0 the Fermi sea is unchanged and <h_nn> stays -0.63662 while the energy density is -0.679, -0.743, -0.849. At g = 3 new Fermi points appear and <h_nn> = -0.117. The correct statement is "the Fermi-sea expectation of the hopping operator", which is the tight-binding f-sum rule for [density, current]. Not new; should be presented as such.

**CONFIRMED and already known: GW-deformed charge = Yamaoka's unquantized charge.** Yamaoka App. B (`V2-AxialCharge-SMG.tex` l. 885-940) states Q_chi = sum psi^dag g5 (1 - D_W/2) psi = Qtilde_A and eps^2/4 + q^2 = 1, without derivation. I built D_W, the psi-to-c map and g5 = sigma_2 from Yamaoka's definitions: D_W(1)^dag D_W(1) = 1, the GW relation holds, and Q_chi - Qtilde_A = 0 exactly (`r4`). Three remarks:
- The author's label "[V: e4(4)]" is not earned: `e4(4)` only checks h1^2/4 + q1^2 = 1 for the hopping matrices, i.e. sin^2 + cos^2 = 1. It never constructs g5(1 - D/2). The identification is established by my check, not by the author's.
- The conclusion "the GW-deformed symmetry is the unquantized charge, not the Onsager charge" is Yamaoka's own (and CPS l. 476 trace it to Horvath-Thacker and Creutz-Horvath-Neuberger). It is correctly attributed but is not a finding of this note.
- It concerns a *Hamiltonian* GW relation for the spatial Wilson operator in 1+1D, where Wilson = overlap is a one-dimensional accident. Transfer to the Euclidean Luscher symmetry of `gw_bmhv.tex` is analogy; item (iii)(c) (qhat = k h/E^2, the helicity of a massive fermion) is a trivial identity.
- Yamaoka's H has the opposite overall sign to CPS's (`r4`); harmless, but the note uses CPS's H while citing Yamaoka's formula.

**MINOR 4.2. Continuous Onsager family: true, trivial, unrelated to the anomaly.** Q_eps = e^{i eps P_b} Q_V e^{-i eps P_b} is a relative translation of the two decoupled Majorana components of a free Dirac field. Any free theory of two decoupled fields has it. It is implementable (the Bogoliubov rotation mixes particle with hole annihilators only, so the vacuum is invariant), integer-valued and conserved, as claimed. `e4(5)` verifies the continuous-parameter relations only as an identity of 2x2 matrices; the continuum operator statements ([Q_V, Q_eps] proportional to eps(H_b - H_a), locality) are not tested. With k in R and H proportional to k the model is a single chiral fermion, so calling a member of the family "axial" needs the C^R conjugation the author invokes but does not check. The author's own [O] ("the continuum lacks a reason to use it") is the correct assessment; headline claim 4 should not list it as a result.

**MINOR 4.3.** Sec. 6.4: "the Jacobian of the deformed transformation vanishes, Tr g5 + Tr ghat5 = 0 (finite matrices)" holds only for invertible D (ghat5 = -S g5 D). On the lattice, which is also finite matrices, Tr g5(2 - aD) = 2 index and the local density is the anomaly. The next sentence ("for lattice GW ... the anomaly is in the Jacobian") therefore reads as a contradiction; distinguish global from local Jacobian and invertible from non-invertible D. `e5` tests only a random invertible D with equal chirality blocks.

## Claim 5: the dictionary

**CONFIRMED: PV has {g5, S} = 2 g5/M, and the attribution is right.** S_PV = 1/Dslash + 1/M. The operator D_PV = m Dslash/(Dslash + m) as a GW solution is in Clancy-Kaplan-Singh 2309.08542 (`main.tex` l. 185-193, Sec. "The Pauli-Villars solution"), as cited. Narayanan-Neuberger's "infinite number of Pauli-Villars fields with heavy masses and alternating statistics", with a citation of Frolov-Slavnov, is at `main.tex` l. 543-545. The Frolov-Slavnov/overlap connection is *not* misattributed in Track E: the tower is paired with domain wall, the single PV field with GW via CKS. The muddled sentence is in the background note `gw_bmhv.tex` ("Pauli-Villars has R = O(1/M) (local only as M -> inf, which is where the Frolov-Slavnov/overlap connection comes from)"): R = 2/M is a contact term at every M, and the FS connection concerns the tower. Track E and the core note now disagree on this and one of them must be corrected.

**MAJOR M1 (most serious). "Local R" versus "non-local R" is a property of the packaging, not of the regulator, and conclusions 2 and 3 contradict each other.** `r5_R.py`:

    PV ratio operator      R = 0.8696 = 2/M
    PV ghost field itself  R = 0.5984 = 2M/(p^2+M^2)     <- the Wilson / BMHV-KK form 2W/(v^2+W^2)
    PV physical field      R = 0

The same PV regulator has a local R if one forms the ratio operator D_PV (det D/det(D+M)) and a non-local, Wilson-like R if one looks at the regulator field's own propagator. The author uses the ratio packaging for PV and the per-mode packaging for BMHV (R = 2 mu tau/(pbar^2 + mu^2) is exactly the R of a tower mode). But Lemma 2 says the BMHV tower *is*, at one loop, a massless fermion minus a PV fermion at M = inf. Packaged as the author packages PV, that gives R = 2/M -> 0, local. So either
- BMHV belongs with PV/overlap (if the ratio packaging is the physical one), or
- PV belongs with Wilson (if the per-mode packaging is), or
- locality of R as defined here does not distinguish the regulators at all.

"Conclusion 2: BMHV <-> Wilson, not overlap", "Conclusion 3: PV <-> overlap; BMHV at one loop is PV at M=inf", and "Candidates (3): the classification of R ... with the warning it implies for Conjecture B" cannot all stand. The same holds on the lattice: overlap *is* the ratio packaging of Wilson-type modes (domain-wall tower over PV), so Wilson and overlap are related exactly as "PV ghost" and "PV ratio". The warning for Conjecture B is not supported by this argument. A constructive reading the author should explore instead: Lemma 2 suggests a repackaging of BMHV in which R is local.

**MAJOR M2. "R non-local in both" hides a qualitative difference between Wilson and BMHV.** `r5`: R_W(p) = (p^2 - p1^2 p2^2/2)/p^2 + ..., i.e. R_W = a[1 - a^2 p1^2 p2^2/(2 p^2) + ...]. The leading term is the same contact term a as for overlap (overlap R = 1.000000 at all momenta in my check; Wilson 0.986, 0.717, 0.995), and the non-analytic piece is an O(a^3) irrelevant artefact. BMHV's R = -2i phat-slash/p^2 has no local term at any order and is scale-free. Also, as `gw_bmhv.tex` already observes, ghat5 = -S g5 D squares to one and satisfies D ghat5 = -g5 D for *every* invertible D, Wilson included. So the valid content of the pairing is "D = D_chi + W with [W, g5] = 0", which is the paragraph "BMHV is a Wilson-type regulator" of the core note, not a Track E result. The e2(F) check of Wilson's R is a Taylor series along two directions; correct, but it shows only non-analyticity.

**CONFIRMED.** {g5, D_W^-1} = 2 g5 W/(s^2+W^2) commutes with g5. Higher covariant derivatives leave one loop unregulated (standard; Slavnov). Kaplan's statement of Nielsen-Ninomiya (four conditions) and eq. Gamma[P(n)Psi] = (-1)^sigma(n)[P(n)Psi] are at `LesHouchesLectures.tex` l. 962-970 and 995-999. Golterman's Wilson term with a neutral spectator is at `review.tex` l. 118-131.

**MINOR 5.1. Golterman attribution is compressed.** The review says the Wilson-Yukawa form *fails* (doublers return, the theory is vector-like, l. 144-147). Counterterms appear only in the gauge-fixing approach (l. 942ff). "Breaks gauge invariance, and is repaired with counterterms" should say "in the gauge-fixing approach". This matters for the claimed partner of "BMHV plus restoring counterterms".

**MINOR 5.2. Kaplan.** The lectures say 2^(d-1) Dirac fermions with the exact U(1) becoming *fermion number* (l. 993). The note's "non-anomalous symmetry of 2^(d-1) Dirac fermions" is accurate.

---

## Do the scripts test the claims?

| script | genuine test | restatement / weak |
|---|---|---|
| e1 | uniqueness of G, all 4-gamma traces, pointwise AVV | item (5) is an identity true for any X |
| e2 | (A) pointwise equivalence; (C) 2D quadrature | (B) same closed form on both sides; (D) typed formulas; (E) abs values only; (F) PV trivial; (G) analytic |
| e3 | yes: eight operators, real integrals | all separable; nothing continuum |
| e4 | (1) many-body commutators; (2),(3) Fermi-sea sums | (4) is sin^2+cos^2=1, not Yamaoka's identity; (5) 2x2 symbols only |
| e5 | finite-matrix identities | only invertible D, index 0 |

## What the author must fix

1. Resolve M1: define R for a multi-field regulator unambiguously, apply the same packaging to PV, BMHV, Wilson and overlap, and redo the classification. Withdraw "Conclusion 2/3" and the "warning for Conjecture B" until then. Reconcile with the PV sentence in `gw_bmhv.tex`.
2. Replace "proves the one-loop case of Conjecture A" by an exact scope: finite amplitudes of one fermion loop with 4D external legs, where the result is the known locality of evanescent-times-pole terms. State the symmetric-integration hypothesis; add the full 2D vacuum polarization as a positive example and the 4D vacuum polarization as the failing one. Replace the proof of Lemma 2 by integration by parts.
3. Downgrade "NDR <-> naive" to [A]; state that Gch eigenspaces are not D-invariant and that the NDR vertex is off-diagonal in the tower basis; cite Jegerlehner for the integer-D realization.
4. Present the sum rule as an organizing definition. Separate "weights cancel at equal chi" (PV, DR, massive lattice doublers) from "chi cancels among massless modes" (NDR, naive). Deal with the partial-fraction count in the higher-derivative example.
5. Hamiltonian section: add a real check of Q_chi = Qtilde_A (or drop the [V] label), qualify "vacuum energy density", credit the f-sum rule, and move the continuous Onsager family from results to remarks.
6. Fix the Golterman sentence and the Jacobian sentence in Sec. 6.4.

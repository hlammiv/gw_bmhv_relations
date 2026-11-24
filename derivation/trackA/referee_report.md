# Referee report: Track A (2D Schwinger and chiral Schwinger models in BMHV)

Submission: `derivation/trackA/trackA.tex`, scripts in `calc/trackA/`.
Referee code, written from scratch: `calc/refA/ref_dr.py` (exact symbolic DR), `calc/refA/ref_num.py` (2D numerical integration at fixed |khat|), `calc/refA/ref_alg.py` (closed-form algebra). Outputs: `calc/refA/ref_dr.out`, `ref_num_part1_vector.out`, `ref_num_parts2to5.out`.

## Verdict

No fatal error. Every one-loop number in the note is reproduced by independent code. The problems are in the wording of three headline claims, which say more than the note proves:

| # | Claim | Verdict |
|---|---|---|
| 1 | GW with covariant evanescent R_A; field-independent R impossible | First half confirmed (and trivial). No-go **overstated**: proven only for R_0 |
| 2 | Deformed Ward identity is a tautology; anomaly in the local Jacobian | Confirmed, but "Jacobian vs current" is localisation dependent |
| 3 | "Conjecture A holds at one loop" | Lemma correct; headline **overstated** |
| 4 | Standard BMHV gives a = 0; general formula; counterterm | Confirmed; can be upgraded from [S] to [P] |
| 5 | Literal Conjecture B fails, shift -(e^2/6pi) c+ c- delta | Number confirmed; "refuted" holds for one reading only |
| 6 | Luscher form gives a = 1 plus BZ term; covariant = 2 x consistent | Algebra confirmed; a = 1 is an assignment, not a derivation |

What was not checked: nothing beyond O(A^2) (O(A) for the anomaly); the numerical g(m; q != 0) scan was completed for the vector coupling only (the chiral and axial scans were cut for run time; their DR results are exact and symbolic); literature statements about the chiral Schwinger model are from memory except where a file in `papers/` is cited.

## Audit of the author's scripts

All three scripts were rerun and end with `ALL CHECKS PASSED` (`check_gw_2d.py` 2 s, `oneloop.py` 102 s with 94 OK lines, `hat_measure.py` 19 s). What they actually test:

- **`oneloop.py`: genuine.** Every result is computed symbolically and compared with a hard-coded target. The "no projection" sanity check of the T/U formula is a real test. Weakness: one engine and one master formula serve every result.
- **`check_gw_2d.py` part II: algebra only.** The matrix model is a massive Dirac operator `Dq + i m ghat` on a 48-dimensional space. It cannot see the UV, the khat integral, or an anomaly. `Tr[g5 R_A D_A] = 0` is `Tr g5 = 0` in finite dimension.
- **`check_gw_2d.py`, "field-independent R0" tests: restate the proposition.** "R0" is taken from an unrelated random matrix (`model(2, m)`), so the GW violation is guaranteed. It is not a test of gauge covariance.
- **`hat_measure.py` (A), exact part: restates the proof.** The closed forms `I1`, `I2` are typed in by hand and only their n -> 0 limit is taken.
- **`hat_measure.py` (E): compares a formula with itself.** `partial sum + 1 - tail` is zero identically for a telescoping sum at any `Nmax`.
- **`hat_measure.py` (C), (D): genuine but narrow.** One kinematic point (q = 0, |khat| = 1), and g(0) = 0 is asserted by substituting `kh = 0` in the integrand. That is a pointwise statement, not the limit m -> 0+ of the integral; see finding M2.

## Findings

### MAJOR

**M1. The no-go in claim 1 is proven for R_0 only; the summary states it for any field-independent R.**
The proof of Proposition 1 uses one fact: R_0 is not ultralocal in xbar, so it fails to commute with g(xbar). The summary line ("A field-independent R is incompatible with gauge covariance") and the caveat in Sec. 5.2 drop that qualifier. Two-line counterexamples:
- R = 0, S' = S_A^odd = Dbar-slash (Dbar-slash^2 + dhat^2)^{-1}. Covariant, exactly gamma5-odd, regulated.
- R = 2c dhat-slash / mu^2, S' = S_A^odd + R/2. Field independent, evanescent, ultralocal in xbar, commutes with g(xbar).

Evidence (`ref_num.py` part 5, same matrix model as the author's): for c = 0 and c = 0.8 the GW residual is 0 and 2.0e-15, and |D'[A^U] - U D'[A] U^dag| is 3.4e-15 and 3.0e-15.

These may be poor regulators (D' is nonlocal for R = 0; a polynomial R worsens UV behaviour). That has to be argued, not excluded by a proposition that does not cover them. The R = 0 case is the DR analogue of the lattice statement that D^{-1} - a/2 is chirally symmetric, and the note should compute what it gives for Pi and the anomaly.

A second gap: for the chiral model the relevant gauge transformation acts as (g P+ + P-) on psi and (P- g^{-1} + P+) on psibar. The gamma5-even blocks then transform as P+SP+ -> g P+SP+ and P-SP- -> P-SP- g^{-1}, so no nonzero field-independent even part is covariant, ultralocal or not. Proposition 1 (vector covariance) is therefore not the statement that disposes of "other choices of S_chi[A]" in the chiral model.

**M2. "Conjecture A holds at one loop" is overstated.**
The lemma is a legitimate DR statement and its proof is correct: split g, continue the two pieces from disjoint strips in n, as for any scaleless integral. I confirmed it on a non-smooth example, g = (2 + sqrt t)/(1 + sqrt t): 0.990421, 0.999025, 0.999902 at n = 1e-2, 1e-3, 1e-4, against g(0) - g(inf) = 1. The restrictions are what limit the headline:

1. *UV-finite sub-integral only.* The lemma needs g -> const. If the fixed-|khat| integral grows like log m or m^2, the result is a pole, not g(0) - g(inf) (for g = log(1 + t) the integral is -Gamma(-n/2) x prefactor, about 2/n). Conjecture A as written in `gw_bmhv.tex` is about exactly that case, "khat^2 x 1/eps" in 4D. The 2D note never meets it.
2. *g(0+) = 0 is not implied by an explicit khat^2 factor.* The lemma returns the limit g(0+), not the integrand at khat = 0. At q = 0 the anomaly integrand gives g(m) = int d^2k/(2pi)^2 m^2/(k^2 + m^2)^2 = 1/(4pi) for every m (`ref_num.py` part 4: 0.0795775 at m = 1e-3, 1, 1e3). So g(0+) = g(inf) and the DR value is 0, against -1/(4pi) at any q != 0. "Local" fails at exceptional momenta. The literal-B integrands have doubled propagators, where this could have produced a nonlocal q^mu q^nu/q^2 term; the author's script would not have seen it.
3. *I checked that it does not happen there.* For the vector literal-B difference at q = (0.7, -0.4):

   | component | m = 0.003 | 0.03 | 1 | 30 | 1000 |
   |---|---|---|---|---|---|
   | [11] | -0.000018 | -0.000812 | -0.034008 | -0.053023 | -0.053052 |
   | [22] | +0.000027 | +0.001699 | -0.001247 | -0.052973 | -0.053052 |
   | [12] | +0.000039 | +0.002130 | +0.027798 | +0.000043 | +0.000000 |

   g(0+) -> 0 and g(inf) = -1/(6pi) = -0.0530516 times delta. The author's conclusion stands, but the note should state the non-exceptional-momentum condition and test the limit, not the substitution.
4. The lemma does not cover the main physical quantity, the vector bubble, which is conditionally convergent at fixed m. The note says so.

A fair headline: "for UV-finite one-loop amplitudes with 2D external fields at non-exceptional momenta, BMHV equals the 2D integral minus its infinite-mass limit". The body text is mostly careful; the section title, summary item 3 and the "Verdict on item 2" paragraph are not.

**M3. "Conjecture B in its literal form is refuted" holds for one reading of S_chi[A].**
The number is right (C5 below). In the chiral model the reading S_chi = S_std^odd gives zero shift, so that reading predicts no counterterm where (e^2/8pi) A^2 is needed. Other readings are dismissed by Proposition 1, which fails on both counts in M1. State the result as: "with S_chi[A] = odd part of the standard propagator, B fails".

### MINOR

**m1. Claim 2: the split between "Jacobian" and "current" depends on how the symmetry is localised.**
Proposition 2 is correct algebra. But the localisation delta psi = -S g5 alpha D psi, delta psibar = psibar g5 alpha has Tr K + Tr Kbar = 0 and delta S = 0 identically (`ref_alg.py`: 9.9e-16, against 5.26 for the author's ordering with the same alpha). So correction (i) to `gw_bmhv.tex`, "true only for the global transformation", is inaccurate: a local version with vanishing Jacobian exists, and it is vacuous (no current at all). The correct statement is that no localisation puts the anomaly in a local evanescent current difference. With the author's ordering the Ward identity itself reduces to 0 = 0 once Tr K is rewritten with [D, alpha]; all content is in evaluating the density.

**m2. Claim 2: the tautology is not new, and the first half of claim 1 shares it.**
`gw_bmhv.tex` Sec. 3 already says any invertible D satisfies GW with R = g5{g5, D^{-1}}. The contradiction is only with the Step 2 guess. The author's own matrix model shows that the gauged BMHV operator at fixed khat is a massive Dirac operator with a gamma5-commuting mass, which obeys this "GW relation" with R = 2 dhat-slash/(Dbar-slash^2 + dhat^2) like any massive fermion. The non-tautological content is the pair (R proportional to dhat-slash and covariant) plus the lemma, which makes tr[g5 R D](x,x) a local functional. The note says this; it should also say that it is conditional on M2.

**m3. Claim 4 should be labelled [P], and its meaning stated.**
- One-line proof: gbar^mu kbar-slash gbar_mu = 0 in two dimensions, so the integrand of Pi_std^{mu mu} vanishes identically (`ref_num.py` part 2 gives 0 for any m). The JR form has trace (e^2/4pi) 2a, hence a = 0 exactly. In the vector model the trace integrand is 4 khat^2/(k^2 (k+q)^2), so the whole photon mass e^2/pi is evanescent.
- Pi_std = P Pi_V P^T with P = (delta - i eps)/2 (`ref_alg.py`). This is the holomorphically factorised determinant with no A_+A_- contact term. a = 0 is the expected answer for a scheme that keeps 2D algebra at both vertices.
- With the note's normalisation, det[q^2 delta - qq + Pi_JR(a)] = (e^2/4pi)[(a - 1) q^2 + (e^2/4pi) a^2] (`ref_alg.py`). The pole is at m^2 = (e^2/4pi) a^2/(a - 1): a > 1 is the unitary window, a = 1 is degenerate, and a = 0 gives a massless pole with wrong-sign residue. BMHV without the finite counterterm is therefore not the unitary Jackiw-Rajaraman theory. This is not an error, since a is a free local counterterm in the anomalous model, but the note should say it.

**m4. Sign in the zero-mode remark.** With the note's own g(inf) = -(e/pi) F_12, A = g(0) - g(inf) integrates to 2 index + (e/pi) int F_12, not 2 index - (e/pi) int F_12. For e F_12 > 0 the zero modes have gamma5 = -1, so n_+ - n_- = -(e/2pi) int F_12 and the sum is zero as claimed. Fix the sign or define the index as n_- - n_+.

**m5. Claim 6: a = 1 is assigned.** K is a non-integrable current. Calling its symmetric part "the" vacuum polarisation fixes the measure term to be purely antisymmetric. For a single Weyl fermion a symmetric local piece c delta is equally allowed, as the note admits under "Formal aspects". The boxed a = 1 and the table entry should carry that qualifier. The author's own remark that the 2D test has little discriminating power is correct and should be in the summary, not only in Sec. 5.4.

**m6. Conventions.** Momentum routing, the sign of s, and the chain from the Delta_5 insertion to the boxed anomaly were rederived and are consistent (C2). The anomaly sign was compared with the literature only in magnitude, as the note states.

### CONFIRMED

**C1. Vector vacuum polarisation.** `ref_dr.py`: no pole, Pi_V = (e^2/pi)(delta - q q/q^2) exactly, all four components. Engine validated at integer nhat = 1 against a brute-force 3D integral (2.07232998818e-4 vs 2.07232998807e-4).

**C2. Anomaly.** int khat^2/(k^2 (k+q)^2) = -1/(4pi), no pole. The Delta_5 insertion gives -(e/pi) eps^{mu nu} (i q_mu) A_nu and agrees with i q_mu <j5^mu> from Pi_V. The trace identity below Eq. (evint), D-slash^2 = Dbar^2 - e F_12 gamma5, and g(inf) = -(e/pi) F_12 were checked by hand.

**C3. Chiral bubble.** The fit to the JR form gives a = 0, s = -1 only; trace zero. General couplings: Pi_gen - [c+^2 JR(0,-1) + c-^2 JR(0,+1) + c+ c- (e^2/2pi) delta] = 0 symbolically. The counterterm (e^2/8pi) sum (c+ - c-)^2 int A^2 follows, and only the total is fixed by transversality.

**C4. Operator identities of claims 1 and 2.** Eqs. (RA), (proj), Proposition 2 and delta S = int d_mu alpha j5^mu for the ordering delta psi = ghat5 (alpha psi) were checked by hand.

**C5. Literal-B shift.** `ref_dr.py`, exact in q, symbolic in the couplings (stronger than the author's three-point argument): Pi' - Pi = -(e^2/6pi) c+ c- delta, off-diagonal components zero, no poles. Vector -e^2/(6pi), chiral 0, axial +e^2/(6pi). The independent 2D numerics at q != 0 are in M2.

**C6. Luscher form.** K - JR(1,-1) + (i e^2/4pi) eps = 0; K^{mu rho} q_rho = 0; q_mu K^{mu rho} = (i e^2/2pi) qtilde^rho = 2 x q_mu JR(1,-1)^{mu rho}. The factor 2 between covariant and consistent anomaly is the standard 2D value and matches `papers/hep-lat-9307006_Narayanan/src/main.tex` (lines 1548-1556: 1/4pi consistent, 1/2pi covariant). The variation formula matches `papers/hep-lat-9811032_Luscher` (delta ln det M = Tr{delta D Phat_- D^{-1} P_+} - i L).

## Required changes

1. Restate the no-go as a statement about R_0 (or any R with [g(xbar), R] != 0), in the summary and in the Sec. 5.2 caveat. Discuss the ultralocal and R = 0 cases; compute the R = 0 case.
2. Retitle Sec. 3 and reword summary item 3 and the "Verdict on item 2": the result is for UV-finite one-loop amplitudes, 2D external fields, non-exceptional momenta. Add the q = 0 counterexample. Replace the `kh = 0` substitution asserts in `hat_measure.py` by a small-m evaluation at q != 0.
3. Qualify "Conjecture B refuted" with the reading used, and remove the appeal to Proposition 1 for the chiral model.
4. Rewrite correction (i) to `gw_bmhv.tex`: the Jacobian/current split is localisation dependent.
5. Promote a = 0 to [P] with the trace argument; state that a = 0 is the holomorphically factorised value and lies outside the unitary window.
6. Fix the sign in the zero-mode remark; mark a = 1 in claim 6 as an assignment.
7. Drop or relabel the script checks that restate their input (`hat_measure.py` A-exact and E; the R0 tests in `check_gw_2d.py`).

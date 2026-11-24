# Referee report: Track G ("the reverse export")

Submission: `derivation/trackG/trackG.tex`, scripts `calc/trackG/g1..g4`, `run_all.sh`.
Referee code and outputs: `calc/refG/` (`r1_selfenergy_asym.py`, `r2_mc_additive_mass.py`,
`r3_bmhv_mass_protection.py`, `r4_photon_mass_ir.py`, each with `.out`). Author files were not edited
(`run_all.sh` was run on a scratch copy so that no output or cache was written into `calc/trackG/`).

## Verdict

No FATAL finding. Every number I recomputed agrees with the author's. The central negative statement
(claim 1) is right, and the challenge put to me against it (that scalelessness is the real protection
in vector QED/QCD) fails: see M1. What has to change is scope and wording in four places (M1 to M4),
the literature status, and one over-reach in each direction: No-go A is stated more broadly than it
is proven, and the "nothing else exists" reading of the candidate survey skips the one lattice
construction that is closest to an evanescent term (finite-extent domain wall).

| claim | verdict |
|---|---|
| 1. evanescence is not what protects the fermion mass | CONFIRMED, with three corrections (M1) |
| 2. No-go A | CONFIRMED as stated, MAJOR on scope (M2) |
| 3. dead candidates and their numbers | CONFIRMED (C2), MINOR on the gauge-theory gap (m3) |
| 4. central branch | CONFIRMED at one loop and, quenched, beyond (C3, C4); MAJOR on literature and on "no gain" (M4); MINOR on "R like BMHV's" (m5) |
| 5. free partner = gauge-fixing approach | CONFIRMED against Golterman's TeX (C6); MINOR on quoted numbers (m6) |
| 6. nothing to export | CONFIRMED for a new fermion; two connections not drawn (M3, m8) |
| 7. No-go B conditional; engine validation | conditional status is honest, but Assumption N has a known counterexample in spirit (M2); validation CONFIRMED and now sourced (C1) |

---

## CONFIRMED

**C1. Scripts run; Wilson constant.** `g1`, `g2`, `g4` run individually (8 s, 78 s, 39 s), exit 0,
"ALL CHECKS PASSED". `run_all.sh` (default g3 grids 16 24 32) exits 0 in 2.5 min and reproduces
`g3_selfenergy_4d_default.out` line for line. Independent code (`r1`: own vertex derivation, Dirac
instead of chiral basis, a different periodizing map with Jacobian (2/3)(1-cos 2x)^2, a different
number of points and a different offset in each direction) gives for Wilson r=1, Feynman gauge

    grid (20,22,26,30): 0.3257171   (28,30,34,38): 0.3257145   (38,40,44,48): 0.3257142

Author: 0.325715. Literature: m_c = -(g0^2 C_F/16 pi^2) x 51.434712 = -0.3257141 g0^2 C_F. I did not
derive this constant analytically and it is not in `papers/`; I located it by web search in
S. Capitani, "Lattice perturbation theory", hep-lat/0211036 (search-result excerpt, paper not opened).
The agreement of two independent codes to 4e-7 with that number is the evidence. The scalar part is
gauge-parameter independent to 1e-16 on the grid (xi = 1 vs 3), as it must be by the Ward identity when
D(p*) = 0; this tests the one- and two-photon vertices together.

**C2. Dead-candidate numbers** (Sigma_scalar/g^2 at the species point, r = 1):

| operator | author (N=48) | referee (38,40,44,48) |
|---|---|---|
| (1-cos)^2 | 0.217813 | 0.2178130 |
| Wilson term in directions 3,4 only | 0.184805 | 0.1848050 |
| anisotropic one-link, p*=(0,0,0,pi) | 0.109985 | 0.1099822 (0.109973, 0.109993 on the two smaller grids) |
| M = 0.5 at (pi,pi,0,0) | 0.033625 | 0.0336241 |

The anisotropic value is 0.10998(1); the note's 0.110 is fine. Karsten-Wilczek 29.5323/16 pi^2 matches
the published d_3 = -29.53230 g0^2 C_F/16 pi^2 (arXiv:1006.2009, found by web search, not in
`papers/`; the published name is d_3, not c_3).

**C3. Central-branch zero without the symmetry built in.** The author's 1e-16 is, as conceded in weak
point 5, a statement about the integrand on a grid that has the permutation and shift symmetries. On
my grids, which have none of them, the scalar part of Sigma(p*) is not zero at finite N and converges
to zero at the rate of the other integrals:

    p*=(pi,pi,0,0): -2.3e-6, +1e-7, <5e-8      p*=(0,pi,0,pi): +1.1e-5, +8e-7, +1e-7

while at the non-species corner (pi,0,0,0) of the same operator it is 0.05622, and at M = 0.5 it is
0.03362. So the integral vanishes; the claim holds.

**C4. Central branch beyond one loop (quenched), on explicit gauge fields.** `r2` builds the full
matrix D_M[U] on a 4^4 lattice in non-compact U(1) fields drawn from the free photon measure (each
configuration breaks every lattice symmetry), averages the propagator, and extracts
m(p) = tr <S(p)>^{-1}/4. Site parity relates M to -M configuration by configuration (seen exactly in
a first run), so the test that is not built in is the equality of m at the two corners p* and p*+Pi
at fixed M != 0, which holds only by hypercubic invariance of the ensemble.

800 configurations per coupling (the two couplings use the same random numbers, so they are not
independent samples); errors are jackknife; "1-loop FV" is the one-loop sum on the same 4^4 momentum
set with the zero mode dropped, from the vertices of `r1`.

| operator, corners | g^2 | measured | 1-loop FV |
|---|---|---|---|
| central branch M=0.4, m(pi,pi,0,0) - m(0,0,pi,pi) | 0.4 | -0.00063(35) | 0 |
| central branch M=0.4, m(pi,0,pi,0) - m(0,pi,0,pi) | 0.4 | +0.00028(32) | 0 |
| central branch M=0.1, m(pi,pi,0,0) - m(0,0,pi,pi) | 0.4 | -0.0021(13) | 0 |
| anisotropic (1,1,1,3) M=0.4, m(0,0,0,pi) - m(pi,pi,pi,0) | 0.4 | +0.09529(63) | +0.08976 |
| Wilson M=4.4, m(0) - 0.4 | 0.4 | +0.12393(29) | +0.12535 |
| central branch M=0.4, first pair | 1.0 | -0.00162(88) | 0 |
| central branch M=0.4, second pair | 1.0 | +0.00059(83) | 0 |
| central branch M=0.1, first pair | 1.0 | -0.008(15) | 0 |
| anisotropic, same corners | 1.0 | +0.2575(16) | +0.2244 |
| Wilson M=4.4 | 1.0 | +0.30232(68) | +0.31338 |

The Wilson and anisotropic rows agree with one loop up to the expected O(g^4) (1% and 6% at g^2 = 0.4,
3.5% and 15% at g^2 = 1), which validates the measurement and, independently of any Feynman rule, the
size of the Wilson additive mass and of the unprotected anisotropy splitting (2 x 0.11 g^2 in infinite
volume). The central-branch splittings are compatible with zero (largest deviation 1.8 sigma) at a
precision of 3.5e-4, i.e. below 0.4% of the anisotropic control. Limits of this test: 4^4 volume,
quenched, abelian, non-compact, M != 0 (at M = 0 the averaged propagator at p* is dominated by
near-zero modes and I did not attempt it).

**C5. Prop. 2 (Schur complement).** Re-derived: M^{-1} is affine (not "linear") in
X = (C - E C'^{-1} E)^{-1}; the conclusion stands. In BMHV this is the statement in 2004.14398
(TeX l. 1318: "the fictitious left-chiral fermion field does not renormalize"; l. 1985: "any fermion
propagator connecting such vertices get their extra left-handed component projected out") and
2303.09120 (l. 8306). So the content is in the papers in words; "not found stated as a shift symmetry"
is accurate, "not found" would not be.

**C6. Golterman quotes.** hep-lat/0011027 TeX l. 903-907 (shift symmetry [golpet] implies M(q) exactly
the Wilson mass term for the neutral fermion), l. 960-990 (gauge-fixing approach: Wilson term
psibar^n_R Box psi^c_L, counterterm kappa A_mu^2, "all others are of dimension 4 (because of shift
symmetries)", and "To this point, we are just describing what happens if one uses a gauge
non-invariant perturbative regulator"). The author's identification of the free-partner operator with
this approach is correct and the quotations are accurate. Kaplan 0912.2560 l. 527 supports the
scalelessness sentence. My independent implementation of the photon-mass coefficient reproduces the
author's K to all printed digits (`r4`).

---

## MAJOR

**M1. Claim 1 is right; who is right on the vector-theory question; three corrections.**

*The challenge.* In vector QED/QCD with BMHV both chiralities interact, there is no sterile partner,
and the usual explanation of "no additive mass in massless DR" is dimensional analysis. Does that make
scalelessness the protection after all?

*Answer: no. The author is right.* The explicit one-loop statement: with massless propagator
S = -i q-slash/q^2 (all d components) and vertex gamma^M,

    Sigma(p)  proportional to  g^2 int_k  gamma^M (p+k)-slash gamma_M / ((p+k)^2 k^2),

the integrand is a product of three gamma matrices, so tr[Sigma] = tr[gamma_5 Sigma] = 0 before any
integration, for any measure. No regulator, with or without a scale, can produce a 1 or gamma_5 term.
The same holds for the chiral vertex and at two loops (odd chains). `r3` checks this in an
integer-dimension model (4+4 dimensions, 16x16 matrices) with a sharp momentum cutoff, i.e. a
regulator that has a scale: scalar and gamma_5 parts of the integrand are zero pointwise for the
vector vertex, the chiral vertex gbar P_R, and the alternative vertex gamma^M P_R; the kinetic parts
are non-zero and cutoff dependent; two-loop rainbow and crossed integrands satisfy G X G = -X.
The control in the same script is decisive in the other direction: replace i phat-slash by an
evanescent term that is even under gamma -> -gamma (phat^2/Lambda, which also vanishes on every
four-dimensional momentum) and the scalar part is non-zero and grows as a power of the cutoff.
Evanescence protects nothing; the grading does.

Dimensional analysis is a second, independent sufficient reason in DR, and a weaker one: it forbids a
local mass counterterm but not, by itself, a non-analytic scalar term; and it says nothing once
another mass is present, where the grading (with m -> -m as spurion) still gives delta m proportional
to m. The author's "sufficient but not necessary" is the correct statement.

*Corrections required.*

1. The free-partner mechanism is not needed for the mass even in the chiral theory. Prop. 1 already
   kills 1 and gamma_5 there. What Prop. 2 adds is the non-renormalization of the evanescent kinetic
   block psibar phat-slash psi. The summary sentence "two ordinary mechanisms do: the grading (all
   theories) and the free partner (chiral theories)" reads as if the second were required for chiral
   theories. Say: the grading protects the mass everywhere; the free partner protects, in addition,
   the chirality-flipping evanescent operator, which is the object whose lattice transcription is the
   Wilson term.
2. "So the evanescent two-point function is exactly the tree-level one" is true only for the vertex
   choice gbar^mu P_R. 2004.14398 (TeX l. 2100-2130) states that with gamma^mu P_R one gets
   a divergent phat-slash P_R term in the fermion self-energy and an evanescent counterterm
   psibar i hat-dslash P_R psi. Reason: psibar ghat^a P_R psi = psibar_L ghat^a psi_R couples the
   "sterile" field to the evanescent photon components, so the premise of Prop. 2 fails. `r3` (B')
   reproduces this (hat block non-zero) and shows the mass is still zero. Note for anyone repeating
   the check: with two extra dimensions the effect vanishes accidentally, ghat^a phat-slash ghat_a =
   (2 - dhat) phat-slash.
3. Scope of Prop. 1: massless, gauge (odd) vertices. The author flags Yukawa vertices in weak point 3;
   the statement in the summary and in "Where BMHV sits" should carry the same qualifier.

**M2. No-go A is correct but nearly tautological, and its scope is narrower than the verdict table
says.** If E vanishes on a sector that D_chi and gamma_5 preserve, then D restricted to it is D_chi,
which is chiral, and Nielsen-Ninomiya applies. The hypotheses that carry the result are:

- the sector is a product, l^2(Z^d) x C^n x H_0 with H_0 independent of momentum and of the gauge
  field (an on-site projector in the auxiliary space);
- it contains both chiralities (gamma_5-invariant);
- E vanishes exactly, not up to small terms.

Each can be dropped, and dropping them gives the known working constructions:

- *Momentum-dependent sector.* For the domain wall with a Wilson term the kernel of the
  extra-dimensional operator gamma_5 d_s + m(s) - W(p) is normalizable only where m - W(p) has the
  right sign. The sector on which the "evanescent" term vanishes exists near p = 0 and not at the
  doublers: it is a bundle over part of the Brillouin zone, not a product. The proposition does not
  apply, and this, not "giving up the finite field content", is why the domain wall escapes.
- *Chiral (not gamma_5-invariant) sector, non-on-site projector.* The overlap sector defined by
  gamma_5-hat = gamma_5(1 - aD) (Luscher, hep-lat/9802011) depends on momentum and on the gauge field
  and contains one chirality. The restricted operator then maps between two different bundles over
  T^4, and the cancellation of zeros that the proposition uses is not forced.
- *Approximate vanishing.* Domain-wall fermions at finite extent L_s are ultralocal in d+1
  dimensions, have a finite field content, and their additive mass is m_res ~ exp(-alpha L_s) with no
  exact symmetry and no tuning (Kaplan 0912.2560, TeX l. 1144-1155, 1287; a paper the author cites).
  This is the closest lattice object to an evanescent term: a symmetry-breaking effect controlled by a
  parameter other than the cutoff, vanishing in a limit (L_s -> infinity there, d -> 4 in BMHV). It is
  absent from the list of exits (E2)-(E4), from the candidate survey, and from the table of Sec. 5,
  where row (c) lists only "domain wall at infinite extent".

Consequences: (i) the verdict-table line "term vanishing on a whole conserved sector (extra dimension,
taste projector): dead [P]" must read "on a momentum-independent, gamma_5-invariant, exactly conserved
sector"; "extra dimension" without that qualifier is false, the domain wall being an extra-dimensional
term that vanishes on a sector. (ii) Assumption N, "every operator allowed by the exact symmetries is
generated with its natural power of 1/a", is violated in spirit by finite-L_s domain-wall fermions,
where the coefficient is exponentially small in a second parameter. The conditional classification of
Sec. 5 therefore needs a sixth row: approximate symmetry with parametrically small breaking. None of
this is new physics, and it does not rescue a Wilson-cost fermion, but the note's question was
"is there a lattice fermion that borrows the BMHV idea", and the honest answer is "yes, and it is the
domain wall", not "no".

Smaller points on the same proposition: the form D|_phys = i gamma_mu v_mu(p) is assumed, not derived
(an operator anticommuting with gamma_5 on C^n x H_0 is a general off-diagonal block; the conclusion
survives by the general theorem, and "isolated zeros" should read "non-degenerate zeros"); and in the
"dichotomy" paragraph, "inert in the physical sector to all orders" holds for open fermion lines only,
since closed loops run over all values of the label.

**M3. Export (b), the domain-wall reading of BMHV, is not drawn.** BMHV is a fermion in 4 + (extra)
dimensions with gauge fields independent of the extra coordinates and no wall: every extra-momentum
mode is a four-dimensional fermion with gamma_5-commuting mass |phat| (item 2 of
`notes/results_summary.md`), both chiralities sit at phat = 0, and chirality is imposed by hand on the
vertex, which is what breaks gauge invariance. Kaplan's wall does the same job by localization and
keeps gauge invariance. Sec. 4.4 mentions the tower and the overlap but stops at "known and not
Wilson-like in cost". Two things follow that belong in the note: the gauge-invariant counterpart of
the BMHV sterile partner is the mirror mode on the other wall, and the proposal to decouple it without
breaking gauge invariance exists (Grabowska-Kaplan, 1511.03649 and 1610.02151, both in `papers/`,
neither cited); and the reverse direction ("BMHV with a wall", i.e. a continuum domain-wall regulator
whose counterterms are the Chern-Simons inflow terms) is the natural place to look for the
Bardeen-Zumino-type term that the results summary lists as an unproven conjecture. I do not claim
this works; I claim it is the one lead the note walks past.

**M4. Literature: every "known, from memory" item, and what a search shows.** None of the following is
supported by `papers/`; the author says so. Status after a web search (abstracts and search excerpts
only; I did not read the papers):

| statement in the note | status |
|---|---|
| central branch has no additive mass renormalization, 6 species in 4D | Known: T. Misumi, J. Yumoto, arXiv:2005.08857, "Varieties and properties of central-branch Wilson fermions". Its abstract states that both hypercubic symmetry and the extra U(1) are needed, which is the author's Prop. 4 plus the anisotropic counterexample. |
| attribution "Creutz-Kimura-Misumi" | unverified |
| 2D central branch as a "possible small follow-up" | Already done: T. Misumi, Y. Tanizaki, arXiv:1910.09604 (2D lattice gauge theory with the central-branch fermion). Remove as a proposal. |
| "6 species, no advantage over staggered" | Not established. The same abstract advertises a two-flavour central-branch variant (breaks hypercubic symmetry) and a "central-branch staggered-Wilson" fermion claimed free of additive renormalization. I have not checked these claims; the author has not looked at them. Whether O(a) effects cancel in species-symmetric observables (the O(a) term has opposite sign on p* and p*+Pi) is also not examined. "No gain" is an opinion until this is read. |
| 51.4347 | Sourced: hep-lat/0211036 gives 51.434712 (see C1). |
| Karsten-Wilczek 29.53 | Sourced: arXiv:1006.2009, d_3 = -29.53230. |
| twisted mass: critical mass still tuned | unverified here (standard) |
| GW operators are not ultralocal | 0807.1110 TeX l. 169 cites it; original reference not in `papers/` |
| Rome approach (Borrelli et al.; Bochicchio et al.) | Borrelli et al. is ref. [bmrst] of hep-lat/0011027; Bochicchio et al. unverified |
| rooting as "known and debated" | unverified, analogy only |

The text should replace [M] by citations for the first six rows and keep [M] on the rest.

---

## MINOR

**m1. "Symmetry zeros to 1e-16."** Tests nothing beyond the algebra; conceded. Closed by C3 and C4.
The note says 1e-12 in the table and the output says 4e-16; harmless.

**m2. Prop. 4 beyond perturbation theory.** The all-orders perturbative statement is a symmetry
statement and is sound: translations (which act on the species by distinct sign patterns) force a
species-diagonal mass matrix, site parity gives m_i = -m_ibar, permutations give m_i equal, and
reflections remove the dimension-3 vector, tensor and gamma_5 terms. C4 supports it at finite coupling
in a quenched abelian ensemble. Not covered by anything: (i) spontaneous breaking. A condensate of
psibar psi breaks U(1)_eps, which is what one wants (one exact Goldstone boson, as for staggered), but
a condensate that breaks the hypercubic group or parity at M = 0 (an Aoki-type phase is the generic
fate of the interior of the Wilson spectrum at strong coupling) would invalidate the protection; the
Misumi-Yumoto abstract mentions a strong-coupling analysis, which the author should read.
(ii) Positivity: at M = 0 the hopping parameter is infinite, outside the range where (from memory,
not checked) the standard positive transfer matrix exists; for free fields with r = 1 the time-doubler poles sit at E = i pi + real, so at
best a two-step transfer matrix is positive, as for staggered fermions. Open, correctly flagged [O].
(iii) det D > 0 only fixes the sign for the six-species theory.

**m3. Flat Wilson terms in the gauge theory.** The positivity lemma is for a Yukawa coupling; the
gauge case rests on numbers for two operators, and the "identically zero near p = 0" operator was not
computed with gauge fields at all. A cheap repair: for D[U] = A[U] + W[U] with A anti-hermitian and
W[U] hermitian and non-negative (true for all three dead operators with straight-path gauging, e.g.
(1-cos)^2 becomes sum_mu (1 - (T_mu + T_mu^dagger)/2)^2), every eigenvalue obeys
Re lambda = <psi|W[U]|psi> >= 0, with equality only on ker W[U]. This gives the sign and the
genericity of the shift non-perturbatively; the three computed values (0.326, 0.218, 0.185) are all
positive, as they must be. It is an argument, not a proof of the 1/a power.

**m4. "Central branch: no advantage over staggered."** See M4.

**m5. "R like BMHV's".** Not meaningful. By the project's own result every invertible D has
R = gamma_5{gamma_5, D^{-1}}, so the shape of R classifies nothing. The BMHV R vanishes on physical
momenta and has dimension -1 with no scale; the central-branch R is a(q_2^2 - q_1^2)/q^2, non-zero on
every physical momentum, direction dependent, with a |x|^{-2} tail in 2D. "No contact term" is a
defect here, not a virtue: the contact term a delta(x) is what the overlap has. Items (a) and (b) of
that paragraph (odd under the protecting symmetry; exact symmetry is taste non-singlet) are fair; item
(c) should go.

**m6. Photon-mass numbers.** The infrared mass enters the ungauged W and itself breaks gauge
invariance, and the quoted values are at m = 0.1, not extrapolated. `r4`: 2D chiral K = -0.1052,
-0.1128, -0.1165, -0.1183, -0.1191 at m = 0.2 ... 0.0125, i.e. about -0.120 at m = 0, 6% from the
quoted -0.113; 4D chiral -0.0530, -0.0539, -0.0543, about -0.0547 at m = 0. The conclusion (non-zero,
proportional to 1/a^2) is unaffected.

**m7. g3(h)** (kinetic coefficients off the species point) is not converged, as the author says; only
the sign relation is established, and that again is grid algebra. Not re-done.

**m8. Export (a): BMHV machinery and the gauge-fixing approach.** The note says the two are the same
procedure and stops. For completeness it should say why nothing transfers, which I believe is the
case: (i) the algebraic theorem (restore the Slavnov-Taylor identity by local counterterms order by
order iff the anomaly cancels) is what the Rome approach was built on; (ii) the BMHV coefficients are
regulator-specific residues, the lattice ones are Brillouin-zone integrals, and the lattice needs in
addition the power-divergent A^2 term and hypercubic, non-Lorentz-invariant dimension-4 terms that
have no BMHV counterpart; (iii) the open problems of the gauge-fixing approach are non-perturbative
(longitudinal modes, choice of gauge-fixing action, the non-abelian case), per Golterman l. 992-1000,
and a perturbative scheme is silent on them. The BMHV papers in `papers/` do not mention the lattice
at all (no occurrence of the word in the three TeX sources). One structural item does carry over and
could be stated: the choice of d-dimensional vertex (M1, correction 2) is the continuum twin of the
choice of whether the Wilson term's partner is exactly free, and only the choice with an exactly
sterile partner has the shift symmetry.

**m9. Wording.** "(i) no on-site bilinear is generated" should say "at any order and
non-perturbatively as long as the symmetry is unbroken". The 4D species all have chi = +1 (two
momenta equal to pi); the note gives chi only in 2D.

---

## What must be fixed

1. Summary item 1, Sec. 2, Sec. 5 "Where BMHV sits", Verdict: restate claim 1 as in M1 (grading
   protects the mass in all cases; free partner protects the evanescent kinetic operator and only for
   the gbar P_R vertex; scalelessness is an independent sufficient reason in DR and is the only one
   for the gauge-boson mass). Cite 2004.14398 for both the non-renormalization statement and the
   counterexample.
2. Prop. 3 and the verdict table: state the three hypotheses; add the finite-L_s domain wall as the
   lattice realization of "breaking that vanishes in a limit", with m_res; add the corresponding row
   to Sec. 5 and weaken Assumption N accordingly.
3. Replace [M] by the references in M4; delete the 2D follow-up; downgrade "no gain over staggered"
   to "not examined".
4. Delete item (c) of "How BMHV-like is it".
5. Add the domain-wall reading (M3) and the one-paragraph reason for "nothing to export" on the
   gauge-fixing side (m8).
6. Quote the photon-mass coefficients as m -> 0 limits or label them as m = 0.1 values.

## Notes on the referee material

- `r1_selfenergy_asym.out` was produced before a guard for k_mu = 0 (`rat`) was added to `r1` for the
  finite-volume sums of `r2`; the guard is inactive on the `r1` grids, which never contain k_mu = 0.
- The machine was heavily loaded by unrelated jobs during the runs; timings in the outputs mean nothing.
- Web sources used for M4 and C1 (search excerpts and one abstract page, papers not read):
  arXiv:2005.08857, arXiv:1910.09604, hep-lat/0211036, arXiv:1006.2009.

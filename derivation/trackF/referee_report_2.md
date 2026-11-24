# Second referee report on Track F: photon in 4+n dimensions and the fermion Ward identity

Under review: revised `trackF.tex`, Secs. 5.2-5.5 and the verdict; scripts `calc/trackF/g1, g2, g3`.
Referee code: `calc/refF2/` (`r1_formfactors.py`, `r2_integrals.py`, `r3_loop_traces.py`, each with `.out`; `run_all.sh`).
The first report (`referee_report.md`) is taken as confirmed and not redone.
Labels: FATAL / MAJOR / MINOR / CONFIRMED. "From memory" marks literature not in `papers/`.

## Verdict in one paragraph

The arithmetic is right. Every number in Secs. 5.2-5.5 was reproduced by independent routes, and several
"extrapolated" statements can be replaced by exact ones. No FATAL finding. The problem is what the
arithmetic establishes. The fermionic Ward identity is an operator identity that holds for any regulator
that leaves the charged fermion line's vertex momentum-independent; I show that in the limit omega -> infinity
at fixed n < 0 the construction reduces, for open fermion lines, to a strictly four-dimensional Weyl line with
the photon propagator replaced by (k^2)^(-1+n/2), where the identity is the textbook S gamma S = -dS/dp. So the
absence of (5+xi)/6 says "the fermion line was not dimensionally continued", nothing more. The three rows of
the verdict table are computed in two different theories (4D gauge field for the photon two- and four-point
functions, bulk photon for the fermion). The photon two-point function of the bulk-photon theory was not
computed, the gamma5-odd sector is not regulated and the stated reason ("the regulator never breaks the gauge
symmetry") does not apply to it, and nothing beyond one loop is shown. What survives is a one-loop, abelian,
gamma5-even statement that is correct and close to the Frolov-Slavnov / Narayanan-Neuberger scheme.

---

## Part A. Verification

### A1 CONFIRMED. Rerun
`g1`, `g2`, `g3` rerun in a scratch copy: exit 0, outputs byte-identical to the stored `.out` files.

### A2 CONFIRMED. Form factors and the factor n (claim 1) — `r1_formfactors.py`
Independent route: gamma matrices instead of forms. n = 1 is Kaplan's operator
`i qslash + g5 d_s + w s`; n = 2 is the 6D vortex `i qslash + g5 sigma^a d_a + w(x1 - i g5 sigma3 x2)`;
vertices `gamma^mu E` and `g5 Gamma^a E` from minimal coupling; `E` from the exact Laguerre formula
(no `expm` of a truncated x).
- Poisson weights: deviation 1e-16 (n = 1, 2).
- Feynman-gauge integrand, 4D and transverse polarizations separately, against
  `-(-i qslash)[2 S0 + n S1]`: 1e-15. Transverse part divided by `i qslash S1`: 1.0000000000 (n = 1),
  2.0000000000 (n = 2). Sign and weight of the transverse term are right.
- n = 2: rotating khat changes nothing (1e-15).
- Remark. In the gamma-matrix language the R-spinor output of the same object is not zero (size ~1): it is the
  overlap with the first massive level, odd in khat. So "P_R Sigma_00 P_R = 0 to machine precision" in `g1`
  is the form-degree selection rule (0-forms and 1-forms are orthogonal), i.e. a restatement. The physical
  statement (no left-handed zero mode to pair with) is correct.

### A3 CONFIRMED and sharpened. The integral A (claim 2) — `r2_integrals.py`
Own integrator: trapezoid rule in (ln s, ln t), geometric convergence (step test 4.405380194682 at
h = 0.25 and 0.125). I also rederived the proper-time form (eq. A) from the integrand; it is correct.
- Six values of the author's table reproduced to 1e-9 or better.
- The finite part needs no extrapolation. `Delta A = A(n,w) - A_DR(n)` converges for -2 < n < 2 including
  n = 0 and n > 0, vanishes pointwise at n = 0, and
  `dDeltaA/dn|_0 = F(w) = int s(s+t)^-3 e^{-st/(s+t)} [-ln((s+tau)/(s+t)) + e^{-2wt} - 1]`.
  So `A = -2/n - gamma_E - ln p^2 + 1 + O(n)` for every omega **exactly**. A 13-point polynomial fit on both
  sides of n = 0 gives intercept < 2e-6 and slope equal to F(w) to 5 digits for w/p^2 = 0.05, 0.3, 1, 5, 50.
- O(n) coefficient (total dA/dn at 0): -0.636, -0.883, -1.293 at w/p^2 = 0.3, 1, 5. MINOR: the author's
  -0.65, -0.91, -1.30 are finite-difference slopes at n ~ -0.075, off by up to 3%.
- F(w) is non-polynomial: F -> 0 like w ln w for w << p^2, F -> -(1/4) ln(w/p^2) + const for w >> p^2
  (fitted slope -0.25003).

### A4 CONFIRMED. Integrated Ward identity (claim 3) — `r2`
L1/A - 1 at ten (n, w) points, including four not in the author's table (n down to -1.5, w from 0.05 to 700):
|.| <= 4e-16. But see B1: this tests the bookkeeping of eq. (L1), not physics.

### A5 CONFIRMED. Sterile partner gives (5+xi)/6
I rederived the BMHV remainder from scratch: with vertex `gammabar^mu P_R`, `Lambda + dSigma/dp` is the
insertion of `gammabar^mu P_L` on the internal line, which keeps only `qhat gammabar^mu qhat`; Feynman part
`-n int t (s+t)^(-3-n/2) E`, gauge part `(1-xi)(n/2) int s t (s+t)^(-4-n/2) E` (a further term
`~ n p^2 int s t^3 (s+t)^(-5-n/2) E` is O(n)). Both have closed forms at every n:
`-n Gamma(-n/2) B(1+n/2, 2+n/2)` and `(n/2) Gamma(-n/2) B(2+n/2, 2+n/2)`, giving 1.16645, 1.07688,
1.03697 and -0.18746, -0.17639, -0.17136 at n = -0.2, -0.1, -0.05 (the author's numbers) and exactly 1 and
-1/6 at n = 0. MINOR: the "extrapolated 0.99989, 0.16665" should be replaced by the closed forms.
The coefficient matches 2109.11042 (`src`, lines 1497 and 1555).

### A6 MINOR. Which author checks test and which restate
- Test: `g1` item 2 (sign and weight n of the transverse term); `g2` (a) integrator, (b) eq. (L1) against
  eq. (A), (c) finite part, (e); `g3`.
- Restate: `g1` item 3 Ward identity (finite difference of the same solver; `G i gamma G = -dG/dq` is an
  identity), item 4 (a commutator), the chirality check (selection rule, A2); `g2` (d) (closed form exists).
- `g1` item 1 is the coherent-state identity; correct, and a genuine check only of the level bookkeeping.

### A7 MINOR. General xi
The gauge part A_xi converges only for n > 0 (large-s, i.e. infrared, region) and the Feynman part only for
n < 0. There is no common strip; "total pole -2 xi/n" is the usual UV/IR identification through a scaleless
integral, which I checked still applies with the defect (the dropped terms contain no omega). Acceptable,
but it should be said.

---

## Part B. Interpretation

### B1 MAJOR. Claim 5 is a tautology as argued; the content is decoupling, shown for three one-loop objects only

**(a) The Ward identity is trivial, and more trivial than the note admits.**
Take omega -> infinity at fixed n < 0. Then tau -> 0, the transverse-polarization term drops, and
`A -> A_inf = 2 Gamma(-n/2) B(2, 1+n/2) (p^2)^(n/2)`; numerically the approach is `(w/p^2)^(n/2)`
(ratios 0.1585 and 0.3981 per factor 100 in w at n = -0.8 and -0.4, as predicted; `r2` part C). This is a
strictly 4D Weyl line with photon propagator `int d^n khat/(k^2+khat^2) ~ (k^2)^(-1+n/2)`: analytic
regularization of the photon line. The Ward identity holds there too
(`L1_inf = 2 Gamma(-n/2)[B(1,2+n/2) - (n/2)B(2,1+n/2)] = A_inf`, checked) for the textbook reason. Any
regulator acting on the photon line only (Pauli-Villars photon, higher derivatives) evades (5+xi)/6 in an
abelian theory. BMHV has the term because it continues the fermion line; the author's own last sentences of
Sec. 5.5 say half of this ("charging the partner is what restores the identity").

**(b) Decoupling of the tower at one loop: CONFIRMED for Sigma_00, with a non-commuting but local limit.**
The defect-dependent part behaves as `C(n)(w/p^2)^(n/2)` with `C(0) = -1/2`:
- n -> 0 at fixed omega: finite part `1 - gamma_E` (ordinary DR QED), exactly omega-independent (A3);
- omega -> infinity at fixed n < 0, then n -> 0: finite part `3/2 - gamma_E`.
The limits differ by 1/2 times pslash: a local wave-function term. There is no finite nonlocal remnant in
Sigma_00, and omega acts as a renormalization scale. Both orders give the same 4D object up to scheme.
This is the `0^n` structure the author mentions in "weakest points", now explicit.

**(c) Not shown: the photon two-point function of the theory actually proposed.**
The verdict table takes rows 1-2 (photon two- and four-point) from the 4D-gauge-field version and row 3
from the bulk-photon version. These are different theories. In the bulk-photon theory:
- a khat = 0 "external 4D photon" has transverse norm `int d^n xhat = 0`; the physical 4D photon is the bulk
  propagator between points on the defect, `Gamma(1-n/2)(4 pi)^(-n/2)(k^2)^(n/2-1)`;
- the fermion loop is non-diagonal in khat. I derived and checked (`r3`, 1e-12) the transverse trace
  `Tr[E(k) e^{-t1 H} E(k')^dag e^{-t2 H}] = coth^n(wT) e^{-Q}`,
  `Q = [(k^2+k'^2) coth wT - 2 k.k' cosh(w(t1-t2))/sinh wT]/4w`;
- folded with two photon legs, the UV weight is `T^(-n/2)`, not the `T^(-n)` of `Pi(khat=0)` (`r3`, exponents
  0.2500 vs 0.5000 at n = -0.5). The pole of the physical exchange is of the 2/n type; the formula
  `Pi = (e^2 Y^2/24 pi^2)[1/n + ln(p^2/w) - 5/3]` is not the vacuum polarization of this theory;
- in favour of the author: with the external form factors included, the leading small-T weight is exactly
  `T^(-n/2)(S + 1/2w)^(-n/2)` independent of how S = s1+s2 is split (`r3`), which is the S-dependence of a
  bulk-local F^2 counterterm inserted in the tree exchange. So the logarithmic pole is local in the bulk
  sense and the non-polynomial `e^z E_1(z)` factor cancels between loop and counterterm at leading order;
- not covered: the O(T) corrections, which meet the quadratic divergence of the g^{mu nu} terms, and the
  Pi^{mu a}, Pi^{ab} components. Bulk gauge invariance allows defect-localized operators (for instance
  F_{a mu}^2 weighted by the zero-mode density) that look like a mass or a non-log function of k^2/omega to a
  4D observer. Whether they survive n -> 0 is the open question, and it is a one-loop question.

**(d) Tree-level exchange.** `1 - (n/2)e^z E_1(z)` confirmed (`r3`). For k^2 << omega it is the DR logarithm;
for k^2 >> omega a power correction -n omega/k^2. Harmless at one loop.

**(e) Is there an order of limits like M -> infinity for domain walls?** Partly. For open lines omega -> infinity
at fixed n < 0 decouples the tower as a power, `w^(n/2)`. For closed loops omega is the cutoff
(`Pi ~ ln omega`), so it cannot be sent to infinity before renormalization. One parameter plays both roles;
n -> 0 at fixed omega is the only limit that treats both, and there decoupling is "weight O(n) times pole",
verified to leave local terms in exactly two places (-1 in L1, -1/2 in A).

### B2 MINOR/MAJOR. The 4D photon and its coupling
- `e_4^2 = e^2 (w/2 pi)^(n/2)` is fine at one loop: the analogue of mu^(2 eps). CONFIRMED.
- 4D gauge invariance (xhat-independent alpha) is a subgroup of the exact bulk invariance and is intact in the
  gamma5-even sector. Between on-shell zero modes only Pi^{mu nu} enters (the zero mode has no transverse
  current), but `k_mu Pi^{mu nu} = -khat_a Pi^{a nu}` is not zero at khat != 0, so 4D transversality of the
  effective two-point function is not automatic: see B1(c).
- MAJOR at two loops: the profile renormalizes with a charge-dependent delta omega. With species-dependent
  omega_i the exchange carries `(1/w_i + 1/w_j)^(-n/2)`, whose O(n) part does not factorize into a product of
  charges. Against a 1/n pole this is a finite, non-universal coupling unless the counterterm structure
  removes it. Untested.

### B3 MAJOR. The phase
- **The stated reason fails here.** "The regulator never breaks the gauge symmetry" is an integrand-level
  statement. The gamma5-odd loops are not regulated, so the integrand identity does not survive integration:
  the linearly divergent triangle has a routing ambiguity for every n. At integer n the full theory is gauge
  invariant only through epsilon-tensor (Chern-Simons / inflow) terms, and the continuation discards exactly
  those (top forms are excluded by construction).
- **New, small.** With bulk photons the gamma5-odd weight is `Str = e^{-Q}`: n-independent (multiplicative
  over Cartesian directions, `r3`), O(n)-invariant, and not equal to 1 at khat != 0. So "the phase is the
  bare zero-mode loop" holds only for khat = 0 legs; in general it is the zero-mode loop with proper-time
  dependent gaussian form factors (4D polarizations, leading numerator term; the D-numerator and transverse
  polarization terms were not done).
- **One loop, anomaly-free.** Finite, but only with a prescription: sum species before integrating, with
  common routing and common omega. By charge conjugation the gamma5-odd abelian amplitudes have an odd
  number of photons; only the triangle is ambiguous (the pentagon, proportional to sum Y^5, is finite and
  unambiguous). The note should state the prescription instead of "need a prescription".
- **Anomalous theory.** The construction gives no inflow and no warning: the anomaly appears only as the
  ambiguity of an unregulated integral.
- **Higher loops.** Not fatal for the abelian anomaly-free case: triangle subdiagrams cancel at integrand level
  given the prescription, finite odd subdiagrams sit inside photon loops that the d^n khat integration
  regulates. But this is an argument, not a scheme. BMHV regulates the odd sector, computes the anomaly
  unambiguously and has an all-orders renormalization proof (Breitenlohner-Maison, from memory), with
  counterterms known explicitly (2109.11042). Narayanan-Neuberger and Luscher separate modulus from phase
  and then *construct* the phase (overlap phase choice; measure term with locality and integrability
  conditions). Here the modulus is handled and the phase is left as found.

### B4 MAJOR. Novelty
- Kaplan's condition, hep-lat/9206013 (`src`, lines 336-344): a chiral gauge theory results "provided that
  the massive fermion modes which are not bound to the mass defect decouple, and provided that the gauge
  fields can be constrained to propagate along the defect", tied to exact conservation of the gauge
  currents; lines 640-650: the Chern-Simons term and Goldstone-Wilczek current vanish when the anomaly does.
- Narayanan-Neuberger, hep-lat/9307006 (`src`, lines 540-548, 567, 605): infinite Pauli-Villars tower "to all
  orders in perturbation theory", "the extra fermion fields then look like regulators", "the phase of the
  overlap is left undetermined"; they cite Frolov-Slavnov.
- Frolov-Slavnov (from memory; not in `papers/`): gauge-invariant regularization of anomaly-free chiral
  theories by an infinite Pauli-Villars tower for fermion loops plus higher covariant derivatives for the
  gauge lines. By B1(a) the present scheme is this with (i) the tower weights continued to coth^n and
  (ii) the gauge-line regulator replaced by continuing the photon's codimension. That is the precise
  description of what is new: a packaging in which one parameter n does both jobs.
- Grabowska-Kaplan 1511.03649 (`src`, lines 152, 198) and Kaplan-Sen 2412.02024 (abstract): when the gauge
  field is extended into the bulk, the open issues are bulk contributions "which do not look d-dimensional"
  and light bulk modes that violate 4D universality. B1(c) is the same issue here.
- Integer n. At n = 1 the model is 5D QED with a linearly rising wall mass: a 4D Weyl fermion coupled to a 5D
  photon, with `k^2 D_eff = sqrt(pi z) e^z erfc(sqrt z)`, i.e. 0.16, 0.76, 0.995 at z = 0.01, 1, 100 (`r3`):
  not four-dimensional below the scale omega. Gauge invariance holds through Callan-Harvey inflow from
  infinity. No mirror is needed and no Nielsen-Ninomiya-type statement is violated: continuum, non-compact,
  unbounded mass, index of a Callias-type operator. Consistent, but it is not a 4D chiral gauge theory at
  any integer n; only the n -> 0 continuation is, and that exists only in perturbation theory.
- A possible real advantage, untested: for non-abelian groups the gauge self-interactions are regulated by
  ordinary DR in 4+n dimensions, which is simpler than higher covariant derivatives.

### B5 MAJOR. Practicality
The fermion propagator is not translation invariant in xhat (Mehler kernel on every line); general vertices
need `<N'|E|N>` (Laguerre) rather than Poisson; khat is not conserved, so loop integrals over khat are
gaussian with hyperbolic functions of the proper times in place of Symanzik polynomials; there is no
momentum-space representation, no integration by parts, no master integrals; every diagram has two scales
(p^2, omega) from one loop, and O(n) parts are needed at the next order. The one-loop self-energy is already
a two-dimensional numerical integral without closed form. BMHV uses standard massless integrals and a
published list of counterterms. Beyond two loops this is not competitive. The omega -> infinity variant of
B1(a) is practical for open lines but leaves closed loops to the tower.

---

## Part C. Verdict

**Strongest true statement.** For one right-handed Weyl fermion realized as the weight-1 zero mode of the
harmonic hedgehog, with the whole tower charged and the photon free in 4+n dimensions: at one loop, abelian,
gamma5-even, (i) Sigma_00 has the pole and finite part of Feynman-gauge QED in d = 4+n, exactly independent
of omega at O(n^0); (ii) Lambda^mu(p,p) = -dSigma/dp_mu at every n, so no (5+xi)/6 term; (iii) the tower's
net effect on these two functions is local (-1 in L1, -1/2 in A), with omega a renormalization scale;
(iv) omega -> infinity and n -> 0 do not commute but differ by a local term. With a 4D gauge field instead,
the photon two- and four-point functions need no finite counterterm (first report).

**Most tempting false statement.** "Dimensional regularization with a defect is a gauge-invariant
regularization of chiral gauge theories that needs none of the BMHV counterterms, because the bulk is
vector-like and the regulator never breaks the gauge symmetry." False as stated: the three results come from
two different theories, the odd sector is unregulated so the symmetry argument does not reach it, the
fermionic result is what any photon-line regulator gives, and locality of the tower's remnants is unshown
beyond two functions at one loop.

**Single next calculation.** The exchange amplitude between two zero modes with one fermion-loop insertion
in the bulk-photon theory: `Pi^{mu nu}(k; khat, khat')` (all numerator terms), folded with the two bulk
photon legs and the form factors, n -> 0. Pass criteria after a bulk-local delta Z_3: transverse in 4D,
finite part `b[ln(k^2/omega) + const]` with the one-Weyl coefficient, no g^{mu nu} omega term and no function
of k^2/omega, same answer up to a constant in both orders of limits. It is one loop, uses the trace formula
of `r3`, and decides whether rows 1 and 3 of the table hold in one theory. If it fails, the scheme is a
brane-world model with a physical scale. If it passes, the scheme is Frolov-Slavnov with a continued
codimension, and the two-loop Sigma_00 (which contains this object as a subdiagram) is the test of cost
versus BMHV.

## Not checked
Sigma_0J and the profile renormalization; vertex at non-zero momentum transfer; Pi^{mu a}, Pi^{ab};
D-numerator terms of closed loops at khat != 0; anything non-abelian; anything at two loops; non-harmonic
profiles. Frolov-Slavnov and Breitenlohner-Maison are cited from memory.

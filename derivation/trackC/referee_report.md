# Referee report: Track C, "Are the BMHV finite counterterms the Ginsparg-Wilson measure term?"

Submission: `derivation/trackC/trackC.tex`, scripts `calc/trackC/`.
Referee code, written from scratch and not importing the author's engine: `calc/refC/`
(`ref_engine.py`, `ref01_photon.py` ... `ref05_fourphoton.py`). All referee scripts run in under 30 s in total.

## Summary verdict

The arithmetic is right. Every number I recomputed agrees with the author's, including signs.
The interpretation is where the note fails: the "positive result" B' is a restatement of something
that is true by construction and already in the literature (the note does not cite it), "scheme V" is
naive dimensional regularization with a fixed reading point and is not a regularization of the chiral
theory in the gamma5-odd sector, and claim 4 is an analogy with no computed coefficient.
No finding is FATAL for the numbers; two are MAJOR for the claims of novelty and of what was shown.

| headline claim | verdict |
|---|---|
| 1. Benchmark reproduced | CONFIRMED (independently recomputed), with a wording caveat |
| 2. Negative result on Conjecture B | CONFIRMED for the reading the author chose; "identical to BMHV" and "no covariant D_A" are OVERSTATED |
| 3. B' (covariant GW form, R-R diagrams) | identity and numbers CONFIRMED; the physics content is ALREADY KNOWN / true by definition; "covariant scheme" OVERSTATED |
| 4. Measure term = Bardeen-Zumino term | factor 3 CONFIRMED (standard); identification UNVERIFIED (analogy, coefficient not computed) |

---

## CONFIRMED

### C1. Photon two-point function (claim 1 and the two-point line of claim 3)
`calc/refC/ref01_photon.py`: analytic route, no matrix engine. The gamma5-even traces
`tr[gb^mu P_R k gb^nu P_R q] -> 2(kb^mu qb^nu + kb^nu qb^mu - gb^{mu nu} kb.qb)` (B) and the same with
`k.q` in d dimensions (V) are verified with explicit matrices, then integrated with standard d-dimensional
tensor integrals and exact Beta functions, with `phat != 0`. Output, units `i/16pi^2`, per `e^2 Y^2`:

```
B:  A = 2/(3 eps) + 10/9 - 2L/3            (coefficient of pb^mu pb^nu)
    pole of the gb-term beyond A(pb pb - pbar^2 gb):  -phat2/3 ;  finite at phat=0:  -pbar2/3
V:  transverse (B_V + A_V p^2 == 0): True
i(Pi_V - Pi_B) = [ pbar2/3 - phat2/(3 eps) + L phat2/3 - 2 phat2/9 ] gb^(mu nu)
```

Comparison with the TeX of 2109.11042 (`ChiralQEDv2.tex`). The paper does not print the self-energy
itself; what it gives is the breaking and the counterterms:

- eq. (Delfct1L): `\widehat{\Delta}\cdot\Gamma^1 = \frac{\hbar}{16\pi^2}\int [ \frac{e^2 \Tr(\mathcal{Y}_R^2)}{3}( \frac{1}{\epsilon}(\overline{\partial}_\mu c)(\widehat{\partial}^2 \bar{A}^\mu) + (\overline{\partial}_\mu c)(\overline{\partial}^2 \bar{A}^\mu) ) + ...`
- eq. (SingularCT1Loop): `\frac{-\hbar e^2}{16\pi^2\epsilon}( \frac{2\Tr(\mathcal{Y}_R^2)}{3}\overline{S_{AA}} + ... + \frac{\Tr(\mathcal{Y}_R^2)}{3}\int \frac{1}{2}\bar{A}_\mu\widehat{\partial}^2\bar{A}^\mu )`
- eq. (Sfct1L): `\frac{-e^2 \Tr(\mathcal{Y}_R^2)}{6} \bar{A}\cdot(\overline{\partial}^2\bar{A})`

My result matches all three: transverse pole 2/3, evanescent pole `-(1/3) phat^2 gb` (cancelled by the
`\widehat\partial^2` term, vertex `+(1/3 eps) phat^2 gb`), finite non-transverse part `-(1/3) pbar^2 gb`
(cancelled by the (Sfct1L) vertex `+(1/3) pbar^2 gb`), and the 1:1 ratio of evanescent pole to finite
term in (Delfct1L). `LIM(Pi_V - Pi_B) = +(1/3) pbar^2 gb` as claimed.

### C2. Fermion Ward-identity violation (5+xi)/6
`calc/refC/ref02_fermion.py`: different method from the author's `c03` (zero external momentum, photon-mass
IR regulator, no Feynman parameters, different gamma representation). Result for general xi:

```
rho=0:  X^rho - (5+xi)/6 gammabar^rho P_R == 0 : True     coefficient = (xi + 5)/6  (pole-free, lam-independent)
```

with `X = A_Lam(0,0) - e d A_Sig/dp`, normalised so that a counterterm `c i psibar dbarslash P_R psi`
restores the identity iff `X = +c`. This matches eq. (Sfct1L),
`+ \frac{5+\xi}{6} e^2 \sum_j (\mathcal{Y}_R^j)^2 \imath\overline{\psi}_j\overline{\gamma}^\mu\overline{\partial}_\mu \Proj{R}\psi_j`, sign included.

### C3. Four-photon local term
`calc/refC/ref05_fourphoton.py`: `i(Gamma_V - Gamma_B) = (2/3)(gg+gg+gg)` for five index sets, with two
different IR regulators (`1/(l^2-m^2)^4` and `1/((l^2)^2 (l^2-m^2)^2)`), same answer. Equals the vertex of
`\frac{e^4 \Tr(\mathcal{Y}_R^4)}{12}(\bar{A}^2)^2` (8/12 = 2/3).

### C4. Operator identity of claim 3
`calc/refC/ref04_identities.py`, random graded matrices: `P_R(S_V-S_B)P_L = -(1/4) R_V P_R a R_B P_L` holds to
2e-15. It is the resolvent identity `S_V - S_B = -S_V (P_R a P_L) S_B` combined with the definition
`P_R S P_R = (R/2) P_R`. Correct, and two lines long.

### C5. Anomaly coefficients, from the full three-point function
`calc/refC/ref03_triangle.py` computes the complete gamma5-odd triangle (both orientations, nothing reduced by
hand, poles cancel exactly) contracted with the momentum at each of the three legs, in units of
`i eps^{..pq}/16pi^2`:

```
scheme B: mu: 1.3333333   nu: -1.3333333   rho: 1.3333333      (|4/3| at every leg, Bose symmetric)
scheme V: mu: 4.0         nu: 1.7e-13      rho: 2.5e-14        (everything at the projector vertex)
```

4/3 is the textbook consistent anomaly, `(1/96 pi^2) eps F F` gives `(1/12 pi^2) eps p q`. So "covariant = 3 x
consistent" is confirmed, and by a stronger test than the author's (see m3).

### C6. The engine and the rerun
`bmhv_engine.py` is correct: the split integral, the 4-dim and nhat-dim angular averages, and the
`f(h1) + (nhat-1) f(h2)` evanescent index sum are all right, and I reproduce every output number by other
means. `run_all.sh` reruns cleanly (1m37s, all assertions pass). Luscher is quoted accurately:
hep-lat/0006014 eq. (2.15) `\delta_\eta S_eff = -Tr{\delta_\eta D \hat P_- D^{-1} P_+} + i L_\eta`, the
integrability condition with `Tr{\hat P_-[\delta_\eta \hat P_-, \delta_\zeta \hat P_-]}`, and "these vertices
only appear at the one-loop level and only at the fifth and higher orders of the gauge coupling. Moreover they
are proportional to a positive power of the lattice spacing" (that sentence is in Sec. 5.6, not just "Sec. 5").

---

## MAJOR

### M1. B' is true by construction and is already in the literature; the GW language adds a name, not a result
(a) Once any gauge-invariant regularization exists, its difference from BMHV is the symmetry-restoring
counterterm up to invariant terms. The author concedes this in the Verdict section, item 3. What is left is
"the existence of V at one loop, the closed R-R formula, and the absence of a remainder in the gauge sector".
None of the three survives:

- **Scheme V is NDR.** On an open line, anticommuting gamma5 gives
  `gamma^mu P_R kslash gamma^nu P_R = gamma^mu kslash gamma^nu P_R`, so every NDR amplitude is the vector-like
  line times one projector, which is the definition of V. In a closed loop the gamma5-even part is
  `(1/2) tr[...]` in both, and the gamma5-odd part with "one projector at the vertex where the current is
  defined" is the reading-point prescription of Kreimer / Korner-Kreimer-Schilcher. So B' reads
  "S_fct = NDR - BMHV at one loop, up to invariant terms". That is not new.
- **It is stated in a paper sitting in `papers/`.** Jegerlehner, hep-th/0005255 (`axial.tex`), defines
  `\Gamma^\mu \equiv \gamu - \ha \ac{\mu}\gafi = \ha(\gamu - \gafi\gamu\gafi)` (the gamma5-odd part, i.e. the
  note's `D_chi`), identifies the symmetry-breaking term as the evanescent kinetic term (the note's `W`), and
  concludes: "we have to restore the symmetry by imposing the relevant Ward--Takahashi identities and fixing
  appropriate counter terms. But this precisely amounts to including the extra $\ac{\mu}$ terms [...] Which in
  turn is nothing but another way of utilizing the naive anticommuting $\gafi$." This is B'. The note cites
  neither this paper nor NDR.
- **The "counterterm = invariant scheme minus BMHV" identification is the method of 2406.17013**, Sec. 3
  (`Submission.tex`): "We define $S_{ct}^{Fin}$ such that chiral-invariance [...] is also ensured in the limit
  $\Omega = 1$", and "Theories with vector-like gauge symmetries [...] all counterterms containing a covariant
  derivative of $\Omega$ vanish". Charging the sterile partner (scheme V) is the special case in which the
  regulated theory is vector-like. 2205.10381 states the same organising fact: the gauge variation of the
  one-loop effective action is a finite local polynomial "that vanishes when the theory is vector-like". The
  note lists the comparison with 2406.17013 as not done.

(b) **"R-R diagrams" is a relabelling.** `D_V - D_B = P_R a P_L` is the coupling of the partner chirality. A
diagram containing that vertex needs a chirality-preserving (evanescent) propagator `P_R S P_R` or `P_L S P_L`
on each side, and that block is what the note calls `R/2`. "Diagrams with a pair of R's" therefore means
"diagrams in which the partner couples", which is the definition of V minus B. Lemma (ii) is the statement that
`P_L gammabar P_R` vertices only see `P_R S P_L`. No property of a Ginsparg-Wilson relation is used: the note
itself says (Sec. 2) that GW with `R := gamma5{gamma5, D^{-1}}` holds for any invertible D. The constraint that
gives lattice GW its content (R local, field independent) is exactly what the note shows to be absent.

(c) **"No remainder in the gauge sector" carries no information.** There is no gauge-invariant local dimension-4
operator built from four A's without derivatives, so a zero remainder for A^4 is automatic. For A^2 the only
invariant is F^2, and its absence means the transverse finite parts of Pi_V and Pi_B coincide (`A_V - A_B = 0`
in `ref01`), which follows from the trace identity in C1 in one line.

Required: cite Jegerlehner and 2406.17013, state that V is NDR with a reading point, and reduce B' to what it
is, a one-loop numerical confirmation of a known equivalence written in GW notation. Say explicitly that
nothing was derived from the GW relation.

### M2. "Scheme V" is not shown to be a regularization of the chiral theory, and "covariant scheme" overstates it
- V is not defined by an action. `psibar D_V psi` is QED with a Dirac fermion; the chiral theory is obtained by
  the rule "one projector per open line, one projector at the current vertex of each closed loop". That is a
  Feynman-rule prescription with a distinguished vertex, so cyclicity and Bose symmetry are given up.
- My `ref03` shows this at one loop: the V triangle has divergence 4 at the projector leg and 0 at the other
  two, against 4/3 at each leg in BMHV. The V three-point function is not the third derivative of any
  functional. It is harmless at one loop only because the whole gamma5-odd triangle is proportional to
  `Tr Y^3 = 0`. The note says so in one sentence, but the Result paragraph and the table present V as "the
  gauge-covariant Ginsparg-Wilson form".
- "Is it a regularization? One loop: yes [S]" rests on checks that are QED identities. The Ward identity
  "exact including finite parts in V and Vbar for all xi" (`c03`) vanishes at integrand level, because
  `S gamma^rho S = -dS/dp_rho` and the projector is a spectator at the end of the line (`ref02` prints this).
  `Pi_V = Pi_QED/2` transverse is the QED statement. These are not tests of anything chiral.
- The gamma5-even normalisation is right (1/2 of QED for even-point functions, and gamma5-even odd-point
  functions vanish by Furry), so V does agree with the chiral theory in that sector. I found no factor-of-2
  error.
- Beyond one loop nothing is established (the author says so). The known problem is the one the BMHV
  literature gives for rejecting this route; 2303.09120 on reading-point schemes: "makes the mathematical
  consistency of higher orders less transparent and questionable". V also needs `T_L = T_R` for the partner, so
  for theories where BMHV pairs physical left and right fields of different charge it requires doubling the
  field content first.

Required: rename ("vector-like/NDR comparison scheme"), drop "covariant GW form" from the headline, and state
the reading-point dependence with the numbers above.

---

## MINOR

### m1. Lemma (ii): "identical to standard BMHV" holds for one reading of the prescription
The lemma keeps the BMHV vertex/current and replaces the propagator. Then `P_R R P_L = 0` gives the result, to
all orders, including counterterm insertions (1PI fermion functions are `P_L ... P_R`, so no `hat-pslash`
fermion counterterm can arise). I agree with that. But Conjecture B writes a gauged propagator `S_A`, which
can also be read as defining the operator `D_A = S_A^{-1}`. `ref04` tests that reading with
`S_A = odd(S_B[A]) + R_0/2`:

```
d/dA log det:  D_B -> (-4.479-3.611j)    D' = (S_chi[A]+R_0/2)^-1 -> (-7.043-4.491j)
BMHV current Tr(P_L da P_R S_B) = (-4.479-3.611j);  Tr(dD' S' P_L) = (-3.004-1.274j);  Tr(dD' S' P_R) = (-4.039-3.217j)
```

Neither the determinant nor the Luscher-projected current of `D'` reproduces BMHV. Under that reading the
prescription is a different (nonlocal-vertex) theory and "the difference of counterterms is zero" is not
established. The negative conclusion survives through Lemma (no-go), since `D'` is not covariant either, but
the text should say which reading is refuted by which lemma.

### m2. Lemma (no-go): the headline is broader than the lemma
The lemma proves that the specific `R = 2i hat-dslash/d^2` does not commute with `U(xbar)`. The summary says
"no gauge-covariant operator can have the field-independent nonlocal R", and the abstract-level claim is
"no covariant D_A can have a field-independent R". With external fields `A-hat = 0` and `U = U(xbar)`, any R
built from evanescent derivatives alone commutes with all U (`ref04`, last line), e.g. `R = 2/(i hat-dslash)`,
i.e. `S = (i Dbar-slash)^{-1} + (i hat-dslash)^{-1}`. That operator is covariant with a field-independent,
gamma5-even R. It is very likely not a regulator (the gamma5-odd part has no `hat-p` in its denominator), but
the note does not rule it out, and "no analog found" is already flagged as not a theorem. State the lemma for
the specific R only, or close this loophole.

### m3. `c04` does not test the three-point function
It integrates two integrands typed in by hand after a reduction "see note, Sec. 6" that the note does not
contain, and asserts `A_V = 3 A_B` between them. The reduction happens to be right (C5), but the script as
written restates the claim. Same for the "[P,S]" tag on the curvature formula: `c05` (5) checks the algebraic
identity on random matrices, not its perturbative content.

### m4. Scripts that pass by construction
`c01` "Pi_B == Pi_II" and `c02` "B == Vchi" are the algebra of Lemma (ii) again; `c03` V/Vbar Ward identity is
identically zero at integrand level; `c05` identities are each a few lines of algebra. They are not wrong, but
"all assertions pass" should not be counted as independent evidence for claim 3. The checks that carry weight
are the three numbers 1/3, 2/3, (5+xi)/6 and the pole terms.

### m5. "Reproduced term by term against 2109.11042"
The paper prints neither `Pi` nor `Sigma` nor `Lambda`. The comparison is against five counterterm/breaking
coefficients. The table entries `10/9 - 2L/3` and `(5 xi+1)/3` have no counterpart in the paper. Reword. In the
four-photon check the B amplitude is 0 and V is nonzero with the chosen IR regulator; the note explains this
correctly, and I confirm regulator independence of the difference (C3).

---

## Claim 4 (measure term): standard lore plus an unverified identification

- Covariant = 3 x consistent for one U(1) in 4D is textbook (Bardeen-Zumino) and is confirmed in C5.
- The identification "analog of L_eta = Bardeen-Zumino term from the curvature of the projector bundle" is not
  computed. The note says "I did not compute this coefficient separately". The three-point part of
  `(1/2) Tr(a_1 S_V a_2 gamma5 R_V)` was never evaluated, so the claim that it is proportional to `Tr Y^3` with
  the Bardeen-Zumino coefficient is a conjecture and should be tagged [C], not [P; S].
- The analogy is weaker than presented. With the trivial `R_V`, `\hat P_R = S_V P_L D_V` is a similarity
  transform of `P_L`. In the basis `v_j = S_V u_j` (with `P_L u_j = u_j`) the Luscher matrix `vbar_k D_V v_j` is
  field independent, so the entire effective action can be moved into the "measure". The split between
  Luscher's first term and the measure term is therefore not canonical here. On the lattice it is fixed by
  requiring the measure current to be local and gauge covariant (Luscher's condition (a)), which is available
  because R is local. The note's own Lemma (no-go) says that structure is missing. `gw_bmhv.tex` Step 2 already
  warns that the trivial-R Jacobian is trivial; Track C does not come back to this.
- What can be said safely: in V the current at the projector vertex is covariant and non-integrable, and a
  local term proportional to `Tr Y^3` relates it to the consistent one. That is the definition of the
  Bardeen-Zumino term. Calling it "the measure term" is a suggestive dictionary entry, as are rows 4 to 6 of the
  table.

---

## What the author must fix

1. Cite Jegerlehner hep-th/0005255 and 2406.17013 Sec. 3, identify scheme V as NDR with a reading point, and
   retitle B' as a known equivalence checked at one loop. Remove the suggestion that it follows from GW.
2. State what the GW language adds. My reading: the names `R` and `W` for the gamma5-even blocks of `S` and
   `D`, and the observation that BMHV is Wilson-like (local W, nonlocal trivial R) and not overlap-like. The
   second point is the one worth keeping, together with the negative result.
3. Report the leg-by-leg anomaly (4, 0, 0 against 4/3, 4/3, 4/3) and drop "covariant scheme" for V in the
   gamma5-odd sector.
4. Either compute the three-point part of the curvature term or downgrade claim 4 to [C].
5. Tighten Lemma (ii) to the reading it proves and Lemma (no-go) to the specific R (m1, m2).
6. Replace `c04` by a test of the full Green function, and separate tautological assertions from tests.
7. Reword "term by term" (m5); correct "Sec. 5" to "Sec. 5.6".

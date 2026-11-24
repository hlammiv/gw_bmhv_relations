# Final referee report: the three revision-stage calculations

Scope: only the material added in revision and not previously refereed.

- (I) Track A, Sec. 6 (`derivation/trackA/trackA.tex`, `calc/trackA/gw_variants.py`)
- (II) Track C, Sec. "New calculation" (`derivation/trackC/trackC.tex`, `calc/trackC/c06_newD_algebra.py`, `c07_newD_oneloop.py`)
- (III) Track B, Sec. "The tower as a recipe for one-loop counterterms" and Prop. on `D'` (`derivation/trackB/trackB.tex`, `calc/trackB/check_tower_counterterms.py`, `check_dprime.py`)

Referee code and outputs: `calc/refF/f1_poles_index.py`, `f2_pi4d_fixed_khat.py`, `f3_hat_integral_anomaly.py`, `f4_tower.py` (each with a `.out`).
All five author scripts were rerun and pass. Nothing in `papers/` was executed.

Notation: `m = |khat|`, `t = m^2`, `rho = lambda = c/(2 mu^2)`, `M1 = m_-` (light), `M2 = m_+` (heavy), `Lam = -Dbar^2`.

## Verdict in one paragraph

No algebraic or numerical error was found in any of the three. Every number I recomputed agrees. What does not survive is the interpretation. The local-R operator of (I)/(II) is not a Ginsparg-Wilson fermion in the sense that gives the lattice relation its content: `D'` is nonlocal with a light pole, has index zero at every `khat != 0`, and in 4D is not a gauge-invariant regulator at fixed `khat` (it has a photon mass term proportional to `1/(rho^2 m^2)`, which I computed and which the author's transversality argument misses). The 4D "qualified positive" is a statement about half of a Pauli-Villars-regulated Dirac determinant, which is gauge invariant for any vector-covariant regulator and says nothing about the chiral gauge theory. The tower recipe of (III) is correct and is the known mu^2-integral / rational-term representation; it has no GW input, as the author says.

| | claim | status |
|---|---|---|
| I | spectrum, `M1 M2 = m^2`, PV form at fixed khat (2D) | CONFIRMED |
| I | `R = 0`: doubled, nonlocal, anomaly lost | CONFIRMED (rerun and algebra read; not rebuilt from scratch) |
| I | `Pi' = Pi_V`, Jacobian `e/pi`, both c, mu independent | CONFIRMED at `q != 0`; fails at `q = 0` (M2) |
| I | "an honest GW relation" | MAJOR: wording not supported (M1, M2) |
| II | spectrum, `w+ w- = 1`, weights `(1, -1/2, -1/2)` | CONFIRMED |
| II | transverse part, `1/(2a) + (1/2)(5/3 - ln p^2 lam^2) + gamma/2` | CONFIRMED numerically |
| II | transversality at `p != 0` "from covariance and vanishing weights" | MAJOR: false at fixed khat (M3) |
| II | "independent of c, mu" | true for the Jacobian only; `Pi'` depends on `c/mu^2` as a scale (m1) |
| II | "no finite non-invariant counterterm": a statement about the chiral theory | MAJOR: it is not (M4) |
| II | Jacobian `-> q(x)` | CONFIRMED at `Q != 0`; integrated density is zero (M2) |
| III | two gauge-sector constants, signs, regulator statements | CONFIRMED |
| III | fermionic `(5+xi)/6` | arithmetic CONFIRMED; not a tower-of-fermions result (M5) |
| III | novelty | MAJOR: this is FDF / R2 (M6) |
| III | `D' = Dhat S Dbar`, `R' = 2 Dhat^{-1}` | CONFIRMED (m5) |

FATAL: none. The authors' own verdicts ("a consistent rewriting, not a new tool"; "qualified positive"; "no GW content") are close to mine. Track C's summary sentence is the one that overreaches.

---

## (I) and (II): the local-R operator

### CONFIRMED C1. Pole structure and mass sum rules

`-S'^2 = Lam/(Lam+m^2)^2 + rho^2 m^2`, so the poles of `D'` are the roots of `Lam + rho^2 m^2 (Lam+m^2)^2`. Solved symbolically in `f1_poles_index.py`:

- `M1^2 M2^2 = m^4` exactly (Track A's `M1 M2 = m^2`, Track C's `w+ w- = 1`).
- `M1^2 + M2^2 = 2 m^2 + 1/(rho^2 m^2)`.
- `M1^2 ~ rho^2 m^6`, `M2^2 ~ 1/(rho^2 m^2)` for small m.

With determinant weights `(+2, -1, -1)` on `(m, M1, M2)` (Track C: `(1, -1/2, -1/2)`):

    sum c_i = 0,        sum c_i M_i^2 = -1/(rho^2 m^2)  != 0.

The second Pauli-Villars condition fails. In 2D only the first is needed, so Track A's "Pauli-Villars regulated at fixed khat" is right. In 4D both are needed. See M3.

Also from the closed form: `|D'_0| -> 1/(rho m)` at large pbar and equally at `pbar = 0`. `D'` approximates `pbar-slash` only in the window `M1^2 << pbar^2 << M2^2`.

### CONFIRMED C2. 4D transverse part and its khat integral

`f2_pi4d_fixed_khat.py` evaluates the 4D loop at fixed m with explicit 8x8 gamma matrices, symmetric integration, five parameter sets:

    B'^{22} - B'^{11} = -(Q^2/12 pi^2) [2P(m^2) - P(M1^2) - P(M2^2)]      to 5e-7 relative.

So the textbook function `P` and the prefactor `e^2 Y^2/12 pi^2` are right. The same script evaluates the two-point function from the Feynman rules of `D'` itself (`2T' - U'`) on finite balls of radius 20 to 160. It agrees with the ghost decomposition to all six digits printed at each radius. The reduction to massive loops is therefore verified at the integrand level in 4D, which the author had only for the determinant in a matrix model.

`f3_hat_integral_anomaly.py` (A), with my own closed form for `P`:

| `p^2`, `lam` | `I - 1/(2a)` extrapolated to `a = 0` | `(5/3 - ln p^2 lam^2)/2 + gamma_E/2` |
|---|---|---|
| 1, 1 | 1.1219403 | 1.1219412 |
| 2.5, 0.3 | 1.8677685 | 1.8677686 |
| 1, 10 | -1.1806435 | -1.1806439 |

### CONFIRMED C3. Jacobian coefficient, recomputed in 2D and 4D

2D (`f3`, part D). I did not reuse Track A's integrand. Operator identity, checked in a matrix model with a non-commuting local weight to 2e-14:

    Tr[alpha g5 R D'] = 2 Tr[alpha g5] - (2/s) Tr alpha g5 [ M2^2/(Lam+M2^2) - M1^2/(Lam+M1^2) ],   s = sqrt(1+4 rho^2 m^4).

Each PV piece by my own 2D quadrature of the mass-term bubble: `K(M)/[Q h(M)] = -1/(2 pi)` to 3e-7 for `M` = 0.05, 0.5, 3, 40. Assembled: `[h(M2) - h(M1)]/s -> 1` at `m -> 0`, `-> 0` at `m -> inf`, for `rho = 1` and `rho = 0.05`. Coefficient `e/pi`, independent of c and mu. Agrees with Track A.

4D (`f3`, part C). `h` from its Feynman-parameter definition agrees with the closed form in `c07` to 1e-12. The khat integral extrapolates to 1.0000005 (`lam = 1`) and 1.0000 (`lam = 0.1`). Agrees with Track C.

### MAJOR M1. `D'` fails the locality criterion that gives a GW relation content

The background note already says a GW relation is empty until `R` is restricted. The restriction has to cover `D` as well. Evidence from inside the project: case (a) has the most local `R` possible, `R = 0`, and is wrong (doubling, anomaly lost). Locality of `R` alone is therefore not the criterion.

On the lattice every consequence of GW that matters uses locality of `D`: locality of the anomaly density `-(a/2) tr g5 D(x,x)`, its topological sum, locality of the currents, and the reconstruction of the measure term. The overlap has both `R` and `D` local. The table at the end of Track C states the comparison correctly.

A short no-go shows why (b) could not have had both. At fixed khat, if `D(pbar)` is a polynomial of degree >= 1, then `S -> 0` at large pbar, so `g5 R = {g5, S} -> 0`, and a polynomial `R` must vanish. A nonzero local `R` forces `D` to be bounded, hence rational with poles. The poles are harmless only if all of them sit at the regulator scale. That is the case for the Pauli-Villars operator `M Dbar/(Dbar + M)` of Track B (one pole at `-M`, range `1/M`). It is not the case for (b): the pole at `M1 ~ rho m^3` has range `1/M1 -> inf` in exactly the region `khat -> 0` that determines the dimensionally regularized value.

So: BMHV has `D` local and `R` nonlocal; (b) has `R` local and `D` nonlocal; neither has both. The only operator in the project with both local in the limit is the mode-by-mode Pauli-Villars operator, which is not new.

Structurally, (b) is the construction `D = D_c (1 + (R/2) D_c)^{-1}` applied to the chirally symmetric nonlocal operator `D_c` of case (a). Adding a local `R` to a chirally symmetric `D_c` does not repair a `D_c` that is nonlocal in the wrong place. I recall this as the content of Chiu and Zenkin, hep-lat/9806019, and Chiu, hep-lat/9809013; neither is in `papers/` and I did not check them. Here `D_c = Dbar + khat^2/Dbar` has its pole on the physical zero modes of `Dbar`, the worst possible place.

Consequence for wording: Track A's "an honest GW relation" and Track C's "a version of the structural claim behind Conjecture B survives" should go. Track A's reason 2 and Track C's limit (3) already concede the fact.

### MAJOR M2. Index zero; the Jacobian density integrates to zero at every khat

From the identity in C3 with `alpha = 1`: on a zero mode of `Dbar` the two PV terms are `1 - 1 = 0`, and nonzero modes cancel in chirality pairs. Hence, exactly, for every background, `m > 0` and `rho`:

    Tr[g5 R D'] = 2 Tr g5.

`f1_poles_index.py` confirms this in a matrix model with `n+ != n-` (`Tr[g5 R D'] = +12, -12, 0` for `Tr g5 = +6, -6, 0`, at three `(m, rho)` each). `D'` has no zero modes for `m != 0`; on `ker Dbar` it equals `1/(i rho m ghat)`. With Track C's `Tr g5 = 0`, the space integral of the Luscher density vanishes identically at every `khat != 0`. If `Tr g5` is kept, the integrand is khat independent and scaleless. Either way the integrated Jacobian is zero.

The local result at `Q != 0` comes from a non-uniform limit (`f3`, part C, `lam = 1`):

| t | `Q^2 = 1` | `1e-4` | `1e-8` | `1e-12` | `1e-16` |
|---|---|---|---|---|---|
| `1e-2` | 0.9988 | 0.786 | 8.3e-4 | 8.3e-8 | 8.3e-12 |
| `1e-4` | 1.0 | 1.0 | 0.9915 | 0.074 | 8.3e-6 |

The crossover is at `Q^2 ~ M1^2 = lam^2 t^3`. The light ghost carries a compensating anomaly of range `1/M1`. This is Track A's earlier `q = 0` counterexample again, now with an operator meaning: there is no index theorem for `D'`. The overlap has one, because its compensating modes sit at `2/a`.

"Correct anomaly from Luscher's Jacobian with a local R" is true as a statement about the density at non-exceptional momenta after the khat integral. It is not the Luscher mechanism. By the author's own Prop. (taut) it is `-<psibar {g5, D'} psi>`, carried by the heavy ghost exactly as for a Pauli-Villars field.

### MAJOR M3. In 4D the fixed-khat two-point function is not transverse

Track C argues transversality at `p != 0` from "pointwise covariance of `D'` at fixed khat and the vanishing sum of weights (4D shift ambiguities are mass independent)". That is false. With `sum c_i = 0` the 4D integral is still only conditionally convergent, and its surface term is proportional to `sum c_i M_i^2`:

    q_nu B_M^{mu nu} = -4 int [f^mu(k) - f^mu(k+q)],  f = k/(k^2+M^2)
    =>  q_nu sum_i c_i B_{M_i}^{mu nu} = -q^mu (sum c_i M_i^2)/(8 pi^2) = + q^mu /(8 pi^2 rho^2 m^2).

`f2`, test (1): the longitudinal component equals `1/(8 pi^2 rho^2 m^2)` to 6e-7 for five `(m, rho, Q)`, independent of `Q`. The direct `D'` Feynman-rule evaluation gives the same number. A control PV pair with `sum c M^2 != 0` reproduces the formula.

So at fixed khat the theory has a photon mass term `~ M2^2`, the usual quadratic divergence of a regulator with one sum rule. After the khat integral it is `(1/Gamma(a)) int dt t^{a-2}`, which has no strip of convergence: divergent at `t -> 0` for `a <= 1`, at `t -> inf` for `a >= 1`. It is zero only by the scaleless rule, and in the strip `0 < a < 1` where the transverse part is evaluated it is a power divergence.

What survives: the violating term is exactly `p` independent, so the author's item (C) (pure powers, no `x^0` term) does cover it, and under the stated convention the integrated `Pi'` is transverse. I also note the conclusion is insensitive to the shape of the 4D cutoff, since any shape gives a tensor times `1/t`.

What does not survive: "pointwise covariance implies transversality", and any description of (b) as a gauge-invariant regulator in 4D. The usual justification for discarding power divergences rests on the properties of a genuine d-dimensional integral. Here the integral is a conditionally convergent 4D integral times an `nhat`-dimensional one, and `D'` is not SO(d) covariant. Whether the convention is consistent beyond one loop is open. This is the 4D difference from Track A, where one sum rule suffices.

### MAJOR M4. The 4D result is about a Dirac modulus, not the chiral gauge theory

`(1/2) Tr ln D'` is one half of a vector-like determinant. It is gauge invariant for any vector-covariant regularization. Standard vector-like BMHV, `(1/2) Tr ln(X + K) = int W(t)`, gives the same transverse two-point function, the same logarithm and constant, the standard pole, and no photon-mass subtlety. The absence of a finite non-invariant counterterm in the two-point function is a property of the definition "modulus := half Dirac". It is not a consequence of `R`, of GW, or of locality.

The benchmark counterterms `-(1/6) A d^2 A` and `(1/12)(A^2)^2` are parity even. They exist in BMHV because the BMHV modulus is not half a Dirac determinant: the evanescent mass mixes a charged `psi_R` with a neutral `psi_L`. Track C's operator avoids them by charging both chiralities.

Everything specific to the chiral theory is untouched: the phase (parity-odd, from three points on, `Tr Y^3`), the measure term and its integrability, and the open-line sector where `(5+xi)/6` lives. There `S' P_L = S_odd P_L + lam K P_L` has a piece growing like khat and the projector `hat-P` is nonlocal, so the power counting is worse than BMHV. The author lists these as not done. The summary sentence "the one-loop gauge two-point function is transverse with the correct Weyl logarithm and no finite counterterm" reads as a statement about a Weyl fermion and should say "half a Dirac determinant".

One more obstruction, already in the Track A referee report: under the chiral gauge group (`g` on `psi_R` only) the even blocks of `S` transform as `P+ S P+ -> g P+ S P+`, so no nonzero field-independent even part is covariant. The (b) construction exists only in the vector embedding with a Luscher projector, which is the unfinished part.

### Resolution of the apparent Track A / Track C conflict

There is no conflict. The (b) construction is a linear map on whatever fixed-khat action `W(M)` it is fed:

    W'(m) = 2 W(m) - W(M1) - W(M2),    khat integral  ->  W(0+) with a PV subtraction.

- Track A, "chiral model unchanged, a = 0": `Dbar` contains the chiral coupling `gbar P+`. `W` is the BMHV chiral action, and the map returns BMHV: non-invariant modulus, counterterm `(e^2/8 pi) A^2` still required.
- Track C, "no finite non-invariant counterterm": `Dbar` is vector-like and the chirality is supposed to come from Luscher projectors outside. `W` is the vector action, the map returns the vector result, and the factor 1/2 is put in by hand.
- Track A has this second reading too: `K = (1/2)(delta - i eps) Pi_V`, symmetric part `(1/2) Pi_V`, which is `a = 1`. Track A says of it "any scheme with a gauge-invariant modulus gives a = 1" and "the value of a is an assignment". That is Track C's 4D statement in 2D.

So both tracks say: `R` never generates or removes a counterterm; the choice of where the chiral projector sits does. In 2D the unresolved part (the eps term) is visible at second order. In 4D it is pushed to third order and to the fermion sector, which Track C did not compute. Track C's limit (7) ("I did not reconcile the two") can be replaced by this.

The remark that the khat integral is a "spectator" in 2D but "supplies the regulator" in 4D is also reconciled. In both, the regulator is the heavy ghost `M2 = 1/(rho m)`. In 2D `g(0+)` is finite. In 4D it is `(1/2) ln M2^2`, and the khat measure only converts that logarithm into `1/(2a)`.

### MINOR m1. c and mu dependence

`[lam] = mass^-2`, so `ln(p^2 lam^2)` is dimensionless only with the measure scale: `ln(p^2 lam^2 mu_DR^2)`. `Pi'` depends on `c/mu^2` through an effective scale `1/(lam mu_DR)`. Check (`f3`): `lam = 1 -> 10` shifts the finite part by -2.3025838, and `-ln 10 = -2.3025851`. This is ordinary scheme dependence, a transverse local term, and it is harmless. But "independent of c and mu" holds for the Jacobian and for the 2D `Pi'` only. The boxed 4D formula should show the scale.

### MINOR m2. The "flipped pole"

`1/(2a)` at `a -> 0+` and the usual `1/(2 eps)` at `eps -> 0+` are both `+inf`. The physical sign of the divergence is the usual one; it is `(1/2) ln M2^2`. What is flipped is the residue as a function of d, because the pole comes from the `khat -> 0` end of the khat integral. It is not a positivity violation. It does mean dimensional continuation is not what regulates, and that this pole and the poles of ordinary photon loops (convergent for `d < 4`) sit on opposite sides. Whether minimal subtraction of subdivergences then works at two loops is open.

### MINOR m3. Positivity at fixed khat

For `M1^2 << p^2 << t` the fermion has decoupled and the light ghost has not. `f3`: at `t = 1e-3`, `lam = 1`, `dF/d ln p^2 = +0.497` and `+0.498` at `p^2 = 1e-6` and `1e-5`, against `-1/2` for a Weyl fermion. The spectral density has the wrong sign in that window. The window closes as `t -> 0`, so the one-loop result at fixed external `p` is unaffected. Inside a higher loop `p` is integrated through it. Same remark in 2D.

### MINOR m4. Track A, case (a)

"`W'_a = 2 W_BMHV` in DR" uses `int d^n khat (khat-independent, UV-divergent 2D determinant) = 0`, a product of zero and infinity. The author lists it as weak point 7. The honest statement is the one already in the text: the answer depends on a regulator the construction does not supply.

---

## (III) Track B: the tower recipe

### CONFIRMED C4. The two gauge-sector constants and their signs

`f4_tower.py` does this a different way from the author.

Quartic term. For constant `A` the mode determinant is exact (checked against explicit 4x4 matrices to 4e-16):

    det(i kslash + m + i aslash P_R) = m^4 + 2 m^2 k.(k+a) + k^2 (k+a)^2,     vector: (m^2 + (k+a)^2)^2.

Expanding to `a^4` with 4D symmetric integration, in units `(a^2)^2/16 pi^2`: chiral loop 0, vector loop 1/6, `Delta_4 = chiral - vector/2 = -1/12`. With an IR scale: `Delta_4(m) = -m^2 (m^2 + 2 mu^2)/(12 (m^2+mu^2)^2)`, from 0 to -1/12. Hence `W_noninv = +1/12` and `S_fct = +(e^4 Y^4/12)(Abar^2)^2/16 pi^2` in Minkowski space. Agrees with eq. (Sfct1L).

Two-point term. `m^2 B0 - m^2 C_reg + m^2 ln m^2 -> -p^2/6`, with a sharp cutoff and with a fixed-mass PV regulator (`-0.2166639` at `m^2 = 1e4`, against `-0.2166667`). I redid the Euclidean to Minkowski continuation by hand: `S_fct = -(e^2 Y^2/6) Abar . dbar^2 Abar /16 pi^2`. Agrees.

Regulator statements. The tied-cutoff counterexample `-lambda^2 (lambda+3)/(6 (lambda+1)^3)` is reproduced symbolically.

### MAJOR M5. `(5+xi)/6` is reproduced, but not by a tower of fermions

Arithmetic and gamma algebra are right. Three qualifications.

1. It needs the photon mass. With fermion and photon both of mass m the constants are 1/2 and 1/3, giving `(5+xi)/6`. With a massless photon, which is what "each hat-momentum mode is a 4D fermion with a gauge-breaking mass" describes, they are 1 and 1, giving `(3+xi)/2` (`f4`, item 5). Giving the photon the mass is legitimate: it is the exact split `int d^d k = int d^nhat khat int d^4 kbar` with 4D external momenta. But then the statement is the definition of the measure, not a property of the fermion tower. The author says "That is FDF, not a PV regulator of the fermion"; the summary item and the boxed recipe should carry that restriction.
2. It is a Ward-identity defect at zero momentum, not a computation of the self-energy and vertex in the massive 4D theory. The fixed-m integrals are m independent at zero momentum, so they need an IR scale.
3. Sign. The author takes it from Track C. It can be derived in two lines: with `Gamma_2 = i pslash - int V S V D`, the vertex minus the momentum derivative of the two-point function is `+e^2 (5+xi)/(6 . 16 pi^2)` in units of the tree vertex. Raising the kinetic coefficient to match gives `+ (5+xi)/6 e^2 psibar i dbar-slash P_R psi` in Minkowski space, the benchmark sign. I did this by hand and did not script it. It assumes the benchmark's choice of correcting the kinetic term and not the vertex.

So: derived in magnitude and xi dependence, sign derivable. The underlying d-dimensional number was already confirmed in the earlier Track C report. What is new here is only the fixed-m rewriting.

### MAJOR M6. Novelty: this is FDF / mu^2 integrals / rational terms

The constants are the standard mu^2 integrals: bubble `[mu^2] -> -s/6`, triangle `[mu^2] -> -1/2`, box `[mu^4] -> -1/6`. `papers/1705.01827_Gnendiger/src/02_fdf.tex` (text after eq. (kSqFDF), eq. (intdprop), citing Bern-Morgan) states that powers of mu^2 in the numerator generate the rational terms. The breaking `Delta` is an evanescent numerator insertion, so its one-loop matrix elements are rational terms of R2 type. The recipe is "one-loop BMHV breaking = R2-type rational terms of the evanescent numerator". `papers/1803.09764_Bruque` makes the adjacent point from the other side: fixed-dimension methods with a mu^2 scale break the same Ward identities through the same extra integrals. The author's label "known, a shortcut, no GW input" is accurate. It should also be in the abstract-level summary. I did not search for a paper that states the BMHV counterterms of 2109.11042 in this form.

### MINOR m6. "Heavy-mode non-decoupling" is a regulator-dependent attribution

`f4`, item 2. Applied to `Delta`, the `+1/12` is the large-m constant, as the author says. Applied to the whole chiral loop with the same 4D symmetric integration, `g_c(m) = mu^4/(12 (m^2+mu^2)^2)`: the heavy mode decouples completely and the `+1/12` is the `m -> 0` value, because the 4D vector loop has its own non-invariant constant 1/6. Only `g(0+) - g(inf)` is meaningful. The boxed recipe is right because `W_QED/2` is declared invariant, which is true only after the khat integral. The split is also only conditionally convergent: after the field-dependent shift `k -> k - a/2` the same difference is -5/64. The Feynman-diagram routing is the correct one. The physical gloss should be softened and the recipe stated as "`g(0+)` minus the `m^0` coefficient, at non-exceptional momenta".

### MINOR m5. `D' = Dhat_A S_A Dbar_A`

`check_dprime.py` rerun; all identities hold. Two remarks. `R' = 2 Dhat^{-1}` is ultralocal in `xbar` but nonlocal in `xhat` and singular at `khat -> 0`, and `D'` is nonlocal, so by M1 this is not a GW fermion either; the author's caveat is right. The statement `det D_A ~ 1/det D'` uses "`det Dbar_A` and `det Dhat_A` are scaleless", the same zero-times-infinity as m4.

---

## Overall

Is there any surviving statement that deserves to be called a Ginsparg-Wilson result about BMHV?

**Strongest true statement.**
In a 4D background each `khat` mode of the vector-like BMHV operator is a 4D fermion with a g5-commuting mass `|khat|`. It obeys a GW relation whose `R` is nonlocal and field dependent, and that relation is the tautology every invertible operator satisfies. The associated Pauli-Villars operator `M Dbar/(Dbar + M)` obeys GW with local `R = 2/M` and is quasi-local with range `1/M`. For one-loop amplitudes with 4D external data, 4D-convergent fixed-mode integrals and non-exceptional momenta, BMHV equals "massless minus infinitely heavy mode". Consequently the one-loop BMHV breaking terms and finite symmetry-restoring counterterms are the R2-type rational terms of evanescent numerators. No operator in the family `S' = S_odd[A] + E` with field-independent `E` has both `D'` and `R` local, and none generates or removes a counterterm: with a chiral `Dbar` the family returns BMHV, with a vector `Dbar` it returns half a Dirac determinant.

All of this is Pauli-Villars and FDF content. The GW language adds one useful dictionary entry, already in Track C's table: BMHV is the Wilson-fermion analogue (local `D`, local evanescent breaking, nonlocal `R`), not the overlap analogue. That explains why BMHV needs non-symmetric counterterms and the overlap does not. It is a classification, not a tool.

**Tempting but false.**
"With the ultralocal, field-independent `R = c hat-dslash/mu^2`, BMHV becomes a continuum Ginsparg-Wilson (overlap-like) regularization of the chiral gauge theory: gauge covariant, with the correct anomaly from Luscher's Jacobian, and needing no finite symmetry-restoring counterterms, so those counterterms are the Luscher measure term."

False on each count: `D'` is nonlocal with a massless-limit pole (M1); it has index zero and its Jacobian density integrates to zero (M2); in 4D it is not gauge invariant at fixed khat (M3); the "no counterterm" result is the triviality that half a Dirac determinant is invariant, and no chiral quantity was computed (M4); and with the chiral coupling inside the operator the same construction leaves BMHV, `a = 0` and the counterterm exactly as they were (Track A).

## Requests to the authors

1. Track C: replace the transversality argument by the explicit surface term of M3; state that (b) satisfies one PV sum rule in 4D; show the scale in the boxed formula (m1); change "Weyl" to "half Dirac" in the summary (M4); replace limit (7) by the reconciliation above.
2. Track A and Track C: drop "honest GW relation" and "a version of Conjecture B survives"; add the index statement `Tr[g5 R D'] = 2 Tr g5` and the no-go for polynomial `D` with polynomial `R` (M1, M2).
3. Track B: state the recipe as `g(0+)` minus the `m^0` coefficient at non-exceptional momenta; restrict the fermion-tower language to the two gauge-sector terms; identify the constants with the mu^2 integrals and cite Bern-Morgan and the R2 literature in the summary (M5, M6, m6).
4. Not required, but it is the only computation that would change the verdict on (II): the three-point function and fermion self-energy of the Luscher-projected theory built on (b). I expect it to fail on power counting (`S'` grows like `lam khat`).

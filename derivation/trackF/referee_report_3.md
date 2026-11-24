# Referee report 3 on Track F, Sec. 6: vacuum polarization of the bulk-photon theory

Under review: `derivation/trackF/trackF.tex` Sec. 6 (`sec:vp`) and the revised verdict, with
`calc/trackF/h1_loop_traces.py`, `h2_vacpol_folded.py`. Also part C: the (5+xi)/6 discrepancy raised in
`notes/litcheck_item1.md`. My code and outputs: `calc/refF3/` (`run_all.sh`; every script exits non-zero on
failure). Results of the first two reports were not redone. Papers were read in TeX source only.

Labels: FATAL / MAJOR / MINOR / CONFIRMED.

## Verdict in one paragraph

No FATAL finding. The calculation is correct, and its central proposition is stronger than the author
claims: `d_i = m_i - m_i^ref` is analytic in n on -2 < n < 2 with an integrand that vanishes at n = 0 and
is O(T) at small T, so `d_i = O(n)` is exact; I computed the slopes `d_i'(0)` as convergent integrals and
reproduced the claimed finite part to 1e-7 for omega/k^2 from 0.1 to 30. There is no photon mass and no
function of k^2/omega at O(n^0) after the bulk F^2 subtraction. What the calculation establishes is narrower
than "pass": (1) it is one of the O(e^4) pieces of the zero-mode exchange, and the others (vertex at
khat != 0, Sigma_0J, delta omega) are where a non-local finite term `z e^z E_1(z)` would appear; (2) the limit
omega -> infinity does not exist, so the second referee's criterion "same answer up to a constant in both
orders" is not met and omega is the Pauli-Villars mass of the regulator, not a removable wall height;
(3) the result is the statement "half a Dirac fermion in the gamma5-even sector", which every scheme with
a charged partner gives; 2411.02543 gets the same absence of finite breaking with a four-dimensional
vertex. Part C: our notes misattribute the absence of (5+xi)/6. The correct coefficient is
`(5+xi)/6 (Y_R - Y_L) Y_R^2`; the photon's dimensionality is irrelevant to it.

---

## Part A. Verification

Author's scripts rerun (outputs written to `calc/refF3/author_h1_rerun.out`, `author_h2_rerun.out`, not
into the author's directory): both exit 0, h2 output identical to the stored `.out`.

Which of the author's checks test claims:

| check | status |
|---|---|
| h1: T0, Str, T1 against explicit matrices | real test of the closed forms; but the heat kernel uses `H = 2w(N_B+N_F)` put in by hand as a diagonal, so `H = DD^2` is assumed in that step |
| h1: `khat.U1`, `khat.U2` | restates the commutator `khat.c E = -i[DD,E]` plus cyclicity; a bookkeeping check of T1's definition, not physics |
| h1: full constrained spinor trace | real test of the reduction to T0, T1, Str (factor 1/2, signs) |
| h2 part 1 (xi) | real test of the algebra, limited to 1e-7 by a finite difference |
| h2 part 2 (limits) | real tests |
| h2 part 3 (`d_i = O(n)`) | the test. Pass criterion is agreement of two one-sided linear extrapolations to 3e-3; adequate to show `d_i(0) = 0`, not to quote slopes (A4) |
| h2 part 4 | consistency of the subtraction |
| h2 part 5 (omega -> infinity) | 3% tolerance hides a quadrature error (A6); conclusion stands |

### A1 CONFIRMED. T0, Str and the new T1 (claim: closed forms of Sec. 6.1)
`r1_T1_grid.py`: independent of the author's Fock/Jordan-Wigner code. Real-space periodic grid, Fourier
derivative, gamma-matrix representation of the 2n Clifford generators, heat kernels from a dense
eigendecomposition of `DD` itself. Generic `khat != khat'` (two pairs per n, oblique at n = 2), four
`(t1,t2)` pairs.

| n | T0 | Str | T1 |
|---|---|---|---|
| 1 | 4e-15 | 2e-15 | 2e-14 |
| 2 | 9e-11 | 1e-10 | 1.5e-9 |

Level multiplicities of `DD^2/2w` come out as 1,2,2,2,2 (n = 1) and 1,4,8,12,16 (n = 2).
Technical point worth recording: any finite hermitian matrix odd under the grading has index zero, so a
discretized `DD` carries a spurious wrong-chirality null vector per direction, and for n = 2 a whole
spurious tower (155 states below `lam^2 = 80` on a 40^2 grid; without removing them T0 and T1 are off at
the 1e-2 level). They are removed by an exact projector that commutes with `DD`
(`P_a = 1 - |z_spur><z_spur|_a (1 + c_a h_a)/2`). The author's code avoids the problem by imposing the
diagonal H. Both routes agree with the closed forms.

### A2 CONFIRMED. xi closed form, including species
`r2a_xi_mp.py`: `n xi = <T1/T0> + d ln W/dT` with the unreduced T1 and Gaussian moments, 40 digits,
40 random points with `w_a != w_b != w_l`, n in (-3,1): max relative deviation 3e-35.

### A3 CONFIRMED. (a) Bulk Ward identity
`khat.c E = -i[DD,E]` and cyclicity give the two U identities in two lines; `T1` cancels; the remainder
is `d/dT[e^{-Tx(1-x)k^2} T0/T]`. Operator identity, as the author says. `Pi^{mu nu}` alone is not
4D-transverse: the folded bare amplitude has `m1 + k^2 m2 != 0` at O(n) (`r2b` C: +0.0023 at n = -0.01,
w = 1 after subtraction) and at O(n^0) before subtraction (A7).

### A4 CONFIRMED, with MINOR corrections. (b), (c): `d_i = O(n)`, finite part, no mass term
`fold.py`, `r2b_folded.py` (own derivation of W, tau, stable small-T forms; trapezoid in ln s1, ln s2,
ln T, tanh-sinh in x).

1. Exact slopes. `d_i'(0)` is the integral of the n-derivative of the integrand at n = 0,
   `(xi - xi_ref) - 2x(1-x) ln(W/W_ref)/n` and `2x(1-x) ln(W/W_ref)/n`; both factors are O(T) at
   small T (measured: `(xi-xi_ref)/T -> 0.3392`, `ln(W/W_ref)/(nT) -> -1.3604` at one point), so the
   integrals converge and Prop. `vp` is exact, not numerical. Two-sided data down to |n| = 0.002 and a
   degree-5 fit with free intercept (`r2b` B):

   | omega/k^2 | `d1(0)` fitted | `d1'(0)` exact | author's extrapolations | `d2'(0)` exact | author |
   |---|---|---|---|---|---|
   | 0.3 | +1e-9 | 0.149275 | 0.14912, 0.14910 | -0.093702 | -0.0936 |
   | 1 | +1e-8 | 0.372478 | 0.37156, 0.37138 | -0.175402 | -0.1750 |
   | 5 | +2e-7 | 1.138563 | 1.1317, 1.1297 | -0.571029 | -0.568 |

   MINOR: the author's extrapolated slopes are low by 0.1%, 0.25%, 0.6-0.8%. The two one-sided
   values agree with each other better than either agrees with the truth, because both carry the same
   curvature bias; "agree to 1e-3" is not an error estimate. The author's raw `d_i(n)` agree with
   mine to 6 digits at w = 0.3, 1 and to 2e-4 at w = 5 (Gauss-Laguerre, see A6).
2. Remainder (`r2b` C). With `r1 = (4pi)^{-n} m1 - 2 Dt/(3n)`, `r2 = (4pi)^{-n} m2 + 2 D2/(3n)`
   (the claimed pole term subtracted), cubic extrapolation through n = +-0.01, +-0.02:

   | omega/k^2 | r1(0) | r2(0) | r1 + r2 |
   |---|---|---|---|
   | 0.1 | -1.5884016 | +1.5884016 | -1e-8 |
   | 0.3 | -1.5884016 | +1.5884016 | -9e-9 |
   | 1 | -1.5884017 | +1.5884016 | -5e-9 |
   | 5 | -1.5884016 | +1.5884016 | -2e-9 |
   | 30 | -1.5884016 | +1.5884016 | -1e-8 |

   Claim: `-+(1/3)[5/3 - gamma_E + ln 4pi^2] = -+1.5884017`. So after the bulk subtraction the O(n^0)
   remainder is 4D-transverse, a pure logarithm with coefficient 1 x e^2/24pi^2, constant
   `5/3 - gamma_E + ln 4pi^2`, and independent of omega over a factor 300. A `delta^{mu nu} omega` term
   would be linear growth of r1(0) with omega: absent at the 1e-7 level.
3. Unsubtracted `m_1, m_2` at n = -0.6, -0.3 agree with `ref + d` to 1e-7.

### A5 CONFIRMED. (iii) the dropped boundary term; no hidden photon mass
`r2b` A. The integrand before the integration by parts ("raw", `W[1/T + tau - x(1-x)k^2]`) converges
for n < -2; eq. `m1` ("bp") converges for all n < 0. They agree where both converge:

| n | raw | bp | rel. diff. |
|---|---|---|---|
| -3.0 | -1.931441251 | -1.931441251 | 2e-11 |
| -2.5 | -1.440410222 | -1.440410222 | 2e-11 |

So eq. `m1` is the analytic continuation of a convergent integral from an open interval, which is unique.
"By continuation" is legitimate in exactly the sense of dimensional regularization between d = 2 and
d = 4. Two qualifications:

- At n = -2 the dropped term is finite: `raw - bp = 0.6250001` against
  `(1/4) Dtilde_2(n=-2) = (2/k^6 + 1/(2 omega k^4))/4 = 0.625`. It is `delta^{mu nu}` times the insertion of
  a bulk photon mass in the tree exchange with an omega-independent coefficient. With two bulk dimensions
  that is the familiar Schwinger-model surface term, not a mass of order omega. MINOR: the text's
  "the analogous point is n = -2" should say this; the analogy with the 4D-gauge-field case
  (finite mass ~ omega at n = -1) is weaker than suggested, in the construction's favour.
- For -2 < n < 0 with a proper-time cutoff `T > eps` the dropped term is
  `eps^{-1-n/2} c_1 + eps^{-n/2} c_2 + ...` with no `eps^0` term, so nothing finite is discarded. But
  `c_2` contains `-x(1-x)k^2`: at fixed eps and n -> 0 it leaves a finite non-transverse local term (the
  BMHV-type number, as the first referee found with a 4D cutoff). The definition therefore is: level
  sum at fixed proper time first (absolutely convergent for T > 0, `tanh^{|n|}` and `e^{-Q}`), all
  4D and proper-time integrals next, n -> 0 last. A level-by-level definition, where each level's
  quadratically divergent 4D integral would need its own regulator, is a different object. This is a
  statement about what the regulator is, not an error. MINOR: say so in (b).

### A6 CONFIRMED with MINOR numerical correction. (d)
`r2b` E, `r2c`. At n = -0.5:

| omega/k^2 | m1 | m2 | m1 + m2 | slope of m1 per e-fold |
|---|---|---|---|---|
| 1e2 | -2.132092 | +2.164285 | 0.0322 | -0.2068 |
| 1e4 | -3.343812 | +3.347459 | 0.0036 | -0.2695 |
| 1e6 | -4.601316 | +4.601686 | 0.0004 | -0.27349 |

Claimed slope `-(1/3) Gamma(5/4)^2 = -0.27386`: confirmed to 0.1%, and the limit is 4D-transverse.
The author's values (-2.134703 at 1e2, -3.350790 at 1e4) are off in the third or fourth digit: Gauss-Laguerre
in s cannot resolve `(s + 1/2 omega)^{-n/2}` near s = 0. My values are stable under grid refinement to
6e-7. The constant "not determined" is `m1 = -0.27386 [ln(omega/k^2) + 2.99]` at n = -0.5 (numerical).

### A7 MINOR. The "pole term" is not a pure pole
`r2d`. `(-2/n)[delta Dt - kk D2]` has a finite 4D-non-transverse part,
`(-2/n)(Dt - k^2 D2) -> -(1 - z e^z E_1(z))/k^2`, z = k^2/2 omega (-0.31, -0.54, -0.80, -0.98 at
omega/k^2 = 0.3, 1, 5, 100), and a finite transverse non-polynomial part from
`Dt = k^{-2}(2 omega)^{n/2}[1 - (n/2) e^z E_1(z)]`. These are cancelled by the counterterm only because
the counterterm is inserted with the same `khat` integration, i.e. its evanescent part `khat^2 A_mu^2`
contributes at O(n^0). In BMHV language: the divergent evanescent counterterm `Bbar Box-hat Bbar/eps`
(2411.02543 eq. `Ssct_YLYR_1-Loop`, a symmetry-breaking term there) is here part of a symmetric operator
and contributes finitely because the external `khat` is integrated. "No finite counterterm is needed" is
true in the sense that one symmetric bulk operator does everything; it is not true that the subtraction
is a 4D minimal subtraction. The limit -1 for omega -> infinity is the BMHV-type non-transverse number
reappearing in the bare amplitude. The text should state this.

### A8 CONFIRMED. (e), photon side
`r2b` F: `w_a = 0.5, w_b = 3`, loop `w_l = 1.2` and 7, reference with `S + 1/4w_a + 1/4w_b`:
`d1'(0) = 0.41613, 1.53360` finite, and `d1/n` at n = -+0.01 brackets it (0.4131, 0.4192; 1.5145, 1.5531).
The pole multiplies the a-b tree exchange for any loop profile.

### A9 MINOR. Size of the O(n) remainder
`r2b` D: `d1'(0) = 0.37, 1.71, 4.84, 9.83, 16.63, 25.20` at omega/k^2 = 1, 10, ..., 1e5. Increments per
e-fold grow by 1/3 per e-fold: `d1' ~ (1/6) ln^2(omega/k^2)`, `d2' ~ -(1/6) ln^2`, sum `~ (1/3) ln`. No
power of omega, so no photon mass at O(n) either. But the expansion in n is not uniform at low momentum:
it needs `|n| ln^2(omega/k^2) << 1`.

---

## Part B. Interpretation

### B1 MAJOR. "4D-local effective action": established for one insertion, not for the exchange
(i) The counterterm is acceptable. `delta Z_3 F_MN F^MN` is local and gauge invariant in the 4+n
dimensional theory, and its coefficient is omega-independent. After it, the O(n^0) insertion is
`(e_4^4/24 pi^2)(k^2 delta - kk)/k^4 [-ln(k^2/omega) + const]`, the 4D-local form, with no dependence on
k^2/omega anywhere (A4.2). The tree exchange is `e_4^2 k^{-2}[1 - (n/2) e^z E_1(z)]`, local at n -> 0; its
O(n) term meets the 1/n pole identically in the loop and in the counterterm insertion (A7) and cancels.
So at this order and for this insertion the answer to the question is yes.

(ii) What is missing at the same order. The O(e^4) exchange between two zero modes also contains the
vertex correction at `khat != 0`, external-leg mixing `Sigma_0J` with heavy levels, and the profile
counterterm `delta omega`. Poles there multiply the same O(n) folding factors. Concretely, a pole
`delta omega/omega = c e^2/n` not matched by an identical structure in the vertex leaves
`(c e^2/2) z e^z E_1(z)` times the tree exchange (from `omega d/d omega` of the tree: the `(2 omega)^{n/2}`
goes into `e_4`, the rest is `(n/2) z e^z E_1(z)`). Bulk locality makes the cancellation plausible; it is not
computed. Until it is, "the renormalized theory has a 4D-local effective action for the photon coupled
to the zero mode" is shown for the photon self-energy only. The author's "pass on the photon side only"
is accurate; the plain verdict "consistent one-loop regularization of the gamma5-even sector, as far as
two-point functions and the zero-transfer vertex go" is accurate; the table entry should not be read as
"exchange is local at one loop".

(iii) There is no 4D photon field at n != 0, only the brane-to-brane correlator of a bulk field. The
"effective action for the photon" exists as a statement about zero-mode amplitudes at n -> 0.

(iv) Two loops: the O(n) remainders are `ln^2`-large (A9) and non-polynomial; whether they combine with
poles into local terms plus the RG-required logarithms is untested. Standard for a renormalizable bulk
theory, but the background `omega xhat` and `delta omega` are part of that argument.

### B2 MAJOR (interpretation). omega is not removable
Dimensional analysis leaves one ratio, so omega -> infinity at fixed n is the same as k^2 -> 0 at fixed
omega. For `T >> 1/omega` the loop weight is `(s_1 s_2)^{-n/2}` times the bare zero-mode loop: n does not
regulate a closed zero-mode loop at all. It regulates the photon legs (the second referee's analytic
regularization `(k^2)^{-1+n/2}`), and the tower with weights O(n) regulates the fermion loop at the scale
omega. So:

- At n -> 0, fixed omega, one loop: omega enters only through `ln omega` (A4.2). In that limit it is a
  renormalization scale, as harmless as mu.
- It is nevertheless the mass scale of the regulator fields. The limit omega -> infinity at fixed n is
  "remove the Pauli-Villars fields with nothing else regulating": log divergent, with a defect-localized
  counterterm. The second referee's criterion "same answer up to a constant in both orders of limits"
  is not met; (d) should be recorded as "criterion not met; the limit does not exist", not as a qualified
  pass.
- Compare domain wall: there the wall height (or L_s) goes to infinity at fixed lattice spacing because
  the lattice regulates everything and the heavy modes decouple. Here there is no second regulator. n
  is the continuation parameter of the tower's multiplicities, omega is the tower's mass. The pair
  (n, omega) is one regulator with one meaningful limit. The picture "regularization = n; defect = a
  separate device that can be pushed to infinity" is false for closed loops.
- Unlike mu in dimensional regularization, omega enters the O(n) terms through non-polynomial functions
  (`e^z E_1(z)`, `ln^2`). Whether renormalized amplitudes depend on omega only through the running
  coupling beyond one loop is open.

### B3 MAJOR (interpretation). What goes beyond "vector-like bulk has good Ward identities"
Established, gamma5-even, abelian, one loop: photon self-energy insertion in the zero-mode exchange,
`Sigma_00`, `Lambda(p,p)`. Light spectrum one Weyl fermion (coefficient 1 x e^2/24pi^2, not 2), no
threshold at omega at O(n^0), one symmetric bulk counterterm each. The non-trivial content is that the
tower leaves nothing but local terms in these three functions.

That content is the statement that the gamma5-even part of a Weyl determinant is half the Dirac one.
It is what any scheme gives once the partner carries the same charge: 2411.02543 Sec. 6.1 finds no
finite breaking at one loop for `Y_L = Y_R` even with a four-dimensional vertex (part C). The present
construction is "Y_L = Y_R = Y_LR (ordinary D-dimensional QED) plus a neutral defect that gaps the
partner". The new evidence is therefore evidence that the defect does no harm in the even sector, not
evidence that the low-energy theory is the chiral gauge theory with only local renormalizations.

Open, and the whole chiral problem sits here:
- gamma5-odd sector. Weight `Str = e^{-Q}` is n-independent (CONFIRMED, A1): unregulated. The two-point
  odd part vanishes; the triangle cancels for `sum Y^3 = 0` only with common omega and routing (stated,
  not computed). The even sector says `omega_i` renormalizes with a charge-dependent pole (author's own
  conjecture), so "common omega" is not stable under renormalization; at one loop the difference is O(n),
  beyond that it meets poles.
- No statement exists for an anomalous representation: the bulk is exactly gauge invariant, the odd
  part is unregulated, and where the anomaly goes was not shown (no inflow).
- Fermion side of the exchange (B1 ii), three- and four-photon functions in theory B, two loops,
  non-abelian.

---

## Part C. The (5+xi)/6 discrepancy with 2411.02543

### C1. What Ebert, Kuhler, Stockinger, Weisswange regularize and couple (read in `main.tex`)
- eq. `Lfermion`: one D-dimensional Dirac field per fermion with the full D-dimensional kinetic term
  `psibar i dslash psi` (their Option 1: physical left- and right-handed components paired; no sterile
  partner). Propagator `qslash/q^2` with `q = qbar + qhat`.
- Gauge coupling `gbar^mu (Y_R P_R + Y_L P_L)` to the four-dimensional components `Bbar` only, plus
  optional evanescent couplings `Y_LR, Y_RL` to `Bhat`. The gauge field itself is D-dimensional
  (D-dimensional propagator, R_xi).
- Sec. 6.1, last case: `Y_R = Y_L = Y`, `Y_LR = Y_RL = 0`: "QED, however not treated in the standard way
  but rather by keeping the photon couplings 4-dimensional". The tree-level breaking reduces to
  `-g Y c d-hat_mu(psibar gamma-hat^mu psi)` (eq. `BRST-Breaking-YL=YR`), Feynman rule `g Y qhat-slash` of the
  ghost momentum, so every finite 4D breaking vanishes at one loop. Divergent evanescent breakings
  (`~ qhat^2 qbar^mu` in cB, `~ qhat-slash` in c psibar psi) persist. Higher loops left open by them.
- Their general result, eq. `Sfct_YLYR_1-Loop`: finite counterterm
  `(5+xi)/6 g^3 (Y_R - Y_L) psibar Bbar-slash (Y_R^2 P_R - Y_L^2 P_L) psi`, and gauge-sector terms
  `prop. to Tr (Y_R - Y_L)^2`, `Tr (Y_R - Y_L)^4`. `Y_L = 0` gives `(5+xi)/6 Y_R^3`.

So: D-dimensional photon propagator, four-dimensional vertex, charged partner. The reported reading in
`litcheck_item1.md` is right.

### C2. Calculation (`r3_bmhv_YL.py`)
Vertex `gbar^mu (Y_R P_R + Y_L P_L)`, D-dimensional fermion and photon propagators, external
right-handed fermion with 4D momentum, zero transfer. With an explicit realization of the BMHV algebra
(D = 6, gamma5 anticommuting with gbar, commuting with ghat), 20 random `(Y_R, Y_L, xi, p, k)`:

    Lambda^mu - Y_R(-dSigma/dp_mu) = Y_R^2 (Y_L - Y_R) gbar^a qhat-slash gbar^mu qhat-slash gbar^b D_ab(k)/q^4

at the integrand level (deviation 3e-16), and identically zero for `Y_L = Y_R`. The right-hand side is the
chirality flip R -> L -> R on the internal line with the external photon attached to the partner. Its
integral is n x 1/n: Feynman part `n Gamma(-n/2) B(1+n/2, 2+n/2) -> -1` (one proper-time integral checked
numerically at n = -0.3 to 1e-9), gauge part `(n/4) Gamma(-n/2) B(2+n/2, 2+n/2) -> -1/12`, giving

    Lambda^mu(p,p) + dSigma/dp_mu = (5+xi)/6 (Y_R - Y_L) Y_R^2 gbar^mu P_R,

which is the coefficient of 2411.02543. (For `p-hat != 0` the self-energy also has the divergent
evanescent term `prop. to Y_R Y_L p-hat-slash`, their `(2+xi)/3 Y_R Y_L psibar i d-hat psi`.)

### C3 MAJOR (for the notes). Which statements are wrong or imprecise
1. `referee_report_2.md` lines 13-16 and 99-100, copied into `trackF.tex` Sec. 5.3 and
   `results_summary.md` line 124: "the absence of (5+xi)/6 says 'the fermion line was not dimensionally
   continued', nothing more"; "any photon-line regulator evades (5+xi)/6 ... BMHV has the term because
   it continues the fermion line". The second sentence is true and beside the point; the first is wrong.
   Counterexamples: (a) 2411.02543 with `Y_L = Y_R`: the fermion line is continued, the vertex is
   four-dimensional, and the remainder is zero; (b) theory B itself at fixed omega: the fermion line is
   continued (the flip terms are present and contribute -1 to `L_1`), and the remainder is zero. The
   second referee's omega -> infinity limit, where the line becomes strictly 4D, is one way to see the
   identity, not the reason it holds.
2. `results_summary.md` line 114 ("Photon in 4+n dimensions: fermion Ward identity exact, no (5+xi)/6")
   and the structure of `trackF.tex` Sec. 5 (theory A "does not address" the term, the bulk photon is
   introduced to address it) attribute the absence to the photon propagating in 4+n dimensions.
   Imprecise: the bulk photon is what makes `khat` flow through the fermion line, i.e. what makes the
   question arise; it is not what answers it.
3. Correct in our notes, and in agreement with 2411.02543: `trackF.tex` Sec. 5.5 ("The defect is not what
   restores the identity; charging the partner is") and the "Overall" paragraph of the addendum
   ("counterterms arise because the partner chirality ... is sterile").

**Corrected statement.** The BMHV fermionic remainder is `(5+xi)/6 (Y_R - Y_L) Y_R^2`. It needs two
ingredients together: evanescent loop momentum on the fermion line (so that the propagator contains the
flip `qhat-slash`), and a four-dimensional vertex that assigns the partner a different charge. It vanishes
when the partner has the same four-dimensional charge, whether the photon vertex and polarizations
are four- or D-dimensional. The D-dimensional photon coupling (`Y_LR = Y`, here the `A_a c_a` vertex and
`xhat`-dependent gauge transformations) is not needed for the finite 4D identity; it removes the
divergent evanescent breakings (`prop. to qhat`), i.e. it makes the regularized theory exactly gauge invariant,
which matters for subrenormalization from two loops on and for A7. "Any photon-line regulator evades
(5+xi)/6" should be replaced by "(5+xi)/6 is proportional to the charge mismatch of the partner".

Consequence for the project's claim: "charging the partner removes the BMHV counterterms at one loop"
is 2205.10381 / 2411.02543 Sec. 6.1 with the photon coupling four-dimensional. What Track F adds is only
the defect, i.e. a way to charge the partner without a massless left-handed state, in the even sector.

---

## Part D. Verdict

**Strongest true statement.** For the harmonic hedgehog in n transverse dimensions with the whole tower
charged and the photon free in 4+n dimensions, at one loop, abelian, gamma5-even: the fermion-loop
insertion in the exchange between two zero modes equals [vacuum polarization of one Weyl fermion in
dimensional regularization] x [insertion of bulk `F_MN F^MN` in the tree exchange] plus a remainder that is
exactly O(n) (analytic on -2 < n < 2, slopes computed). After the single bulk counterterm `delta Z_3`,
omega-independent and independent of the loop and external profiles, the O(n^0) result is 4D-transverse,
`(e^2/24pi^2)[-ln(k^2/4pi^2) - gamma_E + 5/3]`, with no photon mass and no function of k^2/omega. Together
with the second report: `Sigma_00` and `Lambda(p,p)` equal Feynman-gauge QED with an exact Ward identity.
omega enters these three functions at O(n^0) only as the renormalization scale.

**Most tempting false statement.** "The construction is a gauge-invariant regularization of the chiral
gauge theory that passes every one-loop test and needs none of the BMHV counterterms; the defect can
be removed (omega -> infinity) like a domain-wall height." False on four counts: omega -> infinity does
not exist for closed loops (omega is the regulator mass); the counterterms are absent because the
partner is charged, which 2411.02543 already has with a 4D vertex and which says nothing about
`Y_L != Y_R`; the tests passed are all in the sector where a Weyl fermion is half a Dirac fermion; the
gamma5-odd sector is unregulated and the fermion side of the same exchange is uncomputed.

**Is anything left worth computing?** Given the practicality verdict (Mehler kernels, no IBP, two scales at
one loop, now `ln^2` remainders), not for use as a scheme. Two items would change the assessment and are
cheap relative to what has been done:
1. The vertex correction at `khat != 0` with `Sigma_0J` and `delta omega`, folded into the same exchange:
   does the term `z e^z E_1(z)` cancel (B1 ii)? This completes the one-loop exchange and decides
   whether "4D-local at one loop" is true of the amplitude or only of the photon self-energy. It is
   the only remaining one-loop even-sector test with a possible negative outcome.
2. Nothing in the even sector beyond that. The even sector cannot distinguish this from vector-like
   QED with a gapped partner. A result of interest would have to be gamma5-odd: the triangle with bulk
   photons and species-dependent `omega_i`, or the fate of the anomaly for `sum Y^3 != 0`. The earlier
   reports judged this not regulated by n; I see no reason to expect otherwise and would not start it
   without an idea for regulating `Str`.

For the write-up the useful, citable product is the explanation, corrected as in C3: BMHV finite
counterterms are proportional to the charge mismatch of the evanescent partner.

## Requested changes to the text
1. (b): state the definition (level sum at fixed proper time, n last) and the n = -2 boundary term (A5).
2. (b), (c): state that the pole term has finite non-transverse and non-polynomial parts cancelled by
   the evanescent part of the counterterm (A7).
3. Prop. `vp`: replace "dominated convergence plus numerics" by the O(T) small-T statement and the exact
   slopes; correct the quoted `d_i/n` limits (A4.1). Drop weakest point 6 accordingly.
4. (d): "limit does not exist; criterion of report 2 not met"; correct the large-omega numbers; give the
   constant (A6). Replace Gauss-Laguerre in s for omega >> k^2.
5. Sec. 5.3 and the results summary: replace the photon-line-regulator sentences by the corrected
   statement of C3 and cite 2411.02543 Sec. 6.1 and 2205.10381.
6. Verdict table, row "photon two-point", column B: add "fermion side of the exchange not computed".

## Not checked
The integrated `Pi^{mu a}`, `Pi^{ab}`; the reduction of the constrained spinor trace beyond the author's
own check (verified here by hand only: `-2e^2{[delta/T - x(1-x)(k^2 delta - 2kk)]T0 + delta T1}`);
non-harmonic profiles; anything at two loops; the gamma5-odd triangle. 2205.10381 was not reopened; its
agreement with 2411.02543 is taken from the latter's text. The species check used two values of the loop
profile. The constant 2.99 in A6 is numerical at n = -0.5 only.

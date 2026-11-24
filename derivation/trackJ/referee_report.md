# Referee report: Track J ("the one-loop BMHV breaking as the Jacobian of a generalized Lüscher symmetry")

Date: 2026-11-17. Under review: `derivation/trackJ/trackJ.tex`, code `calc/trackJ/`.
Referee code and outputs: `calc/refJ/` (`r1_lattice`, `r2_kernels`, `r3_effpot`, `r4_bmhv_link`; reruns in `calc/refJ/rerun/`).
Labels: **FATAL / MAJOR / MINOR / CONFIRMED**.

## Summary

No numerical or algebraic error was found in anything the note computes. Every number I recomputed
agrees. There is no FATAL finding. The two MAJOR findings are about what is claimed, not about numbers:

1. The central identification `Delta_BMHV = [J_m]_{m^0}` is presented as "matched to the literature
   plus a lemma". It is in fact a three-line identity at integrand level,
   `Delta_BMHV = - Int d^{-2 eps}k-hat  J_{|k-hat|}`, which the note never writes down. I supply and
   check it (section B). With it the claim is established under stated conditions, not merely matched.
2. Title, abstract and the phrase "exact deformed gauge symmetry" say more than is true.
   `J_m` itself is divergent and has no `m -> infinity` limit in 4D; only one Laurent coefficient
   equals BMHV. The "generalized GW relation" for gauge transformations is equivalent to covariance
   of `D_A^{-1}` and has no further content. It gives no lattice or nonperturbative handle.

The note's own verdict ("a rewording of Track B; no new number") is correct. It is slightly too modest
on point 1 and slightly too generous in its language on point 2.

---

## A. Verification

### A0. Reruns of the author's scripts — CONFIRMED

All of `j2`–`j7` rerun; outputs are byte-identical to the shipped `.out` files. `j1_kernels.wl` rerun
with wolframscript for d=2 and d=4; the JSON kernel files are identical to the author's.
(`j5_mdependence.py` takes 13 minutes on this machine, not mentioned in the note.)

What the scripts actually test:

| script | tests | does not test |
|---|---|---|
| `j4_lattice` | Prop. 1 and eq. (J) on one 2D U(1) configuration, sterile partner; controls present | charged partner, non-abelian, 4D (done by me, A1) |
| `j1`+`j2` | the `m^0` kernels, eq. (kernels) | anything about BMHV |
| `j3` A1–A4, D, E | `Delta_even = -delta C` with C typed from 2004.14398, 2109.11042, 2411.02543, 2205.10381. Genuine: four independent ratios (A3 is a free fit), charge dependence, general (R,L) | the overall sign (anchored on the abelian terms, as admitted); epsilon terms of (LctA2) |
| `j3` B, C | consistent-anomaly structure, WZ condition | sign of epsilon terms relative to the papers |
| `j5` | `m` dependence, n=1 and one n=3 kinematics | n=2, and the n=2 log divergence for L != 0 (done by me, A2) |
| `j7` | (i) a trivial matrix identity; (ii) four radial integrals with Dirac algebra imported from Track B | the fermionic counterterm itself |

No script computes a BMHV integral. The link to BMHV rests on the comparison with published
counterterms. See B.

### A1. Claim 1: the CKS relation for gauge transformations — CONFIRMED, with one MINOR error

**CKS's equations** (`papers/2309.08542_Clancy/src/main.tex`), quoted:

- definitions: `\CD_\omega = \bar\omega \CD \omega , m_\omega = \bar\omega m \omega` (eq. GW0),
  `\Xw = m^{-1} - m_\omega^{-1}`, `\Qw \equiv (1 - \CD \Xw)` (eq. Qdef);
- anomaly equation: `e^{2i\CA} = \det( \bar\omega \omega \Qw )^{-1}` (eq. anomgen);
- GW equation: `\CD_\omega = \Qw^{-1} \CD` (eq. GW1), and for invertible `\CD`:
  `\omega ( 1/\CD - 1/m ) \bar\omega = ( 1/\CD - 1/m )` (eq. GWgen);
- Pauli–Villars solution: `\CD_PV = m \slashed{D}/(\slashed{D}+m)` (eq. DPVdef), with the remark
  "The operator `\CD_PV` is not fully regulated, but the phase of its determinant is";
- exact symmetry: `\bar\chi \to \bar\chi \Qw \bar\omega , \chi \to \omega\chi` (eq. trans), Jacobian
  `1/\det(\bar\omega\omega\Qw)`.

With `omega = U^{-1}`, `omega-bar = Ubar^{-1}` and the background transformed along with the fermions
(CKS do this for reflections: "Under reflections we assume that background fields are similarly
reflected"), the note's eqs. (gw)–(jac) are these equations. CKS derive them for global symmetries;
the extension to local ones is the note's and is legitimate as algebra.

**Independent check** (`calc/refJ/r1_lattice.py`, own construction: generic twisted boundary
conditions, separate link fields for the two chiralities, any dimension and internal dimension):

| case | GW relation | GW1 form | exact symmetry | Jacobian (finite) | eq. (J) vs finite difference |
|---|---|---|---|---|---|
| 2D U(1), sterile, 8x8 | 1e-15 | 5e-16 | 3e-15 | 6e-14 | 2e-9 |
| 2D U(1), partner charge q_L=3 (q_R=1) | 7e-15 | 1e-15 | 9e-15 | 5e-15 | 4e-7 |
| 2D SU(2) doublet, sterile, 6x6 | 6e-15 | 1e-14 | 3e-14 | 4e-14 | 2e-7 |
| 4D U(1), sterile, 4^4 | 2e-15 | 1e-15 | 3e-15 | 7e-13 | 1e-8 |
| vector-like q_R=q_L (must be trivial) | holds trivially, `J_m = 0`, `dW = 0` | | | | |

Negative controls, all failing at O(1) as they should: no `1/m` subtraction (0.2–0.6); fermion
rotation not matching the link transformation (0.9–1.4); undeformed transformation of the action
(1.0–2.1); Pauli–Villars solution of a Wilson-type (non-covariant) operator (0.83, 0.90).
In all cases the massless lattice determinant is exactly invariant and
`W[A']-W[A] = ln det(D[A']+m) - ln det(D[A]+m)`: the Jacobian is the ghost's variation.

**MINOR (m1): the displayed infinitesimal transformation is wrong in sign and ordering.**
The note prints `delta chibar = -i chibar(alpha_R P_L + alpha_L P_R) + (i/m) chibar alpha_A gamma5 calD_m`
"(up to ordering conventions)". Differentiating the note's own finite transformation
`chibar' = chibar Ubar Q^{-1}` gives

    delta chibar = -i chibar (alpha_R P_L + alpha_L P_R)  -  (i/m) chibar calD_m[A] alpha_A gamma5 .

Numerically (`r1_lattice.out`, lines "delta chibar"): the correct form agrees with the finite
difference to 1e-7 or better; the printed form is off by O(1) (1.3–1.8 relative), and so is the
printed ordering with the sign flipped. The sign matters: the printed form would give
`ln Jac = +J_m`, contradicting the note's own (correct) `ln Jac = -J_m`. Eq. (J) is unaffected.

**CKS's reason for excluding chiral gauge theories, and the sterile partner.** CKS, concluding
section: "The class of theories for which we can derive GW relations contain only those for which a
fermion mass term can be included, and therefore does not include chiral gauge theories, for
example." Their setting (introduction): "(i) the massless theory respects a symmetry G; (ii) a mass
term is possible for regulating the theory; (iii) the mass term necessarily breaks the symmetry G."

The sterile partner satisfies (i)–(iii) with G the gauge group. It does not change the continuum
target theory: the partner is free and decoupled, exactly as BMHV's inert opposite-chirality
component. But it is not an evasion of CKS's exclusion, for three reasons.

- G is to be gauged. Its breaking by the regulator is then not a 't Hooft anomaly to be reproduced
  but a gauge non-invariance to be removed. The Jacobian is non-zero even for anomaly-free content,
  and its parity-even part is non-topological and must be cancelled by a non-invariant local
  counterterm.
- `D_A` with chiral coupling is not anti-hermitian, so CKS's `h` is not hermitian and `V` is not
  unitary. Their eigenvalue-circle, eta-invariant and index statements do not carry over; only the
  algebra (GWgen), (GW1), (anomgen), (trans) does.
- CKS's own caveat applies with more force: only the parity-odd part (the phase) of the variation is
  finite. The parity-even part diverges (A2).

The note says this in its "Differences" paragraph ("CKS's remark ... stands"). Agreed.

### A2. Claims 2 and 3, abelian coefficients — CONFIRMED

Own large-mass expansion (`calc/refJ/r2_kernels.py`: numpy only, a third gamma representation,
geometric-series expansion of `S(k+P)`, dense polynomial arithmetic, closed-form radial integrals;
divergent pieces with a sharp cutoff). Random external momenta, two masses (m = 1, 2.7), units 1/16pi^2.

| quantity (note's label) | note | referee | deviation |
|---|---|---|---|
| `K^R_mu`, order p^3 (eq. (kernels), line 1) | `(i/3) p^2 p_mu` | same, m-independent | 2e-15 |
| `K^L = -K^R` | implied | same | 1e-15 |
| `K^R_mu`, order p^1 (display after "Example, n=1") | `-2i p_mu m^2 (ln(Lam^2/m^2) - 1)` | same, Lam = 1e3 and 1e5 | 1e-11 |
| `K^R_mu`, order p^5 | `-2i p_mu p^4/(60 m^2)` | same | 4e-15 |
| `K^RRR`, order p^1 (eq. (kernels), line 3) | `(i/3) q_s[d d - d d + d d] - (i/3) eps q` | same | 2e-16 |
| `K^RRRR` | 0 | 0 | exact |
| abelian contraction, n=3 | `(i/3)(q.A)A^2` | same | 6e-17 |
| charged partner, n=3, Bose-symmetrised | `(Y_R-Y_L)^3` times the sterile result | same, four charge pairs | 5e-14 |
| charged partner, n=2, Bose-symmetrised | even part cancels; odd part `∝ Y_R^2+Y_RY_L+Y_L^2` | same | 1e-14 |

Position space: `Delta^(1) = -(1/3) Int alpha d^2 d.A = -delta[(1/6) Int A d^2 A]`,
`Delta^(3) = +(1/3) Int alpha d.(A A^2) = -delta[-(1/12) Int (A^2)^2]`. So
`C_E = (1/16pi^2) Int [(1/6) A d^2 A - (1/12)(A^2)^2]` and `S_fct = -C_E`, which are the gauge terms
of 2109.11042 eq. (Sfct1L): `-e^2 Tr(Y_R^2)/6  Abar.(dbar^2 Abar)` and `+e^4 Tr(Y_R^4)/12 (Abar^2)^2`
(read in the TeX). With a charged partner, `(Y_R-Y_L)^2` and `(Y_R-Y_L)^4`, as in 2411.02543
eq. (Sfct_YLYR_1-Loop) (read in the TeX).

**Second, non-diagrammatic route** (`calc/refJ/r3_effpot.py`). For a constant abelian field the spin
determinant is `det(D_A+m)(k) = m^4 + 2m^2 k.(k+A) + k^2(k+A)^2` (verified with explicit matrices).
Two-dimensional quadrature of
`W_PV/Vol = Int_k { ln[m^4 + 2m^2 k.(k+A) + k^2(k+A)^2] - ln k^2 - ln(k+A)^2 }` and a fit in `A^2`:

    16 pi^2 W_PV/Vol = -m^2 (ln(Lam^2/m^2) - 0.50000) A^2 + 0.083333 (A^2)^2 + 0.00000 A^6 ,   Lam = 50 ... 3200.

The quartic coefficient is 1/12 to six digits, stable over a factor 64 in the cutoff. This is `-C_E`,
as it must be for a field with F = 0. The quadratic term is the log-divergent `m^2` photon mass.

**Claim 2 — CONFIRMED.** `J_m` is log divergent in 4D, the divergence multiplying
`m^2 x delta_alpha Int tr A^2`. I also did the piece the note lists as unexamined (weak point 4):
for `L != 0` the n=2 kernels `K^RL`, `K^LR` at order p^0 are `±2i m^2 (ln(Lam^2/m^2) - 1) delta_{mu nu}`,
`K^RR = K^LL = 0` at that order. Together with n=1 this is exactly
`delta_alpha [ -m^2 (ln(Lam^2/m^2) - 1) (1/16pi^2) Int tr (R-L)^2 ]`. In 2D the n=1 integral converges
by power counting, and I rederived by hand `K^R_mu = (1/4pi)(-i p_mu - eps_{mu nu} p_nu)`.

**MINOR (m2).** The constant next to the logarithm is not universal: `-1` with the kernel routing,
`-1/2` in the constant-field determinant with the cutoff on the common integrand. The note says the
regulator dependence is confined to the `m^2` term; the underbrace in the n=1 display should say that
the `-1` is one such choice.

**MINOR (m3), same script.** With a sharp momentum cutoff the 1/12 sits entirely in the massless
loop (`Int_{|k|<Lam}[ln(k+A)^2 - ln k^2] = 2pi^2(Lam^2A^2/4 - A^4/24)`, a surface term), and the
massive loop alone has no quartic term (fit: 0.000000 at Lam = 50). So eq. (J) is the variation of
`g(0) - g(m)`, not of the ghost determinant alone, unless the regulator makes the massless loop
invariant. The note states this in Sec. 5 ("the attribution ... is regulator dependent"), but the
abstract and Sec. 3 say flatly "the Jacobian is the gauge variation of the ghost determinant". Add
"in a regulator, such as the lattice, in which the massless loop is invariant".

### A3. Consistent anomaly and the factor 3 — CONFIRMED

- Referee: `K^RR` odd part `-(2i/3) eps_{mu nu rho sigma} p1_rho p2_sigma`, i.e.
  `Delta_odd = -(i/24pi^2) Int alpha eps d_mu A_nu d_rho A_sigma = -(i/96pi^2) Int alpha eps F F`.
  The covariant anomaly of one Weyl fermion is `(1/32pi^2) eps F F`. Ratio 1/3.
- Source in `papers/`: 2205.10381 eq. (anomalyFerm2), `a_2^eps ∝ V_{mu nu}V_{alpha beta} + (1/3) A_{mu nu}A_{alpha beta} + ...`
  (Bardeen's 1 : 1/3). For R-only coupling (`V = A = R/2`, `T_A = T_R/2`) this gives
  `(1/2)(1 + 1/3) eps dR dR/16pi^2 = (1/24pi^2) eps tr[T dR dR]`. Same magnitude.
- 2004.14398 eq. (BIMSp1_BonDeGG): `(g^2/16pi^2)(d_R^{abc}/3) g eps c_a dG^b dG^c` with
  `d_R^{abc} = Tr[T^a{T^b,T^c}]`, i.e. `1/(24pi^2)` per symmetrised trace. Same magnitude.
- 2D: Narayanan–Neuberger hep-lat/9307006, Sec. 3: consistent normalisation `1/4pi`, and "In the
  covariant case the factor of 1/4pi would be replaced by 1/2pi". Agrees with the note's 2D statement.
- Signs of epsilon terms relative to the papers: not established by the note (admitted) and not by me.

I also compared the abelian content of 2205.10381 eqs. (A21), (A22) with the kernels by hand, which
the note lists as not done (weak point 2). With `A-cal = A/2`, `T_A = 1/2`:
`-tr[T_A a_2] = -(1/3) d^2 d.A + (1/3) d.(A A^2)` in units 1/16pi^2. These are exactly `Delta^(1)` and
`Delta^(3)` above, including the relative sign.

### A4. Non-abelian spot check against 2004.14398 — CONFIRMED

`K^RR = (i/3)[(p1^2-p2^2) delta - 2 p1p1 + 2 p2p2] - (2i/3) eps p1 p2` (referee, 1e-15).
2004.14398, divergent Green function above eq. (BIMSp1_BonDeGG):
`S_2(R) f^{abc}((p1^2-p2^2) g^{mu nu} - 2 p1^mu p1^nu + 2 p2^mu p2^nu) + 2 d_R^{abc} eps^{mu nu rho sigma} p1_rho p2_sigma`.
Same even tensor; odd-to-even ratio 2 in both; the even part is antisymmetric under exchange of the
two legs (hence `f^{abc}`), the odd part symmetric (hence `d_R^{abc}`); normalisation relative to the
two-point function 1:1 (both `S_2/3` after the Bonneau factor). `K^RRR` matches the tensor of
(BIMSp1_BonDeGGG) in the same way.

---

## B. Is `Delta_BMHV = [J_m]_{m^0}` established, or only matched?

**In the note: only matched.** The note computes `[J_m]_{m^0}` and compares with published
counterterms; Sec. 5 appeals to the mode lemma for `W` without connecting the two integrands.

**MAJOR (M1): the connecting step is missing, and it is short.** For 4D external fields and 4D
`alpha`, the BMHV operator at fixed evanescent loop momentum is `D_BMHV = Dbar_A + i khat-slash`.
`khat-slash` commutes with `gamma5` and with `alpha(x-bar)`, so it transforms exactly like the
sterile-partner mass: `Ubar^{-1} khat-slash U^{-1} = khat-slash (1 - i alpha_A gamma5 + ...)`. Hence

    delta_alpha W_BMHV = -i Tr[ alpha_A gamma5 D_BMHV^{-1} (i khat-slash) ] .

With `Gamma = khat-slash/|khat|`, `Gamma^2 = 1`, the matrices `gamma'_mu = -i Gamma gammabar_mu`
are a hermitian 4D Clifford set with the same `gamma5`, and
`(Dbar_A + i mu Gamma)^{-1} i mu Gamma = mu (D'_A + mu)^{-1}`. Therefore, exactly and mode by mode,

    Delta_BMHV = - Int d^{-2 eps}khat  J_{|khat|}[alpha; A] .                                (*)

Checked on finite matrices with an explicit 6D Clifford algebra (`calc/refJ/r4_bmhv_link.py`):
both sides agree to 10 digits for three random `khat` (trace normalisation 2 for the 8x8
representation). Then the lemma `Int d^{-2 eps}khat g(khat^2) = g(0+) - [g]_{s^0}` gives

    Delta_BMHV = [J_m]_{m^0} - J_{0+} .

So the claim is **established**, under these conditions:

1. one closed fermion loop in external fields; no photon inside the loop;
2. external fields, momenta and `alpha` strictly four-dimensional, vertices `gammabar P_R` only
   (otherwise the `partial_hat alpha` term of 2205.10381 eq. (anomalyFerm1) and the divergent
   evanescent counterterm appear);
3. the large-`m` expansion of `J_m` has the form `m^2(a + b ln m^2) + c + O(1/m^2)` with no
   `m^0 ln m^2` term. True here: the order-p^3 coefficient is the same at m = 1 and m = 2.7, and the
   constant-field fit shows no logarithm at order `A^4`. A logarithm at `m^0` would be a `1/eps` pole
   in the breaking, which BMHV does not have for 4D external structures;
4. `J_{0+} = 0`.

**The log-divergent `m^2` piece: handled correctly, but by assertion.** Here the inner 4D integral
diverges, so (*) involves an exchange of the cutoff limit with the `khat` integration. I checked the
one integral that matters in closed form (`r4_bmhv_link.py`):
`16pi^2 Int d^dk khat^2/(k^2+Delta)^2 -> +Delta` directly in d dimensions, and the lemma applied to
`g(s) = s(ln(Lam^2/(s+Delta)) - 1)` gives `0 - (-Delta) = +Delta`. So for n=1,
`-Int d^{-2 eps}khat J = (i/3) p^2 p_mu = [J_m]_{m^0}`; the `m^2 ln Lam^2`, `m^2 ln m^2` and `m^2`
terms are scaleless and drop. The note's sentence "the scale-free mode measure annihilates it" is
right. The n=2 divergence for `L != 0` has the same structure (A2) and is covered by tests D and E.

**The IR end: correct for the quantity claimed, with a caveat the note omits.** `J_m -> 0` as
`m -> 0` holds at fixed non-zero momentum of `alpha`: n=1 is `m^2 B_0`; for n=3, `j5` shows it with
the gauge fields at zero momentum. It is not uniform in the external momenta: for constant fields
`W_PV` has the `m`-independent quartic term `(1/12)(A^2)^2` for all `m > |A|/2` while `W_PV = 0` at
`m = 0` (`r3_effpot`: the `A^6/m^2` coefficient is zero to five digits). Because `Delta` is a
polynomial extracted at generic momenta this does no harm, but "non-exceptional momenta" in Sec. 5
should be read as a real condition on the order of limits.

**What the single Pauli–Villars mass is not.** `lim_{m->infinity} J_m` does not exist in 4D. The
Pauli–Villars theory with the gauge-breaking mass needs, besides the BMHV counterterm, the divergent
counterterm `m^2 ln(Lam^2/m^2) tr(R-L)^2`, and it leaves the modulus of the determinant and all open
lines unregulated. BMHV corresponds to a Laurent coefficient of the Pauli–Villars Jacobian, not to
the Pauli–Villars regularization.

---

## C. Is "a rewording, nothing new" the right verdict?

### C1. Is the identification stated in the papers folder? — not found

Searched the TeX of 2309.08542, 2205.10381, 2406.17013, 2411.02543, 2303.09120, 2611.00141,
hep-th/0005255, 2004.14398, 2109.11042, hep-th/9905076, hep-th/0209023, 2012.13989 for
Pauli–Villars, Fujikawa, heat kernel, Jacobian, Ginsparg.

- None of the BMHV papers mentions Ginsparg–Wilson, and none of them derives the breaking from a
  Pauli–Villars mass or a Jacobian. 2303.09120 mentions Pauli–Villars only as a scheme that breaks
  gauge invariance. 2205.10381 is the only one with a heat-kernel derivation (C2).
- 2205.10381 states the opposite packaging explicitly: "under a gauge transformation the measure of
  the dimensionally-regularized path integral remains invariant ... Any potential anomaly in local
  field transformations in DR must therefore" come from the action.
- CKS is cited only by lattice papers (2310.17539, 2312.01494, 2409.12220, 2412.02024). CKS
  themselves exclude chiral gauge theories (A1).
- The general remark that Pauli–Villars or DR put the breaking in the Lagrangian while a GW operator
  puts it in the Jacobian is old: Fujikawa hep-th/9811235, "The conventional continuum
  regularization such as the Pauli-Villars regularization or dimensional regularization introduces
  an explicit chiral symmetry breaking into the Lagrangian, and at the same time the regularization
  eliminates the chiral Jacobian factor ... In contrast, the lattice formulation introduces the
  chiral Jacobian factor". That is for the global chiral symmetry.

So the sentence "the one-loop BMHV gauge breaking is the `m^0` part of the CKS Jacobian for the gauge
group, Pauli–Villars solution with an inert partner" is not in the folder. Novelty outside the
folder was not checked.

### C2. Is Track J's formula the derivation of 2205.10381 in other words? — same result and same tool, different regulator; KNOWN

2205.10381 (Sec. on the fermionic anomaly and App. "Heat kernel"): starts from the DR-regularized
`-Tr[alpha_a T_A^a {Dslash, gamma5} Dslash^{-1}]` (eq. anomalyFerm1), where `{Dslash, gamma5}` is
evanescent, expands `Dslash^{-2}` in the d-dimensional heat kernel, and finds that
`-(d-4) Gamma(d/2 - n)` survives only at n = 2 (eq. 4dfermionAnomaly1), giving
`(i/8pi^2) tr[T_A^a gamma5 a_2(x,x)]` (eq. anomalyFerm2). They write: "The following result was first
obtained in Ref. [Balachandran:1981cs] via this same method."

Track J: `i m^2 Tr[alpha_A gamma5 (m^2 - D_A^2)^{-1}]`, 4D heat kernel, weight
`m^2 Int dt t^{n-2} e^{-t m^2} = m^{4-2n} Gamma(n-1)`, only n = 2 at `m^0`. By (*) the two are the
same computation mode by mode: `-(d-4) Gamma(d/2-n)` is `-Int d^{-2 eps}khat` of the Pauli–Villars
weight. The endpoint, the prefactor `T_A`, the validity for any `(T_R, T_L)` and the polynomiality
are all in 2205.10381. The note's assessment (a) "not new" is right.

**MINOR (m4).** The note says 2205.10381 "identify [it] with the Fujikawa-type calculation of
Balachandran, Marmo, Nair and Trahern". The word Fujikawa does not occur in 2205.10381; the paper
says only "via this same method", meaning the heat kernel. That Balachandran et al. is a
Fujikawa-Jacobian calculation is from memory (the paper is not in `papers/`) and should be checked
before it is written anywhere.

### C3. What does the Ginsparg–Wilson framing add?

- **The exact deformed symmetry as an organizing principle: nothing.** `calD_m^{-1} - 1/m = D_A^{-1}`,
  so the "generalized GW relation" is the covariance of the massless propagator. It holds for the
  Pauli–Villars solution of any covariant operator and fails for any non-covariant one (controls in
  `r1`). In CKS's ghost variables the deformed symmetry is the ordinary gauge symmetry of a massless
  fermion with an inert ghost. This is the same emptiness the project found for its step-1 relation.
  Its one real consequence is the note's item (c): Ward identities on open lines are the ordinary
  ones, so `(5+xi)/6` cannot come from it.
- **"Symmetric action plus Jacobian": a change of variables.** 2205.10381 has "invariant measure,
  non-invariant evanescent action"; Track J has "invariant action under a field-dependent
  transformation, non-invariant measure". Identity (*) is the dictionary. It is a correct and
  compact way to say where the BMHV breaking comes from, and it explains nothing that
  (anomalyFerm1) does not already show (prefactor `T_A`, locality).
- **A route to a nonperturbative or lattice statement: no.** The CKS relation for the gauge group
  requires `h[U]` covariant under chiral gauge transformations. On the lattice the naive operator has
  this and is doubled (the note's `j6`: four species, parity-odd parts cancel, so no anomaly and a
  vector-like spectrum). The overlap built from a Wilson kernel with an inert partner does not:
  in `r1_lattice.py` (e) it violates the gauge GW relation by 0.74–0.79 and its determinant changes by
  O(1) under a gauge transformation, whichever links the Wilson term uses. That is a gauge
  non-invariant lattice formulation that needs counterterms, i.e. the class of the gauge-fixing
  ("Rome") approach (Golterman's review hep-lat/0011027: "two gauge non-invariant methods, one using
  different cutoffs ... and one using gauge fixing"; Track G already identified the inert-partner
  mechanism with the Golterman–Petcher shift symmetry). It is not Lüscher's construction
  (hep-lat/9811032: gauge-covariant vector-like GW operator, exactly gauge-invariant action,
  non-invariance confined to the measure and removable for anomaly-free content without counterterms)
  and not the Narayanan–Neuberger overlap (gauge covariant up to the phase of the reference states).
  The difference is visible in the Jacobian: here it has a parity-even, non-anomalous part.

**MAJOR (M2): wording.** Title and abstract say the BMHV breaking "is" the Jacobian of a generalized
Lüscher symmetry and that the hypothesis is "true". Accurate is: it is one Laurent coefficient of a
divergent Jacobian, of a symmetry that is the ordinary gauge symmetry in other variables, in a
construction that is not a regularization and has no gauge-invariant lattice counterpart. The body of
the note says most of this; the title, the first sentence and the boxed result do not.

**Verdict on the verdict: right.** Too modest in one place (the identification is a theorem under
conditions 1–4, not just a match). Too generous in one place (the language of exact symmetry and
Lüscher). No new number. What is new relative to `papers/` is one sentence of dictionary.

### C4. Side observation on 2004.14398 eq. (Anomalies) — CONFIRMED, and it propagates

Read in `papers/2004.14398_Belusca-Maito/src/1LoopRTheory.tex`:

- eq. (BIMSp1_BonDeGG): `- (hbar g^2/16pi^2) (d_R^{abc}/3) Int g eps c_a (d G^b)(d G^c)`, no `S_2(R)`;
- the unnumbered "together with relevant anomalies" equation and eq. (Anomalies):
  `-(hbar g^2/16pi^2) ( (S_2(R)/3) d_R^{abc} Int g eps c_a dG^b dG^c + ... )`, and the text below:
  "cancelling separately both `sum_R S_2(R) d_R^{abc}` ... and `sum_R D_R^{abcd}`".

With `d_R^{abc} = Tr[T^a{T^b,T^c}]` the extra `S_2(R)` is wrong by counting generators (five for a
three-point coefficient) and inconsistent with the paper's own (BIMSp1_BonDeGG). The kernels here
give `d_R/3`.

Further: the review 2303.09120 (TeX in `papers/`) reprints the expression with the same `S_2(R)` and
with the opposite relative sign between the two terms (`-S_2(R)/3 d_R ... + D_R/(3 x 3!)`), whereas
2004.14398 has the same sign for both. Neither the note nor I fixed the signs of epsilon terms, so I
cannot say which relative sign is right; the note's test B3 (cubic term `= (i/2)` times the leading
one, the Wess–Zumino-consistent ratio) could decide it once the dictionary is done.

Erratum status: the arXiv record for 2004.14398 lists v1 (29 Apr 2020) and v2 (20 May 2020,
"references added, minor typos corrected"), DOI 10.1007/JHEP08(2020)024, and no erratum; the INSPIRE
record has no erratum entry. I did not open the JHEP page itself. The local TeX carries no version
tag, so I cannot say whether it is v1 or v2. The cancellation condition is unaffected for a single
irreducible representation; it matters for sums over representations with different `S_2`.

---

## Other findings

- **MINOR (m5).** "the kernel decays at a rate ≈ sinh^{-1} m": the note's own numbers are 0.397 vs
  0.296, 0.657 vs 0.569, 1.085 vs 1.016. "Range of order 1/m" is supported; "≈ asinh m" is not, at
  the separations used.
- **MINOR (m6).** Item (d) (two loops) is an argument, correctly labelled [C]. Item (c) is confirmed
  as an argument; its script recomputes radial integrals only, as admitted.
- **MINOR (m7).** Item (b), "the anomaly is ∝ Y_R^3 - Y_L^3": confirmed for the abelian case
  (referee: `Y_R^2 + Y_R Y_L + Y_L^2` times `Y_R - Y_L`). For general non-abelian `(R, L)` the
  parity-odd part is the Bardeen (vector-conserving) form, which differs from "R anomaly minus L
  anomaly" by the variation of the epsilon counterterm in 2205.10381 eq. (LctA2). The note did not
  test that part and should not let eq. (odd), which is for R only, be read as general.

---

## D. Verdict per claim

| # | claim | verdict |
|---|---|---|
| 1 | CKS relation for gauge transformations, deformed symmetry, Jacobian formula | **confirmed** (2D/4D, abelian/non-abelian, charged partner); trivially equivalent to covariance of `D_A^{-1}`; displayed `delta chibar` **wrong** in sign and order (m1); "is the ghost's variation" needs the regulator caveat (m3) |
| 2 | `J_m` log divergent in 4D (`m^2 x` photon-mass variation), finite in 2D | **confirmed**, including the `L != 0`, n=2 piece the note left open |
| 3 | `m^0` coefficient reproduces the abelian counterterms, the non-abelian breaking, (LctA2) non-epsilon part, consistent anomaly = 1/3 covariant, WZ, 2D Jackiw–Rajaraman | **confirmed** for everything I recomputed (abelian 2- and 4-point by two routes, charged partner, `K^RR`, `K^RRR`, 2D n=1 by hand); the rest by rerun. Signs of epsilon terms relative to the papers remain open |
| 4a | closed formula with `a_2` | **known** (2205.10381 eq. (anomalyFerm2)); abelian content cross-checked by hand |
| 4b | polynomiality, `T_R - T_L` prefactor, "axial only" fails in general | **confirmed**, **known** |
| 4c | no `(5+xi)/6` | **confirmed** as an argument |
| 4d | nothing at two loops | **plausible, not established** |
| — | `Delta_BMHV = [J_m]_{m^0}` | **established** by identity (*) plus the lemma, under conditions 1–4 of section B; the note only matches it (M1) |
| — | title/abstract: BMHV breaking "is" the Jacobian of a generalized Lüscher symmetry | **overstated** (M2) |
| — | overall "a rewording; no new number" | **correct** |
| 5 | extra `S_2(R)` in 2004.14398 eq. (Anomalies) | **confirmed**; also in 2303.09120, with a different relative sign; no erratum found on arXiv or INSPIRE |

**Strongest true statement.** For one fermion loop in strictly four-dimensional external gauge
fields, with gauge parameter `alpha` four-dimensional, the BMHV breaking of the gauge Ward identity is

    Delta_BMHV[alpha; A] = - Int d^{-2 eps}khat  J_{|khat|}[alpha; A] = [J_m]_{m^0}
                         = (i/16pi^2) Int d^4x tr[ alpha_A gamma5 a_2(x; D_A^2) ] ,
    J_m = i m Tr[ alpha_A gamma5 (D_A + m)^{-1} ] ,   alpha_A = alpha_R - alpha_L ,

where `J_m` is the Jacobian of the Clancy–Kaplan–Singh symmetry of `m D_A (D_A+m)^{-1}` for the gauge
group, the mass pairing the fermion with its inert (or differently charged) partner. For any group
and representation this reproduces the known one-loop gauge-sector counterterms and the consistent
anomaly. It says nothing about open fermion lines, loops containing gauge bosons, or higher loops.

**Sentences suitable for a paper.**

> At one loop and for four-dimensional external gauge fields, the BMHV breaking of the gauge Ward
> identity of a chiral fermion determinant equals the mass-independent term in the large-mass
> expansion of the Jacobian of the Clancy–Kaplan–Singh generalized Lüscher symmetry, taken for the
> gauge group and for their Pauli–Villars solution with a Dirac mass that pairs the fermion with its
> inert partner; integrating that Jacobian over the evanescent loop momentum with the scale-free
> measure of dimensional regularization reproduces the heat-kernel formula of Cornella, Feruglio and
> Vecchi. This is a dictionary and not a regularization: the Pauli–Villars Jacobian is itself
> logarithmically divergent, its parity-even part is not an anomaly and must still be cancelled by a
> local counterterm, and, unlike in Lüscher's lattice construction, no gauge-invariant operator
> without doublers satisfies the relation, so the exclusion of chiral gauge theories stated by
> Clancy, Kaplan and Singh is not evaded.

---

## Requests to the author

1. State identity (*) and conditions 1–4 as a proposition; drop "tested only through agreement".
2. Correct the displayed `delta chibar`.
3. Retitle or qualify: "`m^0` coefficient of", "in a regulator in which the massless loop is invariant".
4. Replace "identify with the Fujikawa-type calculation of Balachandran et al." by what 2205.10381 says.
5. Either fix the Euclidean–Minkowski signs of the epsilon terms or keep saying they are open; with
   them, decide the relative sign discrepancy between 2004.14398 and 2303.09120.

## Files

- `calc/refJ/r1_lattice.py`, `.out` — claim 1 on own lattices (2D/4D, U(1)/SU(2), charged partner), controls, overlap test, `delta chibar`.
- `calc/refJ/r2_kernels.py`, `.out` — own large-mass expansion: n = 1, 2, 3, 4 kernels, cutoff logs, charged partner.
- `calc/refJ/r3_effpot.py`, `.out` — constant-field determinant: 1/12 and the `m^2` log, location of the constant.
- `calc/refJ/r4_bmhv_link.py`, `.out` — identity (*) on finite matrices; the scale-free measure on the divergent piece.
- `calc/refJ/rerun/` — reruns of the author's scripts (identical).

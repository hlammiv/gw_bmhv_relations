# Referee report: Track D (`derivation/trackD/trackD.tex`, `calc/trackD/`)

Referee code (written from scratch, shares nothing with `calc/trackD/`): `calc/refD/ref_engine.py`,
`ref_d1.py` (output `ref_d1.out`), `ref_d1b.py` (output `ref_d1b.out`).
Conventions as in the note: a_s = alpha_s/4pi, Z_X = 1 - delta_X C_F a_s, n = d-4 = -2 eps.

## Verdict in one paragraph

No fatal error. Every number in the Part 1 table is reproduced by an independent method and by a hand
derivation. The Part 2 table is reproduced by rerun and spot-checked by hand; the Buras-Weisz constants
11 and 7 cannot be verified from the repository. The negative conclusion is correct for flavour
non-singlet operators on open fermion lines, and it can be made stronger than the author makes it
(findings N1-N3 below). It is overstated where the note says "all orders" and "for operators" without
restriction: the singlet current, closed loops and the anomaly are outside what was shown, and there
the covariant-hat current is not Larin's current.

---

## What I did

1. Reran `d1_currents.py`, `d2_fourfermi.py`, `check_cov.py`. Outputs are identical to the stored
   `d1_output.txt`, `d2_output.txt` (diff shows only my timing lines).
2. Audited `bmhv.py` (interpolation, tensor reduction, master integral, IR).
3. Recomputed Part 1 independently (`calc/refD/`):
   - gamma algebra: 4D factor as explicit 4x4 matrices, extra-dimensional factor reduced symbolically
     in n from the Clifford relation only. No interpolation in n.
   - integrals: Feynman parameters and symmetric tensor integration in d, not the author's G(a,b)
     formula with SO(d-1) averaging.
4. Derived delta = 4, 8, 1+xi, 2 by hand from pole parts (below).
5. Checked the quoted literature numbers against the TeX sources in `papers/`.
6. Computed two things the author did not: a gauge-covariant but non-exact hat (N2), and the theory
   with a 4-dimensional gluon vertex (N3).

---

## CONFIRMED

**C1. Claim 1 (delta = 4, 8, gauge independent, equal to Larin).**
`ref_d1.out`: `A_HV: delta = 4` for mu perp p and mu parallel p; `P_HV: delta = 8`; no xi dependence.
The vector and scalar vertices agree with the author's including finite parts
(`V: pole xi, finite xi(1-gamma_E)`; `S: pole xi+3, finite -gamma_E xi + 2 xi - 3 gamma_E + 4`), so the
two integral methods agree, not only the differences.
Larin's source (`papers/hep-ph-9302240_Larin/src/main.tex`):
- eq. (z5): `Z_5^{ns} = 1 + a ( - 4C_F ) + a^2 ( 22C_F^2 - \frac{107}{9}C_FC_A + \frac{2}{9}C_Fn_f )`
- eq. (z5p): `Z_5^p = 1 + a ( - 8C_F )+ a^2 ( \frac{2}{9}C_FC_A + \frac{4}{9}C_Fn_f ) + ...`
- normalization condition (recep): `Z_5^{ns} R_{MS} <psibar J^{5a}_mu psi> = R_{MS} <psibar J^a_mu psi> gamma_5`,
  the condition the note uses. Larin's commented-out line `- \frac{a}{\pi} C_F` fixes a = alpha_s/4pi.
- Larin states both constants are gauge independent ("checked by calculations in an arbitrary covariant gauge").

Hand derivation. With g5 k-slash gamma_al = (kbar - khat)(gbar_al - ghat_al) g5,
the HV-minus-vector numerator is -2 gamma^al k-slash Gamma (kbar ghat_al + khat gbar_al) g5.
Pole part (k^r k^s -> k^2 delta^{rs}/d, integral -> 1/eps):
axial -8n/d -> 4; pseudoscalar -16n/d -> 8. The (1-xi) term is O(n^2) x pole -> 0.

**C2. Claim 2 (free-hat currents: 1+xi and 3+xi).**
`ref_d1.out`: `A_R: delta = xi + 1`, `A_L: delta = xi + 1`, `P_R: delta = xi + 3`.
By hand: the difference from the vector vertex is -2 gamma^al k Gamma k ghat^be g5 D_{al be};
Feynman part gives 2n(2-d)/d x 1/eps = 2 (axial), gauge part gives -(1-xi). Total 1+xi.
The operator contains ordinary derivatives in a nonlocal kernel, so gauge dependence is expected.

**C3. Claim 3 numbers and explanation ("exactly half").**
`ref_d1.out`: `A_sym - V_GW: 2`, `P_GW - S_GW: 4`, `V_GW - V: xi/2 + 1/2`, `S_GW - S: xi/2 + 3/2`.
I also split the HV defect into its two terms and integrated them separately:
`evanescent-gluon-vertex part = 2 ; evanescent-propagator part = 2`, each xi independent, for both
Lorentz structures. So the HV value is exactly (4D propagator x evanescent gluon vertex) +
(evanescent propagator x 4D gluon vertex) in equal shares, and the free R removes the second. The
author's attribution of the surviving half to the hat-A coupling is correct.

**C4. Claim 4 algebra.** `check_cov.py` reruns; Facts 1 and 2 are correct two-line identities.
The assertion in `d1_currents.py` that A_R + seagull - V vanishes exactly in d is an algebraic
tautology (the numerators add to k gamma^mu k gamma^be g5 before integration), as the note says.

**C5. Part 2 table.** Rerun reproduces it. Hand checks:
- c_a: gamma^al gamma^rho gbar^mu P_- gamma_rho gamma_al = (4+n^2) gbar^mu P_- + 4n gbar^mu P_+ (HV);
  (2+n)^2 with g5 on the leg (GW).
- c_b, c_c: follow from counting two-hat structures; (1+2 lambda) is correct.
- exact d-dimensional identity g_a g_b g_c + g_c g_b g_a = 2(d_ab g_c - d_ac g_b + d_bc g_a) gives
  c_b + c_c = 6d - 4 = 20 + 6n, the lambda = 1 sum rule quoted.
- Consistency with Part 1: Delta c_a = 4n -> -2 C_F a_s per chiral current, and the LR admixture -2.
- LO anomalous dimension matrix, Q+- formulas in item 4, and item 1 agree with `d2_output.txt`.

**C6. Literature numbers that are in the repository.**
- 4 - 8 eps: Herrlich-Nierste eq. (ex), "`( 4- 8 \varepsilon ) Q + E_1[Q]` ... as in \cite{bw}. We
  remark that this choice a=-8 respects the Fierz symmetry".
- 16 - 4 eps and class a = 4 - 8 eps: Aebischer-Pesut 2208.10513 App. "Generalised Greek Identities",
  VLL: `4(1-2a_1 \epsilon)`, `4(4-a_2\epsilon)`, `4(1-2 a_3\epsilon)` with a_i = 1 for the original scheme.
- tau = 0 and tau = 1 attributions: Naterop-Stoffer `sections/Scheme.tex`, eq.
  (EvanescentFourFermionStructures) (unsymmetrized hat strings are evanescent in the B-conserving
  sector) and the following paragraph (Dugan-Grinstein antisymmetrization in the B-violating sector;
  "This choice results in a different scheme ... affecting finite one-loop effects").

**C7. Method audit of `bmhv.py`.**
- Interpolation in n is legitimate. After projection with tr(B^dag M)/tr(B^dag B) the spinor dimension
  cancels and each coefficient is a polynomial in n of degree at most the number of hat-index sums
  (at most 3 here: gluon index plus two tensor-reduction pairs). Four points plus an independent fifth
  is enough. My symbolic-n engine gives identical results.
- G(a,b) is the correct massless formula; setting G = 0 for a non-positive index is correct.
- IR: off-shell p^2 = 1, zero momentum transfer. Integrands behave as k^2/k^4 at k -> 0 and l^2/l^4 at
  l -> 0, so there is no IR divergence. All quoted deltas are (UV pole) x O(n), hence local and
  independent of the kinematic point. The hand derivation uses nothing else.
- Part 2 uses one kinematic point and a mass in denominators only. For differences between
  prescriptions this is harmless at one loop for the same reason.

---

## MAJOR

**M1. "delta = 0 to all orders" and "A_cov is Larin's renormalized current" hold only for flavour
non-singlet currents on open lines.**
The note's own section (d) shows that inside a closed loop the hat does nothing and the insertion is
the bare HV current. Therefore the singlet covariant-hat current is: open-line diagrams normalized as
with Z_5^{ns}, closed-loop (light-by-light type) diagrams unrenormalized HV. Larin's source gives
`Z_5^s = 1 + a(-4C_F) + a^2(22C_F^2 - \frac{107}{9}C_AC_F + \frac{31}{18}C_Fn_f)` and states "the
difference between the singlet constant and the non-singlet constant is only in the C_F n_f term ...
due to only the light-by-light-scattering type diagrams". The difference is (3/2) C_F n_f a_s^2. The
singlet A_cov does not supply it, so it is not Larin's singlet current at O(a_s^2).
Status of this statement: inference from the note's (d) plus Larin's numbers; I did not compute a
two-loop diagram.
Fix: restrict headline claim 4 and the Summary (iii) to non-singlet currents and say explicitly that
the singlet A_cov needs a finite renormalization.

**M2. Conclusion 6 is worded more generally than what is shown.**
"For operators, the GW structure renames finite renormalizations" is established for class (2) on
open lines only. Not covered: singlet currents, penguin contractions, two hatted insertions on one
loop, the anomaly. The note lists these as open in the last section, but the Summary and Part 3 do not
carry the restriction. One point deserves a paragraph rather than silence: the Jacobian of
delta psi = hat-g5[A] psi vanishes only after integration over x. Its local density is
tr[g5 R_A D_A](x,x) = tr[S_A {g5, D_A}](x,x), the closed-loop expectation of the standard BMHV
evanescent operator 2 psibar g5 hat-D psi, in Luscher's form -tr g5 R D. So the singlet Ward identity of
A_cov reads d.A_cov = (functional of A only), with the open-line part of the evanescent insertion
already absorbed. Whether that is useful or again a renaming is not decided by this note. I have not
computed it; I flag it as the place where the conclusion could change.

**M3. Unverified numbers in item 5 of Part 2.**
B_+- = +-11(N-+1)/2N (NDR) and +-7(N-+1)/2N (HV) appear in no source in `papers/` (grep over the
Herrlich-Nierste, Aebischer et al, Gorbahn et al and Fuentes-Martin et al sources finds nothing). Also
unverified: that the Buras-Weisz HV scheme corresponds to tau = 2, and the sign and placement of the
"4 C_F current term". The author says so. The item and the script's `[ok]` line should be removed or
the Buras-Weisz paper added and the comparison done properly. The assertion in `d2_fourfermi.py` only
tests the script against the author's own formula.

**M4. The triviality argument in (c) is right but not stated in its strongest form, and one remark
is misleading.**
What is lost relative to the lattice can be stated exactly:
1. Locality of R is impossible in BMHV by dimension counting. R has mass dimension -1. The lattice
   supplies a (R = a). Dimensional regularization has no dimensionful regulator parameter, so
   D g5 R D = 2 g5 i p-hat-slash (degree 1 in p) cannot be solved by a polynomial R (left side has
   degree at least 2). R = -2i p-hat-slash/p^2 is forced.
2. The symmetry delta psi = -S g5 D psi exists for any invertible D, including D + m. For massive
   quarks its Noether current is still conserved, while the axial current is not. So the symmetry
   carries no chiral information by itself. On the lattice the information enters through locality
   of hat-g5 (which fails for D + m and for Wilson fermions). In BMHV it enters only at the last step,
   {g5, S(p)} = 0 on massless 4-dimensional external legs. That is the precise sense of "NDR on open
   lines".
3. The lattice Jacobian is an integer index. Here the integrated Jacobian is zero.
The remark "that it is a local operator at higher orders ... is the usual evanescent-insertion lore
(Conjecture A)" should be weakened. See N2: a covariant nonlocal evanescent kernel that touches an
external leg does not in general give a local result. For the exact hat-g5[A], open-line Green
functions are fine because of Fact 2, not because of the lore.

---

## New results from the referee (answering "is the negative conclusion too hasty?")

**N1. No local modification of the axial current can give delta = 0 at one loop.**
A local, gauge-invariant, SO(4) x SO(n)-covariant, dimension-3 quark bilinear with one 4-dimensional
vector index and odd under g5 is c(d) gbar^mu g5: every contraction with extra gamma matrices
(ghat^a ... ghat_a, gamma^al ... gamma_al, Larin's epsilon form) reduces to a polynomial in n times
this structure. A coupling-independent factor c(d) = 1 + c_1 n + ... multiplies a matrix element whose
vertex-plus-wave-function pole vanishes at one loop, so it cannot change Z_A/Z_V. Hence delta_A = 4
for every local current; removing it requires either an explicit O(a_s) counterterm or a nonlocal
operator.
For the pseudoscalar the same factor does act, because the density has a pole 3 C_F a_s/eps:
(1 + (4/3)(d-4)) psibar g5 psi has delta = 8 - 6 c_1 = 0 at one loop. This is a finite counterterm
written as an eps-dependent normalization. It has no reason to survive at two loops (Larin's a^2 term
has C_F C_A and C_F n_f pieces but no C_F^2 piece; not checked).

**N2. A gauge-covariant hat that is not the exact one gives a nonlocal answer.**
Natural covariantization of the free R with the scalar covariant Laplacian:
R' = 2 hat-D-slash_A (D_A^2)^{-1}, hat' = g5 (1 - R' D-slash_A). It differs from the exact
R_A = g5{g5, S_A} only by the sigma.F term in D-slash^2 = D^2 + sigma.F/2.
Using G' - G_cov = S_A Gamma g5 (R_A - R'), the only one-loop contribution is one diagram with
numerator gamma^al k-slash Gamma g5 E_al p-slash/p^2, E_al = g5-even part of k-slash [l-slash, gamma_al]
(transverse, so xi independent; the O(g^2) self-contractions vanish by SO(n) covariance). I checked
that the same numerator follows from the direct O(g) expansion of R' D-slash_A.
Result (`ref_d1.out`):
- axial: delta' = 1 for mu perp p, delta' = 7 for mu parallel p. Exact in d:
  -(d-5)(d-4) c(d) and (d+3)(d-4) c(d).
- pseudoscalar: delta' = 5.
- hand derivation agrees: Lambda' - Lambda_V g5 = [4 gamma^mu + 3 p-slash gamma^mu p-slash/p^2] g5 C_F a_s.
The two Lorentz structures disagree, so the eps -> 0 limit contains p^mu p-slash/p^2: the operator is
not local, and no finite Z repairs it. Consequence: among covariant constructions, delta = 0 with a
local limit is obtained only with the exact R_A, where it is an identity. This supports the author's
negative conclusion and removes the obvious alternative. It is also a counterexample to the unqualified
form of Conjecture A in `gw_bmhv.tex` ("an insertion of R contributes only through its overlap with a
UV pole ... the net effect is local"): true inside the loop, false when the 1/p^2 of the kernel sits
on an external leg.
Caveat: the O(g) rule for R' was derived by hand (two ways); the integral was done by code and by hand.

**N3. Coupling only the 4-dimensional gluon components removes the "other half", and moves the
problem.** With vertex gbar^al (`ref_d1b.out`): `A_sym - V_GW: 0` exactly (an anticommutation
identity), but `A_HV - V g5 = xi/3 + 5/3`, `V_GW - V = xi/6 + 5/6`, and the vector vertex finite part
changes to `-gamma_E xi + 5 xi/3 + 1/3` (mu perp p). d-dimensional gauge invariance is gone and the
vector Ward identity is broken at finite order. So the free-R Luscher pair can be made exact at one
loop, at the price of finite counterterms in the gauge sector. This is the operator-level form of
Conjecture B and is not evidence against the note's conclusion. It should be mentioned in (a), where
the note says only that standard BMHV QCD "does not" obey GW with a field-independent R. Note also
that D_chi[A] + W does not satisfy GW with the free R beyond this diagram, because
{D_chi[A], W} = gbar^mu ghat^a [D_mu, d_a] is nonzero when A depends on the evanescent coordinates.

---

## MINOR

- **m1.** Claim 3 compares two operators that are neither gauge invariant nor conserved (V_GW - V is
  xi dependent). "Gauge independent" applies to the ratio only. Say so in the table.
- **m2.** Summary (ii) "exactly the propagator half of the breaking is removed" is true for the pair
  (V_GW, A_sym). For A_R the removed amount is 3 - xi of 4.
- **m3.** The (lambda, tau) "two-parameter family" overcounts. The Lemma identifies only lambda = 1
  with NDR; lambda = 0 is a different tree-level operator (differs by the evanescent ghat x ghat).
  At lambda = 1, tau is Herrlich-Nierste's parameter through a = -6(2 - tau) for the reversed structure
  (a = -8 at tau = 2/3). "tau is HN's a" should be written as this affine relation. With that, the
  statement "GW does not select tau" is the known statement that g5 placement and evanescent
  conventions are independent. Fair, but not a finding about GW.
- **m4.** Attribution. Luscher hep-lat/9802011 uses the symmetric transformation
  (`\delta\psi=\dirac{5}(1-\frac{1}{2}aD)\psi`, `\delta\psibar=\psibar(1-\frac{1}{2}aD)\dirac{5}`).
  The note's A_sym has the factor on psi only, and the asymmetric P_+ / hat-P_- current is from the
  later chiral-gauge-theory papers. "Luscher's asymmetric current is misnormalized by 1 + 2 C_F a_s"
  is numerically right (c_a = 4 + n^2, same as the LL part of HV) but local lattice currents are not
  claimed to have Z = 1 either; only the Noether currents are.
- **m5.** `y_coeff` in `d2_fourfermi.py` fits a line through n = 2, 4 and checks at n = 6. It passes,
  and the hand count agrees, but the docstring in `bmhv.py` ("an extra n is always used") hides that
  here the ansatz is degree 1.
- **m6.** Larin's current is defined with the epsilon tensor and d-dimensional contractions outside the
  R-operation. It equals gbar^mu g5 up to O(eps) terms; the one-loop constant is unaffected. Worth one
  sentence, since the note says "agrees with Larin" without it.
- **m7.** Status tags: "proven" for the regulator independence of prescription differences in Part 2
  is an argument at one loop, which is fine, but it should say "one loop".

---

## Numbers not verified against a source in `papers/`

| Number / statement | Status |
|---|---|
| Buras-Weisz B_+- with 11 (NDR), 7 (HV) | not in repository; unverified |
| Buras-Weisz HV = tau 2, and the 4 C_F term in item 5 | unverified |
| 16 - 4 eps "Buras-Weisz" | verified only through Aebischer-Pesut App. (BMU Greek identities), not the original |
| 4 - 8 eps | verified, Herrlich-Nierste eq. (ex) |
| Z_5 = 1 - 4 C_F a, Z_5^p = 1 - 8 C_F a | verified, Larin eqs. (z5), (z5p) |
| tau = 0 (Naterop-Stoffer), tau = 1 (Dugan-Grinstein) | verified through Naterop-Stoffer Scheme.tex; Dugan-Grinstein itself not read |
| (3/2) C_F n_f a^2 singlet mismatch (M1) | Larin numbers verified; the mismatch is my inference |

---

## Verdict per headline claim

1. Confirmed.
2. Confirmed.
3. Confirmed, numbers and explanation (see C3, m1).
4. Confirmed for non-singlet, open lines. Overstated as "all orders" without that restriction (M1).
   "Trivial" is right and can be made sharper (M4, N1, N2).
5. Lemma and table confirmed. Fierz and (1, 2/3) statements confirmed. Buras-Weisz 11/7 cross-check
   unverifiable (M3). Parametrization fair with the caveat m3.
6. Supported on open lines and strengthened by N1-N2. Overstated in general form (M2).

## Required changes

1. Restrict claims 4 and 6 to non-singlet operators on open lines in the Summary and Part 3; state the
   singlet mismatch.
2. Remove or source item 5 of Part 2 and the corresponding `[ok]` line.
3. Replace the "usual lore" sentence in (c) with the precise statement, and add the dimension-counting
   and massive-D arguments.
4. Add the no-go (N1) and the R' counterexample (N2) after independent confirmation; mention N3 in (a).
5. Fix m1-m7.

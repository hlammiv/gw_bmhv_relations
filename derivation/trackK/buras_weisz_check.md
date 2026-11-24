# Buras-Weisz (Nucl. Phys. B333 (1990) 66) against Track K

Source: `papers_nonarxiv/BurasWeisz1990/paper.pdf` (scan; text layer plus page images for the equations).
Checks: `calc/refK_BW/bw_check.py`, `bw_check2.py`, `bw_check3.py`, `bw_check4.py` (outputs
`bw_check*_output.txt`; explicit gamma matrices in D = 4..12, about 25 s each, well under 1 GB).
Page numbers are journal pages. "Read" = verbatim from the paper. "Inferred" = my algebra or script.

Conventions of the paper (read): D = 4 - 2 eps; Q1 = colour-crossed, Q2 = colour-singlet (2.9);
O_pm = (1 +- crossed)/2 (2.10); B = T-tilde - A-tilde (2.56), i.e. Wilson coefficient constant =
full-theory constant minus effective-theory matrix element; gamma-tilde_pm = gamma_pm - 2 gamma_J (2.15);
anomalous dimensions twice those of Altarelli et al.

## Bottom line

1. **11 and 7 are sourced** (eqs. 5.5, 5.6), and **the Buras-Weisz HV scheme is tau = 2** (eqs. 4.11, 4.12
   with the projection 4.21; recomputed). Track K's sentence on B_pm is correct including sign.
2. Their two-loop anomalous dimensions (5.2, 5.3) differ by exactly 2 beta_0 times Track K's
   Delta r_pm(tau = 2) - 4 C_F. The standard relation holds, with the 4 C_F current term sitting in
   gamma_J (5.1), not in B_pm or gamma-tilde_pm.
3. No number in `trackK.tex` is contradicted. Two statements need qualification (Section 3), and one
   printed term of their eq. (4.17) is not reproduced as an exact tensor identity (immaterial).
4. **Novelty of the "Fierz-evanescent constraint": not independent.** Buras-Weisz state the O_+ / O_-
   form of it (Fierz-breaking treatment of evanescent operators makes O_+ and O_- mix; renormalized
   evanescent operators must be defined so that the 4D operators have the correct Fierz symmetry), and
   also state that a Fierz-symmetric scheme is not obligatory. Ours is the same statement in isospin /
   chiral-multiplet language, at one-loop finite level, with the tau dependence. In addition the
   attribution to *lattice chiral symmetry* does not hold up: the identity used is Fierz, and the
   forbidden admixture is Delta I = 3/2 -> 1/2, an isospin statement (Section 2).

---

## 1. Numbers

### 1.1 B_pm: 11 (NDR), 7 (HV)

Read, p. 95: "B_pm = +-11 (N -+ 1)/2N, NDR (5.5)", "B_pm = +-7 (N -+ 1)/2N, HV (5.6)",
"B_pm = (+-5 - N)(N -+ 1)/2N, DRED (5.7)". MS-bar: "we dropped terms proportional to ln 4 pi - gamma_E".

Read, p. 80: "in the NDR and HV schemes the diagrams 1 of figs. 1 and 3 exactly cancel each other in
eq. (2.56) and so only the remaining diagrams have to be considered. They all have the same colour
structure and so we can write B = B-bar Pi (2.57)"; "B_pm = +- B-bar (N -+ 1)/2N (2.59)".

Consequence (inferred): the same-line (current) diagram does not enter B_pm in either scheme. This settles
Track D M3 "sign and placement of the 4 C_F term": it is absent from B_pm; the comparison is
B^NDR - B^HV = (r^HV - r^NDR) - 4 C_F in the +- basis. Track K's sentence
"r^HV(tau=2) - r^NDR - 4C_F = +-2(N-+1)/N, the difference between 11/2 and 7/2" is right, sign included
(`bw_check.py` part C).

Internal check (inferred): the paper's own one-loop coefficients give 11 - 7. With finite scheme term
(1/2) dA_i/d eps, only A_3 differs between NDR and HV: (1/2)(0 - (-8)) = 4 on colour Pi, and B = T - A
gives B-bar^HV - B-bar^NDR = -4. This assumes the finite full-theory diagrams 2, 3 of fig. 3 are the
same in both schemes (not stated in the paper; true for finite diagrams with 4D external structures).

### 1.2 What their HV scheme is in terms of tau

Read, pp. 85-87. One-loop poles in Feynman gauge (4.5):

    D1 = C1 (g^2/16pi^2)(1/eps)(g_mu g_rho G g_lam g_nu (x) G + G (x) g_mu g_rho G g_lam g_nu) k^{rho lam mu nu}
    D2 = -C2 ... (g_mu g_rho G (x) g_nu g_lam G + G g_rho g_mu (x) G g_lam g_nu) k
    D3 =  C3 ... (g_mu g_rho G (x) G g_lam g_nu + G g_rho g_mu (x) g_nu g_lam G) k,   k = g_mu_nu g_rho_lam / 4

"Gamma = gamma_mu (1 - gamma_5), NDR; gamma-tilde_mu (1 - gamma_5), HV, DRED (4.9)".
Sum of poles = (g^2/16pi^2)(1/2eps)[ sum_i A_i(eps) C_i gamma + E^V ] (4.10), with

    A_1 = A_3 = 4 - 2eps (DRED), 4(1 - eps)^2 (NDR), 4(1 + eps^2) (HV)        (4.11)
    A_2 = -4(4 - 2eps) (DRED), -4(4 - eps - eps^2) (NDR and HV)               (4.12)

E^V is defined by a single-trace (Fierz-type) projection, p. 88:
"E^V_{alpha beta, gamma delta} (Gamma_+)_{beta gamma} (Gamma_+)_{delta alpha} = 0 (4.21) with the
operators Gamma_+ applied to each pair of external quark fields."

Map to Track K (inferred). D1 = same-line (a), D2 = same order (b, b'), D3 = reversed (c1, c2). So

| structure | Track K | Buras-Weisz |
|---|---|---|
| same order, NDR | 16 - 4 eps (BMU), a_b = -4 | -A_2 = 16 - 4 eps - 4 eps^2 |
| reversed, NDR | 4 - 8 eps (BMU), a_c = -8 | A_3 = 4 - 8 eps + 4 eps^2 |
| same order, HV | 16 + a_b eps, a_b = -2 tau | -A_2 = 16 - 4 eps - 4 eps^2, so tau = 2 |
| reversed, HV | 4 + a_c eps, a_c = -2(2 - tau) | A_3 = 4 + 4 eps^2, so tau = 2 |
| same-line, NDR / HV | -(4-2k) C_F: -8 eps / 0 on a chiral current | A_1 = 4(1-eps)^2 / 4(1+eps^2) |

Recomputed (`bw_check.py`, `bw_check2.py`; held-out point in n): with the projection (4.21) and a
four-dimensional Gamma_+, all six A_i of (4.11), (4.12) are reproduced exactly, including the eps^2 terms.
The two-hat structure of Track K projects to

    hat hat Gamma (x) hat hat Gamma  ->  (2n - n^2) Gamma (x) Gamma      (single trace, 4.21):  tau = 2
    hat hat Gamma (x) Gamma hat hat  ->  n^2                             (reversed):            2 - tau = 0
    both -> n                                                            (double trace Tr Tr):  tau = 1

and the single-hat structures project to zero. So tau is the choice of projector: Buras-Weisz's
single-trace projector is tau = 2, a double-trace projector is tau = 1 (the "antisymmetrized" convention),
tau = 0 is "drop the hat-hat structure" (Naterop-Stoffer). **"HV of Buras-Weisz = tau 2" is established.**

Reading caveat. After (4.17) the paper prints "Gamma_+ = gamma_mu (1 + gamma_5)" without a tilde. Taken
literally (D-dimensional gamma in the projector) the primed structure of D2 projects to
16 - 12 eps - 12 eps^2 and A_2(HV) would be -4(4 - 2eps - 2eps^2), contradicting (4.12). The printed A_2
requires the four-dimensional Gamma_+ (consistent with 4.9).

### 1.3 Cross-line HV coefficients a_b = -2 tau, a_c = -2(2 - tau)

Sourced at tau = 2 (above). The general-tau formula is not in the paper (it has one projector), but the
decomposition "16 or 4 from the 4D part, plus the hat-hat structure" is now tied to a published scheme at
one value of tau and to explicit projectors at tau = 1, 2. tau = 0 remains a prescription with no
independent source.

The full VLL matrix at tau = 2 follows from (4.11), (4.12) (inferred): finite HV - NDR is +4 on C1,
0 on C2, +4 on C3, i.e. row O: (4C_F - 2/N, 2), which is Track K's ((2N^2-2-tau)/N, tau) at tau = 2.

### 1.4 Same-line differences 4 C_F (axial), 8 C_F (pseudoscalar)

Read: A_1 as above; (4.17) first term "-4 eps {C1 + C2 + C3}(Gamma (x) Gamma_+ + Gamma_+ (x) Gamma)";
p. 91: "for the HV scheme the first term on the right-hand side of eq. (4.17) is, when multiplied by
1/eps, not an evanescent operator. The subtraction of this part of the operator has no effect on the
quantities gamma^(0)_pm but affects the finite part of the matrix elements and must be subtracted from
the bare operator to retain desired chiral properties. The same comment goes of course for the definition
of the renormalized chiral currents."

Inferred: per chiral current the HV finite term is 0 x L - 2 C_F R, the NDR one -2 C_F L. So
HV - NDR = 2 C_F (L - R): +2 C_F diagonal per chiral current, flip -2 C_F, vector 0, axial 4 C_F. This
agrees with Track K (Phi[gamma-bar P_L] = -2 gamma-bar P_R; "no diagonal finite term and a pure flip")
and with Larin's Z_5. **Axial 4 C_F: sourced by inference from (4.11) + (4.17), and independently by (5.1)
below. Pseudoscalar 8 C_F: not in the paper** (no densities anywhere); it stays sourced by Larin only.

### 1.5 Current in HV

Read, p. 94: "we readily find that gamma_J^(1) = 0 in the NDR scheme. On the other hand,
gamma_J^(1) = ((N^2 - 1)/N) 2 beta_0, HV (5.1) in the HV scheme. As discussed in ref. [9] the
non-vanishing of gamma_J^(1) should not cause any problems." Footnote: "Note that in principle we could
define by a finite multiplicative renormalization a new current with gamma_J^(1) = 0. This would
necessarily lead to a different value of gamma-tilde^(1). However, the value of B_pm would then also
change in such a manner that R_pm remains unchanged."

The paper does **not** print a factor "1 - 4 C_F a_s". What it gives is (5.1) and the footnote. Inferred:
(5.1) = 2 beta_0 x 2 C_F, i.e. the finite factor that removes it is 1 - 2 C_F a_s on the flip-subtracted
chiral current, equivalent to 1 - 4 C_F a_s on the axial current. Any citation of Buras-Weisz for
"4 C_F a_s" must be worded as this inference. Their HV scheme is: flips subtracted, diagonal
normalization not subtracted. This is the same as "HV + delta_chi" in Track K.

### 1.6 Two-loop anomalous dimensions and the relation Delta gamma^(1) = [Delta r, gamma^(0)] + 2 beta_0 Delta r

Read, p. 94:

    gamma-tilde^(1)_pm = ((N -+ 1)/2N)[-21 +- 57/N -+ (19/3) N +- (4/3) n_F]     NDR (5.2)
    gamma-tilde^(1)_pm = ((N -+ 1)/2N)[-21 +- 57/N +- 23 N -+ 4 n_F]              HV  (5.3)
    U_pm = 2 beta_0 B_pm + gamma-tilde^(1)_pm = ((N -+ 1)/2N)[-21 +- 57/N +- (223/3) N -+ (40/3) n_F]   (5.9, 5.10)

LO (read): gamma^(0)_pm = +-12 (N -+ 1)/2N, gamma^(0) = ((-6/N, 6), (6, -6/N)) in the (Q1, Q2) basis
(2.20, 2.21); beta_0 = (11N - 2n_F)/3.

Recomputed (`bw_check.py` part C, sympy):
- (5.2)+(5.5) and (5.3)+(5.6) both give (5.10) exactly. The OCR signs of (5.2), (5.3) are confirmed by this.
- gamma-tilde^HV - gamma-tilde^NDR = +-8 beta_0 (N -+ 1)/2N = -2 beta_0 (B^HV - B^NDR).
- With Track K's Delta r_pm(tau) from the tex matrices: 2 beta_0 [Delta r_pm(tau=2) - 4 C_F] equals
  that difference identically in N, n_F. The commutator vanishes (+- basis diagonal at tau = 2).
- For the operator anomalous dimension itself, gamma_pm = gamma-tilde_pm + 2 gamma_J: the remaining
  2 beta_0 x 4 C_F is 2 gamma_J^(1) of (5.1). So the 4 C_F same-line term and the cross-line term of
  Delta r(tau = 2) are separately confirmed at two loops.
- For tau != 2 the same relation would give off-diagonal two-loop entries
  Delta gamma_{+-} = [Delta r, gamma^(0)]_{+-} + 2 beta_0 r_{+-}; Buras-Weisz have gamma_{+-} = 0. No
  contradiction, a different scheme.

### 1.7 B_K

(Delta r_5)_VLL at tau = 2 is Delta r_+ = 4 C_F + 2(N-1)/N = 20/3 at N = 3: sourced by inference
(4 C_F from A_1, the rest from 5.5, 5.6). The values 16/3 (tau = 0) and 6 (tau = 1) are not in the paper.
Note for the draft: the only published HV number is the tau = 2 one; if one HV value is quoted for B_K it
should be 20/3, with 16/3 labelled as the Naterop-Stoffer reading of the hat-hat structure plus our Fierz
convention.

---

## 2. Novelty of the "Fierz-evanescent constraint"

### What Buras-Weisz say (read)

- p. 73: "the operators O_tau mix in D != 4 dimensions with operators which vanish in D = 4 dimensions."
- p. 86: "evanescent operators - those which vanish on restriction to four dimensions."
- p. 87: "E^V_NDR = -(1/2){C2 + C3} R_{mu rho} Gamma (x) Gamma R^{rho mu} (4.15),
  R_{mu rho} = gamma_mu gamma_rho (x) 1 - 1 (x) gamma_mu gamma_rho (4.16)".
- p. 89: "In particular we have Z^(1)_12 = Z^(1)_21 = 0. This situation need not, however, continue at
  higher loops, since in generic D dimensions the bare operators O^(0)_pm do not have definite Fierz
  transformation properties in the NDR and HV schemes. Hence it can, and in fact does in the NDR and HV
  schemes, happen that Z^(2)_12 != 0, Z^(2)_21 != 0 (4.25)."
- p. 89: "it can also happen that Z^(1)_32 != 0, Z^(1)_41 != 0, because in the definition of renormalized
  evanescent operators which can really be neglected in precisely four dimensions, one must, in general,
  take into account the mixing with operators of differing 'naive' Fierz symmetry. We will soon see that
  this is necessary so that the renormalized operators when restricted to precisely four dimensions have
  the correct Fierz symmetry."
- p. 91: "Without these corrections and corresponding corrections in eqs. (4.36) and (4.37) the
  renormalized operators would not have the correct Fierz symmetry and they would mix under
  renormalization at the two-loop level, i.e. gamma^(1)_{+-} and gamma^(1)_{-+} would be non-zero. The
  inclusion of E-operators restores the Fierz symmetry and removes this mixing, i.e.
  gamma^(1)_{+-} = gamma^(1)_{-+} = 0 (4.38), as we have checked by explicit calculation."
- pp. 92-93: "(iii) All three schemes preserve Fierz symmetry. ... As discussed in ref. [9] it is not
  necessary to work with schemes which preserve Fierz symmetry. On the other hand, Fierz symmetry
  prevents mixing between operators O_+ and O_- and consequently in a Fierz symmetric scheme the
  anomalous dimension matrix in the (O_pm) basis is always diagonal. ... the corrections to two-loop
  counter-terms discussed in sect. 4 are crucial for preserving the Fierz symmetry in the NDR and HV
  schemes."
- p. 98: "this mixing was crucial in restoring Fierz symmetry in NDR and HV schemes."

### What follows (inferred)

- R Gamma (x) Gamma R is exactly (same-line structure) - (reversed cross-line structure), i.e. diagram 1
  minus its Fierz conjugate, diagram 3 (their list of Fierz pairs, p. 92, and A_1 = A_3). Their one
  one-loop evanescent operator in NDR **is the Fierz-evanescent structure**, and the projection (4.21)
  **defines** it to have zero physical part. The other relation needed, X_b + X_c = (6D - 4) gamma, is
  exact in NDR. In HV they use the same E_NDR plus single-hat terms.
- A_1 = A_3 at O(eps) is the condition for no finite O_+ / O_- mixing at one loop. From their Table 1
  colour factors V(tau, sigma)(N - sigma)/8N^2, the finite O_+ -> O_- mixing is (N+1)(f_1 - f_3)/4 and
  O_- -> O_+ is (N-1)(f_1 - f_3)/4, with f_i = (1/2) dA_i/d eps. Putting Track K's HV values f_1 = 0,
  f_3 = -(2 - tau) gives (N +- 1)(2 - tau)/4: Track K's r_{+-}, r_{-+} = (N +- 1)/2 at tau = 0,
  (N +- 1)/4 at tau = 1, 0 at tau = 2 (`bw_check.py` part C). So Track K's mixing numbers are what
  Buras-Weisz's own bookkeeping gives once the projection is not the Fierz-symmetric one.
- For Delta S = 1, O_- is pure (8,1), Delta I = 1/2, and Delta I = 3/2 lives only in O_+. "No (8,1)
  admixture in the Delta I = 3/2 operator" is "no O_+ -> O_- mixing". The coefficient (N + 1) a_s in
  `results_summary.md` is 2 r_{+-}(tau = 0).

### Verdict

**Restatement plus a one-loop corollary; not an independent result.** The content "Fierz-breaking
treatment of evanescent operators makes O_+ and O_- mix; the cure is to define renormalized evanescent
operators so that they can be neglected in four dimensions and the operators have the correct Fierz
symmetry" is in Buras-Weisz (1990), with the acknowledgement to Altarelli et al. (1981) that
Fierz-nonsymmetric schemes are admissible. Later standard references (Buras-Jamin-Lautenbacher-Weisz,
Dugan-Grinstein, Herrlich-Nierste, not checked here) elaborate the same point.

What is ours and not in the paper:
1. The finite one-loop size as a function of the HV parameter: 2 r_{+-} = (N + 1)(2 - tau)/2.
   Buras-Weisz work at tau = 2 only, where it is zero, and see the effect first at two loops.
2. The remark that the flavour-symmetrized form with a single colour structure never mixes, so the
   statement is about the pair (operator form, evanescent renormalization). Buras-Weisz do not say this;
   their O_pm = (1 +- crossed)/2 at fixed Dirac ordering is exactly the "Fierzed form".
3. The lattice-matching reading (two forms identical on the lattice).

Two weaknesses of our formulation, beyond priority:
- **"Constraint" is too strong.** Buras-Weisz: "it is not necessary to work with schemes which preserve
  Fierz symmetry." Track K's last clause ("otherwise the matching is defined only for one specified
  d-dimensional form") already concedes this; the summary line "the one real constraint" does not.
- **It is not a consequence of lattice chiral symmetry.** The identity Q_3/2 = Q'_3/2 is a
  four-dimensional Fierz identity; it holds for any lattice fermion, Wilson included. The admixture O^A
  is Delta I = 1/2 in a Delta I = 3/2 operator, forbidden by isospin, a vector symmetry that every
  dimensional scheme respects. It appears only because the d-dimensional Q'_3/2 is not an isospin-3/2
  operator (its Fierzed term is not the isospin partner of the others). Chiral symmetry is used only to
  name the 8 as (8,1). So "lattice chiral symmetry forbids ..." in `results_summary.md` should read
  "four-dimensional Fierz identities (exact on any lattice) plus isospin forbid ...". This paragraph is
  my inference, not from the paper.

Recommended wording for a draft: cite Buras-Weisz (and Altarelli et al.) for the requirement; present
(N + 1)(2 - tau)/2 and the operator-form remark as an illustration for HV users, not as a new constraint.

---

## 3. Contradictions and qualifications of `trackK.tex`

No numerical contradiction found. Points to fix or qualify:

1. **"The cross-line HV numbers ... no paper in `papers/` gives a HV-NDR translation for four-quark
   operators."** Now false for VLL: Buras-Weisz give it at tau = 2 (one loop: A_i, B_pm; two loops:
   gamma^(1)). Still true for VLR, SLR, SLL, TLL.
2. **Table in Sec. 2, "same-line: gamma_5 yes / cross-line: gamma_5 no".** In Buras-Weisz the reversed
   cross-line coefficient differs between NDR and HV (A_3 = 4(1-eps)^2 against 4(1+eps^2)) because Fierz
   symmetry ties it to the same-line one (A_3 = A_1). Track K's separation is correct as algebra (tau is
   free), but in any Fierz-symmetric scheme the gamma_5 dependence of the same-line diagram is inherited
   by its Fierz-conjugate cross-line diagram. The table footnote should say so.
3. **"Chirality-violating part: only the same-line diagrams contribute."** Eq. (4.17) prints the flip
   with colour C1 + C2 + C3. Not a contradiction: E_NDR = -(1/2)(C2+C3)(X_a - X_c) evaluated with the HV
   Gamma contains +4 eps (C2 + C3) x flip, which cancels the C2, C3 part. Direct projection: flip
   content of X_a is -8 eps, of X_b and X_c zero (`bw_check4.py`). The net flip is C1 only, as in Track K
   and Naterop-Stoffer. A reader comparing with (4.17) will stumble here; one sentence is warranted.
4. **"HV tau = 2" in the verdict (b) table is "the Buras-Weisz HV scheme"**; say so. It is the only HV
   convention with a published two-loop anomalous dimension for these operators.
5. **Summary item 5(b) / (c), "Fierz-evanescent constraint"**: add the citation and soften, per Section 2.
6. Sec. 6 "From memory, not sourced: ... Buras-Weisz 11 and 7": now sourced. The Delta I = 1/2 factor:
   p. 96 has "This enhancement is, however, too small to reproduce the observed value [approx] 20" (the
   symmetry sign before 20 is garbled in the text layer; I did not verify it on the image).

Not reproduced in the paper as printed (does not affect any result): the last bracket of (4.17),
"-4 C2 (g~_tau g~_rho g^_mu g5 (x) g~^tau g~^rho g^^mu g5 + 2 g^_mu (x) g^^mu - 2 g^_mu g5 (x) g^^mu g5)".
On explicit tensors at D = 6, 8 the C2 remainder is -4 g~_tau g~_rho g^_mu (x) g~^tau g~^rho g^^mu
(no gamma_5), which equals -4 (first term + 4 g^ (x) g^ - 4 g^ g5 (x) g^ g5): coefficients 4, -4 where
the paper has 2, -2 (`bw_check3.py`). The difference is evanescent with zero projection, so A_2 and
everything downstream are unaffected. Either a misprint or a convention I did not identify. The C1 and C3
lines of (4.17) hold exactly.

---

## 4. New status of the "remain unsourced" rows

Track K referee table:

| Row | New status |
|---|---|
| Cross-line HV eps-coefficients -2 tau, -2(2 - tau); off-same-line entries of Delta r | **Sourced at tau = 2**: (4.11), (4.12) with (4.21), pp. 86-88; VLL Delta r(tau = 2) follows, and is confirmed at two loops by (5.2), (5.3). tau = 0, 1: still prescription only (tau = 1 identified with a double-trace projector by my check, no literature source). |
| Delta r for VLR, SLR, SLL/TLL (HV) | Still unsourced. The paper treats (V-A)x(V-A) only. |
| Delta r_5 (5x5), B_K = 16/3, 6, 20/3 | VLL entry at tau = 2 (20/3) sourced by inference: A_1 of (4.11) and (5.5), (5.6). 16/3, 6 and the other four rows still unsourced. |
| tau = 0 as "the Naterop-Stoffer scheme" for Fierz-related quantities | Still not established. Not addressed by the paper. |
| Di Noi: absence of cross-line shifts | Still unexplained. Not addressed (Buras-Weisz's HV has D-dimensional gluon vertices). |
| RI' C_m, C_T | Still unsourced. Not in the paper. |
| Buras-Weisz 11 and 7; HV = tau 2 | **Sourced**: (5.5), (5.6), p. 95; tau = 2 from (4.11), (4.12), (4.21), recomputed. |
| LO anomalous dimensions beyond VLL | Still memory. VLL now has a primary source: (2.20), (2.21), p. 71. |
| One-loop SMOM/RI coefficients of 2411.19861 | Unchanged. |
| "What the lattice collaborations use" | Unchanged. |
| Referee: LO penguin mixing 4/3; Delta I = 1/2 enhancement | 4/3: still memory (penguins excluded: "The penguin operators are not included since we consider the massless quark limit", p. 69). Factor about 20: p. 96, subject to the reading caveat above. |

Track D referee table (M3):

| Row | New status |
|---|---|
| B_pm with 11 (NDR), 7 (HV) | Sourced: (5.5), (5.6). |
| HV = tau 2, and the 4 C_F term in item 5 | Sourced. The 4 C_F same-line term does not enter B_pm (p. 80, diagrams 1 cancel); it appears as gamma_J^(1) = 4 C_F beta_0 (5.1). |
| 16 - 4 eps "Buras-Weisz" | Sourced in the original: A_2 = -4(4 - eps - eps^2) (4.12); 4 - 8 eps is A_3 = 4(1 - eps)^2 (4.11). |

Asked for and not in the paper: pseudoscalar 8 C_F; an explicit finite factor 1 - 4 C_F a_s; any
statement about chiral multiplets, (27,1)/(8,1), or lattice.

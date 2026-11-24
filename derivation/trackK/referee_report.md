# Referee report on Track K (`derivation/trackK/trackK.tex`, `calc/trackK/`)

Referee code: `calc/refK/` (`run_all.sh`, about 2 min; outputs `rk?_output.txt`). It shares nothing with
`calc/trackK/kengine.py` or `calc/trackD/`: explicit Kronecker-product gamma matrices in D0 = 4..12,
trace projections, exact interpolation in n = d - 4 with a held-out point, own Feynman-parameter integrals.
The author's five scripts were rerun in a scratch copy (37 s, all `ok`); outputs are identical to the
stored ones except for dictionary ordering in four lines of `k1_output.txt`.

Labels: **FATAL / MAJOR / MINOR / CONFIRMED**. "Memory" marks statements of mine that have no source in
`papers/`.

## Bottom line

No numerical error found. Every number I recomputed agrees with the author's. All four literature
comparisons (claims 1 to 4) are real, like for like, and not circular. No FATAL finding.

Three things need fixing, all interpretive:

1. Verdict (b) is right in the letter and wrong in emphasis (M1). In a Fierz-breaking scheme the MS-bar
   image of the lattice (27,1) operator is pure (27,1) only if the d-dimensional operator is written
   flavour-projected with one colour structure. Written in the 4D-equivalent colour-crossed form it
   acquires a finite (8,1), Delta I = 1/2 component of (N+1) a_s (HV, tau = 0). That is a constraint
   practitioners need, and the note argues it away.
2. The B_K number "16/3 at tau = 0 (Naterop-Stoffer convention)" is not Naterop-Stoffer's scheme (M2).
3. Track D's Q1 number is a same-line part, not the full difference (M3).

---

## A. Literature comparisons

### A1. 2411.19861 (Gorbahn, Jaeger, Kvedaraite): CONFIRMED

Source, `draft.tex` l. 557-563:

    E_1^s = \gamma^\mu \gamma^\nu \gamma^\rho P_L \otimes \gamma_\mu \gamma_\nu \gamma_\rho P_L - ((D-10)D+8) Q^s, \label{eq:E1}
    E_3^s = ... -(D-2)(D((D-26)D+152)-128) Q^s, \label{eq:E3}

- **The misprint in eq:E1 is real.** At D = 4, (D-10)D+8 = -16 and the 4D value of
  g^3 (x) g^3 on LL is +16 (`rk2` section 6), so the printed E_1 tends to 32 Q. Explicit traces at
  D = 4, 6, 8 give Pi_mu[g^3 (x) g^3]/Pi_mu[Q] = -((D-10)D+8), so the evanescent combination needs
  `+ ((D-10)D+8) Q^s`.
- **The paper is internally consistent with the corrected sign.** Its own G_3^s and G_2^s (l. 582-592)
  carry the same gamma^3 structure with `+ (D (D-10) + 8) p_1 \cdot p_2 Q^s` and
  `+ (D (D-10) + 8) p_1^2 p_2^2 Q^s`. The pole equation of app:olc also needs E_1 -> 0 at D = 4 for the
  coefficient of Q to be the LO anomalous dimension. Eq:E3 as printed is right (checked at D = 6, 8;
  expansion 256 - 224 eps as in eq:evabasisBG).
- **Finite constants.** Source l. 2700:
  `Z_{E_1Q}^{(1,0)}&=24\left(2\,C_F + 1 -\frac{1}{N_c}\right), &Z_{E_2Q}^{(1,0)}&=48 \left(1 - \frac{1}{N_c} \right)`.
  My insertion of E_1^s (corrected sign) into the five diagram classes gives eps-coefficients
  96, -96, -96, 0, 0 for a, b, b', c1, c2, with the O(eps^0) term vanishing in each. With colour this is
  24(N-1)(N+2)/N for E_1 and 48(N-1)/N for E_2. Both agree for all N.
- **Pole structure** (2C_F + 3/N) O - 3 Ot at xi = 1 reproduced, equal to
  `(2C_F \xi - 3(1 - 1/N_c)) Q - 3 E_F` of l. 2631-2633.
- Like for like: NDR, a_s = alpha_s/4pi, Greek scheme through Pi-projections (B_3 -> 1 + eps/3 - 2 eps^2/3,
  identical to BMU at O(eps)), E_F = Qt - Q.

**MINOR m1.** The paper prints the finite constant with the same sign in the matrix element
(`+ 24(...)\langle Q \rangle`, l. 2672) and in Z^{(1,0)}, whereas its pole constants are minus the poles
(Z_{QE_1}^{(1,1)} = -1/2N_c against +1/2N_c in the amplitude). What the author and I reproduce is the
matrix-element constant. Say "finite part of <E_1>" in the note, not "Z^{(1,0)}".

**MINOR m2.** The paper never defines E_1, E_2 at operator level. "E_1 has the colour of Q, E_2 is colour
crossed" is inferred from eq:evabasisBG. It is the only assignment that reproduces both constants.

### A2. 2208.10513 (Aebischer, Pesut): CONFIRMED by reading; VLL part recomputed

- Greek identities, App. app:greek, e.g. `=4(4-a_2\epsilon)`, `=4(1-2 a_3\epsilon)`, `=4(1-2a_1 \epsilon)`
  with a_i = 1. Recomputed: 16 - 4 eps for the same-order structure fixes B_3 -> (1 + eps/3) V, and the
  reversed structure then gives 4 - 8 eps. The identities are mutually consistent, and the sum rule
  X_b + X_c = (6d-4) V holds.
- Tables tab:scalar and tab:tensor: I compared all sixteen N-dependent entries in the TeX against
  `k1_output.txt` by eye (e.g. `\frac{44-14N_c^2}{N_c}`, `-30`, `\frac{N_c^2-6}{8N_c}`, `\frac{5}{8}`,
  `-36`, `\frac{44-8N_c^2}{N_c}`, `\frac{2-N_c^2}{2N_c}`). All match. The zeros of tab:V4quark (first row)
  and tab:SLR match. I did not recompute the SLL/TLL sector.
- Not circular. The Greek identities are the input and the table entries are the output. The table
  comes from the same paper as the identities, so this validates the author's diagram classes, colour
  factors and signs, not the scheme.

**MINOR m3.** App. app:loop prints the same-line rule as `\gamma_\mu\gamma_\nu \Gamma_1 \gamma^\mu\gamma^\nu`
(same order), which differs from the physical reversed order at O(eps) (4 + 4 eps against 4 - 8 eps for a
vector). The note cites that appendix as the source of its rules but uses the reversed order, which is
correct and is what the paper's own Greek identity uses. Say so.

### A3. Naterop-Stoffer delta_chi, "56 coefficients": CONFIRMED

- File: `papers/2310.13051_Naterop/src/anc/counterterms/finiteCountertermsSymmetryBreakSingleInsertions.txt`,
  e.g.

      \[Delta]\[Chi][LV8LLud[fm2_, fm1_, fm4_, fm3_]] -> (CF*g^2*FCHN[{FFA[LV1LRuddu]}, fm2, fm3]*FCHN[{FFB[LV1LRuddu]}, fm4, fm1])/(4*Pi^2) + ...
      \[Delta]\[Chi][LV1LRud[...]] -> -1/8*(CF*g^2*FCHN[{FFA[LS1RRuddu]}, fm2, fm3]*FCHN[{FFB[LS1RRuddu]}, fm4, fm1])/(Nc*Pi^2) - ...

- **The count is real.** My own parser finds exactly 56 non-zero g^2 coefficients in the ten vector
  ud-type rules, and none in the scalar ud rules (LS1RRud and so on), as predicted.
- **Not circular.** The author's script has no fitted quantity. The inputs are the closed form Phi
  (finite flip -2 x colour per chiral current, -4 x colour per density), explicit Dirac (x) colour tensors
  for the operator basis, and the rule delta_chi(L_t) = -M_ts, which is "counterterm cancels loop". The
  one convention that could flip signs, the Fermi sign of the uddu ordering, is fixed by the 4D Fierz
  identities quoted in `Scheme.tex` eq. ChiralFierzIdentitiesD4. Parsing replaces FFB by 1 and ignores
  flavour-index placement; I checked the index pattern (target [p r s t] against source [p t s r] for
  uddu) and it is consistent.
- **First-principles spot check** (`rk3`, symbolic N). From my own flip (-2, -4), Fierz and colour algebra
  done by hand, twelve coefficients agree with the file for all N:

  | target <- source | value |
  |---|---|
  | V1LLud <- V1LRud | 2C_F |
  | V1LLud <- V1LRuddu | 2C_F/N |
  | V8LLud <- V1LRuddu | 4C_F |
  | V1LLud <- V8LRuddu | -(N^2-1)/2N^3 |
  | V8LLud <- V8LRuddu | 1/N^2 |
  | V8LLud <- V8LRud | -1/N |
  | V1LRud <- S1RRuddu | -2C_F/N |
  | V8LRud <- S1RRuddu | -4C_F |
  | V8LRuddu <- S8RRud | -1/N^2 |
  | V1LRuddu <- S8RRud | (N^2-1)/2N^3 |
  | semileptonic vector | 2C_F |
  | semileptonic scalar | 4C_F |

  The semileptonic tensor rule is `0`.
- Semileptonic source in print, 2507.08926 `Results.tex` l. 28-32:
  `\delta_\text{fin}^\chi( L^{V,LL}_{\nu d} ) = 2 \{ e^2 q_d^2 + g^2 C_F \}_1 L^{V,LR}_{\nu d}`.

**MINOR m4.** "112 coefficients" double counts. It is the same 56 entries at N = 3 and N = 2. Coverage
is the ud-type sector only; same-flavour rules (LVLLuu, LV1LRuu and so on) and the B-violating rules were
not compared. State both.

### A4. Track D's numbers, the "delta-tilde chi" display, Di Noi: CONFIRMED with a relabelling (M3)

- **The diagonal term is omitted on purpose.** 2507.08926 `Results.tex` l. 33: "These finite
  renormalizations are minimal in the chiral basis, i.e., we do not include finite symmetry-preserving
  counterterms ... our renormalized operators in the HV scheme are not in direct correspondence to the
  properly normalized conserved currents." The modified
  `\widetilde\delta_\text{fin}^\chi(L^{V,LL}_{\nu d}) = 2\{...+ g^2 C_F\}_1 (L^{V,LR}_{\nu d} - L^{V,LL}_{\nu d})`
  follows (l. 34-37). No rule among the 90 in the ancillary file has a diagonal term (own scan). The
  reason is a scheme choice: delta_chi is defined to contain only symmetry-breaking terms. Its cost,
  stated by the authors, is a non-vanishing two-loop anomalous dimension of the vector operator.
- The diagonal part of delta-tilde, -2C_F a_s per quark current, equals minus my r^HV - r^NDR = +2C_F
  per chiral current. Like for like: a counterterm on the coefficient against a matrix element, with
  opposite signs as it should be.
- **Di Noi `shifts.dat`** (stated in `main.tex` l. 448 to be NDR - BMHV). Lines read:
  `- (g3^2*WCOqq1[mif1, mif2, mif3, mif4])/(3*Pi^2)` = -4C_F a_s;
  `+ (g3^2*WCOqu8[mif1, mif2, mif3, mif4])/(24*Pi^2)`;
  `- (2*g3^2*WCOquqd1[...])/(3*Pi^2)`; `- (g3^2*WCOlq1[...])/(6*Pi^2)`;
  alphaOlu <- `(g3^2*WCOlq1[...])/(12*Pi^2)`; alphaOdd <- `WCOqd8` with 1/1152 and -1/384.
  These match the author's table.
- **Their BMHV does have a four-dimensional gluon vertex** (l. 225: "we define the regularized action in
  BMHV prescription with purely four-dimensional gamma matrices ... except in the fermionic kinetic
  term"). My engine with a 4D vertex gives diagonal eps-coefficient 0 (so NDR - BMHV = -2C_F per
  current, the same as HV) and flip -C_F (half of HV), as the author says (`rk2` section 5).
- **Limits of this comparison**: N = 3 only, a scheme variant, and colour and symmetrisation factors
  supplied by hand in `k4_literature.py`. It supports the same-line colour structure and nothing else.

---

## B. Independent recomputation

| Quantity | Author | Referee (`calc/refK`) |
|---|---|---|
| Vertex, pole; MS-bar finite, units C_F a_s: S | xi+3; 2xi+4 | same |
| P (HV) | xi+3; 2xi+12 | same |
| V perp / par | xi; xi / -xi | same |
| A perp / par (HV) | xi; xi+4 / 4-xi | same |
| T, T g5 (both structures) | xi-1; 0 | same |
| HV - NDR: A, P, T g5 | 4, 8, 0 | 4 (both structures), 8, 0 (0), xi independent |
| c_S = c_P | 4 + xi | 4 + xi |
| c_T | -xi | -xi (each component and the trace projector) |
| c_A after Z_5, c_P after Z_5^p | 0, 4 + xi | 0, 4 + xi |
| HV same-line structure of V_LL | (n^2+4) V_LL + 4n V_RL | same |
| HV cross-line eps-coefficients: b; c | -2 tau; -2(2-tau) | same |
| Delta r VLL, tau = 0 and tau = 1 | matrices of Sec. 4 | both reproduced |
| Track D, same-line NDR - HV | -4C_F Q2; -2(Q2 - Q1/N) | same |
| B_K | (N-1)(2N+2+tau)/N; 16/3, 6, 20/3 | same |
| r_+-, r_-+ (HV tau = 0, 1, 2) | (N+-1)/2, (N+-1)/4, 0 | same |
| Penguin: open NDR/HV; g5-odd trace | 1 - eps; 0 | same |

- **RI' condition used** (`rk1`): Z_q from the p-slash part of S^-1, trace projector on the tree
  structure, C_Gamma = 1 + C_F a_s (f_Gamma - f_Vperp), with the vector Ward identity at q = 0 supplying
  the self-energy. Check: f_Vpar - f_Vperp = -2 xi, as the Ward identity requires.
- **HV decomposition** (`rk2` section 2). I did not assume the split into bar and hat parts. I projected
  the full d-dimensional structures on (4D operator basis) x (hat rank 0, 1, 2). The rank-1
  (single-hat) pieces are 8 S_LL - 2 T_LL for b, 8 S_RR - 2 T_RR for b', and 8 S_LR, 8 S_RL for c1, c2.
  The rank-2 coefficient is +-2 V_LL. This confirms the note's footnote: the only way a prescription
  could move V_LL into another chirality sector is by giving single-hat structures a physical part.
- **B_K decomposition.** Delta r = 4C_F (same-line) + tau (N-1)/N (cross-line). At tau = 0 and N = 3,
  16/3 = 2 x (2C_F) x 2 = 4C_F. The arithmetic of "all of it the current normalization" is right. See M2
  for the wording.

**MINOR m5.** c_V = 0 "by Ward identities" for general xi holds only for the transverse projector. With
the usual gamma_mu-trace projector I get c_V = -xi/2, and c_A (HV, poles only) = 4 - xi/2. The table in
Sec. 3 mixes projectors: transverse for V, trace for T. State the projector, or restrict the table to
Landau gauge where the distinction disappears.

---

## C. The verdicts

### (a) "No unique chirally symmetric scheme": CONFIRMED, two wording points

The statement is correct and close to a truism: MS-bar-type schemes that respect a symmetry differ by
finite renormalisations commuting with it. The one-loop content is right: the flips are fixed uniquely and
are what delta_chi subtracts; the rest is block diagonal.

**Penguins** (`rk4`), reproduced:
- The gamma5-odd closed trace vanishes. The closed insertion is identical in HV and NDR.
- Open (V-A)x(V-A): NDR = (1 - eps) x HV, both transverse. HV open equals the Fierz image of the closed
  one including the loop sign.
- Open (V-A)x(V+A): zero in both. The note does not say this; add it.
- Hence <O>^NDR - <O>^HV = -(pole coefficient) per open contraction. This is the textbook Delta S = 1
  scheme dependence: constant terms of penguin insertions present in NDR and absent in HV (the -2/3 in
  the NDR initial condition of the QCD-penguin coefficients; memory, the Buras et al. papers are not in
  `papers/`).
- **A cross-check the author did not use.** Di Noi's file has
  `alphaOqu8 -> (g3^2*KroneckerDelta[mif3, mif4]*WCOqq1[fl1, mif2, mif1, fl1])/(24*Pi^2)`, an open
  contraction, and no closed-contraction term `WCOqq1[.., fl1, fl1]`. With the LO mixing of a
  current-current operator into the octet (V-A)xV operator, gamma = 4/3 (the familiar
  (-2/9, 2/3, -2/9, 2/3); memory), the pole is -(2/3)/eps and NDR - HV = +2/3 a_s. Size and sign agree.
  The penguin statement therefore has an external check, modulo that one remembered number.

**MINOR m6.** "One may choose to normalize products of currents with Larin's constant (delta-tilde chi of
2507.08926); that is a convention, not a Ward identity." For the operator that 2507.08926 writes it for
(neutrino current times quark current) the quark current is a symmetry current and its normalisation is
fixed by a Ward identity; this is what Naterop-Stoffer mean by "properly normalized conserved currents".
The sentence is true only for four-quark operators. Split the two cases.

### (b) "Lattice chiral symmetry does not constrain the evanescent prescription": OVERSTATED (M1)

What is right:
- No prescription acting on gamma5-free strings changes chirality content (confirmed by the rank
  decomposition above).
- (8,1) against (8,8) is decided by field chirality and flavour traces, which every flavour-blind
  scheme respects.
- The LR and SLL/TLL sectors contain no pair of irreps distinguished only by a permutation symmetry.
- For a flavour tensor T in the 27, <T.O> = (r_OO + r_OOt) T.O in every scheme (`rk5`).

**Explicit test in the one sector where Fierz and flavour irreps interlock** (LL, 27 against 8). Take
the Delta I = 3/2 operator in two 4D-identical forms:

    Q32  = (sbar d)(ubar u) + (sbar u)(ubar d) - (sbar d)(dbar d)          singlet currents throughout
    Q32' = (sbar d)(ubar u) + (sbar_a d_b)(ubar_b u_a) - (sbar d)(dbar d)  one term Fierzed

With GW fermions these are the same lattice operator. In MS-bar,

    <Q32'> - <Q32> = a_s [ -2 r_-+ O^S + 2 r_+- O^A ],   O^A = ((sbar d)(ubar u) - (sbar u)(ubar d))/2

and O^A is pure (8,1), Delta I = 1/2.

| Scheme | coefficient of O^S | coefficient of O^A, the (8,1) piece |
|---|---|---|
| NDR (BMU) | 0 | 0 |
| HV, tau = 2 | 0 | 0 |
| HV, tau = 1 | -(N-1)/2 | (N+1)/2 |
| HV, tau = 0 | -(N-1) = -2 | N+1 = 4 |

So a Fierz-breaking prescription does produce finite mixing of an operator that is (27,1) on the lattice
into (8,1), forbidden by SU(3)_L x SU(3)_R for the 4D operator, unless the d-dimensional operator is
specified as flavour-projected with a single colour structure. The author's reply, that the fixed-topology
operator is not an irrep and the mixing is an evanescent matrix element, is correct. It is also exactly
the constraint:

> The MS-bar operators obey the 4D identities that the lattice operators obey exactly (Fierz reduction of
> the Delta S = 1 basis from ten to seven operators, colour-mixed forms of the (27,1) and (8,8)
> operators) if and only if Fierz-evanescent operators have zero physical matrix element. Otherwise the
> matching is defined only for one specified d-dimensional form of each operator.

Because the Delta I = 1/2 amplitude is much larger than the Delta I = 3/2 one (a factor of about 20;
memory), a coefficient of 4 a_s on the wrong form is not a small effect. "Convenient, not selected"
undersells this. Rewrite (b) as: no constraint on chirality-preserving block-diagonal constants, a real
constraint on the pair (operator form, Fierz-evanescent renormalisation).

### (c) "Already standard practice; the GW viewpoint adds nothing": fair on the first half, too strong on the second

- "Standard practice" is fair for B_K: 2411.19861 uses NDR, Pi-projected (Greek) evanescents and
  E_F = Qt - Q. The claim about "the lattice collaborations it cites" was not checked against any source
  and should be marked as such.
- "Adds no constant and removes none" is right. Worth stating for practitioners:
  1. With GW fermions the lattice side is exactly chirally and Fierz symmetric, so every scheme artefact
     in the chain is on the continuum side. That list is finite: Larin-type normalisations
     (2C_F a_s per chiral current, 4C_F a_s per density in HV), flips (removed by delta_chi), cross-line
     eps-coefficients, treatment of E_F, open-penguin constants.
  2. The chain: lattice -> RI-SMOM (4D projectors) -> NDR with Greek evanescents and E_F renormalised to
     zero; HV only where gamma5-odd traces force it, and then with delta_chi plus the current
     normalisation.
  3. Sizes: the pure normalisation artefact 4C_F a_s = 16/3 a_s on a current-current operator is larger
     than every one-loop conversion coefficient of 2411.19861 Table tab:twoloop (-2.45 to +2.21).
  4. The operator-form caveat of M1.

  The note has most of this. The verdict sentence should not read as "nothing to say".

---

## D. Findings

### FATAL
None.

### MAJOR

**M1. Verdict (b) is overstated.** See C(b). The constraint on (operator form, Fierz-evanescent
renormalisation) must be stated, with the explicit (27,1) -> (8,1) coefficient.

**M2. "tau = 0 (Naterop-Stoffer convention)" for B_K and Delta r_5 is not their scheme.** tau = 0 is
their reading of the hat-hat structures (eq. EvanescentFourFermionStructures, verified). Their scheme
also has Fierz-evanescent operators E^(F1), E^(F2) (eq. FierzEvanescents) with finite compensating
counterterms delta^ev_fin, and they remove Fierz redundancy in the 4D basis. The author's
Delta r_5 = Delta r_OO + Delta r_OOt F with E_F renormalised to zero is the author's own convention
(admitted in the weak points, but the summary and the B_K sentence attribute 16/3 to the Naterop-Stoffer
convention). In addition, "the whole difference is the current normalization 4C_F" is true only as a sum:
the four cross-line diagrams contribute (tau-2)/2, (tau-2)/2, (tau+2)/2, (tau+2)/2 times (Ot - O/N)/2
relative to BMU. They cancel at tau = 0 on the O row only. On the Ot row the cross-line remainder is
-O + N Ot. Rephrase as "at tau = 0 the cross-line HV - BMU terms cancel on the colour-singlet operator".

**M3. Track D's second number is a same-line part.** -4C_F Q2 and -2(Q2 - Q1/N) are reproduced as the
class-a difference at equal cross-line prescription. The full difference is

    <Q2>^NDR(BMU) - <Q2>^HV(tau) = -[(2N^2-2-tau)/N] Q2 - tau Q1
    <Q1>^NDR(BMU) - <Q1>^HV(tau) = -[(tau+2)/2] Q2 - [(N^2-2)(tau+2)/2N] Q1

For Q2 at tau = 0 this coincides with -4C_F Q2. For Q1 it does not for any tau. The note says "same-line
part" in Sec. 4(2), but the summary and the claim "Track D's two numbers are confirmed" do not. Label
them.

**M4. Cross-line HV numbers remain prescription against prescription.** I reproduce them for VLL. That
confirms the algebra, not the scheme: nothing in `papers/` gives an HV-NDR translation for four-quark
operators. Di Noi's file cannot serve. With a 4D gluon vertex their BMHV cross-line structures are
exactly four-dimensional (16 V_LL and 4 V_LL, no eps term; `rk2` section 5), yet no NDR reduction
obeying X_b + X_c = (6d-4)V has vanishing eps-terms in both orderings, and the file has no
singlet-octet shift. Either their NDR reduction treats the two orderings as independent evanescent
structures (an over-complete evanescent basis) or the shifts are missing. The author's "unexplained" is
accurate. Until resolved, the Di Noi comparison supports same-line and open-penguin terms only, and the
note should not suggest more.

### MINOR
m1 to m6 above, and:

- **m7.** "Poles are identical in the two schemes for all ten operators" and the VLR, SLR, SLL/TLL
  blocks of Delta r were not recomputed by me (VLL only).
- **m8.** Locality of the HV - NDR difference at the SMOM point is an argument, not a computation. That
  is acceptable at one loop, and the note says so.
- **m9.** Sec. 4(2): "thirteen entries agree" includes entries whose colour and symmetrisation factors
  were typed in by hand. Call it a consistency check.

### CONFIRMED
- Claim 1 (A1, A2), including the misprint.
- Claim 2, all numbers, with projector caveat m5. Larin, `main.tex`:
  `Z_5^{ns} = 1 + a ( - 4C_F ) + ...` (eq. z5), `Z_5^p = 1 + a ( - 8C_F ) + ...` (eq. z5p),
  `a=\frac{\alpha_s}{4\pi}`.
- Claim 3 (56 coefficients; 12 from first principles for all N).
- Claim 4 as same-line statements; delta-tilde chi; Di Noi same-line entries; the deliberate omission of
  the diagonal term.
- Claim 5: VLL matrices at tau = 0 and 1, d(Delta r)/d tau for VLL, the B_K formula, r_+-.
  Herrlich-Nierste eq. depma read:
  `\langle \vec{Q} \rangle (a') = [ 1+ \frac{g^2}{16 \pi^2} D \cdot (a'-a) ] \langle \vec{Q} \rangle (a)`.
- Verdict (a) including penguins. The algebra of (b). The recommendation in (c).

## Verdict per claim

| Claim | Verdict |
|---|---|
| 1. NDR validation, misprint | confirmed |
| 2. Bilinears | confirmed (state the projector for c_V) |
| 3. 56 delta_chi coefficients | confirmed (it is 56, not 112; ud sector only) |
| 4. Track D numbers | confirmed as same-line parts; overstated as "<Q1> difference" |
| 5. Delta r, B_K | VLL algebra confirmed; scheme attribution overstated; other sectors and Delta r_5 unverifiable |
| 6a | confirmed |
| 6b | overstated |
| 6c | fair; "adds nothing" too strong as phrased |

## Numbers that remain unsourced

| Number / statement | Status |
|---|---|
| Cross-line HV eps-coefficients -2 tau, -2(2-tau), hence all off-same-line entries of Delta r | prescription only; VLL algebra reproduced by referee |
| Delta r for VLR, SLR, SLL/TLL (HV) | author only |
| Delta r_5 (5x5), B_K = 16/3, 6, 20/3 | author's Fierz-evanescent convention; VLL entry reproduced |
| tau = 0 as "the Naterop-Stoffer scheme" for Fierz-related quantities | not established (their E^(F), delta^ev_fin unused) |
| Di Noi: absence of cross-line shifts | unexplained |
| RI' C_m = 1 - (4+xi) C_F a_s, C_T | computed twice (author, referee), no literature source in `papers/` |
| Buras-Weisz 11 and 7; HV = tau 2 | memory, not in `papers/` |
| LO anomalous dimensions beyond VLL | memory |
| One-loop SMOM/RI coefficients of 2411.19861 (8 ln 2 - 8 and so on) | read in Table tab:twoloop, not recomputed |
| "What the lattice collaborations use" | not sourced |
| Referee: LO penguin mixing 4/3 used in the Di Noi cross-check; Delta I = 1/2 enhancement | memory |

## What must be fixed

1. Rewrite verdict (b) and summary item 5(b) along C(b). Add the Q32 against Q32' example and the
   statement of the Fierz constraint.
2. B_K: drop "Naterop-Stoffer convention" as a label for 16/3, or read their eq. FierzEvanescents and
   `finiteCountertermsEvan*.txt` and show the Fierz-evanescent treatment coincides. Reword "all of it
   the current normalization".
3. Label Track D's numbers as same-line parts and give the full prescription-dependent differences.
4. State the RI' projector; correct "c_V = 0 (Ward identities)" for xi != 0.
5. Sec. 5(a): split semileptonic (Ward identity) from four-quark (convention). Add the open LR penguin
   and the Di Noi open-penguin cross-check.
6. "112" -> 56 (two values of N). State coverage.
7. Misprint paragraph: cite the paper's own G_3^s as the internal evidence. Refer to the finite part of
   <E_1>, not to the sign of Z^{(1,0)}.
8. Keep "Status: unsourced" on the cross-line part, and say explicitly that the Di Noi file gives no
   support there.

# Referee report, Track M (`derivation/trackM/trackM.tex`, code `calc/trackM/`)

Referee code: `calc/refM/` (`run_all.sh`, about 7 minutes, one kernel, under 0.5 GB). Outputs are the `.out` files there.
Labels: FATAL / MAJOR / MINOR / CONFIRMED. There is no FATAL finding.

## Verdict in one paragraph

Every number in the note was reproduced with independent gamma algebra, averaging, generator and counterterm
bookkeeping: `k1 = 4/3`; the four two-loop BMHV pieces `8/3`, `2/3 (1-xi)`, `4 xi/3`, `-(2/3)(5+xi)`, total `k2 = 0`
for all `xi`; the reading-point numbers `16`, `0`, `4`, `-2`. The special-point method is sound, and the
identification `K = A` (amplitude at `(p1,-p1,0)` equals the breaking coefficient) was verified at one loop by a
separate calculation with two independent momenta, sign included. The literature quotations are accurate apart from
small slips. What is wrong with the note is interpretation: "k2 = 0 fixes the counterterm" and "BMHV is not
unavoidable" are both stated more strongly than the calculation supports (MAJOR 1, MAJOR 2), and the two-loop
identification `K2 = A2` still rests on one kinematic point (MAJOR 3).

## What was and was not independent

| ingredient | author | referee |
|---|---|---|
| Dirac algebra | 4x4 Weyl matrices, chirality block, evanescent momenta set to zero by hand | 8x8 matrices in D = 6, full `gammabar^mu P_R` vertices and D-dimensional propagators, evanescent momentum components carried and checked to drop out |
| reading-point traces | symbolic formula `tr5` (sum over subsets, d-dimensional `trD`) | explicit `g5 = i g0g1g2g3` matrix at the slot; contraction over 2 explicit + (d-6) spectator evanescent directions |
| transverse averaging | pairing/Weingarten linear system | sequential sphere averages (Beta/Dirichlet moments); checked against the isotropic-tensor formula |
| orderings, routing, projection | `types2`, `projEps` | own `ltypes`, `projEpsR` |
| counterterm insertions | factor `qbar^2/D` | explicit matrix `qslash.qbarslash.P_R.qslash` |
| Feynman rules and normalisation | Track H rules | re-derived (Sec. A.0), same result |
| scalar two-loop integrals | `m_engine.wl` | **same formulae, reused** (`rm_int.wl`), as the brief allows after checking |
| kinematic point, frame `p = (P,0,0,0)` | | **same** |

The reused integral block was checked in `rm0_intcheck.wl`: `F[1,1,1,1,1] = 6 zeta3`, and three IBP identities that
the construction does not use (right-triangle rule, `d/dk.k`, `d/dk.(k+p)`) on 27 index sets with positive, zero and
negative indices, all satisfied through `O(eps^0)`. This is a check of the formulae, not a second implementation: an
error common to all three identities would not be seen. The whole referee chain reproduces a published
gamma5-even number, the two-loop BMHV photon coefficient `(17+5 xi)/48` of 2312.11291 with pieces `1/8`,
`-47/144 (1-xi)`, `-xi/3`, `(5+xi)/9`, and the two-loop QED `p.Pi.p = 0` (`rm1_validation.out`).

## A. Recomputation

### A.0 Rules (re-derived)
Vertex `i e Y gammabar^mu P_R`, fermion `i qslash/q^2`, photon `-i(g - (1-xi) r r/r^2)/r^2`, closed loop `-1`,
`D = -q^2`, measure `d^dk/(i pi^(d/2))`:
- one loop: `(ie)^3 i^3 (-1) = +e^3` and `Prod q^2 = -Prod D`, so `i Gamma = i a e Tr Y^3 (-Sum Int tr/Prod D)`.
- two loops: the extra factor is `(ie)^2 i^2 (-i) (i/16pi^2) / (q^2 q^2 r^2) = -a/(D D D5)`, and 4! orderings count each
  diagram twice, so `i Gamma = i a^2 e Tr Y^5 (+1/2) Sum IntInt tr{g + (1-xi) r r/D5}/(Prod D D5)`.
- kinetic counterterm `c psibar i dbarslash P_R psi` on a line: `(i qslash/q^2)(i c qbarslash P_R)(i qslash/q^2)
  = (i/q^2)(c qslash qbarslash P_R qslash / D)`.
These agree with the author's rules.

### A.1 One loop: CONFIRMED
`k1 = 4/3 + eps(26/9 - 4L/3)`; kinetic-insertion sum `-4 + eps(-10 + 4L)` (`rm2_bmhv.out`). Same sign as the author in
the same convention, with `P_R` inserted as an explicit matrix (no block selection).

Thesis, `Eq:GhostDoubleGaugeBoson_1-Loop-GeneralAbelianTheory` (App., line 769 ff.):

    i (Delta-hat . Gamma)^{(1)}_{B_nu(p2) B_mu(p1) c(q)} = - (i g^3/16 pi^2) (4/3) (Tr Y_R^3 - Tr Y_L^3) epsbar^{mu nu rho sigma} pbar_{1,rho} pbar_{2,sigma} = 0

with `Eq:STI-QAP-BBc`: `q^rho Gamma_{B^rho(q) B^nu(p2) B^mu(p1)} = i (Delta . Gamma)_{B^nu(p2) B^mu(p1) c(q)}`,
`eps^{0123} = +1`, `gamma5 = i g0g1g2g3`, all momenta incoming. Hence
`q_rho i Gamma^{rho nu mu} = +(4/3)(g^3/16pi^2) Tr Y_R^3 eps^{mu nu rho sigma} p1_rho p2_sigma`. Mine (`rm3`), renamed
to the thesis legs: `-(4/3) a e Tr Y^3 eps^{mu nu rho sigma} p1_rho p2_sigma`; with `e -> -g` this is the thesis
expression. Sign and size agree.
- MINOR: the vertex rule `-i g Y gammabar^mu P_R` is not printed in the thesis; it follows from
  `D = d + i g Y_R B P_R`. Say "inferred from the covariant derivative".
- MINOR: the note's displayed thesis equation drops the trailing `= 0`.

### A.2 Two loops, BMHV: CONFIRMED (general xi)
`rm2_bmhv.out`, full Laurent series, units `i Gamma = -a^2 e Tr Y^5 k2 eps p1`:

| piece | referee | author |
|---|---|---|
| diagrams, Feynman part | 8/3 | 8/3 |
| diagrams, coefficient of (1-xi) | 2/3 | 2/3 |
| singular c.t.: 3 vertex insertions | `-4xi/eps - 26xi/3 + 4L xi` | (sum only) |
| singular c.t.: kinetic insertions | `+4xi/eps + 10xi - 4L xi` | (sum only) |
| singular c.t., sum | 4 xi/3 | 4 xi/3 |
| finite c.t. `(5+xi)/6` on three lines | `-(2/3)(5+xi)` | same |
| total | 0 | 0 |
| kinetic coefficient left free | `k2 = -(2/3)(6c - 5 - xi)` | `c = (5+xi)/6` |

No pole and no logarithm in the diagram sum, for either gauge part; pole and logarithm of the singular counterterm
cancel between vertex and kinetic insertions. The referee code aborts if an evanescent momentum component survives
in a BMHV numerator; it did not, which confirms the author's shortcut of setting them to zero.

### A.3 The kinematic argument: sound, with one residual assumption
1. **Well defined.** At `q = 0` two fermion lines carry the same momentum, but the numerator supplies `k^2` and the
   integrals are infrared finite; this shows as the absence of poles in the diagram sum, whose only ultraviolet poles
   are removed by a counterterm sum that is itself finite.
2. **"A gauge-invariant amplitude vanishes there": true.** Differentiating `q_nu Gamma^{..nu} = 0` with respect to
   `q` gives `Gamma(q=0) = -lim q_nu dGamma^nu/dq`, which is zero unless the derivative has a pole in `q`. With
   `p1^2 != 0` there is no massless one-particle singularity; the threshold at `q^2 = 0` gives at most `q^2 ln q^2`.
   Equivalently a zero-momentum insertion is `-dS/dk`, a total derivative on a closed loop.
3. **Bose symmetry does not forbid K.** Under `1 <-> 2` at this point both `eps^{mu1 mu2 mu3 sigma}` and
   `p1 -> p2 = -p1` change sign. The statement "a Bose-symmetric `eps(c1 p1 + c2 p2 + c3 p3)` vanishes" holds for
   constants (a counterterm), not for form factors. Correct as used.
4. **What is extracted.** Not the breaking at that point: both `q_nu Gamma^{mu nu rho}` and `eps p1 p3` vanish there,
   linearly in `q`. `K` is the amplitude itself, i.e. the first-order Taylor coefficient of the breaking in `q`:
   `q_nu i Gamma^{mu nu rho}(p1,q,p3) = q_nu [K eps^{mu rho nu sigma} p1_sigma + o(1)]`, to be compared with
   `A eps^{mu rho alpha beta} p1_alpha p3_beta = -A eps^{mu rho alpha beta} p1_alpha q_beta`; so `K = A`. Only
   continuity of `Gamma` at `q = 0` is needed, not differentiability. The note's Eq. (KA) is right; its wording
   "the coefficient of the breaking structure at a point where a gauge-invariant amplitude vanishes" should say
   this explicitly.
5. **CONFIRMED at one loop by a method with two independent momenta** (`rm3_oneloop_two_momenta.wl`): exact
   algebra isolates the evanescent remainder of `qa-slash q-slash P_R qb-slash`, then a Taylor expansion with an
   auxiliary mass (legitimate because only the ultraviolet pole of an evanescent numerator contributes). For three
   random integer pairs `(p1,q)`, all sixteen components give
   `T^{mu rho} = (4i/3) eps^{mu rho nu sigma} q_nu p1_sigma`, i.e. `A = K1` in sign and size.
6. **MAJOR 3: at two loops `K2 = A2` is not verified.** Continuity at `q -> 0` is supported by power counting of
   the soft regions (one soft loop `~ q^(d-2)`, both loops soft around the vertex correction `~ q^(2d-6)`), and by the
   absence of poles and logarithms, but no two-loop calculation with two independent momenta exists, by the author
   or by me. The fallback statement in the note is correct and sufficient for the main result: `K2` is by itself a
   Ward-identity violation (item 2), so `K2 = 0` is a necessary condition, and since the breaking has a single
   structure and no counterterm, it is the whole content if continuity holds. The note should present it in that
   order and keep "one kinematic point" in the abstract-level statement.

## B. Literature and arithmetic

### B.1 Claim 1: CONFIRMED, with slips
Checked against the TeX sources.
- Paper I, lines 2141-2154: "The ghost-two gauge bosons contribution from diagrams with external fields $cAA$ turns
  out to vanish. Hence" Eq. `2LBRSTDGcAA`, `i([Delta-hat + Delta_ct^1] . Gamma-tilde)^2_{AAc} = 0`. No figure, no
  numbers, `Tr Y_R^5` never appears in Paper I.
- MINOR: Paper I's two-loop section is Feynman gauge (line 1629, "in the Feynman gauge $\xi=1$"). The note's
  "agrees with Eq. (2LBRSTDGcAA)" holds at `xi = 1` only; general `xi` is not in Paper I, and Paper II's general-`xi`
  two-loop appendix has no `cAA` equation.
- Paper II, lines 829-837: `... ^3_{A_nu A_mu c} \propto Tr(Y_R^3) eps^{mu nu rho sigma} = 0`, "which vanishes
  identically due to the anomaly cancellation condition (...), used here and in all other Green functions."
  Paper IV, line 1776: `i Delta . Gamma |^4_{B_nu(p2) B_mu(p1) c(q)} = 0`. Thesis: the same for `n <= 4`.
- Only `Tr Y_R^3 = 0` is imposed (`eq:AnomCond`; `Eq:AnomalyCancellationCondition` in II and IV). Paper IV mentions
  `Tr Y_R = 0` only for its Standard Model example (line 1954 ff.).
- No epsilon-tensor counterterm: `eq:Sfct2L`, `Eq:Sfct_2-Loop`, "There are still the same three counterterms as in
  the one- and two-loop case" (II, line 937), `Eq:Sfct-4-Loop`: three operators each.
- Odd traces in ordinary coefficients: `Eq:AfermionInv` contains `2430/3888 = 5/8` of `Tr(Y_R^5) Y_R`;
  `Eq:AfermionBreak` contains `-(1/18)(45/4) = -5/8`; `Eq:FfermionBreak` contains `(215/96 - 7 zeta3)`; Paper IV has
  `-(998/1215) Tr(Y_R^5)^2` in the four-photon pole coefficient and `Tr(Y_R^5)` terms in `Eq:Finite-FF-Break`.
- One-loop counterterms used in the calculation: `eq:Sfct1L` (I) and `Eq:Sfct_1-Loop` (II) both give
  `+((5+xi)/6) e^2/(16pi^2) Y_R^2 psibar i dbarslash P_R psi`; singular `-xi e^2 Y^2/(16 pi^2 eps)` on kinetic and
  vertex terms (`eq:SingularCT1Loop`, `Eq:Ssct_1-Loop`).
- MINOR: the `(5+xi)/6` action is `eq:Sfct1L` / `Eq:Sfct_1-Loop`; the note never cites these labels.
- MINOR: Larin's symmetrised current `sans` is the non-singlet one; the singlet current of `lhs`/`lhsres` is
  Eq. `sa`. Two Larin quotations drop words without ellipsis; the Kreimer sentence of Paper II is truncated before
  "making the traditional multiplicative renormalisation insufficient in this scheme as well".
- MINOR: "there is no self-energy diagram with this charge structure" is the author's remark, not Paper II's.

### B.2 Claim 4 arithmetic: CONFIRMED (`rm5_charges.out`)
- Standard Model, `Y = Q - T3`, one generation, 15 Weyl fermions written right-handed (doublets conjugated):
  `u_R 3x(2/3)`, `d_R 3x(-1/3)`, `e_R (-1)`, `Q^c 6x(-1/6)`, `L^c 2x(1/2)`: `Tr Y = 0`, `Tr Y^3 = 0`,
  `Tr Y^5 = -5/9`. In the normalisation `Y = 2(Q - T3)` it is `-160/9`. MINOR: state the normalisation in the note.
- `{1,5,-7,-8,9}`: `0, 0, 12600`. Correct.
- Five is the minimum **when both `Tr Y = 0` and `Tr Y^3 = 0` are imposed** (four charges:
  `Tr Y^3 = -3(a+b)(b+c)(c+a)`; brute force finds no four-charge integer solution). MINOR: the papers impose only
  `Tr Y^3 = 0`; then four charges suffice, e.g. `{3,4,5,-6}` with `Tr Y^5 = -3384`. The sentence should carry the
  condition.
- `4 a Y^2 = alpha Y^2/pi`: correct.

## C. Interpretation

### C.1 "k2 = 0 fixes (5+xi)/6": MAJOR 1, overstated
What is computed: `k2` is linear in the kinetic coefficient, `k2 = -(2/3)(6c - 5 - xi)`, so `k2 = 0` iff
`c = (5+xi)/6`. That is correct and is a real, non-trivial check in a Green function not used to fix `c`.
What is overstated:
1. **It fixes only the non-symmetric combination.** A vertex counterterm `c'` enters as `+3c' k1`, a kinetic one as
   `-3c k1`; a symmetric finite term `psibar i Dbarslash P_R psi` drops out of a closed loop. The condition is
   `c - c' = (5+xi)/6`. The thesis itself moves the term between vertex and self-energy (general-abelian chapter:
   `+((5+xi)/6) g^3 Y_R^3 psibar Bbarslash P_R psi`, and "adding the symmetric finite counterterm ... moves it to
   the self energy"). The note must say "kinetic minus vertex".
2. **It is a consistency check, not an independent determination.** Adler-Bardeen in the algebraic form presupposes
   that the identity has been restored at lower order. Once the one-loop fermion identity is restored, the two-loop
   `cAA` breaking has no counterterm to be a variation of and its anomaly coefficient must vanish with the one-loop
   one. The same one-loop defect `x = (5+xi)/6` that breaks the fermion identity is what the triangle sees three
   times (`3 x k1 = (2/3)(5+xi)`). So the triangle measures the same number through a different function. Call it
   "an Adler-Bardeen consistency check that would fail for any other value of `c - c'`".
3. **The link is not in the papers.** None of Papers I, II, IV, the thesis or 2303.09120 connects the finite fermion
   counterterm to the vanishing of the two-loop `cAA` breaking, names its charge structure, or gives a reason
   (2303.09120, line 8612: "It turns out that the ghost--double gauge boson contribution vanishes"). The explicit
   statement "the two-loop `Tr Y^5` anomaly coefficient vanishes only with the non-symmetric finite fermion
   counterterm, and equals `(5+xi)/2 a Y^2` times the one-loop one without it" appears to be new as a statement,
   implied by the general theory. The note's phrase "computed Adler-Bardeen statement" for Paper I is an
   interpretation, since Paper I does not say which charge structure its `cAA` diagrams carry.

### C.2 Claim 3: numbers CONFIRMED, conclusion MAJOR 2, overstated
Own calculation (`rm4_ndr.out`), `k2` as {Feynman part, coefficient of (1-xi)}, no poles or logarithms anywhere:

| prescription | leg 3 | leg 1 | leg 2 | one loop |
|---|---|---|---|---|
| gamma5 at the reading vertex (symmetric) | {16, 0} | {0, 0} | {0, 0} | 4, 0, 0 |
| `gamma^nu gamma5` at leg 3 | {16, 0} | | | 4 |
| "outside" (moved out of the vertex correction) | {4, 0} | {-2, 0} | {-2, 0} | |

So `k2/k1 = 4` at the reading vertex, gauge independent; Bose average `16/3`; "outside" `4 - 2 - 2 = 0`. All as
claimed.

Larin: `Z_5^{ns} = 1 + a(-4C_F) + a^2(22C_F^2 - (107/9)C_F C_A + (2/9)C_F n_f)` (`z5`);
`<A d_mu J^5_mu A> = 24 n_f a {1 + a[C_F(4) + C_A(6 + 2xi - xi^2/2)] + ...}` (`lhsres`); `rhsres` has no `C_F` term
at this order; `Z_5^s = 1 + a(-4C_F) + a^2(22C_F^2 - (107/9)C_A C_F + (31/18)C_F n_f)` (`z5s`), obtained by dividing
`rhsres` by `lhsres`. `a = alpha_s/4pi`; `lhs` is defined with `d/dq_sigma` at `q = 0`. The `C_F(4)` term is the
abelian set of diagrams computed here, so the identification of `16 = 4 x 4` with Larin's number is right, and so is
the role of the factor `1 - 4 a Y^2`.

Why "BMHV is not unavoidable" is overstated:
1. The "outside" rule is defined by hand for one topology; the author says so. It is not a scheme: there is no
   statement of what it does to self-energy insertions with overlapping structure, to two odd traces, or beyond
   two loops.
2. Leg by leg it violates the vector Ward identities (`-2`). Only the Bose average is acceptable, and that average
   was tested for one coefficient at one kinematic point.
3. Every working variant still contains a strictly four-dimensional gamma5 at one slot. The alternatives are
   therefore BMHV at a single slot plus a repair (move it out of the subdivergence, or Larin's factor), not an
   anticommuting scheme. The supported statement is: "for this coefficient there exist reading-point prescriptions
   that reproduce the BMHV value; the common one (external vertex) does not, by Larin's finite factor".
4. The step from equal `k2` to equal non-local amplitudes is tagged as conjecture by the author and stays one.
5. MINOR: the sum rule. That the sum over legs is unchanged by a local polynomial is proven (at the special point a
   polynomial shifts the three coefficients by `c1-c2`, `c2-c3`, `c3-c1`). The form `(sum of defects) x 4` is
   supported by one non-trivial instance (BMHV); for the vertex slot the "defect" 4 is defined by the result, and
   the third instance is zero. Call it an observation.
6. MINOR: the identification with "Kreimer's reading-point rule" is from memory (tagged). Kreimer's scheme is not
   in `papers/` in a form that was checked; drop the name or check it.

### C.3 Minimal correct statement for a paper
In the abelian chiral theory with BMHV gamma5 and the one-loop counterterms of 2109.11042 / 2312.11291, the two-loop
gamma5-odd three-photon function at `(p1,-p1,0)`, proportional to `Tr Y_R^5`, vanishes for every `xi`; this is the
two-loop anomaly coefficient (given continuity at zero photon momentum, verified at one loop), in agreement with
the unexplained zero of 2109.11042 at `xi = 1` and with Adler-Bardeen. The zero requires the non-symmetric finite
fermion counterterm: with kinetic-minus-vertex coefficient `c` the result is `k2 = (2/3)(5 + xi - 6c)`, so the
regularised amplitude alone carries `(5+xi)/2 a Y^2` times the one-loop consistent anomaly. With an anticommuting
gamma5 made four-dimensional at an external vertex the coefficient at that vertex is `4 a Y^2` times the one-loop
covariant one, gauge independent, which is Larin's `Z_5 = 1 - 4 C_F a_s`. `Tr Y = Tr Y^3 = 0` does not imply
`Tr Y^5 = 0` (Standard Model: `-5/9` per generation for `Y = Q - T3`).
Not to be claimed: equality of full amplitudes, a general reading-point recipe, the three-loop consequence.

## D. Verdict per claim

| claim | verdict | to fix |
|---|---|---|
| 1 literature | CONFIRMED | `xi = 1` caveat for Paper I; cite `eq:Sfct1L` / `Eq:Sfct_1-Loop`; `= 0` in the thesis equation; `sa` instead of `sans` for the singlet current; mark truncated quotations |
| 1 thesis `4/3`, sign | CONFIRMED | vertex rule is inferred, say so |
| 2 numbers (`k1`, four pieces, `k2 = 0`, all `xi`, no poles/logs) | CONFIRMED independently | the note's weak point "no second evaluation" is now closed, except that the scalar integral formulae are shared (checked by IBP) |
| 2 `K = A` | CONFIRMED at one loop with two momenta; at two loops unverified (MAJOR 3) | state the logic of A.3 items 2, 4, 6 |
| 2 "fixes (5+xi)/6" | OVERSTATED (MAJOR 1) | "kinetic minus vertex"; "consistency check"; say the link is not in the papers |
| 3 numbers `16`, `0`, `4`, `-2`, Larin | CONFIRMED independently | |
| 3 "BMHV is not unavoidable" | OVERSTATED (MAJOR 2) | replace by the statement in C.2 item 3 |
| 3 sum rule | observation; invariance of the sum is proven | retitle |
| 3 Kreimer attribution | UNVERIFIABLE here | drop or source |
| 4 arithmetic, `alpha Y^2/pi` | CONFIRMED | state `Y = Q - T3`; "five" needs `Tr Y = 0` as well |
| 4 three-loop consequence | UNVERIFIABLE (not computed by anyone here) | keep tagged as inference |

## Limits of this report
- Scalar two-loop integral formulae are shared with the author (checked, not reimplemented).
- Same kinematic point and same frame as the author at two loops; no two-loop calculation with two independent
  momenta.
- The left-handed loop and the author's `R + L = 0` check were not repeated.
- "Outside" variants "after"/"before" were not rerun separately (symmetric variant only); `gamma5 gamma^nu` at leg 3
  was run at one loop only.
- Paper quotations were located by search of the TeX sources; `Eq:AFFA` and Jegerlehner's absence of a two-loop
  computation were not checked. Three quotations (Paper I `2LBRSTDGcAA`, Larin `z5`/`lhsres`/`z5s`) were re-read
  directly.

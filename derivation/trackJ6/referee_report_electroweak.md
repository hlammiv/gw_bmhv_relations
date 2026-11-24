# Referee report: Track J6, electroweak application (first step)

Note refereed: `derivation/trackJ6/trackJ6_electroweak.tex`; worker code `calc/trackJ6/`.
Referee code (own, no worker imports): `calc/refJ6/`.

## Summary

The computed core of the note survives. I recomputed the one-loop fermion-sector breaking by a different method and reproduce the general formula, every entry of the SM table, the photon-only result, and the two CFV discrepancies. The LEFT-side number Delta r is also reproduced. What does not survive as written: the HV constant `tau/24 - 19/18` is a convention, not a result (an equally natural convention gives `tau/24 - 7/6`); the novelty of the "general-That form" and of the H-covariance proposition is overstated; one attribution to CFV is wrong; the S1/S3 numbers are KSW's and should be labelled so.

## What I computed (own code)

Method (different from the worker's Delta insertion): the background-field Ward identity at zero momentum, checked directly on the regularized Green functions.

- `Y^a = F^a - i f^{abc} B^{bc} + (dSigma/dp) T^a`, with `F` the fermion-line insertion of `gbar^mu T_chi^a`, `B = int V S V dD/dk` the background three-boson diagram at zero momentum, and `dSigma/dp` the self-energy slope. General xi, common IR mass, BMHV minus the symmetric (NDR-equivalent) reference `T_L = T_R = That`.
- `r1_wi.frm` (FORM): the three word-level coefficient lists. Internal check: `B + dSigma/dp = 0` (total derivative) holds.
- `r2_sm.py`: explicit 8x8 SM matrices (u, d with colour, nu, e), 12 bosons, structure constants in the (G, W1, W2, Z, A) basis, algebra asserted for both chiralities. Exact rational arithmetic at Pythagorean (g, g') points.
- Result: `Y_direct = -y_worker` and `[dS, T] = -x_worker` for a = G1, G4, G8, W1, W2, Z, A, both chiralities, at 6 parameter points (S0, S1, S2 twice, S3, one generic `(c_gamma, c_Z, c_s) = (2/3, -5/7, 3/11)`) plus a negative control. Poles cancel in every difference. 7/7 runs pass.
- This covers the non-commuting part of y (the `f^{abc} That^c` term and operator ordering), which the worker flagged as having no second computation. It enters for a = W with That^A, That^Z nonzero, and for a = G with c_s not 0.
- Sign chain checked independently: the loop adds `-(1/16pi^2) dS` to the kinetic term, so `K = -kappa` and `G = K T + y` have the right sign relative to the tree vertex.

Limits of my check: the test is on SM-type representations, not symbolic for an arbitrary Lie algebra. Both codes use the same realization `gammahat = gamma5 (x) Gammahat`. My first run had a line-2 trace normalization slip that affected pole terms only; fixed (`gi_(2)` inserted), finite parts unchanged.

## Verdict per claim

### 1. General one-loop formula (x, y, K, G) — CONFIRMED
- Agreement at all tested points, including the f-terms.
- That = 0 anchor against CFV eq. (LctA2), read from the TeX: CFV's fermionic term is `-(2/16pi^2)(1+(xi-1)/6) G_aa fbar gamma5 gamma^mu T^a A_mu T^a f` with `T_A = (T_R - T_L)/2` and `D = d + iAT`. In the worker's sign convention this is `G_L = +(5+xi)/6 T_L DT T_L`, `G_R = -(5+xi)/6 T_R DT T_R`. Matches.
- BM 2004.14398 has the same factor `(1+(xi-1)/6) C_2(R)` on the kinetic counterterm (BRST form). Consistent up to the usual `C_2(G)/2` difference between BRST and background field.

### 2. SM evaluation, schemes S0-S3 — CONFIRMED (112 comparisons, 0 failures, `r3_table.out`)
Checked at four points `(g, g', g_s, xi)`:
- S1: `ubar_L W d_L = (5+xi)/6 g^2(9-t^2)/36 - (8/3)g_s^2`; `nubar_L W e_L = (5+xi)/6 g^2(1-t^2)/4`; `ubar_R W d_R = -(5+xi)/27 g^2 t^2 + (8/3) g_s^2`.
- S0: gluon term `(5+xi)/6 (4/3) g_s^2` with the stated signs.
- S2 - S1: `-(11xi+4)/54 e^2`, `-(xi+2)/6 e^2`, `-(7-xi)/27 e^2`; `K_q = (1+2xi)/18 e^2`, `K_l = -(1+2xi)/6 e^2`; all eight Z entries of `a3_analyse.out` section 7.
- S3: all three W entries.
- Photon and gluon directions: `x = y = 0` in all schemes and at the generic point. Negative control gives nonzero `x^A, y^A`.
- Coset counterterms: W entries only in (u,d), (nu,e) blocks, colour diagonal; Z diagonal; K diagonal.
- Item 4 decomposition (`r5_misc.out`): photon-loop part of `ubar_L W d_L` in S2 is `-(3xi-1)/9 e^2`; W-loop shift is `(xi-1)/18 e^2`. Both confirmed.
- Count 10 vs 12: confirmed as a count in the canonical-K convention. It is convention dependent (a non-symmetric field rescaling moves K into the vertices at the price of a non-Dirac-paired evanescent kinetic term); say so.

Extra check the worker did not make: KSW's expanded coefficients (their App. `Finite_CountertermCoeffs_Expanded`) reproduce the full hypercharge and QCD parts of S1 and S3, not only `u(c)`:
- `ubar_L W d_L`, S3, g'^2 part: KSW `-(1+5xi)/216`; ours with canonical K `-(27xi+39)/216`; difference `(11xi+19)/108 = (k_u+k_d)/2`, i.e. exactly the non-canonical K. Agreement.
- `nubar_L W e_L`, S3: KSW `(3xi-9)/24 g'^2`; ours `-(3xi+15)/24 + (1+xi)/4`. Agreement.
- `ubar_R W d_R`: KSW `u_QED g'^2 Y_u Y_d + u_QCD g_s^2 C_F`; at c = 1 gives `-4/9 g'^2 + 8/3 g_s^2`. Agreement.
- Only difference: the SU(2) part, KSW `-(5+xi)/6 C_2(F_L) g^2` against `+(5+xi)/6 g^2/4` here, i.e. `(5+xi)/6 g^2 C_A/2`. This is the BRST versus background-field difference; not checked by computing ghost diagrams.

### 3. CFV eq. (ctSMPeven) — CONFIRMED on arXiv v1
- (i) No g_c^2 terms, although `G_aa T^a A T^a` in their (LctA2) sums over gluons and gives `C_F g_c^2` on the quark W and Z couplings. KSW have these terms.
- (ii) Right-handed entries have the opposite sign to CFV's own (LctA2): from (LctA2), `ubar_R W d_R` is `+g^3 2t^2/(9 sqrt2) /16pi^2`, printed `-`. Same for `Z u_R, Z d_R, Z e_R`. Left-handed entries agree. KSW's sign agrees with ours.
- Caveat: arXiv has only v1 (checked). The published version, JHEP 02 (2023) 244, was not checked.

### 4. H-covariance
- One-loop instance (photon, gluon: no breaking; coset counterterms covariant): CONFIRMED.
- Proposition, background-field form: proof is correct as far as it goes. It is the standard statement that a symmetry of the regularized action and gauge fixing is preserved, plus averaging over compact H. Keep [P], drop any suggestion of novelty. The mixed insertions `W^{WA}_L = c e Q T^W`, `W^{WA}_R = -c e T^W Q`, `W^{ZA} = -c (eg/c_W) Q T_3 gamma5` are algebraically right.
- BRST version; reconciliation of 2411.02543 with KSW through internal ghosts: UNVERIFIED (argued, nothing computed). KSW's `w_QCD ~ (1-c_QCD) C_2(G_s)` and "c_QCD = 1 eliminates all pure QCD breakings" are in the TeX and are compatible.

### 5. Beta decay
- Delta r = `2 Q_u Q_d + (tau/2 - 3 - 2a) Q_u Q_e + (tau/2 - 1 - 2a) Q_d Q_e = 2a/3 - tau/6 + 11/9`: CONFIRMED. Own derivation: NDR structures `4-8eps`, `16-(12+8a)eps`, `4+8a eps`; HV `4 P_L - 8 eps P_R` (FORM, `r4_a1.out`), `16 - 2 tau eps`, `4 + (2tau-4) eps`. Pole total 2 reproduces `(alpha/pi) ln(M/mu)`. Chirality-flipped term `-2 Q_u Q_d`: confirmed.
- a-dependence `(alpha/pi) a/6` and `B(a) = a/6 - 3/4`: CONFIRMED against the TeX of 2306.03138. The constant `-3/4` is not recomputed by anyone here.
- `C_beta^HV = ... (tau/24 - 19/18)`: arithmetic confirmed; as a physics statement UNVERIFIED and convention dependent. The prescription "remove only the chirality-flipped term" keeps the `+2 Q_u Q_d` artefact on the left-handed quark current. For the gluon the note itself removes the analogous `+2 C_F`. For Q_u = Q_d the current would be a symmetry current and the Ward identity would force removal. A Larin-type prescription proportional to `Q_u Q_d` gives `tau/24 - 7/6` instead. Neither is fixed by a Ward identity when Q_u differs from Q_d.
- "SM side scheme independent after restoration": UNVERIFIED (argued). No broken-phase vertex was computed.
- "How the two sides meet": numbers CONFIRMED (`-+2 C_F g_s^2` against `+-2 C_F`; right-handed photon `2 Q_u Q_d e^2 = -4/9 e^2` against `-2 Q_u Q_d`; left-handed `-(3xi-1)/9 e^2`, gauge dependent). The interpretation is argued.

### 6. Broken phase — UNVERIFIED
Nothing computed. The remark that 2411.02543 favours Dirac pairing for massive fermions is supported by their text (propagators with mixed 4- and D-dimensional denominators for the sterile option); note that for the massless one-loop counterterms they call the sterile option slightly advantageous.

## Literature statements checked against TeX

| Statement | Result |
|---|---|
| KSW `u_QCD = 1 + c^2 - (1-c)^2 xi_F/6`, `xi_F = 1 - xi` | correct |
| KSW kinetic `delta F_l = (3-xi_F)/3 C_2(F_LR) - xi_F/3 C_2(F_L,F_LR)` equals `-kappa` | correct |
| KSW recommend `(c_QED, c_QCD) = (0,1)`; `that^A = 0` | correct |
| KSW family is `c_gamma = c_Z`; photon-only is outside it | correct |
| CFV: "single fermion loop does not see gammahat That (CFV say this themselves)" | wrong attribution. CFV have no evanescent couplings; they say only that the gauge field is a classical background in that loop. The statement is the worker's own (and true) |
| CFV: vector-like subgroups unbroken, U(1)_em manifest | correct |
| CFV W two-point term `(2/3) g^2/16pi^2 D W^- D W^+` | correct |
| 2306.03138 `C_beta`, `B(a)`, definition of a; a = -1 is the Greek value | correct |
| 2411.02543: no finite breaking for Y_L = Y_R with 4-dim coupling | present in their Sec. 6.1 text |

## Required revisions

1. Eq. (BHV): present `tau/24 - 19/18` as one convention and give the alternative `tau/24 - 7/6`; state that the `Q_u Q_d` normalization of the left-handed current is not fixed by a Ward identity for Q_u different from Q_d, and that the note's own gluon treatment corresponds to the second convention. Do not call either "the" HV constant.
2. Sec. 3 checks and status table: replace "non-commuting part has no independent second computation" by a reference to `calc/refJ6` (direct Ward identity, SM matrices), with its limits (SM-type representations, same gammahat realization).
3. Add the full KSW comparison for S1 and S3 (hypercharge and QCD parts agree after undoing the canonical K; difference `(5+xi)/6 g^2 C_A/2` in the SU(2) part). Label S1 and S3 numbers as known from KSW up to that difference; only S2 is new.
4. Novelty: KSW's App. (`SM-finite-CT-...`) is already written with symbolic evanescent generators. State what is added here: the background-field form and the `W^{ab}` term for non-covariant That. State that the H-covariance proposition is standard.
5. Remove "CFV say this themselves" in Sec. 1 item 1 and in the report.
6. CFV discrepancy: say "arXiv v1; JHEP version not checked"; add that KSW agree with our sign and have the g_s^2 terms.
7. Counterterm count 10 vs 12: add that it holds for canonical K with a Dirac-paired evanescent kinetic term.
8. Sec. 5.1: keep [C]; add that the claim of scheme independence needs the broken-phase W vertex with K_q, K_l and the right-handed counterterm, and that the BRST-versus-background `C_A` difference has not been traced.
9. Run `run_all.sh` end to end once, as the worker report admits it was not.

## Status for the index

- J6: "first step done, refereed". Remaining as the worker lists, plus: fix of the C_beta convention; broken-phase vertex.
- E-entry "One-loop fermion-sector breaking for general (T_L, T_R, That)": TWO-METHOD on SM-type representations (worker Delta insertion; referee direct Ward identity). KNOWN for That = 0 (CFV) and for KSW's family (hypercharge and QCD parts, full structure). Ours: background-field form with the `W^{ab}` term.
- E-entry "Photon-only evanescent coupling": TWO-CODE, negative result. Ours.
- E-entry "H-covariance proposition": ARGUED/standard in background-field form; one-loop instance TWO-CODE; BRST version CONJECTURE.
- G-entry "Semileptonic operator under QED, HV vs NDR": Delta r TWO-COMPUTATION (worker engine; referee by hand plus FORM for the same-line vertex). C_beta^HV constant: CONVENTION-DEPENDENT (`-19/18` or `-7/6` plus `tau/24`), conditional on the argued SM side; not a result.
- I-entry "CFV eq. (ctSMPeven)": may be entered, as CONFIRMED BY REFEREE on arXiv v1, with the JHEP caveat.
- Broken-phase statements: ARGUED.

## Housekeeping

- Files: `calc/refJ6/r1_wi.frm`, `r1_wi.out`, `r2_sm.py`, `r2_sm.out`, `r3_table.py`, `r3_table.out`, `r4_a1.frm`, `r4_a1.out`, `r5_misc.py`, `r5_misc.out`.
- All runs were seconds to a few minutes on one thread; no lock needed. No process left running.
- No papers downloaded. One arXiv abstract page (version history of 2205.10381) and one INSPIRE query, generic User-Agent; nothing added to `papers/`, `papers/index.csv` untouched by me.
- No worker files, index files or git state touched.

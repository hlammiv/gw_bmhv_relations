# Referee report, J6e: the m_t^2 W-mass shift against KSW's Higgs-sector counterterms; the W-gamma box at general (tau, a); the beta/mu ratio with dimensional IR

Worker note: derivation/trackJ6/trackJ6_mt_dimir.tex. Worker code: calc/trackJ6e/.
Referee code: calc/refJ6e/. No worker module is imported, and the referee does not use FORM, kengine.py or the J6b/J6d outputs. `run_all.sh` runs everything. a_loops.py takes about 10 min on one thread; everything else takes seconds.

- `eng.py` is my own Dirac engine.
  - 4-dim gammas are explicit 4x4 matrices with exact sums over the 4-dim labels.
  - gamma-hat is symbolic, with Clifford reduction (h^a h_a = nh).
  - In BMHV, g5 anticommutes with gammabar and commutes with gammahat. In NDR, g5 anticommutes with everything, and odd traces are dropped.
  - D-dimensional symmetric integration is done by summing over pairings, with each pair split into a bar part and a hat part.
  - Integrals are exact one-scale tadpoles, written as a rational function of D times Gamma(2 - D/2) (UV) or Gamma(D/2 - 2) (IR).
- `a_ksw.py`: KSW 2611.00141, which I transcribed myself from main.tex (see below). It gives the tree and counterterm quadratic Lagrangian in the broken phase, for general real y_u, y_d, y_l.
- `a_loops.py`, `a_compare.py`: fermion loops, BMHV - NDR, broken phase with the top Yukawa only.
  - All 16 scalar kinetic entries at O(p^2), all 16 vector mass entries at p = 0, and all 32 vector-Goldstone mixings at O(p).
  - Exact massive top propagator and massless b. The method is different from the worker's symmetric-phase mass insertion.
- `b_box.py`: the four W-gamma box diagrams at zero external momenta with dimensional IR, general c_gamma, xi_A, tau and a, with W in Feynman gauge.
  - My own routing, signs and normalization to the tree amplitude.
  - My own projections: HV is exact in 4 dimensions, with the hat-pair rule tau nh / (2 - tau) nh and single hats set to 0. NDR is an exact D-dimensional B1/B3 decomposition with B3 -> (1 - (1 + 4a/3) eps) V.
- `c_vertex.py`: the photon vertex plus self-energy block P_gamma, recomputed from scratch (the worker took it from J6b), and the assembly of R_DR.

## KSW transcription check

I read main.tex directly:

- the Higgs-sector action, l.1877-1905 (S^1_fct,Higgs expanded, with prefactor +1/16pi^2, including the "+ h.c." on the hypercharge-violating bracket);
- the coefficients, l.3586-3667;
- h_1..h_4 and varrho_0..varrho_3, l.2559-2574;
- H_2(Y), H_2(D,U), H_2(L,D,Ubar), l.2549-2555;
- sigma^pm_12 and sigma^pm_03, l.360;
- the Yukawa Lagrangian, l.504, and Y_S = 1/2.

Every coefficient the worker uses in h2_ksw.py (h_i, varrho_1..3, dF_phi, dF_phiphi, dF_{phi^dag phi BB/BW/WW}, dF_{phi phi BB/BW/WW}, dF_{B,-}, dF_{W,-}) agrees with the TeX character by character. I also transcribed the terms the worker did not use: dF_{W,+}, dF_{phi phi B} and dF^A_{phi phi W}, which contains varrho_0. The KSW counterterm Lagrangian is real (checked in a_ksw.out).

## Verdicts

| # | Claim | Verdict | Referee numbers |
|---|---|---|---|
| a1 | Broken phase, top only: the loop gives Delta Pi_W1W1(0) = N_c g^2 m_t^2/2 (units 1/16pi^2), proportional to the tree mass matrix (photon massless) | **CONFIRMED** | Loop M/tree = N_c y^2 on every (B, W^A) entry. M_BW1 = M_BW2 = 0, and mu != nu gives 0. The NDR pole is N_c y^2 x tree on all mass, mixing and kinetic entries (= H_2(Y), Z_phi), which fixes my normalization independently. |
| a2 | KSW's counterterm shifts Pi_WW(0) by -N_c g^2 m_t^2/3 (phi^dag phi VV part -(2/3) N_c g^2 m_t^2, phi phi VV part +(1/3) N_c g^2 m_t^2) | **CONFIRMED** | Y-conserving part M_W1W1 = -N_c g^2 v^2 y^2/3. Y-violating part = +N_c g^2 v^2 y^2/6. Sum -N_c g^2 m^2/3. |
| a3 | The remainder is the symmetric delta Z_phi (D phi)^dag (D phi), delta Z_phi = N_c y_t^2/3 | **CONFIRMED, and extended** | loop + KSW divided by tree is N_c y^2/3 on **every** nonzero tree entry (a_compare.out). This covers: the kinetic terms of h, G0, G1, G2; the masses of B, W1, W2, W3 and BW3; and the mixings W1-G2, W2-G1, W3-G0, B-G0. Off-diagonal entries are 0. Details in point 1 below. |
| a4 | Symmetric phase, general one generation: loop + KSW = delta Z_phi (D phi)^dag D phi with delta Z_phi = [N_c(y_u^2 + y_u y_d + y_d^2) + y_l^2]/3 | **UNVERIFIED** (single code) | My top-only check fixes only the y_u^2 coefficient. The y_u y_d and y_l^2 parts, including H_2(D,U), dF_phi and dF_{W,+}, are not independently recomputed. The coefficient transcription is confirmed. |
| a5 | "J6d's non-symmetric shift is two-thirds non-symmetric" | **REFUTED as worded** (convention) | See point 2 below. |
| b1 | Per diagram, hard(D) = -Delta r_class(tau, a) at c_gamma = 1, for all four classes and all (tau, a), any xi_A | **CONFIRMED** (xi_W not checked) | b, b': 2a + 3 - c^2 tau/2. c2, c1: 2a + c^2 - c^2 tau/2. These are exactly the worker's expressions for general c (b_box.out). At D = 4 the BMHV and NDR coefficients agree (-4 and 1 x tree, Feynman). The NDR IR poles give -3/eps for beta and -1/eps for mu, the 3:1 of J6d. |
| b2 | xi_A term -/+ (c-1)(c+5)(xi_A-1)/6 | **CONFIRMED** | Sign - for b and b', + for c2 and c1. |
| b3 | B_beta - B_mu = 4(X-2)/3 + (2/3)(c^2-1)(tau-1), xi_A independent. The c_gamma dependence cancels in the ratio only at tau = 1 | **CONFIRMED** | B_beta and B_mu individually equal the note's expressions, and their difference is -(2/3)(4a - c^2 tau + c^2 + 3). |
| c1 | P_gamma formula (general c, xi_A); P_gamma(c=1) = 2 Q1Q2 for every xi_A | **CONFIRMED, now two codes** | From scratch: vertex Q1Q2[2 - (c-1)(c+5)(xi-1)/6]. Self-energy BMHV - NDR Sigma_L = Q^2[(c^2 - 1) + (c-1)(c+2)(xi-1)/3]. With LSZ (1 + Sigma_L/2) per leg, P_gamma minus the worker's formula is 0. |
| c2 | R_DR = (5c^2+2c+5)/27 + (c-1)^2 xi_A/27 - (2/3)(4a - c^2 tau + c^2 + 3); at c = 1 equals -(Delta r_beta - Delta r_mu) for all (tau, a, xi_A); +4/9 at (1, -3/4) | **CONFIRMED** (given R_lambda = 0 from J6d and the power-counting statement) | Varied (tau, a) = (1,-3/4), (0,-1), (2,0), (0,0), (1,1), (1/3,5/7). R_DR(c=1) is 4/9, 4/9, -8/9, -20/9, -38/9, -82/21. Each equals -(Delta r_beta - Delta r_mu) from E18's Delta r_class. |
| c3 | c = 0: R_DR = -(72a - xi_A + 49)/27, gauge dependent | **CONFIRMED** (number) | (5 + xi)/27 at (1, -3/4). |
| c4 | "Dimensional IR is consistent only with a D-dimensional photon coupling"; J6d's original remark right for the DR-IR route | **ARGUED [C], not [S]** | See point 3 below. |
| c5 | Only the photon vertex/self-energy and the W-gamma box change between the IR schemes | **[P] power counting, accepted** | IR-finite pieces (W-gamma triangle with massive W, Z/W loops, ZW box) were not recomputed. |

## Points of substance

1. **The test reaches further than the worker states.** In the broken phase with the top only, the hypercharge-violating one-gauge-field counterterms dF_{phi phi B} and dF^A_{phi phi W} (with varrho_0) enter the vector-Goldstone mixings. The worker lists them as "not tested"; here they are tested, together with the phi_2 Box phi_2 term.
   - The loop is not symmetric: Z_hh = 0, Z_G0 = 2N_c y^2/3, Z_G+- = N_c y^2/3, the masses are N_c y^2 x tree, and the mixings are 0.
   - The full symmetric structure delta Z_phi x tree is produced by KSW in every channel. The phi phi pieces supply exactly the h/G0 splitting and half of the mixing.
   - dF_{W,+}, H_2(D,U) and the quartics vanish or do not enter with y_d = 0. They remain untested in the broken phase.
2. **"Two-thirds non-symmetric" depends on KSW's choice of counterterm.**
   - Non-symmetric parts are defined only modulo symmetric counterterms. Adding c (D phi)^dag (D phi) to KSW's action would change the fraction to anything.
   - The invariant statement is that loop + KSW is symmetric (delta Z_phi M_W^2 etc.), so KSW's Higgs-sector counterterm does restore the Slavnov-Taylor identity here.
   - "KSW's counterterm shifts Pi_WW(0) by -2/3 of the loop" is a statement about KSW's particular normalization. It is not an intrinsic split of the loop.
3. **The xi_A dependence at c != 1 is not yet an inconsistency.**
   - It is computed for the IR-divergent virtual amplitude at O(nh/eps_IR).
   - With an evanescent-blind photon, the BMHV regulator itself breaks the vector Ward identity in the IR region. Real-photon emission computed with the same regulator could carry a compensating gauge dependence, and that was not computed.
   - So "dimensional IR requires c_gamma = 1" is an argued conclusion [C]. The computed fact [S] is R_DR(c, xi_A, tau, a) as given.
   - Likewise, "the matching is IR-regulator independent" is [S] only at c = 1 and conditional on R_lambda = 0 (J6d) and point c5.
4. Not covered by either code: xi_W (the referee used a Feynman W; the worker checked one value, 3/7), two loops, and O(alpha alpha_s).

## Required revisions

1. In (a), replace "J6d's non-symmetric W mass shift is two-thirds non-symmetric" and "KSW removes 2/3 of it" with a convention-free statement. Suggested wording: "with KSW's counterterm the loop plus counterterm is the symmetric delta Z_phi (D phi)^dag D phi. KSW's counterterm contributes -2/3 of the loop's Pi_WW(0); the fraction depends on the symmetric part of the chosen counterterm."
2. Remove dF_{phi phi B}, dF_{phi phi W} and the phi phi V terms from "Not checked" for the broken-phase top-only case. Cite the referee check: all 64 two-point entries, ratio N_c y^2/3 on every tree entry. Keep dF_{W,+}, H_2(D,U) (y_u y_d), y_l, the quartics and CKM as untested in the broken phase. The general-Yukawa symmetric-phase result stays single code.
3. Downgrade the sentence "dimensional IR regularization of the photon is consistent only with a D-dimensional photon coupling" (Sec. 1(c) and Sec. 4) to [C], with the real-emission caveat of point 3. Keep R_DR itself as [S].
4. In the status table, mark P_gamma and the box per-diagram formulas as two codes (referee calc/refJ6e). Mark xi_W independence as one code, one value.
5. Minor: in the Sec. 2 table, the "loop" column for the phi^dag phi kinetic term should state that the loop also has the hypercharge-violating phi_2^2 piece (in the broken phase, Z_hh differs from Z_G0). Otherwise the line reads as if the loop kinetic term were of phi^dag M phi form.

## Index status

- **E16 / J6d item (a)** (m_t^2 shift vs KSW): ESTABLISHED (two codes) for the broken phase with the top Yukawa. KSW's Higgs-sector counterterms are confirmed in all two-point channels (kinetic, mass, mixing, including the hypercharge-violating phi phi, phi phi V and phi phi VV terms), with remainder delta Z_phi (D phi)^dag D phi, delta Z_phi = N_c y_t^2/3. The general one-generation delta Z_phi = [N_c(y_u^2 + y_u y_d + y_d^2) + y_l^2]/3 is [S, one code]. Untested: dF_{W,+}, quartics, CKM, complex Yukawas. Use the convention-free wording of revision 1 in place of "two-thirds".
- **E18 update:** box hard(D) = -Delta r_class(tau, a) per diagram at c_gamma = 1, all four classes, general xi_A: ESTABLISHED (two codes; xi_W one code). B_beta - B_mu = 4(X-2)/3 + (2/3)(c^2-1)(tau-1): ESTABLISHED. This replaces "universal, cancels in beta/mu" with "cancels only at tau = 1". The class a1 check P_gamma(c=1) = 2 Q1Q2 for all xi_A: ESTABLISHED (two codes).
- **E19 / J6d DR-IR sentence:** R_DR formula: ESTABLISHED as a computation (two codes for the box and P_gamma), conditional on R_lambda = 0 (J6d) and the power-counting statement [P]. R_DR(c=1) = -(Delta r_beta - Delta r_mu) for all (tau, a, xi_A): ESTABLISHED. "Dimensional IR needs c_gamma = 1": ARGUED [C].
- **J6 open list:** remove J6d (a), (b) and (c). Add:
  - dF_{W,+}, H_2(D,U) and quartic checks in the broken phase;
  - an independent general-Yukawa (multi-generation, CKM) check;
  - real emission at c_gamma != 1 with dimensional IR;
  - xi_W;
  - two loops;
  - O(alpha alpha_s).

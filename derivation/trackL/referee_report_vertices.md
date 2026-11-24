# Referee report: `trackL_vertices.tex` (Track L2: general xi, one-loop vertices, two-loop gamma)

Referee code: `calc/refL2/` (written without reading or importing `calc/trackL2/`; I read only the author's comment lines and
which continuation of the finite gluon counterterm he uses, to match conventions).

- `oneloop_matrix.py` -> `oneloop_matrix.out` (about 2 min, < 200 MB). One-loop BMHV - NDR rational terms by **explicit
  Clifford matrices** in integer dimension D = 4..11 (odd D included), exact angular averages, then continuation in D:
  rational term = -2 d/dD [C_B(D) - C_N(D)] at D = 4, pole = C_N(4). A different method from the author's
  (symbolic algebra plus the Pochhammer formula for kbar/khat moments). Six D values are used for the fit and two are
  held back to check it. Ratios (rational term)/(NDR pole) do not depend on any normalisation or sign convention.
- `twoloop_nested.py` -> `twoloop_nested.out` (about 15 min, < 100 MB). Two loops, **general xi, both schemes**: the
  fermion self-energy (C_2 S_2) and the ghost self-energy (C_A S_2). The inner BMHV and NDR fermion loop Pi^{rs}(q) is
  done analytically with qhat != 0 (barred and full tensors). It is dressed with -D Pi D, where
  D = (delta - (1-xi) qq/q^2)/q^2, and with BM's singular, evanescent and finite gluon counterterms. The outer one-loop
  integral uses <(qhat^2)^n> = (q_perp^2)^n ((d-4)/2)_n/((d-1)/2)_n and massless G-functions. Normalisation comes only
  from the one-loop NDR poles.

## Verdict table

| # | Claim | Verdict | How checked |
|---|-------|---------|-------------|
| 1 | Sec. 2 table of the symmetric conversion (all rows, including Rbar c psi = z_g + z_c/2 and cbar c = (z_c - z_G)/2), cbar scaled like rho, z_xi = z_G | CONFIRMED | Derived by hand: the ghost equation forces lambda_cbar = lambda_rho, the source-field pairing forces rho -> rho/lambda_G, R -> R/lambda_psi, zeta -> zeta/lambda_c. Each row then follows. |
| 2 | One-loop rational terms (ratio to the NDR pole, general xi): psibar psi (1+2xi)/(3xi); abelian vertex (7+5xi)/(6xi); non-abelian vertex (7+5xi)/(9(1+xi)); Rbar c psi 1/2 | CONFIRMED | `oneloop_matrix.py`. Rbar c psi also by hand: P_R k-slash gbar^nu P_R k_nu xi gives <kbar^2> = (4/d)k^2, so the ratio is 1/2. |
| 3 | The C_A part of the psibar G psi difference is 0 (the abelian-type -C_A/2 and the three-gluon +C_A/2 cancel) | CONFIRMED | The relative sign of the two diagrams is fixed by the QCD pole xi C_2 + (3+xi)/4 C_A. The opposite sign would give pole (4xi C_2 - 5xi C_A - 3C_A)/4, which is excluded. With the correct sign, B-N = C_2 (7+5xi)/6. |
| 4 | Rbar c psi: +xi C_A/4 cancels BM's -xi C_A/4, so Delta = 0 = z_g + z_c/2 | CONFIRMED | Item 2, plus the sign of BM Eq. (FiniteCT1Loop) and BM's S_sct (pole +xi C_A/2). |
| 5 | GG: T = 1/3, N = -1/3 (author's sign convention); with BM's finite counterterm T = 5/6, N = 0 | CONFIRMED | The matrix code gives B-N proportional to p^2 delta only, coefficient 1/3 of the transverse pole unit. The finite counterterm decomposes as T = 1/2 and a longitudinal part that cancels N. |
| 6 | GGG at general momenta: B-N = (2/3) x tree in all six structures | CONFIRMED | Linear Taylor term in p2 and in p3 separately. All six Lorentz structures have ratio 1 to the NDR pole (2/3 S_2 tree). |
| 7 | GGGG: box plus BM's (T_R)^{abcd}/12 g^4 G^4 = (5/6) S_2 tree | CONFIRMED | Box per colour ordering: B-N = (1, -5/3, 1), with NDR pole (2/3)(1,-2,1). I mapped BM's term independently to the colour-ordered basis: -(1/6)(1,0,1) in the same units, since Tr(G G G G) with adjacent pairings gives 2(1,0,1) per ordering and S_2 S_GGGG gives g^2(-1,2,-1). The sum is (5/6)(1,-2,1). |
| 8 | Single solution z_psi = (7+5xi)/6 aC_2, z_G = z_xi = z_c = (5/6)aS_2, z_g = -(5/12)aS_2 | CONFIRMED | Follows from items 1-7. Arithmetic: GGG -5/12 + 15/12 = 5/6; GGGG -5/6 + 5/3 = 5/6; vertex z_psi + 0. |
| 9 | IR rearrangement (common mass in denominators only, including the longitudinal kk/(k^2-m^2)) is safe | CONFIRMED (argument) | Terms where the mass is placed differently are UV convergent, so their B-N is O(eps). My code uses another placement (kk/(k^2+m^2)^2) and gets identical rational terms. |
| 10 | Two loops, general xi, fermion C_2 S_2: NDR L - 7/4 - 1/(2eps); BMHV L - (2679xi^2+1792xi+130729)/43200 + (93xi^2-16xi-157)/(720eps); difference as in the table | CONFIRMED (independent, all xi) | `twoloop_nested.py`, exact agreement including the constants. |
| 11 | Two loops, general xi, ghost C_A S_2: BMHV L^2/4 - 41L/24 - (63xi^2-11495)/3456 + (9xi^2+175)/(288eps) - 1/(4eps^2); log difference -5/8 L | CONFIRMED (independent, all xi) | `twoloop_nested.py`, exact agreement. |
| 12 | Two loops, general xi: gluon C_A S_2 (log -5/12 xi L, N_fin = -(73+67xi)/1080), fermion C_2^2 and C_2 C_A BMHV | NOT CHECKED independently | These are genuine two-loop topologies (crossed, three-gluon, overlapping). The predicted logs are correctly derived from the conversion (I re-derived z_xi xi d_xi T_YM = -5/12 xi L and z_psi s^(1) = -xi(7+5xi)/6 L). |
| 13 | gamma^(2) NDR: gamma_psi (-3/2, -1, (25+8xi+xi^2)/4), gamma_G 5/2, gamma_c 5/12 | CONFIRMED (C_2 S_2, gamma_G, gamma_c); C_2^2 and C_2 C_A rest on the previous referee's reading of Larin-Vermaseren / Chetyrkin-Retey | gamma_c: by Taylor non-renormalisation in Landau gauge, 2gamma_c + gamma_G = -beta. Its C_A S_2 part is 10/3 (from beta_1 = 34/3 C_A^2 - 10/3 C_A S_2 - 2 C_2 S_2), so with gamma_G = 5/2, gamma_c = 5/12. Both n_f parts are xi independent at two loops (transverse insertion). gamma_psi C_2 S_2 = -1: recomputed (item 10) via the RG. |
| 14 | gamma^(2) BMHV: C_2 S_2 = -2/9 for all xi, gamma_c = 25/24 | CONFIRMED | From my item 10/11 functions and the author's RG equation: the L terms cancel, and C_2 S_2 gives -1 + (2/3)(7/6) = -2/9 for all xi; ghost 41/24 - 2/3 = 25/24 (NDR 13/12 - 2/3 = 5/12). -2/9 (and C_2^2 = -3/2) agree with 2208.09006 (gamma_psi = -(2/9 Tr Y^2 Y^2 + 3/2 Y^4)). |
| 15 | gamma^(2) BMHV: C_2 C_A = (71+27xi-6xi^2)/36, gamma_G = 5/4 | NOT CHECKED independently | Consistent with the formula (item 16), given item 12. |
| 16 | Scheme-change formula gamma_B - gamma_N = 2c_g gamma^(1) + c_G xi d_xi gamma^(1) - beta_0 c + (1/2) b_xi xi d_xi c, and the three evaluated differences 7/9 C_2S_2 - (154+45xi+15xi^2)/36 C_2C_A, -5/4, 5/8 | CONFIRMED | Re-derived: Z_B = Z_N Z, mu da/dmu = -2beta_0 a^2, mu dxi/dmu = -2gamma_G xi. The signs, the 1/2, the beta_0 term and the b_xi term are all correct. The arithmetic was redone by hand, including the S_2^2 cancellation in gamma_G. For the ghost, c = (z_c - z_G)/(2a) = 0, which is why there is no -beta_0 c term. |
| 17 | "They agree with the formula" as a test | OVERSTATED | Not an independent test. Once the BMHV-NDR L-terms equal the composition prediction, the gamma difference extracted from the RG must equal the formula. The real tests are the log checks of Sec. 4. |
| 18 | beta^(2) equal | CONFIRMED (standard), not computed | A xi-independent coupling redefinition a' = a + c a^2 leaves beta_1 unchanged. |
| 19 | "Pole-only" C_2 S_2 = 2(93xi^2-16xi-157)/720 = (93xi^2-16xi-157)/360 | CONFIRMED (number) | Single pole recomputed (item 10). |
| 20 | "...equal to -2/9 only at xi = 1" | WRONG (minor) | 93xi^2 - 16xi - 157 = -80 gives 93xi^2 - 16xi - 77 = (xi - 1)(93xi + 77) = 0, so it also holds at xi = -77/93. |
| 21 | Dropping gamma5-odd parts | CONFIRMED; the scope statement is too cautious | Open lines: P_L(...)P_R keeps everything. Closed two-point loops: an eps-tensor odd part cannot be built from p alone. GGG and GGGG odd parts are proportional to d_R^{abc} and D_R^{abcd} = (1/2)(d f + ...). For one irreducible anomaly-free R of a simple group, d_R^{abc} = A(R) d^{abc} = 0 identically, so the two-loop d^{abc} T^b T^c triangle in psibar G psi also vanishes (not-established item (ii)). |

## Details of discrepancies

**D1 (item 20, minor).** The phrase "equal to -2/9 only at xi = 1" is false. The quadratic has a second root at
xi = -77/93. The physical point (that the pole-only number is xi dependent and coincides with the Green-function value
only accidentally) still stands. 2208.09006 explains the coincidence: in its RGE analysis the hbar^2 one-loop diagrams
with finite-counterterm insertions (S_sct^(2,1)) count with weight 1, not 2. Its table gives R_3 + R_4 = 1/3 - 8/9 for
the Tr Y^2 part, which together with the evanescent R_2 and the W terms gives -2/9. Taking 2 x (total simple pole) gives
-2(4/9 - 1/3) = -2/9 at xi = 1 by coincidence. The author's "pole-only" value is exactly this naive 2 x r.s.p.

**D2 (item 17, presentation).** The agreement of the directly extracted gamma's with the scheme-change formula is
implied by the log checks. It is not additional evidence and should not be presented as if it were.

**D3 (item 21, scope).** Item (ii) of "Not established" lists the gamma5-odd two-loop psibar G psi triangle as an open
sector. Within the stated model class (one irreducible anomaly-free R) its colour factor is identically zero. It is
only open for reducible content, where only the sum over R of d_R vanishes. Even then, the internal fermion loop runs
over all R, so the triangle sum still cancels. What would remain is the different finite-counterterm structure.

**D4 (item 13, sourcing).** The NDR C_2 C_A value (25+8xi+xi^2)/4 is quoted second-hand ("as quoted in the Track L
referee report"). That referee says the value was fetched and read (Chetyrkin-Retey (C.14), Larin-Vermaseren (7)). I
did not re-fetch these sources. For gamma_c = 5/12, which is marked as "not compared with a source", the Landau-gauge
Taylor relation 2gamma_c + gamma_G = -beta (C_A S_2 part) fixes it given gamma_G = 5/2 and beta_1; the paper should
cite that.

No numerical error was found in anything I recomputed.

## Required changes

1. Replace "equal to -2/9 only at xi = 1" by "equal to -2/9 at xi = 1 (and at xi = -77/93)". Better: explain that the
   pole-only number is 2 x the total hbar^2 simple pole, which mis-weights the finite-counterterm-insertion diagrams
   (2208.09006, R_3 vs R_4).
2. Sec. 5, "They agree with the formula": state that this is implied by the Sec. 4 log checks and is a consistency
   restatement, not an independent test.
3. Scope (ii): note that for one irreducible anomaly-free R the d_R^{abc} triangle (and D_R^{abcd}) vanish
   identically, so no gamma5-odd sector is open within the stated class.
4. Add the Taylor-theorem argument for the NDR ghost value 5/12, or cite a ghost two-loop anomalous dimension.
5. Label the general-xi BMHV results by independence. Fermion C_2 S_2 and ghost C_A S_2 are now cross-checked at
   general xi by an independent code (`calc/refL2/twoloop_nested.py`). Gluon C_A S_2 (including N_fin(xi)), fermion
   C_2^2 and C_2 C_A at xi != 1 are still single-engine. So gamma_G^B = 5/4 and gamma_psi^B[C_2 C_A] at xi != 1 rest on
   one code; the log checks are their only internal test.
6. (Optional) In Sec. 2, say explicitly that z_psi(xi) is allowed to depend on xi (extended BRST with s xi = chi), but
   z_g must not, and is found not to.

## Not checked

- Two-loop BMHV gluon C_A S_2, fermion C_2^2 and C_2 C_A at xi != 1 (genuine two-loop topologies).
- The ghost-sector one-loop functions with a fermion (there are none at one loop; trivially Delta = 0).
- The cohomology claim beyond the standard result (no independent BRST cohomology computation).
- Literature values for gamma_psi C_2^2 and C_2 C_A were not re-fetched.

# Referee report: J13c (C_A terms of Larin's singlet/non-singlet Z_5)

Worker note: derivation/trackK/trackJ13c_singlet_CA.tex; worker code: calc/trackJ13c/.
Referee code: calc/refJ13c/ (gen.py, assemble.py, colour.py, run_all.sh; outputs assemble.out, colour.out, run.log; FORM scratch in fw/, ignored). No worker module was imported or read for the computation.

## 1. Source check (Larin hep-ph/9302240, papers/hep-ph-9302240_Larin/src/main.tex)

All quoted numbers are in the TeX as stated:
- l.140-142 `za`: Z_MS^ns = 1 + a^2 (22/3 C_F C_A - 4/3 C_F n_f)/eps.
- l.231-236 `z5`: Z_5^ns = 1 - 4 C_F a + a^2 (22 C_F^2 - 107/9 C_F C_A + 2/9 C_F n_f).
- l.429-432 `zas`: Z_MS^s at a^2 = C_F C_A 22/(3 eps) + C_F n_f 5/(3 eps).
- l.570-576 `lhsres`: a[4 C_F + C_A(6 + 2xi - xi^2/2)], a^2 C_F C_A (323/9 + 8xi - 2xi^2), C_F^2 (-6).
- l.612-614 `rhsres`: a C_A (6 + 2xi - xi^2/2); no C_F C_A or C_F^2 term at a^2.
- l.632-634 `z5s`: Z_5^s = 1 - 4C_F a + a^2 (22 C_F^2 - 107/9 C_A C_F + 31/18 C_F n_f).
- Gauge convention: propagator (g - xi qq/q^2)/q^2 (l.578-579), so xi = 0 is Feynman and xi = 1 is Landau, as the worker says.

Arithmetic: Z_5^s = rhs/lhs gives, for the C_F C_A part, -Y + 8X_lhs - 4X_rhs = -(323/9 + 8xi - 2xi^2) + 4(6 + 2xi - xi^2/2) = -107/9, with no xi left. For the C_F^2 part it gives 6 + 16 = 22. Both checked by hand. The worker's formula is right.

## 2. Independent recomputation: non-singlet Z_5 and Z_MS in QCD at two loops, n_f = 0, general xi

I built this myself, sharing nothing with the worker:
- **Feynman rules.** Minkowski rules in Peskin conventions: quark vertex i g gamma T, 3-gluon g f[...], ghost -g f p_out. Minkowski to Euclidean is done by the measure factor i per loop; the dot-product sign is +1 for dimensionless projections.
- **Graphs.** The 6 topologies (one-loop; two-loop rainbow, crossed, 3-gluon, gluon loop, ghost loop) are hand-built. The operator is inserted at q = 0 into every internal quark propagator, giving 1 + 10 vertex graphs, and I also computed the self-energies.
- **Colour.** Explicit SU(2), SU(3) and SU(4) matrices (colour.out): C_F^2, C_F(C_F - C_A/2), f^{abc}T^cT^bT^a = -(i/2) C_A C_F, and +C_A C_F for the gluon loop. The ghost loop's ff contraction gives -C_A C_F.
- **Projection.** An exact D-dimensional decomposition of the vertex of psibar gamma^{[n1 n2 n3]} psi onto the two structures Gamma^{(3)} and Gamma^{(4)}.Q Qslash/Q^2, using the inverse Gram matrix. These two structures span the space in D dimensions, because Gamma^{(5)} contracted with QQ vanishes. In 4D, an anticommuting gamma5 maps F1 gamma^mu + F2 Q^mu Qslash/Q^2 onto F1 Gamma^{(3)} + F2 Gamma^{(4)}.Q Qslash/Q^2, which is independent of the epsilon convention.
- **Renormalization.** a_0 = a(1 - 11/3 C_A a/eps) and xi_0 = xi - C_A(5/3 + xi/2)(1 - xi) a/eps. The full two-loop Z_2 is fitted from finiteness of Z_2(1 + F1), where Z_V = 1. Then Z_MS comes from Z_MS Z_2 (1 + t1) being finite, and Z_5 from Z_5 [Z_MS Z_2 (1 + t1)] = [Z_2 (1 + F1)] at eps -> 0. The second structure tests the same Z_5.
- **Tools.** FORM 4.3.1 + Forcer, msbarexpand with z2 kept. All 19 jobs together take under 30 s.

Checks, all passed (assemble.out):
- **Ward identity per topology.** F1 = -Sigma_V and F2 = -2 L eps F1 hold exactly, order by order to O(eps^1), for all 6 topologies. This checks insertion bookkeeping, routing and normalization.
- **Gluon self-energy (one loop).** Gluon loop plus ghost loop is transverse (the QQ projection is 0 order by order), and the pole gives Z_3 = 1 + C_A(5/3 + xi/2) a/eps.
- **Z_2.** One loop: 1 - C_F(1 - xi)a/eps. Two loop: C_F^2 3/(4eps), and C_A C_F (-17/4 + 5xi/4 - xi^2/8)/eps, which is -25/8 in Landau gauge, i.e. the standard 25/4 C_F C_A two-loop gamma_2 in that gauge. The double poles are as the RG predicts. Z_2(1 - Sigma_V) and Z_2 F2 are finite.
- **Z_MS Z_2 t2** is finite with the same Z_MS.

Results:
- **Z_MS^ns = 1 + (22/3) C_A C_F a^2/eps.** There is no C_F^2 term and no 1/eps^2 term.
- **Z_5^ns = 1 - 4 C_F a + a^2 (22 C_F^2 - 107/9 C_A C_F).** The a^2 coefficient is xi-independent identically and has no z2 or z3. The second structure gives residues 0 at a and at a^2, so it confirms the same Z_5.
- **Bare (t1 - F1) poles per topology, a^2.** Rainbow 0; crossed 2C_F(C_A - 2C_F)(xi - 1)/eps; 3-gluon -3C_A C_F(xi - 2)/eps; gluon loop C_A C_F(6xi + 19)/(6eps); ghost loop C_A C_F/(6eps). No 1/eps^2 appears. The sum gives 22/3 C_A C_F/eps.

**Z_2 question** (raised in the J13 referee report). The worker uses only the one-loop Z_2 = 1 - C_F(1 - xi)a/eps, inside the condition Z_2[Z_5 Z_MS Gamma_A - Gamma_V] -> 0. This is legitimate: the bracket vanishes at tree level, so Z_2^{(2)} cannot enter at a^2. My extraction uses the full two-loop Z_2 and gives the same Z_5 and Z_MS, so there is no missing-Z_2 problem here. The worker's xi_0 and Z_a are the same as mine.

## 3. Verdicts

1. **Z_5^ns = 1 - 4C_F a + a^2(22C_F^2 - 107/9 C_F C_A), n_f = 0, general xi, both projectors: CONFIRMED** (second code, own numbers identical).
2. **Z_MS^ns = 1 + 22/3 C_F C_A a^2/eps (n_f = 0): CONFIRMED.**
3. **Gauge independence of Z_5^ns at two loops in QCD (C_F C_A): CONFIRMED** (identically in xi).
4. **Singlet three-loop lhs C_F C_A coefficient 323/9 + 8xi - 2xi^2, Z_MS^s 22/3, one-loop functions 6 + 2xi - xi^2/2 (lhs and rhs): UNVERIFIED by a second code.** I did not recompute the three-loop <A J5 A> or <A K A>. Matching Larin's full xi polynomials exactly is strong evidence, but it is single-code.
5. **Z_5^s C_F C_A = -107/9, xi-independent: CONFIRMED as arithmetic** from the inputs in item 4. The value itself is single-code (item 4), but it equals the independently confirmed non-singlet value (item 1), as Larin states. Treat it as single-code plus a consistency check.
6. **C_F^2 three-loop -6 from the new engine: not re-examined.** It is already two-code in G12 (calc/trackSC3).
7. **"≤ 3 quark-gluon vertices on the J5 loop give no C_F" [P]: argument accepted (plausible, argued).** The colour reduction tr(T^aT^bT^c) = T_F/2 (d + i f), with d contracted with a 3-leg pure-f web giving zero, is correct at this order. Not computed here.
8. **Z_GJ has no C_A at O(a) [P]: accepted as argued.** The colour of the one-loop <psi K psibar> is C_F. Not computed in QCD by either side.
9. **C_A^2 and C_A n_f lhs = rhs equality: correctly flagged as taken from Larin.** Not computed by anyone. UNVERIFIED.

## 4. Required revisions

1. In the note, Sec. "Non-singlet, QCD": add one sentence explaining why the one-loop Z_2 suffices (the bracket vanishes at tree level, so Z_2^{(2)} drops out). Cite this referee's full two-loop Z_2 extraction as confirmation.
2. Split the tag of Summary item 1: the gluon-state singlet numbers are single-code [C]. Only the non-singlet C_F C_A constants (and therefore the equality Z_5^s = Z_5^ns at C_F C_A) are now two-code.
3. Summary item 2 says the result is "for every xi". State that it holds identically in xi (symbolic), and that z2 and z3 are absent from Z_5.
4. Optional: record the gauge-dependent per-topology non-singlet poles (Sec. 2 above) as a cross-reference for future second codes.

## 5. Index status

- **G12:** C_A part may be entered as the worker proposes, with this status:
  - non-singlet Z_5^ns, Z_MS^ns C_F C_A at general xi: ESTABLISHED (two codes: calc/trackJ13c, calc/refJ13c).
  - singlet three-loop C_F C_A pieces (lhs 323/9 + 8xi - 2xi^2, one-loop C_A functions, Z_MS^s 22/3) and Z_5^s|C_F C_A = -107/9: SINGLE-CODE, consistent with Larin and equal to the two-code non-singlet value.
  - C_A^2, C_A n_f: not computed (Larin's claim).
  - Z_GJ no C_A: [P].
  - R: derivation/trackK/referee_report_J13c_singlet_CA.md (calc/refJ13c).
- **A8:** add "Z_5^ns gauge independence confirmed in QCD at two loops (C_F C_A, n_f = 0), general covariant gauge, two codes (J13c, refJ13c)".
- **J13 open list:** replace "C_A terms of Z_5^s" with "second code for the three-loop singlet C_F C_A pieces; C_A^2 and C_A n_f lhs = rhs (untested)". Keep the other items as the worker proposes.

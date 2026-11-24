# Referee report: Track J11 (epsilon-term signs, Euclidean vs Minkowski)

Worker note: `derivation/trackJ11/trackJ11_signs.tex`; worker code `calc/trackJ11/*.py`.
Referee code (independent, no imports from calc/trackJ11 or calc/trackJ): `calc/refJ11/`
- `r1_gamma.py` (+ `.out`): explicit gammas in two Minkowski reps (Dirac, Weyl), Wick map, traces, 4-forms, eps F F, helicity, 2D, explicit d = 6 BMHV for BM eq. (ABJ).
- `r2_cfv_lct.py` (+ `.out`): own torus engine (exact trigonometric-polynomial fields, N = 11 grid, spectral derivatives, exact grid integrals). Tests both lines of CFV (LctA2) against CFV's own (A21), inside CFV's conventions. No Wick rotation, no kernels, no BZ fit: the representations obey (georgi) exactly.
- `r4_cfv_tables.py` (+ `.out`): pure trace algebra. Compares the eps line of (LctA2) with CFV's own counterterm table, parametrisations, master equation and (coeffFINAL).
- `r3_wz.py` (+ `.out`): own torus engine. Wess–Zumino check of the two-term anomaly for su(3), BM and BS conventions, and of the BS (ABJexplicit) form. The composite parameter c12 is verified numerically, so no commutator sign is assumed.

Resources: one process at a time, nice 19, `ulimit -v 2000000`, OMP_NUM_THREADS=1, `python3 -I`.

## Verdicts

**(0) gamma5^E = -gamma5^M under x^0 = -i x_4: CONFIRMED.**
By hand: d_0 = i d_4, so gamma^mu d_mu = i gamma^E_mu d_mu forces gamma^E_4 = s gamma^0, gamma^E_k = -i s gamma^k (s = ±1, hermitian). Then gamma^E_1 gamma^E_2 gamma^E_3 gamma^E_4 = (-i)^3 gamma^1 gamma^2 gamma^3 gamma^0 = -i gamma^0 gamma^1 gamma^2 gamma^3 = -gamma5^M, and s drops out (s^4 = 1). r1 checks this in both reps for s = ±1. The opposite rotation x^0 = +i x_4 gives +gamma5^M. For gamma5 = i gamma^0 gamma^1 gamma^2 gamma^3, gamma5 = 2 S_z on positive-energy states moving along +z (both reps), so P_R is right-handed in Minkowski space and the Euclidean P_R model is the Minkowski P_L model. 2D: gamma^0 gamma^1 = -i gamma^E_1 gamma^E_2, so there is no flip, and right movers have gamma5 = +1. Caveat to add to the note: "physical" means the rotation t = -i tau together with the orientation eps_1234 = +1 for the ordering (x_1, x_2, x_3, x_4 = i t). That is a convention, though the standard one.

**(a) A4 Minkowski sign: CONFIRMED.**
r1: the 4-form ratio is eps^(M)/eps_(E) = -i eps^0123, and eps^{mnrs} F F = -8 eps^0123 E·B. With d·j5_M = -i d·j5_E this gives d·j5_M = -8 c_E E·B = +(e²/2π²) E·B, independent of eps^0123. That is the standard Nielsen–Ninomiya sign for gamma5 = +1 right-handed. The 2D statements check out the same way.

**(b) B7 parity-odd terms vs BM: CONFIRMED, by a route that does not use the Track J engine or the Wick rotation.**
I did not rerun the worker's engine. Instead I compared the two Minkowski papers directly. BM uses D = d - i g G T_R (l.675) and s psi = i g c T psi (l.723–725). CFV uses D = d + i A T and delta f = -i alpha T f. So A = -gG and alpha = -gc. CFV's -tr[T_A a2^eps] with T_L = 0 (T_V = T_A = T_R/2), at bilinear order, becomes
-(g³/16π²)(d_R/3) ∫ eps^{mnrs} c_a d_r G^b_m d_s G^c_n.
That is BM's (BIMSp1_BonDeGG) second line exactly, with sign and without S_2. This needs only the tensor eps^{mnrs}, so no eps^0123 value enters. Together with the worker's two engine fits (engine vs BM-L, engine vs CFV, both with s_M = +1), the three sign statements are mutually consistent. BM l.3814–3821 (L-model, overall sign + because d_L = -d_R̂) is quoted correctly.

**(c1) CFV (A21) structures and overall sign, and the l.1031 "slip": CONFIRMED, with a wording caveat.**
By hand from (a2General): the only eps V V source is X²/2 with X ⊃ (i/2) gamma gamma V_mn. That gives (i/8π²) tr[T_A gamma5 a2] ⊃ (eta/16π²) tr[T_A eps V V] for tr(gamma gamma gamma gamma gamma5) = 4i eta eps. Matching the printed -tr[T_A a2^eps] needs eta = -1, as the worker says. The bilinear terms of CFV (coeffFINAL) C^1 also agree with (A21) (hand check, and r4 (iv) reproduces Table c1 = (-1/3, 1/3, -1/6) from (coeffFINAL)).
Caveat: as a tensor statement this is independent of the eps^0123 convention. l.1031, the prefactor chain (anomalyFerm1) → (4dfermionAnomaly1) → (anomalyFerm2), and (A21) cannot all hold. That l.1031 is the wrong one is decided only by external input: physics and agreement with BM. The note should say this, rather than presenting l.1031 as wrong from CFV's formulas alone.

**(c2) eps line of CFV (LctA2) is a factor 2 too large: CONFIRMED, and pinned down inside CFV's own paper.**
- r2 (variation test inside CFV conventions, three representations obeying (georgi) exactly: su(3) with T_L = U T_R U†; su(2) with spin 1 vs spin ½ ⊕ 0; su(3) ⊕ u(1) on C⁴): delta(line 1 as printed)/∫tr[alpha_A a2^eps] = 2.000000000000 in all 9 configurations. A free fit of the three eps operators gives 1/2 × (8/3, 4i, 4i/3), so the overall factor is uniform. For su(2) the two quartic operators have zero variation (singular values 0, consistent with CFV l.1588), so only the first coefficient is determined there.
- The same script, same Tr: delta(line 2)/∫tr[alpha_A a2^noeps] = 1.000000000000 in all 9 configurations. This rules out reading "Tr" in (LctA2) as a differently normalised trace.
- A T_A = (T_R - T_L) normalisation (no ½) cannot produce a uniform factor, because the line-1 operators are of degree 1 and degree 3 in A, and the factor is uniform. This is ruled out. Symmetrisation conventions are also ruled out: r2 compares functionals, and r4 compares tensors after full antisymmetrisation and after projecting out the IBP-ambiguous part.
- **Decisive internal evidence (r4):** written in CFV's own basis (I^4, I^5; parametrisations l.781–791, the xi5 one parsed from the TeX), (LctA2) line 1 is xi4 = 1/3, xi5_LLLR = xi5_LRLR = i/36. CFV's own Table tab:CTDRresults gives xi4 = 1/6 and xi5 = i/72, exactly half. The master equation C^1 + ĉ^1(xi4) = 0 (hat-coefficient l.645, ctvar l.591, rederived by hand), with C^1 from (coeffFINAL), forces xi4 = 1/6 (residual 4e-16), i.e. the Table value. So CFV's statement at l.1513 ("Substituting these in (gencount) one reproduces exactly the bosonic terms in (LctA2)") fails for the eps line by exactly 2. The misprint is in (LctA2) line 1. The tables are right.
- Not checked: journal version and later arXiv versions. This needs doing before listing as an I-item.

**NEW (referee): a second CFV inconsistency.** (solpodd) l.882 states xi4 = c1_LLR/2. With Table c1_LLR = -1/6 that gives -1/12, against Table xi4 = 1/6 and against the master equation (r4). The consistent relation is xi4 = -c1_LLR. Single referee code, trace algebra only: a minor candidate misprint.

**(d) I4 relative sign is the g → -g convention; only S_2(R) is a misprint: CONFIRMED.**
r3 results, su(3), g = 0.7:
- WZ-fixed b/a = +0.1166667 (BM) and -0.1166667 (BS), i.e. kappa g/6, on 3 configurations each.
- Printed ratios: consistent in each paper's own convention.
- With S_2 = 1/2 kept in the d-term: b/a = 0.2333, which fails WZ.
- BS (ABJexplicit): WZ residual 3e-15 with D' = dfs, and 1.24 (fails) with D' = D_BM.
By hand: BS's sG = d c + g f c G and s psi = -i g T c psi are BM's with g → -g. That flips only the O(g³) term, which is exactly the printed difference (BS l.8862–8864 vs BM (Anomalies) l.3133). The footnote at BS l.8793 announces the convention change. It refers to other equations (bDVariationGGTerm, DeltaDotGammaDivChiralYM), not to the anomaly equation, so the note should cite it as "announces the convention change", not as "explains this sign". r3 checks numerically, for su(3), that WZ fixes b/a = kappa g/6, and that the printed ratios are consistent in their own conventions. With S_2(R) kept in the d-term only, WZ fails. BS (ABJexplicit) is WZ-consistent with D' = d f + d f + d f = 2 D_BM, and not with D' = D_BM (r3). r3 also confirms BM's identity (-i)3! Tr[T^a T^[b T^c T^d]] = ½(dfs) numerically. Index bookkeeping for ABJexplicit (eps lower, d^mu upper, hand): both structures get a factor -1 relative to BM's form, so the ratio is -g/6 with D' = 2 D_BM.
Side remark for the note: (ABJexplicit) is written with adjoint-representation d-symbols d_A ("T_adj"), which vanish for SU(N). This looks like a separate oddity or misprint in BS that is not part of I4. Flag it; do not build on it.

**(e) BM eq. (ABJ) sign: CONFIRMED.**
r1: explicit d = 6 BMHV realisation (Dirac and Weyl reps), with BM's gamma5 = -(i/4!) eps_{mnrs} gamma gamma gamma gamma = i gamma^0 gamma^1 gamma^2 gamma^3 (eps^0123 = +1, l.531) and tr 1 = 4 normalisation. The trace is -8i(d-4) eps_{mnrs}; BM print +8i. By hand: {gamma^a, gamma5} gamma_a = 2(d-4) gamma5 and tr(gamma5 gamma_m gamma_n gamma_r gamma_s) = -4i eps_{mnrs}. Minor, and it affects nothing downstream.

## Line-number and label audit (all verified in the TeX)
CFV: l.212 (indices 0..3) ✓; l.1031 (+4i eps) ✓; (A21) at l.1296 ✓; (LctA2) at l.1467–1471 ✓; l.1588 (eps line vanishes for EW) ✓. BM: l.477 mostly minus ✓; l.531 eps^0123 = +1 ✓; (Gamma5BMdef) l.542 ✓; (ABJ) l.548 ✓; l.723–725 BRST ✓; (BIMSp1_BonDeGG) l.2656 ✓; (BIMSp1_BonDeGGG) l.2704 ✓; (Anomalies) l.3133 ✓; l.3814–3821 ✓. BS review: l.3022 mostly minus ✓; l.733 eps_0123 = -1 ✓; l.3474 ✓; (traceformula) l.3371–3372 ✓; l.8679 D = d + igGT_R ✓; l.8693 sG ✓; footnote l.8793 ✓ (see the wording caveat under (d)); l.8862–8864 ✓; (ABJexplicit) l.6830 ✓; (DabcdRelation) l.6841 ✓. trackJ.tex l.33 (two-contraction rule), l.152 (weak points) ✓; trackB.tex l.40 ✓.

## Required revisions
1. (c2): add the CFV-internal evidence: Table tab:CTDRresults (xi4 = 1/6, xi5 = i/72) is exactly ½ of (LctA2) line 1, the master equation with (coeffFINAL) gives the Table value, and the claim at l.1513 fails. Drop or weaken "unless I have misread a normalization convention": line 2 with the same Tr has ratio 1, and the factor is uniform across A-degrees. Cite calc/refJ11/r2, r4 as the second and third codes.
2. Add the new candidate I-item: CFV (solpodd) xi4 = c1_LLR/2 is inconsistent with its own table (should be -c1_LLR) [referee, r4, minor].
3. (c1): state that l.1031, the prefactor chain and (A21) are mutually inconsistent as tensor identities, and that the choice "l.1031 is the slip" rests on physics and on BM agreement. Add the direct BM↔CFV bilinear check (Minkowski only), which supports this.
4. (d): cite the footnote l.8793 as announcing the convention change (it names other equations). Mention the d_A (adjoint) oddity in (ABJexplicit) as a separate remark.
5. (0)/(a): note that "physical" means t = -i tau with eps_1234 = +1 for x_4 = i t.
6. Before any I-listing: check the CFV journal version and later arXiv versions, and BM's published version for (ABJ).

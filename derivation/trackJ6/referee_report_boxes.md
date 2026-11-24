# Referee report, J6d: boxes, W self-energy and coupling renormalization in the beta/mu ratio, BMHV minus NDR

Worker note: derivation/trackJ6/trackJ6_boxes.tex; worker code: calc/trackJ6d/.
Referee code: calc/refJ6d/ (no worker module imported).
- `box_ref.py`, `box_int.py`: the boxes. `box_int.out` has the output.
- `misc_ref.py`: the projection constants and the self-energy numerator.
- `w_ref.py`: the self-energy integrals.
- `run_all.sh` runs everything.

## Method (independent of the worker's)

The worker realizes gamma-hat as g5 (x) Gamma-hat in FORM. I used a different route.

- **Dirac algebra.** I used explicit Dirac matrices of the irreducible Clifford algebra in D = 4 + nh dimensions, Minkowski metric, at nh = 0, 2, 4, 6, 8 (and 10 as a check point).
  - The BMHV gamma5 is i g0 g1 g2 g3. It anticommutes with gammabar and commutes with gammahat, and both properties are asserted in the code.
- **Loop momentum.** Exact D-dimensional symmetric integration: <k^{r1}..k^{r2n}> = (k^2)^n/[D(D+2)..(D+2n-2)] times the sum over pairings.
- **Reconstruction in nh.** The pairing sums are polynomials in nh. I reconstructed them by exact rational interpolation. The maximum degree found is 2, so five points over-determine them. nh = 10 is an extra check, and all 640 coefficients pass it (box_int.out).
- **Diagrams, signs, projection.** I built my own diagrams, momentum routing and signs, with the full R_xi pieces of both bosons and general (l_f, r_f, h_f) on all four fermions. The projection onto gbar P_X (x) gbar P_Y uses per-line traces normalized by 2^{(D-4)/2}.
- **Radial integrals.** I wrote my own: analytic in Feynman gauge, and mpmath quadrature for general xi.
- **Self-energy.** Analytic, using Feynman parameters and exact D-dimensional integrals. The numerator identity was checked separately with explicit matrices.
- **Not independent.** The per-line hat trace fixes the evanescent four-fermion convention, and it is the same convention the worker uses: tau = 1 and a = -3/4, which I verified below. I did not vary that convention numerically; see point C below.

## Verdicts

| # | Claim | Verdict | Referee numbers |
|---|---|---|---|
| 1 | gamma W and Z W boxes: BMHV - NDR = 0 at D = 4 with a photon mass, for general (T_L, T_R, That), general xi_W, xi_N, all four projections, beta and mu | **CONFIRMED** | Zero for every (W piece, N piece, diagram, projection). The coefficients are polynomials over D(D+2)..., so there is no 1/nh. In Feynman gauge, exactly in nh: D13: -nh(h1h3 - 3l1l3)/(nh+4); D23: +nh(h2h3 - 3l2l3)/(nh+4); D14: +nh(h1h4 - 3l1l4)/(nh+4); D24: -nh(h2h4 - 3l2l4)/(nh+4). At first order this is the worker's -/+ nh/4 (...). |
| 2 | LR, RL, RR vanish; no T_R or That at nh = 0 | **CONFIRMED** | Both hold for every propagator piece. |
| 3 | NDR boxes, Feynman gauge: gamma W gives 3L (beta) and L (mu); the Z W formulas; Z W beta - mu = 2 ln(M_Z^2/M_W^2) (alpha/4pi) | **CONFIRMED** | Same expressions: g^2(6s^4 - 10s^2 + 5) ln(1/c_W^2)/(2 s_W^2) for beta, and with 2s^4 for mu. Sum beta - mu = (alpha/pi) ln(M_Z/lambda). The comparison with Sirlin's log is recalled, not checked against the paper (it is textbook). |
| 4 | The xi_N and xi_W parts of the NDR box are equal for beta and mu | **CONFIRMED** | Exact zero, not merely numerical, for gamma and Z at (xi_W, xi_N) = (3/7, 5/3) and (9/4, 2/9), with lambda^2 = 1e-2. The projected coefficients are themselves identical. |
| 5 | The projection implements tau = 1 (HV) and a = -3/4 (NDR) | **CONFIRMED** | Explicit matrices give: uncrossed 16 + 3nh, crossed 4 + 3nh, and sum_hat ghat ghat (x) ghat ghat = nh. These match b3_proj.out and are the a = -3/4 member of both E18 forms. |
| 6a | Dimensional IR: the hard box BMHV - NDR reproduces E18 classes b and c2 (+1 Q_uQ_e, -1 Q_dQ_e) at c_gamma = 1; at c_gamma = 0 the values are +/- 3/2 | **CONFIRMED** (numbers) | D13 gives +1 at c = 1 and +3/2 at c = 0, in units Q_uQ_e. D23 gives -1 and -3/2, in units Q_dQ_e. |
| 6b | "In pure DR the LEFT photon must carry the same evanescent coupling as the SM one" | **REFUTED as stated** (overstated) | See point A. The c_gamma dependence of the hard box is universal and cancels in the beta/mu ratio. It matters only for the class-by-class identification and for C_beta, C_mu separately. |
| 7 | Pi_WW, fermion loop: BMHV - NDR = -(g^2/6)(1/16pi^2) pbar^2 gbar per doublet, purely non-transverse, independent of the IR mass; NDR pole -(2/3) g_W^2 (p^2 g - pp)/eps | **CONFIRMED** | Explicit matrices give sym N_BMHV - N_NDR = 2 khat^2 gbar^{mu nu} (deviation < 1e-15). The integral (nh/D) int l^2/(l^2 - Delta)^2 = -i Delta/16pi^2 then gives Delta Pi = (g_W^2/16pi^2) gbar (2 m^2 - pbar^2/3). This is **exact in p**: there is no O(p^4) term, contrary to the "+O(p^4)" in the note. |
| 8 | KSW's delta F_W cancels it exactly | **CONFIRMED** | KSW main.tex l.1844 has (1/16pi^2)(1/2) dF_W Wbar Boxbar Wbar, and l.3559 has dF_W = -(N_f/3)(1+N_c) g_W^2 S_2(F_L), which is -g^2/6 per doublet. My Feynman rule gives Pi_ct = -dF_W pbar^2 gbar = +g^2/6 pbar^2 gbar, so the sum is 0. |
| 9 | p = 0: degenerate doublet 2m^2; t-b loop m_t^2 per colour, i.e. N_c g^2 m_t^2/(32 pi^2) | **CONFIRMED** | Its removal by KSW's Higgs-sector counterterm is **UNVERIFIED**, as the worker says. |
| 10 | The W propagator, delta g and finite symmetric counterterms cancel in the ratio | **CONFIRMED** [P] | They are the same function at q^2 = O(MeV^2) for both processes. |
| 11 | Assembly table | **CONFIRMED as arithmetic** | The vertex rows are taken from the refereed E19/J6c output. I spot-checked them: 2Delta_l = 2 x the E19 universal residues, and S2/S3 = e^2(xi_A - xi_W)/9 and e^2(xi_A - xi_Z)/9. One row is missing from the note's table; see revision 5. |
| 12 | Headline: BMHV - NDR of the beta/mu ratio is 0 with a restoring counterterm | **CONFIRMED in the photon-mass scheme**; **IR-regulator dependent** in its split, see point B | |

## Points of substance

### A. The c_gamma dependence is universal

Summing the four diagrams gives the total O(nh) coefficient, in Feynman gauge:

    d/dnh (BMHV - NDR) = -(1/4) [ (h1 - h2)(h3 - h4) - 3 (l1 - l2)(l3 - l4) ].

For the photon this is proportional to (Q1 - Q2)(Q3 - Q4). That factor is Q_W^2 = -1 for both beta decay (u, d; e, nu) and mu decay (nu_mu, mu; e, nu_e). So in dimensional IR the total hard box difference is (c_gamma^2 - 3)/2 x (alpha/4pi) for **both** processes: -1 at c = 1 and -3/2 at c = 0. My output prints these totals for beta and mu separately.

Consequences:
- B_beta - B_mu = 0 also in dimensional IR, at this convention.
- The c_gamma mismatch between an SM photon and a D-dimensional LEFT photon shifts C_beta and C_mu by the same amount. It drops out of the ratio.
- The worker's "must" is therefore a requirement only for the per-diagram identification with E18's classes and for C_beta on its own. It is not a requirement on the matching of the ratio.
- A LEFT with a gammabar-only photon would itself need restoring counterterms, since the vector current is not conserved in D dimensions with a D-dimensional kinetic term. So "use the same c, or convert" is the correct wording.

### B. IR-regulator dependence of the zero

With a common massive IR regulator (photon mass λ), every box integral is UV and IR finite. Any choice of evanescent four-fermion operator then changes the box only by O(nh) x finite, so the box zero holds for **every** (tau, a). That is confirmed.

The J6b vertex blocks used for Delta_q and Delta_l were computed with a common IR mass as well (trackJ6_brokenphase.tex l.27 and l.33), so the assembly is internally consistent.

With dimensional IR the split changes:
- The photon-exchange vertex and wave-function loops at q = 0 become scaleless, so BMHV - NDR of the loops is 0.
- Delta_q - Delta_l is then the photon part of the restoring counterterm alone, which is non-zero and non-universal.
- The boxes stay universal at the worker's convention (point A).
- So the SM-side "zero in the ratio" holds only in the photon-mass scheme. In pure DR the SM-side ratio difference equals minus the LEFT's Delta r_beta - Delta r_mu. By the per-class formulas of E18 (a4_left.out), and assigning mu - e to the crossed class c2, that is -(8a/3 - 2tau/3 + 20/9) = +4/9 at (tau, a) = (1, -3/4). This value comes from class a1, the flipped Q_uQ_d term.
- These DR-IR statements are **[C]**: inferred from method of regions plus E18's class formulas, not computed. The physics is consistent: the IR regulator dependence is matched by the LEFT. But the claim and the index text must name the regulator.

### C. Convention dependence of box universality in dimensional IR [C]

I combined:
- the per-diagram correspondence hard(D) = -Delta r_class(tau, a), which is checked here only at tau = 1, a = -3/4;
- the E18 class formulas: b gives -2a + tau/2 - 3, c2 gives -2a + tau/2 - 1.

With X = tau/2 - 2a, these give B_beta^hard - B_mu^hard = 4(X - 2)/3 (alpha/4pi). This vanishes only at X = 2, which is the worker's projection.

So "the box part of the ratio is scheme independent in pure DR" holds only for evanescent definitions with tau/2 - 2a = 2. In the photon-mass scheme it holds for all of them.

The worker's remark "Evanescent four-fermion structures ... matter only at two loops" is true only in the photon-mass scheme. In DR-IR matching they already matter at one loop, through X. I did not compute this at other (tau, a) values.

### D. Minor points

- Pi_WW is exact in p: delete "+O(p^4)".
- The worker table omits a row: "BF gauge, separate xi, E16(xi -> xi_b)". In a1_ratio.out it gives S0/S1 ratio 0, and for S2/S3/gen the same E19 remainder e^2/9[...] as in conventional gauge. The summary's "BF common xi" is correct, but the separate-xi BF case should be listed so the table is complete.
- The worker ran the individual python steps outside compute2.lock. They were short, so this has no physics consequence.

## Required revisions

1. **Name the IR regulator.** In the abstract, the answer list, the table caption and the proposed index text, write "with a common massive IR regulator (photon mass, as in the J6b vertex blocks)" for the zero of the β/μ ratio. Add a sentence that in pure dimensional IR the split changes: the boxes stay universal only at X = τ/2 − 2a = 2, the photon vertex loops become scaleless, and the SM-side ratio difference becomes the LEFT's −(Δr_β − Δr_μ), e.g. +4/9 (α/4π) at (1, −3/4) [C].
2. **Replace the c_γ conclusion.** Replace "in pure DR the LEFT photon must carry the same evanescent coupling" with: "the hard-box difference is −(1/2)[(h1−h2)(h3−h4) − 3(l1−l2)(l3−l4)], i.e. (c_γ² − 3)/2 (α/4π) for both β and μ decay. The c_γ mismatch with a D-dimensional LEFT photon is universal and cancels in the ratio; it matters for the class-by-class comparison and for C_β, C_μ separately (use the same c or include the conversion)."
3. **Add the convention caveat (point C).** Box universality in DR-IR holds for τ/2 − 2a = 2 only [C]. Qualify "evanescent four-fermion operators matter only at two loops" as true in the photon-mass scheme.
4. **Π_WW is exact in p.** Delete "+O(p⁴)".
5. **Complete the table.** Add the background-field, separate-ξ, E16(ξ_b) row (S2/S3/generic: the E19 remainder) or state why it is omitted.
6. **Weak points.** Record that the referee used an independent algebra method but the same per-line hat-trace projection convention, so the (τ, a) dependence was not varied numerically.

## Status for the index entries

- **E19**
  - Replace "Boxes ... argued [P]" with the computed statement: "γW and ZW boxes BMHV − NDR = 0 at D = 4 for general (T_L, T_R, T̂) and ξ's, β and μ, with a photon mass [S, two codes]; fermion-loop Π_WW difference −(g²/6)p̄²ḡ per doublet (exact in p), cancelled by KSW δF_W [S, two codes]; W propagator and δg cancel in the ratio [P]."
  - Status: ESTABLISHED (two codes), **with the qualifier "photon-mass IR regulator"**.
  - Add the ratio table.
  - In the J6c update, drop "conditional on J6b's argued boxes and W propagator".
  - R: derivation/trackJ6/referee_report_boxes.md (calc/refJ6d).
- **E18**
  - The SM-side check of classes b and c2 at τ = 1, a = −3/4, c_γ = 1 is ESTABLISHED (two codes, one convention point).
  - Do not write "SM-side scheme independence computed" without "in the photon-mass scheme".
  - Add: in DR-IR the hard-box c_γ dependence is universal (cancels in β/μ); box universality requires τ/2 − 2a = 2 [C]. The c_γ "must" remark is not to be indexed.
  - Class a1 from the SM side: OPEN.
- **E16, or a new line**
  - Π_WW gauge-sector check: ESTABLISHED (two codes; analytic and explicit-matrix numerator).
  - The m_t² W-mass shift N_c g² m_t²/(32π²) is ESTABLISHED as a number. Its cancellation by KSW's φ†φWW counterterm is OPEN.
- **J6 open list**
  - Remove "explicit boxes and W self-energy".
  - Add: the m_t² vs KSW Higgs-sector comparison; an SM-side check of class a1 and of the (τ, a) dependence in DR-IR (the per-diagram correspondence away from X = 2); a DR-IR version of the ratio assembly.

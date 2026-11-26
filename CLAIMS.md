# Claims, status and code

This maps each result of the paper *Ginsparg–Wilson and BMHV: what transfers in each direction* to its section, its credit (ours / partly ours / known), its status, the code that computes it and the independent check. IDs are the internal labels used in `derivation/` and `calc/`; the paper itself does not print them. Section numbers refer to the draft of 2026-11-26.

Status: **ESTABLISHED** (computed and recomputed by an independent second code), **SINGLE-CODE**, **PROOF** (complete proof under stated hypotheses, re-derived independently), **ARGUED**, **CONJECTURE**, **KNOWN** (prior art, reproduced).


## Group A: the GW relation in BMHV and the mode picture

| ID | Section | Statement | Credit | Status | Code / independent check |
|---|---|---|---|---|---|
| A1 | Sec. III A | free BMHV obeys a GW relation, $R=-2i\hat{\slashed p}/p^2$ | partly (form only) | ESTABLISHED | `calc/check_step1.py`, `calc/trackA/check_gw_2d.py` / `calc/refA` |
| A2 | Sec. III A | every invertible $D$ obeys GW with $R=\gamma_5\{\gamma_5,D^{-1}\}$ | known | KNOWN | --- |
| A3 | Sec. III A | gauged relation is an equation-of-motion symmetry | known | ESTABLISHED | `calc/trackA`, `calc/trackB` / `calc/refA`, `calc/refB` |
| A4 | Sec. II | anomaly benchmarks (2D, 4D), signs | known | KNOWN +ESTABLISHED | `calc/trackA/oneloop.py`, `calc/trackB`, `calc/trackJ11` / `calc/refJ11` |
| A5 | not in the paper (earlier draft; see `derivation/`) | 2D chiral Schwinger model, $a=0$ and $a=1$ | known (our check) | KNOWN +ESTABLISHED | `calc/trackA/bmhv2d.py`, `calc/trackJ3/j3_a5_check.py` / `calc/refA`, `calc/refJ3` |
| A6 | Sec. III F | $D'=\hat D_AS_A\bar D_A$, $R'=2\hat D_A^{-1}$ | ours (minor) | ESTABLISHED | `calc/trackB/check_dprime.py` / independent derivation, `derivation/trackB/referee_report.md` |
| A7 | Sec. III F | field-independent $R$: no member with $D'$ and $R$ local | ours (negative) | ESTABLISHED | `calc/trackA/gw_variants.py`, `calc/trackC/c06_newD_algebra.py`, `calc/trackC/c07_newD_oneloop.py` / `calc/refF` (f1--f3) |
| A8 | not in the paper (earlier draft; see `derivation/`) | Larin's $Z_5$, $Z_5^p$; covariant hat | partly (reading) | ESTABLISHED | `calc/trackD` / `calc/refD` |
| B1 | Sec. III A | mode lemma at one loop | known | KNOWN +ESTABLISHED | `calc/trackA/hat_measure.py` / `calc/refA`, `calc/refB`, `calc/refE` |
| B2 | Sec. III B | $R$ dictionary for the packagings P1, P2 | partly (dictionary) | ESTABLISHED +ARGUED | `calc/trackE` (e2) / `calc/refE` |
| B3 | Sec. III B | BMHV is the Wilson analogue | known | KNOWN | --- |
| B4 | Sec. III C | one-loop counterterms as rational terms | known | KNOWN +ESTABLISHED | `calc/trackB/check_tower_counterterms.py`, `calc/trackJ/j7_openline.py` / `calc/refF/f4_tower.py` |
| B5 | Sec. III D | literal rule fails at two loops | known structure | ESTABLISHED | `calc/trackH`, `calc/trackJ4` / `calc/refH`, `calc/refJ4` |
| B6 | Sec. III C | CKS relation for the gauge group | partly | ESTABLISHED | `calc/trackJ/j4_lattice.py` / `calc/refJ/r1_lattice.py` |
| B7 | Sec. III C | eq. (★), $\Delta_{\rm BMHV}=[J_m]_{m^0}$ | partly (CKS identification, non-abelian) | ESTABLISHED | `calc/trackJ` (j1--j6), `calc/predraft/a2_abelian.py`, `calc/trackSC2` / `calc/refJ/r4_bmhv_link.py` |
| B9 | Sec. III D | subtracted lemma, the subtracted lemma, under (L1), (L2) | partly (weights, route) | PROOF | `derivation/trackB/trackB_twoloop_rule.tex` / `derivation/trackB/referee_report_twoloop_rule.md` |
| B9 | Sec. III D | two loops, fermion | partly (weights, route) | ESTABLISHED | `calc/trackJ4` / `calc/refJ4` |
| B9 | Sec. III D | two loops, photon $N$ | partly (weights, route) | ESTABLISHED | `calc/trackJ4`, `calc/trackJ4b` / `calc/refJ4b` (and Forcer direct) |
| B9 | Sec. III D | grouping $R_j$, $C_FC_A$ | partly (weights, route) | ESTABLISHED | `calc/trackJ4c` / `calc/refJ4c` |
| B9 | Sec. III D | three loops, $Y^2(\Tr Y^2)^2$ | partly (weights, route) | ESTABLISHED | `calc/trackJ4d` / `calc/refJ4d` |
| B9 | Sec. III D | three loops, $Y^4\Tr Y^2$ | partly (weights, route) | ESTABLISHED | `calc/trackJ4d`, `calc/trackJ4e` / `calc/refJ4e` |
| B9 | Sec. III D | three loops, $Y^6$ ($\xi=1$: Paper II; general $\xi$: two rule codes) | partly (weights, route) | ESTABLISHED | `calc/trackJ4f` / `calc/refJ4f` |
| B9 | Sec. III D | three-loop weights $1,\frac12,\frac13$; region completeness | partly (weights, route) | PROOF (hard region); ARGUED (soft regions) | `derivation/trackB/trackB_threeloop_weights.tex` / `derivation/trackB/referee_report_threeloop_weights.md` |
| B10, D9 | Sec. III E | locality classes of $R$; bounded $R$ protects the mass |  | ESTABLISHED | `calc/trackR1` / `calc/refR1` |
| H1 | Sec. III F | false as stated: ``evanescent $R$ is as good as local $R$'' | ingredients known | ESTABLISHED | `calc/trackB`, `calc/trackD` / `calc/refB`, `calc/refD`, `calc/refE` |
| H2 | Sec. III F | false: counterterms from a GW form with field-independent $R$ | ours | ESTABLISHED | `calc/trackA`, `calc/trackC` / `calc/refA`, `calc/refF` |
| H4 | Sec. III F | false: ``overlap-like BMHV'' with $R=c\hat{\slashed\partial}/\mu^2$ | ours | ESTABLISHED | as A7 |
| H20 | Sec. III F | counterterms $\neq$ measure term (numbers) | known in substance | ESTABLISHED | `calc/trackJ3` / `calc/refJ3` (r1, r2) |

## Group B: theory B (continued-codimension defect)

| ID | Section | Statement | Credit | Status | Code / independent check |
|---|---|---|---|---|---|
| C1 | Sec. IV A | continued defect, weight-1 zero mode, $\coth^n$ | ours (observation) | ESTABLISHED | `calc/trackF` (f1--f7) / `calc/refFF` |
| C2 | Sec. IV A | theory A, $\Pi$ with a single $1/n$ pole | partly | ESTABLISHED | `calc/trackF/g3_modulus_regulator.py` / `calc/refFF` |
| C2 | Sec. IV A | four-photon local term, constant field | partly | ESTABLISHED | `calc/trackSC2` / `calc/refFF`, `calc/refSC2` |
| C2 | Sec. IV A | tower local term at $p\neq0$; zero-mode remainder | partly | PROOF (leading term in $p/\Lambda$), bounded variation ARGUED ; remainder SINGLE-CODE | `calc/trackSC3` / `calc/refSC3` |
| C3 | Sec. IV B | $\Sigma_{00}$, $Z_1=Z_2$ | ours | ESTABLISHED | `calc/trackF` (g1, g2), `calc/trackF2` (b2) / `calc/refF2`, `calc/refF4` |
| C4 | Sec. IV B | $\alpha_M-\alpha_c=3$; split at $\xi=1$; general $\xi$ | partly | ESTABLISHED ; ESTABLISHED ; ARGUED | `calc/trackF2` (b3), `calc/trackF8` (s1) / `calc/refF4`, `calc/refF10` (r3) |
| C5 | Sec. IV B | bulk-photon vacuum polarization | partly | ESTABLISHED | `calc/trackF` (h1, h2) / `calc/refF3` |
| C6 | Sec. IV B | vertex at $\hat k_e\neq0$ | ours | ESTABLISHED | `calc/trackF3`, `calc/trackSC2` / `calc/refSC2` (r3), `calc/refF5` |
| C7 | Sec. IV B | $\gamma_5$-even sector needs no BMHV finite counterterm | partly | ESTABLISHED within scope | as C3, C6 |
| C8 | Sec. IV B | brane photons (a0), (a1), (a2) | ours | ESTABLISHED | `calc/trackF2` (b4), `calc/trackSC2` / `calc/refF4` |
| C9 | Sec. IV B | orders of limits | partly | ESTABLISHED | `calc/trackF`, `calc/trackF2` / `calc/refF2`, `calc/refF3` |
| C10 | Sec. IV B | mismatch remainder reproduced by theory B | known (our reproduction) | KNOWN +ESTABLISHED | `calc/trackF2`, `calc/trackF3` / `calc/refF3/r3_bmhv_YL.py`, `calc/refF5` |
| C11 | Sec. IV D | (i), (ii): $\hat K\neq0$ tower, $\hat K=0$ triangle | partly | ESTABLISHED | `calc/trackF4` / `calc/refF6` |
| C11 | Sec. IV D | (iii): $\hat K=0$ triangle with bulk legs; mechanism | partly | ESTABLISHED ; ARGUED | `calc/trackF10` / `calc/refF12` |
| C11 | Sec. IV D | (iii): $\hat K=0$ box with bulk legs, rays | partly | ESTABLISHED | `calc/trackF11`, `calc/trackF12` / `calc/refF13`, `calc/refF14` |
| C11 | Sec. IV D | (iv): two-loop odd function, $k_2^B=0$ | partly | ESTABLISHED (Feynman part, counterterms); $\xi$ part PROOF +ESTABLISHED ; 4D finiteness SINGLE-CODE ; $K$-integrated value open | `calc/trackF7`, `calc/trackF9` / `calc/refF9`, `calc/refF11` |
| C11b | Sec. IV E, IV F | $\hat K=0$ prescription; $n=1$ averages | partly | as in Sec. V | `calc/trackF5`, `calc/trackF10` / `calc/refF7`, `calc/refF12` |
| C11c | Sec. IV E, IV F | non-abelian theory B, boxes | partly | ESTABLISHED ; gauge/ghost sector and UV weight beyond four insertions ARGUED | `calc/trackF6na` / `calc/refF8` |
| C12 | Sec. IV G | practicality | ours (negative) | ARGUED | cost data from `calc/trackJ8b` |
| C13 | Sec. IV C | Theorem 1 (two loops, even sector) | ours | PROOF | `derivation/trackF/trackF_twoloop_even.tex`, `calc/trackF8` / `calc/refF10` |
| C13 | Sec. IV C | two-loop $\pi_R^{(2)}$, $\omega$ independent up to local terms | ours | ESTABLISHED ; Ward identity at $n=-1.2$ SINGLE-CODE ; face classification ARGUED | `calc/trackJ8b` / `calc/refJ8b` |
| H6, H7 | Sec. IV G | false: theory B as a counterterm-free chiral regulator; photon-line regulators evade $(5+\xi)/6$ |  | ESTABLISHED | as C9, C10, C11 |

## Lattice appendices and benchmarks

| ID | Section | Statement | Credit | Status | Code / independent check |
|---|---|---|---|---|---|
| D1 | App. D | mass protection by the Clifford grading |  | ESTABLISHED | `calc/trackG` (g5) / `calc/refG` |
| D2 | App. D | central branch, site parity |  | KNOWN (+ one-loop check) | `calc/trackG` |
| D3 | App. D | sterile partner $=$ Golterman--Petcher shift symmetry |  | PROOF ; KNOWN in words | `derivation/trackG/trackG.tex` |
| D4 | App. D | dead lattice candidates |  | ESTABLISHED | `calc/trackG` (g1, g3) / `calc/refG` |
| D5 | App. D | conditional no-go |  | ARGUED | --- |
| D6 | App. D | ghost counterterm transfer |  | KNOWN | --- |
| D7 | App. D | RSS vs modern BMHV, one loop; two loops |  | SINGLE-CODE ; ARGUED | `calc/refRSS/vacpol.py` |
| D8 | App. D | no-go for exponentially local $D$; Gevrey $f(-\Delta[U])$ |  | KNOWN in substance; PROOF | `derivation/trackG/trackG_nogo.tex` / `derivation/trackG/referee_report_nogo.md` |
| D8 | App. D | cut-out Wilson term, one-loop masses |  | ESTABLISHED ; limit and $O(g)$ obstruction PROOF | `calc/trackG2` (h2) / `calc/refG2` |
| D8 | App. D | GW-type variant $D'$ |  | PROOF +ESTABLISHED ; index in 2D; locality for general fields ARGUED | `calc/trackG2` / `calc/refG2` |
| D8 | App. D | Reisz constants of the cut-out term; applicability; all-orders renormalizability |  | ESTABLISHED ; PROOF ; ARGUED | `calc/trackF11/v3_reisz.py` / `calc/refF13/r4_reisz.py` |
| G1, G7, G9 | App. E | matching chain; no unique symmetric scheme; practitioner list |  | ARGUED (G7 numbers ESTABLISHED ) | `calc/trackK` / `calc/refK` |
| G2 | App. E | bilinears |  | KNOWN +ESTABLISHED (pseudoscalar $8C_F$, $c_T$, $C_m$ not found in print) | `calc/trackK/k2_bilinears.py` / `calc/refK` |
| G3, G4 | App. E | chirality-violating terms; same-line part |  | KNOWN +ESTABLISHED ; ESTABLISHED | `calc/trackK` (k3, k4) / `calc/refK` |
| G6 | App. E | $\Delta r$, $B_K$ (VLL; non-VLL) |  | ESTABLISHED | `calc/trackK`, `calc/trackK2` / `calc/refK`, `calc/refK2`, `calc/refK_BW` |
| G8 | App. E | $(8,1)$ admixture |  | ESTABLISHED | `calc/trackK` (k3, item 8) / independent counterexample |
| G10 | App. E | one-loop penguins |  | SINGLE-CODE | `calc/trackK/k5_penguin.py` |
| G11 | App. E | RI-(S)MOM at one loop; direct HV integration |  | ESTABLISHED ; SINGLE-CODE | `calc/trackK2`, `calc/trackSC5/hvsmom.py` / `calc/refK2` |
| G13 | App. E | closed $\tilde Q_1$ penguin; closed $V{+}A$ loop |  | ESTABLISHED ; SINGLE-CODE | `calc/trackJ13b`, `calc/trackJ13e` / `calc/refJ13b`, `calc/refJ13e` |
| G14 | App. E | open $Q_1$, $\tilde Q_5$ in HV$(\tau)$; NDR side, $V{+}A$, $L\otimes A$ |  | ESTABLISHED ; SINGLE-CODE | `calc/trackJ13e` / `calc/refJ13e` |
| G5 | App. E | NDR validation constants |  | KNOWN +ESTABLISHED | `calc/trackK/k1_validate.py` |
| G12 | App. E | singlet chain; $C_A^2$ part and quark-state $\frac32$ |  | KNOWN +ESTABLISHED ; SINGLE-CODE | `calc/trackJ13`, `calc/trackJ13c`, `calc/trackJ13d`, `calc/trackSC3`, `calc/trackSC5` / `calc/refJ13`, `calc/refJ13c`, `calc/refJ13d`, `calc/refSC5` |
| E1--E4, E7 | App. F | one- and two-loop benchmarks |  | KNOWN +ESTABLISHED | `calc/trackC`, `calc/trackH`, `calc/trackL`, `calc/trackL2` / `calc/refC`, `calc/refH`, `calc/refH2`, `calc/refL`, `calc/refL2` |

## Field-independent kernels R (negative results)

$m=|\hat k|$, $\rho=c/2\mu^2$. All ESTABLISHED.

| R | dim. | vector covariant | R local | D' local | anomaly | result |
|---|---|---|---|---|---|---|
| $R_0=-2i\hat{\slashed\partial}/\partial^2$, literal reading | 2D | no | no | -- | $a$ unchanged | $\Pi'-\Pi_{\rm std}=-(e^2/6\pi)c_+c_-\delta^{\mu\nu}$: zero in the chiral model, breaks vector gauge invariance in the vector-like model |
| $R=0$ | 2D | yes | yes | no (pole at $\bar p=0$) | lost | $\Pi=2\Pi_V$, doubled |
| $R=0$ | 4D | yes | yes | no | lost | Dirac content, $\Pi$ twice the Weyl value |
| $R=c\hat{\slashed\partial}/\mu^2$ | 2D | yes | yes (C0$\cap$C4) | no, light pole $M_1^2\approx\rho^2m^6$, $M_1M_2=m^2$ | Jacobian $e/\pi$, index zero at $\hat k\neq0$ | chiral $D$: BMHV returned ($a=0$, counterterm unchanged); vector $D$: half a Dirac determinant |
| $R=c\hat{\slashed\partial}/\mu^2$ | 4D | yes | yes | no | L\"uscher density correct | only the first PV condition, $\sum_ic_iM_i^2=-1/(\rho^2m^2)$; photon mass $\propto1/(\rho^2m^2)$ at fixed $\hat k$ |

## One-loop objects reproduced by eq. (★)

All ESTABLISHED. Codes: `calc/trackJ` (kernels, functional tests), `calc/trackSC2` (direct $a_2$), `calc/refJ` (independent check).

| object | source | value |
|---|---|---|
| abelian $\bar A\cdot\bar\partial^2\bar A$, $(\bar A^2)^2$ | Paper I [PaperI] | $-\frac16$, $+\frac1{12}$ |
| non-abelian breaking functionals (two-, three-, four-point) | BM [BM2020] | same tensors |
| gauge part of the finite counterterm | BM [BM2020] | all five coefficients |
| general counterterm, non-$\epsilon$ part, general $(T_R,T_L)$ | CFV [CFV2022] | reproduced |
| $(Y_R-Y_L)^2$, $(Y_R-Y_L)^4$, $Y_R^3-Y_L^3$ | EKSW [EKSW2024] | reproduced |
| consistent anomaly (4D) | [Bardeen1969,WessZumino1971,BZ1984] | $\frac1{24\pi^2}$ ($\frac13$ cov.) |
| JR term (2D) | 2D counterterm equation | $\frac1{8\pi}\tr A^2$ |
| consistent anomaly (2D) | [BZ1984] | $\frac1{4\pi}$ |

## Theory B: ω-independence of the two-loop photon self-energy

Test of $D_B(0;z)+D_C(z)=-2$, units $(e^2/16\pi^2)^2$. $D_B$: the more precise of two independent codes; $D_C$ exact, rounded to five digits; last column: residual with unrounded $D_C$.

| z=p²/ω | D_B(0;z) | D_C(z) | D_B+D_C+2 |
|---|---|---|---|
| $0.1$ | $-2.096917$ | $+0.09692$ | $+4.9\times10^{-6}$ |
| $1$ | $-2.831842$ | $+0.83184$ | $+1.1\times10^{-6}$ |
| $1$ ($\omega=2$, scaling) | $-2.831838$ | $+0.83184$ | $+4.5\times10^{-6}$ |
| $3$ | $-3.875454$ | $+1.87546$ | $+3.3\times10^{-6}$ |
| $10$ | $-5.206265$ | $+3.20627$ | $+3.0\times10^{-6}$ |

## Theory B: mixed G×U(1) width law

$\rho=\epsilon_B^2/\epsilon_G^2$; values at ρ=1/2 and 2 checked independently with the full amplitude.

| ρ | τ_tri | τ_box | conserved | Bardeen line |
|---|---|---|---|---|
| $0$ ($\epsilon_B=0$) | $1$ | $1$ | $B$ | endpoint |
| $\frac12$ | $\frac45$ | $\frac67$ | --- | off |
| $1$ (equal) | $\frac23$ | $\frac34$ | --- | off (symmetric) |
| $2$ | $\frac12$ | $\frac35$ | --- | off |
| $\infty$ ($\epsilon_G=0$) | $0$ | $0$ | $G$ | endpoint |

## Benchmark values reproduced (one and two loops)

$a=e^2/16\pi^2$, $L=\ln(-p^2/\mu^2)$. All entries KNOWN and ESTABLISHED unless marked.

| ID | Quantity | Value | Source |
|---|---|---|---|
| E1 | one-loop abelian counterterms (pole of $\bar S_{AA}$, evanescent pole of $\bar A\hat\partial^2\bar A$) | $2/3$, $1/3$ | [PaperI] |
| E1 | finite $\bar A\cdot\bar\partial^2\bar A$, $(\bar A^2)^2$, $i\bar\psi\bar{\slashed\partial}P_R\psi$ | $-e^2\Tr Y^2/6$, $+e^4\Tr Y^4/12$, $(5+\xi)/6$ | [PaperI] |
| E1 | finite parts of $\Pi_B$, $\Sigma_B$ | $10/9-\frac23L$, $(5\xi+1)/3-\xi L$ | [PaperI] |
| E2 | $S_{\rm fct}$ = (anticommuting $\gamma_5$, fixed reading point) $-$ BMHV, up to invariant terms (one loop) | --- | [Jegerlehner2000,OlgosoVecchi2024,AoyamaTonin1981,MSR1999] |
| E3 | one-loop abelian conversion constant $z_1=c_f+[s_B^{(1)}-s_N^{(1)}]_{\rm fin}$ | $(7+5\xi)/6=(5+\xi)/6+(1+2\xi)/3$ | [MSR1999] |
| E4 | two-loop finite counterterms (photon $\Tr Y^4$; fermion) | $11/48$; $-127/36$, $+1/27$ | [PaperI] |
| E4 | QED validation | $2/\epsilon+55/3-16\zeta_3-4L$ | [PaperI] |
| E4 | general $\xi$: all finite and breaking-pole coefficients | differences zero (fermion sector SINGLE-CODE ) | [PaperII] |
| E7 | two-loop four-photon coefficient | $-3/16$ ($\xi=1$), $c_2(\xi)=-(5+\xi)/32$ | [PaperII] |

## Three-loop fermion Ward violation (subtracted mode rule = Paper II, ξ=1)

ESTABLISHED; also in the paper's table of breaking coefficients.

| Class | x (ξ=1) |
|---|---|
| $Y^2(\Tr Y^2)^2$ | $\frac{13}{162\epsilon^2}+\frac{113}{1944\epsilon}-\frac{1993}{23328}$ |
| $Y^4\Tr Y^2$ | $-\frac1{6\epsilon^2}-\frac{169}{108\epsilon}-\frac{10}9$ |
| $Y^6$ | $\frac1{3\epsilon^2}+\frac{79}{18\epsilon}+\frac{775}{54}+\frac{58}9\zeta_3$ |

## Dead lattice candidates

Induced mass or anisotropy in units of $g^2/a$ at regulator mass 0.1. ESTABLISHED (`calc/trackG` g1, g3; `calc/refG`).

| Candidate | Induced term | Prior art |
|---|---|---|
| Wilson term only in extra dimensions | mass $0.185$; 4D doublers remain | --- |
| flatter Wilson term, $(1-\cos)^2$ | mass $0.218$ | --- |
| two-species one-link operator (4D) | anisotropy $0.110$ | [MisumiYumoto2020] \S3 |
| bosonic ``massless minus heavy'' towers | dead | --- |
| lattice PV tower | becomes domain wall/overlap | --- |

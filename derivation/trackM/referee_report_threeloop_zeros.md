# Referee report: Track M3 three-loop zeros, K3[TrY^7] = 0 and K3[TrY^5 TrY^2] = 0

Object: `trackM_structures.tex`, Secs. 2 and 3 (abelian chiral BMHV, three-photon gamma5-odd
function at (k,-k,0), u = 0, general xi). Worker code: `calc/trackM3/` (gen3.py, trY7_genuine.py,
trY7_ct_form.py, trY5trY2_form.py, dressed.py, hatmom*.py).
Referee code: `calc/refM3b/`. It does not import `calc/trackM3`. The only thing read from there is
the data file `form_work/hm5.txt`, and only so that it could be checked. Everything ran as a single
process with FORM 4.3.1 + Forcer and python/sympy/mpmath, at less than 1 GB.

## What the referee pipeline does differently (`mypipe.py`)

* **Own diagram generation.** All permutations of the labelled vertices, canonicalised under photon
  relabelling and endpoint swap. It gives 2 / 12 / 90 orderings at L = 1 / 2 / 3, the same counts as
  the worker's ordering constraints.
* **Fully Euclidean.** FORM vectors are the Forcer momenta, Q.Q = 1. There is no Minkowski-to-Euclid
  conversion of numerators. The gauge part of the photon enters as -(1-xi) rbar rbar / D^2.
* **Bar moments, not hat moments.** I write lbar_i.lbar_j = x_i x_j + tbar_ij and average tbar
  over a **rank-3** projector in the N = d-1 transverse space (`barmom.py`, own table `fw/bm5.txt`).
  The worker instead writes "full minus hat" with a rank-(N-3) hat table. No hat variable appears
  anywhere in my pipeline.
* **Kinetic counterterm insertions.** I use qbar^2/q^2 (one extra power of the line) instead of
  the worker's (1 + qhat^2/D). The bookkeeping (vertex x c, kinetic x (-c) qbar^2/q^2, n insertions
  give the n-th power) was re-derived from the chiral projections.
* **Dressed photon.** Re-derived in Euclidean form from the Feynman rules and the counterterm
  actions S_sct^1 and S_fct^1. The BMHV bubble tensor was derived by hand:
  B = G/(d-1)[(2-d) rb rb + gbar(d/2 rb^2 + rh^2)], which agrees with the worker's bracket. The
  relative sign "-B + CT" is fixed by the Feynman rules (-a per extra closed loop). It is confirmed
  by the cancellation of the bubble pole against S_sct^1.
* **Normalisation.** K_L = C * FORM_L with **one** constant C = 1/6, fixed at L = 1. No L-dependent
  sign is inserted. The derivation (§1 below) shows that the Minkowski phases give an
  L-independent constant once numerators and denominators are both Euclidean.

Shared with the worker: FORM's `trace4` for the four-dimensional gamma5 trace, and Forcer.

## 1. Attack on the calibration K_L = (-1)^{L-1} FORM/12

**Derivation.** Each additional photon on the same fermion loop contributes the following factors:
(ie)^2 from two vertices, i^2 from two fermion propagators, (-i) from the photon propagator, i from
the Wick rotation of the measure, (-1)^3 from three Minkowski denominators, and (-1) from one extra
Minkowski dot product in the numerator. The product is **+a**, the same at every L. In the worker's
convention (Minkowski numerators converted with M = -E, Euclidean denominators) this becomes
(-1)^{L-1} relative to their FORM output. So the sign is derived, not fitted.

**Test.** With C fixed by K_1(e^0) = 4/3 alone, my pipeline gives the following without any
further constant:
* K_1 = 4/3 + 26/9 e + (160/27 - 2 z2/3) e^2. The higher orders are a test.
* D2 = 8/3 + e(31/2 - 12 z3) + (1-xi)(2/3 + 143/36 e). This is the Track M2 blob, including the
  sign of the gauge part.
* X3(xi = 1) at three loops with the same C (below).

**Pieces separately.** A common factor on X1, X2, X3 would leave the zero intact. I therefore
compared every piece separately with my own normalisation (tables below), not just the sum. All
pieces agree exactly, so there is no compensating error. A relative L-dependent sign error would
also have shown up: flipping X3 gives K3 = 2 X3 != 0.

## 2. Forcer `ex(p)` normalisation

`fw/ex_test.frm` + `ex_check.py`: Forcer gives
int 1/p1^2 1/p2^2 ex(p2) = 1/(2e) + 5/2 + e(19/2 - z2/2) and, for the line squared,
-1/(2e) - 1/2 + e(-3/2 + z2/2). These equal **e G(1,1) G(1,1+e)** and **e G(1,1) G(1,2+e)**
(MSbar, e^{e gamma} per loop) to 30 digits. The pure-power reading G(1,1+e) is excluded: its
constant terms are 3/2 and 1/2 instead.
So ex(p) = e G(1,1) (p^2)^{-e}, and I0 D5^{-e} -> ex/e is **CONFIRMED**. The kite with ex gives
6 z3 at e^0, consistent with e G(1,1) M.

## 3. Three-vector degree-5 hat moments

`hat_wick_check.py` (-> `hat_wick_check.out`) is an exact Gaussian/Wick identity check that uses no
Weingarten algebra. For Gaussian t_a with covariance S_ab and a fixed rank-r projector, the Wick sum
of prod (t P t) must equal the Wishart average of the claimed T-polynomial. Both sides were evaluated
in exact rationals at N = 7, 11/3, 13/2, -5/7, 23/5, with two random S each, for all 462 table
entries of degree <= 5. Result: **4620/4620 agree, 0 mismatches.** The Wishart map is invertible for
generic N, so this is a complete check of `hm5.txt`. My own rank-3 bar table passes the same test
(`bar_wick_check.out`).
Remark: the worker's Monte Carlo (`hatmom_mc.out`: exact 0.040516 vs MC 0.040373) has no error bar
and is only a 0.35% statement. It should be cited as such or replaced by the exact check.
Verdict: **CONFIRMED**.

## 4. Is the zero automatic? How much evidence is it?

* **Not automatic.** X3 alone is non-zero at every order. X1 contains the Paper II two-loop
  finite kinetic counterterm linearly: at e^0 it enters as +4 x (3xi^2+519xi+4558)/1440 for TrY^7
  and -4 x (471xi^2-92xi+1221)/43200 for TrY^5TrY^2. Changing any one of these six coefficients, or
  the one-loop (5+xi)/6, destroys the zero. Nothing in the computation was fitted to the zero. The
  counterterm coefficients were transcribed by me from 2312.11291 Eqs. (Ssct_1-Loop), (Sfct_1-Loop),
  (Ssct_2-Loop), (Sfct_2-Loop) and agree with the worker's c_v, c_k, c4_v, c4_k, c'_v, c'_k.
* **Content of the test.** For TrY^7, the xi^0 pole vanishes piece by piece (every X_j is
  prop. to xi(xi+3) at 1/e), so that part of the check is empty. The non-trivial content is:
  - the xi and xi^2 poles (locality: X3 = X1 and X2 = -2 X1 at 1/e);
  - four e^0 numbers: xi^0, xi^1 rational, xi^1 z3, and xi^2.

  For TrY^5TrY^2 the content is the three pole coefficients and four e^0 numbers (z3, xi^0, xi^1,
  xi^2).
* **Theoretical status.** The vanishing is *expected*: there is no AAA counterterm, and by
  Adler–Bardeen non-renormalisation a non-zero local A3 would be an uncancellable anomaly, so a
  consistent scheme must give zero. Wess–Zumino consistency alone would *not* force it. The result
  is therefore a strong consistency test of the scheme and of Paper II's counterterms at general
  xi. It is not a new physical prediction. The note's wording ("is the three-loop Adler–Bardeen
  zero … tested") is acceptable.
* **What it does not test.** The identification K3 = A3 at (k,-k,0) (the region argument, weak
  point 1) is not tested by this computation. The comparison with Paper II's Eq. (viii) is a
  comparison of different objects (their Delta-inserted AAc breaking vs K at one kinematic point).
  It is consistent at xi = 1, but it is not a reproduction of a Paper II number.

## 5. Independent recomputation (values, -k^2 = 1, u = 0)

### TrY^7

| piece | referee (`trY7_ct.py`, `trY7_gen.py`, `trY7_total.py`) | worker | |
|---|---|---|---|
| K, Kb = 3K+J, K[ab], K[aa] | 4/3+26/9e+(160/27-2z2/3)e^2; 4+10e+(62/3-2z2)e^2; ... | K, J, J11, J2d consistent | = |
| D2, Jb2 = 5D2+J2 | as M2; Jb2 = 44/3 + e(3041/35 - 2124 z3/35) + (1-xi)(3 + 21383/1080 e) | 5D2+J2 from worker's D2, J2: same | = |
| X2 | pole xi(xi+3)/(3e); e^0 -265/18 + xi(67127/7560 - 24z3/35) + 607xi^2/1080 | same | **exact** |
| X1 | pole -xi(xi+3)/(6e); e^0 1033/60 - 691xi/360 - 3xi^2/40 | same | **exact** |
| X3 at xi = 1 (FF part, 90 orderings) | -2/(3e) + 24z3/35 - 6263/630 | worker at xi=1: -2/3e - 449/180 + 24z3/35 - 6577/945 - 263/540 = -2/(3e) + 24z3/35 - 6263/630 | **exact** |
| X3 general xi (FG, GF, GG parts) | -xi(xi+3)/(6e) - 449/180 + xi(24z3/35 - 6577/945) - 263xi^2/540 (FF + (1-xi)(FG+GF) + (1-xi)^2 GG, 90 orderings, 78 min) | -xi(xi+3)/(6e) - 449/180 + xi(24z3/35 - 6577/945) - 263xi^2/540 | **exact** |
| K3 = X1+X2+X3 | 0 at e^-3..e^0, identically in xi | 0 | |

### TrY^5 TrY^2

| piece | referee | worker | |
|---|---|---|---|
| X1 | pole -(3xi^2+4xi+153)/(180e); e^0 -24251/10800 - 187xi/2700 + 37xi^2/400 | same | **exact** |
| X2 (photon c.t.) | (3xi^2+4xi+153)/(90e) + 1022573/85050 - 272z3/35 + 9443xi/48600 - 6919xi^2/48600 | (3xi^2+4xi+153)/(90e) + 1022573/85050 - 272z3/35 + 9443xi/48600 - 6919xi^2/48600 | **exact** |
| X3 (bubble) | -(3xi^2+4xi+153)/(180e) - 6652771/680400 + 272z3/35 - 6077xi/48600 + 4847xi^2/97200 | -(3xi^2+4xi+153)/(180e) - 6652771/680400 + 272z3/35 - 6077xi/48600 + 4847xi^2/97200 | **exact** |
| K3 | 0 at all orders through e^0; no L/e, no L | 0 | |

## Verdicts

| # | claim | verdict | referee value |
|---|---|---|---|
| 1 | K_L = (-1)^{L-1} FORM/12 with one constant fixed at L = 1 | **CONFIRMED** | The sign is derived: +a per added photon in Euclidean form. My pipeline uses a single C = 1/6 with no L-dependent sign and *predicts* the L = 2 blob, including its gauge part. All pieces agree individually, so there is no hidden common or relative factor. |
| 2 | Forcer ex(p) = e G(1,1)(p^2)^{-e}, I0 D5^{-e} -> ex/e | **CONFIRMED** | Analytic G(1,1+e) and G(1,2+e) to 30 digits. The pure-power reading is excluded. |
| 3 | exact three-vector hat moments through degree 5 (hatmom.py) | **CONFIRMED** (exactly). The MC support is **OVERSTATED** | 4620/4620 exact Wick/Wishart checks, 0 mismatches. The quoted MC (0.35% off, no error bar) is not evidence of exactness. |
| 4a | X3[TrY^7] genuine: pole -xi(xi+3)/(6e), finite -449/180 + xi(24z3/35 - 6577/945) - 263xi^2/540 | **CONFIRMED** at general xi | Identical, from my own 90-ordering three-loop computation (bar moments, Euclidean, own routing). |
| 4b | X2[TrY^7] = xi(xi+3)/(3e) - 265/18 + xi(67127/7560 - 24z3/35) + 607xi^2/1080 | **CONFIRMED** | identical |
| 4c | X1[TrY^7] = -xi(xi+3)/(6e) + 1033/60 - 691xi/360 - 3xi^2/40 | **CONFIRMED** | identical; c's re-transcribed from Paper II |
| 4d | K3[TrY^7] = 0 identically in xi through e^0 | **CONFIRMED** | 0 |
| 5a | X3[TrY^5TrY^2] (bubble) | **CONFIRMED** | identical (own Euclidean dressed photon, own Pi derivation, Forcer ex) |
| 5b | X2[TrY^5TrY^2] (photon c.t.) | **CONFIRMED** | identical |
| 5c | X1[TrY^5TrY^2] | **CONFIRMED** | identical |
| 5d | K3[TrY^5TrY^2] = 0 for all xi, no L terms | **CONFIRMED** | 0. The pending python cross-check (run_dressed.py) is no longer needed for the [S] tag. |
| 6 | "three-loop Adler–Bardeen zero; confirms Paper II's prop. TrY^3 at xi = 1 and extends it to general xi; tests the Y^4 and Y^2TrY^2 two-loop counterterms" | **CONFIRMED, slightly OVERSTATED in one respect** | The zero is not automatic (X3 is non-zero, and the finite two-loop c.t. enter linearly). It does test all six xi-coefficients of the two-loop finite fermion c.t. and the one-loop (5+xi)/6. But (i) the xi^0 pole check is vacuous for TrY^7, since every X_j is prop. to xi(xi+3) at 1/e; (ii) "confirming Paper II" compares a different object (Paper II's Delta-inserted AAc breaking, Eq. (viii)) via the region argument K3 = A3 (weak point 1). It is "consistent with" Paper II, not a reproduction of a Paper II number. The zero is the expected Adler–Bardeen consistency, not a new physical result. |

## Required changes

1. **hatmom_mc.** Either drop "agree with a Monte Carlo at N = 7" as evidence or give its error
   bar. Cite the exact check instead: Gaussian/Wick vs Wishart average, all 462 entries, five N values
   (`calc/refM3b/hat_wick_check.py`).
2. **Weak point 3** ("calibrated by one overall constant"). Add that the L-dependence (-1)^{L-1} is
   derived from the Feynman rules (+a per added photon in Euclidean form). It is confirmed by a
   pipeline with a single L-independent constant that predicts the two-loop blob and reproduces X3.
3. **Weak point 2** (ex normalisation "fixed on examples rather than read from documentation"). Add
   that it is fixed analytically: Forcer's ex equals e G(1,1) G(1,1+e) and e G(1,1) G(1,2+e) to 30
   digits (`calc/refM3b/ex_check.py`). The alternative pure-power reading is excluded.
4. **Sec. 3 Result** and the corresponding status line: replace "confirming Paper II's
   ``prop. TrY^3'' at xi = 1" by "consistent with Paper II's Eq. (viii) at xi = 1 (a different
   object, related by the region argument of weak point 1)". Also say explicitly that the xi^0 pole
   vanishes in each piece separately, so the non-trivial content is the xi, xi^2 poles and the four
   e^0 coefficients (xi^0, xi^1, xi^1 z3, xi^2).
5. **Status table, row TrY^5TrY^2.** "python cross-check pending" can be replaced by
   "independent recomputation by the referee (calc/refM3b, own dressed-photon derivation): all three
   pieces identical". Weak point 5 should keep "a test of [Paper II's counterterms], not an
   independent derivation" and add the same statement for the Y^2TrY^2 finite term.
6. Optional: X3 for TrY^7 is now confirmed at general xi by a second code. The "two independent
   codes" statement is legitimate for Secs. 2 and 3. The codes share only trace4 and Forcer.

## Files (`calc/refM3b/`)
`ex_check.py` + `fw/ex_test.frm` (ex normalisation); `hat_wick_check.py` -> `hat_wick_check.out`
(worker's hat table, exact); `barmom.py`, `wick_check.py` -> `bar_wick_check.out` (own bar table);
`mypipe.py` (pipeline); `test12.py` (L = 1 calibration, L = 2 prediction); `trY7_ct.py` (X2, X1,
TrY^5TrY^2 X1; `fw/ct_results.json`); `trY7_gen.py` -> `trY7_gen_FF.log`, `trY7_gen_G.log`
(genuine three-loop graphs); `trY7_total.py` -> `trY7_total.out`; `trY5trY2.py` -> `trY5trY2.out`.

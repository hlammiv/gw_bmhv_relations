# Referee report: Track M3 (`trackM_structures.tex`), completed parts only

Scope: item 2 (reading points) and the validated building blocks of item 1. The pending
`run_dressed.py` result and the Tr Y^7 genuine graphs are not refereed.
Referee code: `calc/refM3/` (does not import `calc/trackM3` or `calc/trackM2`; python/mpmath/
python-flint/sympy, single process). Outputs are saved next to the scripts (`*.out`).

## Method (independent of the authors')

* **Blobs (`blob.py`, `ints.py`).** This is a covariant computation. The reading gamma5 is
  -(i/4!) E_{abcd} g^a g^b g^c g^d, with E a formal d-dimensional antisymmetric tensor. All
  traces are d-dimensional (own recursive trace code with index contraction). The projection uses
  E_{mu nu rho tau} k^tau, with E E -> -(generalized delta in d dimensions), and divides by
  -(d-1)(d-2)(d-3)k^2. There is no 4+hat splitting, no frame, and no Weingarten average. I wrote
  my own routing into the kite family and my own integrals: nested bubbles via a tensor-bubble
  formula, and the triangle rule for all-positive indices. Checks: kite = 6 zeta3 at e^0, the
  symmetries of the family, and closed forms with factorised lines. Laurent coefficients come from a
  Cauchy contour at 40 digits, then PSLQ. Normalisation: K_1 = N f_1 with N fixed by the single
  number K_1(leg 3, e^0) = 4. K_2 = -N f_2, where the relative factor -a is derived from the
  Feynman rules and not fitted.
* **Why this also tests claim 1.** The E-method is exact only if the amplitude is d-covariant
  except for one constant 4-index tensor. Agreement with the authors' u = 0 hat-split numbers
  through O(e) therefore tests the u-independence argument at two loops.
* **Outer kernel (`kernel.py`).** Own derivation. The hat part of S(p-k) is odd in khat and
  drops. The 4D identity gives the numerator [(p-k)_mu kbarslash - (p-k).kbar gbar_mu].
  Tensor reduction uses G-functions. There is one overall constant C, fixed by y(j=2, e^0) = -1.
  Everything else is a prediction.
* **Master (`master_check.py`, `master_fp.py`).** I re-implemented Kotikov's series and compared
  it with my own IBP value of F(1,1,1,1,a) at a = 1, 2, 3, for real and complex e. I also
  evaluated F(1,1,1,1,1+e) by Feynman-parameter quasi-Monte-Carlo at e = +-0.1, which does not use
  Kotikov's formula.

## Verdicts

| # | claim | verdict | referee value |
|---|---|---|---|
| 1 | blobs independent of u (covariance); one-loop K' = 4+8e+(16-pi^2/3)e^2, leg 1 = 0 | **CONFIRMED** | Argument is correct (BMHV trace = epsbar x d-dim metrics, no explicit gbar, at most one k on eps). One loop reproduced exactly (4, 8, 16-pi^2/3; legs 1, 2 = 0). Two loops: the covariant E-method reproduces all u = 0 hat-split entries through O(e) (below), so the argument is tested at two loops. |
| 2 | two-loop blobs through O(e); kernels I0(1), I0(2) | **CONFIRMED** | sym3: 16 + e(100-48z3), gauge 0. sym1 = sym2 = 0. out3: 4 + e(42-48z3), gauge 4e. out1 = out2: -2 + e(8z3-29/3), gauge -2e. internal: 0. Bose-avg vertex: 16/3 + e(100-48z3)/3. Bose-avg outside: e(68/9-32z3/3), gauge 0. No 1/e or 1/e^2 in the sum of bare graphs. Overall sign (+16) comes out of the first-principles -a factor. Kernels: I0(1) = -3/(4e) - 7/8 + e(pi^2/16-65/16), y = -1-5e/2; I0(2) = -1/(2e) - 1/2 + e(pi^2/24-5), y = -1-3e. All of these match, and I0(1) shares the one constant C fixed on I0(2). |
| 3a | Larin row: 4/e, L = 0, y = 0, x_const = 24z3-20 | pole, L, y **CONFIRMED**; constant **OVERSTATED** | Arithmetic reproduced. The fixed-order Larin factor (-4 x one-loop triangle, scaling (-k^2)^{-e}, Z5 e-independent) is the correct implementation. a Y^2 TrY^3 -> TrY^5 charge bookkeeping is correct, and the two-loop "outer o triangle" graph has no Larin counterpart because it is prop. to TrY^3 = 0. But with a 1/e pole present, the constant moves by 4c for any O(e) change c*e in the open-line normalisation, i.e. in how the 4D gamma5 from eps(gamma gamma gamma) is identified with the NDR P_R. That identification is a rule, not an algebraic identity, since the two gamma5's are inequivalent. The note concedes this (weak point 4), but the table, the "Answer" paragraph and the status table quote 24z3-20 (and 8z3-20/3) without the qualifier. |
| 3b | Bose-avg vertex + Larin: 4/(3e), L 0, 8z3-20/3 | pole **CONFIRMED**; constant **OVERSTATED** (as 3a) | -- |
| 3c | Bose-avg outside: no pole, no L, y = 0, x = 16z3/3 - 34/9 | **CONFIRMED** | Only the pole of I0(2) and the O(e) blob coefficient enter, so the constant is free of the open-line O(e) ambiguity. It is xi-independent: the gauge parts 4e-2e-2e cancel. |
| 3d | Bose-avg vertex: -8/(3e), L 8, 8z3-58/3, y -16/3; external vertex -8/e, 24, 24z3-58, -16 | **CONFIRMED** | -- |
| 3e | internal vertex 0 | **CONFIRMED** (through O(e)) | -- |
| 3f | "outside, reading leg = external photon": x_const = 24z3-23 and "all rows xi-independent" | **WRONG** (gauge dependence dropped) | The blob's (1-xi)4e times the I0(2) pole gives -2(1-xi). Correct value: x_const = 24z3 - 25 + 2xi (24z3-23 only at xi = 1). Pole -2/e, L 6 and y -4 are unaffected. `item2_reading.py` adds the gauge parts nowhere, and its closing print line is false for this row. |
| 3g | corrects M2's Larin row (two scalings (-k^2)^{-2e}, (-k^2)^{-e}) | **CONFIRMED** | Pole weights are prop. to 1/(j+1): -(3/2)(c2/3 + c1/2)/e with c2 = -c1 = 16 gives 4/e. M2's single-scaling formula with k2' = 0 implied no pole, which is wrong. The O(e ln k^2) remainder of the Larin-corrected blob produces a genuine local three-loop pole without a self-energy partner. |
| 4a | M = 6z3 + e(12z3+pi^4/10) + e^2(24z3+pi^4/5-pi^2 z3+102 z5) | **CONFIRMED** | My Kotikov implementation equals my IBP F(1,1,1,1,a) at a = 1,2,3 to 18 digits (e = 0.13 and e = 0.07+0.05i). Taylor coefficients agree with the claim to ~1e-11, which is the limit of my nsum precision. Feynman-parameter QMC at a = 1+e gives 11.62(2) vs Kotikov 11.6237 at e = 0.1, and 5.989(2) vs 5.9922 at e = -0.1. Remark: M_1 equals the e-coefficient of the integer kite F(1,1,1,1,1), i.e. dF/da vanishes at a = 1, e = 0. |
| 4b | c_vert = -(24xi^2-3xi-1)/(180e), c_kin = (-93xi^2+16xi+157)/(720e), c_fin = (471xi^2-92xi+1221)/43200 = Paper II at general xi | **CONFIRMED**, but with a reproducibility defect | Transcription checked against 2312.11291 Eqs. (Ssct_2-Loop), (Sfct_2-Loop): c_vert = symmetric term; c_kin = symmetric + (153+4xi+3xi^2)/(720e); fin = +(471xi^2-92xi+1221)/43200. **`fermion2.out` does not exist** (run_all.sh writes it, but it is absent). I re-ran the authors' `fermion2.py` (output: `calc/refM3/fermion2_rerun_of_authors_code.out`). It prints exactly these three expressions, plus the one-loop -xi/e and (5+xi)/6. I did not write an independent code for this item; the agreement of 9 xi-coefficients with the published paper is the independent evidence. |
| 4c | only TrY^7 and TrY^5 TrY^2 survive | **CONFIRMED** | L = I + 1 and sum n_i = 7. Partitions without n = 1 (tadpole/Furry): (7), (5,2), (4,3), (3,2,2). Two of these contain TrY^3. In (5,2), the bubble with one external leg is 1PR, and the odd part of a two-point loop vanishes (eps^{ab r r}), so only the vacuum-polarisation insertion survives. The abelian theory has no other vertices. |

## Required changes

1. **3f:** in the three-loop table, the row "outside, reading leg = external photon" must read
   x_const = 24z3 - 25 + 2xi (or be labelled xi = 1). Delete or correct "All rows used below are
   xi-independent through O(e)" and the last print line of `item2_reading.py`; include the
   gauge parts in `vertex()`.
2. **3a/3b:** state in the table (footnote), in the "Answer" paragraph and in the status row
   that the constants 24z3-20 and 8z3-20/3 hold for a stated open-line rule: hat part dropped,
   4D identity, gamma5^{4D} P_R = P_R. They shift by 4c (respectively 4c/3) under an O(e)
   change c*e of that rule. Only the poles 4/e and 4/(3e), L = 0 and y = 0 are rule-independent.
   The conclusion "Larin's factor does not give x = 0" stands on the pole alone and is unaffected.
3. **4b:** save `fermion2.out` (re-run it). At present the [S] tag for the two-loop counterterms
   has no output file behind it. The same applies to `master_test.out`, which is also missing.
4. Weaken "two independent codes" for the blobs. `ndr2_check.py` shares routing, frame, hat
   averages and the F2 integrals with `twoloop.py` (calc/trackM2), and only the Dirac algebra is
   independent. You may cite this report's covariant E-method computation (`calc/refM3/blob.py`)
   as the independent confirmation, which also tests the u-independence argument at two loops.
5. Update `notes/results_summary.md` (Track M2 bullet: "Larin-factor ... no non-local violation,
   constant untested"). Replace it with: Larin factor gives a local pole 4/e (two scalings) and
   needs a non-symmetric counterterm. The Bose-averaged "outside" rule gives a finite
   x = 16z3/3 - 34/9.
6. Minor: Sec. 1, "L = I+1 loops at fixed number of fermion loops minus one" is garbled. L = I+1
   holds independently of the number of fermion loops.

## Files
`calc/refM3/ints.py` (integrals), `blob.py` -> `blob.out` (one- and two-loop blobs, all
prescriptions), `kernel.py` -> `kernel.out`, `table.py` -> `table.out`,
`master_check.py` -> `master_check.out`, `master_fp.py` -> `master_fp.out`,
`fermion2_rerun_of_authors_code.out`. Total runtime about 2 min, single process, < 200 MB.

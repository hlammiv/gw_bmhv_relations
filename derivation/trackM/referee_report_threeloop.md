# Referee report: Track M, three loops (`derivation/trackM/trackM_threeloop.tex`, code `calc/trackM2/`)

Referee code: `calc/refM2/` (`run_all.sh`, about 12 minutes, under 0.2 GB, python/sympy/numpy). Outputs: `ibp_check.out`,
`triangle.out`, `vertex2loop.out`, `threeloop_ref.out`.

## Verdict in one paragraph

The central result is **confirmed exactly by an independent method**, including the general-xi part that Paper II cannot
test: `x = 5(4-xi)/(24 eps) - 4081/1200 + (929/800) xi + ((181-6xi)/25) zeta3`, no `1/eps^2`, no logarithm, `y = 0`.
Every intermediate piece agrees symbol for symbol: the blob `D_F(eps,u)`, `D_G(eps,u)` through `O(eps)` for all `u`,
`K(eps,u)`, `J(eps,u)`, and the four outer pieces `X2_F`, `X2_G`, `X1_J`, `X1_K`. The Paper II quotations and the sign
dictionary are correct; I read the equations. The topology claims hold. The objections are about wording, not numbers:
the reading-point section says "consistent" where it has only shown "no non-local term" (MAJOR 1). The constant `x` is
not shown to vanish, and the Ward identity requires it to vanish. Section 5 of `trackM.tex` now contradicts this note
(MAJOR 2). The region argument for MAJOR 3 is sound in outline but should stay at [A] (MINOR).

## What was independent

| ingredient | author (`trackM2`) | referee (`refM2`) |
|---|---|---|
| hat/evanescent treatment, two loops | split `l_i = x_i k + u_i`; hat parts at fixed Gram matrix via a Wishart linear system with a `1 + (n_h-1) + 3` split of the transverse space | **no hat splitting at all**: covariant tensor reduction of `t_a` (orthogonal to the full d-dim `k`) with the O(d-1) Weingarten function (pairing Gram matrix, inverted symbolically), then BMHV projection `gbar (g - kk/k^2) gbar = gbar - kbar kbar/k^2`; `u` enters only through `kbar^2 = k^2(1-u)` |
| hat moments, outer loop | hat moments of `k` | none: `kbar^2 = (k.p)^2/p^2 + k_perp^T Pbar k_perp`, Beta moments of the 3-dim bar projector |
| Dirac algebra | 4x4 sympy matrices, symbolic frame `A,B,C2,kap` | numerical 4x4 matrices (own Weyl basis); contracted index pairs summed explicitly; homogeneity in `kbar` restored by counting |
| orderings, routing | 12 orderings, `Pa` before `Pb` | all 24 orderings / 2; own routing (`l -> -l'`) |
| `J` insertion | `qhat^2` via hat moments | `qhat^2 = -D_q - qbar^2`, `qbar^2` as a bar-metric dot pair in the same tensor reduction |
| one-loop integrals, Gamma bookkeeping, Laurent expansion | `engine.G`, `series_of` | own `G1`, own key algebra and series (`ref_engine.py`) |
| outer trace projection | sympy frame | random numerical vectors, exact fit to `kbar.p`, `kbar^2`, `(kbar.p)^2/p^2` |
| Feynman rules, normalization | as in Track M | re-derived (blob `K_2 = (i/2) sum_24 Proj/(6 kbar^2 prod D)`, outer `[x..]P_R = i Int K N/(D_{p-k} D_k^2)`) |
| two-loop scalar integrals `F(a1..a5)` | `engine.F2` (triangle rule) | **reused**, after testing (see below) |

`engine.F2` test (`ibp_check.py`): all **six** IBP identities (`d/dl_i . v` with `i = 1,2` and `v = l1, l2, k`), the three
symmetries of the family, and the factorized boundary `F(a1,a2,a3,a4,0) = G G` (with my own `G1`). These were run on 120 random index
sets with indices in [-4,3], up to 7 positive and 6 numerator units, with zero failures (exact cancellation). The kite is
`6 zeta3 + (9 zeta4 + 12 zeta3) eps`, which matches an independent mpmath Taylor expansion of the triangle-rule closed form to 28
digits. IBP plus the boundary conditions fix the family, so the reuse is safe.

One real bug of mine is worth recording because the author's code gets it right. With a single `P_R` placed at the end of the
trace after a propagator, the result is the left-handed loop and `K` flips sign. `P_R` must sit to the right of a vertex.

## Claims table

| # | claim | verdict |
|---|---|---|
| 1 | Topology: `Y^2 Tr Y^5` vertex at q=0 = one outer loop over the two-loop blob at `(k,-k,0)`; no `Y Tr Y^5` in Sigma; only one-loop fermion c.t. in the triangle contribute; no other divergent subgraph; gauge part of the outer photons drops | CONFIRMED |
| 2 | Blob = `D(-k^2)^{-2eps} + C(-k^2)^{-eps}`, `C = (xi/eps)J - (5+xi)/6 (3K+J)`; signs and the identity "kinetic insertion = `-c(1+qhat^2/D_q)` x line" | CONFIRMED (re-derived; Paper II `S^1_sct`, `S^1_fct` read) |
| 3 | `K(eps,u) = 4/3 - 2u/3 + eps(26/9 - 10u/9)`, `J(eps,u) = -2/3 u(1-u) + eps(4/3 - 28u/9 + 16u^2/9)` | CONFIRMED (independent method) |
| 4 | Two-loop `Y^2 Tr Y^3` vertex `x = -1/eps - 7/2`, `y = -4/3` | CONFIRMED (own outer loop) |
| 5 | `D_F(eps,u)`, `D_G(eps,u)` as printed in `twoloop.out` (incl. the `zeta3`, `pi^4` and evanescent u-terms) | CONFIRMED, identical through `O(eps)` |
| 6 | Finiteness `D^{(-1)} = -C^{(-1)}` for all u; Adler-Bardeen zero `D_0^{(0)} + C_0^{(0)} = 0` | CONFIRMED (both 0, general xi) |
| 7 | Pieces `X2_F = -5/(4eps) - 697/72 + 7 zeta3`, `X2_G = -5/(12eps) - 3067/900 + 6/25 zeta3`, `X1_J = -9/(8eps) - 1205/288`, `X1_K = -3/eps - 93/8` (and their y: -5/2, -5/6, -3/2, -4) | CONFIRMED, identical |
| 8 | Final `x`, general xi, no `1/eps^2`, no L, `y = 0` | CONFIRMED |
| 8a | `929/800` and `-6/25`: `d x_fin/d xi = 929/800 - (6/25) zeta3` | CONFIRMED (independent `X2_G`; also `x_fin(xi=0) = -4081/1200 + 181/25 zeta3`, `x_fin(xi=3) = 199/2400 + 163/25 zeta3`) |
| 9 | `xi = 1`: `5/(8eps) + 7 zeta3 - 215/96` = Paper II | CONFIRMED (Paper II read, see below) |
| 10 | Sign dictionary (Paper II's 127/36 <-> Track H's -127/36; `x_fin = -F`) | CONFIRMED |
| 11 | Pole = `(1/3)` Pole[X1]; L-coefficient `-sum (j+1) Res X_j = 0`; `I_n(j) = alpha_n/(j+1) + O(eps)` j-independent; y j-independent | CONFIRMED (`alpha_1 = 1/2`, `alpha_2 = 1/8`, `alpha_3 = 1/20`; `y` from `u^n`, `n >= 1`, is 0; from `u^0` it is `-1` for j = 1, 2) |
| 12 | Pole split: `(5-xi)/6` from Track M rows, `-xi/24` evanescent | CONFIRMED (`-(1/3)(2/3) xi (alpha_1 - alpha_2)/2 = -xi/24`). Wording: the `-xi/24` needs *both* the evanescent `O(eps^0)` part `-2/3 u(1-u)` of `J` (a hat effect inside the triangle) *and* the hat moments of the outer `k`; "from hat components of the outer loop momentum" alone is incomplete |
| 13 | `zeta3` only from `X2` | CONFIRMED |
| 14 | Reading-point formula `x = k'_2(-1/(2eps) + 3/2 L) + const`, `y = -k'_2` | CONFIRMED *given* that `D'` is finite (assumed, [A]; see MINOR 2) |
| 15 | Track M `k'_2` inputs (16, 16/3, 0 with Larin, 0 internal, 4 outside, 0 outside-Bose) | CONFIRMED against `trackM.tex` table / `m3_ndr_reading.out`, `m4_bose_sum.out` (earlier referee reproduced 16, 0, 4, -2) |
| 16 | "external-photon reading point inconsistent" | CONFIRMED (non-local L and y) |
| 17 | "Larin / internal vertex / outside-Bose consistent" | **OVERSTATED** (MAJOR 1) |
| 18 | "In a symmetric scheme with a correct reading point it is a finite local constant that the Ward identity removes" | **OVERSTATED / unclear** (MAJOR 1) |
| 19 | MAJOR 3 by expansion by regions (soft regions `>= q^{2-4eps}`) | CONFIRMED as an argument [A]; the power counting is right (MINOR 3) |
| 20 | Other structures: only `Y^2 Tr Y^5` in the vertex; `Tr Y^7`, `Tr Y^5 Tr Y^2` in three-loop AAA/AAc not computed | CONFIRMED as stated (counting); Paper II's "`AAc` at three loops is `prop. Tr Y^3 = 0`" is their claim only, correctly tagged [O] |

## Details

### Paper II equations (read in `papers/2312.11291_Stockinger/src/main.tex`)
- `D^mu = d^mu + i e A^mu Y_R` (line 303), so the tree vertex is `-i e Y gammabar P_R`. Eq. `FFA_3-Loop`:
  `i Gamma|div = -i a^3 e (Y_R A^inv)/eps gammabar P_R`. Relative to the tree this is `+a^3 A^inv/eps`, convention independent (`e^6` even).
  `A^inv` contains `2430/3888 = 5/8` of `Tr Y^5 Y` (Eq. `AfermionInv`). Hence `x_pole = +5/8`. CONFIRMED.
- Self-energy `A^inv + A^break`: `5/8 - (1/18)(45/4) = 0` for `Y Tr Y^5` (Eq. `AfermionBreak`). This is consistent with the
  topological absence of the term (a closed odd loop attached by one photon is a tadpole). Paper II attributes the whole
  Ward-identity breaking to the self-energy by convention (text after Eq. `FermionSelfEnergy_3-Loop`). The note's reading is right.
- `S^3_fct ⊃ -a^3 F ψbar i dbarslash P_R ψ` with `F ⊃ (215/96 - 7 zeta3) Y Tr Y^5` (Eq. `FfermionBreak`). The `ψψbar c` breaking is
  `-a^3 e Y (A^break/eps + F)(p1+p2)slash P_R`. For this structure that is `a^3 e Y^2 Tr Y^5 (5/(8eps) - F)`, i.e. exactly
  `x_pole/eps + x_fin` with `x_fin = -F`. The pole of the breaking and the pole of the vertex are consistent, which fixes the
  sign independently of the two-loop dictionary. Two-loop: Eq. `Sfct_2-Loop` `(3xi^2+519xi+4558)/1440 -> 127/36` at xi=1
  multiplies `(Y_R^4)` (not a `Tr Y^3` structure). The dictionary is applied to the right object. CONFIRMED.
- Paper II gives three-loop results only for xi = 1 (text before Eq. `Ssct_3-Loop` subsection). The general-xi values are
  new and now rest on two independent methods.
- MS vs MSbar: since the `L` coefficient vanishes, `x_fin` is invariant under the per-loop rescaling `(4 pi e^{-gamma})^eps`
  (`delta x = -ln c * (L-coefficient) = 0`). The comparison with Paper II is not convention-sensitive. The note could say so.

### Topology (claim 1), checked by enumeration
Charge `Y^n Tr Y^m` with an odd trace: open-line photons 2 -> `Y^2`; closed loop with `2 + 1 + 2` vertices -> `Tr Y^5`. An internal
photon on the open line gives `Y^4 Tr Y^3 = 0`, and one between the open line and the loop gives `Y^3 Tr Y^4` (even). Counterterms:
one-loop open-line c.t. gives `Y^4 Tr Y^3`; photon c.t. (`Tr Y^2`, singular, evanescent and finite) gives `Tr Y^2 Tr Y^3`; the
one-loop finite `AAAA` c.t. gives an even trace; two-loop fermion c.t. in the triangle gives `Y^2 Tr Y^7`. All are absent from
`Y^2 Tr Y^5`. Subgraphs that cut the closed loop have at least 4 fermion legs. CONFIRMED.

### MAJOR 1: "consistent" reading points
The Ward identity at `q = 0` with `Sigma` free of `Y Tr Y^5` requires `Gamma^mu_{Y^2 Tr Y^5}(p,p,0) = 0`, i.e. **x = 0**, not
"x = const". For `k'_2 = 0` the note shows only that pole, `L` and `y` vanish. The constant is not computed (the note's own [O]),
so "consistent (local)" means "the violation, if any, is local and removable by a finite counterterm", not "the Ward identity
holds". In an anticommuting scheme a non-zero constant would be a finite Ward-identity violation needing a finite counterterm.
That is exactly what the scheme is supposed to avoid, and it would be a non-trivial statement. The sentence in "Where in the
Standard Model" ("a finite local constant that the Ward identity (`Z1 = Z2`) removes from the renormalization constants") is
backwards: if the constant is non-zero, the Ward identity is violated and `Z1 = Z2` fails at that order.
**Required:** relabel the table column as "non-local violation: yes/no"; state that consistency requires `x_const = 0`, which is
untested; rewrite the SM sentence. The "outside, Bose-averaged" row is already honest ("pole/log level") and should be the model
for the others. Note also that the reading-leg-1/2 "outside" blobs (`-2` each at `u = 0`) are not identically zero, so even at
`O(eps^0)` the constant there is generically non-zero. The internal-vertex row (`D' ≡ 0` by the shift identity) is the only row
where `x = 0` is actually shown.

### MAJOR 2: `trackM.tex` is now contradicted
`trackM.tex` (Sec. "Where it matters", line ~151) still says that the external-vertex reading point adds "4x the structure Track H
found (`-1/eps - 7/2 + 2L`, `-4/3`)", i.e. `-4/eps + 8L`, `y = -16/3`. This note gives `-8/eps + 24L`, `y = -16`. The outer
integral scales with `j` (`1/(j+1)` in the pole, `(j+1)/(j+1)` in `L`), and `k'_2 = 16` is the two-loop blob, not
`4 x K_1`. My `outer(u^0, j)` gives `x = A/((j+1) eps)` with `A = -3/2` and `y = -1` for j = 1, 2, so this note is right and
`trackM.tex` is wrong. **Required:** correct or flag that sentence and its status-table row in `trackM.tex`.

### MINOR
1. Pole decomposition wording (claim 12): see the table. The `-xi/24` is a product of two evanescent effects (`O(eps^0)`
   `u(1-u)` in `J` and the `O(eps)` hat moments `alpha_n` of the outer loop). "Without the evanescent hat components of the
   outer momentum one gets 2/3" is true but should say both.
2. Reading-point formula: finiteness of `D'(eps,u)` for `u ≠ 0` is assumed. Track M checked only `u = 0`, `O(eps^0)`, and
   `fin2` would have shown a pole there. The supporting argument is short and should be written down. With a reading point,
   Bose symmetry is broken, so a local pole `eps^{m1 m2 m3 s}(k1-k2)_s` is not excluded by symmetry. A local pole cannot depend
   on `u` (it must be polynomial in k), so absence at `u = 0` implies absence for all `u` once subdivergences are subtracted.
   Tag [A].
3. MAJOR 3 regions: I re-derived the soft-region exponents. One soft loop must consist of the two fermion lines at the q vertex
   (`q^{d-2}`). Any soft cycle through the photon forces the neighbouring fermion lines soft as well and becomes a two-loop soft
   subgraph (`q^{2d-6}` or `q^{2d-5}`). Soft subgraphs not containing the q vertex are scaleless. The bound `O(q^{2-4eps})`
   holds, and `q.Gamma = q.Gamma(p1,0,-p1) + O(q^2)` follows. Two caveats to state: (i) it uses the locality of the two-loop
   breaking, which holds because the one-loop breaking is restored (`Tr Y^3 = 0`, `c_f`); (ii) it is the Euclidean
   small-momentum expansion theorem applied to BMHV numerators, which I accept but which is not proven here. [A] is the right tag.
4. "pole `(1/3)` Pole[X1] identically in xi" is correct but trivially implied by `X2_pole = -(2/3) X1_pole` given the two
   inputs. Fine as stated.
5. The note's statement that MAJOR 3 is not needed for the three-loop result is correct: only `K_2` at `(k,-k,0)` enters.

## Required changes (summary)
1. Reading-point table and text: "consistent" -> "no non-local violation (pole, L, y vanish)"; add that the Ward identity
   needs `x_const = 0`, not computed. Fix the SM paragraph sentence about `Z1 = Z2` (MAJOR 1).
2. Correct `trackM.tex`'s three-loop reading-point inference (factor 4 statement) (MAJOR 2).
3. Pole decomposition wording (MINOR 1); add the finiteness argument for `D'` (MINOR 2); add the MS/MSbar invariance remark.
4. Status table may upgrade the general-xi result from "mine only" to "two independent methods (author, referee)". Literature
   comparison remains xi = 1 only.

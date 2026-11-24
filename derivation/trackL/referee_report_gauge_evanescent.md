# Referee report: GG4 / Track L9 (two-loop BMHV evanescent singular counterterms of GGG, rho G c, cbar G c at general xi)

Referee code: `calc/refL9/` (own generator; no worker module imported, no worker file read by the code).
Outputs: `calc/refL9/analysis.out` (24 checks, 24 pass), `calc/refL9/tests.out`, `calc/refL9/sens.out`.
Driver: `calc/refL9/run_all.sh`. Each computation was run under the shared lock, on one thread, below 2 GB.

## 1. Method (independent of the worker's)

The worker computes all two-loop S2 graphs with Forcer, expands in eta = phat^2/p^2 to O(eta), and uses hat moments.
I used a different route that is exact in eta. It is restricted to the **all-hat blocks**: Gamma^{mu^ nu^ rho^} for GGG and Gamma^{alpha^ nu^} for rho G c.

- **Why only the bubble graphs are needed [P].** The fermion-gauge vertex is barred, so an external gluon with a hatted index cannot sit on the fermion loop. BM's one-loop S2 counterterms in the cubic and quartic vertices are also barred. A loop count (n + sum_W (val_W - 2 - ext_W) = 2) then shows the following. Every two-loop S2 contribution to these blocks is a one-loop Yang-Mills graph in which one internal gluon carries the renormalised one-loop S2 self-energy Pi_R. All other candidate graphs are three-loop, one-particle-reducible or scaleless.
  - Pi_R is the fermion bubble plus BM's -2/(3ep) S2 Sbar_GG, BM's evanescent counterterm, and BM's finite (S2/6)(5 S_GG - int G d^2 G).
  - By the same argument the C2 S2 part of these blocks is identically zero (confirms the worker's [P]).
- **Bubble.** I integrated it by hand in closed form, exact in khat: Pi = a S2 [-2 Ghat/(d-1)] (-k^2)^{-ep} {-(d-2)/2 (kb kb - kb^2 gbar) - (d-4)/4 kb^2 gbar + kh^2/2 gbar}.
  - The pole reproduces BM's singular counterterm -2/(3ep) S2 Sbar_GG.
  - It also reproduces BM's evanescent counterterm -(S2/3ep)·(1/2) Gbar dhat^2 Gbar, sign included.
  - BM's finite term cancels the non-transverse finite piece -(1/3)S2 kb^2 gbar exactly, which confirms "N=0, T=5/6".
- **Outer loop.**
  - Lorentz algebra in FORM 4.3.1, with gbar = g - ghat and an explicit ghat tensor.
  - Exact one-loop tensor reduction in Python, with the external phat kept in full and non-integer propagator powers allowed. The formula is Davydychev-type: sum_j (-1/2)^j G(a,b,n,j) Box^j (p.d)^{n-2j} N / (2^j j! (n-2j)!), with Box and p.d acting in the hat space.
  - So there is no eta expansion and no hat-moment expansion. Locality can be tested at all orders in eta.
- **Colour.** Explicit SU(2) and SU(3) structure constants (numerical einsum), checked to be proportional to C_A f^{abc}.
- **Feynman rules** follow Peskin's conventions (rho vertex from rho^mu D_mu c).
- **Tests of the machinery.** All pass.
  - (a) The reduction formula against direct reduction of the propagators, ranks up to 6, including ep-shifted powers.
  - (b) The hat-space contraction H(r,s,j) against explicit tensor enumeration at integer m = 1..4. H is polynomial in m, so this proves it.
  - (c) A Monte-Carlo check of the second and fourth hat moments at fixed q.p in R^{4+m}, m = 2, 3.
  - (d) Pure Yang-Mills at one loop:
    - rho G c pole +xi C_A/(2ep), in both kinematics;
    - GGG(p,-p,0) pole -(17-9xi)/(12ep) C_A in F_A, F_B1 and F_B2;
    - O(d) covariance (hat block = bar block exactly);
    - the non-local V_hhh structure is pole-free.

    These match BM's one-loop counterterms, so the vertex signs, the symmetry factors and the ghost-loop signs are fixed independently.
  - (e) Two assemblies agree for rgc1, ggg1 and rgcS2, through ep^0 in all projections:
    - version 1: one-shot FORM product, global Laurent expansion;
    - version 2: stepwise FORM with full vectors, term-by-term Laurent expansion.

    During development this comparison exposed a series-cache bug in my own version 2, which I fixed.

## 2. Verdicts

| Worker claim | Verdict | Referee numbers |
|---|---|---|
| rho-hat G-hat c (C_A S2): -xi(xi-1)/(144ep^2) + xi(79xi+17)/(1728ep) | **CONFIRMED** (two kinematics, exact in eta) | rho(p)G(0)c(p) and rho(p)G(p)c(0) both give exactly -xi(xi-1)/(144ep^2) + xi(79xi+17)/(1728ep). The poles are eta-independent at all orders and L-free, and the non-local phat phat/p^2 coefficient is pole-free at all orders. At xi=1, 2Y = 1/(9ep) = KS. |
| rho G c finite parts (k1, k2) | **CONFIRMED** at eta^0 | k1: xi(xi-1)/144 L^2 - (xi-1)(33xi-4)/864 L + (923xi^2-2175xi+292)/20736. k2: xi(xi-1)/144 L^2 - xi(xi-1)(20xi+13)/864 L + xi(1280xi^2-1937xi-303)/20736. Both identical to the worker. I also have the exact eta^1 and eta^2 terms (analysis.out). |
| GGG M_hh = (dhat G~hat) Ghat Ghat (C_A S2): -(6xi^2-13xi-56)/(144ep^2) + (186xi^2+221xi-1448)/(1728ep) | **CONFIRMED** (exact in eta) | Identical. F_A = F_B1 = F_B2 in the poles, and F_B1 = F_B2 in full (Bose). The poles are eta-independent at all orders and L-free, and V_hhh is pole-free at all orders. At xi=1, 2Y = 7/(8ep^2) - 347/(288ep) = KS (4.11). The finite part at eta^0 is identical to the worker's F^hh_fin, including the L^2 and L terms. |
| GGG M_bh, M_hb (C_A S2) | **UNVERIFIED** | Not recomputed. They need the genuine two-loop graphs in which one barred external gluon sits on the fermion loop (vertex and box subgraphs, non-factorising), which my bubble method does not cover. KS (4.11) at xi=1, read from the TeX source, is reproduced by the worker's numbers: -91/96, 2477/1152; -65/96, 619/1152. |
| M_bb = E21 | not re-examined | Already two-code (E21/L8). |
| rho-bar G-bar c = xi(5xi-9)/(96ep) | not recomputed (needs the fermion triangle) | Equal to L3's two-code number per the worker. KS at xi=1, -1/(12ep), checked in the TeX. |
| cbar G c = p.Gamma_rho graph by graph; rho-hat dhat c carries E20's Y [P] | **CONFIRMED** (argument) | The antighost enters only through (d cbar) D c. BM's one-loop ghost counterterms are pure C_A (eq. SingularCT1Loop: (3-xi)/4 C_A, -xi C_A/2), and S_fct,restore has no ghost S2 term. So in every two-loop S2 graph the external antighost and rho sit on a tree vertex, and the identity holds graph by graph. |
| C2 S2: hatted GGG and the whole ghost/rho sector vanish [P] | **CONFIRMED** (argument, and consistent with my construction) | A C2 S2 graph needs a gluon line inside the fermion loop. Then every external leg on it is barred, and the ghost line cannot carry C2 at this order. |
| No zeta-cc evanescent counterterm (no index) [P] | CONFIRMED (trivial) | KS's -1/(18ep) sum S2 on zeta cc is four-dimensional, not evanescent. The note should say so explicitly, to avoid a misreading. |
| Landau-gauge zeros of rho-hat G-hat c | CONFIRMED as an observation | Both of my kinematics give coefficients proportional to xi. This is not derived. |
| "None of the three GGG evanescent coefficients vanishes at xi=0 or is proportional to (xi-1)" | CONFIRMED for M_hh | At xi=0, M_hh = 7/(18ep^2) - 181/(216ep). |
| KS xi=1 values (all eight GGG entries, rho-hat 1/9, rho-bar -1/12) | CONFIRMED against KS main.tex (lines 651-685) | The 2Y dictionary is consistent with the barred entries. |

## 3. Sensitivity to the one-loop finite choice (worker's weak point 3/4/5)

My construction shows that the hatted poles of rho-hat G-hat c and M_hh depend on BM's one-loop counterterms **only through the GG insertions**: singular, evanescent, and finite (5/6 transverse plus the 1/3 kb^2 gbar restoring term). They do not depend on the GGG, quartic or fermion finite terms.

Sensitivity run (`sens.out`): BM's finite transverse term 5/6 S2 S_GG was replaced by 0, keeping the 1/3 kb^2 gbar restoring part. Results:
- rho-hat G-hat c poles: **unchanged** (shift 0).
- M_hh: double pole unchanged; single pole shifts by exactly -c_T. With c_T = 5/6 it is (186xi^2+221xi-1448)/1728; with c_T = 0 it would be (186xi^2+221xi-8)/1728. Locality survives either way.

So the M_hh single pole (and presumably the M_bh and M_hb ones) is scheme-dependent through the one-loop transverse GG finite counterterm. The rho-hat entry is not. The note should state this dependence explicitly, so that a three-loop calculation uses the same one-loop finite set.

## 4. Required revisions

1. Record the independent confirmation of rho-hat G-hat c (both kinematics) and of M_hh (refL9, exact in eta), and keep "single code" only for M_bh and M_hb.
2. State in the note the structural fact used here [P]: the all-hat blocks of GGG and rho G c receive two-loop S2 contributions only from one-loop Yang-Mills graphs dressed with the renormalised S2 self-energy. Consequently:
   - (a) they are independent of the GGG, GGGG and fermion counterterms;
   - (b) their C2 S2 part vanishes;
   - (c) the eta-locality of M_hh and rho-hat G-hat c holds at all orders in eta, not only at O(eta).
3. Fix the wording of BM's evanescent counterterm. BM write -(S2/3ep)·(1/2) Gbar dhat^2 Gbar in S_sct (my sign check agrees with BM). "+S2/(3ep) Gbar dhat^2 Gbar" in the report and the note is loose: either drop the sign and the 1/2, or quote BM exactly.
4. Clarify that the KS zeta-cc S2 entry is a four-dimensional counterterm, so "none in zeta cc" refers to evanescent counterterms only.
5. M_bh and M_hb: before they are used in a three-loop calculation, a second code is still needed, as is ideally a second GGG kinematics. In that sector the worker's locality tests are only at O(eta). I could not test it.
6. Add the sensitivity statement of Sec. 3. The hatted poles depend only on the GG one-loop counterterm set. The M_hh single pole carries -c_T, with c_T = 5/6 for BM; rho-hat G-hat c does not depend on c_T. Remove "this was not recomputed" for these two entries (weak points 4/5).

## 5. Index status

- **E20 (rho-hat G-hat c = (dhat cbar) Ghat c):** -xi(xi-1)/(144ep^2) + xi(79xi+17)/(1728ep) C_A S2 is **two-code** (L9 plus refL9, two kinematics, exact in eta). Barred: as L3 (two-code). The identity is [P].
- **E21 (GGG evanescent):** M_hh **two-code** (L9 plus refL9). M_bh and M_hb **single-code** (KS at xi=1 only). C2 S2 zeros [P].
- **J5 / J9:** as the worker proposes, but the open item "second codes for the L9 hatted entries" is reduced to M_bh and M_hb (and the L8 C_A S2 GG evanescent entries, which this referee did not examine).

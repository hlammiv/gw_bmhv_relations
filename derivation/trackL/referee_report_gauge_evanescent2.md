# Referee report: GG5 / Track L10 (second code for the GGG evanescent counterterms M_bh, M_hb; c_T sensitivity; second kinematics)

Referee code: `calc/refL10/`. It imports nothing from `calc/trackL*` or `calc/refL9` and reads no worker file.
- Outputs: `analysis.out` (8/8 checks pass), `tests.out`, `test_fermion.out`.
- Drivers: `run.py tests`, `run.py A`, `fix32.py`, `analysis.py`.
- All runs were local, under the shared lock, single-thread, below 2 GB. Total CPU was about 25 min. No lenore job was needed.

## 1. Independent method

I recomputed **M_bh** at general xi. This is the A projection ghat_{mu nu} p_rho Gamma^{mu nu rho}(p,-p,0) with pbar only, divided by its tree 2 m p^2, per C_A S2.

At (p,-p,0) the only evanescent operator feeding this projection is f(dbar_rho Ghat_mu)Ghat_mu Gbar_rho. The operator f(dbar.Gbar)Ghat.Ghat vanishes by antisymmetry. So the A pole is the M_bh coefficient.

The code shares only FORM 4.3.1 with the worker. Everything else is my own:

- **Feynman rules.** Written by hand from BM 2004.14398 (Peskin conventions).
  - I checked the BM one-loop set against the source: eqs. SingularCT1Loop_NoScalarContrib and FiniteCT1Loop.
  - The GG vertex is i[(2/(3ep) - c_T) Tbar + c_e qhat^2 gbar/(3ep) + qbar^2 gbar/3], from S2/6 (5 S_GG - ∫G d^2 G), defined in 4 dimensions.
  - The GGG vertex is (-2/(3ep) + c3) x the barred tree, with c3 = 1/6 from S2/6 S_GGG.
  - c_T, c_e and c3 are kept symbolic.
- **Graphs.** Enumerated by hand from a loop count. At (p,-p,0) with legs 1 and 2 hatted, only three classes contribute:
  - (a) the one-loop YM triangle and the two non-scaleless quartic bubbles, with one gluon dressed by Pi_R (fermion bubble plus BM's GG counterterm);
  - (b) the two orientations of the fermion triangle on the zero-momentum barred leg, with its gluons going to v1 and v2;
  - (c) the YM triangle with BM's S2 GGG counterterm at v3.

  The quartic-subgraph graph and the graphs with the 4-vertex on legs 1 and 2 are scaleless. Every GGGG S2 counterterm, including BM's finite Tr_R[T^4] term, has a hatted external leg on a barred vertex and so vanishes [P]. No other one-loop counterterm (the fermion-sector C_A ones included) can enter, because the only one-loop 3-point fermion graph is the triangle, which needs all three legs barred.
- **Colour.** Explicit SU(2) and SU(3) einsum, projected on f^{abc}, checked to be N-independent.
- **Barred and hat algebra.** Every full index is split into a dimension-4 component and a dimension-m component, and the code sums over component assignments.
- **Integration.** Every contributing graph at (p,-p,0) is a nested one-loop integral, and I integrate it **exactly**:
  - the inner fermion loop uses the Davydychev tensor formula projected on the barred space (tested against scalar reductions, `test_davy.py`);
  - the outer loop uses exact kbar^2 moments over the O(d-1) orbit fixing p (Beta moments, (3/2)_j/((d-1)/2)_j), then G(a,b) with non-integer a.

  There is no Forcer, no Weingarten or Wishart table, and no eta expansion.
- **Machinery tests.**
  - One-loop pure YM (with ghosts) gives the pole (9xi-17)/12 C_A in the A, B1 and B2 projections.
  - The fermion bubble plus BM's singular and evanescent GG counterterm has no pole in either tensor structure.
  - The renormalised bubble with BM's finite set is transverse up to qhat terms.
  - The fermion triangle (k,-k,0) plus -2/(3ep) x barred tree has no pole in all five tensor structures.
- **A bug in my own code, found and fixed.** My first full run was non-local, with L/ep coefficient (3xi+2)/2. The cause was that the GGG-counterterm graph was counted 4 times through a duplicated component sum. Graph-class locality tests located it. After the fix (`fix32.py`) every class is separately local. `runA_prefix.log` keeps the broken run for the record.

## 2. Referee numbers (analysis.out)

M_bh per C_A S2, poles of F, with general c_T, c_e and c3:

- ep^-2: -(32 c_e xi^2 - 64 c_e xi - 94 c_e - 16 xi^2 + 32 xi + 383)/576
- ep^-1: L (c_e - 1)(16xi^2 - 32xi - 47)/288 + c3 (3xi+2)/4 - c_T (3xi-5)/4 + c_e(-11xi^3/288 - 89xi^2/864 - 79xi/864 + 49/96) + 11xi^3/288 + 169xi^2/864 + 39xi/80 - 18973/34560

At BM's values (c_T = 5/6, c_e = 1, c3 = 1/6):

- **-(16xi^2-32xi+289)/(576 ep^2) + (3200xi^2-3592xi+37547)/(34560 ep)**, with no L in the poles.
- In KS units at xi = 1 this is -91/96 and 2477/1152, which equals KS main.tex eq. (4.11), lines 654–656.
- The ep^0 part, L^2(16xi^2-32xi+289)/576 - L(660xi^3+660xi^2-3452xi+28187)/17280 + (192000xi^3-137200xi^2-486272xi+1898547)/2073600, is **identical** to the worker's and L9's printed A-structure F_fin.

Locality by graph class:

- vertex graphs plus GGG counterterm: L-free;
- Pi_R-dressed YM graphs: L-free at c_e = 1.

## 3. Verdicts

| Claim | Verdict | Referee evidence |
|---|---|---|
| M_bh = -(16xi^2-32xi+289)/(576ep^2) + (3200xi^2-3592xi+37547)/(34560ep), general xi, BM set | **CONFIRMED** | Exact independent method (Sec. 2). Both poles identical. |
| M_bh is local (poles L-free) | **CONFIRMED** (A structure, exact) | L-free for every c_T and c3 at c_e = 1, also class by class. |
| M_bh at xi=1 = KS (4.11) -91/96, 2477/1152 | **CONFIRMED** | Checked in the KS TeX. The 2Y dictionary is the one already validated on M_bb and M_hh. |
| A-structure eta^0 finite part of M_bh = L9's F_fin | **CONFIRMED** | Identical, including L^2 and L. |
| dM_bh/dc_T = -(3xi-5)/4; double poles c_T-free | **CONFIRMED** for M_bh | Same value. |
| c_e != 1 gives L/ep = (c_e-1)(16xi^2-32xi-47)/288 in M_bh (BM's evanescent GG CT needed for locality) | **CONFIRMED** for M_bh | Same value. My double pole also moves by -(c_e-1)(16xi^2-32xi-47)/288. |
| M_hb poles, structures, finite part | **UNVERIFIED** | Not recomputed. Its graphs (barred legs with momentum on the fermion loop: boxes and triangles) are not nested, so my exact method does not reach them. It stays L9 + L10 (two worker generators). |
| M_hh third code | not re-examined | Already refL9. The L10 agreement is consistent. |
| c_T rows for M_bb, M_hb | **UNVERIFIED** (single-code L10) | |
| M_bb = E21 with the L10 generator | not re-examined | |
| F_A = F_B1 = F_B2 for M_bh | **UNVERIFIED** | My B projections are validated only at one loop. At two loops they need the fermion triangle with momentum p on a barred leg, which is a genuine two-loop topology. |
| K2: the soft-leg structure is 1/2 of the (p,-p,0) one by Bose symmetry plus Lorentz invariance [P] | **CONFIRMED** (argument checked) | G^rho = alpha phat1 + beta phat2 at linear order. Bose symmetry gives beta(p1,p2) = -alpha(p2,p1). K1 and K2 share the barred point (p,-p,0), so K1 gives 2 alpha and K2 gives alpha, the same 2:1 as the tree. So K2-A tests the routing code only, nothing physical. |
| K2 B structures are IR-unsafe (first soft derivative) | **PLAUSIBLE** | Power counting at the soft vertex gives ∫d^4k/k^4. This is consistent with the worker's non-UV one-loop values. I did not recompute those values. |
| "A genuine second point needs two-loop three-point integrals beyond Forcer [C]" | **OVERSTATED** | IR rearrangement within UV-counterterm methods also works: an auxiliary-mass global expansion (massive two-loop tadpoles), or R*. A different barred point needs three-point integrals, but that is not the only route. Mark [C] and list the alternatives. |
| Weak point: "the finite 1/6 and Tr_R[T^4] are not independently checked" | **RESOLVED for M_bh** | The 1/6 is BM eq. FiniteCT1Loop (S2/6 S_GGG), checked in the source. dM_bh/dc3 = (3xi+2)/4 in the single pole; double poles are c3-free. Tr_R[T^4] does not enter M_bh at all [P], since every barred quartic carries a hatted external leg or is scaleless. |

## 4. Required revisions

1. Record the referee confirmation of M_bh. It uses an exact, nested, one-loop-by-one-loop integration with no Forcer and no hat-moment tables: poles, ep^0 finite part, dc_T and the c_e non-locality. Upgrade the M_bh c_T and c_e entries to two-code.
2. Add the c3 sensitivity of M_bh: the single pole shifts by (3xi+2)/4 x (c3 - 1/6), and the double pole is c3-free. Cite BM eq. FiniteCT1Loop for c3 = 1/6 and c_T = 5/6, as read in the source rather than transcribed from L9.
3. Correct weak point 1 of the note. The Tr_R[T^4] term cannot enter M_bh at (p,-p,0) [P]. State separately which M_hb and M_bb structures it can enter; the B structures with a barred pair on legs 2 and 3 can contain it. Either make it symbolic in those runs, or say it was not checked.
4. Second kinematics, Sec. 5 and item 7: keep the Bose-symmetry [P], which is correct. Downgrade the "needs three-point integrals" sentence to [C] and add the IR-rearrangement alternatives (auxiliary-mass tadpole expansion or R*). Say explicitly that L9, L10 and refL10 all sit at the same barred kinematic point (p,-p,0), so kinematic independence is still open.
5. analysis.out reports "133 checks, 121 pass". The 12 K2 B-structure entries are not failures of the result but are IR-unsafe by construction. Relabel them as expected or diagnostic, so the pass count is not misread.
6. The M_hb claims, and the M_bb and M_hb c_T rows, rest on worker codes only (L9 and L10, which share FORM, Forcer and conventions). The note should say "two worker codes, not referee-recomputed" for M_hb, and "single-code" for the M_bb and M_hb c_T rows.

## 5. Index status

- **E21 (GG4/GG5 update):**
  - M_bh: **ESTABLISHED**. Three codes (L9, L10 and refL10); refL10 is exact in the A structure, with poles, finite part, c_T and c_e all identical.
  - M_hb: **TWO-CODE (L9, L10), not referee-recomputed**. It agrees with KS at xi = 1.
  - M_hh: as before (L9 + refL9, consistent with L10).
  - c_T sensitivity (double poles c_T-free):
    - M_bh -(3xi-5)/4: two-code (L10 + refL10);
    - M_hh -1: two-code (refL9 + L10);
    - M_bb -3(5xi-6)/8 and M_hb -3(4xi-1)/8: single-code (L10).
  - Add: dM_bh/dc3 = (3xi+2)/4 [S, refL10].
  - Add: BM's evanescent GG counterterm is required for locality. The M_bh coefficient (c_e-1)(16xi^2-32xi-47)/288 is two-code; the M_hb and M_hh coefficients are single-code.
  - Second kinematics: the K2 soft-leg structure is redundant [P]; the B structures are IR-unsafe [S, L10]; a genuine second point is open [C].
- **E8:** the M_bb c_T shift -3(5xi-6)/8 x Δc_T is acceptable as a single-code remark.
- **J5:** remove "second code for M_bh" and "c_T sensitivity of M_bh". Keep the following open:
  - an independent (referee) code for M_hb;
  - a second GGG kinematics (IR-rearranged or three-point);
  - the c_T rows for M_bb and M_hb;
  - the Tr_R[T^4] input where it can enter.
- **J9:** M_bh DONE (GG5, refereed). M_hb: two worker codes, referee recomputation open.

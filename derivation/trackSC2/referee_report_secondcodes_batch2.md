# Referee report: SC3 (second computations, batch 2)

Worker note: `derivation/trackSC2/secondcodes_batch2.tex`. Worker code: `calc/trackSC3/`.
Referee code: `calc/refSC3/`. It imports no worker module. It reads `calc/trackJ5/fw/bm5.txt` only as data for one comparison, and it shares the FORM header file.
- `mom2.py`: two-vector bar moments, derived a different way (see 0).
- `f6ref.py`: F6 regions H and S2.
- `e15ct.py`: the X2 and X1 counterterm classes of the E15 T6 part.
- `c2_surface.py`: the C2 local term as a surface term.
- Outputs are in `*.out`; FORM scratch is in `fw/` (gitignored).

All runs were single-threaded, niced, under `ulimit -v 2000000`, with the shared lock. Nothing is left running.

## 0. Moment table (shared ingredient)
I derived the moments a different way, without frame averaging and without a linear solve:
- t1 = |t1| n with n uniform on the sphere. Then h = |Hn|² ~ Beta(r/2, (N−r)/2).
- t2 = α n + β u with u uniform on the sphere in the space orthogonal to n.
- On that subspace, PHP = diag(1 (r−1 times), 1−h, 0, …), and |w|² = h(1−h) for w = PHn.
- The u-moments are computed from Gaussians.

All 35 two-vector entries through degree 4 equal the data table `bm5.txt` [S]. That supports the worker's claim that the 462 entries agree, but I did not check the 3-vector entries.

## 1. F6, the (1−ξ) part: CONFIRMED
**What I computed** (own code: own generator; momentum flowing along the trace order rather than against it; own routing; own e1 average; own moments; DIRECT gauge part only; Forcer only for the scalar integrals).

Unnormalized sums over the orderings, Euclidean, with q = c p + s e1:

| | q⁰ | q² | S2 |
|---|---|---|---|
| H, Feynman part | 32/3 | −19/3 (c²+s²) | 1 (6 orderings) |
| H, (1−ξ) part | 8/3 | +13/6 (c²+s²) | −47/18 (6 orderings) |

- There are no poles, no q¹ term, and no (p·q)² term beyond q².
- Calibration on H q⁰ Feynman = 8/3 gives N = +1/4. The worker has −1/4; the sign difference is exactly (−1)⁵ from reversing the flow on the five fermion lines, as it should be.
- After normalization: Feynman −19/12 and S2 +1/4; (1−ξ): 2/3, **13/24** and **S2 −47/72**. All agree exactly with the worker.
- The ratio S2(1−ξ)/S2(F) = −47/18 does not depend on the normalization.

**Independence.** The result is not by construction: the routing, moments, e1 average and flow direction are all different. What is shared:
- FORM and Forcer;
- the region list and the definitions of the regions (H by Taylor expansion; S2 as the leading power with the hard line replaced by ±p̸̄/p², present only when E1 and E3 are adjacent), which come from M5;
- the S1 values used in the cancellation 13/24 + 1/9 − 47/72 = 0;
- the BMHV model itself (P_R p̸ P_L = p̸̄ P_L, so numerators are bar-only, the trace is 4D, and the vertices are bar). I re-derived this model from first principles rather than copying it.

## 2a. E15, the T6 part: CONFIRMED (two codes justified; partial third code)
**Independence.**
- `e15pipe.py` is the J5 worker's `pipe.py`. I checked the diff: only the moment table, the longitudinal output and the caching changed.
- The referee's T6 (`calc/refJ5/eng6.py`, own hat moments) is a different engine. `e15_t6.py` reads nothing from refJ5; `six.out` values appear only as printed comparisons.
- So T6 now rests on two engines. The shared inputs are the counterterm values c_v, c_k, c_v'', c_k'' (Papers I/II) and the insertion rules.

**My own numbers** (third code; two vectors only, so the X2 and X1 classes; X3 was not recomputed):

| class | 1/ε² | 1/ε |
|---|---|---|
| X2, transverse | ξ(ξ+3)/18 | −(13ξ²−1453ξ+2875)/540 |
| X1, transverse | −ξ(ξ+3)/18 | (83ξ²−1101ξ+5518)/1080 |
| X2, longitudinal | — | ξ(17ξ+45)/360 |
| X1, longitudinal | — | −ξ(ξ+3)/36 |

- All of these equal the worker's per-class values at general ξ.
- One-loop sanity checks: transverse f0 = 2/(3ε) + 13/9, longitudinal f0 = 1/3.
- Adding the worker's X3 poles reproduces the local poles −ξ(ξ+3)/(54ε²) + (70ξ²+352ξ+2103)/(1620ε) and the longitudinal pole −ξ(ξ+5)/(360ε). I checked the arithmetic by hand.
- The 1/ε² coefficient of X3 equals −1/3 of that of X2, which is what cancelling the L-dependent poles requires. So the content carried only by X3 is its 1/ε pole and its constant. Those remain two-code (refJ5 and the worker engine), not three.
- The ξ = 1 values (2/27, −505/324, −1/60) also match 2312.11291, as the index already records.

## 2b. E15, z_A⁽³⁾[T2T4]: CONFIRMED as two codes, not recomputed by me
- From the printed constants I recomputed T_B − B_long − T_N = −(83087ξ²−61969ξ+192617)/4374000, and F^{3,break} = (3994ξ²−2075ξ−46172)/583200. The four-loop coefficient (2/3)·61969/4374000 = 61969/6561000 is correct.
- This is the J5 worker's engine and class method with the longitudinal projection added, compared against the referee's `refJ5/const3.py`. That makes two codes, but not a third method.
- Shared inputs: the dressed-photon weights (copied from `trackJ5/threeloop.py`), the photon counterterms, and the two-loop Y²TrY² fermion counterterms.
- The bug fix (series expansion before reading off ε-coefficients) is in the code.

## 3. G12: −6 CONFIRMED (not recomputed); Furry zero CONFIRMED but trivial
**The −6.** I did not recompute it: the 90 three-loop graphs took about 3 h in the worker run.
- I inspected the generator: 2/12/90 graphs is the correct count, and there is no import from J13.
- The (D−3) factor cancels identically in the ratio, so the worker's "safe because no poles" is stronger than needed.
- −6 is not a free number. With L2/L1 = 4 and no quenched a² terms in Z_MS or on the right-hand side, Z5^s = (1+4a−6a²)⁻¹ = 1 − 4a + 22a². That is Larin's C_F² coefficient (hep-ph/9302240). So two codes plus the literature value agree.
- Independence: the ε contraction is done by hand where J13 used FORM e_, but mathematically it is the same identity. The generator and the D-dimensional traces are new.

**The Furry zero.** The pairwise cancellation at integrand level is the trace-reversal identity of the massless three-vector subloop, tr[γ^a m̸1 γ^b m̸2 γ^c m̸3] = −tr[γ^c (−m̸3) γ^b (−m̸2) γ^a (−m̸1)], i.e. Furry's theorem in D dimensions. It must hold for any correct pairing. It confirms the graph pairing but adds nothing beyond [P]. It should be tagged [P] (Furry) rather than "two codes".

## 4. C2: local term CONFIRMED and upgraded to [P]; one proof step REFUTED as stated
**My derivation (`c2_surface.py`)** [P, checked numerically].
- Contract leg 1 with p1 and use S(k)p̸1S(k+p1) = −i[S(k) − S(k+p1)], with S = 1/(i l̸ + m), the convention that reproduces −m⁴a⁴/(l²+m²)⁴.
- The box becomes i Σ_{τ∈S3} ∫[T1(τ) − T2(rot τ)], with T1(τ)(l) = T2(rot τ)(l + p_{τ1}).
- With a spherical cutoff, each pair is a surface term s·V. The vector V_μ = 2⟨n_μ tr[a̸S0a̸S0a̸S0]⟩, with S0 = −i n̸, depends only on the leading massless large-l term. Analytically V = −2i a² a_μ; the quadrature on S³ gives the same.
- The box itself is log divergent, so its own shifts give zero.
- Σ p_{τ1} = −2p1, so Γ4(p1,a,a,a) = −4a²(p1·a), D = −4/3 and **c = −1/6**.
- This holds for every m ≥ 0 and every p ≠ 0, in any kinematics, not only collinear ones.

So the worker's "universality numerical, not proved" becomes [P], and its value (−1/6 to 10⁻⁹) is confirmed.

**Error in the tower argument.** The worker states that Σg_k converges absolutely with g_k ~ k^{n−1}. That is false.
- (1+y)^n is singular at y = −1, which gives g_k ≈ 2^{−n}(−1)^k k^{−n−1}/Γ(−n). So |g_k| ~ k^{|n|−1}.
- Numerically at n = −1/2: g_100 = 0.0796 against √2/√(100π) = 0.0798, and Σ_{k<4000}|g_k| = 101, still growing like √K.
- The series converges only conditionally, alternating, to the Abel value 0. The "dominated convergence" exchange of Σ_k and Λ → ∞ is therefore invalid as written.
- The conclusion survives with a different argument: summation by parts. The partial sums G_k → 0, and c_k(Λ) = F(m_k/Λ, p/Λ) has uniformly bounded variation in k (it is monotone in m at p = 0). This is [P] modulo that bounded-variation property, which I argued but did not prove.
- The numbers are unaffected: K = 400000 is even, so the alternating part cancels in pairs. The extrapolation formula assumes a k^n tail, which is not the leading tail, but the residuals are still small.

**Not re-checked by me:** the massless zero-mode remainder (+0.0134; gauge invariant, scale invariant, direction dependent). It is structurally expected for the massless box, which is homogeneous of degree 0 and non-analytic. The value is numerical and single-code.

## Required revisions (worker note)
1. C2: delete "the series converges absolutely (g_k ∼ k^{n−1})" and the dominated-convergence [P]. Replace them with: g_k has an alternating component ∝ (−1)^k k^{|n|−1}; the series converges conditionally to the Abel value 0; the exchange with Λ → ∞ follows by summation by parts, given bounded variation of c_k(Λ) in k (state this as argued). Fix the comment in `c2_box.py`, line 149, about the k^{n−1} tail.
2. C2: upgrade "c = −1/6 universality numerical, not proved" to [P] via the surface-term argument: Ward contraction → difference of shifted triangles → s·V with V fixed by the leading massless term. Note that it holds beyond collinear kinematics. The collinear restriction applies only to the W_inv statements.
3. G12: retag the Furry integrand-level zero as [P] (trace reversal, i.e. Furry's theorem in D dimensions). It is not evidence beyond J13's integrated check. Note that −6 ⇔ Larin's 22 C_F², given L2/L1 = 4 and no quenched a² terms elsewhere.
4. E15: state explicitly that the T6 counterterm classes now rest on three codes (worker engine, refJ5, `calc/refSC3/e15ct.py`), but that X3 (its 1/ε pole and constant) and z_A⁽³⁾[T6] rest on two. List the shared inputs: c_v, c_k, c_v'', c_k'' and the kinetic-insertion rule (−c_k)q̄²/q².
5. F6: in the independence paragraph, add that the BMHV model (bar numerators, 4D trace, bar vertices and bar photon numerator) and the S2 leading-power prescription are shared. Mention the independent check in `calc/refSC3/f6ref.py` (opposite flow, N = +1/4).

## Proposed index status
- **F6:** the (1−ξ) part becomes **two codes**, three counting `calc/refSC3/f6ref.py` (H q⁰, q² and S2, Feynman and (1−ξ), all exact). Shared: the region list and definitions (M5) and Forcer. Summary line 487: "(1−ξ) part SINGLE-CODE" → "two codes (SC3, refSC3)".
- **E15:**
  - T6 part: SINGLE-CODE → two codes. The X2 and X1 classes are three codes; X3 is two.
  - z_A⁽³⁾[T6] and z_A⁽³⁾[T2T4]: two codes (SC3 and refJ5). For T2T4, the "second code" is the J5 worker's method extended to the longitudinal projection.
  - Four-loop ξ T2²T4 coefficient −61969/6561000: two codes. The T4² and T2T6 coefficients and the general-ξ Ā/F/A^inv split stay SINGLE-CODE.
  - Shared inputs as in revision 4. Delete the J5 "Remaining" item on the T6 second code.
- **G12:** three-loop −6 becomes two codes plus literature (Larin's 22 C_F²); not referee-recomputed. Furry zero: [P] (Furry), confirmed at integrand level.
- **C2:**
  - Local (A²)² term at p ≠ 0: [P] c = −1/6 per level, for all m ≥ 0 and all kinematics (surface term; `calc/refSC3/c2_surface.py`), numerically confirmed (SC3, collinear, 10⁻⁹).
  - Tower local term = 0 at every p ≠ 0: [P] modulo the bounded-variation step, after revision 1.
  - Massless zero-mode remainder (gauge invariant, scale invariant, direction dependent; no unique p → 0 limit; not a counterterm): [S] single-code, collinear only.
  - Summary line 499: four-photon "constant field ESTABLISHED; p → 0 local term [P]; remainder [S] single-code".
- **All four:** add N: `derivation/trackSC2/secondcodes_batch2.tex`; C: `calc/trackSC3`; R: this report (`calc/refSC3`).

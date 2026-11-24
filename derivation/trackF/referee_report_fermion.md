# Referee report: `trackF_fermion.tex` (fermion sector of the defect regulator)

Referee code: `calc/refF4/` (`run_all.sh`, about 15 min, under 1 GB). I wrote everything there from scratch.
I re-derived the integrands myself from the level decomposition and the coherent-state algebra, and did not
reuse `tf2_*.py`. I did not modify any of the author's files.

| script | what it does |
|---|---|
| `r1_sigma00.py` | exact-in-n DR check (Landau gauge = 0 identically); exact slopes D_F'(0), D_xi'(0) as n-derivative integrals |
| `r2_KF.py` | exact small-n expansion of K_F (closed-form reference plus a convergent remainder) |
| `r3_sym.py`, `r3_a2_gauge.py` | (a2) core-coupled photon at **general xi**: closed-form O(n^0) part, with a numerical check that the remainder is O(n) |
| `r4_vertex_offforward.py` | theory B vertex Lambda_00(p',p) at khat_e = 0, p' != p, Feynman gauge; Ward check at p' = p |
| `r5_bruteforce_level.py` | brute force at n = 1, 2, 3 with a **total-level** truncation N_B + N_F <= L (DD is exact there: no edge states) |
| `r6_a1_a2_closed.py`, `r6b_a1_gauge.py` | (a1) HKS photon closed form at general xi by Feynman parameters; (a2) Sigma_00 finite part in closed form |

## Claims table

| # | claim | verdict | evidence |
|---|---|---|---|
| 1 | Theory B: Sigma_00 = -ie^2 pslash (4pi)^(-2-n/2) xi[-2/n - gamma_E - ln p^2 + 1] + O(n), every xi | **CONFIRMED** | I re-derived both integrands (Feynman and gauge). A_F^DR + A_xi^DR(xi=0) = 0 holds **exactly in n** (r1: <1e-15 at n = -0.7 ... 1.5), so A^DR = xi A_F^DR with no Feynman-gauge-independent part. This is the standard result that the one-loop massless self-energy is proportional to the gauge parameter. Exact slopes: D_F'(0) = -0.2526, -0.4991, -0.9091 and D_xi'(0) = 0.0906, 0.1692, 0.2591 at omega = 0.3, 1, 5. The table's linear extrapolations (-0.252, -0.498, -0.907; 0.0903, 0.1688, 0.2586) are 0.1-0.3% low. That is cosmetic. |
| 2 | Sign conventions vs ordinary DR QED | **CONFIRMED** | Sigma = -e^2 int D_MN V G V with D(p) = i pslash + DD. The Ward identity (K.V)G(K.V) = 2D(p) - E^+D(q)E - D(p)E^+GED(p) follows from the physical momentum assignment: E(+khat) together with q = p - k means the photon carries (k, -khat). The <0| component is +i pslash qslash pslash, so the author is right that `a1_selfenergy_integrand.py` has the wrong sign. The mass-to-kinetic pole ratio has QED's relative sign. |
| 3 | Explicit tower sums at n = -0.5, -1, 1 | CONFIRMED (by derivation) | The proper-time A is the Poisson resummation of exactly that level sum (sum_N P_N e^{-2 omega N t} = e^{-lambda beta}). I did not rerun the sums. |
| 4 | Level column: K_F -> -3 | **CONFIRMED, now exact** | r2: K_F = n Gamma(-n/2)[B(1+n/2,1+n/2) + (2+n)/2 B(1+n/2,2+n/2)] + n R(n), where R is a convergent integral. So K_F(0) = -3 exactly and K_F'(0) = 1.63418 + R(0) = -0.0498, -1.3676, -3.5551 at omega = 0.3, 1, 5. The reconstructed K_F(+-0.05, +-0.1) reproduce every table entry to 1e-5. <F1|Sigma^xi|0> = O(n) exactly (the integrand carries an explicit beta). |
| 5 | "the pole is xi(i pslash + c.dhat) + (3+xi)M, ratio (3+xi)/xi" | **OVERSTATED** | Because DD|0> = 0, the column only measures **alpha_M - alpha_c = 3**. Here alpha_c is the c.dhat residue, not the i pslash one. alpha_c = xi is assumed (bulk SO(4+n)), not tested. See D3. |
| 6 | omega_0 = Z_m omega, gauge independent, proportional to Y^2 | **CONFIRMED** (in the sense below) | The measured combination is Z_M/Z_c, which is exactly what defines omega relative to the transverse kinetic term. It is 1 + 3 x pole and xi independent. This holds whatever alpha_c is. |
| 7 | "two charges cannot keep a common omega, so the gamma5-odd triangle cancellation is not stable under renormalization" | **OVERSTATED** (conjecture presented as consequence) | See D4. This is a two-loop statement and was not computed. It depends on whether the regulator's omega is bare or renormalized. The referee 3 report already raised it. |
| 8 | (a0) unregulated | CONFIRMED | Trivial: the vertex is level-diagonal, so only the zero mode propagates and no n enters. |
| 9 | (a1) A_h = xi[-2/eps - gamma_E - ln p^2 + 1] + 1/2, Z1 = Z2 | **CONFIRMED** | r6b: independent Feynman-parameter evaluation, agreeing with the author's closed form to all printed digits at eps = -0.3, -0.1, -0.01 and xi = 0, 1, 3. The Ward identity is trivially exact (4D line and vertex). |
| 10 | (a2) A_c^F = -2/n + 1/2 - gamma_E + ln(4 omega/p^2) + O(n) | **CONFIRMED, exact** | The reference split h -> (4 omega t)^(-n/2) gives A_c = 2(4 omega)^(-n/2) Gamma(-n/2)/(2+n/2) + O(n). 1.309079 and 2.695373 match the fits. |
| 11 | (a2) L1 - A = 1/n + 1 + O(n) (Feynman); "Z1 != Z2 already in the pole" | Feynman number **CONFIRMED, exact**; the pole statement is **WRONG as a general statement** | r3: at **general xi**, **L1 - A = xi/n + (3 - xi)/2 + O(n)**. In Landau gauge the pole cancels and a finite 3/2 is left. See D1. |
| 12 | Theory B Ward identity Z1 = Z2 incl. finite parts (zero transfer) | CONFIRMED | Operator identity G i gamma G = -dG/dq. The insertion is level-diagonal and the vertices are p-independent. |
| 13 | Gauge-invariant defect forces Y_L = Y_R | CONFIRMED (wording) | Correct, but the cause is the whole odd operator DD = c.dhat + M. It already holds at M = 0, from the transverse kinetic term. The defect is not what does it. See D5. |
| 14 | Mismatch remainder (5+xi)/6 (Y_R - Y_L) Y_R^2 | CONFIRMED | Arithmetic from l_F^ref = -1 and l_xi^ref = -1/6 checked. The defect corrections are n x (convergent), by the same mechanism as in claims 1 and 4. I did not redo the numbers. |
| 15 | Y_LR^2 term, Feynman gauge only | NOT CHECKED | Its xi dependence is open, as the author says. The BMHV comparison covers Y_LR = 0 only. |
| 16 | Vertex at khat_e != 0, "one-loop exchange 4D-local at O(n^0)" | khat_e = 0, p' != p: **CONFIRMED (new)**; khat_e != 0: **NOT ESTABLISHED** (argument plausible) | r4: Lambda(p',p) - Lambda^DR has D(0) = 0 identically, and D'(0) is a convergent integral: -1.4526, -0.5560 (omega = 1) and -3.5011, -2.6525 (omega = 5) at two off-forward kinematics. Grid-stable to 1e-6. Ward check at p' = p: -1.52394 vs 4 D_A' + 2p^2 dD_A'/dp^2 = -1.52368. So the finite part at khat_e = 0 is the DR vertex. The khat_e dependence of the residue was not computed. |
| 17 | n = 3 brute force (N_B <= 13, edge states) | CONFIRMED; the limitation is self-inflicted | See D6. With N_B + N_F <= L, DD is exact (DD^2 = 2 omega N checked), so there are no edge states. r5: every component of (C1) and the (C2) building blocks agree at n = 1, 2, 3 (dimension 15225 at n = 3) to 4e-16. |
| 18 | "Agrees with HKS; (a2) is a counterexample to its generality" | **agreement OVERSTATED; counterexample WRONG** | See D2. |
| 19 | Verdict: no fermion-side symmetry-restoring counterterm in theory B at one loop (abelian, gamma5-even) | CONFIRMED within stated scope | Expected, since theory B is vector-like DR QED with a gauge-invariant mass profile. The scope should say "zero-transfer vertex plus khat_e = 0 off-forward vertex"; khat_e != 0 is argued only. |

## Discrepancy details

**D1. (a2) is gauge dependent. The divergent Ward violation is Feynman-gauge specific.**
I built the core-coupled vertex and self-energy with the photon propagator [delta - (1-xi) k k/k^2]/k^2.
In units of i e^2 (4 pi)^-2 gamma^mu, the gauge part of Lambda + dSigma/dp is -(1-xi)(4pi)^2 int kslash B kslash / k^4,
with B = qslash gamma qslash g^2 + gamma g + 2 q qslash g'.
I replaced h(t) by (4 omega t)^(-n/2) and H_2(T) by (4 omega)^(-n) B(1-n/2, 1-n/2) T^(1-n), the exact small-proper-time forms. With that replacement every term is a Gamma function.
The remainder vanishes identically at n = 0 and is numerically linear in n on both sides (r3: rem/n = 2.95, 2.75 at n = -0.05, +0.05, omega = 1). The result is

    (L1 - A)_Feynman = 1/n + 1 + O(n)        (omega cancels; the author's fitted +1 is exact)
    (L1 - A)_gauge   = (1 - xi) (-1/n + 1/2) + O(n)
    L1 - A           = xi/n + (3 - xi)/2 + O(n).

So the statement "Z1 != Z2 already in the pole" holds for xi != 0 only. In Landau gauge the violation is finite (3/2).
The conclusion that (a2) needs a non-symmetric counterterm survives: L1 - A is non-zero for every xi.
But the note and the verdict table ("divergent non-symmetric") must say it is gauge dependent. A divergent part of a Ward violation that depends on xi is itself a sign that (a2) is not a gauge theory.
Only Feynman gauge was computed for Sigma_00 in (a2). Its xi dependence is still open.

**D2. HKS is misrepresented in two ways.**
(i) HKS's photon is copied along the extra coordinate (A_M(x, x_eps, s) = A_M(x, x_eps), A_s = 0; their eq. 185405 and Fig. setup). It couples to the current everywhere on the 5D brane.
They never use, or claim anything about, a photon coupled only at the defect core.
(a2) violates gauge invariance by construction: the 4D current at s = 0 alone is not conserved. So it is not a counterexample to HKS's claim. It is a non-gauge-invariant coupling and fails for that reason.
"A counterexample to its generality" should be dropped. Suggested wording: "(a2) shows why the brane photon must be extended along the defect directions, as HKS do."
(ii) "Agrees with HKS" mixes two different regulators and two different counterterm structures.
HKS regulate fermion loops with Pauli-Villars fields on a 5D domain wall, not by continuing n.
Their bulk counterterm is delta_Z dslash + delta_M(gamma5 d_s - M eps(s)) (their eq. 172017, with footnote 1020 on the missing 5D Lorentz invariance). The transverse derivative renormalizes **like the mass** (delta_M = 4 delta_Z, Feynman), so DD is rescaled as a whole and the profile is not renormalized.
In theory B the author finds the opposite structure: c.dhat with delta_2 (if alpha_c = xi holds) and M with delta_2 + delta_m. That gives a profile renormalization delta_omega.
The agreement is only at the level of "no symmetry-restoring counterterm", and HKS compute only divergent parts in Feynman gauge.
Elsewhere the note's account of HKS is fair: they compute only the divergent parts, and their vertex counterterm delta_Z' is asserted ("easy to check").
The note should state the contrast. It is a real, checkable difference between (a1) and (b).

**D3. The level column tests a combination, not the ratio (3+xi)/xi.**
Write the pole as alpha_K i pslash + alpha_c c.dhat + alpha_M M. Since DD|0> = 0, <F1|c.dhat|0> = -<F1|M|0>, so <F1|Sigma|0> measures alpha_M - alpha_c only.
<0|Sigma|0> fixes alpha_K = xi. The value alpha_c = xi, which is bulk SO(4+n) invariance of the divergence, is assumed.
The HKS structure (alpha_c = alpha_M) is excluded by K_F != 0. A family alpha_c = xi + delta, alpha_M = 3 + xi + delta is not.
The physical statement, omega_0/omega = Z_M/Z_c = 1 + 3(pole), is unaffected.
"The pole equals d-dimensional QED with the defect mass" and the "(3+xi)/xi ratio" are not tested by b3 as claimed. Either compute a matrix element that separates alpha_c from alpha_M (for example <F1|Sigma|F1> or <B1|Sigma|F1>), or relabel the split as [C].

**D4. "Common omega is not stable under renormalization."**
delta_omega is O(e^2) and the triangle is O(e^3), so the effect is two-loop. Nothing at two loops was computed.
The statement depends on which omega must be common. If the regulator is defined with a common **bare** omega, bare perturbation theory keeps the integrand-level one-loop cancellation. The question then becomes whether the two-loop odd triangles with Sigma_J0 insertions leave a non-cancelling piece proportional to sum_i Y_i^5 x (pole) x dT_odd/d omega.
That needs the integrated omega dependence of the odd triangle, which was never computed. If the integrated odd amplitude is omega independent, nothing is lost.
Referee 3 already raised the point, as a conjecture. The note should label it [C], describe it as a two-loop issue, and state the bare/renormalized alternative.

**D5. Y_L = Y_R.** The argument is correct. But it is the gauge invariance of the bulk operator DD = c.dhat + M, which maps even forms to odd forms, that forces Y_L = Y_R.
It already holds with M = 0, from the transverse kinetic term alone. This is exactly the BMHV evanescent-kinetic-term mechanism.
"A gauge-invariant defect forces ..." should read "the transverse Dirac operator (kinetic term and defect) forces ...".

**D6. n = 3 truncation.** `tf2_common.Transverse` truncates N_B <= KB independently of N_F.
DD = sqrt(2w)(psi^+.a + psi.a^+) conserves N_B + N_F, so this truncation cuts DD's level blocks. That is the source of the "spurious edge states" (lowest eigenvalue 0 instead of 2.6) and of dropping C5.
With N_B + N_F <= L, DD and DD^2 = 2 omega N are exact, and only E is truncated (a Poisson tail).
One implementation trap: DD must be built as a single hop. A product of separately truncated a and psi matrices leaks.
r5 does this at n = 3 (dimension 15225, sparse) with no edge states. The full-trace check C5 can therefore be restored.

**D7. Minor.**
(i) In (a2), "the 1-form block of G(q;0,0) vanishes by O(n) invariance" is not the relevant fact. The core vertex gamma^mu (x) delta(xhat) preserves form degree, so only the 0-form block enters, and its DD term has zero 0-0 element.
(ii) The tables quote linear-extrapolated slopes. The exact n-derivative integrals (r1, r2) are better and cost nothing.
(iii) Sec. 6 should say that the khat_e = 0 off-forward finite part is now checked (r4), and that only the khat_e dependence of the residue and of the finite part is argued.

## Required changes

1. (a2): replace "Z1 != Z2 already in the pole" by L1 - A = xi/n + (3-xi)/2 + O(n). Say the pole is gauge dependent and absent in Landau gauge, and that the finite +1 is exact (closed form).
2. HKS: delete "counterexample to its generality". State that HKS's counterterm makes the transverse derivative renormalize like the mass (no profile renormalization), unlike theory B. Soften "agrees with HKS" to "the same conclusion, for a different regulator and counterterm structure".
3. Level column: say that b3 tests alpha_M - alpha_c = 3 only. Either compute an element that fixes alpha_c, or mark the (3+xi)/xi split and "pole = d-dim QED" as [C]. Keep delta_omega (= Z_M/Z_c) as [N].
4. Replace "K_F -> -3 by extrapolation" by the exact expansion: K_F(0) = -3, and K_F'(0) = -0.0498, -1.3676, -3.5551.
5. Move "common omega not stable" to [C], two-loop, with the bare/renormalized caveat and the missing omega dependence of the odd triangle.
6. Use a total-level truncation for the brute force, and restore C5.
7. Sec. 6: record the khat_e = 0, p' != p result. Keep "khat_e != 0 not computed" and the conditional wording of "4D-local".
8. Reword "the defect forces Y_L = Y_R" as described in D5.

## Most serious problems

1. The (a2) "divergent Ward violation" depends on the gauge: it vanishes in Landau gauge.
2. The HKS comparison misstates their construction: (a2) is not HKS's coupling, and their counterterm structure differs from theory B's.
3. The level column does not test the claimed (3+xi)/xi split. The delta_omega result itself is fine.
4. The "common omega unstable" consequence is an unproven two-loop conjecture.

Everything else I recomputed held up exactly. That covers Sigma_00 at all xi, K_F(0) = -3, the (a1) closed form, the (a2) Feynman numbers, the zero-transfer Ward identity, the off-forward vertex at khat_e = 0, and the n = 3 integrands.

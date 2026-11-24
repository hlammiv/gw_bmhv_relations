# Referee report: Track R1, the R-locality hierarchy (trackR_locality.tex, calc/trackR1, notes/lit_R_locality.md)

Referee date 2026-11-23. Referee code: `calc/refR1/` (three scripts, written from scratch, no imports from `calc/trackR1`;
outputs `ref1_free.out`, `ref2_gauged.out`, `ref3_chiu_density.out`). Papers re-read in TeX source where line
numbers are quoted below. INSPIRE queries: raw JSON in `calc/refR1/fw/inspire/` (git-ignored).

Overall verdict: **the computations are essentially right and the proofs are elementary and mostly correct, but four
statements are overstated or wrong and must be fixed before anything goes into the index.** The four are: the
"gauged Wilson is C5 / no decaying class at Q = 0" claim; the perturbative "iff" in Prop. mass(c); the C2
counterterm justification, which misstates Reisz's hypothesis; and the omission of Chiu 9910029 l.581-584, which
asserts the opposite of D9. The novelty is organisational and elementary. The hierarchy as a whole and the BMHV
placement were not found in print. Their content, though, consists of textbook Fourier transforms, Combes–Thomas,
and statements already in A2/A3/B2/B3/D8.

---

## 1. Independent recomputation

### 1a. Free Wilson R (ref1_free.py, FFT, r = 1)

| quantity | worker | referee |
|---|---|---|
| R_W(0) 2D / 4D | 0.7698 / 0.4694 | 0.7698 / 0.4694 |
| sum_n R_W(n) | 1 | 1.000000 (2D, 4D) |
| 2D axis n^4 R(n e1), n = 16, 32, 64 | → 3/2π = 0.4775 | 0.5218, 0.4871, 0.4798 |
| 2D diagonal (n,n), \|n\|^4 R | cos4θ = −1 | −0.4604, −0.4729, −0.4762 |
| 4D axis n^6 R, n = 8, 12, 16 (L = 48) | 2–15 % of 12/π² at \|n\| ≤ 16 (L = 64) | 3.26, 1.90, 1.54 against 1.216 |

The 2D tail is **CONFIRMED** numerically and analytically. The referee derivation, by Hankel transform of
p² cos4φ/16 (the non-analytic part of −p1²p2²/(2p²)), gives 48 cos4θ/(16 · 2π r⁴) = 3cos4θ/(2πr⁴).

For the 4D tail the referee derived the formula independently. Applying ∂_μ⁴ to 1/(4π²x²) and summing over μ gives
12(2Σx_μ⁴/|x|⁴ − 1)/(π²|x|⁶). The formula is therefore **CONFIRMED analytically**. Numerically, at L = 48 the
pre-asymptotic n^-8 term and the torus images are large out to n = 16 (26 % off at n = 16, 170 % at n = 8). The
worker's "within 2–15 % at |n| ≤ 16" cannot hold at small |n| without a subleading fit, so it should be restated
(revision 7). The class assignment C3(d+2, 3) is right.

### 1b. BMHV kernels

**CONFIRMED.**
- The d-dimensional kernel follows from F[p_μ/p²] = iΓ(d/2)x_μ/(2π^{d/2}|x|^d), referee hand computation. The
  coefficient Γ(d/2)/π^{d/2} is right.
- The per-mode kernel at d = 5: the mode sum ∫dk̂/2π of −2ik̂ μK1(μr)/(4π²r) reproduces Γ(5/2)x̂/(π^{5/2}|x|^5)
  to 2e-11 at three points.
- ∫d⁴x μK1(μr)/(4π²r) = 1/μ² exactly, so ‖R‖_1 = 2/μ.

These are textbook Fourier transforms (the 4D massive propagator); they carry no novelty.

### 1c. Gauged Wilson at O(g) (ref2 part A)

The vertex is derived from scratch and checked against a finite-difference derivative of a gauged D_W on an 8² lattice
(1e-13). The quantity t|R_1(te1, p)| is constant as t → 0:

| p | polarization ∥ p' | polarization ⊥ p' |
|---|---|---|
| (0.7, 0.3) | 0.3778 | 0.8667 |
| (1.2, −0.4) | 0.2990 | 0.8498 |

R_1 ~ c/|p'| is **CONFIRMED**. Two qualifications:
- c depends on the polarization by a factor of about 2.5. The worker's "c ≈ 0.85, roughly independent of the other
  momentum" holds only for the transverse component.
- The mechanism stated in the note ("S_χ(p') times the contact R/2") is incomplete. At p = (0.7, 0.3) the referee
  splits t|R_1| into pieces: S_χ(p')V_odd R(p)/2 gives 0.905 and S_χ(p')V_even S_χ(p) gives 0.837, and the two
  partially cancel to 0.867. The Wilson part of the vertex contributes as much as the contact term.

### 1d. Non-perturbative gauged Wilson R_A (ref2 part B)

This is the most important disagreement. The referee used a fixed-size Q = 0 dipole (±0.3·2π flux, width 2,
separation 8) next to the source, at two volumes. The probe direction is perpendicular to the dipole axis.

| n | free (L = 192) | dipole L = 96 | dipole L = 192 |
|---|---|---|---|
| 8 | 1.90e-4 | 2.78e-3 | 2.85e-3 |
| 16 | 7.96e-6 | 1.63e-3 | 1.50e-3 |
| 32 | 4.65e-7 | 1.18e-3 | 8.81e-4 |
| 48 | 9.0e-8 | — | 7.12e-4 |

R_A does **not** stop decaying. The apparent plateau at L = 96 is a finite-volume effect: doubling L lowers
|R_A(32e)| by 25 %. The local exponent at L = 192 is 0.6–0.8 for 16 ≤ n ≤ 48. That is consistent with the O(g)
prediction |x|^-(d−1) = |x|^-1, approached from below because the torus images of a 1/|x| field add up.

The worker's own r3 docstring says exactly this ("the tail flattens to the O(g) power |x|^-(d-1)"). Yet the note
(Summary item 3, Sec. gauged, Sec. H1 comparison) says that over smooth Q = 0 fields R_A "belongs to no decaying
class".

**REFUTED as stated.** The correct statement:
- Over smooth Q = 0 fields, gauged Wilson R_A is C3(d−1, 1): a power tail suppressed by one power of a, which is
  C3_u, unbounded in momentum space.
- Over all fields it is not uniformly bounded, because near-zero real modes (exceptional configurations) make
  ‖R_A‖ ~ 1/|λ_min|. Only in that uniform sense is it C5.

The referee's L = 12 and 24 Q = 1 bumps give |λ_min(D_W)| = 5.7e-2 and 1.4e-2, consistent with the worker. The Q = 1
profiles were not recomputed (**UNVERIFIED**, plausible).

### 1e. BMHV per mode, gauged (ref2 part C)

L = 64, Q = 1 bump, 4×4 spin.
- The identity R_A = −2iμγ̂(−D̸̄² + μ²)^{-1} holds to 5.8e-16 (μ = 0.4) and 2.7e-15 (μ = 0.1).
- Fitted rates:
  - μ = 0.4: 0.439, against the worker's 0.41–0.46.
  - μ = 0.1: 0.166, fit window 6–26 and pre-asymptotic, against the worker's 0.112–0.138.
  - Both are above asinh μ.
- max |R_A|/(Combes–Thomas bound) over the lattice is 0.095 and 0.013. The bound is respected but is very weak
  (rate bound 0.095 against the actual 0.44).

The referee also checked the proof of Prop. CT line by line:
- ‖D⁻¹‖ ≤ 1/μ from D†D = −D̸̄² + μ² ≥ μ².
- Each hop changes by sinh(κ|e_μ|) ≤ e^κ − 1.
- The Neumann series needs d(e^κ − 1) < μ.
- At κ = ln(1 + μ/2d) the bound on D⁻¹ is 2/μ, so the bound on R is 4/μ. The note's displayed bound,
  2/(μ − d(e^κ−1)), already includes the factor 2.

The proof is correct on Z^d. On a torus the conjugation by e^{κe·x} is not periodic, which is irrelevant for the
infinite-volume statement. **CONFIRMED.** Prop. modeR is a two-line consequence of {D̸̄, ik̸̂} = 0, and Prop. CT is a
standard application of Combes–Thomas. Correct, not deep.

### 1f. Protection test in classes weaker than C1: Chiu-family index and Jacobian density (ref3)

The referee used its own Q = 1 Gaussian background (own link construction), its own overlap, and its own Gevrey
cut-out r(s) = smooth_step((s−0.5)/1.5). The cut-out vanishes identically for s < 0.5 and differs from the worker's
r = S((s−0.8)/2.2). The other classes use the worker's r(s). Antiperiodic BC, L = 8w.

| class | index (all w) | Σ\|q−q_ov\| w=1.5 / 3 / 4.5 | Σ\|q−sgn·θ̄/2π\| w=1.5 / 3 / 4.5 | ‖R'‖ w=1.5 / 3 / 4.5 |
|---|---|---|---|---|
| overlap | −1.000000 | — | 3.34e-2 / 1.02e-2 / 4.73e-3 | 1 |
| C2 cut-out (own) | −1.000000 | 6.16e-2 / 2.30e-2 / 1.26e-2 | 8.92e-2 / 3.31e-2 / 1.73e-2 | 1.00 (all w) |
| C3s 1+√s/2 | −1.000000 | 2.78e-2 / 8.28e-3 / 3.86e-3 | 6.11e-2 / 1.85e-2 / 8.58e-3 | 2.41 (all w) |
| C3u 1+1/(2√s) | −1.000000 | 2.23e-2 / 1.69e-2 / 1.68e-2 | 4.62e-2 / 1.96e-2 / 1.58e-2 | 3.08 / 5.15 / 7.22 |
| C5' 1+1/(4s) | −1.000000 | 8.13e-2 / 1.54e-1 / 1.86e-1 | 7.68e-2 / 1.49e-1 / 1.83e-1 | 5.31 / 18.2 / 39.7 |

Further checks:
- The GW residual is ≤ 1e-14 in every case.
- s_min(1 + XD_ov) ≥ 0.78 (lowest: C5' at w = 4.5), so the Chiu map is safe even when r = 0 on low modes.
- Tautological Wilson density: the total is 1e-15. Within r ≤ 4 of the flux q sums to 0.041 (w = 1.5) and 0.168
  (w = 3), against flux/2π = 0.94 and 0.56 there.

Verdicts:
- **CONFIRMED:** overlap and C3s agree with the worker to 3 digits (4.726e-3 against 4.73e-3; 3.858e-3 against
  3.86e-3; 8.584e-3 against 8.59e-3). C5' grows by the same pattern. The C5' magnitudes differ (0.081, 0.154
  against 0.063, 0.106) because the backgrounds differ, but the growth is reproduced. The integer index holds in
  every class. The tautological-Wilson total is 0, and its density does not carry the anomaly.
- C3u stalls: 2.23e-2 → 1.69e-2 → 1.68e-2, against the worker's 1.61e-2 → 1.46e-2 → 1.48e-2.
- C2 (own cut-out, independent of the worker's representative) converges: ×4.9 from w = 1.5 to 4.5, against the
  worker's ×4.0 for his C2.
- Tautological Wilson at w = 4.5: total −9e-15; within r ≤ 4, q = 0.152 against flux/2π = 0.313;
  |λ_min(D_W)| = 6.2e-3.

**CONFIRMED as a trend.** The density threshold coincides with unboundedness of R(p). It is a trend at L ≤ 36, as the
worker says.

### 1g. Free continuum limit of the Chiu classes (ref1 part C)

|D'−D_ov|/|p| at p = t(1, 0.6):

| class | t = 1e-2 | t = 1e-3 | t = 1e-4 | worker |
|---|---|---|---|---|
| C3u | 0.2422 | 0.2425 | 0.2425 | 0.235 |
| C5' | 0.9951 | 1.0000 | 1.0000 | 1.00 |
| C3s | 0 | 0 | 0 | 0 |

The referee derived the analytic C3u limit. With X = 1/(4|p|), D' → |p|(16/17)(in̸ + 1/4), so the limit is
|(−in̸ + 4)/17| = 1/√17 = 0.24254.

**The worker's 0.235 is wrong in the second digit (REFUTED, minor).** The qualitative statement, an O(|p|)
non-local γ5-even term, stands.

---

## 2. Proofs: hidden locality and other assumptions

1. **Prop. mass (b), (d), non-perturbative.** The logic is correct. If Γ(0) = m ≠ 0, then R_eff(0) = 2/m, so a
   uniform bound B forces |m| ≥ 2/B. The proof hides three assumptions:
   - (i) D_A is invertible on the support of the measure. In Q ≠ 0 sectors the massless overlap and Chiu operators
     have exact zero modes, so S_A and ⟨S_A⟩ need an IR regulator or a restriction to Q = 0.
   - (ii) B is independent of g. Only then does |m| ≥ 2/B exclude a perturbative m = g²m1. A bound B(g) ~ 1/g² would
     allow it.
   - (iii) The conclusion is "m = 0 or |m| ≥ 2/B ~ 1/a". It does not exclude a cutoff-size mass non-perturbatively.
   All three should be stated. The criterion is close to a restatement of A2, since R_eff = γ5{γ5, Γ⁻¹} identically.
   Its only content is that the GW relation of every member of the ensemble passes linearly to the average. The
   note should say so.
2. **Prop. mass (c), perturbative "iff": WRONG as stated.** "R_eff^(g²) = 2m1/p² + (terms bounded at 0)" fails in a
   4D gauge theory:
   - The O(g²) R_eff also contains 4WΣ_V v²/(v²+W²)² ≈ 2aΣ_V(p). In covariant gauges other than Landau, Σ_V ~ ξ ln(p²a²).
   - It also contains 2[Σ_even(p) − Σ_even(0)]/p², which carries a ln(p²a²) term from the IR region.
   Both are logarithmically unbounded at p → 0 even when m1 = 0. For the overlap, R_eff = 1 exactly, so these logs
   cancel there, but not for a tuned Wilson operator. This is argued [C], not computed. The correct statement is
   "m1 = 0 iff p²R_eff^(g²)(p) → 0", or "iff R_eff^(g²) = o(1/p²)". Remark (3) needs the same change.
3. **"D' inherits the class of R'"** (Sec. classes, Chiu family). Writing D' = D_ov(1 + XD_ov)^{-1} needs the inverse
   of an operator whose kernel decays like that of X to decay the same way. That is inverse-closedness of the
   decay algebra:
   - Combes–Thomas / Wiener for exponential decay;
   - Jaffard's theorem for |x|^-α with α > d;
   - Gröchenig–Leinert for subexponential (Gevrey) weights.
   It is **false** for C3u (α ≤ d), which is not an algebra. The claim should be restricted to C1, C2 and C3s, with
   these citations [M; referee did not re-read them], and "uniformly in A" needs ‖(1+XD_ov)^{-1}‖ bounded
   uniformly. That holds here (s_min ≥ 0.78 in the referee runs) but is not proved for general fields.
4. **C2 counterterms.** The note says "Reisz's power counting needs C^∞ vertices, which Gevrey kernels have". Reisz–Rothe
   hep-lat/9908013 l.736-740 list as hypothesis "Analyticity of the Fourier transforms of the coefficient functions
   D^(n) ... at zero momenta". A generic C2 kernel is Gevrey but **not analytic** at p = 0.
   - The cut-out representatives are analytic at 0 only because they are locally constant there. This covers the D8
     cut-out, and the worker's and the referee's Chiu-family C2, which have X = −1/2 on low modes.
   - A generic Gevrey kernel that is non-analytic at 0 is not covered.
   The [C] for C2 must be restricted to "C2 kernels that are analytic at p = 0" (such as the cut-outs), and the
   hypothesis must be quoted correctly.
5. **C0/C1 "contact terms → symmetric counterterms only" [L].** Hasenfratz 9802007 l.459-460 uses the locality of
   R, Γ_ρ and Γ5_ν, in the plain exponential sense, which is fine. Reisz–Rothe additionally use the analyticity
   above. The C1 entry is fine as [L] with both hypotheses named.
6. **Prop. index (b)** is stated without proof. It is Chiu 9912005 (D'^{-1} = D^{-1} + aR preserves zero modes and
   index, l.395-399), so cite it rather than tag [P]. Prop. index (a), "tautological R gives 0", is a one-liner and is
   correct. In substance it is Chiu–Zenkin 9806019 l.199-260: a non-singular chirally symmetric D_c has zero index.
7. **Dictionary "decay of R ↔ dimension Δ of the breaking" [P].** This is power counting on a single scalar W with
   W ≪ |p| and homogeneity. For BMHV, W = p̸̂ is a matrix and vanishes on physical data. For Wilson the "R ~ a^1|p|^0"
   is fixed by hand into "contact + C3(d+2,3)". It is a heuristic and should be [C].
8. **Prop. split** is known (Chiu–Zenkin; Chiu 9912005), and the note says so. Fine.
9. **The per-mode statements are for 4D background fields.** The note states this, and the caveat is adequate. The H1
   entry (ii) relies on Bonneau [L] for locality, not on R. That is correctly argued and is the honest version.

---

## 3. Literature checks (papers re-read)

These quotes were verified verbatim in the TeX sources:
- Niedermayer 9810026, proc98.tex l.163-169 and l.176-183 (non-uniform γ(U)), and l.197-204 (locality of R).
- Bietenholz 9803023, GW.tex footnote l.162-166.
- Lüscher 9808021, main.tex l.966-972 ("strictly local or local with exponentially decaying tails").
- HLN 9801021, index.tex l.165-166 ("For the standard Wilson action ... R is non-local, indeed").
- Chiu–Wang–Zenkin 9806031, cwz.tex l.84-99 ("forbids the additive mass corrections ... does not ensure the
  perturbative stability of the pole") and l.107-135 ("fall off faster than |m-n|^{-1}").
- Chiu 0106012, indextwc.tex l.98-103.
- Chiu 9912005, dwc_v4.tex l.395-399.
- Reisz–Rothe 9908013, main.tex l.732-760.

All quotes in the survey that the referee sampled are accurate.

**Missed, and directly relevant to D9:** Chiu hep-lat/9910029, r.tex l.581-584 (summary): "Having R local in the
position space is a necessary condition to ensure the absence of additive mass renormalization in the fermion
propagator". This is the opposite of the worker's claim that boundedness of R_A, not locality, is what protects the
mass. Chiu gives no argument in that paper; grep finds no other mass discussion. D9 must cite it and state that it
corrects it for uniformly bounded field-dependent R. The survey read l.220-262 and 436-452 of the same file but
missed this sentence.

**New INSPIRE queries** (generic UA, 4 s spacing):
- Zero hits:
  - fulltext "Ginsparg-Wilson" + "Combes-Thomas";
  - "Ginsparg-Wilson" + "dimensional regularization" + "gamma_5" + "non-local";
  - "Ginsparg-Wilson" + "Gevrey";
  - "Ginsparg-Wilson" + "power law" + "locality of R";
  - t "Ginsparg-Wilson" + t "general R";
  - t "chiral symmetry" + t "dimensional regularization" + t lattice;
  - the exceptional-configurations / "R is non-local" combination.
- "Breitenlohner-Maison" + lattice + Ginsparg: 3 hits. One is FerrandoSolera 2610.13332, already in papers/; grepping its
  source and PDF finds only the Alvarez-Gaumé–Ginsparg citation, not GW.
- "Ginsparg-Wilson relation" + "extra dimensions" + "dimensional regularization": 8 hits. The only related one is
  Fukaya–Onogi–Yamamoto–Yamamura 1607.06174 (six-dimensional domain-wall regularization, a cousin of B1 "BMHV = domain
  wall without the wall"), which has no R-locality analysis.
- "Ginsparg-Wilson" + bounded + "additive mass renormalization": 32 hits, titles scanned. Nothing beyond Chiu's
  papers, which were already covered.

Verdict on prior art: **the hierarchy as a whole, and BMHV's placement in it, are not found.** The survey's caveat about
pre-1992 literature stands. The Combes–Thomas, Jaffard and Gröchenig–Leinert ingredients are standard mathematics and
should be cited as such.

---

## 4. Verdicts per claim

| # | claim | verdict | referee numbers |
|---|---|---|---|
| 1 | Overlap R = 1 (C0), D_ov C1 | CONFIRMED (standard) | own overlap: index −1, R' = 1 GW res < 1e-14 |
| 2 | Free Wilson C3(d+2,3), 2D tail 3cos4θ/(2π\|n\|⁴) | CONFIRMED | 0.4798 at n = 64 (→ 0.4775); diag −0.4762 |
| 3 | 4D tail 12(2Σn⁴/\|n\|⁴−1)/(π²\|n\|⁶) | CONFIRMED analytically; numerical "2–15 %" not reproduced | L = 48: 1.54 at n = 16 vs 1.216 |
| 4 | D8 cut-out C2 | not recomputed (D8 established); UNVERIFIED numbers 3.8→8.5 | — |
| 5 | BMHV R(x) = Γ(d/2)x̸̂/(π^{d/2}\|x\|^d), C3(d−1,0) ∩ C4 | CONFIRMED (textbook FT) | mode sum vs d = 5 kernel 2e-11 |
| 6 | Per-mode R = −2ik̸̂μK1/(4π²r), ‖R‖₁ = 2/μ | CONFIRMED | 1/μ² exact |
| 7 | Per-mode gauged identity and Combes–Thomas uniform bound | CONFIRMED | dev 6e-16; rate 0.439 (μ=0.4); ratio to bound ≤ 0.095 |
| 8 | Gauged Wilson R_1 ~ c a/\|p'\| | CONFIRMED; c polarization-dependent; mechanism incomplete | t\|R_1\| = 0.378 (∥), 0.867 (⊥) |
| 9 | Gauged Wilson over smooth Q = 0 fields "no decaying class", C5 | REFUTED | decays, local exponent 0.6–0.8 at L = 192, plateau is finite-size |
| 10 | Gauged Wilson at Q = 1: ~1/λ_min, not uniformly bounded | UNVERIFIED (plausible) | λ_min = 5.7e-2, 1.4e-2 |
| 11 | Exact Lüscher symmetry in every class | CONFIRMED (algebra) | — |
| 12 | Index is a property of S_χ; tautological R gives 0 | CONFIRMED; known (Chiu 9912005, Chiu–Zenkin) | index −1 in 4 classes; Wilson total 1e-15 |
| 13 | Prop. mass (a), (b), (d) | CONFIRMED with assumptions (i)–(iii) to be stated | — |
| 14 | Prop. mass (c) "m1 = 0 iff R_eff^(g²) bounded" | REFUTED as stated (log terms) [C] | replace by o(1/p²) |
| 15 | Free continuum limit: C3u → 0.235 | REFUTED (minor): 0.2425 = 1/√17 | C5' → 1.000 and C3s → 0 confirmed |
| 16 | Jacobian density: C0–C3s converge, C3u stalls, C5' grows | CONFIRMED as trend | table §1f |
| 17 | Counterterms C0/C1 [L]; C2 [C]; C3s open | C1 fine; C2 justification wrong (Reisz needs analyticity at 0) | — |
| 18 | Dictionary Δ ↔ decay [P] | downgrade to [C] | — |
| 19 | NN question: no new evasion, Chiu family = overlap + contact | CONFIRMED; not new (Chiu 9912005, D8(D)) | s_min(1+XD_ov) ≥ 0.78 |
| 20 | BMHV P1 C3(d−1,0) ∩ C4, per mode C1 uniform in 4D fields, P2 C0_c | CONFIRMED (framing) | — |
| 21 | H1 as the C4 entry | CONFIRMED as a restatement of A3 + B7 + B9 + Bonneau; no new content | — |

---

## 5. Required revisions

1. Replace "gauged Wilson R_A ... belongs to no decaying class / C5" for smooth Q = 0 fields with "C3(d−1,1), the O(g)
   power tail, observed as a slow power on L ≤ 192". Keep C5 only for "uniformly over all fields", because of
   exceptional configurations with ‖R_A‖ ~ 1/λ_min. Fix Summary item 3, the Sec. gauged table reading, the B3
   comparison in Sec. H1 ("degrades to C5 in the physical sector"), and proposed B10.
2. Prop. mass (c): replace "bounded" with "o(1/p²)", and note the ξ ln p² and a ln p² terms. Do the same in Remark (3)
   and in D9.
3. Prop. mass: state the hidden assumptions: invertibility of D_A on the support of the measure (IR regulator or
   Q = 0), B independent of g, and that the non-perturbative conclusion allows |m| ≥ 2/B. Say explicitly that the
   criterion is the averaged form of the tautology A2.
4. Cite Chiu hep-lat/9910029 l.581-584 (locality of R "necessary" for no additive mass) in D9 and in the survey, and
   say that the bounded-R statement corrects it for uniformly bounded R_A.
5. C2 counterterm entry: quote the Reisz–Rothe hypothesis correctly (analyticity at zero momenta, 9908013 l.736-740).
   Restrict the [C] to C2 kernels analytic at p = 0. Generic Gevrey kernels are open, like C3s.
6. "D' inherits the class of R'": restrict to inverse-closed classes (C1, C2, C3s; cite Jaffard and
   Gröchenig–Leinert [M]). Drop it for C3u, and state that uniformity needs ‖(1+XD_ov)^{-1}‖ bounded uniformly in A.
7. Correct the C3u continuum-limit number to 0.2425 = 1/√17 (analytic), and restate the 4D-tail numerical agreement
   honestly: analytic formula confirmed; lattice data at |n| ≤ 16 are dominated by subleading terms unless fitted.
8. The O(g) Wilson coefficient: report the polarization dependence (0.30–0.38 longitudinal, 0.85–0.87 transverse in
   2D lattice units at the referee's normalization). Correct the mechanism to include the S_χV_evenS_χ term.
9. Tag the decay ↔ dimension dictionary as [C]. Tag Prop. index (b) and Prop. split as [L] (Chiu 9912005;
   Chiu–Zenkin 9806019) rather than [P].
10. Fix the internal inconsistency on the D8 range (8 ≤ n ≤ 256 in the Summary, 8 ≤ n ≤ 128 in the table).

---

## 6. Proposed index entries: status and novelty

- **B10 (R-locality hierarchy).** Admit after revisions 1, 6, 7 and 8.
  - Status: [P] for the kernels, Prop. modeR and Prop. CT; [S] for the decays, two codes (worker + referee
    calc/refR1); [C] for the dictionary and the class of the gauged Wilson R_A beyond O(g).
  - Novelty: "organisational, elementary; not found in the literature (survey + referee searches); individual
    ingredients textbook (Fourier transforms, Combes–Thomas) or already in A2, B2, B3, D8". The one genuinely
    sharpened statement is the B3 comparison. Wilson's R_A degrades under gauging in the physical sector
    (C3(d+2,3) → C3(d−1,1) at O(g), 2m1/p² at O(g²), unbounded at exceptional fields), while BMHV's per-mode R_A
    keeps its class uniformly in 4D fields because k̂ is conserved.
  - Recommended label: ESTABLISHED (elementary), ours as framing only.
- **D9 (mass protection = bounded effective R).** Admit after revisions 2, 3 and 4.
  - Status: [P], conditional on the stated assumptions. The perturbative criterion is o(1/p²), not boundedness.
  - Novelty: small. It is the averaged tautology A2, it extends Chiu–Wang–Zenkin's constant-R remark, and it
    explicitly corrects Chiu 9910029's unargued "locality of R is necessary".
  - Drop the sub-claims "index is a property of S_χ" and "Chiu family = overlap + contact; no new NN evasion" as
    novelty. They are KNOWN (Chiu 9912005, Chiu–Zenkin 9806019, D8(D)), so list them as cross-references only.
- **H1 caveat.** Accept as a wording caveat, with no new status. Evanescent R means C4 plus per-mode C1, uniform in 4D
  backgrounds. The insertions are local through Ô = 2ψ̄γ5D̸̂ψ and Bonneau [L], not through R. Tag: restatement of
  A3/B7/B9; [C] for "power counting gives locality beyond one loop".
- **Jacobian-density thresholds** (if indexed under B10): [S] trend, two codes, L ≤ 36, one background type.
  Not a theorem.

# Referee report: Track J4b, second code for the photon mode rule (B9)

Subject: `derivation/trackB/trackB_photon_secondcode.tex` and `calc/trackJ4b/`. Background: B9 in `notes/results_index.md`, `trackB_twoloop_rule.tex` (lemma, H1/H2, Sec. photon), and `referee_report_twoloop_rule.md`.

Referee code: `calc/refJ4b/` (`run_all.sh`, about 4 min, one process at a time, nice 19, 2 GB, FORM 1 thread). It imports nothing from `calc/trackJ4b/pj_lib.py`, `calc/trackJ4`, `calc/trackH`, `calc/refJ4` or `calc/refL5`.
- `r0_traces.frm`: 4D traces of the defect integrands (FORM `trace4`). I re-derived the integrands from my own trace orderings (Sec. 1).
- `r1_rule.py`: the rule from scratch.
  - Inner d-dim bubbles: Feynman parameters and a shift. The 4D-projected moments come from a Gaussian generating function, not the worker's Laplacian.
  - Taylor expansion in p, fixed-mode outer 4D integral, soft region, counterterm defects, and the μ²p² terms.
- `r2_hatmom.py` → `hatmom_ref.h`: hat moments E[k̂²^a (k̂·l̂)^b l̂²^c | transverse Gram], derived here.
  - Method: E[P^{⊗r}] for a random n-plane in p^⊥, from pairing classes fixed by trace and idempotency constraints. refL5 uses Wishart moments instead.
  - The entries I compared with refL5's `hatmom.h` agree. That is a comparison of outputs; nothing was reused.
- `r3_gen.py` / `r3_direct.frm` (Forcer): **direct massless d-dim evaluation** of the two-loop defect diagrams V, Sa, Sb and of the one-loop counterterm defects.
- `r4_full.frm` (Forcer): the full two-loop p_μp_νΠ^{μν}, with **no** defect identity, plus the one-loop counterterm diagrams.
- `r3_norm.frm`: Forcer normalization. The bubble is 1/ε + 2 + (4 − ζ₂/2)ε, i.e. e^{εγ}∫d^dk_E/π^{d/2}; the kite gives 6ζ₃.
- `r5_power.py`: the p⁶/μ² coefficient of the hard group plus counterterms, and the δ-residues of the counterterms at p⁴ and p⁶.
- `r6_softsub.py`: the soft region of V at p⁴ and at subleading power p⁶/μ², including the k̂·l̂ term of the hard photon line.
- `r7_sum.py`: assembles the Forcer results.

## Verdicts

| claim | verdict |
|---|---|
| Table values (V, Sa+Sb hard c₁; V soft c₀; ct c₀ and its c_s/c_f split; rule N; literal N; direct ct defects) | **CONFIRMED** by an independent implementation, identically in ξ |
| (i) H2 residual pole of V+Sa+Sb cancelled by the c_s counterterm defects | **CONFIRMED** (indirectly, at order p⁶; see Sec. 3) |
| (ii) soft c₀ = c_f/3 = (−c_f)·N₁, upgraded to [P]+[S] | **CONFIRMED**. Factorization is exact, and the soft factor is literally the one-loop p·Π·p. |
| (iii) μ²p² power term not pointwise finite; dropping it is "an assumption beyond the lemma [C]"; restate H2 | Observation **CONFIRMED** (numbers reproduced). Assessment **too weak**: dropping is provable [P], and I give the argument. The lemma as stated does not literally apply to the photon G, so the wording must change. |
| (iv) two-loop defect diagrams (47ξ−29)/144 not recomputed, only inferred | **Now CONFIRMED directly** (Forcer, two independent ways) |
| "Independent except for the method" | Fair, with one qualification (Sec. 5) |

## 1. Integrands and inputs (own derivation)

Trace orders: tr[S(k+p)γ^μS(k)γ^σS(l)γ^νS(l+p)γ^ρ] (V), the self-energy on the k line (Sa), and the self-energy on the k+p line (Sb). In each I applied (k̸+p̸)p̸k̸/((k+p)²k²) = S(k) − S(k+p) + k̂²p̸/(k²(k+p)²) at μ.
- I obtain the worker's three integrands: the same Feynman and gauge parts, denominators and signs. The traces match in content; my FORM orderings are reversals or cyclic shifts of the worker's.
- Counterterm defects. Kinetic insertion: S → S·(−c k̄²/k²). Vertex: ×(1+c_v).
  - The total is F·[2c_v − c(1 − h/B) − c(1 − h/A)], where F is the defect expression.
  - The leftover from the h/A, h/B pieces is −hp̸/(AB).
  - This gives c_s(−1 + h/A + h/B) (c_v = c = c_s) and c_f(−3 + h/A + h/B) (c_v = 0), as the worker states.
- My code derives the inputs:
  - y = −(5+ξ)/6, the fermion fixed-mode Ward constant with the photon at mass μ, so c_f = (5+ξ)/6;
  - the Σ pole residue −ξ, so c_s = −ξ/ε;
  - N₁ = −1/3, both from the fixed mode (c₀^γ = 1/3) and from the massless bubble without the defect identity.

## 2. Rule recomputation (r1_rule.out)

```
V   hard c1 = xi/(3eps) + (43xi-23)/360
Sa  hard c1 = -xi/(6eps) - (39xi+16)/360        Sb identical  =>  Sa+Sb = -xi/(3eps) - (16+39xi)/180
V soft   c0 = (5+xi)/18 = y*N1 = c_f/3
ct       c0 = -(5+xi)/9   [c_s: 0, c_f: -(5+xi)/9], no delta pole at p^4
sum c1 = -(7xi+11)/72, sum c0 = -(5+xi)/18
RULE N = (17+5xi)/48 ; literal = (31+11xi)/72 ; two-loop pieces by the rule = -(29+xi)/144
```
All of these agree with J4 and J4b. There is no 1/ε² in any p⁴ c₁, and no δ-pole in any p⁴ coefficient.

## 3. Direct massless computation (task 2; r7_sum.out)

The hat monomials are replaced by their exact conditional expectations. This is legitimate because p is 4D, so the O(d−1) stabilizer of p acts on the hat plane. Forcer then evaluates the integrals at Q² = 1.

```
V  = -(241xi+59)/240 - xi/(6eps)      Sa = Sb = (479xi+16)/720 + xi/(12eps)
V+Sa+Sb (direct)          = (47xi-29)/144      <- the inferred value, now computed
one-loop ct defects       = (5-2xi)/9          [c_s: -xi/3, c_f: (5+xi)/9]
N1 (hat form) = N1 (no defect identity) = -1/3
N direct                  = (17+5xi)/48
full two-loop p.Pi.p, NO defect identity (r4) = (47xi-29)/144 ; full ct = (5-2xi)/9 ; N = (17+5xi)/48
```
So (iv) holds:
- (47ξ−29)/144 is the direct value of the defect diagrams.
- It also equals the full two-loop p·Π·p. This checks the two-loop closed-loop defect identity, telescoping included, end to end.
- The rule−direct difference for the two-loop pieces is −(29+ξ)/144 − (47ξ−29)/144 = −ξ/3. This is exactly the c_s part of the direct counterterm defects, as the worker says.

This N_direct is a fourth engine for N, alongside Track H, trackL5 and refL5. Like Track H, it rests on the defect-diagram decomposition. Unlike them, it uses a projector-pairing hat-moment derivation and my own trace orderings.

Claim (i), indirectly. At order p⁶/μ² the hard V carries a pole (33ξ+7)/(900ε); Sa and Sb carry none; the c_s counterterm defects give −ξ/(30ε). The residual (3ξ+7)/(900ε) is cancelled exactly by the subleading soft region of V, −(3ξ+7)/(900ε) (`r6_softsub.out`).
- Without the c_s counterterm defects, a pole ξ/(30ε) would survive at p⁶. So the c_s terms are needed for pointwise finiteness even though their p⁴ coefficient is 0. This supports the worker's [5] at the next order, by a different route.
- Region consistency now holds beyond leading power. Note that the subleading soft region needs the k̂·l̂ term of (k−l)². A naive 4D-only Taylor expansion misses it and gives a pole-free (wrong) soft p⁶ term; I hit this myself.

## 4. Claim (iii): the μ²p² power term

Numbers reproduced (normalized −½, /p², μ = 1):

```
V  d1 = 2xi/eps^2 + (2xi+7)/(3eps) + (32xi+7)/6
Sa d1 = Sb d1 = -2xi/eps^2 - (xi+2)/(3eps) - (31xi+2)/6
V+Sa+Sb = -2xi/eps^2 + 1/eps - (10xi-1)/2            (does NOT cancel in the sum)
ct c_s: delta-residue 2xi/eps, finite -2xi/eps ;  ct c_f: delta-residue -(5+xi), finite (5+xi)/3
ct delta-residues at p^4 and p^6: 0
```

So the 1/ε² does **not** cancel in the sum of the hard pieces. It pairs with the counterterm's 1/(εδ) as r(1/ε² − 1/(εδ)), with r = −2ξ: the inner pole is regulated by ε in the two-loop diagrams and by δ in the counterterms. Even at δ = ε a 1/ε term (−4 − 3ξ) would survive. The group G is therefore not finite at fixed μ, and the lemma as written cannot be applied to G itself:
- (H2) fails.
- The asymptotic form Σc_j s^{−jε} + O(1/s) also fails, because G grows like s.

Is dropping legitimate? Yes, and it is a theorem, not an assumption:
1. With an outer regulator D = 4 − 2δ, δ → 0 before n → 0, the full integral is analytic at δ = 0.
2. The UV divergence of the 4D outer integral at fixed μ is logarithmic and sits in the degree-zero term p²μ²/(k̄²)². Its coefficient is a pure number.
3. Subtract the asymptote at the integrand level with massive denominators: Φ_as = p²s[φ(ε)(−k²)^{−ε} + χ(ε)]/(k²)².
   - φ comes from the two-loop diagrams and χ from the counterterms; each has a pole, but their sum is finite.
   - Then ∫Φ_as is an exact pure power for **every** s: p²s^{1−ε}·Γ(ε)·(…) + p²s^{1−δ}·Γ(δ)·(…).
4. ∫(Φ − Φ_as) is finite for each s/p², because the inner poles cancel pointwise (claim (i)).
5. Hence G = P + G'. P is a finite sum of exact powers p²s^{1−κ}, with arbitrary, even singular, coefficients. G' is finite at every μ/p.
6. ∫dⁿk̂ of an exact power is zero for any coefficient, by analytic continuation in n. G' has the same p⁴ coefficients c_j as G. Its own p²s asymptote is finite (its poles cancel among j), so it contributes ε·Σd'_j/(1−(1+j)ε) = O(ε).
7. The one-loop counterterms are the explicit case: G_ct = 4p²s^{1−δ}Γ(δ)∫dx(1 − x(1−x)p²/s)^{−δ}·(…). The δ-pole multiplies p²s^{1−δ} exactly.
   - My r5 confirms that the δ-residues vanish at p⁴ and p⁶.
   - It also shows the singular parts of the group beyond μ²p² cancel between regions at p⁶ (Sec. 3).

Necessity: the drop is not optional. Treating the μ²p² terms as ordinary asymptotic terms in the lemma would add ε·d₁/(1−2ε) = −2ξ/ε + (1 − 4ξ) + … from the two-loop part. The counterterm part would diverge as δ → 0. Both contradict the direct N.

Verdict on (iii): the caveat is correct and important for the wording, but the tag should be [P] (argument above) with [S] (r1, r5, r6), not [C]. It does not undermine the lemma. It shows that the lemma's statement covers only G', and the photon section must say so. The worker's proposed rewording of (H2) ("after removal of terms that are exact powers of μ²") is right. It is incomplete in two respects:
- it must say that the asymptotics allowed in the lemma then include finite p²s^{1−jε} terms, which contribute O(ε);
- it must say that the removed powers may have singular coefficients, regulated differently (ε in two-loop terms, δ in counterterms).

The "same as the one-loop photon (B1/B4)" remark is consistent: one-loop c_f is the δ-pole case with a finite coefficient.

## 5. Claim (ii) and independence

(ii) logic.
- In the l ∼ p region, the hard lines k, k+p→k and q→k carry mass μ. At leading power q̄ → k̄.
- The hard subgraph is exactly the one-loop fermion fixed-mode Ward defect at zero momentum with the photon at mass μ: −2/K³ for the Feynman part and −(1−ξ)(−k̄²/2)/K⁴ for the gauge part after the angular average. Its value is y = −c_f, which is ε-independent (4D at fixed μ).
- The soft factor is the full d-dim massless one-loop ∫tr[p̸ S(l+p) p̸ S(l)]. No defect identity is needed. With the same −½ it is N₁ = −1/3 + O(ε), finite, so (−p²)^{−ε} → 1 is safe.
- So c₀^soft = y·N₁ = c_f/3 exactly at O(ε⁰). The identification N₁ = −c₀^γ is the one-loop lemma (j = 0), checked numerically here.
- One leftover point: at subleading power the region needs k̂·l̂ terms, so "the hard factor is a 4D one-loop constant" is a leading-power statement only. That is fine for the p⁴ coefficient. (ii) is CONFIRMED.

Independence.
- The worker's description is honest: shared method (routing, grouping, region choice, weights), and target known from J4.
- Qualification: J4b's direct value was cited, not computed, and its "direct one-loop ct" [7] runs in the same pj_lib. My r1 shares only the method and the mathematics (Feynman-parameter bubbles, radial formula). Code, traces, moment method, Taylor and outer implementations are all independent.
- The photon rule is therefore now reproduced by three implementations: J4 Mathematica, J4b python, refJ4b python+FORM.
- The direct side is reproduced with an independent hat-moment derivation and Forcer, both with and without the defect identity.
- Remaining shared element: the region analysis is power counting plus the agreement of the totals. My p⁶ check adds one independent region-consistency test.

## Required revisions

1. (iii): change [C] to [P][S]. Give the locality / exact-power argument (Sec. 4, steps 1–7). Restate the photon application of the lemma as follows:
   - "G = P + G', P a finite sum of exact powers p²s^{1−κ} (coefficients may be singular, regulated by ε or by the auxiliary δ, δ → 0 first); G' satisfies (H1), (H2), and G' = Σd'_j p²s^{1−jε} + Σc_j s^{−jε} + O(1/s) with finite Σd'_j s^{−jε}."
   - State explicitly that the 1/ε² of the hard μ²p² terms does **not** cancel in the sum (V+Sa+Sb: −2ξ/ε² + 1/ε + …). It is absorbed with the counterterm 1/(εδ) into P.
2. (iv): replace "not recomputed" by the direct values (`calc/refJ4b/r7_sum.out`):
   - V + Sa + Sb = (47ξ−29)/144, with the per-diagram values above;
   - full p·Π·p without the defect identity gives the same, so the two-loop defect identity is verified end to end.
3. Add the p⁶ region-consistency check, if the authors want the H2/region claims beyond leading power: hard group plus c_s counterterm pole (3ξ+7)/(900ε), cancelled by the subleading V soft region. Note that the subleading soft region needs the k̂·l̂ term.
4. Results index B9: the photon status can move from SINGLE-CODE to "three rule implementations + independent direct (Forcer)", with the method still shared. Keep the caveats "hand-grouped" and "region analysis by power counting, checked to p⁶".
5. Minor: the J4b table row "Sa+Sb hard c₁ (each half)" is ambiguous. Each of Sa and Sb is −ξ/(6ε) − (16+39ξ)/360, and the sum is the listed value. Reword it.

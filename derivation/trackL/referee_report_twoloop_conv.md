# Referee report: Track L3, `trackL_twoloop_conv.tex` (two-loop NDR to BMHV conversion, ghost sector, S2 vertex parts)

## How I checked it

I wrote new code in `calc/refL3/` (`run_all.sh`, about 1 min, `python3 -I`, sympy only). Nothing is imported from `calc/trackL2` or `calc/trackL3`.

- **Engine.** `calc/refL3/eng/` is a copy of the integral and Dirac-algebra engine of `calc/refL2b`. That engine is independent of the worker. It was validated against Chetyrkin–Retey and Larin–Vermaseren, including finite parts, at general ξ. I copied it rather than importing it so that its cache is not written into refL2b.
- **Diagrams.** Every diagram is new (`rules.py`, `ghost.py`, `fermion.py`, `fvertexCA.py`) and uses Peskin rules.
  - The ghost vertex is −g f^{abc} p_out. The ζ vertex comes from L ⊃ ζ s c.
  - Colour factors come from explicit SU(2) ε / σ contractions.
  - The fermion triangle is the f-part (i/2)S2(t1−t2), with both orientations built explicitly and momentum conservation asserted.
- **Nothing is fitted.** In particular the overall sign of ζcc is not fitted. Its one-loop pole comes out +ξC_A/(2ε) from the rules, and so does the c̄Gc pole (sum of the two graphs, ξ/8 + 3ξ/8). The ghost self-energy pole is −(3−ξ)/4.
- **Composition subtraction.** I re-derived the exponential-form subtraction Δ^(2) = [F_B^(2) − F_N^(2) − (2z_g^(1) + z_ξ^(1)ξ∂_ξ + Δ^(1))F_N^(1)]_fin − ½(Δ^(1))² independently, and use my own one-loop F_N^(1).
- **Literature.** I read the counterterm tables in `papers/2504.06080_Kuhler/src/main.tex` (eqs. 4.15–4.21), `papers/2610.38618_Lazopoulos/src/two_loop_analysis.tex` (S_fct^(2), K_R, B_R, and the KS − L difference), and `papers/2312.11291_Stockinger/src/main.tex` (S²_sct, S²_fct at general ξ).

Outputs are in `calc/refL3/ghost.out`, `fermion.out`, `fvertexCA.out` and `analysis.out`. Every entry below was computed at **general ξ** (η = 1 − ξ is symbolic throughout), not only at one value ξ ≠ 1.

## Verdicts

| # | Claim | Verdict | My value |
|---|---|---|---|
| 1a | Δ_c̄c = (1775−63ξ²)/3456 C_AS2 | CONFIRMED | same. The composition term −5L/8 + 5/6 is needed and cancels the L exactly. |
| 1b | Δ_c̄Gc = ξ(81−41ξ)/1152 | CONFIRMED | same. BMHV pole 5ξ²/96 − 3ξ/32, which is −1/24 at ξ=1 (= KS). |
| 1c | Δ_ζcc = −5ξ²/108 | CONFIRMED | same. BMHV pole ξ²/18, which is 1/18 at ξ=1 (= KS). |
| 1d | κ(ξ) = ξ(37ξ+243)/3456, κ(1) = 35/432 = L = KS (sign as in L's +∫ζ s_d c) | CONFIRMED | same |
| 1e | No symmetric conversion separates ζcc from ρ̃Gc / c̄Gc | CONFIRMED (argument) | See note A below. |
| 1f | NDR c̄Gc and ζcc have no C_AS2 two-loop term at k_c = 0 | CONFIRMED | Both are identically 0, not just pole-free. See note B. |
| 2a | Δ_ψ̄Gψ[C2S2] = −(552ξ²+471ξ+17977)/10800; Δ_ψ̄ψ[C2S2] = −(2679ξ²+1792ξ+55129)/43200 | CONFIRMED | same. The p^μ p̸ part is 0. |
| 2b | K[C2S2] = (16779+92ξ−471ξ²)/43200, 41/108 at ξ=1 | CONFIRMED | same. The ξ dependence equals that of 2312.11291's −(471ξ²−92ξ+1221)/43200. |
| 2c | Δ_ψ̄Gψ[C_AS2] = −(2019ξ²−5363ξ+28144)/86400; composition 5L/8 − 5/8 (A) and 5/12 (B) | CONFIRMED | same. The B structure cancels exactly. The NDR L-dependence −L²/4 + 11L/12 is reproduced. |
| 2d | K[C_AS2] = (519ξ²+712ξ−16231)/86400, −25/144 at ξ=1 | CONFIRMED | same |
| 3a | T_B−T_N [C2S2] = (245−167ξ)/432; N_fin[C2S2] = (17+5ξ)/48 | CONFIRMED | same. NDR T = −2L + 55/6 − 8ζ3 + 1/ε exactly, ξ-independent. |
| 3b | z table (both rows), z_c, S2² entries, choice-independence of z_g + z_G/2 = −(60ξ²−243ξ+1775)/3456 | CONFIRMED (arithmetic) | Recomputed from my Δ's plus the refL2b-confirmed T[C_AS2] and N_fin[C_AS2]. |
| 3c | Row label "choice L" (purely longitudinal Ḡ∂̄∂̄Ḡ = what L did) | WRONG | See note C. |
| 4a | ∂_ξ z_g^(2) = −431/3456 C_AS2 + 167/864 C2S2 (longitudinal), or −1619/17280 + 61/432 (KS); ξ² cancels | CONFIRMED (for those conventions) | same |
| 4b | b2^B − b2^N formula and the ξ(ξ+3)[…] term | CONFIRMED (algebra, for those conventions) | My sympy derivation gives 2b1c1 + 2b0c1² − 2b0c2 + β_ξ^(1)∂_ξc2. Its ξ-dependent part is −C_Aξ(ξ+3)∂_ξc2, and the S2 pieces cancel between b0 and γ_G. |
| 4c | "The BMHV coupling is gauge dependent beyond one loop" | OVERSTATED: true only for a specific finite-counterterm choice | See note D. |

### A. Cohomology (claim 1e)

The local, ghost-number-zero, dimension-≤4 deformations that the linearised ST operator annihilates are:

- the invariants F² and ψ̄D̸ψ;
- b-exact terms b(∫ρ̃G), b(∫ζc), b(∫R̄ψ + …) (the field counting operators);
- the ξ rescaling.

Because of the ghost equation, which BMHV respects since the ghost sector is d-dimensional, c̄ enters only through ρ̃. Every one of these deformations multiplies c̄Gc and ζcc by the same e^{z_g + z_c/2}. So any difference between them is a genuine breaking.

I also checked that the ρ̃-form of the counterterm leaves z_g + z_G/2 unchanged and shifts z_c − z_G by −2κ.

### B. NDR ghost functions vanish identically (claim 1f)

At k_c = 0 the c(0) vertex projects its gluon onto the longitudinal part. An NDR fermion bubble is transverse, and the NDR triangle obeys the Ward identity. So in NDR every S2 dressing drops out. Only BMHV's non-transverse pieces survive, together with the counterterms.

This means Δ_c̄Gc and Δ_ζcc at k_c = 0 are pure BMHV breaking, which is consistent with their vanishing at ξ = 0.

### C. The "choice L" label is wrong (claim 3c)

L's actual S_fct^(2) (2610.38618, the equation before "S_fct,KS^(2) − S_fct^(2)") contains both 2[−271/4608 C_A + 5/144 C2]ΣC ∫Ḡ∂̄²Ḡ and 2[365/13824 C_A + 23/288 C2]ΣC ∫Ḡ∂̄∂̄Ḡ.

In this tex's normalisation (I = i[T(pp−p²g) + N pp]) that counterterm gives:

- N_ct = +7/54 C_AS2 and −11/24 C2S2. These exactly cancel N_fin(1) = −7/54 and +11/24. This is a check of my conversion.
- T_ct = −271/1152 C_AS2 + 5/36 C2S2. So L is **not** purely longitudinal.

L itself states that L and KS differ by a gauge-invariant F̄² term. With L's actual choice at ξ = 1:

- z_G = 3403/3456 C_AS2 and 23/72 C2S2;
- z_g = −6587/6912 C_AS2 and −23/144 C2S2.

The "L" row of the table is a third convention, which neither paper uses.

Also, "(7/54, 11/48)" mixes normalisations:

- KS print 7/54 ΣS2 (SU(2)) and 11/48 for Ḡ□̄Ḡ.
- In the tex's own units N_fin(1) = −7/54 C_AS2 and +11/24 C2S2, so KS's coefficients are N_fin/2.

### D. Gauge dependence of the BMHV coupling (claim 4c)

**What is right.**

- The transverse two-loop photon/gluon C2S2 remainder really is ξ-dependent in BMHV, and exactly ξ-independent in NDR (I recomputed both). In NDR the d-dimensional Ward identity makes the longitudinal internal photon decouple from the fermion loop. In BMHV the vertex γ̄P_R and the d-dimensional kinetic term violate it by k̸̂ terms, which multiply poles.
- The ξ slope −167/432 splits into two pieces:
  - −256/432 from the two insertions of the ξ-dependent one-loop BM counterterm (5+ξ)/6 ψ̄i∂̸̄P_Rψ;
  - +89/432 from the bare two-loop graphs with singular counterterms.
- Even the MS-bar pole is ξ-dependent. The BMHV T pole is 2(2+ξ)/9 against 1 in NDR, which is exactly the F̄² term of 2312.11291's S²_sct.
- So with the fixed-ξ minimal restoration, z_g^(2) depends on ξ. The C_AS2 part is also confirmed, from the ghost Δ's plus the refL2b T[C_AS2].

**What is overstated.**

- The fixed-ξ ST identity determines the finite counterterms only up to symmetric ones. Among those is λ(ξ)·(−¼)∫F̄² with an **arbitrary ξ-dependent** λ, which shifts z_G by +λ and z_g by −λ/2. The two conventions in the table already differ by such a ξ-dependent symmetric piece, N_fin(ξ). So ∂_ξ z_g is not a property of BMHV. It is a property of the convention "ξ-independent symmetric part".
- The gauge-parameter (extended, sξ = χ) ST identity does fix it, and this follows directly; it is not a conjecture. The identity requires ∂_ξΓ_B to be S-exact at fixed renormalised coupling. Write Γ_B = Γ_N ∘ (a e^{2z_g}, ξe^{z_ξ}, field rescalings). Then ∂_ξΓ_B = 2a ∂_ξz_g ∂_aΓ_N + (exact terms). Here ∂_ξΓ_N is exact in NDR, and the field counting operators are exact. But ∂_aΓ_N is the F² insertion, which is not exact.
- The χ-sector counterterms (χ × ghost-number −1) only add S-exact pieces to ∂_ξΓ, so they cannot compensate. Hence the extended identity holds iff ∂_ξ z_g = 0. That fixes λ(ξ) up to a ξ-independent constant:
  - λ = −431ξ/1728 C_AS2 + 167ξ/432 C2S2 + const, from the longitudinal choice;
  - λ = −1619ξ/8640 C_AS2 + 61ξ/216 C2S2 + const, from KS.
- Without that counterterm, physical observables expressed through a_B depend on ξ. In the abelian case the effective charge a/F_T(p²) is ξ-independent in NDR, so at fixed a_B it varies like e^{−z_A(ξ)}. The theory at each ξ is still consistent, but a_B is then a ξ-dependent parametrisation, not a gauge-independent coupling.

**Precise statement.** BMHV with the minimal fixed-ξ restoration (only the ST-fixed non-invariant finite counterterms, ξ-independent symmetric parts) violates the gauge-parameter Slavnov–Taylor identity at two loops; one loop is unaffected because z_g^(1) is constant. Restoring it needs one extra symmetric finite counterterm λ(ξ)F̄², with λ′ given above. After that, z_g^(2) and b2^BMHV are ξ-independent. The ξ(ξ+3) term in b2 is a prediction only for the minimal convention.

## Required changes to `trackL_twoloop_conv.tex`

1. **Item 5 of "Results in brief" and Sec. 6.**
   - Replace "the BMHV coupling is gauge dependent beyond one loop" with the precise statement above. The gauge dependence belongs to the minimal fixed-ξ restoration, which violates the extended ST identity at two loops, not to BMHV.
   - Change the \tagJ on "the identity extended to sξ=χ would" to \tagD, using the argument in note D: the extended identity forces ∂_ξ z_g = 0 and fixes λ′(ξ).
   - Say explicitly that physical observables at fixed a_B are ξ-dependent in the minimal convention.
   - Label the b2 ξ(ξ+3) prediction as convention-specific.
   - Note that L and KS themselves differ by a symmetric F̄² term (L's eq. for S_fct,KS − S_fct), and that the KS-form symmetric part N_fin(ξ) is ξ-dependent.
2. **Sec. 5.**
   - Rename "choice L" to "longitudinal choice". L's actual counterterm has the transverse part T_ct = −271/1152 C_AS2 + 5/36 C2S2.
   - Either add the ξ=1 row for L's actual choice (z_G = 3403/3456, 23/72; z_g = −6587/6912, −23/144) or drop the attribution to L.
   - Fix "(7/54, 11/48)": in the tex's units N_fin(1) = −7/54 C_AS2 and 11/24 C2S2; KS's printed coefficients are N_fin/2, with C_A = 2 in ΣS2.
3. **Sec. 2.** "For the colour structures C_AS2 and C2S2 the subtracted product terms vanish" is false.
   - They do not vanish for c̄c (−5L/8 + 5/6) or for ψ̄Gψ[C_AS2] (5L/8 − 5/8 and 5/12).
   - They vanish only for c̄Gc and ζcc at k_c = 0, where F_N^(1) ∝ ξ, and for the C2S2 parts.
   - The numbers in the tex already include the correct subtraction; only the sentence is wrong.
4. **Sec. 2 / validation item on the ζcc sign.** The sign need not be fitted. With L ⊃ +ζ s c and Peskin ghost rules, the one-loop ζcc/tree ratio comes out +ξC_A/(2ε) with no free sign (refL3). Optional, but it removes the only fit.
5. **Sec. 7 ("Tests and fits").** κ(ξ), K[C2S2](ξ), K[C_AS2](ξ), the ghost Δ's and T[C2S2](ξ) are now two-code at general ξ (refL3). Update "single-code" accordingly. The literature tests remain ξ = 1 only.
6. **Sec. 6 abelian paragraph (optional).** Add the decomposition of the −167ξ/432 slope (−256/432 from the (5+ξ)/6 counterterm insertions, +89/432 from the graphs). Also add that the BMHV transverse pole 2(2+ξ)/9 agrees with 2312.11291's S²_sct, and that NDR is exactly ξ-independent.

Not checked: the C2², C2C_A and C_A² parts of K, L's R̄ counterterm B_R, the two-loop R̄cψ function, and the second kinematics (c̄(p)G(0)c(p), ζ(0)c(p)c(−p)).

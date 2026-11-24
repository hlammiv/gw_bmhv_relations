# Referee report J13e: open Q1 insertion at two loops (HV(τ), NDR), V+A loop, L⊗A class

Referee code: `calc/refJ13e/` (`gen.py`, `main.py`; `barw.py` was copied from the earlier referee code `calc/refJ13b`). No worker module is imported. Outputs: `main_closed.out`, `main_open.out`, `main_open5.out` (logs `main_open.log`, `main_open5.log`). All runs were local, under the shared flock, about 30 s of CPU each. Nothing ran on lenore: two jobs were queued, then dequeued before they started.

## What was recomputed, and how

- **Independent HV engine.**
  - The bar/hat split of every d-dimensional gamma and loop-momentum slash is done in Python. For each assignment, the code computes the sign of moving every hat to the right end of its trace.
  - In FORM, the bar part uses `trace4` with `g5_`, and the hat part uses `tracen` in nn = d−4 dimensions, with Tr_d = Tr_4 · Tr_n / 4.
  - Bar loop-momentum tensors are reduced with the Wishart moment table, using hat products = T − tb. Integrals are done with Forcer.
  - The Gram matrix of the five O(p_s) projectors is computed with the same `trace4`.
  - Test of `trace4` conventions: Σ Tr[γ5γaγbγcγd]² = 384, so the algebra is Euclidean-consistent.
- **The worker uses the same bar/hat idea.** The γ5 bookkeeping differs, though: my signs are done in Python, theirs in FORM. The earlier referee code (refJ13b) instead uses γ5 = εγγγγ/24 with d-dimensional traces.
- **Engine validation 1 (one loop).** The open Q2 penguin is A1 = 2i/(3ε) + 10i/9 + …, so F_P^HV = 1 + 5ε/3. Closed equals open, and the amplitude is transverse.
- **Engine validation 2 (closed Q̃1 class, J13b, G13).** Every diagram reproduces the refJ13b ε-method output exactly: bare p=0 poles and finite parts, all O(p) projector poles, and the counterterms. Class results:
  - x(τ) = 2τ/3 − 1/3 (equal to 1 at τ = 2);
  - r2 = 49/36 + 3ζ3/2 − 5τ/9;
  - r2_0 = 28/9 − 5τ/9.
  
  This is a third code for G13 (a) and (b), now with two different γ5 implementations among the referee codes.

## Claim-by-claim verdicts

1. **x_HV(τ)(Q1 open) = (τ+1)/3. CONFIRMED** (own code, `main_open.out`).
   - My result is x = τ/3 + 1/3, which is 1 at τ = 2.
   - Per-diagram bare poles, CTs and O(p_s) poles agree with the worker's `main_open.out` term by term (my dA, dB, sA, sB are the worker's dAB, dBA, sAB, sBA).
   - All R-operation checks pass:
     - η independence of the renormalized class;
     - double pole = (3/2)p1;
     - bare/CT double pole = −1/2;
     - transversality;
     - the summed O(p_s) poles are only in the S4 (V5) structure, equal to i/2, with no double pole there.
   - The evanescent finite penguins behave as claimed:
     - cross-line same-order: pole(Pen full)/(16·pole Pen Q) = 1;
     - same-line: φ_E = 0 exactly.
   - Without the on-shell rules I get x0 = τ/3 − 2/3, as the worker does.
   - τ slope 1/3 = δr_{12}·γ0_{2P} = (1/2)(2/3): checked by hand.

2. **BJLW / Ciuchini comparison. CONFIRMED from source.**
   - BJLW hep-ph/9211304 Eq. (5.18) (l. 1597): γ_HV(Q1) = (3N − 4/N, 1, −3N + 2/N, 1) = 1·P + 6C_F(1,0,−1,0). So x_HV = 1 and y = 6C_F.
   - Eq. (5.14) (l. 1574), NDR: (3N − 2/(3N), −7/3, −3N + 16/(3N), −7/3) = −7/3·P + 6C_F(1,0,−1,0).
   - Eqs. (5.16) and (5.20), Q̃5: NDR −11/3·P − 6C_F(1,0,−1,0); HV 1/3·P − 6C_F(1,0,−1,0).
   - Table 5 (l. 2146–2148, 2192) and Ciuchini et al. hep-ph/9304257 Table (l. 2296–2298, (5,4) = f/3 HV, −11f/3 NDR) agree. Ciuchini's HV disagreement with BJLW concerns diagram P8 (Q2-type), not the Q1 diagrams 3, 4, 11, 12.
   - BJLW's HV is τ = 2 (trackK_leftovers convention).
   - Like for like: at τ = 2 the value from my code and the worker's equals BJLW and Ciuchini.

3. **Evanescent conventions. CONFIRMED as stated, with one clarification.**
   - **Cross-line:** full = (16 + τn)Q + E, with b = −τ/8 (VLL), so E's finite open penguin enters through −2 Z_QE Z_EQ.
   - **Same-line:** exact (4 + n²)Q + 4n Q_LR. The open penguin of Q_LR vanishes identically in HV (φ_E = 0).
   - **Clarification for the note:** the "coefficient-minimal" same-line CT (subtract 4Q/ε only) is genuine minimal subtraction in the 4D-operator basis, because n²/ε = 4ε is not a pole. The "full string" CT adds an O(ε) counterterm, so it is a non-minimal convention, not an equally natural MS variant. Its effect is pole unchanged and r2 +1/3, which I reproduce.

4. **Finite part r2_HV(Q1) = 47/72 + 3ζ3/2 − 5τ/18. CONFIRMED** (minimal same-line CT, p_s = 0 Taylor coefficients, BJLW on-shell rules, q² = μ²).
   - At τ = 2: 7/72 + 3ζ3/2 = 1.900307577.
   - Full-string variant: 71/72 + 3ζ3/2 − 5τ/18 (difference 1/3, confirmed).
   - p_s = 0 coefficient alone: 173/72 − 5τ/18, confirmed.
   - **Fierz statement (item 5 of the note), V−A side.** From my two independent runs:
     - r2(Q̃1 closed) − r2(Q1 open) = 51/72 − 5τ/18;
     - at τ = 2 this is 11/72, since the one-loop subtraction (τ−2)/2·(−5/9) vanishes there;
     - with the full-string convention it is −13/72.
     
     CONFIRMED for the V−A pair. The V+A side is UNVERIFIED.

5. **Q̃5 open (HV(τ)), x = (τ−1)/3 and r2 = −23/24 − 3ζ3/2 − 5τ/18. CONFIRMED** (own code, `main_open5.out`).
   - Setup: Q̃5 = −2(s̄P_R u)(ūP_L d); same-line c = 16 exact, cross same-order SLR c = 4 with b = −τ/2. pole(Pen full)/(c pole Pen Q) = 1 for every diagram, and φ_E = 0 on the same-line diagrams.
   - x = τ/3 − 1/3, which is 1/3 at τ = 2. This equals BJLW Eq. (5.20) and Ciuchini (5,4) = f/3.
   - Double pole = −(3/2)p1; η independent; transverse.
   - r2 = −23/24 − 3ζ3/2 − 5τ/18 (full-string convention: −5/8 − 3ζ3/2 − 5τ/18, i.e. +1/3).
   - p_s = 0 alone: x0 = τ/3 + 2/3, r2_0 = −65/24 − 5τ/18.
   - Per-diagram bare and CT poles agree with the worker's output.
   - (The printed label "finite(Pen full) − 4 finite(Pen Q)" in that log means c = 16 there; it is cosmetic.)

6. **NDR numbers. UNVERIFIED by my code** (I did not implement NDR). x_NDR(Q1) = −7/3 and x_NDR(Q̃5) = −11/3 agree with BJLW from source, but there is no second code.
   - BJLW themselves flag γ5-odd trace ambiguities in exactly diagrams 3 and 4 (l. 1491–1515, U_σ), which they resolve with evanescent bookkeeping. The worker's NDR treatment of these traces is therefore the delicate point. The fact that it reproduces BJLW is evidence, not proof.
   - r2_NDR(Q1) = 23/36 + 3ζ3/2 and r2_NDR(Q̃5) are single-code.

7. **Δr2_{Q1→P} = 17/72 − τ/6 (or −1/72 − τ/6). UNVERIFIED** (needs NDR).
   - The algebraic form of the combination (r2_HV = r2_NDR + Δr2 + Σ_k Δr_{1k} r_NDR,kP, with only k = 2 surviving for this class) is correct.
   - Physics objection: neither reading defines a scheme constant.
     - The p_s = 0 reading contains class-II^a (EOM) structures, which mix differently in the two schemes.
     - The "on-shell rules" V3 → −V1/2 and V5 → V1 are derived for local pole terms (BJLW Eq. 5.2.6). Applying them to the non-local finite part of an off-shell Green function is a convention.
   - The 1/4 discrepancy is therefore expected, not a bug. It must not be indexed as "Δr2", only as a convention-dependent number. The same applies to Δr2_{Q̃5→P} = −5/8: being equal in both readings does not make it physical.

8. **V+A closed loop x = 2τ/3 − 1, r2 = −1/4 − 3ζ3/2 − 5τ/9, and "not a sign flip". UNVERIFIED** (not recomputed). The structural argument is plausible: the bare class is linear in the axial coefficient, while the c = 16/4 assignments swap. The comparison "= BJLW row Q5 f part after subtracting Eq. (4.18)" relies on a subtraction I did not redo.

9. **L⊗A class, y = ±6C_F. Pole value CONFIRMED from source only** (BJLW 6C_F(1,0,−1,0) in rows Q1 and Q̃5 with opposite signs, read off Eqs. 5.14–5.20 above). The worker's computation is UNVERIFIED (no second code). The IR-rearrangement justification (no subdivergence after summing the two diagrams) is argued and checked only in the worker's code.

10. **RI-SMOM not done. Agreed (open).** The reason given is accurate: Forcer is propagator-only and no IBP or sector-decomposition tool is installed.

## Required revisions

1. In the note, call the same-line "coefficient-minimal" CT minimal subtraction, and call the "full string" CT a non-minimal O(ε)-counterterm convention. Say which one BJLW-compatible finite parts would use, or state that this is unknown.
2. Δr2_{Q1→P} and Δr2_{Q̃5→P}: label them as kinematic-convention numbers. Add the explanation from verdict 7 (class-II^a mixing off-shell; on-shell rules applied to non-local finite parts). Do not call either one a scheme constant, including the τ-independent −5/8.
3. Mark NDR (poles and finite parts), the closed V+A loop and L⊗A as single-code. Mark the HV(τ) poles and finite parts of open Q1 and open Q̃5, and the closed Q̃1 class, as two-code (worker plus refJ13e; for G13 also refJ13b).
4. In the NDR discussion, cite BJLW l. 1491–1515 (the U_σ ambiguity sits exactly in diagrams 3 and 4) and state how the worker's code treats γ5-odd traces with six or more gammas in NDR. Reproducing BJLW is evidence for that treatment, not proof.
5. Note: the claim "J13b's sA → −1 flips the class is true for the bare amplitude only" is not checked by the referee. Keep it single-code.

## Index status

- **G13 append:** "Third code (calc/refJ13e, Python-side bar/hat split + trace4) reproduces (a), (b) exactly: x(τ) = (2τ−1)/3, r2 = 49/36 + 3ζ3/2 − 5τ/9." Status: established (three codes). The V+A closed-loop sentence: single code.
- **New G14:**
  - Open Q1 HV(τ) pole x = (τ+1)/3: **established** (two codes) and **known** (BJLW Eq. 5.18 / Table 5, Ciuchini Table at τ = 2).
  - r2_HV(Q1) = 47/72 + 3ζ3/2 − 5τ/18 (minimal same-line CT; +1/3 in the full-string convention): **established in the stated convention** (two codes).
  - Fierz constant 11/72 (−13/72): two codes on the V−A side.
  - Q̃5 open HV(τ): x = (τ−1)/3 is established (two codes) and known (BJLW Eq. 5.20 at τ = 2). r2_HV(Q̃5) = −23/24 − 3ζ3/2 − 5τ/18 is two-code in the stated convention.
  - NDR values, Δr2, the closed V+A loop, and the L⊗A computation: single code / convention dependent. L⊗A and NDR poles are known (BJLW).
- **J13 Remaining:** as the worker proposes, plus "NDR open insertion second code", and "Δr2 is not a scheme constant until computed on-shell (or at RI-SMOM)".

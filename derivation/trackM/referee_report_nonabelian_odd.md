# Referee report: Track M7 (J7), `derivation/trackM/trackM_nonabelian_odd.tex`

Referee code: `calc/refM7/` (`rgen.py`, `havg.py`, `rint.py`, `run_all.sh`; outputs `rgen_main.out`, `rint_main.out`, `rgen_cyc.out`, `rint_cyc.out`). It imports nothing from `calc/trackM7` or `calc/trackM`. The only shared input is the FORM small-buffer header `calc/trackM4/form_hdr.txt`, which contains buffer settings only.

## 1. What was recomputed, and how it differs from the worker

| ingredient | worker (trackM7) | referee (refM7) |
|---|---|---|
| Feynman rules | "D-form", counted i's | Minkowski PS rules, every i/sign multiplied programmatically (loop −1, (i)^{vertices}, (i)^{fermion props}, (−i)^{gluon props}, (−i)^{4g}, i per loop measure, i per kinetic insertion); Wick rotation by flipping all dots |
| d/4-dim split | rename k→k̄ after d-dim contraction | explicit projector tensor `GB(f4,x_d)` joining 4-dim fermion-vertex indices to d-dim gluon indices |
| hat average | Track-M engine (O(d−1)) | own exact Brauer/pairing solve (`havg.py`), checked against Monte Carlo at d=8 for all monomials up to rank 6 |
| integrals | Track-M engine, fixed 5-line basis | **Forcer** (Ruijl–Ueda–Vermaseren), MSbar e^{εγ}/π^{d/2} per loop with ζ2 kept; graph topology handed to Forcer directly (2-valent vertices contracted), with no fixed line basis; 8480 distinct integrals |
| colour | SU(3) 3, 6 (fit) + 10 (check) | explicit generators of SU(3) 3, 6, 3̄, 10 and SU(4) 4, 10: overdetermined fit x = αC2 + βC_A with C_A = 3 and 4; residual < 1e-9 for every graph; f-part checked in every rep |
| normalization | one constant fitted (k1 = 4/3) | one constant N fixed by the one-loop triangle (N = −i/12). The two-loop/one-loop ratio is **not** fitted: it comes from the explicit prefactors, and it comes out real |
| kinematics | (p,−p,0) | (p,−p,0) and, as a second full run, the cyclic image (0,−p,p) (new routings and topologies; 8484 integrals) |

## 2. Referee numbers (`rint_main.out`; `rint_cyc.out` identical row by row). ω = 1−ξ

- one loop: 4/3 + ε(26/9 − 4L/3).
- unit kinetic insertions:
  - −4 + ε(−10 + 4L) for the chiral operator ψ̄ i∂̸̄ P_R ψ;
  - −4 + ε(−34/3 + 4L) for the Dirac extension ψ̄ i∂̸̄ ψ.

| row | κ2 (C2 d̃) | κ_A (C_A d̃) |
|---|---|---|
| class 1 | 8/3 + (2/3)ω | (−34/3 − 2/ε + 4L) + (9 + 2/ε − 4L)ω |
| class 2 | 0 | (83/3 + 6/ε − 12L − 8ζ3) + (−23/2 − 3/ε + 6L + 4ζ3)ω − ω² |
| class 3 | 0 | 0 (graphs with leg 3 on the triangle are scaleless at this point) |
| class 4 | 0 | (−5/3 + 12ζ3) + (1/3 − 4ζ3)ω + (2/3)ω² |
| singular c.t. | 4ξ/3 | −(3+ξ)/ε + (3+ξ)L − 13/2 − 13ξ/6 |
| finite c.t. | −(2/3)(5+ξ) (the same for the Dirac extension) | 0 |
| **total** | **0** | **17/3 + 4ζ3 + 2ξ/3 − ξ²/3 − (3+ξ)L** |

- The f^{abc} part vanishes for every class, every ω power and every representation.
- No ζ2 survives.

Every entry of the worker's table is reproduced exactly, including the class-2 and class-4 constants (the ζ3 and ω² terms) that the worker flagged as untested.

## 3. Counterterm inputs (checked against the TeX sources)

- **2004.14398, `1LoopRTheory.tex`.**
  - Eq. `SingularCT1Loop_NoScalarContrib` (l. 1944ff): −ξC2(R)(S̄_{ψ̄ψR} + S̄_{ψ̄GψR}) − (3+ξ)/4 C_A S̄_{ψ̄GψR}, in units ħg²/(16π²ε). ✓
  - Eq. `FiniteCT1Loop` (l. 3117ff): g²(1 + (ξ−1)/6)C2(R) S_{ψ̄ψ} = (5+ξ)/6 C2 S_{ψ̄ψ}. ✓
  - The only finite fermion-vertex term is the Yukawa one, which is absent here. ✓
  - The remaining finite and singular terms are gauge-sector or evanescent-gauge terms, plus the ghost/source terms −ξC_A/4 (S_{R̄cψ} + h.c.). They cannot enter the one-fermion-loop odd function at O(g⁵): the one-loop odd graph has no internal gluon. ✓
  - RG check: δg/g + ½δZ_G (Eqs. `RenConstFirst`–`RenConstLast`, l. 2023–2042) has C_A part −(22 − 13 + 3ξ)/12 = −(3+ξ)/4, and the S2(R) parts cancel. ✓
- **Ambiguity in the d-dim extension of S_{ψ̄ψ}.**
  - 2004.14398 writes S_{ψ̄ψ} = ∫d⁴x iψ̄∂̸ψ. The abelian two-loop papers (2109.11042 l. 1555; 2303.09120 l. 8348) and KS 2504.06080 (l. 583, 751) use the chiral form ψ̄ i∂̸̄ P_R ψ.
  - The two extensions differ in the unit kinetic insertion only at O(ε) (−10 vs −34/3). The finite c.t. needs only ε⁰, so the result does not depend on the choice at this order. I computed both.
  - 2504.06080 re-derives the one-loop counterterms for its reducible SU(2) model and reports them as "essentially" those of 2004.14398. I found no conflicting fermion counterterm there.

## 4. Projector and kinematic-artefact checks

- **Projector.** At (p,−p,0) the only γ5-odd rank-3 tensor is ε^{μ1μ2μ3σ}p_σ, so the projector is complete.
- **The zero of κ2 is not a symmetry zero.** It is a cancellation between four non-zero rows (8/3 + 2ω/3 + 4ξ/3 − (2/3)(5+ξ) = 0), and it holds for all ξ. f = 0 is forced by Bose symmetry of legs 1 and 2; d̃ is not.
- **"Class 3 ≡ 0" is a property of the point.** At (p,−p,0) the graphs with leg 3 on the triangle are scaleless, and the graphs with the 4g vertex carrying legs (j,3) vanish after summation. At generic momenta class 3 need not vanish. The note's phrase "zero identically" should read "zero at (p,−p,0), for every ω power".
- **Cyclic image (0,−p,p).** The rerun has different line routings and Forcer topologies and reproduces every row. This checks Bose symmetry, the routing and the diagram set. It does not test other kinematic points: the class sets map onto themselves under the relabelling.

## 5. Verdicts

1. **κ2 = 0 for all ξ, rows equal to F2** (8/3, (2/3)ω, 4ξ/3, −(2/3)(5+ξ)). **CONFIRMED** (second independent code; different integral engine, colour and d/4 split).
2. **κ_A = 17/3 + 4ζ3 + 2ξ/3 − ξ²/3 − (3+ξ)L, with the class rows as tabulated.** **CONFIRMED**, including the class-2 and class-4 constants. The pole cancellation and the RG log −(3+ξ)L = 3[δg/g + ½δZ_G]_{C_A} k1 L are also confirmed.
3. **f-projection zero; class 3 zero.** **CONFIRMED**, with the wording caveat in §4 (class 3 is zero at this point, not identically).
4. **Anomaly-free theories: the two-loop d-type coefficient at (p,−p,0) is zero for all ξ [P given the table].** **CONFIRMED.** κ_A multiplies Σ_i d_{R_i} = 0. With the Dirac extension of the finite counterterm, κ2 is also 0. The statement is restricted to the special point and to the counterterms of 2004.14398.
5. **Other gauge factors: an exchanged boson commuting with T^a gives F2's zero [P].** **CONFIRMED as an argument (not computed).**
   - Only class-1-type graphs exist for such a boson, and their Lorentz parts are the abelian ones. I verified that the class-1 C2 row is the abelian F2 row.
   - The argument relies on the per-factor counterterms having the abelian form (−ξ′C2′/ε on lines and vertices, (5+ξ′)/6 C2′ kinetic), which no cited paper prints for a product group. A better tag is [P, given per-factor counterterms of the 2109.11042 form].
   - SM numbers re-derived:
     - Σ C2^{SU(2)} d = 2·(3/4) d3 = (3/2) d3;
     - Σ Y² d = (2/36 − 4/9 − 1/9) d3 = −d3/2 (left-handed basis).
6. **C_A d̃ is not a breaking coefficient (anomalous theory; Γ_{ρcA} d-part; scheme shift 3δk1).** **UNVERIFIED (argued, [C]).**
   - It is plausible and correctly tagged.
   - The scheme-shift statement (κ_A → κ_A + 3δk1 under g → g(1 + δaC_A)) is simple algebra and is correct.
   - The Γ_{ρcA} statement was not computed by either party.
7. **Five photons: breaking zero at one loop, and at all orders given QAP locality [P].** **CONFIRMED as an argument.**
   - A local odd breaking c·(dim-0 polynomial with four photon indices) can only be c ε^{μ1μ2μ3μ4}, which vanishes under Bose symmetrization of the four remaining photons.
   - At one loop the BMHV breaking (Δ̂ insertion) is local automatically, so the one-loop statement needs no assumption.
   - The worker's specific power-counting route (zero-momentum leg, defect degree −1) is not needed. It is also not obviously complete, since it only addresses the q5 → 0 limit. I recommend stating the locality + Bose argument as the proof.
   - The all-orders statement holds only where the breaking is local. That is the anomaly-free case Tr Y³ = 0, or more generally once the lower orders are restored. It must not be quoted for anomalous charge assignments.
   - The value of the five-photon function was not computed (UNVERIFIED, as the worker says).
8. **Two odd traces not attempted.** No claim; nothing to verify.

## 6. Required revisions (numbered)

1. Replace "class 3 = 0 (identically)" with "class 3 = 0 at (p,−p,0) for every ω power (graphs with leg 3 on the triangle are scaleless at this point)", in the abstract table, §3 and the status table.
2. Upgrade the weak-point paragraph: the class-2 and class-4 constants, and the whole κ_A, are now reproduced by an independent second code (calc/refM7: Forcer, explicit SU(3)/SU(4) colour, own d/4 split, absolute two-loop/one-loop prefactor). "Single code" should be removed once the index cites refM7.
3. Add a sentence on the d-dim extension of the finite kinetic counterterm. The chiral form ψ̄ i∂̸̄ P_R ψ (used in the code; matches 2109.11042, 2303.09120 and 2504.06080) and the Dirac form ψ̄ i∂̸̄ ψ differ by O(ε) in the insertion (−10 vs −34/3) and give the same two-loop result.
4. Five-photon section: state the proof as "one-loop breaking is local (QAP) + dimension 0 + Bose symmetry of four photons ⇒ c ε^{μ1μ2μ3μ4} symmetrized = 0". Present the zero-momentum/power-counting paragraph as a remark at most. Restrict the all-orders sentence explicitly to the case where the lower-order breaking is restored (anomaly-free, Tr Y³ = 0).
5. "Other gauge factors": change the tag to [P, given per-factor counterterms of abelian form] and say that the product-group counterterms are not printed in 2004.14398.
6. The tag of the κ2 line in the status table can become [S, two codes].
7. Minor:
   - The note says "fitted as αC2 + βC_A on 3, 6; the 10 is a check". Since SU(3) alone has only one C_A value, the C2/C_A split from SU(3) reps rests on C2 varying at fixed C_A. That is valid, but a second N (as in refM7) tests the C_A assignment directly; mention it as a referee check.

## 7. Index status

- **New F11 (non-abelian two-loop d-type odd function, M7):**
  - κ2 = 0 for all ξ, rows = F2: **ESTABLISHED** (trackM7 + refM7).
  - κ_A = 17/3 + 4ζ3 + 2ξ/3 − ξ²/3 − (3+ξ)L, class rows as tabulated: **ESTABLISHED (two codes)**.
  - Anomaly-free zero at (p,−p,0) for all ξ: **ESTABLISHED (follows from the table)**.
  - Other gauge factors: **ARGUED/[P] given per-factor counterterms**.
  - "C_A d̃ is not a breaking coefficient": **ARGUED [C]**.
  - R: derivation/trackM/referee_report_nonabelian_odd.md; C: calc/trackM7, calc/refM7.
- **F2:** add "non-abelian C2(R)-weighted analogue: same zero row by row (M7, refM7); the C_A d̃ structure is non-zero, non-local and multiplies Σd_R = 0".
- **F3:** add "carries over to C2(R)(5+ξ)/6 of 2004.14398; the d-dim extension (chiral vs Dirac) of the finite kinetic term does not matter at two loops (refM7)". The 4c′_A statement is a correct one-line counting, at the ARGUED level.
- **J7:**
  - mark "non-abelian odd sector at two loops, (p,−p,0)" as done (ESTABLISHED);
  - mark "five-photon breaking" as settled by argument (zero at one loop; zero at all orders where the breaking is local);
  - keep open: the five-photon value, two odd traces, C_A d̃ at q ≠ 0 / Γ_{ρcA}, and class 3 and the C_A sector at generic momenta.
- **trackM.tex status table:** the line "five-photon function; non-abelian … not done" is superseded for the non-abelian (p,−p,0) piece and for the five-photon breaking. It remains for the five-photon value.

Resources: the referee jobs ran under the shared lock, under 2 GB, at about 25 min per kinematic point. No processes are left running.

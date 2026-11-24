# Referee report on Track H (two-loop test of items 3 and 2 against 2109.11042)

Under review: `derivation/trackH/trackH.tex`, code `calc/trackH/` (`h_engine.wl`, `h1`–`h4`, `run_all.sh`).
Referee code, written from scratch: `calc/refH/` (`ref_engine.wl`, `r0`–`r5`, `run_all.sh`, about 40 s, outputs `*.out`).
No author file was edited. The author's `run_all.sh` was rerun on a scratch copy: all four `.out` files are
byte-identical to the committed ones (37 s, not "about three minutes").

## 0. Summary of verdicts

| # | Finding | Label |
|---|---|---|
| 1 | All two-loop numbers of Secs. 3–5 (photon, fermion, self-energies, `z_psi`, 23/36) reproduced by an independent method | CONFIRMED |
| 2 | Sign of the `Y^2 Tr Y^3` vertex term: the paper is right (−1/ε), Track H is wrong (+1/ε); cause found (projector placed after a propagator in `h4`) | MAJOR (error, does not touch the headline) |
| 3 | "673/23" in the paper is a misprint for 673/24 | CONFIRMED |
| 4 | The four-photon target "3/8" quoted from 2109.11042 is itself a known typo; 2312.11291 corrects it to −3/16 (ξ=1). General-ξ two-loop targets exist there and were not used | MAJOR (literature missed) |
| 5 | Item 3 as tested is the paper's own Ward-identity test; NDR enters only through the invariant remainder. Headline "reproduces S_fct^2 from NDR − BMHV" is tautological; the non-tautological content (locality, `z_psi`) is real and confirmed | MAJOR (presentation) |
| 6 | `z_psi` and the photon shift are gauge-parameter dependent: z1 = (7+5ξ)/6, photon shift (199−61ξ)/216; "23/36" and "z1 = 2" are ξ=1 values | MAJOR (scope) |
| 7 | The one-loop `z1(ξ)` explains quantitatively the γ_ψ discrepancy with the NDR literature reported in 2208.09006 (7/9 a² Y² Tr Y²) | NEW, non-tautological support |
| 8 | Pole/γ_E convention does not affect the three finite counterterm coefficients | CONFIRMED (weak point 4 of the note is unfounded) |
| 9 | Item 2: numbers confirmed; "the recipe fails" holds only for the literal one-loop form | CONFIRMED numbers, OVERSTATED conclusion |
| 10 | Minor points (Sec. 6) | MINOR |

No FATAL finding.

## 1. What was recomputed, and how (Part A)

### 1.1 The author's engine
`h_engine.wl` is correct as far as I can test it. Schwinger parametrisation with Wick operators
`<k_i k_j> = -(1/2) A^{-1}_{ij} g`, one power of `1/U` per contraction or shift (dimension shift d → d+2m with raised
indices), then the triangle rule down to products of G functions. The evanescent Laplacians `lapH11/12/22` (trace
`-2ε`) are the only non-standard part; they are exercised by `h2` (defect numerators `h11`, `h12`, `h22`), and my
direct computation of the same quantities without any hatted numerator agrees term by term (Sec. 1.4). The γ algebra
statement "all BMHV numerators are four-dimensional" is right (`P_R q̸ γ̄ P_R = q̸̄ γ̄ P_R`).
Not independently checked: the `p̂ ≠ 0` branch (evanescent pole `17/(72ε) − 1/(6ε²)`), since my engine is `p̂ = 0` only.

### 1.2 The referee engine (independent route)
Momentum space, no Schwinger parameters, no dimension shifts:
1. BMHV numerators from explicit 4×4 matrices (Weyl representation, different from the author's) in the frame
   `p=(P,0,0,0), k=(k0,κ,0,0), l=(l0,λ1,λ2,0)`, including `P_R` and hence all γ5-odd terms.
2. The three barred spatial directions are a rank-3 subspace of the `N=d−1` directions transverse to `p`; monomials
   `a^i b^j c^k` (`a=k⃗², b=k⃗·l⃗, c=l⃗²`) are replaced by their O(N) averages, obtained by solving the pairing
   (Weingarten) system for a rank-3 projector. `k̂² = a − A` exactly.
3. Everything becomes scalar integrals `F(a1..a5)` in `d` dimensions with indices of either sign: triangle rule if
   all positive, Chetyrkin–Kataev–Tkachov one-loop formula with polynomial numerator (nested) otherwise.
4. QED/NDR: separate symbolic `d`-dimensional traces.
Self-tests (`r0_tests.out`): kite = 6ζ3; three IBP identities not used in the recursion hold for 20 index sets
including negative indices; O(N) averages reduce to the identity at N=3.
Shared with the author: the triangle rule and the G function, both textbook.

### 1.3 Validation not used as a target (`r1_validation.out`)
- QED two-loop photon self-energy: `p_μ p_ν Π^{μν} = 0` to the computed order; `T = 2/ε + 55/3 − 16ζ3 − 4L`, i.e.
  `4(55/12 − 4ζ3 − L)`, the standard MS-bar two-loop coefficient (from memory: Chetyrkin–Kühn–Steinhauser
  normalisation `20/9 − 4L/3 + (α/π)(55/12 − 4ζ3 − L)`). Convention: `e^{εγ_E} d^dk/(iπ^{d/2})` per loop, pure poles.
- QED two-loop fermion self-energy, Feynman gauge, subrenormalised: `Y^4: −1/(2ε²) − 3/(4ε) − 5/8 + L/2 + L²/2`;
  Dirac loop: `−1/ε − 7/2 + 2L`. Poles equal the paper's QED line (ChiralQEDv2.tex l. 1710–1712).

### 1.4 Targets (`r2_photon_bmhv.out`, `r3_fermion_vertex.out`)
Units `i e^4/(256π^4)` times charge factor, `L = ln(−p̄²)`.

Photon (direct, contracted with `p_μ p_ν` and `ḡ_{μν}`):

| piece | N (mine) | N (author) | T (mine) |
|---|---|---|---|
| genuine two-loop | 1/8 | 1/8 | 4/(3ε) + 275/24 − 8ζ3 − 8L/3 |
| singular fermion counterterms | −1/3 | −1/3 | 2/(3ε) + 13/9 − 2L/3 |
| finite counterterm (5+ξ)/6 | 2/3 | 2/3 | −4/(3ε) − 32/9 + 4L/3 |
| total | 11/24 | 11/24 | 2/(3ε) + 673/72 − 8ζ3 − 2L |

`T_NDR − T_BMHV = 1/(3ε) − 13/72`. All as claimed.

Fermion sector. I did **not** use the defect identity. The amputated vertex `V^μ(p,p)` was computed diagram by
diagram (photon on each of the three lines of rainbow and crossed, on the open line of the vacuum-polarisation
diagram, all one-loop counterterm diagrams: 3 vertex counterterms, kinetic counterterm on either side of the photon,
three photon counterterms) and `∂I/∂p̄_μ` subtracted:

| | x (mine, direct) | author (defect identity) |
|---|---|---|
| rainbow | −1/(6ε) + 1/12 + L/3, y=−2 | same |
| crossed | 1/ε + 3/2 − 2L, y=0 | same |
| all one-loop counterterm diagrams | −5/(3ε) − 46/9 + 5L/3, y=2 | same (sum of two rows) |
| **total Y^4** | **−5/(6ε) − 127/36**, y=0 | same |
| vacuum polarisation | −2/(9ε) − 28/27 + 4L/9, y=−4/9 | same |
| photon counterterms | 4/(9ε) + 29/27 − 4L/9, y=4/9 | same |
| **total Y² Tr Y²** | **2/(9ε) + 1/27**, y=0 | same |

Vertex and self-energy separately: `xV(Y^4) = −1/(2ε²) − 17/(12ε) − 145/72 − 3L/2 + L²/2`,
`s_B(Y^4) = −1/(2ε²) − 7/(12ε) + 109/72 − 3L/2 + L²/2`, `xV(Y²TrY²) = 1/(9ε) − 61/27 + L`,
`s_B(Y²TrY²) = −1/(9ε) − 62/27 + L`. These are the two rows of the paper's eq:FiniteWard3 individually
(`−109/72`, `62/27`, `−145/72`, `−61/27` with the paper's sign of the first row), so the defect identity (weak point 3
of the note) is confirmed by a calculation that does not use it.
`z_psi` inputs: `s_B − s_N − z1 s_N^{R(1)} = 1/(6ε) + 5/36` (Y^4), `s_B − s_N = 7/(18ε) − 59/108` (Y²TrY²), `z1 = 2`. Confirmed.

### 1.5 Is the comparison like for like? Paper equations (ChiralQEDv2.tex)
- Normalisation. eq:Sfct2L (l. 2305–2318): `S^2_fct = (ħ/16π²)² ∫d^4x e^4 { Tr(Y_R^4) (11/48) Ā_μ ∂̄² Ā^μ + 3e² Tr(Y_R^6)/8 (Ā²)² − Σ_j (Y_R^j)² (127/36 (Y_R^j)² − 1/27 Tr(Y_R²)) ψ̄_j i∂̸̄ P_R ψ_j }`. So the unit is `a² = (e²/16π²)²`; yes.
- Photon. Finite self-energy (l. 2379–2382): `(i e^4/256π^4)(Tr Y_R^4/3)[(673/23 − 6 log(−p̄²) − 24ζ(3))(p̄p̄ − p̄²ḡ) + (11/8) p̄p̄]`; contraction (l. 2385–2387): `(i e^4/256π^4)(Tr Y_R^4/6)(11/4) p̄² p̄^μ`. `N = 11/24`, and `c ∫Ā∂̄²Ā` has vertex `−2ic p̄² ḡ`, so `c = N/2 = 11/48`. The sign convention is fixed by the one-loop case, which I checked: `N^{(1)} = −1/3 ↔ −1/6` in eq:Sfct1L (l. 1548–1556). Like for like.
- Fermion. eq:DivWard3 (l. 2418–2427): `iY_R e^5/(256π^4 ε) γ̄^μ P_R (2Y²TrY²/9 − 5Y^4/6)`; eq:FiniteWard3 (l. 2430–2441): `… (Y²TrY²/27 − 127Y^4/36)`, defined as `−ieY ∂Γ_{ψψ̄}/∂p_μ + iΓ^μ_{ψψ̄A}`, which is the author's `X^μ`. A kinetic counterterm `c` shifts `x → x − c`, so `c = x`. One-loop check `x^{(1)} = 1 = (5+ξ)/6`. Like for like.
- Poles: eq:QGBSE (l. 1690–1697), fermion self-energy (l. 1706–1710), vertex (l. 1722–1731), eq:SsctevanTL (l. 1906–1914). Match.
- Finite parts use `d = 4 − 2ε` with pure-pole subtraction; the paper's `109/72`, `62/27`, `145/72`, `61/27` are reproduced with `e^{εγ_E}` per loop, which fixes the paper's convention as MS-bar.
- The paper obtains `S^2_fct` from breaking insertions (eq:BRSTtransfoSfct2, l. 2280–2296) and then verifies it with exactly the Green-function quantities above (Sec. "Tests of Ward Identities"). Track H repeats that verification. See Sec. 3.

## 2. Open points (Part B)

### 2.1 Sign of the `Y_i² Tr Y_R³` term: the paper is right — MAJOR
Paper (l. 1726–1730): `iΓ̃^{ji,μ}_{ψψ̄A}|²_div = (−i e^5/256π^4)[ (Y_R²)^{ij} Tr(Y_R³)/ε − (Y_R³)^{ij}Tr(Y_R²)/(9ε) + (Y_R^5)^{ij}(17/(12ε) + 1/(2ε²)) ] γ̄^μ P_R`, i.e. `x = −1/ε`. Track H: `x = +1/ε + 7/2 − 2L, y = 4/3`.

Cause. The vertex is `γ̄^μ P_R`, so in a fermion string the projector stands directly after a vertex matrix. In
`h4_gamma5odd_triangle.wl` the closed loop is `Tr[γ^ρ S γ^σ S γ^μ S · proj]` with the single projector after the last
*propagator*. Since `S P_R = P_L S`, this is the loop of a left-handed fermion; the open line (`gm.sl.gm.PR`) is
right-handed. For γ5-even quantities this is irrelevant, which is why nothing else is affected; the γ5-odd part
flips sign. `r4_triangle.out`:
- identity `tr[γSγSγS P_R] = tr[γP_L S γP_L S γP_L S]` verified numerically;
- `P_R` after each loop vertex: `x = −1/ε − 7/2 + 2L, y = −4/3`;
- author's placement: `x = +1/ε + 7/2 − 2L, y = +4/3` (reproduces `h4`);
- γ5-even part zero in both.

Independent argument. For a triangle regular at zero momentum of leg μ, differentiating the anomalous Ward identity
gives `Γ^{μρσ}(0;k,−k) = −(anomaly coefficient at μ) ε^{ρσαμ}k_α`, so the two-loop pole is proportional to the anomaly
carried by the zero-momentum vertex. Larin (hep-ph/9302240, eqs. for `Z^{ns}_{MS}` l. 141–142 and `Z^s_{MS}` l. 430–433):
`Z^s − Z^{ns} = +3 C_F n_f a²/ε`, so the singlet diagram is `−3 C_F n_f/ε = −6/ε` in abelian units with the whole
anomaly at the axial vertex. The chiral loop with `P_R` at the vertices has γ5-odd part `+½ Tr[… γ^μγ5 …]`, and the
Bose-symmetric BMHV triangle carries one third: `(−6)(+½)(⅓) = −1/ε`. The note's "the chiral loop is −½ of it" is the
same projector slip. Corrected statement: `V^μ ⊃ (ie^5/256π^4) Y_i² Tr Y_R³ [(−1/ε − 7/2 + 2L) γ̄^μ − (4/3) p̄^μ p̸̄/p̄²] P_R`.
The qualitative conclusion (divergent, non-local, needs `Tr Y_R³ = 0`) stands.

### 2.2 673/23 vs 673/24 — CONFIRMED misprint
Two independent codes give `T_BMHV = 2/(3ε) + 673/72 − 8ζ3 − 2L`, i.e. `(1/3)(673/24 − 6L − 24ζ3)`. The paper has no
internal cross-check of this constant (only the non-transverse `11/8` is used). 2303.09120 reprints `673/23` verbatim
(`mytexfile-stripped.tex` l. 8544); 2208.09006 and 2312.11291 do not quote it.

### 2.3 Pole convention — no effect on the compared coefficients
`r3_fermion_vertex.out`, last block: replacing the per-loop factor `e^{εγ_E}` by `e^{cε}` (MS vs MS-bar, i.e. a
rescaling of μ), by `Γ(1+ε)e^{εγ_E}`, or by `e^{−εγ_E}/Γ(1−ε)` leaves `x(Y^4) = −5/(6ε) − 127/36` and
`x(Y²TrY²) = 2/(9ε) + 1/27` unchanged. Reason: the total `x` has no logarithm although it has a pole (the `−2εL` of
the genuine diagrams cancels against the `−εL` of the counterterm diagrams), and the genuine two-loop part of `x` has
no `1/ε²`. The photon `N` pieces are finite term by term. What does change is `s_B`, `T` (constants, logs), not the
counterterms. Weak point 4 of the note can be dropped. A genuinely different scheme (non-minimal singular
counterterms, or finite counterterms inserted in `d`-dimensional form) would change them; that is a scheme choice, not
a γ_E convention.

### 2.4 Literature missed: 2312.11291 — MAJOR
`papers/2312.11291_Stockinger/src/main.tex`, App. "Two-Loop Results" (l. 1165–1215) gives the complete two-loop
renormalisation in `R_ξ` gauge and states (l. 1171–1178) that 2109.11042 has "a typo … in the quartic gauge boson term
of the finite symmetry-restoring counterterm action … a factor of −1/2 missing". Eq:Sfct_2-Loop:
`(5ξ+17)/48 · ½ Ā∂̄²Ā`, `−(3e^6 Tr Y^6/2)·(5+ξ)/6·(1/8)(Ā²)²`, `−((3ξ²+519ξ+4558)/1440 Y^4 − (471ξ²−92ξ+1221)/43200 Tr Y² Y²) ψ̄i∂̸̄P_Rψ`.
At ξ=1: `11/48`, `−3/16` (not `+3/8`), `127/36`, `1/27`. So the "fourth coefficient 3/8" of the note is a wrong target.
I checked the photon coefficient for general ξ (`r2_photon_bmhv.out`): genuine `(1−ξ)` part `N = −47/144`, total
`N(ξ) = (17+5ξ)/48`, pole `2(2+ξ)/(9ε)`; both agree with 2312.11291.

## 3. Interpretation (Part C)

### 3.1 Is item 3 a tautology?
The matched coefficients: yes. With `N_NDR = 0` and `X_NDR = 0` identically, "[NDR − BMHV]_non-inv" is the BMHV Ward
violation, which is what the paper computes in its own test section; anticommuting γ5 plays no role in `11/48`,
`−127/36`, `1/27`. The note says this in one sentence at the end of Sec. 5; the summary and the status table say the
opposite. What is not tautological:

(a) Locality of the invariant remainder. Demonstrated for the photon (`T_NDR − T_BMHV` has no `L`, no ζ3) and for the
fermion two-point function after composition. The composition `1 + s_B^R = (1+z_psi)(1+s_N^R)` is the legitimate one:
two renormalisations of the same theory are related by `Γ_B(e,ξ) = z-rescaled Γ_N(e',ξ')`, and `e' = e`, `ξ' = ξ` at
O(a) because the renormalised one-loop photon self-energies coincide (`10/9 − 2L/3` in both; checked). So the
cross term is `z1 · s_N^{R(1)}` and nothing else. Scope actually shown: `AA`, `ψψ̄`, and `ψψ̄A` at zero photon momentum
only; ξ=1; the vertex at `q ≠ 0` and the four-photon function were not examined.

(b) An independent literature test of the composition, which the note does not have (`r5_xi_oneloop.out`). For general
ξ, `s_B^{(1)} = ξ/ε + (1+5ξ)/3 − ξL`, `s_N^{(1)} = ξ/ε + ξ − ξL`, so `z1(ξ) = (7+5ξ)/6`. If `Γ_B = (1+z)Γ_N` then
`γ_B − γ_N = ½(β_e e∂_e + β_ξ ∂_ξ) z = (2/3)(z1 − ξ z1') a² Y² Tr Y² = (7/9) a² Y² Tr Y²`. 2208.09006 eq:2loopRGE
(`2loop_RGE.tex` l. 2580–2590) gives `γ_ψ^{(2)} = −a²(2/9 Tr Y² Y² + 3/2 Y^4)` in renormalised BMHV, NDR gives
`−a²(Tr Y² Y² + 3/2 Y^4)` (twice the simple poles of the paper's QED line, chiral loop = ½): difference exactly `7/9`,
none in `Y^4`. That paper (l. 2652) notes that γ_ψ "differs slightly in one of its specific structures" from the
NDR literature and "one may speculate about the validity of that latter treatment". The difference is the finite field
renormalisation `z1`; this is the best single piece of evidence for item 3 and it is not circular.

(c) Is "NDR" well defined here? Yes at this order for these functions: open lines are unambiguous; closed loops have
2 or 4 vertices and their γ5-odd trace integrates to zero for any reading point (fewer than four independent vectors);
the only odd trace is the triangle in the vertex, removed by `Tr Y³ = 0` in both schemes. "NDR" is then literally
QED with a spectator projector and ½ per loop, which is why its Ward identity is trivial.

(d) Gauge dependence — MAJOR for the recipe. `T_BMHV(ξ) = 2(2+ξ)/(9ε) + (4205 − 167ξ)/432 − 8ζ3 − 2L` (mine, single
code for the ξ-dependent constant), `T_NDR` is ξ-independent, so the renormalised transverse shift is
`(199 − 61ξ)/216` (= 23/36 at ξ=1), and `z1 = (7+5ξ)/6`. With the paper's minimal choice of finite counterterms the
BMHV coupling is a gauge-dependent function of the NDR MS-bar coupling at O(a²). Harmless in principle (add a finite
invariant counterterm), but "23/36" and "2aY²" are not scheme constants.

What has been shown about anticommuting γ5 at two loops: for the abelian right-handed model with `Tr Y³ = 0`, in
Feynman gauge, the MS-bar two-point functions and the `q=0` vertex computed with anticommuting γ5 equal the
renormalised BMHV ones of 2109.11042 up to `ψ_R → (1+z_psi)^{1/2}ψ_R`,
`z_psi = 2aY² − a²(61/18 Y^4 + 55/108 Y² Tr Y²)`, and a transverse photon shift `23/36 a² Tr Y^4` (a finite redefinition
of `e`). Practical recipe: compute in NDR/MS-bar; the result is already a symmetric renormalisation; convert to the
BMHV scheme of the paper, if wanted, with these `z`. For physical quantities expressed through a physical coupling
the conversion is irrelevant.

Is the recipe in the literature? The principle is old: Jegerlehner hep-th/0005255 (in `papers/`; anticommuting γ5 plus
four-dimensional treatment of odd traces); equivalence of renormalisations up to finite reparametrisation is quoted in
2303.09120 (l. 4833–4837, Hepp/Speer); 2406.17013 (in `papers/`) at one loop. From memory, not in `papers/`: Trueman
(1995, spurious anomalies, HV vs NDR on open lines), Buras–Weisz (1990, NDR↔HV conversion of two-loop anomalous
dimensions by one-loop finite terms, the same composition structure), Bos (1987) and Schubert (1989). The "Rome"
approach is the lattice analogue of tuning non-invariant counterterms, not of this conversion. I did not find the
explicit two-loop `z_psi`, the photon shift, or the explanation of the 2208.09006 γ_ψ difference in `papers/`; no web
search was done, so novelty is unverified.

### 3.2 Is the item-2 failure real?
The numbers are confirmed: `x^{(1)} = 1 + ε(2 − L)`; finite counterterm insertion `−1/ε − 13/3 + L`; individual
`μ²` diagrams as in the table; breaking pole `−5/(6ε) Y^4 + 2/(9ε) Y² Tr Y²`. The exact statement "Ward violation = sum
of single `q̂²` insertions on open lines" is confirmed indirectly, since my vertex-minus-derivative reproduces each
defect row.

The conclusion is stronger than the evidence. What fails is the literal one-loop rule applied to unsubtracted
two-loop diagrams. Poles, logs and O(ε)×(1/ε) terms in individual `μ²` diagrams are the generic signature of
subdivergences and say nothing about whether a subtracted rule exists. In two-loop rational-term technology (from
memory, not in `papers/`: Pozzorini–Zhang–Zoller 2020; Lang–Pozzorini–Zhang–Zoller 2020) the two-loop rational
counterterm is local, is defined only after subtraction of one-loop subdivergences including one-loop rational
counterterm insertions, depends on the subtraction scheme, and carries `1/ε` poles. The note's "divergent
non-evanescent breaking" is that structure. A version "heavy-mode constant of the subrenormalised amplitude, with
subdivergences subtracted in a four-dimensional scheme" is not excluded by anything computed here; the note tested no
candidate. The honest status is the last line of its own table: "not formulated, not tested".

## 4. Verdict (Part D)

**Item 3: numbers CONFIRMED; headline TAUTOLOGICAL; scope OVERSTATED; one sign WRONG.**
Strongest true statement: in the abelian right-handed model with `Tr Y³ = 0`, ξ=1, the two-loop `AA`, `ψψ̄` and
`q=0` `ψψ̄A` functions with anticommuting γ5 (MS-bar) and in renormalised BMHV differ by a local gauge-invariant finite
renormalisation (`z_psi` above; photon shift 23/36), verified by two independent codes; the one-loop part
`z1(ξ) = (7+5ξ)/6` reproduces the γ_ψ difference of 2208.09006 (7/9). The first γ5-odd entry is the `Y²Tr Y³` vertex
term, `−1/ε − 7/2 + 2L` and `−4/3`, with the paper's sign.

**Item 2: numbers CONFIRMED; conclusion OVERSTATED.**
Strongest true statement: the integrand identity survives; the one-loop evaluation rule does not apply diagram by
diagram at two loops because of subdivergences; whether an R-subtracted mode rule exists is open.

Required changes to the note: correct the sign and the Larin argument in Sec. 6 and fix `h4` (projector after each
vertex); replace the target `3/8` by `−3/16` and cite 2312.11291; state in the summary that the three coefficients
are the paper's Ward test; give `z1(ξ)` and mark `23/36`, `z_psi` as ξ=1; drop weak point 4; soften item 2.

Worth doing next, in order of value per effort:
1. Fermion sector at general ξ against 2312.11291 (`(3ξ²+519ξ+4558)/1440`, `(471ξ²−92ξ+1221)/43200`): cheap, and the
   only remaining check with targets not fitted at ξ=1. Photon sector already done here.
2. Write up the γ_ψ explanation (7/9) and check by web search whether it is known.
3. Four-photon coefficient `−3/16`: moderate (zero-momentum two-loop four-point function); low information.
4. Non-abelian comparison with 2504.06080: only if a conversion table NDR↔BMHV is the goal; that is where genuine
   γ5-odd traces and the reading-point question enter, which the abelian test cannot probe.

## 5. Things not checked by the referee
`p̂ ≠ 0` evanescent poles; two-loop `z_psi` at ξ ≠ 1; vertex at `q ≠ 0`; `AAA` (`Tr Y^5`) and `AAAA`; the ξ-dependent
constant `(4205 − 167ξ)/432` rests on my code alone; literature beyond `papers/`.

## 6. Minor
- `run_all.sh` takes 37 s, not three minutes.
- `h1`: the line "QED CT cancellation" prints an unsimplified expression proportional to `(mp2 + P²)`, zero only after `mp2 → −P²`; print the substituted value.
- Sec. 3 table: "`55/48 − ζ3` from memory" is correct.
- The NDR photon-counterterm insertion in the fermion self-energy vanishes identically (transverse insertion = Landau-gauge structure); worth a remark since `s_N(Y²TrY²)` then has no counterterm contribution.
- Sec. 4: "poles differ (2/3 against 1)" is ξ=1; in general `2(2+ξ)/9`.
- eq:FiniteWard3 of the paper omits the `L²/2` present in both rows; the note should say that its `s_B` contains it.

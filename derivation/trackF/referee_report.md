# Referee report on Track F ("the radial test")

Referee code: `calc/refFF/` (`r1_spectrum.py`, `r2_surface_terms.py`, `r3_tower_sums.py`, each with `.out`).
The author's seven scripts were rerun in a scratch copy (not in `calc/trackF/`): all exit 0 and the
seven `.out` files are reproduced byte for byte.

Labels: FATAL / MAJOR / MINOR / CONFIRMED. "From memory" marks literature not in `papers/`.

## Verdict in one paragraph

No numerical or algebraic error was found; claims 1, 2 and 4 stand. Claim 3 ("a local overlap-like
R is dead") is correct as a statement about R, but it is the answer to the wrong question, and the
note's own Sec. 4.2 item 1 already contains the useful result without computing it. I computed it
(Part 2): with the whole tower charged, the one-loop photon two-point function is exactly
transverse, has a simple pole at n = 0, the logarithm of one Weyl fermion, and **no finite
non-transverse remainder**; the four-photon local term is also absent. So the gauge-sector
(pure fermion-loop) BMHV counterterms are removed at one loop. The price is that this is not a
new regulator and not a complete one: at n = -1 it is literally an infinite Pauli-Villars tower
with alternating statistics, for general n it is analytic (zeta-type) proper-time regularization
of |det| = (Dirac det)^(1/2), and it does nothing for any diagram with an internal gauge-boson
line, where the BMHV fermionic counterterm (5+xi)/6 lives.

---

## Part 1. The four claims

### C1 CONFIRMED. Integer-n spectrum, zero mode, equivalence with the gamma-matrix hedgehog (n = 1, 2)
`r1_spectrum.py` part A uses a different discretization from the author (sinc-DVR grid, square
matrices, no oscillator basis, no supersymmetry input).
The second-order operators T^dag T and T T^dag are written out by hand, once from the form algebra
and once from the gamma-matrix algebra, and diagonalized.
- n = 1, harmonic: R = 0, 2, 4, ...; L = 2, 4, 6, ...; each level once. Anharmonic
  (lambda = 0.15): zero mode, then 2.341939, 5.257173, 8.593112 in both R and L (author: 2.3419).
- n = 2, harmonic: multiplicities at m^2 = 0, 2, 4, 6 are R (1, 2, 4, 6), L (0, 2, 4, 6), levels
  integer to 1e-6. Anharmonic: zero mode 3e-12, gap 2.44170 (author: 2.4417), R minus the zero
  mode equals L.
- Forms vs gamma-matrix hedgehog sigma.d + phi (x1 + i s sigma3 x2): spectra agree to 1e-11 for
  s = -1 and are R <-> L exchanged for s = +1, the author's orientation table for n = 2. For n = 2
  this is also a three-line identity (first-order terms cancel because sigma^a M = M^dag sigma^a;
  see the header of `r1_spectrum.py`), so the "unitarily the hedgehog" statement is proven there,
  not only observed.
- Methodological note in the author's favour: my first attempt used square first-order matrices
  and produced an opposite-chirality "zero mode". That is an artefact (spec T^dag T = spec T T^dag
  for any square matrix); the author's rectangular truncation is the correct way to do the
  first-order problem.
I did not brute-force n = 3, 4.

### C2 CONFIRMED. Degeneracy polynomials and heat-kernel identity for all real n
`r1` part B: g_k(n) = sum_{a+b=k} C(n+a-1,a) C(n,b) (dimension of Sym^a x Lambda^b, polynomial in
n) equals the Taylor coefficient of coth^n symbolically in n for k < 8; g_1 = 2n, g_2 = 2n^2,
g_3 = (4n^3+2n)/3; the R part (b even) is exactly half for every k >= 1, so Z_R - Z_L = 1 as a
polynomial identity. Numerically sum_k g_k q^k = coth^n to 1e-10 at n = -0.3, -1, -1.7, -2, 0.37.
Part C: the O(n)-sector sum for 0-forms, sum_l h_l(n) q^l/(1-q^2) = (1-q)^(-n), holds as a
polynomial identity in n through q^9, so the sector definition and the product definition of the
continuation agree, including n < 0. The "weight exactly 1" of the zero mode is h_0 = 1 and the
n-independence of f' + W'f = 0; it is true by construction, not a result.

### C3 MINOR. What the scripts test and what they restate
- Tests: f1 (brute force vs generating function, forms vs gamma matrices), f2, f3(a,d,e), f4, f5, f7.
- Restates: f3(b) "zero mode for real n" (the l = 0 equation contains no n); f6 item 2 for k = 3
  (four integer points fix a cubic, there is no spare point; the comparison with the Taylor
  coefficient is still a test, but polynomial degree k is assumed, not shown).
- f6 item 3 checks a formula for one integral. It is not evidence of regulation (see M2).

### C4 MINOR. Negative n: the weights alternate; level sums are conditionally convergent or divergent
`r1` part B: for n < 0, g_k ~ (-1)^k k^(-n-1) 2^(-n)/Gamma(-n) (checked at k = 20000 for
n = -0.5, -1.5). The note says only "for n < 0 the odd levels have negative weight". Consequences
the note does not draw: (i) for -1 < n < 0 any sum over levels of a 4D loop is conditionally
convergent; for n < -1 the weights grow and the sum exists only as an Abel sum (equivalently,
under the proper-time integral). (ii) n = -1 is exactly g_k = 2(-1)^k: Dirac fermions of mass^2
2 omega k with alternating sign, i.e. Pauli-Villars statistics. See M3.

### C5 MINOR (author's weak point 1). Non-commuting sector sum and n -> 0
coth^n(omega t) -> 1 pointwise but not uniformly at t -> 0; that non-uniformity is the regulator
and is harmless. The dangerous version is different and is not in the note: with any auxiliary 4D
cutoff L, the limits L -> infinity and n -> 0 do not commute (`r3` section 2: the non-transverse
term is -(1/3)(L^2/omega)^n Gamma(2-n)(1+n), which is 0 for L -> infinity at n < 0 and -1/3 for
n -> 0 at fixed L). The construction is defined only with the 4D integral done exactly at n < 0
first. "The n -> 0 limit is a Weyl fermion" is true for the spectrum and false for loops if the
order is reversed: the bare Weyl loop is what one gets, with its non-invariant surface terms.

### C6 MINOR (author's weak point 3). BMHV or Kahler-Dirac?
At n = 1 the fibre is {f, g ds}: with the two 4D chiralities this is 4 components, one 5D Dirac
spinor, and T_+ = d/ds + W'(s) acts on one function. `r1` finds R levels 0,2,4,... and L levels
2,4,... each with multiplicity 1: exactly one Kaplan wall fermion (g_k = 2 = one Dirac per level),
not two. At n = 2 it is 8 components, one 6D Dirac spinor. For n >= 3 the internal space is
2^(n-1) per chirality against 2^floor(n/2) for an irreducible spinor: 2^(n-1-floor(n/2)) =
1,1,2,2,4,4,8,8 flavours for n = 1..8, tied together by the flavour-space hedgehog. So it is the
BMHV Clifford structure times a growing flavour space, i.e. the chiral half of a transverse
Kahler-Dirac field. Calling it BMHV is fair at n = 1, 2 and a choice beyond. Consequences: none
for species counting of light modes (one zero mode for every n; the flavour multiplicity sits
entirely in weights that are O(n)); the fibre normalization changes finite parts only by
(1 + O(n)) x pole, a scheme change. The real difference from BMHV is elsewhere: in BMHV the
opposite-chirality partner is sterile and the evanescent kinetic term breaks the gauge symmetry;
here it may be charged because the defect removes its zero mode. That is the point of Part 2.

### C7 CONFIRMED. Claim 2 (scalar bubble)
Pi T_+ Pi = T_+^dagger is a two-line proof and is right. `r1` part D (n = 2, m = r^2 - 4, DVR):
lowest masses 0.2640, 0.7862, 1.2949 (author: the same), no zero mode, R and L spectra identical.
The continued statement (constant mass at n -> 0) rests on f3(e), reproduced; not recomputed
independently.

### C8 CONFIRMED with a caveat. Claim 4 (endpoint sampling)
For the harmonic hedgehog the 0-form trace is (1-q)^(-n) -> 1 (r1 part C); the anharmonic numbers
of f3(d) are reproduced. "Never a two-sided wall" follows. Caveat as in C5: it is a statement
about traces at fixed t > 0. The non-confining case remains the author's conjecture.

### M1 MAJOR. Claim 3 is right about R and wrong about what matters
Everything in "R is dead" is correct: the zero-mode field has R = 0, Z_R - Z_L = 1, no partner.
But the project goal is a regulator without finite symmetry-restoring counterterms, not an R.
Sec. 4.2 item 1 states that the massive factors are "real and gauge invariant mode by mode" and
that for an anomaly-free representation the construction is "a DR-like vector regulator of the
real part", then stops ("I did not find or look for this in the literature") and files the whole
thing under "dead". The verdict section should have been split: R dead; modulus regulator alive at
one loop. Part 2 below does the calculation.

### M2 MAJOR (author's weak point 5). One model integral is not evidence of regulation, and the stated convergence range is wrong for the full amplitude
I(n) converges for n < 0, but I(n) is only the transverse (logarithmic) form factor. The
quadratically divergent piece of the same diagram needs n < -1, and the vacuum energy n < -2
(UV dimension 4 + 2n must be below 2, resp. 0). Numbers in Part 2: for -1 < n < 0 the photon-mass
term diverges like L^(2+2n) with a 4D cutoff and vanishes only by analytic continuation from
n < -1. This is the same situation as dimensional regularization between d = 2 and d = 4, so it
is acceptable, but "converges for n < 0" in Sec. 3.3 is true only of the model integral.

### M3 MAJOR. Novelty and attribution
The note says of the 4D-gauge-field construction "at n = 1 this is the known difficulty of the
infinite wall" and marks Narayanan-Neuberger and Frolov-Slavnov as from memory. The source is in
`papers/`: hep-lat/9307006 (introduction) states that "an application of this approach that works
to all orders in perturbation theory is achieved by using an infinite number of Pauli-Villars
fields with heavy masses and alternating statistics" [their refs. to Narayanan-Neuberger and
Frolov-Slavnov], and that with the gauge fields "kept strictly four dimensional and copied to all
slices in the fifth dimension ... the extra fermion fields then look like regulators". For the
object they derive from the infinite wall (the overlap of two vacua) they say that its absolute
value "provides a gauge invariant regularized formula for the real part of the chiral action"
while "the phase of the overlap is left undetermined". That is
Sec. 4.2 item 1 of the note, in 1993. At n = -1 the present tower is exactly such a tower
(g_k = 2(-1)^k). What is new here is only the interpolation in n, which turns the tower into an
analytic regulator with a pole. Kaplan's remark in hep-lat/9206013 that "zeta function
regularization fails because the chiral Dirac operator does not provide an eigenvalue problem" is
the other half: the tower supplies zeta-type regularization of the modulus only.

### M4 MINOR. Other points
- Sec. 3.3 "UV dimension 4 + 2n": confirmed from coth^n ~ (omega t)^(-n).
- "No continuable antidefect" (weak point 4): I did not find an epsilon-free index -1 defect; I
  did not try hard, because Part 2 does not need one.
- Eq. (g) for the local propagator was only rerun (f4), not rederived.

No FATAL finding in Part 1.

---

## Part 2. Is this a counterterm-free regulator? One-loop calculation

### Setup
Abelian chiral model of 2109.11042: right-handed fermion, charge Y. Gauge field 4D, independent of
the transverse coordinates, coupled with the same charge to all form components. The vertex is
gamma^mu x 1 on the transverse space, so it is diagonal in the level index. Level k >= 1: R (even
forms) and L (odd forms) components of 4D mass m_k = sqrt(2 omega k), both charged: g_k(n)/2
Dirac fermions with vector coupling. Zero mode: one Weyl fermion; the gamma5-even part of its loop
is half a massless Dirac loop at the level of the 4D integrand. Hence, for the gamma5-even part,

    Gamma_even[A] = -(1/4) int_0^inf dt/t  coth^n(omega t)  Tr_{4D Dirac} exp(t Dslash^2)      (*)

i.e. the ordinary Dirac proper-time effective action, halved, with regulator function
coth^n(omega t) = sum_k g_k e^{-2 omega k t}. (*) is a gauge-invariant functional of A for any 4D
gauge group and to all orders in A; it converges for n < -2.

### Two-point function (units e^2 Y^2/16 pi^2, Euclidean, per Weyl-equivalent)
After Feynman parametrization, with Delta_k = x(1-x)p^2 + 2 omega k, the coefficient of
delta^{mu nu} that is not of the form (p^2 delta - p p) is, summed over the tower,

    int dt e^{-t M^2} [ C/t^2 + (M^2 C - C')/t ] = - int dt d/dt [ e^{-t M^2} C(t)/t ],   C = coth^n(omega t),

a total derivative whose boundary term at t -> 0 is omega^(-n) t^(-n-1): zero for n < -1, hence
zero identically in n by continuation. The transverse part is

    Pi(p^2) = (e^2 Y^2/24 pi^2) [ 1/n + gamma_E + ln(p^2/omega) - 5/3 + O(n) ].

Numerical checks (`r3_tower_sums.out`):

| check | result |
|---|---|
| sum of weights (Abel) | 0 for every n < 0 |
| sum of weights x mass^2 (Abel) | 0 for n < -1; -omega (finite photon mass) at n = -1; divergent for -1 < n < 0 |
| explicit sum over 6e6 levels vs proper-time formula, n = -0.5, sharp 4D cutoff on unshifted momentum, L^2/omega = 10..1e4 | agree to 1e-5 or better (photon-mass term and non-transverse p^2 term) |
| non-transverse p^2 delta term, bare Weyl loop, sharp cutoff (`r2`) | -1/3 (the BMHV number, Track C: -(1/3) pbar^2 gbar) |
| same with the tower, n = -0.5 | -2.2e-2, -2.2e-3, -2.2e-4 at L^2/omega = 1e2, 1e4, 1e6: -> 0 as (L^2/omega)^n |
| same, n = -1.5, -2.5 | +5.5e-10, +5.8e-15 at L^2/omega = 1e6 |
| photon-mass term / omega, L^2/omega = 1e2, 1e4, 1e6 | n = -0.5: 8.9, 89, 886 (grows); n = -1: 1.000 (finite, non-zero); n = -1.5: 0.13, 0.013, 0.0013 |
| -6J - 1/n vs gamma_E + ln(p^2/omega) - 5/3 at n = -0.01 | p^2/omega = 0.3: -2.2917 vs -2.2934; 1: -1.0893 vs -1.0895; 5: 0.512 vs 0.520; 40: 2.557 vs 2.599 (differences are O(n)) |
| coefficient of ln p^2 (n = -0.005) | 0.998 in units where one Weyl = 1, one Dirac = 2 |
| pole structure | analytic for Re n < 0, simple pole at n = 0, residue that of one Weyl fermion |

So: transverse for n != 0, yes. Finite non-transverse remainder at n -> 0, none (BMHV: -1/3).
Pole: single 1/n. Logarithm: one Weyl fermion. Convergence: the level sum at fixed 4D momentum is
absolutely convergent for the transverse part, conditionally convergent for the trace part at
-1 < n < 0, Abel-summable only for n < -1; the full tensor is finite for n < -1 and defined by
continuation for -1 < n < 0.

### Four-photon local term
For a constant field the per-level sharp-cutoff coefficient of (a^2)^2 in
int d^4l/pi^2 ln((l+a)^2+m^2) is c4 = -(1/12) L^4 (L^2+3m^2)/(L^2+m^2)^3 (`r2`). A Dirac fermion
has ln det = 2 int ln, so the bare Weyl-equivalent loop has -1/12 in units e^4 Y^4/16 pi^2: the
magnitude of the BMHV quartic counterterm e^4 Y^4/12 (signs not matched across conventions; I do
not claim the sharp cutoff and BMHV are the same scheme, only that both bare numbers are the
surface term of the massless 4D loop). Since c4 = c2/8 the tower sum is the same function:
-5.5e-3, -5.5e-4, -5.5e-5 at L^2/omega = 1e2, 1e4, 1e6 for n = -0.5, against -1/12 for the bare
Weyl loop. It vanishes as (L^2/omega)^n. More generally (*) is invariant under a constant shift of
A once it converges, so no local non-invariant term of any order in A exists. The gamma5-odd
four-photon amplitude vanishes by charge conjugation.

### Plain answer
**Does the construction remove the gauge-sector BMHV counterterms at one loop? Yes** for the two
pure fermion-loop ones (photon two-point -e^2Y^2/6, quartic e^4Y^4/12), and for every other
gamma5-even one-loop function of external gauge fields, abelian or not.
**Does it remove the BMHV counterterms? No.** The third benchmark family, the fermionic
(5+xi)/6, is untouched: see cost 1.

### What it costs
1. **No regulation of anything with an internal gauge-boson line.** The vertex is diagonal in the
   level index, so in the one-loop fermion self-energy and vertex the internal fermion is the zero
   mode itself; the tower does not appear and the diagram is the unregulated 4D one. A second
   regulator is required. If it is dimensional regularization, the Weyl zero mode must be continued
   to d dimensions and the BMHV evanescent kinetic term comes back on open lines; I expect it also
   to bring back the -1/3 in the photon function, because the tower fermions are vector-like and
   cannot cancel the non-invariant (epsilon x 1/epsilon) piece of the zero-mode loop. This is an
   argument, not a calculation. The combination that works on paper is the tower plus 4D
   higher-covariant-derivative regularization of the gauge field, which is the Frolov-Slavnov
   scheme (from memory), with its known practical cost.
2. **Not new at one loop.** The gamma5-even part of a chiral fermion loop equals half the
   vector-like loop in any invariant scheme; (*) says exactly that. The tower earns its keep only
   as a Lagrangian realization of the square root beyond one loop, which is where it is untested.
3. **The gamma5-odd part is bare.** Finite for anomaly-free content but only conditionally
   convergent; it needs a routing/symmetrization prescription. The note says so. Continuing in n
   adds nothing here (Z_R - Z_L = 1).
4. **omega.** At O(n^0) at one loop it enters only as ln(omega): it is the renormalization scale.
   At O(n) the remainder is a non-polynomial function of p^2/omega (`r3`: (diff)/n = -0.17,
   -0.013, +0.77, +4.2 at p^2/omega = 0.3, 1, 5, 40), with thresholds of the tower. Against 1/n
   subdivergences this is harmless only if counterterms in the regulated theory are local, which
   has not been examined (the defect breaks transverse translations; the profile can renormalize).
5. **Level sums.** Alternating, conditionally convergent or Abel-summed; the only practical form
   is the proper-time weight coth^n(omega t), which is not a standard loop-integral technology
   and does not commute with an auxiliary 4D cutoff (C5).
6. **Range.** Honest regulation needs n < -1 (n < -2 for the vacuum energy); -1 < n < 0 is
   reached by continuation.

### What it is, compared with the literature
- Pauli-Villars / Frolov-Slavnov / Narayanan-Neuberger infinite tower: identical in mechanism,
  and identical in content at n = -1 except for the mass law (m_k^2 proportional to k here;
  the second Pauli-Villars condition then fails at n = -1 and holds only for n < -1). Source:
  hep-lat/9307006 introduction, quoted in M3. The specific Frolov-Slavnov mass law and the
  higher-derivative completion are from memory.
- Kaplan's infinite wall with 4D gauge fields: this is that object for a harmonic profile
  (hep-lat/9206013 for the wall; hep-lat/9307006 for the four-dimensional gauge field and the
  "regulator" reading; hep-lat/9303005 mentions the "infinite number of heavy flavours" in the
  same setting).
- Zeta-type regularization: as n -> 0, coth^n(omega t) = (omega t)^(-n) (1 + O(n t^2)), so (*) is
  analytic proper-time regularization of half the Dirac determinant with mu^2 = omega.
- It is not the overlap and not the Kaplan-Sen boundary construction (2312.04012, 2412.02024):
  there the phase is fixed by a bulk with gauge fields extended into it; here the gauge field is
  4D and the phase is bare.

### Is there a lead?
A narrow one. The 4D-gauge-field version is a closed case: correct, old, incomplete. The only
version that could be a single self-contained regulator is the one the author lists as "Open":
let the gauge field live in the 4 + n dimensions too (vector-like, exactly gauge-invariant bulk,
gauge loops dimensionally regulated by the same n). The decisive and affordable test is one loop:
the zero-mode self-energy and vertex with a (4+n)-dimensional photon, sum over intermediate levels
with the form factors of e^{i q.x}, and the question whether the Ward identity holds at n -> 0
with no (5+xi)/6-type remainder. If it fails, the idea is finished. If it holds, the next
obstacles are the transverse gauge components (weight n), locality of counterterms on a defect,
and the bare phase. I would fund that single calculation, not a full track.

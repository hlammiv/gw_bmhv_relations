"""Referee F, script 4: Track B tower recipe, gauge-sector constants recomputed a different way.  Run: python3 f4_tower.py
Mode of mass m (Euclidean):  D_m[A] = i kslash + m + i aslash P_R,  a = e Y A,  one chirality charged, mass mixes R and L.
(1) Constant A, exact:  det_4x4 D_m = m^4 + 2 m^2 k.(k+a) + k^2 (k+a)^2  (checked against explicit matrices);
    after k -> k - a/2:  (k^2 + m^2 + a^2/4)^2 - m^2 a^2 - (k.a)^2.     W(a) = -int d^4k/(2pi)^4 ln det.
    a^4 coefficient -> quartic constant; compare with -(1/12)(a^2)^2/(16 pi^2)  [Delta_4 of Track B].
(2) Exceptional momenta: that constant is m-independent for all m > 0, so 'g(0+) - g(inf)' is 0 at p = 0;
    with an IR scale mu (stand-in for p != 0) g(0+) = 0 and g(inf) = const.
(3) Two-point: m^0 coefficient of m^2 B0, by numerical large-m fit of the regulated 4D integral (cutoff and PV).
(4) Regulator tied to the mass (author's counterexample).
(5) Fermionic term: constants 1/2, 1/3 need the PHOTON mass; with a massless photon (a genuine 'tower of fermions')
    the same expressions give 1 and 1, i.e. (3+xi)/2 instead of (5+xi)/6.
(6) The constants are the standard mu^2-integrals of the FDF / rational-term literature.
"""
import sympy as sp, numpy as np, mpmath as mp
# ---- (1)
rng = np.random.default_rng(1)
sig = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.diag([1., -1.]).astype(complex), 1j*np.eye(2)]  # sigma_mu = (sigma_i, i)
sigb = [s.conj().T for s in sig]
gam = [np.block([[np.zeros((2, 2)), s], [sb, np.zeros((2, 2))]]) for s, sb in zip(sig, sigb)]
assert all(np.allclose(gam[i]@gam[j] + gam[j]@gam[i], 2*np.eye(4)*(i == j)) for i in range(4) for j in range(4))
g5 = gam[0]@gam[1]@gam[2]@gam[3]; PR = (np.eye(4) + g5)/2
k = rng.normal(size=4); a = rng.normal(size=4); m = 0.83
sl = lambda v: sum(v[i]*gam[i] for i in range(4))
detnum = np.linalg.det(1j*sl(k) + m*np.eye(4) + 1j*sl(a)@PR)
detcl = m**4 + 2*m**2*k@(k + a) + (k@k)*((k + a)@(k + a))
print(f"(1) det D_m, explicit 4x4 vs closed form: {abs(detnum - detcl):.1e};  vector coupling gives (m^2+(k+a)^2)^2: {abs(np.linalg.det(1j*sl(k+a) + m*np.eye(4)) - (m**2 + (k+a)@(k+a))**2):.1e}")
assert abs(detnum - detcl) < 1e-10
r, M, c, mu, al = sp.symbols('r m c mu al', positive=True)       # al = |a|, c = cos(angle(k,a))
def avg4(e):      # 4D angular average of a polynomial in c: <c^2> = 1/4, <c^4> = 1/8, odd powers 0
    num, den = sp.fraction(sp.together(e)); assert c not in den.free_symbols
    pc = sp.Poly(sp.expand(num), c); tab = {0: 1, 1: 0, 2: sp.Rational(1, 4), 3: 0, 4: sp.Rational(1, 8)}
    return sp.simplify(sum(co*tab[mon[0]] for mon, co in pc.terms())/den)
def quartic(sh, ir=0):
    """a^4 coefficients (units (a^2)^2/16pi^2) of W_chiral and W_vector = -int ln det, 4D symmetric integration.
    sh = 0: integrand = sum of Feynman diagrams at zero momentum;  sh = 1/2: after the field-dependent shift k -> k - a/2.
    ir: IR mass^2 added to k^2, (k+a)^2 and k.(k+a) (stand-in for non-exceptional external momenta)."""
    kk = r**2 - 2*sh*r*al*c + sh**2*al**2 + ir; kpa2 = r**2 + 2*(1 - sh)*r*al*c + (1 - sh)**2*al**2 + ir
    kdot = (kk + kpa2 - al**2)/2
    out = []
    for Lg in (sp.log(M**4 + 2*M**2*kdot + kk*kpa2), 2*sp.log(M**2 + kpa2)):
        f = avg4(sp.diff(Lg, al, 4).subs(al, 0)/24)
        out.append(sp.simplify(-2*sp.integrate(sp.simplify(f*r**3), (r, 0, sp.oo))))
    return out
Wc, Wv = quartic(0)
print(f"    diagram routing, fixed m:  chiral loop {Wc},  vector loop {Wv},  Delta_4 = chiral - vector/2 = {sp.simplify(Wc - Wv/2)}   [Track B: -1/12]")
assert sp.simplify(Wc - Wv/2) == -sp.Rational(1, 12)
Wc2, Wv2 = quartic(sp.Rational(1, 2))
print(f"    after k -> k - a/2:        chiral loop {Wc2},  vector loop {Wv2},  difference = {sp.simplify(Wc2 - Wv2/2)}  (the split is only conditionally convergent)")
print("    Note: with 4D symmetric integration the VECTOR loop has the non-invariant quartic constant 1/6 and the CHIRAL loop has 0,")
print("    at every m > 0.  'chiral = QED/2 + Delta' attributes -1/12 to Delta only because QED/2 is declared invariant (true in d dim).")
# ---- (2)
gc, gv = quartic(0, mu**2)
gd = sp.simplify(gc - gv/2)
print(f"(2) with IR scale mu:  Delta_4(m) = {sp.factor(gd)};  m->0: {sp.limit(gd, M, 0)},  m->inf: {sp.limit(gd, M, sp.oo)}")
print(f"    full chiral loop g_c(m) = {sp.factor(gc)};  m->0: {sp.limit(gc, M, 0)},  m->inf: {sp.limit(gc, M, sp.oo)}   => g(0+) - g(inf) = {sp.limit(gc, M, 0) - sp.limit(gc, M, sp.oo)}")
print("    Applied to the whole chiral loop, the heavy mode DECOUPLES (m^0 coefficient 0) and the +1/12 is the m -> 0 surface term;")
print("    applied to Delta, the m -> 0 limit is 0 and the +1/12 is 'heavy-mode non-decoupling'.  Only g(0+) - g(inf) is meaningful.")
print("    At exactly mu = 0 both g's are constant in m and the lemma returns 0: non-exceptional momenta (or mu) are required.")
print("    => W_noninv = +1/12 (Euclid);  S_fct,E = -1/12;  S_fct,M = +(e^4 Y^4/12)(Abar^2)^2/(16 pi^2). Agrees with (Sfct1L).")
# ---- (3)
mp.mp.dps = 25
def m2B0(m2, p2, Lam2=None, pv=None):
    f = lambda x: mp.log(m2 + x*(1 - x)*p2)
    if pv is not None: return m2*mp.quad(lambda x: mp.log(pv + x*(1 - x)*p2) - f(x), [0, 1])       # PV, fixed mass^2 pv
    return m2*(mp.log(Lam2) - 1 - mp.quad(f, [0, 1]))                                               # sharp cutoff, Lam -> inf form
p2 = mp.mpf('1.3')
for lab, kw, creg in (("cutoff", dict(Lam2=mp.mpf(10)**12), lambda: mp.log(mp.mpf(10)**12) - 1), ("PV(fixed)", dict(pv=mp.mpf(10)**12), lambda: mp.log(mp.mpf(10)**12))):
    vals = []
    for m2 in (mp.mpf(10)**3, mp.mpf(10)**4):
        full = m2B0(m2, p2, **kw); vals.append(full - m2*creg() + m2*mp.log(m2))
    print(f"(3) {lab}: m^2 B0 - m^2 C_reg + m^2 ln m^2 at m^2 = 1e3, 1e4: {[mp.nstr(v, 10) for v in vals]}   (-p^2/6 = {mp.nstr(-p2/6, 10)})")
print("    => Euclid W_noninv = +(e^2Y^2/6) p^2 A.A/(16pi^2); S_fct,E = -that = +(e^2Y^2/6) A.d^2 A; S_fct,M = -(e^2 Y^2/6) Abar.dbar^2 Abar/(16pi^2). Agrees.")
# ---- (4)
lam, s, u = sp.symbols('lambda s u', positive=True)
D_ = r**2 + s
fl = sp.simplify(s*2*sp.integrate((-1/D_**3 + r**2/D_**4)*r**3, (r, 0, sp.sqrt(lam*s))))
print(f"(4) cutoff Lambda^2 = lambda m^2: p^2 coefficient = {sp.factor(fl)}   (author: -lambda^2(lambda+3)/(6(lambda+1)^3)); lambda->oo: {sp.limit(fl, lam, sp.oo)}")
assert sp.simplify(fl + lam**2*(lam + 3)/(6*(lam + 1)**3)) == 0
# ---- (5)
I = lambda f: sp.simplify(2*sp.integrate(f*r**3, (r, 0, sp.oo)))      # 16 pi^2 int d^4k/(2pi)^4
A1 = I(M**2/(r**2 + M**2)**3); A2 = I(M**2*r**2/(r**2 + M**2)**4)
B1 = I(M**2/((r**2 + M**2)**2*r**2)); B2 = I(M**2*r**2/((r**2 + M**2)**2*r**4))
xi = sp.Symbol('xi')
print(f"(5) fermion AND photon of mass m: {A1}, {A2} -> {sp.factor(-(-2*A1 + (1 - xi)/2*A2))};   photon massless: {B1}, {B2} -> {sp.factor(-(-2*B1 + (1 - xi)/2*B2))}")
print("    => (5+xi)/6 is NOT a property of 'a tower of 4D fermions with gauge-breaking mass'; it needs the d-dimensional photon.")
print("(6) -1/6 (box, mu^4), -1/2 (triangle, mu^2), +p^2/6 = -s/6 (bubble, mu^2), -1/3: the mu^2-integrals of Bern-Morgan /")
print("    FDF (1705.01827 Sec. 3, eq. after (kSqFDF)) / rational terms R2.  The recipe is 'BMHV breaking = R2-type rational terms'.")

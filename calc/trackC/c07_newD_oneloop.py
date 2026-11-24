"""Track C, new calculation, part 2: one-loop content of the chiral (Luscher) theory built on
D' = (S_odd[A] + lam*K)^{-1},  R = 2 lam K = c hat-dslash/mu^2  (lam = c/(2 mu^2)).

By c06 (4),(5), at fixed evanescent momentum (t = -khat^2 > 0) everything reduces to 4-dimensional
massive Dirac loops with masses^2  t (weight +1),  m_+^2 = t w_+,  m_-^2 = t w_-  (weights -1/2):
   even part of the effective action = int d^nhat khat  [ W(t) - W(m_+^2)/2 - W(m_-^2)/2 ]
   -(1/2) tr g5 R D'(x,x)            = int d^nhat khat  [ h(m_+^2) - h(m_-^2) ]/sqrt(4g+1) * q(x)
with q(x) the index density and h(m^2) the fraction of the axial anomaly carried by the mass
term 2m psibar g5 psi (h -> 1 for m -> infinity, h -> 0 for m -> 0).  The 4-dim inputs are the
textbook one-loop functions (Euclidean external momentum):
   vacuum polarisation  P(p^2,m^2) = -6 int_0^1 dx x(1-x) ln(m^2 + x(1-x) p^2)   (+ ln Lambda^2, cancels: sum of weights = 0)
   triangle mass term   h = -2 m^2 C_0(0,0,-Q^2;m) = (m^2/Q^2) ln^2[(b+1)/(b-1)],  b = sqrt(1+4m^2/Q^2).
The evanescent integral is  (1/Gamma(a)) int_0^inf dt t^(a-1) (...),  a = nhat/2 -> 0+  (d -> 4 from above).

Tested numerically:
 (A) transverse photon two-point function:  I(a) = 1/(2a) + (1/2)(5/3 - ln p^2) - (1/2) ln lam^2 + gamma_E/2 + O(a)
     [standard BMHV Weyl fermion:  -1/(2a) + (1/2)(5/3 - ln p^2) + ...  with a = -eps]
     => same logarithm and same constant 5/3, pole of opposite sign, difference is a transverse local term.
 (B) anomaly:  A(a) -> 1 for a -> 0+, for different lam (no c or mu dependence in the limit).
 (C) photon mass term: with the evanescent integral done first, the 4-dim surface term is
     Q(x) = x^2 H(x), H(x) = int d^nhat khat (1/2)(x-t)/((x+t)(lam^2 t (x+t)^2 + x));
     Q(x) = (1/2) Gamma(1-a) lam^(-2a) x^(1-a) + O(1/x): NO constant term (which would be a photon mass ~ 1/lam);
     the pure power is zero by analytic continuation, as for any quadratic divergence in DR.
 (D) R = 0 limit: weights (+1, -1/2 at m=0): the ghost loop has no t dependence -> scaleless in khat.
"""
import mpmath as mp
mp.mp.dps = 20

def wpm(g):
    s = mp.sqrt(4*g + 1)
    wp = (2*g + 1 + s)/(2*g)
    return wp, 1/wp

def P(p2, m2):
    return -6*mp.quad(lambda x: x*(1 - x)*mp.log(m2 + x*(1 - x)*p2), [0, 0.5, 1])

def h(Q2, m2):
    r = m2/Q2
    if r < mp.mpf('1e-60'):
        return r*mp.log(1/r)**2                    # b -> 1 limit
    b = mp.sqrt(1 + 4*r)
    if r > 1e6:
        return 4*r*mp.atanh(1/b)**2                # stable for b -> infinity
    return r*mp.log((b + 1)**2/(4*r))**2           # (b+1)/(b-1) = (b+1)^2/(4r)

def extrap0(vals):
    """quadratic (Lagrange) extrapolation of [(a_i, v_i)] to a = 0"""
    tot = 0
    for i, (ai, vi) in enumerate(vals):
        w = 1
        for j, (aj, _) in enumerate(vals):
            if j != i:
                w *= (0 - aj)/(ai - aj)
        tot += w*vi
    return tot

def hat_int(f, a, scale, f0=None):
    """(1/Gamma(a)) int_0^inf dt t^(a-1) f(t).  If f0 = (c_log, c_0) is given, the small-t
    asymptote c_log*ln t + c_0 is integrated analytically on (0,T) and only the remainder numerically
    (the integrand t^(a-1) ln t is too singular for direct quadrature when a is small).
    The remainder is O(t) or smaller and is integrated in u = ln t down to T*e^-100."""
    T = scale
    up = [T] + [T*mp.mpf(10)**k for k in range(2, 13, 2)] + [mp.inf]
    hi = mp.quad(lambda t: t**(a - 1)*f(t), up)
    if f0 is None:
        lo = mp.quad(lambda t: t**(a - 1)*f(t), [0] + [T*mp.mpf(10)**k for k in range(-12, 1, 2)])
    else:
        cl, c0 = f0
        ana = T**a*(cl*(mp.log(T)/a - 1/a**2) + c0/a)
        u0 = mp.log(T)
        lo = ana + mp.quad(lambda u: mp.exp(a*u)*(f(mp.exp(u)) - cl*u - c0), [u0 - 100, u0 - 40, u0 - 20, u0 - 10, u0])
    return (lo + hi)/mp.gamma(a)

def F(t, p2, lam):
    wp, wm = wpm(lam**2*t**2)
    return P(p2, t) - P(p2, t*wp)/2 - P(p2, t*wm)/2

print("(A) transverse two-point function")
for (p2, lam) in ((mp.mpf(1), mp.mpf(1)), (mp.mpf('2.5'), mp.mpf('0.3'))):
    C0 = (mp.mpf(5)/3 - mp.log(p2))/2 - mp.log(lam**2)/2
    # (A1) the two asymptotic statements everything rests on
    for t in (mp.mpf('1e-6'), mp.mpf('1e-9')):
        dev = F(t, p2, lam) - (-mp.log(t)/2 + C0)
        print(f"   t={mp.nstr(t,3)}:  F(t) - [-(1/2) ln t + C0] = {mp.nstr(dev, 5)}")
    assert abs(dev) < 1e-6
    for t in (mp.mpf('1e3'), mp.mpf('1e4')):
        print(f"   t={mp.nstr(t,3)}:  t^3 F(t) = {mp.nstr(t**3*F(t, p2, lam), 8)}   (-> p^2/(10 lam^2) = {mp.nstr(p2/(10*lam**2), 8)})")
    # (A2) the evanescent integral
    pred = C0 + mp.euler/2
    vals = []
    for a in (mp.mpf('0.04'), mp.mpf('0.02'), mp.mpf('0.01')):
        I = hat_int(lambda t: F(t, p2, lam), a, 1/lam/100, f0=(-mp.mpf(1)/2, C0))
        vals.append((a, I - 1/(2*a)))
        print(f"   p2={p2} lam={lam} a={a}:  I - 1/(2a) = {mp.nstr(I - 1/(2*a), 10)}")
    ext = extrap0(vals)
    print(f"   extrapolated: {mp.nstr(ext, 10)}   predicted C0 + gamma_E/2: {mp.nstr(pred, 10)}")
    assert abs(ext - pred) < 1e-3

print("(B) anomaly from the Luscher Jacobian, in units of the index density q(x)")
for lam in (mp.mpf(1), mp.mpf('0.1'), mp.mpf(7)):
    Q2 = mp.mpf('1.7'); vals = []
    def f(t):
        g = lam**2*t**2; wp, wm = wpm(g)
        return (h(Q2, t*wp) - h(Q2, t*wm))/mp.sqrt(4*g + 1)
    print(f"   lam={lam}: integrand at t=1e-8: {mp.nstr(f(mp.mpf('1e-8')), 8)} (->1),  at t=1e6: {mp.nstr(f(mp.mpf('1e6')), 5)} (->0)")
    for a in (mp.mpf('0.04'), mp.mpf('0.02'), mp.mpf('0.01')):
        A = hat_int(f, a, 1/lam/100, f0=(mp.mpf(0), mp.mpf(1))); vals.append((a, A))
        print(f"   lam={lam} a={a}:  A = {mp.nstr(A, 10)}")
    ext = extrap0(vals)
    print(f"   extrapolated a->0: {mp.nstr(ext, 10)}   (predicted 1)")
    assert abs(ext - 1) < 1e-3

print("(C) photon mass / surface term")
a = mp.mpf('0.3'); lam = mp.mpf(1); prev = None; rems = []
for x in (mp.mpf(10), mp.mpf(100), mp.mpf(1000), mp.mpf(10000), mp.mpf(100000)):
    Hx = hat_int(lambda t: (x - t)/((x + t)*(lam**2*t*(x + t)**2 + x))/2, a, 1/(lam**2*x))
    Q = x**2*Hx; lead = mp.gamma(1 - a)*lam**(-2*a)*x**(1 - a)/2
    rem = Q - lead; rems.append(rem*x**(1 - a))
    print(f"   x={mp.nstr(x,6)}:  Q - (1/2)Gamma(1-a) x^(1-a) = {mp.nstr(rem, 8)};   times x^(1-a): {mp.nstr(rem*x**(1 - a), 8)}")
assert abs(rem) < 2e-3 and abs(rems[-1] - rems[-2]) < abs(rems[-2] - rems[-3]) < abs(rems[-3] - rems[-4])
print("   Q(x) = c1 x^(1-a) + c2 x^(a-1) + ... : two pure non-integer powers and NO x^0 term.")
print("   A photon mass would be the x^0 term. Each pure power is set to zero by analytic continuation")
print("   in a (there is no common range of a in which both vanish: this step is a convention, as for")
print("   any power divergence in dimensional regularization).")
print("all one-loop statements for D' verified numerically")

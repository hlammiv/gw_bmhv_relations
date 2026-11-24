"""B4: (i) charge mismatch with the defect; (ii) brane photon, HKS-type (photon in 4+eps orthogonal directions);
(iii) brane photon coupled to the current at the defect core.  Euclidean, p^2 = 1.

(i)  Integrated version of C3 (b1), Feynman gauge.  In the normalisation Lambda^mu = i e^2 (4pi)^(-2-n/2)[gamma^mu L1 + ...]
     the Ward remainder is  L1 - Y_R A = (Y_L - Y_R)[Y_R^2 l_F4 + Y_LR^2 l_XT],
        l_F4 = int ds dt t (s+t)^-2 E (s+tau)^(-n/2) n u/(s+tau),
        l_XT = int ds dt t (s+t)^-2 E (s+tau)^(-n/2) n u [1/(s+t) + s^2 p^2/(s+t)^2],
     references (tau -> t, u -> 1): l_F4^ref = n Gamma(-n/2) B(1+n/2,2+n/2) -> -1,
        l_XT^ref = n Gamma(-n/2) B(1+n/2,2+n/2) + n Gamma(1-n/2) B(2+n/2,1+n/2) -> -1.
     Gauge part (Y_LR = 0; from C3xi of b1): - (1-xi)(Y_L - Y_R) Y_R^2 l_xi,
        l_xi = int ds dt s t (s+t)^-2 E (s+tau)^(-n/2) n u/(2(s+tau)) [t^2 p^2/(s+t)^2 + 1/(s+t)],
        l_xi^ref = (n/2) Gamma(-n/2) B(2+n/2,2+n/2) + (n/2) Gamma(1-n/2) B(1+n/2,3+n/2) -> -1/6.
     Claim: l - l^ref = O(n) (two-sided), so the remainder -> (Y_R - Y_L)(Y_R^2 + Y_LR^2) - (1-xi)(Y_R - Y_L) Y_R^2/6:
     for Y_LR = 0 exactly the BMHV value (5+xi)/6 (Y_R - Y_L) Y_R^2, unchanged by the defect.
(ii) HKS-type: fermion = zero mode only (photon independent of xhat), photon in 4+eps dims, only A_mu couples.
     Sigma = -i e^2 pslash (4pi)^(-2-eps/2) A_h,
        A_h = 2 Gamma(-e/2) B(2,1+e/2) (p^2)^(e/2)
            + (1-xi)(p^2)^(e/2) [Gamma(1-e/2) B(2,2+e/2) - Gamma(-e/2)(4 B(2,1+e/2) - 3 B(3,1+e/2))].
     The proper-time form is integrated numerically at eps = -0.3 against the closed form.  Ward identity: exact
     (4D line, 4D vertex, p-independent photon propagator).
(iii) Core-coupled photon A_mu(xbar) Psibar gamma^mu Psi(xbar, xhat=0)/rho_0: the internal line is the s-wave tower at
     the origin, S(q) = -i qslash g(q^2), g(Q) = int dt e^{-tQ} h(t), h = (1-e^{-4wt})^(-n/2)  (weights (n/2)_j/j!, C4 of b1).
       A_c^F = 2 int ds dt s (s+t)^-3 E h(t),
       Ward remainder (gamma^mu part, Feynman):  Lambda + dSigma/dp = -2i e^2 (4pi)^-2 gamma^mu v(n),
       v = int ds dT (s+T)^-2 E [h(T) a - H2(T)(a^2 p^2 + 1/(s+T))],  a = s/(s+T),  H2(T) = int_0^T h(t) h(T-t) dt.
     Both checked against a direct 4D momentum integration with the closed form g(Q) = B(Q/4w, 1-n/2)/(4w).
"""
import sys
import numpy as np
from scipy.integrate import quad
from scipy.special import gamma as Gm, beta as Bt, digamma, gammaln
from scipy.interpolate import CubicSpline
from tf2_pt import tau, int_xT

ok = True
def report(name, val, ref, tol):
    global ok
    good = abs(val - ref) < tol; ok &= good
    print(f"   {name}: {val:+.9f}  vs  {ref:+.9f}   diff {val-ref:+.1e}  {'OK' if good else 'FAIL'}", flush=True)
p2 = 1.0

# ---------------- (i) mismatch --------------------------------------------------------------------------------------
print("(i) charge mismatch with the defect, Feynman gauge")
def lF4(n, w, sub):
    def f(x, T):
        s, t = x * T, (1 - x) * T; u = np.exp(-2 * w * t); ta = tau(t, w); E = np.exp(-x * (1 - x) * T * p2)
        v = (s + ta)**(-n / 2) * u / (s + ta)
        if sub: v -= T**(-n / 2) / T
        return T * t * T**-2 * E * v
    return n * int_xT(f, vmin=-45.0 if sub else -min(700.0, 60.0 / abs(n)))
def lXT(n, w, sub):
    def f(x, T):
        s, t = x * T, (1 - x) * T; u = np.exp(-2 * w * t); ta = tau(t, w); E = np.exp(-x * (1 - x) * T * p2)
        br = 1 / T + s * s * p2 / T**2
        v = (s + ta)**(-n / 2) * u * br
        if sub: v -= T**(-n / 2) * br
        return T * t * T**-2 * E * v
    return n * int_xT(f, vmin=-45.0 if sub else -min(700.0, 60.0 / abs(n)))
lF4ref = lambda n: n * Gm(-n / 2) * Bt(1 + n / 2, 2 + n / 2) * p2**(n / 2)
lXTref = lambda n: n * Gm(-n / 2) * Bt(1 + n / 2, 2 + n / 2) * p2**(n / 2) + n * Gm(1 - n / 2) * Bt(2 + n / 2, 1 + n / 2) * p2**(n / 2)
for w in (0.3, 1.0, 5.0):
    report(f"w={w}: l_F4 full = ref + difference at n=-0.3", lF4(-0.3, w, False), lF4ref(-0.3) + lF4(-0.3, w, True), 1e-7)
    report(f"w={w}: l_XT full = ref + difference at n=-0.3", lXT(-0.3, w, False), lXTref(-0.3) + lXT(-0.3, w, True), 1e-7)
    dF = [lF4(n, w, True) / n for n in (-0.1, -0.05, 0.05, 0.1)]; dX = [lXT(n, w, True) / n for n in (-0.1, -0.05, 0.05, 0.1)]
    print(f"   w={w}: (l_F4 - ref)/n = " + " ".join(f"{v:+.5f}" for v in dF) + "   (l_XT - ref)/n = " + " ".join(f"{v:+.5f}" for v in dX))
    good = abs((2 * dF[1] - dF[0]) - (2 * dF[2] - dF[3])) < 0.02 and abs((2 * dX[1] - dX[0]) - (2 * dX[2] - dX[3])) < 0.02
    ok &= good; print(f"      continuous through n = 0 (difference is O(n)): {'OK' if good else 'FAIL'}")
def lxi(n, w, sub):
    """gauge part (per unit -(1-xi)(Y_L-Y_R)Y_R^2):  int ds dt s t (s+t)^-2 E (s+tau)^(-n/2) n u/(2(s+tau)) (b^2 p^2 + 1/(s+t))"""
    def f(x, T):
        s, t = x * T, (1 - x) * T; u = np.exp(-2 * w * t); ta = tau(t, w); E = np.exp(-x * (1 - x) * T * p2)
        br = (1 - x)**2 * p2 + 1 / T
        v = (s + ta)**(-n / 2) * u / (2 * (s + ta)) * br
        if sub: v -= T**(-n / 2) / (2 * T) * br
        return T * s * t * T**-2 * E * v
    return n * int_xT(f, vmin=-45.0 if sub else -min(300.0, 60.0 / abs(n)))
lxiref = lambda n: (n / 2) * Gm(-n / 2) * Bt(2 + n / 2, 2 + n / 2) * p2**(n / 2) + (n / 2) * Gm(1 - n / 2) * Bt(1 + n / 2, 3 + n / 2) * p2**(n / 2)
for w in (0.3, 1.0, 5.0):
    report(f"w={w}: l_xi full = ref + difference at n=-0.3", lxi(-0.3, w, False), lxiref(-0.3) + lxi(-0.3, w, True), 1e-7)
    d = [lxi(n, w, True) / n for n in (-0.1, -0.05, 0.05, 0.1)]
    good = abs((2 * d[1] - d[0]) - (2 * d[2] - d[3])) < 0.02; ok &= good
    print(f"   w={w}: (l_xi - ref)/n = " + " ".join(f"{v:+.5f}" for v in d) + f"   O(n): {'OK' if good else 'FAIL'}")
report("l_xi^ref(n -> 0)", lxiref(-1e-7), -1.0 / 6, 1e-5)
print("   => remainder (L1 units) -> (Y_R-Y_L)[Y_R^2 + Y_LR^2] - (1-xi)(Y_R-Y_L) Y_R^2/6 ; Y_LR = 0: (5+xi)/6 (Y_R-Y_L) Y_R^2")
for n in (-0.01, -0.001):
    print(f"   refs at n = {n}: l_F4^ref = {lF4ref(n):+.6f}, l_XT^ref = {lXTref(n):+.6f}")
report("l_F4^ref(n -> 0)", lF4ref(-1e-7), -1.0, 1e-5); report("l_XT^ref(n -> 0)", lXTref(-1e-7), -1.0, 1e-5)

# ---------------- (ii) HKS-type brane photon ------------------------------------------------------------------------
print("\n(ii) HKS-type: zero-mode line, photon in 4+eps dimensions (only A_mu couples)")
def Ah_closed(e, xi):
    F = 2 * Gm(-e / 2) * Bt(2, 1 + e / 2) * p2**(e / 2)
    X = (1 - xi) * p2**(e / 2) * (Gm(1 - e / 2) * Bt(2, 2 + e / 2) - Gm(-e / 2) * (4 * Bt(2, 1 + e / 2) - 3 * Bt(3, 1 + e / 2)))
    return F + X
def Ah_pt(e, xi):
    def f(x, T):
        s, t = x * T, (1 - x) * T; E = np.exp(-x * (1 - x) * T * p2); a, b = x, 1 - x
        feyn = 2 * s * T**-3 * s**(-e / 2)
        gauge = (1 - xi) * s * s**(-e / 2) * T**-2 * (a * b * b * p2 - (4 * b + a) / T)
        return T * E * (feyn + gauge)
    return int_xT(f, vmin=-min(700.0, 60.0 / abs(e)))
for xi in (1.0, 0.0, 3.0):
    report(f"eps=-0.3, xi={xi}: A_h proper time vs closed form", Ah_pt(-0.3, xi), Ah_closed(-0.3, xi), 1e-7)

# ---------------- (iii) core-coupled photon -------------------------------------------------------------------------
print("\n(iii) brane photon coupled at the defect core")
def h(t, n, w): return (-np.expm1(-4 * w * t))**(-n / 2)
def H2_table(n, w):
    Ts = np.exp(np.linspace(-40, 8, 1500))
    vals = []
    for T in Ts:
        f = lambda t: h(t, n, w) * h(T - t, n, w)
        vals.append(2 * quad(f, 0, T / 2, epsabs=0, epsrel=1e-12, limit=200)[0])
    # H2(T) ~ T^(1-n) at small T: interpolate H2 / T^(1-n) * (1 + 4wT)^... in log T
    ref = Ts**(1 - n)
    cs = CubicSpline(np.log(Ts), np.log(np.array(vals) / ref))
    c0 = (4 * w)**(-n) * Bt(1 - n / 2, 1 - n / 2)          # small-T limit of H2 / T^(1-n)
    def H2(T):
        if T < Ts[0]: return c0 * T**(1 - n)
        if T > Ts[-1]: return T + (vals[-1] - Ts[-1])
        return np.exp(cs(np.log(T))) * T**(1 - n)
    assert abs(np.exp(cs(np.log(Ts[0]))) / c0 - 1) < 1e-8
    return H2
def Ac_pt(n, w):
    return int_xT(lambda x, T: T * 2 * x * T * T**-3 * np.exp(-x * (1 - x) * T * p2) * h((1 - x) * T, n, w), vmin=-min(700.0, 60.0 / abs(n)))
def v_pt(n, w, H2):
    def f(x, T):
        # variables: S = s+T_f (total), x = s/S; T_f = (1-x) S is the fermion proper time
        S = T; Tf = (1 - x) * S; a = x; E = np.exp(-x * (1 - x) * S * p2)
        return S * S**-2 * E * (h(Tf, n, w) * a - H2(Tf) * (a * a * p2 + 1 / S))
    return int_xT(f, vmin=-min(700.0, 60.0 / abs(n)))
def gtil(Q, n, w):
    xq = Q / (4 * w)
    return np.exp(gammaln(xq) + gammaln(1 - n / 2) - gammaln(xq + 1 - n / 2)) / (4 * w)
def gtil_p(Q, n, w):
    xq = Q / (4 * w)
    return gtil(Q, n, w) * (digamma(xq) - digamma(xq + 1 - n / 2)) / (4 * w)
Q0 = 1e6
def mom_int(fun, tail):
    """int_0^inf dQ fun(Q): log-variable pieces up to Q0, analytic power-law tail beyond (asymptotic g, 2 orders)."""
    edges = np.arange(np.log(1e-14), np.log(Q0) + 1e-9, 1.0); edges[-1] = np.log(Q0)
    main = sum(quad(lambda y: fun(np.exp(y)) * np.exp(y), edges[i], edges[i + 1], epsabs=1e-14, epsrel=1e-11, limit=200)[0]
               for i in range(len(edges) - 1))
    return main + tail
def powtail(terms):
    """sum_j c_j int_Q0^inf Q^beta_j dQ"""
    return sum(-c * Q0**(b + 1) / (b + 1) for c, b in terms)
def asym(n, w):
    al = 1 - n / 2; A = Gm(1 - n / 2) * (4 * w)**(al - 1); c = -2 * w * al * (al - 1)
    return al, A, c
def Ac_mom(n, w):
    K = lambda Q: Q / (2 * p2**2) if Q < p2 else 1 / (2 * Q)
    al, A, c = asym(n, w)
    return 2 * mom_int(lambda Q: Q * gtil(Q, n, w) * K(Q), 0.5 * powtail([(A, -al), (A * c, -al - 1)]))
def v_mom(n, w):
    def fun(Q):
        mx = max(p2, Q); r2 = min(p2, Q) / mx
        g = gtil(Q, n, w); gp = gtil_p(Q, n, w)
        return Q * ((g - Q * g * g) / mx + 2 * (g * g + gp) * (Q / (4 * mx)) * (1 - r2 / 3))
    al, A, c = asym(n, w)
    tail = powtail([(A * (1 - al / 2), -al), (A * (c - c * (al + 1) / 2 + al * p2 / 6), -al - 1),
                    (-A * A / 2, 1 - 2 * al), (A * A * (-c - p2 / 6), -2 * al)])
    return mom_int(fun, tail)
for n, w in ((-0.6, 1.0), (-0.3, 0.5)):
    H2 = H2_table(n, w)
    report(f"n={n}, w={w}: A_c^F proper time vs 4D momentum integral", Ac_pt(n, w), Ac_mom(n, w), 1e-6)
    report(f"n={n}, w={w}: v proper time vs 4D momentum integral", v_pt(n, w, H2), v_mom(n, w), 1e-6)
print("   n -> 0: v(n) and n v(n)   [pole coefficient: n v -> -1/2 means Z1 != Z2 at the pole level]")
for w in (1.0, 4.0):
    rows = []
    for n in (-0.2, -0.1, -0.05, -0.025):
        rows.append((n, v_mom(n, w), Ac_mom(n, w)))
    for n, v, a in rows:
        print(f"      w={w} n={n:+.3f}:  v = {v:+.6f}   n v = {n*v:+.6f}   A_c^F + 2/n = {a + 2/n:+.6f}   v + 1/(2n) = {v + 1/(2*n):+.6f}")
    nv = np.polyfit([r[0] for r in rows], [r[0] * r[1] for r in rows], 2)
    report(f"   w={w}: pole residue of v (quadratic fit of n v)", nv[-1], -0.5, 5e-3)
    fv = np.polyfit([r[0] for r in rows], [r[1] + 1 / (2 * r[0]) for r in rows], 2)
    fa = np.polyfit([r[0] for r in rows], [r[2] + 2 / r[0] for r in rows], 2)
    print(f"      extrapolated finite parts (quadratic fit): v + 1/(2n) -> {fv[-1]:+.5f},   A_c^F + 2/n -> {fa[-1]:+.5f}"
          f"   [A_c^F prediction 1/2 - gamma_E + ln(4w/p^2) = {0.5 - np.euler_gamma + np.log(4 * w / p2):+.5f}]")
print("\nALL OK" if ok else "\nFAILURE")
sys.exit(0 if ok else 1)

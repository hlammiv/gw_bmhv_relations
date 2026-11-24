"""R2a: the closed form of xi (trackF.tex eq. m1) against its definition n xi = <T1/T0> + d ln W/dT, 30 digits (mpmath),
with <T1/T0> computed from the UNREDUCED T1 formula and Gaussian moments, and against my stable double-precision forms."""
import sys, mpmath as mp, numpy as np
import fold
mp.mp.dps = 40
def parts(n, w, wa, wb, s1, s2, x, T):
    t1 = x*T; t2 = (1-x)*T; u1 = mp.e**(-2*w*t1); u2 = mp.e**(-2*w*t2); q = u1*u2
    c = (1+q)/(1-q); b = (u1+u2)/(4*w*(1-q))
    a1 = s1 + 1/(4*wa) + c/(4*w); a2 = s2 + 1/(4*wb) + c/(4*w); D = a1*a2 - b*b
    lnW = n*mp.log(c) - n/2*mp.log(D)
    kk = n*b/(2*D)/(2*w); k2 = n*(a1+a2)/(2*D)/(2*w)
    tau = (2*w*q/(1+q))*(2*n/(1-q) + (2*(u1+u2)*kk - (1+q)*k2)/(1-q)**2)
    xi = b/(4*D)*((2*x-1)*mp.sinh(w*(t1-t2))/mp.sinh(w*T) - mp.cosh(w*(t1-t2))/mp.cosh(w*T))
    return lnW, tau, xi
rng = np.random.default_rng(11); worst = 0; worst2 = 0
for _ in range(40):
    n = mp.mpf(rng.uniform(-3, 1)); w = mp.mpf(rng.uniform(0.2, 4)); wa = mp.mpf(rng.uniform(0.2, 4)); wb = mp.mpf(rng.uniform(0.2, 4))
    s1, s2 = [mp.mpf(v) for v in rng.uniform(0.01, 3, 2)]; x = mp.mpf(rng.uniform(0.02, 0.98)); T = mp.mpf(10**rng.uniform(-3, 1))
    lnW, tau, xi = parts(n, w, wa, wb, s1, s2, x, T)
    dln = mp.diff(lambda TT: parts(n, w, wa, wb, s1, s2, x, TT)[0], T)
    worst = max(worst, abs((tau+dln)/n - xi)/abs(xi))
    g = fold.geom(float(w), float(s1), float(s2), float(x), float(T), float(wa), float(wb))
    worst2 = max(worst2, abs(fold.xi_closed(float(w), float(x), g) - float(xi))*float(T), abs(fold.tau_over_n(float(w), g) - float(tau/n))*float(T))   # absolute, in units 1/T (tau is exponentially small at large wT)
print(f"xi closed form vs (tau + dlnW/dT)/n, 40 random points incl. species w_a != w_b != w_l: max rel dev {mp.nstr(worst, 3)}")
print(f"double-precision stable forms (xi, tau) vs mpmath: max abs dev x T {worst2:.1e}")
ok = worst < mp.mpf(10)**-25 and worst2 < 1e-10
print("OK" if ok else "FAIL"); sys.exit(0 if ok else 1)

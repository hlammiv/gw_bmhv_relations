"""refM5: convergence of the worker's one-loop O(ep) small-q series to the exact triangle:
residual / t^3 along q = t*(0.6, 0.8)  (a = p.q, b = |q_perp|, Euclidean)."""
import mpmath as mp
import oneloop_exact as X
parts = X.run()
C = mp.mpf(-1)/2          # from oneloop_exact.out (C = -0.4999999999812)
for t in ['0.2', '0.1', '0.05', '0.025']:
    t = mp.mpf(t); av, bv = 0.6*t, 0.8*t
    r = X.num_int(parts, av, bv, 1)
    s2 = av**2 + bv**2
    wk = (26 - 12*av + 8*av**2 - 11*s2 + 6*s2*mp.log(s2))/9
    print("t=%-6s ep0=%.12f  ep1 exact=%.12f  series=%.12f  (exact-series)/t^3=%.6f" % (
        mp.nstr(t, 4), C*r[0], C*r[1], wk, (C*r[1] - wk)/t**3))

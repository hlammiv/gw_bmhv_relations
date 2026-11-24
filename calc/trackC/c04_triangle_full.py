"""Track C, check 4 (replaces the earlier hand-reduced version): the FULL three-point function,
both orientations, nothing reduced by hand, contracted with the incoming momentum at each leg.

  T^{mu nu rho} = int tr[V^mu S(k1) V^nu S(k2) V^rho S(k)] + (nu,p <-> rho,q),   S(k) = kslash/k^2,
  k1 = k+p+q, k2 = k+q;  incoming momenta: r = -(p+q) at mu, p at nu, q at rho.
  B  (BMHV)              : V = gammabar P_R at all three vertices
  V  (NDR, reading point): P_R at the mu vertex only
Fixed spacelike rational kinematics (all Feynman Delta > 0).  The 1/eps pole of each contraction is
integrated exactly over the Feynman simplex and must vanish; the finite part is integrated numerically.
Result is divided by the appropriate eps^{. . p q} contraction.
This is a real test (the trace, the split integrals and the Feynman integration are all exercised).
Expected: B: |4/3| at every leg (Bose symmetric, consistent anomaly);  V: 4 at the projector leg, 0, 0.
"""
import sympy as sp
from scipy import integrate as sci
from bmhv_engine import *

x, y = sp.symbols('x y', positive=True)
LD = sp.Symbol('LD', real=True)
pv = [0, 1, 2, 0, 0, 0]; qv = [0, 3, -1, 1, 0, 0]
rv = [-(a + b) for a, b in zip(pv, qv)]
dot = lambda u, v: sum(ETA[i]*u[i]*v[i] for i in range(6))
l = lvec()

def eps_pq(i, j):
    pl = [ETA[a]*pv[a] for a in range(4)]; ql = [ETA[a]*qv[a] for a in range(4)]
    return sum(sp.LeviCivita(i, j, a, b)*pl[a]*ql[b] for a in range(4) for b in range(4))

def contracted(scheme, leg, i1, i2):
    """contract leg ('mu','nu','rho') with its incoming momentum; (i1,i2) are the two free indices in
    the order (mu,nu,rho) with the contracted one removed."""
    pole = 0; fin = 0.0
    for swap in (False, True):
        pp, qq = (pv, qv) if not swap else (qv, pv)        # momenta entering the 2nd and 3rd matrix slot
        s = [a + b for a, b in zip(pp, qq)]
        sh = [x*s[i] + y*qq[i] for i in range(6)]
        Delta = sp.expand(-(x*dot(s, s) + y*dot(qq, qq)) + dot(sh, sh))
        k = [l[i] - sh[i] for i in range(6)]
        k1 = [k[i] + s[i] for i in range(6)]; k2 = [k[i] + qq[i] for i in range(6)]
        idx = dict(zip([n for n in ('mu', 'nu', 'rho') if n != leg], (i1, i2)))
        mom = {'mu': rv, 'nu': pv, 'rho': qv}
        G = {n: (slash(mom[n]) if n == leg else g_up(idx[n])) for n in ('mu', 'nu', 'rho')}
        slot2, slot3 = ('nu', 'rho') if not swap else ('rho', 'nu')
        proj = (lambda n: PR) if scheme == 'B' else (lambda n: PR if n == 'mu' else ONE)
        M = G['mu']*proj('mu')*slash(k1)*G[slot2]*proj(slot2)*slash(k2)*G[slot3]*proj(slot3)*slash(k)
        r = loop_integrate_series(tr(M), 3, Delta, LD)
        r = sp.expand(2*r)                                  # Feynman measure 2 dx dy on the simplex
        pole += sp.integrate(sp.integrate(r.coeff(eps, -1), (y, 0, 1 - x)), (x, 0, 1))
        f0 = r.coeff(eps, 0)
        fr, fi = sp.expand(f0).as_real_imag()
        fre = sp.lambdify((x, y), fr.subs(LD, sp.log(Delta)), 'math')
        fim = sp.lambdify((x, y), fi.subs(LD, sp.log(Delta)), 'math')
        fin += sci.dblquad(lambda yy, xx: fre(xx, yy), 0, 1, 0, lambda xx: 1 - xx, epsabs=1e-11)[0] \
            + 1j*sci.dblquad(lambda yy, xx: fim(xx, yy), 0, 1, 0, lambda xx: 1 - xx, epsabs=1e-11)[0]
    return sp.simplify(pole), fin

free = [(0, 3), (1, 2), (0, 1)]
table = {}
for scheme in ('B', 'V'):
    for leg in ('mu', 'nu', 'rho'):
        vals = []
        for (i1, i2) in free:
            E = eps_pq(i1, i2)
            if E == 0:
                continue
            pole, fin = contracted(scheme, leg, i1, i2)
            assert pole == 0, pole
            vals.append(fin/complex(sp.I*E))               # traces of g5 are imaginary: divide by i eps^{..pq}
        assert max(abs(v - vals[0]) for v in vals) < 1e-6, vals
        assert abs(vals[0].imag) < 1e-6
        table[(scheme, leg)] = vals[0].real
        print(f"scheme {scheme}, leg {leg}:  contraction / (i eps^(..pq)) = {vals[0].real:+.6f}   (pole cancels exactly)")
for leg in ('mu', 'nu', 'rho'):
    assert abs(abs(table[('B', leg)]) - 4/3) < 1e-5
assert abs(abs(table[('V', 'mu')]) - 4) < 1e-5 and abs(table[('V', 'nu')]) < 1e-5 and abs(table[('V', 'rho')]) < 1e-5
print("B: |4/3| at each leg.   V: 4 at the reading-point leg, 0 at the other two: V is not Bose symmetric.")

"""Referee check 3: FULL gamma5-odd three-point function contracted with the momentum at each leg.
(The author's c04 only integrates two hand-reduced 'anomalous integrands'; here nothing is reduced by hand.)

  T^{mu nu rho} = int tr[V^mu S(k1) V^nu S(k2) V^rho S(k)]/(k1^2 k2^2 k^2) + (nu,p <-> rho,q),
  k1 = k+p+q, k2 = k+q, incoming momenta r=-(p+q) at mu, p at nu, q at rho, S = kslash.
  B: V = gammabar P_R at all three vertices.      V: P_R only at mu ('one projector at the reading point').
Contractions:  r_mu T,  p_nu T,  q_rho T.  Fixed spacelike numeric kinematics (all Feynman Delta > 0),
exact rational coefficient functions, numerical 2-dim Feynman-parameter integral of the log terms.
Units: i/(16 pi^2);  i Gamma = -(ieY)^3 i^3 T  = - e^3 Y^3 * (...) up to a common overall sign which
is irrelevant for the comparisons made (ratios, and |consistent| = 4/3 = textbook  (1/96pi^2) eps F F).
"""
import sympy as sp, mpmath as mp, sys
from scipy import integrate as sci
from ref_engine import *
x, y = sp.symbols('x y', positive=True)
pv = [0, 1, 2, 0, 0, 0]; qv = [0, 3, -1, 1, 0, 0]
rv = [-(a+b) for a, b in zip(pv, qv)]
LD = sp.Symbol('LD')

def lc(nu, rho, u, v):
    ul = [ETA[i]*u[i] for i in range(4)]; vl = [ETA[i]*v[i] for i in range(4)]
    return sum(sp.LeviCivita(nu, rho, a, b)*ul[a]*vl[b] for a in range(4) for b in range(4))


_univ = {}
def fast_int(N, Delta):
    """same as laurent(integrate_poly(N,3,Delta),LD,0) but the eps-expansion is done once per (a,b) class."""
    P = sp.Poly(N, *L); acc = {}
    for (a0,a1,a2,a3,b), c in P.terms():
        ex = (a0,a1,a2,a3)
        if any(e%2 for e in ex) or b%2: continue
        a = sum(ex)//2; bb = b//2
        f = sp.Integer(1)
        for e,sg in zip(ex,ETA[:4]): f *= dfact(e)*sg**(e//2)
        for j in range(a): f /= (4+2*j)
        f *= (-1)**bb
        acc[(a,bb)] = acc.get((a,bb),0) + c*f
    Dsym = sp.Symbol('Dsym', positive=True); res = 0
    for (a,bb), c in acc.items():
        if (a,bb) not in _univ:
            s_ = a+bb
            u = poch(2,a)*poch(-eps,bb)/poch(2-eps,s_)*scalar_int(s_, 3, Dsym)
            _univ[(a,bb)] = laurent(u, LD, 0)
        res += sp.expand(c)*_univ[(a,bb)].subs(Dsym, Delta)
    return sp.expand(res)

def contracted(scheme, leg, i1, i2):
    """leg in 'mu','nu','rho': contract that index with its incoming momentum; (i1,i2) = remaining free indices
    in the order (mu,nu,rho) with the contracted one removed. Returns (pole coefficient, finite numeric)."""
    pole = 0; finite = mp.mpf(0)
    for swap in (False, True):
        pp, qq = (pv, qv) if not swap else (qv, pv)
        s = [a+b for a, b in zip(pp, qq)]
        sh = [x*s[i] + y*qq[i] for i in range(6)]
        Delta = sp.expand(-(x*dot(s, s) + y*dot(qq, qq)) + dot(sh, sh))
        k = [lvec[i]-sh[i] for i in range(6)]
        k1 = [k[i]+s[i] for i in range(6)]; k2 = [k[i]+qq[i] for i in range(6)]
        # vertex matrices; slots: mu, n1 (momentum pp), n2 (momentum qq)
        idx = {}
        if leg == 'mu':   idx = {'mu': None, 'nu': i1, 'rho': i2}
        elif leg == 'nu': idx = {'mu': i1, 'nu': None, 'rho': i2}
        else:             idx = {'mu': i1, 'nu': i2, 'rho': None}
        mom = {'mu': rv, 'nu': pv, 'rho': qv}
        def vert(name):
            M = sl(mom[name]) if idx[name] is None else G[idx[name]]
            if scheme == 'B' or name == 'mu': M = M*PR
            return M
        first, second = ('nu', 'rho') if not swap else ('rho', 'nu')   # vertex with momentum pp, then qq
        N = tr(vert('mu')*sl(k1)*vert(first)*sl(k2)*vert(second)*sl(k))
        N = sp.expand(N - N.subs(sp.I, -sp.I)*0)       # keep full trace
        # gamma5-odd part = imaginary part for real kinematics/symbols (tr of gammas real, eps-tensor part ~ i)
        Nodd = sp.expand((N - sp.conjugate(N).subs({sp.conjugate(v): v for v in list(L)+[x, y]}))/2)
        r = 2*fast_int(Nodd, Delta)                     # 2 = Feynman-parameter measure for 3 denominators
        r = r.subs(sp.EulerGamma, 0)                    # MSbar-like units Gamma(1+eps); multiplies the pole only
        pol = sp.expand(r.coeff(eps, -1)); fin = sp.expand(r.coeff(eps, 0)); fin = sp.expand(fin.subs(LD, sp.Symbol('LDD')))
        pole += sp.integrate(sp.integrate(pol, (y, 0, 1-x)), (x, 0, 1))      # polynomial: exact
        parts = []
        for part in (fin.subs(sp.I, 0).subs(sp.Symbol('LDD'), sp.log(Delta)), fin.coeff(sp.I).subs(sp.Symbol('LDD'), sp.log(Delta))):       # real / imaginary coefficient
            if sp.expand(part) == 0: parts.append(0.0); continue
            fl = sp.lambdify((y, x), part, 'numpy')
            parts.append(sci.dblquad(fl, 0, 1, 0, lambda xx: 1-xx, epsabs=1e-10, epsrel=1e-10)[0])
        finite += mp.mpc(parts[0], parts[1])
    return sp.nsimplify(pole), finite

mp.mp.dps = 15
print("kinematics p =", pv[:4], " q =", qv[:4])
for (a, b) in ((0, 3), (0, 1)):
    for scheme in ('B', 'V'):
        row = []
        for leg, mom in (('mu', None), ('nu', None), ('rho', None)):
            pole, fin = contracted(scheme, leg, a, b)
            # reference tensor: eps^{a b alpha beta} of the two independent momenta p,q
            E = lc(a, b, pv, qv)
            val = fin/(sp.I*E) if E != 0 else fin
            row.append((leg, pole, mp.nstr(mp.mpc(complex(val)), 8)))
        sys.stdout.flush()
        print(f"free indices ({a},{b}) scheme {scheme}: [contracted leg, pole, finite/(i eps^(ab p q))] =", row)

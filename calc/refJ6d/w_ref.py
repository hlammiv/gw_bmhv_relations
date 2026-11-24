"""Referee J6d: W self-energy, fermion loop, BMHV - NDR, analytic.
Numerator identity (misc_ref.py, explicit matrices): sym N_BMHV - N_NDR = 2 khat^2 gbar^{mu nu}; cross terms odd in khat.
iPi = -g_W^2 int d^Dk/(2pi)^D N / [(k^2-m1^2)((k+p)^2-m2^2)]  (closed loop -1, vertices -i g_W gamma P_L, props i(k+m)/(k^2-m^2);
mass terms drop: P_L m gbar P_L = 0).  Feynman parameter x, k = l - x p (p four-dim so khat = lhat), lhat^2 -> (nh/D) l^2,
Delta = x m2^2 + (1-x) m1^2 - x(1-x) p^2.
int d^Dl/(2pi)^D l^2/(l^2-Delta)^2 = -i/(4pi)^{D/2} (D/2) Gamma(-1+eps) Delta^{1-eps}."""
import sympy as sp
eps, x, p2, m1, m2, mt = sp.symbols('epsilon x pbar2 m1 m2 m_t', positive=True)
D = 4 - 2 * eps; nh = D - 4
I = -sp.I * (D / 2) * sp.gamma(-1 + eps)            # times Delta^{1-eps}/(16 pi^2) (4pi)^eps; only eps^0 of (nh/D)*I needed
coef = sp.limit(nh / D * I, eps, 0)                # -> -i  (pole x nh)
print('nh/D * int l^2/(l^2-Delta)^2 = (%s) * Delta / 16pi^2  [finite, no log]' % coef)
def dPi(m1v, m2v):
    Delta = x * m2v**2 + (1 - x) * m1v**2 - x * (1 - x) * p2
    # i Pi = -g_W^2 * 2 gbar * coef * int dx Delta / 16pi^2  ->  Pi = (-g_W^2 * 2 * coef / i) ...
    return sp.simplify(-2 * coef / sp.I * sp.integrate(Delta, (x, 0, 1)))
print('Pi_BMHV - Pi_NDR (units g_W^2/16pi^2, times gbar^{mu nu}):')
print('  massless doublet      :', dPi(0, 0))
print('  degenerate doublet m  :', dPi(m1, m1))
print('  t-b (m_b = 0), p = 0  :', dPi(mt, 0).subs(p2, 0), '  [x N_c; g_W^2 = g^2/2 -> N_c g^2 m_t^2/(32 pi^2)]')
print('  massless, per doublet in g^2/16pi^2: ', sp.simplify(dPi(0, 0) / 2), '* gbar')
# KSW 2611.00141 eq. (SM-S1_fct_gauge_expanded): S ⊃ (1/16pi^2) (1/2) dF_W Wbar^A Box Wbar^A, dF_W = -(N_f/3)(1+N_c) g^2 S_2(F_L)
# Feynman rule: i dF_W (-pbar^2) gbar  =>  Pi_ct = -dF_W pbar^2 gbar ; per doublet dF_W = -(1/3)(1/2) g^2
dF = -sp.Rational(1, 3) * sp.Rational(1, 2)
print('  KSW counterterm per doublet (g^2/16pi^2):', -dF * p2, '; sum with BMHV - NDR:', sp.simplify(dPi(0, 0) / 2 - dF * p2))

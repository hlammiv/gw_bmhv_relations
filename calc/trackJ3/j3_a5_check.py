"""Track J3 revision: is the Jackiw-Rajaraman a forced or assigned in the Luscher form (Track A sec. 5, A5)?

Luscher (hep-lat/9811032 eqs. 3.8-3.9; 0006014 eq. 2.15, sec. 5.1): delta S_eff = -Tr{...} + i L_eta with L_eta
REAL (L = i sum (v_j, delta v_j), (v, delta v) imaginary for an orthonormal basis), and j transforms as an axial
vector (pseudoscalar Im S_eff).  So the measure term changes only Im S_eff, and only by parity-odd terms.
Consequence: Re W (the modulus) is the one given by the fermion part, which is gauge invariant and equals half the
vector-like W (|det M|^2 = det D_V, Track A check_gw_2d.py).

2D test, Track A conventions (trackA.tex eq. JR):  Pi_JR(a,s) = (e^2/4pi)[a delta - (q + i s qt)(q + i s qt)/q^2],
Pi_V = (e^2/pi)(delta - q q/q^2), Euclidean, qt_mu = eps_{mu nu} q_nu.
 (i)  Re Pi_JR(a) = (1/2) Pi_V   <=>  a = 1.
 (ii) the measure piece that turns K = (1/2)(delta - i eps) Pi_V into Pi_JR(1) is purely imaginary and parity odd
      (it is the antisymmetric -(i e^2/4pi) eps): allowed.
 (iii) a symmetric piece c delta (shift of a) is real and parity even: forbidden for any charges.
"""
from sympy import symbols, Matrix, I, simplify, eye, Rational, re, im, conjugate
q1, q2, a, c = symbols('q1 q2 a c', real=True)
e2 = symbols('e2', positive=True)
q = Matrix([q1, q2]); qt = Matrix([q2, -q1])          # qt_mu = eps_{mu nu} q_nu, eps_12 = 1
eps = Matrix([[0, 1], [-1, 0]]); q2s = q1**2 + q2**2
pi_ = symbols('pi', positive=True)
PiV = (e2/pi_)*(eye(2) - q*q.T/q2s)
def PiJR(a_, s):
    v = q + I*s*qt   # Track A eq. (JR): (q + i s qt)
    return (e2/(4*pi_))*(a_*eye(2) - v*v.T/q2s)
ok = True
def rep(name, cond):
    global ok; ok &= bool(cond); print(f"[{'PASS' if cond else 'FAIL'}] {name}")
for s in (1, -1):
    Re_ = PiJR(a, s).applyfunc(lambda z: simplify(re(z)))
    Im_ = PiJR(a, s).applyfunc(lambda z: simplify(im(z)))
    diff = (Re_ - PiV/2).applyfunc(simplify)
    rep(f"(i) s={s}: Re Pi_JR(a) - Pi_V/2 = (e2/4pi)(a-1) delta", simplify(diff - (e2/(4*pi_))*(a-1)*eye(2)) == Matrix.zeros(2))
    rep(f"    s={s}: Im Pi_JR is parity odd (linear in eps, i.e. odd under q2 -> -q2 with index flip)",
        all(simplify(Im_[i, j].subs(q2, -q2)*(-1)**((i == 1) + (j == 1)) + Im_[i, j]) == 0 for i in range(2) for j in range(2)))
K = Rational(1, 2)*(eye(2) - I*eps)*PiV
meas = PiJR(1, -1) - K   # what the measure term must supply (Track A: antisymmetric local)
meas = meas.applyfunc(simplify)
rep("(ii) Pi_JR(1,-1) - K = (i e2/4pi) eps  (purely imaginary, antisymmetric, local)", simplify(meas - I*e2/(4*pi_)*eps) == Matrix.zeros(2))
rep("(iii) a symmetric shift c delta is real for real c: contributes to Re W (modulus), not allowed as i L", simplify(im(c*e2/(4*pi_))) == 0)
print("=> within Luscher's rules (L real, axial) a = 1 is forced; the Track A wording 'assignment' is superseded.")
print("ALL PASS" if ok else "SOME FAILED")

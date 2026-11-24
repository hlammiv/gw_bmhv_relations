"""Track J3, 2D check (chiral Schwinger model, charges yR on P_R, yL on P_L of one Dirac field).

Objects (all kernels of currents j_mu = dW/dA_mu, W = -ln det, units 1/(4 pi)):
  j_BMHV   : BMHV current.  Mode lemma: j_BMHV = j(massless) - [heavy chiral-mass loop]_{m^0}.
  j_F      : Luscher's fermion part, continuum: covariant current = sum_chi of the current y_chi gamma P_chi
             in a vector-like, gauge-invariantly (Pauli-Villars) regulated Dirac fermion of charge y_chi.
             j_F = j(massless) - [heavy vector-mass loop, P_chi on the current]_{M^0}.
  j_star   = j_BMHV - j_F = [vector heavy]_{m^0} - [chiral heavy]_{m^0}   (massless integrands identical).
Curvature of j_F:  F(eta,zeta) = delta_eta L_zeta - delta_zeta L_eta, L_eta = int eta.j_F; at this order it is the
antisymmetric part of the two-point kernel and comes from moving g5 between the two vertices (slot difference),
again a difference of heavy integrands only.
"""
from j3lib import Engine
from sympy import Symbol, simplify, Rational, I, Matrix, expand, factor

E = Engine(2)
R = E.R
yR, yL = E.yR, E.yL
Q = E.add(E.scal(yR, E.PR), E.scal(yL, E.PL))
one = E.one
p = [Symbol('p0'), Symbol('p1')]
eps = [[0, 1], [-1, 0]]

def ker2(mu, nu, which):
    if which == 'chiral':
        raw = E.kernel(Q, [Q], mu, [nu], [0], 0)
    elif which == 'vector':
        raw = E.kernel(E.scal(yR, E.PR), [E.scal(yR, one)], mu, [nu], [0], 0) + \
              E.kernel(E.scal(yL, E.PL), [E.scal(yL, one)], mu, [nu], [0], 0)
    return raw

print("== 2D, units 1/(4 pi); kernel j*_mu = K_{mu nu} A_nu")
Kst = Matrix(2, 2, lambda m, n: E.to_sympy(E.integrate(ker2(m, n, 'vector') - ker2(m, n, 'chiral'), 0)))
print("j*  K_{mu nu} =", Kst.applyfunc(factor))
# decompose into delta and eps parts
dpart = factor((Kst[0, 0] + Kst[1, 1]) / 2)
epart = factor((Kst[0, 1] - Kst[1, 0]) / 2)
print("  delta part:", dpart, "   eps part (coefficient of eps_{mu nu}):", epart)
yr, yl = Symbol('yR'), Symbol('yL')
ok1 = simplify(dpart + (yr - yl) ** 2) == 0
ok2 = simplify(epart - I * (yr ** 2 - yl ** 2)) == 0 or simplify(epart + I * (yr ** 2 - yl ** 2)) == 0
print(f"[{'PASS' if ok1 else 'FAIL'}] j*_even = -(yR-yL)^2 delta_(mu nu) A_nu  (1/4pi)  <=> j*_even = -delta/delta A [(1/8pi)(yR-yL)^2 int A^2]")
print(f"[{'PASS' if ok2 else 'FAIL'}] j*_odd = +-i (yR^2-yL^2) eps_(mu nu) A_nu (1/4pi): proportional to the 2D anomaly polynomial")

# curvature of j_F: slot difference.  K^F_{mu nu} - K^F_{nu mu} = -( [vec, g5-slot mu] - [vec, g5-slot nu] )_{M^0}
# implement: for chirality R, j_F kernel heavy part = kernel(yR P_R, [yR]) ; transposed (projector on the leg) = kernel(yR, [yR P_R])
def slotdiff(mu, nu):
    a = E.kernel(E.scal(yR, E.PR), [E.scal(yR, one)], mu, [nu], [0], 0) + E.kernel(E.scal(yL, E.PL), [E.scal(yL, one)], mu, [nu], [0], 0)
    b = E.kernel(E.scal(yR, one), [E.scal(yR, E.PR)], mu, [nu], [0], 0) + E.kernel(E.scal(yL, one), [E.scal(yL, E.PL)], mu, [nu], [0], 0)
    return E.to_sympy(E.integrate(a - b, 0))
# heavy kernel with P on the leg = transpose of the kernel with P on the current (relabel mu<->nu, p -> -p; at degree 0 no p)
Dslot = Matrix(2, 2, lambda m, n: slotdiff(m, n))
# K^F(mu,nu) - K^F(nu,mu) = -(heavy(mu,nu) - heavy(nu,mu)) = -Dslot  (massless parts identical)
curv = (-Dslot).applyfunc(factor)
print("antisymmetric part of j_F kernel, K^F_{mu nu}-K^F_{nu mu} =", curv)
c01 = factor(curv[0, 1])
print("  curvature F(eta,zeta) = int eta_mu zeta_nu (K^F_{nu mu} - K^F_{mu nu}) ; coefficient of eps_{mu nu}:", factor(-c01))
# j* must cancel it: antisym part of j* kernel = - antisym part of j_F kernel (j_BMHV integrable => symmetric kernel)
ok3 = simplify((Kst[0, 1] - Kst[1, 0]) + curv[0, 1]) == 0
print(f"[{'PASS' if ok3 else 'FAIL'}] antisym(j*) = -antisym(j_F): j_BMHV = j_F + j* has a symmetric (integrable) kernel")
# ratio check: the slot difference must equal 2 x eps-part of j*, i.e. covariant current = consistent + BZ with BZ = 1/2 of slot diff
print("== summary 2D: j* = -(1/4pi)(yR-yL)^2 A_mu  +  (eps part) ; Track A: counterterm (e^2/8pi) sum (c+ - c-)^2 int A^2,")
print("   antisymmetric K = -(i e^2/4pi) eps per Weyl fermion (Track A sec. Luscher form).")

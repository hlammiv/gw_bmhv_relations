"""Track J3: routing independence of the heavy-integrand differences (loop momentum k -> k + p + 2q), 4D three-point.
The differences used for j* and for the curvature are convergent, so they must not depend on the routing."""
import itertools
from j3lib import Engine
from sympy import simplify
E = Engine(4); one = E.one; yR, yL = E.yR, E.yL
Q = E.add(E.scal(yR, E.PR), E.scal(yL, E.PL))
shift = [E.ext[0][a] + 2 * E.ext[1][a] for a in range(4)]
def Hvec(mu, nus, slot, sh):
    tot = E.R(0)
    for y, P in ((yR, E.PR), (yL, E.PL)):
        yy, yP = E.scal(y, one), E.scal(y, P)
        tot += E.kernel(yP if slot == -1 else yy, [yP if j == slot else yy for j in range(2)], mu, nus, [0, 1], 1, shift=sh)
    return tot
bad = 0
for mu, nu, rho in itertools.product(range(4), repeat=3):
    for sh in (None, shift):
        hmu, hnu = Hvec(mu, [nu, rho], -1, sh), Hvec(mu, [nu, rho], 0, sh)
        hch = E.kernel(Q, [Q, Q], mu, [nu, rho], [0, 1], 1, shift=sh)
        v = (E.to_sympy(E.integrate(hmu - hch, 1)), E.to_sympy(E.integrate(hmu - hnu, 1)))
        if sh is None: v0 = v
    if simplify(v[0] - v0[0]) != 0 or simplify(v[1] - v0[1]) != 0: bad += 1
print(f"[{'PASS' if bad == 0 else 'FAIL'}] j* and slot-difference kernels unchanged under k -> k + p + 2q ({bad} components differ of 64)")

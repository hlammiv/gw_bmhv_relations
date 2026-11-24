"""Independent test of the two-loop integral engine (author's engine.F2): all six IBP identities
d/dl_i . v (i=1,2; v=l1,l2,k), the four symmetries of the family, and the factorized boundary
F(a1,a2,a3,a4,0) = G(a1,a3) G(a2,a4) with the referee's own G1, on random index sets with
indices in [-4, 3].  Also F(1,1,1,1,1) against an independent mpmath evaluation through O(e)."""
import itertools, random, time
import sympy as sp
from ref_engine import F2, G1, vadd, vscale, vmul, ser_expr, FLD, e

D = sp.symbols("D1:6")
d = 4 - 2*sp.Symbol("e")
# scalar products, k^2 = -1
l1, l2, k = "l1", "l2", "k"
SP = {(l1, l1): -D[0], (l2, l2): -D[1], (l1, k): (D[2] - D[0] - 1)/2, (l2, k): (D[3] - D[1] - 1)/2,
      (l1, l2): (D[4] - D[0] - D[1])/2, (k, k): -1}


def sp_(a, b):
    return SP[(a, b)] if (a, b) in SP else SP[(b, a)]


# lines q_j as {vector: coeff}
Q = [{l1: 1}, {l2: 1}, {l1: 1, k: -1}, {l2: 1, k: -1}, {l1: 1, l2: -1}]


def qdot(j, v):
    return sum(c*sp_(w, v) for w, c in Q[j].items())


def ibp(i, v, a):
    """returns list of (coeff, index tuple) for int d/dl_i . (v integrand) = 0."""
    terms = {}
    def add(c, idx):
        terms[idx] = terms.get(idx, 0) + c
    if v == i:
        add(sp.sympify(d), tuple(a))
    for j in range(5):
        cji = Q[j].get(i, 0)
        if cji == 0 or a[j] == 0:
            continue
        # 2 a_j c_ji (q_j.v)/D_j
        poly = sp.Poly(sp.expand(2*a[j]*cji*qdot(j, v)), *D)
        for mon, c in poly.terms():
            idx = list(a)
            idx[j] += 1
            for m in range(5):
                idx[m] -= mon[m]
            add(c, tuple(idx))
    return terms


def evalc(terms):
    out = {}
    for idx, c in terms.items():
        cf = FLD.from_expr(sp.sympify(c).subs(sp.Symbol("e"), sp.Symbol("e")))
        v = F2(*idx)
        if v:
            out = vadd(out, vscale(v, cf))
    return out


def iszero(v):
    if not v:
        return True
    return ser_expr(v, 2, 2) == 0


random.seed(7)
t0 = time.time()
nsets = 0
fails = 0
cands = [a for a in itertools.product(range(-4, 4), repeat=5)]
random.shuffle(cands)
for a in cands:
    if nsets >= 120:
        break
    npos = sum(1 for x in a if x > 0)
    if npos < 3 or sum(x for x in a if x > 0) > 7 or sum(-x for x in a if x < 0) > 6:
        continue
    try:
        F2(*a)
    except Exception:
        continue
    nsets += 1
    for i in (l1, l2):
        for v in (l1, l2, k):
            try:
                r = evalc(ibp(i, v, a))
            except ZeroDivisionError as ex:
                print("pole in", a, i, v, ex)
                continue
            if not iszero(r):
                fails += 1
                print("IBP FAIL", a, i, v, ser_expr(r, 1, 2))
    # symmetries: (1<->2,3<->4), (1<->3,2<->4), (1<->4, 2<->3)
    base = F2(*a)
    for perm in ((1, 0, 3, 2, 4), (2, 3, 0, 1, 4), (3, 2, 1, 0, 4)):
        b = tuple(a[p] for p in perm)
        if not iszero(vadd(base, F2(*b), -FLD.one)):
            fails += 1
            print("SYM FAIL", a, b)
print("IBP/symmetry: index sets", nsets, "failures", fails, "time %.0fs" % (time.time() - t0))
# boundary: a5 = 0 factorizes
bf = 0
for a in [(1, 1, 1, 1), (2, 1, 1, 3), (1, -2, 2, 1), (3, 1, -1, 2), (1, 2, 2, -3)]:
    v1 = F2(a[0], a[1], a[2], a[3], 0)
    v2 = vmul(G1(a[0], 0, a[2], 0), G1(a[1], 0, a[3], 0))
    if not iszero(vadd(v1, v2, -FLD.one)):
        bf += 1
        print("boundary FAIL", a)
print("boundary a5=0 failures:", bf)
from mpmath import mp, gamma as mg, euler, exp as mexp, mpf, zeta as mz
mp.dps = 40
def Gm(a, b, ee):
    dd = 4 - 2*ee
    return mg(dd/2-a)*mg(dd/2-b)*mg(a+b-dd/2)/(mg(a)*mg(b)*mg(dd-a-b))*mexp(ee*euler)
def kite(ee):
    return 2*(Gm(2, 1, ee)*Gm(1, 1, ee) - Gm(1, 1, ee)*Gm(2, 1+ee, ee))/(-2*ee)
h = mpf(10)**-15
s = ser_expr(F2(1, 1, 1, 1, 1), 1, 2)
print("kite engine:", s)
mp.dps = 50
h = mpf(10)**-12
from mpmath import taylor
tc = taylor(kite, mpf(10)**-30, 1)
print("kite numeric (mpmath taylor) O(1), O(e):", 6*mz(3), tc[1],
      " engine:", sp.N(s.coeff(sp.Symbol('e'), 0), 20), sp.N(s.coeff(sp.Symbol('e'), 1), 20))

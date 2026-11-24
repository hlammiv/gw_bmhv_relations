"""test the Davydychev tensor formula (as used in integ.py) against scalar reductions, full d, Minkowski"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
from integ import *
kk, kp, pp = sp.symbols('kk kp pp')
dot = {('kb','kb'): kk, ('kb','p'): kp, ('p','kb'): kp, ('p','p'): pp}
def scal(a, b):
    # e^{g ep} int 1/((l^2)^a ((l-k)^2)^b), Minkowski, as (-k^2)^{d/2-a-b} * G over base
    if a <= 0 or b <= 0: return 0
    num = gr(d/2-a)*gr(d/2-b)*gr(a+b-d/2); den = sp.gamma(a)*sp.gamma(b)*gr(d-a-b)
    return (-1)**(a+b)*num/den*(-kk)**(2-a-b)
def rhs(slots, a, b):
    n = len(slots); r = 0
    for j in range(n//2+1):
        S = pairings_sum(slots, j, 1, trace=d, dot=dot)
        r += (-sp.Rational(1,2))**j*c_inner(n,j,a,b)*S*(-kk)**(2-a-b+j)
    return (-1)**(a+b)*r
ok = True
for a, b in [(1,1),(2,1),(1,2),(2,2)]:
    # l.l : g-contraction n=2
    lhs = scal(a-1, b)
    r = rhs([('G',1),('G',0)], a, b)
    ok &= sp.simplify(lhs - r) == 0
    # (l.k)^2 with l.k = (l^2 + k^2 - (l-k)^2)/2 : expand
    def lk_pow(n):
        e = sp.Integer(0)
        x, y = sp.symbols('x y')   # x = l^2, y = (l-k)^2
        poly = sp.Poly(sp.expand(((x + kk - y)/2)**n), x, y)
        for (i, j), c in poly.terms():
            e += c*scal(a-i, b-j)
        return e
    for n in (1,2,3,4):
        lhs = lk_pow(n); r = rhs([('V','kb')]*n, a, b)
        z = sp.simplify(lhs - r); ok &= z == 0
        if z != 0: print('fail', a, b, n, z)
    # (l.l)(l.k)^2
    x, y = sp.symbols('x y')
    poly = sp.Poly(sp.expand(x*((x + kk - y)/2)**2), x, y)
    lhs = sum(c*scal(a-i, b-j) for (i,j), c in poly.terms())
    r = rhs([('G',1),('G',0),('V','kb'),('V','kb')], a, b)
    z = sp.simplify(lhs-r); ok &= z == 0
    if z != 0: print('fail l2 lk2', a, b, z)
print('davydychev tests pass:', ok)

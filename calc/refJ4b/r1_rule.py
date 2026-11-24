#!/usr/bin/env python3
"""refJ4b r1: referee's independent recomputation of the photon mode rule (claim B9, J4/J4b).

Nothing from calc/trackJ4b/pj_lib.py, calc/trackJ4, calc/trackH or calc/refJ4 is imported or copied.
Traces: FORM trace4 (r0_traces.frm -> r0_traces.out), parsed here.
Inner d-dim bubbles: Feynman parameter + shift + d-dim symmetric integration, the moments of the
4D-projected loop momentum taken from the Gaussian generating function
  E[exp(a u + b v + c w)] = (1-2c)^-2 exp((a^2 pp + 2ab kp + b^2 kk)/(2(1-2c)))   (u=l'.p, v=l'.kbar, w=lbar'^2)
divided by d(d+2)...  (sphere average), Beta-function x integral.
Outer: 4D (or 4-2*delta) angular average + Euclidean radial formula at fixed mode mass mu = 1.
Conventions: Minkowski, khat^2 = h = -mu^2, measure e^{eps gE} d^dl/(i pi^{d/2}); overall
e^{eps gE}Gamma(1+eps)Gamma(1-eps)^2/Gamma(1-2eps) = 1+O(eps^2) dropped (at most simple poles in c_j, checked).
N = p_mu p_nu Pi^{mu nu}/pbar^4 = -1/2 (two-loop integral)/pp^2 ; G normalised with the -1/2, so N = -sum c_j/(1+j).
"""
import re, sys, time
import sympy as sp
from math import comb, factorial

T0 = time.time()
def say(*a): print(*a, flush=True)
e, dl, xi, t = sp.symbols('eps delta xi t')
kk, kl, kp, ll, lp, pp = sp.symbols('kk kl kp ll lp pp')
u, v, w, y = sp.symbols('u v w y')
d = 4 - 2*e
h = sp.Integer(-1)                       # khat^2 at mu = 1
gx = 1 - xi

# ---------- FORM traces ----------
txt = open('r0_traces.out').read()
TR = {}
for name, body in re.findall(r'(\w+)=\s*([^;]+);', txt):
    TR[name] = sp.sympify(body.replace('^', '**').replace('\n', ''), locals=dict(kk=kk, kl=kl, kp=kp, ll=ll, lp=lp, pp=pp))

def Gr(n, z):
    """Gamma(n+z)/Gamma(1+z), n integer"""
    r = sp.Integer(1)
    if n >= 1:
        for i in range(1, n): r *= (i + z)
    else:
        for i in range(n, 1): r /= (i + z)
    return r

# ---------- Gaussian moments of the 4D projection ----------
_gm = {}
def gauss(a, b, c, X, Y, XX, XY, YY):
    """E[(l.X)^a (l.Y)^b (lbar^2)^c] for a 4D Gaussian with covariance gbar; X.X=XX etc."""
    key = (a, b, c, XX, XY, YY)
    if key in _gm: return _gm[key]
    if (a + b) % 2: return 0
    n = (a + b)//2
    A, B = sp.symbols('A B')
    Q = sp.expand(((A**2*XX + 2*A*B*XY + B**2*YY)/2)**n)
    coef = sp.Poly(Q, A, B).coeff_monomial(A**a*B**b)
    r = sp.Rational(factorial(a)*factorial(b)*factorial(c)*2**c*comb(n + 1 + c, c), factorial(n))*coef
    # c-part: [C^c](1-2C)^{-2-n} = 2^c binom(n+1+c, c), times c! from the derivative
    _gm[key] = sp.expand(r)
    return _gm[key]

# ---------- inner massless bubble ----------
def bubble(poly, A, B, al, be):
    """int e^{eps gE} d^dl/(i pi^{d/2}) poly(lp,kl,ll) / [(l^2)^A ((l-E)^2)^B],  E = al*k + be*p (k d-dim).
    returns {e_int: coeff}: coeff * (-E^2)^(e_int - eps)."""
    if A <= 0 or B <= 0: return {}
    Ep = al*kp + be*pp; Ek = al*kk + be*kp; EE = al**2*kk + 2*al*be*kp + be**2*pp
    sub = {lp: u + y*Ep, kl: v + y*Ek, ll: w + 2*y*(al*v + be*u) + y**2*EE}
    P = sp.Poly(sp.expand(poly.subs(sub, simultaneous=True)), u, v, w, y)
    N = A + B
    out = {}
    for (a, b, c, m), C in P.terms():
        if (a + b) % 2: continue
        s = (a + b)//2 + c
        mom = gauss(a, b, c, 'p', 'k', pp, kp, kk)
        den = sp.Integer(1)
        for i in range(s): den *= (d + 2*i)
        val = (sp.Integer(-1)**(N + s) * Gr(s + 2, -e)/Gr(2, -e) * Gr(N - s - 2, e)
               * Gr(A + 2 + s - N, -e) * Gr(B + m + 2 + s - N, -e) / Gr(N + m + 4 + 2*s - 2*N, -2*e)
               / (factorial(A - 1)*factorial(B - 1)))
        ei = 2 + s - N
        out[ei] = out.get(ei, 0) + C*mom*val/den
    return out

# ---------- outer 4D integral at fixed mode ----------
def outer(poly, C, j, D):
    """int d^D kbar/(i pi^{D/2}) poly(kk,kp,pp) (-k^2)^(-C - j eps), -k^2 = 1 - kk; Gamma(1+j eps+delta)/Gamma(1+j eps) dropped."""
    res = 0
    P = sp.Poly(sp.expand(poly), kk, kp)
    for (a, b), c in P.terms():
        if b % 2: continue
        i = b//2
        ang = sp.Integer(sp.factorial2(2*i - 1)) if i > 0 else sp.Integer(1)
        for r in range(i): ang /= (D + 2*r)
        S = a + i
        g1 = sp.Integer(1)
        for q in range(S): g1 *= (D/2 + q)
        res += c*ang*pp**i * sp.Integer(-1)**S * g1 * Gr(C - S - 2, j*e + (2 - D/2)) / Gr(C, j*e)
    return res

def taylor(base_pow, lin, order):
    """(B + t*lin + t^2 pp)^(-base_pow) = sum_j binom(-a,j)(t lin + t^2 pp)^j B^(-a-j) -> list of (poly(t), power)"""
    res = []
    for j in range(order + 1):
        pj = sp.expand((t*lin + t**2*pp)**j)
        pj = sum(pj.coeff(t, q)*t**q for q in range(order + 1))
        if pj != 0: res.append((sp.binomial(-base_pow, j)*pj, base_pow + j))
    return res

def scale_p(expr):
    return sp.expand(expr.subs({kp: t*kp, lp: t*lp, pp: t**2*pp}, simultaneous=True))

def hard(num, aK, aKP, aL, aLP, aQ, order, D=sp.Integer(4)):
    """hard region coefficient of t^order: inner bubble at external k, outer at fixed mu (j=1)."""
    numt = scale_p(num)
    tot = 0
    for pK, bK in taylor(aKP, 2*kp, order):
        for pL, bL in (taylor(aLP, 2*lp, order) if aLP else [(sp.Integer(1), 0)]):
            ex = sp.expand(numt*pK*pL).coeff(t, order)
            if ex == 0: continue
            Kp = aK + bK; Lp = aL + bL
            for ei, cf in bubble(ex, Lp, aQ, 1, 0).items():
                # K^{-Kp} = (-1)^Kp (-k^2)^{-Kp}; bubble (-k^2)^{ei - eps}
                tot += sp.Integer(-1)**Kp * outer(cf, Kp - ei, 1, D)
    return tot

def kavg(poly, D):
    """average over kbar directions of a polynomial in kl, kp (4D, dim D)."""
    P = sp.Poly(sp.expand(poly), kl, kp)
    res = 0
    for (a, b), c in P.terms():
        if (a + b) % 2: continue
        n = (a + b)//2
        A, B = sp.symbols('A B')
        Q = sp.expand(((A**2*ll + 2*A*B*lp + B**2*pp)/2)**n)
        mom = sp.Poly(Q, A, B).coeff_monomial(A**a*B**b)*sp.Rational(factorial(a)*factorial(b), factorial(n))
        den = sp.Integer(1)
        for r in range(n): den *= (D + 2*r)
        res += c*mom*kk**n/den
    return sp.expand(res)

def fixed1(num, aK, aKP, order, D):
    """one-loop fixed-mode integral of num/(K^aK KP^aKP), coefficient of t^order, j=0."""
    numt = scale_p(num)
    tot = 0
    for pK, bK in taylor(aKP, 2*kp, order):
        ex = sp.expand(numt*pK).coeff(t, order)
        if ex == 0: continue
        Kp = aK + bK
        tot += sp.Integer(-1)**Kp*outer(ex, Kp, 0, D)
    return tot

def ser(x, n=0):
    return sp.expand(sp.series(sp.cancel(sp.together(x)), e, 0, n + 1).removeO())
def nice(x): return sp.collect(sp.expand(x), e, sp.factor)
def dlim(x, lab):
    x = sp.cancel(sp.together(x))
    res = sp.cancel(sp.limit(dl*x, dl, 0))
    if res != 0: say('   delta-pole in', lab, ':', sp.factor(res))
    return sp.cancel(sp.limit(x - res/dl, dl, 0)), res

Dd = 4 - 2*dl
# ================= one-loop inputs =================
yv = sp.limit(sp.cancel(h*(TR['Yg']*sp.Integer(-1)**3*outer(sp.Integer(1), 3, 0, Dd)
                    - gx*sp.Integer(-1)**4*outer(TR['Yx'], 4, 0, Dd))), dl, 0)
yv = sp.factor(yv)
say('[0] fermion fixed-mode Ward constant y =', yv, ' -> c_f = -y =', sp.factor(-yv), '(Paper I/II: (5+xi)/6)')
cs = -xi/e
cf = sp.factor(-yv)
# self-energy pole check: Sigma(k) = int [ g^s l g_s - (1-xi) qslash lslash qslash/q^2 ]/(l^2 q^2), proj tr[kslash .]/(4 kk)
# numerators (4D): g^s l g_s -> -2 l : tr[k l]/4 = kl ; gauge: tr[k q l q]/4 = 2 kq lq - kl qq with q=k-l
qq = kk - 2*kl + ll; kq = kk - kl; lq = kl - ll
sig = bubble(-2*kl, 1, 1, 1, 0); sigx = bubble(-gx*(2*kq*lq - kl*qq), 1, 2, 1, 0)
pole = 0
for dct in (sig, sigx):
    for ei, cf_ in dct.items():
        pole += sp.limit(e*cf_, e, 0)*(-(kk + h))**ei      # (-k^2)^{ei} at d=4
pole = sp.factor(sp.cancel(pole/kk))
say('[0] Sigma pole residue (coefficient of kslash-bar, x eps) =', pole, ' ; c_s used = -xi/eps (Z2-1 at one loop, units a)')

# one-loop photon fixed mode and massless
G1 = fixed1(h*4*pp, 1, 1, 4, Dd)
c0g, _ = dlim(-sp.Rational(1, 2)*G1/pp**2, 'one-loop photon')
say('[0] one-loop photon fixed-mode c0 =', sp.factor(c0g), ' -> N1 = -c0 =', sp.factor(-c0g))
# massless one-loop p.Pi.p without defect identity: -1/2 int tr[p (l+p) p l]/(l^2 (l+p)^2)/pp^2
trV1 = 4*(2*lp*(lp + pp) - pp*(ll + lp))          # tr[p (l+p) p l] = 4[2 p.(l+p) p.l - p^2 (l+p).l]
b1 = bubble(trV1, 1, 1, 0, -1)
N1m = sum(cf_*(-pp)**ei for ei, cf_ in b1.items())
N1m = ser(-sp.Rational(1, 2)*N1m/pp**2)
say('[0] massless one-loop N1 (no defect identity; (-p^2)^-eps -> 1) =', N1m)

# ================= hard regions =================
pieces = {}
defs = {
    'V':  [(h*TR['Vg'], 1, 1, 1, 1, 1), (-gx*h*TR['Vx'], 1, 1, 1, 1, 2)],
    'Sa': [(h*TR['Sag'], 2, 1, 1, 0, 1), (-gx*h*TR['Sax'], 2, 1, 1, 0, 2)],
    'Sb': [(h*TR['Sbg'], 1, 2, 0, 1, 1), (-gx*h*TR['Sbx'], 1, 2, 0, 1, 2)],
}
say('\n[1] hard regions, p^4 coefficient (c1, normalised -1/2):')
for nm, lst in defs.items():
    s4 = sum(hard(*it, order=4) for it in lst)
    c1 = ser(-sp.Rational(1, 2)*s4/pp**2)
    pieces[nm] = (0, c1)
    say('   %-3s c1 = %s   [%.0fs]' % (nm, nice(c1), time.time() - T0))
    chk = ser(-sp.Rational(1, 2)*s4/pp**2*e**2, 0)
    if chk.coeff(e, 0) != 0: say('   !! double pole in', nm)

# ================= soft region of V =================
s_tot = 0
for num, Kp in [(h*TR['Vg'], 3), (-gx*h*TR['VxS'], 4)]:
    nav = kavg(num, Dd)                    # polynomial in kk, lp, ll, pp
    for ei, cf_ in bubble(nav, 1, 1, 0, -1).items():
        part = sp.expand(cf_*(-pp)**ei)    # (-p^2)^{-eps} kept aside
        s_tot += sp.Integer(-1)**Kp*outer(part, Kp, 0, Dd)
c0s, _ = dlim(-sp.Rational(1, 2)*s_tot/pp**2, 'V soft')
c0s = ser(c0s)
pieces['Vsoft'] = (c0s, 0)
say('   V soft c0 =', nice(c0s), '  ; y*N1 =', sp.factor(yv*N1m), ' ; c_f/3 =', sp.factor(cf/3))

# ================= counterterm defects =================
Ia = fixed1(h*4*pp, 1, 1, 4, Dd); Ib = fixed1(h*h*4*pp, 1, 2, 4, Dd); Ic = fixed1(h*h*4*pp, 2, 1, 4, Dd)
cts, rs = dlim(-sp.Rational(1, 2)*cs*(-Ia + Ib + Ic)/pp**2, 'ct c_s')
ctf, rf = dlim(-sp.Rational(1, 2)*cf*(-3*Ia + Ib + Ic)/pp**2, 'ct c_f')
pieces['ct'] = (ser(cts + ctf), 0)
say('   ct defects c0 =', nice(ser(cts + ctf)), '  [c_s:', nice(ser(cts)), ', c_f:', nice(ser(ctf)), ']')

c0t = sum(x[0] for x in pieces.values()); c1t = sum(x[1] for x in pieces.values())
Nrule = ser(-c0t - c1t/2); Nlit = ser(-c0t - c1t)
say('\n[2] sum c1 =', nice(ser(c1t)), ' ; sum c0 =', nice(ser(c0t)))
say('    RULE N =', nice(Nrule), ' ; minus (17+5xi)/48 =', sp.simplify(Nrule - (17 + 5*xi)/48))
say('    literal =', nice(Nlit), ' ; minus (31+11xi)/72 =', sp.simplify(Nlit - (31 + 11*xi)/72))
two = ser(-pieces['Vsoft'][0] - (pieces['V'][1] + pieces['Sa'][1] + pieces['Sb'][1])/2)
say('    two-loop defect diagrams by the rule =', sp.factor(two))

# ================= mu^2 p^2 (power) terms =================
say('\n[3] mu^2 p^2 coefficients (t^2), normalised -1/2, /pp:')
dsum = 0
for nm, lst in defs.items():
    s2 = sum(hard(*it, order=2) for it in lst)
    d2 = ser(-sp.Rational(1, 2)*s2/pp, 0)
    dsum += d2
    say('   %-3s d1 = %s' % (nm, nice(d2)))
say('   V+Sa+Sb d1 =', nice(dsum))
Ia2 = fixed1(h*4*pp, 1, 1, 2, Dd); Ib2 = fixed1(h*h*4*pp, 1, 2, 2, Dd); Ic2 = fixed1(h*h*4*pp, 2, 1, 2, Dd)
for lab, cc, k3 in [('c_s', cs, -1), ('c_f', cf, -3)]:
    x2 = sp.cancel(-sp.Rational(1, 2)*cc*(k3*Ia2 + Ib2 + Ic2)/pp)
    res = sp.factor(sp.limit(dl*x2, dl, 0))
    say('   ct %s d0: delta-residue %s ; finite %s' % (lab, res, sp.factor(sp.limit(x2 - res/dl, dl, 0))))
say('\ndone %.0fs' % (time.time() - T0))

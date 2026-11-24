#!/usr/bin/env python3
"""Track J4b, k1: photon two-point function by the subtracted two-loop mode rule, independent second code.

Outputs: one-loop inputs (c_s from the pole of Sigma, c_f from the fixed-mode Ward defect, N1 of the photon),
         fixed-mode coefficients c0, c1 (p^4 term) of V hard, Sa+Sb hard, V soft, counterterm defects,
         rule and literal N, H2 check (pole at finite mu/p), the soft-term factorization ([C] of the J4 note),
         a delta-regulator check of the outer integrals, the p^2 mu^2 power term (outer UV), and the direct
         massless one-loop counterterm-defect value.
"""
import os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
from pj_lib import (eps, dl, xi, t, kk, kl, kp, ll, lp, pp, h, d, vec, tr, bubble, outer, taylor_den, tcoeff,
                    bfac_series, z2, avg_mono, gshift)

T0 = time.time()
def say(*a): print(*a, flush=True)
def ser(e, n=0): return sp.expand(sp.series(sp.together(e), eps, 0, n + 1).removeO())
def nice(e): return sp.collect(sp.expand(e), eps, sp.factor)

gx = 1 - xi
K, L, P = vec(k=1), vec(l=1), vec(p=1)
KP, LP, Q = vec(k=1, p=1), vec(l=1, p=1), vec(k=1, l=-1)     # q = k - l (photon)

# ======================= one-loop inputs =======================
# Sigma(k) (inner of Sa): int [gamma^s lslash gamma_s - (1-xi) qslash lslash qslash/q^2] /(l^2 q^2) = A kslash-bar
# project with tr[kslash .]/(4 kk)
numS_g = -2*tr([K, L])/4                 # gamma^s l gamma_s = -2 l
numS_x = -gx*tr([K, Q, L, Q])/4
resS = bubble(numS_g, 1, 1, (1, 0), None) + bubble(numS_x, 1, 2, (1, 0), None)
# result is coefficient*(-k^2)^(2-eps+e); pole part
cs_res = sum(sp.limit(eps*c, eps, 0) for c, e in resS)
cs_res = sp.factor(sp.expand(cs_res / kk))
say('[1] Sigma pole: coefficient of kslash-bar =', cs_res, '/eps   ->  c_s =', cs_res, '/eps  (target -xi/eps)')
cs = cs_res/eps

# fixed-mode one-loop fermion Ward defect at zero momentum (photon also at mass mu):
#  int d^4kbar khat^2 [gamma_s G gamma^s/Dk^3 - (1-xi) kslash G kslash /Dk^4] = y G ; projector tr[gamma_a . gamma^a]/16
#  tr[g_a g_s g^a g^s]/16 = -2 ; tr[g_a k g^a k]/16 = -kk/2
y_int = h*(-2*(-1)**3*outer(sp.Integer(1), 3, 0) - gx*(-sp.Rational(1, 2))*(-1)**4*outer(kk, 4, 0))
y = sp.factor(sp.limit(y_int, dl, 0))
cf = sp.factor(-y)
say('[1] fixed-mode fermion heavy-mode constant y =', y, '  ->  c_f = x^(1) = -y =', cf, '  (target (5+xi)/6)')

# one-loop photon: G1 = int d^4kbar khat^2 tr[pslash pslash]/(Dk Dkp), Taylor in p to t^4 ; N1 = -1/2 (-c0)
def oneloop_fixed(num_pp, dens):
    """num (already contains explicit p's), dens = dict {power of Dk: a, power of Dkp: b}; Taylor to t^4."""
    a, b = dens
    tot = 0
    for poly, bb in taylor_den(1, 2*kp, pp, b, 4):
        e = tcoeff(sp.expand(num_pp.subs({pp: t**2*pp, kp: t*kp}, simultaneous=True)) * poly, 4)
        if e != 0: tot += outer(e, a + bb, 0)*(-1)**(a + bb)
    return tot
G1 = oneloop_fixed(h*4*pp, (1, 1))
c0_g = sp.factor(sp.limit(-sp.Rational(1, 2)*G1/pp**2, dl, 0))
say('[1] fixed-mode one-loop photon: c0 =', c0_g, '   N1 = -c0 =', -c0_g, '  (target -1/3, Paper I -1/6 TrY^2 x 2)')

# ======================= two-loop defect integrands (own derivation) =======================
# each entry: (numerator, (Dk, Dkp, Dl, Dlp, Dq) powers); overall factor khat^2 = h included in numerator
terms = {
 'V':  [(h*(-2)*tr([P, LP, P, L]), (1, 1, 1, 1, 1)),
        (h*(-gx)*tr([Q, P, Q, LP, P, L]), (1, 1, 1, 1, 2))],
 'Sa': [(h*(-2)*tr([P, L, K, P]), (2, 1, 1, 0, 1)),
        (h*(-gx)*tr([P, Q, L, Q, K, P]), (2, 1, 1, 0, 2))],
 'Sb': [(h*(-2)*pp*tr([KP, LP]), (1, 2, 0, 1, 1)),
        (h*(-gx)*pp*tr([KP, Q, LP, Q]), (1, 2, 0, 1, 2))],
}

def hard(num, pw, order=4):
    """Hard region: Taylor in p to t^order at fixed mode, inner bubble exact in eps, outer 4D (D) integral.
    Returns (c0, c1) as rational functions (before the -1/2 normalisation)."""
    aK, aKP, aL, aLP, aQ = pw
    numt = sp.expand(num.subs({pp: t**2*pp, kp: t*kp, lp: t*lp}, simultaneous=True))
    tot = 0
    for polyK, bK in taylor_den(1, 2*kp, pp, aKP, order):          # Dkp = Dk + 2t kp + t^2 pp
        for polyL, bL in (taylor_den(1, 2*lp, pp, aLP, order) if aLP > 0 else [(sp.Integer(1), 0)]):
            e = tcoeff(numt*polyK*polyL, order)
            if e == 0: continue
            A = aK + bK                    # total power of Dk  (Dk^-A = (-1)^A (-Dk)^-A)
            a = aL + bL                    # power of Dl
            for coef, ee in bubble(e, a, aQ, (1, 0), None):
                # (-Dk)^{2 - eps + ee}  ->  outer exponent c = A - 2 - ee + eps
                tot += (-1)**A * outer(coef, A - 2 - ee, 1)
    return tot

def softV(num, pw):
    """Soft region of V (l ~ p): hard lines Dk, Dkp, Dq -> Dk at l = p = 0 in the hard lines;
    numerator qbar -> kbar; inner bubble over l with lines l, l+p exact; outer 4D (j = 0)."""
    aK, aKP, aL, aLP, aQ = pw
    # in num, q = k - l appears only in the hard photon numerator: leading power q -> k
    # (implemented by rebuilding the gauge numerator with K in place of Q)
    A = aK + aKP + aQ
    tot = 0
    for coef, ee in bubble(num, aL, aLP, (0, -1), None):     # E = -p : (l - E)^2 = (l + p)^2
        # coef * (-p^2)^{2-eps+ee}: keep (-pp)^(2+ee) explicitly, drop (-p^2)^-eps (finite result checked)
        c2 = sp.expand(coef*(-pp)**(2 + ee))
        tot += (-1)**A * outer(c2, A, 0)
    return tot

soft_terms = [(h*(-2)*tr([P, LP, P, L]), (1, 1, 1, 1, 1)),
              (h*(-gx)*tr([K, P, K, LP, P, L]), (1, 1, 1, 1, 2))]

def lim_dl(e, label):
    e = sp.together(e)
    pole = sp.simplify(sp.limit(dl*e, dl, 0))
    if pole != 0: say('   !! delta pole in', label, ':', pole)
    return sp.limit(e, dl, 0)

say('\n[2] fixed-mode coefficients of the p^4 term, normalised with -1/2 (N = -sum c0 - 1/2 sum c1):')
pieces = {}
for name in ['V', 'Sa', 'Sb']:
    s = sum(hard(n, pw) for n, pw in terms[name])
    pieces[name + ' hard'] = (0, lim_dl(-sp.Rational(1, 2)*s/pp**2, name))
    say('   %-8s c1 = %s   (%.0fs)' % (name + ' hard', nice(ser(pieces[name + ' hard'][1])), time.time() - T0))
s = sum(softV(n, pw) for n, pw in soft_terms)
pieces['V soft'] = (lim_dl(-sp.Rational(1, 2)*s/pp**2, 'V soft'), 0)
say('   V soft   c0 =', nice(ser(pieces['V soft'][0])))
# one-loop counterterm defects: h 4pp/(Dk Dkp) [c_s(-1 + h/Dkp + h/Dk) + c_f(-3 + h/Dkp + h/Dk)]
ct_s = cs*(-oneloop_fixed(h*4*pp, (1, 1)) + oneloop_fixed(h*h*4*pp, (1, 2)) + oneloop_fixed(h*h*4*pp, (2, 1)))
ct_f = cf*(-3*oneloop_fixed(h*4*pp, (1, 1)) + oneloop_fixed(h*h*4*pp, (1, 2)) + oneloop_fixed(h*h*4*pp, (2, 1)))
c0_cts = lim_dl(-sp.Rational(1, 2)*ct_s/pp**2, 'ct_s'); c0_ctf = lim_dl(-sp.Rational(1, 2)*ct_f/pp**2, 'ct_f')
pieces['ct defects'] = (c0_cts + c0_ctf, 0)
say('   ct defects c0 =', nice(ser(c0_cts + c0_ctf)), '   [c_s part:', nice(ser(c0_cts)), ', c_f part:', nice(ser(c0_ctf)), ']')

c0t = sum(p_[0] for p_ in pieces.values()); c1t = sum(p_[1] for p_ in pieces.values())
lem = 1   # e^{eps gE}/Gamma(1-eps) = 1 + O(eps^2); Bfac likewise; at most simple poles (checked below)
B = bfac_series()
Nrule = ser(B*(-c0t - c1t/2)); Nlit = ser(B*(-c0t - c1t))
c1h = ser(pieces['Sa hard'][1] + pieces['Sb hard'][1])
say('   Sa+Sb hard c1 =', nice(c1h))
say('   two-loop defect diagrams by the rule (V hard + Sa+Sb hard + V soft) =',
    nice(ser(B*(-(pieces['V soft'][0]) - (pieces['V hard'][1] + pieces['Sa hard'][1] + pieces['Sb hard'][1])/2))))
say('\n[3] RULE    N =', nice(Nrule), '   target (17+5xi)/48 ; difference', sp.simplify(Nrule - (17 + 5*xi)/48))
say('    LITERAL N =', nice(Nlit), '   J4 value (31+11xi)/72 ; difference', sp.simplify(Nlit - (31 + 11*xi)/72))
say('    eps^-2 in c1 total:', sp.simplify(ser(c1t*eps**2).coeff(eps, 0)), ' ; zeta2 in N:', Nrule.has(z2))

# ======================= soft-term factorisation ([C] of the J4 note) =======================
# soft = y * (d-dim one-loop photon defect bubble).  d-dim bubble: int lhat^2 tr[p p]/(l^2 (l+p)^2)
# computed here directly: <lhat^2> = n/d l'^2 after the 4D shift
n_ = -2*eps
# int (l'^2)/(-l'^2+Delta)^2 with (-1)^{2}: J = (-1)^{N+m} Gamma(m+d/2)Gamma(N-m-d/2)/(Gamma(d/2)Gamma(N)) B(1+e,1+e)
m, N_ = 1, 2; e_ = 2 - eps + m - N_
bub = (-1)**(N_ + m) * (2 - eps) * sp.gamma(N_ - m - 2 + eps) * sp.gamma(1 + e_)**2 / sp.gamma(2 + 2*e_) * n_/d
bub = sp.simplify(sp.series(bub*(-1), eps, 0, 1).removeO())   # (-p^2)^{1-eps} = -pp (-p^2)^{-eps}: coefficient of pp
N1_dim = sp.simplify(-sp.Rational(1, 2)*4*bub)
say('\n[4] d-dim one-loop photon defect: int lhat^2/(l^2(l+p)^2) =', bub, '* p^2 ;  N1 (massless) =', N1_dim,
    '; fixed-mode N1 = -c0 =', -c0_g)
say('    soft factorisation: y * N1 =', sp.factor(y*N1_dim), ' vs V soft c0 =', sp.factor(ser(pieces['V soft'][0])),
    ' ;  c_f/3 =', sp.factor(cf/3))

# ======================= H2: pole at finite mu/p =======================
# inner UV poles as exact functions of kbar, p; outer factors kept symbolic (Dk, Dkp)
Dk, Dkp = sp.symbols('Dk Dkp')
hh = sp.Symbol('hh')   # khat^2 symbolic here
def top_pole(num, ndeg_den):
    """UV pole residue of int num(l)/ (l^2)^{ndeg_den} at large l: keep top degree in l, average at d=4."""
    lam = sp.Symbol('lam')
    sc = sp.expand(num.subs({kl: lam*kl, lp: lam*lp, ll: lam**2*ll}, simultaneous=True))
    deg = sp.degree(sc, lam)
    assert deg == 2*ndeg_den - 4, (deg, ndeg_den)
    topp = sc.coeff(lam, deg)
    # rewrite in (u,v,w) and average with dim = 4
    Pp = sp.Poly(topp.subs({lp: sp.Symbol('u'), kl: sp.Symbol('v'), ll: sp.Symbol('w')}, simultaneous=True),
                 sp.Symbol('u'), sp.Symbol('v'), sp.Symbol('w'))
    r = 0
    for (i, j, k_), c in Pp.terms():
        am = avg_mono(i, j, k_, 4)
        if am is None: continue
        r += c*am[1]
    return sp.expand(r)
resV = top_pole(-2*tr([P, LP, P, L]), 3) + top_pole(-gx*tr([Q, P, Q, LP, P, L]), 4)
def bubble_pole(num, a, b, E, mE2):
    r = 0
    for c, ee in bubble(num, a, b, E, None):
        r += sp.limit(eps*c, eps, 0) * mE2**(2 + ee)
    return sp.expand(r)
resSa = bubble_pole(-2*tr([P, L, K, P]), 1, 1, (1, 0), -Dk) + bubble_pole(-gx*tr([P, Q, L, Q, K, P]), 1, 2, (1, 0), -Dk)
# Sb: shift l -> l - p : lines l (was l+p) and (k+p) - l (photon); E = k + p
QB = vec(k=1, p=1, l=-1)
resSb = (bubble_pole(-2*pp*tr([KP, L]), 1, 1, (1, 1), -Dkp) + bubble_pole(-gx*pp*tr([KP, QB, L, QB]), 1, 2, (1, 1), -Dkp))
tot_pole = hh*(resV/(Dk*Dkp) + resSa/(Dk**2*Dkp) + resSb/(Dk*Dkp**2))
ct_pole = cs_res*hh*4*pp/(Dk*Dkp)*(-1 + hh/Dkp + hh/Dk)
sub = {kk: Dk - hh, kp: (Dkp - Dk - pp)/2}
twol = sp.factor(sp.together(tot_pole.subs(sub, simultaneous=True)))
say('\n[5] H2: inner UV pole residue (x eps) of V:', sp.factor(resV), ' (times khat^2/(Dk Dkp))')
say('    V+Sa+Sb pole residue at finite mu/p =', twol)
say('    c_s counterterm defects pole residue =', sp.factor(ct_pole))
say('    sum =', sp.simplify(twol + ct_pole))

# ======================= checks: delta regulator, p^2 power term =======================
say('\n[6] p^2 (mu^2 p^2) coefficient of the hard region, outer integral with delta regulator:')
for name in ['V', 'Sa', 'Sb']:
    s2 = sum(hard(n, pw, order=2) for n, pw in terms[name])
    s2 = sp.together(-sp.Rational(1, 2)*s2/pp)
    say('   %-3s delta-pole residue:' % name, nice(ser(sp.limit(dl*s2, dl, 0))), '  finite:', nice(ser(sp.limit(s2 - sp.limit(dl*s2, dl, 0)/dl, dl, 0))))

# ======================= direct massless one-loop ct defects =======================
def hatbub(r, a, b):
    """int e^{eps gE} (khat^2)^r /((k^2)^a ((k+p)^2)^b), p 4D, coefficient of (-p^2)^{2-eps+r-a-b}, units Bfac."""
    Nn = a + b; m = r
    avg = sp.Integer(1)
    for i in range(r): avg *= (n_ + 2*i)/(d + 2*i)
    e = 2 - eps + m - Nn
    g1 = sp.Integer(1)
    for q in range(m): g1 *= (2 - eps + q)
    val = (sp.Integer(-1)**(Nn + m)/(sp.factorial(a - 1)*sp.factorial(b - 1)) * g1 * gshift(Nn - m - 2, eps)
           * gshift(b + 2 + m - Nn, -eps) * gshift(a + 2 + m - Nn, -eps) / gshift(a + b + 4 + 2*m - 2*Nn, -2*eps))
    return val*avg
I1 = hatbub(1, 1, 1)*(-1)            # (-p^2)^{1-eps} -> pp (dropping (-p^2)^-eps, see note)
I2 = hatbub(2, 1, 2)*(-1)            # (-p^2)^{1-eps} -> pp likewise
L_ = sp.Symbol('L')                  # L = log(-p^2/mu_R^2): (-p^2)^-eps = 1 - eps L
Qs = cs*4*(-I1 + 2*I2)*(1 - eps*L_); Qf = cf*4*(-3*I1 + 2*I2)*(1 - eps*L_)
Ndir_ct = ser(-sp.Rational(1, 2)*(Qs + Qf))
say('\n[7] direct massless one-loop ct defects: N_ct =', nice(Ndir_ct), '   J4/TrackH value (5-2xi)/9 ; diff',
    sp.simplify(Ndir_ct - (5 - 2*xi)/9))
say('    (c_s part', nice(ser(-sp.Rational(1, 2)*Qs)), '; c_f part', nice(ser(-sp.Rational(1, 2)*Qf)), ')')
say('    => two-loop defect diagrams, direct, from multi-code N: (17+5xi)/48 - N_ct =', sp.factor((17 + 5*xi)/48 - Ndir_ct))
say('\ndone in %.0fs' % (time.time() - T0))

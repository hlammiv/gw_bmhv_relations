"""Referee J5n, tier 1: own RG extraction and own conversion fit, applied to the worker's renormalized
functions as printed in calc/trackJ5n/analysis.out (data only; no worker code imported).
Conventions (from the note): R_X(a, xi, L), L = ln(-p^2/mu^2), mu d/dmu = -2 d_L + beta_a d_a + beta_xi d_xi,
beta_a = -2 a^2 (b0 + b1 a + b2 a^2), beta_xi = -xi gamma_T, beta_a/(2a) = gamma_Gt + gamma_T/2 - gamma_V.
Variants: (i) full; (ii) beta_xi d_xi dropped (to show it matters); (iii) per-function gauge dependence.
"""
import re, sys, sympy as sp
a, xi, L, ep, z3, CA, C2, S2 = sp.symbols('a xi L ep z3 CA C2 S2')
COL = {'CA': CA, 'S2': S2, 'CAS2': CA*S2, 'C2S2': C2*S2, 'S2^2': S2**2, 'CAS2^2': CA*S2**2, 'C2S2^2': C2*S2**2}
txt = open(sys.argv[1] if len(sys.argv) > 1 else '../trackJ5n/analysis.out').read().split('\n')
R = {}
cur = None
for i, l in enumerate(txt):
    m = re.search(r'\] ([BN]) (T|Gt|V) order (\d) (\S+): non-local', l)
    if m:
        cur = (m.group(1), m.group(2), int(m.group(3)), m.group(4)); continue
    if cur and 'finite' in l:
        e = sp.sympify(l.split(':', 1)[1], locals={'xi': xi, 'L': L, 'z3': z3})
        s, f, n, c = cur
        R.setdefault((s, f), 0)
        R[(s, f)] += a**n * COL[c] * e
        cur = None
for k in R: R[k] = sp.expand(1 + R[k])


def trunc(e, n=3):
    e = sp.expand(e)
    return sum(e.coeff(a, k) * a**k for k in range(0, n + 1))


def rg(s, use_bxi=True):
    gT = sum(sp.Symbol('gT%d' % n) * a**n for n in (1, 2, 3))
    # unknown gammas: solve order by order as polynomials in xi via L^0 coefficient
    g = {}
    b = {}
    out = {}
    gam = {f: 0 for f in ('T', 'Gt', 'V')}
    beta = 0
    checks = []
    for n in (1, 2, 3):
        # beta known through order a^n (needs b_{n-1} which needs gammas at order n... compute gammas first with beta through a^n)
        # beta_a at order a^{n+1}: -2 b_{n-1} a^{n+1}; enters R at order a^n only via d_a of order a^0 -> 0. So use beta through b_{n-2}.
        for f in ('T', 'Gt', 'V'):
            Rf = R[(s, f)]
            bxi = -xi * gam['T'] if use_bxi else 0
            expr = -2 * sp.diff(Rf, L) + beta * sp.diff(Rf, a) + bxi * sp.diff(Rf, xi) - gam[f] * Rf
            cn = sp.expand(trunc(expr, n).coeff(a, n))
            # cn - gamma_f^{(n)} * 1 = 0  -> gamma^{(n)} = L^0 part, rest must vanish
            gn = sp.expand(cn.subs(L, 0))
            rest = sp.expand(cn - gn)
            P = sp.Poly(rest, CA, C2, S2).as_dict()
            keep = {1: [(1,0,0),(0,0,1)], 2: [(1,0,1),(0,1,1),(0,0,2)], 3: [(1,0,2),(0,1,2)]}[n]
            checks.append((s, f, n, all(sp.simplify(P.get(m, 0)) == 0 for m in keep)))
            gam[f] = gam[f] + gn * a**n
        bn = sp.factor(-sp.expand((gam['Gt'] + gam['T'] / 2 - gam['V'])).coeff(a, n))
        b[n - 1] = bn
        beta = beta - 2 * a**2 * bn * a**(n - 1)
    return gam, b, checks


for s in 'BN':
    for ub in (True, False):
        gam, b, ch = rg(s, ub)
        print('==== scheme', s, 'with beta_xi d_xi' if ub else 'WITHOUT beta_xi d_xi')
        print('  higher-log consistency:', all(c[3] for c in ch), [c[:3] for c in ch if not c[3]])
        for f in gam: print('  gamma_%s =' % f, sp.collect(sp.factor_terms(sp.expand(gam[f])), a))
        for n in b: print('  b%d =' % n, sp.collect(sp.expand(b[n]), [CA, C2, S2]))
        b2 = sp.expand(b[2])
        for cc, nm in ((CA*S2**2, 'CAS2^2'), (C2*S2**2, 'C2S2^2')):
            print('   b2[%s] = %s' % (nm, sp.factor(b2.coeff(CA if cc.has(CA) else C2).coeff(S2, 2))))

# conversion fit: BMHV = e^{zT} T_N(a e^{2zg}, xi e^{zT}), Gt_B = e^{zc} Gt_N, V_B = e^{zc+zT/2+zg} V_N
cols = {1: [CA, S2], 2: [CA*S2, C2*S2, S2**2], 3: [CA*S2**2, C2*S2**2]}
zs = {}
def zsum(nm):
    return sum(sp.Symbol('%s_%d_%d' % (nm, n, i)) * a**n * c for n in cols for i, c in enumerate(cols[n]))
zT, zc, zg = zsum('zT'), zsum('zc'), zsum('zg')
def conv(f):
    RN = R[('N', f)]
    sub = RN.subs({a: a * sp.exp(2 * zg), xi: xi * sp.exp(zT)}, simultaneous=True)
    pref = {'T': sp.exp(zT), 'Gt': sp.exp(zc), 'V': sp.exp(zc + zT / 2 + zg)}[f]
    e = sp.series(pref * sub, a, 0, 4).removeO()
    return sp.expand(e - R[('B', f)])
D = {f: conv(f) for f in ('T', 'Gt', 'V')}
sol = {}
ok = True
for n in (1, 2, 3):
    for i, c in enumerate(cols[n]):
        unk = [sp.Symbol('%s_%d_%d' % (nm, n, i)) for nm in ('zT', 'zc', 'zg')]
        eqs = []
        resid = []
        for f in ('T', 'Gt', 'V'):
            e = sp.expand(D[f].subs(sol)).coeff(a, n)
            # pick colour c
            ec = sp.expand(e)
            P = sp.Poly(ec, CA, C2, S2)
            mon = sp.Poly(c, CA, C2, S2).monoms()[0]
            cf = P.as_dict().get(mon, 0)
            eqs.append(sp.expand(cf).subs(L, 0))
            resid.append(sp.expand(cf))
        if all(sp.expand(r) == 0 for r in resid) and n == 2 and c in (CA**2, C2*CA):
            pass
        s_ = sp.solve(eqs, unk, dict=True)
        if not s_:
            print('no conversion solution at', n, c); ok = False; continue
        s_ = {k: sp.factor(v) for k, v in s_[0].items()}
        sol.update(s_)
        for f, r in zip(('T', 'Gt', 'V'), resid):
            rr = sp.simplify(sp.expand(r.subs(sol)))
            if rr != 0:
                print('  conversion residual', f, n, c, rr); ok = False
for k in sorted(sol, key=str):
    if not k.name.endswith('_3') or True:
        print('  ', k, '=', sol[k])
print('conversion all-log test:', ok)

#!/usr/bin/env python3
"""Referee recomputation of Track J4's subtracted two-loop mode rule (fermion Y^4 sector, general xi).

Independent of calc/trackH and calc/trackJ4: own Feynman rules (Minkowski), own term lists, Dirac traces
by FORM (trace4), own one-loop d-dim tensor reduction (Feynman parameters + 4D-projected symmetric
integration via the Laplacian formula), own 4D fixed-mode outer integral, own derivation of the one-loop
counterterms (delta_s from the computed one-loop self-energy pole, c_f from the computed one-loop Ward defect).

Rules (e = Y = 1, a = e^2/16pi^2 per loop, measure e^{eps gE} d^dk/(i pi^{d/2})):
  vertex i gb^a ; fermion i vslash_bar/v^2 ; photon -i[g - (1-xi) kb kb/k^2]/k^2 ; loop factor i ;
  Ward-defect insertion on a fermion line of momentum v: S(v) gb^mu P_R S(v) - S(v) gb^mu S(v)
      -> -i vhat^2 gb^mu/(v^2)^2   (chirality collapsed; vhat^2 = -mu^2) ;
  kinetic CT i delta vslash_bar ; vertex CT i delta gb^a ; missing-vertex term of c_f: -i c_f gb^mu.
  Ward defect D^mu = i x gb^mu P_R  =>  x = tr[gb_mu D^mu]/(16 i)  (P_R dropped: gamma5 parts are
  Levi-Civita terms with <= 3 independent vectors, which vanish).
Hard region (p = 0).  Outer momentum q (insertion line), mu^2 = -qhat^2 = 1, M = -q^2 = 1 + Q_E^2.
"""
import subprocess, os, sys, itertools
import sympy as sp

eps, xi, dl = sp.symbols('epsilon xi delta')
gx = 1 - xi
d = 4 - 2*eps
FORM = os.path.expanduser('~/opt/form/bin/form')
HERE = os.path.dirname(os.path.abspath(__file__))

# ---------------------------------------------------------------- momenta: (cq, cl)
def slash(m):
    cq, cl = m
    parts = []
    if cq: parts.append('(%d)*g_(1,q)' % cq)
    if cl: parts.append('(%d)*g_(1,l)' % cl)
    return '(' + '+'.join(parts) + ')'

# ---------------------------------------------------------------- term construction
# chain items: ('V',idx) ('S',mom) ('I',mom) ('K',mom) ('VC',idx) ('M',)
# photons: (idx1, idx2, mom)
def expand_terms(chain, photons, nloops, extra=1):
    """returns list of (const, formstring, dens) with dens: dict mom->power; const includes 1/(16 i)."""
    out = []
    for choice in itertools.product('gL', repeat=len(photons)):
        const = sp.Integer(1) * extra
        dens = {}
        repl = {}; ren = {}
        for (i1, i2, m), ch in zip(photons, choice):
            if ch == 'g':
                const *= -sp.I
                dens[m] = dens.get(m, 0) + 1
                ren[i2] = i1
            else:
                const *= sp.I * gx
                dens[m] = dens.get(m, 0) + 2
                repl[i1] = m; repl[i2] = m
        facs = ['g_(1,mu)']   # projector gb_mu
        for it in chain:
            t = it[0]
            if t == 'V':
                const *= sp.I
                facs.append(slash(repl[it[1]]) if it[1] in repl else 'g_(1,%s)' % ren.get(it[1], it[1]))
            elif t == 'VC':
                const *= sp.I   # times delta (in extra)
                facs.append(slash(repl[it[1]]) if it[1] in repl else 'g_(1,%s)' % ren.get(it[1], it[1]))
            elif t == 'S':
                const *= sp.I
                facs.append(slash(it[1])); dens[it[1]] = dens.get(it[1], 0) + 1
            elif t == 'K':
                const *= sp.I   # times delta (in extra)
                facs.append(slash(it[1]))
            elif t == 'I':
                assert it[1][1] == 0, 'insertion must be on the outer line'
                const *= -sp.I * (-1)   # -i qhat^2, qhat^2 = -mu^2 = -1
                facs.append('g_(1,mu)'); dens[it[1]] = dens.get(it[1], 0) + 2
            elif t == 'M':
                const *= -sp.I       # times c_f (in extra)
                facs.append('g_(1,mu)')
        const *= sp.I**nloops / (16 * sp.I)
        out.append((sp.simplify(const), '*'.join(facs), dens))
    return out

# ---------------------------------------------------------------- FORM traces
def form_traces(exprs):
    lines = ['#-', 'Off statistics;', 'Dimension 4;', 'Vectors q,l;', 'Indices mu,a,b,c,d;', 'Symbols QQ,QL,LL;']
    for i, e in enumerate(exprs):
        lines.append('Local T%d = %s;' % (i, e))
    lines += ['trace4,1;', 'contract;', 'id q.q = QQ;', 'id q.l = QL;', 'id l.l = LL;', '.sort',
              'Format nospaces;', 'Format 255;', 'Print;', '.end']
    fn = os.path.join(HERE, 'r1_traces.frm')
    open(fn, 'w').write('\n'.join(lines) + '\n')
    res = subprocess.run(['nice', '-n', '19', FORM, '-q', fn], capture_output=True, text=True, cwd=HERE)
    txt = res.stdout
    if res.returncode != 0:
        print(txt, res.stderr); sys.exit(1)
    # parse "T0=...;" possibly multi-line
    out = {}
    cur = None; buf = ''
    for ln in txt.splitlines():
        ln = ln.strip()
        if not ln: continue
        if ln.startswith('T') and '=' in ln:
            cur = int(ln[1:ln.index('=')]); buf = ln[ln.index('=') + 1:]
        else:
            buf += ln
        if cur is not None and buf.endswith(';'):
            out[cur] = sp.sympify(buf[:-1].replace('^', '**'), locals={'QQ': QQ, 'QL': QL, 'LL': LL}); cur = None; buf = ''
    return [out.get(i, sp.Integer(0)) for i in range(len(exprs))]

QQ, QL, LL = sp.symbols('QQ QL LL')     # qbar^2, qbar.lbar, lbar^2 (4D, Minkowski)
S_, T_, V_, xF, L2 = sp.symbols('S T V x L2')   # lbar'^2, lbar'.qbar, qbar^2, Feynman x, (l')^2 d-dim

def gr(n, a):
    """Gamma(n + a eps)/Gamma(1 + a eps) as a rational function."""
    r = sp.Integer(1)
    if n >= 1:
        for i in range(1, n): r *= (i + a*eps)
    else:
        for i in range(n, 1): r /= (i + a*eps)
    return r

def lap(f):
    return (2*4*sp.diff(f, S_) + 4*S_*sp.diff(f, S_, 2) + 4*T_*sp.diff(f, S_, T_) + V_*sp.diff(f, T_, 2))

def average(poly):
    """symmetric d-dim integration of a polynomial in S,T (lbar'), result polynomial in L2, V."""
    poly = sp.Poly(sp.expand(poly), S_, T_)
    res = 0
    for (a, b), c in poly.terms():
        deg = 2*a + b
        if deg % 2: continue
        m = deg // 2
        f = S_**a * T_**b
        for _ in range(m): f = lap(f)
        f = sp.expand(f)
        assert f.free_symbols <= {V_}
        den = 2**m * sp.factorial(m)
        for i in range(m): den *= (d + 2*i)
        res += c * f / den * L2**m
    return sp.expand(res)

# F1 = e^{eps gE} Gamma(1+eps) Gamma(1-eps)^2/Gamma(1-2eps) = 1 - pi^2 eps^2/12 + O(eps^3)
F1 = 1 - sp.pi**2*eps**2/12
NORM = 1 - sp.pi**2*eps**2/12   # e^{eps gE}/Gamma(1-eps)
Mx = sp.Symbol('M')

def inner_integral(num, alpha, beta, s):
    """Int [meas] num(QQ,QL,LL)/((l^2)^alpha ((l+s q)^2)^beta) at d-dim q, M = -q^2.
    returns expression in V(=qbar^2), M, with the M^{-eps} stripped (multiply by F1)."""
    if alpha <= 0 or beta <= 0:
        return sp.Integer(0)      # scaleless (no such case expected)
    N = alpha + beta
    res = {}
    # shift l = l' - x s q
    sub = {LL: S_ - 2*xF*s*T_ + xF**2*s**2*V_, QL: T_ - xF*s*V_, QQ: V_}
    p = sp.expand(num.subs(sub, simultaneous=True))
    p = sp.Poly(p, xF)
    for (i,), cx in p.terms():
        av = sp.Poly(average(cx), L2)
        for (m,), cm in av.terms():
            e_int = 2 + m - N   # M^{e_int - eps}
            pref = (-1)**(N + m) * sp.rf(d/2, m) * gr(N - m - 2, 1) / (sp.factorial(alpha-1)*sp.factorial(beta-1))
            beta_fn = gr(beta + i + 2 + m - N, -1) * gr(alpha + 2 + m - N, -1) / gr(beta + i + alpha + 4 + 2*m - 2*N, -2)
            for (rv,), cv in sp.Poly(cm, V_).terms():
                res[(rv, e_int)] = res.get((rv, e_int), 0) + cv * pref * beta_fn
    return res

def outer_integral(coll, j):
    """Int d^4qbar/(i pi^2) of sum_{(r,e)} c V^r M^e * M^{-j eps}; V = -t, M = t+1 (t = Q_E^2), D = 4-2 dl.
    The common factor Gamma(1+j eps+dl)/Gamma(1+j eps) is dropped after checking that the dl pole cancels."""
    if not coll: return sp.Integer(0)
    tot = 0
    for (r, e), c in coll.items():
        cpow = -e            # M^{-cpow}
        n = cpow - r - 2
        val = (-1)**r
        for i in range(r): val *= (2 - dl + i)
        # Gamma(n + j eps + dl)/Gamma(1 + j eps + dl)  /  [Gamma(cpow + j eps)/Gamma(1 + j eps)]
        g1 = sp.Integer(1)
        if n >= 1:
            for i in range(1, n): g1 *= (i + j*eps + dl)
        else:
            for i in range(n, 1): g1 /= (i + j*eps + dl)
        tot += c * val * g1 / gr(cpow, j)
    tot = sp.together(tot)
    resid = sp.simplify(sp.limit(tot*dl, dl, 0))
    if resid != 0:
        raise ValueError('outer integral divergent: residue %s' % resid)
    return sp.simplify(sp.limit(tot, dl, 0))

# ---------------------------------------------------------------- diagram evaluation
q = (1, 0)
def mom(cq, cl): return (cq, cl)

def classify(dens):
    """split denominators into outer (q only) and inner; return (outer M-power factor, alpha, beta, s)."""
    outer = [1, 0]; alpha = beta = 0; s = None
    for m, pw in dens.items():
        cq, cl = m
        if cl == 0:
            outer[0] *= (-1)**pw; outer[1] -= pw   # q^2 = -M
        else:
            assert abs(cl) == 1
            ss = cq * cl   # (cq q + cl l)^2 = (l + cq cl q)^2
            if ss == 0: alpha += pw
            else:
                if s is None: s = ss
                assert s == ss, 'three different inner denominators'
                beta += pw
    return outer, alpha, beta, s

def evaluate(termlist, traces, two_loop):
    """returns (c0, c1) contributions to G (dimensionless, mu=1)."""
    c = {0: 0, 1: 0}
    for (const, _, dens), tr in zip(termlist, traces):
        if tr == 0: continue
        (sg, mpw), alpha, beta, s = classify(dens)
        if two_loop:
            inn = inner_integral(sp.expand(tr), alpha, beta, s if s is not None else 1)
            coll = {(r, e + mpw): const * sg * v for (r, e), v in inn.items()}
            c[1] += outer_integral(coll, 1) * F1
        else:
            assert alpha == 0 and beta == 0
            coll = {}
            for (rv,), cv in sp.Poly(sp.expand(tr.subs(QQ, V_)), V_).terms():
                coll[(rv, mpw)] = coll.get((rv, mpw), 0) + const * sg * cv
            c[0] += outer_integral(coll, 0)
    return c

def run(diagrams):
    """diagrams: dict name -> list of (chain, photons, nloops, extra)."""
    allterms = []
    index = {}
    for name, dl_ in diagrams.items():
        for (chain, photons, nl, extra) in dl_:
            ts = expand_terms(chain, photons, nl, extra)
            for t in ts:
                index.setdefault(name, []).append((len(allterms), nl))
                allterms.append(t)
    traces = form_traces([t[1] for t in allterms])
    results = {}
    for name, lst in index.items():
        c = {0: 0, 1: 0}
        for (k, nl) in lst:
            r = evaluate([allterms[k]], [traces[k]], nl == 2)
            c[0] += r[0]; c[1] += r[1]
        results[name] = (sp.simplify(c[0]), sp.simplify(c[1]))
    return results

def ser(x, order=0):
    return sp.simplify(sp.series(sp.simplify(x), eps, 0, order + 1).removeO())

if __name__ == '__main__':
    Q = (1, 0); L = (0, 1)
    # ---------------- step 0: one-loop self-energy pole -> delta_s (inner-integral routine at d-dim q)
    # i Sigma(q) = [i ga] S(q-l) [i gb] D_ab(l) * i ; projector tr[qslash Sigma]/(4 q^2)
    se_terms = []
    for ch in 'gL':
        const = sp.I*sp.I*sp.I*sp.I * (-sp.I if ch == 'g' else sp.I*gx)
        dens = {(1, -1): 1, (0, 1): 1 if ch == 'g' else 2}
        mid = 'g_(1,a)*(g_(1,q)-g_(1,l))*g_(1,b)*d_(a,b)' if ch == 'g' else 'g_(1,l)*(g_(1,q)-g_(1,l))*g_(1,l)'
        se_terms.append((const, 'g_(1,q)*' + mid, dens))
    # we also need the one-loop defect (x1) and the rule classes; collect traces in one FORM run
    tr_se = form_traces([t[1] for t in se_terms])
    sig = 0
    for (const, _, dens), tr in zip(se_terms, tr_se):
        outer, alpha, beta, s = classify(dens)
        for (rv, e), v in inner_integral(sp.expand(tr), alpha, beta, s).items():
            sig += const * v * V_**rv * Mx**e
    # i Sigma = i * sigma(M,V) * qslash ;  tr[qslash qslash] = 4 V
    sigma = sp.simplify(sig / sp.I / (4*V_))
    print('one-loop Sigma coefficient (q-slash-bar, times M^-eps F1):', sp.simplify(sp.series(sigma, eps, 0, 1).removeO()))
    pole = sp.simplify(sp.limit(sigma*eps, eps, 0))
    delta_s = -pole/eps
    print('  pole part ->  delta_s =', sp.factor(delta_s), '  [Paper I/II: c_s = -xi/eps]')
    # ---------------- step 1: one-loop Ward defect -> c_f
    one = {'X1loop': [([('V', 'a'), ('I', Q), ('V', 'b')], [('a', 'b', Q)], 1, 1)]}
    r1 = run(one)
    c0 = r1['X1loop'][0]
    x1 = sp.factor(-c0)
    print('one-loop: G = c0 =', sp.factor(c0), ' -> x1 = -c0 =', x1, '  [Paper I: (5+xi)/6]')
    cf = x1
    ds = delta_s
    # ---------------- step 2: two-loop classes (hard region, p = 0)
    # rainbow: V_a S(p-k) V_c S(p-k-l) V_d S(p-k) V_b ; crossed: V_a S(p-k) V_c S(p-k-l) V_b S(p-l) V_d
    D = {}
    # R1 (insertion on an outer rainbow line; q = -k):  inner self-energy S(q-l), D(l); outer D(q)
    D['Rr11'] = [([('V', 'a'), ('I', Q), ('V', 'c'), ('S', (1, -1)), ('V', 'd'), ('S', Q), ('V', 'b')],
                  [('a', 'b', Q), ('c', 'd', L)], 2, 1),
                 ([('V', 'a'), ('S', Q), ('V', 'c'), ('S', (1, -1)), ('V', 'd'), ('I', Q), ('V', 'b')],
                  [('a', 'b', Q), ('c', 'd', L)], 2, 1)]
    # F_def: kinetic CT (delta_s + c_f) on the outer line, insertion on either side
    D['Fdef_s'] = [([('V', 'a'), ('I', Q), ('K', Q), ('S', Q), ('V', 'b')], [('a', 'b', Q)], 1, ds),
                   ([('V', 'a'), ('S', Q), ('K', Q), ('I', Q), ('V', 'b')], [('a', 'b', Q)], 1, ds)]
    D['Fdef_f'] = [([('V', 'a'), ('I', Q), ('K', Q), ('S', Q), ('V', 'b')], [('a', 'b', Q)], 1, cf),
                   ([('V', 'a'), ('S', Q), ('K', Q), ('I', Q), ('V', 'b')], [('a', 'b', Q)], 1, cf)]
    # R2 (insertion on inner rainbow line; q = -k-l, inner k ~ 'l' here): S(-k) V_c I(q) V_d S(-k), D(k), D(k+q)
    D['Rr22'] = [([('V', 'a'), ('S', (0, -1)), ('V', 'c'), ('I', Q), ('V', 'd'), ('S', (0, -1)), ('V', 'b')],
                  [('a', 'b', L), ('c', 'd', (1, 1))], 2, 1)]
    # crossed, insertion on first leg (q = -k): I(q) V_c S(q-l) V_b S(-l) V_d ; D_ab(q), D_cd(l)
    D['Cc11'] = [([('V', 'a'), ('I', Q), ('V', 'c'), ('S', (1, -1)), ('V', 'b'), ('S', (0, -1)), ('V', 'd')],
                  [('a', 'b', Q), ('c', 'd', L)], 2, 1)]
    # crossed, insertion on last leg (q = -l, inner k): S(-k) V_c S(q-k) V_b I(q) V_d ; D_ab(k), D_cd(q)
    D['Cc22'] = [([('V', 'a'), ('S', (0, -1)), ('V', 'c'), ('S', (1, -1)), ('V', 'b'), ('I', Q), ('V', 'd')],
                  [('a', 'b', L), ('c', 'd', Q)], 2, 1)]
    # vertex CT diagrams (delta_s at either vertex) with insertion
    D['X1ct'] = [([('VC', 'a'), ('I', Q), ('V', 'b')], [('a', 'b', Q)], 1, ds),
                 ([('V', 'a'), ('I', Q), ('VC', 'b')], [('a', 'b', Q)], 1, ds)]
    # crossed, middle leg (q = -k-l, l = -k-q): S(-k) V_c I(q) V_b S(k+q) V_d ; D_ab(k), D_cd(k+q)
    D['CcKL'] = [([('V', 'a'), ('S', (0, -1)), ('V', 'c'), ('I', Q), ('V', 'b'), ('S', (1, 1)), ('V', 'd')],
                  [('a', 'b', L), ('c', 'd', (1, 1))], 2, 1)]
    R = run(D)
    groups = {'Rr11+(cs+cf)Fdef': ['Rr11', 'Fdef_s', 'Fdef_f'], 'Rr22': ['Rr22'],
              'Cc11+Cc22+2cs X1': ['Cc11', 'Cc22', 'X1ct'], 'CcKL': ['CcKL']}
    tot_rule = 0; tot_lit = 0
    for gname, members in groups.items():
        c0 = sum(R[m][0] for m in members); c1 = sum(R[m][1] for m in members)
        rule = ser(NORM*(-c0 - c1/2)); lit = ser(NORM*(-c0 - c1))
        polesum = sp.simplify(sp.limit(eps*(c0 + c1), eps, 0))
        print('\n%s:\n   c0 = %s\n   c1 = %s\n   pole(c0+c1) = %s\n   rule x = %s\n   literal x = %s' % (
            gname, sp.collect(ser(c0), eps, sp.factor), sp.collect(ser(c1), eps, sp.factor), polesum,
            sp.collect(rule, eps, sp.factor), sp.collect(lit, eps, sp.factor)))
        tot_rule += rule; tot_lit += lit
    print('\nindividual pieces (c0, c1 at O(eps^0)):')
    for k, v in R.items():
        print('  ', k, sp.factor(ser(v[0])), '|', sp.collect(ser(v[1]), eps, sp.factor))
    t4 = -xi*(17 + 3*xi)/(24*eps) - (3*xi**2 + 519*xi + 4558)/1440
    print('\nY^4 rule total   x =', sp.collect(sp.simplify(tot_rule), eps, sp.factor))
    print('Paper II target  x =', sp.collect(t4, eps, sp.factor))
    print('target - rule      =', sp.simplify(t4 - tot_rule))
    print('Y^4 literal total x =', sp.collect(sp.simplify(tot_lit), eps, sp.factor), '  target-literal =',
          sp.collect(sp.simplify(t4 - tot_lit), eps, sp.factor))
    # B5 comparison: c_f(Fdef) rule value at xi = 1
    cfF = ser(NORM*(-R['Fdef_f'][0]))
    print('\nc_f*F_def (rule, j=0) =', sp.factor(cfF), '  at xi=1:', cfF.subs(xi, 1))

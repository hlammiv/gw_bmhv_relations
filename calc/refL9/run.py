"""refL9 assembly: FORM numerators (gen.py) -> exact hat reduction (red.py) -> Laurent series.
Outputs results to refL9.out (via stdout) and res.pkl."""
import os, sys, pickle, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
from fractions import Fraction
import gen, red
from red import ep

xi, L, eta = sp.symbols('xi L eta')
D1, D2, iD1, iD2, QHH, QHPH, QBB, QBPB, PBB, PHH, QQ, QP = sp.symbols('D1 D2 iD1 iD2 QHH QHPH QBB QBPB PBB PHH QQ QP')
X1, X2, X3, d_ = sp.symbols('X1 X2 X3 d')
dd = 4 - 2*ep
PH = red.PH          # = phat^2 (Minkowski); p^2 = -1, so eta = phat^2/p^2 = -PH
FAST = bool(os.environ.get('REFL9_FAST'))
PKL = ('res_fast.pkl' if FAST else 'res.pkl') if 'REFL9_CTT' not in os.environ else 'res_ctt%s.pkl' % os.environ['REFL9_CTT'].replace('/', '_')
ORDER = 0            # keep Laurent terms up to ep^ORDER

T_LOOP = {X1: -(dd - 2)/2, X2: -(dd - 4)/4, X3: sp.Rational(1, 2)}
_CTT = sp.Rational(os.environ.get('REFL9_CTT', '5/6'))   # BM's finite transverse S2 GG term (sensitivity runs)
T_CT = {X1: -sp.Rational(2, 3)/ep + _CTT, X2: sp.Rational(1, 3), X3: sp.Rational(1, 3)/ep}
# Ghat = e^{gamma ep} Gamma(ep)Gamma(1-ep)^2/Gamma(2-2ep) = e^{g ep} /(ep(1-2ep)) * G(1+ep)G(1-ep)^2/G(1-2ep)
GHAT_R = 1/(ep*(1 - 2*ep))
GHAT_B = {1: 1, -1: 2, -2: -1}


def parse(s):
    s = s.replace('\n', '').replace(' ', '').rstrip(';').replace('^', '**')
    if s == '' or s == '0':
        return sp.Integer(0)
    assert 'gh' not in s and '.' not in s.replace('**', ''), s[:200]
    loc = dict(xi=xi, d=d_, X1=X1, X2=X2, X3=X3, iD1=iD1, iD2=iD2, QBB=QBB, QHH=QHH,
               QBPB=QBPB, QHPH=QHPH, PBB=PBB, PHH=PHH, QQ=QQ, QP=QP)
    # split into top-level terms (large FORM outputs overflow sympify's recursion)
    terms, depth, start = [], 0, 0
    for i, ch in enumerate(s):
        if ch == '(':
            depth += 1
        elif ch == ')':
            depth -= 1
        elif ch in '+-' and depth == 0 and i > 0 and s[i - 1] not in '*/(':
            terms.append(s[start:i])
            start = i
    terms.append(s[start:])
    return sp.Add(*[sp.sympify(t, locals=loc) for t in terms if t not in ('', '+', '-')])


def reduce_expr(E, ka, kb):
    """E: FORM polynomial (iD1, iD2, scalar products). Returns dict base -> coefficient."""
    E = E.subs({QBB: -D1 - QHH, QBPB: (-D1 + D2 + (PBB + PHH))/2 - QHPH, QQ: -D1, QP: (-D1 + D2 + (PBB + PHH))/2})
    E = E.subs({PBB: -1 - PHH}).subs({PHH: PH, d_: dd})
    P = sp.Poly(sp.expand(E), D1, D2, iD1, iD2, QHH, QHPH)
    out = {}
    for mon, c in P.terms():
        e1, e2, f1, f2, r, s = mon
        A, B = f1 - e1, f2 - e2
        for base, v in red.J(A, ka, B, kb, r, s).items():
            out[base] = out.get(base, 0) + c*v
    return out


def merge(dst, key, dct, fac, extra_base=None):
    for base, v in dct.items():
        b = dict(base)
        if extra_base:
            for k, w in extra_base.items():
                b[k] = b.get(k, 0) + w
        bk = tuple(sorted((k, w) for k, w in b.items() if w != 0))
        dst[(key, bk)] = dst.get((key, bk), 0) + fac*v


_bs_cache = {}


def base_series(nloop, bk, n):
    if (nloop, bk, n) not in _bs_cache:
        f = sp.exp(nloop*sp.EulerGamma*ep - nloop*ep*L)
        for (c, k) in bk:
            f *= sp.gamma(1 + c*ep)**k
        _bs_cache[(nloop, bk, n)] = sp.series(f, ep, 0, n).removeO()
    return _bs_cache[(nloop, bk, n)]


def laurent(acc, order=ORDER):
    """acc: dict (type, base) -> rational R(ep, xi, PH). Returns Laurent polynomial up to ep^order."""
    tot = 0
    for (typ, bk), R in acc.items():
        nloop = 2 if typ == 'two' else 1
        R = sp.together(sp.expand(R))
        num, den = sp.fraction(R)
        den = sp.expand(den)
        assert not den.has(xi) and not den.has(PH), den
        Pd = sp.Poly(den, ep)
        k = min(mm[0] for mm in Pd.monoms())
        den = sp.expand(den/ep**k)
        # now den(0) != 0
        assert den.subs(ep, 0) != 0
        nterm = order + k + 1
        inv = sp.series(1/den, ep, 0, nterm).removeO()
        bs = base_series(nloop, bk, nterm)
        numt = sp.expand(num)
        # truncate numerator
        numt = sum(numt.coeff(ep, i)*ep**i for i in range(0, nterm))
        prod = sp.expand(numt*inv*bs)
        tot += sum(prod.coeff(ep, i)*ep**(i - k) for i in range(0, nterm))
    return sp.expand(tot)


def coeffs(lau, lo=-2, hi=ORDER):
    return {i: sp.factor(sp.expand(lau).coeff(ep, i)) for i in range(lo, hi + 1)}


def assemble(fam, graphs, dress_mode):
    """dress_mode: 'one' -> undressed YM one loop; 'S2' -> dressed (two-loop + ct)."""
    projs = gen.PROJ[fam]
    acc = {pn: {} for pn in projs}
    for g in graphs:
        if dress_mode == 'one':
            opts = [None]
        else:
            opts = list(range(len(g['lines'])))
        for li in opts:
            for pn, pr in projs.items():
                if dress_mode == 'S2' and pn in ('Pgb', 'Pbb'):
                    continue
                expr, const, colfac = gen.build(g, li, pr)
                c = complex(const)
                assert abs(c.imag) < 1e-12, (g['name'], c)
                cr = sp.Rational(Fraction(c.real).limit_denominator(100))
                fac = cr*sp.Rational(colfac.numerator, colfac.denominator)
                tag = '%s_%s_%s_%s' % (fam, g['name'], 'u' if li is None else 'd%d' % li, pn)
                t0 = time.time()
                E = parse(gen.run_form(tag, expr))
                if FAST:
                    if li is None:
                        reduce_fast(E, 0, 0, acc[pn], 'one', fac)
                    else:
                        k = g['lines'][li][2]
                        _, ab = gen.invD(k)
                        ka, kb = (1, 0) if ab == 'a' else (0, 1)
                        reduce_fast(E.subs(T_LOOP), ka, kb, acc[pn], 'two', fac, GHAT_B, -2*GHAT_R/(dd - 1))
                        reduce_fast(E.subs(T_CT), 0, 0, acc[pn], 'ct', fac)
                elif li is None:
                    merge(acc[pn], 'one', reduce_expr(E, 0, 0), fac)
                else:
                    k = g['lines'][li][2]
                    _, ab = gen.invD(k)
                    ka, kb = (1, 0) if ab == 'a' else (0, 1)
                    Eloop = E.subs(T_LOOP)
                    Ect = E.subs(T_CT)
                    lf = -2*GHAT_R/(dd - 1)
                    merge(acc[pn], 'two', reduce_expr(Eloop, ka, kb), fac*lf, GHAT_B)
                    merge(acc[pn], 'ct', reduce_expr(Ect, 0, 0), fac)
                print('   %-28s const %s col %s  (%.1fs)' % (tag, cr, colfac, time.time() - t0), flush=True)
    if FAST:
        return {pn: laurent_fast(acc[pn]) for pn in projs}
    return {pn: laurent(acc[pn]) for pn in projs}


# ---------- fast series mode (same mathematics, Laurent expansion done term by term) ----------
HI = 1
_lc = {}


def lnum(R):
    """Laurent coefficients (dict) of a numeric rational function of ep, up to ep^HI."""
    key = sp.srepr(R)
    if key not in _lc:
        num, den = sp.fraction(sp.together(R))
        Pd = sp.Poly(sp.expand(den), ep)
        k = min(mm[0] for mm in Pd.monoms())
        dc = {mm[0] - k: c for mm, c in Pd.terms()}
        Pn = sp.Poly(sp.expand(num), ep)
        nc = {mm[0]: c for mm, c in Pn.terms()}
        kn = min(nc)
        N = HI + k - kn + 1
        b = []
        for n in range(max(N, 1)):
            t = (1 if n == 0 else 0) - sum(dc.get(j, 0)*b[n - j] for j in range(1, n + 1))
            b.append(sp.Rational(t)/dc[0] if not isinstance(t, sp.Basic) else t/dc[0])
        out = {}
        for i, c in nc.items():
            for n in range(len(b)):
                if i + n - k <= HI:
                    out[i + n - k] = out.get(i + n - k, 0) + c*b[n]
        _lc[key] = out
    return _lc[key]


def lpoly(c):
    """Laurent coefficients of a polynomial-in-ep (with possible 1/ep^2) expression."""
    P = sp.Poly(sp.expand(c*ep**3), ep)
    return {mm[0] - 3: cc for mm, cc in P.terms()}


def lmul(a, b):
    out = {}
    for i, x in a.items():
        for j, y in b.items():
            if i + j <= HI:
                out[i + j] = out.get(i + j, 0) + x*y
    return out


def reduce_fast(E, ka, kb, dst, key, fac, extra_base=None, pre=None):
    E = E.subs({QBB: -D1 - QHH, QBPB: (-D1 + D2 + (PBB + PHH))/2 - QHPH, QQ: -D1, QP: (-D1 + D2 + (PBB + PHH))/2})
    E = E.subs({PBB: -1 - PHH}).subs({PHH: PH, d_: dd})
    P = sp.Poly(sp.expand(E), D1, D2, iD1, iD2, QHH, QHPH)
    for mon, c in P.terms():
        e1, e2, f1, f2, r, s_ = mon
        A, B = f1 - e1, f2 - e2
        n = 2*r + s_
        for j in range(n//2 + 1):
            g = red.Gcoef(A, ka, B, kb, n, j)
            if g is None:
                continue
            R, base = g
            h = red.H(r, s_, j)
            if h == 0:
                continue
            lr = lnum(R*fac*(pre if pre is not None else 1))
            lc = lpoly(c*h*sp.Rational(-1, 2)**j)
            b = dict(base)
            if extra_base:
                for kk, w in extra_base.items():
                    b[kk] = b.get(kk, 0) + w
            bk = (key, tuple(sorted((kk, w) for kk, w in b.items() if w != 0)))
            tgt = dst.setdefault(bk, {})
            for i, v in lmul(lr, lc).items():
                tgt[i] = tgt.get(i, 0) + v


def laurent_fast(acc, order=ORDER):
    tot = {}
    for (typ, bk), ser in acc.items():
        nloop = 2 if typ == 'two' else 1
        lo = min(ser)
        bs = sp.expand(base_series(nloop, bk, order - lo + 1))
        bsd = {i: bs.coeff(ep, i) for i in range(0, order - lo + 1)}
        for i, v in ser.items():
            for j, w in bsd.items():
                if i + j <= order:
                    tot[i + j] = tot.get(i + j, 0) + sp.expand(v)*w
    return sp.expand(sum(sp.expand(v)*ep**i for i, v in tot.items()))


if __name__ == '__main__':
    which = sys.argv[1:] or ['rgc1', 'rgcS2', 'ggg1', 'gggS2']
    res = {}
    if os.path.exists(os.path.join(gen.HERE, PKL)):
        res = pickle.load(open(os.path.join(gen.HERE, PKL), 'rb'))
    for w in which:
        fam = w[:3]
        G = None
        G = {'rgc': gen.graphs_rgc, 'rgk': gen.graphs_rgk2, 'ggg': gen.graphs_ggg}[fam]()
        if w.endswith('S2'):
            G = [g for g in G if g['lines']]
        print('=== %s' % w, flush=True)
        w0 = w
        if FAST:
            w = w + '_fast'
        res[w] = assemble(fam, G, 'one' if w0.endswith('1') else 'S2')
        pickle.dump(res, open(os.path.join(gen.HERE, PKL), 'wb'))
    print('done')

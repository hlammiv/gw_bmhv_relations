"""Referee J4e: the soft-region groups R_i s2 and R_o s2 of x[Y^4 TrY^2] by the subtracted mode RULE, own code.
Rule (J4/J4c/J4d lemma, re-derived in the referee report):
  x(group) = e^{ep gE}/Gamma(1-ep) * [ - sum_j c_j/(1+j) ]_hard  +  H_eff * S  (soft region)
  hard:  G_j(s) = int d^4qbar/(i pi^2) [p = 0 integrand, inner loops d-dim at d-dim q = qbar + qhat] = c_j s^{-j ep};
         j = 2 for the bubble piece of Pi_R, j = 1 for the counterterm piece;  c_j = G_j(s = 1).
  soft:  outer fermions + outer photon soft; hard vertex H^mu = h(s) gbar^mu at zero soft momenta,
         h = h0 + h1 s^{-ep};  H_eff = e^{ep gE}/Gamma(1-ep) (-h0 - h1/2);  S = soft graph with a unit gbar^mu vertex
         at p (rpipe/Forcer).
Inner k-loop: Davydychev-type tensor formula (my Feynman-parameter derivation, Euclidean):
  int d^dk/pi^{d/2} e^{ep gE} k^{mu1..muN} / (k^2)^a ((q-k)^2)^b
     = sum_j T_{N,j} {g^j q^{N-2j}},
  T_{N,j} = e^{ep gE} Gamma(a+b-d/2-j) Gamma(d/2-a+N-j) Gamma(d/2-b+j) / (2^j Gamma(a) Gamma(b) Gamma(d-a-b+N)) (q^2)^{d/2-a-b+j},
  contracted with bar projectors (gbar pairs, qbar's): every closed loop gives 4, every open chain qbar^2.
Outer: int d^4q/pi^2 (q^2)^m (q^2+s)^{-c} = Gamma(m+2) Gamma(c-m-2)/Gamma(c) s^{2+m-c}.
"""
import os, sys, subprocess, itertools, json, time
from functools import lru_cache
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import gser
from rpipe import run, Piece, xy, trunc, show, say, FW, HDR, FORM, ep, xi, L, I

KK, KQ, QQ, Dk, Dl, QE, s, BUB, R32 = sp.symbols('KK KQ QQ Dk Dl QE s BUB R32')
ORD = 4       # Laurent order kept in intermediate series


def form_eval(expr_lines, name):
    """run plain FORM (no Forcer); returns sympy expression of local F"""
    prog = '\n'.join([HDR, 'V kb,qb,lb;', 'S xi,ep,KK,KQ,QQ,Dk,Dl,QE,s,BUB,R32;', 'I mu=4,a1=4,a2=4,a3=4,a4=4,c0=4,e0=4;'] + expr_lines +
                     ['trace4,1;', 'contract;', 'id lb = qb - kb;', '.sort',
                      'id kb.kb = -KK;', 'id kb.qb = -KQ;', 'id qb.qb = -QQ;', '.sort',
                      '#write <%s.res> "(%%E)", F' % name, '.end'])
    fn = os.path.join(FW, name + '.frm'); open(fn, 'w').write(prog + '\n')
    r = subprocess.run([FORM, '-q', name + '.frm'], cwd=FW, capture_output=True, text=True)
    if r.returncode != 0: raise RuntimeError(r.stdout[-2000:])
    txt = open(os.path.join(FW, name + '.res')).read().replace('\n', '').replace(' ', '').replace('^', '**').replace('i_', 'I')
    return sp.expand(sp.sympify(txt, locals=dict(KK=KK, KQ=KQ, QQ=QQ, Dk=Dk, Dl=Dl, QE=QE, s=s, BUB=BUB, ep=ep, xi=xi, I=sp.I, R32=R32)))


def photon(a, b, vec, D):
    return '(i_*d_(%s,%s)/%s + i_*(1-xi)*%s(%s)*%s(%s)/%s^2)' % (a, b, D, vec, a, vec, b, D)


def dressed(a, b, vec, D, kind):
    """D(K) i Pi D(K); BUB = G11 (K_E^2)^{-ep}; Khat^2 (Minkowski) = K^2 - Kbar^2 = -D - vec.vec"""
    KKm = '%s.%s' % (vec, vec)
    KH = '(-%s-%s)' % (D, KKm)
    T = '(d_(c0,e0)*%s-%s(c0)*%s(e0))' % (KKm, vec, vec)
    if kind == 'b':
        pi = '(-i_*BUB*R32*(2*(1-ep)*%s + d_(c0,e0)*(ep*%s + %s)))' % (T, KKm, KH)
    else:
        pi = '(i_/(3*ep)*(2*%s + d_(c0,e0)*%s) + i_/3*d_(c0,e0)*%s)' % (T, KH, KKm)
    return '%s*%s*%s' % (photon(a, 'c0', vec, D), pi, photon('e0', b, vec, D))


# ---------------------------------------------------------------- contraction counts
@lru_cache(None)
def contr(alpha, beta, j):
    """sum over terms of {g^j q^{N-2j}} contracted with gbar^alpha (index pairs) and qbar^beta:
       each closed loop gives 4 (gbar trace), each open chain qbar^2.  Returns a polynomial in QQ."""
    N = 2*alpha + beta
    num_partner = {}
    for i in range(alpha):
        num_partner[2*i] = 2*i + 1; num_partner[2*i + 1] = 2*i
    from collections import Counter
    cnt = Counter()
    idx = list(range(N))
    for sub in itertools.combinations(idx, 2*j):
        for M in matchings(sub):
            ten = {}
            for (u, v) in M: ten[u] = v; ten[v] = u
            seen = set(); cyc = 0; paths = 0
            for start in idx:
                if start in seen: continue
                stack = [start]; seen.add(start); term = 0
                while stack:
                    u = stack.pop()
                    a_ = num_partner.get(u); b_ = ten.get(u)
                    if a_ is None: term += 1
                    elif a_ not in seen: seen.add(a_); stack.append(a_)
                    if b_ is None: term += 1
                    elif b_ not in seen: seen.add(b_); stack.append(b_)
                if term == 0: cyc += 1
                else: paths += term // 2
            cnt[(cyc, paths)] += 1
    return sp.expand(sum(n * sp.Integer(4)**c * QQ**p for (c, p), n in cnt.items()))


def matchings(lst):
    lst = list(lst)
    if not lst:
        yield []; return
    a = lst[0]
    for i in range(1, len(lst)):
        rest = lst[1:i] + lst[i+1:]
        for m in matchings(rest):
            yield [(a, lst[i])] + m


# ---------------------------------------------------------------- integration
def G_ser(num, den, egam):
    return gser.gamma_ratio(num, den, ORD, egam=egam)


@lru_cache(None)
def kint(a, ac, b, bc, N, j):
    """series of e^{ep gE} Gamma(A+B-d/2-j) Gamma(d/2-A+N-j) Gamma(d/2-B+j) / (2^j Gamma(A) Gamma(B) Gamma(d-A-B+N)),
       A = a + ac ep, B = b + bc ep, d/2 = 2 - ep"""
    if (ac == 0 and a <= 0) or (bc == 0 and b <= 0):
        return sp.Integer(0)          # scaleless
    num = [(a + b - 2 - j, ac + bc + 1), (2 - a + N - j, -1 - ac), (2 - b + j, -1 - bc)]
    den = [(a, ac), (b, bc), (4 - a - b + N, -2 - ac - bc)]
    return sp.expand(G_ser(num, den, 1) / 2**j)


@lru_cache(None)
def qint(m, c0, cc):
    """int d^4q/pi^2 (q^2)^m (q^2+1)^{-c}, c = c0 + cc ep"""
    return G_ser([(m + 2, 0), (c0 - m - 2, cc)], [(c0, cc)], 0)


G11 = None
def g11():
    global G11
    if G11 is None: G11 = gser.G((1, 0), (1, 0), ORD + 2)
    return G11


def hard(F, bubline):
    """F: FORM P1 integrand at p = 0 (polynomial in KK,KQ,QQ,s,BUB; powers of Dk, Dl, QE).  BUB = G11 (K_E^2)^{-ep}
       on line bubline ('k' -> Dk, 'l' -> Dl).  Returns c = G(s = 1) as a Laurent series."""
    P = sp.Poly(F, KK, KQ, QQ, s, BUB)
    acc = {}
    for (al, be, ga, sg, bu), coef in P.terms():
        for t in sp.Add.make_args(sp.expand(coef)):
            ek = sp.Poly(sp.expand(t * Dk**30 * Dl**30 * QE**30), Dk, Dl, QE).monoms()
            assert len(ek) == 1
            a, b, e = 30 - ek[0][0], 30 - ek[0][1], 30 - ek[0][2]
            c = sp.expand(t * Dk**a * Dl**b * QE**e).subs(R32, 1/(3 - 2*ep))
            ac = bu if bubline == 'k' else 0
            bc = bu if bubline == 'l' else 0
            N = 2*al + be
            for j in range(0, N//2 + 1):
                Cn = contr(al, be, j)
                if Cn == 0: continue
                if (ac == 0 and a <= 0) or (bc == 0 and b <= 0): continue
                c0 = e + a + b - j - 2; cc = 1 + ac + bc
                for (pp,), cq in sp.Poly(Cn, QQ).terms():
                    key = (a, ac, b, bc, N, j, ga + pp, c0, cc, bu)
                    acc[key] = acc.get(key, 0) + c * cq
    res = 0
    for (a, ac, b, bc, N, j, m, c0, cc, bu), cf in acc.items():
        cf = sp.together(cf)
        if cf == 0: continue
        nu, de = sp.fraction(cf)
        cfs = gser.series_trunc(sp.expand(sp.series(cf, ep, 0, ORD + 4).removeO()), ORD + 3) if de.has(ep) else sp.expand(cf)
        cf = cfs
        ser = gser.series_trunc(sp.expand(kint(a, ac, b, bc, N, j) * qint(m, c0, cc) * (g11() if bu else 1)), ORD)
        res += sp.expand(cf * ser)
    return gser.series_trunc(sp.expand(res), ORD)


def soft_h(F):
    """hard vertex: F polynomial in QQ, s, BUB with powers of QE; returns (h0, h1) at s = 1"""
    P = sp.Poly(F, QQ, s, BUB)
    h = [0, 0]
    for (ga, sg, bu), coef in P.terms():
        for t in sp.Add.make_args(sp.expand(coef)):
            e = 30 - sp.Poly(sp.expand(t * QE**30), QE).monoms()[0][0]
            c = sp.expand(t * QE**e).subs(R32, 1/(3 - 2*ep))
            c = gser.series_trunc(sp.expand(sp.series(c, ep, 0, ORD + 4).removeO()), ORD + 3)
            h[bu] += c * qint(ga, e, bu) * (g11() if bu else 1)
    return [gser.series_trunc(sp.expand(x), ORD) for x in h]


# ---------------------------------------------------------------- the two groups
PREF = '(-i_/16)*i_^2'          # P1 = tr/(16 i), two loop factors (k loop, q loop)
SITE = 'i_*s*QE^-2*g_(1,mu)'    # -i qhat^2 gbar^mu/(q^2)^2, qhat^2 = -s (Minkowski), (q^2)^2 = QE^2
FERM_K = '(-i_)*(-g_(1,kb))/Dk'  # line with momentum -k at p = 0


def hard_integrand(which, kind):
    """which: 'Ri' (l = q-k dressed) or 'Ro' (k dressed); kind 'b' or 'ct'"""
    chain = 'g_(1,mu)*i_*g_(1,a2)*%s*i_*g_(1,a4)*%s*i_*g_(1,a3)*%s*i_*g_(1,a1)' % (FERM_K, SITE, FERM_K)
    if which == 'Ri':
        ph = photon('a1', 'a2', 'kb', 'Dk') + '*' + dressed('a3', 'a4', 'lb', 'Dl', kind)
    else:
        ph = dressed('a1', 'a2', 'kb', 'Dk', kind) + '*' + photon('a3', 'a4', 'lb', 'Dl')
    return form_eval(['L F = %s*%s*%s;' % (PREF, chain, ph)], 'rule_%s_%s' % (which, kind))


def hard_vertex(which, kind):
    """H^mu at zero soft momenta: inner photon (momentum q) + site line; h = tr[gbar_mu H^mu]/16, one loop factor i"""
    chain = 'g_(1,mu)*i_*g_(1,a4)*%s*i_*g_(1,a3)' % SITE
    if which == 'Ri':
        ph = dressed('a3', 'a4', 'qb', 'QE', kind)
    else:
        ph = photon('a3', 'a4', 'qb', 'QE')
    return form_eval(['L F = (1/16)*i_*%s*%s;' % (chain, ph)], 'hv_%s_%s' % (which, kind))


def norm():
    # e^{ep gE}/Gamma(1-ep)
    return gser.gamma_ratio([], [(1, -1)], ORD, egam=1)


if __name__ == '__main__':
    t0 = time.time()
    VX1 = 'vx(Q,-p1,-p2)*vx(p2,p1,-Q)'
    out = {}
    for which in ('Ri', 'Ro'):
        bl = 'l' if which == 'Ri' else 'k'
        c2 = hard(hard_integrand(which, 'b'), bl)
        c1 = hard(hard_integrand(which, 'ct'), bl)
        say('%s s2 hard: c1 =' % which, show(c1, -3, 0)); say('          c2 =', show(c2, -3, 0))
        nz = norm()
        xh = gser.series_trunc(sp.expand(nz * (-c1/2 - c2/3)), 0)
        # soft region
        if which == 'Ri':
            h0 = soft_h(hard_vertex('Ri', 'ct'))[0]; h1 = soft_h(hard_vertex('Ri', 'b'))[1]
            Sdr = False
        else:
            h0, h1 = soft_h(hard_vertex('Ro', None)); Sdr = True
        Heff = gser.series_trunc(sp.expand(nz * (-h0 - h1/2)), ORD)
        say('   h0 =', show(h0, -2, 1), ';  h1 =', show(h1, -2, 1)); say('   H_eff =', show(Heff, -2, 1))
        ph = [('a1', 'a2', {'k': 1}, 'p1', 'b'), ('a1', 'a2', {'k': 1}, 'p1', 'ct')] if Sdr else [('a1', 'a2', {'k': 1}, 'p1', None)]
        Sp = None
        chain = [('V', 'a2'), ('S', {'p': 1, 'k': -1}, 'p2'), ('MV',), ('S', {'p': 1, 'k': -1}, 'p2'), ('V', 'a1')]
        for p_ in ph:
            P = run(Piece(chain, [p_], VX1, 1), acc=3, name='soft ' + which + str(p_[4]))
            Sp = P if Sp is None else {k: sp.expand(Sp[k] + P[k]) for k in P}
        Sx, Sy = xy(Sp)
        Sx = gser.series_trunc(Sx, 3); Sy = gser.series_trunc(Sy, 3)
        say('   S: x =', show(Sx, -2, 2), '; y =', show(Sy, -2, 2))
        xs = gser.series_trunc(sp.expand(Heff * Sx), 0); ys = gser.series_trunc(sp.expand(Heff * Sy), 0)
        say('   soft: x =', show(xs, -2, 0), '; y =', show(ys, -2, 0))
        # soft + its no-site partner, to O(ep): T1 = -i c_f^(1) S_R, T2 = -i [x^(2)]_{<=0} S
        if which == 'Ro':
            cpart = I*(5 + xi)/6
        else:
            cpart = I*((153 + 4*xi + 3*xi**2)/(720*ep) + (1221 - 92*xi + 471*xi**2)/sp.Integer(43200))
        rem_x = gser.series_trunc(sp.expand((Heff - cpart) * Sx), 1); rem_y = gser.series_trunc(sp.expand((Heff - cpart) * Sy), 1)
        say('   soft + partner (to ep^1): x =', show(rem_x, -2, 1), '; y =', show(rem_y, -2, 1))
        say('   [H_eff - partner coefficient] =', show(gser.series_trunc(sp.expand(Heff - cpart), 2), -2, 2))
        x = sp.expand(xh + xs); y = ys
        say('%s s2 RULE (referee): x =' % which, show(x, -2, 0), '; y =', show(y, -2, 0))
        out[which] = dict(c1=str(c1), c2=str(c2), h0=str(h0), h1=str(h1), Heff=str(Heff), Sx=str(Sx), Sy=str(Sy), remx=str(rem_x), remy=str(rem_y), xsoft=str(xs), ysoft=str(ys), x=str(x), y=str(y))
    json.dump(out, open(os.path.join(FW, 'st_rule.json'), 'w'), indent=1)
    say('time %.0fs' % (time.time() - t0))

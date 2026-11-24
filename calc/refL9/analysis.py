"""refL9 analysis: structure coefficients from the exact all-hat projections."""
import os, sys, pickle
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sympy as sp
import red
from red import ep
from run import xi, L, PH, eta

_H = os.path.dirname(os.path.abspath(__file__))
res = pickle.load(open(os.path.join(_H, 'res.pkl'), 'rb'))
if os.path.exists(os.path.join(_H, 'res_fast.pkl')):
    for k, v in pickle.load(open(os.path.join(_H, 'res_fast.pkl'), 'rb')).items():
        if k[:-5] in res:
            res[k[:-5] + '_fastcmp'] = v
        else:
            res[k[:-5]] = v
m = -2*ep
NCHK = [0, 0]


def chk(name, cond):
    NCHK[0] += 1
    NCHK[1] += bool(cond)
    print('  [%s] %s' % ('PASS' if cond else 'FAIL', name))


def lser(e, hi):
    """robust Laurent expansion in ep up to ep^hi of a rational expression (coefficients rational in PH, xi, L)."""
    num, den = sp.fraction(sp.together(e))
    Pn = sp.Poly(sp.expand(num), ep)
    Pd = sp.Poly(sp.expand(den), ep)
    k = min(mm[0] for mm in Pd.monoms())
    dc = {mm[0] - k: c for mm, c in Pd.terms()}
    kn = min(mm[0] for mm in Pn.monoms())
    nc = {mm[0]: c for mm, c in Pn.terms()}
    N = hi + k - kn + 1
    b = [sp.Integer(0)]*max(N, 1)
    d0 = dc[0]
    for n in range(len(b)):
        s = 1 if n == 0 else 0
        s -= sum(dc.get(j, 0)*b[n - j] for j in range(1, n + 1))
        b[n] = sp.cancel(s/d0)
    out = {}
    for i, c in nc.items():
        for n in range(len(b)):
            if i + n - k <= hi:
                out[i + n - k] = out.get(i + n - k, 0) + c*b[n]
    return out


def ser(e, lo=-2, hi=0):
    e = lser(e, hi)
    assert all(i >= lo for i in e if sp.simplify(e[i]) != 0), 'deeper pole'
    return {i: sp.factor(sp.cancel(e.get(i, 0)).subs(PH, -eta)) for i in range(lo, hi + 1)}


def poles(c):
    return sp.expand(c[-2]/ep**2 + c[-1]/ep)


def rgc_coeffs(r):
    # Gamma^{ahat nuhat} = ch ghat + dhh phat phat / p^2 ; p^2 = -1
    ch = (r['Pg'] - r['Ppp']/PH)/(m - 1)
    dhh = -(r['Ppp']/PH - ch)/PH
    out = {'ch': ch, 'dhh': dhh}
    if 'Pgb' in r:
        PB = -1 - PH
        cb = (r['Pgb'] - r['Pbb']/PB)/3
        out['cb'] = cb
        out['dbb'] = -(r['Pbb']/PB - cb)/PB
    return out


def ggg_coeffs(r):
    cA, cB1, cB2, cV = sp.symbols('cA cB1 cB2 cV')
    P1, P2, P3, P4 = sp.symbols('P1 P2 P3 P4')
    # p^2 = -1: phat^2^2/p^2 = -PH^2
    eqs = [sp.Eq(P1, cA*m*PH + cB1*PH + cB2*PH - cV*PH**2),
           sp.Eq(P2, cA*PH + cB1*m*PH + cB2*PH - cV*PH**2),
           sp.Eq(P3, cA*PH + cB1*PH + cB2*m*PH - cV*PH**2),
           sp.Eq(P4, (cA + cB1 + cB2)*PH**2 - cV*PH**3)]
    sol = sp.solve(eqs, [cA, cB1, cB2, cV], dict=True)[0]
    sub = {P1: r['P1'], P2: r['P2'], P3: r['P3'], P4: r['P4']}
    return {k: sp.expand(sp.together(sol[s].subs(sub))) for (k, s) in
            (('FA', cA), ('FB1', cB1), ('FB2', cB2), ('V', cV))}, sol


if __name__ == '__main__':
    print('=== refL9 analysis (all-hat blocks, exact in eta = phat^2/p^2; colour per C_A, resp. per C_A S2)')
    if 'rgc1' in res:
        print('\n--- (i) pure YM one loop rho(p) G(0) c(p) [check of rules]')
        c = rgc_coeffs(res['rgc1'])
        ch, cb = ser(c['ch'], -1, 0), ser(c['cb'], -1, 0)
        print('   F_hat :', ch)
        print('   F_bar :', cb)
        chk('one-loop YM rho G c pole = +xi C_A/(2 ep) (BM: S_sct = -xi C_A/(2ep) S_rhoGc), hat block', sp.simplify(ch[-1] - xi/2) == 0)
        chk('one-loop YM: O(d) covariance, F_hat = F_bar exactly (poles and finite, all eta)',
            all(sp.simplify(ch[i] - cb[i]) == 0 for i in (-1, 0)))
        dh = ser(c['dhh'], -1, 0)
        chk('one-loop YM: non-local phat phat/p^2 coefficient pole free', sp.simplify(dh[-1]) == 0)
    if 'rgcS2' in res:
        print('\n--- (ii) two-loop S2 rho(p) G(0) c(p): hat block')
        c = rgc_coeffs(res['rgcS2'])
        ch = ser(c['ch'])
        dh = ser(c['dhh'])
        print('   F_hat poles: ', sp.factor(ch[-2]), '/ep^2 +', sp.factor(ch[-1]), '/ep')
        print('   F_hat finite:', ch[0])
        print('   d_hh poles :', dh[-2], dh[-1])
        W = -xi*(xi - 1)/144/ep**2 + xi*(79*xi + 17)/1728/ep
        chk('F_hat poles eta independent (exact in eta)', not ch[-2].has(eta) and not ch[-1].has(eta))
        chk('F_hat poles L free', not ch[-2].has(L) and not ch[-1].has(L))
        chk('non-local d_hh pole free (all eta)', sp.simplify(dh[-2]) == 0 and sp.simplify(dh[-1]) == 0)
        chk('F_hat poles = worker -xi(xi-1)/(144ep^2) + xi(79xi+17)/(1728ep)', sp.simplify(poles(ch) - W) == 0)
        chk('xi=1: 2*F_hat pole = KS +1/(9ep) sum S2', sp.simplify(2*poles(ch).subs(xi, 1) - sp.Rational(1, 9)/ep) == 0)
    for kk in sorted(k for k in res if k.endswith('_fastcmp')):
        k0 = kk[:-8]
        chk('%s: version 1 (one-shot FORM product, sympy global Laurent) = version 2 (stepwise FORM with full vectors, term-by-term Laurent), all projections through ep^0' % k0,
            all(sp.simplify(sp.expand(res[k0][k] - res[kk][k])) == 0 for k in res[k0]))
    if 'rgk2S2' in res or 'rgkS2' in res:
        print('\n--- (ii\') two-loop S2 rho(p) G(p) c(0): hat block')
        c = rgc_coeffs(res.get('rgk2S2', res.get('rgkS2')))
        ch = ser(c['ch'])
        dh = ser(c['dhh'])
        print('   F_hat poles: ', sp.factor(ch[-2]), '/ep^2 +', sp.factor(ch[-1]), '/ep')
        print('   F_hat finite:', ch[0])
        W = -xi*(xi - 1)/144/ep**2 + xi*(79*xi + 17)/1728/ep
        chk('k2: F_hat poles eta-, L-independent', not ch[-1].has(eta) and not ch[-1].has(L) and not ch[-2].has(eta))
        chk('k2: d_hh pole free', sp.simplify(dh[-2]) == 0 and sp.simplify(dh[-1]) == 0)
        chk('k2: F_hat poles = k1 = worker', sp.simplify(poles(ch) - W) == 0)
    if 'rgk1' in res:
        print('\n--- (i\') pure YM one loop rho(p) G(p) c(0)')
        c = rgc_coeffs(res['rgk1'])
        ch, cb = ser(c['ch'], -1, 0), ser(c['cb'], -1, 0)
        print('   F_hat :', ch)
        chk('k2 one-loop YM pole = +xi/(2ep), covariant', sp.simplify(ch[-1] - xi/2) == 0 and all(sp.simplify(ch[i] - cb[i]) == 0 for i in (-1, 0)))
    if 'ggg1' in res:
        print('\n--- (iii) pure YM one loop GGG(p,-p,0) all-hat block [check of rules, symmetry factors]')
        c, sol = ggg_coeffs(res['ggg1'])
        s = {k: ser(v, -1, 0) for k, v in c.items()}
        FA = {i: sp.factor(s['FA'][i]/2) for i in s['FA']}
        FB1 = {i: sp.factor(-s['FB1'][i]) for i in s['FB1']}
        FB2 = {i: sp.factor(-s['FB2'][i]) for i in s['FB2']}
        print('   FA', FA, '\n   FB1', FB1, '\n   FB2', FB2, '\n   V', s['V'])
        target = -(17 - 9*xi)/sp.Integer(12)
        chk('one-loop YM GGG pole = -(17-9xi)/(12ep) C_A in FA, FB1, FB2 (BM S_sct (17-9xi)/12 C_A S_GGG)',
            all(sp.simplify(F[-1] - target) == 0 for F in (FA, FB1, FB2)))
        chk('one-loop YM GGG: V_hhh pole free', sp.simplify(s['V'][-1]) == 0)
    if 'gggS2' in res:
        print('\n--- (iv) two-loop S2 GGG(p,-p,0) all-hat block: M_hh = (dhat Gtilde-hat) Ghat Ghat')
        c, sol = ggg_coeffs(res['gggS2'])
        s = {k: ser(v) for k, v in c.items()}
        FA = {i: sp.factor(s['FA'][i]/2) for i in s['FA']}
        FB1 = {i: sp.factor(-s['FB1'][i]) for i in s['FB1']}
        FB2 = {i: sp.factor(-s['FB2'][i]) for i in s['FB2']}
        for nm, F in (('FA', FA), ('FB1', FB1), ('FB2', FB2)):
            print('   %s poles: %s /ep^2 + %s /ep' % (nm, F[-2], F[-1]))
            print('   %s finite: %s' % (nm, F[0]))
        print('   V_hhh poles:', s['V'][-2], s['V'][-1])
        W = -(6*xi**2 - 13*xi - 56)/sp.Integer(144)/ep**2 + (186*xi**2 + 221*xi - 1448)/sp.Integer(1728)/ep
        chk('Bose symmetry FB1 = FB2 (all orders kept)', all(sp.simplify(FB1[i] - FB2[i]) == 0 for i in (-2, -1, 0)))
        chk('locality: FA = FB1 = FB2 in the poles', all(sp.simplify(FA[i] - FB1[i]) == 0 for i in (-2, -1)))
        chk('locality: poles eta independent (exact in eta) and L free',
            all(not FA[i].has(eta) and not FA[i].has(L) and not FB1[i].has(eta) and not FB1[i].has(L) for i in (-2, -1)))
        chk('locality: non-local V_hhh pole free (all eta)', all(sp.simplify(s['V'][i]) == 0 for i in (-2, -1)))
        chk('M_hh poles = worker -(6xi^2-13xi-56)/(144ep^2) + (186xi^2+221xi-1448)/(1728ep)', sp.simplify(poles(FA) - W) == 0)
        chk('xi=1: 2*M_hh = KS (4.11) 7/(8ep^2) - 347/(288ep)',
            sp.simplify(2*poles(FA).subs(xi, 1) - (sp.Rational(7, 8)/ep**2 - sp.Rational(347, 288)/ep)) == 0)
        print('   finite at eta^0:', sp.factor(FA[0].subs(eta, 0)))
        WF = (6*xi**2 - 13*xi - 56)/sp.Integer(144)*L**2 - (28*xi**3 + 136*xi**2 - 371*xi - 3936)/sp.Integer(864)*L \
            + (7520*xi**3 + 22550*xi**2 - 102227*xi - 1139528)/sp.Integer(103680)
        chk('finite part of F_A at eta^0 = worker F^hh_fin', sp.simplify(FA[0].subs(eta, 0) - WF) == 0)
    print('\n%d checks, %d pass, %d FAIL' % (NCHK[0], NCHK[1], NCHK[0] - NCHK[1]))

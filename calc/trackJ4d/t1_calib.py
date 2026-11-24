#!/usr/bin/env python3
"""Track J4d, t1: calibration of the engine (one loop, photon counterterms, two-loop Y^2 TrY^2).

[1] one-loop Ward violation: direct d-dim (x, y) and rule (-c_0), target x = (5+xi)/6, y = 0 (Paper I).
[2] one-loop photon counterterms generated from the bubble: singular -K (with its evanescent khat^2 part) and the
    finite transversality-restoring term; Paper I: S_sct -(2/3)TrY^2/ep (-F^2/4) - TrY^2/(3 ep) A dhat^2 A/2,
    S_fct -(1/3)TrY^2 A dbar^2 A/2 (ratios: transverse : evanescent = 2 : 1; finite = half the transverse pole).
[3] two-loop x[Y^2 TrY^2]: open line with the photon dressed by Pi_R = bubble - K + F; rule (j = 0, 1) and
    direct (two exact G-function loops), target Paper II (153+4xi+3xi^2)/(720 ep) + (471xi^2-92xi+1221)/43200.
xi: exact runs at xi = 0..3, Lagrange interpolation (degree <= 2 expected), checked at xi = 7.
Usage: python3 -I t1_calib.py
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from t3_core import *


def one_loop(XI):
    B = Basis(['k', 'p'])
    k = B.e(0); pk = (-1, 1)
    out = {}
    for pj in ('P1', 'P2'):
        ind = 'mu' if pj == 'P1' else 'p'
        D = Diagram(B)
        D.raw(1, 'g_(1,%s)' % ind)
        D.vertex(1, 'a2').site(1, pk, 'direct', ind).vertex(1, 'a1').photon('a1', 'a2', k, XI)
        D.factor(I)
        T = integrate(D.terms(tag='o1'), B, 'k')
        if pj == 'P1':
            out[pj] = expand_p(T_scale(T, qq(1/(16*I))), B, 'p', 0, extra=0)
        else:
            out[pj] = sp.expand(-expand_p(T_scale(T, qq(1/(4*I))), B, 'p', 0, extra=1))
    xd, yd = proj_xy(out['P1'], out['P2'])
    Bq = Basis(['q'])
    q = Bq.e(0); mq = (-1,)
    D = Diagram(Bq)
    D.raw(1, 'g_(1,mu)')
    D.vertex(1, 'a2').site(1, q, 'rule').vertex(1, 'a1').photon('a1', 'a2', mq, XI)
    D.factor(I/(16*I))
    cj = outer_to_cj({}, D.terms(tag='o1r'), Bq, 'q')
    return xd, yd, lemma(cj)


def two_loop_vp(cv, XI, mode):
    if mode == 'direct':
        B = Basis(['k', 'm', 'p'])
        k = B.e(0); pk = (-1, 0, 1)
        out = {}
        for pj in ('P1', 'P2'):
            ind = 'mu' if pj == 'P1' else 'p'
            tot = {}
            for pieces in (['b'], ['c']):
                D = Diagram(B)
                D.raw(1, 'g_(1,%s)' % ind)
                D.vertex(1, 'a2').site(1, pk, 'direct', ind).vertex(1, 'a1')
                photon_chain(D, 'a1', 'a2', k, XI, pieces, ['m'], cv)
                D.factor(I)
                T = D.terms(tag='vp' + pj + pieces[0])
                if pieces == ['b']: T = integrate(T, B, 'm')
                tot = T_merge(tot, integrate(T, B, 'k'))
            if pj == 'P1':
                out[pj] = expand_p(T_scale(tot, qq(1/(16*I))), B, 'p', 0, extra=0)
            else:
                out[pj] = sp.expand(-expand_p(T_scale(tot, qq(1/(4*I))), B, 'p', 0, extra=1))
        return proj_xy(out['P1'], out['P2'])
    B = Basis(['q', 'm'])
    q = B.e(0); mq = (-1, 0)
    cj = {}
    for pieces in (['b'], ['c']):
        D = Diagram(B)
        D.raw(1, 'g_(1,mu)')
        D.vertex(1, 'a2').site(1, q, 'rule').vertex(1, 'a1')
        photon_chain(D, 'a1', 'a2', mq, XI, pieces, ['m'], cv)
        D.factor(I/(16*I))
        T = D.terms(tag='vpr' + pieces[0])
        if pieces == ['b']: T = integrate(T, B, 'm')
        outer_to_cj(cj, T, B, 'q')
    return lemma(cj), lemma(cj, weights='literal'), cj_values(cj)


if __name__ == '__main__':
    say('NORD =', NORD)
    say('[1] one loop')
    R = {x_: one_loop(x_) for x_ in (0, 1, 2, 7)}
    xd = interp_xi({x_: R[x_][0] for x_ in (0, 1, 2)}); yd = interp_xi({x_: R[x_][1] for x_ in (0, 1, 2)})
    xr = interp_xi({x_: R[x_][2] for x_ in (0, 1, 2)})
    say('    direct d-dim: x =', nice(xd), ' y =', nice(yd), '  (xi=7 check:', sp.expand(xd.subs(xi, 7) - R[7][0]) == 0, ')')
    say('    rule (-c0):   x =', nice(xr), '   both = (5+xi)/6:', sp.expand(xr - (5 + xi)/6) == 0 and sp.expand(xd - (5 + xi)/6) == 0)
    say('[2] photon counterterms from the bubble')
    cv, info = photon_counterterms()
    say('    -K[i Pi]: Kb^2 g:', info['cg_s'], ', Kb Kb:', info['ck_s'], ', Khat^2 g:', info['ch_s'])
    say('    finite restoring Kb^2 g:', info['cg_f'])
    say('    transverse (Kb Kb = -Kb^2 g):', sp.expand(info['ck_s'] + info['cg_s']) == 0,
        '; evanescent/transverse =', sp.simplify(info['ch_s']/info['ck_s']), '; finite/transverse pole residue =',
        sp.simplify(info['cg_f']/(info['cg_s']*ep)))
    say('[3] two loops, x[Y^2 TrY^2]')
    target = (153 + 4*xi + 3*xi**2)/(720*ep) + (471*xi**2 - 92*xi + 1221)/sp.Integer(43200)
    RR = {x_: two_loop_vp(cv, x_, 'rule') for x_ in (0, 1, 2, 7)}
    xr2 = interp_xi({x_: RR[x_][0] for x_ in (0, 1, 2)}); xl2 = interp_xi({x_: RR[x_][1] for x_ in (0, 1, 2)})
    for j in sorted(RR[0][2]):
        say('    c_%d =' % j, nice(interp_xi({x_: RR[x_][2][j] for x_ in (0, 1, 2)})))
    say('    rule    x =', nice(xr2), '  - Paper II =', sp.simplify(xr2 - target), '  (xi=7 check:', sp.expand(xr2.subs(xi, 7) - RR[7][0]) == 0, ')')
    say('    literal x =', nice(xl2))
    RD = {x_: two_loop_vp(cv, x_, 'direct') for x_ in (0, 1, 2)}
    xd2 = interp_xi({x_: RD[x_][0] for x_ in RD}); yd2 = interp_xi({x_: RD[x_][1] for x_ in RD})
    say('    direct  x =', nice(xd2), ' y =', nice(yd2), '  - Paper II =', sp.simplify(zred(xd2) - target))
    say('done (%.0fs)' % (time.time() - T0))

"""
Tr Y^5 Tr Y^2 part of the three-loop three-photon function at (k,-k,0), k four-dimensional
(u = 0), BMHV, general xi:

  i Gamma^{m1 m2 m3}(k,-k,0) |_{Tr Y^5 Tr Y^2} = -a^3 e TrY^5 TrY^2 K3 epsbar^{m1 m2 m3 s} kbar_s

(1) the two-loop TrY^5 diagrams of calc/trackM2/twoloop.py with the internal photon propagator
    -i D replaced by -i D Pi_R D, Pi_R the renormalised one-loop BMHV photon self-energy
    (bubble + singular counterterm + finite counterterm of Paper I/II);
(2) the one-loop triangle with the two-loop Y^2 TrY^2 fermion counterterms (kinetic and vertex).

Photon self-energy (coefficient of a TrY^2; r photon momentum, D5 = -r^2, bar/hat Minkowski):
  pi = -I0/(d-1) [(2-d) rbar rbar + gbar (d/2 rbar^2 + rhat^2)]          I0 = G(1,1) D5^-e
       + 1/(3e) [-2 rbar rbar + gbar (2 rbar^2 + rhat^2)]                    (S_sct^1)
       + 1/3 gbar rbar^2                                                      (S_fct^1)
     = P1 rbar rbar + P2 gbar.
Dressed photon factor (bar indices): -i P Pi P / D5^2, P = gbar + (1-xi) rbar rbar/D5, i.e.
  g-part:   -P2/D5^2                       (replaces the tree weight 1/D5 of part F)
  rr-part:  -[W0 + (1-xi) W1 + (1-xi)^2 W2]/D5^2   (replaces (1-xi)/D5^2 of part G)
  W0 = P1, W1 = 2(P1 rbar^2 + P2)/D5, W2 = (P1 rbar^4 + P2 rbar^2)/D5^2.
"""
import os
import sys
import time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from common import load_twoloop_u0, FLD, e, vadd, vscale, vmul, vdump, vload
from engine import G, F2
from kite import F2x

tl = load_twoloop_u0()
RR = tl.RR
P11, P12, P22 = tl.P11, tl.P12, tl.P22
EPS = FLD(e)
DD = 4 - 2*EPS
I0 = G(1, 0, 1, 0)                      # G(1,1) value dict (times D5^-e)

rb2 = tl.bar[(1, 1)] - 2*tl.bar[(1, 2)] + tl.bar[(2, 2)]     # rbar^2 (Minkowski)
rf2 = P11 - 2*P12 + P22                                    # r^2 = -D5
rh2 = rf2 - rb2                                            # rhat^2 = h

# Weights as polynomials in D5 and h = rhat^2 (rbar^2 = -D5 - h), so that powers of D5 become
# index shifts of the rung and only powers of h multiply the trace before the hat average.
_D5, _h, _I0 = __import__("sympy").symbols("D5 h I0")


def _weights_sym():
    import sympy as sp
    d = 4 - 2*sp.Symbol('e')
    ee = sp.Symbol('e')
    rb = -_D5 - _h
    P1 = -_I0*(2 - d)/(d - 1) - sp.Rational(2, 3)/ee
    P2 = -_I0/(d - 1)*(d/2*rb + _h) + (2*rb + _h)/(3*ee) + rb/3
    W = {"F": (-P2, 2), "G0": (-P1, 2), "G1": (-2*(P1*rb + P2), 3), "G2": (-(P1*rb**2 + P2*rb), 4)}
    return W


def weights():
    """{name: [(FLD coefficient, h power b, net D5 denominator power m, kind)]}, kind 'b' carries
    I0 = G(1,1) D5^-e, kind 'c' the counterterms; the /D5^m and the overall sign are included."""
    import sympy as sp
    out = {}
    for name, (expr, m0) in _weights_sym().items():
        pol = sp.Poly(sp.expand(expr), _D5, _h, _I0)
        lst = []
        for (a, b, c), co in pol.terms():
            lst.append((FLD.from_expr(sp.together(co)), b, m0 - a, 'b' if c == 1 else 'c'))
            assert c in (0, 1)
        out[name] = lst
    return out


_hp = {}


def hpow(b):
    if b not in _hp:
        _hp[b] = rh2**b if b else RR.one
    return _hp[b]


def integrate_x(rd, idx, kind):
    """sum over D-monomials; idx = (a1..a4, a5) with a5 integer part; kind b: rung + e, x I0."""
    val = {}
    for mon, c in rd.terms():
        a = [idx[i] - mon[i] for i in range(5)]
        if kind == 'b':
            v = F2x(a[0], a[1], a[2], a[3], a[4], 1)
        else:
            v = F2(*a)
        if v:
            val = vadd(val, vscale(v, c))
    if kind == 'b':
        val = vmul(val, I0)
    return val


def _one(args):
    order, part, tree = args
    W = {"F": [(FLD(1), 0, 1, 'c')], "G1": [(FLD(1), 0, 2, 'c')]} if tree else weights()
    res = {}
    P = tl.diagram_trace(order, part)
    r = tl.RQ_to_RR(tl.frame_to_RQ(P))
    idx0 = list(tl.denom_index(order, part))
    for name, pieces in W.items():
        if name[0] != part:
            continue
        # group by h power
        byb = {}
        for (co, b, m, kind) in pieces:
            byb.setdefault(b, []).append((co, m, kind))
        for b, lst in byb.items():
            rd = tl.to_D(tl.moments(r*hpow(b)))
            for (co, m, kind) in lst:
                v = integrate_x(rd, idx0[:4] + [m], kind)
                key = (name, kind)
                res[key] = vadd(res.get(key, {}), vscale(v, co/(6*tl.KB2)))
    return {k: vdump(v) for k, v in res.items()}


def compute(verbose=True, tree=False, nproc=1):
    """returns {(name, kind): value dict} (coefficient of -a^3 e TrY^5 TrY^2, -k^2 = 1, u = 0);
    kind 'b' = bubble (scales as (-k^2)^(-3e)), 'c' = photon counterterms ((-k^2)^(-2e)).
    tree=True: tree photon weights (test: must reproduce twoloop.py at u = 0)."""
    jobs = [(o, p, tree) for o in tl.orderings() for p in ("F", "G")]
    if nproc > 1:
        import multiprocessing as mpc
        with mpc.get_context("fork").Pool(nproc) as pool:
            parts = pool.map(_one, jobs, chunksize=1)
    else:
        parts = []
        for j in jobs:
            t0 = time.time()
            parts.append(_one(j))
            if verbose:
                print(j[1], j[0], "%.1fs" % (time.time() - t0), flush=True)
    res = {}
    for pr in parts:
        for k, v in pr.items():
            res[k] = vadd(res.get(k, {}), vload(v))
    return res

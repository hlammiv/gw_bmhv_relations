# Referee J6e (c): photon vertex + self-energy block, BMHV(c_gamma) - NDR, massive photon (UV part only),
# for ubar gbar^mu P_L d at zero momenta; general xi_A.  Then assembly of R_DR with own box (b_box.pkl).
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pickle
import numpy as np
import sympy as sp
from eng import *
from b_box import ndr_reduce_line, c, xi, tau, a, eps

HALF = sp.Rational(1, 2)
PLt = [(HALF, []), (-HALF, [('5',)])]
PR4 = np.eye(4) / 2 + G5 / 2; PL4 = np.eye(4) / 2 - G5 / 2
MU = 1
PV = [3, 1, 2, 5]
PSL = slash4(PV)

def proj_line(M):
    """X = cL g^1 P_L + cR g^1 P_R -> (cL, cR)"""
    return (-np.trace(M @ G[MU] @ PR4) / 2, -np.trace(M @ G[MU] @ PL4) / 2)

def photon_opts(part):
    if part == 'F':
        return [(sp.Integer(1), ('b', 'A'), ('b', 'A'), {}), (c**2, ('h', 'A'), ('h', 'A'), {})]
    o = []
    for (w1, k1) in ((1, ('g', 1, 1)), (-(1 - c), ('g', 1, 0))):
        for (w2, k2) in ((1, ('g', 1, 1)), (-(1 - c), ('g', 1, 0))):
            o.append((-(1 - xi) * w1 * w2, ('S', 'q1'), ('S', 'q2'), {'q1': k1, 'q2': k2}))
    return o

def eval_line(template, slots0, part, want):
    """template tokens: 'PH1','PH2' photon vertices, ('S',id) k-slots, other tokens; want 'vertex' or 'self'.
    returns BMHV projected coefficient (cL) times tensor factor."""
    tot = sp.Integer(0)
    for (wp, A1, A2, ex) in photon_opts(part):
        slots = dict(slots0); slots.update(ex)
        r, tf = tensor_factor(len(slots))
        toks0 = []
        for t in template:
            if t == 'PH1': toks0.append(A1)
            elif t == 'PH2': toks0.append(A2)
            else: toks0.append(t)
        # expand P_L markers
        expanded = [(sp.Integer(1), [])]
        for t in toks0:
            if t == 'PL':
                expanded = [(cf * c2, tt + t2) for cf, tt in expanded for c2, t2 in PLt]
            else:
                expanded = [(cf, tt + [t]) for cf, tt in expanded]
        for cf, toks in expanded:
            for cc, asg in tensor_reduce(slots):
                tt = []; dots = []
                for t in toks:
                    tt.append(asg[t[1]] if t[0] == 'S' else t)
                for sid, x in asg.items():
                    if x[0] == 'p': dots.append(x[1])
                sg, bars, hats, s5 = normal(tt, 'BMHV')
                for hc, rem in reduce_hats(hats):
                    assert not rem
                    M = bar_matrix(bars, dots, PV)
                    if s5: M = M @ G5
                    cl, cr = proj_line(M)
                    if abs(cl) > 1e-12:
                        tot += wp * cf * cc * sg * hc * tosym(cl) * tf
    return sp.expand(tot.subs(nh, Dsym - 4))

def eval_ndr(lst_labels_fn, slot_ids, part, ext):
    """NDR: D-dim string with external label 'mu' (4-dim W index) or 'p' (pslash)."""
    tot = sp.Integer(0)
    ids = list(slot_ids) + (['q1', 'q2'] if part == 'X' else [])
    wp = sp.Integer(1) if part == 'F' else -(1 - xi)
    r, tf = tensor_factor(len(ids))
    for m in matchings(ids):
        lab = {}
        for (x, y) in m:
            lab[x] = lab[y] = 'L' + x + y
        for (cf, seq) in lst_labels_fn(lab, part):
            for c1, rem in ndr_reduce_line(seq):
                # rem must be [ext] (single uncontracted 4-dim object), or dot-labels already removed
                assert rem == [ext], rem
                tot += wp * cf * c1 * tf
    return sp.expand(tot)

# ---------------- vertex: gamma^a S(-k) gbar^mu P_L S(-k) gamma_a ;  iGamma = delta_V * tree
def vertex():
    res = {}
    for part in ('F', 'X'):
        tpl = ['PH1', ('S', 'k1'), ('B', G[MU]), 'PL', ('S', 'k2'), 'PH2']
        cb = eval_line(tpl, {'k1': ('g', 1, 1), 'k2': ('g', 1, 1)}, part, 'vertex')
        def seqs(lab, part):
            A1 = 'A' if part == 'F' else lab['q1']; A2 = 'A' if part == 'F' else lab['q2']
            return [(sp.Integer(1), [A1, lab['k1'], 'mu', lab['k2'], A2])]
        cn = eval_ndr(seqs, ['k1', 'k2'], part, 'mu')
        # delta_V = QQ * cfac * 2/(D-2) / eps   (units alpha/4pi)
        res[part] = (cb, cn)
    return res

# ---------------- self-energy, O(p): Sigma = Q^2 * cfac * 2/((D-2) eps)
# 1/(k+p)^2 -> 1/k^2 - 2 k.p/k^4 ; numerator (pslash + kslash)
def selfenergy():
    res = {}
    for part in ('F', 'X'):
        cbt = sp.Integer(0)
        # term 1: gamma^a pslash gamma_a / k^2      (Feynman: r=0 or with q slots r=1)
        t1 = ['PH1', ('B', PSL), 'PH2']
        cbt += eval_line(t1, {}, part, 'self')
        # term 2: -2 (k.p) gamma^a kslash gamma_a / k^4
        t2 = ['PH1', ('S', 'k1'), 'PH2']
        cbt += -2 * eval_line(t2, {'k1': ('g', 1, 1), 'd1': ('p', 0, 1)}, part, 'self')
        res[part] = cbt
    return res

if __name__ == '__main__':
    V = vertex()
    S = selfenergy()
    # BMHV self-energy: Sigma_L = coefficient of pslash P_L ; proj_line gives coefficient of g^1 P_L for a
    # string that is proportional to pslash -> divide by p_1 = eta_11 p^1 = -p^1
    p_1 = ETA[MU] * PV[MU]
    out = {}
    for part in ('F', 'X'):
        cb, cn = V[part]
        dv = sp.limit(sp.simplify(((cb - cn) * 2 / (Dsym - 2)).subs(Dsym, 4 - 2 * eps)) / eps, eps, 0)
        print('vertex', part, ' BMHV(4)=', sp.simplify(cb.subs(Dsym, 4)), ' NDR(4)=', sp.simplify(cn.subs(Dsym, 4)),
              '  BMHV-NDR (x Q1Q2) =', sp.factor(dv))
        out[('V', part)] = dv
    # NDR self energy: gamma^a pslash gamma_a = (2-D) pslash ; -2 k.p gamma^a kslash gamma_a -> -2 (2-D) pslash / D (x k^2)
    for part in ('F', 'X'):
        cbS = S[part] / p_1
        if part == 'F':
            cnS = (2 - Dsym) - 2 * (2 - Dsym) / Dsym
        else:
            # -(1-xi)[ kslash pslash kslash / k^2 ... ] done by hand below
            # kslash (pslash+kslash) kslash /k^2 (1/(k+p)^2) at O(p): kslash pslash kslash/k^4 - 2 k.p kslash kslash kslash/k^6
            # <kslash pslash kslash> = k^2 (2/D - 1) pslash ; <k.p kslash k^2> = k^4 pslash / D
            cnS = -(1 - xi) * ((2 / Dsym - 1) - 2 / Dsym)
        ds = sp.limit(sp.simplify(((cbS - cnS) * 2 / (Dsym - 2)).subs(Dsym, 4 - 2 * eps)) / eps, eps, 0)
        print('self ', part, ' BMHV(4)=', sp.simplify(cbS.subs(Dsym, 4)), ' NDR(4)=', sp.simplify(sp.sympify(cnS).subs(Dsym, 4)),
              '  BMHV-NDR Sigma_L (x Q^2) =', sp.factor(ds))
        out[('S', part)] = ds
    dV = sp.expand(out[('V', 'F')] + out[('V', 'X')])
    dS = sp.expand(out[('S', 'F')] + out[('S', 'X')])
    Q1, Q2 = sp.symbols('Q1 Q2')
    # LSZ: amplitude factor (1 + Sigma_L/2) per leg (propagator i/(pslash - Sigma))
    Pg = sp.expand(Q1 * Q2 * dV + (Q1**2 + Q2**2) * dS / 2)
    print('P_gamma =', sp.collect(Pg, [Q1 * Q2, Q1**2 + Q2**2]))
    worker = Q1 * Q2 * ((c**2 + 4 * c + 7) - xi * (c**2 + 4 * c - 5)) / 6 + (Q1**2 + Q2**2) * (c - 1) * ((2 * c + 1) + xi * (c + 2)) / 6
    print('P_gamma - worker formula =', sp.simplify(Pg - worker))
    print('P_gamma at c=1:', sp.simplify(Pg.subs(c, 1)))
    # ---- assembly with own box
    box = pickle.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'b_box.pkl'), 'rb'))
    hb = box[('b', 'F')] + box[('b', 'X')]; hc2 = box[('c2', 'F')] + box[('c2', 'X')]
    Qu, Qd, Qe = sp.Rational(2, 3), -sp.Rational(1, 3), -1
    Bbeta = Qu * Qe * hb + Qd * Qe * hc2      # (u-nu, d-nu classes have Q_nu = 0)
    Bmu = (-1) * (-1) * hc2                    # mu - e in class c2
    dB = sp.factor(sp.expand(Bbeta - Bmu))
    print('B_beta =', sp.factor(Bbeta)); print('B_mu =', sp.factor(Bmu)); print('B_beta - B_mu =', dB)
    X = tau / 2 - 2 * a
    print('  check vs 4(X-2)/3 + 2/3 (c^2-1)(tau-1):', sp.simplify(dB - (sp.Rational(4, 3) * (X - 2) + sp.Rational(2, 3) * (c**2 - 1) * (tau - 1))))
    Pq = Pg.subs({Q1: Qu, Q2: Qd}); Pl = Pg.subs({Q1: 0, Q2: -1})
    RDR = sp.expand(-(Pq - Pl) + dB)       # R_lambda = 0 (J6d, restoring counterterm)
    print('R_DR =', sp.collect(sp.factor(RDR), xi))
    wR = (5 * c**2 + 2 * c + 5) / sp.Integer(27) + (c - 1)**2 * xi / 27 - sp.Rational(2, 3) * (4 * a - c**2 * tau + c**2 + 3)
    print('R_DR - worker =', sp.simplify(RDR - wR))
    dr_b = tau / 2 - 3 - 2 * a; dr_c2 = tau / 2 - 1 - 2 * a
    Drbeta = 2 * Qu * Qd + dr_b * Qu * Qe + dr_c2 * Qd * Qe; Drmu = dr_c2
    print('R_DR(c=1) + (Dr_beta - Dr_mu) =', sp.simplify(RDR.subs(c, 1) + Drbeta - Drmu))
    print('R_DR(c=0) =', sp.factor(RDR.subs(c, 0)))
    for (tv, av) in [(1, -sp.Rational(3, 4)), (0, -1), (2, 0), (0, 0), (1, 1), (sp.Rational(1, 3), sp.Rational(5, 7))]:
        print('  (tau,a)=(%s,%s): R_DR(c=1)=%s  -(Dr_b-Dr_mu)=%s  R_DR(c=0,xi=1)=%s  R_DR(c=0,xi=0)=%s' % (
            tv, av, RDR.subs({c: 1, tau: tv, a: av}), -(Drbeta - Drmu).subs({tau: tv, a: av}),
            RDR.subs({c: 0, tau: tv, a: av, xi: 1}), RDR.subs({c: 0, tau: tv, a: av, xi: 0})))

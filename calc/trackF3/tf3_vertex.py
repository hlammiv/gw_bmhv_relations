"""Track F3: assembly of the theory-B one-loop zero-mode vertex at khat_e != 0 and of the self-energy column.

Conventions (derived in trackF_vertex.tex Sec. 2):
  vertex absorbing a bulk photon K = (k, khat):  Gamma^mu(K) = i gamma^mu Y E(khat),  Gamma^a(K) = i Y_LR c_a E(khat);
  tree Ward identity (Y_L = Y_R = Y_LR = 1):  K_M Gamma^M(K) = D(p+k) E(khat) - E(khat) D(p).
  G(q) = (-i qslash + DD) int dt e^{-t (q^2 + H)},  D_MN(L) = int ds e^{-s L^2} [delta_MN - (1-xi) s L_M L_N].
  Sigma(p)            = e^2 int_L D_MN(L) Gamma^M(L) G(p-l) Gamma^N(-L)
  Lambda^M(p', p; Ke) = e^2 int_L D_MN(L) Gamma^M(L) G(p'-l) Gamma_ext^M(Ke) G(p-l) Gamma^N(-L),   p' = p + k_e.
  Exact operator identity:  Ke_M Lambda^M = E_e Sigma(p) - Sigma(p') E_e   (charged partner).
Units: Lambda in i e^2 (4pi)^(-2-n/2) ("L units", Lambda^mu_00 = [gamma^mu L1 + ...]); Sigma in e^2 (4pi)^(-2-n/2).
  Lambda_L = - int ds dt1 dt2 rho^-2 e^-Delta sig^(-n/2) <4D> <T> [1 | -(1-xi) s],
  Sigma~   = - int ds dt    rho^-2 e^-Delta sig^(-n/2) <4D> <T> [1 | -(1-xi) s],
with <T> = gauss_average of the transverse chain (tf3_wick) and <4D> the y-averaged numerator (tf3_dirac).
Charges (mismatch by hand): 4D-polarization vertices Y = Y_R on even forms, Y_L on odd forms
  (Y = (Y_R+Y_L)/2 - (Y_L-Y_R)/2 (-1)^F); transverse-polarization vertices Y_LR c_a.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import sympy as sy
import tf3_wick as W
import tf3_dirac as Dd

u1, u2, u = sy.symbols('u1 u2 u')
YR, YL, YLR = sy.symbols('Y_R Y_L Y_LR')
R2W = sy.sqrt(2 * W.w)
LV, KE, ML = {'l': 1}, {'k': 1}, {'l': -1}


def Yop():
    return W.lin(((YR + YL) / 2, W.one()), (-(YL - YR) / 2, W.parity()))


def _X(kind):
    """transverse factor of an internal vertex: '1' (4D polarization), 'c' (c_a, Feynman), 'lc' (sqrt(2w) ell.c)"""
    if kind == '1':
        return W.one(), None
    if kind == 'c':
        a = W.fresh()
        return W.c(a), a
    return W.lin((R2W, W.c(('v', LV)))), None


def vertex_terms(ext='mu', charges=True):
    """list of dicts: 4D spec, transverse chain, charge coefficient, weight type ('F' Feynman, 'G' gauge)."""
    terms = []
    specs = [('F', 'g', '1', 'g', '1', YR**2), ('F', '1', 'c', '1', 'c', YLR**2),
             ('G', 'l', '1', 'l', '1', YR**2), ('G', 'l', '1', '1', 'lc', YR * YLR),
             ('G', '1', 'lc', 'l', '1', YR * YLR), ('G', '1', 'lc', '1', 'lc', YLR**2)]
    for wt, left4, leftT, right4, rightT, ch in specs:
        for b2 in (0, 1):
            for b1 in (0, 1):
                XL, a = _X(leftT)
                if leftT == 'c':
                    XR = W.c(a)
                else:
                    XR, _ = _X(rightT)
                if ext == 'mu':
                    Xe, mid, che = (Yop() if charges else W.one()), 'gmu', 1
                else:
                    Xe, mid, che = W.lin((R2W, W.c(('v', KE)))), '1', (YLR if charges else 1)
                chain = [W.E(LV), XL, W.DD() if b2 else W.one(), W.Hev(u2), Xe, W.E(KE),
                         W.DD() if b1 else W.one(), W.Hev(u1), XR, W.E(ML)]
                g = W.chain_value(chain)
                if not g:
                    continue
                T = W.gauss_average(g)
                if not charges:
                    pass
                else:
                    T = T * ch * che
                T = sy.expand(T, power_exp=False)
                if T == 0:
                    continue
                terms.append(dict(wt=wt, left=left4, right=right4, b2=b2, b1=b1, mid=mid, T=T,
                                  label=f'{wt}:{left4}{leftT}|{right4}{rightT} b={b2}{b1}', a0=_a0(g)))
    return terms


def sigma_terms(side=None, charges=True):
    """self-energy terms; side None: <0|Sigma|0>; 'left': <0|E_e Sigma|0>; 'right': <0|Sigma E_e|0>."""
    terms = []
    specs = [('F', 'g', '1', 'g', '1', YR**2), ('F', '1', 'c', '1', 'c', YLR**2),
             ('G', 'l', '1', 'l', '1', YR**2), ('G', 'l', '1', '1', 'lc', YR * YLR),
             ('G', '1', 'lc', 'l', '1', YR * YLR), ('G', '1', 'lc', '1', 'lc', YLR**2)]
    for wt, left4, leftT, right4, rightT, ch in specs:
        for b in (0, 1):
            XL, a = _X(leftT)
            XR = W.c(a) if leftT == 'c' else _X(rightT)[0]
            chain = [W.E(LV), XL, W.DD() if b else W.one(), W.Hev(u), XR, W.E(ML)]
            if side == 'left':
                chain = [W.E(KE)] + chain
            elif side == 'right':
                chain = chain + [W.E(KE)]
            g = W.chain_value(chain)
            if not g:
                continue
            T = sy.expand(W.gauss_average(g) * (ch if charges else 1), power_exp=False)
            if T == 0:
                continue
            terms.append(dict(wt=wt, left=left4, right=right4, b=b, T=T, label=f'{wt}:{left4}{leftT}|{right4}{rightT} b={b}',
                              a0=_a0(g)))
    return terms


e1, e2, e0 = sy.symbols('e1 e2 e0')     # e = 1 - u = -expm1(-2 w t), computed stably


def stable_form(T):
    """rewrite in e_i = 1 - u_i and expand, exponent included: every monomial is then e^a sig^-k with e = O(w t),
    so there is no catastrophic cancellation between large terms at tiny proper times."""
    T = sy.expand(T.subs({u1: 1 - e1, u2: 1 - e2, u: 1 - e0}), power_exp=False)
    exps = {a for a in T.atoms(sy.exp)}
    if not exps:
        return T
    out = 0
    for ex in exps:
        part = sy.expand(T.coeff(ex))
        out += sy.exp(sy.expand(ex.args[0])) * part
    assert sy.expand(T - sum(ex * T.coeff(ex) for ex in exps)) == 0
    return out


def _a0(g):
    a0s = {sy.expand(-lw.coeff(W.ll)) for lw in g}
    assert len(a0s) == 1, a0s
    return a0s.pop()


# --------------------------------------------------------------------------------------------------------------
class Numeric:
    """numerical evaluation of a list of terms with fixed numeric parameters (omega, kk, charges)."""
    def __init__(self, terms, p, pp, kind='vertex'):
        self.kind = kind
        self.p, self.pp = np.array(p, float), np.array(pp, float)
        self.terms = terms
        for t in terms:
            if kind == 'vertex':
                if t['mid'] == 'gmu':
                    t['pm'] = [Dd.vertex_numerator(self.p, self.pp, t['left'], t['b2'], 'gmu', t['b1'], t['right'], mu=m)
                               for m in range(4)]
                else:
                    t['pm'] = [Dd.vertex_numerator(self.p, self.pp, t['left'], t['b2'], '1', t['b1'], t['right'])]
            else:
                t['pm'] = [Dd.sigma_numerator(self.p, t['left'], t['b'], t['right'])]
            args = (e1, e2, W.w, W.sig, W.kk, W.n, YR, YL, YLR) if kind == 'vertex' else (e0, W.w, W.sig, W.kk, W.n, YR, YL, YLR)
            t['f'] = sy.lambdify(args, stable_form(t['T']), 'numpy')
            t['a0f'] = sy.lambdify((u1, u2, u), t['a0'], 'numpy')

"""Track F7: transverse factors of the two-loop gamma5-odd fermion loop of theory B (one internal bulk photon,
all external legs at khat_e = 0, so the net injected transverse momentum is Khat = 0).

Conventions as calc/trackF4/tf4_common.py: one direction = oscillator a + fermion psi,
  DD = sqrt(2w)(psi^dag a + psi a^dag), H = DD^2 = 2w(N_B + N_F), c = psi^dag - psi, E(khat) = exp(i khat xhat),
  xhat = (a + a^dag)/sqrt(2w), so E(khat) = D(alpha) (boson displacement), alpha = i khat/sqrt(2w).

Between the two internal photon vertices only DD's and heat kernels act on the transverse space, and they commute,
so the transverse factor of any assignment depends only on the two arcs:
   W^{EE}_{mA mB}(tA, tB) = Str[(-1)^F E(kh) DD^mA e^{-tA H} E(-kh) DD^mB e^{-tB H}]          (4D photon polarization)
   W^{cc}_{mA mB}(tA, tB) = sum_a Str[(-1)^F c_a E(kh) DD^mA e^{-tA H} c_a E(-kh) DD^mB e^{-tB H}]  (transverse pol.)
with DD^{2j+e} = H^j DD^e, H e^{-tH} = -d/dt e^{-tH}.  Base functions (e = 0, 1), u = e^{-2w tA}, v = e^{-2w tB}:
   W^{EE}_{00} = exp(-lam (1-u)(1-v)/(1-uv)),  lam = kh^2/2w
   W^{cc}_{00} = n (v-u)/(1-uv) W^{EE}_{00},  W^{cc}_{11} = W^{cc,par}_{11} - (n-1)(v-u)/(1-uv) W^{EE}_{11}
(the last from the graded reordering of c_a past DD_1, a orthogonal to kh), and the result W^{EE}_{11} = W^{cc,par}_{11}
= 0 identically, so W^{cc}_{11} = 0: an arc with an odd number of DD's kills the transverse factor.  Derived here with the displacement
generating function; checked against explicit matrices in w1_transverse.py.
"""
import sympy as sp

al, alb, be, beb, u, v, w = sp.symbols('alpha alphabar beta betabar u v w')
tA, tB, kap, lam, n = sp.symbols('tA tB kappa lam n', positive=True)


def _G():
    """Tr[D(al,alb) u^N D(be,beb) v^N] for independent al, alb, be, beb (D(a,ab) = exp(a a^dag - ab a))."""
    XY = al * beb / u - alb * be * u
    gam = al + be * u
    dlt = alb + beb / u
    ww = u * v
    return sp.exp(XY / 2 - gam * dlt * (1 + ww) / (2 * (1 - ww))) / (1 - ww)


G = _G()


# operator insertions next to a displacement, as differential operators on G (independent variables):
#   D a^dag = (d/dal - alb/2) D,  D a = (-al/2 - d/dalb) D  (for the D(al) factor; same with be for D(be))
def Dadag(f, a, ab):
    return sp.diff(f, a) - ab / 2 * f


def Da(f, a, ab):
    return -a / 2 * f - sp.diff(f, ab)


def _sub(expr):
    """alpha = i kappa, alphabar = -i kappa, beta = -alpha, betabar = -alphabar (E(kh) ... E(-kh)), kappa^2 = lam."""
    e = expr.subs({al: sp.I * kap, alb: -sp.I * kap, be: -sp.I * kap, beb: sp.I * kap})
    return sp.simplify(e)


def base_functions():
    """Return dict of sympy expressions in (u, v, lam, w, n)."""
    # Tr[D a^dag u^N D^dag a v^N] etc.: first factor D(al) carries the left insertion, second D(be) the right one.
    t_adag_a = _sub(Da(Dadag(G, al, alb), be, beb))          # Tr[D a^dag u^N D' a v^N]
    t_a_adag = _sub(Dadag(Da(G, al, alb), be, beb))          # Tr[D a u^N D' a^dag v^N]
    t_a_a = _sub(Da(Da(G, al, alb), be, beb))                # Tr[D a u^N D' a v^N]
    t_adag_adag = _sub(Dadag(Dadag(G, al, alb), be, beb))    # Tr[D a^dag u^N D' a^dag v^N]
    G0 = _sub(G)
    W00 = sp.simplify((1 - u * v) * G0)
    W11 = sp.simplify(2 * w * (u * t_adag_a - v * t_a_adag))
    C00par = sp.simplify((v - u) * G0)
    C11par = sp.simplify(2 * w * (t_a_a - u * v * t_adag_adag))
    out = dict(W00=W00, W11=W11, C00par=C00par, C11par=C11par)
    out = {k: sp.simplify(e.subs(kap, sp.sqrt(lam))) for k, e in out.items()}
    # numerically stable clean forms, verified to equal the generating-function results
    clean = {'W00': sp.exp(-lam * (1 - u) * (1 - v) / (1 - u * v))}
    clean['C00par'] = (v - u) / (1 - u * v) * clean['W00']
    for k in ('W00', 'C00par'):
        assert sp.simplify(sp.log(out[k] / clean[k]).expand(force=True)) == 0 or \
            all(abs(complex((out[k] - clean[k]).subs({u: uu, v: vv, lam: ll}))) < 1e-12
                for uu, vv, ll in ((0.3, 0.6, 0.7), (0.8, 0.1, 1.9), (0.05, 0.5, 0.2)))
        out[k] = clean[k]
    for k in ('W11', 'C11par'):
        assert sp.simplify(out[k]) == 0, k
    out['C00'] = n * (v - u) / (1 - u * v) * out['W00']
    out['C11'] = out['C11par'] - (n - 1) * (v - u) / (1 - u * v) * out['W11']
    return out


def in_tau(expr):
    return expr.subs({u: sp.exp(-2 * w * tA), v: sp.exp(-2 * w * tB)})


def derivative_table(maxj=2):
    """{(name, jA, jB): sympy expr in tA, tB, lam, w, n} with (-d/dtA)^jA (-d/dtB)^jB applied (H insertions)."""
    bf = base_functions()
    tab = {}
    for name in ('W00', 'W11', 'C00', 'C11'):
        f = in_tau(bf[name])
        for jA in range(maxj + 1):
            for jB in range(maxj + 1):
                g = f
                for _ in range(jA):
                    g = -sp.diff(g, tA)
                for _ in range(jB):
                    g = -sp.diff(g, tB)
                tab[(name, jA, jB)] = g
    return bf, tab

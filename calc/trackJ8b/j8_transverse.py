"""Track J8b: gamma5-EVEN transverse arc factors with DD insertions, for the two-loop photon self-energy of theory B
with 4D external photons (khat_e = 0).

At fixed internal photon K = (k, khat) the transverse trace of a fermion loop is
    W_EE(a,b) = Tr[ E DD^a e^{-tA H} E^dag DD^b e^{-tB H} ],          E = exp(i khat.xhat)
    W_cc(a,b) = sum_c Tr[ c_c E DD^a e^{-tA H} c_c E^dag DD^b e^{-tB H} ]
(DD = c.d + X = sqrt(2w) sum (psi^dag a + psi a^dag), H = DD^2 = 2w(N_B+N_F); external vertices are 1 on the
transverse space).  a+b odd gives 0 (fermion parity); DD^2 = H gives W(a+2,b) = -d/dtA W(a,b).  Closed forms
(u = e^{-2w tA}, v = e^{-2w tB}, lam = khat^2/2w, R = (1+uv)/(1-uv), phi = (1-u)(1-v)/(1-uv), W0 = R^n e^{-lam phi}):
    W_EE(0,0) = W0,            W_EE(1,1) = W0 [ n al - lam be ],
    W_cc(0,0) = W0 n ga,       W_cc(1,1) = W0 [ lam be (1+(n-1) ga) - n(n-1) al ga ],
    al = 4w uv/(1-u^2v^2),  be = 4w uv (1-u)(1-v)/((1-uv)^2 (1+uv)),  ga = -(u+v)/(1+uv),
derived per transverse direction (bosonic one- and two-point traces by the cyclic method, note Sec. 2).
Self-test (__main__): all W(a,b), a,b <= 3, against explicit truncated Fock traces at n = 1, 2 (Jordan-Wigner).
Exports P(typ, a, b) = W/W0 as a polynomial in lam (sympy), and numpy evaluators.
"""
import sys
import itertools
import numpy as np
import sympy as sp

u, v, lam, w, n = sp.symbols('u v lam w n', positive=True)
R = (1 + u * v) / (1 - u * v)
phi = (1 - u) * (1 - v) / (1 - u * v)
W0 = R ** n * sp.exp(-lam * phi)
al = 4 * w * u * v / (1 - u ** 2 * v ** 2)
be = 4 * w * u * v * (1 - u) * (1 - v) / ((1 - u * v) ** 2 * (1 + u * v))
ga = -(u + v) / (1 + u * v)
BASE = {('EE', 0, 0): W0, ('EE', 1, 1): W0 * (n * al - lam * be),
        ('cc', 0, 0): W0 * n * ga, ('cc', 1, 1): W0 * (lam * be * (1 + (n - 1) * ga) - n * (n - 1) * al * ga)}
_P = {}


def Wsym(typ, a, b):
    if (a + b) % 2:
        return sp.Integer(0)
    f = BASE[(typ, a % 2, b % 2)]
    for _ in range(a // 2):
        f = 2 * w * u * sp.diff(f, u)
    for _ in range(b // 2):
        f = 2 * w * v * sp.diff(f, v)
    return f


def P(typ, a, b):
    """W(a,b)/W0 as a dict {m: coefficient of lam^m} (sympy, functions of u, v, w, n)."""
    key = (typ, a, b)
    if key not in _P:
        f = sp.expand(sp.simplify(Wsym(typ, a, b) / W0))
        poly = sp.Poly(f, lam)
        _P[key] = {m[0]: sp.simplify(c) for m, c in zip(poly.monoms(), poly.coeffs())}
    return _P[key]


# ------------------------------------------------------------------ Fock check
def fock_ops(nd, Nb, wv):
    a1 = np.diag(np.sqrt(np.arange(1, Nb)), 1); Ib = np.eye(Nb)
    f = np.array([[0., 1.], [0., 0.]]); Z = np.diag([1., -1.]); If = np.eye(2)

    def kl(lst):
        out = lst[0]
        for m in lst[1:]:
            out = np.kron(out, m)
        return out
    A = [kl([a1 if c == b else Ib for c in range(nd)] + [If] * nd) for b in range(nd)]
    Ps = [kl([Ib] * nd + [Z if c < b else (f if c == b else If) for c in range(nd)]) for b in range(nd)]
    x = [(Ai + Ai.T) / np.sqrt(2 * wv) for Ai in A]
    d = [np.sqrt(wv / 2) * (Ai - Ai.T) for Ai in A]
    c = [Pi.T - Pi for Pi in Ps]
    cb = [Pi.T + Pi for Pi in Ps]
    DD = sum(c[b] @ d[b] + wv * x[b] @ cb[b] for b in range(nd))     # c.d + X
    Nd = np.round((sum(Ai.T @ Ai for Ai in A) + sum(Pi.T @ Pi for Pi in Ps)).diagonal())
    return A, c, DD, Nd, x


def fock_check():
    from scipy.linalg import expm
    ok = True
    wv = 0.8
    for nd, Nb, tol in ((1, 80, 1e-9), (2, 18, 2e-6)):
        A, c, DD, Nd, x = fock_ops(nd, Nb, wv)
        rng = np.random.default_rng(7 + nd)
        Hn = 2 * wv * np.diag(Nd)
        low = Nd <= 6
        dev = np.abs((DD @ DD - Hn)[np.ix_(low, low)]).max()
        print(f" n={nd}: max|DD^2 - 2w N| on levels <= 6: {dev:.1e}")
        ok &= dev < 1e-9
        DDp = [np.eye(len(Nd)), DD, DD @ DD, DD @ DD @ DD]
        for trial in range(2):
            kh = rng.normal(size=nd) * 0.7
            tA, tB = rng.uniform(0.6, 1.0, 2)
            E = expm(1j * sum(kh[b] * x[b] for b in range(nd)))
            Ed = E.conj().T
            eA = np.exp(-tA * 2 * wv * Nd)[None, :]; eB = np.exp(-tB * 2 * wv * Nd)[None, :]
            Am = [E @ DDp[a] * eA for a in range(4)]
            Bm = [Ed @ DDp[b] * eB for b in range(4)]
            cA = [[cc @ M for M in Am] for cc in c]
            cB = [[cc @ M for M in Bm] for cc in c]
            sub = {u: np.exp(-2 * wv * tA), v: np.exp(-2 * wv * tB), lam: kh @ kh / (2 * wv), w: wv, n: nd}
            for a, b in itertools.product(range(4), range(4)):
                for typ in ('EE', 'cc'):
                    if typ == 'EE':
                        fk = np.sum(Am[a] * Bm[b].T)
                    else:
                        fk = sum(np.sum(cA[i][a] * cB[i][b].T) for i in range(nd))
                    cf = complex(Wsym(typ, a, b).subs(sub).evalf())
                    good = abs(fk - cf) <= tol * max(1.0, abs(cf))
                    ok &= good
                    if not good or (a, b) in ((1, 1), (3, 1), (2, 2), (1, 3)):
                        print(f"   n={nd} t{trial} {typ} (a,b)=({a},{b}): Fock {fk.real:+.10e}{fk.imag:+.1e}i  closed {cf.real:+.10e}  {'OK' if good else 'FAIL'}")
    return ok


if __name__ == '__main__':
    ok = fock_check()
    for typ in ('EE', 'cc'):
        print(typ, '(1,1)/W0 =', P(typ, 1, 1))
    print('ALL OK' if ok else 'FAILURE')
    sys.exit(0 if ok else 1)

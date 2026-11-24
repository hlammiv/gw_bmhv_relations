"""SC6 analysis helpers: decompositions of the projected functions (own algebra)."""
import pickle, os
import sympy as sp
ep, xi, L = sp.symbols('ep xi L')
C2, CA, S2, eta = sp.symbols('C2 CA S2 eta')
z3 = sp.Symbol('z3')
HERE = os.path.dirname(os.path.abspath(__file__))


def load(func, cls, mode, withL=True):
    """sum over graphs per projection; each graph times exp(-L ep L_loops) (Q^2 = 1 restored)"""
    r = pickle.load(open(os.path.join(HERE, 'res_%s_%s_%s.pkl' % (func, cls, mode)), 'rb'))
    out = {}
    for nm, (Lp, v) in r.items():
        pn = nm[nm.index('P') if 'P' in nm else nm.index('Q'):]
        f = sp.exp(-Lp * ep * L) if withL else 1
        out[pn] = out.get(pn, 0) + v * f
    return out


def ser(x, n=0):
    x = sp.expand(sp.series(sp.expand(x), ep, 0, n + 1).removeO())
    return x


def gg(P, mode):
    """Pi = -i X.  ndr/bar: Pi = c_g g + c_pp pp (p^2_M = -1) -> T = a1 = c_g, a2 = c_pp, N = a2 - a1.
    taylor: Pi = cgb gbar + cgh ghat + cbb pbpb + chh phph + cbh (pbph + phpb), pbar^2_M = -1, phat^2_M = -eta."""
    I = sp.I
    D = 4 if mode != 'ndr' else 4 - 2 * ep
    Pg = -I * P['Pgb']; Pp = -I * P['Pbb']
    cg = (Pg + Pp) / (D - 1)
    cp = Pp + cg
    out = {'cg': cg, 'cp': cp}
    if mode == 'taylor':
        Pgh = -I * P['Pgh']; Phh = -I * P['Phh']; Pbh = -I * P['Pbh']; Phb = -I * P['Phb']
        d = 4 - 2 * ep
        cgh = sp.expand(Pgh + sp.expand(Phh / eta)) / (d - 5)
        chh = sp.expand((sp.expand(Phh / eta) + cgh) / eta)
        out.update({'cgh': cgh, 'chh': chh, 'cbh': sp.expand(Pbh / eta), 'chb': sp.expand(Phb / eta)})
    return out


def ggg(P, mode):
    D = 4 if mode != 'ndr' else 4 - 2 * ep
    A, B1, B2, C = sp.symbols('A B1 B2 C')
    eqs = [sp.Eq(-D * A - B1 - B2 - C, P['Q1']), sp.Eq(-A - D * B1 - B2 - C, P['Q2']),
           sp.Eq(-A - B1 - D * B2 - C, P['Q3']), sp.Eq(A + B1 + B2 + C, P['Q4'])]
    s = sp.solve(eqs, [A, B1, B2, C], dict=True)[0]
    return {'FA': s[A] / 2, 'FB1': -s[B1], 'FB2': -s[B2], 'FC': s[C]}


def eta_coeff(x, k):
    x = sp.expand(x)
    return x.coeff(eta, k)


def poles(x):
    x = sp.expand(x)
    return sp.expand(sum(x.coeff(ep, -k) * ep ** (-k) for k in (1, 2, 3, 4)))


def fin(x):
    return sp.expand(sp.expand(x).coeff(ep, 0))


def colour(x, c):
    """coefficient of a colour monomial: c in 'C2S2','CAS2','S2','CA'"""
    x = sp.expand(x)
    m = {'C2S2': C2 * S2, 'CAS2': CA * S2, 'S2': S2, 'CA': CA, 'S2S2': S2 ** 2}[c]
    return sp.expand(sp.Poly(x, C2, CA, S2).coeff_monomial(m))

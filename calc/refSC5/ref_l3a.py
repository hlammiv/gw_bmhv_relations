"""Referee SC5: independent recomputation of the three-loop class with 6 quark-gluon vertices on the J5 loop
(SC5 class L3a; the only three-loop source of C_F^2).  Uses the referee's own rules in ref_l3d.py.
Graphs: 6 slots on the quark loop, E1/E2 placed (30 ways), remaining 4 slots paired by 2 gluon lines (3 ways): 90.
Colour: explicit SU(N) (N = 2, 3, 4, 5), quark trace against the flow, normalized to Tr[T^a T^a], fitted to
C_F^2, C_F C_A, C_A^2 (one N held out).
usage: python3 -I ref_l3a.py run | sum
"""
import itertools, os, sys
import numpy as np
import sympy as sp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ref_l3d as R

ep, eta = R.ep, R.eta
CF, CA = sp.symbols("CF CA")


def gens(N):
    T = []
    for i in range(N):
        for j in range(i + 1, N):
            m = np.zeros((N, N), complex); m[i, j] = m[j, i] = .5; T.append(m)
            m = np.zeros((N, N), complex); m[i, j] = -.5j; m[j, i] = .5j; T.append(m)
    for k in range(1, N):
        m = np.zeros((N, N), complex); m[:k, :k] = np.eye(k); m[k, k] = -k
        T.append(m / np.sqrt(2 * k * (k + 1)))
    return np.array(T)


TT = {N: gens(N) for N in (2, 3, 4, 5)}


def colour(lab):
    """lab[s] = colour label of slot s (1..6); trace against flow: T(6) T(5) ... T(1)"""
    mons = [CF ** 2, CF * CA, CA ** 2]
    A, b = [], []
    for N in (2, 3, 4, 5):
        T = TT[N]; nA = N * N - 1
        fund = "uvwxyz"
        subs = ",".join(lab[s] + fund[k] + fund[(k + 1) % 6] for k, s in enumerate(range(6, 0, -1)))
        tot = np.einsum(subs + "->", *([T] * 6), optimize=True)
        b.append(tot / (0.5 * nA))
        cf, ca = (N * N - 1) / (2 * N), N
        A.append([cf ** 2, cf * ca, ca ** 2])
    sol, *_ = np.linalg.lstsq(np.array(A), np.array(b).real, rcond=None)
    assert np.max(np.abs(np.array(A) @ sol - np.array(b).real)) < 1e-9 and np.max(np.abs(np.array(b).imag)) < 1e-9
    return sum(sp.Rational(round(x * 4), 4) * m for x, m in zip(sol, mons))


def graphs():
    out = []
    for e1, e2 in itertools.permutations(range(1, 7), 2):
        rest = sorted(set(range(1, 7)) - {e1, e2})
        a = rest[0]
        for b in rest[1:]:
            c, d = [x for x in rest[1:] if x != b]
            out.append((e1, e2, (a, b), (c, d)))
    return out


def job(g):
    e1, e2, (i1, j1), (i2, j2) = g
    att = {e1: ("mu1", "Q"), e2: ("mu2", "-Q"), i1: ("jx1", "-k1"), j1: ("jy1", "k1"), i2: ("jx2", "-k2"), j2: ("jy2", "k2")}
    num, lines, vx = R.quark_loop(6, att)
    num += "*" + R.glu("k1", "jx1", "jy1") + "*" + R.glu("k2", "jx2", "jy2")
    return num, lines + [("k1", 1), ("k2", 1)], vx, ["mu1", "mu2", "jx1", "jy1", "jx2", "jy2"]


def tag(g):
    return "L3a_%d%d_%d%d_%d%d" % (g[0], g[1], g[2][0], g[2][1], g[3][0], g[3][1])


def main(what):
    gs = graphs(); assert len(gs) == 90
    tot = 0
    for n, g in enumerate(gs):
        v = R.form(tag(g), *job(g))
        lab = {g[0]: "e", g[1]: "e", g[2][0]: "p", g[2][1]: "p", g[3][0]: "r", g[3][1]: "r"}
        tot += colour(lab) * v
        if what == "run":
            print("done", n, flush=True)
    if what == "sum":
        L10 = sp.expand(sum(R.form("L1_%d%d" % o, *R.job_L1(o)) for o in ((1, 2), (2, 1)))).subs(ep, 0)
        y = sp.expand(tot / L10)
        for m, nm in ((CF ** 2, "C_F^2"), (CF * CA, "C_F C_A")):
            c = sp.expand(y.coeff(CF, 2) if m == CF ** 2 else y.coeff(CF, 1).coeff(CA, 1))
            print("L3a %s / L1(0): ep^-3 %s ; ep^-2 %s ; ep^-1 %s ; ep^0 %s" % (
                nm, *[sp.factor(c.coeff(ep, k)) for k in (-3, -2, -1, 0)]))
            print("    finite at eta=0: %s ; eta=1: %s" % (sp.expand(c.coeff(ep, 0).subs(eta, 0)), sp.expand(c.coeff(ep, 0).subs(eta, 1))))


if __name__ == "__main__":
    main(sys.argv[1])

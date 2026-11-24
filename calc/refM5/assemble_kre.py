"""refM5 item (c): assemble the referee's Kreimer pieces (kre.py), reading leg E2, Feynman part.
Ktil = CK * P / (b^2 (1-ep)(1-2ep)), CK from the one-loop H region at q^0, ep^0 (= 4), as the worker.
Euclidean: worker's 'c*qq' is '-c*s^2' here, Lq = ln s^2."""
import sympy as sp
import assemble_mine as A
import two_loop as T
ep, a, b, x = A.ep, A.a, A.b, A.x


def region(e, reg, N):
    if reg == "H":
        return sp.expand(e)
    rep = {}
    for f in e.atoms(A.GH):
        rep[f] = A.Gser(int(f.args[0]), int(f.args[1]), N)
    for f in e.atoms(A.GS):
        n1, n2 = int(f.args[0]), int(f.args[1])
        rep[f] = A.Gser(n1, n2, N)*A.s2**(2 - n1 - n2)*sp.exp(-ep*A.Lq)
    e = e.xreplace(rep)
    if reg == "S2":
        e = sp.expand(e); out = 0
        for k in range(-30, 31):
            c = e.coeff(A.lam, k)
            if c != 0:
                out += c*A.s**(k + 8)*sp.exp(-2*ep*A.Lq)
        return out
    return e


def assemble(L, N, CK=None):
    regs = ["H", "S1"] + (["S2"] if L == 2 else [])
    out = {}
    for reg in regs:
        tot = 0
        for sq in T.orderings(L):
            e = A.load("K", sq, reg).subs(sp.Symbol('i_'), sp.I)
            tot += region(e, reg, N + 3)
        tot = sp.expand(tot/((1 - ep)*(1 - 2*ep)))
        if reg == "H":
            for kx in range(3):
                out["H%d" % kx] = tot.coeff(x, kx + 2)/b**2
        else:
            out[reg] = tot/b**2
    if CK is None:
        CK = 4/sp.series(out["H0"], ep, 0, 1).removeO().coeff(ep, 0)
    res = {k: A.ser(CK*v, N) for k, v in out.items()}
    res["tot"] = sp.expand(sum(res.values()))
    return res, CK


if __name__ == "__main__":
    r1, CK = assemble(1, 1)
    print("CK =", CK)
    A.show("Kreimer, one loop, reading E2", r1, 1)
    r2, _ = assemble(2, 0, CK)
    A.show("Kreimer, two loops, Feynman part, reading E2", r2, 0)

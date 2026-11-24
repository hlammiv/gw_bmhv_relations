"""Track L5, task 3: two-loop gluon self-energy, all S2 parts (C2 S2 and C_A S2 together), general xi, BMHV and NDR,
with every colour factor computed from explicit SU(N) generators (fundamental, N = 2..5) and fitted to
{C2 S2, C_A S2}.  Nothing is assigned by hand except the colour of the one-loop counterterm coefficients, which are
Lagrangian input (vertex: -(xi C2 + (3+xi)/4 C_A)/eps; kinetic: -xi C2/eps, BMHV finite (5+xi)/6 C2; gluon S2 terms).

Engine: eng/ (copy of the calc/refL2b engine).  Building blocks bubble/dressed/gluon_prop/three_gluon/gg_ct and the
BM S2 counterterm lists from rules.py (= calc/refL3/rules.py).  Fermion-loop graphs, routing, YM loop, triangle
orientations with explicit colour are new here.

Graphs (external gluon a, index mu; b, index nu):
  F1  fermion loop, internal gluon across             Tr T^a T^x T^b T^x
  F2  fermion loop, self-energy on one arc            Tr T^a T^b T^x T^x
  F3  fermion loop, self-energy on the other arc      Tr T^a T^x T^x T^b
  Fk  fermion loop + kinetic counterterm (both arcs)   C2 Tr T^a T^b      (sing. -xi/eps; BMHV finite (5+xi)/6)
  Fv  fermion loop + vertex counterterm (both vertices) Tr T^a T^b x (C2, C_A coefficients)
  Y   gluon loop (symmetry 1/2) with one line dressed (bubble or S2 GG counterterm): f^{axy} f^{bx'y} Tr T^x T^x'
  Tr  three-gluon vertex + fermion triangle, two orientations, symmetry 1/2, and the mirror graph:
      f^{axy} Tr T^b T^x T^y  /  f^{axy} Tr T^b T^y T^x
  G3  gluon loop with the S2 three-gluon counterterm on either vertex (symmetry 1/2): f^{axy} f^{bxy}
Normalisation: I^{mu nu} = i [T (p p - p^2 g) + N p p] (as calc/refL3/fermion.py).  Run: python3 -I gluonS2.py
"""
import sys, os, pickle, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
import sympy as sp
from fractions import Fraction as Fr
from rules import *
from driver import compute, ep
from expand import xi, L

R = sp.Rational
MKP, PMK = vsub(K, P), vsub(P, K)


def fin(e, upto=0):
    return sp.expand(sp.series(sp.expand(e), ep, 0, upto + 1).removeO())


# ------------------------------------------------------------------ explicit colour
def sun(N):
    Ts = []
    for i in range(N):
        for j in range(i + 1, N):
            m = np.zeros((N, N), complex); m[i, j] = m[j, i] = 0.5; Ts.append(m)
            m = np.zeros((N, N), complex); m[i, j] = -0.5j; m[j, i] = 0.5j; Ts.append(m)
    for k in range(1, N):
        m = np.zeros((N, N), complex)
        m[:k, :k] = np.eye(k)
        m[k, k] = -k
        Ts.append(m / np.sqrt(2.0 * k * (k + 1)))
    T_ = np.array(Ts)
    # [T^a, T^b] = i f^{abc} T^c, Tr T^a T^b = delta/2  ->  f^{abc} = -2 i Tr([T^a, T^b] T^c)
    f = -2j * (np.einsum("aij,bjk,cki->abc", T_, T_, T_) - np.einsum("bij,ajk,cki->abc", T_, T_, T_))
    assert np.max(np.abs(f.imag)) < 1e-12
    f = f.real
    comm = np.einsum("aij,bjk->abik", T_, T_) - np.einsum("bij,ajk->abik", T_, T_)
    assert np.allclose(comm, 1j * np.einsum("abc,cik->abik", f, T_))
    return T_, f


def colours(N):
    """colour factor of each graph class as the coefficient of delta^{ab} (a = b = generator 0, which is
    normalised and orthogonal to the others)"""
    T_, f = sun(N)
    t = T_[0]
    tr = lambda *ms: np.trace(np.linalg.multi_dot(ms)) if len(ms) > 1 else np.trace(ms[0])
    c = {}
    c["F1"] = np.einsum("ij,xjk,kl,xli->", t, T_, t, T_)
    c["F2"] = np.einsum("ij,jk,xkl,xli->", t, t, T_, T_)
    c["F3"] = np.einsum("ij,xjk,xkl,li->", t, T_, T_, t)
    TrTT = np.einsum("xij,yji->xy", T_, T_)
    c["Y"] = np.einsum("xy,xz,yz->", f[0], f[0], TrTT)       # f^{0 x y} f^{0 x' y} Tr T^x T^x'
    c["G3"] = np.einsum("xy,xy->", f[0], f[0]) * 0.5          # f f x S2 (counterterm coefficients in units S2)
    TrTTT = np.einsum("ij,xjk,yki->xy", t, T_, T_)            # Tr T^b T^x T^y
    c["Tr1"] = np.einsum("xy,xy->", f[0], TrTTT)              # f^{axy} Tr T^b T^x T^y
    c["Tr2"] = np.einsum("xy,yx->", f[0], TrTTT)              # f^{axy} Tr T^b T^y T^x
    # (counterterm graphs: Tr T^a T^b x C2 or C_A, Lagrangian input, not fitted)
    return c


def fit_colour():
    """fit every class to alpha C2 S2 + beta C_A S2 (+ residual check); imaginary classes returned as coefficient of i"""
    vals = {N: colours(N) for N in (2, 3, 4, 5)}
    out = {}
    for k in vals[2]:
        for part, get in (("re", np.real), ("im", np.imag)):
            ys = np.array([get(vals[N][k]) for N in (2, 3, 4, 5)])
            if np.max(np.abs(ys)) < 1e-12:
                continue
            A = np.array([[0.5 * (N * N - 1) / (2 * N), 0.5 * N] for N in (2, 3, 4, 5)])
            sol, *_ = np.linalg.lstsq(A, ys, rcond=None)
            assert np.max(np.abs(A @ sol - ys)) < 1e-10, (k, part)
            out[(k, part)] = tuple(sp.nsimplify(round(x, 10), rational=True) for x in sol)
    return out


# ------------------------------------------------------------------ graphs (colour stripped)
def ext_gluon(bm, mu, nu, which):
    if which == 1:   # g_{mu nu} / (i p^2)
        return [T(pconst(1), -1, [("g", mu, nu, bm)], [], (0, 0, 0, 0, 0, 1))]
    return [T(pconst(1), -1, [("v", P, mu, bm), ("v", P, nu, bm)], [], (0, 0, 0, 0, 0, 2))]


def floop(els, props, ngl, nloop, extra, bm, mu, nu, which):
    return prod(trace(els, bm), *[fp(q) for q in props], vtx(ngl), FLOOP, *extra, ext_gluon(bm, mu, nu, which),
                wick(nloop))


def F1(bm, w):
    mu, nu, r, s = [new_idx(x) for x in "mnrs"]
    els = [("i", mu), ("s", K), ("i", r), ("s", Lv), ("i", nu), ("s", vsub(Lv, P)), ("i", s), ("s", MKP)]
    return floop(els, [K, Lv, vsub(Lv, P), MKP], 4, 2, [gluon_prop(r, s, vsub(K, Lv))], bm, mu, nu, w)


def F2(bm, w):
    mu, nu, r, s = [new_idx(x) for x in "mnrs"]
    els = [("i", mu), ("s", K), ("i", nu), ("s", MKP), ("i", r), ("s", vsub(Lv, P)), ("i", s), ("s", MKP)]
    return floop(els, [K, MKP, vsub(Lv, P), MKP], 4, 2, [gluon_prop(r, s, vsub(K, Lv))], bm, mu, nu, w)


def F3(bm, w):
    mu, nu, r, s = [new_idx(x) for x in "mnrs"]
    els = [("i", mu), ("s", K), ("i", r), ("s", Lv), ("i", s), ("s", K), ("i", nu), ("s", MKP)]
    return floop(els, [K, Lv, K, MKP], 4, 2, [gluon_prop(r, s, vsub(K, Lv))], bm, mu, nu, w)


def F0(bm, w):
    """one-loop bubble (for the normalisation check)"""
    mu, nu = new_idx("m"), new_idx("n")
    return floop([("i", mu), ("s", K), ("i", nu), ("s", MKP)], [K, MKP], 2, 1, [], bm, mu, nu, w)


def Fk(bm, w, line, c):
    """kinetic counterterm i c qslash on line K or K-P of the one-loop bubble"""
    mu, nu = new_idx("m"), new_idx("n")
    if line == "K":
        els = [("i", mu), ("s", K), ("s", K), ("s", K), ("i", nu), ("s", MKP)]
        props = [K, K, MKP]
    else:
        els = [("i", mu), ("s", K), ("i", nu), ("s", MKP), ("s", MKP), ("s", MKP)]
        props = [K, MKP, MKP]
    return floop(els, props, 2, 1, [[T(c, 1)]], bm, mu, nu, w)


def Fv(bm, w, c):
    """vertex counterterm c x tree vertex on either vertex: factor 2c"""
    mu, nu = new_idx("m"), new_idx("n")
    return floop([("i", mu), ("s", K), ("i", nu), ("s", MKP)], [K, MKP], 2, 1, [[T(pmul(c, pconst(2)), 0)]], bm, mu, nu, w)


def YM(bm, w, mode_a=None, mode_b=None, ct_at=None, ctcoef=None):
    """gluon loop: V1 (mu, incoming p) -- lines alpha (K) and beta (K-P) -- V2 (nu, incoming -p); symmetry 1/2
    applied by the caller.  mode_a/mode_b dress line alpha/beta; ct_at in (1, 2) puts the S2 three-gluon counterterm
    on V1 or V2."""
    mu, nu, a1, a2, b1, b2 = [new_idx(x) for x in ("mu", "nu", "a1", "a2", "b1", "b2")]
    kw1 = dict(bar=bm, coef=ctcoef) if ct_at == 1 else {}
    kw2 = dict(bar=bm, coef=ctcoef) if ct_at == 2 else {}
    V1 = three_gluon(mu, P, a1, vneg(K), b1, MKP, **kw1)
    V2 = three_gluon(nu, vneg(P), a2, K, b2, PMK, **kw2)
    la = gluon_prop(a1, a2, K) if mode_a is None else dressed(a1, a2, K, bm, mode_a)
    lb = gluon_prop(b1, b2, MKP) if mode_b is None else dressed(b1, b2, MKP, bm, mode_b)
    return prod(V1, V2, la, lb, ext_gluon(bm, mu, nu, w), wick(1))      # the bubble carries its own loop factor


def tri_orient(i_, ki, j_, kj, l_, kl, bm, mom, orient):
    """one orientation of the fermion triangle with gluon legs (i, j, l) and incoming momenta (ki, kj, kl);
    times an explicit factor i (the colour value of the orientation is i x real).
    orient 1: tr[g_i S(q1) g_j S(q2) g_l S(q3)] (colour Tr T^i T^j T^l); orient 2: tr[g_i S(r1) g_l S(r2) g_j S(r3)]."""
    (q1, q2, q3), (r1, r2, r3) = mom
    if orient == 1:
        assert vadd(q2, kj) == q1 and vadd(q1, ki) == q3 and vadd(q3, kl) == q2
        els, pr_ = [("i", i_), ("s", q1), ("i", j_), ("s", q2), ("i", l_), ("s", q3)], (q1, q2, q3)
    else:
        assert vadd(r2, kl) == r1 and vadd(r1, ki) == r3 and vadd(r3, kj) == r2
        els, pr_ = [("i", i_), ("s", r1), ("i", l_), ("s", r2), ("i", j_), ("s", r3)], (r1, r2, r3)
    return prod(trace(els, bm), *[fp(q) for q in pr_], vtx(3), FLOOP, wick(1), [T(pconst(1), 1)])


def TRI(bm, w, orient, mirror):
    """three-gluon vertex at one external gluon, fermion triangle at the other.  mirror=False: V at mu (incoming p),
    triangle at nu (legs nu: -p, alpha': K, beta': P-K).  mirror=True: triangle at mu, V at nu."""
    mu, nu, a1, a2, b1, b2 = [new_idx(x) for x in ("mu", "nu", "a1", "a2", "b1", "b2")]
    if not mirror:
        V = three_gluon(mu, P, a1, vneg(K), b1, MKP)
        # triangle legs (nu, -P), (a2, K), (b2, P-K)
        mom = ((Lv, vsub(Lv, K), vsub(Lv, P)), (vsub(P, Lv), vsub(K, Lv), vneg(Lv)))
        t = tri_orient(nu, vneg(P), a2, K, b2, PMK, bm, mom, orient)
    else:
        V = three_gluon(nu, vneg(P), a2, K, b2, PMK)
        # triangle legs (mu, P), (a1, -K), (b1, K-P)
        mom = ((vneg(Lv), vsub(K, Lv), vsub(P, Lv)), (vsub(Lv, P), vsub(Lv, K), Lv))
        t = tri_orient(mu, P, a1, vneg(K), b1, MKP, bm, mom, orient)
    return prod(V, t, gluon_prop(a1, a2, K), gluon_prop(b1, b2, MKP), ext_gluon(bm, mu, nu, w), wick(1))


def TN(fn, bm, nloop, sing=False):
    up = 1 if sing else 0
    Nv = compute(fn(2), bm, nloop, up)
    X = compute(fn(1), bm, nloop, up)
    if sing:
        Nv, X = Nv / ep, X / ep
    dm1 = 3 if bm else 3 - 2 * ep
    return fin((Nv - X) / dm1), fin(Nv)


def run(bm, col, pr):
    tag = "BMHV" if bm else "NDR"
    half = R(1, 2)
    rows = []   # (name, colour class key, extra factor, (T, N))
    rows.append(("F1", ("F1", "re"), 1, TN(lambda w: F1(bm, w), bm, 2)))
    rows.append(("F2", ("F2", "re"), 1, TN(lambda w: F2(bm, w), bm, 2)))
    rows.append(("F3", ("F3", "re"), 1, TN(lambda w: F3(bm, w), bm, 2)))
    # counterterm graphs: colour Tr T^a T^b x (C2 or C_A): handled with explicit symbols below
    kin = [("sing", poly_xi(0, -1), True)]
    if bm:
        kin.append(("fin", poly_xi(Fr(5, 6), Fr(1, 6)), False))
    ctC2 = [0, 0]
    ctCA = [0, 0]
    for nm, c, sg in kin:
        for line in ("K", "KP"):
            t_, n_ = TN(lambda w: Fk(bm, w, line, c), bm, 1, sg)
            ctC2[0] += t_; ctC2[1] += n_
    t_, n_ = TN(lambda w: Fv(bm, w, poly_xi(0, -1)), bm, 1, True)             # C2 part of the vertex CT: -xi/eps
    ctC2[0] += t_; ctC2[1] += n_
    t_, n_ = TN(lambda w: Fv(bm, w, poly_xi(Fr(-3, 4), Fr(-1, 4))), bm, 1, True)  # C_A part: -(3+xi)/(4 eps)
    ctCA[0] += t_; ctCA[1] += n_
    # gluon loop with a dressed line
    for side in ("a", "b"):
        kw = (lambda m: dict(mode_a=m)) if side == "a" else (lambda m: dict(mode_b=m))
        rows.append(("Y bub " + side, ("Y", "re"), half, TN(lambda w: YM(bm, w, **kw("bub")), bm, 2)))
        for kind, c, sg in gg_cts(bm):
            rows.append(("Y ct %s %s" % (kind, side), ("Y", "re"), half,
                         TN(lambda w: YM(bm, w, **kw(("ct", kind, c))), bm, 1, sg)))
    for at in (1, 2):
        for c, sg in ggg_cts(bm):
            rows.append(("G3 at V%d" % at, ("G3", "re"), half, TN(lambda w: YM(bm, w, ct_at=at, ctcoef=c), bm, 1, sg)))
    for mirror in (False, True):
        for o in (1, 2):
            rows.append(("Tri o%d%s" % (o, " mirror" if mirror else ""), ("Tr%d" % o, "im"), half,
                         TN(lambda w: TRI(bm, w, o, mirror), bm, 2)))
    tot = {"C2S2": [0, 0], "CAS2": [0, 0]}
    for name, key, fac, (t_, n_) in rows:
        al, be = col.get(key, (0, 0))
        pr("  %s %-16s colour %s C2S2 + %s CAS2 ; T = %s ; N = %s" % (tag, name, al, be, sp.collect(t_, [ep, L]), sp.collect(n_, [ep, L])))
        for cs, cf in (("C2S2", al), ("CAS2", be)):
            tot[cs][0] += cf * fac * t_
            tot[cs][1] += cf * fac * n_
    pr("  %s counterterm graphs C2 S2: T = %s ; N = %s" % (tag, sp.collect(sp.expand(ctC2[0]), [ep, L]), sp.collect(sp.expand(ctC2[1]), [ep, L])))
    pr("  %s counterterm graphs C_A S2: T = %s ; N = %s" % (tag, sp.collect(sp.expand(ctCA[0]), [ep, L]), sp.collect(sp.expand(ctCA[1]), [ep, L])))
    for j in (0, 1):
        tot["C2S2"][j] = sp.expand(tot["C2S2"][j] + ctC2[j])
        tot["CAS2"][j] = sp.expand(tot["CAS2"][j] + ctCA[j])
    return tot


def main():
    t0 = time.time()
    out = open(os.path.join(HERE, "gluonS2.out"), "w")
    def pr(*a):
        s = " ".join(str(x) for x in a)
        print(s, flush=True); out.write(s + "\n")
    col = fit_colour()
    pr("colour classes (coefficients of C2 S2, C_A S2; 'im' = coefficient of i):")
    for k, v in sorted(col.items()):
        pr("   ", k, v)
    # one-loop normalisation checks
    for bm in (False, True):
        t_, n_ = TN(lambda w: F0(bm, w), bm, 1)
        pr("one-loop fermion bubble (S2)", "BMHV" if bm else "NDR", ": T =", sp.collect(t_, [ep, L]), "; N =", sp.collect(n_, [ep, L]))
    t_, n_ = TN(lambda w: YM(False, w), False, 1)
    al, be = col[("G3", "re")]
    pr("one-loop gluon loop (x 1/2 x f f = C_A):", "T =", sp.collect(sp.expand(t_ / 2), [ep, L]), "; N =", sp.collect(sp.expand(n_ / 2), [ep, L]))
    res = {}
    for bm in (False, True):
        res["B" if bm else "N"] = run(bm, col, pr)
        pr("time %.0f s" % (time.time() - t0))
    for s in "NB":
        for cs in ("C2S2", "CAS2"):
            pr("%s %s TOTAL: T = %s ; N = %s" % (s, cs, sp.collect(res[s][cs][0], [ep, L], sp.factor), sp.collect(res[s][cs][1], [ep, L], sp.factor)))
    # targets: C2 S2 = Track H abelian (calc/trackH/h5_general_xi.out, 2312.11291); C_A S2 = calc/trackL2/twoloop.out
    # (two-code with calc/refL2b).  NDR C2 S2 = half the QED two-loop photon.
    z3 = sp.Symbol("z3")
    tgt = {("N", "C2S2"): (-2 * L + R(55, 6) - 8 * z3 + 1 / ep, 0),
           ("B", "C2S2"): (-2 * L + (4205 - 167 * xi) / R(432) - 8 * z3 + 2 * (2 + xi) / (9 * ep), (17 + 5 * xi) / R(48)),
           ("N", "CAS2"): (L**2 * (2 * xi + 3) / 6 + L * (6 * xi**2 - 4 * xi - 75) / 18 + (-40 * xi**2 - 40 * xi + 288 * z3 + 531) / R(72)
                           + 5 / (4 * ep) - (2 * xi + 3) / (6 * ep**2), 0),
           ("B", "CAS2"): (L**2 * (2 * xi + 3) / 6 + L * (12 * xi**2 - 23 * xi - 150) / 36 + (-870 * xi**2 - 503 * xi + 3456 * z3 + 7119) / R(864)
                           + (3 * xi**2 - xi + 90) / (72 * ep) - (2 * xi + 3) / (6 * ep**2), -(67 * xi + 73) / R(1080) + (4 * xi + 13) / (36 * ep))}
    nfail = 0
    for (s, cs), (tT, tN) in tgt.items():
        ok = sp.expand(res[s][cs][0] - tT) == 0 and sp.expand(res[s][cs][1] - tN) == 0
        nfail += not ok
        pr("  [%s] %s %s T, N = target (%s)" % ("PASS" if ok else "FAIL", s, cs, "Track H" if cs == "C2S2" else "trackL2/refL2b"))
    rT = sp.factor(sp.expand(res["B"]["C2S2"][0] - res["N"]["C2S2"][0]).coeff(ep, 0))
    rN = sp.factor(sp.expand(res["B"]["C2S2"][1] - res["N"]["C2S2"][1]))
    pr("  C2 S2 remainder T_B - T_N (finite) = %s ; N_B - N_N = %s" % (rT, rN))
    pr("=== summary: %d checks, %d failed" % (len(tgt), nfail))
    pickle.dump({s: {cs: tuple(str(x) for x in v) for cs, v in d.items()} for s, d in res.items()},
                open(os.path.join(HERE, "gluonS2.pkl"), "wb"))
    pr("total time %.0f s" % (time.time() - t0))


if __name__ == "__main__":
    main()

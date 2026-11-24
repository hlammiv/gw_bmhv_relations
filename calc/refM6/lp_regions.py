"""
Referee check of Track M6 (calc/trackM6): regions of the q -> 0 expansion for a representative subset of
three-loop graphs, by a method independent of calc/trackM6 (no code shared, own graph lists):

  * Symanzik polynomials from the vertex Laplacian (Kirchhoff/conductance form):
      c_e = 1/x_e, M = reduced weighted Laplacian (vertex E3 deleted),
      U = prod(x) det M,  F = prod(x) P^T adj(M) P,   P = incoming momenta at the remaining vertices
    (instead of spanning trees / 2-forests);
  * Lee-Pomeransky polynomial G = U + F (not U*F), kinematics p^2 = 1, q -> t q, q^2 = t^2,
    p.q = (3/10) t (generic Euclidean point); per x-monomial the lowest t power with non-zero coefficient;
  * lower facets found WITHOUT a convex-hull code, by two methods:
      (A) exhaustive scan of all candidate normals (r, 1), r in {0,-1,-2,-3,-4}^N, facet test by the
          affine rank of the minimizing point set;
      (B) the lower envelope phi(y) = min{ sum l_i w_i : sum l_i X_i = y, sum l_i = 1, l >= 0 } at random
          interior points y, by LP (HiGHS); the dual solution is the supporting facet at y.
Region power from the polytope: scalar t-power s = sum_e r_e - (d/2) g_min, g_min = min_G (r.x + w);
amplitude power omega = s|_{eps=0} + (#soft fermion lines) + (degrees of soft two-point c.t. vertices),
and the eps part = eps * g_min (should be -2 L_s eps).
Run:  python3 -I lp_regions.py [names...] > lp_regions.out
"""
import itertools
import sys
import time
from fractions import Fraction
import numpy as np
import sympy as sp
from scipy.optimize import linprog


# ---------------------------------------------------------------- own graph constructions
def ring(seq):
    return [("L%d" % i, seq[i], seq[(i + 1) % len(seq)], "f") for i in range(len(seq))]


def split(edges, lab, v, deg, d):
    out = []
    for (l, a, b, k) in edges:
        if l == lab:
            out += [(l + "x", a, v, k), (l + "y", v, b, k)]
        else:
            out.append((l, a, b, k))
    deg = dict(deg)
    deg[v] = d
    return out, deg


def T7(order):
    s = order.split()
    return ring(s) + [("Gp", "Pa", "Pb", "g"), ("Gq", "Qa", "Qb", "g")], {}


def V8(order):
    s = order.split()
    return ring(s) + [("Gp", "Pa", "Pb", "g"), ("GA", "A", "E1", "g"), ("GB", "B", "E3", "g"),
                      ("O", "E1", "E3", "f")], {}


def V8CT_blob2(order, lab):
    s = order.split()
    e = ring(s) + [("Gp", "Pa", "Pb", "g")]
    kind = dict((l, k) for l, a, b, k in e)[lab]
    e, dg = split(e, lab, "K1", {}, 1 if kind == "f" else 2)
    return e + [("GA", "A", "E1", "g"), ("GB", "B", "E3", "g"), ("O", "E1", "E3", "f")], dg


def V8CT_tri(order, labs):
    s = order.split()
    e = ring(s)
    dg = {}
    for n, lab in enumerate(labs):
        e, dg = split(e, lab, "K%d" % (n + 1), dg, 1)
    return e + [("GA", "A", "E1", "g"), ("GB", "B", "E3", "g"), ("O", "E1", "E3", "f")], dg


GRAPHS = {
    # T7: non-planar (crossed photons), with/without S3 (E1,E3 adjacent), many regions
    "T7 E1 E2 E3 Pa Qa Pb Qb": lambda: T7("E1 E2 E3 Pa Qa Pb Qb"),
    "T7 E1 E3 Pa Qa E2 Pb Qb": lambda: T7("E1 E3 Pa Qa E2 Pb Qb"),
    "T7 E1 Pa E2 Qa E3 Pb Qb": lambda: T7("E1 Pa E2 Qa E3 Pb Qb"),
    "T7 E1 Pa Qa E3 Pb E2 Qb": lambda: T7("E1 Pa Qa E3 Pb E2 Qb"),
    "T7 E1 E2 Pa Pb Qa Qb E3": lambda: T7("E1 E2 Pa Pb Qa Qb E3"),
    "T7 E1 E3 Pa Qa E2 Qb Pb": lambda: T7("E1 E3 Pa Qa E2 Qb Pb"),
    "T7 E1 Pa E3 Qa Pb E2 Qb": lambda: T7("E1 Pa E3 Qa Pb E2 Qb"),
    "V8 E2 A Pa B Pb": lambda: V8("E2 A Pa B Pb"),
    "V8 E2 A B Pa Pb": lambda: V8("E2 A B Pa Pb"),
    "V8CT E2 Pa A Pb B ins@Gp": lambda: V8CT_blob2("E2 Pa A Pb B", "Gp"),
    "V8CT E2 A Pa B Pb ins@L1": lambda: V8CT_blob2("E2 A Pa B Pb", "L1"),
    "V8CT E2 A B ins@L0,L1": lambda: V8CT_tri("E2 A B", ["L0", "L1"]),
    "V8CT E2 A B": lambda: V8CT_tri("E2 A B", []),
    "V8CT E2 A B ins@L0": lambda: V8CT_tri("E2 A B", ["L0"]),
    "V8CT E2 B A ins@L2": lambda: V8CT_tri("E2 B A", ["L2"]),
}


# ---------------------------------------------------------------- Symanzik via Laplacian
def lp_points(edges):
    verts = sorted({v for _, a, b, _k in edges for v in (a, b)})
    E = len(edges)
    c = sp.symbols("c0:%d" % E)
    t = sp.Symbol("t")
    red = [v for v in verts if v != "E3"]
    idx = {v: i for i, v in enumerate(red)}
    n = len(red)
    M = sp.zeros(n, n)
    for e, (_, a, b, _k) in enumerate(edges):
        for u, w in ((a, b), (b, a)):
            if u in idx:
                M[idx[u], idx[u]] += c[e]
                if w in idx:
                    M[idx[u], idx[w]] -= c[e]
    detM = sp.Poly(M.det(method="berkowitz"), *c)
    adj = M.adjugate(method="berkowitz")
    i1, i2 = idx["E1"], idx["E2"]
    pq = sp.Rational(3, 10) * t
    # P(E1) = p, P(E2) = q (t-scaled); P^T adj P with p^2 = 1, q^2 = t^2, p.q = 3/10 t
    FP = sp.Poly(sp.expand(adj[i1, i1] + 2 * adj[i1, i2] * pq + adj[i2, i2] * t**2), *c, t)
    pts = {}
    # monomial prod c^m  ->  x-exponent 1 - m (multiplying by prod x)
    for mon, co in detM.terms():
        assert co > 0
        x = tuple(1 - m for m in mon)
        pts[x] = 0
    Fmin = {}
    for mon, co in FP.terms():
        x = tuple(1 - m for m in mon[:-1])
        w = mon[-1]
        Fmin.setdefault(x, {})
        Fmin[x][w] = Fmin[x].get(w, 0) + co
    for x, d in Fmin.items():
        nz = sorted(w for w, co in d.items() if co != 0)
        if not nz:
            continue
        w0 = nz[0]
        assert d[w0] > 0, ("non-positive leading F coefficient", x, d)
        assert x not in pts
        pts[x] = w0
    L = E - len(verts) + 1
    return pts, L


def is_facet(P, Wt, S):
    A = np.hstack([P[S], Wt[S][:, None]]).astype(float)
    A = A - A[0]
    return np.linalg.matrix_rank(A) == P.shape[1]


def scan(P, Wt, box=(0, -1, -2, -3, -4), chunk=20000):
    N = P.shape[1]
    found = set()
    Pf = P.astype(np.float64)
    it = itertools.product(box, repeat=N)
    while True:
        R = np.array(list(itertools.islice(it, chunk)), dtype=np.float64)
        if len(R) == 0:
            break
        V = Pf @ R.T + Wt[:, None]
        m = V.min(axis=0)
        cnt = (V == m).sum(axis=0)
        for j in np.nonzero(cnt >= N + 1)[0]:
            S = np.nonzero(V[:, j] == m[j])[0]
            if is_facet(P, Wt, S):
                found.add(tuple(int(x) for x in R[j]))
    return found


def envelope(P, Wt, nsamp, rng):
    """LP lower envelope at random points; returns set of exact facet normals r (lower facet: min r.x + w)."""
    npt, N = P.shape
    Aeq = np.vstack([P.T.astype(float), np.ones(npt)])
    found = {}
    for s in range(nsamp):
        k = rng.integers(N + 1, min(npt, 4 * N) + 1)
        sub = rng.choice(npt, size=k, replace=False)
        lam = rng.dirichlet(np.full(k, rng.choice([0.2, 1.0, 5.0])))
        y = lam @ P[sub]
        res = linprog(Wt.astype(float), A_eq=Aeq, b_eq=np.append(y, 1.0), bounds=(0, None), method="highs")
        if res.status != 0:
            continue
        val = Wt.astype(float) - (P @ res.eqlin.marginals[:N]) - res.eqlin.marginals[N]
        S = np.nonzero(np.abs(val) < 1e-7)[0]
        # exact normal from the tight set: solve r.x_i + w_i = g for i in S (least squares, then rationalize)
        A = np.hstack([P[S].astype(float), -np.ones((len(S), 1))])
        sol, *_ = np.linalg.lstsq(A, -Wt[S].astype(float), rcond=None)
        r = tuple(Fraction(float(v)).limit_denominator(50) for v in sol[:N])
        Vx = np.array([sum(float(ri) * xi for ri, xi in zip(r, x)) for x in P]) + Wt
        S2 = np.nonzero(np.abs(Vx - Vx.min()) < 1e-9)[0]
        if not is_facet(P, Wt, S2):
            continue  # y landed on a lower-dimensional face (measure zero) or rounding: ignore
        found[r] = found.get(r, 0) + 1
    return found


def power(r, P, Wt, edges, deg):
    g = min(sum(float(ri) * xi for ri, xi in zip(r, x)) + w for x, w in zip(P, Wt))
    soft = [i for i, ri in enumerate(r) if ri != 0]
    s0 = sum(float(x) for x in r) - 2 * g        # d = 4 part of sum r - (d/2) g
    verts_hard = {v for i, (_, a, b, _k) in enumerate(edges) if i not in soft for v in (a, b)}
    nf = sum(1 for i in soft if edges[i][3] == "f")
    dsoft = sum(dv for v, dv in deg.items() if v not in verts_hard)
    return s0 + nf + dsoft, g


if __name__ == "__main__":
    names = sys.argv[1:] or list(GRAPHS)
    rng = np.random.default_rng(20261120)
    for name in names:
        t0 = time.time()
        edges, deg = GRAPHS[name]()
        pts, L = lp_points(edges)
        X = list(pts)
        P = np.array(X, dtype=np.int64)
        Wt = np.array([pts[x] for x in X], dtype=np.int64)
        A = scan(P, Wt)
        B = envelope(P, Wt, 1500, rng)
        Bset = {tuple(int(v) if v.denominator == 1 else v for v in r) for r in B}
        print("%-30s lines %2d loops %d points %4d | scan box{0..-4}: %d facets | LP envelope: %d facets "
              "(1500 samples) | same: %s  (%.0fs)" % (name, len(edges), L, len(P), len(A), len(Bset),
                                                       A == Bset, time.time() - t0))
        for r in sorted(A | Bset, key=lambda r: sum(r)):
            w, g = power(r, P, Wt, edges, deg)
            soft = [edges[i][0] + ("" if edges[i][3] == "f" else "(ph)") for i, ri in enumerate(r) if ri != 0]
            print("    r=%s  omega=%g  eps-part=%g eps  hits=%s  inA=%s  soft: %s"
                  % ("".join("%3s" % str(x) for x in r), w, g, B.get(tuple(Fraction(x) for x in r), 0),
                     r in A, " ".join(soft) if soft else "(hard)"))
        sys.stdout.flush()

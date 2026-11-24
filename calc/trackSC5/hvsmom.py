"""SC5 item (2): independent HV integration of the one-loop RI-(S)MOM B_K vertex at full momentum (G11).

Imports nothing from calc/trackK, calc/trackK2, calc/refK2.  Euclidean rules (D = d - i g A):
quark propagator -i p//p^2, vertex +i g gamma_a T^a, gluon (delta - xi k k/k^2)/k^2 (xi = 1 Landau);
the product of the two vertices and two propagators is +g^2 (numerators p/), measure e^{gamma ep} d^dk/pi^{d/2}
(MS-bar, mu = 1), so  Lambda = tree (1 + a lambda),  a = alpha_s/4pi.

d-dimensional algebra done EXPLICITLY in HV (no locality argument used):
  * Feynman parameters, shift k = l - w; l^m l^n -> l^2 g^{mn}/d, l^4 -> (l^2)^2 (ggg sym)/(d(d+2)) with the full
    d-dimensional g = gbar + ghat; gluon index contraction gamma^a ... gamma_a also split into bar + hat;
  * every hat gamma is moved to the left end of its line (sign (-1)^{#gbar passed}; P_L commutes with ghat);
    same-line hat pairs reduced with the n-dimensional Clifford algebra (n = d - 4 = -2 ep, exact);
    cross-line structures: single-hat (ghat^a x ghat_a) evanescent -> 0;
      ghat^a ghat^b x ghat_a ghat_b -> tau n,   ghat^a ghat^b x ghat_b ghat_a -> (2 - tau) n   (tau convention);
  * every coefficient (1/d, 1/(d(d+2)), n, Gamma functions, Delta^{-ep}) expanded exactly to O(ep^0), MS-bar = drop
    the 1/ep pole of the whole diagram;  finite Feynman-parameter integrals by Gauss-Legendre on the simplex.
  * 4D remainder by explicit 4x4 Euclidean gamma matrices; B_K projectors with both Wick contractions:
      P_X[Lambda] = sum_nu sum_{c in 1,g5} [ dir: Tr(M_A X c) Tr(M_B X c) x colour  -  ex: Tr(M_A X c M_B X c) x colour ].
usage: python3 -I hvsmom.py [nquad]
"""
import itertools, math, sys
from fractions import Fraction
import numpy as np
import sympy as sp

# ------------------------------------------------------------ 4D Euclidean gammas
s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.array([[1, 0], [0, -1]], complex)
I2 = np.eye(2); Z2 = np.zeros((2, 2))
G4 = [np.block([[Z2, -1j * s], [1j * s, Z2]]) for s in (s1, s2, s3)] + [np.block([[Z2, I2], [I2, Z2]]).astype(complex)]
G5 = G4[0] @ G4[1] @ G4[2] @ G4[3]
I4 = np.eye(4, dtype=complex)
for a in range(4):
    for b in range(4):
        assert np.allclose(G4[a] @ G4[b] + G4[b] @ G4[a], 2 * (a == b) * I4)
assert np.allclose(G5 @ G5, I4)
PL = (I4 - G5) / 2
SMAT = {"1": I4}


def sl(v):
    return sum(v[m] * G4[m] for m in range(4))


ep, nS, tau = sp.symbols("ep n tau")
d = 4 - 2 * ep

# ------------------------------------------------------------ hat algebra
def hat_reduce(A, B):
    """A, B: label sequences of hat gammas on the two lines (each label occurs twice in total).
    returns list of (coef in n, A', B') with all same-line pairs contracted."""
    for L, which in ((A, 0), (B, 1)):
        for i in range(len(L)):
            for j in range(i + 1, len(L)):
                if L[i] == L[j]:
                    x = L[i]
                    if j == i + 1:
                        newL = L[:i] + L[j + 1:]
                        res = [(nS, newL, B)] if which == 0 else [(nS, A, newL)]
                        out = []
                        for c, a2, b2 in res:
                            out += [(c * c2, a3, b3) for c2, a3, b3 in hat_reduce(a2, b2)]
                        return out
                    # move L[j] one step left: g^y g^x = -g^x g^y + 2 delta^{xy}
                    y = L[j - 1]
                    swapped = L[:j - 1] + [x, y] + L[j + 1:]
                    # delta^{x y}: remove positions j-1, j, rename the other y (or x) occurrences
                    rem = L[:j - 1] + L[j + 1:]
                    # contracting x with y: the first x (position i) becomes y
                    rem = [y if (k == i) else l for k, l in enumerate(rem)]
                    out = []
                    for sgn, Ln in ((-1, swapped), (2, rem)):
                        a2, b2 = (Ln, B) if which == 0 else (A, Ln)
                        out += [(sgn * c2, a3, b3) for c2, a3, b3 in hat_reduce(a2, b2)]
                    return out
    return [(sp.Integer(1), A, B)]


def hat_value(A, B):
    """scalar coefficient (polynomial in n, tau) after the evanescent rules."""
    tot = 0
    for c, a, b in hat_reduce(list(A), list(B)):
        if len(a) == 0 and len(b) == 0:
            tot += c
        elif len(a) == 1:
            pass                                   # single-hat x single-hat: evanescent, no 4D part
        elif len(a) == 2:
            tot += c * (tau * nS if a == b else (2 - tau) * nS)
        else:
            raise ValueError((a, b))
    return sp.expand(tot)


# sanity: g^a g^b g_a = (2-n) g^b, g^a g^b g^c g_a = 4 d^bc - (4-n) g^b g^c
assert sp.expand(hat_value(["a", "a"], []) - nS) == 0
assert sp.expand(hat_value(["a", "b", "a", "b"], []) - (nS * (2 - nS))) == 0       # g^a g^b g_a g_b = (2-n) n

# ------------------------------------------------------------ kinematics, legs
def kin(point):
    p1 = np.array([1.0, 0, 0, 0])
    p2 = np.array([0.5, math.sqrt(3) / 2, 0, 0]) if point == "SMOM" else p1.copy()
    return p1, p2


LEGS = {"Ao": ("A", "out"), "Ai": ("A", "in"), "Bo": ("B", "out"), "Bi": ("B", "in")}
DIAGS4 = {"a1": ("Ao", "Ai"), "a2": ("Bo", "Bi"), "b": ("Ao", "Bo"), "bp": ("Ai", "Bi"), "c1": ("Ao", "Bi"), "c2": ("Ai", "Bo")}


def leg_prop(side, kap, p1, p2):
    """propagator momentum P = sigma (k + u) for a leg with gluon momentum kap = +-1 (times k) entering the vertex."""
    if side == "out":            # P = p2 - kap k
        return (-1, -p2) if kap > 0 else (1, p2)
    return (1, p1) if kap > 0 else (-1, -p1)   # P = p1 + kap k


def poly_mul(a, b):
    c = {}
    for (i, j), x in a.items():
        for (k, l), y in b.items():
            c[(i + k, j + l)] = c.get((i + k, j + l), 0) + x * y
    return c


def vec_items(sig, u, uu, vv):
    """slash of sig*(l + u - w), w = y uu + z vv  -> items"""
    return [("l", None, {(0, 0): sig})] + [("v", u, {(0, 0): sig}), ("v", uu, {(1, 0): -sig}), ("v", vv, {(0, 1): -sig})]


def kslash_items(uu, vv):
    """k/ = l/ - w/"""
    return [("l", None, {(0, 0): 1}), ("v", uu, {(1, 0): -1}), ("v", vv, {(0, 1): -1})]


def diagram_lines(legs_ij, part, p1, p2, op_lines):
    """returns (m, list of (poly, itemsA, itemsB)) ; part = 'F' (delta) or 'L' (-k k / k^2)."""
    li, lj = legs_ij
    sides = {}
    sig_u = {}
    for leg, kap in ((li, 1), (lj, -1)):
        line, side = LEGS[leg]
        sig_u[leg] = leg_prop(side, kap, p1, p2)
    uu = sig_u[li][1]; vv = sig_u[lj][1]
    slots = {"A": {"out": [], "in": []}, "B": {"out": [], "in": []}}
    for leg, lab in ((li, "al"), (lj, "be")):
        line, side = LEGS[leg]
        sg, u = sig_u[leg]
        P = vec_items(sg, u, uu, vv)
        V = [("g", "al", {(0, 0): 1})] if part == "F" else kslash_items(uu, vv)
        slots[line][side] = [V, P] if side == "out" else [P, V]
    lines = {}
    for line in ("A", "B"):
        lines[line] = slots[line]["out"] + [[op_lines[line]]] + slots[line]["in"]
    # expand
    terms = []
    for cA in itertools.product(*lines["A"]):
        for cB in itertools.product(*lines["B"]):
            poly = {(0, 0): 1}
            for it in cA + cB:
                poly = poly_mul(poly, it[2])
            terms.append((poly, list(cA), list(cB)))
    sign = 1 if part == "F" else -1
    return (3 if part == "F" else 4), sign, terms, uu, vv


def pairings(xs):
    if not xs:
        yield []
        return
    a = xs[0]
    for i in range(1, len(xs)):
        for r in pairings(xs[1:i] + xs[i + 1:]):
            yield [(a, xs[i])] + r


# ------------------------------------------------------------ d-dim integrals
def coef_series(m, r, extra):
    """W e^{g ep} Gamma(r+d/2) Gamma(m-r-d/2)/Gamma(d/2) x extra(ep): returns (c_-1, c_0) if divergent, else c0 (finite)."""
    W = 2 if m == 3 else 6            # Gamma(m)/prod Gamma(a_i) ; the x-weight for m = 4 is in the integrand
    e = sp.exp(sp.EulerGamma * ep) * sp.gamma(r + d / 2) * sp.gamma(m - r - d / 2) / sp.gamma(d / 2) / sp.gamma(m) * W * extra
    s = sp.series(e, ep, 0, 1).removeO()
    return sp.nsimplify(sp.expand(s.coeff(ep, -1))), sp.expand(s.coeff(ep, 0))


# ------------------------------------------------------------ 4D evaluation
def eval4(seq, assign):
    M = I4.copy()
    for it in seq:
        if it[0] == "V":
            M = M @ sl(np.array(it[1]))
        elif it[0] == "b":
            M = M @ G4[assign[it[1]]]
        elif it[0] == "O":
            M = M @ G4[assign["mu"]] @ PL
        elif it[0] == "OV":
            M = M @ G4[assign["mu"]]
        elif it[0] == "S":
            M = M @ SMAT[it[1]]
    return M


def project4(seqA, seqB, proj, colour, N, bilinear=False):
    """sum over bar labels (and the operator index mu); proj(asg) -> list of projector matrices."""
    allit = seqA + seqB
    labs = sorted({it[1] for it in allit if it[0] == "b"} | ({"mu"} if any(it[0] in ("O", "OV") for it in allit) else set()))
    tot = 0
    c1, cX = colour
    for vals in itertools.product(range(4), repeat=len(labs)):
        asg = dict(zip(labs, vals))
        MA = eval4(seqA, asg)
        if bilinear:
            tot += sum(np.trace(MA @ X) for X in proj(asg))
            continue
        MB = eval4(seqB, asg)
        for X in proj(asg):
            dr = np.trace(MA @ X) * np.trace(MB @ X)
            ex = np.trace(MA @ X @ MB @ X)
            tot += (c1 * N * N + cX * N) * dr - (c1 * N + cX * N * N) * ex
    return tot


# ------------------------------------------------------------ driver
_CS = {}


def series_cached(m, r, extra):
    k = (m, r, sp.srepr(extra))
    if k not in _CS:
        _CS[k] = tuple(float(c) for c in coef_series(m, r, extra))
    return _CS[k]


def quad_setup(nq, uu, vv):
    x, w = np.polynomial.legendre.leggauss(nq)
    x = (x + 1) / 2; w = w / 2
    S, T = np.meshgrid(x, x, indexing="ij"); WS, WT = np.meshgrid(w, w, indexing="ij")
    ys = S * T; zs = S * (1 - T); ws = WS * WT * S
    U, V, W = uu @ uu, vv @ vv, (uu - vv) @ (uu - vv)
    xs = 1 - ys - zs
    return ys, zs, ws, xs * (ys * U + zs * V) + ys * zs * W


def diagram_value(diag_legs, p1, p2, proj, colour, N, op_lines, nq, xi=1.0, tauval=0, bilinear=False):
    """MS-bar finite part of one diagram, projected (numerator of P[Lambda]); exact d-dim HV algebra."""
    total = 0.0
    parts = [("F", 1.0)] + ([("L", xi)] if xi != 0 else [])
    for part, pw in parts:
        m, sgn, terms, uu, vv = diagram_lines(diag_legs, part, p1, p2, op_lines)
        ys, zs, ws, Dl = quad_setup(nq, uu, vv)
        lnD = np.log(Dl)
        cache = {}
        for poly, A, B in terms:
            lpos = [("A", i) for i, it in enumerate(A) if it[0] == "l"] + [("B", i) for i, it in enumerate(B) if it[0] == "l"]
            if len(lpos) % 2:
                continue
            r = len(lpos) // 2
            pv = sum(c * ys ** i * zs ** j for (i, j), c in poly.items())
            xw = (1 - ys - zs) ** (m - 3)
            for pr in (list(pairings(lpos)) if lpos else [[]]):
                lab = {}
                for k, (x1, x2) in enumerate(pr):
                    lab[x1] = lab[x2] = "l%d" % k
                def dd(line, items):
                    out = []
                    for i, it in enumerate(items):
                        if it[0] == "l":
                            out.append(("d", lab[(line, i)]))
                        elif it[0] == "g":
                            out.append(("d", it[1]))
                        elif it[0] == "v":
                            out.append(("V", it[1]))
                        else:
                            out.append(it)
                    return out
                DA, DB = dd("A", A), dd("B", B)
                dlabs = sorted({it[1] for it in DA + DB if it[0] == "d"})
                pfac = sp.Integer(1) if r == 0 else (1 / d if r == 1 else 1 / (d * (d + 2)))
                for choice in itertools.product((0, 1), repeat=len(dlabs)):
                    hat = {l for l, c in zip(dlabs, choice) if c}
                    def split(items):
                        hs, fs, sg_, n4 = [], [], 1, 0
                        for it in items:
                            if it[0] == "d" and it[1] in hat:
                                hs.append(it[1]); sg_ *= (-1) ** n4
                            elif it[0] == "d":
                                fs.append(("b", it[1])); n4 += 1
                            elif it[0] == "V":
                                fs.append(("V", tuple(it[1]))); n4 += 1
                            elif it[0] in ("O", "OV"):
                                fs.append((it[0],)); n4 += 1
                            elif it[0] == "S":
                                fs.append(("S", it[1]))
                        return hs, fs, sg_
                    hA, fA, sA = split(DA); hB, fB, sB = split(DB)
                    hv = hat_value(hA, hB).subs(tau, tauval)
                    if hv == 0:
                        continue
                    key4 = (tuple(fA), tuple(fB))
                    if key4 not in cache:
                        cache[key4] = project4(list(fA), list(fB), proj, colour, N, bilinear)
                    P4 = cache[key4] * sA * sB * sgn * pw
                    if abs(P4) < 1e-14:
                        continue
                    extra = sp.expand(pfac * hv.subs(nS, -2 * ep))
                    cm1, c0 = series_cached(m, r, extra)
                    if m - r == 2:
                        f = c0 - cm1 * lnD
                    else:
                        f = c0 * Dl ** (2 + r - m)
                    total += P4 * np.sum(ws * pv * xw * f)
    return total


def run_all(nq, tauvals=(0, 1, 2)):
    N = 3; CF = (N * N - 1) / (2 * N)
    out = {}
    print("== bilinear checks (single line, colour C_F), MS-bar finite parts lambda (Lambda = tree (1 + a lambda))")
    one = ("S", "1", {(0, 0): 1})
    for point in ("MOM", "SMOM"):
        p1, p2 = kin(point); q = p1 - p2
        for gauge, xi in (("Feynman", 0.0), ("Landau", 1.0)):
            # scalar
            opl = {"A": one, "B": one}
            Ptree = project4([("S", "1")], [], lambda a: [I4], (1, 0), N, True)
            v = diagram_value(("Ao", "Ai"), p1, p2, lambda a: [I4], (1, 0), N, opl, nq, xi, 0, True)
            print("  %-4s %-7s scalar      lambda/C_F = %.6f" % (point, gauge, (v / Ptree).real))
            out[("S", point, gauge)] = (v / Ptree).real
            opl = {"A": ("OV", None, {(0, 0): 1}), "B": one}
            Ptree = project4([("OV",)], [], lambda a: [G4[a["mu"]]], (1, 0), N, True)
            v = diagram_value(("Ao", "Ai"), p1, p2, lambda a: [G4[a["mu"]]], (1, 0), N, opl, nq, xi, 0, True)
            print("  %-4s %-7s vector g_mu lambda/C_F = %.6f" % (point, gauge, (v / Ptree).real))
            if point == "SMOM":
                Pq = lambda a: [q[a["mu"]] * sl(q)]
                Ptree = project4([("OV",)], [], Pq, (1, 0), N, True)
                v2 = diagram_value(("Ao", "Ai"), p1, p2, Pq, (1, 0), N, opl, nq, xi, 0, True)
                print("  %-4s %-7s vector q/   lambda/C_F = %.6f" % (point, gauge, (v2 / Ptree).real))
    C0 = 2 / 3 * float(sp.polygamma(1, sp.Rational(1, 3))) - (2 * math.pi / 3) ** 2
    print("  targets (Landau): scalar MOM 4, SMOM 4 - 3/2 C0 = %.6f (x C_F = %.6f, Sturm l.931); vector SMOM: g_mu -1, q/ 0;"
          " Feynman - Landau = 2 (scalar)" % (4 - 1.5 * C0, CF * (4 - 1.5 * C0)))
    print("== B_K operator (sbar g_mu P_L d)(sbar g_mu P_L d), both Wick contractions, Landau, N = 3")
    opl = {"A": ("O", None, {(0, 0): 1}), "B": ("O", None, {(0, 0): 1})}
    COL = {"a1": (CF, 0), "a2": (CF, 0)}
    for dg in ("b", "bp", "c1", "c2"):
        COL[dg] = (-1 / (2 * N), 0.5)
    lit = {("SMOM", "gmu"): 8 * math.log(2) - 8, ("SMOM", "qslash"): 8 * math.log(2) - 6, ("MOM", "gmu"): 8 * math.log(2) - 14 / 3}
    dr5 = {0: 16 / 3, 1: 6.0, 2: 20 / 3}
    for point, pj in (("SMOM", "gmu"), ("SMOM", "qslash"), ("MOM", "gmu")):
        p1, p2 = kin(point); q = p1 - p2
        if pj == "gmu":
            Xs = [G4[nu] @ c for nu in range(4) for c in (I4, G5)]
        else:
            Xs = [sl(q) @ c for c in (I4, G5)]
        proj = lambda a, Xs=Xs: Xs
        Ptree = project4([("O",)], [("O",)], proj, (1, 0), N)
        for tv in tauvals:
            per = {}
            for dg, legs in DIAGS4.items():
                per[dg] = diagram_value(legs, p1, p2, proj, COL[dg], N, opl, nq, 1.0, tv) / Ptree
            lam = sum(per.values()).real
            print("  %-4s P=%-6s tau=%d : lambda_HV = %.6f ; NDR literature (2411.19861) + (Delta r5)_VLL = %.6f + %.6f = %.6f ; diff %.1e"
                  % (point, pj, tv, lam, lit[(point, pj)], dr5[tv], lit[(point, pj)] + dr5[tv], lam - lit[(point, pj)] - dr5[tv]))
            print("        per diagram:", {k: round(v.real, 6) for k, v in per.items()})
            out[(point, pj, tv)] = lam
    return out


if __name__ == "__main__":
    nq = int(sys.argv[1]) if len(sys.argv) > 1 else 80
    print("HV one-loop vertex at full momentum; exact d-dim HV algebra; Gauss-Legendre n =", nq)
    run_all(nq)

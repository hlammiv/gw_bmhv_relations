"""
refM4: assemble x, y from the FORM+Forcer blob traces (fw/<tag>_NN.log) and the analytic outer loop.
x = -kappa * c1, y = -kappa * c2   (derivation in gen.py docstring and the report), kappa = 6.
Outer (Euclidean, MS-bar measure e^{eps gamma} d^dk/pi^{d/2}, p^2 = 1 i.e. -p_M^2 = mu^2, L = 0):
  O^mu = g^{a2}(pslash-kslash) g^{a1} eps_{a1 a2 mu s} k^s (k^2)^{-eta eps} / (k^4 (p-k)^2) * fhat
  projected on E1 = eps^{mu abc} g_a g_b g_c, E2 = p^mu p.E1 with the D-dim Gram matrix (outer.frm):
  N1 = 24(d-1)(d-2)(d-3)(kk-kp),  N2 = 24(d-2)(d-3)(kk pp - kp^2),
  G = -24(d-1)(d-2)(d-3) [[d,1],[1,1]] (pp=1).
"""
import re, sys, os, glob
import sympy as sp
from gen import graphs, build, prescriptions

ep, dd, xi, z2, z3, z4, z5 = sp.symbols("ep dd xi z2 z3 z4 z5")
FW = os.path.join(os.path.dirname(os.path.abspath(__file__)), "fw")
ORDER = 1   # keep through ep^ORDER in the final result (need ep^0)


def parse_log(fn):
    txt = open(fn).read()
    out = {}
    for m in re.finditer(r"^\s+(\w+)=\s*\n(.*?);", txt, re.S | re.M):
        name, body = m.group(1), m.group(2)
        body = body.replace("\n", "").replace(" ", "").replace("^", "**")
        out[name] = sp.sympify(body, locals={"ep": ep, "dd": dd, "xi": xi, "z2": z2, "z3": z3, "z4": z4, "z5": z5})
    m = re.search(r"^\s+(\w+)=0;", txt, re.M)
    for m in re.finditer(r"^\s+(\w+)=0;", txt, re.M):
        out[m.group(1)] = sp.Integer(0)
    return out


def ZS(k):
    return sp.Symbol("z%d" % k)


def trunc(e, n):
    e = sp.expand(e)
    return sum(e.coeff(ep, k)*ep**k for k in range(-6, n+1))


def lngam_series(m, c, n):
    """ln Gamma(m + c ep) (minus the -gamma c ep piece, which cancels in e^{gamma ep} G), to ep^n;
    returns (log of Gamma(1+c ep) part, rational prefactor) with Gamma(m+x) = Gamma(1+x) * P(x)."""
    x = c*ep
    lg = sum(ZS(k)*(-x)**k/k for k in range(2, n+1))
    if m >= 1:
        pref = sp.prod([k + x for k in range(1, m)]) if m > 1 else sp.Integer(1)
    else:
        pref = 1/sp.prod([k + x for k in range(m, 1)])
    return lg, pref


def G(a1, a2, d, n=6):
    """MS-bar normalized G-function (p^2=1) as ep series to ep^n.  a = integer + c*ep."""
    def split(a):
        a = sp.expand(a)
        c = a.coeff(ep, 1)
        return int(a - c*ep), c
    nums = [split(d/2-a1), split(d/2-a2), split(a1+a2-d/2)]
    dens = [split(a1), split(a2), split(d-a1-a2)]
    for m, c in dens:
        if c == 0 and m <= 0:
            return sp.Integer(0)
    lg, pr = 0, sp.Integer(1)
    for m, c in nums:
        l, p = lngam_series(m, c, n+3); lg += l; pr *= p
    for m, c in dens:
        l, p = lngam_series(m, c, n+3); lg -= l; pr /= p
    ex = sum(lg**k/sp.factorial(k) for k in range(0, n+5))
    ex = trunc(ex, n+3)
    prs = sp.series(pr, ep, 0, n+1).removeO()
    return trunc(prs*ex, n)


def outer_kernels(eta, nmax):
    """Return (K1, K2): integrated c1, c2 per unit fhat, as ep series to ep^nmax."""
    d = 4 - 2*ep
    kk, kp, pk2 = sp.symbols("kk kp pk2")
    N1 = 24*(d-1)*(d-2)*(d-3)*(kk-kp)
    N2 = 24*(d-2)*(d-3)*(kk - kp**2)
    pref = 1/(-24*(d-1)*(d-2)*(d-3)*(d-1))
    c1 = pref*(N1 - N2)
    c2 = pref*(-N1 + d*N2)
    res = []
    for c in (c1, c2):
        num = sp.expand(c.subs(kp, (kk + 1 - pk2)/2))
        poly = sp.Poly(num, kk, pk2)
        tot = 0
        for (a, b), coef in poly.terms():
            if b >= 1:
                continue        # cancels the (p-k)^2 propagator -> scaleless
            tot += coef*G(2 + eta*ep - a, sp.Integer(1) - b, d, nmax)
        res.append(trunc(sp.series(sp.expand(tot), ep, 0, nmax+1).removeO(), nmax))
    return res


def zeta_sub(e):
    return e.subs({sp.Symbol('z%d' % k): sp.zeta(k) for k in range(2, 12)})


def run(which):
    labels = ["G1", "G2", "E"] if which == "tri" else ["G1", "G2", "E", "A", "A"]
    eta = 1 if which == "tri" else 2
    gs = graphs(labels)
    K1, K2 = outer_kernels(eta, ORDER + 3)
    acc = {}
    furry = 0
    for i, seq in enumerate(gs):
        res = parse_log(os.path.join(FW, "%s_%02d.log" % (which, i)))
        lid, photon, vxs, dens, objs = build(seq)
        pres = prescriptions(seq, objs)
        furry += res.get("EV", 0)
        for name, sl in pres.items():
            acc[name] = acc.get(name, 0) + sum(sp.Rational(w).limit_denominator(8)*res["T%d" % t] for t, w in sl.items())
    print("Furry (even part, Q.Q.Q projection, summed over graphs):", sp.simplify(furry))
    # Bose sums
    ext = ["G1", "G2", "E"]
    for base in ("vert", "kre", "kplus", "kI"):
        acc["bose_"+base] = sum(acc[base+"_"+e] for e in ext)/3
    if which != "tri":
        acc["bose_kIfar"] = sum(acc["kIfar_"+e] for e in ext)/3
        acc["all5_kre"] = (sum(acc["kre_"+e] for e in ext) + acc["kreint_A1"] + acc["kreint_A2"])/5
    for e in ext:
        acc.pop("kIfar_"+e, None)
    kap = 6
    out = {}
    for name in sorted(acc):
        fhat = sp.Rational(1, 2)*acc[name]/((dd-1)*(dd-2)*(dd-3))
        fhat = fhat.subs(dd, 4-2*ep)
        fser = sp.series(sp.expand(zeta_sub(fhat)), ep, 0, ORDER + 2).removeO()
        xs = sp.series(sp.expand(-kap*fser*K1), ep, 0, ORDER + 1).removeO()
        ys = sp.series(sp.expand(-kap*fser*K2), ep, 0, ORDER + 1).removeO()
        out[name] = (fser, xs, ys)
        loops = 2 if which == "tri" else 3
        pole = [sp.nsimplify(sp.simplify(xs.coeff(ep, -j))) for j in (3, 2, 1)]
        const = sp.simplify(xs.coeff(ep, 0))
        ypole = [sp.simplify(ys.coeff(ep, -j)) for j in (2, 1)]
        yc = sp.simplify(ys.coeff(ep, 0))
        f0 = [sp.simplify(fser.coeff(ep, j)) for j in (-2, -1, 0, 1)]
        print("%-10s x: 1/e^3 %s, 1/e^2 %s, 1/e %s, L %s, const %s | y: poles %s, const %s" % (
            name, pole[0], pole[1], pole[2], sp.simplify(-loops*pole[2]), sp.nsimplify(const, [sp.zeta(3)]) if False else sp.simplify(const), ypole, yc))
        print("           blob fhat (x 1/2 P_R incl.), e^-2..e^1:", f0)
    return out


if __name__ == "__main__":
    run(sys.argv[1])

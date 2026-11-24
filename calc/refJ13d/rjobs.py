"""Referee J13d: job list, counts and running.  usage: python3 -I rjobs.py count | run SET [i0 i1] | list SET"""
import sys, os, time, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rgen as R
import sympy as sp

CF, CA = R.CF, R.CA


def S(op=False, nJ=0, Y=(), nG=0, K=None):
    return dict(op=op, nJ=nJ, Y=list(Y), nG=nG, K=K)


SETS = {
    "L1": [("J2", S(True, 2), 1)],
    "L2": [("J4", S(True, 4), 2), ("J3G1", S(True, 3, nG=1), 2), ("J2G2", S(True, 2, nG=2), 2)],
    "L3nf": [("J%dY%dG%d" % (j, m, g), S(True, j, [m], g), 3)
             for (j, m, g) in ((2, 2, 2), (2, 3, 1), (3, 2, 1), (2, 4, 0), (3, 3, 0), (4, 2, 0))],
    "SE1": [("sY2", S(False, 0, [2]), 1), ("sG2", S(False, 0, [], 2), 1)],
    "SE2nf": [("sY4", S(False, 0, [4]), 2), ("sY3G1", S(False, 0, [3], 1), 2), ("sY2G2", S(False, 0, [2], 2), 2)],
    "R0": [("K2", S(K="K2"), 0)],
    "R1": [("K2G2", S(nG=2, K="K2"), 1), ("K3G1", S(nG=1, K="K3"), 1), ("K2G1", S(nG=1, K="K2"), 1),
           ("K3G2", S(nG=2, K="K3"), 1)],
    "R2nf": [("K%dY%dG%d" % (k, m, g), S(Y=[m], nG=g, K="K%d" % k), 2)
             for k in (2, 3) for m in (2, 3, 4) for g in (0, 1, 2)],
}
PROJ = {"SE1": ["d_(mu1,mu2)", "Q(mu1)*Q(mu2)"], "SE2nf": ["d_(mu1,mu2)", "Q(mu1)*Q(mu2)"]}


def monos(spec):
    nq = spec["nJ"] + sum(spec["Y"])
    ng = spec["nG"] + (1 if spec.get("K") == "K3" else 0)
    order = nq + ng   # number of g's
    if spec["op"]:
        order -= 2      # LO quark-gluon vertices
    ny = len(spec["Y"])
    if not spec["op"] and ny:   # self-energy / rhs with a quark loop: T_F of that loop is the LO-like trace
        pass
    n = order // 2 - ny
    # possible colour monomials of degree n in (CF, CA)
    return [CF ** i * CA ** (n - i) for i in range(n + 1)] if n > 0 else [sp.Integer(1)]


def joblist(setname):
    out = []
    for cname, spec, L in SETS[setname]:
        nd, cl = R.classes(spec, L)
        for n, (rep, w) in enumerate(cl):
            num, lines, vx, idx, col, ntr = R.build(spec, nd, rep)
            # colour: sum over ext colour / (N^2-1); for graphs with a quark loop not containing J5 the loop's
            # T_F stays in the fit (T_F = 1/2, n_f(Larin) = 2 T_F n_f = n_f)
            mon = monos(spec)
            if len(spec["Y"]) and not spec["op"] and not spec.get("K") and setname.startswith("SE"):
                mon = mon  # quark-loop self-energy: T_F n_f * (...)
            c = R.colour_fit(col, mon) if col else sp.Integer(1)
            out.append(dict(tag="%s_%s_%d" % (setname, cname, n), cls=cname, spec=spec, rep=rep, w=w,
                            num=num, lines=lines, vx=vx, idx=idx, ntr=ntr, col=c, nY=len(spec["Y"])))
    return out


def run(setname, i0=0, i1=None, depth=3):
    jl = joblist(setname)
    projs = PROJ.get(setname, [None])
    res = {}
    for j in jl[i0:i1]:
        if j["col"] == 0:
            continue
        for pj in projs:
            t0 = time.time()
            tag = j["tag"] + ("" if pj is None else "_" + ("dd" if pj.startswith("d_") else "QQ"))
            num = j["num"] + ("" if pj is None else "*" + pj)
            v = R.form(tag, num, j["lines"], j["vx"], j["idx"], j["ntr"], depth=depth)
            print("done", tag, "%.0fs" % (time.time() - t0), flush=True)
    return res


def count():
    for s in SETS:
        jl = joblist(s)
        tot = {}
        for j in jl:
            tot.setdefault(j["cls"], [0, 0, 0])
            tot[j["cls"]][0] += 1
            tot[j["cls"]][1] += (j["col"] != 0)
            tot[j["cls"]][2] = tot[j["cls"]][2]
        print(s, {k: tuple(v[:2]) for k, v in tot.items()})


if __name__ == "__main__":
    if sys.argv[1] == "count":
        count()
    elif sys.argv[1] == "list":
        for j in joblist(sys.argv[2]):
            print(j["tag"], j["w"], j["col"], j["rep"])
    elif sys.argv[1] == "run":
        a = sys.argv[3:]
        run(sys.argv[2], int(a[0]) if a else 0, int(a[1]) if len(a) > 1 else None)

"""SC3 moment tables, own derivation (no import of barmom/hatmom of other tracks).

BM(n11,n12,n13,n22,n23,n33): E[ prod tb_ij^n_ij ], tb_ij = t_i . P t_j, P a rank-3 projector (the three
four-dimensional directions orthogonal to the external momentum) in the N = d-1 = 3-2ep dimensional
transverse space, expressed through T_ij = t_i.t_j.

Method (different from refM3b/barmom.py and refJ5/hatmom.py, which solve a pairing-type linear system):
SEQUENTIAL FRAME.  P = e1 e1 + e2 e2 + e3 e3 with an orthonormal frame built one vector at a time:
  e3 uniform on the sphere of the N-dim space, e2 uniform on the sphere orthogonal to e3 (N-1 dims),
  e1 uniform on the sphere orthogonal to e2, e3 (N-2 dims).
Only the textbook single-vector average is used, three times:
  E[e^{a1}...e^{a2j}] = sum_pairings prod g_ab / (M (M+2) ... (M+2j-2)),
with g the metric of the space e lives in (g - e2e2 - e3e3, g - e3e3, g).  Done by FORM (totensor + dd_).
The table is written to fw/sc3bm<deg>.txt.  Self-check (__main__): comparison, entry by entry, with the
data file calc/trackJ5/fw/bm5.txt (read as data, produced by the referee's linear-solve method).

EA(a,b): average of (v1.e)^a (v2.e)^b over a unit vector e in the 3-dim bar space (python, pairing count).
"""
import itertools, os, subprocess, sys
from math import comb, factorial
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
FORM = os.path.expanduser("~/opt/form/bin/form")
FW = os.path.join(HERE, "fw")
os.makedirs(FW, exist_ok=True)
HDR = open(os.path.join(HERE, "..", "trackM4", "form_hdr.txt")).read().strip()
NAMES = [(1, 1), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)]


def monos(deg, nv=3):
    names = [(i, j) for (i, j) in NAMES if j <= nv]
    out = []
    for e in itertools.product(range(deg + 1), repeat=6):
        if sum(e) > deg or sum(e) == 0:
            continue
        if any(e[k] and NAMES[k] not in names for k in range(6)):
            continue
        out.append(e)
    return out


def table(deg, nv=3):
    fn = os.path.join(FW, "sc3bm%d_%d.txt" % (deg, nv))
    if os.path.exists(fn):
        return open(fn).read()
    o = [HDR, "V u1,u2,u3,w1,w2,w3,e1,e2,e3;", "S ep,T11,T12,T13,T22,T23,T33,n;", "T te;", "CF nrm,rat;", "Off statistics;",
         "PolyRatFun rat;"]
    tb = {(i, j): "(u%d.e1*u%d.e1+u%d.e2*u%d.e2+u%d.e3*u%d.e3)" % (i, j, i, j, i, j) for (i, j) in NAMES}
    ms = monos(deg, nv)
    for e in ms:
        o.append("L M%s = %s;" % ("".join(map(str, e)), "*".join("%s^%d" % (tb[NAMES[k]], e[k]) for k in range(6) if e[k])))
    for step, (ev, M, sub) in enumerate((("e1", "1-2*ep", ("e2", "e3")), ("e2", "2-2*ep", ("e3",)), ("e3", "3-2*ep", ()))):
        o.append(".sort")
        for i in (1, 2, 3):
            o.append("id u%d.%s = w%d.%s;" % (i, ev, i, ev))
        o.append("totensor %s,te;" % ev)
        o.append("id te(?a) = dd_(?a)*nrm(nargs_(?a));")
        # nrm(2j) = 1/(M(M+2)...(M+2j-2))
        for j in range(1, deg + 1):
            den = "*".join("(%s+%d)" % (M, 2 * k) for k in range(j))
            o.append("id nrm(%d) = rat(1,%s);" % (2 * j, den))
        o.append("id nrm(0) = 1;")
        for i in (1, 2, 3):
            for j in range(i, 4):
                if sub:
                    r = "u%d.u%d" % (i, j) + "".join("-u%d.%s*u%d.%s" % (i, s, j, s) for s in sub)
                else:
                    r = "T%d%d" % (i, j)
                o.append("id w%d.w%d = %s;" % (i, j, r))
    # after step 3 no u.u may survive (u.u only arises in steps 1,2 and is consumed ... it is NOT: map it)
    o.append(".sort")
    for i in (1, 2, 3):
        for j in range(i, 4):
            o.append("id u%d.u%d = T%d%d;" % (i, j, i, j))
    o += [".sort", "Format nospaces;", "Format 250;"]
    for e in ms:
        nm = "".join(map(str, e))
        o.append('#write <sc3bm.tmp> "Fill BM(%s) = %%E;", M%s' % (",".join(map(str, e)), nm))
    o.append(".end")
    return o, ms, fn


def build(deg, nv=3):
    r = table(deg, nv)
    if isinstance(r, str):
        return r
    o, ms, fn = r
    # NOTE: u_i.u_j produced in steps 1,2 (projected metric) is the FULL transverse product; in steps 2,3 it must
    # stay as it is (it is e-independent), so it is mapped to T_ij only at the end.
    tmp = os.path.join(FW, "sc3bm.tmp")
    if os.path.exists(tmp):
        os.remove(tmp)
    open(os.path.join(FW, "sc3bm.frm"), "w").write("\n".join(o))
    rr = subprocess.run([FORM, "-q", "-t", FW, "sc3bm.frm"], cwd=FW, capture_output=True, text=True)
    if not os.path.exists(tmp):
        raise RuntimeError(rr.stdout[-3000:] + rr.stderr[-2000:])
    txt = "CTable,sparse,BM(6);\nFill BM(0,0,0,0,0,0) = 1;\n" + open(tmp).read()
    open(fn, "w").write(txt)
    os.remove(tmp)
    return txt


def dfact(n):
    r = 1
    while n > 1:
        r *= n; n -= 2
    return r


def ea_table(maxdeg, names=("tb11", "tb12", "tb22"), fname="EA"):
    """E[(v1.e)^a (v2.e)^b], e unit vector uniform in the 3-dim bar space: pairings/(3*5*...)."""
    L = ["CTable,sparse,%s(2);" % fname]
    for a in range(maxdeg + 1):
        for b in range(maxdeg + 1 - a):
            if (a + b) % 2:
                L.append("Fill %s(%d,%d) = 0;" % (fname, a, b)); continue
            j = (a + b) // 2
            den = 1
            for k in range(j):
                den *= 3 + 2 * k
            terms = []
            for k in range(min(a, b) + 1):
                if (a - k) % 2 or (b - k) % 2:
                    continue
                cnt = comb(a, k) * comb(b, k) * factorial(k) * dfact(a - k - 1) * dfact(b - k - 1)
                terms.append("%d*%s^%d*%s^%d*%s^%d" % (cnt, names[0], (a - k) // 2, names[1], k, names[2], (b - k) // 2))
            L.append("Fill %s(%d,%d) = (%s)/%d;" % (fname, a, b, "+".join(terms), den))
    return "\n".join(L)


def parse_table(txt):
    ep = sp.Symbol("ep")
    loc = {"ep": ep, "rat": lambda a, b=1: sp.sympify(a) / sp.sympify(b)}
    loc.update({"T%d%d" % ij: sp.Symbol("T%d%d" % ij) for ij in NAMES})
    out = {}
    body = txt.replace("\\\n", "").replace("\n ", "")
    for st in body.split(";"):
        st = st.strip().replace("\n", "").replace(" ", "")
        if not st.startswith("FillBM("):
            continue
        key, rhs = st[len("FillBM("):].split(")=", 1)
        out[tuple(int(x) for x in key.split(","))] = sp.sympify(rhs.replace("^", "**"), locals=loc)
    return out


if __name__ == "__main__":
    deg = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    mine = parse_table(build(deg))
    print("SC3 sequential-frame bar-moment table, degree <= %d: %d entries" % (deg, len(mine)))
    T11, T12, T22 = sp.symbols("T11 T12 T22"); ep = sp.Symbol("ep")
    N = 3 - 2 * ep
    # closed-form checks: E[tb11] = 3/N T11 ; E[tb11^2] = 15/(N(N+2)) T11^2 (single vector: |P t|^4)
    print(" E[tb11]   - 3 T11/N           :", sp.simplify(mine[(1, 0, 0, 0, 0, 0)] - 3 * T11 / N))
    print(" E[tb11^2] - 15 T11^2/(N(N+2)) :", sp.simplify(mine[(2, 0, 0, 0, 0, 0)] - 15 * T11**2 / (N * (N + 2))))
    print(" E[tb11^3] - 105 T11^3/(N(N+2)(N+4)) :", sp.simplify(mine[(3, 0, 0, 0, 0, 0)] - 105 * T11**3 / (N * (N + 2) * (N + 4))))
    # ep -> 0 (N = 3 = rank): P = 1, tb = T
    bad = 0
    for k, v in mine.items():
        want = sp.Integer(1)
        for n_, ij in zip(k, NAMES):
            want *= sp.Symbol("T%d%d" % ij)**n_
        if sp.expand(sp.cancel(v).subs(ep, 0) - want) != 0:
            bad += 1
    print(" entries with wrong ep -> 0 limit (must be 0):", bad)
    ref = os.path.join(HERE, "..", "trackJ5", "fw", "bm5.txt")
    if os.path.exists(ref):
        theirs = parse_table(open(ref).read())
        nd = 0; nc = 0
        for k, v in mine.items():
            if k in theirs:
                nc += 1
                if sp.cancel(sp.together(v - theirs[k])) != 0:
                    nd += 1
        print(" comparison with the data file calc/trackJ5/fw/bm5.txt (referee's linear-solve table): %d common entries, %d differ" % (nc, nd))

"""Referee SC3: F6 two-loop gamma5-odd AAA of one right-handed BMHV loop; regions H (q^0 .. q^2) and S2 (leading).
Own generator: momentum flows ALONG the trace order (line i from V_i to V_{i+1}), l on the line after E1 (H) or after
the second vertex of the adjacent E1/E3 pair (S2), k on the photon. Effective propagator P_R pslash P_L = pbar-slash,
so numerators bar, denominators full D; 4D trace with gamma5 (odd part of the R projector).
Photon: Feynman part dbar/k^2; (1-xi) part -kbar kbar/k^4.  Projection eps_{mu1 mu3 p q} q_nu / Gram.
Bar/hat: lb.lb = X1^2 + tb11 ...; e1 averaged over the bar-perp 3-space (mom2.ea); tb moments from mom2.moment
(own derivation); T11 = l^2 - X1^2.  Forcer only for scalar integrals.  Nothing imported from other tracks.
usage: python3 -I f6ref.py H|S2  -> prints per-part totals (unnormalized), caches in res/"""
import itertools, json, os, subprocess, sys
import sympy as sp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mom2

HERE = os.path.dirname(os.path.abspath(__file__))
FORM = os.path.expanduser("~/opt/form/bin/form")
FORCER = os.path.expanduser("~/opt/src/forcer")
FW = os.path.join(HERE, "fw"); RES = os.path.join(HERE, "res"); os.makedirs(RES, exist_ok=True)
HDR = open(os.path.join(HERE, "..", "trackM4", "form_hdr.txt")).read().strip().replace("WorkSpace 10M", "WorkSpace 80M")
ep = sp.Symbol("ep")
# inflow at each vertex, as (l,k,p,q) coefficients
INF = {"E1": (0, 0, 1, 0), "E2": (0, 0, 0, 1), "E3": (0, 0, -1, -1), "Pa": (0, 1, 0, 0), "Pb": (0, -1, 0, 0)}
MAXDEG = 6


def orderings():
    return [["E1"] + list(p) for p in itertools.permutations(["E2", "E3", "Pa", "Pb"]) if p.index("Pa") < p.index("Pb")]


def lines(seq, start):
    """momenta of lines 0..4 (line i between seq[i] and seq[i+1]), l on line `start`."""
    n = len(seq)
    m = {start: (1, 0, 0, 0)}
    i = start
    for _ in range(n - 1):
        j = (i + 1) % n
        m[j] = tuple(a + b for a, b in zip(m[i], INF[seq[j]]))
        i = j
    back = tuple(a + b for a, b in zip(m[i], INF[seq[(i + 1) % n]]))
    assert back == m[start]
    return m


def tables():
    out = ["CTable,sparse,EA(2);"]
    for i in range(MAXDEG + 1):
        for j in range(MAXDEG + 1 - i):
            v = mom2.ea(i, j)
            out.append("Fill EA(%d,%d) = %s;" % (i, j, str(v).replace("**", "^") if v != 0 else "0"))
    out.append("CTable,sparse,BM(3);")
    for d in range(0, MAXDEG // 2 + 2):
        for a in range(d + 1):
            for b in range(d + 1 - a):
                c = d - a - b
                v = sp.factor(mom2.moment(a, b, c))
                nu, de = sp.fraction(sp.together(v))
                # write as polynomial in T's with rat coefficients
                P = sp.Poly(sp.expand(nu), mom2.T11, mom2.T12, mom2.T22)
                terms = []
                for (x, y, z), co in P.terms():
                    cn, cd = sp.fraction(sp.together(co / de))
                    terms.append("rat(%s,%s)*T11^%d*T12^%d*T22^%d" % (sp.expand(cn), sp.expand(cd), x, y, z))
                out.append("Fill BM(%d,%d,%d) = %s;" % (a, b, c, "+".join(terms).replace("**", "^")))
    return "\n".join(out)


TAB = None


def program(seq, region, part):
    global TAB
    if TAB is None:
        TAB = tables()
    n = 5
    if region == "H":
        start = 0
    else:
        i1, i3 = seq.index("E1"), seq.index("E3")
        if (i1 + 1) % n == i3:
            start = i3            # line after E3
        elif (i3 + 1) % n == i1:
            start = i1
        else:
            return None
    m = lines(seq, start)
    hard = [i for i in range(n) if m[i][2] != 0]
    if region == "S2":
        assert len(hard) == 1
        hard = hard[0]

    def slash(i):
        a, b, g, d = m[i]
        if region == "S2" and i == hard:
            return "(%d)*iP2*(cp*g_(1,qq)+sp*g_(1,e1))" % g
        t = []
        if a: t.append("(%d)*g_(1,lb)" % a)
        if b: t.append("(%d)*g_(1,kb)" % b)
        if region == "H":
            if g: t.append("(%d)*g_(1,pp)" % g)
            if d: t.append("(%d)*x*(c*g_(1,pp)+s*g_(1,e1))" % d)
        else:
            if d: t.append("(%d)*g_(1,qq)" % d)
        return "(" + "+".join(t) + ")"

    def vert(v):
        if v == "E1": return "g_(1,mu1)"
        if v == "E3": return "g_(1,mu3)"
        if v == "E2": return "(c*g_(1,pp)+s*g_(1,e1))" if region == "H" else "g_(1,qq)"
        if part == "F": return "g_(1,al)"
        return "g_(1,kb)"

    # Tr[g5 V0 S0 V1 S1 ... V4 S4]
    chain = "*".join("%s*%s" % (vert(seq[i]), slash(i)) for i in range(n))
    # denominators
    den, late = [], []
    base = {}
    for i in range(n):
        a, b, g, d = m[i]
        if region == "S2":
            if i != hard:
                base[i] = (a, b, d)
                den.append("iD%d" % i)
            continue
        base[i] = (a, b, g)
        if d:
            u = "((%d)*2*x*(c*((%d)*X1+(%d)*X2+(%d))+s*((%d)*a1+(%d)*a2))+(%d)*x^2*(c^2+s^2))*iD%d" % (d, a, b, g, a, b, d * d, i)
            den.append("EE%d" % i)
            late.append("id EE%d = iD%d*(1-(%s)+(%s)^2);" % (i, i, u, u))
            late.append("if (count(x,1) > 2) discard;\n.sort")
        else:
            den.append("iD%d" % i)
    # Forcer symbols: distinct base momenta -> but keep distinct lines distinct except E2-merged pair in H
    sym = {}
    cnt = 0
    if region == "H":
        i2 = seq.index("E2")           # lines i2-1 and i2 meet at E2
        for i in range(n):
            if i == i2:
                continue
            cnt += 1; sym[i] = "p%d" % cnt
        sym[i2] = sym[(i2 - 1) % n]
        assert base[i2] == base[(i2 - 1) % n]
    else:
        for i in range(n):
            if i == hard:
                continue
            cnt += 1; sym[i] = "p%d" % cnt
    pk = "p%d" % (cnt + 1)
    vx = []
    for j in range(n):
        v = seq[j]
        lin, lout = (j - 1) % n, j
        if region == "H" and v == "E2":
            continue
        if region == "S2" and hard in (lin, lout):
            if lout == hard:          # first vertex of pair: merged vertex: line before it, line after the other
                lo2 = (hard + 1) % n
                vx.append("vx(%s,-%s,-Q)" % (sym[lin], sym[lo2]))
            continue
        e = {"E1": "Q", "E3": "-Q", "E2": "Q", "Pa": pk, "Pb": "-" + pk}[v]
        vx.append("vx(%s,-%s,%s)" % (sym[lin], sym[lout], e))
    # l, k in terms of Forcer symbols
    lsym = sym[start]
    ext = "pp" if region == "H" else "qq"
    proj = "s*e_(mu1,mu3,pp,e1)" if region == "H" else "sp*e_(mu1,mu3,e1,qq)"
    phot = "iK" if part == "F" else "(-1)*iK^2"
    o = [HDR, "#include- forcer.h",
         "V lb,kb,pp,qq,e1;", "S x,c,s,cp,sp,iP2,a1,a2,X1,X2,tb11,tb12,tb22,T11,T12,T22,VXD,iK,n1,n2,n3;",
         "S iD0,...,iD4;", "S EE0,...,EE4;", "I mu1=4,mu3=4,al=4;", TAB,
         "L F = g_(1,5_)*%s*%s*%s*%s*VXD;" % (chain, proj, phot, "*".join(den)),
         "if (count(x,1) > 2) discard;", ".sort",
         "trace4,1;", "contract;", "if (count(x,1) > 2) discard;", ".sort", "PolyRatFun rat;",
         "id %s.%s = 1;" % (ext, ext), "id e1.e1 = 1;", "id %s.e1 = 0;" % ext,
         "id lb.%s = X1;" % ext, "id kb.%s = X2;" % ext, "id lb.e1 = a1;", "id kb.e1 = a2;",
         "id lb.lb = X1^2+tb11;", "id lb.kb = X1*X2+tb12;", "id kb.kb = X2^2+tb22;",
         ".sort"] + late + [
         "multiply a1*a2;", "id a1^n1?*a2^n2? = EA(n1-1,n2-1);", ".sort",
         "multiply tb11*tb12*tb22;", "id tb11^n1?*tb12^n2?*tb22^n3? = BM(n1-1,n2-1,n3-1);", ".sort",
         "id T11 = %s.%s-X1^2;" % (lsym, lsym), "id T12 = %s.%s-X1*X2;" % (lsym, pk), "id T22 = %s.%s-X2^2;" % (pk, pk),
         "id X1 = %s.Q;" % lsym, "id X2 = %s.Q;" % pk, "id iK = 1/%s.%s;" % (pk, pk)]
    for i in sym:
        o.append("id iD%d = 1/%s.%s;" % (i, sym[i], sym[i]))
    o += ["id VXD = %s;" % "*".join(vx), ".sort", "PolyRatFun;",
          "#call Forcer(msbarexpand=4,keepzeta2)", "B ep,x,c,s,cp,sp,iP2;", ".sort",
          "Format nospaces;", "Format 250;"]
    return o


def run(seq, region, part, tag):
    cache = os.path.join(RES, tag + ".json")
    if os.path.exists(cache):
        return sp.sympify(json.load(open(cache))["v"])
    o = program(seq, region, part)
    if o is None:
        return None
    o += ['#write <%s.res> "(%%E)", F' % tag, ".end"]
    open(os.path.join(FW, tag + ".frm"), "w").write("\n".join(o))
    r = subprocess.run([FORM, "-p", FORCER, "-q", "-t", FW, tag + ".frm"], cwd=FW, capture_output=True, text=True)
    fn = os.path.join(FW, tag + ".res")
    if not os.path.exists(fn):
        raise RuntimeError(tag + "\n" + r.stdout[-3000:] + r.stderr[-1500:])
    txt = open(fn).read().replace("\\\n", "").replace("\n", "").replace(" ", "").replace("^", "**").replace("Q.Q", "1")
    v = sp.expand(sp.sympify(txt))
    os.remove(fn)
    json.dump({"seq": seq, "v": str(v)}, open(cache, "w"))
    return v


if __name__ == "__main__":
    reg = sys.argv[1]
    parts = sys.argv[2].split(",") if len(sys.argv) > 2 else ["F", "G"]
    O = orderings()
    for part in parts:
        tot = 0; nreg = 0
        for i, sq in enumerate(O):
            v = run(sq, reg, part, "r_%s_%s_%02d" % (reg, part, i))
            if v is None:
                continue
            nreg += 1
            tot += v
            print(reg, part, i, sq, flush=True)
        tot = sp.expand(tot)
        json.dump({"v": str(tot), "n": nreg}, open(os.path.join(RES, "tot_%s_%s.json" % (reg, part)), "w"))
        print("TOTAL", reg, part, "n =", nreg, ":", [sp.factor(tot.coeff(ep, k)) for k in (-2, -1, 0)], flush=True)

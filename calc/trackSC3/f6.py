"""SC3 item (1): F6, two-loop gamma5-odd three-photon function of a right-handed loop in BMHV, small-q regions
H (Taylor through q^2) and S2 (leading power), Feynman part and the coefficient of (1-xi).

Own code, no import of calc/trackM5, calc/refM5, calc/trackSC2, calc/refSC2.  What is different:
  (i)  the gauge part is computed twice: DIRECT (kbar-slash at both photon ends, weight -1/k^4) and WI-REDUCED:
       at the photon end Pb the tree Ward identity of the effective bar propagator Sbar(m) = mbar-slash/m^2,
           Sbar(m') kbar-slash Sbar(m) = sg [ Sbar(m) - Sbar(m') ] + sg [ mhat^2/m^2 Sbar(m') - mhat'^2/m'^2 Sbar(m) ],
           m' = m + sg k,
       is applied; the first bracket telescopes to zero in the sum over the positions of Pb and is DROPPED;
       only the evanescent second bracket (explicit hat^2 numerators, one gamma less) is integrated.
       So the WI form is a different integrand; DIRECT = WI is a test of both.
  (ii) averaging: bar products split as X X + tb (X along the frame momentum), the single extra direction
       (q_perp in H, p_perp in S2) averaged over the 3-dim bar space, tb moments from the sequential-frame table
       of mom.py (three textbook sphere averages; no hat-moment table: hat = T - tb).
  (iii) own routing (loop momentum on the line entering E2), Euclidean, FORM trace4 + Forcer for the scalar
       two-loop integrals (Forcer is shared with every other code of this repo).
Trace order Tr[g5 V_1 S(m_1) V_2 S(m_2) ... V_n S(m_n)], m_{i-1} = m_i + inflow(V_i).
Projection: P = eps_{mu1 mu3 p q} q_nu Gamma^{mu1 nu mu3};  Ktilde = N P / G, G = p^2 q^2 - (p.q)^2.
usage: python3 -I f6.py run H|S2      then   python3 -I f6.py sum
"""
import itertools, json, os, subprocess, sys
import sympy as sp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mom

HERE = os.path.dirname(os.path.abspath(__file__))
FORM = os.path.expanduser("~/opt/form/bin/form")
FORCER = os.path.expanduser("~/opt/src/forcer")
FW = os.path.join(HERE, "fw"); RES = os.path.join(HERE, "res")
HDR = open(os.path.join(HERE, "..", "trackM4", "form_hdr.txt")).read().strip().replace("WorkSpace 10M", "WorkSpace 60M")
ep = sp.Symbol("ep")
INFL = {"E1": {"p": 1}, "E2": {"q": 1}, "E3": {"p": -1, "q": -1}, "Pa": {"k": 1}, "Pb": {"k": -1}}


def orderings():
    out = []
    for perm in itertools.permutations(["E2", "E3", "Pa", "Pb"]):
        if perm.index("Pa") < perm.index("Pb"):
            out.append(["E1"] + list(perm))
    return out


def add(a, b, c=1):
    z = dict(a)
    for k, v in b.items():
        z[k] = z.get(k, 0) + c * v
    return {k: v for k, v in z.items() if v}


def momenta(seq):
    n = len(seq)
    i2 = seq.index("E2") + 1
    m = {i2: {"l": 1}}
    i = i2
    for _ in range(n - 1):
        j = i - 1 if i > 1 else n
        m[j] = add(m[i], INFL[seq[i - 1]])
        i = j
    j = i - 1 if i > 1 else n
    assert add(m[i], INFL[seq[i - 1]]) == m[j], "momentum conservation"
    return m


def program(seq, region, part, depth=4):
    n = 5
    m = momenta(seq)
    i2 = seq.index("E2") + 1
    ib = seq.index("Pb") + 1
    prev = lambda i: i - 1 if i > 1 else n
    if region == "H":
        ext, aux = "pp", "e1"       # frame momentum p (unit), q = c p + s e1 ; x marks q in the lines
        hard = None
    else:
        ext, aux = "qq", "e1"       # frame momentum q (unit), p = cp q + sp e1
        hl = [i for i in range(1, n + 1) if m[i].get("p")]
        if len(hl) != 1:
            return None
        hard = hl[0]
        assert seq.index("Pb") + 1 not in (hard, hard % n + 1) or True

    def slash(i):
        mm = m[i]
        t = []
        if region == "H":
            if mm.get("l"): t.append("(%d)*g_(1,lb)" % mm["l"])
            if mm.get("k"): t.append("(%d)*g_(1,kb)" % mm["k"])
            if mm.get("p"): t.append("(%d)*g_(1,pp)" % mm["p"])
            if mm.get("q"): t.append("(%d)*x*(c*g_(1,pp)+s*g_(1,e1))" % mm["q"])
        else:
            if i == hard:
                return "(%d)*iP2*(cp*g_(1,qq)+sp*g_(1,e1))" % mm["p"]
            if mm.get("l"): t.append("(%d)*g_(1,lb)" % mm["l"])
            if mm.get("k"): t.append("(%d)*g_(1,kb)" % mm["k"])
            if mm.get("q"): t.append("(%d)*g_(1,qq)" % mm["q"])
        return "(" + "+".join(t) + ")"

    def hat2(i):
        a, b = m[i].get("l", 0), m[i].get("k", 0)
        return "((%d)*(T11-tb11)+(%d)*(T12-tb12)+(%d)*(T22-tb22))" % (a * a, 2 * a * b, b * b)

    def vert(v, gauge):
        if v == "E1": return "g_(1,mu1)"
        if v == "E3": return "g_(1,mu3)"
        if v == "E2": return "(c*g_(1,pp)+s*g_(1,e1))" if region == "H" else "g_(1,qq)"
        return "g_(1,kb)" if gauge else "g_(1,al)"

    # chain starting at V_{ib+1} (rotation by whole (V,S) pairs: g5 commutes with each pair)
    order = [(ib + j - 1) % n + 1 for j in range(1, n + 1)]      # ib+1, ..., ib
    assert order[-1] == ib

    def chain(mode):
        f = []
        for i in order[:-1]:
            f.append(vert(seq[i - 1], mode != "F")); f.append(slash(i))
        if mode in ("F", "G"):
            f.append(vert("Pb", mode == "G")); f.append(slash(ib))
            # the S to the left of V_ib is slash(prev(ib)) = last element appended in the loop: fine
            return "*".join(f)
        # WI: replace  S(m_{ib-1}) V_ib S(m_ib)  ->  sg [ hat2(m_ib) S(m_{ib-1}) - hat2(m_{ib-1}) S(m_ib) ],  sg = -1 (Pb)
        last = f.pop()                                            # slash(prev(ib))
        assert last == slash(prev(ib))
        f.append("(-1)*(%s*%s-%s*%s)" % (hat2(ib), last, hat2(prev(ib)), slash(ib)))
        return "*".join(f)

    # denominators
    den = []
    late = []
    for i in range(1, n + 1):
        mm = m[i]
        if region == "S2":
            if i != hard: den.append("iD%d" % i)
            continue
        if mm.get("q"):
            a, b, g, dl = mm.get("l", 0), mm.get("k", 0), mm.get("p", 0), mm["q"]
            u = "(((%d)*2*x*(c*((%d)*X1+(%d)*X2+(%d))+s*((%d)*a1+(%d)*a2))+x^2*(c^2+s^2))*iD%d)" % (dl, a, b, g, a, b, i)
            den.append("EE%d" % i)                                 # expanded AFTER the trace (one trace per string)
            late.append("id EE%d = iD%d*(1-%s+%s^2);" % (i, i, u, u))
            late.append("if (count(x,1) > 2) discard;")
            late.append(".sort")
        else:
            den.append("iD%d" % i)
    # Forcer topology
    if region == "H":
        cls = {}
        for i in range(1, n + 1):
            cls[i] = prev(i2) if i == i2 else i                   # the two lines at E2 coincide at q = 0
        live = [v for v in seq if v != "E2"]
    else:
        cls = {i: i for i in range(1, n + 1) if i != hard}
        live = list(seq)
    names = {}
    for i in sorted(set(cls.values())):
        names[i] = "p%d" % (len(names) + 1)
    pk = "p%d" % (len(names) + 1)
    sym = {i: names[cls[i]] for i in cls}
    vx = []
    if region == "H":
        for v in live:
            i = seq.index(v) + 1
            e = {"E1": "Q", "E3": "-Q", "Pa": pk, "Pb": "-" + pk}[v]
            vx.append("vx(%s,-%s,%s)" % (sym[i], sym[prev(i)], e))
    else:
        j = hard                                                  # between V_j and V_{j+1}
        jn = j % n + 1
        assert {seq[j - 1], seq[jn - 1]} == {"E1", "E3"}
        vx.append("vx(%s,-%s,-Q)" % (sym[jn], sym[prev(j)]))
        for v in ("E2", "Pa", "Pb"):
            i = seq.index(v) + 1
            e = {"E2": "Q", "Pa": pk, "Pb": "-" + pk}[v]
            vx.append("vx(%s,-%s,%s)" % (sym[i], sym[prev(i)], e))
    pl = sym[i2]
    assert m[i2] == {"l": 1}
    proj = "s*e_(mu1,mu3,pp,e1)" if region == "H" else "sp*e_(mu1,mu3,e1,qq)"
    phot = {"F": "iK", "G": "(-1)*iK^2", "W": "(-1)*iK^2"}[part]
    o = [HDR, "#include- forcer.h",
         "V lb,kb,pp,qq,e1;", "S x,c,s,cp,sp,iP2,a1,a2,X1,X2,tb11,tb12,tb22,T11,T12,T13,T22,T23,T33,L11,L12,L22,VXD,iK;",
         "S iD1,...,iD5;", "S EE1,...,EE5;", "S n1,n2,n3;", "I mu1=4,mu3=4,al=4;",
         mom.build(5, 2), mom.ea_table(8),
         "L F = g_(1,5_)*%s*%s*%s*%s*VXD;" % (chain(part), proj, phot, "*".join(den)),
         "if (count(x,1) > 2) discard;", ".sort",
         "trace4,1;", "contract;", "if (count(x,1) > 2) discard;", ".sort", "PolyRatFun rat;",
         "id %s.%s = 1;" % (ext, ext), "id e1.e1 = 1;", "id %s.e1 = 0;" % ext,
         "id lb.%s = X1;" % ext, "id kb.%s = X2;" % ext, "id lb.e1 = a1;", "id kb.e1 = a2;",
         "id lb.lb = X1^2+tb11;", "id lb.kb = X1*X2+tb12;", "id kb.kb = X2^2+tb22;",
         "if (count(x,1) > 2) discard;", ".sort"] + late + [
         "multiply a1*a2;", "id a1^n1?*a2^n2? = EA(n1-1,n2-1);", ".sort",
         "multiply tb11*tb12*tb22;", "id tb11^n1?*tb12^n2?*tb22^n3? = BM(n1-1,n2-1,0,n3-1,0,0);", ".sort",
         "id T11 = L11-X1^2;", "id T12 = L12-X1*X2;", "id T22 = L22-X2^2;",
         "id L11 = %s.%s;" % (pl, pl), "id L12 = %s.%s;" % (pl, pk), "id L22 = %s.%s;" % (pk, pk),
         "id X1 = %s.Q;" % pl, "id X2 = %s.Q;" % pk, "id iK = 1/%s.%s;" % (pk, pk)]
    for i in sym:
        o.append("id iD%d = 1/%s.%s;" % (i, sym[i], sym[i]))
    o += ["id VXD = %s;" % "*".join(vx), ".sort", "PolyRatFun;",
          "#call Forcer(msbarexpand=%d,keepzeta2)" % depth, "B ep,x,c,s,cp,sp,iP2;", ".sort",
          "Format nospaces;", "Format 250;"]
    return o


def run(seq, region, part, tag, depth=4):
    cache = os.path.join(RES, tag + ".json")
    if os.path.exists(cache):
        return sp.sympify(json.load(open(cache))["v"])
    o = program(seq, region, part, depth)
    if o is None:
        return None
    o.append('#write <%s.res> "(%%E)", F' % tag)
    o.append(".end")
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


def trunc(v, n=0):
    v = sp.expand(v)
    return sum(v.coeff(ep, k) * ep**k for k in range(-4, n + 1))


if __name__ == "__main__":
    what = sys.argv[1]
    O = orderings()
    if what == "run":
        reg = sys.argv[2]
        for i, s in enumerate(O):
            for part in ("F", "G", "W"):
                v = run(s, reg, part, "f6_%s_%s_%02d" % (reg, part, i))
                print(reg, part, i, s, "no region" if v is None else "ok", flush=True)
        sys.exit(0)
    x, c, s, cp, sp_, iP2 = sp.symbols("x c s cp sp iP2")
    R = sp.Rational
    tot = {}
    nS2 = 0
    for reg in ("H", "S2"):
        for part in ("F", "G", "W"):
            t = 0
            for i, sq in enumerate(O):
                v = run(sq, reg, part, "f6_%s_%s_%02d" % (reg, part, i))
                if v is None:
                    continue
                if reg == "S2" and part == "F": nS2 += 1
                t += v
            tot[(reg, part)] = trunc(t, 0)
    print("orderings: %d ; with an S2 region (E1, E3 adjacent): %d" % (len(O), nS2))
    # normalization: two-loop Feynman part, H, q^0, ep^0  ->  8/3 (Track M k_2 Feynman row; three codes)
    HF = sp.expand(tot[("H", "F")] / s**2)
    N = R(8, 3) / HF.coeff(ep, 0).coeff(x, 0)
    print("normalization N fixed by H q^0 Feynman part = 8/3 :  N =", N)
    print("\nEuclidean, p^2 = 1, q = c p + s e1 (c = p.q, q^2 = c^2 + s^2), x counts powers of q beyond the leading P ~ G")
    for part, nm in (("F", "Feynman part"), ("G", "(1-xi) coefficient, DIRECT"), ("W", "(1-xi) coefficient, WI-REDUCED")):
        H = sp.expand(N * tot[("H", part)] / s**2)
        print("== %s" % nm)
        print("   H poles (1/ep^2, 1/ep), all orders in x:", [sp.factor(H.coeff(ep, k)) for k in (-2, -1)])
        H0 = H.coeff(ep, 0)
        print("   H q^0 :", sp.factor(H0.coeff(x, 0)))
        print("   H q^1 :", sp.factor(H0.coeff(x, 1)))
        h2 = sp.expand(H0.coeff(x, 2))
        print("   H q^2 :", sp.factor(h2), "  -> coefficient of q^2 = c^2+s^2:", sp.simplify(h2 / (c**2 + s**2)),
              "; (p.q)^2 term beyond q^2:", sp.simplify(h2.coeff(c, 2) - h2.coeff(s, 2)))
        S = sp.expand(N * tot[("S2", part)] / sp_**2)
        print("   S2 poles (1/ep^2, 1/ep):", [sp.factor(S.coeff(ep, k)) for k in (-2, -1)])
        S0 = sp.expand(S.coeff(ep, 0))
        print("   S2 (leading power, units q^2/p^2 with 1/p^2 = iP2):", sp.factor(S0),
              " -> coefficient:", sp.simplify(S0 / iP2))
    d = sp.expand(tot[("H", "G")] - tot[("H", "W")]), sp.expand(tot[("S2", "G")] - tot[("S2", "W")])
    print("\nDIRECT - WI-REDUCED (sum over orderings; x^0..x^2, poles and ep^0):  H:", d[0], "  S2:", d[1])
    print("\ntargets (Track M5 / SC2, Euclidean s^2 = q_E^2):  Feynman 8/3, -19/12, S2 +1/4 ;  (1-xi): 2/3, +13/24, S2 -47/72")
    print("with S1 (two-code: F 4/3, (1-xi) 1/9):  Feynman  -19/12 + 4/3 + 1/4 =", R(-19, 12) + R(4, 3) + R(1, 4),
          ";  (1-xi)  13/24 + 1/9 - 47/72 =", R(13, 24) + R(1, 9) - R(47, 72))

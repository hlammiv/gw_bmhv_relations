"""
J13e engine: Dirac strings in BMHV (HV) or NDR by EXPLICIT bar/hat splitting, FORM traces, bar moments, Forcer.

Different method from calc/trackJ13b/engine.py (which writes gamma5 = eps.gggg/24 into d-dimensional tracen traces
with number-labelled placeholders): here every d-dimensional object is split, g^nu = gbar^nu + ghat^nu,
lslash = lbar-slash + lhat-slash, Q has no hat part.  In BMHV gamma5 anticommutes with gbar and commutes with
ghat, so in every term the hats are moved to the right end of their line (sign (-1)^{# gbar passed}) and
   Tr_d[ Abar Hhat ] = Tr_4[Abar] Tr_n[Hhat] / 4        (Tr 1 = 4 in both factors),
Tr_4 by FORM trace4 (g5_, Euclidean: Tr[g5 a b c d] = 4 e_abcd, checked against explicit matrices), Tr_n by
FORM tracen with indices of dimension Dh = D - 4 = -2 ep.  Any number of gamma5 per line is allowed.
After the traces: lb_i.Q = l_i.Q = X_i, lb_i.lb_j = X_i X_j + tb_ij, lh_i.lh_j = T_ij - tb_ij, tb-moments from the
bar-moment table of calc/refM3b/barmom.py (shared component; Wishart/Wick-checked there), T_ij = l_i.l_j - X_i X_j.
NDR mode: chiral projectors are anticommuted to the right end of each open line in python (NDR rules), then the same
split traces are used only to take the 4-dimensional projection (the gamma5-odd part of every projection used here
vanishes identically or multiplies only O(eps) x pole terms, see the note).

Token language for one line (left to right = sbar ... d, or a closed trace):
   ('g', name, '4')   four-dimensional index (bar only)        ('g', name, 'D')  d-dim index, must occur twice
   ('s', {vec: c})    slash, vec in p1, p2 (loop, split) and Q (4-dim)
   ('PL', s), ('PR', s)  (1 -/+ s g5)/2 with s a FORM symbol string ('1', 'sA', '-sA')      ('g5',)
Scalar factor strings may use lb1(idx), lb2(idx), Q(idx) for four-dimensional indices and dot products of Forcer
line momenta (p3.p3 ...) in denominators.
Euclidean rules and phases are handled by the callers (diagrams.py).
"""
import os, re, sys, subprocess, json, hashlib, itertools
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "refM3b"))
import barmom  # noqa: E402  (shared with J13b; bar-moment table only)

FORM = os.path.expanduser("~/opt/form/bin/form")
FORCER = os.path.expanduser(os.environ.get("FORCERPATH", "~/opt/src/forcer"))
WORK = os.path.join(HERE, "fw")
os.makedirs(WORK, exist_ok=True)
HDR = [h for h in open(os.path.join(HERE, "form_hdr.txt")).read().split("\n") if h.strip()]
ep, eta, sA = sp.symbols("ep eta sA")
LOOPV = ("p1", "p2")


def _bm():
    return barmom.table(5, os.path.join(WORK, "bm5.txt"))


# ------------------------------------------------------------------ NDR: move projectors to the right end
def ndr_normal(line):
    """NDR: anticommute every chiral projector / gamma5 to the right end.  Returns (tokens without projectors,
    final projector as polynomial a + b g5 represented by (a, b) FORM strings)."""
    a, b = "1", "0"       # running right-end factor  a + b g5 (gamma5 commuted to the far right)
    out = []
    # process right to left: keep track of the number of gammas to the right of each projector
    toks = list(line)
    ngam_right = 0
    fac = [("1", "0")]
    res = []
    for t in reversed(toks):
        if t[0] in ("g", "s"):
            res.append(t)
            ngam_right += 1
        elif t[0] in ("PL", "PR", "g5"):
            if t[0] == "g5":
                c0, c1 = "0", "1"
            else:
                sg = -1 if t[0] == "PL" else 1
                c0, c1 = "1/2", "(%d)*(%s)/2" % (sg, t[1])
            if ngam_right % 2 == 1:
                c1 = "(-1)*(%s)" % c1
            fac.append((c0, c1))
        else:
            raise ValueError(t)
    res.reverse()
    # multiply the right-end factors (all now adjacent at the right end; they commute among themselves)
    A, B = sp.Integer(1), sp.Integer(0)
    for c0, c1 in fac:
        x0, x1 = sp.sympify(c0, locals={"sA": sA}), sp.sympify(c1, locals={"sA": sA})
        A, B = sp.expand(A * x0 + B * x1), sp.expand(A * x1 + B * x0)
    return res, (A, B)


# ------------------------------------------------------------------ split one term
def split_term(lines):
    """lines: list of token lists.  Returns list of (sign, [(bar tokens, hat tokens), ...]).
    bar tokens: ('g', idxname4) | ('s', {vec4: c}) | ('PL'/'PR'/'g5', s); hat tokens: ('g', idxnameh) | ('s', {hvec: c})."""
    Didx = {}
    for L in lines:
        for t in L:
            if t[0] == "g" and t[2] == "D":
                Didx[t[1]] = Didx.get(t[1], 0) + 1
    assert all(v == 2 for v in Didx.values()), Didx
    Dnames = sorted(Didx)
    slots = []           # (line, pos) of split slashes
    for li, L in enumerate(lines):
        for pi, t in enumerate(L):
            if t[0] == "s" and any(k in LOOPV for k in t[1]):
                slots.append((li, pi))
    out = []
    for dch in itertools.product((0, 1), repeat=len(Dnames)):
        dmap = dict(zip(Dnames, dch))
        for sch in itertools.product((0, 1), repeat=len(slots)):
            smap = dict(zip(slots, sch))
            sign = 1
            res = []
            ok = True
            for li, L in enumerate(lines):
                items = []   # (kind 'b'|'h'|'5', token)
                for pi, t in enumerate(L):
                    if t[0] == "g":
                        if t[2] == "4":
                            items.append(("b", ("g", t[1])))
                        else:
                            items.append(("h", ("g", t[1] + "h")) if dmap[t[1]] else ("b", ("g", t[1] + "b")))
                    elif t[0] == "s":
                        if (li, pi) in smap and smap[(li, pi)]:
                            items.append(("h", ("s", {("lh" + k[1:]): c for k, c in t[1].items() if k in LOOPV})))
                        else:
                            items.append(("b", ("s", {("lb" + k[1:] if k in LOOPV else k): c for k, c in t[1].items()})))
                    else:
                        items.append(("5", t))
                nh = sum(1 for k, _ in items if k == "h")
                if nh % 2:
                    ok = False
                    break
                # sign: each hat passes every later bar gamma
                for i, (ki, _) in enumerate(items):
                    if ki == "h":
                        sign *= (-1) ** sum(1 for kj, _ in items[i + 1:] if kj == "b")
                res.append(([t for k, t in items if k != "h"], [t for k, t in items if k == "h"]))
            if ok:
                out.append((sign, res))
    return out


def _slash(v, L):
    return "(" + "+".join("(%s)*g_(%d,%s)" % (c, L, k) for k, c in sorted(v.items())) + ")"


def _bar_form(toks, L):
    s = []
    for t in toks:
        if t[0] == "g":
            s.append("g_(%d,%s)" % (L, t[1]))
        elif t[0] == "s":
            s.append(_slash(t[1], L))
        elif t[0] == "g5":
            s.append("g5_(%d)" % L)
        elif t[0] in ("PL", "PR"):
            sg = "-" if t[0] == "PL" else "+"
            s.append("(1/2)*(gi_(%d)%s(%s)*g5_(%d))" % (L, sg, t[1], L))
        elif t[0] == "NDRP":   # right-end NDR factor a + b g5
            s.append("((%s)*gi_(%d)+(%s)*g5_(%d))" % (t[1], L, t[2], L))
        else:
            raise ValueError(t)
    return "*".join(s) if s else "gi_(%d)" % L


def _hat_form(toks, L):
    s = []
    for t in toks:
        if t[0] == "g":
            s.append("g_(%d,%s)" % (L, t[1]))
        else:
            s.append(_slash(t[1], L))
    return "*".join(s) if s else "gi_(%d)" % L


def build_expr(terms, scheme):
    """terms: list of (factor, [lines]).  Returns FORM expression string, sets of index names."""
    pieces = []
    i4, ih = set(), set()
    for fac, lines in terms:
        if scheme == "NDR":
            nl = []
            for L in lines:
                if L and L[0] == ("CLOSED",):
                    raise ValueError("closed gamma5 loops are not evaluated in NDR")
                proj = []
                # the projector (marked by a leading ('PROJ', k) token) keeps its P_R; amplitude part normalized
                if L and L[0][0] == "PROJ":
                    k = L[0][1]
                    proj, amp = list(L[1:1 + k]), list(L[1 + k:])
                else:
                    amp = list(L)
                rest, (A, B) = ndr_normal(amp)
                if os.environ.get("J13E_G5FLIP") == "1":
                    # gamma5 -> -gamma5 everywhere (projector P_R -> P_L, right-end b -> -b): the gamma5-even part of
                    # every trace is unchanged, the gamma5-odd (one-gamma5, Levi-Civita) part flips sign.
                    # Used by check_g5odd.py to show that the odd part (BJLW U_sigma-type readings) drops out.
                    proj = [("PL", t[1]) if t[0] == "PR" else (("PR", t[1]) if t[0] == "PL" else t) for t in proj]
                    B = -B
                nl.append(proj + rest + [("NDRP", str(A), str(B))])
            lines2 = nl
        else:
            lines2 = []
            for L in lines:
                if L and L[0][0] == "PROJ":
                    L = L[1:]
                if L and L[0] == ("CLOSED",):
                    L = L[1:]
                lines2.append(L)
        for sign, res in split_term(lines2):
            s = ["(%d)*(%s)" % (sign, fac)]
            for li, (bt, ht) in enumerate(res):
                s.append(_bar_form(bt, li + 1))
                s.append(_hat_form(ht, li + 11))
                s.append("(1/4)")
                for t in bt:
                    if t[0] == "g":
                        i4.add(t[1])
                for t in ht:
                    if t[0] == "g":
                        ih.add(t[1])
            pieces.append("*".join(s))
    return pieces, i4, ih


def program(pieces, i4, ih, nlines, dens, vxs, depth, tag, extra_i4=()):
    i4 = sorted(set(i4) | set(extra_i4) | {"al", "rh", "ka"})
    o = list(HDR) + ["#include- forcer.h"]
    o += ["S D,Dh,eta,sA,VXD,X1,X2,X3,L11,L12,L13,L22,L23,L33,tb11,tb12,tb13,tb22,tb23,tb33,T11,T12,T13,T22,T23,T33;",
          "Dimension D;", "V lb1,lb2,lb3,lh1,lh2,lh3;",
          "I %s;" % ",".join(x + "=4" for x in i4)]
    if ih:
        o += ["I %s;" % ",".join(x + "=Dh" for x in sorted(ih))]
    o += [_bm(), "L F = (" + "\n +".join(pieces) + ")*VXD;", ".sort"]
    for li in range(nlines):
        o += ["tracen,%d;" % (li + 11), "trace4,%d;" % (li + 1), ".sort"]
    o += ["contract;", ".sort",
          "id lb1.Q = p1.Q;", "id lb2.Q = p2.Q;", "id Q.Q = 1;", "id Dh = D - 4;", ".sort",
          "PolyRatFun rat;", "id D = rat(4-2*ep,1);",
          "id lh1.lh1 = T11 - tb11;", "id lh1.lh2 = T12 - tb12;", "id lh2.lh2 = T22 - tb22;",
          "id lb1.lb1 = X1*X1 + tb11;", "id lb1.lb2 = X1*X2 + tb12;", "id lb2.lb2 = X2*X2 + tb22;",
          "id p1.Q = X1;", "id p2.Q = X2;", ".sort",
          "multiply tb11*tb12*tb13*tb22*tb23*tb33;",
          "id tb11^n1?*tb12^n2?*tb13^n3?*tb22^n4?*tb23^n5?*tb33^n6? = BM(n1-1,n2-1,n3-1,n4-1,n5-1,n6-1);",
          ".sort",
          "id T11 = L11 - X1*X1;", "id T12 = L12 - X1*X2;", "id T22 = L22 - X2*X2;",
          "id T13 = 0;", "id T23 = 0;", "id T33 = 0;",
          "id L11 = p1.p1;", "id L12 = p1.p2;", "id L22 = p2.p2;", "id X1 = p1.Q;", "id X2 = p2.Q;",
          "id Q.Q = 1;",
          "id VXD = %s;" % "*".join(["1/%s.%s^%d" % (p, p, k) for p, k in dens.items()] + vxs), ".sort",
          "PolyRatFun;", "#call Forcer(msbarexpand=%d,keepzeta2)" % depth, "id Q.Q = 1;", "B ep,eta,sA;", ".sort",
          '#write <%s.res> "(%%E)", F' % tag, ".end"]
    return "\n".join(o)


def parse(txt):
    txt = txt.replace("\n", "").replace(" ", "").replace("Q.Q", "1").replace("^", "**")
    loc = {"ep": ep, "eta": eta, "sA": sA, "z2": sp.pi ** 2 / 6, "z3": sp.zeta(3), "z4": sp.pi ** 4 / 90,
           "z5": sp.zeta(5), "i_": sp.I}
    return sp.sympify(txt, locals=loc)


def run(terms, dens, vxs, scheme, depth, tag):
    pieces, i4, ih = build_expr(terms, scheme)
    nlines = max(len(l) for _, l in terms)
    prog = program(pieces, i4, ih, nlines, dens, vxs, depth, tag)
    h = hashlib.md5(prog.encode()).hexdigest()[:10]
    cache = os.path.join(WORK, "%s_%s.json" % (tag, h))
    if os.path.exists(cache):
        return sp.sympify(json.load(open(cache))["r"], locals={"ep": ep, "eta": eta, "sA": sA})
    fn = os.path.join(WORK, tag + ".frm")
    open(fn, "w").write(prog)
    r = subprocess.run([FORM, "-q", "-p", FORCER, "-t", WORK, tag + ".frm"], cwd=WORK,
                       capture_output=True, text=True, stdin=subprocess.DEVNULL)
    resf = os.path.join(WORK, tag + ".res")
    if not os.path.exists(resf):
        raise RuntimeError("FORM failed %s:\n%s" % (tag, (r.stdout + r.stderr)[-3000:]))
    res = sp.expand(parse(open(resf).read()))
    os.remove(resf)
    json.dump({"r": str(res)}, open(cache, "w"))
    return res

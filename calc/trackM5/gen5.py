"""
Track M5: the gamma5-odd three-photon function Gamma^{mu1 nu mu3}(p, q, -p-q) at q != 0, BMHV,
abelian right-handed loop, in the small-q expansion by regions.

Object.  P(p,q) = eps_{mu1 mu3 p q} q_nu Gamma^{mu1 nu mu3}(p, q, -p-q)   (q at leg 2).
Because q.Gamma has the single pseudotensor eps^{mu1 mu3 p1 p3} times a scalar F(p1^2, p3^2, q^2),
P = 2 F G with G = p^2 q^2 - (p.q)^2.  We normalize Ktil = N1 * P / G with N1 fixed ONCE by the
one-loop hard term at q^0 (Ktil = 4/3, Track M's k_1).  A local breaking means Ktil(q) = const.

Conventions.  Minkowski, p^2 = -1 (p_E^2 = 1), q general (symbols pq = p.q, qq = q.q,
qt2 = q_perp^2 = qq + pq^2 for p^2 = -1; G = -qt2).  All numerators of a right-handed BMHV loop
are four-dimensional (P_R k-slash P_L = kbar-slash P_L), so the trace is Tr4[string g5]; the external
p, q are four-dimensional.  Propagators: fermion i kbar-slash / k^2 (Minkowski denominators kept
explicitly as symbols iD = 1/k^2_M and converted at the end, k^2_M = -k_E^2); photon
-i[g - (1-xi) r r/r^2]/r^2, i.e. part F = gbar^al x gbar_al * iD_r and part G = -rbar x rbar * iD_r^2,
total F + (1-xi) G.  Relative factor two-loop/one-loop = +a (derived: (ie)^2 i^2 (-i) i / 16pi^2).
Kinetic insertion of unit coefficient (c psibar i dslash-bar P_R psi): vertex i kbar-slash and one
extra propagator: factor (-1) * kbar-slash * iD.

Regions (q -> 0 at fixed Euclidean p; see regions.py for the enumeration):
  H : all lines hard, Taylor expansion in q (symbol x, truncated at x^NX); Forcer with Q = p.
  S1: the fermion lines adjacent to the q vertex soft (momenta k, k+q), the rest hard at zero soft
      momentum; factorized: one-loop soft (external q) x hard (L-1 loops, external p).
  S2: (L = 2, E1 and E3 adjacent) the line E1-E3 hard (tree, momentum p), everything else soft:
      two-loop propagator-type integral in q (Forcer with Q = q), p in the numerator.
Averages (exact, used before integration):
  * external 4-vector against the other reference: q_perp (H) or p_perp (S2) over the 3-dim bar space
    orthogonal to the reference vector (O(3) invariance of the integrated tensor);
  * hat moments of the loop momenta over O(d-1) orthogonal to the reference vector (trackM3/hatmom.py);
  * S1: hard loop l over O(d-1) orthogonal to p, then soft k over O(d-1) orthogonal to q,
    E[(l.w1)...(l.w_n) (lhat^2)^m] = (l_perp^2)^{n/2+m} prod_{j<m}(d-4+2j) Wpair / prod_{j<n/2+m}(d-1+2j)
    for four-dimensional w's (hat slots cannot pair with bar w's).
"""
import itertools
import json
import os
import re
import subprocess
import sys
from math import comb, factorial
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, "..", "trackM3"))
import hatmom  # noqa: E402

FORM = os.path.expanduser("~/opt/form/bin/form")
FORCER = os.path.expanduser("~/opt/src/forcer")
WORK = os.path.join(HERE, "fw")
RES = os.path.join(HERE, "results")
os.makedirs(WORK, exist_ok=True)
os.makedirs(RES, exist_ok=True)
HDR = open(os.path.join(HERE, "form_hdr.txt")).read().strip()

ep = sp.Symbol('ep')
INJ = {"E1": {"p": 1}, "E2": {"q": 1}, "E3": {"p": -1, "q": -1}, "Pa": {"l2": 1}, "Pb": {"l2": -1},
       "K": {}}


# ----------------------------------------------------------------------------- diagrams
def orderings(L):
    if L == 1:
        return [["E1", "E2", "E3"], ["E1", "E3", "E2"]]
    out = []
    for perm in itertools.permutations(["E2", "E3", "Pa", "Pb"]):
        p = list(perm)
        if p.index("Pa") > p.index("Pb"):
            continue
        out.append(["E1"] + p)
    return out


def kin_orderings():
    """triangles with one kinetic insertion: (ordering, line) -> sequence with K after vertex j."""
    out = []
    for o in orderings(1):
        for j in range(1, 4):
            out.append(o[:j] + ["K"] + o[j:])
    return out


def add(a, b, s=1):
    c = dict(a)
    for k, v in b.items():
        c[k] = c.get(k, 0) + s*v
    return {k: v for k, v in c.items() if v != 0}


def scale(a, s):
    return {k: s*v for k, v in a.items() if s*v != 0}


def line_moms(seq):
    """m[i] for S_i (i = 1..n); trace string V1 S1 V2 S2 ... Vn Sn; m[n] = l1, m[i-1] = m[i] + inj(V_i)."""
    n = len(seq)
    m = {n: {"l1": 1}}
    for i in range(n, 1, -1):
        m[i - 1] = add(m[i], INJ[seq[i - 1]])
    assert add(m[1], INJ[seq[0]]) == m[n]
    return m


def subst(mom, rules):
    """rules: {old symbol: dict over new symbols}; symbols not in rules are kept."""
    out = {}
    for k, v in mom.items():
        if k in rules:
            out = add(out, scale(rules[k], v))
        else:
            out = add(out, {k: v})
    return out


def drop(mom, syms):
    return {k: v for k, v in mom.items() if k not in syms}


def fvec(mom, bars):
    """FORM linear combination string of bar vectors; bars maps symbol -> FORM vector name."""
    if not mom:
        return "0"
    return "(" + "+".join("(%s)*%s" % (v, bars[k]) for k, v in mom.items()) + ")"


def fslash(mom, bars):
    if not mom:
        raise ValueError("zero momentum numerator")
    return "(" + "+".join("(%s)*g_(1,%s)" % (v, bars[k]) for k, v in mom.items()) + ")"


# ----------------------------------------------------------------------------- tables
def _rat(c):
    c = sp.factor(sp.sympify(c))
    num, den = sp.fraction(sp.together(c))
    return "rat(%s,%s)" % (str(sp.expand(num)).replace("**", "^"), str(sp.expand(den)).replace("**", "^"))


def hm_table(name, maxdeg, nvec, tnames):
    """hat moments over O(d-1) orthogonal to the reference vector (rank d-4 hat space).
    nvec = 1: HM(n11); nvec = 2: HM(n11,n12,n22).  T symbols tnames[(a,b)]."""
    cf = os.path.join(WORK, "%s_%d_%d.txt" % (name, maxdeg, nvec))
    if os.path.exists(cf):
        return open(cf).read()
    pairs = [(1, 1)] if nvec == 1 else [(1, 1), (1, 2), (2, 2)]
    lines = ["CTable,sparse,%s(%d);" % (name, len(pairs))]
    for deg in range(maxdeg + 1):
        for ex in itertools.product(range(deg + 1), repeat=len(pairs)):
            if sum(ex) != deg:
                continue
            mon = []
            for nm, e_ in zip(pairs, ex):
                mon += [nm]*e_
            mom = hatmom.moment(mon) if mon else {(): sp.Integer(1)}
            terms = []
            for tk, c in mom.items():
                cc = sp.sympify(c).subs(hatmom.Nsym, 3 - 2*ep)
                tm = "*".join(tnames[t] for t in tk) if tk else "1"
                terms.append("%s*%s" % (_rat(cc), tm))
            lines.append("Fill %s(%s) = %s;" % (name, ",".join(map(str, ex)), "+".join(terms) or "0"))
    txt = "\n".join(lines)
    open(cf, "w").write(txt)
    return txt


def dfact(n):
    """(n-1)!! for even n >= 0 (number of pairings of n objects)."""
    r = 1
    for k in range(n - 1, 0, -2):
        r *= k
    return r


def pair_table(name, maxdeg, nvec, ndim, scal, wnames):
    """E[(u1.v)^a (u2.v)^b] for v isotropic in an ndim-dimensional space (|v|^2 = scal), u's fixed:
    scal^n / prod_{j<n}(ndim+2j) * sum over pairings, wnames[(i,j)] = u_i.u_j (perp)."""
    lines = ["CTable,sparse,%s(%d);" % (name, nvec)]
    for deg in range(maxdeg + 1):
        for ex in itertools.product(range(deg + 1), repeat=nvec):
            if sum(ex) != deg:
                continue
            if deg % 2:
                lines.append("Fill %s(%s) = 0;" % (name, ",".join(map(str, ex))))
                continue
            n = deg//2
            pref = sp.Integer(1)
            for j in range(n):
                pref /= (ndim + 2*j)
            terms = []
            if nvec == 1:
                terms.append("%s*%s^%d" % (_rat(pref*dfact(ex[0])), wnames[(1, 1)], ex[0]//2))
            else:
                a, b = ex
                for k in range(min(a, b) + 1):
                    if (a - k) % 2 or (b - k) % 2:
                        continue
                    cnt = comb(a, k)*comb(b, k)*factorial(k)*dfact(a - k)*dfact(b - k)
                    terms.append("%s*%s^%d*%s^%d*%s^%d" % (_rat(pref*cnt), wnames[(1, 1)], (a - k)//2,
                                                           wnames[(2, 2)], (b - k)//2, wnames[(1, 2)], k))
            lines.append("Fill %s(%s) = %s^%d*(%s);" % (name, ",".join(map(str, ex)), scal, n,
                                                       "+".join(terms)))
    return "\n".join(lines)


def avh_table(maxa, maxb, maxm):
    """S1 hard average over O(d-1) orthogonal to p: E[Xk^a Xq^b hll^m]."""
    N = 3 - 2*ep
    r = -2*ep
    lines = ["CTable,sparse,AVH(3);"]
    for a in range(maxa + 1):
        for b in range(maxb + 1):
            for m in range(maxm + 1):
                if (a + b) % 2:
                    lines.append("Fill AVH(%d,%d,%d) = 0;" % (a, b, m))
                    continue
                n = (a + b)//2 + m
                pref = sp.Integer(1)
                for j in range(m):
                    pref *= (r + 2*j)
                for j in range(n):
                    pref /= (N + 2*j)
                terms = []
                for k in range(min(a, b) + 1):
                    if (a - k) % 2 or (b - k) % 2:
                        continue
                    cnt = comb(a, k)*comb(b, k)*factorial(k)*dfact(a - k)*dfact(b - k)
                    terms.append("%d*wkk^%d*wqq^%d*wkq^%d" % (cnt, (a - k)//2, (b - k)//2, k))
                lines.append("Fill AVH(%d,%d,%d) = %s*lt2^%d*(%s);" % (a, b, m, _rat(pref), n, "+".join(terms)))
    return "\n".join(lines)


def avs_table(maxa, maxm):
    """soft average over O(d-1) orthogonal to q: E[Y^a hkk^m], Y = k_perp.p_perp."""
    N = 3 - 2*ep
    r = -2*ep
    lines = ["CTable,sparse,AVS(2);"]
    for a in range(maxa + 1):
        for m in range(maxm + 1):
            if a % 2:
                lines.append("Fill AVS(%d,%d) = 0;" % (a, m))
                continue
            n = a//2 + m
            pref = sp.Integer(dfact(a))
            for j in range(m):
                pref *= (r + 2*j)
            for j in range(n):
                pref /= (N + 2*j)
            lines.append("Fill AVS(%d,%d) = %s*kt2^%d*ptq^%d;" % (a, m, _rat(pref), n, a//2))
    return "\n".join(lines)


# ----------------------------------------------------------------------------- trace string
def string(seq, m, part, bars, photon, Kfac=True, linenum=None):
    """FORM product V1 S1 ... Vn Sn.  m[i]: numerator momentum (dict) of S_i; linenum overrides the
    numerator string of S_i.  photon: dict momentum of the photon (for the G part)."""
    fac = []
    KDEFS.clear()
    for i in range(1, len(seq) + 1):
        V = seq[i - 1]
        if V == "E1":
            fac.append("g_(1,mu1)")
        elif V == "E3":
            fac.append("g_(1,mu3)")
        elif V == "E2":
            fac.append("g_(1,qe)")
        elif V in ("Pa", "Pb"):
            fac.append("g_(1,al)" if part == "F" else fslash(photon, bars))
        elif V == "K":
            fac.append("(-1)*" + (linenum[i] if linenum else fslash(m[i], bars)))
        fac.append(linenum[i] if linenum else fslash(m[i], bars))
    if KRE:
        assert "K" not in seq
        return kstring(seq, fac)
    return "*".join(fac)


# ----------------------------------------------------------------------------- Kreimer mode
KRE = False   # anticommuting gamma5 with Kreimer's final reading prescription (Chen's D-dim eps)


def kslots(seq):
    """Kreimer/Chen slots: {reading leg: {slot: weight}}.  Elements: 2(i-1) = V_i, 2(i-1)+1 = S_i;
    slot s = gamma5 placed before element s.  Unscreened: symmetric at the reading vertex (slots e, e+1,
    weight 1/2 each).  Screened (photon vertices on both sides: one-loop vertex correction around the
    reading vertex): gamma5 moved out of it, directly after the following photon vertex or directly
    before the preceding one (weight 1/2 each)."""
    n = len(seq)
    out = {}
    for r in ("E1", "E2", "E3"):
        i = seq.index(r) + 1
        nxt = seq[i % n]
        prv = seq[(i - 2) % n]
        if {nxt, prv} == {"Pa", "Pb"}:
            sl = {(2*i + 1) % (2*n): sp.Rational(1, 2), (2*(i - 2)) % (2*n): sp.Rational(1, 2)}
        else:
            e = 2*(i - 1)
            sl = {e: sp.Rational(1, 2), (e + 1) % (2*n): sp.Rational(1, 2)}
        out[r] = sl
    return out


G5 = "(-i_/24)*e_(a1,a2,a3,a4)*g_(1,a1,a2,a3,a4)"


KDEFS = {}


def _elem(f):
    """element string -> (FORM object for e_/g_, vector definition or None)."""
    m = re.fullmatch(r"g_\(1,(\w+)\)", f)
    if m:
        return m.group(1), None
    m = re.fullmatch(r"\(\((-?\d+)\)\*g_\(1,(\w+)\)\)", f)
    if m and m.group(1) == "1":
        return m.group(2), None
    body = f
    comb = re.sub(r"g_\(1,(\w+)\)", r"\1", body)
    if comb not in KDEFS:
        KDEFS[comb] = "WW%d" % (len(KDEFS) + 1)
    return KDEFS[comb], comb


def kstring(seq, fac):
    """sum over the needed slots of SLs*(1/2)(-1)^s*Tr[A g5hat B], A = fac[:s], B = fac[s:], with
    g5hat = -(i/4!) e_(a1..a4) g_(a1..a4) (Chen's D-dim eps).  Evaluated by the exact d-dimensional
    identity Tr[g^[a1 a2 a3 a4] Y] = sum over 4-subsets of Y (antisymmetrization kills every pairing
    among the a's), i.e. Tr(g5hat Y) = -i sum_{i<j<k<l} (-1)^(i+j+k+l) e_(y_i,y_j,y_k,y_l) Tr_d(rest),
    up to one global constant (fixed by the one-loop calibration)."""
    need = sorted(set(s_ for d in kslots(seq).values() for s_ in d))
    els = [_elem(f)[0] for f in fac]
    terms = []
    for s_ in need:
        Y = els[s_:] + els[:s_]
        sub = []
        for c4 in itertools.combinations(range(len(Y)), 4):
            sg = (-1)**(sum(c4) + 4)
            rest = [Y[k] for k in range(len(Y)) if k not in c4]
            sub.append("(%d)*e_(%s)*g_(1,%s)" % (sg, ",".join(Y[k] for k in c4), ",".join(rest)))
        terms.append("SL%d*(%s)*(-i_)*(%s)" % (s_, "1/2" if s_ % 2 == 0 else "-1/2", "+".join(sub)))
    return "(" + "+".join(terms) + ")"


def kmode(prog):
    """turn a BMHV program into the Kreimer (anticommuting, D-dim) one."""
    prog = prog.replace("I mu1=4,mu3=4,al=4;",
                        "S D,%s;\nDimension D;\nI mu1,mu3,al,a1,a2,a3,a4;" % ",".join("SL%d" % k for k in range(12)))
    assert "*g5_(1)*" in prog
    prog = prog.replace("*g5_(1)*", "*")
    prog = prog.replace("trace4,1;\ncontract;", "tracen,1;\ncontract;\nid D = rat(4-2*ep,1);")
    prog = re.sub(r"(M\d\d) ?- ?h\d\d", r"\1", prog)
    prog = prog.replace("Mll-hll", "Mll").replace("Mkk-hkk", "Mkk")
    prog = prog.replace("B ep,", "B SL0,SL1,SL2,SL3,SL4,SL5,SL6,SL7,SL8,SL9,SL10,SL11,ep,")
    prog = prog.replace("B JH,JS,", "B SL0,SL1,SL2,SL3,SL4,SL5,SL6,SL7,SL8,SL9,SL10,SL11,JH,JS,")
    head, rest = prog.split("L P =", 1)
    lline, tail = rest.split("\n", 1)
    if KDEFS:
        ids = ["id %s = %s;" % (nm, comb) for comb, nm in KDEFS.items()]
        head = head + "V %s;\n" % ",".join(KDEFS.values())
        tail = tail.replace("contract;\n", "contract;\n" + "\n".join(ids) + "\n", 1)
    return head + "L P =" + lline + "\n" + tail


def run_form(tag, prog, names):
    fn = os.path.join(WORK, tag + ".frm")
    open(fn, "w").write(prog)
    for nm in names:
        f = os.path.join(WORK, "%s_%s.res" % (tag, nm))
        if os.path.exists(f):
            os.remove(f)
    r = subprocess.run(["nice", "-n", "19", FORM, "-q", "-p", FORCER, "-t", WORK, "-w1", tag + ".frm"],
                       cwd=WORK, capture_output=True, text=True, stdin=subprocess.DEVNULL)
    out = {}
    for nm in names:
        f = os.path.join(WORK, "%s_%s.res" % (tag, nm))
        if not os.path.exists(f):
            raise RuntimeError("FORM failed %s:\n%s" % (tag, (r.stdout + r.stderr)[-4000:]))
        txt = open(f).read().replace("\n", "").replace(" ", "")
        rhs = txt.split("=", 1)[1].rstrip(";")
        if re.search(r"(HM|QAV|PAV|AVH|AVS)\(", rhs):
            raise RuntimeError("unresolved table entry in %s" % tag)
        out[nm] = rhs
    return out


LOC = {"ep": ep, "z2": sp.pi**2/6, "z3": sp.zeta(3), "z4": sp.pi**4/90, "z5": sp.zeta(5)}
for _s in ("x", "pq", "qq", "qt2", "lam"):
    LOC[_s] = sp.Symbol(_s)


def parse(rhs, extra=()):
    loc = dict(LOC)
    for s in extra:
        loc[s] = sp.Function(s) if s in ("JH", "JS") else sp.Symbol(s)
    rhs = rhs.replace("^", "**")
    # rat(a,b) -> ((a)/(b))
    rhs = rhs.replace("rat(", "RAT(")
    loc["RAT"] = lambda a, b: a/b
    return sp.sympify(rhs, locals=loc)


# ----------------------------------------------------------------------------- region H
def prog_hard(seq, part, tag, NX, depth):
    L = 2 if "Pa" in seq else 1
    n = len(seq)
    m = line_moms(seq)
    base = {i: drop(m[i], ["q"]) for i in m}
    cq = {i: m[i].get("q", 0) for i in m}
    # Forcer labels: S_{i-1}, S_i merge across zero-momentum vertices (E2, K) at q = 0
    lab, pw, names = {}, {}, []
    for i in range(1, n + 1):
        if seq[i - 1] in ("E2", "K") and i >= 2:
            lab[i] = lab[i - 1]
            continue
        nm = "p%d" % (len(names) + 1)
        names.append(nm)
        lab[i] = nm
    assert seq[0] == "E1"
    if seq[n - 1] in ("E2", "K"):
        # S_n merges with S_{n-1}; relabel S_n's group
        pass
    for i in range(1, n + 1):
        assert base[i] == base[[j for j in range(1, n + 1) if lab[j] == lab[i]][0]]
    ph = None
    if L == 2:
        ph = "p%d" % (len(names) + 1)
        names.append(ph)
    vecof = {"l1": lab[n], "l2": ph}
    # vertices for Forcer (skip zero-momentum ones)
    vxs = []
    for i in range(1, n + 1):
        V = seq[i - 1]
        if V in ("E2", "K"):
            continue
        prev = lab[i - 1] if i >= 2 else lab[n]
        inj = {"E1": "Q", "E3": "-Q", "Pa": ph, "Pb": "-" + str(ph)}[V]
        vxs.append("vx(%s,-%s,%s)" % (lab[i], prev, inj))
    bars = {"l1": "lb1", "l2": "lb2", "p": "pe", "q": "qe"}
    # numerators: base bar + c x q
    lnum = {}
    for i in range(1, n + 1):
        mm = dict(base[i])
        s = fslash(mm, bars)
        if cq[i]:
            s = "(%s+(%d)*x*g_(1,qe))" % (s, cq[i])
        lnum[i] = s
    st = string(seq, m, part, bars, {"l2": 1}, linenum=lnum)

    def msq(mm):
        """Minkowski square of a base momentum (dict over l1,l2,p) in M symbols, p^2 = -1."""
        terms = []
        ks = list(mm.items())
        for a in range(len(ks)):
            for b in range(a, len(ks)):
                (ka, va), (kb, vb) = ks[a], ks[b]
                f = va*vb*(1 if a == b else 2)
                terms.append("(%d)*%s" % (f, msym(ka, kb)))
        return "+".join(terms)

    def mdotq(mm):
        return "+".join("(%d)*%s" % (v, {"l1": "M1q", "l2": "M2q", "p": "pq"}[k]) for k, v in mm.items())
    den = []
    for i in range(1, n + 1):
        d = "iD%d" % i
        if cq[i]:
            c = cq[i]
            series = "+".join("(-%s*(2*(%d)*x*(%s)+x^2*(qt2-pq^2)))^%d" % (d, c, mdotq(base[i]), k)
                              for k in range(NX + 1))
            den.append("%s*(%s)" % (d, series))
        else:
            den.append(d)
    if L == 2:
        den.append("iDr" if part == "F" else "(-1)*iDr^2")
    out = [HDR, "#include- forcer.h",
           "V lb1,lb2,pe,qe;",
           "S x(:%d),M11,M12,M22,M1p,M2p,M1q,M2q,h11,h12,h22,T11,T12,T22,R1,R2,pq,qt2,W11,W12,W22;" % NX,
           "S %s,iDr;" % ",".join("iD%d" % i for i in range(1, n + 1)),
           "I mu1=4,mu3=4,al=4;",
           "PolyRatFun rat;",
           pair_table("QAV", 4 + NX, L, (3 - 2*ep) if KRE else 3, "qt2", {(1, 1): "W11", (1, 2): "W12", (2, 2): "W22"}),
           hm_table("HM", 6 if L == 2 else 5, L, {(1, 1): "T11", (1, 2): "T12", (2, 2): "T22"}),
           "S DENS;",
           "L P = %s*g5_(1)*e_(mu1,mu3,pe,qe)*DENS;" % st,
           "trace4,1;", "contract;", ".sort"]
    for i in (1, 2)[:L]:
        for j in range(i, L + 1):
            out.append("id lb%d.lb%d = M%d%d - h%d%d;" % (i, j, i, j, i, j))
        out.append("id lb%d.pe = M%dp;" % (i, i))
        out.append("id lb%d.qe = M%dq;" % (i, i))
    out += ["id pe.pe = -1;", "id qe.qe = qt2-pq^2;", "id pe.qe = pq;", ".sort",
            "id DENS = %s;" % "*".join(den), ".sort"]
    # q-perp average over the 3-dim bar space orthogonal to p
    for i in (1, 2)[:L]:
        out.append("id M%dq = -pq*M%dp + R%d;" % (i, i, i))
    out.append(".sort")
    if L == 2:
        out += ["multiply R1*R2;", "id R1^n1?*R2^n2? = QAV(n1-1,n2-1);",
                "id W11 = M11-h11+M1p^2;", "id W12 = M12-h12+M1p*M2p;", "id W22 = M22-h22+M2p^2;", ".sort",
                "multiply h11*h12*h22;", "id h11^n1?*h12^n2?*h22^n3? = HM(n1-1,n2-1,n3-1);",
                "id T11 = M11+M1p^2;", "id T12 = M12+M1p*M2p;", "id T22 = M22+M2p^2;", ".sort"]
    else:
        out += ["multiply R1;", "id R1^n1? = QAV(n1-1);", "id W11 = M11-h11+M1p^2;", ".sort",
                "multiply h11;", "id h11^n1? = HM(n1-1);", "id T11 = M11+M1p^2;", ".sort"]
    # to Forcer (Euclidean): M -> -E-dot, iD -> -1/E-square
    v1, v2 = vecof["l1"], vecof["l2"]
    out.append("id M11 = -%s.%s;" % (v1, v1))
    out.append("id M1p = -%s.Q;" % v1)
    if L == 2:
        out.append("id M12 = -%s.%s;" % (v1, v2))
        out.append("id M22 = -%s.%s;" % (v2, v2))
        out.append("id M2p = -%s.Q;" % v2)
        out.append("id iDr = -1/%s.%s;" % (ph, ph))
    for i in range(1, n + 1):
        out.append("id iD%d = -1/%s.%s;" % (i, lab[i], lab[i]))
    out.append("multiply %s;" % "*".join(vxs))
    out += [".sort", "PolyRatFun;", "#call Forcer(msbarexpand=%d,keepzeta2)" % depth,
            "B ep,x,pq,qt2;", ".sort",
            '#write <%s_P.res> "P = (%%E);", P' % tag, ".end"]
    return kmode("\n".join(out)) if KRE else "\n".join(out)


def msym(a, b):
    key = tuple(sorted([a, b], key=lambda s: {"l1": 0, "l2": 1, "p": 2}[s]))
    return {("l1", "l1"): "M11", ("l1", "l2"): "M12", ("l2", "l2"): "M22", ("l1", "p"): "M1p",
            ("l2", "p"): "M2p", ("p", "p"): "(-1)"}[key]


# ----------------------------------------------------------------------------- region S1
def route_S1(seq):
    """soft: lines adjacent to E2 (through K insertions).  Returns dict with momenta in new variables
    k (soft), l (hard, canonical: hard denominators l^2, (l+p)^2), p, q; or None if not a region."""
    n = len(seq)
    m = line_moms(seq)
    i2 = seq.index("E2") + 1
    cyc = lambda j: (j - 1) % n + 1
    soft = {i2}
    j = i2
    while seq[cyc(j + 1) - 1] == "K":
        j = cyc(j + 1)
        soft.add(j)
    j = cyc(i2 - 1)
    soft.add(j)
    while seq[j - 1] == "K":
        j = cyc(j - 1)
        soft.add(j)
    L = 2 if "Pa" in seq else 1
    photon = {"l2": 1}
    mk = m[i2]
    # solve m[i2] = k for l1 or l2
    rules = None
    for lv in ("l1", "l2"):
        c = mk.get(lv, 0)
        if abs(c) == 1:
            rest = {kk: v for kk, v in mk.items() if kk != lv}
            rules = {lv: scale(add({"k": 1}, rest, -1), c)}  # lv = c*(k - rest)
            other = "l2" if lv == "l1" else "l1"
            break
    assert rules is not None
    mm = {i: subst(m[i], rules) for i in m}
    ph = subst(photon, rules)
    for i in soft:
        assert set(mm[i]) <= {"k", "q"}, (seq, i, mm[i])
    hard_lines = [i for i in range(1, n + 1) if i not in soft]
    hard = {i: drop(mm[i], ["k", "q"]) for i in hard_lines}
    if L == 2:
        hard["r"] = drop(ph, ["k", "q"])
    for kk, v in hard.items():
        if not v:
            return None
    if L == 1:
        lv_rules = {}
        hard2 = hard
    else:
        loops = [v for v in hard.values() if v.get(other, 0)]
        if not loops:
            return None
        b0, g0 = loops[0][other], loops[0].get("p", 0)
        # l' = b0*other + g0*p  ->  other = b0*(l' - g0 p)
        lv1 = {other: {"lp": b0, "p": -b0*g0}}
        h1 = {kk: subst(v, lv1) for kk, v in hard.items()}
        offs = set()
        for v in h1.values():
            if v.get("lp", 0):
                s = v["lp"]
                offs.add(v.get("p", 0)*s)
        offs.discard(0)
        if not offs:
            return None
        assert len(offs) == 1 and abs(list(offs)[0]) == 1, (seq, offs)
        flip = list(offs)[0] == -1
        lv2 = {"lp": {"l": -1 if flip else 1}}
        hard2 = {kk: subst(v, lv2) for kk, v in h1.items()}
        lv_rules = {other: subst(lv1[other], lv2)}
    soft_m = {i: mm[i] for i in soft}
    return {"seq": seq, "soft": soft, "softm": soft_m, "hard": hard2, "n": n}


def prog_S1(seq, part, tag):
    R = route_S1(seq)
    if R is None:
        return None
    n = len(seq)
    L = 2 if "Pa" in seq else 1
    bars = {"k": "kb", "l": "lb", "p": "pe", "q": "qe"}
    num = {}
    for i in range(1, n + 1):
        num[i] = R["softm"][i] if i in R["soft"] else R["hard"][i]
    photon = R["hard"].get("r")
    st = string(seq, num, part, bars, photon)
    den = []

    def hden(v):
        b, g = v.get("l", 0), v.get("p", 0)
        if b == 0:
            return "(%s)" % sp.Rational(-1, g*g)
        assert abs(b) == 1
        o = g*b
        assert o in (0, 1), v
        return "iDh1" if o == 0 else "iDh2"
    for i in range(1, n + 1):
        if i in R["soft"]:
            v = R["softm"][i]
            assert v.get("k") == 1
            den.append("iDs1" if not v.get("q") else "iDs2")
            assert v.get("q", 0) in (0, 1)
        else:
            den.append(hden(R["hard"][i]))
    if L == 2:
        d = hden(photon)
        den.append(d if part == "F" else "(-1)*%s^2" % d)
    out = [HDR,
           "CF rat;", "S ep,n1,n2,n3;",
           "V kb,lb,pe,qe;",
           "S Mll,Mlp,hll,Xk,Xq,kk,kp,Mkq,Mkk,hkk,Y,pq,qq,lt2,wkk,wkq,wqq,kt2,ptq;",
           "S iDh1,iDh2,iDs1,iDs2;",
           "CF JH,JS;",
           "I mu1=4,mu3=4,al=4;",
           "PolyRatFun rat;",
           avh_table(6, 6, 4), avs_table(8, 6),
           "L P = %s*g5_(1)*e_(mu1,mu3,pe,qe)*%s;" % (st, "*".join(den)),
           "trace4,1;", "contract;", ".sort",
           "id lb.lb = Mll-hll;", "id lb.pe = Mlp;", "id lb.kb = -Mlp*kp + Xk;", "id lb.qe = -Mlp*pq + Xq;",
           "id kb.kb = kk;", "id kb.pe = kp;", "id kb.qe = Mkq;",
           "id pe.pe = -1;", "id qe.qe = qq;", "id pe.qe = pq;", ".sort",
           "multiply Xk*Xq*hll;", "id Xk^n1?*Xq^n2?*hll^n3? = AVH(n1-1,n2-1,n3-1);",
           "id lt2 = Mll+Mlp^2;", "id wkk = kk+kp^2;", "id wkq = Mkq+kp*pq;", "id wqq = qq+pq^2;", ".sort",
           "id Mll = iDh1^-1;", "id Mlp = (iDh2^-1-iDh1^-1+1)/2;", ".sort",
           "multiply iDh1*iDh2;", "id iDh1^n1?*iDh2^n2? = JH(n1-1,n2-1);",
           "id kk = Mkk-hkk;", "id kp = Mkq*pq/qq + Y;", ".sort",
           "multiply Y*hkk;", "id Y^n1?*hkk^n2? = AVS(n1-1,n2-1);",
           "id kt2 = Mkk-Mkq^2/qq;", "id ptq = -1-pq^2/qq;", ".sort",
           "id Mkk = iDs1^-1;", "id Mkq = (iDs2^-1-iDs1^-1-qq)/2;", ".sort",
           "multiply iDs1*iDs2;", "id iDs1^n1?*iDs2^n2? = JS(n1-1,n2-1);",
           "id JH(n1?,n2?) = 0;" if False else "id JH(n1?{<1},n2?) = 0;", "id JH(n1?,n2?{<1}) = 0;",
           "id JS(n1?{<1},n2?) = 0;", "id JS(n1?,n2?{<1}) = 0;",
           "B JH,JS,pq,qq;", ".sort",
           '#write <%s_P.res> "P = (%%E);", P' % tag, ".end"]
    if L == 1:
        # no hard loop: drop the hard-average block and the JH map
        drop_ = ("multiply Xk*Xq*hll;", "multiply iDh1*iDh2;", "id JH(n1?{<1},n2?) = 0;",
                 "id JH(n1?,n2?{<1}) = 0;")
        out = [x for x in out if x not in drop_ and not x.startswith("id iDh1^n1?")
               and not x.startswith("id Xk^n1?")]
    return kmode("\n".join(out)) if KRE else "\n".join(out)


def dotstr(a, b):
    """expanded FORM dot product of two linear combinations {vector: coeff}."""
    t = []
    for u, cu in a.items():
        for v, cv in b.items():
            if cu*cv:
                t.append("(%s)*%s.%s" % (cu*cv, u, v))
    return "+".join(t) or "0"


# ----------------------------------------------------------------------------- region S2
def route_S2(seq):
    n = len(seq)
    if "Pa" not in seq:
        return None
    m = line_moms(seq)
    if seq[n - 1] == "E3":
        h = n
    elif seq[1] == "E3":
        h = 1
    else:
        return None
    soft = [i for i in range(1, n + 1) if i != h]
    # shift l1 = l1' + s p so that all soft lines are p-free (photon = l2 is p-free)
    s = None
    for i in soft:
        a1, b = m[i].get("l1", 0), m[i].get("p", 0)
        if a1:
            si = sp.Rational(-b, a1)
            assert s is None or s == si
            s = si
        else:
            assert b == 0
    rules = {"l1": {"l1": 1, "p": s}}
    mm = {i: subst(m[i], rules) for i in m}
    for i in soft:
        assert "p" not in mm[i]
    hm = drop(mm[h], ["l1", "l2", "q"])
    assert hm in ({"p": 1}, {"p": -1}), hm
    return {"h": h, "soft": soft, "m": mm, "hm": hm}


def prog_S2(seq, part, tag):
    R = route_S2(seq)
    if R is None:
        return None
    n = len(seq)
    mm = R["m"]
    bars = {"l1": "kb1", "l2": "kb2", "p": "pe", "q": "qe"}
    num = {i: (mm[i] if i != R["h"] else R["hm"]) for i in range(1, n + 1)}
    st = string(seq, num, part, bars, {"l2": 1})
    labs = {}
    for i in R["soft"]:
        labs[i] = "p%d" % (len(labs) + 1)
    ph = "p%d" % (len(labs) + 1)
    # vector for k1 = l1': a soft line with momentum +-l1' + c q
    k1 = None
    for i in R["soft"]:
        v = mm[i]
        if abs(v.get("l1", 0)) == 1 and not v.get("l2"):
            sgn = v["l1"]
            c = v.get("q", 0)
            k1 = (labs[i], sgn, c)
            break
    assert k1 is not None
    lab1, sg, c = k1
    K1 = {lab1: sg, "Q": -sg*c}                # l1' = sg*(lab - c Q)
    K2 = {ph: 1}
    # Forcer vertices: soft vertices; merged hard vertex
    vxs = []
    for i in range(1, n + 1):
        V = seq[i - 1]
        prev = i - 1 if i >= 2 else n
        if V in ("E1", "E3"):
            continue
        inj = {"E2": "Q", "Pa": ph, "Pb": "-" + ph}[V]
        vxs.append("vx(%s,-%s,%s)" % (labs[i], labs[prev], inj))
    # merged vertex: E1 at position 1, E3 at position 2 or n
    h = R["h"]
    if h == n:     # ... S_{n-1} V_n=E3 S_n V_1=E1 S_1 ...
        vxs.append("vx(%s,-%s,-Q)" % (labs[1], labs[n - 1]))
    else:          # V_1=E1 S_1 V_2=E3 S_2:  S_n -> E1 ... S_1(hard) ... E3 -> S_2
        vxs.append("vx(%s,-%s,-Q)" % (labs[2], labs[n]))
    den = []
    for i in range(1, n + 1):
        den.append("(-1)" if i == h else "iD%d" % i)
    den.append("iDr" if part == "F" else "(-1)*iDr^2")
    out = [HDR, "#include- forcer.h",
           "V kb1,kb2,pe,qe;",
           "S lam,M11,M12,M22,M1q,M2q,h11,h12,h22,T11,T12,T22,Z1,Z2,pq,qq,V11,V12,V22,ptq;",
           "S %s,iDr;" % ",".join("iD%d" % i for i in range(1, n + 1)),
           "I mu1=4,mu3=4,al=4;",
           "PolyRatFun rat;",
           pair_table("PAV", 6, 2, (3 - 2*ep) if KRE else 3, "ptq", {(1, 1): "V11", (1, 2): "V12", (2, 2): "V22"}),
           hm_table("HM", 6, 2, {(1, 1): "T11", (1, 2): "T12", (2, 2): "T22"}),
           "L P = %s*g5_(1)*e_(mu1,mu3,pe,qe)*%s;" % (st, "*".join(den)),
           "trace4,1;", "contract;", ".sort"]
    for i in (1, 2):
        for j in range(i, 3):
            out.append("id kb%d.kb%d = M%d%d - h%d%d;" % (i, j, i, j, i, j))
        out.append("id kb%d.qe = M%dq;" % (i, i))
        out.append("id kb%d.pe = M%dq*pq/qq + Z%d;" % (i, i, i))
    out += ["id pe.pe = -1;", "id qe.qe = qq;", "id pe.qe = pq;", ".sort",
            "multiply Z1*Z2;", "id Z1^n1?*Z2^n2? = PAV(n1-1,n2-1);",
            "id ptq = -1-pq^2/qq;",
            "id V11 = M11-h11-M1q^2/qq;", "id V12 = M12-h12-M1q*M2q/qq;", "id V22 = M22-h22-M2q^2/qq;",
            ".sort",
            "multiply h11*h12*h22;", "id h11^n1?*h12^n2?*h22^n3? = HM(n1-1,n2-1,n3-1);",
            "id T11 = M11-M1q^2/qq;", "id T12 = M12-M1q*M2q/qq;", "id T22 = M22-M2q^2/qq;", ".sort"]
    out.append("id M11 = -lam^2*(%s);" % dotstr(K1, K1))
    out.append("id M12 = -lam^2*(%s);" % dotstr(K1, K2))
    out.append("id M22 = -lam^2*(%s);" % dotstr(K2, K2))
    out.append("id M1q = -lam^2*(%s);" % dotstr(K1, {"Q": 1}))
    out.append("id M2q = -lam^2*(%s);" % dotstr(K2, {"Q": 1}))
    out.append("id iDr = -lam^-2/%s.%s;" % (ph, ph))
    for i in R["soft"]:
        out.append("id iD%d = -lam^-2/%s.%s;" % (i, labs[i], labs[i]))
    out.append("multiply %s;" % "*".join(vxs))
    out += [".sort", "PolyRatFun;", "#call Forcer(msbarexpand=2,keepzeta2)",
            "B ep,lam,pq,qq;", ".sort",
            '#write <%s_P.res> "P = (%%E);", P' % tag, ".end"]
    return kmode("\n".join(out)) if KRE else "\n".join(out)

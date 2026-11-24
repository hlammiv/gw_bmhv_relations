"""
SC2 / F6: COPY of calc/refM5/two_loop.py (the referee's engine, independent of calc/trackM5), extended by the
gauge part of the photon propagator.  Mode PART = "G" replaces the Feynman contraction gamma_al ... gamma_al / k^2 by
kslash-bar ... kslash-bar / k^4 (k = photon momentum; the vertices are 4-dimensional, so k_mu gamma-bar^mu = kslash-bar);
the Euclidean propagator is [delta - (1-xi) k k / k^2]/k^2, so the coefficient of (1-xi) is -G.
Changes are marked 'SC2'.  Original docstring follows.
refM5 item (a): referee's own small-q region expansion of the BMHV gamma5-odd three-photon function,
one-loop triangle (validation against oneloop_exact.py) and the two-loop graphs, FEYNMAN PART.
Independent of calc/trackM5: no import, own routing, own averaging scheme, everything Euclidean.

Averaging scheme (different from the worker's q_perp-over-bar-space + hat-moment scheme):
  frame: two orthonormal 4-dim vectors spanning the external plane; every bar loop momentum
  lbar_i = X_i R + Y_i T + tbar_i, tbar_i in the rank-2 bar part of the (d-2)-dim space orthogonal
  to (R, T).  STEP 1: exact O(d-2) moments of tbar_i.tbar_j (rank-2 projector, N' = d-2, own
  formulas, Monte-Carlo checked in moments_check.py), S_ij = L_ij - X_i X_j - Y_i Y_j.
  STEP 2: the integrand is now an ordinary d-dim Lorentz-invariant polynomial; the remaining
  single-direction dependence is averaged over a (d-1)-sphere (unit-vector moments).
  H : R = p (= Q), T = N, q = a Q + b N;  Taylor in q (marker x);  average N over S^{d-2} perp Q;
      Forcer with Q = p.
  S1: frame (Q, N); hard loop l: l = X_l Q + u, average u over S^{d-2} perp Q (vectors N, k_perp);
      soft loop k: k = (k.q/s^2) q + w, average w perp q (vectors Q_perp, N_perp); G functions.
  S2: frame (E, F), q = s E, p = Q = (a E - b F)/s; average F over S^{d-2} perp E;
      Forcer with Q = E (unit) and the scale s restored by the homogeneity marker lam.
Normalisation: same integrand in every region (common constants dropped).  Ktil = C P / b^2,
C fixed by the one-loop H region at q^0, ep^0 (= 4/3); for two loops, the q^0 Feynman-part
value is compared with Track M's 8/3 up to the (Euclidean) relative constant, see assemble_mine.py.
"""
import itertools
import json
import os
import subprocess
import sys
from math import comb, factorial
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
FORM = os.path.expanduser("~/opt/form/bin/form")
FORCER = os.path.expanduser("~/opt/src/forcer")
PART = os.environ.get("SC2_PART", "G")   # SC2
WORK = os.path.join(HERE, "fw_" + PART)  # SC2
os.makedirs(WORK, exist_ok=True)
HDR = """#-
#: WorkSpace 10M
#: MaxTermSize 300K
#: LargeSize 30M
#: SmallSize 5M
#: SmallExtension 10M
#: TermsInSmall 100K
#: SubLargeSize 5M
#: SubSmallSize 1M
#: SubSmallExtension 2M
#: SubTermsInSmall 10K
#: ScratchSize 10M
#: HideSize 10M
#: Threads 1"""
ep = sp.Symbol('ep')
PIN = {"E1": {"P": 1}, "E2": {"q": 1}, "E3": {"P": -1, "q": -1}, "Pa": {"l2": 1}, "Pb": {"l2": -1}}


def add(x, y, c=1):
    z = dict(x)
    for k, v in y.items():
        z[k] = z.get(k, 0) + c*v
    return {k: v for k, v in z.items() if v != 0}


def orderings(L):
    if L == 1:
        return [["E1", "E2", "E3"], ["E1", "E3", "E2"]]
    out = []
    for perm in itertools.permutations(["E2", "E3", "Pa", "Pb"]):
        if perm.index("Pa") < perm.index("Pb"):
            out.append(["E1"] + list(perm))
    return out


def moms(seq):
    """k[i], line i between V_i and V_{i+1}; k_{i-1} = k_i + pin(V_i); k_n = l1."""
    n = len(seq)
    k = {n: {"l1": 1}}
    for i in range(n, 1, -1):
        k[i - 1] = add(k[i], PIN[seq[i - 1]])
    assert add(k[1], PIN[seq[0]]) == k[n]
    return k


def subst(m, rules):
    out = {}
    for s, c in m.items():
        out = add(out, rules.get(s, {s: 1}), c)
    return out


# ------------------------------------------------------------------ tables (own formulas)
def R(c):
    c = sp.factor(sp.sympify(c))
    n, d = sp.fraction(sp.together(c))
    return "rat(%s,%s)" % (str(sp.expand(n)).replace("**", "^"), str(sp.expand(d)).replace("**", "^"))


def dfact(n):
    r = 1
    for k in range(n - 1, 0, -2):
        r *= k
    return r


def _pairings(sl):
    if not sl:
        yield []
        return
    a = sl[0]
    for i in range(1, len(sl)):
        rest = sl[1:i] + sl[i + 1:]
        for pr in _pairings(rest):
            yield [(a, sl[i])] + pr


def _cycles(edges_a, edges_b, nslots):
    adj = {i: [] for i in range(nslots)}
    for u, v in edges_a + edges_b:
        adj[u].append(v); adj[v].append(u)
    seen, c = set(), 0
    for i in range(nslots):
        if i in seen:
            continue
        c += 1; st = [i]
        while st:
            u = st.pop()
            if u in seen:
                continue
            seen.add(u); st.extend(adj[u])
    return c


def _ctype(pr, fixed, k):
    """cycle type (sorted lengths, in units of fixed edges) of pr union fixed"""
    adj = {}
    for u, v in pr + fixed:
        adj.setdefault(u, []).append(v); adj.setdefault(v, []).append(u)
    seen, lens = set(), []
    for i in range(2 * k):
        if i in seen:
            continue
        st, cnt = [i], 0
        while st:
            u = st.pop()
            if u in seen:
                continue
            seen.add(u); cnt += 1; st.extend(adj[u])
        lens.append(cnt // 2)
    return tuple(sorted(lens))


def proj_moments(k, Np, r):
    """SC2: E over O(Np) of P_{a1b1}...P_{akbk} for a rank-r projector = sum_pi c_pi delta_pi; by invariance c_pi depends
    only on the cycle type of pi relative to the fixed pairing (a_m b_m); the linear system is solved on those types."""
    sl = list(range(2 * k)); fixed = [(2 * m, 2 * m + 1) for m in range(k)]
    prs = list(_pairings(sl))
    types = sorted(set(_ctype(pr, fixed, k) for pr in prs))
    cv = sp.symbols("c0:%d" % len(types))
    tmap = {t: cv[i] for i, t in enumerate(types)}
    eqs = []
    for t in types:
        rho = next(pr for pr in prs if _ctype(pr, fixed, k) == t)
        eqs.append(sum(tmap[_ctype(pi, fixed, k)] * Np**_cycles(rho, pi, 2 * k) for pi in prs) - r**_cycles(rho, fixed, 2 * k))
    sol = sp.solve(eqs, cv, dict=True)[0]
    return prs, [sp.factor(sol[tmap[_ctype(pr, fixed, k)]]) for pr in prs]


def sm_table(maxdeg=3):
    """STEP 1 (SC2: general degree, Weingarten solve; reproduces the referee's degree <= 2 formulas, asserted):
    E[ s11^n1 s12^n2 s22^n3 ], sbar_ij = t_i P t_j, P rank 2 in N' = d-2 = 2-2ep, in terms of S_ij = t_i.t_j."""
    Np = 2 - 2*ep; r = 2
    L = ["CTable,sparse,SM(3);", "Fill SM(0,0,0) = 1;"]
    Ssym = {(1, 1): "S11", (1, 2): "S12", (2, 1): "S12", (2, 2): "S22"}
    chk = {}
    for k in range(1, maxdeg + 1):
        prs, cs = proj_moments(k, Np, r)
        for n1 in range(k + 1):
            for n2 in range(k + 1 - n1):
                n3 = k - n1 - n2
                labs = [(1, 1)] * n1 + [(1, 2)] * n2 + [(2, 2)] * n3
                slab = [x for pq in labs for x in pq]
                expr = 0
                for pr, c in zip(prs, cs):
                    term = c
                    for u, w in pr:
                        term *= sp.Symbol(Ssym[(slab[u], slab[w])])
                    expr += term
                expr = sp.expand(expr)
                chk[(n1, n2, n3)] = expr
                P = sp.Poly(expr, *[sp.Symbol(x) for x in ("S11", "S12", "S22")])
                terms = ["%s*S11^%d*S12^%d*S22^%d" % (R(c), e[0], e[1], e[2]) for e, c in P.terms()]
                L.append("Fill SM(%d,%d,%d) = %s;" % (n1, n2, n3, "+".join(terms) if terms else "0"))
    # referee's closed forms at degree <= 2
    beta = sp.Rational(1)*r*(Np - r)/(Np*(Np - 1)*(Np + 2)); alpha = r/Np - (Np + 1)*beta; A2 = alpha + 2*beta
    S11, S12, S22 = sp.symbols("S11 S12 S22")
    ref = {(1, 0, 0): r/Np*S11, (2, 0, 0): A2*S11**2, (1, 0, 1): alpha*S11*S22 + 2*beta*S12**2,
           (0, 2, 0): (alpha + beta)*S12**2 + beta*S11*S22, (1, 1, 0): A2*S11*S12}
    for key, val in ref.items():
        assert sp.cancel(sp.together(chk[key] - val)) == 0, key
    return "\n".join(L)


def pt_table(name, maxdeg, g11, g12, g22, rad=None):
    """unit-vector (or fixed-radius) moments on S^{d-2} (D' = d-1 = 3-2ep):
    E[(v1.n)^m1 (v2.n)^m2] = sum over pairings / prod_{j<M}(D'+2j)."""
    Dp = 3 - 2*ep
    L = ["CTable,sparse,%s(2);" % name]
    for m1 in range(maxdeg + 1):
        for m2 in range(maxdeg + 1 - m1):
            if (m1 + m2) % 2:
                L.append("Fill %s(%d,%d) = 0;" % (name, m1, m2)); continue
            M = (m1 + m2)//2
            pref = sp.Integer(1)
            for j in range(M):
                pref /= (Dp + 2*j)
            terms = []
            for k in range(min(m1, m2) + 1):
                if (m1 - k) % 2 or (m2 - k) % 2:
                    continue
                cnt = comb(m1, k)*comb(m2, k)*factorial(k)*dfact(m1 - k)*dfact(m2 - k)
                terms.append("%d*%s^%d*%s^%d*%s^%d" % (cnt, g11, (m1 - k)//2, g22, (m2 - k)//2, g12, k))
            rr = ("*%s^%d" % (rad, M)) if rad else ""
            L.append("Fill %s(%d,%d) = %s%s*(%s);" % (name, m1, m2, R(pref), rr, "+".join(terms)))
    return "\n".join(L)


# ------------------------------------------------------------------ FORM helpers
def slash(m, vec):
    """m: dict over symbols -> FORM slash; vec: symbol -> FORM vector or expression of vectors."""
    t = []
    for s, c in m.items():
        t.append("(%s)*(%s)" % (c, vec[s]))
    return "(" + "+".join(t) + ")"


def gs(v):
    """g_(1, linear combination) for a combination written as a sum of c*V."""
    return v


def trace_string(seq, num, phs=None):
    """num[i]: FORM string for the slash of line i.  Vertices: E1 mu1, E3 mu3, E2 qslash, P al.
    SC2: if PART == 'G', the photon vertices carry the photon-momentum slash phs instead of g_(1,al)."""
    f = []
    pv = phs if (PART == "G" and phs is not None) else "g_(1,al)"
    for i, V in enumerate(seq, start=1):
        f.append({"E1": "g_(1,mu1)", "E3": "g_(1,mu3)", "E2": "QSL", "Pa": pv, "Pb": pv}[V])
        f.append(num[i])
    return "*".join(f)


def run_form(tag, prog):
    fn = os.path.join(WORK, tag + ".frm")
    open(fn, "w").write(prog)
    res = os.path.join(WORK, tag + ".res")
    if os.path.exists(res):
        os.remove(res)
    r = subprocess.run(["nice", "-n", "19", FORM, "-q", "-p", FORCER, "-t", WORK, "-w1", tag + ".frm"],
                       cwd=WORK, capture_output=True, text=True, stdin=subprocess.DEVNULL)
    if not os.path.exists(res):
        raise RuntimeError("FORM failed %s\n%s" % (tag, (r.stdout + r.stderr)[-3000:]))
    txt = open(res).read().replace("\n", "").replace(" ", "")
    return txt.split("=", 1)[1].rstrip(";")


def dots(u, v):
    t = ["(%d)*%s.%s" % (cu*cv, x, y) for x, cu in u.items() for y, cv in v.items() if cu*cv]
    return "+".join(t) or "0"


def slv(m, V):
    """FORM slash of a momentum dict over {l1,l2,k,P,q} with bar-vector names V."""
    t = []
    for s, c in m.items():
        if s == "q":
            t.append("(%s)*QSL" % c)
        else:
            t.append("(%s)*g_(1,%s)" % (c, V[s]))
    return "(" + "+".join(t) + ")"


# ------------------------------------------------------------------ region H
def prog_H(seq, tag, NX=2):
    n = len(seq)
    k = moms(seq)
    L = 2 if "Pa" in seq else 1
    base = {i: {s: c for s, c in k[i].items() if s != "q"} for i in k}
    cq = {i: k[i].get("q", 0) for i in k}
    # Forcer labels: merge lines across E2
    lab = {}; names = []
    for i in range(1, n + 1):
        if i >= 2 and seq[i - 1] == "E2":
            lab[i] = lab[i - 1]; continue
        names.append("p%d" % (len(names) + 1)); lab[i] = names[-1]
    if seq[0] == "E2":
        raise ValueError
    ph = None
    if L == 2:
        names.append("p%d" % (len(names) + 1)); ph = names[-1]
    V = {"l1": "lb1", "l2": "lb2", "P": "Q"}
    num = {}
    for i in range(1, n + 1):
        s = slv(base[i], V)
        if cq[i]:
            s = "(%s+(%d)*QSL)" % (s, cq[i])       # QSL already carries the marker x
        num[i] = s
    st = trace_string(seq, num, slv({"l2": 1}, V) if L == 2 else None)   # SC2: photon momentum l2 (hard)
    # denominators: base_i^2 -> DL_i ; (base + c x q)^2 = base^2 + 2 c x (a Xb + b Yb) + c^2 x^2 s2
    den = []
    for i in range(1, n + 1):
        d = "DL%d" % i
        if cq[i]:
            c = cq[i]
            Xb = "+".join("(%d)*%s" % (v, {"l1": "X1", "l2": "X2", "P": "1"}[s]) for s, v in base[i].items())
            Yb = "+".join("(%d)*%s" % (v, {"l1": "Y1", "l2": "Y2"}[s]) for s, v in base[i].items() if s != "P") or "0"
            dl = "(2*(%d)*x*(a*(%s)+b*(%s))+(%d)*x^2*s2)" % (c, Xb, Yb, c*c)
            den.append("%s*(%s)" % (d, "+".join("(-%s*%s)^%d" % (d, dl, j) for j in range(NX + 1))))
        else:
            den.append(d)
    if L == 2:
        den.append("DR")
        if PART == "G": den.append("DR")   # SC2: 1/k^4
    vxs = []
    for i in range(1, n + 1):
        Vt = seq[i - 1]
        if Vt == "E2":
            continue
        prev = lab[i - 1] if i >= 2 else lab[n]
        inj = {"E1": "Q", "E3": "-Q", "Pa": ph, "Pb": "-%s" % ph}[Vt]
        vxs.append("vx(%s,-%s,%s)" % (lab[i], prev, inj))
    o = [HDR, "#include- forcer.h",
         "V lb1,lb2,N;",
         "S x(:%d),a,b,s2,X1,X2,Y1,Y2,s11,s12,s22,S11,S12,S22,L11,L12,L22,U11,U12,U22,DR,DENS;" % (NX + 2),
         "S %s;" % ",".join("DL%d" % i for i in range(1, n + 1)),
         "I mu1=4,mu3=4,al=4;",
         "PolyRatFun rat;",
         sm_table(), pt_table("YA", 11, "U11", "U12", "U22"),
         "L P = (1/2)*%s*g5_(1)*e_(mu1,mu3,Q,N)*x*b*DENS;" % st.replace("QSL", "(x*(a*g_(1,Q)+b*g_(1,N)))"),
         "trace4,1;", "contract;", ".sort"]
    for i in range(1, L + 1):
        for j in range(i, L + 1):
            o.append("id lb%d.lb%d = X%d*X%d+Y%d*Y%d+s%d%d;" % (i, j, i, j, i, j, i, j))
        o.append("id lb%d.Q = X%d;" % (i, i)); o.append("id lb%d.N = Y%d;" % (i, i))
    o += ["id Q.Q = 1;", "id N.N = 1;", "id N.Q = 0;", ".sort",
          "id DENS = %s;" % "*".join(den), ".sort",
          "multiply s11*s12*s22;", "id s11^n1?*s12^n2?*s22^n3? = SM(n1-1,n2-1,n3-1);", ".sort",
          "id S11 = L11-X1^2-Y1^2;", "id S12 = L12-X1*X2-Y1*Y2;", "id S22 = L22-X2^2-Y2^2;", ".sort",
          "multiply Y1*Y2;", "id Y1^n1?*Y2^n2? = YA(n1-1,n2-1);",
          "id U11 = L11-X1^2;", "id U12 = L12-X1*X2;", "id U22 = L22-X2^2;", ".sort"]
    v1 = lab[n]
    o += ["id L11 = %s.%s;" % (v1, v1), "id X1 = %s.Q;" % v1]
    if L == 2:
        o += ["id L12 = %s.%s;" % (v1, ph), "id L22 = %s.%s;" % (ph, ph), "id X2 = %s.Q;" % ph,
              "id DR^2 = 1/%s.%s^2;" % (ph, ph), "id DR = 1/%s.%s;" % (ph, ph)]   # SC2
    for i in range(1, n + 1):
        o.append("id DL%d = 1/%s.%s;" % (i, lab[i], lab[i]))
    o += ["multiply %s;" % "*".join(vxs), ".sort", "PolyRatFun;",
          "#call Forcer(msbarexpand=%d,keepzeta2)" % (L + 1), "B ep,x,a,b,s2;", ".sort",
          '#write <%s.res> "P = (%%E);", P' % tag, ".end"]
    return "\n".join(o)


# ------------------------------------------------------------------ region S1
def route_S1(seq):
    n = len(seq)
    k = moms(seq)
    j = seq.index("E2") + 1            # V_j = E2: soft lines j-1 (k_j + q) and j (k_j)
    jm = j - 1 if j > 1 else n
    soft = {jm, j}
    L = 2 if "Pa" in seq else 1
    kj = k[j]
    rules = None
    for lv in ("l1", "l2"):
        c = kj.get(lv, 0)
        if abs(c) == 1:
            rest = {s: v for s, v in kj.items() if s != lv}
            rules = {lv: {s: c*v for s, v in add({"k": 1}, rest, -1).items()}}
            other = "l2" if lv == "l1" else "l1"
            break
    mm = {i: subst(k[i], rules) for i in k}
    phm = subst({"l2": 1}, rules)
    assert mm[j] == {"k": 1} and mm[jm] == {"k": 1, "q": 1}, (seq, mm[j], mm[jm])
    hard = {i: {s: c for s, c in mm[i].items() if s not in ("k", "q")} for i in range(1, n + 1) if i not in soft}
    if L == 2:
        hard["ph"] = {s: c for s, c in phm.items() if s not in ("k", "q")}
    if any(not v for v in hard.values()):
        return None                      # a hard line with zero momentum: not a region (scaleless)
    if L == 2:
        loops = {i: v for i, v in hard.items() if v.get(other, 0)}
        if not loops:
            return None
        offs = set(v.get("P", 0)*v[other] for v in loops.values())   # (sigma l + beta p)^2 = (l + sigma beta p)^2
        w0 = min(offs)
        if not offs <= {w0, w0 + 1}:
            return None
        sh = {other: {"l": 1, "P": -w0}}
        hard = {i: subst(v, sh) for i, v in hard.items()}
        if len(offs) == 1:
            return None                  # one-scale-less hard loop: scaleless
    return {"soft": soft, "j": j, "jm": jm, "hard": hard, "other": other if L == 2 else None}


def prog_S1(seq, tag):
    Rt = route_S1(seq)
    if Rt is None:
        return None
    n = len(seq)
    L = 2 if "Pa" in seq else 1
    V = {"k": "kb", "l": "lb", "P": "Q"}
    num = {}
    for i in range(1, n + 1):
        if i == Rt["j"]:
            num[i] = "g_(1,kb)"
        elif i == Rt["jm"]:
            num[i] = "(g_(1,kb)+QSL)"
        else:
            num[i] = slv(Rt["hard"][i], V)
    st = trace_string(seq, num, slv(Rt["hard"]["ph"], V) if L == 2 else None)   # SC2: hard photon, soft parts dropped (leading power)
    den = ["DS1", "DS2"]

    def hd(v):
        if not v.get("l", 0):
            return "(%s)" % sp.Rational(1, v["P"]**2)
        return "DH1" if (v.get("P", 0)*v["l"]) == 0 else "DH2"
    for i in range(1, n + 1):
        if i not in Rt["soft"]:
            den.append(hd(Rt["hard"][i]))
    if L == 2:
        den.append(hd(Rt["hard"]["ph"]))
        if PART == "G": den.append(hd(Rt["hard"]["ph"]))   # SC2
    o = [HDR, "CF rat;", "S ep,n1,n2,n3;", "V kb,lb,N,Q;",
         "S a,b,s2,Xl,Yl,Xk,Yk,sll,slk,skk,S11,S12,S22,Lll,Llk,Lkk,Ulk,U11,U12,U22,RU2,RW2,Kq,WQ,WN;",
         "S DH1,DH2,DS1,DS2,DENS;", "CF GH,GS;",
         "I mu1=4,mu3=4,al=4;", "PolyRatFun rat;",
         sm_table(), pt_table("UA", 10, "U11", "U12", "U22", "RU2"), pt_table("WA", 10, "U11", "U12", "U22", "RW2"),
         "L P = (1/2)*%s*g5_(1)*e_(mu1,mu3,Q,N)*b*DENS;" % st.replace("QSL", "(a*g_(1,Q)+b*g_(1,N))"),
         "trace4,1;", "contract;", ".sort",
         "id lb.lb = Xl^2+Yl^2+sll;", "id lb.kb = Xl*Xk+Yl*Yk+slk;", "id kb.kb = Xk^2+Yk^2+skk;",
         "id lb.Q = Xl;", "id lb.N = Yl;", "id kb.Q = Xk;", "id kb.N = Yk;",
         "id Q.Q = 1;", "id N.N = 1;", "id N.Q = 0;", ".sort",
         "multiply sll*slk*skk;", "id sll^n1?*slk^n2?*skk^n3? = SM(n1-1,n2-1,n3-1);", ".sort",
         "id S11 = Lll-Xl^2-Yl^2;", "id S12 = Llk-Xl*Xk-Yl*Yk;", "id S22 = Lkk-Xk^2-Yk^2;", ".sort",
         # hard loop: l = Xl Q + u;  Yl = u.N,  Llk = Xl Xk + u.kperp
         "id Llk = Xl*Xk+Ulk;", ".sort",
         "multiply Yl*Ulk;", "id Yl^n1?*Ulk^n2? = UA(n1-1,n2-1);",
         "id U11 = 1;", "id U12 = Yk;", "id U22 = Lkk-Xk^2;", ".sort",
         "id RU2 = Lll-Xl^2;", ".sort",
         "id Lll = 1/DH1;", "id Xl = (1/DH2-1/DH1-1)/2;", ".sort",
         "id DENS = %s;" % "*".join(den), ".sort",
         "multiply DH1*DH2;", "id DH1^n1?*DH2^n2? = GH(n1-1,n2-1);",
         "id GH(n1?{<1},n2?) = 0;", "id GH(n1?,n2?{<1}) = 0;", ".sort",
         # soft loop: k = (Kq/s2) q + w;  Xk = a Kq/s2 + w.Qp,  Yk = b Kq/s2 + w.Np
         "id Xk = a*Kq/s2+WQ;", "id Yk = b*Kq/s2+WN;", ".sort",
         "multiply WQ*WN;", "id WQ^n1?*WN^n2? = WA(n1-1,n2-1);",
         "id U11 = b^2/s2;", "id U12 = -a*b/s2;", "id U22 = a^2/s2;", ".sort",
         "id RW2 = Lkk-Kq^2/s2;", ".sort",
         "id Lkk = 1/DS1;", "id Kq = (1/DS2-1/DS1-s2)/2;", ".sort",
         "multiply DS1*DS2;", "id DS1^n1?*DS2^n2? = GS(n1-1,n2-1);",
         "id GS(n1?{<1},n2?) = 0;", "id GS(n1?,n2?{<1}) = 0;",
         "B GH,GS,a,b,s2;", ".sort",
         '#write <%s.res> "P = (%%E);", P' % tag, ".end"]
    if L == 1:
        o = [z for z in o if not (z.startswith("multiply DH1") or z.startswith("id GH("))]
        o = [z if not z.startswith("id DH1^n1?") else "" for z in o]
    return "\n".join(o)


# ------------------------------------------------------------------ region S2
def route_S2(seq):
    n = len(seq)
    if "Pa" not in seq:
        return None
    if seq[n - 1] == "E3":
        h = n
    elif seq[1] == "E3":
        h = 1
    else:
        return None
    k = moms(seq)
    soft = [i for i in range(1, n + 1) if i != h]
    sh = None
    for i in soft:
        c1, cp = k[i].get("l1", 0), k[i].get("P", 0)
        if c1:
            si = sp.Rational(-cp, c1)
            assert sh is None or sh == si
            sh = si
        else:
            assert cp == 0
    rules = {"l1": {"l1": 1, "P": sh}}
    mm = {i: subst(k[i], rules) for i in k}
    for i in soft:
        assert "P" not in mm[i]
    hm = {s: c for s, c in mm[h].items() if s == "P"}
    assert hm in ({"P": 1}, {"P": -1})
    return {"h": h, "soft": soft, "m": mm, "hm": hm}


def prog_S2(seq, tag):
    Rt = route_S2(seq)
    if Rt is None:
        return None
    n = len(seq)
    mm = Rt["m"]
    V = {"l1": "kb1", "l2": "kb2", "P": "PV"}
    num = {i: slv(mm[i] if i != Rt["h"] else Rt["hm"], V) for i in range(1, n + 1)}
    st = trace_string(seq, num, slv(subst({"l2": 1}, {"l1": {"l1": 1, "P": 0}}), V))   # SC2: soft photon momentum l2
    labs = {}
    for i in Rt["soft"]:
        labs[i] = "p%d" % (len(labs) + 1)
    ph = "p%d" % (len(labs) + 1)
    # vertices (Forcer, external Q = E unit): E2 injects Q; merged E1-E3 vertex takes -Q
    vxs = []
    h = Rt["h"]
    for i in range(1, n + 1):
        Vt = seq[i - 1]
        if Vt in ("E1", "E3"):
            continue
        prev = i - 1 if i >= 2 else n
        inj = {"E2": "Q", "Pa": ph, "Pb": "-" + ph}[Vt]
        vxs.append("vx(%s,-%s,%s)" % (labs[i], labs[prev], inj))
    if h == n:
        vxs.append("vx(%s,-%s,-Q)" % (labs[1], labs[n - 1]))
    else:
        vxs.append("vx(%s,-%s,-Q)" % (labs[2], labs[n]))
    # l1' and l2 in Forcer momenta: find a soft line with momentum +-l1 + c q (no l2)
    K1 = None
    for i in Rt["soft"]:
        v = mm[i]
        if abs(v.get("l1", 0)) == 1 and not v.get("l2"):
            sg = v["l1"]; c = v.get("q", 0)
            K1 = {labs[i]: sg, "Q": -sg*c}      # l1 = sg (p_i - c q), q -> Q (unit, s restored)
            break
    assert K1
    K2 = ph
    den = ["(%d)" % 1 if i == h else "DL%d" % i for i in range(1, n + 1)] + ["DR"] + (["DR"] if PART == "G" else [])   # SC2
    o = [HDR, "#include- forcer.h", "V kb1,kb2,PV,EE,FF;",
         "S lam,a,b,s,s2,E1,E2,F1,F2,s11,s12,s22,S11,S12,S22,L11,L12,L22,U11,U12,U22,DR,DENS;",
         "S %s;" % ",".join("DL%d" % i for i in range(1, n + 1)),
         "I mu1=4,mu3=4,al=4;", "PolyRatFun rat;",
         sm_table(), pt_table("FA", 11, "U11", "U12", "U22"),
         # P projection eps(mu1,mu3,p,q) with p = (a E - b F)/s, q = s E -> eps(mu1,mu3,E,F)*b
         "L P = (1/2)*%s*g5_(1)*e_(mu1,mu3,EE,FF)*b*DENS;" % st.replace("QSL", "(s*g_(1,EE))"),
         "trace4,1;", "contract;", ".sort",
         "id PV = (a*EE-b*FF)/s;", ".sort"]
    for i in (1, 2):
        for j in range(i, 3):
            o.append("id kb%d.kb%d = E%d*E%d+F%d*F%d+s%d%d;" % (i, j, i, j, i, j, i, j))
        o.append("id kb%d.EE = E%d;" % (i, i)); o.append("id kb%d.FF = F%d;" % (i, i))
    o += ["id EE.EE = 1;", "id FF.FF = 1;", "id EE.FF = 0;", ".sort",
          "multiply s11*s12*s22;", "id s11^n1?*s12^n2?*s22^n3? = SM(n1-1,n2-1,n3-1);", ".sort",
          "id S11 = L11-E1^2-F1^2;", "id S12 = L12-E1*E2-F1*F2;", "id S22 = L22-E2^2-F2^2;", ".sort",
          "multiply F1*F2;", "id F1^n1?*F2^n2? = FA(n1-1,n2-1);",
          "id U11 = L11-E1^2;", "id U12 = L12-E1*E2;", "id U22 = L22-E2^2;", ".sort",
          "id DENS = %s;" % "*".join(den), ".sort",
          # homogeneity: k = s k', E_i = k_i.e -> lam, L -> lam^2, DL -> lam^-2
          "id L11 = lam^2*(%s);" % dots(K1, K1), "id L12 = lam^2*(%s);" % dots(K1, {K2: 1}),
          "id L22 = lam^2*%s.%s;" % (K2, K2),
          "id E1 = lam*(%s);" % dots(K1, {"Q": 1}), "id E2 = lam*%s.Q;" % K2, "id DR^2 = lam^-4/%s.%s^2;" % (ph, ph), "id DR = lam^-2/%s.%s;" % (ph, ph)]   # SC2
    for i in Rt["soft"]:
        o.append("id DL%d = lam^-2/%s.%s;" % (i, labs[i], labs[i]))
    o += ["multiply %s;" % "*".join(vxs), ".sort", "PolyRatFun;",
          "#call Forcer(msbarexpand=3,keepzeta2)", "B ep,lam,a,b,s,s2;", ".sort",
          '#write <%s.res> "P = (%%E);", P' % tag, ".end"]
    return "\n".join(o)


# ------------------------------------------------------------------ driver
def piece(kind, seq, reg):
    tag = "%s_%s_%s" % (kind, "".join(v[0] + v[1] for v in seq), reg)
    cache = os.path.join(WORK, tag + ".json")
    if os.path.exists(cache):
        return json.load(open(cache))["P"]
    prog = {"H": prog_H, "S1": prog_S1, "S2": prog_S2}[reg](seq, tag)
    res = "0" if prog is None else run_form(tag, prog)
    json.dump({"seq": seq, "reg": reg, "P": res}, open(cache, "w"))
    print(tag, "done", flush=True)
    return res


if __name__ == "__main__":
    what = sys.argv[1]
    if what == "T":
        for s in orderings(1):
            for reg in ("H", "S1"):
                piece("T", s, reg)
    elif what == "D":
        regs = sys.argv[2].split(",") if len(sys.argv) > 2 else ["H", "S1", "S2"]
        for s in orderings(2):
            for reg in regs:
                piece("D", s, reg)

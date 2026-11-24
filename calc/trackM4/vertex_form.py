"""
Track M4 (b): the Y^2 TrY^5 (three loops) and Y^2 TrY^3 (two loops) fermion-photon vertex at zero
photon momentum in reading-point (Kreimer) schemes, computed as ONE multi-loop integral per graph
with FORM + Forcer, in Chen's D-dimensional variant (2304.13814 Sec. 2, App. A.2):
  * every Lorentz index, every momentum and the Levi-Civita tensor are D-dimensional;
  * the closed loop: all P_R collected (gamma5^2 = 1 BEFORE the insertion), the single gamma5 of the
    odd part replaced at the reading slot by the constructive  g5hat = -(i/4!) e_(a1..a4) g_(a1..a4);
  * the open line: gamma5 anticommuted to the external structure (P_R on the right);
  * the remaining open-line structure T^mu (one e_) is projected with D-dimensional e_ projectors,
    e_ e_ contracted by FORM in D dimensions (= Chen eq. LeviCivitaContRule with D-dim metrics).
No factorization into blob x outer loop is used: the whole graph goes to Forcer.
Reading slots: from kreimer_forests.py (derived from the forest structure of the full graph).

Normalization: Gamma^mu(p,p,0) = [x g^mu + y p^mu pslash/p^2] P_R (Track M2 units) corresponds to
T^mu = C [x E1^mu + y E2^mu],  E1^mu = e^{mu abc} g_a g_b g_c,  E2^mu = p^mu p_nu E1^nu / p^2.
The single constant C (conventions for i's, e_ signs, Minkowski -> Euclidean) is FIXED BY ONE NUMBER:
the pole of the two-loop vertex with the triangle read at the zero-momentum leg, x = -3/eps
(= K_1 Res I_0(1) = 4 (-3/4), scheme independent).  Everything else is a prediction.
Blob Feynman-rule factors as in calc/trackM/m_gen.wl: one loop -Sum_orderings, two loops
+(1/2) Sum_orderings {g + (1-xi) r r / D_r}.

usage: python3 -I vertex_form.py run L [first last]   (L = 1: two-loop vertex, L = 2: three-loop vertex)
       python3 -I vertex_form.py gram
       python3 -I vertex_form.py combine
"""
import itertools
import json
import os
import re
import subprocess
import sys
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from kreimer_forests import kreimer_slots  # noqa: E402

FORM = os.path.expanduser("~/opt/form/bin/form")
FORCER = os.path.expanduser("~/opt/src/forcer")
WORK = os.path.join(HERE, "form_work")
RES = os.path.join(HERE, "results")
os.makedirs(WORK, exist_ok=True)
os.makedirs(RES, exist_ok=True)
HDR = open(os.path.join(HERE, "form_hdr.txt")).read().strip()

INJ = {"e1": {"k": 1}, "e2": {"k": -1}, "e3": {}, "A": {"l2": 1}, "B": {"l2": -1}}
VEC = {"l1": "l1", "l2": "l2", "k": "k"}


def orderings(L):
    if L == 1:
        return [["e1"] + list(p) for p in itertools.permutations(["e2", "e3"])]
    return [["A"] + list(p) for p in itertools.permutations(["B", "e1", "e2", "e3"])]


def add(a, b, s=1):
    c = dict(a)
    for kk, v in b.items():
        c[kk] = c.get(kk, 0) + s*v
    return {kk: v for kk, v in c.items() if v != 0}


def line_moms(seq):
    """q_i for S_i (i = 1..n), fermion flow right to left: q_n = l1, q_{i-1} = q_i + P_i."""
    n = len(seq)
    q = {n: {"l1": 1}}
    for i in range(n, 1, -1):
        q[i - 1] = add(q[i], INJ[seq[i - 1]])
    assert add(q[1], INJ[seq[0]]) == q[n]
    return q


def slash(m, line):
    return "(" + "+".join("(%d)*g_(%d,%s)" % (v, line, VEC[kk]) for kk, v in m.items()) + ")"


def program(L, seq, part, tag):
    n = len(seq)
    q = line_moms(seq)
    # Forcer line labels; S_{i-1} and S_i are one line when V_i = e3 (zero momentum)
    lab = {}
    pw = {}
    names = []
    for i in range(1, n + 1):
        if seq[i - 1] == "e3" and i >= 2:
            lab[i] = lab[i - 1]
            pw[lab[i]] += 1
            continue
        nm = "ps%d" % (len(names) + 1)
        names.append(nm)
        lab[i] = nm
        pw[nm] = 1
    assert seq[0] != "e3"
    if seq[n - 1] == "e3":
        pass
    # line of S_n carries l1
    vecof = {"l1": lab[n], "k": "pk1", "p": "Q"}
    if L == 2:
        vecof["l2"] = "pl"
    vxs = []
    for i in range(1, n + 1):
        V = seq[i - 1]
        if V == "e3":
            continue
        prev = lab[i - 1] if i >= 2 else lab[n]
        moms = [lab[i], "-" + prev]
        inj = {"e1": "pk1", "e2": "-pk2", "A": "pl", "B": "-pl"}[V]
        moms.append(inj)
        vxs.append("vx(%s)" % ",".join(moms))
    vxs.append("vx(Q,-pk1,-pf)")
    vxs.append("vx(pf,pk2,-Q)")
    den = ["1/%s.%s^%d" % (p, p, pw[p]) for p in names]
    den += ["1/pk1.pk1", "1/pk2.pk2", "1/pf.pf"]
    if L == 2:
        den.append("1/pl.pl" if part == "F" else "1/pl.pl^2")
    # string elements
    els = []
    for i in range(1, n + 1):
        V = seq[i - 1]
        if V in ("e1", "e2", "e3"):
            els.append("g_(1,mu%s)" % V[1])
        else:
            els.append("g_(1,al)" if part == "F" else "g_(1,l2)")
        els.append(slash(q[i], 1))
    G5 = "(-i_/24)*e_(a1,a2,a3,a4)*g_(1,a1,a2,a3,a4)"
    loop_terms = []
    for s in range(2*n):
        sig = "(1/2)" if s % 2 == 1 else "(-1/2)"
        st = els[:s] + [G5] + els[s:]
        loop_terms.append("SL%d*%s*%s" % (s, sig, "*".join(st)))
    cL = "(-1)" if L == 1 else "(1/2)"
    openl = "g_(2,mu2)*(g_(2,p)-g_(2,k))*g_(2,mu1)"
    proj = {"P1": "e_(mu3,b1,b2,b3)*g_(2,b3,b2,b1)",
            "P2": "p(mu3)*e_(p,b1,b2,b3)*g_(2,b3,b2,b1)*PPINV"}
    out = [HDR, "#include- forcer.h", "S D,PPINV,%s;" % ",".join("SL%d" % s for s in range(2*n)),
           "Dimension D;",
           "V l1,l2,k,p;",
           "I mu1,mu2,mu3,al,a1,a2,a3,a4,b1,b2,b3;",
           "S VXDEN;"]
    for pj, pr in proj.items():
        out.append("L %s = %s*(%s)*%s*%s*VXDEN;" % (pj, cL, "+".join(loop_terms), openl, pr))
    out += ["tracen,2;", "tracen,1;", "contract;", ".sort"]
    vs = ["l1", "k", "p"] + (["l2"] if L == 2 else [])
    for a in range(len(vs)):
        for b in range(a, len(vs)):
            out.append("id %s.%s = -%s.%s;" % (vs[a], vs[b], vecof[vs[a]], vecof[vs[b]]))
    out.append("id PPINV = -1/Q.Q;")
    out.append("id D = 4-2*ep;")
    out.append("id VXDEN = %s*%s;" % ("*".join(den), "*".join(vxs)))
    out.append(".sort")
    out.append("#call Forcer(msbarexpand=%d,keepzeta2)" % (L + 1))
    out.append("B SL0,%s,ep;" % ",".join("SL%d" % s for s in range(1, 2*n)))
    out.append(".sort")
    for pj in proj:
        out.append('#write <%s_%s.res> "%s = (%%E);", %s' % (tag, pj, pj, pj))
    out.append(".end")
    return "\n".join(out)


def parse(txt):
    txt = txt.replace("\n", "").replace(" ", "")
    rhs = txt.split("=", 1)[1].rstrip(";")
    rhs = rhs.replace("^", "**")
    loc = {"ep": sp.Symbol("ep"), "z2": sp.pi**2/6, "z3": sp.zeta(3), "z4": sp.pi**4/90, "z5": sp.zeta(5)}
    for s in range(10):
        loc["SL%d" % s] = sp.Symbol("SL%d" % s)
    return sp.sympify(rhs, locals=loc)


def run_one(L, idx, part):
    seq = orderings(L)[idx]
    tag = "L%d_%02d_%s" % (L, idx, part)
    resf = os.path.join(RES, tag + ".json")
    if os.path.exists(resf):
        return
    fn = os.path.join(WORK, tag + ".frm")
    open(fn, "w").write(program(L, seq, part, tag))
    r = subprocess.run(["nice", "-n", "19", FORM, "-q", "-p", FORCER, "-t", WORK, tag + ".frm"],
                       cwd=WORK, capture_output=True, text=True, stdin=subprocess.DEVNULL)
    out = {}
    for pj in ("P1", "P2"):
        f = os.path.join(WORK, "%s_%s.res" % (tag, pj))
        if not os.path.exists(f):
            raise RuntimeError("FORM failed %s:\n%s" % (tag, (r.stdout + r.stderr)[-3000:]))
        e = sp.expand(parse(open(f).read()))
        out[pj] = {s: str(sp.expand(e.coeff(sp.Symbol("SL%d" % s)))) for s in range(2*len(seq))}
    json.dump({"seq": seq, "part": part, "proj": out}, open(resf, "w"))
    print(tag, "done", flush=True)


GRAM = r"""
S D,PPINV;
Dimension D;
V p;
I mu,c1,c2,c3,b1,b2,b3;
L M11 = e_(mu,c1,c2,c3)*g_(2,c1,c2,c3)*e_(mu,b1,b2,b3)*g_(2,b3,b2,b1);
L M12 = e_(mu,c1,c2,c3)*g_(2,c1,c2,c3)*p(mu)*e_(p,b1,b2,b3)*g_(2,b3,b2,b1)*PPINV;
L M22 = p(mu)*e_(p,c1,c2,c3)*g_(2,c1,c2,c3)*PPINV*p(mu)*e_(p,b1,b2,b3)*g_(2,b3,b2,b1)*PPINV;
tracen,2;
contract;
id PPINV = 1/p.p;
id p.p = 1;
.sort
#write <gram.res> "M11 = (%E);", M11
#write <gram.res> "M12 = (%E);", M12
#write <gram.res> "M22 = (%E);", M22
.end
"""


def gram():
    fn = os.path.join(WORK, "gram.frm")
    open(fn, "w").write(HDR + "\n" + GRAM)
    if os.path.exists(os.path.join(WORK, "gram.res")):
        os.remove(os.path.join(WORK, "gram.res"))
    subprocess.run(["nice", "-n", "19", FORM, "-q", "gram.frm"], cwd=WORK, capture_output=True,
                   stdin=subprocess.DEVNULL)
    txt = open(os.path.join(WORK, "gram.res")).read().replace("\n", "").replace(" ", "")
    Dd = sp.Symbol("D")
    M = {}
    for m in re.finditer(r"(M\d\d)=\((.*?)\);", txt):
        M[m.group(1)] = sp.factor(sp.sympify(m.group(2).replace("^", "**"), locals={"D": Dd}))
    return M


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "run":
        L = int(sys.argv[2])
        ords = orderings(L)
        lo = int(sys.argv[3]) if len(sys.argv) > 3 else 0
        hi = int(sys.argv[4]) if len(sys.argv) > 4 else len(ords) - 1
        for i in range(lo, hi + 1):
            for part in (("F",) if L == 1 else ("F", "G")):
                run_one(L, i, part)
    elif cmd == "gram":
        print(gram())

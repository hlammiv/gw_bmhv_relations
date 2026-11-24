"""
Genuine L-loop diagrams of the gamma5-odd three-photon function at (k,-k,0), BMHV, k four-dimensional
(u = 0), one closed right-handed loop with L-1 internal photons: Tr Y^(2L+1).  L = 1, 2 reproduce
calc/trackM2 (triangle K, two-loop blob D) and calibrate; L = 3 is the genuine three-loop Tr Y^7 part.

Pipeline per ordering (FORM, single-threaded, Forcer for the massless propagator integrals):
  1. trace: Tr[(gbar qbar)^n P_R] (all BMHV numerators of a right-handed loop are four-dimensional;
     P_R q gbar P_R = qbar gbar P_R), gamma5-odd part, contracted with eps_{m1 m2 m3 kbar}; trace4.
  2. bar products -> full minus hat (Minkowski), lbar_i.kbar = l_i.k, k^2 = -1.
  3. exact hat average (hatmom.py table HM), T_ij = l_i.l_j - (l_i.k)(l_j.k)/k^2.
  4. Minkowski dots -> -Euclidean dots of the Forcer line momenta; Forcer(msbarexpand, keepzeta2)
     (normalisation identical to engine.F2: e^{e gamma} per loop, -k^2 = Q.Q = 1).
Normalisation: i Gamma = -a^L e TrY^(2L+1) K epsbar kbar with
  K = i (-1)^L/(6 kbar^2) sum_orderings int [dl] Proj(Tr) prod_photons w / prod D,
  w = 1/D_r (Feynman part) or rbar rbar/D_r^2 (coefficient of (1-xi)); an overall constant from the
  FORM conventions for g5 traces and eps.eps contractions is fixed once by L = 1 (K = 4/3 + 26/9 e).
"""
import itertools
import os
import re
import subprocess
import sys
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import hatmom

FORM = os.path.expanduser("~/opt/form/bin/form")
FORCER = os.path.expanduser("~/opt/src/forcer")
WORK = os.path.join(HERE, "form_work")
os.makedirs(WORK, exist_ok=True)

INJ = {"E1": {"k": 1}, "E2": {"k": -1}, "E3": {},
       "Pa": {"l2": 1}, "Pb": {"l2": -1}, "Qa": {"l3": 1}, "Qb": {"l3": -1}}


def orderings(L):
    rest = ["E2", "E3"] + (["Pa", "Pb"] if L >= 2 else []) + (["Qa", "Qb"] if L >= 3 else [])
    out = []
    for perm in itertools.permutations(rest):
        p = list(perm)
        if L >= 2 and p.index("Pa") > p.index("Pb"):
            continue
        if L >= 3 and (p.index("Qa") > p.index("Qb") or p.index("Pa") > p.index("Qa")):
            continue
        out.append(["E1"] + p)
    return out


def add(a, b, s=1):
    c = dict(a)
    for k, v in b.items():
        c[k] = c.get(k, 0) + s*v
    return {k: v for k, v in c.items() if v != 0}


def lines(order):
    n = len(order)
    q = [None]*(n + 1)
    q[n] = {"l1": 1}
    for i in range(n, 1, -1):
        q[i - 1] = add(q[i], INJ[order[i - 1]])
    q[0] = q[n]
    assert add(q[1], INJ[order[0]]) == q[n] or True
    return q[1:]          # q[i-1] for line S_i, i = 1..n (S_i after vertex V_i in the trace string)


def key(m):
    return tuple(sorted(m.items()))


def neg(m):
    return {k: -v for k, v in m.items()}


BAR = {"l1": "lb1", "l2": "lb2", "l3": "lb3", "k": "kb"}


def slash(m):
    return "(" + "+".join("(%d)*g_(1,%s)" % (v, BAR[k]) for k, v in m.items()) + ")"


_table_cache = {}


def hm_table(maxdeg):
    """FORM table HM(n11,n12,n13,n22,n23,n33) = E[prod h] in T symbols, coefficients rat(.,.) in ep."""
    if maxdeg in _table_cache:
        return _table_cache[maxdeg]
    cf = os.path.join(WORK, "hm%d.txt" % maxdeg)
    if os.path.exists(cf):
        _table_cache[maxdeg] = open(cf).read()
        return _table_cache[maxdeg]
    ep = sp.Symbol('ep')
    names = [(1, 1), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3)]
    lines_ = ["CTable,sparse,HM(6);"]  # degree <= maxdeg
    for deg in range(0, maxdeg + 1):
        for ex in itertools.product(range(deg + 1), repeat=6):
            if sum(ex) != deg:
                continue
            mon = []
            for nm, e in zip(names, ex):
                mon += [nm]*e
            mom = hatmom.moment(mon) if mon else {(): sp.Integer(1)}
            terms = []
            for tk, c in mom.items():
                cc = sp.factor(sp.sympify(c).subs(hatmom.Nsym, 3 - 2*ep))
                num, den = sp.fraction(sp.together(cc))
                tm = "*".join("T%d%d" % p for p in tk) if tk else "1"
                terms.append("rat(%s,%s)*%s" % (sp.expand(num), sp.expand(den), tm))
            rhs = "+".join(terms) if terms else "0"
            lines_.append("Fill HM(%s) = %s;" % (",".join(map(str, ex)), rhs.replace("**", "^")))
    txt = "\n".join(lines_)
    open(cf, "w").write(txt)
    _table_cache[maxdeg] = txt
    return txt


def form_program(L, order, parts, tag, depth, ins=None, phov=None):
    ins = ins or {}
    q = lines(order)
    n = len(order)
    # line labels: one per propagator S_i, except that S_{i-1} and S_i are one line (squared)
    # when V_i = E3 (zero-momentum insertion)
    linelab = [None]*(n + 1)          # linelab[i] for S_i, i = 1..n (S_0 = S_n)
    plist = []
    pw = {}
    for i in range(1, n + 1):
        if order[i - 1] == "E3" and i >= 2:
            linelab[i] = linelab[i - 1]
            pw[linelab[i]] += 1
            continue
        nm = "p%d" % (len(plist) + 1)
        plist.append(nm)
        linelab[i] = nm
        pw[nm] = 1
    if order[0] == "E3":
        raise ValueError
    for i, mlt in ins.items():
        pw[linelab[i]] += mlt
    # S_0 = S_n; if V_1 = E1 nothing to merge
    ph = {}
    if L >= 2:
        ph["l2"] = "p%d" % (len(plist) + 1); plist.append(ph["l2"])
    if L >= 3:
        ph["l3"] = "p%d" % (len(plist) + 1); plist.append(ph["l3"])
    vecof = {"l1": linelab[n], "k": "Q", **ph}

    def lab_i(i):
        return linelab[i if i >= 1 else n]
    vxs = []
    for i in range(1, n + 1):
        V = order[i - 1]
        if V == "E3":
            continue
        moms = ["%s" % lab_i(i), "-%s" % lab_i(i - 1)]
        inj = INJ[V]
        if inj:
            (kk, vv), = inj.items()
            moms.append(("" if vv > 0 else "-") + vecof[kk])
        vxs.append("vx(%s)" % ",".join(moms))
    # check momentum conservation at the vertices
    for i in range(1, n + 1):
        qprev = q[i - 2] if i >= 2 else q[n - 1]
        assert add(q[i - 1], INJ[order[i - 1]]) == qprev, (order, i)
    den = "*".join("1/%s.%s^%d" % (p, p, pw[p]) if pw[p] > 1 else "1/%s.%s" % (p, p) for p in pw)
    exprs = []
    for pt in parts:
        # pt: tuple of 'F'/'G' for photons A (l2), B (l3)
        fac = []
        for i in range(1, n + 1):
            V = order[i - 1]
            if V in ("E1", "E2", "E3"):
                fac.append("g_(1,%s)" % {"E1": "mu1", "E2": "mu2", "E3": "mu3"}[V])
            else:
                ph_i = 0 if V[0] == "P" else 1
                if pt[ph_i] == "F":
                    fac.append("g_(1,%s)" % ("al" if ph_i == 0 else "be"))
                else:
                    fac.append("g_(1,%s)" % ("lb2" if ph_i == 0 else "lb3"))
            fac.append(slash(q[i - 1]))
        phd = []
        for ph_i, vk in enumerate(["l2", "l3"][:L - 1]):
            if phov is not None and ph_i == 0:
                # override of photon A: numerator (in h22), power m, optional Forcer eps-insertion
                num, m, exf = phov
                phd.append("%s/%s.%s^%d" % (num, ph[vk], ph[vk], m))
                continue
            phd.append("1/%s.%s" % (ph[vk], ph[vk]) if pt[ph_i] == "F" else "1/%s.%s^2" % (ph[vk], ph[vk]))
        hins = []
        for i, mlt in ins.items():
            qi = q[i - 1]
            terms = []
            for a, ca in qi.items():
                for b, cb in qi.items():
                    if a == "k" or b == "k":
                        continue
                    ia, ib = sorted([int(a[1]), int(b[1])])
                    terms.append("(%d)*h%d%d" % (ca*cb, ia, ib))
            hins.append("(" + "+".join(terms) + ")^%d" % mlt)
        phd = phd + hins
        exprs.append((pt, "*".join(fac), "*".join(phd) if phd else "1"))
    vecs = ["l1"] + (["l2"] if L >= 2 else []) + (["l3"] if L >= 3 else [])
    nv = len(vecs)
    out = []
    out.append("#-")
    out.append("#: WorkSpace 64M")
    out.append("#: MaxTermSize 1M")
    out.append("#: TermsInSmall 200K")
    out.append("#: LargeSize 200M")
    out.append("#: SmallSize 20M")
    out.append("#: ScratchSize 100M")
    out.append("#include- forcer.h")
    out.append("V lb1,lb2,lb3,kb;")
    out.append("S VXDEN;")
    out.append("I mu1=4,mu2=4,mu3=4,al=4,be=4;")
    out.append("S M11,M12,M13,M22,M23,M33,M1k,M2k,M3k,h11,h12,h13,h22,h23,h33,T11,T12,T13,T22,T23,T33;")
    out.append(hm_table(5 if (L == 3 or phov is not None) else {1: 3, 2: 4}[L]))
    for (pt, s, phd) in exprs:
        out.append("L K%s = %s*g5_(1)*e_(mu1,mu2,mu3,kb)*VXDEN*%s;" % ("".join(pt) or "0", s, phd))
    out.append("trace4,1;")
    out.append("contract;")
    out.append(".sort")
    out.append("PolyRatFun rat;")
    # bar products -> full - hat (Minkowski); k^2 = -1
    for i in range(1, 4):
        for j in range(i, 4):
            out.append("id lb%d.lb%d = M%d%d - h%d%d;" % (i, j, i, j, i, j))
        out.append("id lb%d.kb = M%dk;" % (i, i))
    out.append("id kb.kb = -1;")
    out.append(".sort")
    out.append("multiply h11*h12*h13*h22*h23*h33;")
    out.append("id h11^n1?*h12^n2?*h13^n3?*h22^n4?*h23^n5?*h33^n6? = HM(n1-1,n2-1,n3-1,n4-1,n5-1,n6-1);")
    out.append(".sort")
    for i in range(1, 4):
        for j in range(i, 4):
            out.append("id T%d%d = M%d%d + M%dk*M%dk;" % (i, j, i, j, i, j))
    # Minkowski dots -> minus Euclidean dots of Forcer momenta
    for a in range(nv):
        for b in range(a, nv):
            va, vb = vecof[vecs[a]], vecof[vecs[b]]
            out.append("id M%d%d = -%s.%s;" % (a + 1, b + 1, va, vb))
        out.append("id M%dk = -%s.Q;" % (a + 1, vecof[vecs[a]]))
    exs = "*ex(%s)" % ph["l2"] if (phov is not None and phov[2]) else ""
    out.append("id VXDEN = %s*%s%s;" % (den, "*".join(vxs), exs))
    out.append(".sort")
    out.append("PolyRatFun;")
    out.append("#call Forcer(msbarexpand=%d,keepzeta2)" % depth)
    out.append("B ep;")
    out.append(".sort")
    for (pt, s, phd) in exprs:
        nm = "K%s" % ("".join(pt) or "0")
        out.append('#write <%s_%s.res> "%s = (%%E);", %s' % (tag, nm, nm, nm))
    out.append(".end")
    return "\n".join(out)


def run(L, order, parts, tag, depth, ins=None, phov=None):
    prog = form_program(L, order, parts, tag, depth, ins, phov)
    fn = os.path.join(WORK, tag + ".frm")
    open(fn, "w").write(prog)
    r = subprocess.run([FORM, "-p", FORCER, "-q", "-t", WORK, tag + ".frm"], cwd=WORK,
                       capture_output=True, text=True)
    res = {}
    for pt in parts:
        nm = "K%s" % ("".join(pt) or "0")
        f = os.path.join(WORK, "%s_%s.res" % (tag, nm))
        if not os.path.exists(f):
            raise RuntimeError("FORM failed for %s:\n%s" % (tag, r.stdout[-3000:] + r.stderr[-2000:]))
        txt = open(f).read().replace("\n", "").replace(" ", "")
        rhs = txt.split("=", 1)[1].rstrip(";")
        rhs = rhs.replace("^", "**")
        res[pt] = sp.sympify(rhs, locals={"ep": sp.Symbol('ep')})
    return res

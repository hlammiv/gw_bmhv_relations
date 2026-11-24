"""
Referee M7, step 2: hat averaging, Euclidean continuation, Forcer integrals, assembly.
Input fw/diagrams.json (rgen.py).  No worker code is used.
Conventions: iGamma computed with Minkowski PS rules; per loop  int d^dk/(2pi)^d = i/(16 pi^2) * [Forcer MSbar
integral, Euclidean, Q_E^2 = 1, e^{eps gamma}/pi^{d/2} per loop, zeta2 kept].  L = ln(Q_E^2) = ln(-p^2) restored
from (Q^2)^{-L eps}.  Normalization: one constant N fixed by the one-loop triangle = 4/3 at eps^0.
"""
import json
import pickle
import os
import re
import subprocess
import sys
import time

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from havg import average, T11, T12, T22, D as DIM   # own module

FW = os.path.join(HERE, "fw", os.environ.get("REFM7_KIN", "main"))
FORM = os.path.expanduser("~/opt/form/bin/form")
FORCER = os.path.expanduser("~/opt/src/forcer")
HDR = open(os.path.join(HERE, "..", "trackM4", "form_hdr.txt")).read().strip()
# (small-buffer header as is: FORM must start under ulimit -v 2 GB)

kk, kl, ll, kp, lp, pp = sp.symbols("kk kl ll kp lp pp")
H11, H12, H22, KB2, KBL, LB2 = sp.symbols("H11 H12 H22 KB2 KBL LB2")
om, ep, Lg = sp.symbols("om ep L")
X = sp.symbols("X1:9")
z2, z3, z4, z5, z6, z7 = sp.symbols("z2 z3 z4 z5 z6 z7")
DOTS = {"kb.kb": "KB2", "kb.lb": "KBL", "lb.kb": "KBL", "lb.lb": "LB2", "p.kb": "kp", "kb.p": "kp",
        "p.lb": "lp", "lb.p": "lp", "k.k": "kk", "k.l": "kl", "l.k": "kl", "l.l": "ll", "k.p": "kp", "p.k": "kp",
        "l.p": "lp", "p.l": "lp", "p.p": "pp"}
LOC = {str(s): s for s in [kk, kl, ll, kp, lp, pp, KB2, KBL, LB2, om, DIM] + list(X)}


def parse(num):
    if num in (None, "", "0"):
        return sp.Integer(0)
    s = re.sub(r"\b([a-z]+)\.([a-z]+)\b", lambda m: DOTS[m.group(0)], num)
    s = s.replace("^", "**").replace("dim", "dim")
    return sp.sympify(s, locals=dict(LOC, I=sp.I))


def hat_average(expr):
    e = sp.expand(expr.subs({KB2: kk - H11, KBL: kl - H12, LB2: ll - H22}))
    P = sp.Poly(e, H11, H12, H22)
    out = 0
    tsub = {T11: kk - kp**2/pp, T12: kl - kp*lp/pp, T22: ll - lp**2/pp}
    for (a, b, c), coef in P.terms():
        out += coef*average(a, b, c).subs(tsub)
    return sp.expand(out)


def euclid(expr):
    """Minkowski dots -> -Euclidean dots, pp_E = 1, X_j (1/q_M^2) -> -1/q_E^2."""
    sub = {kk: -kk, kl: -kl, ll: -ll, kp: -kp, lp: -lp, pp: -1}
    sub.update({x: -x for x in X})
    return sp.expand(expr.subs(sub, simultaneous=True))


def vec_lin(s):
    """'-Q + p1' -> dict name->coef."""
    e = sp.sympify(s, locals={"Q": sp.Symbol("Q")} | {"p%d" % i: sp.Symbol("p%d" % i) for i in range(1, 12)})
    return {str(v): e.coeff(v) for v in e.free_symbols}


def dotstr(a, b):
    terms = []
    for n1, c1 in a.items():
        for n2, c2 in b.items():
            terms.append("(%s)*%s.%s" % (c1*c2, n1, n2))
    return "(" + "+".join(terms) + ")"


def integrand_string(d, mono, xpow):
    """Forcer integrand for monomial kk^a kl^b ll^c kp^e lp^f times extra powers from X factors."""
    vk = vec_lin(d["kl"]["k"])
    vl = vec_lin(d["kl"]["l"]) if "l" in d["kl"] else {}
    vq = {"Q": 1}
    a, b, c, e, f = mono
    parts = []
    parts += [dotstr(vk, vk)]*a + [dotstr(vk, vl)]*b + [dotstr(vl, vl)]*c + [dotstr(vk, vq)]*e + [dotstr(vl, vq)]*f
    pw = list(d["power"])
    for j, n in xpow.items():
        g = d["gmom"].index(j)           # first group carrying momentum class j
        pw[g] += n
    den = "*".join("1/p%d.p%d^%d" % (g + 1, g + 1, n) for g, n in enumerate(pw) if n)
    num = "*".join(parts) if parts else "1"
    return "%s*%s*%s" % (num, den, d["vx"])


def main():
    t0 = time.time()
    diags = json.load(open(os.path.join(FW, sys.argv[1] if len(sys.argv) > 1 else "diagrams.json")))
    PK = os.path.join(FW, "prep.pkl")
    if os.path.exists(PK):
        ints, dexp = pickle.load(open(PK, "rb"))
        diags_iter = []
    else:
        diags_iter = diags
        ints = {}          # forcer string -> name
        dexp = {}          # label -> list of (coef(dim,om), intname), plus variant
    for d in diags_iter:
        if d["vx"] is None:
            continue
        for which in ("num", "numD"):
            if d.get(which) is None:
                continue
            e = parse(d[which])
            e = euclid(hat_average(e))
            # propagator signs: every Minkowski denominator 1/q^2 -> -1/q_E^2
            sgn = (-1)**sum(d["power"])
            e = sp.expand(sgn*e)
            P = sp.Poly(e, kk, kl, ll, kp, lp, *X)
            terms = []
            for mon, coef in P.terms():
                mono = mon[:5]
                xpow = {j: n for j, n in enumerate(mon[5:]) if n}
                s = integrand_string(d, mono, xpow)
                if s not in ints:
                    ints[s] = "I%d" % (len(ints) + 1)
                terms.append((coef, ints[s]))
            dexp[(d["label"], which)] = terms
    print("distinct integrals:", len(ints), " prep %.0f s" % (time.time() - t0), flush=True)
    pickle.dump((ints, dexp), open(PK, "wb"))
    # ---------------- Forcer, in chunks; integrals tagged by spectator symbols in one expression per chunk
    symb = dict(ep=ep, z2=z2, z3=z3, z4=z4, z5=z5, z6=z6, z7=z7)
    items = list(ints.items())
    IV = {}
    CH = 800
    for c0 in range(0, len(items), CH):
        chunk = items[c0:c0 + CH]
        tags = ["t%s" % nm[1:] for s_, nm in chunk]
        L = [HDR, "#include- forcer.h", "S %s;" % ",".join(tags), "L F ="]
        for (s_, nm), tg in zip(chunk, tags):
            L.append("  + %s*%s" % (tg, s_))
        L += [";", "#call Forcer(msbarexpand=4,keepzeta2)", "B %s;" % ",".join(tags), ".sort"]
        L += ["L R%s = F[%s];" % (tg[1:], tg) for tg in tags]
        L += [".sort", "Drop F;", "Format Mathematica;", "Format nospaces;", "Print;", ".end"]
        src = os.path.join(FW, "ints_%d.frm" % (c0//CH))
        cpk = os.path.join(FW, "ints_%d.pkl" % (c0//CH))
        if os.path.exists(cpk):
            IV.update(pickle.load(open(cpk, "rb")))
            continue
        open(src, "w").write("\n".join(L) + "\n")
        out = subprocess.run([FORM, "-q", "-p", FORCER, src], cwd=FW, capture_output=True, text=True)
        if out.returncode != 0:
            print(out.stdout[-5000:])
            raise RuntimeError("Forcer failed")
        val, cur = {}, None
        for line in out.stdout.splitlines():
            st = line.strip()
            if not st or st.startswith("Time") or "Terms in output" in st or "Bytes used" in st:
                cur = None if not st else cur
                continue
            m = re.match(r"^R(\d+)=(.*)$", st)
            if m:
                cur = "I" + m.group(1); val[cur] = m.group(2)
            elif cur:
                val[cur] += st
        part = {}
        for (s_, nm), tg in zip(chunk, tags):
            v = val.get(nm, "0").rstrip(";")
            part[nm] = sp.expand(sp.sympify(v.replace("^", "**"), locals=symb))
        IV.update(part)
        pickle.dump(part, open(cpk, "wb"))
        print("  chunk", c0//CH, "done %.0f s" % (time.time() - t0), flush=True)
    for nm in ints.values():
        IV.setdefault(nm, sp.Integer(0))
    print("Forcer done %.0f s" % (time.time() - t0), flush=True)
    IVd = {}
    for nm, v in IV.items():
        v = sp.expand(v)
        IVd[nm] = {j: v.coeff(ep, j) for j in range(-4, 6) if v.coeff(ep, j) != 0}
    cache = {}

    def cser(coef):
        if coef not in cache:
            c = sp.series(sp.together(coef.subs(DIM, 4 - 2*ep)), ep, 0, 5).removeO()
            c = sp.expand(c)
            cache[coef] = {j: c.coeff(ep, j) for j in range(0, 5) if c.coeff(ep, j) != 0}
            assert all(c.coeff(ep, j) == 0 for j in range(-6, 0))
        return cache[coef]
    # ---------------- assembly
    res = {}
    for d in diags:
        lab = d["label"]
        if d["vx"] is None:
            res[(lab, "num")] = sp.Integer(0)
            continue
        nloop = 1 if d["cls"] == 0 else 2
        # prefactor: (-1) loop x (i)^{nfv} x (i)^{nfp} x (-i)^{ngp} x (-i)^{n4} x (i)^{nloop} x sym x (i)^{nkin}
        pref = (-1)*sp.I**d["nfv"]*sp.I**d["nfp"]*(-sp.I)**d["ngp"]*(-sp.I)**d["n4"]*sp.I**nloop \
            * sp.Rational(d["sym"])*sp.I**d["nkin"]
        for which in ("num", "numD"):
            if (lab, which) not in dexp:
                continue
            top = 2 if nloop == 1 else 1          # keep powers ep^j, j < top
            acc = {}
            for coef, nm in dexp[(lab, which)]:
                cs = cser(coef)
                for i, ci in cs.items():
                    for j, ij in IVd[nm].items():
                        if i + j < top:
                            acc[i + j] = acc.get(i + j, 0) + ci*ij
            ex = sp.series(sp.exp(-nloop*ep*Lg), ep, 0, 6).removeO()
            exd = {j: ex.coeff(ep, j) for j in range(6)}
            ser = 0
            for i, ci in acc.items():
                for j, ej in exd.items():
                    if i + j < top:
                        ser += sp.expand(ci*ej)*ep**(i + j)
            res[(lab, which)] = sp.expand(pref*ser)
    print("assembly done %.0f s" % (time.time() - t0), flush=True)
    xi = sp.Symbol("xi")
    one = sum(res[(d["label"], "num")] for d in diags if d["label"].startswith("T"))
    kin = sum(res[(d["label"], "num")] for d in diags if d["label"].startswith("KIN"))
    kinD = sum(res[(d["label"], "numD")] for d in diags if d["label"].startswith("KIN"))
    N = sp.Rational(4, 3)/sp.limit(one, ep, 0)
    one_n = sp.expand(N*one); kin_n = sp.expand(N*kin); kinD_n = sp.expand(N*kinD)
    print("N =", N)
    print("one loop (normalized):", sp.collect(one_n, ep))
    print("kinetic insertions, unit, chiral (psibar dbar P_R psi):", sp.collect(kin_n, ep))
    print("kinetic insertions, unit, Dirac (psibar dbar psi):     ", sp.collect(kinD_n, ep))

    def trunc(e, order=0):
        e = sp.expand(e)
        return sp.expand(sum(e.coeff(ep, j)*ep**j for j in range(-3, order + 1)))
    rows = {}
    for c in (1, 2, 3, 4):
        r2 = r_A = 0
        rf = [0]*len(diags[0]["fparts"])
        for d in diags:
            if d["cls"] != c:
                continue
            v = res[(d["label"], "num")]
            al = sp.Rational(d["alpha"][0]) + sp.I*sp.Rational(d["alpha"][1])
            be = sp.Rational(d["beta"][0]) + sp.I*sp.Rational(d["beta"][1])
            r2 += al*v; r_A += be*v
            for i, fp in enumerate(d["fparts"]):
                rf[i] += (sp.Rational(fp[0]) + sp.I*sp.Rational(fp[1]))*v
        r2 = trunc(sp.expand(N*r2).subs(om, 1 - xi)); r_A = trunc(sp.expand(N*r_A).subs(om, 1 - xi))
        rf = [sp.simplify(trunc(sp.expand(N*x))) for x in rf]
        rows[c] = (r2, r_A)
        w = sp.Symbol("w")
        print("class %d  C2 part: %s" % (c, sp.collect(sp.expand(r2.subs(xi, 1 - w)), [w, ep])))
        print("class %d  CA part: %s" % (c, sp.collect(sp.expand(r_A.subs(xi, 1 - w)), [w, ep])))
        print("class %d  f parts (all reps, must vanish): %s" % (c, rf))
    sct2 = trunc(sp.expand((-xi/ep)*(3*one_n + kin_n)))
    fct2 = trunc(sp.expand(((5 + xi)/6)*kin_n))
    fct2D = trunc(sp.expand(((5 + xi)/6)*kinD_n))
    sctA = trunc(sp.expand((-(3 + xi)/(4*ep))*3*one_n))
    print("C2 singular c.t.:", sp.collect(sct2, ep), "  finite c.t. (chiral):", fct2, "  finite c.t. (Dirac):", fct2D)
    print("CA singular vertex c.t.:", sp.collect(sctA, [ep, Lg]))
    tot2 = sp.simplify(sum(rows[c][0] for c in rows) + sct2 + fct2)
    tot2D = sp.simplify(sum(rows[c][0] for c in rows) + sct2 + fct2D)
    totA = sp.expand(sum(rows[c][1] for c in rows) + sctA)
    print("TOTAL kappa_2 (chiral finite c.t.):", sp.factor(tot2))
    print("TOTAL kappa_2 (Dirac finite c.t. variant):", sp.factor(tot2D))
    print("TOTAL kappa_A:", sp.collect(totA, [ep, Lg, xi]))
    print("z2 check (must not appear):", [s for s in (tot2, totA) if s.has(z2)])
    print("time %.0f s" % (time.time() - t0))


if __name__ == "__main__":
    main()

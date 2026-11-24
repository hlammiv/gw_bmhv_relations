"""Referee J5, TrY^6 part: one outer Weyl loop with E1, E2 and nph internal photons (no inner loop).
Same rules and normalisation as eng.py.  seq: e.g. ["E1","0a","E2","1a","0b","1b"]; photon j carries v_{2+j},
leaves at 'ja', enters at 'jb'.  ins: list of outer segments with a kinetic insertion qbar^2/q^2 (BMHV only)."""
import os, subprocess, json, itertools, sympy as sp
import eng
from eng import ep, cc, FW, FORM, FORCER, HDR, add


def orderings(nph):
    labs = ["E2"] + ["%d%s" % (j, s) for j in range(nph) for s in "ab"]
    seen, out = set(), []
    for perm in itertools.permutations(labs):
        seq = ("E1",) + perm
        best = None
        for pj in itertools.permutations(range(nph)):
            for sw in itertools.product("01", repeat=nph):
                img = []
                for v in seq:
                    if v[0] == "E": img.append(v)
                    else:
                        j = int(v[0]); s = v[1]
                        if sw[j] == "1": s = "b" if s == "a" else "a"
                        img.append("%d%s" % (pj[j], s))
                img = tuple(img)
                if best is None or img < best: best = img
        if best not in seen:
            seen.add(best); out.append(list(best))
    return out


def program(scheme, seq, ins=()):
    bm = scheme == "BMHV"
    n = len(seq); nph = (n - 2) // 2
    infl = {"E1": {"Q": 1}, "E2": {"Q": -1}}
    for j in range(nph):
        infl["%da" % j] = {"v%d" % (2 + j): -1}; infl["%db" % j] = {"v%d" % (2 + j): 1}
    p = {n: {"v1": 1}}; cur = {"v1": 1}
    for i in range(1, n + 1):
        cur = add(cur, infl[seq[i - 1]])
        if i < n: p[i] = cur
        else: assert cur == {"v1": 1}
    fv = {"v1": "p%d" % n, "Q": "Q"}
    for j in range(nph): fv["v%d" % (2 + j)] = "p%d" % (n + 1 + j)
    nm = {"v1": "v1", "v2": "v2", "v3": "v3", "Q": "kb"} if bm else fv

    def sl(m):
        return "(" + "+".join("(%d)*g_(1,%s)" % (c, nm[k]) for k, c in sorted(m.items())) + ")"

    def dot(m):
        return "(" + "+".join("(%d)*%s.%s" % (ca * cb, nm[a], nm[b]) for a, ca in m.items() for b, cb in m.items()) + ")"
    exprs = {}
    for proj in "AB":
        f = []
        for i in range(1, n + 1):
            v = seq[i - 1]
            if v[0] == "E": f.append("g_(1,mu)" if proj == "A" else "g_(1,%s)" % nm["Q"])
            else: f.append("g_(1,i%s)" % v)
            f.append(sl(p[i]))
        e = "1/2*" + "*".join(f)
        for j in range(nph):
            K = nm["v%d" % (2 + j)]
            e += "*(d_(i%da,i%db)-cc*%s(i%da)*%s(i%db)*iK%d)" % (j, j, K, j, K, j, j)
        for s in ins:
            e += "*" + dot(p[s])
        exprs[proj] = e + "*VXD"
    pw = {i: 1 for i in range(1, n + 1)}
    for s in ins: pw[s] += 1
    vx = []
    for i in range(1, n + 1):
        v = seq[i - 1]; prev = i - 1 if i > 1 else n
        if v[0] == "E": third = "Q" if v == "E1" else "-Q"
        else: third = ("-" if v[1] == "a" else "") + "p%d" % (n + 1 + int(v[0]))
        vx.append("vx(p%d,-p%d,%s)" % (prev, i, third))
    den = "*".join("1/p%d.p%d^%d" % (i, i, k) for i, k in pw.items())
    for j in range(nph): den += "*1/p%d.p%d" % (n + 1 + j, n + 1 + j)
    idx = ["mu"] + ["i%d%s" % (j, s) for j in range(nph) for s in "ab"]
    o = [h.replace("WorkSpace 10M", "WorkSpace 40M") for h in HDR] + ["#include- forcer.h", "S cc,iK0,iK1,VXD,DD;"]
    if bm:
        o += ["V v1,v2,v3,kb;", "S X1,X2,X3,L11,L12,L13,L22,L23,L33,h11,h12,h13,h22,h23,h33,T11,T12,T13,T22,T23,T33;",
              "I " + ",".join(x + "=4" for x in idx) + ";", open(os.path.join(FW, "hm5.txt")).read()]
    else:
        o += ["Dimension DD;", "I " + ",".join(idx) + ";", "Dimension 4;"]
    for pr in "AB":
        o.append("L E%s = %s;" % (pr, exprs[pr]))
    if bm:
        o += ["trace4,1;", "contract;", ".sort", "PolyRatFun rat;"]
        for i in range(1, 4):
            for j in range(i, 4):
                o.append("id v%d.v%d = L%d%d - h%d%d;" % (i, j, i, j, i, j))
            o.append("id v%d.kb = X%d;" % (i, i))
        o += ["id kb.kb = 1;", ".sort", "multiply h11*h12*h13*h22*h23*h33;",
              "id h11^n1?*h12^n2?*h13^n3?*h22^n4?*h23^n5?*h33^n6? = HM(n1-1,n2-1,n3-1,n4-1,n5-1,n6-1);", ".sort"]
        for i in range(1, 4):
            for j in range(i, 4):
                o.append("id T%d%d = L%d%d - X%d*X%d;" % (i, j, i, j, i, j))
        for i in range(1, 2 + nph):
            for j in range(i, 2 + nph):
                o.append("id L%d%d = %s.%s;" % (i, j, fv["v%d" % i], fv["v%d" % j]))
            o.append("id X%d = %s.Q;" % (i, fv["v%d" % i]))
    else:
        o += ["tracen,1;", "contract;", ".sort", "PolyRatFun rat;", "id DD = rat(4-2*ep,1);", "id Q.Q = 1;"]
    for j in range(nph):
        o.append("id iK%d = 1/p%d.p%d;" % (j, n + 1 + j, n + 1 + j))
    L = 1 + nph
    o += ["id VXD = %s*%s;" % (den, "*".join(vx)), ".sort", "PolyRatFun;",
          "#call Forcer(msbarexpand=%d,keepzeta2)" % (4 if L == 3 else 5), "B ep,cc;", ".sort", "Format nospaces;", "Format 255;"]
    return o


def run(tag, scheme, seq, ins=()):
    cache = os.path.join(FW, tag + ".json")
    if os.path.exists(cache):
        d = json.load(open(cache)); return sp.sympify(d["FT"]), sp.sympify(d["B"])
    o = program(scheme, seq, ins)
    for pr in "AB":
        o.append('#write <%s_%s.res> "(%%E)", E%s' % (tag, pr, pr))
    o.append(".end")
    open(os.path.join(FW, tag + ".frm"), "w").write("\n".join(o))
    r = subprocess.run([FORM, "-p", FORCER, "-q", "-t", FW, tag + ".frm"], cwd=FW, capture_output=True, text=True)
    val = {}
    for pr in "AB":
        fn = os.path.join(FW, "%s_%s.res" % (tag, pr))
        if not os.path.exists(fn):
            raise RuntimeError(tag + "\n" + r.stdout[-3000:] + r.stderr[-1000:])
        txt = open(fn).read().replace("\n", "").replace(" ", "").replace("\\", "").replace("^", "**")
        val[pr] = sp.sympify(txt, locals={"ep": ep, "cc": cc})
        os.remove(fn)
    if scheme == "BMHV":
        FT = sp.expand((val["A"] - val["B"]) / 3)
    else:
        FT = sp.expand(sp.series(sp.expand(val["A"] - val["B"]) / (3 - 2 * ep), ep, 0, 3).removeO())
    json.dump({"FT": str(FT), "B": str(val["B"])}, open(cache, "w"))
    return FT, val["B"]

"""
Referee code for J13 (independent of calc/trackJ13; no worker imports).
Graphs are built by inserting the zero-momentum operator into every fermion propagator of a
'base' graph (self-energy / vacuum-polarization type), so that the graph count is an independent check.
Euclidean QED: S(k) = -i kslash/k^2, vertex -i gamma_a, photon (d_ab - eta k_a k_b/k^2)/k^2, -1 per loop.
usage: python3 -I ref.py CLASS     (results cached in res/CLASS.json)
"""
import itertools, json, os, subprocess, sys
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
FORM = os.path.expanduser("~/opt/form/bin/form")
FORCER = os.path.expanduser("~/opt/src/forcer")
FW = os.path.join(HERE, "fw")
RES = os.path.join(HERE, "res")
HDR = open(os.path.join(HERE, "..", "trackM4", "form_hdr.txt")).read().strip()
ep, eta = sp.symbols("ep eta")

OPS = {"A": "e_(mu,jj1,jj2,jj3)*g_(%d,jj1,jj2,jj3)", "V": "g_(%d,mu)"}


class G:
    """strings: list of (closed, [vertices in matrix order]); fermion edge i of a string runs from
    vertex i+1 to vertex i (momentum along the arrow).  phot: list of (u, v) (momentum u -> v).
    ext: {vertex: '+Q' / '-Q'} external momentum flowing INTO the vertex.
    ins: (string index, edge index, op) operator insertion at zero momentum in that edge, or None.
    kv: name of the K vertex (two photon edges: one in, one out), or None."""

    def __init__(self, strings, phot, ext, vidx, ins=None, kv=None, fac="1"):
        self.strings, self.phot, self.ext, self.vidx = strings, phot, ext, vidx
        self.ins, self.kv, self.fac = ins, kv, fac

    def form(self, projs, depth):
        mom, n = {}, 0
        vin = {}
        def add(v, s):
            vin.setdefault(v, []).append(s)
        fe = {}
        for si, (closed, seq) in enumerate(self.strings):
            m = len(seq)
            for i in range(m if closed else m - 1):
                n += 1
                fe[(si, i)] = "p%d" % n
                add(seq[i], "p%d" % n)
                add(seq[(i + 1) % m], "-p%d" % n)
        pe = {}
        kmom = None
        for k, (u, v) in enumerate(self.phot):
            if self.kv is not None and u == self.kv:
                # photon leaving K carries the same momentum as the one entering it (q = 0)
                kin = [kk for kk, (a, b) in enumerate(self.phot) if b == self.kv][0]
                if kin in pe:
                    pe[k] = pe[kin]
                else:
                    n += 1
                    pe[k] = pe[kin] = "p%d" % n
                add(v, pe[k])
                continue
            if k not in pe:
                n += 1
                pe[k] = "p%d" % n
            if v != self.kv:
                add(v, pe[k])
            add(u, "-" + pe[k])
        for v, q in self.ext.items():
            add(v, q.lstrip("+"))
        power = {}
        for key, s in fe.items():
            power[s] = power.get(s, 0) + 1
        if self.ins:
            power[fe[(self.ins[0], self.ins[1])]] += 1
        for k, s in pe.items():
            power[s] = power.get(s, 0) + 1
        terms = [self.fac]
        nloops = 0
        for si, (closed, seq) in enumerate(self.strings):
            li = si + 1
            if closed:
                terms.append("(-1)")
            m = len(seq)
            el = []
            for i in range(m):
                v = seq[i]
                el.append("(-i_)*g_(%d,%s)" % (li, self.vidx[v]))
                if closed or i < m - 1:
                    s = fe[(si, i)]
                    el.append("(-i_)*g_(%d,%s)" % (li, s))
                    if self.ins and self.ins[0] == si and self.ins[1] == i:
                        el.append(OPS[self.ins[2]] % li)
                        el.append("(-i_)*g_(%d,%s)" % (li, s))
            terms.append("*".join(el))
        for k, (u, v) in enumerate(self.phot):
            s = pe[k]
            a = self.vidx[u] if u != self.kv else "kkb"
            b = self.vidx[v] if v != self.kv else "kka"
            terms.append("(d_(%s,%s)-eta*%s(%s)*%s(%s)/%s.%s)" % (a, b, s, a, s, b, s, s))
        if self.kv is not None:
            if self.phot:
                kin = [kk for kk, (a, b) in enumerate(self.phot) if b == self.kv][0]
                # legs: (kka, incoming kk1 = r), (kkb, incoming kk2 = -r):  4 i eps(mu,kka,rhoK,kkb) (kk2-kk1)_rho
                terms.append("4*i_*e_(mu,kka,rhoK,kkb)*(-2)*%s(rhoK)" % pe[kin])
            else:
                terms.append("4*i_*e_(mu,mu1,rhoK,mu2)*(-2)*Q(rhoK)")
        den = "*".join("1/%s.%s^%d" % (s, s, w) for s, w in sorted(power.items()))
        vxs = "*".join("vx(%s)" % ",".join(m) for v, m in vin.items() if v != self.kv or True)
        idx = sorted(set(self.vidx.values()) | {"mu", "mu1", "mu2", "jj1", "jj2", "jj3", "kk1", "kk2", "kk3",
                                                "kka", "kkb", "rhoK", "nuP"})
        out = [HDR, "#include- forcer.h", "S D,eta,PPI,VXDEN;", "Dimension D;", "I %s;" % ",".join(idx)]
        for pn, pr in projs.items():
            out.append("L %s = %s*(%s)*VXDEN;" % (pn, "*".join(terms), pr))
        for li in range(len(self.strings), 0, -1):
            out.append("tracen,%d;" % li)
        out += ["contract;", "id PPI = 1/Q.Q;", "id D = 4-2*ep;", ".sort"]
        if power:
            out += ["id VXDEN = %s*%s;" % (den, vxs), ".sort", "#call Forcer(msbarexpand=%d,keepzeta2)" % depth]
        else:
            out += ["id VXDEN = 1;", ".sort"]
        out += ["id Q.Q = 1;", "B ep,eta;", ".sort"]
        for pn in projs:
            out.append('#write <OUT_%s.res> "(%%E)", %s' % (pn, pn))
        out.append(".end")
        return "\n".join(out)


def parse(txt):
    txt = txt.replace("\n", "").replace(" ", "").replace("^", "**")
    loc = {"ep": ep, "eta": eta, "z2": sp.pi**2/6, "z3": sp.zeta(3), "z4": sp.pi**4/90,
           "z5": sp.zeta(5), "z6": sp.pi**6/945, "z7": sp.zeta(7), "i_": sp.I}
    e = sp.sympify(txt, locals=loc)
    assert e.free_symbols <= {ep, eta}, e.free_symbols
    return sp.expand(e)


def runform(prog, tag, pnames):
    fn = os.path.join(FW, tag + ".frm")
    prog = prog.replace("OUT_", tag + "_")
    open(fn, "w").write(prog)
    r = subprocess.run([FORM, "-q", "-p", FORCER, "-t", FW, tag + ".frm"], cwd=FW,
                       capture_output=True, text=True, stdin=subprocess.DEVNULL)
    res = {}
    for pn in pnames:
        f = os.path.join(FW, "%s_%s.res" % (tag, pn))
        if not os.path.exists(f):
            raise RuntimeError("FORM failed %s\n%s" % (tag, (r.stdout + r.stderr)[-2000:]))
        res[pn] = parse(open(f).read())
        os.remove(f)
    return res


PG = {"PG": "e_(mu,mu1,mu2,nuP)*Q(nuP)"}
PA = {"P1": "e_(mu,kk1,kk2,kk3)*g_(1,kk3,kk2,kk1)", "P2": "Q(mu)*e_(Q,kk1,kk2,kk3)*g_(1,kk3,kk2,kk1)*PPI"}
PV = {"P1": "g_(1,mu)", "P2": "Q(mu)*g_(1,Q)*PPI"}
PS = {"PS": "g_(1,Q)*PPI"}


def photon_bases(kind):
    """closed loop with external photons A1 (+Q), A2 (-Q); kind: 'L1','L2','VP'."""
    out = []
    if kind == "L1":
        out.append(([(True, ["A1", "A2"])], [], {"A1": "mu1", "A2": "mu2"}))
    else:
        for perm in itertools.permutations(["A2", "x", "y"]):
            if perm.index("x") > perm.index("y"):
                continue
            seq = ["A1"] + list(perm)
            vi = {"A1": "mu1", "A2": "mu2", "x": "aa1", "y": "aa2"}
            if kind == "L2":
                out.append(([(True, seq)], [("x", "y")], vi))
            else:
                vi2 = dict(vi, u="aa3", w="aa4")
                out.append(([(True, seq), (True, ["u", "w"])], [("x", "u"), ("w", "y")], vi2))
    return out


def graphs(cls):
    gs = []
    extA = {"A1": "+Q", "A2": "-Q"}
    if cls in ("L1", "L2", "VP"):
        for strings, phot, vi in photon_bases(cls):
            for e in range(len(strings[0][1])):
                gs.append((G(strings, phot, extA, vi, ins=(0, e, "A")), PG))
    elif cls == "LbL":
        for perm in itertools.permutations(["A2", "y0", "y1"]):
            vi = {"A1": "mu1", "A2": "mu2", "x0": "aa1", "x1": "aa2", "y0": "aa3", "y1": "aa4"}
            strings = [(True, ["x0", "x1"]), (True, ["A1"] + list(perm))]
            gs.append((G(strings, [("x0", "y0"), ("x1", "y1")], extA, vi, ins=(0, 0, "A")), PG))
    elif cls == "R0":
        gs.append((G([], [], {}, {}, kv="K"), PG))
    elif cls == "R2":
        for perm in itertools.permutations(["A2", "y0", "y1"]):
            vi = {"A1": "mu1", "A2": "mu2", "y0": "aa3", "y1": "aa4"}
            gs.append((G([(True, ["A1"] + list(perm))], [("y0", "K"), ("K", "y1")], extA, vi, kv="K",
                         fac="(1/2)"), PG))
    elif cls[:2] in ("Q1", "Q2", "Qf", "S1", "S2", "Sf", "T0"):
        op = cls[2] if cls[0] == "Q" else None
        vi = {"a": "aa1", "b": "aa2", "c": "aa3", "d": "aa4", "u": "aa5", "w": "aa6"}
        if cls[1] == "1":
            bases = [([(False, ["a", "b"])], [("a", "b")], {"a": "-Q", "b": "+Q"})]
        elif cls[1] == "2":
            bases = [([(False, ["a", "b", "c", "d"])], ph, {"a": "-Q", "d": "+Q"})
                     for ph in ([("a", "d"), ("b", "c")], [("a", "c"), ("b", "d")])]
        elif cls[1] == "f":
            bases = [([(False, ["a", "b"]), (True, ["u", "w"])], [("a", "u"), ("w", "b")],
                      {"a": "-Q", "b": "+Q"})]
        for strings, phot, ext in bases:
            if op:
                for e in range(len(strings[0][1]) - 1):
                    gs.append((G(strings, phot, ext, vi, ins=(0, e, op)), PA if op == "A" else PV))
            else:
                gs.append((G(strings, phot, ext, vi), PS))
    elif cls == "PSq":   # pure singlet: J on a closed loop, two photons to the open line
        vi = {"a": "aa1", "b": "aa2", "u": "aa5", "w": "aa6"}
        for e in (0, 1):
            gs.append((G([(False, ["a", "b"]), (True, ["u", "w"])], [("u", "a"), ("w", "b")],
                         {"a": "-Q", "b": "+Q"}, vi, ins=(1, e, "A")), PA))
    return gs


TREE = r"""
S D,PPI; Dimension D; V Q; I mu,jj1,jj2,jj3,kk1,kk2,kk3;
L AP1 = e_(mu,jj1,jj2,jj3)*g_(1,jj1,jj2,jj3)*e_(mu,kk1,kk2,kk3)*g_(1,kk3,kk2,kk1);
L AP2 = e_(mu,jj1,jj2,jj3)*g_(1,jj1,jj2,jj3)*Q(mu)*e_(Q,kk1,kk2,kk3)*g_(1,kk3,kk2,kk1)*PPI;
L VP1 = g_(1,mu)*g_(1,mu);
L VP2 = g_(1,mu)*Q(mu)*g_(1,Q)*PPI;
L SPS = g_(1,Q)*g_(1,Q)*PPI;
tracen,1; contract; id PPI = 1/Q.Q; id D = 4-2*ep; id Q.Q = 1; .sort
#write <OUT_AP1.res> "(%E)", AP1
#write <OUT_AP2.res> "(%E)", AP2
#write <OUT_VP1.res> "(%E)", VP1
#write <OUT_VP2.res> "(%E)", VP2
#write <OUT_SPS.res> "(%E)", SPS
.end
"""


def get(cls, depth=6):
    f = os.path.join(RES, cls + ".json")
    if os.path.exists(f):
        d = json.load(open(f))
        return {k: sp.sympify(v, locals={"ep": ep, "eta": eta}) for k, v in d["tot"].items()}, d["n"]
    if cls == "TREE":
        r = runform(HDR + "\nS ep;\n" + TREE, "TREE", ["AP1", "AP2", "VP1", "VP2", "SPS"])
        json.dump({"n": 1, "tot": {k: str(v) for k, v in r.items()}}, open(f, "w"))
        return r, 1
    gs = graphs(cls)
    tot, each = {}, []
    for i, (g, projs) in enumerate(gs):
        r = runform(g.form(projs, depth), "%s_%02d" % (cls, i), list(projs))
        each.append({k: str(v) for k, v in r.items()})
        for k, v in r.items():
            tot[k] = sp.expand(tot.get(k, 0) + v)
    json.dump({"n": len(gs), "tot": {k: str(v) for k, v in tot.items()}, "each": each}, open(f, "w"))
    return tot, len(gs)


if __name__ == "__main__":
    for c in sys.argv[1:]:
        t, n = get(c)
        print(c, n, "graphs")
        for k, v in t.items():
            print("  ", k, "=", sp.collect(v, ep))
        sys.stdout.flush()

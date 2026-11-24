"""
J13 (a), (b): quark matrix elements <psi J^mu(q=0) psibar> in QED, Larin's prescription.
  NS: open-line graphs (J on the open line), axial (Larin E^mu) and vector (gamma^mu) insertion,
      one and two loops incl. the n_f vacuum-polarization graph  -> Z_5^ns, Z_MS^ns.
  PS: pure-singlet graphs (J on a closed loop, two photons to the open line), two loops.
usage: python3 -I quark.py run NS1|NS2|NSf|PS
"""
import itertools
import os
import re
import subprocess
import sys
import sympy as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gen import run, HDR, FORM, WORK  # noqa: E402

ep, eta = sp.symbols("ep eta")
Dd = sp.Symbol("D")

PA = {"P1": "e_(mu,kk1,kk2,kk3)*g_(LINE,kk3,kk2,kk1)",
      "P2": "Q(mu)*e_(Q,kk1,kk2,kk3)*g_(LINE,kk3,kk2,kk1)*PPINV"}
PV = {"P1": "g_(LINE,mu)", "P2": "Q(mu)*g_(LINE,Q)*PPINV"}


def one_pi(verts, lines, loops, phot):
    """1PI test: removing any single internal line must leave the graph connected."""
    edges = []
    for s in loops:
        n = len(s)
        edges += [(s[i], s[(i + 1) % n]) for i in range(n)]
    for s in lines:
        edges += [(s[i], s[i + 1]) for i in range(len(s) - 1)]
    edges += list(phot)
    V = set(verts)
    for k in range(len(edges)):
        rest = edges[:k] + edges[k + 1:]
        adj = {v: set() for v in V}
        for a, b in rest:
            adj[a].add(b)
            adj[b].add(a)
        seen, st = set(), [next(iter(V))]
        while st:
            x = st.pop()
            if x in seen:
                continue
            seen.add(x)
            st += list(adj[x] - seen)
        if seen != V:
            return False
    return True


def canon(seq):
    first = {}
    for i, s in enumerate(seq):
        if s[0] == "x" and s not in first:
            first[s] = i
    pairs = sorted(set(s[:2] for s in first))
    for p in pairs:
        if first[p + "a"] > first[p + "b"]:
            return False
    return sorted(pairs, key=lambda p: first[p + "a"]) == pairs


def mk(seq, phot, extra_loops=(), extra_verts=None, op="J"):
    V = {v: ("J" if v == "J" else "x") for v in seq}
    if extra_verts:
        V.update(extra_verts)
    ext = {seq[0]: "-Q", seq[-1]: "Q"}
    return {"verts": V, "lines": [seq], "loops": list(extra_loops), "phot": phot, "ext": ext,
            "op": op}


def graphs(cls):
    out = []
    if cls == "NS1":
        out.append(mk(["x0a", "J", "x0b"], [("x0a", "x0b")]))
    elif cls == "NS2":
        for perm in itertools.permutations(["J", "x0a", "x0b", "x1a", "x1b"]):
            seq = list(perm)
            if seq[0] == "J" or seq[-1] == "J" or not canon(seq):
                continue
            ph = [("x0a", "x0b"), ("x1a", "x1b")]
            if not one_pi(seq, [seq], [], ph):
                continue
            out.append(mk(seq, ph))
    elif cls == "NSf":
        out.append(mk(["x0a", "J", "x0b"], [("x0a", "y0a"), ("y0b", "x0b")],
                      extra_loops=[["y0a", "y0b"]], extra_verts={"y0a": "x", "y0b": "x"}))
    elif cls == "PS":
        for l in (["J", "y0", "y1"], ["J", "y1", "y0"]):
            out.append(mk(["x0a", "x1a"], [("y0", "x0a"), ("y1", "x1a")], extra_loops=[l],
                          extra_verts={"y0": "x", "y1": "x", "J": "J"}))
    return out


def run_cls(cls, ops=("A", "V")):
    gs = graphs(cls)
    tot = {}
    for o in ops:
        for i, g in enumerate(gs):
            g2 = dict(g)
            if o == "V":
                if cls == "PS":
                    continue
                g2["verts"] = dict(g["verts"])
                g2["verts"]["J"] = "JV"
            r = run(g2, "q%s_%s_%02d" % (cls, o, i), proj=PA if o == "A" else PV, msbar=6)
            for k, v in r.items():
                tot[(o, k)] = sp.expand(tot.get((o, k), 0) + v)
    return gs, tot


GRAM = r"""
S D,PPINV;
Dimension D;
V Q;
I mu,c1,c2,c3,b1,b2,b3;
L A11 = e_(mu,c1,c2,c3)*g_(2,c1,c2,c3)*e_(mu,b1,b2,b3)*g_(2,b3,b2,b1);
L A12 = Q(mu)*e_(Q,c1,c2,c3)*g_(2,c1,c2,c3)*PPINV*e_(mu,b1,b2,b3)*g_(2,b3,b2,b1);
L A21 = e_(mu,c1,c2,c3)*g_(2,c1,c2,c3)*Q(mu)*e_(Q,b1,b2,b3)*g_(2,b3,b2,b1)*PPINV;
L A22 = Q(mu)*e_(Q,c1,c2,c3)*g_(2,c1,c2,c3)*PPINV*Q(mu)*e_(Q,b1,b2,b3)*g_(2,b3,b2,b1)*PPINV;
L V11 = g_(2,mu)*g_(2,mu);
L V12 = Q(mu)*g_(2,Q)*PPINV*g_(2,mu);
L V21 = g_(2,mu)*Q(mu)*g_(2,Q)*PPINV;
L V22 = Q(mu)*g_(2,Q)*PPINV*Q(mu)*g_(2,Q)*PPINV;
tracen,2;
contract;
id PPINV = 1/Q.Q;
id Q.Q = 1;
.sort
#write <gramq.res> "A11 = (%E);", A11
#write <gramq.res> "A12 = (%E);", A12
#write <gramq.res> "A21 = (%E);", A21
#write <gramq.res> "A22 = (%E);", A22
#write <gramq.res> "V11 = (%E);", V11
#write <gramq.res> "V12 = (%E);", V12
#write <gramq.res> "V21 = (%E);", V21
#write <gramq.res> "V22 = (%E);", V22
.end
"""


def gram():
    """M[i][j] = P_i(basis_j); basis A: E1, E2; basis V: gamma^mu, Q^mu Qslash/Q^2."""
    f = os.path.join(WORK, "gramq.res")
    if os.path.exists(f):
        os.remove(f)
    open(os.path.join(WORK, "gramq.frm"), "w").write(HDR + "\n" + GRAM)
    subprocess.run([FORM, "-q", "gramq.frm"], cwd=WORK, capture_output=True, stdin=subprocess.DEVNULL)
    txt = open(f).read().replace("\n", "").replace(" ", "")
    M = {}
    for m in re.finditer(r"([AV]\d\d)=\((.*?)\);", txt):
        M[m.group(1)] = sp.factor(sp.sympify(m.group(2).replace("^", "**"), locals={"D": Dd}))
    # projector i applied to basis j : M[Xij] with i = projector index
    out = {}
    for X in "AV":
        out[X] = sp.Matrix([[M["%s%d%d" % (X, i, j)] for j in (1, 2)] for i in (1, 2)])
    return out


if __name__ == "__main__":
    if sys.argv[1] == "run":
        gs, tot = run_cls(sys.argv[2])
        print(sys.argv[2], len(gs), "graphs")
        for k, v in tot.items():
            print(k, sp.collect(v, ep))
    elif sys.argv[1] == "gram":
        print(gram())

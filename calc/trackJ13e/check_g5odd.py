"""
J13e referee revision 4: does the gamma5-odd (single-gamma5, Levi-Civita) part of the NDR projection traces contribute?

NDR mode of hvsplit.py: on the open line every projector is anticommuted to the right end (no trace, unambiguous),
then Tr[Pi P_R X (A + B g5)] is taken.  Running everything again with g5 -> -g5 (env J13E_G5FLIP=1) leaves the
gamma5-even part unchanged and flips the odd part; the difference / 2 is the odd part.  Expected: zero diagram by
diagram (a fully contracted 4-dim eps-scalar built from Q, lb1, lb2 alone vanishes).
Writes check_g5odd.out.
"""
import os, sys, subprocess, json
HERE = os.path.dirname(os.path.abspath(__file__))
CODE = r"""
import json, sys, sympy as sp
sys.path.insert(0, %r)
from diagrams import open_bare, open_pen_full, open_pen_tree, OPEN_TYPES
from hvsplit import eta
out = {}
for op in ("VLL", "SLR"):
    for p in ("PV", "PQ"):
        out["tree_%%s_%%s" %% (op, p)] = str(open_pen_tree(op, p, "NDR"))
    for t in OPEN_TYPES:
        for p in ("PV", "PQ", "P1", "P2", "P3", "P4", "P5"):
            out["bare_%%s_%%s_%%s" %% (op, t, p)] = str(open_bare(t, op, p, "NDR"))
        for p in ("PV", "PQ"):
            out["full_%%s_%%s_%%s" %% (op, t, p)] = str(open_pen_full(t, op, p, "NDR"))
print(json.dumps(out))
""" % HERE


def get(flip):
    env = dict(os.environ, J13E_G5FLIP=flip)
    r = subprocess.run([sys.executable, "-I", "-c", CODE], env=env, capture_output=True, text=True, cwd=HERE)
    if r.returncode:
        raise RuntimeError(r.stderr[-3000:])
    return json.loads(r.stdout.strip().split("\n")[-1])


if __name__ == "__main__":
    import sympy as sp
    a, b = get("0"), get("1")
    lines = ["J13e: gamma5-odd part of the NDR projection traces (orig - g5flipped)/2, open Q1 (VLL) and Qt5 (SLR)",
             "%d Green-function pieces (tree penguins, bare diagrams M0/M1 projections, full one-loop penguins)" % len(a)]
    nz = 0
    for k in sorted(a):
        d = sp.simplify((sp.sympify(a[k]) - sp.sympify(b[k])) / 2)
        if d != 0:
            nz += 1
            lines.append("  NONZERO %s: %s" % (k, d))
    lines.append("nonzero odd parts: %d of %d  (expected 0)" % (nz, len(a)))
    open(os.path.join(HERE, "check_g5odd.out"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))

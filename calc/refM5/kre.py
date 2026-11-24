"""
refM5 item (c): Kreimer's final reading prescription at q != 0 in the referee's own region pipeline,
reading leg E2 (the q leg), Feynman part, one and two loops.  Anticommuting-gamma5 scheme with the
gamma5 replaced at the reading slot by Chen's gamma5hat = -(i/24) eps_{a1..a4} g^{a1} g^{a2} g^{a3} g^{a4}
(D-dimensional eps, FORM tracen; NO 4-subset identity: plain FORM d-dimensional trace).
Slots (elements V1 S1 V2 S2 ..., element 2(i-1) = V_i, 2(i-1)+1 = S_i; slot s = gamma5hat placed before
element s): reading vertex V_i unscreened: slots 2(i-1) (+1/2) and 2(i-1)+1 (-1/2) [the sign is the
anticommutation past V_i]; screened (photon vertices on both sides): slots 2i+1 (-1/2) and 2(i-2) (+1/2).
Everything else as two_loop.py but numerators d-dimensional (no bar/hat split, no STEP 1).
"""
import os
import re
import sys
import two_loop as T

T_orig = {"H": T.prog_H, "S1": T.prog_S1, "S2": T.prog_S2}


def slots(seq):
    n = len(seq)
    i = seq.index("E2") + 1
    nxt, prv = seq[i % n], seq[(i - 2) % n]
    if {nxt, prv} == {"Pa", "Pb"}:
        return {(2*i + 1) % (2*n): "-1/2", (2*(i - 2)) % (2*n): "1/2"}
    return {2*(i - 1): "1/2", 2*(i - 1) + 1: "-1/2"}


def split_factors(st):
    """split the trace string 'f1*f2*...' at top-level '*'."""
    out, depth, cur = [], 0, ""
    for ch in st:
        if ch == "(":
            depth += 1
        elif ch == ")":
            depth -= 1
        if ch == "*" and depth == 0:
            out.append(cur); cur = ""
        else:
            cur += ch
    out.append(cur)
    return out


def kre_prog(seq, tag, reg):
    prog = T_orig[reg](seq, tag)
    if prog is None:
        return None
    lines = prog.split("\n")
    # locate the trace expression
    k = [j for j, l in enumerate(lines) if l.startswith("L P = (1/2)*")][0]
    body = lines[k][len("L P = (1/2)*"):]
    st, rest = body.split("*g5_(1)*", 1)
    fac = split_factors(st)
    assert len(fac) == 2*len(seq), (len(fac), seq)
    terms = []
    for s_, w in slots(seq).items():
        f = fac[s_:] + fac[:s_]          # cyclic: gamma5hat first
        terms.append("(%s)*G5H*%s" % (w, "*".join(f)))
    lines[k] = "L P = (%s)*%s" % ("+".join(terms), rest)
    lines[k] = lines[k].replace("G5H", "(-i_/24)*e_(a1,a2,a3,a4)*g_(1,a1,a2,a3,a4)")
    prog = "\n".join(lines)
    prog = prog.replace("I mu1=4,mu3=4,al=4;", "S D;\nDimension D;\nI mu1,mu3,al,a1,a2,a3,a4;")
    prog = prog.replace("trace4,1;\ncontract;", "tracen,1;\ncontract;\nid D = rat(4-2*ep,1);")
    # no bar/hat split: STEP 1 dot products are full, no sbar moments
    prog = re.sub(r"\+s(\d)(\d);", r";", prog)            # lb_i.lb_j = X X + Y Y (+ s_ij)  -> drop s_ij ...
    prog = prog.replace("+sll;", ";").replace("+slk;", ";").replace("+skk;", ";")
    # ... and restore the transverse part exactly: X X + Y Y + S with S = L - X X - Y Y  ==  L
    prog = re.sub(r"id (lb|kb)(\d)\.(lb|kb)(\d) = [^;]*;", lambda m: "id %s%s.%s%s = L%s%s;" % (
        m.group(1), m.group(2), m.group(3), m.group(4), m.group(2), m.group(4)), prog)
    prog = prog.replace("id lb.lb = Xl^2+Yl^2;", "id lb.lb = Lll;").replace("id lb.kb = Xl*Xk+Yl*Yk;", "id lb.kb = Llk;")
    prog = prog.replace("id kb.kb = Xk^2+Yk^2;", "id kb.kb = Lkk;")
    prog = prog.replace("B ep,", "B ep,").replace("PolyRatFun rat;", "PolyRatFun rat;")
    return prog


def piece(seq, reg):
    tag = "K_%s_%s" % ("".join(v[0] + v[1] for v in seq), reg)
    cache = os.path.join(T.WORK, tag + ".json")
    if os.path.exists(cache):
        return
    p = kre_prog(seq, tag, reg)
    res = "0" if p is None else T.run_form(tag, p)
    import json
    json.dump({"seq": seq, "reg": reg, "P": res}, open(cache, "w"))
    print(tag, "done", flush=True)


if __name__ == "__main__":
    L = int(sys.argv[1])
    regs = ["H", "S1"] + (["S2"] if L == 2 else [])
    for s in T.orderings(L):
        for reg in regs:
            piece(s, reg)

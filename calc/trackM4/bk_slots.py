# Referee scratch script (notes/referee_reading_kreimer_priorart.md §4), copied into calc/trackM4; reuses combine.py
import sys, io, contextlib
from fractions import Fraction
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
buf = io.StringIO()
with contextlib.redirect_stdout(buf):
    import combine as C
orig = C.presc_slots
def mine(name, seq):
    if name.startswith("one_"):
        _, side, v = name.split("_")
        f = C.after if side == "after" else C.before
        return {f(seq, v): Fraction(1)}
    if name == "bk4":   # average over internal vertices e1,e2,A,B, each Larin-like (before+after)/2
        out = {}
        for v in ("e1", "e2", "A", "B"):
            for f in (C.after, C.before):
                s = f(seq, v); out[s] = out.get(s, 0) + Fraction(1, 8)
        return out
    if name == "bk4after":
        out = {}
        for v in ("e1", "e2", "A", "B"):
            s = C.after(seq, v); out[s] = out.get(s, 0) + Fraction(1, 4)
        return out
    if name == "bk4before":
        out = {}
        for v in ("e1", "e2", "A", "B"):
            s = C.before(seq, v); out[s] = out.get(s, 0) + Fraction(1, 4)
        return out
    return orig(name, seq)
C.presc_slots = mine
for nm in ["one_after_e1", "one_before_e1", "one_after_e2", "one_before_e2", "one_after_A", "one_before_A",
           "one_after_B", "one_before_B", "one_after_e3", "one_before_e3", "bk4", "bk4after", "bk4before"]:
    C.show(2, C.d2, nm)

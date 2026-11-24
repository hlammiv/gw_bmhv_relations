# Referee scratch script (notes/referee_reading_kreimer_priorart.md §4), copied into calc/trackM4; reuses combine.py
import sys, io, contextlib
from fractions import Fraction
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
with contextlib.redirect_stdout(io.StringIO()):
    import combine as C
orig = C.presc_slots
def mine(name, seq):
    if name == "uniform_all":
        n = len(seq); return {s: Fraction(1, 2*n) for s in range(2*n)}
    return orig(name, seq)
C.presc_slots = mine
C.show(2, C.d2, "uniform_all")

"""Referee J4e: Forcer expansion-depth stability: X_l s1 (nested, needs kV2 x reduced graph) and X_l s3 full pieces
re-run with one more order of msbarexpand; results must be identical through ep^0."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rgroups as G
from rpipe import run, Piece, xy, trunc, sp, say
for (nm, g, s, d) in [('X_l s1', 'cross', 'S1', 'l'), ('X_l s3', 'cross', 'S3', 'l')]:
    for kind in ('b', 'ct'):
        ph = [('a1', 'a2', G.K, 'p1', None), ('a3', 'a4', G.Lm, 'p2', kind)]
        pc = Piece(G.site_chain(g, s), ph, G.VX[g], 2)
        A = run(pc, acc=0, name=nm + kind, extra=1); B = run(pc, acc=0, name=nm + kind + '+1', extra=2)
        say(nm, kind, 'depth+1 difference through ep^0:', [sp.simplify(A[k] - B[k]) for k in A])

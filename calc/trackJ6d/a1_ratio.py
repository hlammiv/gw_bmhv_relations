"""Track J6d, step 4: BMHV - NDR of the one-loop beta/mu ratio, assembled from all pieces.

   A_beta = A0 V_ud [1 + Delta_q + Delta_l + B_beta + P],    A_mu = A0 [1 + 2 Delta_l + B_mu + P],
   A_beta/A_mu = V_ud [1 + (Delta_q - Delta_l) + (B_beta - B_mu)]          (one loop),
with A0 = g^2/(8 M_W^2) (tree, q = 0), Delta_{q,l} the on-shell q = 0 charged-current vertices with LSZ factors and the
fermion-sector counterterms (calc/trackJ6b, calc/trackJ6c), B the W-gamma + W-Z boxes (b2_box.out), and P the W
propagator and coupling renormalization: P = Pi_T(0)/M_W^2 + 2 delta g/g + (counterterms), the same function for both
processes (q^2 ~ 0 for both; the q^2 dependence of Pi is O(q^2/M_W^2), and its BMHV - NDR part is computed in
w2_self.out).  P cancels identically in the ratio; the script only checks the remaining terms.
Inputs are read from the .out files of the earlier tracks (no recomputation of their blocks).
"""
import re
import sympy as sp

g, sw = sp.symbols('g s_W', positive=True)
symd = {s: sp.Symbol(s) for s in ['xi', 'xi_W', 'xi_Z', 'xi_A', 'c_gamma', 'c_Z', 'g_s']}
symd.update({'g': g, 's_W': sw})

def S(x):
    return sp.sympify(x.strip(), locals=symd)

# ---- boxes (this track)
box = open('b2_box.out').read()
boxdiff = {}
for m in re.finditer(r'(A|Z) box, (beta|mu)\s*, all projections, generic \(c_gamma, c_Z\), general xi: BMHV - NDR = (\S+)', box):
    boxdiff[(m.group(1), m.group(2))] = S(m.group(3))
assert len(boxdiff) == 4, boxdiff
Bb = boxdiff[('A', 'beta')] + boxdiff[('Z', 'beta')]
Bm = boxdiff[('A', 'mu')] + boxdiff[('Z', 'mu')]
print('boxes (b2_box.out): B_beta^{BMHV-NDR} = %s, B_mu^{BMHV-NDR} = %s (photon-mass IR regulator; all evanescent couplings, all xi)' % (Bb, Bm))

# ---- W propagator (this track)
w = open('w2_self.out').read()
assert 'BMHV - NDR + counterterm, non-transverse part: 0' in w
print('W propagator (w2_self.out): fermion-loop Pi_WW BMHV - NDR at O(q^2) removed by KSW dF_W exactly; Pi(0) = 0 (massless);')
print('   t-b loop Pi(0) shift present but identical in beta and mu decay -> cancels in the ratio')

# ---- vertices (J6b): parse c2_assemble.out
c2 = open('../trackJ6b/c2_assemble.out').read()
rows = []
for m in re.finditer(r'^\s+(BF|conv|conv4|BF4) (S0|S1|S2|S3|gen)\s+(L|R) : ubar W d / tree = (.*?) ;  nubar W e / tree = (.*?) ;  q - l', c2, re.M):
    rows.append((m.group(1), m.group(2), m.group(3), S(m.group(4)), S(m.group(5))))
assert len(rows) == 40, len(rows)
label = {'BF': 'background field, common xi, E16',
         'conv': 'conventional R_xi, common xi, E16',
         'conv4': 'conventional R_xi, separate xi, E16(xi -> xi_b)',
         'BF4': 'BF vertex, separate xi, E16(xi -> xi_b)'}
print('\n=== BMHV - NDR of the beta/mu ratio, (Delta_q - Delta_l) + (B_beta - B_mu), ratio to tree, units 1/16pi^2 ===')
print('    [and of the muon amplitude alone, 2 Delta_l + B_mu (+ P), which is absorbed in G_F]')
for gauge in ('BF', 'conv', 'conv4', 'BF4'):
    print('  ' + label[gauge])
    for sch in ('S0', 'S1', 'S2', 'S3', 'gen'):
        for X in ('L', 'R'):
            q, l = [(r[3], r[4]) for r in rows if r[0] == gauge and r[1] == sch and r[2] == X][0]
            ratio = sp.factor(sp.simplify(q - l + Bb - Bm))
            mu = sp.factor(sp.simplify(2 * l + Bm))
            if X == 'L' or ratio != 0 or mu != 0:
                print('     %-3s %s: ratio %-45s | mu amplitude (2 Delta_l) %s' % (sch, X, ratio, mu))

# ---- KSW counterterm in conventional gauge (J6b block (4)) and the J6c restoring counterterm
print('  conventional R_xi, common xi, KSW counterterm (c2_assemble.out block (4)):')
for m in re.finditer(r'conv (S0|S1|S3): Delta \+ \(y_KSW - y_E16\) : q -> (\S+) , l -> (\S+)', c2):
    q, l = S(m.group(2)), S(m.group(3))
    print('     %s L: ratio %s | mu amplitude %s' % (m.group(1), sp.simplify(q - l + Bb - Bm), sp.simplify(2 * l + Bm)))
j2 = open('../trackJ6c/j2_assemble.out').read()
print('  conventional R_xi, separate xi_g, xi_W, xi_Z, xi_A, J6c restoring counterterm (j2_assemble.out block (6)):')
for sch in ('S0', 'S1', 'S2', 'S3', 'gen'):
    ok = re.search(r'\[ok\]\s+%s: ST .*on-shell q=0 vertex Delta = 0 for quarks and leptons' % sch, j2) is not None
    print('     %s: Delta_q = Delta_l = 0 (L and R): %s  =>  ratio %s, mu amplitude %s' % (sch, ok, Bb - Bm if ok else '?', Bm if ok else '?'))
    assert ok

print('\nSummary (common massive IR regulator: photon mass, as in the J6b vertex blocks): with a restoring counterterm')
print('(E16 in background-field gauge with common xi; KSW or J6c in conventional gauge) the BMHV beta/mu ratio equals the')
print('NDR one at one loop, boxes and W propagator included; the boxes contribute zero for every evanescent coupling and gauge;')
print('[C] with dimensional IR the split differs (vertex loops scaleless; see the note); with E16 used in conventional gauge the residue is universal (cancels in the ratio, shifts G_F)')
print('for a common xi, and non-universal for S2/S3 with separate xi (E16 is not restoring there).')

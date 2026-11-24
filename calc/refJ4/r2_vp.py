#!/usr/bin/env python3
"""Referee recomputation, Y^2 Tr Y^2 class (photon self-energy insertion + photon counterterms) by the J4 rule.
Own derivation of the one-loop photon counterterms (pole part at d-dim momentum incl. evanescent qhat^2 pole,
finite breaking part from the non-transverse remainder at 4D momentum).  Uses the integration routines of r1_rule.py.
"""
import os, subprocess, sys
import sympy as sp
from r1_rule import (eps, xi, gx, V_, Mx, QQ, QL, LL, inner_integral, outer_integral, F1, NORM, ser, HERE, FORM)

def traces(exprs):
    lines = ['#-', 'Off statistics;', 'Dimension 4;', 'Vectors q,l;', 'Indices mu,a,b,c,d;', 'Symbols QQ,QL,LL;']
    for i, e in enumerate(exprs): lines.append('Local T%d = %s;' % (i, e))
    lines += ['trace4,2;', 'trace4,1;', 'contract;', 'id q.q = QQ;', 'id q.l = QL;', 'id l.l = LL;', '.sort',
              'Format nospaces;', 'Format 255;', 'Print;', '.end']
    fn = os.path.join(HERE, 'r2_traces.frm'); open(fn, 'w').write('\n'.join(lines) + '\n')
    res = subprocess.run(['nice', '-n', '19', FORM, '-q', fn], capture_output=True, text=True, cwd=HERE)
    if res.returncode: print(res.stdout, res.stderr); sys.exit(1)
    out = {}; cur = None; buf = ''
    for ln in res.stdout.splitlines():
        ln = ln.strip()
        if not ln: continue
        if ln.startswith('T') and '=' in ln: cur = int(ln[1:ln.index('=')]); buf = ln[ln.index('=') + 1:]
        else: buf += ln
        if cur is not None and buf.endswith(';'):
            out[cur] = sp.sympify(buf[:-1].replace('^', '**'), locals={'QQ': QQ, 'QL': QL, 'LL': LL}); cur = None; buf = ''
    return [out.get(i, sp.Integer(0)) for i in range(len(exprs))]

# ---------------- one-loop vacuum polarisation at d-dim q:  i Pi^{cd} = -(i/2) Int tr[g^c lslash g^d (l-q)slash]/(l^2 (l-q)^2)
# projections: P1 = gbar_cd Pi^{cd} = 4A + B V ; P2 = qbar_c qbar_d Pi^{cd} = A V + B V^2
loopstr = 'g_(2,c)*g_(2,l)*g_(2,d)*(g_(2,l)-g_(2,q))'
tP = traces(['d_(c,d)*' + loopstr, 'q(c)*q(d)*' + loopstr])
def pi_int(tr):
    res = 0
    for (r, e), v in inner_integral(sp.expand(tr), 1, 1, -1).items():
        res += v * V_**r * Mx**e
    return sp.expand(-sp.Rational(1, 2) * res)     # Pi (not i Pi), times M^{-eps} F1
P1, P2 = pi_int(tP[0]), pi_int(tP[1])
A, B = sp.symbols('A B')
sol = sp.solve([4*A + B*V_ - P1, A*V_ + B*V_**2 - P2], [A, B])
Api, Bpi = sp.simplify(sol[A]), sp.simplify(sol[B])
# pole parts (residue at eps=0; M^{-eps} irrelevant for the residue)
Apole = sp.simplify(sp.limit(eps*Api, eps, 0)); Bpole = sp.simplify(sp.limit(eps*Bpi, eps, 0))
print('Pi = A gbar + B qbar qbar;  A pole residue =', sp.factor(Apole), ';  B pole residue =', sp.factor(Bpole))
# 4D momentum (qhat = 0): M = -V.  finite remainder: Pi + T (V g - qq): breaking = A + B V (coefficient of gbar V... )
A4 = sp.simplify(Api.subs(Mx, -V_)); B4 = sp.simplify(Bpi.subs(Mx, -V_))
brk = sp.simplify(sp.series(sp.simplify((A4 + B4*V_)/V_), eps, 0, 1).removeO())
print('4D momentum: (A + B V)/V (non-transverse part, coefficient of gbar qbar^2) =', brk)
# counterterm: Pi_ct = -(pole part) - brk*V gbar   (pole part exactly local?)
Act = -Apole/eps - brk*V_
Bct = -Bpole/eps
print('Pi_ct: A_ct =', sp.expand(Act), ' B_ct =', Bct, '   [in terms of qhat^2 = -M - V]')

# ---------------- open line: V_a I(q) V_b  D_ac(q) [Pi^{cd}] D_db(q)
# constants: vertices i*i, insertion +i, photons (-i | i gx) each with 1/q^2 (or 1/q^4), outer loop i, 1/(16 i)
def photon_terms():
    for c1 in 'gL':
        for c2 in 'gL':
            const = sp.I*sp.I * sp.I * sp.I / (16*sp.I)
            qpow = 2  # insertion
            s1 = 'd_(a,c)' if c1 == 'g' else 'q(a)*q(c)'
            s2 = 'd_(d,b)' if c2 == 'g' else 'q(d)*q(b)'
            const *= (-sp.I) if c1 == 'g' else sp.I*gx; qpow += 1 if c1 == 'g' else 2
            const *= (-sp.I) if c2 == 'g' else sp.I*gx; qpow += 1 if c2 == 'g' else 2
            yield const, s1 + '*' + s2, qpow
open_ = 'g_(1,mu)*g_(1,a)*g_(1,mu)*g_(1,b)'
exprs = []; meta = []
for const, ph, qpow in photon_terms():
    exprs.append(open_ + '*' + ph + '*' + loopstr); meta.append(('VP', const, qpow))
    exprs.append(open_ + '*' + ph + '*d_(c,d)'); meta.append(('CTg', const, qpow))
    exprs.append(open_ + '*' + ph + '*q(c)*q(d)'); meta.append(('CTqq', const, qpow))
trs = traces(exprs)
c0 = 0; c1 = 0
for (kind, const, qpow), tr in zip(meta, trs):
    sg = (-1)**qpow; mp = -qpow
    if kind == 'VP':
        # i Pi = -(i/2) loop  => the chain carries i*Pi ; inner loop factor i included in -(i/2)
        inn = inner_integral(sp.expand(tr), 1, 1, -1)
        coll = {(r, e + mp): const*sg*(-sp.I/2)*v for (r, e), v in inn.items()}
        c1 += outer_integral(coll, 1) * F1
    else:
        coef = Act if kind == 'CTg' else Bct
        # CT vertex i Pi_ct
        expr = sp.expand(tr.subs(QQ, V_) * sp.I * coef)
        coll = {}
        for tm in sp.Add.make_args(expr):
            pd = tm.as_powers_dict(); r = int(pd.get(V_, 0)); e = int(pd.get(Mx, 0))
            cc = sp.simplify(tm / (V_**r * Mx**e))
            coll[(r, e + mp)] = coll.get((r, e + mp), 0) + const*sg*cc
        c0 += outer_integral(coll, 0)
c0 = sp.simplify(c0); c1 = sp.simplify(c1)
rule = ser(NORM*(-c0 - c1/2)); lit = ser(NORM*(-c0 - c1))
t2 = (153 + 4*xi + 3*xi**2)/(720*eps) + (471*xi**2 - 92*xi + 1221)/43200
print('VP+PX:  c0 =', sp.collect(ser(c0), eps, sp.factor), '\n        c1 =', sp.collect(ser(c1), eps, sp.factor))
print('rule    x =', sp.collect(rule, eps, sp.factor))
print('target  x =', t2, '   target - rule =', sp.simplify(t2 - rule))
print('literal x =', sp.collect(lit, eps, sp.factor))

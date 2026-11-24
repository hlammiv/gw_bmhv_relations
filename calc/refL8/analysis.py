"""Referee refL8 analysis of results.pkl (own code)."""
import os, sys, pickle
import sympy as sp
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from gen import ep, xi, L, ctS, ctV, z3, z4
import run

HERE = os.path.dirname(os.path.abspath(__file__))
R = pickle.load(open(os.path.join(HERE, 'results.pkl'), 'rb'))
checks = []


def chk(name, cond):
    checks.append((name, bool(cond)))
    print(('  [PASS] ' if cond else '  [FAIL] ') + name)


def pole(e):
    e = sp.expand(e)
    return e.coeff(ep, -1) / ep + e.coeff(ep, -2) / ep ** 2


def fin(e):
    return sp.expand(e).coeff(ep, 0)


def S(e, hi=0):
    e = sp.expand(sp.series(sp.expand(e), ep, 0, hi + 1).removeO())
    return sp.expand(e)


print('=== refL8: C2 S2 part of two-loop BMHV/NDR GG and GGG(p,-p,0), general xi')
ct = {}
for s in ('B', 'N'):
    X, A = R[('sub', s)]
    cS = sp.I * pole(X) + (sp.Rational(5, 6) + xi / 6 if s == 'B' else 0)
    cV = sp.I * pole(A)
    ct[s] = (sp.expand(cS), sp.expand(cV))
    print(f' one-loop fermion subgraphs {s}: ctS = {ct[s][0]}, ctV = {ct[s][1]}')
    print(f'   [A - X]_fin (vertex - self-energy, gamma-bar coefficient) = {sp.factor(fin(A - X))}')
chk('NDR one-loop Ward identity A = X (all orders computed)', sp.expand(R[('sub', 'N')][1] - R[('sub', 'N')][0]) == 0)
chk('BMHV one-loop: -i[A-X]_fin = (5+xi)/6 = BM finite fermion counterterm', sp.simplify(-sp.I * fin(R[('sub', 'B')][1] - R[('sub', 'B')][0]) - (5 + xi) / 6) == 0)

F = {}
for proc in ('GG', 'GGG'):
    for s in ('B', 'N'):
        tot = R[(proc, s)]
        one = {k: v * sp.exp(-ep * L) for k, v in tot['one'].items()}
        two = {}
        for k in tot['two']:
            v = tot['two'][k] * sp.exp(-2 * ep * L) + (tot['ctS'][k] + tot['ctV'][k]) * sp.exp(-ep * L)
            v = v.subs({ctS: ct[s][0], ctV: ct[s][1]})
            two[k] = v
        f1 = {k: S(v, 1) for k, v in run.decompose(proc, s, one).items()}
        f2 = {k: S(v, 0) for k, v in run.decompose(proc, s, two).items()}
        F[(proc, s, 1)] = f1
        F[(proc, s, 2)] = f2

print('\n=== one loop (S2 units)')
for proc in ('GG', 'GGG'):
    for s in ('B', 'N'):
        for k, v in F[(proc, s, 1)].items():
            print(f'  {proc} {s} {k}: poles {sp.factor(pole(v))} | fin {sp.collect(fin(v), L)}')
g1 = F[('GG', 'N', 1)]
chk('one-loop NDR GG transverse (N = 0 through ep^1)', sp.expand(g1['N']) == 0)
chk('one-loop NDR GG T = 2/3 (1/ep - L) + 10/9 (Weyl fermion, textbook)', sp.expand(pole(g1['T']) + fin(g1['T']) - (sp.Rational(2, 3) / ep - sp.Rational(2, 3) * L + sp.Rational(10, 9))) == 0)
gB = F[('GG', 'B', 1)]
chk('one-loop BMHV-NDR GG: T diff = 1/3, N_B = -1/3 (BM fct then gives 5/6, 0)', sp.expand(fin(gB['T'] - g1['T']) - sp.Rational(1, 3)) == 0 and sp.expand(fin(gB['N']) + sp.Rational(1, 3)) == 0 and sp.expand(pole(gB['T'] - g1['T'])) == 0)
h1 = F[('GGG', 'N', 1)]; hB = F[('GGG', 'B', 1)]
chk('one-loop NDR GGG S2 poles 2/3/ep in FA, FB1, FB2 (Z1 = Z3 for S2)', all(sp.expand(pole(h1[k]) - sp.Rational(2, 3) / ep) == 0 for k in ('FA', 'FB1', 'FB2')))
chk('one-loop GGG BMHV - NDR = 2/3 tree in FA, FB1, FB2 and 0 in FC (loop only; +1/6 BM fct gives 5/6 = E9)', all(sp.expand(pole(hB[k] - h1[k])) == 0 and fin(hB[k] - h1[k]) == sp.Rational(2, 3) for k in ('FA', 'FB1', 'FB2')) and fin(hB['FC'] - h1['FC']) == 0 and pole(hB['FC'] - h1['FC']) == 0)
print('  NDR one-loop GGG S2 finite:', {k: sp.collect(fin(v), L) for k, v in h1.items()})

print('\n=== two loop, C2 S2 colour (a^2 units, ratio to tree)')
for proc in ('GG', 'GGG'):
    for s in ('B', 'N'):
        for k, v in F[(proc, s, 2)].items():
            print(f'  {proc} {s} {k}: poles {sp.factor(pole(v))} | fin {sp.collect(sp.factor_terms(fin(v)), L)}')
TN = F[('GG', 'N', 2)]; TB = F[('GG', 'B', 2)]
chk('NDR GG C2S2 transverse N = 0', sp.expand(TN['N']) == 0)
chk('NDR GG C2S2 T xi-independent', sp.expand(sp.diff(TN['T'], xi)) == 0)
chk('NDR GG C2S2 T pole = 1/ep (QED beta_1, Weyl)', sp.expand(pole(TN['T']) - 1 / ep) == 0)
print('  NDR GG C2S2 T =', sp.collect(TN['T'], [ep, L]))
for s in ('B', 'N'):
    for proc in ('GG', 'GGG'):
        for k, v in F[(proc, s, 2)].items():
            chk(f'{proc} {s} {k} poles local (no L)', sp.expand(sp.diff(pole(v), L)) == 0)
DT = sp.factor(fin(TB['T'] - TN['T']))
Nfin = sp.factor(fin(TB['N']))
print('  Delta_T[C2S2] =', DT, '  N_fin[C2S2] = N_B fin =', Nfin, '  N_B pole =', pole(TB['N']))
chk('Delta_T local (no L, z3)', sp.diff(DT, L) == 0 and sp.diff(DT, z3) == 0)
chk('Delta_T[C2S2] = (245-167xi)/432 (worker / E12)', sp.simplify(DT - (245 - 167 * xi) / 432) == 0)
chk('N_fin[C2S2] = (17+5xi)/48 (worker / E10)', sp.simplify(Nfin - (17 + 5 * xi) / 48) == 0)
chk('BMHV GG C2S2 T pole = 2(2+xi)/(9ep) (worker; KS 1/3 x2 at xi=1)', sp.expand(pole(TB['T']) - 2 * (2 + xi) / (9 * ep)) == 0)
chk('BMHV GG C2S2 N pole = 0', sp.expand(pole(TB['N'])) == 0)

GN = F[('GGG', 'N', 2)]; GB = F[('GGG', 'B', 2)]
dG = {k: sp.factor(fin(GB[k] - GN[k])) for k in GB}
print('  GGG BMHV - NDR finite remainders (C2S2):', dG)
chk('GGG NDR C2S2 poles = 1/ep in FA,FB1,FB2, FC pole-free (Z1 = Z3 in C2S2)', all(sp.expand(pole(GN[k]) - 1 / ep) == 0 for k in ('FA', 'FB1', 'FB2')) and pole(GN['FC']) == 0)
chk('GGG NDR C2S2 xi-independent', all(sp.expand(sp.diff(GN[k], xi)) == 0 for k in GN))
chk('GGG BMHV C2S2 poles = (xi+1)/(6ep) in tree structure, FC pole-free', all(sp.expand(pole(GB[k]) - (xi + 1) / (6 * ep)) == 0 for k in ('FA', 'FB1', 'FB2')) and pole(GB['FC']) == 0)
chk('GGG remainder local: FA = FB1 = FB2, FC = 0, no L/z3', dG['FA'] == dG['FB1'] == dG['FB2'] and dG['FC'] == 0 and sp.diff(dG['FA'], L) == 0 and sp.diff(dG['FA'], z3) == 0)
chk('Delta_GGG[C2S2] = (99-53xi)/144 (worker)', sp.simplify(dG['FA'] - (99 - 53 * xi) / 144) == 0)
n3long = sp.factor(DT - dG['FA'])
n3KS = sp.factor(n3long + Nfin)
print('  n3_long[C2S2] = Delta_T - Delta_GGG =', n3long, '   n3_KS = n3_long + N_fin =', n3KS, '  (xi=1:', n3KS.subs(xi, 1), ')')
chk('n3_long[C2S2] = -(2xi+13)/108 (worker)', sp.simplify(n3long + (2 * xi + 13) / 108) == 0)
chk('n3_KS[C2S2] = (37xi+101)/432 (worker)', sp.simplify(n3KS - (37 * xi + 101) / 432) == 0)
chk('n3_KS[C2S2](xi=1) = 23/72 = KS 2504.06080 Eq.(4.19)', n3KS.subs(xi, 1) == sp.Rational(23, 72))
chk('KS (4.15) GG: N_fin/2 (xi=1) = 11/48 C2S2', (Nfin / 2).subs(xi, 1) == sp.Rational(11, 48))
chk('KS (4.2) GG transverse C2S2 at xi=1: pole/2 = 1/(3ep)', sp.expand(pole(TB['T']).subs(xi, 1) / 2 - 1 / (3 * ep)) == 0)
chk('KS (4.10) GGG C2S2 at xi=1: pole = 1/(3ep)', sp.expand(pole(GB['FA']).subs(xi, 1) - 1 / (3 * ep)) == 0)

print('\n=== direct (non-circular) Slavnov-Taylor check in the C2S2 colour')
print('  In C2S2 the ghost dressing functions have no two-loop part, so the ST identity for')
print('  p_mu Gamma^{mu nu rho}(p,-p,0) is linear: F_B2 = T and 2F_A - F_B1 + F_C = T + N (ratio units).')
for s in ('N', 'B'):
    g, t = F[('GGG', s, 2)], F[('GG', s, 2)]
    print(f'  {s}: [T - F_B2]_fin = {sp.factor(fin(t["T"] - g["FB2"]))},  [T + N - (2FA - FB1 + FC)]_fin = {sp.factor(fin(t["T"] + t["N"] - 2 * g["FA"] + g["FB1"] - g["FC"]))}')
gN, tN = F[('GGG', 'N', 2)], F[('GG', 'N', 2)]
chk('NDR C2S2: linear ST identity holds exactly (poles, L, z3, all xi)', sp.expand(tN['T'] - gN['FB2']) == 0 and sp.expand(tN['T'] + tN['N'] - 2 * gN['FA'] + gN['FB1'] - gN['FC']) == 0)
gB, tB = F[('GGG', 'B', 2)], F[('GG', 'B', 2)]
n3_direct = sp.factor(fin(tB['T'] - gB['FB2']))
# longitudinal convention: GG fct cancels N_B exactly (T untouched); GGG fct adds n3 to FA, FB1, FB2
chk('BMHV C2S2: ST identity component F_B2 fixes n3 = [T - F_B2]_fin = -(2xi+13)/108 (= worker n3_long, no E12 input)', sp.simplify(n3_direct + (2 * xi + 13) / 108) == 0)
chk('BMHV C2S2: second component 2FA - FB1 + FC + n3 = T + N - N_fin holds with the same n3', sp.simplify(fin(2 * gB['FA'] - gB['FB1'] + gB['FC']) + n3_direct - fin(tB['T'] + tB['N']) + Nfin) == 0)
o1 = F[('GGG', 'B', 1)]; t1 = F[('GG', 'B', 1)]
chk('one loop BMHV + BM fct (1/6 S_GGG; 5/6 S_GG - 1/6 G d^2 G): F_B2 + 1/6 = T + 1/2', sp.expand(fin(o1['FB2']) + sp.Rational(1, 6) - fin(t1['T']) - sp.Rational(1, 2)) == 0)

print('\n=== GG at phat != 0, O(eta), C2S2 (run_eta.py)')
E = pickle.load(open(os.path.join(HERE, 'results_eta.pkl'), 'rb'))
e1, e2 = E['one'], E['two']
for k, v in e2.items():
    print(f'  {k}: poles {sp.factor(pole(v))} | fin {sp.collect(fin(v), [L, z3])}')
chk('one loop S2: a3 pole = 1/(3ep) (BM evanescent ct (S2/3ep) Gbar dhat^2 Gbar)', sp.expand(pole(e1['a3']) - 1 / (3 * ep)) == 0)
chk('one loop S2: a3 = (2/d) a1 exactly (analytic tensor reduction): fin 8/9 - L/3', sp.expand(fin(e1['a3']) - sp.Rational(8, 9) + L / 3) == 0)
chk('two loop: a1(eta run) = T(phat = 0 run)', sp.expand(e2['a1'] - TB['T']) == 0)
chk('two loop: a2(eta run) = T + N (phat = 0 run)', sp.expand(e2['a2'] - TB['T'] - TB['N']) == 0)
chk('C2S2 a3 pole = xi/(6ep^2) + (26xi-43)/(72ep) (worker)', sp.expand(pole(e2['a3']) - xi / (6 * ep ** 2) - (26 * xi - 43) / (72 * ep)) == 0)
chk('C2S2 a3 poles local (no L)', sp.diff(pole(e2['a3']), L) == 0)
chk('C2S2 non-local probe (eta part of pbar pbar coefficient) pole-free', pole(e2['nl_pp1']) == 0)
w_fin = -L ** 2 * xi / 6 - L * (12 * xi - 13) / 36 - (57024 * xi * z3 - 81188 * xi - 8640 * z3 + 17635) / sp.Integer(30240)
chk('C2S2 a3 finite = worker analysis.out value', sp.expand(fin(e2['a3']) - w_fin) == 0)
tex_fin = -L ** 2 * xi / 6 - L * (12 * xi - 13) / 36 - (81188 * xi - 57024 * xi * z3 + 8640 * z3 - 17635) / sp.Integer(30240)
print('  note: worker TeX (trackL_gauge_sector.tex l.113) prints the constant with the opposite sign;'
      ' TeX value equals ours:', sp.expand(fin(e2['a3']) - tex_fin) == 0)
chk('KS (4.2) C2S2 Gbar boxhat Gbar at xi=1: a3/2 = 1/(12ep^2) - 17/(144ep)', sp.expand(pole(e2['a3']).subs(xi, 1) / 2 - 1 / (12 * ep ** 2) + sp.Rational(17, 144) / ep) == 0)

npass = sum(1 for _, c in checks if c)
print(f'\n{len(checks)} checks, {npass} pass, {len(checks) - npass} FAIL')

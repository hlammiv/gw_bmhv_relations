"""Track L7: two-loop BMHV poles (= minus the two-loop singular counterterms, in units of the tree structure) of
psibar psi, psibar G psi (both kinematics), Rbar c psi (both kinematics) and cbar c at general xi, all colours.
By Sec. 2 of trackL_phat.tex these are the complete two-loop singular counterterms of these functions (no
evanescent part), except the ghost, whose S2 part has an evanescent piece Y (coefficient of phat^2)."""
import os, pickle
import sympy as sp
HERE = os.path.dirname(os.path.abspath(__file__))
ep, xi, C2, CA, S2 = sp.symbols('ep xi C2 CA S2')
pole = lambda x: sp.expand(sum(t for t in sp.Add.make_args(sp.expand(x)) if t.as_coeff_exponent(ep)[1] < 0))
MON = [C2 ** 2, C2 * CA, CA ** 2, C2 * S2, CA * S2]
def cc(x, mon):
    pw = sp.Poly(mon, C2, CA, S2).monoms()[0]
    return sp.expand(sum(t / mon for t in sp.Add.make_args(sp.expand(x)) if sp.Poly(t, C2, CA, S2).monoms()[0] == pw))
for name, tags, key in (('psibar psi', ('S1BP', 'S1BS'), 'S0'), ('psibar G psi kin1 (A)', ('V1BP', 'V1BS'), 'A0'),
                        ('psibar G psi kin2 (A)', ('V2BP', 'V2BS'), 'A0'), ('Rbar c psi kin1', ('R1BP', 'R1BS'), 'S0'),
                        ('Rbar c psi kin2', ('R2BP', 'R2BS'), 'S0'), ('cbar c, pbar^2 (S2 only)', (None, 'G1BS'), 'S0')):
    print('==', name)
    for mon in MON:
        t = tags[1] if mon.has(S2) else tags[0]
        if t is None:
            continue
        x = pole(cc(pickle.load(open(os.path.join(HERE, 'res_%s.pkl' % t), 'rb'))['two'][key], mon))
        print('   %-6s  1/ep^2: %-28s 1/ep: %s' % (mon, sp.factor(x.coeff(ep, -2)), sp.factor(x.coeff(ep, -1))))

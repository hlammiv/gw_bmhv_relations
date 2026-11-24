"""Track J6e (c): the beta/mu ratio, BMHV - NDR, with dimensional IR regularization (massless photon).

Relation to the photon-mass assembly of J6d (calc/trackJ6d/a1_ratio.out, ratio R_lambda):
 * photon-exchange vertex and fermion self-energy loops at q = 0 with massless external fermions are scaleless in DR,
   so their BMHV - NDR is 0; with the photon mass it is the local block P_gamma (J6b, calc/trackJ6b/c1_vertex.out:
   dV, dS with photon couplings l = r = Q, h = c_gamma Q, xb = xi_A);
 * every other one-loop piece is IR finite (Z, W loops, W-gamma triangle, Z-W box, W propagator) or a counterterm, and
   is the same in both IR schemes;
 * the W-gamma box: BMHV - NDR = 0 with the photon mass (J6d), = hard value with DR-IR (x2_box.py, general tau, a,
   c_gamma, xi_A).
Hence  R_DR = R_lambda - [P_gamma(u,d) - P_gamma(nu,e)] + [B_beta - B_mu]_hard   (units alpha/4pi, ratio to tree, L).
LEFT side (E18, calc/trackJ6/a4_left.py with Track K): with DR-IR the LEFT matrix elements are scaleless and
C^HV - C^NDR = (SM-side BMHV - NDR) ; with a photon mass C^HV - C^NDR = -Delta r. IR independence of the Wilson
coefficient then requires R_DR(ratio) = -(Delta r_beta - Delta r_mu) when R_lambda = 0.
"""
import pickle
import sympy as sp

l1, r1, h1, l2, r2, h2, aL, aR, xb = sp.symbols('l1 r1 h1 l2 r2 h2 aL aR xb')
def grab(fn, names):
    txt = open(fn).read()
    out = {}
    for nm in names:
        body = txt.split('   %s =' % nm)[1].split(';')[0]
        out[nm] = sp.expand(sp.sympify(body.replace('\n', ' ')))
    return out
F = grab('../trackJ6b/c1_vertex.out', ['dSL', 'dVL', 'dSR', 'dVR'])
cg, xA, tau, a = sp.symbols('c_gamma xi_A tau a')
Qu, Qd, Qe = sp.Rational(2, 3), -sp.Rational(1, 3), -1

def Pgamma(Q_out, Q_in, X='L'):
    """photon vertex + 1/2 (LSZ) self-energies of fbar_out gammabar P_X f_in W, BMHV - NDR, photon-mass scheme,
    in units e^2/16pi^2 of the tree; incoming fermion = tag 1, outgoing = tag 2 (as c2_assemble.py)."""
    ph = lambda Q, i: {('l', 1): Q, ('r', 1): Q, ('h', 1): cg * Q} if i == 1 else {}
    sub = {l1: Q_in, r1: Q_in, h1: cg * Q_in, l2: Q_out, r2: Q_out, h2: cg * Q_out, aL: 1 if X == 'L' else 0,
           aR: 0 if X == 'L' else 1, xb: xA}
    V = F['dV' + X].subs(sub)
    S = lambda Q: F['dS' + X].subs({l1: Q, r1: Q, h1: cg * Q, l2: Q, r2: Q, h2: cg * Q, xb: xA})
    return sp.expand(V + (S(Q_out) + S(Q_in)) / 2)

print('=== (1) photon-exchange vertex + self-energy blocks (photon-mass scheme), BMHV - NDR, left-handed W ===')
Q1, Q2 = sp.symbols('Q_1 Q_2')
gen = sp.expand(Pgamma(Q1, Q2))
print('  P_gamma(Q_1, Q_2) =', sp.collect(sp.factor_terms(gen), [Q1 * Q2, Q1**2, Q2**2]))
Pq, Pl = Pgamma(Qu, Qd), Pgamma(0, Qe)
dP = sp.factor(sp.expand(Pq - Pl))
print('  quark (u,d):', sp.factor(Pq), ' ; lepton (nu,e):', sp.factor(Pl))
print('  P_q - P_l =', dP, ' ; at c_gamma = 1:', sp.factor(dP.subs(cg, 1)), '(= 2 Q_u Q_d: the LEFT a1 class Delta r_a1 Q_uQ_d)')
assert sp.simplify(dP.subs(cg, 1) - 2 * Qu * Qd) == 0
print('  right-handed W vertex (u,d) at c_gamma = 1, for completeness:', sp.factor(Pgamma(Qu, Qd, 'R').subs(cg, 1)))

print('\n=== (2) hard boxes (x2_box.pkl): B_beta - B_mu ===')
B = pickle.load(open('x2_box.pkl', 'rb'))['Bsum']
xN = sp.Symbol('xN')
dB = sp.factor(sp.expand((B['beta'] - B['mu']).subs(xN, xA)))
print('  B_beta - B_mu =', dB)

print('\n=== (3) LEFT side: Delta r_beta - Delta r_mu (E18 per-class formulas; mu - e in class c2) ===')
dr = {'a1': 2, 'b': -2 * a + tau / 2 - 3, 'c2': -2 * a + tau / 2 - 1}
Drb = 2 * Qu * Qd + dr['b'] * Qu * Qe + dr['c2'] * Qd * Qe
Drm = dr['c2'] * (-1) * (-1)
DL = sp.factor(sp.expand(Drb - Drm))
print('  Delta r_beta - Delta r_mu =', DL, ' -> -(...) at (1, -3/4):', -DL.subs({tau: 1, a: -sp.Rational(3, 4)}))

print('\n=== (4) dimensional-IR ratio, SM side, with a restoring counterterm (R_lambda = 0) ===')
RDR = sp.factor(sp.expand(-dP + dB))
print('  R_DR(c_gamma, xi_A, tau, a) =', RDR)
print('     = %s' % sp.collect(sp.expand(RDR), [xA, tau, a]))
for cgv in (1, 0):
    print('  c_gamma = %d: R_DR = %s ; at (tau, a) = (1, -3/4): %s' % (cgv, sp.factor(RDR.subs(cg, cgv)),
          sp.factor(RDR.subs({cg: cgv, tau: 1, a: -sp.Rational(3, 4)}))))
chk = sp.simplify(RDR.subs(cg, 1) + DL)
print('  c_gamma = 1: R_DR + (Delta r_beta - Delta r_mu) =', chk, ' for all (tau, a, xi_A)')
assert chk == 0
print('  xi_A dependence:', sp.factor(sp.diff(RDR, xA)), ' (zero only at c_gamma = 1)')
print('  c_gamma dependence at xi_A = 1:', sp.factor(sp.diff(RDR.subs(xA, 1), cg)))
print('''  => with dimensional IR and a D-dimensional photon coupling (c_gamma = 1, schemes S2, S3) the SM-side BMHV - NDR of
     the beta/mu ratio is +4/9 + 4(X - 2)/3 (alpha/4pi), X = tau/2 - 2a, gauge independent, equal to -(Delta r_beta -
     Delta r_mu) of the LEFT for every (tau, a): the matching is IR-regulator independent.  The +4/9 is the vertex
     (class a1, -2 Q_u Q_d); the 4(X - 2)/3 is the box.  With c_gamma != 1 (S0, S1) dimensional IR regularization of the
     photon is not consistent with the NDR comparison: the ratio depends on xi_A as (c_gamma - 1)^2 xi_A/27 [computed].
  With the separate-xi 'E16(xi_b)' counterterm in S2/S3 (not restoring) R_lambda != 0 and is added unchanged.''')

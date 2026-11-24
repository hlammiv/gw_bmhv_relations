"""Referee, part C(b): explicit test of 'lattice chiral symmetry does not constrain the evanescent prescription'.
Uses the finite matrices of rk2 (rk2_results.pkl).  LL current-current sector, flavour tensor x = [a b; c d]:
   O[x]  = (psibar^a g P_L psi_b)(psibar^c g P_L psi_d)   singlet currents,   Ot[x] colour crossed.
4D Fierz: Ot[ab;cd] = O[ad;cb].  Write O = O^S + O^A (symmetric / antisymmetric under b <-> d); in 4D Ot^S = O^S, Ot^A = -O^A.
The exchange b <-> d (and a <-> c) is an exact flavour symmetry of any flavour-blind regulator, so with
   <O[x]> = r_OO O[x] + r_OOt Ot[x],  <Ot[x]> = r_OtO O[x] + r_OtOt Ot[x]    (tree structures on the right, 4D)
one gets  <O^S> = (r_OO + r_OOt) O^S,  <O^A> = (r_OO - r_OOt) O^A,  <Ot^S> = (r_OtO + r_OtOt) O^S,  <Ot^A> = (r_OtO - r_OtOt) O^A.
"""
import pickle, sympy as sp
N, tau = sp.symbols('N tau')
R = pickle.load(open('rk2_results.pkl', 'rb'))
for name in ('ndr', 'hv'):
    r = R[name]; f = lambda e: sp.factor(sp.simplify(e))
    nS_, nA_ = r['O']['O'] + r['O']['Ot'], r['O']['O'] - r['O']['Ot']
    tS, tA = r['Ot']['O'] + r['Ot']['Ot'], r['Ot']['O'] - r['Ot']['Ot']
    print(f"{'NDR(BMU)' if name == 'ndr' else 'HV(tau)'}:")
    print("   flavour-projected, singlet-current form:   <T.O>  = ", f(nS_), "x T.O   for T in the 27 (symmetric, traceless): no admixture, any scheme")
    print("   same flavour tensor, colour-crossed form:  <T.Ot> = ", f(tS), "x T.O   -> normalisation mismatch", f(tS - nS_))
    # Delta I = 3/2 operator written with one colour-crossed term (4D-identical to the flavour-projected form):
    #   Q32 = O[sd;uu] + O[su;ud] - O[sd;dd]      versus      Q32' = O[sd;uu] + Ot[sd;uu] - O[sd;dd]
    # <Ot[sd;uu]> - <O[su;ud]> = (tS - nS) O^S[sd;uu] + (tA + nA) O^A[sd;uu],   O^A[sd;uu] = (O[sd;uu] - O[su;ud])/2 : pure Delta I = 1/2, (8,1)
    cS, cA = f(tS - nS_), f(tA + nA_)
    print("   Delta I = 3/2 operator with (sbar u)(ubar d) replaced by its 4D Fierz image (sbar_a d_b)(ubar_b u_a):")
    print("      <Q32'> - <Q32> = a_s [", cS, "] O^S[sd;uu] + a_s [", cA, "] O^A[sd;uu]")
    if name == 'hv':
        for t in (0, 1, 2):
            print(f"         tau = {t}:  O^S coefficient {f(cS.subs(tau, t))} (N=3: {cS.subs({tau: t, N: 3})}),  O^A [pure (8,1), Delta I = 1/2] coefficient {f(cA.subs(tau, t))} (N=3: {cA.subs({tau: t, N: 3})})")
print("""Reading: in a Fierz-breaking scheme the continuum image of the lattice (27,1) operator is pure (27,1) only if the
d-dimensional operator is flavour-projected with a single colour structure.  Written with the 4D-equivalent
colour-crossed term it has a finite (8,1), Delta I = 1/2 component of size (N+1) a_s (HV, tau = 0).  The lattice operator
(4D, Fierz exact) is the same object in both forms; the MS-bar operator is not.""")

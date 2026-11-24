"""One-loop checks for Track A (2D BMHV).  Run:  python3 oneloop.py
Every printed 'OK' is an exact symbolic identity (sympy), valid for arbitrary q=(q1,q2).
Conventions: Euclidean, S = psibar gamma.(d + i e A) psi, D0 = i pslash, S0 = -i pslash/p^2,
gamma5 = -i g1 g2, eps^{12} = +1, tr 1 = 2.  W = ln Z = -(1/2) A_mu(-q) Pi^{mu nu}(q) A_nu(q) + ...
"""
import sympy as sp
from bmhv2d import *

e = sp.Symbol('e', positive=True)
qv = {1: q1, 2: q2}
qt = {1: q2, 2: -q1}                     # qtilde^mu = eps^{mu nu} q_nu
delta = lambda m, n: 1 if m == n else 0
epst = lambda m, n: {(1, 2): 1, (2, 1): -1}.get((m, n), 0)
flipq = lambda ex: ex.subs({q1: -q1, q2: -q2}, simultaneous=True)
S0n = lambda M: -sp.I * M                # numerator of S0
ok = True

def check(name, expr):
    global ok
    z = sp.simplify(sp.expand(expr))
    good = (z == 0)
    ok &= good
    print(f"  [{'OK' if good else 'FAIL'}] {name}" + ('' if good else f'   residual = {z}'))

def finite(expr, name):
    pole, fin = laurent(expr)
    check(f"{name}: no 1/eps pole", pole)
    if fin.has(L):
        check(f"{name}: no log", sp.diff(fin, L))
    return fin

# ---------------------------------------------------------------- 1. vector Schwinger model
print("1. Vector model: Pi_V^{mu nu} = -e^2 int tr[g^mu S0(k) g^nu S0(k+q)]")
PiV = {}
for m in (1, 2):
    for n in (1, 2):
        B = loop(tr(mul(G[m], S0n(K), G[n], S0n(KQ))), 1, 1)
        PiV[m, n] = finite(-e**2 * B, f"Pi_V[{m}{n}]")
        check(f"Pi_V[{m}{n}] = (e^2/pi)(delta - q q/q^2)",
              PiV[m, n] - e**2 / sp.pi * (delta(m, n) - qv[m] * qv[n] / Q2))

# ---------------------------------------------------------------- 2. anomaly from evanescent operator
print("2. <Delta_5>(q) = <2 psibar g5 hat-dslash psi> at O(A):  coefficient of A_nu(q)")
print("   = 2 e int tr[g5 khat-slash kslash g^nu (kslash - qslash)] / (k^2 (k-q)^2)")
for n in (1, 2):
    I = flipq(loop(tr(mul(g5, Khat, K, G[n], KQ)), 1, 1))
    D5 = finite(2 * e * I, f"Delta5[{n}]")
    # expected: -(e/pi) eps^{mu nu} (i q_mu) A_nu
    expect = -(e / sp.pi) * sum(epst(m, n) * sp.I * qv[m] for m in (1, 2))
    check(f"<Delta5> = -(e/pi) eps^(mu nu) (i q_mu) A_nu, nu={n}", D5 - expect)
    # consistency with j5^mu = -i eps^{mu nu} j_nu and <j_nu> = -(i/e) Pi_V A
    viaPi = sum(sp.I * qv[m] * (-sp.I) * epst(m, r) * (-sp.I / e) * PiV[r, n] for m in (1, 2) for r in (1, 2))
    check(f"same as i q_mu <j5^mu> from Pi_V, nu={n}", D5 - viaPi)
I0 = loop(kh**2, 1, 1)
check("int khat^2/(k^2 (k+q)^2) = -1/(4 pi)  (local, q-independent)", laurent(I0)[1] + 1 / (4 * sp.pi))

# ---------------------------------------------------------------- 3. chiral model, standard BMHV coupling
print("3. Chiral model, standard BMHV coupling V = i e gbar^mu P_+ :")
def JR(a, sgn, m, n):
    return e**2 / (4 * sp.pi) * (a * delta(m, n) - (qv[m] + sgn * sp.I * qt[m]) * (qv[n] + sgn * sp.I * qt[n]) / Q2)
Pistd = {}
for m in (1, 2):
    for n in (1, 2):
        B = flipq(loop(tr(mul(G[m] * Pp, S0n(K), G[n] * Pp, S0n(KQ))), 1, 1))
        Pistd[m, n] = finite(-e**2 * B, f"Pi_std[{m}{n}]")
a_sym = sp.Symbol('a')
sol = None
for sgn in (1, -1):
    eqs = [sp.simplify(Pistd[m, n] - JR(a_sym, sgn, m, n)) for m in (1, 2) for n in (1, 2)]
    s = sp.solve(eqs, a_sym, dict=True)
    if s:
        sol = (s[0][a_sym], sgn)
print(f"   Jackiw-Rajaraman fit  Pi = e^2/(4pi) [a delta - (q + i s qt)(q + i s qt)/q^2]:  a = {sol[0]}, s = {sol[1]}")
check("standard BMHV chiral coupling gives a = 0", sol[0])
sJR = sol[1]
for n in (1, 2):
    div = sum(qv[m] * Pistd[m, n] for m in (1, 2))
    print(f"   q_mu Pi_std^(mu {n}) =", sp.simplify(div))
# R/2 part of the propagator never enters:
Schi = slash(k1, k2, 0); SchiQ = slash(k1 + q1, k2 + q2, 0)
for m in (1, 2):
    for n in (1, 2):
        d = tr(mul(G[m] * Pp, S0n(K), G[n] * Pp, S0n(KQ))) - tr(mul(G[m] * Pp, S0n(Schi), G[n] * Pp, S0n(SchiQ)))
        check(f"integrand uses only S_chi (R drops out) [{m}{n}]", d)

# integrand-level proof of a = 0, and the unitary window
print("3a. a = 0 at the integrand level; unitary window")
trace_ch = sum(tr(mul(G[m] * Pp, S0n(K), G[m] * Pp, S0n(KQ))) for m in (1, 2))
check("sum_mu tr[g^mu P+ kslash g^mu P+ (k+q)slash] = 0 identically (gbar^mu kbar-slash gbar_mu = 0)  => trace Pi_std = 0 => a = 0", trace_ch)
trace_v = sum(tr(mul(G[m], S0n(K), G[m], S0n(KQ))) for m in (1, 2))
check("vector: sum_mu tr[g^mu S g^mu S] numerator = 4 khat^2  (whole photon mass is evanescent)", trace_v - 4 * kh**2)
for m in (1, 2):
    for n in (1, 2):
        Pproj = lambda i, j: (delta(i, j) - sp.I * epst(i, j)) / 2
        check(f"Pi_std = P Pi_V P^T, P = (delta - i eps)/2  [{m}{n}]",
              Pistd[m, n] - sum(Pproj(m, i) * PiV[i, j] * Pproj(n, j) for i in (1, 2) for j in (1, 2)))
aa = sp.Symbol('a')
Mat = sp.Matrix(2, 2, lambda i, j: Q2 * delta(i, j) - qv[i + 1] * qv[j + 1] + JR(aa, sJR, i + 1, j + 1))
check("det[q^2 delta - q q + Pi_JR(a)] = (e^2/4pi)[(a-1) q^2 + (e^2/4pi) a^2]   (pole at m^2 = (e^2/4pi) a^2/(a-1))",
      Mat.det() - e**2 / (4 * sp.pi) * ((aa - 1) * Q2 + e**2 / (4 * sp.pi) * aa**2))

# ---------------------------------------------------------------- 3b. general couplings
print("3b. Standard BMHV, general coupling V = i e gbar^mu (c_+ P_+ + c_- P_-):")
cp, cm = sp.symbols('c_p c_m', real=True)
vG = lambda m: G[m] * (cp * Pp + cm * Pm)
Pigen = {}
for m in (1, 2):
    for n in (1, 2):
        B = flipq(loop(tr(mul(vG(m), S0n(K), vG(n), S0n(KQ))), 1, 1))
        Pigen[m, n] = finite(-e**2 * B, f"Pi_gen[{m}{n}]")
        expect = cp**2 * JR(0, sJR, m, n) + cm**2 * JR(0, -sJR, m, n) + cp * cm * e**2 / (2 * sp.pi) * delta(m, n)
        check(f"Pi_gen = c+^2 JR(a=0,s) + c-^2 JR(a=0,-s) + c+ c- (e^2/2pi) delta [{m}{n}]", Pigen[m, n] - expect)
        target = cp**2 * JR(1, sJR, m, n) + cm**2 * JR(1, -sJR, m, n)
        check(f"(sum of a=1 Weyl) - Pi_gen = (e^2/4pi)(c+ - c-)^2 delta [{m}{n}]",
              target - Pigen[m, n] - e**2 / (4 * sp.pi) * (cp - cm)**2 * delta(m, n))

# ---------------------------------------------------------------- 4. GW form with covariant R_A
print("4. GW/Luscher form for the P_+ -coupled Weyl fermion, action psibar P_- D_A Phat_+ psi:")
print("   delta W = Tr[delta D_A Phat_+ S_A] = Tr[delta D_A S_A P_-] = -delta A_mu K^{mu rho} A_rho,")
print("   K = -e^2 int tr[g^mu S0(k) g^rho S0(k-q) P_-]   (vector-like BMHV propagators)")
Kk = {}
for m in (1, 2):
    for r in (1, 2):
        B = flipq(loop(tr(mul(G[m], S0n(K), G[r], S0n(KQ), Pm)), 1, 1))
        Kk[m, r] = finite(-e**2 * B, f"K[{m}{r}]")
        cov = sp.Rational(1, 2) * sum((delta(m, n) - sp.I * epst(m, n)) * PiV[n, r] for n in (1, 2))
        check(f"K[{m}{r}] = (1/2)(delta - i eps) Pi_V  (covariant current)", Kk[m, r] - cov)
for m in (1, 2):
    for r in (1, 2):
        sym = (Kk[m, r] + Kk[r, m]) / 2
        asym = (Kk[m, r] - Kk[r, m]) / 2
        check(f"sym part of K[{m}{r}] = JR with a = 1, same chirality as standard coupling", sym - JR(1, sJR, m, r))
        check(f"antisym part of K[{m}{r}] = -i e^2/(4 pi) eps  (local: Bardeen-Zumino / measure term)",
              asym + sp.I * e**2 / (4 * sp.pi) * epst(m, r))
        check(f"sym K - Pi_std = (e^2/4pi) delta  [{m}{r}]", sym - Pistd[m, r] - e**2 / (4 * sp.pi) * delta(m, r))
for r in (1, 2):
    check(f"K^(m rho) q_rho = 0 (gauge-invariant current), m={r}", sum(Kk[r, s] * qv[s] for s in (1, 2)))
    cdiv = sum(qv[m] * Kk[m, r] for m in (1, 2))
    cons = sum(qv[m] * JR(1, sJR, m, r) for m in (1, 2))
    check(f"q_mu K^(mu {r}) = 2 x q_mu Pi_JR(a=1)  (covariant = 2 x consistent anomaly)", cdiv - 2 * cons)
    check(f"consistent anomaly q_mu Pi_JR(a=1)^(mu {r}) = -i s (e^2/4pi) qtilde^{r}, s = {sJR}",
          cons + sJR * e**2 / (4 * sp.pi) * sp.I * qt[r])

# ---------------------------------------------------------------- 5. literal Conjecture B: field-independent R0
print("5. Literal field-independent R:  S' = (gamma5-odd part of S_A) + R0/2,  D' = S'^{-1}")
print("   W'_2 = -Tr[D0 s2] + (1/2) Tr[D0 s1 D0 s1],  s_n = odd part of S_n")
def literal(vert, project=True):
    proj = odd if project else (lambda M: M)
    out = {}
    for m in (1, 2):
        for n in (1, 2):
            Vm, Vn = vert(m), vert(n)
            # T: tr[D0(k) (S0(k) V S0(k+q) V S0(k))^o], denominators (k^2)^2 (k+q)^2
            T = tr(mul(sp.I * K, proj(mul(S0n(K), Vm, S0n(KQ), Vn, S0n(K)))))
            # U: tr[D0(k) (S0(k) V S0(k+q))^o D0(k+q) (S0(k+q) V S0(k))^o], denominators (k^2)^2 ((k+q)^2)^2
            U = tr(mul(sp.I * K, proj(mul(S0n(K), Vm, S0n(KQ))), sp.I * KQ, proj(mul(S0n(KQ), Vn, S0n(K)))))
            out[m, n] = 2 * loop(T, 2, 1) - loop(U, 2, 2)
    # symmetrise under (mu<->nu, q -> -q)
    return {(m, n): sp.simplify((out[m, n] + flipq(out[n, m])) / 2) for m in (1, 2) for n in (1, 2)}

vV = lambda m: G[m]
vC = lambda m: G[m] * Pp
# engine sanity: without the projection the formula must reproduce the standard bubbles
M0 = literal(vV, project=False)
for m in (1, 2):
    for n in (1, 2):
        check(f"sanity (no projection) vector [{m}{n}]", laurent(-e**2 * M0[m, n])[1] - PiV[m, n])
M0c = literal(vC, project=False)
for m in (1, 2):
    for n in (1, 2):
        check(f"sanity (no projection) chiral [{m}{n}]", laurent(-e**2 * M0c[m, n])[1] - Pistd[m, n])

print("   vector model with field-independent R0:")
MV = literal(vV)
PiVp = {}
for key, val in MV.items():
    PiVp[key] = finite(-e**2 * val, f"Pi'_V{list(key)}")
    print(f"     Pi'_V{list(key)} - Pi_V = ", sp.simplify(PiVp[key] - PiV[key]))
print("   chiral model with field-independent R0:")
MC = literal(vC)
PiCp = {}
for key, val in MC.items():
    PiCp[key] = finite(-e**2 * val, f"Pi'_ch{list(key)}")
    print(f"     Pi'_ch{list(key)} - Pi_std = ", sp.simplify(PiCp[key] - Pistd[key]))

for key in PiVp:
    check(f"literal-R0 vector: Pi' - Pi_V = -(e^2/6pi) delta {list(key)}  (local, NOT transverse)",
          PiVp[key] - PiV[key] + e**2 / (6 * sp.pi) * delta(*key))
    check(f"literal-R0 chiral: Pi' = Pi_std (a stays 0) {list(key)}", PiCp[key] - Pistd[key])
print("   axial coupling gbar^mu gamma5 (c+ = 1, c- = -1) with field-independent R0:")
vA = lambda m: G[m] * g5
MA = literal(vA)
for key, val in MA.items():
    PiAp = finite(-e**2 * val, f"Pi'_A{list(key)}")
    PiA = Pigen[key].subs({cp: 1, cm: -1})
    check(f"literal-R0 axial: Pi' - Pi = +(e^2/6pi) delta {list(key)}  => shift = -(e^2/6pi) c+ c- delta",
          PiAp - PiA - e**2 / (6 * sp.pi) * delta(*key))

print("\nALL CHECKS PASSED" if ok else "\nSOME CHECKS FAILED")

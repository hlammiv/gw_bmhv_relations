"""Track J11 (1/3): explicit gamma matrices, Levi-Civita conventions and the Euclidean <-> Minkowski map
of epsilon structures.  Exact arithmetic (sympy) for the Dirac algebra, random complex vectors for the
4-form identities.  Nothing here reads the papers; the conventions quoted are typed in from their TeX
(see derivation/trackJ11/trackJ11_signs.tex, Table 1).

Dictionary under test (fixed once and for all):
  Minkowski: g = diag(+,-,-,-), x^mu = (t, x^1, x^2, x^3), gamma5_M = i g^0 g^1 g^2 g^3.
  Wick:      x^0 = -i x_4, x^k = x_k  (t = -i tau, e^{-iHt} -> e^{-H tau}); one-forms a_0 = i a_4, a_k = a_k
             (lower Minkowski components), d^4x_M = -i d^4x_E, i S_M = -S_E, Gamma_M = i W_E.
  Euclid:    gE_4 = g^0, gE_k = -i g^k (forced by  g^mu d_mu = i gE_mu dE_mu), gamma5_E = gE_1 gE_2 gE_3 gE_4,
             eps_1234 = +1  (Track B/J conventions).
"""
import itertools, sys
import numpy as np
import sympy as sp

I = sp.I
ok_all = True
def check(name, cond):
    global ok_all
    ok_all &= bool(cond)
    print(f"[{'PASS' if cond else 'FAIL'}] {name}")

def perm_sign(p):
    p = list(p); s = 1
    for i in range(len(p)):
        for j in range(i+1, len(p)):
            if p[i] > p[j]: s = -s
    return s

def eps(idx, n=4):
    return perm_sign(idx) if len(set(idx)) == n else 0

# ---------------------------------------------------------------- 4D Minkowski gammas (Weyl rep)
s0 = sp.eye(2); s1 = sp.Matrix([[0, 1], [1, 0]]); s2 = sp.Matrix([[0, -I], [I, 0]]); s3 = sp.Matrix([[1, 0], [0, -1]])
Z = sp.zeros(2)
def blk(a, b, c, d): return sp.Matrix(sp.BlockMatrix([[a, b], [c, d]]))
gM = [blk(Z, s0, s0, Z)] + [blk(Z, s, -s, Z) for s in (s1, s2, s3)]       # upper index gamma^mu
eta = sp.diag(1, -1, -1, -1)
gMl = [sum((eta[m, n]*gM[n] for n in range(4)), sp.zeros(4)) for m in range(4)]  # lower index gamma_mu
E4 = sp.eye(4)
check("Minkowski Clifford {g^mu, g^nu} = 2 eta^{mu nu}",
      all((gM[m]*gM[n] + gM[n]*gM[m]) == 2*eta[m, n]*E4 for m in range(4) for n in range(4)))
g5M = I*gM[0]*gM[1]*gM[2]*gM[3]
check("gamma5_M = i g^0 g^1 g^2 g^3: hermitian, squares to 1", g5M == g5M.H and g5M*g5M == E4)

print("\n== 1. tr[g5 g^mu g^nu g^rho g^sigma] = c * eps^{mu nu rho sigma} for gamma5 = i g0 g1 g2 g3")
def tr5(g5, G, idx): return (g5*G[idx[0]]*G[idx[1]]*G[idx[2]]*G[idx[3]]).trace()
for s_M in (+1, -1):
    vals = set()
    for idx in itertools.product(range(4), repeat=4):
        e = eps(idx)
        t = sp.simplify(tr5(g5M, gM, idx))
        if e == 0:
            # with repeated indices the totally antisymmetric part vanishes; the trace need not
            continue
        vals.add(sp.simplify(t/(s_M*e)))
    print(f"   eps^0123 = {s_M:+d}:  c = {vals}")
c_up = sp.simplify(tr5(g5M, gM, (0, 1, 2, 3)))
check("tr[g5 g^0 g^1 g^2 g^3] = -4i  (=> c = -4i for eps^0123=+1 [BM, BS review]; +4i for eps^0123=-1)", c_up == -4*I)
# antisymmetrised check over all index sets (full tensor identity, both conventions)
def anti_tr(g5, G):
    T = {}
    for idx in itertools.product(range(4), repeat=4):
        if len(set(idx)) < 4: continue
        T[idx] = sp.simplify(tr5(g5, G, idx))
    return T
T = anti_tr(g5M, gM)
check("tr[g5 g^a g^b g^c g^d] = -4i eps^{abcd} (eps^0123=+1) for all 24 orderings", all(T[k] == -4*I*eps(k) for k in T))

print("\n== 2. Paper definitions gamma5 = -(i/4!) eps_{mu nu rho sigma} g^mu g^nu g^rho g^sigma")
# BM (2004.14398 eq. Gamma5BMdef) and BS review (2303.09120 eq. gamma5epsilonDef): eps^{0123}=+1, eps_{0123}=-1
def eps_low(idx, s_up):  # lower-index eps with mostly-minus metric: eps_{0123} = -eps^{0123}
    return -s_up*eps(idx)
g5_def = sp.zeros(4)
for idx in itertools.permutations(range(4)):
    g5_def += eps_low(idx, +1)*gM[idx[0]]*gM[idx[1]]*gM[idx[2]]*gM[idx[3]]
g5_def = sp.simplify(-I/24*g5_def)
check("BM / BS: -(i/4!) eps_{..} g g g g with eps^0123=+1 equals i g0 g1 g2 g3", g5_def == g5M)

print("\n== 3. BM eq. (ABJ): Tr({g^a,g5} g_a g_mu g_nu g_rho g_sigma) in BMHV, d = 4 + n, n = 2 explicit")
# d = 6 Clifford algebra (8x8), extra directions with metric -1 (mostly minus), gamma5 = BMHV gamma5 (4D product)
sx = [s1, s2, s3]
def kron(*ms):
    out = ms[0]
    for m in ms[1:]: out = sp.kronecker_product(out, m)
    return out
# build 6D gammas: G^mu = gM^mu (x) s3 for mu<4 ;  G^4 = 1_4 (x) i s1 ;  G^5 = 1_4 (x) i s2   (G^a^2 = -1)
G6 = [kron(gM[m], s3) for m in range(4)] + [kron(sp.eye(4), I*s1), kron(sp.eye(4), I*s2)]
eta6 = sp.diag(1, -1, -1, -1, -1, -1)
E8 = sp.eye(8)
check("6D Clifford with mostly-minus metric", all((G6[a]*G6[b]+G6[b]*G6[a]) == 2*eta6[a, b]*E8 for a in range(6) for b in range(6)))
G5 = kron(g5M, sp.eye(2))     # BMHV gamma5: anticommutes with barred, commutes with hatted
check("BMHV gamma5: {g5, gbar}=0, [g5, ghat]=0",
      all((G5*G6[m] + G6[m]*G5) == sp.zeros(8) for m in range(4)) and all((G5*G6[a] - G6[a]*G5) == sp.zeros(8) for a in (4, 5)))
G6l = [eta6[a, a]*G6[a] for a in range(6)]
n_hat = 2
lhs = {}
for idx in [(0, 1, 2, 3), (1, 0, 2, 3), (3, 2, 1, 0)]:
    M = sp.zeros(8)
    for a in range(6):
        M += (G6[a]*G5 + G5*G6[a])*G6l[a]
    t = (M*G6l[idx[0]]*G6l[idx[1]]*G6l[idx[2]]*G6l[idx[3]]).trace()/2   # normalise tr 1 = 4
    lhs[idx] = sp.simplify(t)
print("   computed Tr(...)_{0123} =", lhs[(0, 1, 2, 3)], "  (n = d-4 =", n_hat, ")")
print("   BM print: +8 i (d-4) eps_{0123} = ", 8*I*n_hat*eps_low((0, 1, 2, 3), +1))
print("   with their stated eps^0123=+1 (eps_0123=-1) the trace is -8 i (d-4) eps_{mu nu rho sigma}:",
      all(lhs[k] == -8*I*n_hat*eps_low(k, +1) for k in lhs))
check("BM eq.(ABJ) as printed (+8i(d-4)eps) is consistent only with tr[g5 gggg] = +4i eps, i.e. NOT with their eq_def + eps^0123=+1",
      all(lhs[k] == +8*I*n_hat*eps_low(k, -1) for k in lhs) and not all(lhs[k] == +8*I*n_hat*eps_low(k, +1) for k in lhs))

print("\n== 4. CFV (2205.10381) l.1031: tr(g^mu g^nu g^rho g^sigma g5) = 4 i eps^{mu nu rho sigma}")
t_cfv = (gM[0]*gM[1]*gM[2]*gM[3]*g5M).trace()
print("   with gamma5 = i g0g1g2g3: tr(g0 g1 g2 g3 g5) =", sp.simplify(t_cfv), " -> requires eps^0123 =", sp.simplify(t_cfv/(4*I)))

print("\n== 5. Euclidean gammas from the Wick map and gamma5_E vs gamma5_M")
def euclid(sgn_t=+1, s4=+1):
    """x^0 = -i*sgn_t*x_4 ; gE_4 = s4 g^0 ; gE_k fixed by covariance of the slash"""
    # g^0 d_0 + g^k d_k ; d_0 = i sgn_t d_4 ; require = (i sgn_t s4) (gE_4 d_4 + gE_k d_k)
    pref = I*sgn_t*s4
    gE4 = s4*gM[0]
    gEk = [gM[k]/pref for k in (1, 2, 3)]
    return gEk + [gE4], pref
gE, pref = euclid()
check("gE hermitian and {gE_mu, gE_nu} = 2 delta", all(g == g.H for g in gE) and
      all((gE[a]*gE[b]+gE[b]*gE[a]) == 2*(1 if a == b else 0)*E4 for a in range(4) for b in range(4)))
check("gE_k = -i g^k (x^0 = -i x_4, gE_4 = g^0)", all(gE[k] == -I*gM[k+1] for k in range(3)))
g5E = gE[0]*gE[1]*gE[2]*gE[3]
check("gamma5_E = gE1 gE2 gE3 gE4 = - gamma5_M   [P]", sp.simplify(g5E + g5M) == sp.zeros(4))
TE = {idx: sp.simplify((g5E*gE[idx[0]]*gE[idx[1]]*gE[idx[2]]*gE[idx[3]]).trace())
      for idx in itertools.permutations(range(4))}
check("Euclid: tr[g5E gE_mu gE_nu gE_rho gE_sigma] = 4 eps_{mu nu rho sigma}, eps_1234 = 1 (Track B/J)",
      all(TE[k] == 4*eps(k) for k in TE))
for sgn_t, s4 in [(+1, -1), (-1, +1), (-1, -1)]:
    g, _ = euclid(sgn_t, s4); g5 = g[0]*g[1]*g[2]*g[3]
    rel = '+' if sp.simplify(g5 - g5M) == sp.zeros(4) else ('-' if sp.simplify(g5 + g5M) == sp.zeros(4) else '?')
    print(f"   variant x^0 = {'-' if sgn_t > 0 else '+'}i x_4, gE_4 = {'+' if s4 > 0 else '-'}g^0 :  gamma5_E = {rel}gamma5_M")
print("   => the sign of gamma5_E/gamma5_M is fixed by the direction of the Wick rotation only;"
      " for the physical one (t = -i tau) gamma5_E = -gamma5_M: Euclidean P_R = Minkowski P_L.")
# slash and axial current continuation
p4 = sp.symbols('p1:5')
pM_low = [I*p4[3], p4[0], p4[1], p4[2]]          # p_0 = i p_4 (one-form)
slM = sum((gM[m]*pM_low[m] for m in range(4)), sp.zeros(4))
slE = sum((gE[m]*p4[m] for m in range(4)), sp.zeros(4))
check("g^mu p_mu = i gE_mu p_mu (so i S_M = -S_E with S_E = int psibar gE.(d+iA) psi)", sp.simplify(slM - I*slE) == sp.zeros(4))
check("g^mu g5_M p_mu = -i gE_mu g5_E p_mu  (=> d.j5_M = -i d.j5_E)", sp.simplify(slM*g5M + I*slE*g5E) == sp.zeros(4))

print("\n== 6. epsilon 4-forms under the Wick map (random complex one-forms)")
rng = np.random.default_rng(11)
def epsM(vs, s_M):   # eps^{mu nu rho sigma} a_mu b_nu c_rho d_sigma, lower components
    return s_M*sum(eps(p)*np.prod([vs[j][p[j]] for j in range(4)]) for p in itertools.permutations(range(4)))
def epsE(vs):
    return sum(eps(p)*np.prod([vs[j][p[j]] for j in range(4)]) for p in itertools.permutations(range(4)))
for s_M in (+1, -1):
    ratios = []
    for _ in range(5):
        vE = [rng.normal(size=4)+1j*rng.normal(size=4) for _ in range(4)]       # Euclid components (1,2,3,4)
        vM = [np.array([1j*v[3], v[0], v[1], v[2]]) for v in vE]               # Minkowski lower (0,1,2,3)
        ratios.append(epsM(vM, s_M)/epsE(vE))
    r = np.mean(ratios)
    print(f"   eps^0123={s_M:+d}: eps_M(abcd)/eps_E(abcd) = {np.round(r, 12)}  spread {np.ptp(ratios):.1e}")
    check(f"   ratio = -i eps^0123/eps_1234 (eps^0123={s_M:+d})", abs(r - (-1j*s_M)) < 1e-12)
    print(f"   with d^4x_M = -i d^4x_E:  int_M eps^(..)X = {(-1j)*(-1j*s_M):+.0f} * int_E eps_(..)X")
# scalar contraction a.b
vE = [rng.normal(size=4) for _ in range(2)]; vM = [np.array([1j*v[3], v[0], v[1], v[2]]) for v in vE]
check("a^mu b_mu (Minkowski) = -(a.b)_E", abs(vM[0][0]*vM[1][0] - vM[0][1:]@vM[1][1:] + vE[0]@vE[1]) < 1e-12)

print("\n== 7. eps F F and E.B (Minkowski, A^mu = (phi, A), F_0i = E_i, F_ij = -eps_ijk B_k)")
Ev = sp.symbols('E1:4'); Bv = sp.symbols('B1:4')
F = sp.zeros(4)
for i in range(3):
    F[0, i+1] = Ev[i]; F[i+1, 0] = -Ev[i]
    for j in range(3):
        F[i+1, j+1] = -sum(eps((i, j, k), 3)*Bv[k] for k in range(3))
for s_M in (+1, -1):
    eFF = sp.expand(s_M*sum(eps(p)*F[p[0], p[1]]*F[p[2], p[3]] for p in itertools.permutations(range(4))))
    print(f"   eps^0123={s_M:+d}: eps^(mu nu rho sigma) F_mu nu F_rho sigma =", eFF)
EdB = sum(Ev[i]*Bv[i] for i in range(3))
check("eps FF = -8 eps^0123 E.B", sp.expand(sum(eps(p)*F[p[0], p[1]]*F[p[2], p[3]] for p in itertools.permutations(range(4))) + 8*EdB) == 0)

print("\n== 8. A4: Euclidean X_A = d.j5_E = cE eps_E FF,  cE = -e^2/16pi^2  ->  Minkowski")
e = sp.symbols('e', positive=True)
cE = -e**2/(16*sp.pi**2)
for s_M in (+1, -1):
    # d.j5_M = -i d.j5_E ; eps_E FF = eps_M FF / (-i s_M)  =>  d.j5_M = -i cE eps_M FF/(-i s_M) = cE/s_M eps_M FF
    cM = sp.simplify(cE/s_M)
    print(f"   eps^0123={s_M:+d}: d.j5_M = ({cM}) eps FF = ({sp.simplify(cM*(-8*s_M))}) E.B")
check("A4 Minkowski form for eps^0123=-1: +(e^2/16pi^2) eps FF = +(e^2/2pi^2) E.B (as in trackB.tex)",
      sp.simplify(cE/(-1) - e**2/(16*sp.pi**2)) == 0 and sp.simplify(cE/(-1)*8 - e**2/(2*sp.pi**2)) == 0)
# physical anchor: gamma5_M = +1 <-> positive helicity for a positive-energy massless spinor
pz = 1
H = gM[0]*(gM[3]*pz)          # Dirac Hamiltonian alpha.p = g^0 g^k p^k for p along +z (p^3 = 1)
Sz = I/2*(gM[1]*gM[2] - gM[2]*gM[1])
evs = H.eigenvects()
hel_ok = True
for val, mult, vecs in evs:
    if val == 1:
        for v in vecs:
            # within the E=+|p| eigenspace, gamma5 and Sz are simultaneously diagonal
            hel_ok &= sp.simplify(g5M*v - Sz*v) == sp.zeros(4, 1)
check("positive energy, p along +z: gamma5_M = i g0g1g2g3 acts as 2 S_z = helicity (gamma5=+1 is right-handed)", hel_ok)
print("   Landau-level counting (standard, [argued]): dN_R/dt = +q^2 E.B/(4 pi^2) per volume, so d.j5 = +q^2 E.B/(2 pi^2).")

print("\n== 9. 2D: Euclid (Track A/J): g1 = s1, g2 = s2, g5E = -i g1 g2, tr[g5 g_mu g_nu] = 2 i eps_mu nu, eps_12 = 1")
g1, g2 = s1, s2
g5E2 = -I*g1*g2
check("2D Euclid tr[g5 g1 g2] = 2i", (g5E2*g1*g2).trace() == 2*I)
# Wick: x^0 = -i x_2 ; g^0 = gE_2, g^1 = i gE_1 (so that g^mu d_mu = i gE.dE)
gM2 = [g2, I*g1]
eta2 = sp.diag(1, -1)
check("2D Minkowski Clifford", all((gM2[a]*gM2[b]+gM2[b]*gM2[a]) == 2*eta2[a, b]*sp.eye(2) for a in range(2) for b in range(2)))
g5M2 = gM2[0]*gM2[1]
check("2D: gamma5_M = g^0 g^1 equals gamma5_E = -i g1 g2 (sign +, unlike 4D)  [P]", sp.simplify(g5M2 - g5E2) == sp.zeros(2))
print("   tr[g5_M g^0 g^1] =", (g5M2*gM2[0]*gM2[1]).trace(), " => tr[g5 g^mu g^nu] = 2 eps^{mu nu} with eps^01 = +1")
# right movers: d_t psi = - g^0 g^1 d_x psi = -g5 d_x psi -> g5=+1 moves right
check("2D: Dirac Hamiltonian H = alpha p with alpha = g^0 g^1 = gamma5_M, so gamma5 = +1 are right movers (E = +p)", sp.simplify(gM2[0]*gM2[1] - g5M2) == sp.zeros(2))
for s01 in (+1,):
    # eps^{mu nu} F_mu nu = 2 s01 F_01 ; F_01 = i d2A1 - d1(iA2) = -i F12_E ; d.j5_M = i d.j5_E
    # d.j5_E = cE2 eps_E F ;  eps_E F = 2 F12_E = 2 i F_01 = i s01 eps_M F  => d.j5_M = i cE2 i s01 eps_M F = -s01 cE2 eps_M F
    cE2 = -e/(2*sp.pi)          # Track A: d.j5 = -(e/2pi) eps F (Euclid)
    cM2 = -s01*cE2
    print(f"   eps^01={s01:+d}: Track A  d.j5_M = ({cM2}) eps^(mu nu) F_mu nu = ({2*cM2}) F_01 = ({2*cM2}) E")
print("   [argued] physical: d.j5 = +(q/pi) E for charge q (q E > 0 pushes right movers up); D = d + ieA has q = e: agrees.")
# direct numeric check of the 2D two-form map
vE2 = [rng.normal(size=2)+1j*rng.normal(size=2) for _ in range(2)]
vM2 = [np.array([1j*v[1], v[0]]) for v in vE2]
rM = vM2[0][0]*vM2[1][1] - vM2[0][1]*vM2[1][0]; rEu = vE2[0][0]*vE2[1][1] - vE2[0][1]*vE2[1][0]
check("2D: eps^{mu nu}_M a_mu b_nu = -i eps^01 eps_E ab", abs(rM/rEu + 1j) < 1e-12)

print("\nALL PASS" if ok_all else "\nSOME FAILED")
sys.exit(0 if ok_all else 1)

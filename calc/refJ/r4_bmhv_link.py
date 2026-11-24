"""Referee, Track J, question B: the step that connects BMHV to the Pauli-Villars Jacobian.
(1) Integrand-level identity (finite matrices, explicit 6D Clifford algebra = 4 'bar' + 2 'hat' gammas,
    gamma5 = product of the four bar gammas, so it anticommutes with bar and COMMUTES with hat gammas: BMHV).
    BMHV operator for 4D external fields at fixed evanescent loop momentum khat:
         D_BMHV = Dbar_A + i khat-slash,    Dbar_A = gbar_mu (d_mu + i R_mu P_R)      (sterile partner)
    gauge variation of W = -ln det D_BMHV:   delta W = -i Tr[ alpha g5 D_BMHV^-1 (i khat-slash) ]
    Claim:  Tr[ alpha g5 (Dbar_A + i khat-slash)^-1 i khat-slash ] = (trace normalisation) x  mu Tr_4D[ alpha g5 (D_A + mu)^-1 ],  mu = |khat|
    i.e.    delta W_BMHV = - Int d^{-2eps}khat  J_{|khat|}[alpha; A]     exactly, mode by mode.
(2) The scale-free measure, including the log-divergent n=1 piece, by sympy:
       direct d-dim:  16pi^2 Int d^dk/(2pi)^d khat^2/(k^2+Delta)^2  -> +Delta   (d -> 4)
       lemma:  Int d^{-2eps}khat g(khat^2) = g(0+) - [g]_{s^0},  g(s) = s (ln(Lam^2/(s+Delta)) - 1)   ->  0 - (-Delta) = +Delta
    so  -Int d^{-2eps}khat J_{|khat|} = [J_m]_{m^0} - J_{0+}, and the m^2 ln Lam^2, m^2 ln m^2, m^2 terms drop."""
import numpy as np, sympy as sp
rng = np.random.default_rng(11)
s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1, -1]).astype(complex); e = np.eye(2)
def kron(*a):
    out = np.eye(1)
    for x in a: out = np.kron(out, x)
    return out
G6 = [kron(s1, e, e), kron(s2, e, e), kron(s3, s1, e), kron(s3, s2, e), kron(s3, s3, s1), kron(s3, s3, s2)]   # 8x8
for a in range(6):
    for b in range(6): assert np.allclose(G6[a]@G6[b]+G6[b]@G6[a], 2*(a == b)*np.eye(8))
gb, gh = G6[:4], G6[4:]
g5 = gb[0]@gb[1]@gb[2]@gb[3]
assert all(np.allclose(g5@g+g@g5, 0) for g in gb) and all(np.allclose(g5@g-g@g5, 0) for g in gh)
PR8 = (np.eye(8)+g5)/2
# genuine 4D matrices for the Pauli-Villars side
g4 = [np.kron(s1, s1), np.kron(s1, s2), np.kron(s1, s3), np.kron(s2, e)]
g54 = g4[0]@g4[1]@g4[2]@g4[3]; PR4 = (np.eye(4)+g54)/2
N = 7
def rh():
    a = rng.normal(size=(N, N))+1j*rng.normal(size=(N, N)); return (a+a.conj().T)/2
dmu = [1j*rh() for _ in range(4)]            # stand-ins for d_mu (anti-hermitian, non-commuting: nothing below uses [d,d]=0)
R = [rh() for _ in range(4)]; al = rh()
def Dop(gs, PR): return sum(np.kron(dmu[mu] + 0*R[mu], gs[mu]) + 1j*np.kron(R[mu], gs[mu]@PR) for mu in range(4))
ok = True
for trial in range(3):
    kh = rng.normal(size=2); mu = np.linalg.norm(kh)
    khs = np.kron(np.eye(N), kh[0]*gh[0] + kh[1]*gh[1])
    DB = Dop(gb, PR8) + 1j*khs
    lhs = np.trace(np.kron(al, g5)@np.linalg.inv(DB)@(1j*khs))
    rhs = mu*np.trace(np.kron(al, g54)@np.linalg.inv(Dop(g4, PR4) + mu*np.eye(4*N)))
    print(f"  khat={kh.round(3)}: Tr[alpha g5 D_BMHV^-1 i khat-slash] = {lhs:.10f} ;  2 x mu Tr_4[alpha g5 (D_A+mu)^-1] = {2*rhs:.10f}   (8x8 rep: tr 1 = 2 x 4)")
    ok &= abs(lhs - 2*rhs) < 1e-10*abs(lhs)
print("  integrand-level identity  delta W_BMHV = -Int d^{-2eps}khat J_|khat| :", "PASS" if ok else "FAIL")
# (2)
eps, Dl, s, Lam = sp.symbols('epsilon Delta s Lambda', positive=True)
d = 4 - 2*eps
# Int d^dk/(2pi)^d khat^2/(k^2+Delta)^2 = ((d-4)/d) Int k^2/(k^2+Delta)^2 = ((d-4)/d) (d/2) Gamma(1-d/2)/Gamma(2) Delta^(d/2-1)/(4pi)^(d/2)
direct = sp.limit(sp.simplify((d-4)/d*(d/2)*sp.gamma(1-d/2)*Dl**(d/2-1)*(4*sp.pi)**(2-d/2)), eps, 0)
g = s*(sp.log(Lam**2/(s+Dl)) - 1)
gs0 = sp.series(g.subs(s, 1/sp.Symbol('t', positive=True)), sp.Symbol('t', positive=True), 0, 1).removeO()
t = sp.Symbol('t', positive=True)
const = sp.simplify(sp.limit(g.subs(s, 1/t) - (1/t)*(sp.log(Lam**2*t) - 1), t, 0))     # s^0 coefficient at large s
print(f"  direct d-dim: 16pi^2 Int khat^2/(k^2+Delta)^2 -> {direct};   lemma: g(0+) - [g]_s^0 = 0 - ({const}) = {-const}")
print("  => for n=1:  -Int d^{-2eps}khat J = -(-2i p_mu) Int_x [x(1-x)p^2] = (i/3) p^2 p_mu = [J_m]_{m^0}; the m^2(ln Lam^2 - ln m^2 - 1) piece is annihilated.")

"""Referee, Track J: an independent, non-diagrammatic check of the abelian quartic coefficient 1/12 and of the
m^2 log term, from the determinant itself in a CONSTANT abelian field (sterile partner).
In the chiral basis D_A + m at momentum k is [[m, i sigma.(k+A)],[i sigmabar.k, m]] (R sees k+A, L sees k), so
    det_spin(D_A+m)(k) = m^4 + 2 m^2 k.(k+A) + k^2 (k+A)^2          (checked numerically below)
    W_PV/Vol = -ln det calD_m = Int d^4k/(2pi)^4 { ln[m^4 + 2 m^2 k.(k+A) + k^2 (k+A)^2] - ln k^2 - ln (k+A)^2 } + const.
A constant abelian A has F=0, so W_PV + C_E must be A independent up to the divergent m^2 A^2 term:
    prediction from the note (eq. (CE) abelian, and its n=1 display):
    16 pi^2 W_PV/Vol = - m^2 (ln(Lam^2/m^2) + c) A^2 + (1/12)(A^2)^2 + O(A^6/m^2).
Sharp cutoff |k| < Lam on the common integrand.  Units 1/16pi^2."""
import numpy as np
from numpy.polynomial.legendre import leggauss
# --- check of the determinant formula with explicit matrices
rng = np.random.default_rng(1)
s = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.diag([1, -1]).astype(complex)]
gam = [np.kron(s[0], si) for si in s] + [np.kron(s[1], np.eye(2))]
g5 = gam[0]@gam[1]@gam[2]@gam[3]; PR = (np.eye(4)+g5)/2
for _ in range(3):
    k, A, m = rng.normal(size=4), rng.normal(size=4), 0.9
    M = sum(1j*(k[mu]*gam[mu] + A[mu]*gam[mu]@PR) for mu in range(4)) + m*np.eye(4)
    det = np.linalg.det(M); pred = m**4 + 2*m*m*k@(k+A) + (k@k)*((k+A)@(k+A))
    assert abs(det-pred) < 1e-10*abs(pred), (det, pred)
print("det_spin(D_A+m)(k) = m^4 + 2 m^2 k.(k+A) + k^2 (k+A)^2 : verified with explicit matrices")

def radial_nodes(Lam, A, m, npan=60, ng=40):
    """composite Gauss-Legendre on [0,Lam] with panel edges refined near k=A and geometric towards Lam"""
    edges = np.unique(np.concatenate([np.linspace(0, 2*max(A, 1e-3), 13), np.geomspace(2*max(A, 1e-3), Lam, npan)]))
    edges = np.unique(np.concatenate([edges, [A]]))
    x, w = leggauss(ng); ks, ws = [], []
    for a, b in zip(edges[:-1], edges[1:]):
        ks.append(0.5*(b-a)*x + 0.5*(b+a)); ws.append(0.5*(b-a)*w)
    return np.concatenate(ks), np.concatenate(ws)
c, wc = leggauss(200)       # c = cos(theta); Int_0^pi sin^2 th dth f = Int_-1^1 sqrt(1-c^2) f dc
wang = wc*np.sqrt(1-c*c)
def Fpieces(A, m, Lam, ksplit=4.0):
    k, wk = radial_nodes(Lam, A, m)
    K, C = np.meshgrid(k, c, indexing='ij')
    kk = K*K; kA = K*A*C; kpA2 = kk + 2*kA + A*A
    lo = k < ksplit
    # small k: direct logs (massive loop with A=0 subtracted), massless angular mean in closed form
    lnmass = np.log(m**4 + 2*m*m*(kk + kA) + kk*kpA2) - 2*np.log(kk + m*m)
    Imass = (4/np.pi)*np.sum((wk*k**3*(lnmass@wang)))
    mean = np.where(k > A, A*A/(2*kk[:, 0]), np.log(A*A/kk[:, 0]) + kk[:, 0]/(2*A*A))
    Imless = (4/np.pi)*(np.pi/2)*np.sum(wk*k**3*mean)
    # W_PV integrand, assembled without large cancellations for k > ksplit:
    #   ln det - ln k^2 - ln(k+A)^2 - [same at A=0] = log1p((m^4+2m^2 k.(k+A))/(k^2 (k+A)^2)) - 2 log1p(m^2/k^2)
    hi = np.log1p((m**4 + 2*m*m*(kk + kA))/(kk*kpA2)) - 2*np.log1p(m*m/kk)
    dlo = (lnmass@wang) - (np.pi/2)*mean
    IW = (4/np.pi)*np.sum(wk*k**3*np.where(lo, dlo, hi@wang))
    return Imass, Imless, IW
m = 1.0
print("\n== fit of 16pi^2 W_PV/Vol = c2 A^2 + c4 A^4 + c6 A^6 + c8 A^8  (m=1)")
As = np.array([0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5])
for Lam in (50.0, 200.0, 800.0, 3200.0):
    P = np.array([Fpieces(A, m, Lam) for A in As]); Im, I0, IW = P[:, 0], P[:, 1], P[:, 2]
    V = np.vander(As**2, 5, increasing=True)[:, 1:]
    cW = np.linalg.lstsq(V, IW, rcond=None)[0]
    cM = np.linalg.lstsq(V, Im, rcond=None)[0]; c0 = np.linalg.lstsq(V, I0, rcond=None)[0]
    L = np.log(Lam**2/m**2)
    print(f" Lam={Lam:6.0f}:  W_PV:  c2 = {cW[0]:+.6f}  [c2 + ln(Lam^2/m^2) = {cW[0]+L:+.5f}]   c4 = {cW[1]:+.6f}  [1/12 = {1/12:.6f}]   c6 = {cW[2]:+.5f}")
    print(f"              massive loop alone (sharp cutoff): c2 = {cM[0]:+.4f} [Lam^2/2 - ... = {Lam**2/2:.1f}+...]  c4 = {cM[1]:+.6f}")
    print(f"              massless loop alone (sharp cutoff): c2 = {c0[0]:+.4f}  c4 = {c0[1]:+.6f}   [exact: Lam^2/2 and -1/12]")
print("""
Reading: (1) the m^0 quartic term of W_PV is +(1/12)(A^2)^2/16pi^2 = -C_E|quartic, i.e. C_E = -(1/12)(A^2)^2 and S_fct(Mink.) = +(1/12)(A^2)^2:
             agrees with the note and with 2109.11042, by a route with no Feynman diagrams and no Taylor expansion in momenta.
         (2) the quadratic term is -m^2 (ln(Lam^2/m^2) + c) A^2: log-divergent m^2 x photon mass term, as claimed (claim 2).
         (3) with a sharp momentum cutoff the 1/12 sits ENTIRELY in the massless loop (a surface term), and the massive
             loop has no quartic term: where the constant sits is regulator dependent; only g(0)-g(m) is meaningful.
             The note's J_m = i m Tr[alpha_A g5 (D+m)^-1] is the variation of g(0)-g(m), not of -g(m) alone, in such a regulator.""")

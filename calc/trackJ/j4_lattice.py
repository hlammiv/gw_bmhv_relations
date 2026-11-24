"""Track J, task 1: finite-matrix tests of the CKS relation for G = chiral U(1) gauge transformations.
2D lattice, naive fermion, antiperiodic b.c.; psi_R couples to the links, psi_L is sterile:
   D[U] = sum_mu gamma_mu ( nabla_mu[U] P_R + nabla_mu[1] P_L ),   calD_m[U] = m D (D+m)^{-1}  (CKS Pauli-Villars solution).
Gauge transformation g(x)=exp(i alpha(x)):  U'_mu(x) = g(x) U_mu(x) g(x+mu)^*,
   fermions  chi -> Uf chi,  Uf = g P_R + P_L ;  chibar -> chibar Ub,  Ub = P_L g^-1 + P_R.
Every operator at U' is rebuilt from the transformed links; nothing is obtained by conjugation."""
import numpy as np
rng = np.random.default_rng(5)
g1 = np.array([[0, 1], [1, 0]], complex); g2 = np.array([[0, -1j], [1j, 0]]); g5 = -1j*g1@g2
PR = (np.eye(2)+g5)/2; PL = (np.eye(2)-g5)/2; gam = [g1, g2]
ok = True
def rep(name, val, tol=1e-9):
    global ok
    good = val < tol; ok &= good; print(f"[{'PASS' if good else 'FAIL'}] {name}: {val:.3e}")
def idx(x, y, L): return (x % L)*L + (y % L)
def nabla(U, L):
    """symmetric covariant difference, antiperiodic in both directions; U[mu,x,y]"""
    out = []
    for mu in range(2):
        M = np.zeros((L*L, L*L), complex)
        for x in range(L):
            for y in range(L):
                xp = (x+1, y) if mu == 0 else (x, y+1); xm = (x-1, y) if mu == 0 else (x, y-1)
                sp = -1 if (xp[mu] >= L) else 1; sm = -1 if (xm[mu] < 0) else 1
                M[idx(x, y, L), idx(*xp, L)] += 0.5*sp*U[mu, x, y]
                M[idx(x, y, L), idx(*xm, L)] -= 0.5*sm*np.conj(U[mu, xm[0] % L, xm[1] % L])
        out.append(M)
    return out
def Dop(U, L):
    nU = nabla(U, L); n1 = nabla(np.ones_like(U), L)
    return sum(np.kron(nU[mu], gam[mu]@PR) + np.kron(n1[mu], gam[mu]@PL) for mu in range(2))
def calD(U, L, m):
    D = Dop(U, L); n = D.shape[0]
    return m*D@np.linalg.inv(D + m*np.eye(n))
def gtrans(U, g, L):
    V = np.empty_like(U)
    V[0] = g*U[0]*np.conj(np.roll(g, -1, axis=0)); V[1] = g*U[1]*np.conj(np.roll(g, -1, axis=1))
    return V
L, m = 8, 0.7; n = 2*L*L; I = np.eye(n)
U = np.exp(1j*rng.uniform(-1.2, 1.2, size=(2, L, L)))          # rough random links
alpha = rng.uniform(-1.5, 1.5, size=(L, L)); g = np.exp(1j*alpha)   # finite, rough gauge transformation
Up = gtrans(U, g, L)
gd = np.diag(g.reshape(-1))
Uf = np.kron(gd, PR) + np.kron(np.eye(L*L), PL); Ub = np.kron(gd.conj(), PL) + np.kron(np.eye(L*L), PR)
D, Dp = Dop(U, L), Dop(Up, L); cD, cDp = calD(U, L, m), calD(Up, L, m)
nrm = np.linalg.norm
print("== 1. covariance and the generalized GW relation")
rep("D[U'] = Ub^-1 D[U] Uf^-1 (massless operator covariant)", nrm(Dp - np.linalg.inv(Ub)@D@np.linalg.inv(Uf))/nrm(D))
rep("mass term NOT invariant: |Ub Uf - 1| > 0.1  (control)", 0.1/nrm(Ub@Uf - I), tol=1)
lhs = np.linalg.inv(cDp) - I/m; rhs = Uf@(np.linalg.inv(cD) - I/m)@Ub
rep("GW: calD[U']^-1 - 1/m = Uf (calD[U]^-1 - 1/m) Ub", nrm(lhs-rhs)/nrm(lhs))
rep("control: without the 1/m subtraction the relation fails (ratio>1e-3)", 1e-3/(nrm(np.linalg.inv(cDp) - Uf@np.linalg.inv(cD)@Ub)/nrm(lhs)), tol=1)
X = (I - Uf@Ub)/m                                              # X_omega = m^-1 - m_omega^-1, m_omega = m (Uf Ub)^-1 ... see note
Q = I - cDp@X
rep("CKS form: Ub^-1 calD[U] Uf^-1 = Q^-1 calD[U'],  Q = 1 - calD[U'] X", nrm(np.linalg.inv(Ub)@cD@np.linalg.inv(Uf) - np.linalg.solve(Q, cDp))/nrm(cDp))
print("== 2. exact deformed (Luscher-type) symmetry of the regulated action")
chi = rng.normal(size=n)+1j*rng.normal(size=n); chib = rng.normal(size=n)+1j*rng.normal(size=n)
S0 = chib@cD@chi; S1 = (chib@Ub@np.linalg.inv(Q))@cDp@(Uf@chi)
rep("chibar calD[U] chi = chibar' calD[U'] chi',  chi'=Uf chi, chibar'=chibar Ub Q^-1", abs(S0-S1)/abs(S0))
S2 = (chib@Ub)@cDp@(Uf@chi)
rep("control: the naive gauge transformation is NOT a symmetry (rel. change > 1e-2)", 1e-2/(abs(S0-S2)/abs(S0)), tol=1)
print("== 3. Jacobian")
sd = lambda M: (lambda s: np.log(s[0]) + s[1])(np.linalg.slogdet(M))
dW = -(sd(cDp) - sd(cD)); pred = -sd(Q) + sd(Ub@Uf)
wrap = lambda z: complex(z.real, (z.imag + np.pi) % (2*np.pi) - np.pi)
rep("W[U']-W[U] = -ln det Q + ln det(Ub Uf)   (W = -ln det calD; mod 2 pi i)", abs(wrap(dW-pred)))
rep("det(Ub Uf) = 1 (the naive measure is invariant)", abs(np.linalg.det(Ub@Uf)-1))
rep("det D[U'] = det D[U]: the massless lattice determinant is exactly invariant", abs(wrap(sd(Dp)-sd(D))))
print(f"   size of the non-invariance: W[U']-W[U] = {wrap(dW):.6f}  (all of it from the ghost det(D+m))")
rep("W[U']-W[U] = +ln det(D[U']+m) - ln det(D[U]+m)", abs(wrap(dW - (sd(Dp+m*I) - sd(D+m*I)))))
# infinitesimal formula J = i m Tr[alpha g5 (D+m)^-1]
J = 1j*m*np.trace(np.kron(np.diag(alpha.reshape(-1)), g5)@np.linalg.inv(D+m*I))
h = 1e-4
Wp = -sd(calD(gtrans(U, np.exp(1j*h*alpha), L), L, m)); Wm = -sd(calD(gtrans(U, np.exp(-1j*h*alpha), L), L, m))
rep("d/ds W[U^(s alpha)] = i m Tr[alpha g5 (D+m)^-1]  (central difference)", abs(wrap(Wp-Wm)/(2*h) - J)/abs(J), tol=1e-6)
J2 = 1j*m*m*np.trace(np.kron(np.diag(alpha.reshape(-1)), g5)@np.linalg.inv(m*m*I - D@D))
rep("same as i m^2 Tr[alpha g5 (m^2 - D^2)^-1] (Fujikawa form)", abs(J-J2)/abs(J))
print(f"   J = {J:.6f}")
# infinitesimal deformed transformation of chibar: chibar' = chibar Ub Q^-1, to first order in s (g = exp(i s alpha))
def UbQinv(s_):
    g_ = np.exp(1j*s_*alpha); gd_ = np.diag(g_.reshape(-1))
    Uf_ = np.kron(gd_, PR) + np.kron(np.eye(L*L), PL); Ub_ = np.kron(gd_.conj(), PL) + np.kron(np.eye(L*L), PR)
    Q_ = I - calD(gtrans(U, g_, L), L, m)@(I - Uf_@Ub_)/m
    return Ub_@np.linalg.inv(Q_)
ad = np.diag(alpha.reshape(-1))
num = (UbQinv(h) - UbQinv(-h))/(2*h)
right = -1j*np.kron(ad, PL) - (1j/m)*cD@np.kron(ad, g5)          # delta chibar = chibar [ -i alpha P_L - (i/m) calD alpha g5 ]
wrong = -1j*np.kron(ad, PL) + (1j/m)*np.kron(ad, g5)@cD          # form printed in the first version of the note
rep("delta chibar = -i chibar alpha P_L - (i/m) chibar calD_m alpha_A g5  (central difference)", nrm(num-right)/nrm(right), tol=1e-6)
rep("control: first-version form +(i/m) chibar alpha_A g5 calD_m is off at O(1)", 0.1/(nrm(num-wrong)/nrm(right)), tol=1)
print("== 4. the deformed transformation: field dependence and range")
Q1 = I - calD(np.ones_like(U), L, m)@X
print(f"   |Q[U'] - Q[1]|/|Q[1]| = {nrm(Q-Q1)/nrm(Q1):.3f}  (Q depends on the gauge field)")
Lb = 24
for mm in (0.3, 0.6, 1.2):
    # free calD = m - m^2 (D+m)^-1 : decay of the kernel along an axis
    U1 = np.ones((2, Lb, Lb), complex); Dm = Dop(U1, Lb); G = np.linalg.inv(Dm + mm*np.eye(2*Lb*Lb))
    blk = lambda r: nrm(G[2*idx(r, 0, Lb):2*idx(r, 0, Lb)+2, 0:2])
    rate = -np.log(blk(8)/blk(4))/4
    print(f"   m={mm}: decay rate of (D+m)^-1 along an axis = {rate:.4f} ; asinh(m) = {np.arcsinh(mm):.4f}  (range of order 1/m; not the asymptotic rate at these separations)")
print("ALL PASS" if ok else "SOME FAILED")

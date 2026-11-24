"""Referee, Track J, claim 1: independent finite-matrix test of the CKS relation for gauge transformations.
Own construction (not the author's code): any dimension d in {2,4}, internal dimension Nc, independent link
fields for the two chiralities (W_R for psi_R, W_L for psi_L), periodic b.c. with a random twist phase.
   D = sum_mu  nabla_mu[W_R] (x) gamma_mu P_R + nabla_mu[W_L] (x) gamma_mu P_L        (naive, covariant)
   calD_m = m D (D+m)^-1
Cases: (a) 2D U(1) sterile partner, (b) 2D U(1) partner of charge qL != 0, (c) 2D SU(2) doublet with sterile
partner, (d) 4D U(1) sterile, 4^4.  Negative controls: Wilson term, mismatched transformation, overlap kernel."""
import numpy as np, itertools, sys
from scipy.linalg import sqrtm, expm
rng = np.random.default_rng(20261117)
nrm = np.linalg.norm
allok = True
def rep(name, val, tol=1e-9, expect_fail=False):
    global allok
    good = (val > tol) if expect_fail else (val < tol)
    allok &= bool(good)
    tag = ("CTRL-OK" if good else "CTRL-BAD") if expect_fail else ("PASS" if good else "FAIL")
    print(f"  [{tag}] {name}: {val:.3e}")

def gammas(d):
    s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); s3 = np.diag([1, -1]).astype(complex); e = np.eye(2)
    if d == 2:
        g = [s2, s1]                      # different order from the author
        g5 = -1j*g[0]@g[1]
    else:
        g = [np.kron(s2, s1), np.kron(s2, s2), np.kron(s2, s3), np.kron(s1, e)]
        g5 = g[0]@g[1]@g[2]@g[3]
    for a in range(d):
        for b in range(d): assert np.allclose(g[a]@g[b]+g[b]@g[a], 2*(a == b)*np.eye(len(g5)))
    assert np.allclose(g5@g5, np.eye(len(g5))) and np.allclose(g5, g5.conj().T)
    return g, g5

class Lat:
    def __init__(s, d, L, Nc):
        s.d, s.L, s.Nc = d, L, Nc; s.V = L**d
        s.sites = list(itertools.product(range(L), repeat=d)); s.ix = {x: i for i, x in enumerate(s.sites)}
        s.g, s.g5 = gammas(d); s.ns = len(s.g5)
        s.PR = (np.eye(s.ns)+s.g5)/2; s.PL = (np.eye(s.ns)-s.g5)/2
        s.twist = np.exp(1j*rng.uniform(0.5, 2.5, size=d))     # generic b.c. phase: no zero modes
    def nb(s, x, mu, sgn):
        y = list(x); y[mu] += sgn; w = 1.0
        if y[mu] >= s.L: y[mu] -= s.L; w = s.twist[mu]
        if y[mu] < 0: y[mu] += s.L; w = np.conj(s.twist[mu])
        return tuple(y), w
    def nabla(s, W, mu):
        """W[mu][site] = Nc x Nc unitary.  (nabla f)(x) = 1/2 [W_mu(x) f(x+mu) - W_mu(x-mu)^dag f(x-mu)]"""
        M = np.zeros((s.V*s.Nc, s.V*s.Nc), complex)
        for x in s.sites:
            i = s.ix[x]; yp, wp = s.nb(x, mu, +1); ym, wm = s.nb(x, mu, -1); jp, jm = s.ix[yp], s.ix[ym]
            M[i*s.Nc:(i+1)*s.Nc, jp*s.Nc:(jp+1)*s.Nc] += 0.5*wp*W[mu][i]
            M[i*s.Nc:(i+1)*s.Nc, jm*s.Nc:(jm+1)*s.Nc] -= 0.5*wm*W[mu][jm].conj().T
        return M
    def lap(s, W):
        M = np.zeros((s.V*s.Nc, s.V*s.Nc), complex)
        for mu in range(s.d):
            for x in s.sites:
                i = s.ix[x]; yp, wp = s.nb(x, mu, +1); ym, wm = s.nb(x, mu, -1); jp, jm = s.ix[yp], s.ix[ym]
                M[i*s.Nc:(i+1)*s.Nc, jp*s.Nc:(jp+1)*s.Nc] += wp*W[mu][i]
                M[i*s.Nc:(i+1)*s.Nc, jm*s.Nc:(jm+1)*s.Nc] += wm*W[mu][jm].conj().T
                M[i*s.Nc:(i+1)*s.Nc, i*s.Nc:(i+1)*s.Nc] -= 2*np.eye(s.Nc)
        return M
    def D(s, WR, WL):
        return sum(np.kron(s.nabla(WR, mu), s.g[mu]@s.PR) + np.kron(s.nabla(WL, mu), s.g[mu]@s.PL) for mu in range(s.d))
    def gt(s, W, g):
        """W'_mu(x) = g(x) W_mu(x) g(x+mu)^dag"""
        out = []
        for mu in range(s.d):
            out.append(np.array([g[s.ix[x]]@W[mu][s.ix[x]]@g[s.ix[s.nb(x, mu, +1)[0]]].conj().T for x in s.sites]))
        return out
    def blockdiag(s, g):
        M = np.zeros((s.V*s.Nc, s.V*s.Nc), complex)
        for i in range(s.V): M[i*s.Nc:(i+1)*s.Nc, i*s.Nc:(i+1)*s.Nc] = g[i]
        return M
    def Uf(s, gR, gL): return np.kron(s.blockdiag(gR), s.PR) + np.kron(s.blockdiag(gL), s.PL)
    def Ub(s, gR, gL): return np.kron(s.blockdiag([x.conj().T for x in gR]), s.PL) + np.kron(s.blockdiag([x.conj().T for x in gL]), s.PR)

def sld(M):
    sg, ld = np.linalg.slogdet(M); return np.log(sg) + ld
wrap = lambda z: complex(z.real, (z.imag+np.pi) % (2*np.pi) - np.pi)
def calD(D, m): return m*D@np.linalg.inv(D + m*np.eye(len(D)))

def herm(Nc, scale):
    if Nc == 1: return np.array([[rng.uniform(-scale, scale)]], complex)
    a = rng.normal(size=(Nc, Nc)) + 1j*rng.normal(size=(Nc, Nc)); a = (a+a.conj().T)/2; a -= np.trace(a)/Nc*np.eye(Nc)
    return scale*a

def run(label, d, L, Nc, qR, qL, m, sterile_nonab=False, extra=True):
    print(f"== {label}: d={d}, L={L}, Nc={Nc}, charges (qR,qL)=({qR},{qL}), m={m}")
    lat = Lat(d, L, Nc); n = lat.V*Nc*lat.ns; I = np.eye(n)
    th = [[herm(Nc, 1.3) for _ in range(lat.V)] for mu in range(d)]            # rough links
    al = [herm(Nc, 1.4) for _ in range(lat.V)]                                  # rough gauge function
    def links(th, q): return [np.array([expm(1j*q*t) for t in th[mu]]) for mu in range(d)]
    def gfun(al, q, s=1.0): return [expm(1j*q*s*a) for a in al]
    WR = links(th, qR); WL = links(th, qL)
    gR, gL = gfun(al, qR), gfun(al, qL)
    WRp, WLp = lat.gt(WR, gR), lat.gt(WL, gL)
    D, Dp = lat.D(WR, WL), lat.D(WRp, WLp)
    Uf, Ub = lat.Uf(gR, gL), lat.Ub(gR, gL)
    cD, cDp = calD(D, m), calD(Dp, m)
    rep("covariance D[A'] = Ub^-1 D[A] Uf^-1", nrm(Dp - np.linalg.inv(Ub)@D@np.linalg.inv(Uf))/nrm(D))
    lhs = np.linalg.inv(cDp) - I/m; rhs = Uf@(np.linalg.inv(cD) - I/m)@Ub
    rep("GW (CKS GWgen, omega=Uf^-1): calD[A']^-1 - 1/m = Uf (calD[A]^-1 - 1/m) Ub", nrm(lhs-rhs)/nrm(lhs))
    rep("control: same without the 1/m subtraction must fail (unless vector-like)", nrm(np.linalg.inv(cDp) - Uf@np.linalg.inv(cD)@Ub)/nrm(lhs), tol=1e-4, expect_fail=(qR != qL))
    rep("control: |Ub Uf - 1| (mass term not invariant; =0 would make everything trivial)", nrm(Ub@Uf - I)/np.sqrt(n), tol=1e-2, expect_fail=(qR != qL))
    # mismatched transformation: links transformed with alpha, fermions with a different alpha
    al2 = [herm(Nc, 1.4) for _ in range(lat.V)]
    Uf2, Ub2 = lat.Uf(gfun(al2, qR), gfun(al2, qL)), lat.Ub(gfun(al2, qR), gfun(al2, qL))
    rep("control: fermion rotation not matching the link transformation must fail", nrm(lhs - Uf2@(np.linalg.inv(cD) - I/m)@Ub2)/nrm(lhs), tol=1e-2, expect_fail=True)
    X = (I - Uf@Ub)/m; Q = I - cDp@X
    rep("CKS GW1: Ub^-1 calD[A] Uf^-1 = Q^-1 calD[A'], Q = 1 - calD[A'] X, X = (1-Uf Ub)/m", nrm(np.linalg.inv(Ub)@cD@np.linalg.inv(Uf) - np.linalg.solve(Q, cDp))/nrm(cDp))
    rep("CKS GW difference form: calD_w - calD' = calD' X calD_w", nrm(np.linalg.inv(Ub)@cD@np.linalg.inv(Uf) - cDp - cDp@X@np.linalg.inv(Ub)@cD@np.linalg.inv(Uf))/nrm(cDp))
    chi = rng.normal(size=n)+1j*rng.normal(size=n); chb = rng.normal(size=n)+1j*rng.normal(size=n)
    S0 = chb@cD@chi
    rep("exact deformed symmetry: chib cD[A] chi = (chib Ub Q^-1) cD[A'] (Uf chi)", abs(S0 - (chb@Ub@np.linalg.inv(Q))@cDp@(Uf@chi))/abs(S0))
    rep("control: undeformed transformation is not a symmetry", abs(S0 - (chb@Ub)@cDp@(Uf@chi))/abs(S0), tol=1e-3, expect_fail=(qR != qL))
    dW = -(sld(cDp) - sld(cD))
    rep("Jacobian: W[A']-W[A] = -ln det Q + ln det(Ub Uf)  (mod 2 pi i)", abs(wrap(dW + sld(Q) - sld(Ub@Uf))))
    rep("                    = ln det(D[A']+m) - ln det(D[A]+m)", abs(wrap(dW - sld(Dp+m*I) + sld(D+m*I))))
    rep("det D[A'] = det D[A] (massless lattice determinant invariant)", abs(wrap(sld(Dp) - sld(D))))
    rep("det(Ub Uf) = 1", abs(np.linalg.det(Ub@Uf) - 1))
    print(f"     W[A']-W[A] = {wrap(dW):.6f}")
    # infinitesimal: J = i m Tr[alpha_A g5 (D+m)^-1], alpha_A = (qR-qL) alpha
    aA = np.kron(lat.blockdiag([(qR-qL)*a for a in al]), lat.g5)
    J1 = 1j*m*np.trace(aA@np.linalg.inv(D+m*I)); J2 = 1j*m*m*np.trace(aA@np.linalg.inv(m*m*I - D@D))
    h = 2e-4
    def Wof(s):
        return -sld(calD(lat.D(lat.gt(WR, gfun(al, qR, s)), lat.gt(WL, gfun(al, qL, s))), m))
    fd = wrap(Wof(h) - Wof(-h))/(2*h)
    if abs(J1) > 1e-8:
        rep("J_m = i m Tr[alpha_A g5 (D+m)^-1] vs central difference of W", abs(fd - J1)/abs(J1), tol=1e-5)
        rep("... = i m^2 Tr[alpha_A g5 (m^2-D^2)^-1]", abs(J1-J2)/abs(J1))
    else:
        rep("J_m = 0 and dW/ds = 0 (vector-like)", abs(fd)+abs(J1), tol=1e-6)
    print(f"     J_m = {J1:.6f}")
    if extra:
        # infinitesimal form of chibar' = chibar Ub Q^-1 : which ordering/sign?
        def chbp(s):
            gRs, gLs = gfun(al, qR, s), gfun(al, qL, s)
            Dps = lat.D(lat.gt(WR, gRs), lat.gt(WL, gLs)); cDs = calD(Dps, m)
            Ufs, Ubs = lat.Uf(gRs, gLs), lat.Ub(gRs, gLs)
            return chb@Ubs@np.linalg.inv(I - cDs@(I - Ufs@Ubs)/m)
        dnum = (chbp(h) - chbp(-h))/(2*h)
        aR = lat.blockdiag([qR*a for a in al]); aL = lat.blockdiag([qL*a for a in al])
        naive = -1j*chb@(np.kron(aR, lat.PL) + np.kron(aL, lat.PR))
        candA = naive + (1j/m)*chb@aA@cD                 # the note's printed form
        candB = naive - (1j/m)*chb@cD@aA                 # referee's derivation
        candC = naive - (1j/m)*chb@aA@cD
        print(f"     delta chibar: |num - note form (+i/m chib aA g5 cD)|/|num| = {nrm(dnum-candA)/nrm(dnum):.2e};"
              f"  |num - (-(i/m) chib cD aA g5)| = {nrm(dnum-candB)/nrm(dnum):.2e};  |num - (-(i/m) chib aA g5 cD)| = {nrm(dnum-candC)/nrm(dnum):.2e}")
    return lat, WR, WL, gR, gL, Uf, Ub

run("(a) 2D U(1), sterile partner", 2, 8, 1, 1, 0, 0.7)
run("(b) 2D U(1), partner with charge qL=3 (qR=1)", 2, 8, 1, 1, 3, 0.9)
run("(b') 2D U(1), vector-like qR=qL=2 (everything must be trivial)", 2, 6, 1, 2, 2, 0.9, extra=False)
run("(c) 2D SU(2) doublet, sterile partner (qL=0 -> trivial links)", 2, 6, 2, 1, 0, 0.6)
run("(d) 4D U(1), sterile partner, 4^4", 4, 4, 1, 1, 0, 0.8, extra=False)

print("== (e) negative controls on the operator: Wilson term, and the overlap built from a chirally coupled Wilson kernel (2D U(1), sterile)")
lat = Lat(2, 8, 1); d = 2; n = lat.V*lat.ns; I = np.eye(n)
th = [[herm(1, 1.3) for _ in range(lat.V)] for mu in range(d)]; al = [herm(1, 1.4) for _ in range(lat.V)]
WR = [np.array([expm(1j*t) for t in th[mu]]) for mu in range(d)]; W1 = [np.array([np.eye(1, dtype=complex) for t in th[mu]]) for mu in range(d)]
gR = [expm(1j*a) for a in al]; g1 = [np.eye(1, dtype=complex) for a in al]
WRp = lat.gt(WR, gR); Uf, Ub = lat.Uf(gR, g1), lat.Ub(gR, g1)
for lab, WW, WWp in (("Wilson term with the R links", WR, WRp), ("Wilson term with free links", W1, W1)):
    DW = lat.D(WR, W1) - 0.5*np.kron(lat.lap(WW), np.eye(lat.ns)); DWp = lat.D(WRp, W1) - 0.5*np.kron(lat.lap(WWp), np.eye(lat.ns))
    m = 0.7; a_, b_ = calD(DW, m), calD(DWp, m)
    lhs = np.linalg.inv(b_) - I/m
    rep(f"control: PV solution of a non-covariant operator ({lab}) violates the gauge GW relation", nrm(lhs - Uf@(np.linalg.inv(a_) - I/m)@Ub)/nrm(lhs), tol=1e-3, expect_fail=True)
    # overlap: V = A (A^dag A)^(-1/2), A = D_W - M0 ; calD = (rho/2)(1+V)... CKS normalisation calD = (m/2)(1+V)
    def ov(DWx, M0=1.0, mm=2.0):
        A = DWx - M0*np.eye(n); V = A@np.linalg.inv(sqrtm(A.conj().T@A)); return (mm/2)*(np.eye(n)+V), V
    o, V = ov(DW); op, Vp = ov(DWp)
    lhs = np.linalg.inv(op) - I/2.0
    rep(f"control: overlap from chirally coupled Wilson kernel ({lab}): gauge GW relation violated", nrm(lhs - Uf@(np.linalg.inv(o) - I/2.0)@Ub)/nrm(lhs), tol=1e-3, expect_fail=True)
    rep(f"         (its V is unitary: |V^dag V - 1|)", nrm(V.conj().T@V - I)/np.sqrt(n))
    rep(f"         determinant of that overlap is not gauge invariant either: |dW|", abs(wrap(sld(op) - sld(o))), tol=1e-3, expect_fail=True)
# vector-like overlap for comparison: both chiralities on the same links -> trivially covariant under vector transformations
DWv = lat.D(WR, WR) - 0.5*np.kron(lat.lap(WR), np.eye(lat.ns)); DWvp = lat.D(WRp, WRp) - 0.5*np.kron(lat.lap(WRp), np.eye(lat.ns))
A = DWv - np.eye(n); Vv = A@np.linalg.inv(sqrtm(A.conj().T@A)); A = DWvp - np.eye(n); Vvp = A@np.linalg.inv(sqrtm(A.conj().T@A))
G = np.kron(lat.blockdiag(gR), np.eye(lat.ns))
rep("reference: vector-like overlap is covariant under the vector transformation", nrm(Vvp - G@Vv@G.conj().T)/nrm(Vv))
print("ALL AS EXPECTED" if allok else "SOMETHING UNEXPECTED")

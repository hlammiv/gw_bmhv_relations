"""Track J, item (c): the fermionic counterterm (5+xi)/6 and the open line.
(i) algebra on finite matrices: in the CKS theory the chi propagator in a background is D_A^-1 + 1/m; the contact
    term 1/m drops between two chiral vertices, so an open chi line with photon exchange is the UNREGULATED massless line:
    the regulator mass m never enters and the deformed-symmetry Ward identity on the line is the ordinary one.
(ii) the four radial constants of the mode recipe (Track B, final referee M5): Ward-identity defect
    = -[ -2 c1 + (1-xi)/2 c2 ],  c1 = 16pi^2 m^2 Int d^4k/(2pi)^4 1/((k^2+m^2)^2 (k^2+M^2)),
                                 c2 = 16pi^2 m^2 Int d^4k/(2pi)^4 k^2/((k^2+m^2)^2 (k^2+M^2)^2),
    M = photon mass (= m: BMHV mode of fermion AND photon; = 0: fermion mass only).
    The Dirac algebra leading to this formula is taken from Track B / calc/refF/f4_tower.py, not redone here."""
import numpy as np
from scipy.integrate import quad
rng = np.random.default_rng(3)
g = [np.kron([[0, 1], [1, 0]], s) for s in ([[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]])] + [np.kron([[0, -1j], [1j, 0]], np.eye(2))]
g5 = g[0]@g[1]@g[2]@g[3]; PR = (np.eye(4)+g5)/2
n = 6; N = 4*n
D = sum(np.kron(rng.normal(size=(n, n))+1j*rng.normal(size=(n, n)), g[mu]@PR) + np.kron(rng.normal(size=(n, n)), g[mu]) for mu in range(4))
m = 0.8; cD = m*D@np.linalg.inv(D+m*np.eye(N))
V1 = np.kron(rng.normal(size=(n, n)), g[1]@PR); V2 = np.kron(rng.normal(size=(n, n)), g[2]@PR)
full = V1@np.linalg.inv(cD)@V2; massless = V1@np.linalg.inv(D)@V2
print("(i) |V calD^-1 V' - V D^-1 V'| / |.| =", np.linalg.norm(full-massless)/np.linalg.norm(massless), " (chiral vertices V = gamma P_R: contact term invisible)")
print("    control with vector vertices:", np.linalg.norm(np.kron(np.eye(n), g[1])@(np.linalg.inv(cD)-np.linalg.inv(D))@np.kron(np.eye(n), g[2]))/np.linalg.norm(massless))
def c1(m, M): return quad(lambda u: m*m*u/((u+m*m)**2*(u+M*M)), 0, np.inf)[0]
def c2(m, M): return quad(lambda u: m*m*u*u/((u+m*m)**2*(u+M*M)**2), 0, np.inf)[0]
for lab, M in (("photon carries the mode mass (BMHV)", 1.0), ("massless photon (fermion determinant picture)", 0.0)):
    a, b = c1(1.0, M), c2(1.0, M)
    print(f"(ii) {lab}: c1={a:.6f} c2={b:.6f}  defect = {2*a-b/2:.6f} + {b/2:.6f} xi")
print("     (5+xi)/6 = 0.833333 + 0.166667 xi ;  (3+xi)/2 = 1.5 + 0.5 xi")

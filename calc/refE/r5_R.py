"""Referee check of the 'classification by R' (claim 5)."""
import numpy as np, sympy as sp
s1=np.array([[0,1],[1,0]],complex); s2=np.array([[0,-1j],[1j,0]]); s3=np.diag([1.,-1]).astype(complex); I2=np.eye(2,dtype=complex)
rng=np.random.default_rng(5); M=2.3
p=rng.normal(size=2); D=1j*(p[0]*s1+p[1]*s2)
R=lambda S: s3@(s3@S+S@s3)
# Pauli-Villars, two packagings of the SAME regulator
Dpv=M*D@np.linalg.inv(D+M*I2)                    # ratio operator (Clancy-Kaplan-Singh):  det Dpv ~ det D / det(D+M)
print("PV ratio operator      R =",np.round(R(np.linalg.inv(Dpv)),12)[0,0],"= 2/M =",2/M)
print("PV ghost field itself  R =",np.round(R(np.linalg.inv(D+M*I2)),12)[0,0],"= 2M/(p^2+M^2) =",2*M/(p@p+M*M),"  (Wilson/BMHV-KK form 2W/(v^2+W^2))")
print("PV physical field      R =",abs(R(np.linalg.inv(D))).max())
# Wilson and overlap in 2D (a=1)
def DW(p,m=0.): return 1j*(np.sin(p[0])*s1+np.sin(p[1])*s2)+(m+2-np.cos(p[0])-np.cos(p[1]))*I2
def Dov(p):
    A=DW(p,-1.); return I2+A@np.linalg.inv(np.linalg.cholesky(A.conj().T@A).conj().T)  # 1 + A (A^+A)^(-1/2); A^+A is prop. to 1 here
for p in (np.array([.3,.2]),np.array([1.1,-2.0]),np.array([3.0,.1])):
    A=DW(p,-1.); V=A/np.sqrt((A.conj().T@A)[0,0].real); Do=I2+V
    print(f"p={p}: overlap R = {R(np.linalg.inv(Do))[0,0].real:.6f} (constant);  Wilson R = {R(np.linalg.inv(DW(p)))[0,0].real:.6f}")
p1,p2,e=sp.symbols('p1 p2 e',real=True)
W=2-sp.cos(e*p1)-sp.cos(e*p2); s2_=sp.sin(e*p1)**2+sp.sin(e*p2)**2
ser=sp.series(2*W/(s2_+W**2),e,0,3).removeO()
print("Wilson R(p) to O(p^2):",sp.simplify(ser.subs(e,1)),"   -> leading term is the constant a (as overlap); non-analytic piece is O(a^3 p^2)")
# BMHV: R = -2 i phat-slash / p^2 : no constant term at all; at phat fixed it has the massless pole 1/p^2 structure
print("r5 done")

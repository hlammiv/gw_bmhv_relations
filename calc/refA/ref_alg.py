"""Referee: closed-form algebra checks (no loop integrals)."""
import sympy as sp
q1,q2,a,e=sp.symbols('q1 q2 a e',real=True); Q2=q1**2+q2**2
q=sp.Matrix([q1,q2]); ep=sp.Matrix([[0,1],[-1,0]]); qt=ep*q; I=sp.eye(2); c=e**2/(4*sp.pi)
JR=lambda a,s: c*(a*I-(q+s*sp.I*qt)*(q+s*sp.I*qt).T/Q2)
PiV=e**2/sp.pi*(I-q*q.T/Q2)
P=(I-sp.I*ep)/2
print("P projector:",sp.simplify(P*P-P)==sp.zeros(2))
print("P Pi_V P^T - JR(0,-1) =",sp.simplify(P*PiV*P.T-JR(0,-1)).T.tolist(), " -> standard BMHV chiral bubble = doubly-projected vector bubble (holomorphic factorisation, no A+A- contact term)")
print("P Pi_V - [JR(1,-1) - i c eps] =",sp.simplify(P*PiV-JR(1,-1)+sp.I*c*ep).tolist())
# photon propagator pole with Pi_JR(a): det(q^2 - qq + Pi)
M=Q2*I-q*q.T+JR(a,-1)
print("det[q^2 delta - qq + Pi_JR(a)] =",sp.factor(sp.simplify(M.det())), "  -> pole at q^2 = -(e^2/4pi) a^2/(a-1); a=0: det = -(e^2/4pi) q^2 (massless, wrong-sign)")
# localisation ambiguity of the 'Jacobian': finite matrix model, alpha = diagonal matrix commuting with g5
import numpy as np
r=np.random.default_rng(3); N=10
C=r.normal(size=(N,N))+1j*r.normal(size=(N,N)); Z=np.zeros((N,N)); sz=np.diag([1.,-1]); sx=np.array([[0,1.],[1,0]])
Dq=np.kron(np.block([[Z,C],[-C.conj().T,Z]]),np.eye(2)); g5=np.kron(np.kron(sz,np.eye(N)),np.eye(2)); gh=np.kron(np.kron(sz,np.eye(N)),sx)
D=Dq+0.37j*gh; S=np.linalg.inv(D); al=np.kron(np.kron(np.eye(2),np.diag(r.normal(size=N))),np.eye(2))
R=g5@(g5@S+S@g5); gh5=g5@(np.eye(4*N)-R@D)
J1=np.trace(gh5@al)+np.trace(g5@al)          # delta psi = ghat5 (alpha psi)   (author)
J2=np.trace(-S@g5@al@D)+np.trace(g5@al)      # delta psi = -S g5 alpha D psi   (alpha inside)
print("localisations of the same global symmetry:  Tr K+Tr Kbar  author ordering = %.4f%+.4fi ;  alpha-inside ordering = %.1e"%(J1.real,J1.imag,abs(J2)))
print("   alpha-inside: delta S = psibar[g5 al D - D S g5 al D]psi, residual",np.abs(g5@al@D-D@S@g5@al@D).max()," (identically zero: no current, no Jacobian)")

"""Referee check of the Hamiltonian claims. Independent construction: Majoranas as Pauli strings, L=6; single-particle Wilson form."""
import numpy as np
X=np.array([[0,1],[1,0]],complex); Y=np.array([[0,-1j],[1j,0]]); Z=np.diag([1.,-1]).astype(complex); I=np.eye(2,dtype=complex)
def string(ops):
    o=np.eye(1,dtype=complex)
    for x in ops: o=np.kron(o,x)
    return o
L=6
a=[string([Z]*j+[X]+[I]*(L-j-1)) for j in range(L)]; b=[string([Z]*j+[Y]+[I]*(L-j-1)) for j in range(L)]
c=[(a[j]+1j*b[j])/2 for j in range(L)]; cd=[x.conj().T for x in c]
one=np.eye(2**L); com=lambda x,y:x@y-y@x; P=lambda j:j%L
assert np.allclose(c[0]@cd[0]+cd[0]@c[0],one) and np.allclose(a[1]@b[2]+b[2]@a[1],0)
H=sum(-1j*(cd[j]@c[P(j+1)]+c[j]@cd[P(j+1)]) for j in range(L))
qV=lambda j: cd[P(j)]@c[P(j)]-one/2
qA=lambda j: .5j*a[P(j)]@b[P(j+1)]
qtA=lambda j: .25j*(a[P(j)]@b[P(j+1)]-b[P(j)]@a[P(j+1)])
ha=lambda j:-.5j*a[P(j)]@a[P(j+1)]; hb=lambda j:-.5j*b[P(j)]@b[P(j+1)]
QV=sum(qV(j) for j in range(L)); QA=sum(qA(j) for j in range(L)); QtA=sum(qtA(j) for j in range(L))
assert np.allclose(QV,sum(.5j*a[j]@b[j] for j in range(L)))                 # Q_V = Q_0
assert np.allclose(sum(ha(j)+hb(j) for j in range(L)),H)
assert all(np.allclose(com(H,x),0) for x in (QV,QA,QtA))
ok1=all(np.allclose(com(qV(j),qA(jp)),1j*((j==jp)*hb(jp)-(P(j-1)==jp)*ha(jp))) for j in range(L) for jp in range(L))
ok2=all(np.allclose(com(qV(j),qtA(jp)),.5j*((j==jp)-(P(j-1)==jp))*(ha(jp)+hb(jp))) for j in range(L) for jp in range(L))
Ha=sum(ha(j) for j in range(L)); Hb=sum(hb(j) for j in range(L))
ok3=np.allclose(com(QV,QA),1j*(Hb-Ha)); ok4=np.allclose(com(QV,QA),-sum(c[j]@c[P(j+1)]+cd[j]@cd[P(j+1)] for j in range(L)))
G1=sum(.5j*(a[j]@a[P(j+1)]-b[j]@b[P(j+1)]) for j in range(L))
print("quantized-density commutator:",ok1," CPS unquantized-density commutator:",ok2," [QV,QA]=i(Hb-Ha):",ok3," = CPS eq. (-sum cc+c+c+):",ok4," G1=Hb-Ha:",np.allclose(G1,Hb-Ha))
ev=np.linalg.eigvalsh(QA); print("Q_A integer spectrum:",np.allclose(ev,np.round(ev)),"  [QV,QtA]=0:",np.allclose(com(QV,QtA),0))
# vacuum expectation values in the infinite-volume Fermi sea (omega = 2 sin k, filled -pi<k<0)
for Lb in (64,4096):
    k=2*np.pi*(np.arange(Lb)+.5)/Lb-np.pi; occ=np.sin(k)<0
    print(f"L={Lb}: <h> = {2*np.sin(k[occ]).sum()/Lb:+.6f}; <h^a>=<h^b>=<h>/2 -> -1/pi = {-1/np.pi:+.6f}")
# The c-number is NOT 'the vacuum energy density' in general: deform H -> H + g H_3 (also commutes with Q_V, Q_A, Qt_A; CPS App. B).
# The densities q^V, qt^A and hence the operator h_{nn} in the commutator are unchanged, but <h_nn> follows the Fermi sea.
Lb=4096; k=2*np.pi*(np.arange(Lb)+.5)/Lb-np.pi
for g in (0.2,0.5,1.0,3.0):
    w=2*np.sin(k)+2*g*np.sin(3*k); occ=w<0
    nF=int(np.sum(np.abs(np.diff(np.sign(w)))>0))+1
    print(f"   g={g}: Fermi points={nF}, <h_nn>={2*np.sin(k[occ]).sum()/Lb:+.5f}, energy density={w[occ].sum()/Lb:+.5f}   (-2/pi={-2/np.pi:+.5f})")
# --- Yamaoka App. B: Q_chi = psi^+ g5 (1 - D_W/2) psi  with psi_j=(c_2j, i c_2j+1), g0=s1, g1=-s3, g5=s2, D_W(m)=(1/2){g1(nab+nab^+) - nab^+nab} - m
N=6; n2=2*N
Sh=np.roll(np.eye(N),1,axis=1)                    # (Sh psi)_j = psi_{j+1}
nab=Sh-np.eye(N); nabd=np.eye(N)-Sh.T; lap=Sh+Sh.T-2*np.eye(N)
g0=X; g1=-Z; g5=Y
DW=lambda m: .5*(np.kron(nab+nabd,g1)-np.kron(lap,I))-m*np.eye(n2)
D0=DW(0); D1=DW(1)
print("Yamaoka: D_W(1)^+ D_W(1)=1:",np.allclose(D1.conj().T@D1,np.eye(n2)),
      " GW: {g5,D}=D g5 D:",np.allclose(np.kron(np.eye(N),g5)@D0+D0@np.kron(np.eye(N),g5),D0@np.kron(np.eye(N),g5)@D0))
# map to the c basis: psi = U c, (psi_j)_1 = c_{2j}, (psi_j)_2 = i c_{2j+1}
U=np.zeros((n2,n2),complex)
for j in range(N): U[2*j,2*j]=1; U[2*j+1,2*j+1]=1j
hW=U.conj().T@np.kron(np.eye(N),g0)@D0@U; qchi=U.conj().T@np.kron(np.eye(N),g5)@(np.eye(n2)-D0/2)@U
hop=np.roll(np.eye(n2),1,axis=1)                  # c_j^+ c_{j+1}
print("   H_W in c basis = +i(hop - hop^+) [Yamaoka sign]:",np.allclose(hW,1j*(hop-hop.T)),"  = -i(...) [CPS sign]:",np.allclose(hW,-1j*(hop-hop.T)))
print("   Q_chi = (1/2)(hop+hop^+) = Qt_A:",np.allclose(qchi,.5*(hop+hop.T)),"   = -Qt_A:",np.allclose(qchi,-.5*(hop+hop.T)))
print("   max |Q_chi - Qt_A| =",np.abs(qchi-.5*(hop+hop.T)).max())
print("r4 done")

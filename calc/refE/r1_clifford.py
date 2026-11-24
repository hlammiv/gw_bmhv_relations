"""Referee check of Track E claim 1 (integer-d model of NDR). Independent code."""
import itertools, numpy as np
s1=np.array([[0,1],[1,0]],complex); s2=np.array([[0,-1j],[1j,0]]); s3=np.diag([1.,-1]).astype(complex); I2=np.eye(2,dtype=complex)
def kr(*m):
    o=np.eye(1,dtype=complex)
    for x in m: o=np.kron(o,x)
    return o
# 4D gammas (different basis from the author's)
g=[kr(s1,s1),kr(s1,s2),kr(s1,s3),kr(s2,I2)]; g5=g[0]@g[1]@g[2]@g[3]
assert np.allclose(g5@g5,np.eye(4))
rng=np.random.default_rng(1)
for k in (1,2):
    if k==1: Gam=[s1,s2]; Gch=s3
    else:    Gam=[kr(s1,I2),kr(s2,I2),kr(s3,s1),kr(s3,s2)]; Gch=kr(s3,s3)
    nt=2**k; gb=[np.kron(x,np.eye(nt)) for x in g]; gh=[np.kron(g5,G) for G in Gam]
    gam=gb+gh; d=len(gam)
    G=np.kron(g5,Gch); g5B=np.kron(g5,np.eye(nt)); X=np.kron(np.eye(4),Gch)
    assert all(np.allclose(G@a+a@G,0) for a in gam)
    # (i) trace of G with ALL d gammas is nonzero: the model is not NDR beyond length d-1
    P=np.eye(4*nt,dtype=complex)
    for a in gam: P=P@a
    print(f"d={d}: |tr(G g^1..g^d)| = {abs(np.trace(G@P)):.1f}  (NDR in non-integer d demands 0 for every length)")
    # (ii) Gamma_chir eigenspaces are NOT invariant under D: 1 x Gch anticommutes with the evanescent kinetic term
    p=rng.normal(size=d); D=1j*sum(p[i]*gam[i] for i in range(d))
    Dhat=1j*sum(p[i]*gam[i] for i in range(4,d))
    print(f"      ||[D, 1xGch]|| = {np.linalg.norm(D@X-X@D):.3f},  ||{{Dhat,1xGch}}|| = {np.linalg.norm(Dhat@X+X@Dhat):.1e}")
    # mass eigenbasis: tau = phat.Gam/|phat| ; Gch maps tau=+1 to tau=-1 (off-diagonal in species basis)
    ph=p[4:]; tau=sum(ph[i]*Gam[i] for i in range(d-4))/np.linalg.norm(ph)
    w,v=np.linalg.eigh(tau); Gt=v.conj().T@Gch@v
    h=nt//2
    print(f"      Gch in tau-eigenbasis: ||diag blocks|| = {np.linalg.norm(Gt[:h,:h])+np.linalg.norm(Gt[h:,h:]):.1e}, ||off-diag|| = {np.linalg.norm(Gt[:h,h:]):.3f}")
    # (iii) each Gch-projected AVV integrand = +-(1/2) of the BMHV integrand (so "NDR = BMHV/2 - BMHV/2")
    Pp=np.kron(np.eye(4),(np.eye(nt)+Gch)/2); Pm=np.kron(np.eye(4),(np.eye(nt)-Gch)/2)
    worst=0;big=0
    for _ in range(20):
        p=rng.normal(size=d); k1=np.r_[rng.normal(size=4),np.zeros(d-4)]; k2=np.r_[rng.normal(size=4),np.zeros(d-4)]
        sl=lambda v_: sum(v_[i]*gam[i] for i in range(d)); S=lambda v_: -1j*sl(v_)/(v_@v_)
        for la,al,be in itertools.product(range(4),repeat=3):
            rest=S(p)@gb[al]@S(p+k1)@gb[be]@S(p-k2)
            tB=np.trace(gb[la]@g5B@rest); tp=np.trace(gb[la]@g5B@Pp@rest); tm=np.trace(gb[la]@g5B@Pm@rest)
            tN=np.trace(gb[la]@G@rest)
            worst=max(worst,abs(tp-tB/2),abs(tm-tB/2),abs(tN)); big=max(big,abs(tB))
    print(f"      AVV integrand: |NDR| max {worst:.1e}; projected halves equal BMHV/2 (max |BMHV| {big:.2f})")
print("r1 done")

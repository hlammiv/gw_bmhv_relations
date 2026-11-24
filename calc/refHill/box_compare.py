# Compare J1 colour-ordered local box term L_box(w) (summed with colour traces) to Smith's
# per-leg parameterization (2b_i-1) d f, SU(3) fundamental, T=lambda/2.
import numpy as np, itertools
l=np.zeros((8,3,3),complex)
l[0][0,1]=l[0][1,0]=1
l[1][0,1]=-1j;l[1][1,0]=1j
l[2][0,0]=1;l[2][1,1]=-1
l[3][0,2]=l[3][2,0]=1
l[4][0,2]=-1j;l[4][2,0]=1j
l[5][1,2]=l[5][2,1]=1
l[6][1,2]=-1j;l[6][2,1]=1j
l[7]=np.diag([1,1,-2])/np.sqrt(3)
T=l/2
f=np.zeros((8,8,8));d=np.zeros((8,8,8))
for a,b,c in itertools.product(range(8),repeat=3):
    f[a,b,c]=np.real(-2j*np.trace((T[a]@T[b]-T[b]@T[a])@T[c]))
    d[a,b,c]=np.real(2*np.trace((T[a]@T[b]+T[b]@T[a])@T[c]))
tr4=np.einsum('aij,bjk,ckl,dli->abcd',T,T,T,T)
# Smith basis (legs a,b,c,d = 1,2,3,4)
B1=np.einsum('ade,bce->abcd',d,f); B2=np.einsum('ace,bde->abcd',d,f); B3=np.einsum('abe,cde->abcd',d,f)
M=np.stack([B1.ravel(),B2.ravel(),B3.ravel()],1)
def perm_sign(p):
    s=1;p=list(p)
    for i in range(len(p)):
        for j in range(i+1,len(p)):
            if p[i]>p[j]: s=-s
    return s
def J1_local(w):
    # sum over cyclic classes sigma (fix sigma[0]=0): tr(T^{s0}..T^{s3}) * eps^{mu_s0..mu_s3} * (w_s1+w_s3-w_s0-w_s2)/16pi^2
    tot=np.zeros((8,8,8,8),complex)
    for rest in itertools.permutations([1,2,3]):
        s=(0,)+rest
        ls=(w[s[1]]+w[s[3]]-w[s[0]]-w[s[2]])/(16*np.pi**2)
        # colour factor with leg i carrying index position: tr(T^{a_s0} T^{a_s1} ...)
        # tensor indexed by (a_0,a_1,a_2,a_3): transpose tr4 accordingly
        inv=np.argsort(s)
        tot+=np.transpose(tr4,inv)*perm_sign(s)*ls
    return tot
def smith_local(b):
    # -i I3/32pi^2 [(2b2-1)B3 - (2b3-1)B2 + (2b4-1)B1], b=(b1,b2,b3,b4)
    return -1j/(32*np.pi**2)*((2*b[1]-1)*B3-(2*b[2]-1)*B2+(2*b[3]-1)*B1)
def proj(X):
    c,res,_,_=np.linalg.lstsq(M,X.ravel(),rcond=None); return c, np.linalg.norm(M@c-X.ravel())/max(np.linalg.norm(X),1e-30)
q=np.array([.25,.25,.25,.25])
print('J1 at Bose', np.abs(J1_local(q)).max())
rng=np.random.default_rng(3)
for _ in range(4):
    w=rng.normal(size=4); w=w/ w.sum()
    cJ,rJ=proj(J1_local(w)-J1_local(q)); cS,rS=proj(smith_local(w)-smith_local(q))
    print('w',np.round(w,3),'J1 coeffs',np.round(cJ*32*np.pi**2,6),'res',f'{rJ:.1e}','Smith',np.round(cS*32*np.pi**2,6),'ratio',np.round(cJ/cS,6))

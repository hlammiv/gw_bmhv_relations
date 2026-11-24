"""own colour algebra: SU(3) structure constants numerically; colour factor of a contraction / reference"""
import numpy as np, itertools
l = np.zeros((8,3,3),complex)
l[0][0,1]=l[0][1,0]=1
l[1][0,1]=-1j;l[1][1,0]=1j
l[2][0,0]=1;l[2][1,1]=-1
l[3][0,2]=l[3][2,0]=1
l[4][0,2]=-1j;l[4][2,0]=1j
l[5][1,2]=l[5][2,1]=1
l[6][1,2]=-1j;l[6][2,1]=1j
l[7]=np.diag([1,1,-2])/np.sqrt(3)
Tm=l/2
f=np.zeros((8,8,8))
for a,b,c in itertools.product(range(8),repeat=3):
    f[a,b,c]=np.real(-2j*np.trace((Tm[a]@Tm[b]-Tm[b]@Tm[a])@Tm[c]))
CA=3
# V1: f^{x y c} f^{z b x} f^{a y z}  ->  coefficient * f^{abc}
V1=np.einsum('xyc,zbx,ayz->abc',f,f,f)
V2=np.einsum('xyc,ayx,byz->abc',f,f,f)  # placeholder, recomputed below with proper labels
# V2: f^{x y1 c} f^{a y2 x} f^{b y1 y2}
V2=np.einsum('xuc,avx,buv->abc',f,f,f)
ff=np.einsum('abc,abc',f,f)
print('V1 coefficient/CA:', np.einsum('abc,abc',V1,f)/ff/CA)
print('V2 coefficient/CA:', np.einsum('abc,abc',V2,f)/ff/CA)
print('Gt f^{abc}f^{cbe} /CA delta:', np.einsum('abc,cbe->ae',f,f)[0,0]/CA)
print('T ghost f^{xay}f^{ybx}/CA:', np.einsum('xay,ybx->ab',f,f)[0,0]/CA)
print('T gluon f^{acd}f^{bcd}/CA:', np.einsum('acd,bcd->ab',f,f)[0,0]/CA)

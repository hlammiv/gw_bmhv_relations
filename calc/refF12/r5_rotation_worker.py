# WORKER's code in a separate process, comparison numbers only
import sys; sys.path.insert(0,'/home/hlamm/Desktop/Ideas/contin_gw/calc/trackF10')
import numpy as np
from tf10_common import tri_sum, EPS
k2 = np.array([0.3, -0.5, 0.2, 0.7]); k3 = np.array([-0.4, 0.1, 0.6, -0.2]); k1 = -k2 - k3
C=1j/(12*np.pi**2)
def coef(M,a,b):
    E=np.einsum('xyab,a,b->xy',EPS,a,b); return np.sum(M*E)/np.sum(E*E)
kh0=np.array([[1.0, 0.2], [-0.3, 0.9], [-0.7, -1.1]])
th=0.7; Rm=np.array([[np.cos(th),-np.sin(th)],[np.sin(th),np.cos(th)]])
khr=kh0@Rm.T
khz=khr.copy(); khz[2]=-khz[0]-khz[1]
for nm,kh in (('orig',kh0),('rot',khr),('rot exact-sum',khz)):
    print(nm,'Khat',kh.sum(0))
    for j in (1,2,3):
        G,Us=tri_sum([k1,k2,k3],kh,1.0,order=22,U_leg=j)
        kU=sum(kh[j-1,a]*Us[a] for a in range(2))
        if j==1: kG=np.einsum('m,mxy->xy',k1,G); c=coef(kG,k2,k3); d=coef(kG+kU,k2,k3)
        if j==2: kG=np.einsum('x,mxy->my',k2,G); c=coef(kG.T,k3,k1); d=coef((kG+kU).T,k3,k1)
        if j==3: kG=np.einsum('y,mxy->mx',k3,G); c=coef(kG,k1,k2); d=coef(kG+kU,k1,k2)
        print('  leg',j,'kG/C',np.round((c/C).real,6),'D/C',np.round((d/C).real,9),flush=True)

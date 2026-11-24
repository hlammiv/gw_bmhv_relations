import sys; sys.path.insert(0,'/home/hlamm/Desktop/Ideas/contin_gw/calc/refF12')
import numpy as np, rc
k2 = np.array([0.3, -0.5, 0.2, 0.7]); k3 = np.array([-0.4, 0.1, 0.6, -0.2]); k1 = -k2 - k3
C=1j/(12*np.pi**2)
kh=np.array([[1.0, 0.2], [-0.3, 0.9], [-0.7, -1.1]])
ra=rc.legs_r([k1,k2,k3]); rb=rc.legs_r([k1,k3,k2])
for um in (-12,-10,-8):
  for n in (16,24):
    G=rc.amp(ra,kh,1.0,n=n,umin=um)+np.transpose(rc.amp(rb,kh[[0,2,1]],1.0,n=n,umin=um),(0,2,1))
    c=[rc.coef(np.einsum('m,mxy->xy',k1,G),k2,k3)[0]/C, rc.coef(np.einsum('x,mxy->my',k2,G).T,k3,k1)[0]/C, rc.coef(np.einsum('y,mxy->mx',k3,G),k1,k2)[0]/C]
    print(um,n,np.round(np.real(c),6),flush=True)

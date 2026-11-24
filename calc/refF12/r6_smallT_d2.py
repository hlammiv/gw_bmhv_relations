import sys; sys.path.insert(0,'/home/hlamm/Desktop/Ideas/contin_gw/calc/refF12')
import numpy as np, rc
k2 = np.array([0.3, -0.5, 0.2, 0.7]); k3 = np.array([-0.4, 0.1, 0.6, -0.2]); k1 = -k2 - k3
ra=rc.legs_r([k1,k2,k3]); w=0.5
for um in (-16,-12,-8):
  a=rc.amp(ra,np.array([[0.],[1.],[-1.]]),w,n=12,umin=um)[0,1,2]
  b=rc.amp(ra,np.array([[0.,0],[1.,0],[-1.,0]]),w,n=12,umin=um)[0,1,2]
  print(um,a,b,b-a)
# pointwise: transverse factors S={0,1} etc at small T
for T in (1e-6,1e-4,1e-2,1.):
  ts=[np.array([T*.2]),np.array([T*.5]),np.array([T*.3])]
  for S in ({0,1},{0,2},{1,2},set()):
    x=rc.transverse(ts,np.array([[0.],[1.],[-1.]]),[None]*3,S,w)[0]
    y=rc.transverse(ts,np.array([[0.,0],[1.,0],[-1.,0]]),[None]*3,S,w)[0]
    print(T,S,x,y-x)

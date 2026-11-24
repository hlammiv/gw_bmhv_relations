import sys; sys.path.insert(0,'/home/hlamm/Desktop/Ideas/contin_gw/calc/trackF6na')
import numpy as np, tf6_common as F6
kh0=np.array([[1.0, 0.2], [-0.3, 0.9], [-0.7, -1.1]])
for T in (1e-6,1e-4,1e-2,0.3,3.0):
    t=[np.array([T*.2]),np.array([T*.5]),np.array([T*.3])]
    m0,P=F6.transverse(3,kh0,1.0,t)
    print('W',T,float(m0[0]),{k:float(v[0]*m0[0]) for k,v in P.items()})

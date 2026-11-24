import sys; sys.path.insert(0,'/home/hlamm/Desktop/Ideas/contin_gw/calc/refF12')
import numpy as np, rc
kh0=np.array([[1.0, 0.2], [-0.3, 0.9], [-0.7, -1.1]])
for T in (1e-6,1e-4,1e-2,0.3,3.0):
    ts=[np.array([T*.2]),np.array([T*.5]),np.array([T*.3])]
    m0=rc.transverse(ts,kh0,[None]*3,set(),1.0)[0].real
    P={S:rc.transverse(ts,kh0,[None]*3,set(S),1.0)[0].real for S in ((0,1),(0,2),(1,2))}
    print('M',T,m0,P)

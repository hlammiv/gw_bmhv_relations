"""refJ8b: one-loop function (own traces, ref_lib.oneloop_density), r(z) and D_C(z) = -6 z d_z r, D_C(n) at finite n."""
import os as _o, sys as _s; _s.path.insert(0, _o.path.dirname(_o.path.abspath(__file__)))
import sys
import numpy as np
import ref_lib as L

def I1(z, n, d=1, w=1.0, NT=400, Nx=200):
    T, wT = L.es0inf(NT, -4.0, 3.0); x, xc, wx = L.ts01(Nx, 3.0)
    TT, XX = np.meshgrid(T, x, indexing='ij'); W = np.outer(wT, wx)
    return np.sum(L.oneloop_density(TT * 1.0, XX, z * w, w, n, deriv=d) * W)   # density includes the T jacobian

if __name__ == '__main__':
    h = 1e-30
    for z in (0.1, 1.0, 10.0):
        print(f'z={z}: z d_z pi1 (n=0) = {I1(z, 0.0).real:.12f}  (expect -2/3)')
    print('grid check z=1:', I1(1.0, 1j*h, 2).imag/h, I1(1.0, 1j*h, 2, NT=600, Nx=300).imag/h)
    for z in (0.1, 0.3, 1.0, 3.0, 10.0):
        r = I1(z, 1j * h, 1).imag / h
        zdr = I1(z, 1j * h, 2).imag / h
        print(f'z={z:5.2f}: r = {r:+.8f}  z d_z r = {zdr:+.8f}  D_C = {-6*zdr:+.8f}')
    for nn in (-0.6, -0.4, -0.2, -0.1):
        print(f'D_C(n={nn}, z=1) = {(-6.0/nn*I1(1.0, nn, 2)).real:+.6f}')

"""R2d: the 'pole term' (e^2/24pi^2)(-2/n)[delta Dt - k k D2] is not a pure pole.  Its 4D-non-transverse part is finite at n -> 0:
   (-2/n)(Dt - k^2 D2) -> -(1 - z e^z E1(z)),  z = k^2/2w   (-> -1 for w -> infinity),
a non-polynomial function of k^2/omega that is removed only by the evanescent (khat^2 A_mu^2) part of the bulk F^2 counterterm."""
import numpy as np
from scipy.special import exp1
from scipy.integrate import quad
for w in (0.3, 1.0, 5.0, 100.0):
    z = 1/(2*w); out = []
    for n in (-1e-3, 1e-3):
        Dt = quad(lambda s: (1-s)*np.exp(-s)*((s+z)**(-n/2)-1), 0, np.inf, epsabs=0, epsrel=1e-12)[0]   # Dt - D2 (the '-1' integrates to 0)
        out.append(-2/n*Dt)
    print(f"w={w:6.1f}: (-2/n)(Dt-D2) at n=-1e-3,+1e-3: {out[0]:+.6f} {out[1]:+.6f};  -(1 - z e^z E1(z)) = {-(1-z*np.exp(z)*exp1(z)):+.6f}")

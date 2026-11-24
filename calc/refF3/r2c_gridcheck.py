"""R2c: grid convergence of my quadrature where the author's Gauss-Laguerre s-grid is suspect: w -> infinity at n = -0.5
(integrand ~ (s+1/2w)^(-n/2), non-analytic at s -> 0 on the scale 1/w), and at one d_i point."""
import numpy as np, fold
import r2b_folded as R
import sys
for w in (1e2, 1e4):
    a = R.run('bp', -0.5, w, uT=(-150.0, 13.0)); b = R.run('bp', -0.5, w, uT=(-150.0, 14.0), hs=0.3, hT=0.15, nx=61)
    print(f"n=-0.5 w={w:.0e}: m1 = {a[0]:+.8f} (default grid)  {b[0]:+.8f} (finer);  m2 = {a[1]:+.8f}  {b[1]:+.8f}")
print("author (h2 part 5, Gauss-Laguerre NL=40): m1 = -2.134703 (w=1e2), -3.350790 (w=1e4)")

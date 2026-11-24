"""Radial reduction with the transverse dimension n as a real parameter.

Basis for angular momentum l:  phi_j(r) = r^l L_j^{(alpha)}(x) exp(-x/2),  x = b r^2,  alpha = l + n/2 - 1.
All operators below act on this basis by exact polynomial identities, so every matrix element
is a polynomial in n; this is the analytic continuation in n (no integral over r is ever done).
Matrices are (N+pad) x (N+pad), assembled exactly and cropped to N x N (Galerkin).
"""
import numpy as np
from math import comb

def Xmat(N, alpha):
    """multiplication by x:  x L_j = (2j+alpha+1) L_j - (j+1) L_{j+1} - (j+alpha) L_{j-1}"""
    X = np.zeros((N, N))
    for j in range(N):
        X[j, j] = 2 * j + alpha + 1
        if j + 1 < N: X[j + 1, j] = -(j + 1)
        if j >= 1: X[j - 1, j] = -(j + alpha)
    return X

def lap(N, alpha, b):
    """-Laplacian_l = (H_osc - b^2 r^2),  H_osc phi_j = 2b(2j+alpha+1) phi_j"""
    return np.diag(2 * b * (2 * np.arange(N) + alpha + 1)) - b * Xmat(N, alpha)

def harm_deg(l, n):
    """dimension of harmonic polynomials of degree l in n dimensions, as a polynomial in n"""
    if l == 0: return 1.0
    p = 2 * l + n - 2.0
    for i in range(l - 1): p *= (n - 1 + i)
    for i in range(1, l + 1): p /= i
    return p

def binom_poly(top_minus_l, l):
    """C(top_minus_l + l, l) with real top_minus_l  (= prod_{i=1..l} (top_minus_l+i)/i)"""
    p = 1.0
    for i in range(1, l + 1): p *= (top_minus_l + i) / i
    return p

# ---------- hedgehog, W = w r^2/2 + lam r^4/4 ----------
def H0_hedgehog(l, n, w, lam, b, N=60, pad=6):
    """Q^dag Q on 0-forms, angular momentum l:  -Lap + W'^2 - Lap W"""
    al = l + n / 2 - 1; M = N + pad
    X = Xmat(M, al); I = np.eye(M)
    f = w * I + lam * X / b
    H = lap(M, al, b) + (X / b) @ f @ f - n * w * I - (n + 2) * lam * X / b
    return H[:N, :N]

def H1s_hedgehog(n, w, lam, b, N=60, pad=6):
    """Q Q^dag on the O(n)-singlet 1-forms g(r) dr (g x^a/r is an l=1 function):
       -Lap_{l=1} + W'^2 + W'' - (n-1) W'/r"""
    al = 1 + n / 2 - 1; M = N + pad
    X = Xmat(M, al); I = np.eye(M)
    f = w * I + lam * X / b
    H = lap(M, al, b) + (X / b) @ f @ f + (2 - n) * w * I + (4 - n) * lam * X / b
    return H[:N, :N]

# ---------- scalar bubble m(r) = c r^2 - m0,  T_+ = Gamma.d + m ----------
def HTT_bubble(l, n, c, m0, b, N=60, pad=6):
    """T^dag T in the sector kappa = l+(n-1)/2:  [[-Lap_l + m^2, -m'],[-m', -Lap_{l+1} + m^2]]"""
    al = l + n / 2 - 1; M = N + pad
    def diag_block(a):
        X = Xmat(M, a); I = np.eye(M)
        m = c * X / b - m0 * I
        return lap(M, a, b) + m @ m
    CGF = np.zeros((M, M)); CFG = np.zeros((M, M))
    for j in range(M):
        CGF[j, j] = -2 * c
        if j >= 1: CGF[j - 1, j] = 2 * c
        CFG[j, j] = -(2 * c / b) * (j + al + 1)
        if j + 1 < M: CFG[j + 1, j] = (2 * c / b) * (j + 1)
    H = np.block([[diag_block(al)[:N, :N], CFG[:N, :N]], [CGF[:N, :N], diag_block(al + 1)[:N, :N]]])
    return H

def eig_sorted(H):
    w = np.linalg.eigvals(H)
    return w[np.argsort(w.real)]

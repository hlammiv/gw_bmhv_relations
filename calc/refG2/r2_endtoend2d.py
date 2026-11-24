"""Referee: end-to-end 2D check of the vertex formulas used in r1 (own code).
Sigma(0) from the explicit gauged operator D[exp(i eps A)] (finite differences in eps), summed over real Fourier
modes of A with Feynman-gauge weight 1/(V khat^2), vs. the momentum formula of r1 specialised to d = 2, L x L lattice.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from r1_sigma4d import make_f

L = 8; V = L * L
s1 = np.array([[0, 1], [1, 0]], complex); s2 = np.array([[0, -1j], [1j, 0]]); gam = [s1, s2]
X = np.array([(a, b) for a in range(L) for b in range(L)])
def site(a, b): return (a % L) * L + (b % L)
SH = [np.array([site(a + 1, b) for a, b in X]), np.array([site(a, b + 1) for a, b in X])]

def ops(A, f):
    lap = np.zeros((V, V), complex); Dn = np.zeros((2 * V, 2 * V), complex)
    for mu in range(2):
        u = np.exp(1j * A[mu]); T = np.zeros((V, V), complex); T[np.arange(V), SH[mu]] = u   # (UT psi)(x)=U(x)psi(x+mu)
        lap += 2 * np.eye(V) - T - T.conj().T
        Dn += np.kron((T - T.conj().T) / 2, gam[mu])
    ev, Q = np.linalg.eigh(lap)
    return Dn + np.kron((Q * f(ev)) @ Q.conj().T, np.eye(2))

def explicit(f):
    mom = 2 * np.pi * X / L
    F = np.kron(np.exp(1j * X @ mom.T) / np.sqrt(V), np.eye(2))   # column (q, spin)
    D0 = F.conj().T @ ops(np.zeros((2, V)), f) @ F
    S = {q: np.linalg.inv(D0[2*q:2*q+2, 2*q:2*q+2]) for q in range(1, V)}
    tot = np.zeros((2, 2), complex); h = 1e-3
    for kq in range(1, V):
        k = mom[kq]; kh2 = np.sum(4 * np.sin(k / 2)**2)
        for mu in range(2):
            for trig in (np.cos, np.sin):
                A = np.zeros((2, V)); A[mu] = trig(X @ k) / np.sqrt(V * kh2)
                Dp, Dm, Dz = ops(h * A, f), ops(-h * A, f), ops(0 * A, f)
                D1 = F.conj().T @ ((Dp - Dm) / (2 * h)) @ F
                D2 = F.conj().T @ ((Dp + Dm - 2 * Dz) / (2 * h * h)) @ F
                tot += D2[0:2, 0:2] - sum(D1[0:2, 2*q:2*q+2] @ S[q] @ D1[2*q:2*q+2, 0:2] for q in range(1, V))
    return np.trace(tot).real / 2, np.abs(tot[0, 1])

def formula(f, fp0, d=2):
    tot = 0.0
    for a in range(L):
        for b in range(L):
            if a == 0 and b == 0: continue
            k = 2 * np.pi * np.array([a, b]) / L; lam = np.sum(4 * np.sin(k / 2)**2); W = float(f(lam)[0]) if np.ndim(f(lam)) else f(lam)
            fq = W / lam; f2 = (fq - fp0) / lam; s2 = np.sum(np.sin(k)**2)
            sun = sum(2 * fq * 2 * np.sin(x / 2) * np.cos(x / 2) * np.sin(x) + ((fq * 2 * np.sin(x / 2))**2 - np.cos(x / 2)**2) * W for x in k)
            tot += (d * fp0 + lam * f2 - sun / (s2 + W * W)) / lam / V
    return tot

for name, l0, l1 in (("Wilson", None, None), ("cut(0.5,2)", 0.5, 2.0), ("cut(1,3)", 1.0, 3.0)):
    f, fp0 = make_f(l0, l1)
    e, off = explicit(f); m = formula(f, fp0)
    print(f"{name:12s} explicit {e:.8f}  formula {m:.8f}  diff {abs(e-m):.1e}  (offdiag {off:.1e})")

"""Track D: algebraic identities behind the 'covariant hat' operators, checked on random matrices.

For ANY invertible D (here D_A = D_0 + g V with random complex D_0, V and g5 = diag(+1,-1)):
  R_A   := g5 {g5, D_A^-1}                      (the unique R solving the GW relation for this D_A)
  ghat5 := g5 (1 - R_A D_A) = - D_A^-1 g5 D_A,   gcheck5 := (1 - D_A R_A) g5 = - D_A g5 D_A^-1
  ghat5^2 = 1,  D_A ghat5 = - g5 D_A,  ghat5 S_A = - S_A g5,  Phat_-+ S_A = S_A P_+-
  => S_A  Gamma ghat5  S_A = - S_A Gamma S_A g5   (hatted bilinear = unhatted bilinear, g5 on the leg)
Perturbative expansion used in the note (V = interaction part of D_A, hat0 = free hat):
  ghat5 = hat0 - g S0 (g5 V + V hat0) + g^2 S0 V S0 (g5 V + V hat0) + O(g^3)
and the cancellation (iii)+(iv) = 0 of the two diagrams where the seagull gluon ends on the incoming leg,
  S0 (g5 V + V hat0) S0 V  [from J^(1) x (-S0 V)]  +  S0 V S0 (g5 V + V hat0)  [J^(2)],  acting on a state
  with hat0 -> g5 and {g5, Sigma} = 0  -- checked in d1_currents.py implicitly via A_cov; here we check the
  operator expansion itself.
"""
import numpy as np

rng = np.random.default_rng(3)
N = 12
g5 = np.diag([1.0] * (N // 2) + [-1.0] * (N // 2)).astype(complex)
one = np.eye(N)
rnd = lambda: rng.normal(size=(N, N)) + 1j * rng.normal(size=(N, N))
D0, V = rnd(), rnd()
S0 = np.linalg.inv(D0)


def hat(D):
    S = np.linalg.inv(D)
    R = g5 @ (g5 @ S + S @ g5)
    return g5 @ (one - R @ D), (one - D @ R) @ g5, S, R


worst = 0
for g in (0.0, 0.3, 1.1):
    D = D0 + g * V
    gh, gc, S, R = hat(D)
    Pm_hat = (one - gh) / 2; Pp = (one + g5) / 2
    errs = [abs(g5 @ D + D @ g5 - D @ g5 @ R @ D).max(),      # GW relation
            abs(gh + S @ g5 @ D).max(), abs(gc + D @ g5 @ S).max(),
            abs(gh @ gh - one).max(), abs(D @ gh + g5 @ D).max(), abs(gh @ S + S @ g5).max(),
            abs(Pm_hat @ S - S @ Pp).max(), abs(S @ gc + g5 @ S).max()]
    Gam = rnd()
    errs.append(abs(S @ Gam @ gh @ S + S @ Gam @ S @ g5).max())
    worst = max(worst, max(errs))
print(f"all-orders identities, max deviation: {worst:.1e}")
assert worst < 1e-8

# perturbative expansion to O(g^2)
h0 = hat(D0)[0]
h1 = -S0 @ (g5 @ V + V @ h0)
h2 = S0 @ V @ S0 @ (g5 @ V + V @ h0)
rem = []
for g in (1e-2, 1e-3):
    ex = hat(D0 + g * V)[0]
    err = abs(ex - (h0 + g * h1 + g * g * h2)).max()
    rem.append(err)
    print(f"g = {g:g}: |ghat5 - (h0 + g h1 + g^2 h2)| = {err:.2e}")
print(f"remainder ratio for g -> g/10: {rem[0] / rem[1]:.1f}  (O(g^3) scaling predicts 1000)")
assert 800 < rem[0] / rem[1] < 1200
print("ok")

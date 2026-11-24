"""(a1) HKS photon, gauge part of Sigma_00, by Feynman parameters (independent of the author's B-function form).
A_xi/(1-xi) = (4pi)^2 [ Gamma(c) int kslash qslash kslash / (q^2 (k^2)^c) ]_pslash ,  c = 2 - e/2,  q = p - k, p^2 = 1
(the eps-dim photon integral of 1/(k^2+k_e^2)^2 gives (4pi)^(-e/2) Gamma(c) (k^2)^(-c); (4pi)^(-e/2) is in the normalisation).
kslash qslash kslash = 2(k.p) kslash - k^2 kslash - k^2 pslash."""
import mpmath as mp
mp.mp.dps = 25
def Im(m, D):   # (4pi)^2 int d^4l/(2pi)^4 (l^2+D)^-m
    return mp.gamma(m - 2) / mp.gamma(m) * D**(2 - m)
def Jm(m, D):   # (4pi)^2 int l^2 / (l^2+D)^m
    return 2 * mp.gamma(m - 3) / mp.gamma(m) * D**(3 - m)
def Axi(e):
    c = 2 - e / 2
    # T1: Gamma(c) * 2 (k.p) kslash / (q^2 (k^2)^c): Feynman weight Gamma(c+1)/Gamma(c) x^(c-1), k = (1-x) p + l, m = c+1
    T1 = mp.gamma(c) * mp.quad(lambda x: mp.gamma(c + 1) / mp.gamma(c) * x**(c - 1) *
                               (2 * (1 - x)**2 * Im(c + 1, x * (1 - x)) + 2 * Jm(c + 1, x * (1 - x)) / 4), [0, 1])
    # T2 + T3: -Gamma(c) (kslash + pslash)/(q^2 (k^2)^(c-1)) : weight Gamma(c)/Gamma(c-1) x^(c-2), m = c
    T23 = -mp.gamma(c) * mp.quad(lambda x: mp.gamma(c) / mp.gamma(c - 1) * x**(c - 2) * ((1 - x) + 1) * Im(c, x * (1 - x)), [0, 1])
    return T1 + T23
def AF(e):
    return 2 * mp.gamma(-e / 2) * mp.beta(2, 1 + e / 2)
def author(e, xi):
    return 2 * mp.gamma(-e / 2) * mp.beta(2, 1 + e / 2) + (1 - xi) * (mp.gamma(1 - e / 2) * mp.beta(2, 2 + e / 2) - mp.gamma(-e / 2) * (4 * mp.beta(2, 1 + e / 2) - 3 * mp.beta(3, 1 + e / 2)))
for e in [mp.mpf('-0.3'), mp.mpf('-0.1'), mp.mpf('-0.01')]:
    for xi in [0, 1, 3]:
        A = AF(e) + (1 - xi) * Axi(e)
        print('eps=%6.3f xi=%d  A_h(mine)=%.10f  author=%.10f   xi[-2/e-g+1]+1/2=%.6f' % (e, xi, A, author(e, xi), xi * (-2 / e - mp.euler + 1) + 0.5))

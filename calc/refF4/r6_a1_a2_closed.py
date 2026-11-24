"""(a1) Feynman part A_h^F from the one-loop master formula (photon exponent 1-eps/2 times Gamma(1-eps/2)),
and (a2) Sigma_00 Feynman finite part from the exact reference split A_c = 2 (4w)^(-n/2) Gamma(-n/2)/(2+n/2) + O(n).
(The (a1) gauge part is in r6b_a1_gauge.py.)"""
import mpmath as mp
mp.mp.dps = 30
def G1(a, b):
    return mp.gamma(a + b - 2) * mp.gamma(3 - b) * mp.gamma(2 - a) / (mp.gamma(a) * mp.gamma(b) * mp.gamma(5 - a - b))
def AhF(e):
    return 2 * mp.gamma(1 - e / 2) * G1(1 - e / 2, 1)
for e in ['1e-8', '-1e-8']:
    e = mp.mpf(e)
    print('A_h^F + 2/e + g_E - 3/2 =', mp.nstr(AhF(e) + 2 / e + mp.euler - 1.5, 5), '  equals author form:', mp.nstr(AhF(e) - 2 * mp.gamma(-e / 2) * mp.beta(2, 1 + e / 2), 3))
for w in [1, 4]:
    z = mp.mpf('1e-9')
    print('(a2) A_c^F finite part omega=%d: %.8f  vs 1/2 - g + ln 4w = %.8f  (author fit: 1.30906, 2.69534)' % (w, 2 * (4 * w)**(-z / 2) * mp.gamma(-z / 2) / (2 + z / 2) + 2 / z, 0.5 - mp.euler + mp.log(4 * w)))

# Interpretation of Forcer's ex(p): Laurent coefficients (Cauchy contour, mpmath) of
# (a) G(1,1+e), (b) e*G(1,1)*G(1,1+e) [two loops of e^{e gamma}], vs Forcer (fw/ex_test.frm):
#   G11e = 1/(2e) + 5/2 + e(19/2 - z2/2);  G12e = -1/(2e) - 1/2 + e(-3/2 + z2/2)
import mpmath as mp
mp.mp.dps=30
def G(a,b,e):
    d=4-2*e
    return mp.gamma(a+b-d/2)*mp.gamma(d/2-a)*mp.gamma(d/2-b)/(mp.gamma(a)*mp.gamma(b)*mp.gamma(d-a-b))*mp.exp(e*mp.euler)
def laurent(f,nmin=-2,nmax=1,r=mp.mpf('0.05'),M=256):
    out={}
    for n in range(nmin,nmax+1):
        s=0
        for j in range(M):
            z=r*mp.exp(2j*mp.pi*j/M); s+=f(z)/z**n
        out[n]=mp.chop(s/M,1e-15)
    return out
z2=mp.zeta(2)
print("Forcer G11e:", [0.5, 2.5, mp.mpf(19)/2-z2/2])
print("(a) G(1,1+e)     :", laurent(lambda e:G(1,1+e,e)))
print("(b) eG11G(1,1+e) :", laurent(lambda e:e*G(1,1,e)*G(1,1+e,e)))
print("Forcer G12e:", [-0.5,-0.5,-1.5+z2/2])
print("(a) G(1,2+e)     :", laurent(lambda e:G(1,2+e,e)))
print("(b) eG11G(1,2+e) :", laurent(lambda e:e*G(1,1,e)*G(1,2+e,e)))

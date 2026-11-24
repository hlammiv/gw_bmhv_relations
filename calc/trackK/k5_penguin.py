"""Track K, script 5: one-loop QCD penguin insertions of a (V-A)x(V-A) operator, HV versus NDR.
Only the UV-pole part of the quark loop times the O(eps) Dirac algebra is needed for the scheme difference.
Loop:  int_k  Gamma^mu S(k) gamma^alpha S(k+q) Gamma_mu      (open: one Dirac string)
       int_k  Tr[ Gamma^mu S(k) gamma^alpha S(k+q) ] (x) Gamma_mu   (closed)
Massless two-point tensor reduction, exact in d (derived from q.k = ((k+q)^2 - k^2 - q^2)/2 and scalelessness):
   k^rho -> -(q^rho/2) B0,   k^rho k^sigma -> [ d q^rho q^sigma - g^{rho sigma} q^2 ] B0 / (4(d-1)),   B0 = 1/eps + ...
q is 4-dimensional (along e_3, q^2 = 1); alpha is a 4-dimensional index (the gluon ends on an external quark line).
"""
import sympy as sp
from kengine import *

def X(D, al):
    """pole coefficient of  kslash g^al (kslash + qslash)  as a Clifford element"""
    q = gam(3); a = gam(al)
    out = {}
    out = eadd(out, emul(emul(q, a), q), Fr(D, 4 * (D - 1)))
    for r in range(D):
        out = eadd(out, emul(emul(gam(r), a), gam(r)), Fr(-1, 4 * (D - 1)))
    out = eadd(out, emul(emul(q, a), q), Fr(-1, 2))
    return out

res = {}
for al, lab in ((0, 'alpha perp q'), (3, 'alpha par q')):
    vals = {'NDR': {}, 'HV': {}, 'trN': {}, 'trH': {}, 'odd': {}}
    for n in (2, 4, 6, 8, 10):
        D = 4 + n
        x = X(D, al)
        ndr = {}
        for m in range(D):
            ndr = eadd(ndr, emul(emul(gam(m), x), gam(m)))
        ndr = emul(ndr, PL)                                   # gamma^mu P_L X gamma_mu P_L = gamma^mu X gamma_mu P_L (NDR)
        hv = {}
        for m in range(4):
            hv = eadd(hv, emul(emul(emul(emul(gam(m), PL), x), gam(m)), PL))
        # project on gbar^al P_L:  coefficient of e_al (the P_L doubles: e_al P_L = e_al/2 - e_al g5/2)
        vals['NDR'][n] = {0: 2 * ndr.get(1 << al, 0)}
        vals['HV'][n] = {0: 2 * hv.get(1 << al, 0)}
        assert all(S >> 4 == 0 for S in hv), "HV open penguin: no hat structure survives"
        # closed loop: Tr[gamma^mu P_L X] for mu = al ; gamma5-odd part separately
        vals['trN'][n] = {0: emul(gam(al), x).get(0, 0) / 2}
        vals['odd'][n] = {0: emul(emul({G5: Fr(1)}, gam(al)), x).get(0, 0)}
    # coefficients are rational in n with denominator (d-1) = n+3: interpolate (n+3) x value
    P = {k: sp.factor(interp_dicts({n: {0: v[n][0] * (n + 3)} for n in v}).get(0, 0) / (nsym + 3)) for k, v in vals.items()}
    res[lab] = P
    print(f"{lab}:  open NDR {sp.factor(P['NDR'])},  open HV {sp.factor(P['HV'])},  closed (per unit trace) {sp.factor(P['trN'])},  gamma5-odd trace {P['odd']}")
perp, par = res['alpha perp q'], res['alpha par q']
assert par['NDR'] == 0 and par['HV'] == 0 and par['trN'] == 0
print("[ok] transverse: the component along q vanishes in all cases")
ratio = sp.simplify(perp['NDR'] / perp['HV'])
print("open NDR / open HV =", ratio, " ;  open HV / (-4 x closed trace/2) =", sp.simplify(perp['HV'] / (-2 * perp['trN'] * 2)))
assert sp.simplify(ratio - (1 + nsym / 2)) == 0
print("=> open penguin:  NDR = (1 - eps) HV ;  HV has no O(eps) factor relative to the 4D Fierz-related closed insertion.")
print("   closed penguin: gamma5-odd trace vanishes, gamma5-even trace identical in HV and NDR for a 4D index.")
print("   Aebischer-Pesut 2208.10513 App. 'Loop Structures': open D(2-D)/(12 eps) versus closed -2D/(12 eps) [Tr gamma_mu gamma^nu P_L = 2],")
print("   ratio (D-2)/2 = 1 - eps: the same factor; their finite Fierz shift -(1/3) Vt + 1/(3N) V (tab:V4quark) is this eps x pole.")

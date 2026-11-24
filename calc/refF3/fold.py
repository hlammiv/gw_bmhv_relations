"""Referee-3 implementation of the folded vacuum polarisation of trackF.tex Sec. 6 (units k^2 = 1).

Derived from the trace formulas T0, T1 (checked by r1) and the Gaussian khat, khat' integrals:
   exponent  -(a1 khat^2 + a2 khat'^2 - 2 b khat.khat'),  a_i = e_i + b,
   b = (u1+u2)/(4w(1-q)),  e_i = s_i + 1/(4 w_i) + (1-u1)(1-u2)/(4w(1-q)),  Delta = a1 a2 - b^2 = e1 e2 + b(e1+e2)
   lw  = ln W / n = ln(1+q) - ln(1-q) - (1/2) ln Delta
   tau = <T1/T0> = (2wq/(1+q)) n { 2/(1-q) - [ 2 b (1-u1)(1-u2) + (1+q)(e1+e2) ] / (4 w Delta (1-q)^2) }
   delta^{mu nu} coefficient before integration by parts:  W [ 1/T + tau - M2 ],   after:  W [ n xi - 2 M2 ],
   n xi = tau + d(ln W)/dT at fixed x.   xi closed form (author's) is verified against this in r2a with mpmath.
"""
import numpy as np

def geom(w, s1, s2, x, T, wa=None, wb=None):
    wa = w if wa is None else wa; wb = w if wb is None else wb
    t1 = x*T; t2 = (1-x)*T
    m1 = -np.expm1(-2*w*t1); m2 = -np.expm1(-2*w*t2); omq = -np.expm1(-2*w*T)       # 1-u1, 1-u2, 1-q
    u1 = 1-m1; u2 = 1-m2; q = 1-omq
    b = (u1+u2)/(4*w*omq)
    cr = m1*m2/omq
    e1 = s1 + 1/(4*wa) + cr/(4*w); e2 = s2 + 1/(4*wb) + cr/(4*w)
    Delta = e1*e2 + b*(e1+e2)
    return dict(u1=u1, u2=u2, q=q, omq=omq, m1=m1, m2=m2, b=b, e1=e1, e2=e2, Delta=Delta, cr=cr)

def lw_minus_ref(w, s1, s2, x, T, wa=None, wb=None, g=None):
    """(ln W - ln W_ref)/n, stable for T -> 0.   W_ref = 2^n T^(-n/2) (S+A)^(-n/2), A = 1/4wa + 1/4wb."""
    wa = w if wa is None else wa; wb = w if wb is None else wb
    g = g or geom(w, s1, s2, x, T, wa, wb)
    A = 1/(4*wa) + 1/(4*wb); S = s1+s2
    y = 2*w*T
    r = g['omq']/y                                             # (1-q)/(2wT)
    # Delta*T*(4w^2)/(S+A) :   b*4w^2*T = (u1+u2) w T/(1-q) = (u1+u2)/(2 r)
    D = (g['e1']*g['e2']*4*w*w*T + (g['u1']+g['u2'])/(2*r)*(g['e1']+g['e2']))/(S+A)
    return np.log1p(g['q']) - np.log(2.0) - np.log(r) - 0.5*np.log(D)

def tau_over_n(w, g):
    return (2*w*g['q']/(1+g['q']))*(2/g['omq'] - (2*g['b']*g['m1']*g['m2'] + (1+g['q'])*(g['e1']+g['e2']))/(4*w*g['Delta']*g['omq']**2))

def xi_closed(w, x, g):
    dif = (g['m1']-g['m2'])/g['omq']                           # (u2-u1)/(1-q)
    return g['b']/(4*g['Delta'])*((2*x-1)*dif - (g['u1']+g['u2'])/(1+g['q']))

# ---------------- quadrature: trapezoid in ln s1, ln s2, ln T; tanh-sinh in x ----------------
def grids(w_scales, hs=0.5, hT=0.25, uT=(-45.0, 13.0), nx=41, hx=None):
    smin = min(1.0, min(1/(2*ws) for ws in w_scales))
    v = np.arange(np.log(smin)-26.0, np.log(42.0)+hs/2, hs); s = np.exp(v); ws_ = s*np.exp(-s)*hs      # includes e^{-s}
    hx = hx or 6.2/(nx-1)
    j = (np.arange(nx)-(nx-1)/2)*hx
    xx = 0.5*(1+np.tanh(0.5*np.pi*np.sinh(j))); wx = 0.5*(0.5*np.pi*np.cosh(j))/np.cosh(0.5*np.pi*np.sinh(j))**2*hx
    # 1-x computed without cancellation
    omx = 0.5*(1-np.tanh(0.5*np.pi*np.sinh(j)))
    u = np.arange(uT[0], uT[1]+hT/2, hT); T = np.exp(u)
    return dict(s=s, ws=ws_, x=xx, omx=omx, wx=wx, T=T, hT=hT)

def integrate(fn, w, gr, wa=None, wb=None):
    """sum over the grid of fn(s1,s2,x,T,M2) -> tuple of arrays;   measure ds1 ds2 e^{-S} dx dT/T."""
    s = gr['s']; S2 = s[:, None, None]; X = gr['x'][None, :, None]; T = gr['T'][None, None, :]
    M2 = (gr['x']*gr['omx'])[None, :, None]
    Wt = gr['ws'][:, None, None]*gr['wx'][None, :, None]*gr['hT']
    acc = None
    for i, s1 in enumerate(s):
        vals = fn(s1, S2, X, T, M2)
        r = [gr['ws'][i]*np.sum(Wt*v) for v in vals]
        acc = r if acc is None else [a+b_ for a, b_ in zip(acc, r)]
    return acc

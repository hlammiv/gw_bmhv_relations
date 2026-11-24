"""Independent brute force of the fixed-khat transverse states behind (C1), (C2), at n = 1, 2, 3,
with a TOTAL-LEVEL truncation N_B + N_F <= L.  DD = sqrt(2w)(psi^dag.a + psi.a^dag) conserves N_B + N_F, so on this
space DD and DD^2 = 2w(N_B+N_F) are exact (no edge states); only E = exp(i khat.x) is truncated (Poisson tail).
Checks every component of
  2 E^+ e^{-tDD^2} E|0> - sum_a c_a E^+ e^{-tDD^2} c_a E|0>        = (2 + n u) Phi
  4 E^+ DD e^{-tDD^2} E|0> + sum_a c_a E^+ DD e^{-tDD^2} c_a E|0>  = u [ i(3+(n-1)u) khat.psi^dag + sqrt(2w) psi^dag.a^dag ] Phi
  DD Phi = -i beta khat.psi^dag Phi,   DD E^+ DD e^{-tDD^2} E|0> = i u sqrt(2w) khat.a^dag Phi
with Phi = e^{-lambda beta} e^{-i beta kappa.a^dag}|0>."""
import itertools, numpy as np, scipy.sparse as sps
from scipy.sparse.linalg import expm_multiply

def build(n, L):
    states = []
    for occ in itertools.product([0, 1], repeat=n):
        nf = sum(occ)
        for b in itertools.product(range(L + 1), repeat=n):
            if sum(b) + nf <= L: states.append((b, occ))
    idx = {s: i for i, s in enumerate(states)}; dim = len(states)
    def op_a(d, dag):
        r, c, v = [], [], []
        for j, (b, f) in enumerate(states):
            bb = list(b)
            if dag: bb[d] += 1; amp = np.sqrt(bb[d])
            else:
                if b[d] == 0: continue
                amp = np.sqrt(b[d]); bb[d] -= 1
            key = (tuple(bb), f)
            if key in idx: r.append(idx[key]); c.append(j); v.append(amp)
        return sps.csr_matrix((v, (r, c)), shape=(dim, dim))
    def op_psi(d, dag):
        r, c, v = [], [], []
        for j, (b, f) in enumerate(states):
            if f[d] == (1 if dag else 0): continue
            sign = (-1) ** sum(f[:d]); ff = list(f); ff[d] = 1 if dag else 0
            key = (b, tuple(ff))
            if key in idx: r.append(idx[key]); c.append(j); v.append(sign)
        return sps.csr_matrix((np.array(v, float), (r, c)), shape=(dim, dim))
    a = [op_a(d, False) for d in range(n)]; ad = [op_a(d, True) for d in range(n)]
    ps = [op_psi(d, False) for d in range(n)]; pd = [op_psi(d, True) for d in range(n)]
    Ntot = np.array([sum(b) + sum(f) for b, f in states])
    # DD built directly from its level-conserving hops (products of separately truncated matrices would leak)
    r, c, v = [], [], []
    for j, (b, f) in enumerate(states):
        for d in range(n):
            sign = (-1) ** sum(f[:d])
            if f[d] == 0 and b[d] > 0:      # psi_d^dag a_d
                bb = list(b); bb[d] -= 1; ff = list(f); ff[d] = 1
                r.append(idx[(tuple(bb), tuple(ff))]); c.append(j); v.append(sign * np.sqrt(b[d]))
            if f[d] == 1:                   # psi_d a_d^dag
                bb = list(b); bb[d] += 1; ff = list(f); ff[d] = 0
                r.append(idx[(tuple(bb), tuple(ff))]); c.append(j); v.append(sign * np.sqrt(b[d] + 1))
    DDop = sps.csr_matrix((v, (r, c)), shape=(len(states),) * 2)
    return states, idx, a, ad, ps, pd, Ntot, DDop

def run(n, L, w, khat, t):
    states, idx, a, ad, ps, pd, Ntot, DDop = build(n, L)
    dim = len(states); vac = np.zeros(dim, complex); vac[idx[((0,) * n, (0,) * n)]] = 1
    DD = np.sqrt(2 * w) * DDop
    # DD^2 = 2w N exactly on this space?
    D2 = (DD @ DD).toarray() if dim < 3000 else None
    if D2 is not None: assert np.allclose(D2, np.diag(2 * w * Ntot)), 'DD^2 != 2wN'
    kap = np.asarray(khat) / np.sqrt(2 * w)
    X = sum(kap[d] * (a[d] + ad[d]) for d in range(n))  # khat.x
    E = lambda v: expm_multiply(1j * X, v); Ed = lambda v: expm_multiply(-1j * X, v)
    heat = lambda v: np.exp(-t * 2 * w * Ntot) * v
    c = [pd[d] - ps[d] for d in range(n)]
    Ev = E(vac)
    lhs1 = 2 * Ed(heat(Ev)) - sum(c[d] @ Ed(heat(c[d] @ Ev)) for d in range(n))
    lhs2 = 4 * Ed(DD @ heat(Ev)) + sum(c[d] @ Ed(DD @ heat(c[d] @ Ev)) for d in range(n))
    u = np.exp(-2 * w * t); beta = 1 - u; lam = np.dot(khat, khat) / (2 * w)
    Phi = np.exp(-lam * beta) * expm_multiply(-1j * beta * sum(kap[d] * ad[d] for d in range(n)), vac)
    kpsi = sum(khat[d] * pd[d] for d in range(n)); kad = sum(khat[d] * ad[d] for d in range(n))
    psiad = sum(pd[d] @ ad[d] for d in range(n))
    rhs1 = (2 + n * u) * Phi
    rhs2 = u * (1j * (3 + (n - 1) * u) * (kpsi @ Phi) + np.sqrt(2 * w) * (psiad @ Phi))
    A2 = Ed(DD @ heat(Ev))
    chk3 = DD @ Phi - (-1j * beta * (kpsi @ Phi))
    chk4 = DD @ A2 - 1j * u * np.sqrt(2 * w) * (kad @ Phi)
    low = Ntot <= L - 6  # compare components well inside the truncation
    errs = [np.max(np.abs((lhs1 - rhs1)[low])), np.max(np.abs((lhs2 - rhs2)[low])), np.max(np.abs(chk3[Ntot <= L - 6])), np.max(np.abs(chk4[low]))]
    return dim, errs, np.max(np.abs(rhs2))

for n, L in [(1, 30), (2, 26), (3, 22)]:
    for w, kh, t in [(1.0, [0.7, -0.4, 0.3][:n], 0.37), (0.4, [0.3, 0.5, -0.6][:n], 1.1)]:
        dim, errs, scale = run(n, L, w, np.array(kh), t)
        print('n=%d L=%d dim=%d omega=%.1f t=%.2f : max |lhs-rhs| = %.1e %.1e %.1e %.1e (scale %.2f)' % (n, L, dim, w, t, *errs, scale))
        assert max(errs) < 1e-9
print('all components agree; no edge states with the total-level truncation')

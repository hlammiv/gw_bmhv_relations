"""Track M7 check: relative normalization and sign of the 3g and 4g Feynman rules used in gen7.py
(Peskin-Schroeder; = conventions of 2004.14398: D = d - i g T G, F = dG - dG + g f G G).
Tree-level gg -> gg with one polarization replaced by its momentum must vanish (on shell, eps_j.p_j = 0),
for every gauge parameter.  Numerical, random kinematics, SU(3) structure constants from gen7.py."""
import numpy as np
import importlib.util, os

spec = importlib.util.spec_from_file_location("gen7", os.path.join(os.path.dirname(os.path.abspath(__file__)), "gen7.py"))
g7 = importlib.util.module_from_spec(spec)
spec.loader.exec_module(g7)
f = g7.FABC
eta = np.diag([1., -1, -1, -1])
dot = lambda a, b: a @ eta @ b
rng = np.random.default_rng(7)


def null(E, th, ph):
    return E*np.array([1, np.sin(th)*np.cos(ph), np.sin(th)*np.sin(ph), np.cos(th)])


def V3(k1, k2, k3):
    """g f^{abc} V^{mu nu rho}: returns V[mu,nu,rho] (upper indices), all momenta incoming."""
    g = np.linalg.inv(eta)
    return (np.einsum("mn,r->mnr", g, k1 - k2) + np.einsum("nr,m->mnr", g, k2 - k3)
            + np.einsum("rm,n->mnr", g, k3 - k1))


def amp(ps, eps, xi):
    g = np.linalg.inv(eta)
    p1, p2, p3, p4 = ps
    e = [eta @ x for x in eps]          # lower-index polarizations
    M = np.zeros((8, 8, 8, 8), dtype=complex)
    # exchange channels: (i,j | k,l) with internal momentum q = pi + pj flowing from (ij) vertex to (kl) vertex
    for (i, j, k, l) in ((0, 1, 2, 3), (0, 2, 1, 3), (0, 3, 1, 2)):
        q = ps[i] + ps[j]
        Va = V3(ps[i], ps[j], -q)
        Vb = V3(ps[k], ps[l], q)
        A = np.einsum("mnr,m,n->r", Va, e[i], e[j])
        B = np.einsum("mns,m,n->s", Vb, e[k], e[l])
        q2 = dot(q, q)
        prop = -1j*(eta - (1 - xi)*np.outer(eta @ q, eta @ q)/q2)/q2   # lower indices
        lor = A @ prop @ B
        col = np.einsum("abe,cde->abcd", f, f)
        perm = [i, j, k, l]
        # col[a_i a_j a_k a_l] -> M[a1 a2 a3 a4]
        idx = "abcd"
        src = "".join(idx[perm.index(t)] for t in range(4))
        M += np.einsum("abcd->" + src, col)*lor if False else np.transpose(col, np.argsort(perm))*lor
    # contact
    c13 = dot(eps[0], eps[2])*dot(eps[1], eps[3]); c14 = dot(eps[0], eps[3])*dot(eps[1], eps[2])
    c12 = dot(eps[0], eps[1])*dot(eps[2], eps[3])
    M += -1j*(np.einsum("abe,cde->abcd", f, f)*(c13 - c14) + np.einsum("ace,bde->abcd", f, f)*(c12 - c14)
              + np.einsum("ade,bce->abcd", f, f)*(c12 - c13))
    return M


worst, scale = 0, 0
for trial in range(5):
    E = 1 + rng.random()
    th, ph = rng.random()*np.pi, rng.random()*2*np.pi
    p1 = null(E, 0.3, 0.1); p2 = null(E, np.pi - 0.3, 0.1 + np.pi)
    p3 = -null(E, th, ph); p4 = -null(E, np.pi - th, ph + np.pi)
    ps = [p1, p2, p3, p4]
    eps = []
    for p in ps:
        v = rng.normal(size=4) + 1j*rng.normal(size=4)
        # impose eps.p = 0 by adjusting the time component
        v[0] = (v[1:] @ p[1:])/p[0]
        eps.append(v)
    for xi in (1.0, 0.3):
        Mphys = amp(ps, eps, xi)
        Mw = amp(ps, [p1] + eps[1:], xi)
        worst = max(worst, np.max(np.abs(Mw)))
        scale = max(scale, np.max(np.abs(Mphys)))
        # flipped sign of the contact term must fail
print("max |M(eps1 -> p1)| = %.3e   (typical |M| = %.3e)" % (worst, scale))
# negative control: flip the relative sign of the 4g vertex


def amp_bad(ps, eps, xi):
    M = amp(ps, eps, xi)
    c13 = np.dot(eps[0] @ eta, eps[2])*np.dot(eps[1] @ eta, eps[3]); c14 = np.dot(eps[0] @ eta, eps[3])*np.dot(eps[1] @ eta, eps[2])
    c12 = np.dot(eps[0] @ eta, eps[1])*np.dot(eps[2] @ eta, eps[3])
    return M + 2j*(np.einsum("abe,cde->abcd", f, f)*(c13 - c14) + np.einsum("ace,bde->abcd", f, f)*(c12 - c14)
                   + np.einsum("ade,bce->abcd", f, f)*(c12 - c13))


print("negative control (4g sign flipped): max |M(eps1 -> p1)| = %.3e" % np.max(np.abs(amp_bad(ps, [p1] + eps[1:], 1.0))))

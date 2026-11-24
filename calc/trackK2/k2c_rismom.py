"""J10 (2): one-loop RI-(S)MOM -> MSbar(NDR) conversion of the B_K operator with full momentum
dependence, Landau gauge, N = 3, and the bilinear checks (scalar density, vector-current Z_q).

Method (independent of 2411.19861, which uses projected amplitudes + IBP):
  each vertex diagram (gluon between legs i, j) is written with Feynman parameters
      1/(k^2 (k+u)^2 (k+v)^2) -> 2 int_simplex 1/(l^2 - Delta)^3,  k = l - w,  w = y u + z v,
      Delta = x (y U + z V) + y z W   (U = -u^2, V = -v^2, W = -(u-v)^2),
  Landau part with 1/(k^4 ...) -> 6 int x/(l^2-Delta)^4.  After MSbar subtraction
      Feynman: ab [ -1/2 S lnDelta - F(u-w, v-w)/Delta ]          (S = F(gamma^r, gamma_r), 4D)
      Landau : -ab [ x T4/4 (-5/6 - lnDelta) - x T2/(2 Delta) + x T0/Delta^2 ]
  plus the scheme constant (pole x O(eps) Dirac algebra), which is momentum independent and is
  taken from Track K / k2b (NDR-BMU: r_O = -4 C_F O - (Ot - O/N)).  The 4D Dirac algebra is done
  with explicit matrices, the projection (both Wick contractions for (sbar d)(sbar d)) by traces,
  the simplex integral by tensor Gauss-Legendre in (s, t), y = s t, z = s (1-t).
"""
import sys, os, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from k2engine import g4, g5_4, PL4, PR4, I4, eta4, kron

OUT = []
def say(*a):
    s = ' '.join(str(x) for x in a); print(s); OUT.append(s)

N = 3
CF = (N * N - 1) / (2 * N)
G = g4
up = lambda i: G[i]
lo = lambda i: eta4[i, i] * G[i]


def slash(p):
    return sum(eta4[m, m] * p[m] * G[m] for m in range(4))


def dot(p, q):
    return sum(eta4[m, m] * p[m] * q[m] for m in range(4))


# ------------------------------------------------------------------ legs and diagrams
# leg: (line, side, eta, momentum-name); side 'L' = outgoing quark (left of Gamma), 'R' = incoming
LEGS = {'Aout': ('A', 'L', -1, 'p2'), 'Ain': ('A', 'R', +1, 'p1'),
        'Bout': ('B', 'L', -1, 'p2'), 'Bin': ('B', 'R', +1, 'p1')}
DIAG = {'a1': ('Aout', 'Ain'), 'a2': ('Bout', 'Bin'), 'b': ('Aout', 'Bout'), 'bp': ('Ain', 'Bin'),
        'c1': ('Aout', 'Bin'), 'c2': ('Ain', 'Bout')}
# colour of each diagram on O (singlet currents): (coef of O, coef of Ot)
COL = {'a1': (CF, 0), 'a2': (CF, 0)}
for d in ('b', 'bp', 'c1', 'c2'):
    COL[d] = (-1 / (2 * N), 0.5)


def build(diag, GA, GB, slots):
    """two-line 16x16 tensor for diagram with matrices inserted in slots.
    slots: dict with keys 'Ki','X','Y','Kj' (Ki/Kj = gluon-vertex matrices at legs i/j,
    X/Y = propagator numerators at legs i/j).  Leg i factor: L side -> Ki X ; R side -> X Ki.
    Ordering: for a same-line diagram i is the L leg (outgoing) and j the R leg."""
    li, lj = DIAG[diag]
    lines = {'A': [GA], 'B': [GB]}
    Li = LEGS[li]; Lj = LEGS[lj]
    def attach(line_list, side, K, P):
        if side == 'L':
            return [K, P] + line_list
        return line_list + [P, K]
    lines[Li[0]] = attach(lines[Li[0]], Li[1], slots['Ki'], slots['X'])
    lines[Lj[0]] = attach(lines[Lj[0]], Lj[1], slots['Kj'], slots['Y'])
    MA = np.linalg.multi_dot(lines['A']) if len(lines['A']) > 1 else lines['A'][0]
    MB = np.linalg.multi_dot(lines['B']) if len(lines['B']) > 1 else lines['B'][0]
    return kron(MA, MB)


def vlL_terms():
    return [(eta4[m, m], G[m] @ PL4, G[m] @ PL4) for m in range(4)]


def contract_two(diag, ops, f):
    """sum over operator terms and over a contracted index pair handled by f(GA, GB)"""
    return sum(w * f(GA, GB) for w, GA, GB in ops)


# ------------------------------------------------------------------ projections
def proj_mats(kind, q):
    if kind == 'gmu':
        return [(eta4[n, n], G[n], G[n]) for n in range(4)] + [(eta4[n, n], G[n] @ g5_4, G[n] @ g5_4) for n in range(4)]
    qs = slash(q)
    return [(1.0, qs, qs), (1.0, qs @ g5_4, qs @ g5_4)]


def project(Dmat, col, PM):
    """B_K projection of the amplitude 2[ M(2,1,4,3) - M(2,3,4,1) ] built from a distinct-flavour
    tensor D (kron form, rows (a,c) = (Aout, Bout), cols (b,d) = (Ain, Bin)) with colour
    col = (cO, cOt).  Projector sum_t (X_t)_{e1 e2} (Y_t)_{e3 e4}."""
    D = Dmat.reshape(4, 4, 4, 4)  # [a, c, b, d]
    cO, cOt = col
    tot = 0
    for w, X, Y in PM:
        # direct: a=e2, b=e1, c=e4, d=e3 : sum D[a,c,b,d] X[b,a] Y[d,c]
        dr = np.einsum('acbd,ba,dc->', D, X, Y)
        # crossed: a=e2, b=e3, c=e4, d=e1 : sum D[a,c,b,d] X[d,a] Y[b,c]
        cr = np.einsum('acbd,da,bc->', D, X, Y)
        tot += w * ((cO * N * N + cOt * N) * dr - (cO * N + cOt * N * N) * cr)
    return 2 * tot


# ------------------------------------------------------------------ quadrature
def simplex_rule(n):
    x, w = np.polynomial.legendre.leggauss(n)
    x = (x + 1) / 2; w = w / 2
    # graded mesh in s to resolve log endpoints: s = sigma^2 (3 - 2 sigma) is smooth; use
    # double-exponential-like map s = (1 - cos(pi sigma))/2 for both endpoints
    S = (1 - np.cos(np.pi * x)) / 2; dS = np.pi / 2 * np.sin(np.pi * x)
    T = (1 - np.cos(np.pi * x)) / 2; dT = np.pi / 2 * np.sin(np.pi * x)
    s, t = np.meshgrid(S, T, indexing='ij')
    ws = np.outer(w * dS, w * dT) * s        # Jacobian dy dz = s ds dt
    return (s * t).ravel(), (s * (1 - t)).ravel(), ws.ravel()


def diagram_amp(diag, ops, mom, PM, nq=160, landau=True):
    """finite MSbar (scheme-independent part) of the projected diagram"""
    li, lj = DIAG[diag]
    Li, Lj = LEGS[li], LEGS[lj]
    a, b = Li[2], -Lj[2]
    u = Li[2] * mom[Li[3]]; v = -Lj[2] * mom[Lj[3]]
    U, V, W = -dot(u, u), -dot(v, v), -dot(u - v, u - v)
    y, z, wq = simplex_rule(nq)
    x = 1 - y - z
    Dl = x * (y * U + z * V) + y * z * W
    lnD = np.log(Dl)
    col = COL[diag]
    pr = lambda M: project(M, col, PM)
    # Feynman part
    S = sum(eta4[r, r] * sum(w_ * build(diag, GA, GB, {'Ki': up(al), 'X': G[r], 'Y': G[r], 'Kj': lo(al)})
                             for w_, GA, GB in ops) for r in range(4) for al in range(4))
    pS = pr(S)
    fmn = np.zeros((4, 4), complex)
    for m in range(4):
        for n_ in range(4):
            Mx = sum(sum(w_ * build(diag, GA, GB, {'Ki': up(al), 'X': G[m], 'Y': G[n_], 'Kj': lo(al)})
                         for w_, GA, GB in ops) for al in range(4))
            fmn[m, n_] = pr(Mx)
    # vectors with lower index for slashing: X = sum_m Xvec^m G_m eta  -> use components X^m with slash
    wv = np.outer(y, u) + np.outer(z, v)
    ut = u[None, :] - wv; vt = v[None, :] - wv
    # slash(p) = sum_m eta_mm p_m G[m]  =>  F(slash ut, slash vt) = sum eta_m eta_n ut_m vt_n fmn
    e = np.diag(eta4)
    Fuv = np.einsum('pm,pn,mn->p', ut * e, vt * e, fmn)
    feyn = a * b * (-0.5 * pS * lnD - Fuv / Dl)
    val = np.sum(wq * feyn)
    if landau:
        # slots: Ki = K, X = X, Y = Y, Kj = K, with K = l - w, X = l + ut, Y = l + vt
        def g4slots(m1, m2, m3, m4):
            return pr(sum(w_ * build(diag, GA, GB, {'Ki': m1, 'X': m2, 'Y': m3, 'Kj': m4}) for w_, GA, GB in ops))
        # T4: G4 contraction (4D numbers; the d-dependence is the universal (d^2+2d) -> -5/6 term)
        T4 = 0
        for r in range(4):
            for s_ in range(4):
                T4 += g4slots(up(r), lo(r), up(s_), lo(s_)) + g4slots(up(r), up(s_), lo(r), lo(s_)) + \
                      g4slots(up(r), up(s_), lo(s_), lo(r))
        # T2: choose two slots for l (contracted), other two slots get shift vectors
        shifts = {0: -wv, 1: ut, 2: vt, 3: -wv}
        T2 = np.zeros(len(y), complex)
        for pair in itertools.combinations(range(4), 2):
            rest = [k for k in range(4) if k not in pair]
            arr = np.zeros((4, 4), complex)
            for m in range(4):
                for n_ in range(4):
                    acc = 0
                    for r in range(4):
                        sl = [None] * 4
                        sl[pair[0]] = up(r); sl[pair[1]] = lo(r)
                        sl[rest[0]] = G[m]; sl[rest[1]] = G[n_]
                        acc += g4slots(*sl)
                    arr[m, n_] = acc
            T2 += np.einsum('pm,pn,mn->p', shifts[rest[0]] * e, shifts[rest[1]] * e, arr)
        arr4 = np.zeros((4, 4, 4, 4), complex)
        for idx in itertools.product(range(4), repeat=4):
            arr4[idx] = g4slots(*[G[k] for k in idx])
        T0 = np.einsum('pi,pj,pk,pl,ijkl->p', -wv * e, ut * e, vt * e, -wv * e, arr4)
        lan = -a * b * (x * T4 / 4 * (-5 / 6 - lnD) - x * T2 / (2 * Dl) + x * T0 / Dl ** 2)
        val += np.sum(wq * lan)
    return val


def kinematics(kind):
    p1 = np.array([0., 1., 0., 0.])
    if kind == 'SMOM':
        p2 = np.array([0., 0.5, np.sqrt(3) / 2, 0.])
    else:
        p2 = p1.copy()
    return {'p1': p1, 'p2': p2}


def bk_lambda(kin, projname, nq=160):
    mom = kinematics(kin)
    q = mom['p1'] - mom['p2'] if kin == 'SMOM' else None
    PM = proj_mats(projname, q)
    ops = vlL_terms()
    Dtree = sum(w * kron(GA, GB) for w, GA, GB in ops)
    tree = project(Dtree, (1, 0), PM)
    loop = sum(diagram_amp(d, ops, mom, PM, nq) for d in DIAG)
    # scheme constant, NDR(BMU): r_O = -4 C_F O - (Ot - O/N)  (Track K / k2b; gauge independent)
    sch = project(Dtree, (-4 * CF + 1 / N, -1), PM)
    return (loop / tree).real, (sch / tree).real, tree


def hv_scheme(kin, projname, tau):
    """HV(tau) scheme constant of the B_K operator projected: same-line diagrams have no diagonal
    term and a flip -2 C_F per current (V_RL, V_LR structures); cross-line (tau-1)(Ot - O/N)."""
    mom = kinematics(kin)
    q = mom['p1'] - mom['p2'] if kin == 'SMOM' else None
    PM = proj_mats(projname, q)
    Dtree = sum(eta4[m, m] * kron(G[m] @ PL4, G[m] @ PL4) for m in range(4))
    Dflip1 = sum(eta4[m, m] * kron(G[m] @ PR4, G[m] @ PL4) for m in range(4))
    Dflip2 = sum(eta4[m, m] * kron(G[m] @ PL4, G[m] @ PR4) for m in range(4))
    tree = project(Dtree, (1, 0), PM)
    cross = project(Dtree, (-(tau - 1) / N, tau - 1), PM)
    flips = project(Dflip1, (-2 * CF, 0), PM) + project(Dflip2, (-2 * CF, 0), PM)
    return (cross / tree).real, abs(flips / tree)


# ------------------------------------------------------------------ bilinears
def bilinear(kin, Gam, projfun, nq=160, landau=True, rank=None):
    """same-line vertex correction of (sbar Gam d) at (p1 in, p2 out): finite part of the
    projected amputated vertex (MSbar, scheme-independent part); C_F included; projfun(M)."""
    mom = kinematics(kin)
    # reuse diagram a1 with line B trivial (Gamma_B = 1): project with a functional on line A
    ops = [(1.0, Gam, I4)]
    def PMfun(M):
        return projfun(M.reshape(4, 4, 4, 4)[:, 0, :, 0])  # line B identity: take (c,d)=(0,0)
    # emulate project(): need a callable; temporarily wrap
    val = _diag_generic('a1', ops, mom, PMfun, nq, landau)
    if rank is not None:
        # NDR scheme constant of the same-line diagram, -(4-2k) (pole x O(eps) Dirac algebra)
        val += -(4 - 2 * rank) * projfun(Gam)
    return val * CF


def _diag_generic(diag, ops, mom, PMfun, nq, landau):
    global project
    saved = project
    project = lambda M, col, PM: PMfun(M)
    try:
        v = diagram_amp(diag, ops, mom, None, nq, landau)
    finally:
        project = saved
    return v


if __name__ == '__main__':
    say('J10 (2): one-loop RI-(S)MOM -> MSbar(NDR) conversion, Landau gauge, N = 3, mu = nu')
    C0 = 2.0 * (1.0 / 3.0)  # placeholder, replaced below
    from mpmath import psi, pi as mpi
    C0 = float(2 / 3. * psi(1, 1 / 3.) - (2 * mpi / 3) ** 2)
    say('   C0 = 2/3 psi1(1/3) - (2pi/3)^2 = %.6f' % C0)
    # bilinear checks
    tr = lambda M: np.trace(M).real / 4
    for kin in ('MOM', 'SMOM'):
        sS = bilinear(kin, I4, tr, rank=0)
        say('   scalar vertex, %s: MSbar(NDR) finite part of Tr[Lambda_S]/4 = %.6f a_s' % (kin, sS.real))
    say('     expected: MOM 4 C_F = %.6f (Track K RI\'-MOM finite 2xi+4 at xi = 0); SMOM C_F(4 - 3/2 C0) = %.6f'
        ' (C_m^SMOM = 1 - C_F(4 - 3/2 C0) a_s, Sturm et al. 0901.2599 [memory])' % (4 * CF, CF * (4 - 1.5 * C0)))
    # vector vertex at SMOM, gamma_mu projector (1/48) Tr[gamma_mu Lambda^mu] and q-slash projector
    mom = kinematics('SMOM'); q = mom['p1'] - mom['p2']
    vg = sum(eta4[m, m] * bilinear('SMOM', G[m], lambda M, m=m: np.trace(G[m] @ M).real / 16, rank=1) for m in range(4))
    qs = slash(q)
    vq = sum(eta4[m, m] * q[m] * bilinear('SMOM', G[m], lambda M: np.trace(M @ qs).real / (4 * dot(q, q)), rank=1) for m in range(4))
    say('   vector vertex, SMOM: gamma_mu-projected finite part = %.6f, qslash-projected = %.6f' % (vg.real, vq.real))
    say('     => C_q (vertex-based, Landau, one loop): qslash 1 + %.6f a_s (Ward identity: = propagator, 0);'
        ' gamma_mu 1 + %.6f a_s (= C_F)' % (-vq.real, -vg.real))
    say('     (Lambda ~ Z_psi^-1, RI condition Lambda^RI = 1 => C_q = 1/Lambda^MSbar;  the propagator form'
        ' of sigma^(gamma_mu), 2411.19861 eq. (RI-pt-gamma), is 1 + O(a_s^2) in Landau gauge)')
    for kin in ('MOM', 'SMOM'):
        for pj in ('gmu', 'qslash'):
            if kin == 'MOM' and pj == 'qslash':
                continue
            lam, sch, tree = bk_lambda(kin, pj)
            lam2, sch2, _ = bk_lambda(kin, pj, nq=240)
            say('   B_K %-4s proj %-6s: lambda1 = loop %.6f + scheme %.6f = %.6f   (nq=240: %.6f)'
                % (kin, pj, lam, sch, lam + sch, lam2 + sch2))
            for tau in (0, 1, 2):
                hs, fl = hv_scheme(kin, pj, tau)
                say('        HV(tau=%d): lambda1 = %.6f ; HV - NDR = %.6f (Delta r_5 VLL = %.6f); |projected flips| = %.1e'
                    % (tau, lam + hs, hs - sch, (N - 1) * (2 * N + 2 + tau) / N, fl))
    say('   2411.19861 Table tab:twoloop (Landau, N=3): SMOM(gmu,qslash) 8ln2-8 = %.6f, (gmu,gmu) 8ln2-16/3 = %.6f,'
        % (8 * np.log(2) - 8, 8 * np.log(2) - 16 / 3))
    say('       (qslash,qslash) 8ln2-6 = %.6f, (qslash,gmu) 8ln2-10/3 = %.6f, RI(\')-MOM 8ln2-14/3 = %.6f'
        % (8 * np.log(2) - 6, 8 * np.log(2) - 10 / 3, 8 * np.log(2) - 14 / 3))
    open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'k2c_output.txt'), 'w').write('\n'.join(OUT) + '\n')

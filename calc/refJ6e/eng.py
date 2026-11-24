# Referee J6e: own Dirac engine (no worker code).
# Tokens of a Dirac string:
#   ('B', M)     numeric 4x4 matrix of ONE 4-dim gamma (gammabar^mu at fixed mu, or pslash)
#   ('b', lab)   4-dim gamma with a summed (contracted) label
#   ('h', lab)   evanescent gamma-hat with a contracted label
#   ('5',)       gamma5
# BMHV: g5 anticommutes with B,b and commutes with h.  NDR: anticommutes with everything.
# Contracted labels: both occurrences "lowered" by the metric; summed with weight g_{mumu}
# (see notes in run scripts).  Hat contraction h^a ... h_a, h^a h_a = nh.
import itertools
import numpy as np
import sympy as sp

nh, Dsym = sp.symbols('nh D')

I2 = np.eye(2, dtype=complex)
sig = [np.array([[0, 1], [1, 0]], dtype=complex),
       np.array([[0, -1j], [1j, 0]], dtype=complex),
       np.array([[1, 0], [0, -1]], dtype=complex)]
Z2 = np.zeros((2, 2), dtype=complex)
G = [np.block([[I2, Z2], [Z2, -I2]])] + [np.block([[Z2, s], [-s, Z2]]) for s in sig]
G5 = 1j * G[0] @ G[1] @ G[2] @ G[3]
ETA = [1, -1, -1, -1]
ONE4 = np.eye(4, dtype=complex)
for m in range(4):
    for n in range(4):
        assert np.allclose(G[m] @ G[n] + G[n] @ G[m], 2 * ETA[m] * (m == n) * ONE4)
    assert np.allclose(G5 @ G[m] + G[m] @ G5, 0)
assert np.allclose(G5 @ G5, ONE4)


def slash4(p):
    """p = contravariant components; pslash = gamma^mu p_mu"""
    return sum(G[m] * ETA[m] * p[m] for m in range(4))


def is_gamma(t):
    return t[0] in ('B', 'b', 'h')


def normal(tokens, scheme):
    """-> (sign, bars, hats, s5): string = sign * bars * hats * g5^s5"""
    toks = list(tokens)
    sign = 1
    s5 = 0
    out = []
    # move every g5 to the right end
    for i, t in enumerate(toks):
        if t[0] == '5':
            n = 0
            for u in toks[i + 1:]:
                if u[0] in ('B', 'b') or (scheme == 'NDR' and u[0] == 'h'):
                    n += 1
            sign *= (-1) ** n
            s5 ^= 1
        else:
            out.append(t)
    # move hats to the right of bars (they anticommute)
    bars, hats = [], []
    for i, t in enumerate(out):
        if t[0] == 'h':
            n = sum(1 for u in out[i + 1:] if u[0] in ('B', 'b'))
            sign *= (-1) ** n
            hats.append(t)
        else:
            bars.append(t)
    return sign, bars, hats, s5


def reduce_hats(hats):
    """Reduce pairs of identical labels inside the list (Clifford, metric ghat, h^a h_a = nh).
    Returns list of (coef, remaining list)  (remaining labels appear once)."""
    hats = tuple(t[1] for t in hats)
    res = {}
    _red(hats, sp.Integer(1), res)
    return [(c, [('h', l) for l in k]) for k, c in res.items() if c != 0]


def _red(h, c, res):
    pos = {}
    first = None
    for j, l in enumerate(h):
        if l in pos:
            first = (pos[l], j)
            break
        pos[l] = j
    if first is None:
        res[h] = res.get(h, 0) + c
        return
    i, j = first
    L = h[i]
    if j == i + 1:
        _red(h[:i] + h[j + 1:], c * nh, res)
        return
    x = h[j - 1]
    # h_x h_L = - h_L h_x + 2 g^{xL}
    sw = h[:j - 1] + (L, x) + h[j + 1:]
    _red(sw, -c, res)
    rest = list(h[:j - 1] + h[j + 1:])
    # contraction g^{xL}: the other L (at i) becomes x
    rest[i] = x
    _red(tuple(rest), 2 * c, res)


def bar_matrix(bars, dots, pvec, extra_labels_sum=True):
    """Evaluate a product of bar tokens: sum over the bar labels (each appearing twice
    in bars+dots of THIS call) with weight eta_mu.  dots: labels contracted with p."""
    labs = []
    for t in bars:
        if t[0] == 'b' and t[1] not in labs:
            labs.append(t[1])
    for l in dots:
        if l not in labs:
            labs.append(l)
    tot = np.zeros((4, 4), dtype=complex)
    for vals in itertools.product(range(4), repeat=len(labs)):
        a = dict(zip(labs, vals))
        w = 1.0
        for l in labs:
            w *= ETA[a[l]]
        for l in dots:
            w *= pvec[a[l]]
        if w == 0:
            continue
        M = ONE4
        for t in bars:
            M = M @ (t[1] if t[0] == 'B' else G[a[t[1]]])
        tot = tot + w * M
    return tot


def matchings(items):
    if not items:
        yield []
        return
    a = items[0]
    for k in range(1, len(items)):
        b = items[k]
        rest = items[1:k] + items[k + 1:]
        for m in matchings(rest):
            yield [(a, b)] + m


def tensor_reduce(slots):
    """slots: dict id -> (kind, hatweight, barweight), kind in 'g' (gamma) or 'p' (dot with p).
    Yields (coef, assign) with assign: id -> ('b'|'h'|'p', label) ; coef excludes the
    (k^2)^r/[D(D+2)..] factor (returned separately by tensor_factor)."""
    ids = list(slots)
    for m in matchings(ids):
        opts = []
        for (a, b) in m:
            ka, kb = slots[a], slots[b]
            o = []
            lab = 'L%s_%s' % (a, b)
            # bar option
            wb = ka[2] * kb[2]
            if wb != 0:
                o.append((wb, {a: ('b', lab) if ka[0] == 'g' else ('p', lab),
                               b: ('b', lab) if kb[0] == 'g' else ('p', lab)}))
            if ka[0] == 'g' and kb[0] == 'g':
                wh = ka[1] * kb[1]
                if wh != 0:
                    o.append((wh, {a: ('h', lab), b: ('h', lab)}))
            opts.append(o)
        for combo in itertools.product(*opts):
            c = sp.Integer(1)
            asg = {}
            for w, d in combo:
                c *= w
                asg.update(d)
            yield c, asg


def tensor_factor(nslots):
    r = nslots // 2
    f = sp.Integer(1)
    for i in range(r):
        f *= (Dsym + 2 * i)
    return r, 1 / f


def tosym(z, tol=1e-9):
    re = sp.nsimplify(round(z.real * 2**12) / 2**12, rational=True)
    im = sp.nsimplify(round(z.imag * 2**12) / 2**12, rational=True)
    assert abs(complex(z) - complex(float(re), float(im))) < tol, z
    return re + sp.I * im

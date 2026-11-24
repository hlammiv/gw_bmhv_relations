"""Track J8b: FORM traces for the two-loop photon self-energy of theory B (gamma5-even part, 4D external photons).

Sequences around the fermion loop (trace order), external X1 = gamma^mu (momentum p in), X2 = gamma^nu (-p),
internal photon ends I = V(K), I' = V(-K):
    SE1 = (X1, X2, I, I'),  SE2 = (X1, I, I', X2),  CR = (X1, I, X2, I')
(each weight 1; K is integrated over all directions, so I <-> I' is K -> -K).  Propagator j follows vertex j and
carries q_j = l + sum_{i<=j} P_{v_i}.  Numerator of propagator j: -i qslash_j (4D) or DD (transverse; counted in a
if j lies on arc A = propagators between I and I', else in b).  Internal polarizations: 'EE' gamma^al ... gamma^al,
'cc' no 4D matrix (sum over c's in the transverse factor).  External indices contracted with delta_{mu nu} ('S')
or with p_mu p_nu ('L', Ward check).

Gaussian average over (l, k) is done here: q_j = mu_j p + (c11 + al_j c21) z1 + al_j c22 z2, z1, z2 independent
4D standard normals (<z^a z^b> = delta^{ab}); (c11, c21, c22) = Cholesky of (1/2) M^{-1}.  Output: polynomial in
mu1..mu4, c11, c21, c22, pp = p.p, bracketed in dA^a dB^b.
"""
import os
import re
import subprocess

HERE = os.path.dirname(os.path.abspath(__file__))
FORM = os.path.expanduser('~/opt/form/bin/form')
WORK = os.path.join(HERE, 'fw')
RES = os.path.join(HERE, 'traces')

SEQS = {'SE1': ('X1', 'X2', 'I', 'Ip'), 'SE2': ('X1', 'I', 'Ip', 'X2'), 'CR': ('X1', 'I', 'X2', 'Ip')}
MOM = {'X1': (0, 1), 'X2': (0, -1), 'I': (1, 0), 'Ip': (-1, 0)}       # (coefficient of k, of p)


def coeffs(seq):
    """alpha_j (k), beta_j (p) of q_j = l + alpha_j k + beta_j p, and arc labels."""
    al, be, acc = [], [], [0, 0]
    for v in seq:
        acc = [acc[0] + MOM[v][0], acc[1] + MOM[v][1]]
        al.append(acc[0]); be.append(acc[1])
    iI, iP = seq.index('I'), seq.index('Ip')
    arc = ['A' if iI <= j < iP else 'B' for j in range(4)]
    return al, be, arc


def frm(name, typ, proj):
    seq = SEQS[name]
    al, be, arc = coeffs(seq)
    fac = []
    for j, vtx in enumerate(seq):
        if vtx == 'X1':
            fac.append('g_(1,mu)' if proj == 'S' else 'g_(1,p)')
        elif vtx == 'X2':
            fac.append('g_(1,mu)' if proj == 'S' else 'g_(1,p)')
        else:
            fac.append('g_(1,al)' if typ == 'EE' else 'gi_(1)')
        qs = f'(mu{j + 1}*g_(1,p)+({"c11" if True else ""}+({al[j]})*c21)*g_(1,z1)+({al[j]})*c22*g_(1,z2))'
        fac.append(f'(-i_*{qs}+d{arc[j]}*gi_(1))')
    body = '*'.join(fac)
    HDR = open(os.path.join(HERE, '..', 'trackM4', 'form_hdr.txt')).read().strip()
    return f"""{HDR}
Vectors p,z1,z2;
Indices mu,al;
Symbols dA,dB,mu1,mu2,mu3,mu4,c11,c21,c22,pp;
Tensor t1,t2;
CFunction ff;
Local F = {body};
.sort
trace4,1;
.sort
totensor z1,t1;
id t1(?a) = ff(nargs_(?a))*t1(?a);
id ff(1)*t1(?a) = 0;
id ff(3)*t1(?a) = 0;
id ff(5)*t1(?a) = 0;
id ff(2)*t1(?a) = dd_(?a);
id ff(4)*t1(?a) = dd_(?a);
id ff(6)*t1(?a) = dd_(?a);
contract;
.sort
totensor z2,t2;
id t2(?a) = ff(nargs_(?a))*t2(?a);
id ff(1)*t2(?a) = 0;
id ff(3)*t2(?a) = 0;
id ff(5)*t2(?a) = 0;
id ff(2)*t2(?a) = dd_(?a);
id ff(4)*t2(?a) = dd_(?a);
id ff(6)*t2(?a) = dd_(?a);
contract;
id z1.z1 = 4;
id z2.z2 = 4;
id z1.z2 = 0;
id z1.p = 0;
id z2.p = 0;
id p.p = pp;
.sort
Format 255;
Bracket dA,dB;
Print +s;
.end
"""


def run(name, typ, proj):
    os.makedirs(WORK, exist_ok=True); os.makedirs(RES, exist_ok=True)
    tag = f'{name}_{typ}_{proj}'
    out = os.path.join(RES, tag + '.txt')
    if os.path.exists(out) and os.path.getsize(out) > 0:
        return out
    fn = os.path.join(WORK, tag + '.frm')
    open(fn, 'w').write(frm(name, typ, proj))
    r = subprocess.run([FORM, '-q', '-w1', fn], cwd=WORK, capture_output=True, text=True)
    if r.returncode != 0 or 'F =' not in r.stdout:
        raise RuntimeError(tag + '\n' + r.stdout[-3000:] + r.stderr[-2000:])
    open(out, 'w').write(r.stdout)
    return out


def parse(fn):
    """-> dict {(a, b): expression string (FORM syntax)}"""
    txt = open(fn).read()
    body = txt[txt.index('F =') + 3:]
    body = body[:body.rindex(';')]
    out, lines, i = {}, body.split('\n'), 0
    rest = []
    while i < len(lines):
        L = lines[i]
        mm = re.match(r'^\s*\+\s*([A-Za-z0-9^*]+)\s*\*\s*\($', L)
        if mm:
            terms = []
            i += 1
            while not re.match(r'^\s*\)\s*$', lines[i]):
                terms.append(lines[i].strip()); i += 1
            d = {'dA': 0, 'dB': 0}
            for f in mm.group(1).split('*'):
                b_, _, e = f.partition('^'); d[b_] = int(e) if e else 1
            out[(d['dA'], d['dB'])] = ' '.join(terms)
        elif L.strip():
            rest.append(L.strip())
        i += 1
    if rest:
        out[(0, 0)] = ' '.join(rest)
    return out


if __name__ == '__main__':
    for name in SEQS:
        for typ in ('EE', 'cc'):
            for proj in ('S', 'L'):
                fn = run(name, typ, proj)
                br = parse(fn)
                print(name, typ, proj, coeffs(SEQS[name]), {k: len(v) for k, v in br.items()})

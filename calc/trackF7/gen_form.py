"""Generate and run the FORM traces of the two-loop gamma5-odd fermion loop of theory B at fixed internal photon
momentum K = (k, kh).  Vertex sequence starts with the internal vertex I1 (injects K, E(kh)); positions 2..5 are a
permutation of (I2, e1, e2, e3).  Propagator i (after vertex i) has numerator  -i(lslash + s_i slash) + dX,
X = A for props 1..pos(I2)-1 (arc A), B otherwise; dX stands for the transverse DD (commutes with the 4D gammas).
External vertices are slashed polarization vectors ep1, ep2, ep3.  Types:
   EE: internal vertices g_(1,al) ... g_(1,al) (4D polarizations, Feynman gauge)
   cc: internal vertices are transverse c_a (no 4D gamma; the transverse sum is in the factor W^cc)
Gaussian l-average: l^a l^b -> h d_(a,b), h = 1/(2T) (dd_ for four l's); odd l counts vanish.
Terms with an odd number of dA or dB are discarded (W^{EE}_{11} = W^{cc}_{11} = 0 and parity, tf7_transverse).
Output: results/<type>_<seq>.txt, bracketed in dA, dB, h.
usage: python3 -I gen_form.py
"""
import itertools
import os
import subprocess

HERE = os.path.dirname(os.path.abspath(__file__))
FORM = os.path.expanduser('~/opt/form/bin/form')
HDR = open(os.path.join(HERE, '..', 'trackM4', 'form_hdr.txt')).read().strip()
WORK = os.path.join(HERE, 'form_work')
RES = os.path.join(HERE, 'results')
os.makedirs(WORK, exist_ok=True)
os.makedirs(RES, exist_ok=True)


def sequences():
    return [('I1',) + p for p in itertools.permutations(('I2', 'e1', 'e2', 'e3'))]


def seqname(seq):
    return ''.join({'I1': 'A', 'I2': 'B', 'e1': '1', 'e2': '2', 'e3': '3'}[v] for v in seq)


def frm(seq, typ):
    pos2 = seq.index('I2')
    factors = ['g5_(1)']
    for i, v in enumerate(seq):
        if v in ('I1', 'I2'):
            factors.append('g_(1,al)' if typ == 'EE' else 'gi_(1)')
        else:
            factors.append(f'g_(1,ep{v[1]})')
        X = 'dA' if i < pos2 else 'dB'
        factors.append(f'(-i_*(g_(1,l)+g_(1,s{i + 1}))+{X}*gi_(1))')
    body = '*'.join(factors)
    return f"""{HDR}
Vectors l,s1,s2,s3,s4,s5,ep1,ep2,ep3;
Indices al;
Symbols dA,dB,h;
Tensor tl;
CFunction ff;
Local F = {body};
if ( count(dA,1) == 1 ) discard;
if ( count(dA,1) == 3 ) discard;
if ( count(dB,1) == 1 ) discard;
if ( count(dB,1) == 3 ) discard;
.sort
trace4,1;
.sort
totensor l,tl;
id tl(?a) = ff(nargs_(?a))*tl(?a);
id ff(1)*tl(?a) = 0;
id ff(3)*tl(?a) = 0;
id ff(5)*tl(?a) = 0;
id ff(2)*tl(?a) = h*dd_(?a);
id ff(4)*tl(?a) = h^2*dd_(?a);
contract;
.sort
Format 255;
Bracket dA,dB,h;
Print +s;
.end
"""


def frm_triangle(seq):
    """one-loop odd triangle at khat_e = 0: only the zero mode survives (Lemma 3 of trackF_odd.tex), no DD terms."""
    factors = ['g5_(1)']
    for i, v in enumerate(seq):
        factors.append(f'g_(1,ep{v[1]})')
        factors.append(f'(-i_*(g_(1,l)+g_(1,s{i + 1})))')
    body = '*'.join(factors)
    return frm(('I1', 'I2', 'e1', 'e2', 'e3'), 'EE').split('Local F')[0] + f"""Local F = {body};
.sort
trace4,1;
.sort
totensor l,tl;
id tl(?a) = ff(nargs_(?a))*tl(?a);
id ff(1)*tl(?a) = 0;
id ff(3)*tl(?a) = 0;
id ff(2)*tl(?a) = h*dd_(?a);
contract;
.sort
Format 255;
Bracket dA,dB,h;
Print +s;
.end
"""


def run_one(seq, typ):
    name = f'{typ}_{seqname(seq)}'
    out = os.path.join(RES, name + '.txt')
    if os.path.exists(out) and os.path.getsize(out) > 0:
        return out
    fn = os.path.join(WORK, name + '.frm')
    open(fn, 'w').write(frm_triangle(seq) if typ == 'tri' else frm(seq, typ))
    r = subprocess.run([FORM, '-q', '-w1', fn], cwd=WORK, capture_output=True, text=True)
    if r.returncode != 0 or 'F =' not in r.stdout:
        raise RuntimeError(name + '\n' + r.stdout[-2000:] + r.stderr[-2000:])
    open(out, 'w').write(r.stdout)
    return out


if __name__ == '__main__':
    import sys
    seqs = sequences()
    todo = [(s, t) for t in ('EE', 'cc') for s in seqs]
    if len(sys.argv) > 1 and sys.argv[1] == 'one':
        todo = todo[:1]
    for s, t in todo:
        p = run_one(s, t)
        print(p, os.path.getsize(p))

# exact d-dim one-loop YM gluon self energy (gluon + ghost loop), graph convention up to normalization N and ghost sign s:
# Pi = N (1/2 G_gl + s G_gh).  Contractions with g_{mu nu} and k_mu k_nu, k=Q, l=p1, k-l=p2.
import subprocess, os, re
HERE = '/home/hlamm/Desktop/Ideas/contin_gw/calc/refL7'
def V3(a, b, c, k1, k2, k3):
    return '(d_(%s,%s)*(%s)+d_(%s,%s)*(%s)+d_(%s,%s)*(%s))' % (a, b, '%s(%s)-(%s(%s))' % (k1[0], c, k1[1] if len(k1) > 1 else '0', c) if False else '', b, c, '', c, a, '')
def comp(vec, i):  # vec: list of (coef, name)
    return '(' + '+'.join('%d*%s(%s)' % (c, n, i) for c, n in vec) + ')'
def v3(a, b, c, k1, k2, k3):
    diff = lambda x, y: [(cc, n) for cc, n in x] + [(-cc, n) for cc, n in y]
    return '(d_(%s,%s)*%s + d_(%s,%s)*%s + d_(%s,%s)*%s)' % (a, b, comp(diff(k1, k2), c), b, c, comp(diff(k2, k3), a), c, a, comp(diff(k3, k1), b))
K = [(1, 'Q')]; mK = [(-1, 'Q')]; Lp = [(1, 'p1')]; mL = [(-1, 'p1')]; P2 = [(1, 'p2')]; mP2 = [(-1, 'p2')]
gl = '1/2*%s*(d_(rho,rh2)-(1-xi)*p1(rho)*p1(rh2)/p1.p1)*(d_(sig,si2)-(1-xi)*p2(sig)*p2(si2)/p2.p2)*%s' % (v3('mu', 'rho', 'sig', K, mL, mP2), v3('nu', 'rh2', 'si2', mK, Lp, P2))
gh = 'p1(mu)*(-p2(nu))'
src = r'''#include- forcer.h
S xi, DD;
Dimension DD;
I mu, nu, rho, rh2, sig, si2;
L GLg = %s*d_(mu,nu)/p1.p1/p2.p2;
L GLk = %s*Q(mu)*Q(nu)/p1.p1/p2.p2;
L GHg = %s*d_(mu,nu)/p1.p1/p2.p2;
L GHk = %s*Q(mu)*Q(nu)/p1.p1/p2.p2;
.sort
id DD = 4-2*ep;
multiply vx(-Q,p1,p2)*vx(-p1,-p2,Q);
.sort
#call Forcer
B rat;
Format nospaces;
P +s;
.end
''' % (gl, gl, gh, gh)
fn = os.path.join(HERE, 'fw', 'ym.frm')
open(fn, 'w').write(open(HERE + '/../trackM4/form_hdr.txt').read() + src)
r = subprocess.run([os.path.expanduser('~/opt/form/bin/form'), '-p', os.path.expanduser('~/opt/src/forcer'), '-q', 'ym.frm'], cwd=HERE + '/fw', capture_output=True, text=True)
print(r.stdout[-3000:])

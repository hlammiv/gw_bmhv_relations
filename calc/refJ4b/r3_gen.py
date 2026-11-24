#!/usr/bin/env python3
"""refJ4b r3: generate r3_direct.frm -- DIRECT massless d-dim evaluation (FORM + Forcer) of the two-loop photon
defect diagrams V, Sa, Sb (khat^2 insertion, BMHV 4D numerators) and of the one-loop counterterm defects.
Barred products -> full minus hat; hat monomials -> HMR table (r2_hatmom.py, own derivation); Wick rotation
X.Y(Mink) = -X.Y(Eucl), 1/X^2 -> -1/X_E^2, measure d^dk/(i pi^{d/2}) -> d^dk_E/pi^{d/2}; Forcer at Q^2 = 1
(normalisation e^{eps gE} d^dk_E/pi^{d/2} per loop, checked in r3_norm.frm: bubble = 1/eps + 2 + ...).
Minkowski p^2 = -1, so N = -1/2 * integral / pp^2 = -1/2 * integral."""
import re
txt = open('r0_traces.out').read()
TR = {n: b.replace('\n', '').replace(' ', '') for n, b in re.findall(r'(\w+)=\s*([^;]+);', txt)}
hdr = open('../trackM4/form_hdr.txt').read()
L = [hdr.rstrip(), '#include- forcer.h',
     'S xi,kk,kl,kp,ll,lp,pp,Kh,Xh,Lh,mkk,mkl,mll,mkp,mlp,G11,G12,G22;', 'V kv,lv;',
     '#include- hatmom_ref.h']
# (name, numerator in 4D bars incl. khat^2 factor and gauge prefactor, kv, lv, props [(mom,power)], vx)
VX_V = 'vx(Q,p1,-p2)*vx(-Q,p4,-p3)*vx(p2,-p4,-p5)*vx(p3,p5,-p1)'
VX_Sa = 'vx(Q,p1,-p2)*vx(-Q,p2,-p6)*vx(p6,-p3,-p5)*vx(p3,p5,-p1)'
VX_Sb = 'vx(Q,p1,-p2)*vx(p2,-p3,-p5)*vx(p3,p5,-p6)*vx(-Q,p6,-p1)'
VX_1 = 'vx(Q,p1,-p2)*vx(-Q,p2,-p1)'
items = [
 ('VG',  'Kh*(%s)' % TR['Vg'],            'p3', [('p1',1),('p2',1),('p3',1),('p4',1),('p5',1)], VX_V),
 ('VX',  '-(1-xi)*Kh*(%s)' % TR['Vx'],    'p3', [('p1',1),('p2',1),('p3',1),('p4',1),('p5',2)], VX_V),
 ('SAG', 'Kh*(%s)' % TR['Sag'],           'p3', [('p1',1),('p6',1),('p2',1),('p3',1),('p5',1)], VX_Sa),
 ('SAX', '-(1-xi)*Kh*(%s)' % TR['Sax'],   'p3', [('p1',1),('p6',1),('p2',1),('p3',1),('p5',2)], VX_Sa),
 ('SBG', 'Kh*(%s)' % TR['Sbg'],           'p3-Q', [('p1',1),('p2',1),('p6',1),('p3',1),('p5',1)], VX_Sb),
 ('SBX', '-(1-xi)*Kh*(%s)' % TR['Sbx'],   'p3-Q', [('p1',1),('p2',1),('p6',1),('p3',1),('p5',2)], VX_Sb),
]
for name, num, lmom, props, vx in items:
    den = '*'.join('%s.%s^-%d' % (m, m, pw) for m, pw in props)
    sgn = sum(pw for _, pw in props)
    L.append('L %s = (-1/2)*(-1)^%d*(%s)*%s*%s*replace_(kv,p1,lv,%s)*KVLV;' % (name, sgn, num, den, vx, lmom))
# one-loop counterterm defects (bare, without c_s, c_f): Kh 4pp/(K KP) (c(-1 or -3) + Kh/KP + Kh/K)
L.append('L CTS = (-1/2)*Kh*4*pp*(-p1.p1^-1*p2.p2^-1 - Kh*p1.p1^-1*p2.p2^-2 - Kh*p1.p1^-2*p2.p2^-1)*%s*KVLV;' % VX_1)
L.append('L CTF = (-1/2)*Kh*4*pp*(-3*p1.p1^-1*p2.p2^-1 - Kh*p1.p1^-1*p2.p2^-2 - Kh*p1.p1^-2*p2.p2^-1)*%s*KVLV;' % VX_1)
# convention checks: one-loop N1 with and without the defect identity
L.append('L N1H = (-1/2)*Kh*4*pp*p1.p1^-1*p2.p2^-1*%s*KVLV;' % VX_1)
L.append('L N1T = (-1/2)*(4*(2*lp*(lp+pp)-pp*(ll+lp)))*p3.p3^-1*p4.p4^-1*vx(Q,p3,-p4)*vx(-Q,p4,-p3)*KVLV0*RTA;')
L += ['S KVLV,KVLV0;',
]
body = r'''
* 4D bars -> full - hat (Minkowski), pp = pbar^2 = p^2 = -1
id kk = mkk - Kh; id kl = mkl - Xh; id ll = mll - Lh; id kp = mkp; id lp = mlp; id pp = -1;
.sort
Multiply Kh*Xh*Lh;
id Kh^n1?*Xh^n2?*Lh^n3? = HMR(n1-1,n2-1,n3-1);
id G11 = mkk + mkp^2; id G12 = mkl + mkp*mlp; id G22 = mll + mlp^2;
* Wick rotation of the (full d-dim) Minkowski products
id mkk = -kv.kv; id mkl = -kv.lv; id mll = -lv.lv; id mkp = -kv.Q; id mlp = -lv.Q;
id KVLV = 1;
id KVLV0 = 1;
.sort
'''
# replace_ inside expressions must act after products exist: do it as an id on a marker instead
src = '\n'.join(L)
# implement the per-expression momentum routing with a function marker R(lmom) applied after Wick rotation
src = re.sub(r'\*replace_\(kv,p1,lv,([^)]*)\)', lambda m: '*RT%s' % ('A' if m.group(1) == 'p3' else 'B'), src)
src = src.replace("S KVLV,KVLV0;", "S KVLV,KVLV0,RTA,RTB;")
# declarations must precede expressions: move the S line up
src = src.replace("S xi,kk,", "S KVLV,KVLV0,RTA,RTB;\nS xi,kk,").replace("\nS KVLV,KVLV0,RTA,RTB;\n", "\n", 1) if False else src
lines = src.split('\n')
decl = [l for l in lines if l.startswith('S KVLV')]
lines = [l for l in lines if not l.startswith('S KVLV')]
idx = [i for i, l in enumerate(lines) if l.startswith('S xi')][0]
lines.insert(idx + 1, 'S KVLV,KVLV0,RTA,RTB;')
src = '\n'.join(lines) + body + r'''
if (match(RTA)); id kv = p1; id lv = p3; id RTA = 1; endif;
if (match(RTB)); id kv = p1; id lv = p3 - Q; id RTB = 1; endif;
id kv = p1;
.sort
#$bad = 0;
if (match(HMR(?a))||match(Kh)||match(Xh)||match(Lh)||match(mkk)||match(mkl)||match(mll)||match(mkp)||match(mlp)||match(G11)||match(G12)||match(G22)||match(kk)||match(kl)||match(ll)||match(kp)||match(lp)||match(pp)) $bad = 1;
.sort
#if `$bad' != 0
#message LEFTOVER
#terminate
#endif
#call Forcer(msbarexpand=2,keepzeta2)
B ep;
.sort
Format nospaces;
Format 250;
#write <r3_direct.res> "VG=(%E);", VG
#write <r3_direct.res> "VX=(%E);", VX
#write <r3_direct.res> "SAG=(%E);", SAG
#write <r3_direct.res> "SAX=(%E);", SAX
#write <r3_direct.res> "SBG=(%E);", SBG
#write <r3_direct.res> "SBX=(%E);", SBX
#write <r3_direct.res> "CTS=(%E);", CTS
#write <r3_direct.res> "CTF=(%E);", CTF
#write <r3_direct.res> "N1H=(%E);", N1H
#write <r3_direct.res> "N1T=(%E);", N1T
.end
'''
open('r3_direct.frm', 'w').write(src)
print('written r3_direct.frm')

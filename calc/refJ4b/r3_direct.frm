#-
#: WorkSpace 10M
#: MaxTermSize 300K
#: LargeSize 30M
#: SmallSize 5M
#: SmallExtension 10M
#: TermsInSmall 100K
#: SubLargeSize 5M
#: SubSmallSize 1M
#: SubSmallExtension 2M
#: SubTermsInSmall 10K
#: ScratchSize 10M
#: HideSize 10M
#: Threads 1
#include- forcer.h
S xi,kk,kl,kp,ll,lp,pp,Kh,Xh,Lh,mkk,mkl,mll,mkp,mlp,G11,G12,G22;
S KVLV,KVLV0,RTA,RTB;
V kv,lv;
#include- hatmom_ref.h
L VG = (-1/2)*(-1)^5*(Kh*(-8*lp*pp-16*lp^2+8*ll*pp))*p1.p1^-1*p2.p2^-1*p3.p3^-1*p4.p4^-1*p5.p5^-1*vx(Q,p1,-p2)*vx(-Q,p4,-p3)*vx(p2,-p4,-p5)*vx(p3,p5,-p1)*RTA*KVLV;
L VX = (-1/2)*(-1)^6*(-(1-xi)*Kh*(4*ll*lp*pp+4*ll^2*pp-8*kp*ll*pp-8*kp^2*ll-8*kl*ll*pp+8*kl*kp*pp+16*kl*kp*lp-4*kk*lp*pp-8*kk*lp^2+4*kk*ll*pp))*p1.p1^-1*p2.p2^-1*p3.p3^-1*p4.p4^-1*p5.p5^-2*vx(Q,p1,-p2)*vx(-Q,p4,-p3)*vx(p2,-p4,-p5)*vx(p3,p5,-p1)*RTA*KVLV;
L SAG = (-1/2)*(-1)^5*(Kh*(-8*kl*pp))*p1.p1^-1*p6.p6^-1*p2.p2^-1*p3.p3^-1*p5.p5^-1*vx(Q,p1,-p2)*vx(-Q,p2,-p6)*vx(p6,-p3,-p5)*vx(p3,p5,-p1)*RTA*KVLV;
L SAX = (-1/2)*(-1)^6*(-(1-xi)*Kh*(4*kl*ll*pp-8*kk*ll*pp+4*kk*kl*pp))*p1.p1^-1*p6.p6^-1*p2.p2^-1*p3.p3^-1*p5.p5^-2*vx(Q,p1,-p2)*vx(-Q,p2,-p6)*vx(p6,-p3,-p5)*vx(p3,p5,-p1)*RTA*KVLV;
L SBG = (-1/2)*(-1)^5*(Kh*(-8*pp^2-8*lp*pp-8*kp*pp-8*kl*pp))*p1.p1^-1*p2.p2^-1*p6.p6^-1*p3.p3^-1*p5.p5^-1*vx(Q,p1,-p2)*vx(p2,-p3,-p5)*vx(p3,p5,-p6)*vx(-Q,p6,-p1)*RTB*KVLV;
L SBX = (-1/2)*(-1)^6*(-(1-xi)*Kh*(8*lp^2*pp-4*ll*pp^2+4*ll*lp*pp-16*kp*lp*pp-12*kp*ll*pp+8*kp^2*pp+8*kl*pp^2+8*kl*lp*pp+4*kl*ll*pp+8*kl*kp*pp-4*kk*pp^2-12*kk*lp*pp-8*kk*ll*pp+4*kk*kp*pp+4*kk*kl*pp))*p1.p1^-1*p2.p2^-1*p6.p6^-1*p3.p3^-1*p5.p5^-2*vx(Q,p1,-p2)*vx(p2,-p3,-p5)*vx(p3,p5,-p6)*vx(-Q,p6,-p1)*RTB*KVLV;
L CTS = (-1/2)*Kh*4*pp*(-p1.p1^-1*p2.p2^-1 - Kh*p1.p1^-1*p2.p2^-2 - Kh*p1.p1^-2*p2.p2^-1)*vx(Q,p1,-p2)*vx(-Q,p2,-p1)*KVLV;
L CTF = (-1/2)*Kh*4*pp*(-3*p1.p1^-1*p2.p2^-1 - Kh*p1.p1^-1*p2.p2^-2 - Kh*p1.p1^-2*p2.p2^-1)*vx(Q,p1,-p2)*vx(-Q,p2,-p1)*KVLV;
L N1H = (-1/2)*Kh*4*pp*p1.p1^-1*p2.p2^-1*vx(Q,p1,-p2)*vx(-Q,p2,-p1)*KVLV;
L N1T = (-1/2)*(4*(2*lp*(lp+pp)-pp*(ll+lp)))*p3.p3^-1*p4.p4^-1*vx(Q,p3,-p4)*vx(-Q,p4,-p3)*KVLV0*RTA;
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

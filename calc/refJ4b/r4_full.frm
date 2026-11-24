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
* refJ4b r4: full two-loop p.Pi.p (no defect identity) + one-loop counterterm diagrams, BMHV, direct (Forcer).
* Checks the closed-loop defect identity at two loops end to end.  Same conventions as r3_direct.frm.
#include- forcer.h
S xi,kk,kl,kp,ll,lp,pp,Kh,Xh,Lh,mkk,mkl,mll,mkp,mlp,G11,G12,G22,cs,cf,RTA,RTB;
V k,l,p,q,kv,lv;
Index r=4,s=4;
#include- hatmom_ref.h
* traces (4D), photon D_rs = gbar_rs - (1-xi) qbar_r qbar_s / q^2
L FV  = (-1/2)*(-1)^5*(g_(1,k)+g_(1,p))*g_(1,p)*g_(1,k)*g_(1,s)*g_(1,l)*g_(1,p)*(g_(1,l)+g_(1,p))*g_(1,s)
        *p1.p1^-1*p2.p2^-1*p3.p3^-1*p4.p4^-1*p5.p5^-1*vx(Q,p1,-p2)*vx(-Q,p4,-p3)*vx(p2,-p4,-p5)*vx(p3,p5,-p1)*RTA
      + (-1/2)*(-1)^6*(-(1-xi))*(g_(1,k)+g_(1,p))*g_(1,p)*g_(1,k)*g_(1,q)*g_(1,l)*g_(1,p)*(g_(1,l)+g_(1,p))*g_(1,q)
        *p1.p1^-1*p2.p2^-1*p3.p3^-1*p4.p4^-1*p5.p5^-2*vx(Q,p1,-p2)*vx(-Q,p4,-p3)*vx(p2,-p4,-p5)*vx(p3,p5,-p1)*RTA;
L FSa = (-1/2)*(-1)^5*(g_(1,k)+g_(1,p))*g_(1,p)*g_(1,k)*g_(1,s)*g_(1,l)*g_(1,s)*g_(1,k)*g_(1,p)
        *p1.p1^-1*p6.p6^-1*p2.p2^-1*p3.p3^-1*p5.p5^-1*vx(Q,p1,-p2)*vx(-Q,p2,-p6)*vx(p6,-p3,-p5)*vx(p3,p5,-p1)*RTA
      + (-1/2)*(-1)^6*(-(1-xi))*(g_(1,k)+g_(1,p))*g_(1,p)*g_(1,k)*g_(1,q)*g_(1,l)*g_(1,q)*g_(1,k)*g_(1,p)
        *p1.p1^-1*p6.p6^-1*p2.p2^-1*p3.p3^-1*p5.p5^-2*vx(Q,p1,-p2)*vx(-Q,p2,-p6)*vx(p6,-p3,-p5)*vx(p3,p5,-p1)*RTA;
L FSb = (-1/2)*(-1)^5*(g_(1,k)+g_(1,p))*g_(1,s)*(g_(1,l)+g_(1,p))*g_(1,s)*(g_(1,k)+g_(1,p))*g_(1,p)*g_(1,k)*g_(1,p)
        *p1.p1^-1*p2.p2^-1*p6.p6^-1*p3.p3^-1*p5.p5^-1*vx(Q,p1,-p2)*vx(p2,-p3,-p5)*vx(p3,p5,-p6)*vx(-Q,p6,-p1)*RTB
      + (-1/2)*(-1)^6*(-(1-xi))*(g_(1,k)+g_(1,p))*g_(1,q)*(g_(1,l)+g_(1,p))*g_(1,q)*(g_(1,k)+g_(1,p))*g_(1,p)*g_(1,k)*g_(1,p)
        *p1.p1^-1*p2.p2^-1*p6.p6^-1*p3.p3^-1*p5.p5^-2*vx(Q,p1,-p2)*vx(p2,-p3,-p5)*vx(p3,p5,-p6)*vx(-Q,p6,-p1)*RTB;
* one-loop with counterterms: base tr[S(k+p) p S(k) p] times [2 cv - c kbar^2/k^2 - c (kbar+p)^2/(k+p)^2]
* singular: cv = c = cs ; finite: cv = 0, c = cf   (Euclidean signs: extra 1/k^2 -> -1/k_E^2)
L FCT = (-1/2)*(g_(1,k)+g_(1,p))*g_(1,p)*g_(1,k)*g_(1,p)*vx(Q,p1,-p2)*vx(-Q,p2,-p1)*
        ( (2*cs)*p1.p1^-1*p2.p2^-1
          - (cs+cf)*kk*(-1)*p1.p1^-2*p2.p2^-1 - (cs+cf)*(kk+2*kp+pp)*(-1)*p1.p1^-1*p2.p2^-2 );
trace4,1;
id q = k - l;
.sort
id k.k = kk; id k.l = kl; id k.p = kp; id l.l = ll; id l.p = lp; id p.p = pp;
id kk = mkk - Kh; id kl = mkl - Xh; id ll = mll - Lh; id kp = mkp; id lp = mlp; id pp = -1;
.sort
Multiply Kh*Xh*Lh;
id Kh^n1?*Xh^n2?*Lh^n3? = HMR(n1-1,n2-1,n3-1);
id G11 = mkk + mkp^2; id G12 = mkl + mkp*mlp; id G22 = mll + mlp^2;
id mkk = -kv.kv; id mkl = -kv.lv; id mll = -lv.lv; id mkp = -kv.Q; id mlp = -lv.Q;
.sort
if (match(RTA)); id lv = p3; id RTA = 1; endif;
if (match(RTB)); id lv = p3 - Q; id RTB = 1; endif;
id kv = p1;
.sort
#call Forcer(msbarexpand=2,keepzeta2)
B ep,cs,cf;
.sort
Format nospaces;
Format 250;
#write <r4_full.res> "FV=(%E);", FV
#write <r4_full.res> "FSa=(%E);", FSa
#write <r4_full.res> "FSb=(%E);", FSb
#write <r4_full.res> "FCT=(%E);", FCT
.end

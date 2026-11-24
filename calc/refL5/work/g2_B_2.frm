#-
#include- forcer.h
S xi,epi,dd,hh11,hh12,hh22,M11,M12,M22,M1p,M2p,Mpp,F11,F12,F22,F1p,F2p,G11,G12,G22,h11,h12,h22;
#include- hatmom.h
S den1,...,den5;
V k1,k2,p;

I mu=4,jx12=4,jx13=4,jx14=4,jx15=4,jx16=4,jx17=4,jx18=4;
L XPg = (+(-1)*(1/2)*i_*i_*i_*g_(2,mu)*i_*((1)*g_(2,k1)+(-1)*g_(2,p))*i_*g_(2,jx13)*i_*((1)*g_(2,k2)+(-1)*g_(2,p))*i_*g_(2,jx12)*i_*((1)*g_(2,k2))*i_*g_(2,jx14)*i_*((1)*g_(2,k1))*(-i_)*d_(jx13,jx14)*den1^1*den2^1*den3^1*den4^1*den5^1*(-1)^5
+(-1)*(1/2)*i_*i_*i_*g_(2,mu)*i_*((1)*g_(2,k1)+(-1)*g_(2,p))*i_*g_(2,jx13)*i_*((1)*g_(2,k2)+(-1)*g_(2,p))*i_*g_(2,jx12)*i_*((1)*g_(2,k2))*i_*g_(2,jx14)*i_*((1)*g_(2,k1))*(-i_)*(-(1-xi))*((1)*k1(jx13)+(-1)*k2(jx13))*((1)*k1(jx14)+(-1)*k2(jx14))*den1^1*den2^1*den3^1*den4^1*den5^2*(-1)^6
+(-1)*(1/2)*i_*i_*i_*g_(2,mu)*i_*((1)*g_(2,k1)+(-1)*g_(2,p))*i_*g_(2,jx15)*i_*((1)*g_(2,k2)+(-1)*g_(2,p))*i_*g_(2,jx16)*i_*((1)*g_(2,k1)+(-1)*g_(2,p))*i_*g_(2,jx12)*i_*((1)*g_(2,k1))*(-i_)*d_(jx15,jx16)*den1^1*den2^2*den4^1*den5^1*(-1)^5
+(-1)*(1/2)*i_*i_*i_*g_(2,mu)*i_*((1)*g_(2,k1)+(-1)*g_(2,p))*i_*g_(2,jx15)*i_*((1)*g_(2,k2)+(-1)*g_(2,p))*i_*g_(2,jx16)*i_*((1)*g_(2,k1)+(-1)*g_(2,p))*i_*g_(2,jx12)*i_*((1)*g_(2,k1))*(-i_)*(-(1-xi))*((1)*k1(jx15)+(-1)*k2(jx15))*((1)*k1(jx16)+(-1)*k2(jx16))*den1^1*den2^2*den4^1*den5^2*(-1)^6
+(-1)*(1/2)*i_*i_*i_*g_(2,mu)*i_*((1)*g_(2,k1)+(-1)*g_(2,p))*i_*g_(2,jx12)*i_*((1)*g_(2,k1))*i_*g_(2,jx17)*i_*((1)*g_(2,k2))*i_*g_(2,jx18)*i_*((1)*g_(2,k1))*(-i_)*d_(jx17,jx18)*den1^2*den2^1*den3^1*den5^1*(-1)^5
+(-1)*(1/2)*i_*i_*i_*g_(2,mu)*i_*((1)*g_(2,k1)+(-1)*g_(2,p))*i_*g_(2,jx12)*i_*((1)*g_(2,k1))*i_*g_(2,jx17)*i_*((1)*g_(2,k2))*i_*g_(2,jx18)*i_*((1)*g_(2,k1))*(-i_)*(-(1-xi))*((1)*k1(jx17)+(-1)*k2(jx17))*((1)*k1(jx18)+(-1)*k2(jx18))*den1^2*den2^1*den3^1*den5^2*(-1)^6)*d_(mu,jx12);
L XPk = (+(-1)*(1/2)*i_*i_*i_*g_(2,mu)*i_*((1)*g_(2,k1)+(-1)*g_(2,p))*i_*g_(2,jx13)*i_*((1)*g_(2,k2)+(-1)*g_(2,p))*i_*g_(2,jx12)*i_*((1)*g_(2,k2))*i_*g_(2,jx14)*i_*((1)*g_(2,k1))*(-i_)*d_(jx13,jx14)*den1^1*den2^1*den3^1*den4^1*den5^1*(-1)^5
+(-1)*(1/2)*i_*i_*i_*g_(2,mu)*i_*((1)*g_(2,k1)+(-1)*g_(2,p))*i_*g_(2,jx13)*i_*((1)*g_(2,k2)+(-1)*g_(2,p))*i_*g_(2,jx12)*i_*((1)*g_(2,k2))*i_*g_(2,jx14)*i_*((1)*g_(2,k1))*(-i_)*(-(1-xi))*((1)*k1(jx13)+(-1)*k2(jx13))*((1)*k1(jx14)+(-1)*k2(jx14))*den1^1*den2^1*den3^1*den4^1*den5^2*(-1)^6
+(-1)*(1/2)*i_*i_*i_*g_(2,mu)*i_*((1)*g_(2,k1)+(-1)*g_(2,p))*i_*g_(2,jx15)*i_*((1)*g_(2,k2)+(-1)*g_(2,p))*i_*g_(2,jx16)*i_*((1)*g_(2,k1)+(-1)*g_(2,p))*i_*g_(2,jx12)*i_*((1)*g_(2,k1))*(-i_)*d_(jx15,jx16)*den1^1*den2^2*den4^1*den5^1*(-1)^5
+(-1)*(1/2)*i_*i_*i_*g_(2,mu)*i_*((1)*g_(2,k1)+(-1)*g_(2,p))*i_*g_(2,jx15)*i_*((1)*g_(2,k2)+(-1)*g_(2,p))*i_*g_(2,jx16)*i_*((1)*g_(2,k1)+(-1)*g_(2,p))*i_*g_(2,jx12)*i_*((1)*g_(2,k1))*(-i_)*(-(1-xi))*((1)*k1(jx15)+(-1)*k2(jx15))*((1)*k1(jx16)+(-1)*k2(jx16))*den1^1*den2^2*den4^1*den5^2*(-1)^6
+(-1)*(1/2)*i_*i_*i_*g_(2,mu)*i_*((1)*g_(2,k1)+(-1)*g_(2,p))*i_*g_(2,jx12)*i_*((1)*g_(2,k1))*i_*g_(2,jx17)*i_*((1)*g_(2,k2))*i_*g_(2,jx18)*i_*((1)*g_(2,k1))*(-i_)*d_(jx17,jx18)*den1^2*den2^1*den3^1*den5^1*(-1)^5
+(-1)*(1/2)*i_*i_*i_*g_(2,mu)*i_*((1)*g_(2,k1)+(-1)*g_(2,p))*i_*g_(2,jx12)*i_*((1)*g_(2,k1))*i_*g_(2,jx17)*i_*((1)*g_(2,k2))*i_*g_(2,jx18)*i_*((1)*g_(2,k1))*(-i_)*(-(1-xi))*((1)*k1(jx17)+(-1)*k2(jx17))*((1)*k1(jx18)+(-1)*k2(jx18))*den1^2*den2^1*den3^1*den5^2*(-1)^6)*p(mu)*p(jx12);
trace4,1;
trace4,2;
.sort
id k1.k1 = M11; id k1.k2 = M12; id k2.k2 = M22; id k1.p = M1p; id k2.p = M2p; id p.p = Mpp;
* Minkowski -> Euclidean (barred dots and hat products), barred = full - hat; hat average
id M11 = -(F11-h11); id M12 = -(F12-h12); id M22 = -(F22-h22); id M1p = -F1p; id M2p = -F2p; id Mpp = -1;
id hh11 = -h11; id hh12 = -h12; id hh22 = -h22;
id dd = 4-2*ep;
.sort
Multiply h11*h12*h22;
id h11^n1?*h12^n2?*h22^n3? = HM(n1-1,n2-1,n3-1);
id G11 = F11 - F1p^2; id G12 = F12 - F1p*F2p; id G22 = F22 - F2p^2;
.sort
id F11 = p1.p1; id F12 = p1.p3; id F22 = p3.p3; id F1p = p1.Q; id F2p = p3.Q;
id den1^n? = p1.p1^-n; id den2^n? = p2.p2^-n; id den3^n? = p3.p3^-n; id den4^n? = p4.p4^-n; id den5^n? = p5.p5^-n;
Multiply vx(Q,-p1,-p2)*vx(p1,-p3,-p5)*vx(p2,p5,-p4)*vx(p3,p4,-Q);
.sort
#$bad = 0;
if (match(HM(?a))||match(k1.k1)||match(k1.k2)||match(k2.k2)||match(k1.p)||match(k2.p)||match(h11)||match(h12)||match(h22)||match(hh11)||match(hh12)||match(hh22)||match(M11)||match(G11)||match(F11)||match(F12)) $bad = 1;
.sort
#if `$bad' != 0
#message LEFTOVER
#terminate
#endif
#call Forcer(msbarexpand=4,keepzeta2)
B ep;
.sort
Format nospaces;
Format 250;
#write <g2_B_2.res> "XPg=%E;", XPg
#write <g2_B_2.res> "XPk=%E;", XPk
.end
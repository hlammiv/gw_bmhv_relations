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
V kb1,kb2,PV,EE,FF;
S lam,a,b,s,s2,E1,E2,F1,F2,s11,s12,s22,S11,S12,S22,L11,L12,L22,U11,U12,U22,DR,DENS;
S DL1,DL2,DL3,DL4,DL5;
I mu1=4,mu3=4,al=4;
PolyRatFun rat;
CTable,sparse,SM(3);
Fill SM(0,0,0) = 1;
Fill SM(0,0,1) = rat(-1,ep - 1)*S11^0*S12^0*S22^1;
Fill SM(0,1,0) = rat(-1,ep - 1)*S11^0*S12^1*S22^0;
Fill SM(1,0,0) = rat(-1,ep - 1)*S11^1*S12^0*S22^0;
Fill SM(0,0,2) = rat(2,ep^2 - 3*ep + 2)*S11^0*S12^0*S22^2;
Fill SM(0,1,1) = rat(2,ep^2 - 3*ep + 2)*S11^0*S12^1*S22^1;
Fill SM(0,2,0) = rat(ep,2*ep^3 - 7*ep^2 + 7*ep - 2)*S11^1*S12^0*S22^1+rat(3*ep - 2,2*ep^3 - 7*ep^2 + 7*ep - 2)*S11^0*S12^2*S22^0;
Fill SM(1,0,1) = rat(2,2*ep^2 - 5*ep + 2)*S11^1*S12^0*S22^1+rat(2*ep,2*ep^3 - 7*ep^2 + 7*ep - 2)*S11^0*S12^2*S22^0;
Fill SM(1,1,0) = rat(2,ep^2 - 3*ep + 2)*S11^1*S12^1*S22^0;
Fill SM(2,0,0) = rat(2,ep^2 - 3*ep + 2)*S11^2*S12^0*S22^0;
Fill SM(0,0,3) = rat(-6,ep^3 - 6*ep^2 + 11*ep - 6)*S11^0*S12^0*S22^3;
Fill SM(0,1,2) = rat(-6,ep^3 - 6*ep^2 + 11*ep - 6)*S11^0*S12^1*S22^2;
Fill SM(0,2,1) = rat(-2*ep,2*ep^4 - 13*ep^3 + 28*ep^2 - 23*ep + 6)*S11^1*S12^0*S22^2+rat(6 - 10*ep,2*ep^4 - 13*ep^3 + 28*ep^2 - 23*ep + 6)*S11^0*S12^2*S22^1;
Fill SM(0,3,0) = rat(-6*ep,2*ep^4 - 13*ep^3 + 28*ep^2 - 23*ep + 6)*S11^1*S12^1*S22^1+rat(-6,2*ep^3 - 11*ep^2 + 17*ep - 6)*S11^0*S12^3*S22^0;
Fill SM(1,0,2) = rat(6 - 4*ep,2*ep^4 - 13*ep^3 + 28*ep^2 - 23*ep + 6)*S11^1*S12^0*S22^2+rat(-8*ep,2*ep^4 - 13*ep^3 + 28*ep^2 - 23*ep + 6)*S11^0*S12^2*S22^1;
Fill SM(1,1,1) = rat(6 - 8*ep,2*ep^4 - 13*ep^3 + 28*ep^2 - 23*ep + 6)*S11^1*S12^1*S22^1+rat(-4*ep,2*ep^4 - 13*ep^3 + 28*ep^2 - 23*ep + 6)*S11^0*S12^3*S22^0;
Fill SM(1,2,0) = rat(-2*ep,2*ep^4 - 13*ep^3 + 28*ep^2 - 23*ep + 6)*S11^2*S12^0*S22^1+rat(6 - 10*ep,2*ep^4 - 13*ep^3 + 28*ep^2 - 23*ep + 6)*S11^1*S12^2*S22^0;
Fill SM(2,0,1) = rat(6 - 4*ep,2*ep^4 - 13*ep^3 + 28*ep^2 - 23*ep + 6)*S11^2*S12^0*S22^1+rat(-8*ep,2*ep^4 - 13*ep^3 + 28*ep^2 - 23*ep + 6)*S11^1*S12^2*S22^0;
Fill SM(2,1,0) = rat(-6,ep^3 - 6*ep^2 + 11*ep - 6)*S11^2*S12^1*S22^0;
Fill SM(3,0,0) = rat(-6,ep^3 - 6*ep^2 + 11*ep - 6)*S11^3*S12^0*S22^0;
CTable,sparse,FA(2);
Fill FA(0,0) = rat(1,1)*(1*U11^0*U22^0*U12^0);
Fill FA(0,1) = 0;
Fill FA(0,2) = rat(-1,2*ep - 3)*(1*U11^0*U22^1*U12^0);
Fill FA(0,3) = 0;
Fill FA(0,4) = rat(1,4*ep^2 - 16*ep + 15)*(3*U11^0*U22^2*U12^0);
Fill FA(0,5) = 0;
Fill FA(0,6) = rat(-1,8*ep^3 - 60*ep^2 + 142*ep - 105)*(15*U11^0*U22^3*U12^0);
Fill FA(0,7) = 0;
Fill FA(0,8) = rat(1,16*ep^4 - 192*ep^3 + 824*ep^2 - 1488*ep + 945)*(105*U11^0*U22^4*U12^0);
Fill FA(0,9) = 0;
Fill FA(0,10) = rat(-1,32*ep^5 - 560*ep^4 + 3760*ep^3 - 12040*ep^2 + 18258*ep - 10395)*(945*U11^0*U22^5*U12^0);
Fill FA(0,11) = 0;
Fill FA(1,0) = 0;
Fill FA(1,1) = rat(-1,2*ep - 3)*(1*U11^0*U22^0*U12^1);
Fill FA(1,2) = 0;
Fill FA(1,3) = rat(1,4*ep^2 - 16*ep + 15)*(3*U11^0*U22^1*U12^1);
Fill FA(1,4) = 0;
Fill FA(1,5) = rat(-1,8*ep^3 - 60*ep^2 + 142*ep - 105)*(15*U11^0*U22^2*U12^1);
Fill FA(1,6) = 0;
Fill FA(1,7) = rat(1,16*ep^4 - 192*ep^3 + 824*ep^2 - 1488*ep + 945)*(105*U11^0*U22^3*U12^1);
Fill FA(1,8) = 0;
Fill FA(1,9) = rat(-1,32*ep^5 - 560*ep^4 + 3760*ep^3 - 12040*ep^2 + 18258*ep - 10395)*(945*U11^0*U22^4*U12^1);
Fill FA(1,10) = 0;
Fill FA(2,0) = rat(-1,2*ep - 3)*(1*U11^1*U22^0*U12^0);
Fill FA(2,1) = 0;
Fill FA(2,2) = rat(1,4*ep^2 - 16*ep + 15)*(1*U11^1*U22^1*U12^0+2*U11^0*U22^0*U12^2);
Fill FA(2,3) = 0;
Fill FA(2,4) = rat(-1,8*ep^3 - 60*ep^2 + 142*ep - 105)*(3*U11^1*U22^2*U12^0+12*U11^0*U22^1*U12^2);
Fill FA(2,5) = 0;
Fill FA(2,6) = rat(1,16*ep^4 - 192*ep^3 + 824*ep^2 - 1488*ep + 945)*(15*U11^1*U22^3*U12^0+90*U11^0*U22^2*U12^2);
Fill FA(2,7) = 0;
Fill FA(2,8) = rat(-1,32*ep^5 - 560*ep^4 + 3760*ep^3 - 12040*ep^2 + 18258*ep - 10395)*(105*U11^1*U22^4*U12^0+840*U11^0*U22^3*U12^2);
Fill FA(2,9) = 0;
Fill FA(3,0) = 0;
Fill FA(3,1) = rat(1,4*ep^2 - 16*ep + 15)*(3*U11^1*U22^0*U12^1);
Fill FA(3,2) = 0;
Fill FA(3,3) = rat(-1,8*ep^3 - 60*ep^2 + 142*ep - 105)*(9*U11^1*U22^1*U12^1+6*U11^0*U22^0*U12^3);
Fill FA(3,4) = 0;
Fill FA(3,5) = rat(1,16*ep^4 - 192*ep^3 + 824*ep^2 - 1488*ep + 945)*(45*U11^1*U22^2*U12^1+60*U11^0*U22^1*U12^3);
Fill FA(3,6) = 0;
Fill FA(3,7) = rat(-1,32*ep^5 - 560*ep^4 + 3760*ep^3 - 12040*ep^2 + 18258*ep - 10395)*(315*U11^1*U22^3*U12^1+630*U11^0*U22^2*U12^3);
Fill FA(3,8) = 0;
Fill FA(4,0) = rat(1,4*ep^2 - 16*ep + 15)*(3*U11^2*U22^0*U12^0);
Fill FA(4,1) = 0;
Fill FA(4,2) = rat(-1,8*ep^3 - 60*ep^2 + 142*ep - 105)*(3*U11^2*U22^1*U12^0+12*U11^1*U22^0*U12^2);
Fill FA(4,3) = 0;
Fill FA(4,4) = rat(1,16*ep^4 - 192*ep^3 + 824*ep^2 - 1488*ep + 945)*(9*U11^2*U22^2*U12^0+72*U11^1*U22^1*U12^2+24*U11^0*U22^0*U12^4);
Fill FA(4,5) = 0;
Fill FA(4,6) = rat(-1,32*ep^5 - 560*ep^4 + 3760*ep^3 - 12040*ep^2 + 18258*ep - 10395)*(45*U11^2*U22^3*U12^0+540*U11^1*U22^2*U12^2+360*U11^0*U22^1*U12^4);
Fill FA(4,7) = 0;
Fill FA(5,0) = 0;
Fill FA(5,1) = rat(-1,8*ep^3 - 60*ep^2 + 142*ep - 105)*(15*U11^2*U22^0*U12^1);
Fill FA(5,2) = 0;
Fill FA(5,3) = rat(1,16*ep^4 - 192*ep^3 + 824*ep^2 - 1488*ep + 945)*(45*U11^2*U22^1*U12^1+60*U11^1*U22^0*U12^3);
Fill FA(5,4) = 0;
Fill FA(5,5) = rat(-1,32*ep^5 - 560*ep^4 + 3760*ep^3 - 12040*ep^2 + 18258*ep - 10395)*(225*U11^2*U22^2*U12^1+600*U11^1*U22^1*U12^3+120*U11^0*U22^0*U12^5);
Fill FA(5,6) = 0;
Fill FA(6,0) = rat(-1,8*ep^3 - 60*ep^2 + 142*ep - 105)*(15*U11^3*U22^0*U12^0);
Fill FA(6,1) = 0;
Fill FA(6,2) = rat(1,16*ep^4 - 192*ep^3 + 824*ep^2 - 1488*ep + 945)*(15*U11^3*U22^1*U12^0+90*U11^2*U22^0*U12^2);
Fill FA(6,3) = 0;
Fill FA(6,4) = rat(-1,32*ep^5 - 560*ep^4 + 3760*ep^3 - 12040*ep^2 + 18258*ep - 10395)*(45*U11^3*U22^2*U12^0+540*U11^2*U22^1*U12^2+360*U11^1*U22^0*U12^4);
Fill FA(6,5) = 0;
Fill FA(7,0) = 0;
Fill FA(7,1) = rat(1,16*ep^4 - 192*ep^3 + 824*ep^2 - 1488*ep + 945)*(105*U11^3*U22^0*U12^1);
Fill FA(7,2) = 0;
Fill FA(7,3) = rat(-1,32*ep^5 - 560*ep^4 + 3760*ep^3 - 12040*ep^2 + 18258*ep - 10395)*(315*U11^3*U22^1*U12^1+630*U11^2*U22^0*U12^3);
Fill FA(7,4) = 0;
Fill FA(8,0) = rat(1,16*ep^4 - 192*ep^3 + 824*ep^2 - 1488*ep + 945)*(105*U11^4*U22^0*U12^0);
Fill FA(8,1) = 0;
Fill FA(8,2) = rat(-1,32*ep^5 - 560*ep^4 + 3760*ep^3 - 12040*ep^2 + 18258*ep - 10395)*(105*U11^4*U22^1*U12^0+840*U11^3*U22^0*U12^2);
Fill FA(8,3) = 0;
Fill FA(9,0) = 0;
Fill FA(9,1) = rat(-1,32*ep^5 - 560*ep^4 + 3760*ep^3 - 12040*ep^2 + 18258*ep - 10395)*(945*U11^4*U22^0*U12^1);
Fill FA(9,2) = 0;
Fill FA(10,0) = rat(-1,32*ep^5 - 560*ep^4 + 3760*ep^3 - 12040*ep^2 + 18258*ep - 10395)*(945*U11^5*U22^0*U12^0);
Fill FA(10,1) = 0;
Fill FA(11,0) = 0;
L P = (1/2)*g_(1,mu1)*((-1)*g_(1,PV))*g_(1,mu3)*((1)*g_(1,kb1)+(1)*(s*g_(1,EE)))*((1)*g_(1,kb2))*((1)*g_(1,kb1)+(1)*(s*g_(1,EE))+(-1)*g_(1,kb2))*((1)*g_(1,kb2))*((1)*g_(1,kb1)+(1)*(s*g_(1,EE)))*(s*g_(1,EE))*((1)*g_(1,kb1))*g5_(1)*e_(mu1,mu3,EE,FF)*b*DENS;
trace4,1;
contract;
.sort
id PV = (a*EE-b*FF)/s;
.sort
id kb1.kb1 = E1*E1+F1*F1+s11;
id kb1.kb2 = E1*E2+F1*F2+s12;
id kb1.EE = E1;
id kb1.FF = F1;
id kb2.kb2 = E2*E2+F2*F2+s22;
id kb2.EE = E2;
id kb2.FF = F2;
id EE.EE = 1;
id FF.FF = 1;
id EE.FF = 0;
.sort
multiply s11*s12*s22;
id s11^n1?*s12^n2?*s22^n3? = SM(n1-1,n2-1,n3-1);
.sort
id S11 = L11-E1^2-F1^2;
id S12 = L12-E1*E2-F1*F2;
id S22 = L22-E2^2-F2^2;
.sort
multiply F1*F2;
id F1^n1?*F2^n2? = FA(n1-1,n2-1);
id U11 = L11-E1^2;
id U12 = L12-E1*E2;
id U22 = L22-E2^2;
.sort
id DENS = (1)*DL2*DL3*DL4*DL5*DR*DR;
.sort
id L11 = lam^2*((1)*p1.p1+(-1)*p1.Q+(-1)*Q.p1+(1)*Q.Q);
id L12 = lam^2*((1)*p1.p5+(-1)*Q.p5);
id L22 = lam^2*p5.p5;
id E1 = lam*((1)*p1.Q+(-1)*Q.Q);
id E2 = lam*p5.Q;
id DR^2 = lam^-4/p5.p5^2;
id DR = lam^-2/p5.p5;
id DL2 = lam^-2/p1.p1;
id DL3 = lam^-2/p2.p2;
id DL4 = lam^-2/p3.p3;
id DL5 = lam^-2/p4.p4;
multiply vx(p2,-p1,p5)*vx(p3,-p2,-p5)*vx(p4,-p3,Q)*vx(p1,-p4,-Q);
.sort
PolyRatFun;
#call Forcer(msbarexpand=3,keepzeta2)
B ep,lam,a,b,s,s2;
.sort
#write <D_E1E3PaPbE2_S2.res> "P = (%E);", P
.end
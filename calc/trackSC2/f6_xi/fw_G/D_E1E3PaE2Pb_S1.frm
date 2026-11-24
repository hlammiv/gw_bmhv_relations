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
CF rat;
S ep,n1,n2,n3;
V kb,lb,N,Q;
S a,b,s2,Xl,Yl,Xk,Yk,sll,slk,skk,S11,S12,S22,Lll,Llk,Lkk,Ulk,U11,U12,U22,RU2,RW2,Kq,WQ,WN;
S DH1,DH2,DS1,DS2,DENS;
CF GH,GS;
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
CTable,sparse,UA(2);
Fill UA(0,0) = rat(1,1)*RU2^0*(1*U11^0*U22^0*U12^0);
Fill UA(0,1) = 0;
Fill UA(0,2) = rat(-1,2*ep - 3)*RU2^1*(1*U11^0*U22^1*U12^0);
Fill UA(0,3) = 0;
Fill UA(0,4) = rat(1,4*ep^2 - 16*ep + 15)*RU2^2*(3*U11^0*U22^2*U12^0);
Fill UA(0,5) = 0;
Fill UA(0,6) = rat(-1,8*ep^3 - 60*ep^2 + 142*ep - 105)*RU2^3*(15*U11^0*U22^3*U12^0);
Fill UA(0,7) = 0;
Fill UA(0,8) = rat(1,16*ep^4 - 192*ep^3 + 824*ep^2 - 1488*ep + 945)*RU2^4*(105*U11^0*U22^4*U12^0);
Fill UA(0,9) = 0;
Fill UA(0,10) = rat(-1,32*ep^5 - 560*ep^4 + 3760*ep^3 - 12040*ep^2 + 18258*ep - 10395)*RU2^5*(945*U11^0*U22^5*U12^0);
Fill UA(1,0) = 0;
Fill UA(1,1) = rat(-1,2*ep - 3)*RU2^1*(1*U11^0*U22^0*U12^1);
Fill UA(1,2) = 0;
Fill UA(1,3) = rat(1,4*ep^2 - 16*ep + 15)*RU2^2*(3*U11^0*U22^1*U12^1);
Fill UA(1,4) = 0;
Fill UA(1,5) = rat(-1,8*ep^3 - 60*ep^2 + 142*ep - 105)*RU2^3*(15*U11^0*U22^2*U12^1);
Fill UA(1,6) = 0;
Fill UA(1,7) = rat(1,16*ep^4 - 192*ep^3 + 824*ep^2 - 1488*ep + 945)*RU2^4*(105*U11^0*U22^3*U12^1);
Fill UA(1,8) = 0;
Fill UA(1,9) = rat(-1,32*ep^5 - 560*ep^4 + 3760*ep^3 - 12040*ep^2 + 18258*ep - 10395)*RU2^5*(945*U11^0*U22^4*U12^1);
Fill UA(2,0) = rat(-1,2*ep - 3)*RU2^1*(1*U11^1*U22^0*U12^0);
Fill UA(2,1) = 0;
Fill UA(2,2) = rat(1,4*ep^2 - 16*ep + 15)*RU2^2*(1*U11^1*U22^1*U12^0+2*U11^0*U22^0*U12^2);
Fill UA(2,3) = 0;
Fill UA(2,4) = rat(-1,8*ep^3 - 60*ep^2 + 142*ep - 105)*RU2^3*(3*U11^1*U22^2*U12^0+12*U11^0*U22^1*U12^2);
Fill UA(2,5) = 0;
Fill UA(2,6) = rat(1,16*ep^4 - 192*ep^3 + 824*ep^2 - 1488*ep + 945)*RU2^4*(15*U11^1*U22^3*U12^0+90*U11^0*U22^2*U12^2);
Fill UA(2,7) = 0;
Fill UA(2,8) = rat(-1,32*ep^5 - 560*ep^4 + 3760*ep^3 - 12040*ep^2 + 18258*ep - 10395)*RU2^5*(105*U11^1*U22^4*U12^0+840*U11^0*U22^3*U12^2);
Fill UA(3,0) = 0;
Fill UA(3,1) = rat(1,4*ep^2 - 16*ep + 15)*RU2^2*(3*U11^1*U22^0*U12^1);
Fill UA(3,2) = 0;
Fill UA(3,3) = rat(-1,8*ep^3 - 60*ep^2 + 142*ep - 105)*RU2^3*(9*U11^1*U22^1*U12^1+6*U11^0*U22^0*U12^3);
Fill UA(3,4) = 0;
Fill UA(3,5) = rat(1,16*ep^4 - 192*ep^3 + 824*ep^2 - 1488*ep + 945)*RU2^4*(45*U11^1*U22^2*U12^1+60*U11^0*U22^1*U12^3);
Fill UA(3,6) = 0;
Fill UA(3,7) = rat(-1,32*ep^5 - 560*ep^4 + 3760*ep^3 - 12040*ep^2 + 18258*ep - 10395)*RU2^5*(315*U11^1*U22^3*U12^1+630*U11^0*U22^2*U12^3);
Fill UA(4,0) = rat(1,4*ep^2 - 16*ep + 15)*RU2^2*(3*U11^2*U22^0*U12^0);
Fill UA(4,1) = 0;
Fill UA(4,2) = rat(-1,8*ep^3 - 60*ep^2 + 142*ep - 105)*RU2^3*(3*U11^2*U22^1*U12^0+12*U11^1*U22^0*U12^2);
Fill UA(4,3) = 0;
Fill UA(4,4) = rat(1,16*ep^4 - 192*ep^3 + 824*ep^2 - 1488*ep + 945)*RU2^4*(9*U11^2*U22^2*U12^0+72*U11^1*U22^1*U12^2+24*U11^0*U22^0*U12^4);
Fill UA(4,5) = 0;
Fill UA(4,6) = rat(-1,32*ep^5 - 560*ep^4 + 3760*ep^3 - 12040*ep^2 + 18258*ep - 10395)*RU2^5*(45*U11^2*U22^3*U12^0+540*U11^1*U22^2*U12^2+360*U11^0*U22^1*U12^4);
Fill UA(5,0) = 0;
Fill UA(5,1) = rat(-1,8*ep^3 - 60*ep^2 + 142*ep - 105)*RU2^3*(15*U11^2*U22^0*U12^1);
Fill UA(5,2) = 0;
Fill UA(5,3) = rat(1,16*ep^4 - 192*ep^3 + 824*ep^2 - 1488*ep + 945)*RU2^4*(45*U11^2*U22^1*U12^1+60*U11^1*U22^0*U12^3);
Fill UA(5,4) = 0;
Fill UA(5,5) = rat(-1,32*ep^5 - 560*ep^4 + 3760*ep^3 - 12040*ep^2 + 18258*ep - 10395)*RU2^5*(225*U11^2*U22^2*U12^1+600*U11^1*U22^1*U12^3+120*U11^0*U22^0*U12^5);
Fill UA(6,0) = rat(-1,8*ep^3 - 60*ep^2 + 142*ep - 105)*RU2^3*(15*U11^3*U22^0*U12^0);
Fill UA(6,1) = 0;
Fill UA(6,2) = rat(1,16*ep^4 - 192*ep^3 + 824*ep^2 - 1488*ep + 945)*RU2^4*(15*U11^3*U22^1*U12^0+90*U11^2*U22^0*U12^2);
Fill UA(6,3) = 0;
Fill UA(6,4) = rat(-1,32*ep^5 - 560*ep^4 + 3760*ep^3 - 12040*ep^2 + 18258*ep - 10395)*RU2^5*(45*U11^3*U22^2*U12^0+540*U11^2*U22^1*U12^2+360*U11^1*U22^0*U12^4);
Fill UA(7,0) = 0;
Fill UA(7,1) = rat(1,16*ep^4 - 192*ep^3 + 824*ep^2 - 1488*ep + 945)*RU2^4*(105*U11^3*U22^0*U12^1);
Fill UA(7,2) = 0;
Fill UA(7,3) = rat(-1,32*ep^5 - 560*ep^4 + 3760*ep^3 - 12040*ep^2 + 18258*ep - 10395)*RU2^5*(315*U11^3*U22^1*U12^1+630*U11^2*U22^0*U12^3);
Fill UA(8,0) = rat(1,16*ep^4 - 192*ep^3 + 824*ep^2 - 1488*ep + 945)*RU2^4*(105*U11^4*U22^0*U12^0);
Fill UA(8,1) = 0;
Fill UA(8,2) = rat(-1,32*ep^5 - 560*ep^4 + 3760*ep^3 - 12040*ep^2 + 18258*ep - 10395)*RU2^5*(105*U11^4*U22^1*U12^0+840*U11^3*U22^0*U12^2);
Fill UA(9,0) = 0;
Fill UA(9,1) = rat(-1,32*ep^5 - 560*ep^4 + 3760*ep^3 - 12040*ep^2 + 18258*ep - 10395)*RU2^5*(945*U11^4*U22^0*U12^1);
Fill UA(10,0) = rat(-1,32*ep^5 - 560*ep^4 + 3760*ep^3 - 12040*ep^2 + 18258*ep - 10395)*RU2^5*(945*U11^5*U22^0*U12^0);
CTable,sparse,WA(2);
Fill WA(0,0) = rat(1,1)*RW2^0*(1*U11^0*U22^0*U12^0);
Fill WA(0,1) = 0;
Fill WA(0,2) = rat(-1,2*ep - 3)*RW2^1*(1*U11^0*U22^1*U12^0);
Fill WA(0,3) = 0;
Fill WA(0,4) = rat(1,4*ep^2 - 16*ep + 15)*RW2^2*(3*U11^0*U22^2*U12^0);
Fill WA(0,5) = 0;
Fill WA(0,6) = rat(-1,8*ep^3 - 60*ep^2 + 142*ep - 105)*RW2^3*(15*U11^0*U22^3*U12^0);
Fill WA(0,7) = 0;
Fill WA(0,8) = rat(1,16*ep^4 - 192*ep^3 + 824*ep^2 - 1488*ep + 945)*RW2^4*(105*U11^0*U22^4*U12^0);
Fill WA(0,9) = 0;
Fill WA(0,10) = rat(-1,32*ep^5 - 560*ep^4 + 3760*ep^3 - 12040*ep^2 + 18258*ep - 10395)*RW2^5*(945*U11^0*U22^5*U12^0);
Fill WA(1,0) = 0;
Fill WA(1,1) = rat(-1,2*ep - 3)*RW2^1*(1*U11^0*U22^0*U12^1);
Fill WA(1,2) = 0;
Fill WA(1,3) = rat(1,4*ep^2 - 16*ep + 15)*RW2^2*(3*U11^0*U22^1*U12^1);
Fill WA(1,4) = 0;
Fill WA(1,5) = rat(-1,8*ep^3 - 60*ep^2 + 142*ep - 105)*RW2^3*(15*U11^0*U22^2*U12^1);
Fill WA(1,6) = 0;
Fill WA(1,7) = rat(1,16*ep^4 - 192*ep^3 + 824*ep^2 - 1488*ep + 945)*RW2^4*(105*U11^0*U22^3*U12^1);
Fill WA(1,8) = 0;
Fill WA(1,9) = rat(-1,32*ep^5 - 560*ep^4 + 3760*ep^3 - 12040*ep^2 + 18258*ep - 10395)*RW2^5*(945*U11^0*U22^4*U12^1);
Fill WA(2,0) = rat(-1,2*ep - 3)*RW2^1*(1*U11^1*U22^0*U12^0);
Fill WA(2,1) = 0;
Fill WA(2,2) = rat(1,4*ep^2 - 16*ep + 15)*RW2^2*(1*U11^1*U22^1*U12^0+2*U11^0*U22^0*U12^2);
Fill WA(2,3) = 0;
Fill WA(2,4) = rat(-1,8*ep^3 - 60*ep^2 + 142*ep - 105)*RW2^3*(3*U11^1*U22^2*U12^0+12*U11^0*U22^1*U12^2);
Fill WA(2,5) = 0;
Fill WA(2,6) = rat(1,16*ep^4 - 192*ep^3 + 824*ep^2 - 1488*ep + 945)*RW2^4*(15*U11^1*U22^3*U12^0+90*U11^0*U22^2*U12^2);
Fill WA(2,7) = 0;
Fill WA(2,8) = rat(-1,32*ep^5 - 560*ep^4 + 3760*ep^3 - 12040*ep^2 + 18258*ep - 10395)*RW2^5*(105*U11^1*U22^4*U12^0+840*U11^0*U22^3*U12^2);
Fill WA(3,0) = 0;
Fill WA(3,1) = rat(1,4*ep^2 - 16*ep + 15)*RW2^2*(3*U11^1*U22^0*U12^1);
Fill WA(3,2) = 0;
Fill WA(3,3) = rat(-1,8*ep^3 - 60*ep^2 + 142*ep - 105)*RW2^3*(9*U11^1*U22^1*U12^1+6*U11^0*U22^0*U12^3);
Fill WA(3,4) = 0;
Fill WA(3,5) = rat(1,16*ep^4 - 192*ep^3 + 824*ep^2 - 1488*ep + 945)*RW2^4*(45*U11^1*U22^2*U12^1+60*U11^0*U22^1*U12^3);
Fill WA(3,6) = 0;
Fill WA(3,7) = rat(-1,32*ep^5 - 560*ep^4 + 3760*ep^3 - 12040*ep^2 + 18258*ep - 10395)*RW2^5*(315*U11^1*U22^3*U12^1+630*U11^0*U22^2*U12^3);
Fill WA(4,0) = rat(1,4*ep^2 - 16*ep + 15)*RW2^2*(3*U11^2*U22^0*U12^0);
Fill WA(4,1) = 0;
Fill WA(4,2) = rat(-1,8*ep^3 - 60*ep^2 + 142*ep - 105)*RW2^3*(3*U11^2*U22^1*U12^0+12*U11^1*U22^0*U12^2);
Fill WA(4,3) = 0;
Fill WA(4,4) = rat(1,16*ep^4 - 192*ep^3 + 824*ep^2 - 1488*ep + 945)*RW2^4*(9*U11^2*U22^2*U12^0+72*U11^1*U22^1*U12^2+24*U11^0*U22^0*U12^4);
Fill WA(4,5) = 0;
Fill WA(4,6) = rat(-1,32*ep^5 - 560*ep^4 + 3760*ep^3 - 12040*ep^2 + 18258*ep - 10395)*RW2^5*(45*U11^2*U22^3*U12^0+540*U11^1*U22^2*U12^2+360*U11^0*U22^1*U12^4);
Fill WA(5,0) = 0;
Fill WA(5,1) = rat(-1,8*ep^3 - 60*ep^2 + 142*ep - 105)*RW2^3*(15*U11^2*U22^0*U12^1);
Fill WA(5,2) = 0;
Fill WA(5,3) = rat(1,16*ep^4 - 192*ep^3 + 824*ep^2 - 1488*ep + 945)*RW2^4*(45*U11^2*U22^1*U12^1+60*U11^1*U22^0*U12^3);
Fill WA(5,4) = 0;
Fill WA(5,5) = rat(-1,32*ep^5 - 560*ep^4 + 3760*ep^3 - 12040*ep^2 + 18258*ep - 10395)*RW2^5*(225*U11^2*U22^2*U12^1+600*U11^1*U22^1*U12^3+120*U11^0*U22^0*U12^5);
Fill WA(6,0) = rat(-1,8*ep^3 - 60*ep^2 + 142*ep - 105)*RW2^3*(15*U11^3*U22^0*U12^0);
Fill WA(6,1) = 0;
Fill WA(6,2) = rat(1,16*ep^4 - 192*ep^3 + 824*ep^2 - 1488*ep + 945)*RW2^4*(15*U11^3*U22^1*U12^0+90*U11^2*U22^0*U12^2);
Fill WA(6,3) = 0;
Fill WA(6,4) = rat(-1,32*ep^5 - 560*ep^4 + 3760*ep^3 - 12040*ep^2 + 18258*ep - 10395)*RW2^5*(45*U11^3*U22^2*U12^0+540*U11^2*U22^1*U12^2+360*U11^1*U22^0*U12^4);
Fill WA(7,0) = 0;
Fill WA(7,1) = rat(1,16*ep^4 - 192*ep^3 + 824*ep^2 - 1488*ep + 945)*RW2^4*(105*U11^3*U22^0*U12^1);
Fill WA(7,2) = 0;
Fill WA(7,3) = rat(-1,32*ep^5 - 560*ep^4 + 3760*ep^3 - 12040*ep^2 + 18258*ep - 10395)*RW2^5*(315*U11^3*U22^1*U12^1+630*U11^2*U22^0*U12^3);
Fill WA(8,0) = rat(1,16*ep^4 - 192*ep^3 + 824*ep^2 - 1488*ep + 945)*RW2^4*(105*U11^4*U22^0*U12^0);
Fill WA(8,1) = 0;
Fill WA(8,2) = rat(-1,32*ep^5 - 560*ep^4 + 3760*ep^3 - 12040*ep^2 + 18258*ep - 10395)*RW2^5*(105*U11^4*U22^1*U12^0+840*U11^3*U22^0*U12^2);
Fill WA(9,0) = 0;
Fill WA(9,1) = rat(-1,32*ep^5 - 560*ep^4 + 3760*ep^3 - 12040*ep^2 + 18258*ep - 10395)*RW2^5*(945*U11^4*U22^0*U12^1);
Fill WA(10,0) = rat(-1,32*ep^5 - 560*ep^4 + 3760*ep^3 - 12040*ep^2 + 18258*ep - 10395)*RW2^5*(945*U11^5*U22^0*U12^0);
L P = (1/2)*g_(1,mu1)*((1)*g_(1,lb))*g_(1,mu3)*((1)*g_(1,lb)+(1)*g_(1,Q))*((1)*g_(1,lb)+(1)*g_(1,Q))*(g_(1,kb)+(a*g_(1,Q)+b*g_(1,N)))*(a*g_(1,Q)+b*g_(1,N))*g_(1,kb)*((1)*g_(1,lb)+(1)*g_(1,Q))*((1)*g_(1,lb)+(1)*g_(1,Q))*g5_(1)*e_(mu1,mu3,Q,N)*b*DENS;
trace4,1;
contract;
.sort
id lb.lb = Xl^2+Yl^2+sll;
id lb.kb = Xl*Xk+Yl*Yk+slk;
id kb.kb = Xk^2+Yk^2+skk;
id lb.Q = Xl;
id lb.N = Yl;
id kb.Q = Xk;
id kb.N = Yk;
id Q.Q = 1;
id N.N = 1;
id N.Q = 0;
.sort
multiply sll*slk*skk;
id sll^n1?*slk^n2?*skk^n3? = SM(n1-1,n2-1,n3-1);
.sort
id S11 = Lll-Xl^2-Yl^2;
id S12 = Llk-Xl*Xk-Yl*Yk;
id S22 = Lkk-Xk^2-Yk^2;
.sort
id Llk = Xl*Xk+Ulk;
.sort
multiply Yl*Ulk;
id Yl^n1?*Ulk^n2? = UA(n1-1,n2-1);
id U11 = 1;
id U12 = Yk;
id U22 = Lkk-Xk^2;
.sort
id RU2 = Lll-Xl^2;
.sort
id Lll = 1/DH1;
id Xl = (1/DH2-1/DH1-1)/2;
.sort
id DENS = DS1*DS2*DH1*DH2*DH2*DH2*DH2;
.sort
multiply DH1*DH2;
id DH1^n1?*DH2^n2? = GH(n1-1,n2-1);
id GH(n1?{<1},n2?) = 0;
id GH(n1?,n2?{<1}) = 0;
.sort
id Xk = a*Kq/s2+WQ;
id Yk = b*Kq/s2+WN;
.sort
multiply WQ*WN;
id WQ^n1?*WN^n2? = WA(n1-1,n2-1);
id U11 = b^2/s2;
id U12 = -a*b/s2;
id U22 = a^2/s2;
.sort
id RW2 = Lkk-Kq^2/s2;
.sort
id Lkk = 1/DS1;
id Kq = (1/DS2-1/DS1-s2)/2;
.sort
multiply DS1*DS2;
id DS1^n1?*DS2^n2? = GS(n1-1,n2-1);
id GS(n1?{<1},n2?) = 0;
id GS(n1?,n2?{<1}) = 0;
B GH,GS,a,b,s2;
.sort
#write <D_E1E3PaE2Pb_S1.res> "P = (%E);", P
.end
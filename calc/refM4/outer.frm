#-
S dd,kk,kp,pp;
Dimension dd;
V p,k;
I a1,a2,mu,nu,b1,b2,b3,c1,c2,c3,e1,e2,e3,e4;
* O^mu = gamma^{a2} (pslash - kslash) gamma^{a1} eps_{a1 a2 mu sigma} k^sigma
L N1 = e_(mu,b1,b2,b3)*g_(1,b1,b2,b3)*(g_(1,a2,p,a1)-g_(1,a2,k,a1))*e_(a1,a2,mu,k);
L N2 = p(mu)*p(nu)*e_(nu,b1,b2,b3)*g_(1,b1,b2,b3)*(g_(1,a2,p,a1)-g_(1,a2,k,a1))*e_(a1,a2,mu,k);
L G11 = e_(mu,b1,b2,b3)*g_(1,b1,b2,b3)*e_(mu,c1,c2,c3)*g_(1,c1,c2,c3);
L G12 = e_(mu,b1,b2,b3)*g_(1,b1,b2,b3)*p(mu)*p(nu)*e_(nu,c1,c2,c3)*g_(1,c1,c2,c3);
L G22 = p(mu)*p(nu)*e_(nu,b1,b2,b3)*g_(1,b1,b2,b3)*p(mu)*p(c1)*e_(c1,c2,c3,e1)*g_(1,c2,c3,e1);
tracen,1;
Contract;
id k.k=kk; id k.p=kp; id p.p=pp;
B dd;
Format nospaces; Format 255;
P +s;
.sort
Dimension 4;
* kappa: E1^mu = kappa gamma^mu gamma5, gamma5 = 1/24 eps gggg ; kappa = Tr[E1^mu g5 g_mu]/16
L KAP = 1/16*1/24*e_(mu,b1,b2,b3)*g_(1,b1,b2,b3,e1,e2,e3,e4,mu)*e_(e1,e2,e3,e4);
trace4,1;
Contract;
P +s;
.end

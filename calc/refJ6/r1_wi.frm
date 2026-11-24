#-
#include ../trackM4/form_hdr.txt
* Referee J6: direct background-field Ward identity at zero momentum.
* Y^a = F^a - i f^{abc} B^{bc} + (dSigma/dp) T^a ; all with common IR mass in denominators.
* line 1: 4-dim Clifford; line 2: (D-4)-dim Clifford; gammahat = g5 (x) Gammahat.
* tags (position along the line, left = outgoing): 2 = left vertex, 1 = right vertex.
Off Statistics;
Symbols xi,nh,l1,r1,h1,l2,r2,h2,aL,aR,dinv,kh2,kb2,Gam,ep,n1,n2,n3;
Vectors kb,kh;
Indices mu,nu;
Dimension nh;
Indices al;
Dimension 4;
CFunction I;
#define PL "(g7_(1)/2)"
#define PR "(g6_(1)/2)"
#define KS "(g_(1,kb)+g5_(1)*g_(2,kh))"
#define V2K "(g_(1,kb)*(l2*`PL'+r2*`PR')+g5_(1)*g_(2,kh)*h2)"
#define V1K "(g_(1,kb)*(l1*`PL'+r1*`PR')+g5_(1)*g_(2,kh)*h1)"
#define V2B(i) "(g_(1,`~i')*(l2*`PL'+r2*`PR'))"
#define V1B(i) "(g_(1,`~i')*(l1*`PL'+r1*`PR'))"
#define V2H(i) "(g5_(1)*g_(2,`~i')*h2)"
#define V1H(i) "(g5_(1)*g_(2,`~i')*h1)"
#define TA "(aL*`PL'+aR*`PR')"
* fermion insertion
L F = dinv^3*( `V2B(nu)'*`KS'*g_(1,mu)*`TA'*`KS'*`V1B(nu)' + `V2H(al)'*`KS'*g_(1,mu)*`TA'*`KS'*`V1H(al)' )*`PL'*g_(1,mu)
    - (1-xi)*dinv^4*( `V2K'*`KS'*g_(1,mu)*`TA'*`KS'*`V1K' )*`PL'*g_(1,mu);
* boson-derivative term  B = int V S V dD
L B = -2*dinv^3*( `V2B(nu)'*`KS'*`V1B(nu)' + `V2H(al)'*`KS'*`V1H(al)' )*`PL'*g_(1,kb)
    - (1-xi)*dinv^3*( `V2B(mu)'*`KS'*`V1K' + `V2K'*`KS'*`V1B(mu)' )*`PL'*g_(1,mu)
    + 4*(1-xi)*dinv^4*( `V2K'*`KS'*`V1K' )*`PL'*g_(1,kb);
* dSigma/dp_mu
L S = dinv^2*( `V2B(nu)'*g_(1,mu)*`V1B(nu)' + `V2H(al)'*g_(1,mu)*`V1H(al)' )*`PL'*g_(1,mu)
    - 2*dinv^3*( `V2B(nu)'*`KS'*`V1B(nu)' + `V2H(al)'*`KS'*`V1H(al)' )*`PL'*g_(1,kb)
    - (1-xi)*dinv^3*( `V2K'*g_(1,mu)*`V1K' )*`PL'*g_(1,mu)
    + 2*(1-xi)*dinv^4*( `V2K'*`KS'*`V1K' )*`PL'*g_(1,kb);
* Sigma itself is odd in k at p=0; the p-slash coefficient is S (contracted with gamma_mu => factor handled below)
multiply gi_(2);
.sort
trace4,1;
.sort
Dimension nh;
tracen,2;
.sort
Dimension 4;
id kh.kh = kh2;
id kb.kb = kb2;
.sort
if (count(kb,1,kh,1)) exit "leftover vector";
* normalisation: Tr1[g^mu P_L g_mu] = 8, Tr2[1] = 4 (gi_(2) inserted so that terms without line-2 matrices are also traced)
multiply 1/32;
multiply I(0,0,0);
repeat id kb2*I(n1?,n2?,n3?) = I(n1+1,n2,n3);
repeat id kh2*I(n1?,n2?,n3?) = I(n1,n2+1,n3);
repeat id dinv*I(n1?,n2?,n3?) = I(n1,n2,n3+1);
id I(n1?,n2?,n3?) = I(n1,n2,n3)*delta_(n1+n2+2-n3);
id I(n1?,0,n3?) = Gam;
id I(n1?,1,n3?) = fac_(n1+1)*(nh/2)*invfac_(n1+2)*Gam;
id I(n1?,2,n3?) = fac_(n1+1)*(nh/2)*(nh/2+1)*invfac_(n1+3)*Gam;
id I(n1?,3,n3?) = fac_(n1+1)*(nh/2)*(nh/2+1)*(nh/2+2)*invfac_(n1+4)*Gam;
if (count(I,1)) exit "unreduced integral";
id nh = -2*ep;
.sort
if (count(ep,1) > 1) discard;
Format 200;
Print +s F,B,S;
.end

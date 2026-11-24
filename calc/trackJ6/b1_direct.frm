#-
#include ../trackM4/form_hdr.txt
* Track J6, method B': regularized one-loop self-energy and zero-momentum vertex,
* BMHV (general T_L,T_R,That) minus NDR (D-dim vertices, anticommuting gamma5), common IR mass.
* The differences are finite, local and regulator independent.  Units 1/(16 pi^2):
*   Gamma_2 = pslash*( 1 - SB )            (SB = J[N_Sigma], coefficient of pslash P_X)
*   Gamma^mu_a = gbar^mu*( a + VB )        (VB = J[N_Lambda])
* Tags as in a1_delta.frm; nl, na: NDR generator tags (T_X^b ... T_X^b), external a_X.
Off Statistics;
Symbols ep,xi,nh,l1,r1,h1,l2,r2,h2,aL,aR,dinv,kh2,kb2,Gam,ord,n1,n2,n3,L0;
Vectors p,q,kb,kh;
Indices mu,nu,rho,si;
Dimension nh;
Indices al,be;
Dimension 4;
Tensor ktens;
CFunction I;
#define PL "(g7_(1)/2)"
#define PR "(g6_(1)/2)"
#define KS "(g_(1,kb)+g5_(1)*g_(2,kh))"
#define KH "(g5_(1)*g_(2,kh))"
* ---- BMHV self-energy numerator (first order in p)
L SBg = ( g_(1,mu)*(l2*`PL'+r2*`PR') * (`KS'+ord*g_(1,p)) * g_(1,mu)*(l1*`PL'+r1*`PR')
        + g5_(1)*g_(2,al)*h2 * (`KS'+ord*g_(1,p)) * g5_(1)*g_(2,al)*h1 ) * dinv^2*(1-ord*2*kb.p*dinv);
L SBx = -(1-xi)*( (g_(1,kb)*(l2*`PL'+r2*`PR')+`KH'*h2) * (`KS'+ord*g_(1,p)) * (g_(1,kb)*(l1*`PL'+r1*`PR')+`KH'*h1) )
        * dinv^3*(1-ord*2*kb.p*dinv);
* ---- NDR self-energy: all vertices D-dimensional, generator tags l2*l1 (chirality fixed at the right end)
L SNg = ( (g_(1,mu)*`KS'*g_(1,mu) + g5_(1)*g_(2,al)*`KS'*g5_(1)*g_(2,al))
        + ord*(g_(1,mu)*g_(1,p)*g_(1,mu) + g5_(1)*g_(2,al)*g_(1,p)*g5_(1)*g_(2,al)) ) * dinv^2*(1-ord*2*kb.p*dinv);
L SNx = -(1-xi)*( `KS'*(`KS'+ord*g_(1,p))*`KS' ) * dinv^3*(1-ord*2*kb.p*dinv);
* ---- BMHV vertex at p=q=0, external 4-dim vertex g_(1,rho)*(aL PL + aR PR)
L VBg = ( g_(1,mu)*(l2*`PL'+r2*`PR') * `KS'*g_(1,rho)*(aL*`PL'+aR*`PR')*`KS' * g_(1,mu)*(l1*`PL'+r1*`PR')
        + g5_(1)*g_(2,al)*h2 * `KS'*g_(1,rho)*(aL*`PL'+aR*`PR')*`KS' * g5_(1)*g_(2,al)*h1 ) * dinv^3;
L VBx = -(1-xi)*( (g_(1,kb)*(l2*`PL'+r2*`PR')+`KH'*h2) * `KS'*g_(1,rho)*(aL*`PL'+aR*`PR')*`KS' * (g_(1,kb)*(l1*`PL'+r1*`PR')+`KH'*h1) ) * dinv^4;
* ---- NDR vertex (external index rho four-dimensional)
L VNg = ( g_(1,mu)*`KS'*g_(1,rho)*`KS'*g_(1,mu) + g5_(1)*g_(2,al)*`KS'*g_(1,rho)*`KS'*g5_(1)*g_(2,al) ) * dinv^3;
L VNx = -(1-xi)*( `KS'*`KS'*g_(1,rho)*`KS'*`KS' ) * dinv^4;
.sort
if (count(ord,1) > 1) discard;
.sort
* self-energies: need order p^1 ; vertices: order 0
L sbL = (SBg+SBx)*g_(1,rho)*`PR'/2;
L sbR = (SBg+SBx)*g_(1,rho)*`PL'/2;
L sn  = (SNg+SNx)*g_(1,rho)/4;
L vbL = (VBg+VBx)*g_(1,rho)*`PR'/8;
L vbR = (VBg+VBx)*g_(1,rho)*`PL'/8;
L vn  = (VNg+VNx)*g_(1,rho)/16;
.sort
Drop SBg,SBx,SNg,SNx,VBg,VBx,VNg,VNx;
* unit of line 2 so that every term carries the same trace normalisation
multiply gi_(2);
trace4,1;
.sort
Dimension nh;
tracen,2;
.sort
Dimension 4;
id kh.kh = kh2;
multiply 1/4;
ToTensor kb,ktens;
id ktens(mu?,nu?,rho?,al?,be?,si?) = kb2^3*dd_(mu,nu,rho,al,be,si)/192;
id ktens(mu?,nu?,rho?,al?) = kb2^2*dd_(mu,nu,rho,al)/24;
id ktens(mu?,nu?) = kb2*d_(mu,nu)/4;
id ktens(mu?) = 0;
id ktens(mu?,nu?,rho?) = 0;
.sort
* self-energy expressions: keep order p; vertex: order 0
id ord = 1;
* integrals with exact D dependence:
*  int kb2^a kh2^b dinv^(a+b+2) = (a+1)! Poch(nh/2,b)/(a+b+1)! * Poch(D/2,a+b)/Poch(2,a+b) * Gam(ep)*[1+O(ep) common]
*  J(s) = Gamma(s+D/2)Gamma(ep)/(Gamma(D/2)Gamma(s+2)) ; Gamma(s+D/2)/Gamma(D/2) = prod_{j<s} (2-ep+j)
multiply I(0,0,0);
repeat id kb2*I(n1?,n2?,n3?) = I(n1+1,n2,n3);
repeat id kh2*I(n1?,n2?,n3?) = I(n1,n2+1,n3);
repeat id dinv*I(n1?,n2?,n3?) = I(n1,n2,n3+1);
id I(n1?,n2?,n3?) = I(n1,n2)*delta_(n1+n2+2-n3);
* angular average: (kb2)^a (kh2)^b -> (k2)^(a+b) * Poch(2,a) Poch(nh/2,b)/Poch(D/2,a+b); times J(a+b)
* => Poch(2,a) Poch(nh/2,b) / (a+b+1)! * Gam
id I(n1?,0) = fac_(n1+1)*invfac_(n1+1)*Gam;
id I(n1?,1) = fac_(n1+1)*(nh/2)*invfac_(n1+2)*Gam;
id I(n1?,2) = fac_(n1+1)*(nh/2)*(nh/2+1)*invfac_(n1+3)*Gam;
id I(n1?,3) = fac_(n1+1)*(nh/2)*(nh/2+1)*(nh/2+2)*invfac_(n1+4)*Gam;
if (count(I,1)) exit "unreduced integral";
id nh = -2*ep;
id Gam = 1/ep + L0;
.sort
if (count(ep,1) > 0) discard;
id p(rho) = 1;
.sort
* differences BMHV - NDR for the left-handed external structure: NDR words are l2*l1 (and l2*aL*l1)
L dSL = sbL - l2*l1*sn;
L dSR = sbR - r2*r1*sn;
L dVL = vbL - l2*aL*l1*vn;
L dVR = vbR - r2*aR*r1*vn;
.sort
On Statistics;
Format 150;
Bracket ep,L0;
Print +s sn,vn,dSL,dSR,dVL,dVR;
.end

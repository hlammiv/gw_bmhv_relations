#-
#include ../trackM4/form_hdr.txt
* Track J6b: BMHV minus NDR of the one-loop W-fermion vertex building blocks at zero external momenta,
* massless external fermions, common IR mass m in every propagator (dinv = 1/(k^2-m^2)).
* Realisation of the BMHV algebra: gammabar = line-1 gammas (4-dim), gammahat^mu = g5_(1) (x) g_(2,mu) (nh = D-4 dims).
* Fermion-boson vertex for boson b:   gammabar^mu (l P_L + r P_R) + gammahat^mu h      (tags l,r,h = T_L^b, T_R^b, That^b)
* Tags with index 1 sit at the vertex next to the incoming fermion, index 2 next to the outgoing one.
* Units 1/(16 pi^2).  Normalisation as calc/trackJ6/b1_direct.frm (Euclidean J[...] with the same i-counting):
*   Gamma_2(p) = pslash (1 - S)        S  = J[N_Sigma]
*   Gamma^rho  = gammabar^rho ( a + V ) V  = J[N_Lambda]               (abelian vertex, boson b on both ends)
*   Gamma^rho_tri = i f^{abc} J[N_tri]  (fermion line: vertex c (left) S(k) vertex b (right); b, c meet the external
*                                         background/quantum boson a at the three-gauge vertex)
* Three-gauge vertex (Peskin convention, all momenta incoming): (a,rho,0), (b,mu,-k), (c,nu,+k):
*   conventional:  g_{rho mu} k_nu - 2 g_{mu nu} k_rho + g_{nu rho} k_mu
*   background field (a = background, b, c quantum, gauge parameters xb, xc):  extra  - g_{rho nu} k_mu/xb - g_{rho mu} k_nu/xc
* Boson propagators P_{mu nu}(k) = g - (1-x) k k / k^2 ; P.k = x k used exactly; 1/k^2 -> dinv in the kk terms (IR only).
Off Statistics;
Symbols ep,xb,xc,nh,l1,r1,h1,l2,r2,h2,aL,aR,dinv,kh2,kb2,Gam,ord,n1,n2,n3,L0;
Vectors p,kb,kh;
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
#define GK1 "(g_(1,kb)*(l1*`PL'+r1*`PR')+`KH'*h1)"
#define GK2 "(g_(1,kb)*(l2*`PL'+r2*`PR')+`KH'*h2)"
#define GR1 "(g_(1,rho)*(l1*`PL'+r1*`PR'))"
#define GR2 "(g_(1,rho)*(l2*`PL'+r2*`PR'))"
* ---- self-energy (order p), boson b with gauge parameter xb
L SBg = ( g_(1,mu)*(l2*`PL'+r2*`PR') * (`KS'+ord*g_(1,p)) * g_(1,mu)*(l1*`PL'+r1*`PR')
        + g5_(1)*g_(2,al)*h2 * (`KS'+ord*g_(1,p)) * g5_(1)*g_(2,al)*h1 ) * dinv^2*(1-ord*2*kb.p*dinv);
L SBx = -(1-xb)*( `GK2' * (`KS'+ord*g_(1,p)) * `GK1' ) * dinv^3*(1-ord*2*kb.p*dinv);
L SNg = ( (g_(1,mu)*`KS'*g_(1,mu) + g5_(1)*g_(2,al)*`KS'*g5_(1)*g_(2,al))
        + ord*(g_(1,mu)*g_(1,p)*g_(1,mu) + g5_(1)*g_(2,al)*g_(1,p)*g5_(1)*g_(2,al)) ) * dinv^2*(1-ord*2*kb.p*dinv);
L SNx = -(1-xb)*( `KS'*(`KS'+ord*g_(1,p))*`KS' ) * dinv^3*(1-ord*2*kb.p*dinv);
* ---- abelian vertex, external gammabar^rho (aL P_L + aR P_R)
L VBg = ( g_(1,mu)*(l2*`PL'+r2*`PR') * `KS'*g_(1,rho)*(aL*`PL'+aR*`PR')*`KS' * g_(1,mu)*(l1*`PL'+r1*`PR')
        + g5_(1)*g_(2,al)*h2 * `KS'*g_(1,rho)*(aL*`PL'+aR*`PR')*`KS' * g5_(1)*g_(2,al)*h1 ) * dinv^3;
L VBx = -(1-xb)*( `GK2' * `KS'*g_(1,rho)*(aL*`PL'+aR*`PR')*`KS' * `GK1' ) * dinv^4;
L VNg = ( g_(1,mu)*`KS'*g_(1,rho)*`KS'*g_(1,mu) + g5_(1)*g_(2,al)*`KS'*g_(1,rho)*`KS'*g5_(1)*g_(2,al) ) * dinv^3;
L VNx = -(1-xb)*( `KS'*`KS'*g_(1,rho)*`KS'*`KS' ) * dinv^4;
* ---- non-abelian triangle, BMHV.  T1: g_{rho mu} k_nu ; T2: -2 g_{mu nu} k_rho ; T3: g_{nu rho} k_mu
L T1B = xc*`GK2'*`KS'*( `GR1' - (1-xb)*`GK1'*kb(rho)*dinv ) * dinv^3;
L T2B = -2*kb(rho)*( g_(1,mu)*(l2*`PL'+r2*`PR')*`KS'*g_(1,mu)*(l1*`PL'+r1*`PR')
        + g5_(1)*g_(2,al)*h2*`KS'*g5_(1)*g_(2,al)*h1 - (1-xb*xc)*`GK2'*`KS'*`GK1'*dinv ) * dinv^3;
L T3B = ( `GR2' - (1-xc)*`GK2'*kb(rho)*dinv )*`KS'*xb*`GK1' * dinv^3;
* ---- NDR (all D-dimensional, no gamma5 on the line; chirality words l2 l1 attached afterwards)
L T1N = xc*`KS'*`KS'*( g_(1,rho) - (1-xb)*`KS'*kb(rho)*dinv ) * dinv^3;
L T2N = -2*kb(rho)*( g_(1,mu)*`KS'*g_(1,mu) + g5_(1)*g_(2,al)*`KS'*g5_(1)*g_(2,al) - (1-xb*xc)*`KS'*`KS'*`KS'*dinv ) * dinv^3;
L T3N = ( g_(1,rho) - (1-xc)*`KS'*kb(rho)*dinv )*`KS'*xb*`KS' * dinv^3;
.sort
if (count(ord,1) > 1) discard;
.sort
L sbL = (SBg+SBx)*g_(1,rho)*`PR'/2;
L sbR = (SBg+SBx)*g_(1,rho)*`PL'/2;
L sn  = (SNg+SNx)*g_(1,rho)/4;
L vbL = (VBg+VBx)*g_(1,rho)*`PR'/8;
L vbR = (VBg+VBx)*g_(1,rho)*`PL'/8;
L vn  = (VNg+VNx)*g_(1,rho)/16;
* triangle projections: conventional (c) and background field (f)
L tcL = (T1B+T2B+T3B)*g_(1,rho)*`PR'/8;
L tcR = (T1B+T2B+T3B)*g_(1,rho)*`PL'/8;
L tfL = (T1B*(1-1/xc)+T2B+T3B*(1-1/xb))*g_(1,rho)*`PR'/8;
L tfR = (T1B*(1-1/xc)+T2B+T3B*(1-1/xb))*g_(1,rho)*`PL'/8;
L tcN = (T1N+T2N+T3N)*g_(1,rho)/16;
L tfN = (T1N*(1-1/xc)+T2N+T3N*(1-1/xb))*g_(1,rho)/16;
.sort
Drop SBg,SBx,SNg,SNx,VBg,VBx,VNg,VNx,T1B,T2B,T3B,T1N,T2N,T3N;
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
id ktens(mu?,nu?,rho?,al?,be?) = 0;
.sort
id ord = 1;
multiply I(0,0,0);
repeat id kb2*I(n1?,n2?,n3?) = I(n1+1,n2,n3);
repeat id kh2*I(n1?,n2?,n3?) = I(n1,n2+1,n3);
repeat id dinv*I(n1?,n2?,n3?) = I(n1,n2,n3+1);
id I(n1?,n2?,n3?) = I(n1,n2)*delta_(n1+n2+2-n3);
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
L dSL = sbL - l2*l1*sn;
L dSR = sbR - r2*r1*sn;
L dVL = vbL - l2*aL*l1*vn;
L dVR = vbR - r2*aR*r1*vn;
L dTcL = tcL - l2*l1*tcN;
L dTcR = tcR - r2*r1*tcN;
L dTfL = tfL - l2*l1*tfN;
L dTfR = tfR - r2*r1*tfN;
.sort
On Statistics;
Format 150;
Bracket ep,L0;
Print +s sn,vn,tcN,tfN,dSL,dSR,dVL,dVR,dTcL,dTcR,dTfL,dTfR;
.end

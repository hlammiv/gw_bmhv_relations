#-
#include ../trackM4/form_hdr.txt
* Referee J6b (own code).  BMHV minus NDR of the one-loop building blocks of the charged-current vertex,
* zero external momenta, massless lines, UV pole extracted with the exact D-dimensional tensor formula
*     int d^Dk/(2pi)^D k^{mu1..mu2n}/(k^2-m^2)^{n+2} = i/(16pi^2) Gamma(eps) [sum over pairings of g]/(2^n (n+1)!)
* (exact in D; the D-dimensional metric of each pairing is split as gbar + ghat; bar-hat pairings vanish).
* BMHV: line 1 = 4-dim Clifford, line 2 = (D-4)-dim Clifford, gammahat = g5_(1) x g_(2).
* NDR : native D-dimensional FORM traces (Dimension DD), vector-like line; chirality words attached afterwards.
* Tags: vertex next to the incoming fermion = 1 (right), next to the outgoing fermion = 2 (left).
*   vertex: gammabar^mu (L P_L + R P_R) + gammahat^mu H   (L,R,H = T_L^b, T_R^b, That^b)
* Conventions: Gamma_2 = pslash (1 - S); Gamma_V = gammabar^rho * (V); Gamma_tri = i f^{abc} * (T)
*   (couplings absorbed, D = d - i A.T, fermion vertex +i gamma T, three-gauge vertex f^{abc}[...] all incoming,
*    background-field gauge fixing adds f^{abc}[ g_{al ga} p2_be/xi_b - g_{al be} p3_ga/xi_c ]  (derived in the report)).
* Denominators: den = 1/k^2 (IR regulated by a common mass, irrelevant for the finite difference).
Off Statistics;
Symbols ep,xb,xc,nh,DD,den,khh,L1,R1,H1,L2,R2,H2,aL,aR,ord,n,m,rk;
Vectors kb,kh,k,p,q;
Indices mu,nu,rho,sig;
Dimension nh;
Indices al,be;
Dimension 4;
Tensor tb;
CFunction hatfac,dl;
#define PL "(g7_(1)/2)"
#define PR "(g6_(1)/2)"
#define KK "(g_(1,kb)+g5_(1)*g_(2,kh))"
#define VK1 "(g_(1,kb)*(L1*`PL'+R1*`PR')+g5_(1)*g_(2,kh)*H1)"
#define VK2 "(g_(1,kb)*(L2*`PL'+R2*`PR')+g5_(1)*g_(2,kh)*H2)"
#define EXT "(g_(1,rho)*(aL*`PL'+aR*`PR'))"
* ===================== BMHV numerators =====================
* self-energy, first order in p (ord), fermion momentum k+p: (kslash+pslash) den (1 - 2 k.p den)
L Sig = ( g_(1,mu)*(L2*`PL'+R2*`PR')*(`KK'+ord*g_(1,p))*g_(1,mu)*(L1*`PL'+R1*`PR')
        + g5_(1)*g_(2,al)*H2*(`KK'+ord*g_(1,p))*g5_(1)*g_(2,al)*H1
        - (1-xb)*den*`VK2'*(`KK'+ord*g_(1,p))*`VK1' ) * den^2*(1-2*ord*kb.p*den);
* abelian vertex
L Ver = ( g_(1,mu)*(L2*`PL'+R2*`PR')*`KK'*`EXT'*`KK'*g_(1,mu)*(L1*`PL'+R1*`PR')
        + g5_(1)*g_(2,al)*H2*`KK'*`EXT'*`KK'*g5_(1)*g_(2,al)*H1
        - (1-xb)*den*`VK2'*`KK'*`EXT'*`KK'*`VK1' ) * den^3;
* triangle: line = [vertex c](2) S(k) [vertex b](1); b,c meet the external a (index rho) at the three-gauge vertex.
*  piece A: g_{rho mu'} k_{nu'} ; piece B: -2 g_{mu' nu'} k_rho ; piece C: g_{nu' rho} k_{mu'}
L TA = xc*`VK2'*`KK'*( g_(1,rho)*(L1*`PL'+R1*`PR') - (1-xb)*den*kb(rho)*`VK1' ) * den^3;
L TB = -2*kb(rho)*( g_(1,mu)*(L2*`PL'+R2*`PR')*`KK'*g_(1,mu)*(L1*`PL'+R1*`PR')
        + g5_(1)*g_(2,al)*H2*`KK'*g5_(1)*g_(2,al)*H1 - (1-xb*xc)*den*`VK2'*`KK'*`VK1' ) * den^3;
L TC = xb*( g_(1,rho)*(L2*`PL'+R2*`PR') - (1-xc)*den*kb(rho)*`VK2' )*`KK'*`VK1' * den^3;
.sort
if (count(ord,1) > 1) discard;
.sort
* projections onto gammabar^rho P_X (resp. pslash P_X); Tr_4[g^s P_X g_s P_Xbar] = 8 ; line-2 trace normalised to 1 below
L sL = Sig*g_(1,q)*`PR'/2;
L sR = Sig*g_(1,q)*`PL'/2;
L vL = Ver*g_(1,rho)*`PR'/8;
L vR = Ver*g_(1,rho)*`PL'/8;
L cL = (TA+TB+TC)*g_(1,rho)*`PR'/8;
L cR = (TA+TB+TC)*g_(1,rho)*`PL'/8;
L fL = (TA*(1-1/xc)+TB+TC*(1-1/xb))*g_(1,rho)*`PR'/8;
L fR = (TA*(1-1/xc)+TB+TC*(1-1/xb))*g_(1,rho)*`PL'/8;
L xL = (-TA/xc-TC/xb)*g_(1,rho)*`PR'/8;
.sort
Drop Sig,Ver,TA,TB,TC;
multiply gi_(2)/4;
trace4,1;
.sort
Dimension nh;
tracen,2;
.sort
Dimension 4;
id kh.kh = khh;
if (count(kh,1)) exit "kh left";
* integrate: den^(n+2) with rank 2n
ToTensor kb,tb;
id tb(?a) = tb(?a)*rk^nargs_(?a);
.sort
id khh^m? = rk^(2*m)*hatfac(m);
repeat id hatfac(m?{>0}) = (nh+2*m-2)*hatfac(m-1);
id hatfac(0) = 1;
.sort
id den^n? = den^n*invfac_(n-1)/2^(n-2);
.sort
id den^n?{>0}*rk^m? = dl(2*n-4-m);
id den^n?{>0} = dl(2*n-4);
id dl(0) = 1;
id dl(n?) = 0;
id tb(?a) = dd_(?a);
id ord = 1;
id nh = -2*ep;
* times Gamma(eps) -> 1/ep ; keep the finite part
multiply 1/ep;
.sort
if (count(ep,1) > 0) discard;
id p.q = 1;
.sort
Hide sL,sR,vL,vR,cL,cR,fL,fR,xL;
.sort
* ===================== NDR (vector-like, D-dim) =====================
Dimension DD;
Indices mD,nD,rD;
Vectors kD,pD,qD;
Tensor tD;
L nSig = ( g_(1,mD)*(g_(1,kD)+ord*g_(1,pD))*g_(1,mD) - (1-xb)*den*g_(1,kD)*(g_(1,kD)+ord*g_(1,pD))*g_(1,kD) )
         * den^2*(1-2*ord*kD.pD*den);
L nVer = ( g_(1,mD)*g_(1,kD)*g_(1,rD)*g_(1,kD)*g_(1,mD) - (1-xb)*den*g_(1,kD)*g_(1,kD)*g_(1,rD)*g_(1,kD)*g_(1,kD) )*den^3;
L nTA = xc*g_(1,kD)*g_(1,kD)*( g_(1,rD) - (1-xb)*den*kD(rD)*g_(1,kD) )*den^3;
L nTB = -2*kD(rD)*( g_(1,mD)*g_(1,kD)*g_(1,mD) - (1-xb*xc)*den*g_(1,kD)*g_(1,kD)*g_(1,kD) )*den^3;
L nTC = xb*( g_(1,rD) - (1-xc)*den*kD(rD)*g_(1,kD) )*g_(1,kD)*g_(1,kD)*den^3;
.sort
if (count(ord,1) > 1) discard;
.sort
L ns = nSig*g_(1,qD)/4;
L nv = nVer*g_(1,rD)/(4*DD);
L nc = (nTA+nTB+nTC)*g_(1,rD)/(4*DD);
L nf = (nTA*(1-1/xc)+nTB+nTC*(1-1/xb))*g_(1,rD)/(4*DD);
L nx = (-nTA/xc-nTC/xb)*g_(1,rD)/(4*DD);
.sort
Drop nSig,nVer,nTA,nTB,nTC;
tracen,1;
.sort
ToTensor kD,tD;
id tD(?a) = tD(?a)*rk^nargs_(?a);
.sort
id den^n? = den^n*invfac_(n-1)/2^(n-2);
.sort
id den^n?{>0}*rk^m? = dl(2*n-4-m);
id den^n?{>0} = dl(2*n-4);
id dl(0) = 1;
id dl(n?) = 0;
id tD(?a) = dd_(?a);
id ord = 1;
id pD.qD = 1;
id DD = 4-2*ep;
* NDR blocks keep their pole (coefficient of 1/ep) for the checks, and the finite part
multiply 1/ep;
.sort
if (count(ep,1) < -1) exit "double pole";
if (count(ep,1) > 0) discard;
.sort
Unhide sL,sR,vL,vR,cL,cR,fL,fR,xL;
.sort
* differences: BMHV - NDR (finite parts); NDR finite parts carry the same Gamma(eps) normalisation
L dSL = sL - L2*L1*ns;
L dSR = sR - R2*R1*ns;
L dVL = vL - L2*aL*L1*nv;
L dVR = vR - R2*aR*R1*nv;
L dCL = cL - L2*L1*nc;
L dCR = cR - R2*R1*nc;
L dFL = fL - L2*L1*nf;
L dFR = fR - R2*R1*nf;
L dXL = xL - L2*L1*nx;
.sort
On Statistics;
Format 150;
Bracket ep;
Print +s sL,sR,vL,ns,nv,nc,nf,nx,dSL,dSR,dVL,dVR,dCL,dCR,dFL,dFR,dXL;
.end

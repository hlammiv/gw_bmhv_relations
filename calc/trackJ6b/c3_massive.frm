#-
#include ../trackM4/form_hdr.txt
* Track J6b, broken-phase check of the building blocks of c1_vertex.frm with the physical propagators:
* massless fermions (dF = 1/k^2), massive gauge bosons in R_xi gauge,
*   P_b(k) = [ g - (1-xb) k k dLb ] dBb ,  dBb = 1/(k^2+M_b^2), dLb = 1/(k^2+xb M_b^2)   (Euclidean denominators;
* the overall signs follow the homogeneity rule of c1/b1: every term (k^2)^s / (s+2 denominators) has the same sign).
* No IR regulator is needed: at zero external momenta and massive bosons all integrals are IR finite.
* Output: traced numerators as polynomials in kb2, kh2 and the denominator symbols; integrated in c4_massive.py.
Off Statistics;
Symbols xb,xc,nh,l1,r1,h1,l2,r2,h2,aL,aR,kh2,kb2,ord,dF,dB1,dL1,dB2,dL2,ab,ac;
Vectors p,kb,kh;
Indices mu,nu,rho,si;
Dimension nh;
Indices al,be;
Dimension 4;
Tensor ktens;
#define PL "(g7_(1)/2)"
#define PR "(g6_(1)/2)"
#define KS "(g_(1,kb)+g5_(1)*g_(2,kh))"
#define KH "(g5_(1)*g_(2,kh))"
#define KK "(kb.kb+kh.kh)"
#define GK1 "(g_(1,kb)*(l1*`PL'+r1*`PR')+`KH'*h1)"
#define GK2 "(g_(1,kb)*(l2*`PL'+r2*`PR')+`KH'*h2)"
#define GR1 "(g_(1,rho)*(l1*`PL'+r1*`PR'))"
#define GR2 "(g_(1,rho)*(l2*`PL'+r2*`PR'))"
* ab = 1-xb, ac = 1-xc
* ---- self-energy, order p (fermion momentum k+p, 1/(k+p)^2 = dF - 2 k.p dF^2)
L SB = ( g_(1,mu)*(l2*`PL'+r2*`PR') * (`KS'+ord*g_(1,p)) * g_(1,mu)*(l1*`PL'+r1*`PR')
       + g5_(1)*g_(2,al)*h2 * (`KS'+ord*g_(1,p)) * g5_(1)*g_(2,al)*h1
       - ab*dL1*`GK2' * (`KS'+ord*g_(1,p)) * `GK1' ) * dF*dB1*(1-ord*2*kb.p*dF);
L SN = ( g_(1,mu)*(`KS'+ord*g_(1,p))*g_(1,mu) + g5_(1)*g_(2,al)*(`KS'+ord*g_(1,p))*g5_(1)*g_(2,al)
       - ab*dL1*`KS'*(`KS'+ord*g_(1,p))*`KS' ) * dF*dB1*(1-ord*2*kb.p*dF);
* ---- abelian vertex
L VB = ( g_(1,mu)*(l2*`PL'+r2*`PR') * `KS'*g_(1,rho)*(aL*`PL'+aR*`PR')*`KS' * g_(1,mu)*(l1*`PL'+r1*`PR')
       + g5_(1)*g_(2,al)*h2 * `KS'*g_(1,rho)*(aL*`PL'+aR*`PR')*`KS' * g5_(1)*g_(2,al)*h1
       - ab*dL1*`GK2' * `KS'*g_(1,rho)*(aL*`PL'+aR*`PR')*`KS' * `GK1' ) * dF^2*dB1;
L VN = ( g_(1,mu)*`KS'*g_(1,rho)*`KS'*g_(1,mu) + g5_(1)*g_(2,al)*`KS'*g_(1,rho)*`KS'*g5_(1)*g_(2,al)
       - ab*dL1*`KS'*`KS'*g_(1,rho)*`KS'*`KS' ) * dF^2*dB1;
* ---- triangle: boson b (vertex 1, M1, xb), boson c (vertex 2, M2, xc)
*  Brho = vertex b contracted with P_b and g_{rho mu};  Bk = vertex b contracted with P_b k
L T1B = `GK2'*(1-ac*`KK'*dL2) * `KS' * ( `GR1' - ab*`GK1'*kb(rho)*dL1 ) * dF*dB1*dB2;
L T2B = -2*kb(rho)*( g_(1,mu)*(l2*`PL'+r2*`PR')*`KS'*g_(1,mu)*(l1*`PL'+r1*`PR') + g5_(1)*g_(2,al)*h2*`KS'*g5_(1)*g_(2,al)*h1
        - (ac*dL2+ab*dL1)*`GK2'*`KS'*`GK1' + ab*ac*dL1*dL2*`KK'*`GK2'*`KS'*`GK1' ) * dF*dB1*dB2;
L T3B = ( `GR2' - ac*`GK2'*kb(rho)*dL2 ) * `KS' * `GK1'*(1-ab*`KK'*dL1) * dF*dB1*dB2;
L T1N = `KS'*(1-ac*`KK'*dL2) * `KS' * ( g_(1,rho) - ab*`KS'*kb(rho)*dL1 ) * dF*dB1*dB2;
L T2N = -2*kb(rho)*( g_(1,mu)*`KS'*g_(1,mu) + g5_(1)*g_(2,al)*`KS'*g5_(1)*g_(2,al)
        - (ac*dL2+ab*dL1)*`KS'*`KS'*`KS' + ab*ac*dL1*dL2*`KK'*`KS'*`KS'*`KS' ) * dF*dB1*dB2;
L T3N = ( g_(1,rho) - ac*`KS'*kb(rho)*dL2 ) * `KS' * `KS'*(1-ab*`KK'*dL1) * dF*dB1*dB2;
.sort
if (count(ord,1) > 1) discard;
.sort
L sbL = SB*g_(1,rho)*`PR'/2;
L sbR = SB*g_(1,rho)*`PL'/2;
L sn  = SN*g_(1,rho)/4;
L vbL = VB*g_(1,rho)*`PR'/8;
L vbR = VB*g_(1,rho)*`PL'/8;
L vn  = VN*g_(1,rho)/16;
L tcL = (T1B+T2B+T3B)*g_(1,rho)*`PR'/8;
L tcR = (T1B+T2B+T3B)*g_(1,rho)*`PL'/8;
L tfL = (T1B*(1-1/xc)+T2B+T3B*(1-1/xb))*g_(1,rho)*`PR'/8;
L tfR = (T1B*(1-1/xc)+T2B+T3B*(1-1/xb))*g_(1,rho)*`PL'/8;
L tcN = (T1N+T2N+T3N)*g_(1,rho)/16;
L tfN = (T1N*(1-1/xc)+T2N+T3N*(1-1/xb))*g_(1,rho)/16;
.sort
Drop SB,SN,VB,VN,T1B,T2B,T3B,T1N,T2N,T3N;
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
if (count(ktens,1)) exit "tensor rank not reduced";
.sort
id ord = 1;
id p(rho) = 1;
id ab = 1-xb;
id ac = 1-xc;
.sort
On Statistics;
Format 200;
Print +s sbL,sbR,sn,vbL,vbR,vn,tcL,tcR,tfL,tfR,tcN,tfN;
.end

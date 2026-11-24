#-
#include ../trackM4/form_hdr.txt
* Track J6, method A: one-loop Delta-insertion <Delta_a psi psibar> in BMHV with
* general 4-dim generators (T_L,T_R) and evanescent couplings That.
* gamma-hat^mu = gamma5 (x) Gamma-hat^mu : line 1 = 4-dim Clifford, line 2 = (D-4)-dim Clifford.
* Tags: l1,r1,h1 = generator at the vertex next to the incoming psi(p)  (T_L^b, T_R^b, That^b)
*       l2,r2,h2 = generator at the vertex next to the outgoing psibar(p+q)
*       aL,aR    = T_L^a, T_R^a of the varied direction a (Delta2 = -alpha psibar ghat (T_R-T_L) g5 d psi)
*       w1,w2,w3 : Delta3 words  That^b T^a_X ; T^a_X That^b ; i f^{abc} That^c
* Output: m = N1 - N2a - N2b with [Delta.Gamma]^(1) = alpha^a psibar(p+q) (i/16pi^2) m psi(p).
Off Statistics;
Symbols D,ep,xi,nh,l1,r1,h1,l2,r2,h2,aL,aR,w1,w2,w3,dinv,kh2,kb2,Gam,x,ord;
Vectors p,q,kb,kh;
Indices mu,nu,rho;
Symbols n1,n2,n3;
Dimension nh;
Indices al,be;
Dimension 4;
Tensor ktens;
CFunction I;

* building blocks on the fermion line (line 1: 4-dim; line 2: hat)
#define PL "(g7_(1)/2)"
#define PR "(g6_(1)/2)"
#procedure hatg(ix)
  g5_(1)*g_(2,`ix')
#endprocedure
* slashes: full k-slash = kbar-slash + khat-slash
#define KS "(g_(1,kb)+g5_(1)*g_(2,kh))"
#define KH "(g5_(1)*g_(2,kh))"

* ---------- D1 : V2 S(k+p+q) [khat g5 (aR-aL)] S(k+p) V1 P/den
* metric part: bar-bar (4-dim index mu) + hat-hat (index al)
L N1g = ( g_(1,mu)*(l2*`PL'+r2*`PR') * (`KS'+ord*g_(1,p)+ord*g_(1,q)) * `KH'*g5_(1)*(aR-aL) * (`KS'+ord*g_(1,p)) * g_(1,mu)*(l1*`PL'+r1*`PR')
        + g5_(1)*g_(2,al)*h2 * (`KS'+ord*g_(1,p)+ord*g_(1,q)) * `KH'*g5_(1)*(aR-aL) * (`KS'+ord*g_(1,p)) * g5_(1)*g_(2,al)*h1 )
        * dinv^3*(1 - ord*2*(2*kb.p+kb.q)*dinv);
L N1x = -(1-xi)*( (g_(1,kb)*(l2*`PL'+r2*`PR')+`KH'*h2) * (`KS'+ord*g_(1,p)+ord*g_(1,q)) * `KH'*g5_(1)*(aR-aL) * (`KS'+ord*g_(1,p)) * (g_(1,kb)*(l1*`PL'+r1*`PR')+`KH'*h1) )
        * dinv^4*(1 - ord*2*(2*kb.p+kb.q)*dinv);
* ---------- D2a : V2 S(k+p+q) Delta3^mu P ;  Delta3 = ghat^mu ( w1 (aL PL + aR PR) - w2 (aL PR + aR PL) + w3 )
L N2ag = ( g5_(1)*g_(2,al)*h2 * (`KS'+ord*g_(1,p)+ord*g_(1,q)) * g5_(1)*g_(2,al)*( w1*(aL*`PL'+aR*`PR') - w2*(aL*`PR'+aR*`PL') + w3 ) )
        * dinv^2*(1 - ord*2*(kb.p+kb.q)*dinv);
L N2ax = -(1-xi)*( (g_(1,kb)*(l2*`PL'+r2*`PR')+`KH'*h2) * (`KS'+ord*g_(1,p)+ord*g_(1,q)) * `KH'*( w1*(aL*`PL'+aR*`PR') - w2*(aL*`PR'+aR*`PL') + w3 ) )
        * dinv^3*(1 - ord*2*(kb.p+kb.q)*dinv);
* ---------- D2b : Delta3^mu S(k+p) V1 P
L N2bg = ( g5_(1)*g_(2,al)*( w1*(aL*`PL'+aR*`PR') - w2*(aL*`PR'+aR*`PL') + w3 ) * (`KS'+ord*g_(1,p)) * g5_(1)*g_(2,al)*h1 )
        * dinv^2*(1 - ord*2*(kb.p)*dinv);
L N2bx = -(1-xi)*( `KH'*( w1*(aL*`PL'+aR*`PR') - w2*(aL*`PR'+aR*`PL') + w3 ) * (`KS'+ord*g_(1,p)) * (g_(1,kb)*(l1*`PL'+r1*`PR')+`KH'*h1) )
        * dinv^3*(1 - ord*2*(kb.p)*dinv);
.sort
* keep exactly first order in external momenta
if (count(ord,1) != 1) discard;
id ord = 1;
.sort
* project line 1 onto  v-slash P_L (x=+1 tag 'L') and v-slash P_R
L mL = (N1g+N1x-N2ag-N2ax-N2bg-N2bx)*g_(1,rho)*`PR'/2;
L mR = (N1g+N1x-N2ag-N2ax-N2bg-N2bx)*g_(1,rho)*`PL'/2;
L t2 = gi_(2);
.sort
Drop N1g,N1x,N2ag,N2ax,N2bg,N2bx;
trace4,1;
.sort
Dimension nh;
tracen,2;
.sort
Dimension 4;
id kh.kh = kh2;
.sort
Skip t2;
* line-2 unit trace normalisation
multiply 1/4;
* tensor reduction of kbar in 4 dimensions
ToTensor kb,ktens;
if (match(ktens(mu?,nu?,rho?,al?,be?,?a))) exit "rank too high";
id ktens(mu?,nu?,rho?,al?) = kb2^2*dd_(mu,nu,rho,al)/24;
id ktens(mu?,nu?) = kb2*d_(mu,nu)/4;
id ktens(mu?) = 0;
id ktens(mu?,nu?,rho?) = 0;
.sort
Skip t2;
* integrals: kb2^a kh2^b dinv^c , a+b-c=-2 :  (a+1)! * Poch(nh/2,b)/(a+b+1)! * Gam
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
* nh = D-4 = -2 ep ; Gam = 1/ep (finite part of nh*Gam only)
id nh = -2*ep;
id Gam = 1/ep;
.sort
Skip t2;
if (count(ep,1) > 0) discard;
.sort
On Statistics;
Format 150;
Bracket ep,p,q;
Print +s mL,mR,t2;
.end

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
S dd,xi;
Dimension dd;
I ZMU,ZRHO,ZSIG;
* X^mu = g^rho S(p-k) g^mu S(p-k) g^sig [d_rho,sig - (1-xi) k k/k^2]/k^2 ; p1 = k, p2 = p-k
L P1 = (g_(1,ZMU,ZRHO,p2,ZMU,p2,ZSIG)*d_(ZRHO,ZSIG) - (1-xi)*g_(1,ZMU,p1,p2,ZMU,p2,p1)/p1.p1)/p1.p1/p2.p2^2*vx(Q,-p1,-p2)*vx(-Q,p1,p2);
L P2 = (g_(1,Q,ZRHO,p2,Q,p2,ZSIG)*d_(ZRHO,ZSIG) - (1-xi)*g_(1,Q,p1,p2,Q,p2,p1)/p1.p1)/p1.p1/p2.p2^2*vx(Q,-p1,-p2)*vx(-Q,p1,p2);
tracen,1;
Contract;
.sort
Dimension 4;
#call Forcer(msbarexpand=2,keepzeta2)
B ep,xi;
Format nospaces;
P +s;
.end

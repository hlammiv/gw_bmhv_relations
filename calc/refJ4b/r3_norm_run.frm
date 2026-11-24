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
#-
#include- forcer.h
L B1 = p1.p1^-1*p2.p2^-1*vx(Q,p1,-p2)*vx(-Q,p2,-p1);
L B2 = p1.p1^-1*p2.p2^-1*p3.p3^-1*p5.p5^-1*p6.p6^-1*vx(Q,p1,-p2)*vx(-Q,p2,-p6)*vx(p6,-p3,-p5)*vx(p3,p5,-p1);
L B3 = p1.p1^-1*p2.p2^-1*p3.p3^-1*p4.p4^-1*p5.p5^-1*vx(Q,p1,-p2)*vx(-Q,p4,-p3)*vx(p2,-p4,-p5)*vx(p3,p5,-p1);
#call Forcer(msbarexpand=3,keepzeta2)
B ep;
Print +s;
.end

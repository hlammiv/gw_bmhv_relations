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
Vectors l,s1,s2,s3,s4,s5,ep1,ep2,ep3;
Indices al;
Symbols dA,dB,h;
Tensor tl;
CFunction ff;
Local F = g5_(1)*g_(1,al)*(-i_*(g_(1,l)+g_(1,s1))+dA*gi_(1))*g_(1,ep2)*(-i_*(g_(1,l)+g_(1,s2))+dA*gi_(1))*g_(1,ep3)*(-i_*(g_(1,l)+g_(1,s3))+dA*gi_(1))*g_(1,al)*(-i_*(g_(1,l)+g_(1,s4))+dB*gi_(1))*g_(1,ep1)*(-i_*(g_(1,l)+g_(1,s5))+dB*gi_(1));
if ( count(dA,1) == 1 ) discard;
if ( count(dA,1) == 3 ) discard;
if ( count(dB,1) == 1 ) discard;
if ( count(dB,1) == 3 ) discard;
.sort
trace4,1;
.sort
totensor l,tl;
id tl(?a) = ff(nargs_(?a))*tl(?a);
id ff(1)*tl(?a) = 0;
id ff(3)*tl(?a) = 0;
id ff(5)*tl(?a) = 0;
id ff(2)*tl(?a) = h*dd_(?a);
id ff(4)*tl(?a) = h^2*dd_(?a);
contract;
.sort
Format 255;
Bracket dA,dB,h;
Print +s;
.end

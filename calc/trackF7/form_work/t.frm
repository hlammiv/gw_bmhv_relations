Vectors l,p,q,r,s;
Symbols h;
Tensor tl;
CFunction ff;
Local A = l.l^2;
Local B = l.p*l.q*l.r*l.s;
Local C = g5_(1)*g_(1,p)*g_(1,q)*g_(1,r)*g_(1,s);
trace4,1;
.sort
totensor l,tl;
id tl(?a) = ff(nargs_(?a))*tl(?a);
id ff(2)*tl(?a) = h*dd_(?a);
id ff(4)*tl(?a) = h^2*dd_(?a);
contract;
Print;
.end

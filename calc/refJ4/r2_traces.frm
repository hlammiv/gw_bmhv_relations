#-
Off statistics;
Dimension 4;
Vectors q,l;
Indices mu,a,b,c,d;
Symbols QQ,QL,LL;
Local T0 = g_(1,mu)*g_(1,a)*g_(1,mu)*g_(1,b)*d_(a,c)*d_(d,b)*g_(2,c)*g_(2,l)*g_(2,d)*(g_(2,l)-g_(2,q));
Local T1 = g_(1,mu)*g_(1,a)*g_(1,mu)*g_(1,b)*d_(a,c)*d_(d,b)*d_(c,d);
Local T2 = g_(1,mu)*g_(1,a)*g_(1,mu)*g_(1,b)*d_(a,c)*d_(d,b)*q(c)*q(d);
Local T3 = g_(1,mu)*g_(1,a)*g_(1,mu)*g_(1,b)*d_(a,c)*q(d)*q(b)*g_(2,c)*g_(2,l)*g_(2,d)*(g_(2,l)-g_(2,q));
Local T4 = g_(1,mu)*g_(1,a)*g_(1,mu)*g_(1,b)*d_(a,c)*q(d)*q(b)*d_(c,d);
Local T5 = g_(1,mu)*g_(1,a)*g_(1,mu)*g_(1,b)*d_(a,c)*q(d)*q(b)*q(c)*q(d);
Local T6 = g_(1,mu)*g_(1,a)*g_(1,mu)*g_(1,b)*q(a)*q(c)*d_(d,b)*g_(2,c)*g_(2,l)*g_(2,d)*(g_(2,l)-g_(2,q));
Local T7 = g_(1,mu)*g_(1,a)*g_(1,mu)*g_(1,b)*q(a)*q(c)*d_(d,b)*d_(c,d);
Local T8 = g_(1,mu)*g_(1,a)*g_(1,mu)*g_(1,b)*q(a)*q(c)*d_(d,b)*q(c)*q(d);
Local T9 = g_(1,mu)*g_(1,a)*g_(1,mu)*g_(1,b)*q(a)*q(c)*q(d)*q(b)*g_(2,c)*g_(2,l)*g_(2,d)*(g_(2,l)-g_(2,q));
Local T10 = g_(1,mu)*g_(1,a)*g_(1,mu)*g_(1,b)*q(a)*q(c)*q(d)*q(b)*d_(c,d);
Local T11 = g_(1,mu)*g_(1,a)*g_(1,mu)*g_(1,b)*q(a)*q(c)*q(d)*q(b)*q(c)*q(d);
trace4,2;
trace4,1;
contract;
id q.q = QQ;
id q.l = QL;
id l.l = LL;
.sort
Format nospaces;
Format 255;
Print;
.end

# Referee Track M: charge arithmetic of claim 4 (exact rationals).
from fractions import Fraction as Fr
from itertools import combinations_with_replacement
def tr(ys, n): return sum(Fr(y)**n for y in ys)
# Standard Model, one generation, Y = Q - T3, all fields written as right-handed Weyl fermions
# (left-handed doublets enter through their conjugates, Y -> -Y): u_R 3x(2/3), d_R 3x(-1/3), e_R (-1), Q_L^c 6x(-1/6), L_L^c 2x(+1/2)
sm = [Fr(2,3)]*3 + [Fr(-1,3)]*3 + [Fr(-1)] + [Fr(-1,6)]*6 + [Fr(1,2)]*2
print("SM (Y=Q-T3, 15 Weyl fermions): TrY, TrY^2, TrY^3, TrY^5 =", [str(tr(sm,n)) for n in (1,2,3,5)])
print("  with Y = 2(Q-T3): TrY^5 =", tr([2*y for y in sm],5), "; adding nu_R (Y=0) changes nothing; three generations: TrY^2 =", 3*tr(sm,2))
ex = [1,5,-7,-8,9]
print("{1,5,-7,-8,9}: TrY, TrY^3, TrY^5 =", [str(tr(ex,n)) for n in (1,3,5)])
# four charges with TrY=0: a^3+b^3+c^3-(a+b+c)^3 = -3(a+b)(b+c)(c+a): checked on a grid
ok = all(a**3+b**3+c**3-(a+b+c)**3 == -3*(a+b)*(b+c)*(c+a) for a in range(-6,7) for b in range(-6,7) for c in range(-6,7))
print("identity a^3+b^3+c^3-(a+b+c)^3 = -3(a+b)(b+c)(c+a):", ok, " => <=4 charges with TrY=TrY^3=0 are vector-like pairs (or zero)")
# brute force: no 4-charge integer solution with TrY^5 != 0, smallest 5-charge ones
R = range(-12,13)
sol4 = [c for c in combinations_with_replacement(R,4) if sum(c)==0 and sum(x**3 for x in c)==0 and sum(x**5 for x in c)!=0]
print("4 integer charges |y|<=12 with TrY=TrY^3=0, TrY^5!=0:", len(sol4))
R = range(-9,10)
sol5 = [c for c in combinations_with_replacement(R,5) if 0 not in c and sum(c)==0 and sum(x**3 for x in c)==0 and sum(x**5 for x in c)!=0]
print("5 integer charges |y|<=9:", len(sol5), "solutions, e.g.", sol5[:4])
# if only TrY^3 = 0 is imposed (as in the papers), fewer fermions suffice:
print("only TrY^3=0: {3,4,5,-6}: TrY^3 =", tr([3,4,5,-6],3), ", TrY^5 =", tr([3,4,5,-6],5), ", TrY =", tr([3,4,5,-6],1))

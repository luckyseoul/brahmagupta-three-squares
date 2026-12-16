"""First miss for all rational sections and the two other families.
Run beside verify_mod31.py. Assumes the group determination in Theorem 4.
"""
from math import isqrt, gcd
from fractions import Fraction as F
from verify_mod31 import plus, check

def subgroup(t, p, Pgenerates, order, multiple):
    A,B = 4*t**4 % p, 4*t**2 % p
    check((4*A**3+27*B**2)%p != 0)
    P,Q=(0,2*t%p),(1,(1+2*t*t)%p)
    G,R=(P,Q) if Pgenerates else (Q,P)
    points=[None]
    for j in range(order):
        points.append(plus(points[-1],G,A,p))
    check(points[-1] is None and len(set(points))==order and points[multiple]==R)
    check(all((y*y-x**3-A*x-B)%p==0 for x,y in points[1:-1]))
    check(all(x!=936%p for x,y in points[1:-1]))
    print("T",t,"prime",p,"order",order,"excluded X",936%p,"subgroup X values",
          [x for x,y in points[1:order//2+1]])

def verify():
    found=[]
    for w in range(2,isqrt(1465)+1):
        for v in range(1,w):
            x,y=w*w+v*v,2*w*v
            if x<=1465 and isqrt(x*y+1)**2==x*y+1: found.append((x,y))
    found.sort()
    # Earlier points are Brahmagupta with m=2,3,4,5; 3P at T=1
    # (2P=(1,-3), so the next chord has slope -5 and X=24);
    # 2P at T=2; P+Q at T=3.
    old=[(2*m*m*(m*m+1),2*m*m*(m*m-1)) for m in range(2,6)]
    old.extend([(1+12**2,24),(2**2+16**2,64),(3**2+28**2,168)])
    check(found==sorted(old)+[(1465,936)])
    print("Complete list through x=1465",found)
    x,y=1465,936
    w,v,c=36,13,1171
    check(x==w*w+v*v and y==2*w*v and c*c==1+x*y)
    # Primitivity excludes the ancient family, as on page 7.
    check(gcd(x,y)==1)
    # r/2 not a rational square excludes r=2m^2.
    check(F(c-1,2*y)==F(5,8))
    check(pow(5*pow(8,-1,61),30,61)==60)
    # T must be +/-36 or +/-13, and negating T only negates P.
    subgroup(w,151,False,10,8)
    subgroup(v,61,True,24,2)
    # Three polynomial identities in Theorem 6: each difference has
    # degree at most 16. Vanishing at 17 distinct inputs suffices.
    for T in range(1,18):
        for u,c in [(F(T**5,2),1+F(T**8,2))]+[
          (2*(T+e)*(T*T+e*T+1), (2*T*T+2*e*T+1)*2*(T+e)*(T*T+e*T+1)-e)
          for e in (-1,1)]:
            check(c*c==2*T*u*(T*T+u*u)+1)
    print("PASS")

if __name__=='__main__': verify()

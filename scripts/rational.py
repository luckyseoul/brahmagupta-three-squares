"""Slope criterion and exact parametrization of Brahmagupta's rational pairs.

python3 rational.py 5 1 10    # slope a/b=5, lines of height up to 10
No arguments runs the test suite. Trial division and the base-point search
favour transparency over speed. Large valid slopes may be expensive.
"""
from math import gcd, isqrt, lcm
from fractions import Fraction as F
import sys

def check(test):
    if not test:
        raise ArithmeticError("Certificate failed")

def odd_part(n):
    """Odd primes with odd valuation, n positive."""
    if n<=0: raise ValueError("expected a positive integer")
    while n%2==0: n//=2
    p=3
    while p*p<=n:
        odd=False
        while n%p==0:
            odd=not odd
            n//=p
        if odd: yield p
        p+=2
    if n>1: yield n

def admissible(a,b):
    if min(a,b)<=0 or gcd(a,b)!=1: raise ValueError("expected a positive reduced slope")
    return (a!=b and all(p%4==1 for p in odd_part(a))
            and all(p%8 in (1,7) for p in odd_part(abs(a-b)))
            and all(p%8 in (1,3) for p in odd_part(a+b)))

def base(a,b):
    if not admissible(a,b): return None
    D,N=a**4-b**4,2*a*b**3
    t=1
    while True:
        # v=i/j at height exactly t, ignoring its sign by symmetry.
        for i,j in [(i,t) for i in range(t)]+[(t,j) for j in range(1,t+1)]:
            if gcd(i,j)!=1: continue
            z=N*j*j+D*i*i
            if z>=0 and isqrt(z)**2==z: return F(isqrt(z),j),F(i,j)
        t+=1

def points(a,b,H):
    start=base(a,b)
    if start is None: return
    u0,v0=start
    yield start
    yield -u0,v0
    D=a**4-b**4
    for i in range(-H,H+1):
        for j in range(1,H+1):
            if gcd(i,j)!=1: continue
            m=F(i,j)
            delta=2*(D*v0-m*u0)/(m*m-D)
            yield u0+m*delta,v0+delta

def decode(a,b,U,v):
    D,N=a**4-b**4,2*a*b**3
    check(U*U-D*v*v==N)
    w=F(U+a*a*v,b*b)
    if w<=abs(v) or not v: return
    x,y=w*w+v*v,2*w*v
    c=1+F(a,b)*y
    if c<0: return
    check(x+y==(w+v)**2 and x-y==(w-v)**2 and c*c==x*y+1)
    check((c-1)/y==F(a,b))
    return x,y

def hilbert_two(D,N):
    # Independent dyadic check via the 2-adic Hilbert symbol.
    def part(d):
        v=0
        while d%2==0:
            v+=1
            d//=2
        return d,v
    u,s=part(D)
    v,t=part(N)
    return ((u-1)//2*((v-1)//2) + s*((v*v-1)//8) + t*((u*u-1)//8))%2==0

def test():
    cnt=0
    for a in range(1,101):
        for b in range(1,101):
            if gcd(a,b)>1 or not admissible(a,b): continue
            check(hilbert_two(a**4-b**4,2*a*b**3))
            cnt+=1
    print("Passed independent 2-adic check on",cnt,"admissible slopes through 100.")
    count=pos=neg=0
    for a in range(1,17):
        for b in range(1,17):
            if gcd(a,b)>1 or not admissible(a,b): continue
            count+=1
            for U,v in set(points(a,b,12)):
                pair=decode(a,b,U,v)
                if pair:
                    pos+=pair[1]>0
                    neg+=pair[1]<0
    print(count,"small slopes generated",pos,"positive and",neg,"negative-y pairs.")
    check(pos>0 and neg>0)
    check(decode(5,1,F(7),F(1,4))==(F(1405,8),F(53,8)))
    check(admissible(13,6) and not admissible(3,1))
    print("PASS")

if __name__=="__main__":
    if len(sys.argv)==1: test()
    else:
        a,b,H=map(int,sys.argv[1:])
        print("Admissible:",admissible(a,b))
        for U,v in sorted(set(points(a,b,H))):
            pair=decode(a,b,U,v)
            if pair: print(*pair)

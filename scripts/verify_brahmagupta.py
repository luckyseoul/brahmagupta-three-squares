"""Exact generation of positive integral pairs in Brahmagupta's square problem.

Run with no arguments for regression checks. To list each orbit's first two
pairs at slope 13/6, run python3 verify_brahmagupta.py 13 6 2.
Only the Python 3.10+ standard library is used.
"""

from math import gcd, isqrt
from sys import argv


def check(condition):
    if not condition:
        raise ArithmeticError("Verification failed")


def square(n):
    return n >= 0 and isqrt(n)**2 == n


def cf(D, P=0, Q=1):
    """Pairs of adjacent convergents of (P+sqrt(D))/Q."""
    h = isqrt(D)
    check(h*h < D and (D - P*P) % Q == 0)
    r, s, p, q = 0, 1, 1, 0
    while True:
        a = (P + h + (Q < 0)) // Q
        r, s, p, q = p, q, a*p+r, a*q+s
        check(abs(p*s-q*r) == 1 and q > 0)
        yield p, q, r, s
        P = a*Q - P
        check((D-P*P) % Q == 0)
        Q = (D-P*P)//Q


def fundamental(D):
    for h, k, _, _ in cf(D):
        if h*h-D*k*k == 1:
            return h, k


def data(a,b):
    if not a > b > 0 or gcd(a,b) != 1:
        raise ValueError("Expected coprime integers a>b>0")
    D, N = a**4-b**4, 2*a*b**3
    h,k = fundamental(D)
    return D,N,h,k


def decode(a,b,U,v):
    D, N = a**4-b**4, 2*a*b**3
    check(U > 0 and v > 0 and U*U-D*v*v == N)
    w, rem = divmod(U+a*a*v,b*b)
    check(rem == 0 and w > v)
    x, y = w*w + v*v, 2*w*v
    c = isqrt(x*y+1)
    check((c-1)*b == a*y and c*c == x*y+1)
    check(x+y == (w+v)**2 and x-y == (w-v)**2)
    return x,y


def seeds(a,b):
    D,N,h,k = data(a,b)
    limit = isqrt(k*k*N)
    Bmax = 1+isqrt((a*b)**2//D)
    out = []
    def form(w,v):
        return b*b*(w*w+v*v)-2*a*a*w*v
    g = cf(D,a*a,b*b)
    p,q,r,s = next(g)
    while q <= limit:
        p1,q1,_,_ = next(g)
        f = form(p,q)
        e = form(r,s)
        cross = form(p+r,q+s)-f-e
        for B in range(-Bmax,Bmax+1):
            linear,constant = cross*B,e*B*B-2*a*b
            disc = linear**2-4*f*constant
            if not square(disc):
                continue
            for signroot in {isqrt(disc),-isqrt(disc)}:
                A, rem = divmod(signroot-linear,2*f)
                if rem:
                    continue
                v = A*q+B*s
                w = A*p+B*r
                if not (q <= v < q1 and v <= limit and w > v):
                    continue
                U = b*b*w-a*a*v
                decode(a,b,U,v)
                out.append((U,v))
        r,s,p,q = p,q,p1,q1
    check(len(set(out))==len(out))
    return sorted(out)


def orbit(a,b,U,v,count):
    D,N,h,k = data(a,b)
    for _ in range(count):
        yield decode(a,b,U,v)
        U,v = h*U+D*k*v,k*U+h*v


def trial(a,b):
    """Exhaustive search over v. Only used on small fundamental units."""
    D,N,h,k = data(a,b)
    ret = []
    for v in range(1,isqrt(k*k*N)+1):
        U = isqrt(N+D*v*v)
        if U*U-D*v*v == N and (U+a*a*v)%(b*b) == 0:
            ret.append((U,v))
    return ret


def run():
    tests = 0
    for a in range(2,65):
        for b in range(1,a):
            if gcd(a,b)>1:
                continue
            D,N,h,k = data(a,b)
            if k*k*N <= 100000**2:
                check(seeds(a,b)==trial(a,b))
                tests += 1
    print("Direct seed scans matched for",tests,"slopes.")
    found = []
    for w in range(2,32):
        for v in range(1,w):
            x,y = w*w+v*v, 2*w*v
            if x>1000 or not square(x*y+1):
                continue
            c = isqrt(x*y+1)
            g = gcd(c-1,y)
            a,b = (c-1)//g, y//g
            D,N,h,k = data(a,b)
            U = b*b*w-a*a*v
            i=0
            while v*v>N*k*k:
                U,v=h*U-D*k*v, h*v-k*U
                i+=1
            check((U,v) in seeds(a,b))
            check(list(orbit(a,b,U,v,i+1))[-1]==(x,y))
            found.append((x,y,a,b,i))
    print("All 0 < y < x <= 1000 as (x,y,a,b,orbit index)")
    print(sorted(found))
    check(len(found)==6)
    for a in range(2,1001):
        v=isqrt(2*a)
        check(seeds(a,1)==([(a*a*v,v)] if v*v==2*a else []))
    print("Classified all integral slopes 2 through 1000.")
    a,b=13,6
    print("Slope",a,b,"(D,N,h,k)",data(a,b))
    S=seeds(a,b)
    print("All (U,v) seeds",S)
    print("Starts of each orbit", [decode(a,b,*seed) for seed in S])
    check((501,3) in S)
    for seed in S:
        for x,y in orbit(a,b,*seed,8):
            check(square(x+y) and square(x-y) and square(x*y+1))
    print("First two members of the orbit through (793,168)")
    print(list(orbit(a,b,501,3,2)))
    print("PASS")


if __name__ == "__main__":
    if len(argv)==1:
        run()
    else:
        a,b,count=map(int,argv[1:])
        print("Slope",a,b,"(D,N,h,k)",data(a,b))
        S=seeds(a,b)
        print("Number of disjoint orbits",len(S))
        for U,v in S:
            print("Seed",U,v)
            for x,y in orbit(a,b,U,v,count):
                print(x,y)

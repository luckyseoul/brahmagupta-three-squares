"""Exact certificates for the exclusions mod 11 and 31.

Run with Python 3.10 or later, using only the standard library. This checks
the finite arithmetic in the density proof, not the general proof itself.
M acts on column vectors (w,v). Matrices are tuples in row-major order.
"""
from math import gcd, isqrt

MOD = 11 * 31
I = (1, 0, 0, 1)


def check(ok):
    if not ok:
        raise ArithmeticError("Certificate check failed")


def plus(P, Q, A, p):
    """Sum on Y^2=X^3+AX+B over the prime field. None is infinity."""
    if P is None:
        return Q
    if Q is None:
        return P
    x, y = P
    u, v = Q
    if x == u and (y + v) % p == 0:
        return None
    if P == Q:
        slope = (3 * x * x + A) * pow(2 * y, -1, p) % p
    else:
        slope = (v - y) * pow(u - x, -1, p) % p
    X = (slope * slope - x - u) % p
    return X, (slope * (x - X) - y) % p


def exclusions():
    w, v = 28, 3
    x, y = w*w + v*v, 2*w*v
    c = isqrt(x*y+1)
    check((x, y, c) == (793, 168, 365) and x*y+1 == c*c)
    check(gcd(y, MOD) == 1)
    r = (c - 1) * pow(y, -1, MOD) % MOD
    check(r == 13 * pow(6, -1, MOD) % MOD)
    tests = (("r/2", r * pow(2, -1, 11), 11, 2),
             ("r-1", r - 1, 31, 27))
    for name, value, p, residue in tests:
        check(value % p == residue)
        check(pow(residue, (p-1)//2, p) == p-1)
        print(name, "is", residue, "mod", p, "and is a nonsquare.")
    p = 31
    check({t % p for t in (w, -w, v, -v)} == {3, 28})
    check(y % p == 13)
    for t in (3, 28):
        A, B = 4 * t**4 % p, 4 * t*t % p
        check((A, B) == (14, 5))
        check((4 * A**3 + 27 * B**2) % p == 26)
        P = (0, 2 * t % p)
        target = (y % p, 2 * t * c % p)
        Q = None
        points = []
        for _ in range(18):
            Q = plus(Q, P, A, p)
            points.append(Q)
        for X, Y in points[:-1] + [target]:
            check((Y*Y - X**3 - A*X - B) % p == 0)
        check(points[8] == (14, 0) and points[17] is None)
        check(len(set(points)) == 18)
        xs = [Q[0] for Q in points if Q is not None]
        check(xs[:9] == [0, 16, 12, 8, 17, 23, 5, 2, 14])
        check(13 not in xs)
        print("t =", t, "mod 31, P =", P, "order 18, first nine X =", xs[:9])
    print("Neither subgroup contains a point with X = 13.")


def pell(D):
    """Fundamental positive norm-one unit by continued fractions."""
    s = isqrt(D)
    check(s*s < D)
    m, d, q = 0, 1, s
    h0, h, k0, k = 1, q, 0, 1
    while h*h - D*k*k != 1:
        m = d*q - m
        d, rem = divmod(D - m*m, d)
        check(rem == 0 and d > 0)
        q = (m+s)//d
        h0, h, k0, k = h, q*h+h0, k, q*k+k0
    return h, k


def mul(M, N):
    a, b, c, d = M
    e, f, g, h = N
    return (a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h)


def reduce341(M):
    return tuple(z % MOD for z in M)


def certificate(a, b, sign, expected, order):
    # r=(c-1)/y has sign +1, R=(c+1)/y has sign -1.
    D = a**4 - b**4
    h, k = pell(D)
    M = (h+a*a*k, -b*b*k, b*b*k, h-a*a*k)
    A, B, C, E = M
    check(A*E-B*C == 1 and reduce341(M) == expected)
    power = I
    w, v = 28, 3
    for j in range(order + 1):
        check((reduce341(power) == I) == (j in (0, order)))
        check(w > v > 0)
        x, y = w*w + v*v, 2*w*v
        c, rem = divmod(a*y, b)
        check(rem == 0)
        c += sign
        check(c > 0 and c*c == x*y+1)
        check(x+y == (w+v)**2 and x-y == (w-v)**2)
        check(gcd(x, y) == 1)
        if j == order:
            check(y > 168)
            check((w % MOD, v % MOD, c % MOD) == (28, 3, 365 % MOD))
            break
        w, v = A*w + B*v, C*w + E*v
        power = reduce341(mul(power, M))
    print(f"Slope {a}/{b} has matrix {expected} mod 341, order {order}.")
    print("Checked primitive pairs through the first full modular period.")


if __name__ == "__main__":
    exclusions()
    certificate(13, 6, +1, (89, 22, 319, 144), 15)
    certificate(61, 28, -1, (71, 260, 81, 239), 44)
    print("PASS")

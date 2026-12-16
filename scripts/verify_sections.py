"""Finite arithmetic for Theorem 5 of AllSections.md, Python 3.10+."""
from math import gcd
from verify_mod31 import check, mul, pell, plus

p = 67
modulus = 11 * p
identity = (1, 0, 0, 1)


def matrix_mod(M, m):
    return tuple(t % m for t in M)


def check_orbit():
    a, b = 13, 6
    h, k = pell(a**4-b**4)
    M = (h+a*a*k, -b*b*k, b*b*k, h-a*a*k)
    check(matrix_mod(M, 11) == identity)
    check(matrix_mod(M, p) == (17, 33, 34, 3))
    S = identity
    w, v = 28, 3
    for n in range(35):
        check((S == identity) == (n in (0, 34)))
        if n == 4:
            check(matrix_mod(S, p) == (50, 40, 27, 31))
            x, y = w*w+v*v, 2*w*v
            c, r = divmod(a*y, b)
            c += 1
            check(r == 0 and c*c == x*y+1)
            check(x+y == (w+v)**2 and x-y == (w-v)**2)
            check(gcd(x, y) == gcd(y, modulus) == 1)
            check((w % p, v % p, y % p, c % p) == (46, 45, 53, 60))
            check((y % 11, c % 11) == (3, 2))
            check((c-1)*pow(2*y, -1, 11) % 11 == 2)
            check(all(t*t % 11 != 2 for t in range(11)))
            print("Index 4 has (w,v,y,c) = (46,45,53,60) mod 67.")
            print("Index 4 has (y,c) = (3,2) mod 11.")
        S = matrix_mod(mul(S, M), modulus)
        w, v = M[0]*w + M[1]*v, M[2]*w + M[3]*v
    print("Matrix order modulo 737 is 34.")


def check_subgroup(t, expected, order, multiple, coordinates):
    A, B = 4*t**4 % p, 4*t*t % p
    check((A, B, (4*A**3+27*B**2) % p) == expected)
    check(expected[2] != 0)
    P, Q = (0, 2*t % p), (1, (1+2*t*t) % p)
    target = (53, 2*t*60 % p)
    points = [None]
    for _ in range(order):
        points.append(plus(points[-1], Q, A, p))
    check(points[order] is None and len(set(points)) == order)
    check(points[multiple] == P)
    check(points[order-multiple] == (0, (-2*t) % p))
    for x, y in points[1:-1] + [target]:
        check((y*y-x**3-A*x-B) % p == 0)
    check([x for x, y in points[1:order//2+1]] == coordinates)
    check(all(x != 53 for x, y in points[1:-1]))
    print(f"T = {t}, P = {P}, Q = {Q}, order {order}, P = {multiple}Q.")
    print(f"First {order//2} finite X values: {coordinates}")


if __name__ == "__main__":
    check_orbit()
    check_subgroup(46, (54, 22, 59), 12, 9, [1, 34, 0, 28, 31, 24])
    check_subgroup(45, (29, 60, 54), 39, 34, [
        1, 47, 17, 63, 0, 34, 41, 5, 33, 25, 3, 32, 31, 44, 22, 12, 27, 37, 18
    ])
    print("Neither subgroup contains X = 53. PASS")

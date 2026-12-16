"""Independent checks for the Brahmagupta note (sympy for Pell/diophantine, own Hilbert symbol)."""
from math import isqrt, gcd
from fractions import Fraction as F
import sympy as sp
from sympy.solvers.diophantine.diophantine import diop_DN

def is_sq(n): return n >= 0 and isqrt(n) ** 2 == n
# brute-force integer solutions
sols = [(x, y) for x in range(2, 1501) for y in range(1, x) if is_sq(x + y) and is_sq(x - y) and is_sq(x * y + 1)]
print("solutions x<=1500:", sols)
print("x<=1000 count:", sum(1 for x, y in sols if x <= 1000))

def seeds(a, b):
    D, N = a**4 - b**4, 2 * a * b**3
    h, k = diop_DN(D, 1)[0]
    eps = sp.sqrt(D) * k + h
    reps = set()
    for x, y in diop_DN(D, N):
        for sx in (1, -1):
            for sy in (1, -1):
                U, v = sx * x, sy * y
                if U + v * sp.sqrt(D) < 0: U, v = -U, -v
                # move into (sqrt N, eps sqrt N]
                for _ in range(200):
                    Z = U + v * sp.sqrt(D)
                    if sp.N(Z - sp.sqrt(N), 80) <= 0:
                        U, v = h * U + D * k * v, k * U + h * v
                    elif sp.N(Z - eps * sp.sqrt(N), 80) > 0:
                        U, v = h * U - D * k * v, -k * U + h * v
                    else: break
                reps.add((int(U), int(v)))
    good = sorted([(U, v) for U, v in reps if v > 0 and (U + a * a * v) % (b * b) == 0], key=lambda t: t[1])
    return (h, k), good
(h, k), g = seeds(13, 6)
print("Pell unit for D=27265:", h, k, h*h - 27265*k*k)
print("seeds at 13/6:", [v for U, v in g])
for U, v in g[:2]:
    w = (U + 169 * v) // 36; print("  ->", (w*w + v*v, 2*w*v))
# integer slopes a=2m^2 exhaustive: check a=1..60
for a in range(2, 61):
    _, g1 = seeds(a, 1)
    m = isqrt(a // 2)
    assert (len(g1) > 0) == (2 * m * m == a), a
print("integer slopes 2..60: seeds exist exactly for a=2m^2")

# --- Hilbert symbol (generic, incl. p=2) for rational test
def hilbert(a, b, p):
    def split(x):
        e = 0
        while x % p == 0: x //= p; e += 1
        return e, x
    al, u = split(a); be, v = split(b)
    if p != 2:
        leg = lambda t: sp.legendre_symbol(t % p, p)
        s = (-1) ** (al * be * ((p - 1) // 2))
        return s * leg(u) ** be * leg(v) ** al
    eps = lambda t: ((t - 1) // 2) % 2
    om = lambda t: ((t * t - 1) // 8) % 2
    return (-1) ** ((eps(u) * eps(v) + al * om(v) + be * om(u)) % 2)
def rational_exists(a, b):
    D, N = a**4 - b**4, 2 * a * b**3
    ps = set(sp.factorint(abs(D))) | set(sp.factorint(N)) | {2}
    return all(hilbert(D, N, p) == 1 for p in ps) and not (D < 0 and N < 0)
def table_rule(a, b):
    def ok(n, classes, mod):
        return all((p % mod in classes) for p, e in sp.factorint(n).items() if p != 2 and e % 2 == 1)
    return ok(a, {1}, 4) and ok(abs(a - b), {1, 7}, 8) and ok(a + b, {1, 3}, 8)
cnt = mismatch = 0
for a in range(1, 101):
    for b in range(1, 101):
        if a == b or gcd(a, b) != 1: continue
        r, t = rational_exists(a, b), table_rule(a, b)
        cnt += t; mismatch += (r != t)
print("rational test: slopes passing table rule (1..100):", cnt, "mismatches vs full Hilbert symbols:", mismatch)
# slope 5 example
U, v = F(7), F(1, 4); D, N = 5**4 - 1, 10
assert U*U - D*v*v == N
w = U + 25 * v; print("slope 5 point:", (w*w + v*v, 2*w*v))

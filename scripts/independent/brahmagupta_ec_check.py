"""Independent elliptic-curve checks for the Brahmagupta note."""
import sympy as sp
from fractions import Fraction as F
from math import isqrt
T, z = sp.symbols('T z')
def on_curve(X, Y): return sp.simplify(sp.expand(Y**2 - (X**3 + 4*T**4*X + 4*T**2))) == 0
zeta = sp.exp(sp.I*sp.pi/4); i = sp.I
P = (sp.Integer(0), 2*T); Q = (sp.Integer(1), 1 + 2*T**2)
print("P,Q on E:", on_curve(*P), on_curve(*Q))
for j in range(8):
    Qj = (zeta**(2*j), zeta**(3*j) + 2*zeta**(-3*j)*T**2)
    assert on_curve(sp.expand(Qj[0]), sp.expand(Qj[1])), j
for s in (1, -1):
    assert on_curve(s*2*i*T**2, 2*T)
print("Q_j (j=0..7) and B+- on E: OK")
print("discriminant:", sp.factor(-16*(4*(4*T**4)**3 + 27*(4*T**2)**2)))
# group law over Q(T)
def add(A, B):
    (x1, y1), (x2, y2) = A, B
    if sp.simplify(x1 - x2) == 0:
        lam = (3*x1**2 + 4*T**4) / (2*y1)
    else:
        lam = (y2 - y1) / (x2 - x1)
    x3 = sp.simplify(lam**2 - x1 - x2); y3 = sp.simplify(lam*(x1 - x3) - y1)
    return (x3, y3)
neg = lambda A: (A[0], -A[1])
for name, S in [("2P", add(P, P)), ("P+Q", add(P, Q)), ("P-Q", add(P, neg(Q)))]:
    print(name, "u = X/(2T) =", sp.factor(S[0] / (2*T)))
# check 2Tu^3+2T^3u+1 square for the three u
for u in (T**5/2, 2*(T-1)*(T**2-T+1), 2*(T+1)*(T**2+T+1)):
    e = sp.expand(2*T*u**3 + 2*T**3*u + 1); r = sp.sqrt(sp.factor(e))
    print("  square:", sp.factor(e))
Tv = 3; u = 2*(Tv-1)*(Tv*Tv-Tv+1); print("T=3:", (Tv*Tv + u*u, 2*Tv*u))

# finite-field arithmetic
def ec_ops(p, A, B):
    def addp(P1, P2):
        if P1 is None: return P2
        if P2 is None: return P1
        (x1, y1), (x2, y2) = P1, P2
        if x1 == x2 and (y1 + y2) % p == 0: return None
        if P1 == P2: lam = (3*x1*x1 + A) * pow(2*y1, -1, p) % p
        else: lam = (y2 - y1) * pow(x2 - x1, -1, p) % p
        x3 = (lam*lam - x1 - x2) % p; return (x3, (lam*(x1 - x3) - y1) % p)
    return addp
def multiples(p, A, B, G):
    add_ = ec_ops(p, A, B); out = []; R = G
    while R is not None: out.append(R); R = add_(R, G)
    return out  # order = len(out)+1
# Theorem 3, mod 31, T=3
p = 31; A, B = 4*3**4 % p, 4*3**2 % p
print("mod 31 curve:", A, B, "disc!=0:", (4*A**3 + 27*B**2) % p)
mult = multiples(p, A, B, (0, 6)); print("order of (0,6):", len(mult)+1, "X coords j=1..9:", [m[0] for m in mult[:9]], "168 mod 31 =", 168 % 31)
print("13/6 mod 31 =", 13*pow(6,-1,31)%31, "r-1 nonsquare mod 31:", sp.legendre_symbol((13*pow(6,-1,31)-1)%31, 31),
      " r/2 mod 11 =", 13*pow(12,-1,11)%11, "legendre:", sp.legendre_symbol(13*pow(12,-1,11)%11, 11))
# residue class: 793,168: w=28 v=3 y=168 c=365 mod 341
print("(w,v,y,c) mod 341:", (28%341, 3, 168, 365%341))
# matrix M at 13/6 and its order mod 341, and mod 11/67
h, k = 71159335082224218877493249, 430952228008809659454720
a, b = 13, 6
Mx = sp.Matrix([[h + a*a*k, -b*b*k], [b*b*k, h - a*a*k]])
def order_mod(Mx, m):
    R = sp.eye(2); 
    for n in range(1, 2000):
        R = (R * Mx).applyfunc(lambda t: t % m)
        if R == sp.eye(2): return n
print("order of M mod 341:", order_mod(Mx, 341), " mod 11:", order_mod(Mx, 11), " mod 67:", order_mod(Mx, 67))
print("M mod 67:", Mx.applyfunc(lambda t: t % 67).tolist(), "M^4 mod 67:", (Mx**4).applyfunc(lambda t: t % 67).tolist())
wv = (Mx**4).applyfunc(lambda t: t % 67) * sp.Matrix([28, 3]); w4, v4 = [int(t) % 67 for t in wv]
y4 = 2*w4*v4 % 67
# c from r = 13/6: c = 1 + r*y
c4 = (1 + 13*pow(6, -1, 67)*y4) % 67
print("(w,v,y,c) mod 67 after 4 steps:", (w4, v4, y4, c4), " (y,c) mod 11:", (168 % 11, 365 % 11))
# Theorem 5 mod 67 tables
for T0 in (46, 45):
    p = 67; A, B = 4*T0**4 % p, 4*T0**2 % p
    add_ = ec_ops(p, A, B)
    mq = multiples(p, A, B, (1, (1 + 2*T0*T0) % p)); ordQ = len(mq) + 1
    Pp = (0, 2*T0 % p); jP = [j+1 for j, R in enumerate(mq) if R == Pp]
    xs = [R[0] for R in mq[:ordQ//2]]
    print(f"T0={T0}: (A,B)=({A},{B}) disc={(4*A**3+27*B**2)%p} ord Q={ordQ} P=jQ for j={jP} X list={xs} 53 in list: {53 in [R[0] for R in mq]}")

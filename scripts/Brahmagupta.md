# All positive solutions of Brahmagupta’s three-square problem

Research draft, 16 December 2026. Independent verification and priority checks are still needed.

## Scope

Find all pairs $x>y>0$ such that

$$
 x+y=s^2,\quad x-y=t^2,\quad xy+1=c^2.
$$

In the integral problem all variables are integers. In the rational problem all are rational. The square roots are taken positive. The appendix handles every remaining signed or degenerate case. Brahmagupta gave a family of examples in his seventh-century work, including $(40,24)$. Choudhry [3] gave further families in 2026 and explicitly asked about completeness, singling out $(793,168)$ as a missing example. Our question concerns that modern request for completeness. We make no claim that the ancient writer conjectured a classification.

The results are an exhaustive, disjoint, effective parametrization by generalized Pell orbits for integers, and a local criterion followed by a conic parametrization for rationals. We also prove that a Zariski-dense set of primitive integral solutions escapes all three earlier constructions in [3]. The outer parameter is a reduced positive fraction. Every fixed parameter can be resolved in finitely many steps. Computing large fundamental units can be costly.

## 1. The common reduction

Put

$$
 w=(s+t)/2,\qquad v=(s-t)/2,\qquad r=\frac{c-1}{y}=\frac{a}{b}
$$

where $a,b$ are coprime positive integers. We have $w>v>0$, $x=w^2+v^2$ and $y=2wv$. In the integer case, $s$ and $t$ have the same parity since $s^2-t^2=2y$, so $w,v$ are integers too. The equality $c^2=xy+1$ is equivalent to $x=r^2y+2r$ with $c=1+ry$, hence to

$$
 b^2(w^2+v^2)-2a^2wv=2ab.\tag{1}
$$

The case $a=b$ would give $(w-v)^2=2$, impossible over the rationals. Put

$$
 D=a^4-b^4,\qquad N=2ab^3,\qquad U=b^2 w-a^2v.
$$

Completing the square in (1) yields

$$
 U^2-Dv^2=N,\qquad w=\frac{U+a^2v}{b^2}.\tag{2}
$$

In particular the integral problem adds exactly the condition

$$
 U+a^2 v\equiv 0\pmod{b^2}.\tag{3}
$$

For integral $w,v$ the reconstructed $c=1+ay/b$ is automatically integral, being a rational number whose square is an integer. The absolute value of $D$ cannot be a square by Fermat’s right triangle theorem. Indeed a relation $A^4-B^4=C^2$ with $A>B>0$ gives a right triangle of legs $2A^2 B^2,C^2$ and hypotenuse $A^4+B^4$, whose area is $(ABC)^2$.

## 2. All positive integer pairs, without duplication

**Theorem 1.** For every coprime $a>b>0$ take $h,k$ to be the least positive solution of $h^2-Dk^2=1$, and set $\varepsilon=h+k\sqrt D$. Form the finite set of positive integral solutions $(U,v)$ of (2) and (3) with

$$
 1\le v\le \lfloor k\sqrt N\rfloor.\tag{4}
$$

From each such seed take the sequence starting at the seed and iterating

$$
 (U,v)\longmapsto(hU+Dkv,\ kU+hv).\tag{5}
$$

Reconstruct $w$ by (2), then $x=w^2+v^2$ and $y=2wv$. As $a,b$, the seed and the nonnegative iteration index vary, this produces every integral answer exactly once.

**Proof.** In an integer solution $c>y$. Equality $c=y+1$ would force $x-y=2$, impossible for a square. Thus $r>1$ and $D>0$. For $v>0$, the negative branch $U<-\sqrt D v$ gives

$$
 w/v<(a^2-\sqrt D)/b^2=b^2/(a^2+\sqrt D)<1.
$$

The positive branch has $w>v$. Therefore the integral pairs correspond exactly to the positive solutions of (2) and (3) for the indicated slopes.

Multiplication by $\varepsilon$ gives (5) and preserves (3), since

$$
 U'+a^2 v'=(h+a^2k)(U+a^2v)-b^4kv.
$$

The inverse preserves it as well, by replacing $k$ by $-k$. For $Z=U+v\sqrt D>0$ of norm $N$,

$$
 v=\frac{Z-N/Z}{2\sqrt D}.
$$

This is strictly increasing in $Z$, and $v>0$ is equivalent to $Z>\sqrt N$. Each orbit therefore has exactly one member satisfying $\sqrt N<Z\le\varepsilon\sqrt N$. These bounds are equivalent to (4) on the positive branch. Every subsequent iterate is admissible. The initial recovery formulas fix $a,b,U,v$ from $x,y$, giving uniqueness. Existence of $\varepsilon$ and the algorithm to compute it follow from the standard continued-fraction theorem for Pell’s equation. $\square$

**Counting consequence.** For a fixed slope with $m$ seeds, the number of solutions with $x\le X$ is

$$
 \frac{m}{2\log\varepsilon}\log X+O_{a,b}(1).
$$

Indeed $Z$ grows by a factor $\varepsilon$ per step. Both $w,v$ are positive constants times $Z$ plus $O_{a,b}(1/Z)$ as $Z$ grows. Thus $x$ grows asymptotically as a fixed positive multiple of $Z^2$ in each orbit.

## 3. A sharp classification of integral slopes

**Corollary.** With $b=1$, a solution exists exactly when $a=2m^2$ for a positive integer $m$. In that case there is precisely one seed, and the recurrence is Choudhry’s construction [3, equations (2.15)–(2.21)].

**Proof.** Here $h=a^2,k=1$ is fundamental and $N=2a$. By (4) every seed satisfies

$$
 (a^2v)^2\le U^2=(a^2v)^2+2a-v^2<(a^2v+1)^2.
$$

Thus $v^2=2a$, forcing $a=2m^2,v=2m,U=a^2v$. Conversely these give a seed. $\square$

Brahmagupta’s integral examples $x=2m^2(m^2+1)$ and $y=2m^2(m^2-1)$, $m\ge2$, have $c=2m^4-1$ and $r=(m^2+1)/m^2$. Theorem 1 thus supplies an infinite integral orbit through each example, at a different slope for every $m$.

## 4. Effective seed calculation without iterating to the fundamental unit

The seed bound can be enormous. Define

$$
 \lambda=\frac{a^2+\sqrt D}{b^2}.
$$

Equation (2) implies

$$
 0<\frac wv-\lambda
 =\frac{2ab}{v(U+v\sqrt D)}<\frac{ab}{\sqrt D v^2}.
$$

Let $p_i/q_i$ be the simple continued-fraction convergents of $\lambda$, with $p_{-1}=1,q_{-1}=0$. Use the unique interval $q_i\le v<q_{i+1}$, taking the later convergent if both initial denominators are one. The determinant of consecutive convergents has absolute value one, so there are unique integers $A,B$ with

$$
 (w,v)=A(p_i,q_i)+B(p_{i-1},q_{i-1}).
$$

The convergent inequality $|q_i\lambda-p_i|<1/q_{i+1}$ gives

$$
 |B|=|wq_i-vp_i|<1+\frac{ab}{\sqrt D}.
$$

Loop over $q_i\le k\sqrt N$ and those $B$. Substitution into (1) gives a quadratic in $A$ whose leading coefficient is nonzero since the two slopes of the homogeneous equation are irrational. Test the integral roots for $w>v>0$ and the indicated bounds. This is exhaustive even when $w,v$ have a common factor. The number of quadratics is $O((1+ab/\sqrt D)\log(2+k\sqrt N))$ by Fibonacci growth of convergent denominators.

**The missing pair.** For $(x,y)=(793,168)$ take $s=31,t=25,c=365$. Thus $w=28,v=3$, $a/b=13/6$, $D=27265$, $N=5616$ and $U=501$. The fundamental unit is

$$
 71159335082224218877493249 +430952228008809659454720\sqrt{27265}.
$$

The seed calculation gives exactly eight orbits at this slope. Their initial $v$ values, in increasing order, are

- 3
- 8220
- 469977
- 1280452164
- 616678254796367
- 1680139678847193404
- 96061679470069153021
- 261720010457736748814308

Each determines the positive $U=\sqrt{Dv^2+N}$. The orbit from $v=3$ begins at the missing example. The next pair in that orbit has a 56-digit first entry.

## 5. All positive rational solutions

We use the real and $p$-adic local criterion for a rational conic, and the product formula for Hilbert symbols.

**Theorem 2.** A reduced slope $a/b>0$ with $a\ne b$ occurs in a rational solution exactly when all three tests hold.

1. Each odd prime dividing $a$ to odd order is $1\pmod4$.
2. Each odd prime dividing $|a-b|$ to odd order is $1$ or $7\pmod8$.
3. Each odd prime dividing $a+b$ to odd order is $1$ or $3\pmod8$.

Each passing slope gives infinitely many positive rational pairs and all are obtained by lines through one rational point on (2).

**Proof.** Consider $U^2-Dv^2=Nz^2$. Since $D$ is nonsquare, any rational projective point has $z\ne0$. Over the reals $N>0$ gives a point. At an odd prime $p$, $D$ and $N$ have no common prime divisor. The Hilbert symbol $(D,N)_p$ is therefore one unless exactly one parameter has odd valuation, in which case the other must be a quadratic residue.

For $p\mid a$, $D\equiv-b^4$, giving test 1. For $p\mid b$, $D\equiv a^4$, so the test is automatic. The odd prime factors of $D=(a-b)(a+b)(a^2+b^2)$ lie in exactly one factor. Modulo primes in these three groups respectively, $N$ is $2b^4,-2b^4$ or $b^2(a+b)^2$, giving tests 2 and 3 and an automatic square in the last case. The product formula for the Hilbert symbols forces the symbol at 2 to be one if every other place passes. Hasse–Minkowski proves sufficiency.

After a positive test, an enumeration by height finds a rational point $(U_0,v_0)$ in finite time. The line $U=U_0+m(v-v_0)$ gives the other intersection

$$
 v=v_0+\frac{2(Dv_0-mU_0)}{m^2-D},\qquad
 U=U_0+m(v-v_0)
$$

for each rational $m$. Include the base point and the vertical-line reflection $(-U_0,v_0)$. This gives every rational point. The arc of the conic near $v=0,U=\sqrt N$ with $v>0$ and $w>v$ is nonempty. Rational lines through the base point are dense in the real pencil, hence infinitely many rational points lie on the arc. Retain all points with $w>v>0$ and reconstruct $x,y$ by (1)–(2). $\square$

The two classifications differ. Slope $5$ passes the rational tests but fails the integral-slope corollary. For example $U=7$, $v=1/4$ yields $(x,y)=(1405/8,53/8)$ at this slope.

## 6. A dense set of primitive solutions missed by three constructions

Call an integer pair primitive if $\gcd(x,y)=1$.

**Theorem 3.** The positive primitive integer pairs missed simultaneously by Brahmagupta’s formula, Choudhry’s multiples of the point $P$ in [3, §2.1] and his Pell family in [3, §2.2] are Zariski dense in the plane. This holds even allowing rational specializations of the parameters. In other words, no nonzero polynomial in $x,y$ vanishes at every missed primitive pair.

**Proof.** In $(w,v)$ coordinates the step (5) has matrix

$$
 M=\begin{pmatrix}h+a^2k&-b^2k\\ b^2k&h-a^2k\end{pmatrix}.
$$

Its determinant is $h^2-Dk^2=1$. Modulo 2 the two diagonal entries agree, as do the off-diagonal entries. Invertibility leaves only the identity or the swap. Thus the step preserves coprimality and opposite parity of $w,v$, jointly equivalent to primitivity of $(x,y)=(w^2+v^2,2wv)$. Moreover some positive power of each such matrix is the identity modulo $341=11\cdot31$, since the group of invertible matrices over this finite ring is finite.

Start at $(793,168)$ with $w=28,v=3,c=365$. Its positive orbit has slope $13/6$ and strictly increasing $y$. Keep every $d$th iterate ($d=15$ works) with $M^d\equiv I\pmod{341}$. Thus $w,v,y$ retain their initial residues. So does $c=1+(13/6)y$, since 6 is invertible modulo 341. These points have pairwise distinct second slopes

$$
 R=\frac{c+1}{y}=\frac{13}{6}+\frac2y.
$$

For each such $R=a/b>1$ in lowest terms, the point lies on the conic

$$
 b^2(w^2+v^2)-2a^2wv=-2ab.
$$

The same matrix formula computed at this new slope preserves the conic, since (2) now has right side $-N$. For the starting point $Z=U+v\sqrt D=b^2w-(a^2-\sqrt D)v>0$ as $a^2-\sqrt D<b^2$ and $w>v$. Iterate using a positive power of the new matrix that is the identity modulo 341. Since each ordinary step multiplies $Z$ by $\varepsilon>1$ and its conjugate by $1/\varepsilon$, eventually $U,v>0$ and $w>v$ with arbitrarily large $y$. These points yield positive primitive pairs since $c=Ry-1$ is positive for sufficiently large $y$ and its square is $xy+1$. The denominator of $R$ divides the starting $y\equiv168\pmod{341}$, a unit modulo 341. Hence the new $c$ also retains its starting residue, giving throughout

$$
 (w,v,y,c)\equiv(28,3,168,365)\pmod{341}.
$$

We now have infinitely many lines $x=R^2y-2R$, each containing infinitely many of these pairs with distinct $y$. Any polynomial vanishing on the pairs vanishes identically after substitution of each such line. It has infinitely many distinct linear factors, so must be zero.

It remains to check the three exclusions.

1. Brahmagupta’s formula with rational parameter $m$ gives $x+y=4m^4$. Integrality forces the fourth power of the reduced denominator to divide 4, so $m$ is integral. Then $x,y$ are both even.
2. Choudhry [3, (2.8), (2.15)] uses $r=2m^2$ and $x=r(ry+2)$. For $y>0$ this forces $c=1+ry$. But modulo 11 we have $y\equiv3,c\equiv2$, so
   $m^2=(c-1)/(2y)\equiv1/6\equiv2$.
   This is impossible even for rational $m$, since a rational square which is an 11-adic unit reduces to a nonzero square modulo 11, and 2 is a nonsquare. This argument allows every rational point on (2.15).
3. In [3, (2.1)–(2.4)] write the parameter as $T$ to avoid a conflict of notation. The construction gives $x=T^2+u^2$, $y=2Tu=X$ from the multiples of $P=(0,2T)$ on
   $Y^2=X^3+4T^4X+4T^2$.
   The identities $(T\pm u)^2=x\pm y$ force $T\in\{\pm w,\pm v\}$. Thus $T\equiv\pm3\pmod{31}$, and reduction gives
   $Y^2=X^3+14X+5$, with $P=(0,\pm6)$. This is good reduction since $4\cdot14^3+27\cdot5^2\equiv26\pmod{31}$, so reduction respects multiples. Direct addition of $(0,6)$ gives the successive $X$ coordinates for multiples 1 through 9 as
   $0,16,12,8,17,23,5,2,14$.
   The ninth multiple is $(14,0)$, so all further multiples repeat these coordinates or give the point at infinity. None has $X=y\equiv13\pmod{31}$. This exclusion is specific to the subgroup generated by $P$ on each specialized curve. $\square$

## Appendix. Signed and degenerate cases

Allow zero and take $s,t,c$ nonnegative. Necessarily $x\ge |y|$. If $y=0$, the solutions are exactly $x=z^2$ with $z$ arbitrary rational, or arbitrary integer in the integral problem.

For $x>|y|$ and $y<0$, we have $0\le c<1$ and $r=(c-1)/y>0$. Equations (1)–(2) and Theorem 2 still apply, now keeping $w>|v|$, $v<0$ and $1+2rwv\ge0$. Every slope passing the rational tests has infinitely many such pairs, by the same argument on the arc with $v$ just below zero. There are no negative-$y$ integer solutions, since $xy+1\ge0$ would force $(x,y)=(1,-1)$, for which $x-y=2$.

If $x=y>0$, then $x=2z^2$ and $c^2=1+x^2$. The right triangle with legs $1,x$ has square area $z^2$, contrary to Fermat’s right triangle theorem after clearing denominators.

If $x=-y>0$, then $x=2z^2$ and $c^2=1-x^2$. Set $m/n=x/(1+c)$ in positive lowest terms. It follows that $z^2=mn/(m^2+n^2)$. The factors $m,n,m^2+n^2$ are pairwise coprime, hence all squares. This would give a sum of two positive fourth powers equal to a square.

For completeness, the latter impossibility follows by descent. Suppose $i^4+j^4=L^2$ with $L>0$ minimal and $i,j$ positive. Then $i,j$ are coprime, and, after interchanging them if needed, $j$ is even. Parametrize their primitive right triangle to get $i^2=P^2-Q^2$, $j^2=2PQ$, $L=P^2+Q^2$, where $P,Q$ are coprime of opposite parity. If $Q$ were odd, then $i^2\equiv3\pmod4$. Thus $P=u^2$ and $Q=2v^2$ by coprimality. Parametrizing the primitive triangle with legs $i,Q$ gives $P=l^2+m^2$ and $Q=2lm$ with $l,m$ coprime. Since $lm=v^2$, write $l=e^2,m=f^2$. Now $e^4+f^4=u^2$ with $u<L$, a contradiction.

## Verification and references

Run `python3 verify_brahmagupta.py` with Python 3.10 or later for the checks saved in `brahmagupta_checks.txt`. Run `python3 verify_brahmagupta.py 13 6 2` to generate two members of every orbit for slope $13/6$. The script uses integer arithmetic only. It confirms the eight seeds, compares the continued-fraction search with direct enumeration on 113 slopes, recovers every pair through $x=1000$, and checks integral slopes through 1000. For the modular arithmetic in Theorem 3, run `python3 verify_mod31.py` to reproduce `mod31_checks.txt`. These scripts provide computational checks only. The separate script `rational.py` implements the rational conic test and point generator.

1. [MacTutor, Brahmagupta](https://mathshistory.st-andrews.ac.uk/Biographies/Brahmagupta/), for the date of the Brāhmasphuṭasiddhānta.
2. B. Datta and A. N. Singh, [History of Hindu Mathematics, Part II, pp. 284–285](https://www.rarebooksocietyofindia.org/book_archive/196174216674_10151561604876675.pdf#page=554), for the ancient problem and formula. See also H. T. Colebrooke, Algebra, with Arithmetic and Mensuration from the Sanscrit of Brahmegupta and Bháscara (1817), pp. 369–370.
3. A. Choudhry, [An ancient diophantine problem of Brahmagupta](https://arxiv.org/abs/2611.19315), November 2026, particularly Sections 2 and 3. The integer-slope Pell construction is due to Choudhry.
4. For local symbols, their product formula and the local-global principle, see J.-P. Serre, A Course in Arithmetic, Chapters III–IV.

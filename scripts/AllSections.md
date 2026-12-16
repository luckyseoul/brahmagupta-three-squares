# All rational sections of the elliptic curve in Brahmagupta’s problem

Supplement to *All positive solutions of Brahmagupta’s three-square problem*. This argument strengthens Theorem 3 using the geometry of elliptic surfaces. The main classification is independent of this supplement.

## 1. The whole group over the rational function field

In the notation of Choudhry [1, §2.1], a rational section is a point with coordinates rational functions of the single indeterminate $T$ on the curve

$$
 E:\quad Y^2=X^3+4T^4X+4T^2.
$$

**Theorem 4.** We have
$$
 E(\mathbb Q(T))=\mathbb ZP\oplus\mathbb ZQ,\qquad
 P=(0,2T),\quad Q=(1,1+2T^2).
$$
In particular, the multiples used in [1] span just one of two independent directions.

**Proof.** First work over $\overline{\mathbb Q}(T)$. We use the standard facts on elliptic surfaces and the height pairing in Schütt and Shioda [2]. The discriminant is
$$
 \Delta=-256T^4(16T^8+27).
$$
At $T=0$, the orders of $a_4,a_6,\Delta$ are $4,2,4$, giving type IV. The other eight finite zeros of $\Delta$ are simple, giving eight fibers of type $I_1$. At infinity set $z=1/T$, $X'=z^2X$, $Y'=z^3Y$. The equation becomes
$$
 Y'^2=X'^3+4X'+4z^4,
$$
which is smooth at $z=0$. Thus the global minimal discriminant has degree 12 over the projective line. This is a rational elliptic surface with $\chi(\mathcal O)=1$ and geometric Picard number 10. By the Shioda–Tate formula the geometric Mordell–Weil rank is $10-2-2=6$, since only the type IV fiber is reducible and has three components.

Write $O$ for the zero section. Shioda’s height formula gives, for any section $S\ne O$,
$$
 h(S)=\langle S,S\rangle=2+2(S\cdot O)-\delta(S),
 \qquad \delta(S)\in\{0,2/3\}.
$$
Indeed the sole possible correction comes from the type IV fiber. Hence $h(S)\ge4/3$, which rules out all nonidentity torsion. Also $h(P),h(Q)\le2$, since both sections have finite coordinates everywhere in the two displayed charts and are disjoint from $O$.

We exhibit six independent vectors in the geometric group tensored with $\mathbb Q$. Let $\zeta$ be a primitive eighth root of unity and $i=\zeta^2$. Define
$$
 Q_j=(\zeta^{2j},\ \zeta^{3j}+2\zeta^{-3j}T^2),\qquad
 B_\pm=(\pm2iT^2,\ 2T).
$$
Direct substitution verifies each section. In particular $Q_0=Q$ and $Q_{j+4}=-Q_j$. On $E(\mathbb Q(\zeta)(T))\otimes\mathbb Q$ use the three commuting involutions $T\mapsto-T$, $\sigma_3$ and $\sigma_5$, where $\sigma_a$ acts on the constants by $\zeta\mapsto\zeta^a$ on $\mathbb Q(\zeta)$. All the displayed sections are defined over $\mathbb Q(\zeta)(T)$. Their indicated combinations have the following signs under these actions.

| Vector | $T\mapsto-T$ | $\sigma_3$ | $\sigma_5$ |
|---|---|---|---|
| $P$ | $-$ | $+$ | $+$ |
| $B_+-B_-$ | $-$ | $-$ | $+$ |
| $Q_0$ | $+$ | $+$ | $+$ |
| $Q_2$ | $+$ | $-$ | $+$ |
| $Q_1+Q_3$ | $+$ | $+$ | $-$ |
| $Q_1-Q_3$ | $+$ | $-$ | $-$ |

All six vectors are nonzero. The two $B$ sections have different $X$ coordinates, as do $Q_1$ and $Q_3$, and torsion is absent. The six sign patterns are distinct, giving independence by simultaneous eigenspace decomposition. They therefore span the full geometric group over $\mathbb Q$. The subspace fixed by both constant-field automorphisms has basis $P,Q$.

To finish, take any point in $E(\mathbb Q(T))$. Its vector has the form $uP+vQ$ with $u,v\in\mathbb Q$. Subtract integer multiples of $P,Q$ so that both coefficients have absolute value at most $1/2$. The two basis vectors are orthogonal because $T\mapsto-T$ preserves the height pairing, negates $P$ and fixes $Q$. Thus the remaining section has height at most $(2+2)/4=1$, strictly less than the positive minimum $4/3$. It is the zero section. $\square$

## 2. A dense set missed by every rational section

A finite specialization of a section at $T=T_0\in\mathbb Q^\times$ gives a pair through $u=X/(2T_0)$, $x=T_0^2+u^2$, $y=X$. Every such fiber is smooth over $\mathbb Q$, so specialization respects the group law.

**Theorem 5.** There is a Zariski-dense set of primitive positive integer pairs simultaneously missed by every specialization of every section in $E(\mathbb Q(T))$, by Brahmagupta’s formula and by the Pell family with $r=2m^2$ even for rational $m$.

**Proof.** Modify the construction from Theorem 3 of the main note. On the first orbit through $(793,168)$, with slope $13/6$, use indices $n\equiv4\pmod{34}$, starting the count at zero. The matrix $M$ of that theorem is the identity modulo 11. Modulo 67 we have
$$
 M\equiv\begin{pmatrix}17&33\\34&3\end{pmatrix},\qquad
 M^4\equiv\begin{pmatrix}50&40\\27&31\end{pmatrix},\qquad M^{34}\equiv I.
$$
Starting from $(w,v)=(28,3)$ this gives
$$
 (w,v,y,c)\equiv(46,45,53,60)\pmod{67},\qquad
 (y,c)\equiv(3,2)\pmod{11}.
$$

For each resulting slope $R=(c+1)/y$, use a positive power of the corresponding second matrix congruent to the identity modulo $737=11\cdot67$. The starting $y$ is a unit modulo both primes, so $c=Ry-1$ retains its residues. Exactly as in Theorem 3 we obtain infinitely many lines $x=R^2y-2R$ each with infinitely many primitive pairs retaining the displayed residues. This proves density, and the parity and modulo 11 arguments still exclude the two other families.

It remains to exclude all rational sections. For a positive pair the identities $(T_0\pm u)^2=x\pm y$ force $T_0\in\{\pm w,\pm v\}$. Changing the sign of $T_0$ negates $P$ and fixes $Q$. It is therefore enough to consider $46,45$ modulo 67. Write $A=4T_0^4,B=4T_0^2$. In the two cases $4A^3+27B^2$ reduces to 59 and 54 respectively, so reduction respects the group law. Direct addition modulo 67 gives the following data.

| $T_0$ | $(A,B)$ | $P$ | $Q$ | Order of $Q$ | Relation |
|---|---|---|---|---|---|
| 46 | $(54,22)$ | $(0,25)$ | $(1,12)$ | 12 | $P=9Q$ |
| 45 | $(29,60)$ | $(0,23)$ | $(1,31)$ | 39 | $P=34Q$ |

By Theorem 4 every reduced section lies in $\langle Q\rangle$. For each row the following list gives the $X$ coordinates of $jQ$ for $1\le j\le\lfloor\operatorname{ord}(Q)/2\rfloor$. All other finite coordinates repeat by negation.

- For $46$ the list is $1,34,0,28,31,24$.
- For $45$ the list is $1,47,17,63,0,34,41,5,33,25,3,32,31,44,22,12,27,37,18$.

Neither list contains $X=y\equiv53\pmod{67}$. Since $y$ is integral, it cannot reduce to the point at infinity. This proves the claim. $\square$

**Scope.** The theorem concerns rational functions of $T$ over $\mathbb Q$. Individual specialized curves can have extra rational points, and a change of base introducing a new parameter can produce new sections. The theorem leaves those possibilities open.

## 3. The missing example and all polynomial sections

The second generator has a practical use. The chord from $P$ to $Q$ has slope $2T^2-2T+1$. The formula for $P+Q$ therefore gives
$$
 X=(2T^2-2T+1)^2-1=4T(T-1)(T^2-T+1),\qquad
 u=2(T-1)(T^2-T+1).
$$
Taking $T=2$ recovers $(40,24)$. Taking $T=3$ gives $u=28$ and **$(x,y)=(793,168)$**, the missing pair in [1, §3]. Every odd integer $T\ge3$ gives a primitive pair, since $u$ is even and $u\equiv-2\pmod T$.

**Theorem 6.** Apart from $u=0$, the only polynomials $u\in\mathbb Q[T]$ for which $2Tu^3+2T^3u+1$ is a square in $\mathbb Q(T)$ are
$$
 \frac{T^5}{2},\qquad 2(T-1)(T^2-T+1),\qquad 2(T+1)(T^2+T+1).
$$
These come from $2P,P+Q,P-Q$ respectively. Each gives infinitely many positive integer pairs. Every individual rational section outside these three choices and their negatives yields at most finitely many positive integer pairs.

**Proof.** Write a nonidentity section as $S=mP+nQ$ by Theorem 4. If $u$ is polynomial then $X=2Tu$ and $Y$ are polynomial, since $Y$ is rational and its square is polynomial. Thus $S$ can only meet $O$ at infinity. Work there over $\mathbb Q[[z]]$ in the smooth chart of Theorem 4. The coordinates are
$$
 P=(0,2z^2),\qquad Q=(z^2,2z+z^3).
$$
Both specialize to the same nonzero point of order two $(0,0)$. It lifts to a 2-torsion section $H=(\xi,0)$ in this chart by solving $\xi^3+4\xi+4z^4=0$ with $\xi(0)=0$. The root is simple modulo $z$. Since $Y'$ is a local parameter along $H$, the orders of contact with $H$ are 2 for $P$ and 1 for $Q$.

Translating by $-H$ gives the same orders at $O$. In a local parameter at $O$, the group law has linear part $s+t$, so multiplication by a nonzero integer preserves the order, and adding two terms of different orders gives the smaller order. Consequently $S\cdot O=0$ when $m+n$ is odd. When $m+n$ is even, $S=m(P-H)+n(Q-H)$ has $S\cdot O=1$ for $n\ne0$ and $S\cdot O=2$ for $n=0$.

By Theorem 4 and orthogonality,
$$
 \frac43(m^2+n^2)\le h(S)\le 2+2(S\cdot O).
$$
In the odd case this leaves only $\pm P,\pm Q$. In the even case with $n\ne0$ we have $m^2+n^2\le3$, giving $m,n=\pm1$ independently. In the even case with $n=0$ we obtain $m=\pm2$. Now $P$ gives $u=0$ and $Q$ gives $u=1/(2T)$. Direct addition gives the three claimed polynomials. Each gives positive integer pairs for all sufficiently large positive even $T$.

Finally, for an integral pair $x,y$, both $T$ and $u$ are integers by the square-root and parity argument of the main note. If $u(T)$ is rational but nonpolynomial, divide it as $f(T)+g(T)$ with $f\in\mathbb Q[T]$ and $g$ a nonzero proper rational function. Choose $d>0$ integral with $df\in\mathbb Z[T]$. For sufficiently large $|T|$, $0<|dg(T)|<1$, ruling out integer values of $u$ at integer $T$. $\square$

This classification fixes one of the square-root coordinates as the indeterminate $T$. More general polynomial parametrizations can use nonconstant polynomials for both coordinates.

## Verification and references

Run `python3 verify_sections.py` beside `verify_mod31.py` for the finite calculations in Theorem 5. The output is in `sections_checks.txt`. This calculation does not establish the geometric rank or the height formula.

1. A. Choudhry, [An ancient diophantine problem of Brahmagupta](https://arxiv.org/abs/2611.19315), §2.1.
2. M. Schütt and T. Shioda, [Elliptic surfaces](https://arxiv.org/pdf/0907.0298), §§4, 6, 8 and 11, particularly the height pairing and its correction terms in §11 and Table 4.

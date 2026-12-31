# The five-eighth threshold via a paired signed-sum estimate

Eric·zhou (hustibpe) · PC-6940 · Partial solution for review

## 1. Theorem

Let $d=2^n$, $m=2n+1$, $k=5d/8$, $r=3d/8$ and $n\ge3$. For the anticommuting Pauli witness of [Goel et al., Eq. (7)](https://arxiv.org/html/2608.02439v1) we prove
$$
M(n,k)=1+2\mu(n,k)=2n-5+\sqrt{10+2\sqrt{17}},
$$
where $M$ is the maximum at Schmidt number at most $k$ and $\mu$ the maximum induced adjacency radius on $k$ cube vertices.

For the lower bound, use $000,001,010,011,100$ in the first three bits and leave all other bits free. The bipartite incidence matrix of the five-vertex graph has row Gram matrix with diagonal $3,2$ and off-diagonal 2. Its largest eigenvalue is $(5+\sqrt{17})/2$, giving the squared radius. Taking the product with the remaining cube adds $n-3$ to the radius. On diagonal coefficient matrices the witness acts as identity plus twice adjacency, giving the claimed value. All induced-graph competitors are feasible diagonal tests.

## 2. Reduction to ordered lists

We recall the [positive reduction and grading](../quarter/proof.md). The witness on a pure coefficient matrix $X$ is $\sum_l\operatorname{tr}(X^\dagger S_l X S_l)$. Cauchy–Schwarz on the two singular-vector arrays bounds it by the geometric mean of the values for the two positive matrices with the same singular values. Linearity handles mixtures. Thus let $D\ge0$ be a coefficient matrix with $\operatorname{tr}(D^2)=1$ and decreasing eigenvalues $x_i$ vanishing for $i>k$. Write $\widetilde D=JDJ^{-1}$ with $J$ complex conjugation followed by the product of the imaginary generators. Put $O=(D-\widetilde D)/2$ and let $L$ be the projection of $D$ on the bivectors (degree two). The Hermitian even monomials of degree $2j$ have witness weights $m-4j$, and $J$ acts by $(-1)^j$ on them. Thus $O$ comprises the odd indices, and
$$
w(D)\le m-8+\frac8d(\operatorname{tr}D)^2+8\|L\|_F^2-4\|O\|_F^2.
$$
The weights at $j=0,1,2,3$ are exact, with the higher indices bounded by the weights at 2 and 3 according to parity.

As $J^2$ is scalar, $J$ negates $O$. Write $z_i$, $1\le i\le d/2$, for the decreasing nonnegative half of the spectrum of $2O$. Put $v_i=x_i-x_{d+1-i}$. On a top $j$-dimensional subspace for the difference, the trace of $D$ is at most the sum of its largest $j$ eigenvalues and that of $\widetilde D$ is at least the sum of its smallest $j$. Hence
$$
\sum_{i\le j}z_i\le\sum_{i\le j}v_i\qquad (1\le j\le d/2). \tag{1}
$$

The spectrum of the unit bivector in the direction of $L$ (any unit bivector when $L=0$) is $X/\sqrt d$ for $X=\sum a_j\epsilon_j$, $\sum a_j^2=1$, over independent uniform signs. Indeed real skew normal form gives a sum of disjoint pair involutions in rotated generators. A generator in a pair flips its sign alone, so each assignment occurs once. List $|X|$ on the $d/2$ antipodal pairs in decreasing order as $u_i$. The trace pairing of $O$ with the unit bivector is at most the pairing in decreasing spectral order, by expanding one factor as a scalar plus nonnegative multiples of nested top projections. Thus $\sqrt d\|L\|_F\le B=\sum u_i z_i$. With $A=\sum x_i$ we have
$$
w(D)\le m-8+\frac8d(A^2+B^2)-2\sum z_i^2 . \tag{2}
$$
Set $\lambda=2+\sqrt{10+2\sqrt{17}}$. Suppose the right side exceeds $m-8+\lambda$. Since $\sum u_i^2=d/2$ and $\sum z_i^2=2\|O\|_F^2=1-\operatorname{tr}(D\widetilde D)\le1$, we have $B^2\le d/2$ and $8A^2/d>\lambda-2>4$. In particular $B/A<1$.

## 3. A scalar estimate implying the upper bound

For $0\le s\le1$ put $P=(1-s)^2/\lambda$. Define for $t\ge0$
$$
H_s(t)=\frac{(1+s)^2}{\lambda}+\frac{(t-s)^2}{2}+\frac P4
-\frac{(\lambda t-2-(\lambda+2)s)_+^2}{2\lambda(\lambda+2)}
-\frac{((\lambda+4)s-\lambda t)_+^2}{2\lambda(\lambda+4)} . \tag{3}
$$
**Lemma.** For any real signed sum $Y$ with independent uniform signs, some $s\in[0,1]$ satisfies
$$
\mathbb E H_s(|Y|)\le (1+\mathbb E Y^2)/4 . \tag{4}
$$
We prove this in Sections 4–6. First apply it to $Y=(B/A)X$, writing $t_i=(B/A)u_i$. Let $b=t_{r+1}$, so $b^2\le4/3$ since the mean square is below one. Set
$$
l(t)=(\lambda t-2)/(\lambda+2),\qquad h(t)=\lambda t/(\lambda+4).
$$
We can require $\max(0,l(b))\le s\le h(b)$. This interval is nonempty and inside $[0,1]$ because $b<1+4/\lambda$. To see that clipping $s$ to this interval preserves (4), differentiate (3) in $s$. The derivative equals $P'/4$ plus a quantity between zero and $-P'=2(1-s)/\lambda$. This quantity is zero for $s\le l(t)$, equals $-P'$ for $s\ge h(t)$, and in between equals $2(1+s)/\lambda+s-t$. If $s<l(b)$ at least three quarters give zero and the mean derivative is nonpositive. If $s>h(b)$ at least one quarter give $-P'$ and the mean derivative is nonnegative. These statements use only the ranges intersecting $[0,1]$.

Choose multipliers
$$
s_i=\max(s,l(t_i))\ (i\le r),\qquad
s_i=\min(s,h(t_i))\ (i>r).
$$
They are decreasing and nonnegative. By (1), $\sum s_i(v_i-z_i)\ge0$. For arbitrary nonnegative scale $p$, add $2p$ times this sum to
$$
2p\sum x_i+2p\sum t_i z_i-\lambda\sum x_i^2-2\sum z_i^2.
$$
Maximize the resulting separate quadratics over unrestricted real coordinates except for the fixed last $r$ zeros. For each pair $i,d+1-i$ the value divided by $p^2$ for $p>0$ is
$$
\frac{(1+s_i)^2}{\lambda}+\frac{(t_i-s_i)^2}{2}
+\mathbf1_{\{i>r\}}\frac{(1-s_i)^2}{\lambda}.
$$
Completing squares in $s_i$ gives $H_s(t_i)-P/4$ for the first $r$ pairs and $H_s(t_i)+3P/4$ for the rest. Indeed the bottom correction in (3) vanishes on the first group by $s\le h(b)$, and the top correction vanishes on the second by $s\ge l(b)$. The constants cancel because the group proportions are $3/4,1/4$.

Thus the displayed linear-minus-quadratic expression is at most $p^2 d(1+B^2/A^2)/8$ by (4). Take $p=8A/d$ to get $8(A^2+B^2)/d\le\lambda+2\sum z_i^2$, contradicting the assumed violation of (2)'s target. This proves the theorem subject to the lemma.

## 4. Large coordinate in the lemma

Suppose one coefficient has absolute value $a\ge1/4$. Condition on all other signs and let $y$ be the absolute value of their sum. We will choose $s$ depending on $a$ alone so that
$$
Z(a+y)+Z(|a-y|)\le0,\qquad Z(t)=H_s(t)-(1+t^2)/4. \tag{5}
$$
Averaging proves (4).

Write
$$
c=\tfrac14-\frac1{\lambda+2},\quad d_0=\tfrac14-\frac2{\lambda+4},\quad
\tau=\frac4{\lambda-2},\quad U=\frac1{\lambda-2}-\tfrac14,\quad V=\frac2\lambda-\tfrac14,\quad e=\frac{cd_0}{c+d_0}.
$$
In the low region $t\le(\lambda+4)s/\lambda$ and high region $t\ge(2+(\lambda+2)s)/\lambda$, respectively, direct expansion gives
$$
Z_{\rm low}(t)=V-3P/4-d_0t^2,\qquad
Z_{\rm high}(t)=U+P/4-c(t-\tau)^2 .
$$
In between, $Z$ is quadratic with second derivative $1/2$ and joins both pieces with matching first derivatives. The two arguments in (5) depend on $y$ with slopes of magnitude one. Wherever one lies in the open middle region, the sum has positive second derivative since both $2c,2d_0<1/2$. At $y=0$ the sum is even in $y$, and the low quadratic extends evenly through argument zero. The sum tends to minus infinity at infinity. Consequently a maximum may be taken with both arguments in the closed outer regions, including their boundaries.

If both arguments are low, their squared sum is at least $2a^2$. If both are high, the sum of squared deviations from $\tau$ is at least $2\min(a^2,(a-\tau)^2)$ by separating $y\le a$ and $y\ge a$. In the mixed case
$$
c(a+y-\tau)^2+d_0(a-y)^2\ge e(2a-\tau)^2
$$
by completing a square. Thus (5) follows if
$$
\max\left(0,\tfrac43(V-d_0a^2),2(U+V-e(2a-\tau)^2)\right)
\le P\le\min\left(1/\lambda,4(ca^2-U),4(c(a-\tau)^2-U)\right). \tag{6}
$$
Every $P$ in $[0,1/\lambda]$ is attainable by $s=1-\sqrt{\lambda P}$.

## 5. Checking the interval

Here $U<0$ and $\max(4V/3,2(U+V))<1/\lambda$. For the upper endpoint $4(ca^2-U)$ the comparison with $4V/3$ holds already at $a=1/4$. The difference from the mixed lower bound is positive there and increasing thereafter, since $c/4>e(\tau-1/2)$ and its derivative is $8(ca+e(2a-\tau))$.

For the upper endpoint $4(c(a-\tau)^2-U)$ the difference from the low lower bound has minimum over all real $a$ equal to
$$
4cd_0\tau^2/(3c+d_0)-4U-4V/3>0 .
$$
The difference from the mixed lower bound is a quadratic whose minimum is exactly
$$
2cd_0\tau^2/(c+3d_0)-6U-2V=0 .
$$
Indeed half this expression has numerator $(\lambda-2)^4-20(\lambda-2)^2+32$ over denominator $\lambda(\lambda-2)(\lambda^2-\lambda-8)$, and the numerator vanishes. All strict constant comparisons above are checked by rational substitution of $6.2715<\lambda<6.2716$ in [verify.py](verify.py). This proves (6).

## 6. Small coordinates

Now every coefficient has absolute value at most $1/4$. Take $s=0.22$. For every real $t$ we use
$$
Z(|t|)\le 0.009(\cos(6t)-\cos(4t)). \tag{7}
$$
The expectation on the right is nonpositive by independence. Each cosine expectation is a product over coefficients, and $0\le\cos(6a)\le\cos(4a)$ for $|a|\le1/4$. This finishes (4).

For completeness, [verify.py](verify.py) certifies (7) as follows. Decrease $\lambda$ to $6.2715$ to increase $H_s$ pointwise. On the low region it is $(2-3(1-s)^2/4)/\lambda+2t^2/(\lambda+4)$, on the high region it is $(1+t)^2/(\lambda+2)+P/4$, and the middle expression is the first three terms of (3). Each decreases in $\lambda$, with matching values on moving boundaries. For $t\ge1.5$ the high quadratic for $Z$ is decreasing and already below $-0.018$. For $0\le t\le1.5$ use mesh spacing $1/100$. For arguments up to 9 the cosine Taylor sums through powers 40 and 42 bound it above and below respectively by the alternating remainder. The derivative of the difference in (7) is Lipschitz with constant at most $0.009(36+16)+1/2<1$. Hence the interpolation allowance is $1/80000$. After subtracting this allowance the checker verifies slack above $0.0028$ throughout the mesh interval. [Recorded output](check_output.txt) is included.

The cases $n=3$ and $k=5$ overlap the [three-qubit result](../three-qubits/README.md). This proof uses no extrapolation in register size. Other fractions and the general conjecture are outside its scope.

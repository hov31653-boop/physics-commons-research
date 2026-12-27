# PC-14894 · Persistence of the twelve-point defect for 0.992 ≤ s ≤ 1.020

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14894) · [Feng-Yuan Kuang, prior solution #9350](https://github.com/OpenRSI-Foundation/physics-commons/issues/9350) · [Pinned row certificate, Section 2](https://github.com/fykuang02/open-problem/blob/12d8802b097d2cd12bb3b595685f219cc8fe3904/problems/PC-14894/README.md)

**Partial result.** For the minimum unordered-pair mean $e_n(s)$ of chord distance to power $-s$ on the unit sphere,
$$
e_{11}(s)+e_{13}(s)-2e_{12}(s)>\frac{2}{10^6}
\qquad (124/125\le s\le51/50).
$$

The previous certified interval was $1\pm 5\cdot10^{-6}$. This extends its length by a factor of 2800. It concerns the same particle number. The arithmetic origin and classification of magic numbers remain open.

## 1. Coulomb input

Write $t=x\cdot y$, $F(t)=(2-2t)^{-1/2}$, $a=1/\sqrt5$. Let I denote the pair-mean functional on the regular icosahedron. Its evaluation is
$$
I(g)=(g(-1)+5g(-a)+5g(a))/11
$$
by the normalized coordinates obtained from cyclic permutations of $(0,\pm1,\pm(1+\sqrt5)/2)$. Kuang's certificate gives the stronger trial-point comparison
$$
e_{11}(1)+e_{13}(1)-2I(F)>59/10^6 .
$$

For reproducibility our script uses Kuang's numerical coefficients with a separate midpoint Taylor test. Here is the rationale. For Legendre polynomials $P_l$ normalized at 1, $R_{il}=\sum_jP_l(t_{ij})$ satisfies $\sum_i R_{il}\ge\sum_iR_{il}^2/n$ by the spherical harmonic addition formula: these are inner products of unit feature vectors with their sum. Each row has an integer count k of other points with $t\ge4/25$. For each of the two regimes $k\le4$ and $k\ge5$, the script checks a minorant
$$
p(t)=c+\sum_{l=1}^{10}(A_l-y_l)P_l(t),
$$
where c is v below the threshold and w above, and A is common. Positivity of $1-(2-2t)p^2$ on both closed intervals suffices. On each subinterval the constant term of its midpoint expansion dominates all remaining terms in absolute value after rescaling to unit radius. Applying the row inequality and completing squares in $A_l R_{il}^2/n-y_lR_{il}$ gives the lower bound
$$
\min_k\frac{(n-1-k)v+kw+\sum_l(y_l-A_l)-(n/4)\sum_{A_l>0} y_l^2/A_l}{n-1}.
$$
Zero $A_l$ have zero $y_l$. The two lower bounds exceed 736541 and 753375 millionths respectively.

## 2. Moving the exponent while preserving harmonic positivity

Put $\epsilon=9/250$ and use $c=1-\epsilon$ for $s<1$, $c=1$ otherwise. Write $g=F^s-cF$. We will minorize g by its degree-at-most-four Hermite interpolant H at the list
$$
-1,-a,-a,a,a .
$$
Repeated nodes impose the first derivative.

For $s<1$, consider any minimizing configuration at size 11 or 13. Holding the other charges fixed, the energy involving one point is minimized at its chosen location. Its spherical average is at most $n-1$ by concavity of $x^s$ and the spherical mean of F being one (integrate with measure $dt/2$). Thus each pair satisfies $F^s\le12$, hence $F<13$ since $13^{124}>12^{125}$. This is the only restriction on distances we need.

For derivative orders $1\le k\le5$ the ratio is
$$
\frac{(F^s)^{(k)}}{F^{(k)}}=F^{s-1}\prod_{j=0}^{k-1}\left(1+\frac{s-1}{2j+1}\right).
$$

For $s<1$ and $F\le13$ this is at least
$$
1-(1-s)\left(8/3+\sum_{j=0}^4(2j+1)^{-1}\right)\ge1-\epsilon ,
$$
using $\log13<8/3$, the exponential tangent bound and the product bound for factors in [0,1]. It is at most $s2^{1-s}\le1$ since $F\ge1/2$. For $1\le s\le51/50$ the ratio is at least $s2^{1-s}\ge1$ on the full domain, by concavity of $\log s$ on [1,2]. On the interpolation interval $[-1,a]$ we have $F\le1$, so for $k\le4$ its upper bound is
$$
\prod_{j=0}^3(1+1/(50(2j+1)))<1+\epsilon .
$$

Consequently $g^{(5)}\ge0$ throughout the interval from $-1$ to every required pair argument, extended to include the nodes. The Hermite error has sign given by $(t+1)(t+a)^2(t-a)^2$, so $g(t)\ge H(t)$ on all required pairs. Also $0\le g^{(k)}\le\epsilon F^{(k)}$ on the interpolation interval for $1\le k\le4$.

## 3. The cancellation in the second difference

Write $H=\sum_{l=0}^4 H_lP_l$ and denote the same interpolant of F by T. Then
$$
0\le H_l\le\epsilon T_l\qquad (1\le l\le4).
$$
Indeed the nonconstant Newton coefficients are nonnegative for both g and $\epsilon F-g$ by the divided-difference mean value theorem with repeated nodes. The associated basis polynomials are
$$
(t+1),\quad(t+1)(t+a),\quad(t+1)(t+a)^2,\quad(t+1)(t+a)^2(t-a).
$$
The first three have nonnegative monomial coefficients, and powers of t have nonnegative Legendre coefficients by the three-term recurrence. In the fourth polynomial the only potentially troublesome nonconstant coefficient is at $P_1$, equal to $(1+a)(3/5-a^2)>0$.

The addition formula bounds the mean of H over n points from below by $H_0-B/(n-1)$ with $B=H(1)-H_0$. At the icosahedron this is equality because $I(P_l)=-1/11$ for $1\le l\le4$, directly by substitution. Thus
$$
0\le B\le\epsilon(T(1)-T_0)<\epsilon .
$$
For the last inequality, $T(1)-T_0=(11/12)(T(1)-I(F))$. Evaluating the Hermite basis gives
$$
T(1)=F(-1)+5a(F(-a)-F(a))+2(F'(-a)+F'(a)).
$$
Indeed the value basis at node $r=\pm a$ is $b_r(t)(1-(t-r)b_r'(r))$ and the derivative basis is $(t-r)b_r(t)$, where $b_r(t)=(t+1)(t+r)^2/(4r^2(1+r))$. The value basis at $-1$ equals one at t=1. The script verifies the strict inequality using $F'=F^3$ and rational square-root brackets.

Apply the minorant at the two true minimizers and the icosahedral trial at 12. Since $I(g)=I(H)$, the constant terms cancel. We obtain
$$
e_{11}(s)+e_{13}(s)-2e_{12}(s)
>c\,59/10^6-B(1/10+1/12-2/11)
\ge(1-\epsilon)59/10^6-\epsilon/660
>2/10^6.
$$
No smooth dependence of minimizers on s is assumed.

## Reproduction

Run `python -I check.py` with Python 3.9+. The [output](check_output.txt) reports subdivision counts and a uniform rational margin. [Research log](log.md).

# Interval estimates for the two-dimensional kernel

This supplement proves the formula in [the main proof](proof.md) for $47\le n\le65$. We use the same two-dimensional projection, the transfer identity in [finite-extension.md](finite-extension.md), and the notation of [tilt.md](tilt.md). The verification uses [intervals.py](intervals.py) and [intervals.jsonl](intervals.jsonl). In particular, every real value of the scalar compression parameter is covered.

## 1. A rescaling that depends on the scalar compression

Write $A=|a|^2$, $D=S(a)\otimes I$, $B=\sum_i(1-s_i^2)$, and $d_i=J_i w-s_i e_i$. We retain $A\le B/3$ and $s_i^2\le1-A$. Fix an interval $a_-\le A\le a_+$ and choose $u\ge0$ with $ua_+\le1$. Set $c=1-uA$ and $0\le t<1$. Use

$$
J_i w=c s_i(I-tD)e_i+z_i,\qquad
z_i=d_i+s_i(uA I+ctD)e_i .
$$

The rescaling reduces the part paid for by the symmetric loss. Its extra squared error is quadratic in $A$, which permits a useful estimate even on intervals meeting zero. Each $z_i$ has second Schmidt support in the plane.

The identities in [middle.md, §1](middle.md) give $\langle d_i,e_i\rangle=0$, $\Re\langle d_i,D e_i\rangle=-s_i A$ and $\langle e_i,D e_i\rangle=A$. Since $D^2=AI$, expansion gives

$$
\sum_i\|z_i\|^2=B-A(3-B)\big[c^2t(2-t)-u^2 A\big].
$$

For swap, only the projection onto the tensor square of the plane contributes, since all second factors lie there. The projection of $d_i$ is alternating. Discard the negative alternating contribution and bound the symmetric projection of the added term by its full norm. Thus

$$
\sum_i\langle z_i,Fz_i\rangle
\le A(3-B)\big[t^2+a_+(u^2+2ut)\big].
$$

Indeed the squared norm of the addition is $s_i^2 A[u^2 A+2uctA+c^2t^2]$. Both estimates vanish with the defect when $B=0$.

## 2. Paying for the two reflected frequencies

Put $m=2n+1$, $p=1+p_0/m$, $q=1+q_0/m$. Start with the losses $L(x)=p(x-1)-D_1(x)$ and residuals $Q(x)=D_{-3}(x)+q(x+3)$ of [the transfer test](range-extension.md). Here $D_b$ denotes the integrated difference in the main proof, distinct from the operator $D$. Increase $-L,Q$ in expectation using the smooth allowance of [tilt.md, §3](tilt.md). Specifically, define

$$
P_r(x)=\frac{r^x+r^{-x}}{2[(r^2+r^{-2})/2]^{m/2}} .
$$

At reference $b$ add $\gamma_b(x-b)^2[1-P_r(x)/(2(m+1))]/m$ to the respective residual, with $\gamma_1=f\gamma$ and $\gamma_{-3}=\gamma$. For a unit vector of Schmidt rank $k$, the product argument of [the main proof, §5](proof.md) at $\log r$ gives $\mathbb E P_r\le k$. Applying it after multiplication by $H-b$ proves the allowance, since this operation gives rank at most $2(m+1)$ on the vectors in question. The checker uses upper bounds for $D_b$ and lower bounds for $P_r$ before forming the adjusted $L,Q$.

For each $h=Q(x)/3>0$ we pay at $y=-2-x$ and $v=2-x$. For $t>0$ define

$$
C=\max\{L(y)/L(2-y),L(2-y)/L(y)\},\qquad H_0=(2+C+1/C)/4.
$$

Let $K$ be the larger of one and the minimum of the following numbers, omitting the last when $t^2 C\ge1$.

$$
1+t^2 C,\qquad
(1-a_-)(1+2t\sqrt{a_+ H_0}+t^2 a_+ C),\qquad
1+\frac{t^2 H_0}{1-t^2 C}.
$$

Use charges
$$
R_s(y)=\frac{L(y)}{K(1-u a_-)^2},\qquad
R_a(v)=\frac{L(-2-v)}{t^2}.
$$

To justify them use the two sectors of $S(a/\sqrt A)\otimes S(a/\sqrt A)$ as in [tilt.md, §2](tilt.md) when $A>0$. On its positive sector, in the norm weighted by $L$, the reflection $D/\sqrt A$ interchanges the pair $y,2-y$ with reciprocal scale factors. Its norm is at most $\sqrt C$ and the norm of its Hermitian part is at most $\sqrt{H_0}$. The squared norm factor for $s_i(I-tD)$ is bounded both by $(1-A)(1+t\sqrt{AC})^2$ and by $(1-A)(1+2t\sqrt{AH_0}+t^2 AC)$. Cauchy–Schwarz gives the first candidate from the first bound. Taking interval endpoints in the second gives the middle candidate. Dropping negative terms in the expansion of the second and maximizing the resulting quadratic in $\sqrt A$ gives the last. The denominator is common to both members of a pair. The remaining factor $c^2$ is at most $(1-u a_-)^2$.

On the negative sector, a symmetric input of frequency $j$ is sent by $D$ to alternating frequency $-2-j$. The two charges together cost at most $s_i^2(1+A)L(j)\le L(j)$ per squared input norm, using $K\ge1$ and $c\le1$. An unused target contributes zero. The case $A=0$ follows directly. For $t=0$ use $K=1-a_-$ and omit the alternating charge, since $s_i^2\le1-a_-$.

The verifier checks $L\ge0$, positivity of all losses needed in denominators, and $R>h$ for every charge. For each such target set $W=hR/(R-h)$, rounded up. At $v$ when $t=0$ take $W=h$. All other weights vanish. Completing the square as in [tilt.md](tilt.md) now bounds the total residual by $\sum_i\langle z_i,W(H)z_i\rangle$.

## 3. A tighter bound on the cubic term

Let $G_I$ be the Hermitian triple products. The Gram argument in [range-extension.md, §3](range-extension.md) gives $\sum_I|\langle b,G_I b\rangle|^2\le\theta$ for a unit vector $b$, where $\theta=1+3\binom{m-3}2/(2m-11)$. Its intersection calculation applies for these $m$ as well. For a transition between two unit vectors the bound is $2\theta$ by splitting complex coefficients into real and imaginary parts. Keep the first bound on the diagonal of the Schmidt expansion. With Schmidt coefficients $x_1,x_2$ satisfying $x_1^2+x_2^2=1$, each weighted transition array has squared norm at most

$$
\theta(x_1^2+x_2^2)+4\theta x_1 x_2\le3\theta .
$$

Cauchy–Schwarz on the two arrays and $H^3-(3m-2)H=-6\sum_I G_I\otimes G_I$ give the absolute expectation bound $18\theta$. This improves the earlier $24\theta$ without a change to the intersection argument.

## 4. Joint Gaussian localization for the second moment

For the sizes below 50 we also improve the second moment. In the notation of [the main proof, §3](proof.md), fix $n$ and let $T_*$ be the supremum of $\|K\|$ for **all** real skew matrices $M_0,\ldots,M_3$ with

$
\|M_0+\textstyle\sum_{i=1}^3 r_iM_i\|\le1\quad (|r|\le1),\qquad
K=\sum_{i=0}^3\tau_i\otimes B_i,\quad B_i=L(M_i).
$

It is finite since each matrix is contractive and $\|B_i\|\le n$. Every product state has absolute expectation at most $n$ by the same skew normal form. The matrices arising from a compression of $H^2$ obey this constraint.

Take a centered real Gaussian $g$ on $\mathbb R^3$ whose square is the probability density of covariance $(4s^2)^{-1}I$. Use the isometry in Fourier coordinates
$
(Jz)(t)=g(t)U(t)z,\qquad U(t)=e^{-iT(t)},\qquad T(t)=\sum_{j=1}^3t_j B_j
$
with identity on the qubit understood. Let $x_i$ be multiplication in the outcome coordinates, represented by $i\partial_i$ here.

First, $\|J^\dagger KJ-K\|\le6 T_*/s^2$. Indeed, $N=\sum_j t_j M_j$ has norm at most $|t|$ by half differences. The double commutator $[T,[T,K]]$ has coefficient matrices $-4[N,[N,M_i]]$ by the Clifford relations. Their entire affine combination on the unit ball has norm at most $16|t|^2$. Scaling all four matrices together bounds the operator norm of the double commutator by $16|t|^2 T_*$. Taylor expansion of conjugation to first order with integral remainder costs at most half this. The linear term averages to zero and $\mathbb E |t|^2=3/(4s^2)$.

Second, for each unit input,
$
\sum_{i=1}^3\|(x_i-B_i)Jz\|^2\le3s^2+6n^2/s^2 .
$
The derivative of $g$ contributes $s^2$ per coordinate. Its cross term vanishes pointwise since $i(\partial_i U)U^\dagger-B_i$ is Hermitian. By differentiating the exponential, $i(\partial_i U)U^\dagger$ is the average of $e^{-irT}B_i e^{irT}$ over $0\le r\le1$. Its difference from $B_i$ has norm at most $\|[T,B_i]\|/2$. The part $t_i B_i$ commutes with $B_i$, so the skew commutator estimate gives $\|[T,B_i]\|\le4n\sqrt{|t|^2-t_i^2}$. Squaring and integrating proves the displayed bound.

After inverse Fourier transform, dephase the qubit at each outcome in the eigenbasis of its conditional reduced state as in [middle.md, §3](middle.md). The two transverse Pauli means are zero. Replacing the corresponding rotated observables by their deviations from the rotated coordinates therefore preserves the two terms to be bounded. Cauchy–Schwarz bounds their sum in absolute expectation by $\sqrt{2(3s^2+6n^2/s^2)}$ after averaging. The dephased mixture of products costs at most $n$. Taking the supremum now gives
$
T_*\le n+\sqrt{2(3s^2+6n^2/s^2)}+6T_*/s^2 .
$
Use $s^2=11n/5>6$. Since $H^2$ compresses to $mI-2K$, the new second moment cap is
$
m+2\,\frac{n+\sqrt{2(3s^2+6n^2/s^2)}}{1-6/s^2}.
$

## 5. Checking the entire interval

Use the fourteen functions of [tilt.md, §4](tilt.md) with the refined second moment of that section for $n\ge50$, the joint estimate of Section 4 for $n<50$, cubic caps $18\theta/m$ and the six normalized functions $P_r$ above in the hyperbolic slots, each with cap two. The remaining caps are unchanged. Let $E$ be the resulting cost including the largest pointwise shortfall, with zero in the swap slot, and $b_s$ the nonnegative swap coefficient. By Section 1 the cost summed over the errors is at most $BE-A(3-B)G$ where

$$
G=E[(1-u a_+)^2t(2-t)-u^2 a_+]-b_s[t^2+a_+(u^2+2ut)] .
$$

The checker requires $E,G\ge0$. For $B>0$ put $\lambda=A/B$. Since $A(3-B)/B=3\lambda-A\ge\max(0,3\lambda-a_+)$, the linear budget suffices if

$$
E-G\max(0,3\lambda-a_+)<p+q-(3p-q)\lambda .
$$

Checking $0,a_+/3,1/3$ covers this piecewise linear test. When $B=0$ all the errors vanish and the transfer alone suffices. This proves (2) of the main proof at each certified size.

The JSON lines contain the size, six bases in ten-thousandths and a partition of $[0,1]$. Each record contains the two endpoints in thousandths, $(\gamma,t,p_0,q_0,r,f,u)$ in billionths, and the fourteen coefficients in units of $10^{-11}$. Numerical search supplied only these integers. The verifier bisects the secular root 120 times, then integrates the exact coefficients from [small_dual.py](small_dual.py) using the endpoint dictated by each sign. It rounds terms upward on a $10^{-16}$ grid, uses upper square roots from integer square roots, and rounds each normalized hyperbolic function downward. All frequency tests and interval comparisons are rational.

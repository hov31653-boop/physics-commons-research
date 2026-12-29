# Finite extension through eight qubits

This supplement proves (2) in [the main proof](proof.md) for $n=6,7,8$. Use Sections 1, 2 and 4, in particular the notation $w,e_i,d_i,\delta,A_0$. We need only $\sum_i\|d_i\|^2\le3\delta/2$ from the variance argument. Write $\Pi_l$ for the spectral projection of $H$ at $l$, zero for missing eigenvalues.

## 1. Paying for the exceptional frequencies

Choose slopes $(p,q)$ equal to $(1,1),(1,9/8),(9/10,63/50)$ for $n=6,7,8$ respectively. Set

$$
L(u)=p(u-1)-D_1(u),\qquad Q(l)=D_{-3}(l)+q(l+3)
$$

on the symmetric and alternating frequencies respectively. The exact tests in [verify.py](verify.py) give $L\ge0$. Only $l=13$ can have positive $Q$, with one additional possibility $l=-11$ at $n=8$. The linear terms of (2) total $-(p+q)\delta+2(p-q)A_0\le-(p+q)\delta$ by (3).

For each $i$ put $J=S_i\otimes I$. On the alternating sector $J$ takes frequency $l$ into the orthogonal sum of symmetric frequency $u=-2-l$ and alternating frequency $v=2-l$. Indeed $HJ=J(-H+2C)$ and $FJ=-JC$ on this sector, with $C=S_i\otimes S_i$ commuting with $H,F$. The two target projections of $Jw$ therefore have squared norms adding to $\|\Pi_l w\|^2$. Recall $Jw=s_i e_i+d_i$ with $0\le s_i\le1$.

For a positive $Q(l)$ put $h=Q(l)/3$. Sum the following bound over $i$, which accounts for the factor three:

$$
h\|\Pi_l w\|^2
\le L(u)\|\Pi_u e_i\|^2
+W_s\|\Pi_u d_i\|^2+W_a\|\Pi_v d_i\|^2 .
$$

Omit the symmetric terms if $u$ is absent. This follows by completing the square whenever $W_a\ge h$, $L(u)>h$ and $W_s\ge h L(u)/(L(u)-h)$. Different $l$ use distinct frequencies in each target sector, so the $L$ terms are covered by the negative residuals in (2). The following rational choices satisfy the inequalities, checked using upper bounds for $h$ and lower bounds for $L$.

| $n$ | $l$ | $u$ | $v$ | $W_s$ | $W_a$ |
|---|---|---|---|---|---|
| 6 | 13 | absent | −11 | — | 4 |
| 7 | 13 | −15 | −11 | 8 | 4 |
| 8 | 13 | −15 | −11 | 10 | 5 |
| 8 | −11 | 9 | 13 | 1/5 | 1/5 |

## 2. Spectral overlap for vectors of Schmidt rank at most two

The following table bounds $\|\Pi_l z\|^2/\|z\|^2$ for such vectors. Missing frequencies have zero weight.

| $n$ | $d$ | $l=-15$ | $l=-11$ |
|---|---|---|---|
| 6 | 64 | 0 | $4/d$ |
| 7 | 128 | $2/d$ | $28/d$ |
| 8 | 256 | $4/d$ | $52/d$ |

To see this, the commuting involutions $S_j\otimes S_j$ have joint eigenlines indexed by signs of product $(-1)^n$. Each proper nonempty subproduct has trace zero since the corresponding single-register monomial anticommutes with some generator. Thus each allowed joint projector has trace one by expanding the sign projector. Choose the joint unit vector $\Omega$ with every sign $(-1)^n$. Its reduced state commutes with all $S_j$, so is $I/d$ since the generators generate the full matrix algebra.

For $r=0,1,2,3$ let $G_A$ be the product on a size-$r$ subset, with a unit phase making it Hermitian. The vectors $(G_A\otimes I)\Omega$ form an orthonormal basis for frequency $(-1)^{n+r}(m-2r)$, by the conjugation signs. A normalized vector in that eigenspace has largest squared Schmidt coefficient $\|\sum c_A G_A\|_{\rm op}^2/d$ where $\sum |c_A|^2=1$. Its squared overlap with a normalized vector of Schmidt rank at most two is at most twice this, by projection onto the latter's first Schmidt support. Taking the supremum proves the desired projection bound once the operator norms are controlled.

At degree zero the squared norm is one. At degree one it is at most two by separating real and imaginary parts. At degree two the squared norm is at most $2n$ by the same separation and the real skew normal form, since the squared skew block coefficients sum to the squared Euclidean coefficient norm.

For degree three we need only $m=17$. We prove a squared norm bound of 13 for real unit coefficients. Fix a unit vector $a$ and set $x_A=\langle a,G_A a\rangle$, $s=\sum_A x_A^2$. If $s>0$, form the real Gram matrix of $x_A G_A a$ divided by $s$, using real parts of inner products. It is positive semidefinite of trace one. Its sum of entries is at least $s$ by projecting the vector sum onto $a$. Distinct triples anticommute unless they intersect in exactly one point. Averaging the Gram matrix over all label permutations thus gives $(I+tB)/\binom{17}3$, where $B$ is adjacency for intersection one, of valency $3\binom{14}2=273$.

The function on triples $A$ given by $(1_{1\in A}-1_{2\in A})(1_{3\in A}-1_{4\in A})$ is an eigenvector of $B$ at $-23$. Where it vanishes a transposition cancels the sum. At $\{1,3,5\}$ the contribution is $-12-12+1$ and symmetry handles the rest. Hence $t\le1/23$, giving $s\le1+273/23<13$. Cauchy–Schwarz and the variational principle prove the real coefficient bound. Separating real and imaginary coefficients gives 26 for complex coefficients, as required.

## 3. Closing the estimate

At $n=8$ charge the entire low-frequency row at $1/5$ times $\|d_i\|^2$ by orthogonality. The other costs follow from the overlap table. The resulting multipliers of $\sum_i\|d_i\|^2$ are at most

$$
4\cdot4/64,\qquad (8\cdot2+4\cdot28)/128,\qquad
1/5+(10\cdot4+5\cdot52)/256 .
$$

Each times $3/2$ is strictly below its corresponding $p+q$. Thus the linear loss absorbs all positive residuals, proving (2) in these three cases.

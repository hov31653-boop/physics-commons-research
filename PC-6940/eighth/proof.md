# The one-eighth Schmidt-number cutoff for every register size

Eric·zhou (hustibpe) · PC-6940 · Partial solution for review

## 1. Result and reduction

For $d=2^n$, $m=2n+1$, $n\ge3$, let $M(n,k)$ be the anticommuting Pauli witness maximum at Schmidt number at most $k$, as in [Goel et al., Eq. (7)](https://arxiv.org/html/2608.02439v1). Write $\mu(n,k)$ for the greatest adjacency radius of an induced $k$-vertex subgraph of the $n$-cube. We prove
$$
M(n,k)\le m-7+8k/d\quad(1\le k\le d/8),\qquad
M(n,d/8)=1+2\mu(n,d/8)=2n-5 .
$$
This improves the [quarter-dimension bound](../quarter/proof.md) by one unit in the stated range. We use a concentration statement about the **squared** values of a sum of independent uniform signs. The proof is computer-assisted, with five explicit functions and a finite rational verification valid in every dimension.

Recall the reduction in [the quarter-dimension proof, §§1–2](../quarter/proof.md). For a pure coefficient matrix with singular values $x_i$ and left and right singular vectors $u_i,v_i$, Cauchy–Schwarz on the two transition arrays $\sqrt{x_i x_j}\langle u_i,S_l u_j\rangle$ and their counterparts with $v$ reduces the upper bound to positive semidefinite $D$ of rank at most $k$ and Frobenius norm one. This suffices for mixtures by linearity. Let $D_j$ be its orthogonal projection onto degree $2j$ in the Hermitian even Clifford monomial basis. Put $p_j=\|D_j\|_F^2$. The generator conjugation signs give
$$
w(D)=\sum_{j=0}^n(m-4j)p_j,\qquad \sum p_j=1,\qquad
p_0=(\operatorname{tr}D)^2/d\le k/d .
$$
Conjugation in the computational basis followed by the product of all generators containing $Y$ defines an antiunitary $J$ sending each generator to $(-1)^n$ times itself. Thus $\widetilde D=JDJ^{-1}=\sum_j(-1)^jD_j$, since the monomials have phase $i^j$. Write
$$
O=(D-\widetilde D)/2,\qquad P=\|O\|_F^2=\sum_{j\ {\rm odd}}p_j\le1/2,
$$
using $\operatorname{tr}(D\widetilde D)\ge0$. The crucial extra fact is $\operatorname{rank}O\le2k\le d/4$.

Let $L=D_1$ be the bivector part and $Q$ the support projection of $O$. We claim
$$
\operatorname{tr}(QL^2)\le\tfrac34\operatorname{tr}(L^2). \tag{1}
$$
Indeed $L$ is a real linear combination of $iS_aS_b$ with $a<b$. Orthogonal normal form of its real skew coefficient matrix writes it as $\sum_{i=1}^n c_i\,iS'_{2i-1}S'_{2i}$ in a rotated generator list. The pair involutions commute. A generator in a pair exchanges just the corresponding two sign spaces and preserves all other signs. Hence the $2^n$ sign choices occur once each. The eigenvalues of $L$ are precisely $\sum c_i\epsilon_i$. In this eigenbasis $Q$ has diagonal entries in $[0,1]$ of sum at most $d/4$. Apply the lemma below, scaling by $\sum c_i^2$ when nonzero. This proves (1).

Since $QO=O$, the Hilbert–Schmidt inequality gives
$$
p_1^2=|\operatorname{tr}(OL)|^2\le P\|QL\|_F^2\le\tfrac34Pp_1.
$$
Thus $p_1\le3P/4$, including the zero case. Keeping the exact weights at $j=0,1,2,3$ and majorizing the rest by the appropriate even or odd weight yields
$$
w(D)\le m-8+8p_0+8p_1-4P\le m-8+8k/d+2P\le m-7+8k/d .
$$
At $k=d/8$ take the normalized diagonal matrix supported uniformly on a codimension-three coordinate subcube. On diagonal matrices the witness is identity plus twice cube adjacency. This gives $1+2(n-3)=2n-5$, and the same upper bound applies to the graph optimum because every diagonal competitor is feasible.

## 2. Concentration lemma and the case of three large coordinates

**Lemma.** For independent uniform signs $\epsilon_i$, real $a_i$ with $\sum a_i^2=1$, and any function $0\le f(\epsilon)\le1$ with $\mathbb E f\le1/4$,
$$
\mathbb E f X^2\le3/4,\qquad X=\sum a_i\epsilon_i .
$$
Equality is achieved by three equal nonzero coefficients and the event that their signs agree.

Fix the number of signs and maximize over $f$ and the unit sphere, a compact problem. After sign changes and permutation take a maximizing vector $a$ decreasing and nonnegative. Pad by zeros if necessary. Write $\lambda$ for the maximum. For this fixed $f$, $a$ is a top unit eigenvector of the positive semidefinite matrix $\mathbb E f\epsilon\epsilon^T$. For every unit vector $b$,
$$
\mathbb E f(b\cdot\epsilon)^2\ge\lambda(a\cdot b)^2. \tag{2}
$$

We first handle $a_1\ge a_2\ge a_3=c\ge2/5$ and $v=1-a_1^2-a_2^2-c^2\le1/20$. Set $h=a_1+a_2$ and $T=\sum_{i>3}a_i\epsilon_i$. Then $2c\le h<3/2$ and $\mathbb E T^4=3v^2-2\sum_{i>3}a_i^4\le3v^2$. Write $x_+=\max(0,x)$. By thresholding,
$$
4\mathbb E fX^2\le h^2+4\mathbb E(X^2-h^2)_+ .
$$
Up to simultaneous reversal, one of the four first-three sign patterns has sum $h+c$. Its contribution to the last term is
$$
(h+c)^2+v-h^2+\mathbb E(h^2-(h+c+T)^2)_+ .
$$
The last expectation is bounded by $2h\,\mathbb E(-T-c)_+$. The other three patterns have absolute sum at most $h-c$. Since $x\mapsto(x^2-h^2)_+$ is convex and $T$ symmetric, each of their contributions is bounded by $\mathbb E((h-c+T)^2-h^2)_+$. This equals the sum of $2h\,\mathbb E(T-b)_++\mathbb E(T-b)_+^2$ over $b=c,2h-c$, by separating the two tails and using symmetry.

For $b>0$ the ratios $(x-b)_+/x^4$ and $(x-b)_+^2/x^4$ on $x>0$ are at most $27/(256b^3)$ and $1/(16b^2)$, by differentiation. Only half the fourth moment is needed on a given side. Set $K=(27/256)(5/2)^3$, $H=(1/16)(5/2)^2$. Since $2h-c\ge3c$, the combined error beyond $(h+c)^2+v$ is bounded by
$$
3v^2\left[\tfrac32K+3\left(\tfrac32 K(1+1/27)+\tfrac12 H(1+1/9)\right)\right]
\le40v^2\le2v.
$$
Now $(h+c)^2\le3(1-v)$ proves the lemma in this case.

## 3. Reduction to 734 boxes independent of the dimension

Let $j$ be the number of coordinates at least $2/5$, capped at three. Keep the largest $j$ coefficients and the Euclidean length of the remaining vector. Round these $j+1$ numbers to nearest multiples of $1/25$. Denote the integer numerators of the retained coefficients in increasing order by $p_1,\ldots,p_j$ (local notation), and the tail numerator by $r$. Keep the original tail direction when its rounded length is nonzero. Let $b$ be the resulting vector renormalized to unit norm, and $R^2=\sum p_i^2+r^2$. The retained entries of $b$ are $p_i/R$ in the corresponding positions. The tail has variance $V=r^2/R^2$.

The unnormalized rounded vector is within $\sqrt{j+1}/50$ of $a$. Its whole line passes within that distance, so $(a\cdot b)^2\ge1-(j+1)/2500$. For $j=0$, $b=a$ exactly. Define $\delta=0$ in that case and $\delta=(j+1)/2500$ otherwise.

The function `boxes()` in [verify.py](verify.py) enumerates all possibilities. Each $p_i$ lies in $[10,25]$ and $0\le r\le25$. The sum of squared lower endpoints in units of $1/50$ must be at most 2500 and that of squared upper endpoints at least 2500. A lower endpoint at zero is clipped to zero. For $j=3$, $(2r+1)^2\le125$ was covered in Section 2. When $j=0$ only $r=25$ is needed.

Every tail coordinate of $b$ has magnitude at most
$$
B=\frac rR\min\left(1,\frac{q}{\max(1,2r-1)}\right),\qquad
q=\begin{cases}20&j<3,\\ \min(25,2p_1+1)&j=3.\end{cases}
$$
Indeed, before rounding the tail length was at least $(2r-1)/50$ and each tail coordinate was at most $q/50$. For three retained coordinates use both ordering and the bound $a_4\le1/2$. If $r=0$ the rounded tail vanishes. For $j=0$ use $B=2/5$ directly.

## 4. Five global bounds and their expectations

Write $Y=b\cdot\epsilon$. Each row of [functions.json](functions.json), divided by $10^9$, specifies $A,D,C$ and $w_1,\ldots,w_{35}$. Section 5 verifies for all real $x$ that
$$
g(x)=A+Dx^2+\sum_{i=1}^{35} w_i\cos(ix/5)\ \ge\ (C-x^2)_+ .
$$
Here $i$ in the cosine is an integer index. Using $\mathbb E Y^2=1$ and $C>0$ gives
$$
\mathbb E fY^2\le C/4+\mathbb E(Y^2-C)_+
\le1-3C/4+A+D+\sum_i w_i\mathbb E\cos(iY/5).
$$
For each box the verifier finds a row for which this last upper bound is **strictly below** $(3/4)(1-\delta)$. By (2) this proves the lemma.

For clarity, the expectations are bounded without listing any tail coordinates. At $t=i/5$ the expectation is the product of cosines of $t$ times the individual coefficients, by independence. Multiply the retained factors explicitly. For the tail product set $u=tB$. The checker ensures $u<3\pi/2$. If no tail factor is negative, the product lies in $[0,\exp(-Vt^2/2)]$ by $\cos x\le e^{-x^2/2}$ on $[0,\pi/2]$ (integrate $\tan x\ge x$). If $k$ factors are negative, the sign is determined by parity unless the product vanishes. Its absolute value is at most
$$
z^k\exp\!\left(-\tfrac12\max(0,Vt^2-ku^2)\right),\qquad
z=\begin{cases}\max(0,-\cos u)&u<3.14,\\1&u\ge3.14.\end{cases}
$$
The negative factors together consume at most $ku^2$ of the squared arguments. They consume more than $k\pi^2/4>2.46k$ as well. Thus $Vt^2\le49$ requires checking at most 19 negative factors. The verifier takes the full interval enclosing these cases and multiplies by the retained factors with outward errors. Only squares of arguments are needed and these are rational.

## 5. Verification details

Run `python -I verify.py` with Python 3.10 or later. All finite inequalities use integers or rational numbers. The coefficients are input data, so no numerical optimization program is needed to verify them.

* **Point values.** Set $U=10^{30}$. To enclose $U\cos\sqrt{x}$ for rational $0\le x\le49$, start at $U$ and generate magnitudes through term 50 by multiplying by $x/((2j-1)2j)$ and rounding down. The error in a magnitude is bounded by $e_0=0$, $e_j=1+49e_{j-1}/((2j-1)2j)$. The checker verifies $\sum_{j=1}^{50}e_j+U49^{51}/102!<100$, including the alternating remainder. For $e^{-x}$ at $x\ge0$, rounding each magnitude down in the positive series for $Ue^x$ through term 64 gives a lower denominator. Dividing $U$ by this denominator gives an upper bound.
* **Cosines on the mesh.** Let $\Delta=1/5000$ and $\theta=i\Delta/5$ for frequency index $i$. Starting from $s_0=U$ and $s_1$ obtained above, use $s_{l+1}=\lfloor 2s_1s_l/U\rfloor-s_{l-1}$. Relative to the recurrence with exact coefficient $2\cos\theta$, the forcing has magnitude below 202 while $|s_l|\le U+10^{15}$. The impulse response at lag $h$ is $\sin((h+1)\theta)/\sin\theta$, of magnitude at most $h+1$ by the geometric sum. Thus the initial error below 100 and all forcing together give error at most $202(l+1)^2<10^{15}$ through $l=80000$, closing the induction.
* **Between points.** Check both $g(x)$ and $g(x)+x^2-C$. After subtracting the cosine error allowances, the smaller value at each mesh point must be at least
$$
\frac{\Delta^2}{8}\left(2(D+1)+\sum_i|w_i|(i/5)^2\right).
$$
This covers the linear interpolation error by the second-derivative bound for either function. For $|x|\ge16$, use $D\ge0$, $A+256D\ge\sum_i|w_i|$ and $C<4$. Evenness covers negative arguments.
* **Expectations.** The interval routine uses $\pi>3.14$ and outward errors as above. In units of the coefficient denominator the expression computed in the box test is the upper bound from Section 4 minus $3/4$. The test additionally charges $3\delta/4$. All 734 boxes pass with remaining slack greater than $61/10^6$. See [recorded output](check_output.txt).

## 6. Equality

Equality in the lemma requires precisely three nonzero coefficients of equal absolute value. Indeed every case outside Section 2 is strict for a maximizer. In Section 2 the coefficient multiplying $v^2$ is strictly below 40, so equality requires $v=0$ and equality in the three-term Cauchy–Schwarz bound. The top value of $X^2$ is then 3 on exactly a quarter of the cube. Hence $f$ must be the indicator of agreement after absorbing the coefficient signs.

Consequently the bound of Section 1 is strict for $k<d/8$. At equality we must have $P=1/2$ and $p_1=3P/4>0$. Equality in (1) forces $\operatorname{rank}Q=d/4$ and the three equal nonzero coefficients of $L$, which we take positive by reversing pair signs. The diagonal of $Q$ is exactly the indicator of the two sign patterns $+++$ and $---$ on these pairs. A projection with such a diagonal is diagonal, by applying it and its complement to each basis vector. Equality in Hilbert–Schmidt Cauchy–Schwarz makes $O$ a positive multiple of $QL$. Also $\operatorname{tr}(D\widetilde D)=0$, so these two positive matrices have orthogonal supports and $D=2O_+$, with the subscript denoting positive part. Thus every positive optimizer is the Frobenius-normalized projection onto the joint $+++$ eigenspace of three disjoint pair involutions in an orthogonally rotated generator list. Conversely, expanding the three commuting factors $(I+iS'_{2j-1}S'_{2j})/2$ gives masses $\binom{3}{j}/8$ at indices $0\le j\le3$, so every such projection attains the bound after normalization. We make no classification of general nonpositive coefficient matrices.

## 7. Comparison

The cases $n=3,4,5$ at this cutoff overlap $k=1,2,4$. For small $k$, also use [the earlier bound](../proof.md) $k+1$ and the source paper's $2k-1$. The present result leaves arbitrary $k$ open.

[Fang and Huang, Lemmas 2.3–2.5](https://arxiv.org/html/2610.40486v1) use trigonometric bounds for a related first-moment problem at density $1/8$. The lemma here instead controls a second moment on mass $1/4$, needed for (1). To see the relation, for an event $E$ of mass $1/8$ and any unit signed sum $X$, discard the nonpositive terms in $\mathbb E 1_E X$. The remaining set $F$ and its antipodal reflection are disjoint. Applying our lemma to their union gives $\mathbb E 1_F X^2\le3/8$, so $(\mathbb E 1_E X)^2\le3/64$ after choosing the overall sign to make the first moment nonnegative. Maximizing over the direction recovers their numerical level-one bound. Their result is not assumed in the proof.

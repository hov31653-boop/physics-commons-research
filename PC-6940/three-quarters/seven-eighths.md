# A stronger bound near full dimension and the seven-eighth cutoff

Eric·zhou (hustibpe) · PC-6940 · Partial solution for review

Continue the notation of [the first theorem](proof.md). We prove for $n\ge3$, $\rho=(d-k)/d\in[0,1/8]$, with $\alpha=\sqrt7-1$, that
$$
M(n,k)\le m-8+\lambda,\qquad
\lambda=\lambda_{\max}\begin{pmatrix}
\alpha+8\rho & 8\sqrt{\rho(1-2\rho)}\\
8\sqrt{\rho(1-2\rho)} & 8(1-2\rho)
\end{pmatrix}. \tag{5}
$$
In particular
$$
M(n,7d/8)=1+2\mu(n,7d/8)=2n-5+2\sqrt7.
$$
The matrix in (5) replaces 2 by $\alpha<2$ in the first diagonal entry of the estimate in Section 2 of the first proof. Its top eigenvalue is strictly smaller for $0<\rho\le1/8$ because the off-diagonal entry is then positive. The previous spectral rearrangement alone does not justify this replacement. We use a subspace determined by the kernel.

## 1. A weighted bound for the odd component

Use a normalized positive coefficient matrix $D$ as in the first proof. Let $O=(D-\widetilde D)/2$ and $L=D_1$ be the odd-index part and the bivector part, respectively. Put $\beta=2+2\sqrt7$. For **any** orthogonal projection $Q$ of rank at most $d/4$, define the orthogonal projection on matrix space $T(X)=QXQ$. We claim
$$
8\|L\|_F^2-4\|O\|_F^2\le 2\alpha\|T(O)\|_F^2+\beta\|(I-T)O\|_F^2 . \tag{6}
$$

Indeed by [the sign-sum lemma in the one-eighth proof, Sections 1–5](../eighth/proof.md),
$$
\|T(L)\|_F^2\le\operatorname{tr}(QL^2)\le(3/4)\|L\|_F^2 .
$$
The lemma applies because the bivector spectrum consists of all signed sums and the diagonal of $Q$ in its eigenbasis has mean at most $1/4$. Since $2\alpha<\beta$,
$$
\frac{\|T(L)\|_F^2}{4+2\alpha}+\frac{\|(I-T)L\|_F^2}{4+\beta}
\le \left(\frac{3/4}{4+2\alpha}+\frac{1/4}{4+\beta}\right)\|L\|_F^2
=\frac{\|L\|_F^2}{8}.
$$
Apply weighted Cauchy–Schwarz to $\langle L,O\rangle=\|L\|_F^2$ with this factor and reciprocal weights on the two parts of $O$. Cancel $\|L\|_F^2$ if positive. This proves (6), which is immediate if $L=0$.

The grading gives
$$
w(D)\le m-8+\frac8d(\operatorname{tr}D)^2+8\|L\|_F^2-4\|O\|_F^2 . \tag{7}
$$
Indeed the weights on $j=0,1,2,3$ are exact. For the higher indices use $m-8$ on even and $m-12$ on odd indices.

## 2. Choosing the projection from the kernel

Let $r=d-k$, and choose an $r$-dimensional subspace $K\subseteq\ker D$. Let $Q$ project onto $U=K+JK$, with dimension $\ell$ between $r$ and $2r\le d/4$. Since $J^2$ is scalar (conjugation changes only the signs of imaginary generators and their product squares to a scalar), $U$ is invariant under $J$. Set $A=QDQ$, $a=\|A\|_F$, $b=\|(I-Q)D(I-Q)\|_F$ and $c^2=1-a^2-b^2$, the total squared norm of the two off-diagonal blocks. The restriction of $A$ to $U$ kills $K$, so
$$
\operatorname{tr}D\le\sqrt{\ell-r}\,a+\sqrt{d-\ell}\,b .
$$

For any positive block $B$ on a $J$-invariant subspace, $\|(B-\widetilde B)/2\|_F^2\le\|B\|_F^2/2$ by positivity of the overlap. For the off-diagonal blocks together the squared norm cannot increase under taking the odd part, by the triangle inequality and isometry. In particular
$$
\|T(O)\|_F^2\le a^2/2,\qquad
\|(I-T)O\|_F^2\le b^2/2+c^2.
$$
For the needed sharper accounting of the trace, split the complementary diagonal block into its even and odd parts of norms $b_+,b_-$, with $b_+^2+b_-^2=b^2$. The odd part has trace zero, so in the trace bound we may replace $b$ by $b_+$. In the second norm bound we may replace $b^2/2$ by $b_-^2$. Together (6) and (7) give
$$
w(D)-(m-8)\le \frac8d(\sqrt{\ell-r}\,a+\sqrt{d-\ell}\,b_+)^2
 +\alpha a^2+\beta(b_-^2+c^2). \tag{8}
$$

## 3. The scalar comparison

The larger eigenvalue in (5) is the unique $t>\alpha$ satisfying
$$
8\left(\frac{\rho}{t-\alpha}+\frac{1-2\rho}{t}\right)=1.
$$
This follows by expanding the determinant, with $t=8$ when $\rho=0$. The left side decreases in $t$. At $t=\beta$ it decreases as $\rho$ increases because $\beta>2\alpha$, and equals one at $\rho=1/8$ by $1/(\beta-\alpha)+6/\beta=1$. Thus $\lambda\ge\beta$. Also
$$
\frac8d\left(\frac{\ell-r}{\lambda-\alpha}+\frac{d-\ell}{\lambda}\right)\le1
$$
because the left side increases with $\ell$ and is one at $\ell=2r$. Hence Cauchy–Schwarz bounds the squared term including $8/d$ in (8) by $(\lambda-\alpha)a^2+\lambda b_+^2$. This proves (5), including the case $K\cap JK\ne0$.

## 4. Attainment

At $\rho=1/8$ we have $\lambda=\beta$. Delete the three-bit string $000$ times the remaining cube. On the other seven strings take entries $2,\sqrt7,3$ according to Hamming weight $1,2,3$, constant in the other coordinates. In the first three coordinates the neighboring sums are $2\sqrt7,7,3\sqrt7$ respectively, giving eigenvalue $\sqrt7$. After normalization the diagonal witness is $1+2(n-3+\sqrt7)$, as claimed. Every induced graph competitor is a feasible diagonal test. At $n=3,4$ this overlaps the one- and two-dimensional kernel cases.

Only the one-eighth sign-sum lemma needs a computer-assisted estimate in this argument. The [local checks](verify.py) are consistency tests for the reduction. Run [the earlier checker](../eighth/verify.py) as well to verify the rational certificates used by that lemma.

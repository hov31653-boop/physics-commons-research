# A three-dimensional kernel in the four-qubit Pauli witness

Eric·zhou (hustibpe) · PC-6940 · Partial result for review

## 1. Statement and strategy

For the anticommuting Pauli witness of [Goel et al., Eq. (7) and Table 2](https://arxiv.org/html/2608.02439v1), we prove
$$
M(4,13)=1+2\mu(4,13)=9-y,\qquad 1.003414160877<y<1.003414160878.
$$
Here $M$ is the maximum at Schmidt number at most 13 and $\mu$ the largest induced adjacency radius on 13 vertices of the four-cube. Section 3 defines $y$ exactly. Deleting a path on three vertices attains the optimum. This gives the quantum upper bound for the graph value listed as 7.9966 in the source. Other register sizes with three-dimensional kernel remain open in this work.

The [earlier estimate (1)](../three-quarters/proof.md) from [#16408](https://github.com/OpenRSI-Foundation/physics-commons/issues/16408) at $\rho=3/16$ gives approximately 8.089454, compared with 7.996586 here.

We retain all five Clifford components of the inverse operator in the kernel method. A uniform test on the kernel is insufficient even on the optimal path. The needed correction downweights one direction. A calculation on the third exterior power locates a suitable direction for an arbitrary kernel.

## 2. The inverse operator with every degree retained

Let $S_i$ be the nine generators in the [earlier notation](../proof.md) and put
$$
\Phi(X)=\sum_i S_i X S_i,\qquad \mathcal L=9I_{\rm op}-\Phi.
$$
On a pure coefficient matrix $X$ of Frobenius norm one the witness is $\langle X,\Phi(X)\rangle$ by vectorization, with the transpose on the second register. Schmidt rank is matrix rank. Linearity handles mixtures. For any rank at most 13 take a rank-three orthogonal projection $P$ into the right kernel. It suffices to find a Hermitian $D=PDP$ with nonzero trace and
$$
F(D)=16\langle D,(\mathcal L-yI_{\rm op})^{-1}D\rangle\le0. \tag{1}
$$
Indeed the Hermitian even Clifford monomials $i^j S_{i_1}\cdots S_{i_{2j}}$ in increasing order give a trace-orthogonal basis by their distinct conjugation signs. The eigenvalues of $\mathcal L$ are $4j$, $0\le j\le4$. Only the scalar direction has negative shifted weight. Writing $D_j,X_j$ for the components, (1) gives $\sum_{j>0}\|D_j\|_F^2/(4j-y)\le\|D_0\|_F^2/y$. From $\langle D,X\rangle=0$ and weighted Cauchy–Schwarz we get $y\|X_0\|_F^2\le\sum_{j>0}(4j-y)\|X_j\|_F^2$. This proves the required bound without restricting $X$ to positive or real matrices.

Let $J$ be computational conjugation followed by the product of the four imaginary generators, and $\widetilde D=JDJ^{-1}$. It fixes all generators and acts by $(-1)^j$ on Hermitian components as in [the quarter proof](../quarter/proof.md). The degree-eight space is spanned by the nine generators since the product of all nine is scalar. Write
$$
u_i(D)=\operatorname{tr}(DS_i),\quad B(D)=\sum_i u_i(D)S_i,\quad
T(D)=\operatorname{tr}(D\Phi(D)),\quad U(D)=|u(D)|^2,\quad Q(D)=\operatorname{tr}(D\widetilde D).
$$
In particular $B(D)=16D_4$. Define real constants $a,b,c,d,e$ by the five identities
$$
\frac{16}{4j-y}=16a\,\mathbf1_{j=0}+b+(9-4j)c+16d\,\mathbf1_{j=4}+(-1)^j e. \tag{2}
$$
Then exactly
$$
F(D)=a(\operatorname{tr}D)^2+b\operatorname{tr}(D^2)+cT(D)+dU(D)+eQ(D).
$$
A second useful identity, checked on the same five weights, is
$$
\Phi(D)+B(D)=(\operatorname{tr}D)I+D+\widetilde D-\Phi(\widetilde D). \tag{3}
$$

## 3. The deleted path and exact root

Take the three basis vectors indexed by $0,1,2$ (binary labels) and on this path put weights $1-s,1,1$, with the smaller weight at its center. For this diagonal $D$, the antiunitary sends the support to its disjoint antipodes, so $Q=0$. Direct adjacency and parity give $T=11-10s+s^2$ and $U=(1+s)^2$. Consequently (1)'s left side is
$$
f+gs+hs^2,\quad
f=9a+3b+11c+d,\quad g=-6a-2b-10c+2d,\quad h=a+b+c+d .
$$
Use the root $4fh-g^2=0$ in the interval in Section 1 and take $s=-g/(2h)$. Throughout this interval the following strict bounds hold, with decimals denoting rationals:
$$
\begin{gathered}
h>0,\quad 0<f<0.13630,\quad 0.28949<s<0.28950,\\
0.48555<c<0.48556,\quad 0.16653<d<0.16654,\quad 0.55518<-e<0.55519 .
\end{gathered} \tag{4}
$$
The [checker](verify.py) evaluates the determinant signs (negative then positive) at the two endpoints and encloses the linear coefficients at all 32 vertices of the box of the five fractions in (2). The minimum over $s$ increases strictly with $y$, since every fraction increases and the path matrix is never zero. Thus the root exists and is unique in this interval.

For this path test let $W=(\mathcal L-yI_{\rm op})^{-1}D$. This is diagonal since diagonal matrices form an invariant subspace. Differentiating $F$ in $s$ at its zero minimum gives $W_{00}=0$. Symmetry interchanging the last two path vertices and $\langle D,W\rangle=0$ give $W_{11}=W_{22}=0$. Hence $W\ne0$ is supported on the 13 remaining vertices. There it satisfies $\Phi(W)=(9-y)W$ after compression. The diagonal action of $\Phi$ is identity plus twice adjacency. This proves attainment, and any induced graph Rayleigh quotient is feasible by a diagonal matrix.

## 4. Kernel invariants and the exterior-power estimate

Return to an arbitrary rank-three $P$. Omit the argument $P$ in $T,U,B$ and set
$$
q=Q(P),\qquad \delta=12-T-U,\qquad \epsilon=10-T+U,\qquad u=\sqrt U .
$$
All three of $q,\delta,\epsilon$ are nonnegative. For $\delta$, a standard circular complex Gaussian vector $v$ in the range satisfies $\sum_i(v^\dagger S_i v)^2\le\|v\|^4$ since each unit real combination of the generators squares to identity. The two Gaussian pairings give $T+U\le3^2+3$. For $\epsilon$ we need the following stronger statement:
$$
\|(I-P)(B-\Phi(P))P\|_F^2\le7\epsilon . \tag{5}
$$

As in [the earlier rank-three argument, Section 4](../proof.md), on the third exterior power use $G=\sum_{a<b}\sum_i S_i^{(a)}S_i^{(b)}$ for tensor slots $a,b$. It satisfies $G^2-4G-45I=0$. The [integer enumeration](../verify.py) constructs each of its 560 columns twice, by signed Pauli action on all permutations and by combining the two flips at each bit before antisymmetrization. It checks the polynomial exactly. Our checker reruns that test.

Let $\psi=v_1\wedge v_2\wedge v_3$ be the unit determinant of an orthonormal basis of the range. The direct and exchanged contractions give $\langle G\rangle_\psi=(U-T)/2$, hence $\|(G+5I)\psi\|^2=14\langle G+5I\rangle_\psi=7\epsilon$. The coefficient of the determinant with $v_j$ replaced in place by a unit basis vector $w$ of the orthogonal complement is
$$
\sum_{i,l}\big(\langle w,S_i v_j\rangle\langle v_l,S_i v_l\rangle
-\langle w,S_i v_l\rangle\langle v_l,S_i v_j\rangle\big)
=\langle w,(B-\Phi(P))v_j\rangle .
$$
Indeed only pairs involving the replaced slot survive, and $l=j$ cancels. These single replacements are orthonormal. Summing their squared coefficients proves (5).

## 5. A cancellation and a bound on the smallest eigenvalue

Use the operators on the range of $P$
$$
M=PBP,\quad R=P\Phi(\widetilde P)P,\quad N=P\widetilde P P,\quad E=R-N.
$$
Both $R,N$ are positive, with $\operatorname{tr}N=q$, $\operatorname{tr}R=\delta+q$ by (3). Write $b_1\le b_2\le b_3$ for the eigenvalues of $M$, choose a unit $v$ for $b_1$, and put $t=\operatorname{tr}R-\langle v,Rv\rangle\ge0$. We have $B^2=u^2 I$, $\sum b_i=u^2$, $|b_i|\le u$.

The critical cancellation is
$$
\Re\operatorname{tr}P B(\Phi(\widetilde P)-\widetilde P)=0 . \tag{6}
$$
Indeed $\Phi(PB)=2BP-\Phi(P)B$ by anticommutation. Moving $\Phi$ across the trace gives $\Re\operatorname{tr}PB\Phi(\widetilde P)=2\Re\operatorname{tr}BP\widetilde P-\Re\operatorname{tr}\Phi(P)B\widetilde P$. The last real trace equals the left side of this latter equality by conjugating with $J$ and taking the adjoint. The real traces of the two orderings of the three Hermitian factors $B,P,\widetilde P$ agree, proving (6).

Put $A=(I-P)BP$ and $Z=(I-P)(\Phi(\widetilde P)-\widetilde P)P$. By (6), $\Re\langle A,Z\rangle=-\operatorname{tr}ME$. By (3) the block in (5) is $2A+Z$. Dropping $\|Z\|_F^2$ gives
$$
L:=3u^2-\sum b_i^2=\|A\|_F^2\le 7\epsilon/4+\operatorname{tr}ME . \tag{7}
$$
In particular $\operatorname{tr}ME\le u(\delta+2q)$, and separating the contribution of $v$ in $R$ gives
$$
\operatorname{tr}ME\le b_1(\delta+q)+(u-b_1)t+u q. \tag{8}
$$

Suppose $F(P)>0$, since otherwise (1) already holds. Then
$$
(c+d)\delta/2+(c-d)\epsilon/2+|e|q<f.
$$
By (4), $\delta<0.419$, $\epsilon<0.855$, $q<0.246$, and the sum of their ratios to these three upper bounds is below one. Thus $0.889<u<1.2$ by $u^2=1+(\epsilon-\delta)/2$. Also (7) gives $L<1.50$ by taking the largest of $7(0.855)/4,1.2(0.419),2.4(0.246)$.

We claim
$$
1+b_1\le0.24\delta+0.86\epsilon+1.26q+1.51t . \tag{9}
$$
If $b_1\ge-0.2$, the three eigenvalues with sum $u^2$ and bounds $[-0.2,u]$ have squared sum at most $0.04+u^2+(u^2-u+0.2)^2$. Indeed the list $(-0.2,u^2-u+0.2,u)$ has the same sum and more extreme endpoints, so majorizes them. This would give $L>1.50$ throughout the stated interval, a contradiction.

Write $z=1+b_1<0.8$ and assume $z>0$. Since $b_3\le u$, we have $b_2^2+b_3^2\le u^2+(u^2-b_1-u)^2$ by convexity at fixed sum. Expanding gives
$$
L\ge A_0(\epsilon-\delta)+(4+2u(u-1)-2z)z,\qquad
A_0=\frac{2-u^2(u-1)}{2(u+1)} .
$$
Here $0.38<A_0<0.56$ and the coefficient of $z$ exceeds 2.18. If (9) failed, subtracting the upper bound from (7)–(8) would give a strictly positive difference: the coefficients of $\delta,\epsilon,q,t$ are bounded below respectively by
$$
2.18(0.24)+1-0.56-0.8,\quad
2.18(0.86)+0.38-1.75,\quad
2.18(1.26)+1-0.8-1.2,\quad
2.18(1.51)-1.2-1.
$$
All four are positive. This proves (9), including the immediate case $z\le0$.

## 6. Choosing the kernel test

Take $D=P-svv^\dagger$ with the value of $s$ from Section 3. It is positive on the kernel subspace. Put $p=vv^\dagger$. Both $T(p)$ and $U(p)$ equal $|u(p)|^2\le1$, and $Q(p)\ge0$. By (3) we have $P\Phi(P)P=4P-M-E$. Expanding the quadratic forms and subtracting the zero path value gives
$$
\begin{aligned}
F(D)\le{}&-(c+d)\delta/2-(c-d)\epsilon/2-|e|q\\
&+2s\left((c-d)(1+b_1)+c\langle v,Rv\rangle+(|e|-c)\langle v,Nv\rangle\right).
\end{aligned}
$$
Since $|e|>c$, bound the last expectation by $q$ and use $\langle v,Rv\rangle=\delta+q-t$. With $K=2s(c-d)>0$, this yields
$$
F(D)/K\le 1+b_1-
\frac{(c+d)/2-2sc}{K}\delta-
\frac1{4s}\epsilon-
\frac{|e|(1-2s)}K q-
\frac{c}{c-d}t.
$$
The four subtracted coefficients exceed $0.24,0.86,1.26,1.51$ by (4). Thus (9) proves (1) and completes the upper bound.

## 7. Reproduction and scope

Run [verify.py](verify.py) with Python 3.10 or later. It checks the exterior-power identity, all interval constants and, independently, the 560 three-vertex deletions by fraction-free elimination on the shifted adjacency matrices at both endpoints. Exactly the 96 path deletions have optimal values in the stated interval, and all paths are equivalent by cube symmetries. See [recorded output](check_output.txt). The analytic argument is needed for arbitrary complex competitors. The five-component identity and the exterior-power polynomial here are specific to this dimension.

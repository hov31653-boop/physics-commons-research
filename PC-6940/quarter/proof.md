# A sharp Schmidt-number cutoff at one quarter of the dimension

Eric·zhou (hustibpe) · PC-6940 · Partial solution for review

## Result

For the anticommuting Pauli witness of [Goel et al., Eqs. (5)–(7)](https://arxiv.org/html/2608.02439v1) let $d=2^n$, $m=2n+1$, $n\ge2$. Let $M(n,k)$ be the maximum at Schmidt number at most $k$, and $\mu(n,k)$ the maximum induced $k$-vertex adjacency radius in the binary $n$-cube. We prove
$$
M(n,k)\le m-6+8k/d\qquad(1\le k\le d). \tag{1}
$$
Equality in (1) occurs exactly at $k=d/4$ and $k=d/2$. In particular,
$$
M(n,2^{n-2})=2n-3=1+2\mu(n,2^{n-2})
$$
for every $n\ge2$. The half-dimension value was already obtained in the source paper. Bound (1) improves its fidelity bound $m-4+4k/d$ for $k<d/2$. The unrestricted conjecture remains open here.

For $n=2,3,4$, the quarter cutoff is already covered by the cases $k=1,2,4$. The improvement over Eq. (5) does not imply improvement over Eq. (6), $2k-1$, or [the earlier bound](../proof.md) $k+1$. These can be stronger for small $k$.

## 1. Reduction and grading

On a pure state with coefficient matrix $X$, the expectation is $w(X)=\operatorname{tr}(X^\dagger\Phi(X))$, where $\Phi(X)=\sum_{j=1}^m S_j X S_j$. The transpose on the second register gives this formula by vectorization. Require $\operatorname{rank}X\le k$ and $\|X\|_F=1$. Linearity gives the same supremum for mixtures. As in [the earlier singular-value reduction](../proof.md), write $X=\sum x_i u_i v_i^\dagger$ in singular value form. Cauchy–Schwarz on the arrays $\sqrt{x_i x_l}\langle u_i,S_j u_l\rangle$ and their counterparts with $v$ bounds $|w(X)|$ by the geometric mean of $w$ at the two positive matrices with eigenvalues $x_i$ and these respective eigenbases. It therefore suffices to optimize over positive semidefinite $D$.

For every even subset $A$ of the $m$ generators put $T_A=i^{|A|/2}\prod_{j\in A}S_j$ in increasing order. These are Hermitian unitaries. The signs under individual generator conjugations are negative precisely on $A$. There are $2^{m-1}=d^2$ distinct sign patterns, giving a trace-orthogonal basis. Let $D_j$ be the component in degree $2j$ and $p_j=\|D_j\|_F^2$. Then
$$
\sum_{j=0}^n p_j=1,\qquad p_0=(\operatorname{tr}D)^2/d,\qquad
w(D)=\sum_{j=0}^n(m-4j)p_j .
$$

## 2. An antiunitary and an exact deficit identity

Let $J$ be computational conjugation followed by the product of the $n$ strings containing a $Y$. The other strings are real. Each real generator anticommutes with all $n$ factors. Each imaginary generator anticommutes with the other $n-1$ factors and has one additional minus sign under conjugation. Thus $JS_jJ^{-1}=(-1)^n S_j$ for every generator. In an even product the generator signs cancel. The factor $i^j$ changes by $(-1)^j$, and the coefficients of a Hermitian matrix in the Hermitian basis are real. Consequently
$$
\widetilde D=JDJ^{-1}=\sum_j(-1)^j D_j,\qquad
\operatorname{tr}(D\widetilde D)=\sum_j(-1)^j p_j\ge0.
$$
The last inequality uses positivity of both matrices. In particular the total mass in odd $j$ is at most one half. No assumption on $J^2$ is necessary.

Subtracting the witness value gives the identity
$$
m-6+8k/d-w(D)
=\frac8d\left(k-(\operatorname{tr}D)^2\right)
+2\operatorname{tr}(D\widetilde D)
+4\sum_{j=3}^n \left(j-2+\mathbf1_{\{j\ {\rm odd}\}}\right)p_j . \tag{2}
$$
Indeed after expanding, the coefficients of $p_j$ on both sides apart from $8k/d$ are $4j-6$. The first term is nonnegative by Cauchy–Schwarz on the at most $k$ nonzero eigenvalues. This proves (1).

## 3. Equality and the cube

Suppose equality holds. A positive maximizer exists by compactness and the reduction above. Equation (2) forces $D=P/\sqrt{k}$ for a rank-$k$ projection $P$, $P\widetilde P=0$ and no component of degree $2j$ for $j\ge3$. Orthogonality follows from $\operatorname{tr}(P\widetilde P)=\|P\widetilde P\|_F^2$. Therefore $P-\widetilde P$ is entirely a bivector, i.e. a real linear combination of $iS_aS_b$, $a<b$. Its nonzero eigenvalues are $1,-1$ with multiplicity $k$ each.

Real skew normal form for the coefficient matrix, implemented by orthogonally changing the list of generators, writes this bivector as
$$
\sum_{j=1}^n c_j\,iS'_{2j-1}S'_{2j},\qquad c_j\ge0.
$$
The new generators still satisfy the same Clifford relations. The displayed pair operators are commuting Hermitian involutions. All $2^n$ joint signs occur once, because a generator from a given pair flips just that pair's sign and gives a bijection of the corresponding eigenspaces. Hence all sums $\sum\pm c_j$ lie in $\{-1,0,1\}$ and the all-plus sum equals one. Flipping a single sign shows $2c_j\in\{0,1,2\}$. There is either one coefficient one or two coefficients one half. Counting the positive sums yields $k=d/2$ or $k=d/4$.

Conversely, take the diagonal coefficient matrix with entries $1/\sqrt k$ on a coordinate subcube of codimension $r=1$ or $2$, zero elsewhere. On diagonal matrices the quadratic form is identity plus twice cube adjacency, since each flip occurs twice and the all-$Z$ term is identity. The resulting value $1+2(n-r)$ attains (1) for $k=d/2^r$. Every unit vector on any $k$ vertices is feasible as a diagonal matrix, so the same upper bound gives the claimed graph optimum. This also covers $n=2$, $r=2$.

## Verification note

The proof is analytic. [verify.py](verify.py) checks the conjugation signs on the computational basis, the grading identity and the two constructions for $2\le n\le10$ with integer arithmetic. It also enumerates all allowed single-flip coefficient lists up to permutation and checks the equality counts. [Recorded output](check_output.txt) is provided for comparison.

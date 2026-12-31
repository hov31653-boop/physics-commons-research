# An upper bound above half dimension and the sharp three-quarter threshold

Eric·zhou (hustibpe) · PC-6940 · Partial solution for review

## Theorem

Use the Pauli witness of [Goel et al., Eqs. (5)–(7)](https://arxiv.org/html/2608.02439v1) with $n\ge2$ qubits per register. Write $d=2^n$, $m=2n+1$, and let $M(n,k)$ denote its maximum for Schmidt number at most $k$. For $d/2\le k\le d$, put $\rho=(d-k)/d$. Then
$$
M(n,k)\le m-3-4\rho+\sqrt{9-8\rho+16\rho^2}. \tag{1}
$$
Equality holds precisely at $k=d/2,3d/4,d$. In particular, with $\mu(n,k)$ the greatest adjacency spectral radius of an induced $k$-vertex subgraph of the binary cube,
$$
M(n,3d/4)=1+2\mu(n,3d/4)=2n-3+2\sqrt2.
$$
In the open interval $0<\rho<1/2$ the radicand is below 9, so (1) strictly improves the source paper's fidelity bound $m-4\rho$. It does not replace sharper results for particular cutoffs, such as the [two-dimensional kernel](../kernel-two/README.md).

## 1. A bound at fixed spectrum

For completeness we recall the ingredients of [the quarter-dimension proof](../quarter/proof.md). With the transpose on the second register, vectorization gives $w(X)=\sum_l\operatorname{tr}(X^\dagger S_l X S_l)$ for a pure coefficient matrix $X$ of Frobenius norm one. In a singular value decomposition $X=\sum_i x_i u_i v_i^\dagger$, apply Cauchy–Schwarz to the arrays $\sqrt{x_i x_j}\langle u_i,S_l u_j\rangle$ and their counterparts with $v$. This bounds $|w(X)|$ by the geometric mean of the values for the two positive matrices with that spectrum and those bases. Rank is unchanged and linearity handles mixtures. Thus consider only $D\ge0$ with $\operatorname{tr}(D^2)=1$ and eigenvalues $x_1\ge\cdots\ge x_d\ge0$.

Products of $2j$ distinct generators in increasing order, multiplied by $i^j$, give Hermitian monomials. Individual generator conjugations negate a monomial precisely on its index set. The $d^2$ distinct sign patterns give a trace-orthogonal basis. Write $p_j$ for the squared Frobenius norm of the degree $2j$ component of $D$. Let $J$ be complex conjugation followed by the product of the $n$ imaginary generators. By anticommutation it sends every generator to $(-1)^n$ times itself. The phase of the Hermitian monomial thus supplies a sign $(-1)^j$. For $\widetilde D=JDJ^{-1}$,
$$
\sum p_j=1,\quad p_0=(\operatorname{tr}D)^2/d,\quad
P=\sum_{j\ \mathrm{odd}}p_j=\frac{1-\operatorname{tr}(D\widetilde D)}{2}.
$$
Consequently
$$
w(D)=\sum_j(m-4j)p_j\le m-8+8p_0+4P . \tag{2}
$$
This is exact on $j=0,1,2$ and strict on any higher component.

The spectra of $D$ and $\widetilde D$ agree. We have
$$
\operatorname{tr}(D\widetilde D)\ge\sum_{i=1}^d x_i x_{d+1-i}. \tag{3}
$$
Indeed expand $D=\sum_i(x_i-x_{i+1})H_i$ using the top $i$ eigenprojections and $x_{d+1}=0$. Each $\operatorname{tr}(H_i\widetilde H_j)$ is at least $\max(0,i+j-d)$ by the dimension of the intersection. Reversed diagonal order simultaneously realizes these lower bounds. Combining (2) and (3) gives the fixed-spectrum estimate
$$
w(D)\le m-8+\frac8d\left(\sum_i x_i\right)^2+
2\sum_{i=1}^{d/2}(x_i-x_{d+1-i})^2 . \tag{4}
$$

## 2. Optimization over the spectrum

Set $r=d-k$, $s=d-2r$. The last $r$ entries are zero. First assume $0<r<d/2$. Let $a$ be the Euclidean norm of the first $r$ entries. Write the remaining middle block of length $s$ as $(b/\sqrt{s})\mathbf 1+u$, with $\sum u_i=0$. Then $a^2+b^2+\|u\|^2=1$. The total sum is at most $\sqrt{r}\,a+\sqrt{s}\,b$. In (4) the first $r$ squared differences sum to $a^2$, and for the middle block they sum to at most $2\|u\|^2$ by $(u_i-u_j)^2\le2u_i^2+2u_j^2$ on each pair. Thus
$$
w(D)-(m-8)\le
\begin{pmatrix}a&b\end{pmatrix}
\begin{pmatrix}
2+8\rho &8\sqrt{\rho(1-2\rho)}\\
8\sqrt{\rho(1-2\rho)}&8(1-2\rho)
\end{pmatrix}
\binom{a}{b}
+4\|u\|^2.
$$
The larger eigenvalue is $\lambda=5-4\rho+\sqrt{9-8\rho+16\rho^2}$. It is at least 6 since the radicand exceeds $(1+4\rho)^2$ by $8(1-2\rho)$. This proves (1). At $r=0$ use $w\le m$ directly. At $r=d/2$ the right side of (4) is at most $m-8+4+2=m-2$. The full cube and a half cube attain these endpoints.

## 3. Necessity of the three-quarter fraction in the interior

Suppose equality holds at an interior cutoff. Then $u=0$, the first $r$ entries are equal, and $(a,b)$ is a positive top eigenvector since the off-diagonal entry is positive. Writing $x=a/\sqrt r$ and $y=b/\sqrt s$, its equations give $(\lambda-2)x=\lambda y$. Thus the three eigenvalues of $D$ are $x>y>0$ and zero with respective multiplicities $r,s,r$.

Write $H$ for the top projection and $K$ for the kernel projection. In (3) the term with $i=r$, $j=d-r$ has strictly positive coefficient $(x-y)y$ and lower bound zero. Equality therefore requires $H$ orthogonal to $I-\widetilde K$, so $H=\widetilde K$ by dimension. Interchanging the indices similarly gives $K=\widetilde H$. In particular
$$
D-\widetilde D=x(H-K).
$$
Equality in (2) permits only indices $0,1,2$. Thus $H-K$ is a bivector, a real linear combination of $iS_aS_b$ with $a<b$. Real skew normal form of its coefficient matrix writes it as $\sum c_j iS'_{2j-1}S'_{2j}$ in orthogonally rotated generators with $c_j\ge0$. All joint signs of these commuting involutions occur once. A generator in each pair flips that sign alone, and there are $d$ possible assignments in dimension $d$.

All signed sums of the $c_j$ belong to $\{-1,0,1\}$ and their maximum is one. Flipping each sign separately forces $c_j\in\{0,1/2,1\}$. A single coefficient one gives no zero eigenvalues and is excluded by $s>0$. Two halves give exactly $d/4$ positive eigenvalues. Hence $r=d/4$. Moreover $H$ and $K$ are the joint $++$ and $--$ projections of the two pairs, and $x=\sqrt2\,y$.

## 4. Attainment

Use the diagonal matrix supported on the three two-bit strings $00,01,10$ times the remaining cube. Give these three slices weights $\sqrt2,1,1$ respectively and normalize in Frobenius norm. On diagonals the witness acts as identity plus twice cube adjacency. The slice weights are an adjacency eigenvector of the three-vertex path with eigenvalue $\sqrt2$ and the remaining coordinates contribute $n-2$. This attains (1) at $r=d/4$. Conversely every induced-subgraph Rayleigh quotient is feasible in the diagonal problem, proving the graph equality too.

The same construction works in any rotated pair basis, since an orthogonal change leaves the sum of generator conjugations unchanged. This also proves sufficiency of the positive optimizer description in Section 3. For $n=2,3$ the threshold overlaps earlier results for $k=3,6$. The general conjecture remains open here.

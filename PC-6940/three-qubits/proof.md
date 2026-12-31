# A fixed-spectrum rearrangement for the three-qubit Pauli witness

Eric·zhou (hustibpe) · PC-6940 · Partial result for review

## Theorem

Let $S_1,\ldots,S_7$ be the three-qubit generators of [Goel et al., Eq. (7) and Table 1](https://arxiv.org/html/2608.02439v1), in any order. Use
$$
\Phi(D)=\sum_j S_j D S_j,\qquad w(D)=\operatorname{tr}(D^\dagger\Phi(D)).
$$
For fixed singular values $\lambda_1\ge\cdots\ge\lambda_8\ge0$ of the coefficient matrix of a bipartite vector, the largest possible $w$ is attained by a diagonal matrix with those entries in some order. More precisely, write $v_i=\lambda_i-\lambda_{9-i}$ for $1\le i\le4$ and put
$$
F(z)=2\sum_{i=1}^4 z_i^2-\min_{\epsilon_i=\pm1}\left(\sum_{i=1}^4\epsilon_i z_i\right)^2 .
$$
Then the maximum equals
$$
\left(\sum_i\lambda_i\right)^2-\sum_i\lambda_i^2+F(v). \tag{1}
$$

Consequently $M(3,k)=1+2\mu(3,k)$ for **every** $1\le k\le8$, including
$$
M(3,5)=1+\sqrt{10+2\sqrt{17}} .
$$
The singular values of a normalized coefficient matrix are the Schmidt coefficients. The stronger fixed-spectrum statement concerns pure states. Convexity then gives the bound for mixed states of Schmidt number at most $k$. This proof is specific to three qubits.

## 1. The real structure

For $D=\sum_i\lambda_i u_i v_i^\dagger$ use Cauchy–Schwarz on the two arrays $\sqrt{\lambda_i\lambda_l}\langle u_i,S_j u_l\rangle$ and their counterparts with $v$ as in [the earlier reduction](../proof.md). This bounds $w(D)$ by the geometric mean of $w$ on the positive matrices with eigenvalues $\lambda_i$ and eigenbases $u,v$. It suffices to prove the upper bound for positive $D$.

In the computational basis let $J$ be complex conjugation followed by the product of the three generators containing a $Y$, in a fixed order. This antiunitary satisfies $J^2=I$ and $JS_jJ^{-1}=-S_j$. Indeed the product squares to $-I$ and conjugation changes its sign. The product commutes with those three imaginary generators and anticommutes with the four real ones. Choose an orthonormal basis fixed by $J$, possible by taking the real form given by its fixed vectors. In this basis $S_j=iR_j$, with $R_j$ real skew orthogonal and $R_iR_j+R_jR_i=-2\delta_{ij}I$. Write $\bar D=JDJ^{-1}$ in this basis.

For Hermitian $D$,
$$
\Phi(D)=(\operatorname{tr}D)I+D-2\bar D-\sum_j\operatorname{tr}(S_jD)S_j. \tag{2}
$$
To verify it use the even Hermitian monomials $i^{r/2}S_{j_1}\cdots S_{j_r}$ for $r=0,2,4,6$. The $64$ monomials are pairwise trace orthogonal since they have distinct signs under conjugations by the generators. Their respective eigenvalues for $\Phi$ are $7,3,-1,-5$. The action of $J$ on them has sign $(-1)^{r/2}$. Degree six spans the seven generators because the product of all seven is scalar, or by the identical conjugation signs. Thus (2) has the correct eigenvalue in each case, including the factor eight from the unnormalized trace on a generator square.

Write $D=P+iQ$ for real symmetric $P$ and real skew $Q$. Choose orthonormal real vectors $a_1,b_1,\ldots,a_4,b_4$ in a skew normal form
$$
Q=\tfrac12\sum_{i=1}^4 z_i(a_i b_i^T-b_i a_i^T),\qquad z_1\ge\cdots\ge z_4\ge0 .
$$
Let $\beta(a,b)$ denote the real seven-vector with entries $a^T R_j b$, and write $c_i=\beta(a_i,b_i)$. Then $\operatorname{tr}(S_jD)=\sum_i z_i(c_i)_j$. Also $\|D-\bar D\|_F^2=2\sum z_i^2$. Taking the trace of $D$ times (2) gives
$$
w(D)=(\operatorname{tr}D)^2-\operatorname{tr}(D^2)+2\sum z_i^2-\left|\sum z_i c_i\right|^2 . \tag{3}
$$

## 2. The four plane vectors

We prove
$$
\left|\sum_i z_i c_i\right|^2\ge\min_{\epsilon_i=\pm1}\left(\sum_i\epsilon_i z_i\right)^2. \tag{4}
$$
For every unit vector $b$ the seven vectors $R_j b$ form an orthonormal basis of its real orthogonal complement by anticommutation and skew symmetry. Hence each $c_i$ has length one, and
$$
\beta(a,b)\cdot \beta(d,b)=(a\cdot d)|b|^2-(a\cdot b)(d\cdot b).
$$
In particular the four-linear form
$$
\Psi(a,b,d,e)=\beta(a,b)\cdot \beta(d,e)-(a\cdot d)(b\cdot e)+(a\cdot e)(b\cdot d)
$$
is alternating. It is skew in each pair and vanishes when the second and fourth arguments coincide, which gives the other coincidences as well.

Let $\omega_j$ be the two-form $\omega_j(a,b)=a^T R_j b$. On four distinct orthonormal basis vectors, expanding the wedge square and using alternation gives $\Psi=\sum_j\omega_j\wedge\omega_j/6$. Both sides are alternating, so this is an identity. In each case $\omega_j$ is the two-form of an orthogonal complex structure. In its associated orientation it is the sum of four oriented orthogonal plane area forms. Its square is self-dual since the six pairwise products of those forms are exchanged with their complements by the Hodge star. All seven orientations agree because the unit combinations of the $R_j$ are orthogonal complex structures parametrized continuously by the connected sphere $S^6$. Equivalently, the fourth powers of their two-forms never vanish and have constant orientation.

It follows that in the ordered basis $a_1,b_1,\ldots,a_4,b_4$ there is a single sign $\eta$ with
$$
c_1\cdot c_2=\eta\, c_3\cdot c_4,\quad
c_1\cdot c_3=\eta\, c_2\cdot c_4,\quad
c_1\cdot c_4=\eta\, c_2\cdot c_3 .
$$
Indeed the distinct-plane entries are values of $\Psi$, equal up to the orientation sign on complementary pairs. Exchanging two whole planes preserves orientation. After replacing $c_4$ by $\eta c_4$ their Gram matrix takes the form
$$
\begin{pmatrix}
1&a&b&c\\a&1&c&b\\b&c&1&a\\c&b&a&1
\end{pmatrix}.
$$
Its four orthogonal eigenvectors are the sign vectors with first entry $1$ and product of entries $1$. Since the matrix is positive semidefinite of trace four, it is a convex combination of their outer products, with weights the eigenvalues divided by four. Undoing the possible sign change preserves the description as a convex combination of sign outer products. This proves (4).

## 3. From skew singular values to eigenvalue gaps

The four largest eigenvalues of $D-\bar D=2iQ$ are $z_1,\ldots,z_4$. For any rank-$j$ projection its trace against $D$ is at most the sum of the largest $j$ eigenvalues and its trace against $\bar D$ is at least the sum of the smallest $j$. This follows by taking diagonal entries of the projection in each eigenbasis. Taking the top spectral subspace of the difference gives
$$
\sum_{i=1}^j z_i\le\sum_{i=1}^j v_i\qquad (1\le j\le4).
$$

Here is the monotonicity needed for this weak majorization. On the decreasing nonnegative cone, choose signs minimizing the absolute signed sum at a point $y$. Reverse all signs if needed so $L=\sum_i\epsilon_i y_i\ge0$. Assign minus signs at zero coordinates and move plus signs to the end within each tie among positive coordinates. The active quadratic $2\sum y_i^2-L^2$ has gradient $g_i=4y_i-2\epsilon_i L$. It is nonnegative because a positive coordinate with plus sign must satisfy $y_i\ge L$ by flipping that one sign. It is decreasing in the weak sense. The only case to check for $i<j$ is $\epsilon_i=1,\epsilon_j=-1$. Then $y_i>y_j$ by the tie convention, and flipping both signs gives $|L-2(y_i-y_j)|\ge L$, so $y_i-y_j\ge L$.

Along the segment from $z$ to $v$ the directional derivative of this active quadratic is
$$
g\cdot(v-z)=\sum_{j=1}^4(g_j-g_{j+1})\sum_{i\le j}(v_i-z_i)\ge0,\qquad g_5=0 .
$$
The function $F$ on the segment is the maximum of finitely many quadratics, so it is continuous and piecewise quadratic. Away from the finitely many crossings of distinct restrictions, any active quadratic gives its derivative. Thus $F(z)\le F(v)$. Combining with (3) and (4) proves the upper bound in (1).

## 4. Attainment and the five-vertex value

In the computational basis, place $\lambda_i,\lambda_{9-i}$ on the two endpoints of antipodal pair $i$ of the three-cube. Choose which endpoint is even so that the even sum minus the odd sum realizes a minimizing sign pattern for $F(v)$. The graph is the complete bipartite graph between the four even and four odd vertices with the antipodal matching removed. If $p,q$ are the sums on the two sides, the diagonal value is therefore
$$
\sum_i\lambda_i^2+4pq-4\sum_{i=1}^4\lambda_i\lambda_{9-i}.
$$
Using $4pq=(p+q)^2-(p-q)^2$ gives (1). Maximizing over nonnegative unit diagonal entries with at most $k$ nonzeros gives $1+2\mu(3,k)$ by the graph Rayleigh quotient. Padding a smaller support by zeros and taking absolute values preserves feasibility and cannot decrease that quotient.

For five vertices the smaller parity class has size one or two. With one, the squared adjacency radius is three. With two, their two neighbor rows on the three opposite vertices have squared lengths and inner product either $(2,2,1)$ or $(2,3,2)$ up to order, according to which matching edges are absent. The larger of the two Gram eigenvalue maxima is $(5+\sqrt{17})/2$, attained by a square with a leaf. This gives the stated $M(3,5)$ and matches the numerical entry in Table 1 of the source paper.

[verify.py](verify.py) checks the antiunitary and the complex-linear form of (2) on matrix units, using $JD^\dagger J^{-1}$ to extend $\bar D$ from Hermitian inputs. It enumerates all five-vertex supports and checks five example spectra over all permutations. The analytic steps above, including the Hodge-star and majorization arguments, are independent of these consistency checks.

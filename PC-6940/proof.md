# Anticommuting Pauli witnesses at fixed Schmidt number

Eric·zhou (hustibpe) · PC-6940 · Partial result for review

## 1. Statement

Write $d=2^n$, $m=2n+1$, $n\ge2$. The generators $S_j$ are the all-$Z$ string and, for each bit, $X$ or $Y$ there with $Z$ on all less significant bits and identity elsewhere. They are Hermitian and satisfy $\{S_i,S_j\}=2\delta_{ij}I$. Let $M(n,k)$ be the maximum expectation of $\sum_j S_j\otimes S_j^T$ at Schmidt number at most $k$. The conjecture of [Goel et al., Eq. (7)](https://arxiv.org/abs/2608.02439) is $M(n,k)=1+2\mu(n,k)$, where $\mu$ is the largest spectral radius of an induced $k$-vertex cube subgraph.

**Theorem.** For every $n\ge2$,

$$
M(n,3)=1+2\sqrt2,\qquad M(n,4)=5.
$$

Both agree with the conjecture. More generally $M(n,k)\le k+1$ for $1\le k\le d$. For any fixed $k\ge2$, put $N=\lfloor k^2/2\rfloor$. Then

$$
M(n,k)=M(N,k)\quad(n\ge N).
$$

Consequently, for each fixed $k$ only finitely many register sizes need to be considered. The results below do not decide the conjecture for arbitrary $k$.

## 2. Matrix form and a Gaussian bound

By linearity it suffices to consider pure states. Identify the coefficient array of a vector in the computational product basis with a matrix $D$. Its Schmidt rank is $\operatorname{rank}D$, its squared norm is $\|D\|_F^2$, and the unnormalized expectation is

$$
w_n(D)=\sum_j\operatorname{tr}(D^\dagger S_j D S_j).
$$

For $D=\sum_a x_a u_a v_a^\dagger$ in singular value form, this is the scalar product of two arrays with entries $\sqrt{x_ax_b}\langle u_a,S_j u_b\rangle$ and their counterparts for $v$. Their squared norms are $w_n(\sum x_a u_a u_a^\dagger)$ and $w_n(\sum x_a v_a v_a^\dagger)$. Both positive semidefinite matrices have the original rank and Frobenius norm. Thus Cauchy–Schwarz gives the same maximum on positive semidefinite matrices and also bounds $|w_n(D)|$ by that maximum times $\|D\|_F^2$. We will need the absolute value for off-diagonal blocks.

For a vector $v$ define $u(v)=(\langle v,S_jv\rangle)_j$ and let $S(r)=\sum_j r_j S_j$ for real $r$. Since $S(r)^2=|r|^2 I$, taking the supremum over real unit $r$ gives $|u(v)|\le\|v\|^2$. For $D\ge0$ take $v=D^{1/2}g$ with independent standard circular complex Gaussian entries of $g$, each of variance one. Expanding the two pairings in $\mathbb E[\bar g_a g_b\bar g_c g_e]=\delta_{ab}\delta_{ce}+\delta_{ae}\delta_{bc}$, the expectation of $|u(v)|^2\le\|v\|^4$ gives

$$
w_n(D)+\sum_j(\operatorname{tr}DS_j)^2
\le (\operatorname{tr}D)^2+\operatorname{tr}D^2. \tag{1}
$$

Cauchy–Schwarz on the nonzero eigenvalues gives $M(n,k)\le k+1$. This already gives the claimed upper bound at four.

## 3. Reduction to a bounded number of qubits

Suppose $n>N$. Factor $D=AA^\dagger$ with $A$ of size $d\times k$, padding with zero columns if necessary. The real-linear map $r\mapsto A^\dagger S(r)A$ takes values in a real space of dimension $k^2$. Choose an orthonormal basis of directions whose last $m-(2N+1)$ members lie in its kernel. This is possible since $2N+1\ge k^2$. The resulting generators still anticommute and the orthogonal change leaves the sum defining $w_n$ unchanged. Each discarded direction contributes $\operatorname{tr}[(A^\dagger S(r)A)^2]=0$.

Here are details on the retained $2N+1$ generators. Denote the standard $N$-qubit list by $\Gamma_i$, with all-$Z$ last. The complex algebra on the first $2N$ formal generators with the given relations has dimension at most $4^N$ by ordered square-free monomials. The standard matrices generate all of $M_{2^N}(\mathbb C)$ since each pair gives the individual $Z$ up to a scalar, after which one can remove the tails. Thus this algebra is the full matrix algebra. Every unital star representation is a direct sum of standard copies. Indeed, transport an orthonormal basis of the range of the first diagonal matrix unit by the matrix units $E_{a1}$. In these coordinates the first $2N$ generators are $\Gamma_i\otimes I$. Multiplying the last by $\Gamma_{2N+1}\otimes I$ gives a matrix commuting with all of these, hence $I\otimes H$. The last generator therefore equals $\Gamma_{2N+1}\otimes H$ with $H$ a Hermitian involution. Diagonalize $H$. On negative blocks conjugate by $\Gamma_{2N+1}$, which reverses all the first $2N$ signs. This gives simultaneous blocks $\epsilon_a\Gamma_i$, with the same sign $\epsilon_a$ for all generators in a block.

Transform $A$ into this basis and stack its row blocks $A_a$. With $D_{ab}=A_a A_b^\dagger$ of rank at most $k$, the absolute bound in Section 2 now yields

$$
w_n(D)=\sum_{a,b}\epsilon_a\epsilon_b w_N(D_{ab})
\le M(N,k)\sum_{a,b}\|D_{ab}\|_F^2
=M(N,k)\|D\|_F^2.
$$

Conversely append a most significant zero bit on each register. Compression preserves each old generator, including all-$Z$, and the new flip generators compress to zero. Hence $M$ is nondecreasing in $n$, proving equality above the cutoff.

The graph side stabilizes for $n\ge k-1$. A component attaining the radius uses at most $k-1$ changing coordinates along a spanning tree. Drop the constant coordinates, embed in the smaller cube and pad to $k$ vertices. Padding cannot decrease the radius, and embedding in the opposite direction gives the reverse inequality. For $k=3$ the analytic task is now reduced to $n=2,3,4$ (in fact $n=4$ suffices by monotonicity).

## 4. An unweighted three-vector bound

In this section $n=2,3,4$. Let $v_1,v_2,v_3$ be orthonormal, $P$ their range projection, and write

$$
u_i=u(v_i),\quad q_i=|u_i|^2,\quad
h_i=\sqrt{1-q_i},\quad b_{ij}=\sum_l|\langle v_i,S_l v_j\rangle|^2.
$$

Put $T=w_n(P)=\sum_i q_i+2\sum_{i<j}b_{ij}$ and $U=|\sum_i u_i|^2$. Equation (1) gives $T+U\le12$.

On the alternating third tensor power consider the restriction of

$$
G=\sum_{1\le a<b\le3}\sum_l S_l^{(a)}S_l^{(b)},
$$

where superscripts label tensor slots. This sum commutes with slot permutations. The finite identity we use is

$$
G^2-4G-45I=0\quad\text{on }\bigwedge^3\mathbb C^{2^n},\quad n=2,3,4. \tag{2}
$$

**Finite verification of (2).** The attached [integer certificate](verify.py) checks every column. For clarity the complete enumeration rule follows. Index the orthonormal wedge basis by increasing triples of integers from $0$ to $2^n-1$. For each pair of labels $p,q$ in a triple set $f=p\mathbin{\mathrm{xor}}q$. Add $(-1)^{\mathrm{popcount}(f)}$ to the diagonal for all-$Z$. For every set bit $l$ of $f$ (numbered from zero), flip that bit on both labels and add

$$
2(-1)^{\mathrm{popcount}(f\bmod 2^l)}
$$

times the sorting sign to the resulting sorted triple, discarding repetitions. Indeed $X$ and $Y$ terms cancel for equal bits and add for different bits. The lower $Z$ tails give the displayed sign. Since the sum commutes with antisymmetrization, applying it to an ordinary input triple and then alternating gives exactly this rule. Independently the script expands all six signed permutations with the individual Pauli phases and retains increasing outputs. The common normalization cancels. For each of the $4,56,560$ respective columns $t$, both rules agree and the sparse sum $\sum_s G_{st}G_{\cdot s}-4G_{\cdot t}-45e_t$ vanishes entrywise. All arithmetic here is integral.

The Hermitian operator $G$ thus has spectrum contained in $\{-5,9\}$. On the unit vector $v_1\wedge v_2\wedge v_3$ its expectation is

$$
\sum_{i<j}(u_i\cdot u_j-b_{ij})=(U-T)/2.
$$

Indeed for each slot pair the expansion gives each unordered vector pair with weight $1/3$, with its direct product of means minus the exchanged matrix elements. The three slot pairs cancel that factor. This gives $T-U\le10$. Adding to the Gaussian bound proves

$$
T\le11,\qquad 2\sum_{i<j} b_{ij}\le8+\sum_i h_i^2. \tag{3}
$$

## 5. A pair bound retaining the defect of each vector

For any $n$ we have

$$
b_{ij}\le 2-\tfrac12(h_i-h_j)^2. \tag{4}
$$

To see this, take the vector of complex transitions $\langle v_i,S_l v_j\rangle$. After a common phase change its real part has squared length at least $b_{ij}/2$ (one can interchange real and imaginary parts). Choose a real unit $r$ along this part, arbitrary if all transitions vanish. Then $|\langle v_i,S(r)v_j\rangle|^2\ge b_{ij}/2$. Also $S(r)S(s)S(r)=S(2(r\cdot s)r-s)$, so $|u(S(r)v_j)|=|u_j|$.

For a unit vector $v$ put $\theta(v)=\arccos |u(v)|\in[0,\pi/2]$. In the ray angle metric $\delta(v,w)=\arccos|\langle v,w\rangle|$, the distance from $v$ to the union of positive eigenspaces of all unit-direction $S(s)$ is $\theta(v)/2$. In fact the largest squared projection is $(1+|u(v)|)/2$. The triangle inequality for $\delta$ follows by choosing phases to align both overlaps with an intermediate unit vector and using the ordinary real spherical angle inequality. Distance to a set is therefore 1-Lipschitz. With $w=S(r)v_j$ this yields

$$
|h_i-h_j|=|\sin\theta(v_i)-\sin\theta(w)|
\le2\sin\big(|\theta(v_i)-\theta(w)|/2\big)
\le2\sqrt{1-|\langle v_i,w\rangle|^2}.
$$

Squaring proves (4).

## 6. Passing to arbitrary Schmidt coefficients

Let $D\ge0$ have eigenvalues $x\ge y\ge z\ge0$ on the three vectors, with zero elsewhere. Subtracting $\|D\|_F^2$ leaves

$$
-x^2h_1^2-y^2h_2^2-z^2h_3^2+2xyb_{12}+2xzb_{13}+2yzb_{23}.
$$

Extract $2yz\sum_{i<j} b_{ij}$ and apply (3). On the remaining terms use $b_{12}\le2$ and (4) for $b_{13}$. The resulting upper bound is

$$
4x(y+z)-(x^2-yz)h_1^2-y(y-z)h_2^2
+z(y-z)h_3^2-z(x-y)(h_1-h_3)^2. \tag{5}
$$

If $y=0$ this suffices. Otherwise rescale to $y=1$ and drop the nonpositive $h_2$ term. Put $A=x^2-z$, $B=z(x-1)$. Completing the square gives $Ah_1^2+B(h_1-h_3)^2\ge ABh_3^2/(A+B)$ with quotient zero if both vanish. Since $0\le z\le1$, the identity $A-2B=(x-z)^2+z(1-z)$ gives $A\ge2B$. When $z\le21/25$ we have

$$
A=(x-1)^2+2(x-1)+1-z
\ge2(1+\sqrt{1-z})(x-1)\ge(10/3)B.
$$

Thus the quotient is at least $cB$ with $c=10/13$ for $z\le21/25$ and $c=2/3$ otherwise. By $0\le h_3^2\le1$, (5) is at most

$$
4x(1+z)+\max\{0,z(1-z)-cz(x-1)\}.
$$

The first term alone is at most $2\sqrt2(x^2+1+z^2)$ by $1+z\le\sqrt{2(1+z^2)}$ and $2x\sqrt{1+z^2}\le x^2+1+z^2$. To bound the branch with the correction, use $r=141421/50000<2\sqrt2$. Subtract the corrected expression from $r(x^2+1+z^2)$ and multiply by $4r$. The result is

$$
(2rx-4-(4-c)z)^2+p(z),\qquad p(z)=az^2+bz+d_0,
$$

$$
a=4r(r+1)-(4-c)^2,\quad b=-4r(1+c)-8(4-c),\quad d_0=4r^2-16.
$$

Here $a>0$ in both cases. For $c=10/13$, $4ad_0-b^2>0$. For $c=2/3$, both $p(21/25)$ and $p'(21/25)$ are positive. These rational signs are checked in [verify.py](verify.py) with values in [check_output.txt](check_output.txt). This proves the rank-three upper bound for the required finite sizes. Section 3 extends it to every $n$.

## 7. Attainment

For diagonal $D$ with real diagonal $f$, all-$Z$ contributes $\|f\|^2$ and each flip contributes the corresponding bit permutation quadratic form twice. Hence $w_n(D)=f^T(I+2A_{\rm cube})f$. Use weights $(1,\sqrt2,1)/2$ on the path $(1,0,2)$ in integer bit labels, or uniform weights $1/2$ on the square $\{0,1,2,3\}$. The adjacency eigenvalues are $\sqrt2$ and $2$. A cube is bipartite, so three vertices have at most two edges and four vertices at most four. For bipartite graphs the spectral radius is the largest singular value of the biadjacency matrix, bounded by its Frobenius norm, the square root of the edge count. Thus both constructions attain the conjectured graph values and the analytic upper bounds. $\square$

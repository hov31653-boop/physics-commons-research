# PC-11810 · A forced coordinate basis in nonsquarefree dimensions

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11810) · [Earlier squarefree result #10738](https://github.com/OpenRSI-Foundation/physics-commons/issues/10738) · [Its proof](https://github.com/QingyunQian/OpenProblemHunter/blob/7a97b4e7bc064923d0795cdaa51bc3767c521c0f/problems/PC-011810/proof.md)

**Partial result.** Let $d=p^2q$ for distinct primes p and q. In the following cases any complete monomial system as in the question must contain its reference coordinate basis among the joint eigenbases.

* $p>2^{q-1}$.
* $q=2$ or $q=3$, with any other prime p.
* $q=5$ with $p\ge13$, or $q=7$ with $p\ge29$.

In particular this covers 12, 18, 50 and 75. The other d bases must be abelian character tables up to independent row phases and row permutations, column phases and column order. The groups can differ and need not be cyclic. I do not decide existence among these remaining configurations. The proof uses neither a common group law for the unitary error basis nor a finite phase alphabet.

## 1. Orbit budgets

I use the [orbit argument of #10738](https://github.com/OpenRSI-Foundation/physics-commons/issues/10738), recalled here for clarity. In each class i the d commuting monomials including identity span a full diagonal algebra in their eigenbasis, by simultaneous diagonalization and independence. In the reference coordinates take the partition into orbits of the permutation parts. Its $h_i$ block projectors belong to the algebra because they commute with it. The reference-diagonal part of the algebra consists exactly of functions constant on each block.

On a block A the restricted permutation group is abelian and transitive. Its faithful image is regular, since fixing one point forces fixing every point. A class monomial thus has either zero diagonal on A or scalar restriction there, the latter by commutation and transitivity. For the block projector, Parseval in the d orthogonal monomials gives
$$
d|A|=|A|^2\,\#\{\text{class monomials acting diagonally on A}\}.
$$
Thus $w(A)=d/|A|$ is integral. For A and B from different classes, orthogonality of their centered projectors gives
$$
|A\cap B|=d/(w(A)w(B)).
$$
The traceless class spans decompose all traceless matrices orthogonally. Taking the reference diagonal preserves each span by the scalar restriction observation. Therefore the centered block spans decompose the traceless reference diagonal, and
$$
\sum_i(h_i-1)=d-1.
$$
Write $m_i$ for the lcm of block weights in i. Then $m_i\mid d$, $m_i m_j\mid d$ for distinct classes, and $h_i\le m_i$ by summing the reciprocal weights. Call a partition active when $m_i>1$.

Within each block of size r the eigenvectors supported there form a row-phased character table of a regular abelian group of order r. Indeed the block projectors split the eigenbasis, and transitivity makes each supported eigenvector flat there. Divide the entries of each such vector by those of a fixed one. The ratios are eigenfunctions of all translations, hence characters up to constants. Orthogonality gives the full table.

## 2. Reduction to many partitions of weight p

If just one partition is active it has d blocks and the result follows. Otherwise no $m_i$ equals d. If some $m_i=p^2$, all other active indices must equal q and at most one can do so. Their total budget is at most $p^2+q-2<d-1$. Thus the only possible active indices are $p,q,pq$, with at most one divisible by q. Call that one exceptional, if it occurs.

Every ordinary active partition has index p and p equal blocks of size pq. Two blocks from different ordinary partitions intersect in exactly q coordinates. The following step shows why several such partitions cannot jointly supply the required budget.

## 3. What unbiasedness forces on a block intersection

Fix a block A of one ordinary partition. Label it by the regular group of order pq from §1, isomorphic to $C_p\times C_q$. If B belongs to another ordinary partition, fix one eigenvector supported on B. Restrict it to A and undo the common row phases of A. This gives a nonzero complex function f with support $S=A\cap B$ of size q. Its Fourier transform has constant modulus by unbiasedness to all eigenvectors supported on A. Fourier inversion of the squared modulus gives
$$
\sum_x f(x+u)\overline{f(x)}=0\qquad (u\ne0).
$$

Let T be the projection of S to $C_p$. Suppose some nonzero difference in T occurs for exactly one ordered pair of elements $a,b\in T$. Applying the last equation with $u=(a-b,v)$ for every $v\in C_q$ shows that the two nonempty fiber functions $f_a,f_b$ have identically zero cross-correlation on $C_q$. Their Fourier supports are disjoint. But [Tao's prime cyclic uncertainty principle, Theorem 1.1](https://arxiv.org/pdf/math/0308286) gives a sum of Fourier support sizes at least
$$
2(q+1)-|\operatorname{supp}f_a|-|\operatorname{supp}f_b|\ \ge\ q+2.
$$
This is impossible. Thus T cannot have a uniquely represented nonzero difference.

### A sufficient size bound

Any subset of $C_p$ with $2\le k\le q$ elements has such a difference if $p>2^{q-1}$. To see this, list its distinct elements $t_i$ and record every equality $t_i-t_j=t_a-t_b$ as an integer matrix row $e_i-e_j-e_a+e_b$. Every minor of order r has modulus at most $2^r$. Expand multilinearly in the rows into differences of two incidence rows. Each resulting minor is zero or has modulus one, by expansion along rows with at most one nonzero or, if all retain both entries, the zero row sums. This also applies after appending a single incidence row.

All rows annihilate the constant vector. Under the size bound the matrix and any such augmentation therefore have the same ranks over the reals as modulo p. For $i\ne j$, appending $e_i-e_j$ increases rank modulo p, witnessed by the vector of distinct $t_i$. It increases real rank too. Thus the real nullspace is contained in none of the finitely many coordinate-equality hyperplanes. Choose a real null vector with distinct coordinates. Its largest minus smallest entry has a unique representation. All original difference equalities are retained, so the corresponding difference was unique modulo p as well.

### Small exceptions

For $q=2$ the size bound suffices. For $q=3$ it leaves $p=2$. On $C_6$ a three-element support without a uniquely represented nonzero difference must be a coset of the order-three subgroup, by testing the ten triples containing zero after translation. A unique difference on the full support is impossible by the same autocorrelation equation, since its sum would have just one nonzero term.

For $q=5$ the extra prime tested is 13. For $q=7$ the extra primes are 29, 31, 37, 41, 43, 47, 53, 59 and 61. For each the [integer checker](check.py) verifies the unique-difference property on every projected subset of size 2 through q, after affine normalization of any two distinct points to 0 and 1. Bit masks track residues occurring at least once and at least twice among the differences. Zero always occurs at least twice.

## 4. Contradiction and remaining search space

In every stated case S is a coset of the order-q subgroup of the regular group on A. Except in the direct $C_6$ check, this follows because T must have size one and $|S|=q$. The subgroup is **the same for every B** since the group on A is fixed and has a unique subgroup of that order.

Split each of the p blocks A of the chosen partition into its p cosets. All ordinary active partitions are constant on this common refinement of $p^2$ cells, including the chosen partition. Thus their mutually orthogonal centered spans contribute at most $p^2-1$ dimensions. The exceptional partition contributes at most $pq-1$. Even together these fall short, since
$$
d-1-(p^2-1)-(pq-1)=(p-1)(pq-p-1)>0
$$
for all distinct primes p and q. Hence only a singleton-block partition can supply the required dimension, and all other partitions must be transitive. Section 1 then gives the claimed character-table description.

## Reproduction

Run `python -I check.py` with Python 3.10+ and assertions enabled. The large-prime proof and all structural steps are analytic. [Output](check_output.txt) · [Log](log.md).

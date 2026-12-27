# PC-90148 · One-sided symmetries of an isoentangled complete two-qutrit MUB

[Problem #1804](https://github.com/OpenRSI-Foundation/physics-commons/issues/1804) · [Prior obstruction #2191](https://github.com/OpenRSI-Foundation/physics-commons/issues/2191) · [Product Weyl–Heisenberg construction](https://arxiv.org/abs/2603.15550)

**Partial result.** Suppose a family as in the question exists. Write $K_A$ for the projective unitaries U on A such that $U\otimes I$ permutes its 90 rays. Then
$$
K_A\ \cong\ 1,\ C_2,\ C_3\quad\text{or}\quad S_3.
$$
The same holds on B. With full Schmidt rank only $1,C_3$ survive. Moreover, if either one-sided group is nontrivial, the group of **all** product unitary symmetries fails to be transitive even on the ten bases. It preserves one distinguished basis or a partition into four and six bases.

This addresses individual local factors without assuming transitivity or irreducibility. In particular even one side's full projective qutrit Weyl group of order nine is impossible. The earlier #2191 rules out transitivity on 90 rays and uses an irreducibility hypothesis in its order-five theorem. Neither result settles existence with arbitrary global rotations. The list above is necessary only. We do not assert realizability of any case.

## Moments and fixed bases

Orthogonality identifies each of the ten bases from the rays, so every symmetry permutes the bases. The projective action is faithful. A unitary fixing every ray is diagonal in one basis, and a vector unbiased to that basis has no zero entry, forcing equal diagonal entries. Thus the group is finite.

Let $P_v$ denote a ray projector and F the swap of two nine-dimensional copies. The operator $M=\sum_v P_v^{\otimes2}$ on the symmetric square has trace 90 and trace of its square $90+10\cdot9\cdot81/81=180$. The symmetric square has dimension 45, so equality in the trace bound gives $M=I+F$. Contracting with the swap on A gives total reduced purity $27+27=54$. Hence every ray has purity $3/5$, excluding both products and maximal entanglement.

Let b be the number of bases fixed setwise by U and r the number of rays fixed individually. On moved bases the squared diagonal overlaps are all $1/9$. On fixed bases the only contribution comes from fixed rays. Contracting M with $(U\otimes I)\otimes(U^\dagger\otimes I)$ gives
$$
10-b+r=9+9|\operatorname{tr}U|^2. \tag{1}
$$

**Simple spectrum.** A fixed ray would be supported on a single local eigenline, impossible. Thus $r=0$ and $|\operatorname{tr}U|^2=(1-b)/9$. This squared trace is an algebraic integer since eigenvalue ratios have finite order. The only nonnegative integral option is zero, with $b=1$. Three unit phases summing to zero form an equilateral triple, giving projective order three.

**Repeated spectrum.** For a nonscalar choose eigenvalues $1,1,z$. If $z\ne-1$, the segment joining 1 and z avoids zero. The unitary cannot move a ray inside a fixed basis. If it fixes all bases it is scalar. On a moved basis each diagonal has modulus $1/3$, so $3|2+z|\le3$, forcing $z=-1$ after all.

Such a reflection has no fixed ray in its negative subspace because that subspace has one-dimensional local support. On each fixed basis the representing matrix is monomial and has trace 3. Each fixed ray contributes one and every other ray contributes zero. Hence $r=3b$ and (1) gives $b=4$, $r=12$. A fixed ray has local rank at most two, forcing the common spectrum to be
$$
\left((1+1/\sqrt5)/2,\ (1-1/\sqrt5)/2,\ 0\right).
$$

## Why no subgroup of order four or nine survives

All nonidentity elements have order two or three. A subgroup of order four must be a Klein four-group. It cannot preserve a basis collectively, since its action on nine rays would fix at least one ray collectively. Two distinct reflections fixing this ray would have the same positive local plane, namely the support of its rank-two reduction. This determines the reflection. Thus any basis can be fixed by at most one of the three involutions, contradicting $3\cdot4>10$.

A subgroup of order nine fixes a common basis because its orbit sizes on ten bases are powers of three. Every nonidentity element has simple spectrum, so it acts freely on the rays of that common basis. The nine images of a ray form an orthonormal basis. Meanwhile nine unitary representatives form an orthogonal operator basis on A, since every nonidentity quotient has trace zero. The reduction $\rho$ of the chosen ray satisfies $\operatorname{tr}(\rho U)=0$ for every nonidentity representative by orthogonality of its images. Thus $\rho=I/3$, impossible.

By Cauchy's and Sylow's theorems the group order divides six. Order six must be noncyclic, giving $S_3$. This proves the list. Conjugation by any product symmetry preserves $K_A$. If it contains a subgroup of order three, that subgroup is unique and its unique fixed basis is invariant. In the remaining nontrivial case the sole reflection's four fixed bases are invariant as a set. This proves the assertion about basis transitivity.

## Additional tests for the surviving cases

**Order three.** In the distinguished basis the nine rays split into three triples. Choose one representative of each and use the local eigenbasis of U in cyclic eigenvalue order. Each representative has the form
$$
\psi_j=3^{-1/2}\sum_{a=0}^2 |a\rangle |u_{aj}\rangle .
$$
Indeed the three shifts are orthogonal, forcing uniform squared norms by Fourier inversion. The same inversion between triples shows that for each a the three vectors $u_{aj}$ form an orthonormal basis on B. Purity imposes $\sum_{a<b}|\langle u_{aj},u_{bj}\rangle|^2=6/5$ for each j.

**Order two.** Let Q project onto the three-dimensional negative subspace of the reflection T on the full system. Every moved basis has all nine diagonal entries of T equal to $1/3$ by trace saturation. Thus its nine projections by $Q=(I-T)/2$ have squared norm $1/3$. The off-diagonal entries of Q have modulus $1/6$ since the basis and its image are unbiased. The normalized projections therefore form a qutrit symmetric informationally complete frame, with squared overlaps $1/4$ and frame operator $3I$. The two bases in a swapped pair project to the same rays. This gives three such frames, possibly coincident.

**Order six.** Choose the order-three generator g and reflection t on A. In the eigenbasis of g, t fixes one eigenline and exchanges the other two, since it conjugates g to its inverse projectively. Scale g to be one on the fixed line. Take t positive there, as forced by its trace one and the exchanged pair. Rephase the other eigenvectors to make t an ordinary exchange. The three reflections sum to three times the projection onto the fixed line. Denote its extension to both systems by J after dividing the sum by three.

On the distinguished basis $\langle J\rangle=1/3$ throughout. Each reflection fixes three further bases, and these nine incidences are distinct because two reflections generate g. In each such basis two reflections have constant diagonal $1/3$ and the third has three ones and six zeros. Consequently the full distribution of $\langle J\rangle$ is
$$
9\times(1/3),\quad27\times(5/9),\quad54\times(2/9).
$$
In the distinguished basis t preserves each cyclic triple because it acts trivially on the fixed eigenline and the three projected directions on B are orthogonal. Pick the t-fixed ray in each triple. The two exchanged components coincide, so the representatives have the form
$$
\sqrt{1/3}\,|0\rangle u_j+\sqrt{2/3}\,|+\rangle v_j,
\qquad |+\rangle=(|1\rangle+|2\rangle)/\sqrt2.
$$
Both lists on B are orthonormal bases. The product of the two nonzero Schmidt eigenvalues is $1/5$, so $(2/9)(1-|\langle u_j,v_j\rangle|^2)=1/5$. All three paired squared overlaps must be $1/10$.

## Checks

Run `python -I check.py` with Python 3.10+. It checks the arithmetic, group orbit counts and projection constants. The proof above supplies the structural argument. No example of an isoentangled complete family is claimed. [Output](check_output.txt) · [Log](log.md).

# PC-15825 · Five qutrit probes strictly improve on every tight frame

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15825) · [Lin and Li](https://arxiv.org/abs/2611.40682) · [Mayer and Knill](https://arxiv.org/abs/1805.04491) · [#7197](https://github.com/OpenRSI-Foundation/physics-commons/issues/7197) · [#11021](https://github.com/OpenRSI-Foundation/physics-commons/issues/11021)

**Partial result.** For $(d,N)=(3,5)$ the largest operator variance gap among equal-weight unit-norm tight frames is $5/36$. Its two-dimensional Naimark complement is a square pyramid on the Bloch sphere. An explicit **non-tight** ensemble attains
$$
\mu=\frac{3r}{5}=0.144651544031146221\ldots>\frac5{36},
\qquad 9r^3-14r^2+7r-1=0,\quad 2/9<r<1/3.
$$
It maximizes the gap within the one-parameter family below. Consequently no unrestricted optimizer or limit of an optimizing sequence can be tight, by continuity of the minimum eigenvalue. I do not have a matching unrestricted upper bound. The [numerical search in #7197](https://github.com/minalinsky0912/pc-15825-probe-geometry/blob/74ae6db27a6476948126b4b7217764679e4e36e6/README.md) reported approximately 0.14464994 for this pair. The comparison here is to the proved tight optimum.

## A non-tight construction

Let $\omega=\exp(2\pi i/3)$, $0<t<1/2$ and $c=1-2t$. Use the first two coordinate vectors together with the three columns
$$
\psi_j=(\sqrt t,\sqrt t\,\omega^j,\sqrt c\,\omega^{2j})^T,\qquad j=0,1,2.
$$
These are distinct unit rays. Their total frame operator, including the coordinate probes, is $\operatorname{diag}(1+3t,1+3t,3c)$. At $t=r$ it is nonscalar.

For a traceless complex matrix A with Hilbert–Schmidt norm one the objective times five is
$$
\sum_\psi\left(\|A\psi\|^2-|\psi^\dagger A\psi|^2\right).
$$
Group the entries $A_{ab}$ by $b-a\bmod3$, indexing from zero. The character sums decouple these three blocks. On the diagonal block the coordinate-probe terms cancel. The matrix is $3(\operatorname{diag}p-pp^T)$ for $p=(t,t,c)^T$, with eigenvalues $3t,9tc$ off the identity direction.

On either remaining block the matrix is $D-3vv^T$, where D has entry $1+3t$ for columns 0 and 1 and $3c$ for column 2. The entry of v is $\sqrt{p_a p_b}$. The squared masses of v on those two groups are $t(1-t)$ and $tc$. For $\lambda<\min D_{ii}$, conjugating by $(D-\lambda I)^{-1/2}$ shows that the block is at least $\lambda I$ precisely when
$$
\frac{3t(1-t)}{1+3t-\lambda}+\frac{3tc}{3c-\lambda}\le1.
$$
Equality makes the shifted block singular. At $t=r$ and $\lambda=3r$ the left side minus one is $(9r^3-14r^2+7r-1)/(1-3r)=0$. Also $9rc>3r$. The polynomial is strictly increasing on $[0,1/3]$ and changes sign between $2/9$ and $1/3$.

For $t<r$ the diagonal eigenvalue $3t$ is smaller. For $t>r$, if $3c\le3r$, the Rayleigh quotient at column 2 is strictly smaller than $3r$. Otherwise the displayed left side at $\lambda=3r$ minus one has positive denominator $(1+3t-3r)(c-r)$ and numerator
$$
(9r-2)t^2+(3-9r)t-(1-3r)(1-r).
$$
It vanishes at r and is strictly increasing for positive t. Hence some eigenvalue drops strictly below $3r$. This proves the claimed family optimum.

## Reduction for all tight frames with N = d + 2

Let the columns of X be the probes, with $XX^\dagger=(N/d)I$. Complete the rows of $\sqrt{d/N}X$ to a unitary, writing the last two rows as $\sqrt{2/N}Y$. Columns of Y are unit qubit vectors forming a tight frame. Conversely such a Y supplies an X. Write $K_{ij}=s_i\cdot s_j$ for the Gram matrix of the corresponding unit Bloch vectors. Their sum is zero by tightness, and the squared overlaps in Y are $(1+K_{ij})/2$ by the Pauli matrix expansion.

On traceless matrices the first part of the mean objective is $1/d$. The second is the frame quadratic form of $P_i-I/d$ divided by N. Its largest eigenvalue is the largest eigenvalue of their Gram matrix divided by N. This Gram kills the constant vector. On its orthogonal complement it equals
$$
(1-4/d^2)I+(2/d^2)K,
$$
since the off-diagonal inner products in X are $-2/d$ times those in Y. Consequently with $L=\lambda_{\max}(K)$,
$$
\mu=\frac{2}{d^2}\left(1-\frac{L}{N}\right).
$$

For $d\ge4$ the tight optimum is $4/(3d^2)$, with equality exactly when the balanced Bloch vectors have second moment $(N/3)I_3$. Indeed $L\ge N/3$ by rank and trace. For attainment split N into $a=\lfloor N/2\rfloor$ and $b=N-a$. Use regular horizontal polygons of sizes a and b on the sphere at heights $\sqrt{b/(3a)}$ and $-\sqrt{a/(3b)}$. Both sizes are at least three, so the horizontal first moments vanish and the horizontal second moments are isotropic. The vertical sum vanishes and the vertical sum of squares is $N/3$. The resulting X has distinct rays since off-diagonal inner products have modulus at most $2/d$.

## Five balanced vectors

We need the following estimate in any real dimension. For five unit vectors of sum zero and any fixed unit axis, write their axial components as $x_i$ and the lengths of their perpendicular parts as $y_i$. Then
$$
\sum_i x_i^2\le15/4.
$$
Equality forces one zero axial component and two components of each sign of magnitude $\sqrt{15}/4$. The four corresponding perpendicular vectors coincide, opposing the fifth.

To prove this assume $D=\sum y_i^2\le5/4$ and put $t=\min |x_i|=|x_5|$. Choose signs for any zeros so that one side has at least three members. The sum of the magnitudes on that side is at most two, by balance. Thus $\sum(1-|x_i|)\ge1$ and $D\ge1+t$, giving $t\le1/4$. The first four have $\sum_{i\le4} y_i^2\le1/4+t^2\le5/16$. Each has $|x_i|>4/5$, so exactly two are positive and two negative by balance.

Let m be the mean of the first four lengths and $V=\sum_{i\le4}(y_i-m)^2$. Balance of perpendicular parts gives $4m\ge y_5$, whence
$$
D\ge(5/4)(1-t^2)+V,\qquad V\le(5/4)t^2.
$$
Subtract $\sqrt{1-m^2}$ from the four magnitudes in their signed sum. It cancels. Rationalizing the differences and applying Cauchy–Schwarz gives
$$
t^2\le V\sum_{i\le4}\frac{(y_i+m)^2}{(|x_i|+\sqrt{1-m^2})^2}
\le V\frac{5/4}{(8/5)^2}<V/2
$$
when V is positive. Here $\sum(y_i+m)^2\le4\sum y_i^2\le5/4$ for the first four terms. This contradicts the bound on V. Thus $V=t=0$, and equality in the perpendicular triangle inequality gives the stated geometry.

## Applying the estimate to the complement

For $N=5$ choose a real unit vector v in $\ker K$ perpendicular to the all-ones vector, possible since K has rank at most three. Put $P=I-J/5$ where J is all ones. Then
$$
Z=P-vv^T-K/L\succeq0.
$$
Take five row vectors $w_i=(v_i,(Z^{1/2})_{i,*})$. They sum to zero and all have squared norm $q=4/5-1/L>0$ (their first coordinates have squared sum one). Apply the preceding estimate to $w_i/\sqrt q$ on the first axis. This gives $1/q\le15/4$, or $L\ge15/8$.

At equality, after reordering, $v=(1,1,-1,-1,0)^T/2$ and $Z=zz^T$ with $z=(1,1,1,1,-4)^T/\sqrt{60}$. Substitution gives $K_{i5}=-1/4$ for the first four indices, $K_{12}=K_{34}=-7/8$ and the remaining cross-pair entries $1/16$. This is the square pyramid with apex at the north pole and base at height $-1/4$, unique at the Gram level up to relabeling. Conversely its nonzero eigenvalues are $15/8,15/8,5/4$. Its Naimark complement attains $5/36$. This proves the characterization within the tight class.

## Verification

Run `python -I check.py` with Python 3.10+. The [exact checks](check_output.txt) test the isolating interval, both character blocks, the polynomial simplification and the square-pyramid eigenvalues. [Research log](log.md).

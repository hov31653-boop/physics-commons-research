# The three-eighth cutoff via a shifted signed-sum inequality

Eric·zhou (hustibpe) · PC-6940 · Partial solution for review

## 1. Claim and reduction

For the Pauli witness of [Goel et al., Eq. (7)](https://arxiv.org/html/2608.02439v1) set $d=2^n$, $m=2n+1$, $k=3d/8$, $n\ge3$. We prove
$$
M(n,k)=1+2\mu(n,k)=2n-5+2\sqrt2.
$$
Here $M$ is the maximum for Schmidt number at most $k$ and $\mu$ is the greatest induced adjacency radius on $k$ cube vertices. In the first three bits take $000,001,010$ with weights $\sqrt2,1,1$ and leave the other bits free, with constant weights in those directions. The induced adjacency eigenvalue is $\sqrt2+n-3$. On diagonal coefficient matrices the witness acts by identity plus twice adjacency, so this gives the lower bound after normalization. All induced graph competitors are feasible diagonal tests.

We use the positive reduction and grading of [the quarter proof, Sections 1–2](../quarter/proof.md). Briefly, Cauchy–Schwarz on the two singular-vector arrays of a pure coefficient matrix bounds the witness by the geometric mean of its values on the two positive matrices with the same singular values. Linearity handles mixtures. Take a positive semidefinite $D$ with Frobenius norm one and decreasing eigenvalues $x_1,\ldots,x_k$, followed by zeros. Let $J$ be computational conjugation followed by the product of the imaginary generators. Put $O=(D-JDJ^{-1})/2$ and let $L$ be the degree-two component of $D$ in the even Clifford monomial basis. Conjugation by $J$ acts by $(-1)^j$ on degree $2j$, so $O$ consists of all odd-index components. The witness weights $m-4j$ give
$$
w(D)\le m-8+\frac8d(\operatorname{tr}D)^2+8\|L\|_F^2-4\|O\|_F^2 . \tag{1}
$$
This uses exact weights at $j=0,1,2,3$ and bounds larger indices by the weights at 2 and 3 according to parity.

The spectrum of $2O$ is symmetric since $J^2$ is scalar and $J$ negates $O$. Its rank is at most $2k$. Write its nonnegative half as $z_1\ge\cdots\ge z_k\ge0$ followed by zeros. Then $2\|O\|_F^2=\sum z_i^2$. For $1\le j\le k$,
$$
\sum_{i\le j}z_i\le\sum_{i\le j}x_i, \tag{2}
$$
by taking the trace on a top $j$-dimensional subspace and using $2O\le D$.

As in [the one-eighth argument](../eighth/proof.md), a unit Frobenius norm bivector has spectrum $X/\sqrt d$ with $X=\sum a_i\epsilon_i$, $\sum a_i^2=1$, over all independent signs. This follows by real skew normal form and simultaneous diagonalization of the disjoint pair involutions. Take the direction $L/\|L\|_F$ if $L\ne0$ and any such direction otherwise. Write $u_i$ for the largest $k$ values of $|X|$ on the $d/2$ antipodal pairs, in decreasing order, counting one per pair. By spectral rearrangement,
$$
\|L\|_F\le d^{-1/2}\sum_{i=1}^k u_i z_i .
$$
Indeed $L$ is the orthogonal projection of $O$ onto the bivectors. Pairing eigenvalues of $O$ and the unit direction in decreasing order maximizes their trace product. To see this directly, expand the unit direction as its smallest eigenvalue times identity plus a positive combination of nested top projections. The trace of $O$ on each projection is at most the sum of the corresponding largest eigenvalues. The positive and negative halves then contribute equally.

## 2. A scalar dual bound

Set $\lambda=2+2\sqrt2$, $C=(\lambda+2)/4=1+1/\sqrt2$. For $q,t\ge0$ put
$$
F(q,t)=(q+t)^2+\frac{(2q-\lambda t)_+^2}{2\lambda},\qquad y_+=\max(y,0).
$$
The key lemma is
$$
\mathbb E f F(q,|X|)\le C(q^2+1),\qquad
0\le f\le1,\quad\mathbb E f=3/4 . \tag{3}
$$
Here $f$ may depend on all signs. In particular we may select the top $k$ pairs. The lemma will be proved below independently of the number of signs.

For any $q,t\ge0$ one has
$$
\max_{x\ge z\ge0}\{2qx+2tz-\lambda x^2-2z^2\}=\frac{F(q,t)}{\lambda+2}.
$$
If $2q\ge\lambda t$ the unconstrained maximizers $q/\lambda,t/2$ work. Otherwise both equal $(q+t)/(\lambda+2)$. To allow (2) in place of the coordinatewise constraint, set $s_i=(\lambda u_i-2q)_+/(\lambda+2)$. The $s_i$ are decreasing and nonnegative, so $\sum s_i(x_i-z_i)\ge0$ by summation by parts. Adding twice this quantity shifts the linear coefficients to $q+s_i,u_i-s_i$. Their unconstrained maximizers are exactly the two cases just computed. Therefore
$$
2q\sum x_i+2\sum u_i z_i-\lambda\sum x_i^2-2\sum z_i^2
\le\frac{\sum F(q,u_i)}{\lambda+2}\le\frac d8(q^2+1)
$$
by (3), since $\mathbb E f F=(2/d)\sum F(q,u_i)$. By homogeneity this holds with linear coefficients $h,g u_i$ and right side $d(h^2+g^2)/8$ for any $h,g\ge0$ (scale $x,z$ together with the linear coefficients and use continuity at $g=0$). Maximizing over $h,g$ after moving that right side to the left gives
$$
\frac8d\left((\sum x_i)^2+(\sum u_i z_i)^2\right)\le\lambda\sum x_i^2+2\sum z_i^2.
$$
Inserting into (1) proves $w(D)\le m-8+\lambda$, as required.

## 3. Locating a potential violation of (3)

Fix the dimension and maximize the homogeneous ratio
$$
R=\frac{\mathbb E f F(q,|a\cdot\epsilon|)}{q^2+\|a\|^2}
$$
over $f$ of the prescribed mass and nonnegative $q$ with the combined vector on the unit sphere. Compactness gives a maximizer. Assume $R>C$. Neither $q=0$ nor $a=0$ can work, since their ratios are bounded by 1 and $(3/4)(1+2/\lambda)$ respectively. Rescale to $\|a\|=1$, sort coefficients decreasingly and take them nonnegative using sign changes. Keep this maximizing $f$ fixed and put $t=|a\cdot\epsilon|$.

The numerator is convex and differentiable for $q>0$ as a function of $(q,a)$. Indeed $F$ is jointly convex and nondecreasing in $t\ge0$, with derivative zero at $t=0$. Its partial derivatives divided by two are
$$
q+t+(2q-\lambda t)_+/\lambda,\qquad q+t-(2q-\lambda t)_+/2 .
$$
Stationarity in $q$ and in the radial scaling of $a$ gives
$$
Rq\le (3/4)(1+2/\lambda)q+\sqrt{3/4},\qquad
R\le 1+q\sqrt{3/4}
$$
by $\mathbb E ft\le\sqrt{3/4}$. Thus $0.8<q<1.35$.

For $v=(q,a)$ and $v'=(q',a')$ with positive dot product and $q'>0$, write $N$ for the numerator with the same fixed $f$. Its gradient at $v$ is $2Rv$. Applying the supporting tangent inequality at the positive multiple $(v\cdot v')v/\|v\|^2$ and using homogeneity yields
$$
N(v')\ge R\frac{(v\cdot v')^2}{\|v\|^2}
\ge R(\|v'\|^2-\|v-v'\|^2). \tag{4}
$$
This makes a quadratic error allowance sufficient when rounding.

## 4. Analytic region around three coordinates

Write the first three coefficients as $a,b,c$ in this section, with $a\ge b\ge c\ge0$. Denote the remaining signed sum by $T$ of variance $V=1-a^2-b^2-c^2$. Put $B=a-b$. The local conditions are
$$
q\le1.025,\qquad B\ge0.415q,\qquad
\min(c,2B-c)\ge1/4,\qquad V\le0.014 .
$$
Then $B\ge 2q/\lambda$ and $F(q,B)=(q+B)^2$. Up to simultaneous sign reversal the four centers are $a+b+c,a+b-c,a-b+c,a-b-c$. The first three are at least $B+1/4$, and the last has absolute value at most $B-1/4$.

For any real $y$ let $G(y)=\max(F(q,|y|),(q+B)^2)$. Thresholding at $(q+B)^2$ gives $\mathbb E f F\le\mathbb E G-(q+B)^2/4$. For the first three centers we use
$$
G(y)\le(q+y)^2+4.1(B-y)_+ .
$$
For $y\ge B$ this is exact, for $|y|\le B$ use $2(q+B)\le4.1$, and for $y<-B$ use $4q\le4.1$. For the last center $G(y)-(q+B)^2$ is bounded by the sum over both signs of $4.1(\pm y-B)_++(\pm y-B)_+^2$.

All five resulting tail terms start at distance at least $1/4$. For $x>0$ the ratios $(x-1/4)_+/x^4$ and $(x-1/4)_+^2/x^4$ are bounded by $27/4$ and 1 by differentiation. Symmetry gives a one-sided fourth moment at most $3V^2/2$. Averaging over centers bounds the total error by
$$
\frac38\cdot5(4.1\cdot27/4+1)V^2\le(C-3/4)V.
$$
The three retained squares contribute $3V/4$ from the tail variance. Their center terms are one quarter of the squared norm of the matrix with rows $(1,1,1,1),(1,1,1,-1),(1,1,-1,1)$ applied to $(q,a,b,c)$. The row Gram matrix divided by four has diagonal one, two off-diagonal pairs $1/2$ and one pair zero, so its largest eigenvalue is $C$. This bounds the center contribution by $C(q^2+1-V)$. Adding the variance and error proves (3) locally.

## 5. Covering the other parameters

Here are the precise rules used by [verify.py](verify.py) and the [integer data](functions.json). Round $q$ to $q'=h/20$, $16\le h\le27$. Retain the largest $j$ coefficients, starting at $j=1$. Round those coefficients and the Euclidean norm of the rest to nearest multiples of $1/25$, with numerators $p_1\ge\cdots\ge p_j$ and $r$. Keep the tail direction if its rounded length is nonzero, and renormalize the whole rounded coefficient vector to length one, calling it $a'$. With $R_0^2=\sum p_i^2+r^2$ its retained coordinates are $p_i/R_0$. Padding the original list with zeros is harmless.

Before renormalization the squared error is at most $e=(j+1)/2500$. Hence the squared distance from $a$ to that entire line is at most $e$ and $a\cdot a'\ge\sqrt{1-e}$. Thus for $j\le3$ the combined squared error in (4) is bounded by
$$
\eta_j=1.003(j+1)/2500+1/1600,
$$
since $2(1-\sqrt{1-e})\le1.003e$. The verifier seeks a strict upper bound below
$$
C_0(1+(q')^2-\eta_j),\qquad C_0=1.7071067<C ,
$$
for the rounded numerator, contradicting (4).

The routine `children` starts with tail numerator 25 and no retained coordinates. At each split, a numerator $t$ represents an interval with endpoints $\max(0,2t-1),2t+1$ in units of $1/50$. It enumerates all possible next coordinate and new tail numerators from 0 to 25 in the prescribed order on retained coordinates. The sum of the squared endpoint intervals must contain 2500, and the interval for the new coordinate square plus the new tail square must intersect the old tail square interval. These necessary tests never exclude a possible original vector. If a box fails the strict numerical test, it is split again. At $j=3$ boxes meeting the conditions of Section 4 throughout are discharged analytically, using lower endpoints for $B,c,2B-c$ and upper endpoints for $q,V$. The rest pass the numerical test. Thus no fourth coordinate needs to be retained.

## 6. Exact numerical inequalities

Each data row lists $h$ followed by $A,D,H,w_1,\ldots,w_{50}$ scaled by $10^9$ (the index $h$ itself is unscaled). For $q'=h/20$ the checker proves
$$
g(x)=A+Dx^2+\sum_i w_i\cos(ix/5)\ge
\max(0,F(q',|x|)-H)
$$
for all real $x$. The index $i$ is an integer. For $Y=a'\cdot\epsilon$, the rounded numerator is therefore at most
$$
A+D+3H/4+\sum_i w_i\,\mathbb E\cos(iY/5).
$$
Only one successful row for the corresponding $h$ is needed per box.

**Global inequalities.** In the positive-part correction to $F$, replace $\lambda$ by $4.8284271<\lambda$, increasing the correction. On $[0,16]$ check $g$ and $g+H-F$ on a mesh of spacing $\Delta=1/2500$. The checker subtracts rounding errors and requires a further margin of
$$
\frac{\Delta^2}8\left(2(D+4)+\sum_i |w_i|(i/5)^2\right).
$$
This covers linear interpolation because the first derivatives are Lipschitz with the displayed curvature bound. In particular the two pieces of $F$ have matching first derivatives and second derivatives at most $2+4.8284271<8$. For $x\ge16$ the checker uses $D\ge1.1$, $H\le8$ and $A+256D+H\ge\sum|w_i|+(16+q')^2$. The quadratic difference increases there as $q'\le1.35$. Evenness covers the other half-line.

**Characteristic functions.** The tail variance is $V'=r^2/R_0^2$ and its largest absolute coordinate is at most
$$
B'=\frac r{R_0}\min\left(1,\frac{2p_j+1}{\max(1,2r-1)}\right)
$$
by the original coefficient ordering and the tail length before rounding. At frequency $t=i/5$ multiply the retained cosines explicitly. For the remaining product set $u=tB'$. When $u\ge4.71$ use the trivial interval $[-1,1]$ for the whole expectation. Otherwise $u<3\pi/2$. With $l$ negative factors, the sign is given by parity unless the product is zero, and its magnitude is at most
$$
z^l\exp(-\max(0,V't^2-lu^2)/2),\quad
z=\begin{cases}\max(0,-\cos u)&u<3.14,\\1&u\ge3.14.\end{cases}
$$
Indeed each negative factor consumes at most $u^2$ of the squared arguments and more than $2.46$. Positive factors have argument of magnitude below $\pi/2$ and obey $\cos x\le e^{-x^2/2}$. Hence $l\le40$ since $V't^2\le100$. Take the enclosing interval and use the appropriate endpoint for each signed weight.

**Arithmetic.** All cosine inputs have rational square. For $0\le x\le100$ the integer approximation to $U\cos\sqrt x$, $U=10^{30}$, uses terms through index 50 with recursively rounded-down magnitudes. The checker confirms an absolute error below 400 from the sum of term errors $e_0=0$, $e_j=1+100e_{j-1}/((2j-1)2j)$ and the alternating remainder $U100^{51}/102!$. For a negative exponential, divide $U$ by the positive exponential series scaled by $U$ through term 64 with downward rounding, giving an upper bound.

On the mesh, for $\theta=i\Delta/5$ use $s_0=U$, the above approximation $s_1$ to $U\cos\theta$, and $s_{l+1}=\lfloor 2s_1s_l/U\rfloor-s_{l-1}$. While $|s_l|\le U+10^{15}$ the error added relative to the exact recurrence with coefficient $2\cos\theta$ is below 802. Its impulse response at lag $j$ is $\sin((j+1)\theta)/\sin\theta$, of magnitude at most $j+1$ by the geometric sum. Including the starting error gives $802(l+1)^2<10^{15}$ through index 40000, closing the induction.

**Results.** Running the checker verifies 70 global majorants. It certifies 600, 441 and 752 boxes retaining one, two and three coefficients respectively, all with margin above $10^{-5}$ after the error allowances. Another 160 boxes use Section 4. See [recorded output](check_output.txt). This excludes the putative violating maximizer in every finite dimension, completing (3). The result leaves arbitrary $k$ open.

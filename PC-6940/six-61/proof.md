# The six-qubit Pauli witness with a three-dimensional kernel

Eric·zhou (hustibpe) · PC-6940 · Partial result for mathematical review

## 1. Result and setup

We prove the conjecture of [Goel et al., Eq. (7)](https://arxiv.org/html/2608.02439v1) for $n=6$, $k=61$:
$$
M(6,61)=1+2\mu(6,61)=13-y,\qquad
0.362287060318<y<0.362287060319 .
$$
Here $M$ is the maximum over Schmidt number at most 61 and $\mu$ the greatest induced adjacency radius on 61 vertices of the six-cube. Section 2 specifies the exact root. The optimal deletion consists of a three-vertex path. The [prior bound at this cutoff](../three-quarters/seven-eighths.md) from [#16408](https://github.com/OpenRSI-Foundation/physics-commons/issues/16408) is about 12.72649. The new value is about 12.63771.

We extend the weighted kernel tests for [four](../four-thirteen/proof.md) and [five](../five-twentynine/proof.md) qubits. In six qubits all seven Clifford components enter the inverse form. Two alternating forms, one scalar and one vector-valued, contribute together to the exterior-power error. Section 4 controls their squared norms by a rotation in fourteen real coordinates and an average over complex two-planes.

Let $S_i$ be the thirteen Hermitian anticommuting Pauli generators on $\mathbb C^{64}$ (all $Z$, and each $X,Y$ with lower $Z$ tails). Set $\Phi(X)=\sum_i S_i X S_i$ and $\mathcal L=13I_{\rm op}-\Phi$. We use the Frobenius inner product, conjugate linear in the first variable. Computational conjugation followed by the product of the six imaginary generators gives $J=U_J K$. Here $U_J$ is real orthogonal and skew, $J^2=-I$, and $J$ commutes with each generator by anticommutation. Write $\widetilde D=JDJ^{-1}$. Let $S_A$ denote an increasing product of distinct generators, with no phase. Define
$$
\Phi_l(X)=\sum_{|A|=l} S_A X S_A^\dagger,\quad
R_l(D)=\operatorname{tr}(D\Phi_l(\widetilde D)),\quad
B(D)=\sum_i\operatorname{tr}(DS_i)S_i,\quad
T(D)=\operatorname{tr}(D\Phi(D)),\quad U(D)=\operatorname{tr}(DB(D)).
$$
We use these quadratic forms on Hermitian matrices. The maps in $R_l$ are self-adjoint for the real trace pairing because tilde is an orthogonal involution commuting with the individual generator conjugations.

## 2. The complete inverse form

Let $X$ be any pure coefficient matrix of rank at most 61, and $P$ a rank-three orthogonal projection into its right kernel. It suffices to find a Hermitian $D=PDP$ of nonzero trace with
$$
F(D)=64\langle D,(\mathcal L-yI_{\rm op})^{-1}D\rangle\le0.
$$
Indeed the Hermitian even monomials $i^j S_A$, $|A|=2j$, have distinct conjugation sign patterns and form a trace-orthogonal basis. Their $\mathcal L$ eigenvalues are $4j$, $0\le j\le6$. Subscripts $j$ below denote projections on those components. As $\langle D,X\rangle=0$, the scalar component satisfies
$$
\|D_0\|_F^2\|X_0\|_F^2
\le\left(\sum_{j>0}\frac{\|D_j\|_F^2}{4j-y}\right)
\left(\sum_{j>0}(4j-y)\|X_j\|_F^2\right).
$$
The first factor is at most $\|D_0\|_F^2/y$. Hence $\langle X,\mathcal L X\rangle\ge y\|X\|_F^2$. Vectorization with the transpose on the second register gives the witness $\langle X,\Phi(X)\rangle$ for normalized $X$. Linearity handles mixtures.

For $x_j=13-4j$ define constants $a,b,c,d,E,H,K_2$ by
$$
\frac{64}{4j-y}=64a\,\mathbf1_{j=0}+b+cx_j+64d\,\mathbf1_{j=6}
+(-1)^j\left(E-Hx_j-K_2(x_j^2-13)/2\right).
$$
Since $\Phi_2=(\Phi^2-13I_{\rm op})/2$, tilde has sign $(-1)^j$, and degree twelve spans the generators, this gives exactly
$$
F(D)=a(\operatorname{tr}D)^2+b\operatorname{tr}(D^2)+cT(D)+dU(D)
+ER_0(D)-HR_1(D)-K_2 R_2(D). \tag{1}
$$

Give the diagonal path on binary labels $0,1,2$ weights $1-s,1,1$. The antiunitary sends it to its antipodes, at distance at least four from the path. Hence $R_0,R_1,R_2$ vanish. Direct adjacency and parity give $T=11-10s+s^2$ and $U=(1+s)^2$. The resulting polynomial is
$$
F=f+gs+hs^2,\quad f=9a+3b+11c+d,\quad
g=-6a-2b-10c+2d,\quad h=a+b+c+d.
$$
Use the root $4fh-g^2=0$ in the interval of Section 1 and set $s=-g/(2h)$. The determinant signs are negative then positive at the endpoints. Throughout the interval $0<f<0.13937$, $h>0$, $0.18955<s<0.18956$, and each of
$$
10^5(c,d,E,H,K_2)
$$
lies strictly between the corresponding integer in $(71587,19930,8648,2606,15396)$ and its successor. The [checker](verify.py) checks all 128 corners of the box of seven fractions. These inequalities are linear after clearing positive denominators. The minimized path form increases strictly in $y$ since each fraction increases and the path matrix never vanishes, proving uniqueness.

For this path test $W=(\mathcal L-yI_{\rm op})^{-1}D$ is diagonal and vanishes at the center by stationarity in $s$. Symmetry of the leaves and $\operatorname{tr}(DW)=0$ make it zero there too. On the other vertices $\Phi(W)=(13-y)W$ after compression. The diagonal action is identity plus twice adjacency. Thus normalization gives the lower bound, and every induced graph competitor is a feasible diagonal test.

## 3. Positive contributions on the symmetric square

For a rank-$p$ projection $V$ set
$$
D_0(V)=pI+V-B(V)-\Phi(V),\qquad \delta_V=p(p+1)-T(V)-U(V).
$$
Here $D_0(V)$ denotes an operator-valued function, distinct from the scalar component used only in Section 2. We have $\delta_V=\operatorname{tr}(V D_0(V))\ge0$. For a standard circular complex Gaussian $v$ in the range, take expectations of $\sum_i(v^\dagger S_i v)^2\le\|v\|^4$. The inequality follows because each real unit combination of the generators squares to identity. The two Gaussian pairings give precisely this trace inequality.

Let $H_1=\sum_i S_i\otimes S_i$ and $F_2$ be swap. Identify tensors with coefficient matrices. On $M U_J$, for $M$ a Hermitian even monomial at index $j$, $H_1$ acts by $x_j$ because $U_J S_i^T=S_i U_J$. Swap acts by $-(-1)^j$ by transposition. The symmetric square thus has eigenvalues $9,1,-7$. For $l=2,3$ the vectors $S_A U_J$ with $|A|=l$ span respectively the 9 and $-7$ eigenspaces, by conjugation signs and the scalar product of all generators. They are orthogonal with squared norm 64. The operator $(I+F_2)(I-H_1)$ is therefore 16 times the difference of the $-7$ and 9 spectral projections. Contract its second slot against $V$, that is, sum partial matrix elements over an orthonormal basis of its range. The direct and exchange terms on the left give $D_0(V)$. On the right each vector contributes $S_A\widetilde V S_A^\dagger/64$ before multiplication by 16. Thus
$$
D_+(V):=D_0(V)+\tfrac14\Phi_2(\widetilde V)=\tfrac14\Phi_3(\widetilde V)\ge0,\qquad
R_3(V)=4\delta_V+R_2(V). \tag{2}
$$

## 4. Joint overlap bound

For the rank-three projection $P$ write $q=R_0(P)$, $r=R_1(P)$, $w=R_2(P)$, $\delta=\delta_P$. We prove
$$
q+r\le\delta+w/2. \tag{3}
$$

**A two-plane identity.** Fix orthonormal $v_1,v_2$ and put $\beta(v,w)=\langle Jv,w\rangle$. This form is bilinear and skew. Write $\beta_A(v,w)=\beta(v,S_A w)$. For lengths 0 and 1 these are skew, and for lengths 2 and 3 they are symmetric, by reversal of the product. Define
$$
\alpha=\beta(v_1,v_2),\quad b_i=\beta_{\{i\}}(v_1,v_2),\quad
D_l=\sum_{|A|=l}\det\left[\beta_A(v_i,v_j)\right]_{i,j=1,2}.
$$
Here $D_l$ denotes a scalar sum of determinants. With $B_*=\sum b_i^2$ (ordinary complex squares), we claim
$$
D_2=3(\alpha^2+B_*),\qquad D_3=15\alpha^2-9B_*. \tag{4}
$$

For the unit wedge $\xi=v_1\wedge v_2$, put $H_l=\sum_{|A|=l}S_A\otimes S_A$. Then $D_l=\langle(J\otimes J)\xi,H_l\xi\rangle$ by the determinant formula. In particular the values for $I,H_1$ are $\alpha^2,B_*$. The commuting involutions $S_i\otimes S_i$ give $H_2=(H_1^2-13I)/2$, $H_3=(H_1^3-37H_1)/6$. The alternating spectrum is $13,-11,5,-3$. At 5 and $-3$ the last two polynomials agree with $H_1+I$ and $5I-3H_1$ respectively. At 13 and $-11$ their respective residuals are $(64,64)$ and $(320,-192)$.

The first two alternating eigenspaces are spanned by $U_J$ and by $S_i U_J$ respectively. These vectors are fixed by $J\otimes J$ since $U_J$ is real and $J$ commutes with the generators. Their inner products with $\xi$ are $-\sqrt2\,\alpha$ and $-\sqrt2\,b_i$, by $U_J^T=-U_J$ and the matrix identification. Hence the two spectral projections in the bilinear pairing contribute $\alpha^2/32,B_*/32$. Substitution gives (4).

**Rotation.** Make a complex vector $z$ on real coordinate labels $0,\ldots,13$ with $z_0=\alpha$ and $z_i=i_{\mathbb C} b_i$, where $i_{\mathbb C}=\sqrt{-1}$. Form an alternating array of symmetric two-by-two matrices on triples, with entries
$$
T_{0ij}=[\beta_{\{i,j\}}(v_a,v_b)]_{a,b=1,2},\qquad
T_{ijk}=i_{\mathbb C}[\beta_{\{i,j,k\}}(v_a,v_b)]_{a,b=1,2}
$$
for increasing indices. Put $D_*=\sum_{A}\det T_A$ over all increasing triples and $D^{(j)}$ for the subsum over triples containing label $j$. By (4),
$$
24z_0^2=4D^{(0)}-D_* .
$$
This identity holds in every real oriented orthonormal frame with $z$ transformed as a vector and $T$ as a three-form. Indeed replace both $v_a$ by $\exp(i_{\mathbb C}\theta S_j/2)v_a$. Each $S_A$ in the pairing is then multiplied on **both** sides by that exponential since $S_j$ is self-adjoint for $\beta$. An anticommuting product stays fixed, and a commuting one becomes $\cos\theta\, S_A+i_{\mathbb C}\sin\theta\, S_j S_A$. This rotates coordinates $0,j$ by the matrix with rows $(\cos\theta,\sin\theta),(-\sin\theta,\cos\theta)$ in both arrays, with the usual alternating reordering signs. These plane rotations generate all real special orthogonal transformations.

Choose such a frame so that the real and imaginary parts of $z$ lie in the first two coordinates. They can be made perpendicular first by multiplying $v_1$ by a phase, since the imaginary part of $\sum z_i^2$ can be made zero. This phase preserves all matrix Frobenius norms. Thus we may take $z_0$ real and $z_1$ purely imaginary, including zero cases. Apply the identity at both coordinates and subtract. Contributions of triples containing both labels cancel. As $2|\det T_A|\le\|T_A\|_F^2$ and the total squared norm is rotation invariant, this yields
$$
24\|z\|^2\le 2\sum_A\|T_A\|_F^2=2(R_2(V)+R_3(V)),
$$
where $V$ projects onto the original two-plane. Here $\sum_{a,b}|\beta_A(v_a,v_b)|^2$ is the corresponding term of $R_l(V)$ by adjunction. Since the skew matrices have squared norm twice the squared off-diagonal entry,
$$
R_0(V)+R_1(V)\le (R_2(V)+R_3(V))/6.
$$

**Averaging.** Average over a uniform complex two-plane in the range of $P$. The squared norm of the restriction of any skew form averages to $1/3$ of its norm squared on that range, and for a symmetric form the factor is $1/2$. Indeed the expected projection onto its alternating or symmetric square is scalar on the corresponding square of the three-space by unitary invariance. One can see scalarity directly: diagonal phases force diagonality in the unordered pair basis, permutations equate entries of each type, and a rotation of two coordinates mixes repeated and distinct symmetric pairs. The traces give dimension ratios $1/3$ and $3/6$. Thus $q+r\le(R_2(P)+R_3(P))/4$, proving (3) by (2).

## 5. Exterior-power correction

Write $B=B(P)$, $u=\sqrt{U(P)}$ and $T=T(P)$. On the third exterior power use
$$
G=\sum_{a<b}\sum_i S_i^{(a)}S_i^{(b)},\qquad
C_A(v_1\wedge v_2\wedge v_3)=\sum_{\rm cyclic}\beta_A(v_1,v_2)v_3
\quad (|A|\le1).
$$
With $A_0=G+5I$, $N=\sum_{|A|=1}C_A^\dagger C_A$ and $M_*=5A_0+N$, the exact identities used here are
$$
A_0^2=14A_0+4(C_\varnothing^\dagger C_\varnothing+N),\qquad
M_*(M_*-70I)(M_*-103I)=0. \tag{5}
$$
In particular $M_*$ is positive semidefinite. The [checker](verify.py) verifies (5) by integer arithmetic on every column. It constructs $G$ by both methods of [the earlier Pauli checker](../verify.py), using the bit flip formula and direct antisymmetrization of all six permutations. For each contraction it applies the signed permutation for $J$ and the indicated generator to the two input labels, retaining the third. An overall factor of modulus one per contraction cancels in its Gram matrix. The computation uses all 41664 basis triples and all $14\cdot64$ contraction rows.

On the unit determinant $\psi$ of $P$, the direct and exchanged terms give $\langle G\rangle=(u^2-T)/2$. The expectations of $C_\varnothing^\dagger C_\varnothing,N$ are $q/2,r/2$ because each skew entry occurs twice in the matrix norm. Hence
$$
\epsilon:=10-T+u^2+r/5\ge0,\qquad
\|A_0\psi\|^2=7\epsilon+2q+3r/5 .
$$
The single replacements in $A_0\psi$ have squared norm sum $\|(I-P)(B-\Phi(P))P\|_F^2$. Indeed, replacing the $j$th basis vector in place by a complementary basis vector $w'$ gives coefficient
$$
\sum_{i,l}\big(\langle w',S_i v_j\rangle\langle v_l,S_i v_l\rangle
-\langle w',S_i v_l\rangle\langle v_l,S_i v_j\rangle\big).
$$
Only the affected pair contributes, with its direct and exchange signs, and the $l=j$ terms cancel. These replacement determinants are orthonormal.

Set $A=(I-P)BP$ and $Z=(I-P)D_0(P)P$. The replacement block is $2A+Z$. As in [the five-qubit cancellation](../five-twentynine/proof.md), $\Re\operatorname{tr}P B D_0(P)=0$. To check it, move $\Phi$ across the trace in $\Re\operatorname{tr}PB\Phi(P)$ and use $\Phi(PB)=2BP-\Phi(P)B$. The result is $\operatorname{tr}(BP)=u^2$, which suffices since $B^2=u^2 I$.

Let $M=PBP$ on the range, with eigenvalues $b_1\le b_2\le b_3$ of sum $u^2$ and magnitude at most $u$. Take a unit eigenvector $v$ for $b_1$ and write $t=\delta+w/4-\langle v,D_+(P)v\rangle\ge0$. Expanding $\|2A+Z\|_F^2$ and dropping $\|Z\|_F^2$ gives
$$
\begin{aligned}
L:=3u^2-\sum b_i^2=\|A\|_F^2
&\le 1.75\epsilon+0.5q+0.15r+\operatorname{tr}(M P D_0(P)P),\\
\operatorname{tr}(M P D_0(P)P)&\le b_1(\delta+w/4)+(u-b_1)t+uw/4 .
\end{aligned} \tag{6}
$$
The cross term is $\Re\langle A,Z\rangle=-\operatorname{tr}(M P D_0(P)P)$ by the cancellation. The second line uses positivity of $D_+(P)$ and $\Phi_2(\widetilde P)$. The same trace is also at most $u(\delta+w/2)$.

## 6. A selected eigenvector

If $F(P)\le0$, use $D=P$. Otherwise (1) gives
$$
0<F(P)=f-(c+d)\delta/2-(c-d)\epsilon/2+E q+((c-d)/10-H)r-K_2 w .
$$
Since $(c-d)/10-H<E$, using (3) and the Section 2 intervals gives
$$
\delta/0.376+\epsilon/0.54+w/1.26<1.
$$
In particular $0.87<u<1.13$ by $u^2=1+(\epsilon-r/5-\delta)/2$ and $0.6\delta+0.05w\le0.6(0.376)$. By (3) and (6), $L<1.03$, using the maximum of $1.75(0.54),1.63(0.376),0.815(1.26)$.

We claim
$$
z:=1+b_1\le 0.950\delta+1.318\epsilon-0.442q-0.157r+0.439w+1.385t. \tag{7}
$$
The right side is nonnegative by (3). If $z\ge0.5$, the list $(-0.5,u^2-u+0.5,u)$ has the same sum as the eigenvalues and more extreme endpoints, hence majorizes them. This gives $L\ge 2u^2-0.25-(u^2-u+0.5)^2>1.03$, impossible. For $0<z<0.5$ use $b_2^2+b_3^2\le u^2+(u^2-b_1-u)^2$ by convexity at fixed sum. Expansion gives
$$
L\ge h_0(\epsilon-r/5-\delta)+(4+2u(u-1)-2z)z,\qquad
h_0=\frac{2-u^2(u-1)}{2(u+1)} .
$$
Here $0.38<h_0<0.57$ and the coefficient of $z$ exceeds 2.75. If (7) failed, subtract the upper bound in (6) from this lower bound. The loss on each of $q,r$ is at most $m_0=2.75(0.442)+0.5$ since $2.75(0.157)+0.2(0.57)+0.15<m_0$. The coefficients on $\delta,w$ exceed $m_0,m_0/2$ respectively, as
$$
2.75(0.950)-0.57+0.5>m_0,\qquad
2.75(0.439)+0.125-1.13/4>m_0/2 .
$$
Both remaining coefficients are positive since $2.75(1.318)+0.38>1.75$ and $2.75(1.385)>2.13$. Thus (3) gives a contradiction, proving (7).

## 7. Completing the test

Put $p=vv^\dagger$ and $D=P-sp$. We have $T(p)=U(p)\le1$ by anticommutation and $R_0(p)=R_1(p)=0$ by skew symmetry. Also $R_2(p)\ge0$. Expand (1) and subtract the zero path value, using $P\Phi(P)P=4P-M-PD_0(P)P$. With $m_1=2s(c-d)$,
$$
\begin{aligned}
F(D)\le F(P)-f+m_1 z+2s\big(&c\langle v,D_0(P)v\rangle-E\langle v,\widetilde P v\rangle\\
&+H\langle v,\Phi(\widetilde P)v\rangle+K_2\langle v,\Phi_2(\widetilde P)v\rangle\big).
\end{aligned}
$$
In a basis starting with $v$, each skew matrix counts its first row again in its first column, so $\langle v,\Phi(\widetilde P)v\rangle\le r/2$. Since $K_2<c/4$, (2) bounds the parenthesis by $c(\delta+w/4-t)+Hr/2$. Hence
$$
\begin{aligned}
F(D)/m_1\le z
&-\frac{(c+d)/2-2sc}{m_1}\delta-\frac{\epsilon}{4s}
+\frac{E}{m_1}q+\frac{(c-d)/10-H(1-s)}{m_1}r\\
&-\frac{K_2-sc/2}{m_1}w-\frac{c}{c-d}t.
\end{aligned}
$$
The four subtracted coefficients exceed $0.950,1.318,0.439,1.385$ respectively, and the added coefficients are below $0.442,0.157$ by Section 2. Thus (7) proves $F(D)\le0$, as required.

## 8. Verification and scope

Run [verify.py](verify.py) with Python 3.10 or later. The [recorded output](check_output.txt) covers the root, all interval constants and (5). An independent graph check enumerates all triples by sorted pairwise distances. These determine the orbit because, after matching labels and flipping bits to make the majority zero in every coordinate, the number of ones unique to each vertex is half the sum of its two incident distances minus half the opposite distance. Coordinate permutations then suffice. Fraction-free elimination checks positive definiteness of $(12-y)I-2\,\mathrm{Adj}$ at both endpoints on the remaining vertices of each of 16 classes. Exactly the 960 path deletions have optimal values in the stated interval.

The analytic proof is needed for arbitrary complex matrices. The rotation estimate and the exterior identities above use the six-qubit spectra. We do not infer the result for larger registers or arbitrary $k$.

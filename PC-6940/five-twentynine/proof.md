# The five-qubit Pauli witness at Schmidt number 29

Eric·zhou (hustibpe) · PC-6940 · Partial result for expert review

## 1. Result

For the witness in [Goel et al., Eq. (7)](https://arxiv.org/html/2608.02439v1),
$$
M(5,29)=1+2\mu(5,29)=11-y,\qquad
0.601684051030<y<0.601684051031.
$$
Here $M$ is the maximum over Schmidt number at most 29, and $\mu$ the largest induced adjacency radius on 29 vertices of the five-cube. The exact equation is in Section 2. The optimal deletion is a path of three vertices.

The [previous upper bound, Eq. (5)](../three-quarters/seven-eighths.md) in [#16408](https://github.com/OpenRSI-Foundation/physics-commons/issues/16408) gives approximately 10.46221 at $\rho=3/32$. The present result lowers it to 10.3983159490 to ten decimal places.

This extends the [weighted kernel method for four qubits](../four-thirteen/proof.md). Two obstacles arise in dimension 32. The polynomial on the exterior cube acquires an extra term. Also the compressed operator used for the four-qubit case has a different sign structure. Both corrections are controlled using the skew form defined by the antiunitary.

## 2. Keeping all six components of the inverse

Let $S_i$, $1\le i\le11$, be the Pauli generators. Use $\Phi(X)=\sum_i S_i X S_i$ and $\mathcal L=11I_{\rm op}-\Phi$. The Hermitian even monomials of degree $2j$ have $\mathcal L$ eigenvalue $4j$ since their generator conjugation signs are negative on precisely the $2j$ indices present. Distinct patterns give an orthogonal basis. Computational conjugation followed by the product of the five imaginary generators gives $J=U_J K$, with $J^2=-I$ and $JS_iJ^{-1}=-S_i$. Thus $\widetilde D=JDJ^{-1}$ acts on Hermitian degree $2j$ by $(-1)^j$. Degree ten is the span of the generators.

For a pure coefficient matrix $X$ of rank at most 29 let $P$ project onto any three-dimensional subspace of its right kernel. As in [the four-qubit reduction, Section 2](../four-thirteen/proof.md), it suffices to find a Hermitian $D=PDP$ of nonzero trace with
$$
F(D)=32\langle D,(\mathcal L-yI_{\rm op})^{-1}D\rangle\le0.
$$
Indeed $\langle D,X\rangle=0$. Write $D_j,X_j$ for the degree-$2j$ projections. As the scalar space is one-dimensional, weighted Cauchy–Schwarz gives
$
\|D_0\|_F^2\|X_0\|_F^2
=\left|\sum_{j>0}\langle D_j,X_j\rangle\right|^2
\le\left(\sum_{j>0}\frac{\|D_j\|_F^2}{4j-y}\right)
\left(\sum_{j>0}(4j-y)\|X_j\|_F^2\right).
$
The first factor is at most $\|D_0\|_F^2/y$ by the assumed sign. Cancelling the nonzero scalar norm gives $\langle X,\mathcal L X\rangle\ge y\|X\|_F^2$. The transpose on the second register gives the witness $\langle X,\Phi(X)\rangle$ for normalized $X$. Mixtures follow by linearity.

Use the invariants
$$
\begin{aligned}
B(D)&=\sum_i\operatorname{tr}(DS_i) S_i,\qquad U(D)=\operatorname{tr}(DB(D)),\\
T(D)&=\operatorname{tr}(D\Phi(D)),\quad Q(D)=\operatorname{tr}(D\widetilde D),\quad
R(D)=\operatorname{tr}(D\Phi(\widetilde D)).
\end{aligned}
$$
Define $a,b,c,d,E,H$ by the six equations
$$
\frac{32}{4j-y}=32a\,\mathbf1_{j=0}+b+c(11-4j)+32d\,\mathbf1_{j=5}
-(-1)^j(E+H(11-4j)),\quad 0\le j\le5.
$$
Then $F(D)=a(\operatorname{tr}D)^2+b\operatorname{tr}(D^2)+cT(D)+dU(D)-EQ(D)-HR(D)$ exactly.

On the diagonal path with binary labels $0,1,2$ put weights $1-s,1,1$. Its antipodal image is at distance at least three, so $Q=R=0$. The remaining invariants give
$$
F=f+gs+hs^2,\quad
f=9a+3b+11c+d,\quad g=-6a-2b-10c+2d,\quad h=a+b+c+d.
$$
Define $y$ by $4fh-g^2=0$ in the stated interval and $s=-g/(2h)$. The endpoint signs are negative then positive. Throughout the interval
$$
\begin{gathered}
0<f<0.12671,\quad h>0,\quad 0.22907<s<0.22908,\\
0.55350<c<0.55351,\quad 0.17034<d<0.17035,\\
0.07546<E<0.07547,\quad 0.27261<H<0.27262 .
\end{gathered} \tag{1}
$$
These are exact rational enclosure checks at all 64 corners of the box of fractions. Each fraction increases strictly in $y$, so the minimized path form increases strictly. This gives uniqueness.

For the path matrix, the diagonal $W=(\mathcal L-yI_{\rm op})^{-1}D$ vanishes at the center by stationarity in $s$ and at the leaves by symmetry and $\langle D,W\rangle=0$. It therefore attains the bound after normalization, since on its support $\Phi(W)=(11-y)W$. On diagonal matrices the witness acts by identity plus twice adjacency. Every graph test is feasible, proving the matching graph statement once the upper bound is established.

## 3. Two positive operators

Write $B=B(P)$, $T=T(P)$, $u=\sqrt{U(P)}$, $q=Q(P)$, $r=R(P)$, and put
$$
\delta=12-T-u^2,\qquad \epsilon=10-T+u^2+2q/5 .
$$
Both $q,r$ are nonnegative by positivity. For any rank-$p$ projection $V$ define
$$
D_0(V)=pI+V-B(V)-\Phi(V),\quad
\delta_V=\operatorname{tr}(V D_0(V))=p(p+1)-T(V)-U(V).
$$
The mean of $1-\sum_i\langle v,S_i v\rangle^2$ over the complex unit sphere in $V$ is $\delta_V/[p(p+1)]$, using the sphere second tensor moment $(I+\mathrm{swap})/[p(p+1)]$ restricted to $V\otimes V$. This formula follows by unitary invariance on the symmetric square and taking the trace. The integrand is nonnegative because each real unit combination of generators squares to identity. In particular $\delta=\delta_P\ge0$.

We need the stronger operator property
$$
D_+(V):=D_0(V)+\tfrac12\Phi(\widetilde V)\ \ge0. \tag{2}
$$
To see it, let $K_2=\sum_i S_i\otimes S_i$ and write $F_2$ for swap. Identify a tensor with its coefficient matrix. On matrices $M U_J$ with $M$ a Hermitian even monomial of degree $2j$, $K_2$ acts by $-(11-4j)$ since $U_J S_i^T=-S_i U_J$. Transposition acts by $-(-1)^j$ because $U_J^T=-U_J$. Hence on the symmetric square the possible eigenvalues of $K_2$ are $-7,1,9$, the last on the orthogonal matrices $S_i U_J$ of squared norm 32. The operator $(I+F_2)(I-K_2)$ is zero on the alternating sector and has only one negative eigenspace, with value $-16$ on that last span. Adding 16 times its projection makes it positive. Contract the second slot against $V$, i.e. sum the partial matrix elements on an orthonormal basis of its range. The original operator gives $D_0(V)$ by the direct and exchange terms. The added projection gives $16\sum_i S_i U_J V^T U_J^\dagger S_i/32$, proving (2). In particular $D_+$ is additive on orthogonal sums and $\delta_V+R(V)/2\le\delta+r/2$ if $V\le P$.

## 4. An overlap estimate

We claim
$$
q\le\delta+r/2 . \tag{3}
$$
The form $\langle Jv,w\rangle$ is complex bilinear and alternating. On a three-dimensional complex space it has a null vector. Choose a two-plane with projection $V\le P$ perpendicular to such a unit null vector. In every orthonormal basis $v,w$ of this plane, $q=2|\langle v,Jw\rangle|^2$. With $p_v=vv^\dagger$ and $h_v^2=1-U(p_v)$ we have $\|(I-B(p_v))v\|=h_v$ since $B(p_v)^2=U(p_v)I$. It follows that
$$
\sqrt{q/2}\le h_v+\left(\sum_i|\langle v,S_i Jw\rangle|^2\right)^{1/2}.
$$
Average over a uniform orthonormal basis. The first square has mean $\delta_V/6$. For the second, the matrices $S_i U_J$ are symmetric. The sum of squared diagonal entries for one random unit vector has expectation $R(V)/3$ by the same sphere second moment. More explicitly this is the expectation of $\sum_i|\langle v,S_i Jv\rangle|^2$, using the symmetric restriction of each matrix to the two-plane. The full two-by-two squared norms sum to $R(V)$ and both off-diagonal entries have equal modulus, so the second square has mean $R(V)/6$. Thus
$$
q\le (\sqrt{\delta_V}+\sqrt{R(V)})^2/3
\le\delta_V+R(V)/2\le\delta+r/2.
$$
Also $\langle v,\widetilde P v\rangle\le q/2$ for any unit $v$ in $P$, by writing the skew form in a basis starting with $v$ and counting both the first row and the first column.

## 5. The exterior correction and a cancellation

On the third exterior power define
$$
G=\sum_{a<b}\sum_i S_i^{(a)}S_i^{(b)},\qquad
C(v_1\wedge v_2\wedge v_3)=\sum_{\rm cyclic}\langle Jv_1,v_2\rangle v_3 .
$$
With unit determinants the identities are
$$
CC^\dagger=15I,\qquad (G+11I)C^\dagger=0,\qquad
G^2-4G-45I=8C^\dagger C . \tag{4}
$$
The [checker](verify.py) verifies all columns in the computational wedge basis. It uses the two exact Pauli constructions of [the earlier checker](../verify.py) and obtains $C$ from the signed permutation of the product of imaginary generators, dropping a common phase. Its 32 rows have disjoint supports of size 15. This is a finite calculation in the dimension of this theorem.

For the unit determinant $\psi$ of $P$, $\|C\psi\|^2=q/2$ and $\langle G\rangle_\psi=(u^2-T)/2$ by direct and exchange contractions. On the range of $C^\dagger$ the eigenvalue is $-11$, while on its orthogonal complement the eigenvalues belong to $\{-5,9\}$. The mass in the former is $q/30$, so $\langle G+5I\rangle\ge-q/5$, proving $\epsilon\ge0$. By (4),
$$
\|(G+5I)\psi\|^2=7\epsilon+6q/5.
$$
As in [the four-qubit proof, Section 4](../four-thirteen/proof.md), the single replacements give the entries of $(I-P)(B-\Phi(P))P$. Explicitly, for an orthonormal basis $v_1,v_2,v_3$ of the range, replace $v_j$ in place by a vector $w$ from an orthonormal basis of the orthogonal complement. In the resulting determinant the coefficient of $(G+5I)\psi$ is
$
\sum_{i,l}\left(\langle w,S_i v_j\rangle\langle v_l,S_i v_l\rangle
-\langle w,S_i v_l\rangle\langle v_l,S_i v_j\rangle\right)
=\langle w,(B-\Phi(P))v_j\rangle.
$
Only terms acting on the replaced orbital and one other orbital survive in the determinant expansion, once in direct order and once exchanged with a minus sign. The summand at $l=j$ cancels. The replacements are orthonormal, so the sum of squared coefficients is at most $7\epsilon+6q/5$.

Write $A=(I-P)BP$, $Z=(I-P)D_0(P)P$. The single-replacement block is $2A+Z$. There is an exact cancellation
$$
\Re\operatorname{tr} P B D_0(P)=0.
$$
Indeed $\Phi(PB)=2BP-\Phi(P)B$ implies $\Re\operatorname{tr}PB\Phi(P)=\operatorname{tr}BP=u^2$ by moving $\Phi$ across the trace and taking adjoints. Now use $B^2=u^2 I$ and $\operatorname{tr}P=3$. This argument holds for any rank if the scalar term in $D_0$ uses that rank.

Let $M=PBP$ on the range, with eigenvalues $b_1\le b_2\le b_3$ of sum $u^2$ and magnitude at most $u$. Let $v$ minimize $M$ there and set $t=\delta+r/2-\langle v,D_+(P)v\rangle\ge0$. Expanding $\|2A+Z\|_F^2$ and using the cancellation gives
$$
\begin{aligned}
L:=3u^2-\sum b_i^2&\le 7\epsilon/4+0.3q+\operatorname{tr}(M P D_0(P)P),\\
\operatorname{tr}(M P D_0(P)P)&\le b_1(\delta+r/2)+(u-b_1)t+ur/2 .
\end{aligned} \tag{5}
$$
The second line uses (2) and positivity of $\Phi(\widetilde P)$. The trace is also at most $u(\delta+r)$.

## 6. Controlling the selected direction

If $F(P)\le0$, the desired test already exists. Otherwise
$$
0<F(P)=f-(c+d)\delta/2-(c-d)\epsilon/2+
((c-d)/5-E)q-Hr .
$$
Using (1) and (3) gives
$$
\delta/0.352+\epsilon/0.665+r/0.467<1 .
$$
Consequently $u^2=1+(\epsilon-0.4q-\delta)/2$ gives $0.86<u<1.16$. For the lower endpoint use $0.7\delta+0.1r\le0.7(0.352)$. Equations (3) and (5) give $L<1.17$ by taking the largest of $1.75(0.665),1.46(0.352),1.31(0.467)$.

We claim
$$
z:=1+b_1\le 0.61\delta+1.09\epsilon-0.11q+0.82r+1.44t. \tag{6}
$$
The right side is nonnegative by (3). If $z\ge0.8$, the list $(-0.2,u^2-u+0.2,u)$ majorizes the eigenvalues since it has the same sum and more extreme endpoints. This gives $L\ge2u^2-0.04-(u^2-u+0.2)^2>1.17$, impossible. For $0<z<0.8$, use $b_2^2+b_3^2\le u^2+(u^2-b_1-u)^2$ by convexity. Expanding,
$$
L\ge A_0(\epsilon-0.4q-\delta)+(4+2u(u-1)-2z)z,\qquad
A_0=\frac{2-u^2(u-1)}{2(u+1)} .
$$
Here $0.38<A_0<0.57$ and the coefficient of $z$ exceeds 2.15. If (6) failed, subtract the upper estimate in (5) from this lower estimate. The loss on $q$ is at most $m_0=2.15(0.11)+0.4(0.57)+0.30$. The coefficients on $\delta,r$ exceed $m_0,m_0/2$ respectively since
$$
2.15(0.61)-0.57+0.2>m_0,\qquad
2.15(0.82)+0.1-1.16/2>m_0/2.
$$
The coefficients on $\epsilon,t$ are positive since $2.15(1.09)+0.38>1.75$ and $2.15(1.44)>2.16$. Thus (3) gives a contradiction.

## 7. The weighted test

Use $D=P-svv^\dagger$, writing $p=vv^\dagger$. Then $T(p)=U(p)\le1$, $Q(p),R(p)\ge0$. The maps defining $Q,R$ are self-adjoint on Hermitian matrices under the real trace pairing since tilde is an orthogonal involution commuting with $\Phi$. Expand $F(D)$ and subtract the zero path form. With $K=2s(c-d)$ this gives
$$
\begin{aligned}
F(D)\le{}&F(P)-f+Kz+2s\big(c\langle v,D_0(P)v\rangle+
 E\langle v,\widetilde P v\rangle+H\langle v,\Phi(\widetilde P)v\rangle\big).
\end{aligned}
$$
By (2), $H<c/2$ and the last observation of Section 4, the parenthesis is at most $c(\delta+r/2-t)+Eq/2$. Hence
$$
F(D)/K\le z-
\frac{(c+d)/2-2sc}{K}\delta-\frac{\epsilon}{4s}
+\frac{(c-d)/5-E(1-s)}{K}q
-\frac{H-sc}{K}r-\frac cK t.
$$
By (1) the four subtracted coefficients exceed $0.61,1.09,0.82,1.44$ respectively and the added coefficient is below $0.11$. This proves $F(D)\le0$ by (6), completing the upper bound.

## 8. Reproduction and limits

Run [verify.py](verify.py) with Python 3.10 or later. It checks (4), the root and rational comparisons. The independent graph check enumerates all 4960 deletions by the sorted triple of pairwise distances. These determine the orbit: relabel the three vertices to match distances, flip each coordinate to give majority zero, then the number of singleton ones at a given vertex is half the sum of its two incident distances minus half the opposite distance. Permuting coordinates therefore matches the triples. Fraction-free elimination on one representative of each of the ten classes tests the shifted adjacency matrices at the two endpoints. Exactly the 320 path deletions are in the top interval. See [recorded output](check_output.txt).

The operator cancellation in Section 5 is dimension independent. The decomposition of the symmetric square, the exterior estimates and the scalar margins used here are for five qubits. The three-dimensional kernel at larger register sizes and the general conjecture remain open here.

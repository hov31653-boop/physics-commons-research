# A three-dimensional kernel in seven qubits

Eric·zhou (hustibpe) · PC-6940 · Partial result for mathematical review

## 1. Statement and notation

For the witness of [Goel et al., Eq. (7)](https://arxiv.org/html/2608.02439v1) we obtain
$$
M(7,125)=1+2\mu(7,125)=15-y,\qquad
0.216671864242<y<0.216671864243 .
$$
Here $M$ is the maximum at Schmidt number at most 125 and $\mu$ the maximum induced adjacency radius on 125 vertices of the seven-cube. The root is specified exactly in Section 2. The graph can be obtained by deleting a path of three vertices. The [earlier upper bound, Eq. (5)](../three-quarters/seven-eighths.md) at $\rho=3/128$ gives about 14.86214. The sharp value is about 14.78333.

Our main new step is a transfer between dimensions. We apply the [six-qubit two-plane inequality, Section 4](../six-61/proof.md) to two different decompositions into half-dimensional subspaces. The resulting inequalities combine to control both alternating contractions in dimension 128. A separate exterior-power certificate supplies a lower bound for a signed error term.

Take the fifteen Hermitian anticommuting Pauli generators $S_i$ (all $Z$, and $X,Y$ with lower $Z$ tails) on $\mathbb C^{128}$. Computational conjugation followed by the product of the seven imaginary generators defines $J=U_J K$. By anticommutation $J^2=I$, $JS_i=-S_iJ$, and $U_J^T=U_J$. For Hermitian $D$ put
$$
\begin{aligned}
\widetilde D&=JDJ^{-1},\quad
\Phi_l(D)=\sum_{|A|=l} S_A D S_A^\dagger,\quad
R_l(D)=\operatorname{tr}(D\Phi_l(\widetilde D)),\\
\Phi&=\Phi_1,\quad B(D)=\sum_i\operatorname{tr}(DS_i)S_i,\qquad
T(D)=\operatorname{tr}(D\Phi(D)),\quad U(D)=\operatorname{tr}(DB(D)).
\end{aligned}
$$
Products $S_A$ are in increasing order with no phase. Each map defining a quadratic form here is self-adjoint in the real trace pairing, since tilde is an orthogonal involution commuting with the individual conjugations. Write $\beta_A(v,w)=\langle Jv,S_Aw\rangle$, conjugate linearity in the first inner-product argument. For lengths $0,3,4$ these forms are symmetric, and for $1,2$ they are alternating, by reversal and the generator signs. For a projection, $R_l$ is the sum of the squared matrix norms of these forms on an orthonormal basis of its range.

## 2. Full inverse test

Put $\mathcal L=15I_{\rm op}-\Phi$. For any pure coefficient matrix $Z$ of rank at most 125 choose a rank-three projection $P$ into its right kernel. We seek a Hermitian $D=PDP$ of nonzero trace satisfying
$$
F(D)=128\langle D,(\mathcal L-yI_{\rm op})^{-1}D\rangle_F\le0 .
$$
Indeed the Hermitian even monomials $i^j S_A$ of length $2j$ are a trace-orthogonal basis by their distinct conjugation signs, and have $\mathcal L$ eigenvalues $4j$. In these components $D$ is orthogonal to $Z$ in total, so
$$
\|D_0\|_F^2\|Z_0\|_F^2
\le\left(\sum_{j>0}\frac{\|D_j\|_F^2}{4j-y}\right)
\left(\sum_{j>0}(4j-y)\|Z_j\|_F^2\right).
$$
The first factor is at most $\|D_0\|_F^2/y$, giving $\langle Z,\mathcal L Z\rangle_F\ge y\|Z\|_F^2$. Vectorization with the transpose on the second register gives the witness $\langle Z,\Phi(Z)\rangle_F$ for normalized $Z$. Mixtures follow by linearity.

Define $a,b,c,d,J_0,K_1,K_2,K_3$ by the eight equations with $x=15-4j$, $0\le j\le7$,
$$
\frac{128}{4j-y}=128a[j=0]+b+cx+128d[j=7]+(-1)^j
\left(J_0+K_1 x-K_2\frac{x^2-15}{2}-K_3\frac{x^3-43x}{6}\right).
$$
The last two polynomials are the elementary symmetric sums of degrees two and three on fifteen signs of sum $x$. Tilde acts by $(-1)^j$ and degree fourteen spans the generators. Consequently
$$
F(D)=a(\operatorname{tr}D)^2+b\operatorname{tr}(D^2)+cT(D)+dU(D)
+J_0 R_0(D)+K_1 R_1(D)-K_2 R_2(D)-K_3 R_3(D). \tag{1}
$$

Give the binary labels $0,1,2$ diagonal weights $1-s,1,1$ respectively and all others zero. Tilde moves the support to its antipodes at distance at least five, so the four $R_l$ vanish. Adjacency and parity give $T=11-10s+s^2$, $U=(1+s)^2$. Thus $F=f+gs+hs^2$ with
$$
f=9a+3b+11c+d,\quad g=-6a-2b-10c+2d,\quad h=a+b+c+d .
$$
Choose the root $4fh-g^2=0$ in the stated interval and $s=-g/(2h)$. The determinant signs are negative then positive. On the interval $0<f<0.16952$, $h>0$, $0.16133<s<0.16134$ and
$$
\left\lfloor 10^5(c,d,J_0,K_1,K_2,K_3)\right\rfloor
=(99816,25251,4888,6433,685,9447)
$$
with strict lower endpoints. The [checker](verify.py) verifies the inequalities at all 256 corners in the eight fractions. They are linear there after clearing positive denominators. The minimized path form increases strictly with $y$ by evaluating both forms at the later minimizer, since each fraction increases and the path matrix is nonzero. This proves uniqueness.

For these diagonal weights $D$, the nonzero matrix $(\mathcal L-yI_{\rm op})^{-1}D$ is diagonal, vanishes at the center by stationarity and vanishes on both leaves by symmetry and $F(D)=0$. On the remaining vertices it is an eigenvector of the compressed $\Phi$ of eigenvalue $15-y$. The diagonal action is identity plus twice adjacency. This gives the lower bound, and every competing induced graph is a feasible diagonal test.

## 3. Symmetric and alternating overlaps

Write $X=R_1(P)$, $Y=R_2(P)$, $W=R_3(P)$, $Q=R_0(P)$, $u=\sqrt{U(P)}$, $T=T(P)$, $\delta=12-T-u^2$. We will use
$$
0\le 2Q\le\delta,\qquad 7(X+Y)\le24\delta+6W-6Q. \tag{2}
$$

For a unit vector $v$, $Jv$ is orthogonal to $S(\theta)v$ for every real unit combination $S(\theta)$ by alternation. This combination squares to identity. Choose $\theta$ parallel to the mean vector of the generators (any direction if zero). Bessel's inequality gives $U(vv^\dagger)+|\langle Jv,v\rangle|^2\le1$. Averaging on the unit sphere of the range of $P$ gives $(T+u^2)/12+2Q/12\le1$, since the second tensor moment of the rank-one projection is identity plus swap on this range divided by 12.

Set $E=3I+P-B(P)-\Phi(P)$. Then
$$
E_+:= E+\Phi_3(\widetilde P)/8=\widetilde P/4+\Phi_4(\widetilde P)/8\ge0,\qquad
R_4(P)=8\delta+W-2Q. \tag{3}
$$
Indeed on coefficient matrices $M U_J$ for even monomials $M$ of length $2j$, $H=\sum S_i\otimes S_i$ has eigenvalue $-(15-4j)$ and swap has sign $(-1)^j$. On the symmetric square the eigenvalues of $H$ are $-15,-7,1,9$. The first, second and fourth spaces have orthogonal bases $S_A U_J$ of lengths $0,4,3$ respectively, using complementation of length twelve. Each basis vector has squared norm 128. Contract $(I+\mathrm{swap})(I-H)$ in the second slot against $P$. The direct and exchanged terms give $E$. The three nonzero spectral multipliers are $32,16,-16$, and contraction of each normalized projector gives $S_A\widetilde P S_A^\dagger/128$. Taking the trace against $P$ completes (3).

**Transfer of the two-plane inequality.** For any thirteen anticommuting Hermitian involutions on a 64-space and a commuting antiunitary of square $-I$, use primes on the associated forms. For any three vectors $w_i$, let $R_l'$ be the sum of $|\beta'_A(w_i,w_j)|^2$ over ordered pairs and length $l$. Then
$$
4(R_0'+R_1')\le R_2'+R_3'. \tag{4}
$$
To see why the [six-qubit proof, Section 4](../six-61/proof.md) applies, the even monomials again form a full orthogonal basis by their sign patterns. Equivalently mapping the even monomials of the Pauli model to these monomials is a matrix algebra $*$-isomorphism implemented by a unitary (map matrix units to matrix units). The generators agree up to a common sign by the scalar volume product, and the antiunitaries up to phase by the scalar commutant. The two-vector inequality there holds without orthonormality. Its determinant calculations on a wedge are bilinear in the wedge, with no division by its norm, and the rotations and determinant bounds hold for arbitrary two input vectors. Now pull each form back to $\mathbb C^3$ by the map with columns $w_i$ and average the two-vector inequality over orthonormal two-frames in this **domain**. The squared-norm factors are $1/3$ on alternating forms and $1/2$ on symmetric forms by the trace ratios on the two squares. Thus the two-vector factor $1/6$ becomes $1/4$ even for dependent triples.

Apply (4) to the projections of an orthonormal basis of the range of $P$ onto each of two complementary subspaces and sum. We use two splittings, denoting the chosen indices by 1 and 2.

* Take eigenspaces of $i S_1 S_2$ and use the remaining thirteen generators with $J'=S_1 J$. These preserve each eigenspace, $J'$ commutes with the restricted generators and $(J')^2=-I$. With projection $\Pi_\pm$, the form on projected inputs is $\langle Jv,S_1 S_A\Pi_\pm w\rangle$. Summing squared moduli over both signs gives half the sum for subsets obtained by adding either index 1 or index 2 to $A$. Average over distinguished pairs. Each length-$l$ subset contains exactly one of the pair with probability $l(15-l)/105$. After cancelling the common half and multiplying by 105 this gives
$$
4(14X+26Y)\le36W+44R_4(P).
$$
* Take eigenspaces of $S_1$ and use $\Gamma_j=iS_2S_j$ for the remaining thirteen indices $j\ne1,2$, with $J'=S_2J$. These again preserve each space, with the same commuting and square properties. The products $S_2\Gamma_A$ at lengths zero and one cover all singletons excluding 1, up to phases. At lengths two and three they cover all triples excluding 1. The second term from $\Pi_\pm$ appends index 1. Summing over signs, cancelling the common half and summing over the fifteen choices of 1 gives
$$
4(14X+2Y)\le12W+4R_4(P).
$$
Both splittings have equal halves because a generator interchanges the eigenspaces. Adding gives $7(X+Y)\le3(W+R_4(P))$, proving (2) by (3).

## 4. A finite exterior certificate

On the third exterior power set
$$
G=\sum_{a<b}\sum_i S_i^{(a)}S_i^{(b)},\quad A=G+5I,\qquad
C_I(v_1\wedge v_2\wedge v_3)=\sum_{\rm cyclic}\beta_I(v_1,v_2)v_3,\qquad
N_l=\sum_{|I|=l} C_I^\dagger C_I\quad(l=1,2).
$$
We use the following exact finite assertions:
$$
A^2=14A+2(N_1+N_2),\qquad 1000A-140N_1+134N_2\succeq0. \tag{5}
$$

Here is the reduction checked in [verify.py](verify.py). Any unitary which conjugates the generators by a real orthogonal change of coordinates preserves $G$ and $N_l$ under its exterior action. Indeed it preserves $J$ up to phase by the scalar commutant, and conjugates length-$l$ products by the exterior power of the coordinate change, by antisymmetrization. Thus the contraction maps transform by unitary changes of the index and output spaces. In particular independent single-bit $Z$ rotations preserve these operators, rotating the corresponding $X,Y$ pairs. Hence counts of ones in each bit among the three labels give simultaneous invariant blocks, by the distinct rotation characters.

Conjugation by a generator flips a chosen bit up to signs, so counts 3 and 2 may be changed to 0 and 1. Adjacent bit swaps with sign $(-1)^{ab}$ on bits $a,b$ interchange the corresponding two generator pairs and preserve all others. This follows on basis labels because the sign ratio on flipping either bit is the other bit's $Z$ sign. We need only a representative with $h$ low bits of count 1 and all others zero. Its triples are the partitions of the $h$ bits into three distinct labels, allowing an empty label. For $h=2,\ldots,7$ the sizes are $1,4,13,40,121,364$ respectively, each with multiplicity $128\binom7h$. Together they account for $\binom{128}3=341376$ columns.

The checker constructs $G$ both by bit transfers and by signed expansion of all permutations using the [parent Pauli routines](../verify.py). It computes the restricted Gram matrices from the contraction rows indexed by a subset and a surviving label, cancelling a constant phase per form. It checks the first identity entrywise and uses integer fraction-free symmetric elimination on the second matrix, requiring positive pivots or identically zero remaining rows at zero pivots. This proves (5) on all blocks.

Let $\psi$ be the unit determinant of the range of $P$ and put
$$
p=10-T+u^2=\delta+2(u^2-1),\qquad e=p-0.14X+0.134Y .
$$
Direct and exchange terms give $\langle A\rangle=p/2$, and $\langle N_1\rangle=X/2,\ \langle N_2\rangle=Y/2$ by alternation. Thus $e\ge0$ and $\|A\psi\|^2=7p+X+Y$.

Write $B=B(P)$ and let $M=PBP$ on the range have eigenvalues $b_1\le b_2\le b_3$ of sum $u^2$ and magnitudes at most $u$. Choose a unit eigenvector $v$ for $b_1$, and set
$$
z=1+b_1,\quad t=\delta+W/8-\langle v,E_+v\rangle,\quad V=\langle v,\Phi_3(\widetilde P)v\rangle.
$$
By (3), $t\ge0$ and $0\le V\le W$. The squared leakage $L=3u^2-\sum b_i^2$ satisfies
$$
L\le 1.75p+(X+Y)/4+\operatorname{tr}(M P E P). \tag{6}
$$
Indeed the single replacements in $A\psi$ have coefficient matrix $(I-P)(B-\Phi(P))P$, as in [Section 5 of the six-qubit proof](../six-61/proof.md). For a replacement $v_j\mapsto w$ the direct term from the pair with $v_l$ is $\langle w,S_i v_j\rangle\langle v_l,S_i v_l\rangle$ and the exchange term subtracts $\langle w,S_i v_l\rangle\langle v_l,S_i v_j\rangle$. The replacement determinants are orthonormal. Write this matrix as $2(I-P)BP+(I-P)EP$. The first block without its factor two has squared norm $L$ by $B^2=u^2I$. Also $\Re\operatorname{tr}(PBE)=0$ since moving $\Phi$ across the trace and using $\Phi(PB)=2BP-\Phi(P)B$ gives $\Re\operatorname{tr}(PB\Phi(P))=u^2$. Expanding the squared norm and dropping the last block's square proves (6).

Positivity in (3) bounds the trace in (6) by either of
$$
u(\delta+W/4),\qquad
b_1\delta+(u-b_1)t+(u+b_1)(W-V)/8 . \tag{7}
$$
For the second, keep the $v$ diagonal entry exactly and bound both positive operators on its complement using $|b_i|\le u$.

## 5. Scalar comparison

If $F(P)\le0$ the test is complete. Otherwise set
$$
C=f-F(P)=\tfrac{c+d}2\delta+\tfrac{c-d}2 p-J_0 Q-K_1 X+K_2 Y+K_3 W,\qquad
D_* = C-2sc(\delta+W/8-t)-sK_2Y .
$$
We prove
$$
D_*\ge 2s(c-d)z. \tag{8}
$$
All decimal bounds below are rational. For clarity we detail the comparison rule used in the checker. In any linear expression in $(\delta,e,X,Y,W,Q)$ replace $p$ by $e+0.14X-0.134Y$. If the coefficients of $X,Y$ are both at least $-\lambda$, replace their terms by
$$
-\lambda(24\delta+6W-6Q)/7
$$
using (2). Replace any resulting term $qQ$ by $\min(q,0)\delta/2$. All remaining variables are nonnegative.

For $C$ use $\lambda=0.0432$. The bounds in Section 2 give
$$
0.470\delta+0.372e+0.0574W\le C<f<0.16952.
$$
Thus $\delta/0.361+e/0.456+W/2.96<1$. From $2(u^2-1)=p-\delta$ and $X+Y\le(24\delta+6W)/7$ we have $0.85<u<1.12$ by checking the three intercepts and zero. Define
$$
h_0=\frac{2-u^2(u-1)}{2(u+1)},\qquad
R=(1.75-h_0)p+(X+Y)/4 .
$$
We have $0.36<h_0<0.59$. Using the same comparison rule gives the following three inequalities:
$$
\begin{aligned}
8C &\ge R+(1.12+h_0)\delta+1.12W/4,\\
D_* &\ge0,\\
D_* &\ge 0.088\left(R+(h_0-0.5)\delta+2.12t+0.62W/8\right).
\end{aligned} \tag{9}
$$
Use $\lambda=0.545,0.053,0.053$ respectively on the differences. The extra $t$ coefficient in the last difference is positive since $2sc>0.088(2.12)$. All comparisons are affine in each parameter separately, so the checker tests the Section 2 interval endpoints and both endpoints for $h_0$.

If $z\le0$, (8) follows immediately. For $z>0$ put $w=\min(z,0.5)$. The ordered list $(-1+w,u^2-u+1-w,u)$ has the same sum and more extreme endpoints than the three eigenvalues. The middle entry is at most $u$ because $w\ge (u-1)^2$ when the list is ordered this way. To justify this last condition when $w=z$, use $b_1=u^2-b_2-b_3\ge u^2-2u$. For $w=0.5$ it follows from the bounds on $u$. Majorization and expansion give
$$
L\ge2u^2-(-1+w)^2-(u^2-u+1-w)^2
=h_0(p-\delta)+(4+2u(u-1)-2w)w.
$$
The last coefficient is at least $2.745$. For $z\ge0.5$, (6), the first bound in (7) and (9) would give $2.745/2\le8C<8(0.16952)$, impossible. For $0<z<0.5$, use the second bound in (7) with $b_1<-0.5$ and $u+b_1\ge0$ to get
$$
2.745z\le R+(h_0-0.5)\delta+2.12t+0.62W/8 .
$$
Since $2s(c-d)<0.241<0.088(2.745)$, (9) proves (8).

## 6. Finishing the kernel test

Take $D=P-svv^\dagger$. For $r=vv^\dagger$, $T(r)=U(r)\le1$, $R_1(r)=R_2(r)=0$, and $R_3(r)\ge0$. The $J_0$ contribution to $F(D)-F(P)$ is nonpositive since $R_0(r)\le\langle v,\widetilde P v\rangle$ and $s<1$. The $K_1$ contribution is nonpositive as well. For the $K_2$ contribution use $\langle v,\Phi_2(\widetilde P)v\rangle\le Y/2$ since the alternating matrices count the first row again in their first column. Subtract the zero path value from (1), using $\langle v,\Phi(P)v\rangle=4-b_1-\langle v,Ev\rangle$. This yields
$$
F(D)\le -C+2s(c-d)z+2s\left(c(\delta+W/8-t)+(K_3-c/8)V+K_2Y/2\right).
$$
Since $K_3<c/8$, (8) gives $F(D)\le0$. Its trace is $3-s$, completing the proof.

## 7. Independent graph check and scope

The checker enumerates all triples by sorted pairwise distances. After matching the labels and flipping the majority bit to zero at each coordinate, the number of ones unique to each vertex is determined by the three distances, so these classify the orbits. For $H_y=(14-y)I-2\,\mathrm{Adj}$ on the full cube there is just one negative eigenvalue. The Walsh basis gives the entries of $128 H_y^{-1}$ at distance $d$ as
$$
\sum_{i=0}^d\sum_{j=0}^{7-d}
\frac{(-1)^i\binom di\binom{7-d}j}{4(i+j)-y}.
$$
Jacobi's complementary minor identity makes the determinant of the surviving principal submatrix equal to $\det H_y$ times the inverse minor on the deleted labels. By interlacing the surviving submatrix has at most one negative eigenvalue. The three-by-three determinant signs at both endpoints therefore decide positive definiteness. Exactly 2688 path deletions among 23 classes of triples reach the specified interval.

The dimension-specific identities in (3) and (5) limit this proof. It establishes one further cutoff and leaves the unrestricted Schmidt-number conjecture open.

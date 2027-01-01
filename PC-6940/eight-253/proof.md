# Eight qubits and a three-dimensional kernel

Eric·zhou (hustibpe) · Physics Commons PC-6940 · Partial result for expert review

## 1. Result and inverse test

For the conjecture of [Goel et al., Eq. (7)](https://arxiv.org/html/2608.02439v1) we obtain
$$
M(8,253)=1+2\mu(8,253)=17-y,\qquad
0.128080650933<y<0.128080650934.
$$
Here $M$ is the maximum witness at Schmidt number at most 253 and $\mu$ the largest induced adjacency radius on 253 vertices of the eight-cube. An optimal graph deletes a three-vertex path. The [earlier upper bound (5)](../three-quarters/seven-eighths.md) gives about 16.93080 at $\rho=3/256$. The value above is about 16.87192.

The proof uses the two inequalities **before** summation in [the transfer supplement, Eq. (2)](../seven-125/transfer/README.md), applied both to the kernel projection and to a second, unequally weighted matrix. A separate fourth-moment estimate bounds a compression of the deficit operator at every register size. Two polynomial identities and ten lists of nonnegative rational multipliers finish the proof.

Use the [seven-qubit notation](../seven-125/proof.md) with seventeen Hermitian anticommuting generators on $\mathbb C^{256}$, namely all $Z$ and the $X,Y$ pairs with lower $Z$ tails. Write $S_I$ for increasing products and let $J$ be conjugation followed by the product of the eight imaginary generators. Thus $J^2=I$ and $J$ commutes with the generators. Set
$$
\begin{aligned}
\widetilde D&=JDJ^{-1},\quad
\Phi_j(D)=\sum_{|I|=j}S_ID S_I^\dagger,\quad
R_j(D)=\operatorname{tr}(D\Phi_j(\widetilde D)),\\
\Phi&=\Phi_1,\quad B(D)=\sum_i\operatorname{tr}(DS_i)S_i,\quad
T(D)=\operatorname{tr}(D\Phi(D)),\quad U(D)=\operatorname{tr}(DB(D)),\\
\delta(D)&=(\operatorname{tr}D)^2+\operatorname{tr}(D^2)-T(D)-U(D),\\
E(D)&=(\operatorname{tr}D)I+D-\Phi(D)-B(D).
\end{aligned}
$$
All forms here are on Hermitian matrices. The maps defining them are self-adjoint in the real trace pairing. In particular $\delta(D)=\operatorname{tr}(DE(D))$.

For an arbitrary pure coefficient matrix $Z$ of rank at most 253 choose a rank-three projection $P$ into its right kernel. It suffices to exhibit a Hermitian $D=PDP$ of nonzero trace with
$$
F(D)=256\langle D,(\mathcal L-yI_{\rm op})^{-1}D\rangle_F\le0,\qquad
\mathcal L=17I_{\rm op}-\Phi.
$$
Indeed the even Hermitian monomials $i^j S_I$ of length $2j$ form an orthogonal basis by their distinct signs under conjugation and have $\mathcal L$ eigenvalues $4j$. Writing subscripts for the components, $\langle D,Z\rangle_F=0$ gives
$$
\|D_0\|_F^2\|Z_0\|_F^2\le
\left(\sum_{j>0}\frac{\|D_j\|_F^2}{4j-y}\right)
\left(\sum_{j>0}(4j-y)\|Z_j\|_F^2\right).
$$
The first factor is at most $\|D_0\|_F^2/y$. Hence the normalized witness $\langle Z,\Phi(Z)\rangle_F/\|Z\|_F^2$ is at most $17-y$. This uses vectorization with a transpose on the second register. Linearity handles mixtures.

For $x=17-4j$ write $L_r(x)$ for the degree-$r$ elementary symmetric sum on seventeen signs of sum $x$. Set $L_0=1,L_1=x$ and $(r+1)L_{r+1}=xL_r-(18-r)L_{r-1}$. Define coefficients by the nine equations
$$
\frac{256}{4j-y}=256a[j=0]+b+cx+256d[j=8]+(-1)^j\sum_{r=0}^4 k_r L_r(x),\qquad 0\le j\le8 .
$$
As tilde has sign $(-1)^j$ and length sixteen spans the generators, this gives
$$
F(D)=a(\operatorname{tr}D)^2+b\operatorname{tr}(D^2)+cT(D)+dU(D)+\sum_{r=0}^4 k_r R_r(D). \tag{1}
$$

For the diagonal path on binary labels $0,1,2$ with weights $1-s,1,1$, tilde moves the support to antipodes at distance at least six. Thus all five overlaps in (1) vanish. Parity and adjacency give $T=11-10s+s^2$, $U=(1+s)^2$. Put
$$
f=9a+3b+11c+d,\qquad g=-6a-2b-10c+2d,\qquad h=a+b+c+d .
$$
Use the root $4fh-g^2=0$ in the stated interval and $s=-g/(2h)$. The determinant signs are negative then positive. The checker verifies on the interval $0<f<0.221$, $h>0$ and strict bounds between each of the following integers and its successor for $10^7(c,d,k_0,k_1,k_2,k_3,k_4,s)$:
$$
(14650328,3378716,-1360517,303327,479236,10255,-613561,1401063).
$$
These checks are linear after clearing positive denominators, using all 512 corners of the nine inverse fractions. The minimized path form $f+gs+hs^2$ is strictly increasing in $y$ by evaluating the two forms at the later minimizer, proving uniqueness.

For these path weights $D$, $(\mathcal L-yI_{\rm op})^{-1}D$ is a nonzero diagonal matrix. It vanishes at the center by stationarity in $s$ and on the leaves by symmetry and $F(D)=0$. Compression to the other vertices gives an eigenvector of $\Phi$ of eigenvalue $17-y$. The diagonal action is identity plus twice adjacency. This proves attainment, and all graph competitors are feasible diagonal tests.

## 2. Deficit and trace estimates

Abbreviate $B=B(P)$, $E=E(P)$, $\delta=\delta(P)$ and $u=\sqrt{U(P)}$. For any unit $v$ in the range, put $r=vv^\dagger$, $H=1-U(r)$, $\eta=\langle v,Ev\rangle$. We claim
$$
0\le H\le 0.75\delta,\qquad -0.113\delta\le\eta\le1.113\delta,\qquad
\delta-2\eta+2H\ge0. \tag{2}
$$
This step holds at every register size. For any vector $w$, $q(w)=\|w\|^4-\sum_i(w^\dagger S_iw)^2\ge0$ since a real unit combination of the generators squares to identity. For a circular complex Gaussian with covariance $D\ge0$ its mean is $\delta(D)$ by the two Gaussian pairings.

For nonnegative $x,y$ average $q(\sqrt{x}v+\sqrt{y}\,\omega)$ over unit $\omega$ in the two-dimensional orthogonal complement within the range. Circular invariance gives a nonnegative form $Hx^2+Lxy+Ky^2$, so $K\ge0$ and $L\ge-2\sqrt{HK}$. Averaging next over independent squared Gaussian radii of dimensions one and two with scales $\alpha,\beta$ gives
$$
\delta(\alpha r+\beta(P-r))=2H\alpha^2+2L\alpha\beta+6K\beta^2 .
$$
Consequently $\eta=2H+L$, $\delta=2H+2L+6K$, $\delta-2\eta+2H=6K$ and $\delta\ge 4H/3$ by completing the square. For $\eta+0.113\delta$ and $1.113\delta-\eta$ the coefficient of $L$ is positive. Substitution of $-2\sqrt{HK}$ yields quadratic forms in $\sqrt H,\sqrt K$ with positive diagonals and determinant $8(0.113)(1.113)-1>0$. This proves (2).

Let $b_1\le b_2\le b_3$ be the eigenvalues of $M=PBP$ on the range, of sum $u^2$ and absolute values at most $u$ since $B^2=u^2I$. Now choose $v$ at $b_1$. In the eigenbasis, the three diagonal entries of $E$ sum to $\delta$ and the total magnitude of their negative parts is at most $0.113\delta$ by (2), using the upper bound on the remaining entry when two are negative. Thus
$$
\operatorname{tr}(MPEP)\le 1.226u\delta,\qquad
\operatorname{tr}(MPEP)\le u(1.226\delta-\eta)+b_1\eta . \tag{3}
$$

## 3. Two applications of the transfer

Write $(O,R,X,Y,W)=(R_0,R_1,R_2,R_3,R_4)(P)$ and $V=\langle v,\Phi_4(\widetilde P)v\rangle$. For symmetric frequencies of $\sum S_i\otimes S_i$ the lengths $0,1,4,5,8$ have eigenvalues $17,-15,9,-7,1$. Contracting identity plus swap times identity minus this operator against $D$ on the second slot gives
$$
E(D)=(\Phi_1(\widetilde D)-\widetilde D)/8+
(\Phi_5(\widetilde D)-\Phi_4(\widetilde D))/16 .
$$
Indeed the normalized coefficient matrices are $S_I U_J/16$ with $J=U_J K$ as in the [transfer supplement](../seven-125/transfer/README.md). The multipliers are twice one minus the eigenvalue on symmetric vectors and zero on alternating ones. Hence
$$
Z_5=R_5(P)=16\delta+W+2O-2R,\qquad
t=\delta+W/16+O/8-\eta-V/16\ge0 .
$$
The last assertion follows by tracing $(2\Phi_1+\Phi_5)(\widetilde P)/16$ against $P-r$ and adding $(O-\langle v,\widetilde P v\rangle)/8$.

Define three linear expressions in $A,L,\gamma$ with $X,Y$ fixed,
$$
\mathcal T(A,L,\gamma)=
\left(L,\ \tfrac37(52A+60L)-\gamma(30X+42Y),\
\tfrac37(13A+5L)-\gamma(15X+3Y)\right).
$$
Equation (2) of the [transfer supplement](../seven-125/transfer/README.md) at $n=8$ gives $\mathcal T(W,Z_5,1)\ge0$ componentwise. This result depends on [the six-qubit two-vector inequality](../six-61/proof.md).

Next set $q=1/5$ independently of the final test weight $s$ and put
$$
W'=W-(2q-q^2)V,\quad Z'=16(\delta-2q\eta+2q^2H)+W'+2O-2(1-q)^2R.
$$
Then $\mathcal T(W',Z',1-q)\ge0$. Indeed use the same transfer for $P-qr$. Each overlap is the sum of squared entries of the corresponding bilinear forms in a basis starting at $v$, with a factor $1-q$ for each occurrence of the first index. Lengths two and three are alternating, so their overlaps are at least $(1-q)X,(1-q)Y$. Length four is at most $W'$ since its first diagonal squared contribution is at most $V$. Length zero is at most $O$, length one at least $(1-q)^2R$. The deficit expands to $\delta-2q\eta+2q^2H$, proving the assertion.

## 4. Exterior estimates

On the third exterior power let $A=5I+\sum_{a<b}\sum_i S_i^{(a)}S_i^{(b)}$ and for $j=2,3$ use
$$
C_I(w_1\wedge w_2\wedge w_3)=\sum_{\rm cyclic}\langle Jw_1,S_I w_2\rangle w_3,\qquad
N_j=\sum_{|I|=j} C_I^\dagger C_I .
$$
For the unit determinant $\psi$ of the range of $P$, write $p=10-T(P)+u^2=\delta+2(u^2-1)$. We have
$$
\langle A\rangle=p/2,\quad \langle N_2\rangle=X/2,\quad\langle N_3\rangle=Y/2,\quad
\|A\psi\|^2=7p+(X+Y)/2 .
$$
The first three are the direct and exchange calculation and the two occurrences of each alternating entry. The last is [Eq. (4) of the transfer supplement](../seven-125/transfer/README.md) since only the two frequencies $13,-11$ have nonzero correction and $128/256=1/2$.

We need both
$$
p+Y/20\ge0,\qquad e=p-0.06X+0.063Y\ge0 . \tag{4}
$$
For the Hermitian operators $D_1=20A+N_3$ and $D_2=1000A-60N_2+63N_3$ the [checker](verify.py) proves the respective annihilating polynomials
$$
\begin{aligned}
P_1(x)&=x(x-20)(x-280)(x-412)(x-462),\\
P_2(x)&=x(x-1260)(x-1560)(x-14000)(x-14146)(x^2-15396x+166400).
\end{aligned}
$$
All roots are nonnegative, proving (4) by taking expectations.

Here are the symmetries justifying the finite checks. As in [Section 4 of the seven-qubit proof](../seven-125/proof.md), a unitary conjugating the generator list by a real orthogonal transformation preserves $A,N_j$ under its exterior action. The antiunitary is preserved up to phase by the scalar commutant, and the products at each length transform by the corresponding exterior power by antisymmetrization. Independent single-bit $Z$ rotations therefore give blocks classified by the counts of ones in each bit among the three labels. Generator flips reduce counts three and two to zero and one. Adjacent bit swaps with phase $(-1)^{ab}$ on bits $a,b$ interchange the two corresponding generator pairs and preserve the rest. Thus it suffices to consider blocks with count one on the low $h$ bits and zero elsewhere. Their triples partition those bits into three distinct labels, allowing one empty label. The block multiplicities are $256\binom8h$ for $2\le h\le8$.

The checker builds the **whole** matrix of each representative block using [two constructions of the Pauli action](../verify.py) and the signed contraction rows. A common phase per form cancels from its Gram matrix. For a polynomial in the matrix, it suffices to test one column per sorted triple of label sizes. Indeed permutations of the active bits act transitively on partitions with given sizes, up to signs including the wedge ordering. This leaves 32 representative columns over the seven blocks. All multiplications use integers.

Single replacements in $A\psi$ have coefficient matrix $(I-P)(B-\Phi(P))P$ by direct and exchange contributions. As in [the seven-qubit leakage estimate](../seven-125/proof.md), write it as $2(I-P)BP+(I-P)EP$. The cancellation $\Re\operatorname{tr}(PBE)=0$ follows from $\Phi(PB)=2BP-\Phi(P)B$ and self-adjointness of $\Phi$. Expanding the squared norm, dropping the second block's square and using the full determinant norm gives
$$
L=3u^2-\sum b_i^2\le1.75p+(X+Y)/8+\operatorname{tr}(MPEP). \tag{5}
$$

## 5. Rational comparisons

If $F(P)\le0$ use $P$. Otherwise set
$$
\begin{aligned}
C&=f-F(P)=\tfrac{c+d}2\delta+\tfrac{c-d}2p-k_0O-k_1R-k_2X-k_3Y-k_4W,\\
C_*&=C-2s(c\eta-k_4 V-k_0 O)+s^2(c+d)H,\\
L_a&=(1.75-a)p+(X+Y)/8+(a+1.226\cdot1.15)\delta .
\end{aligned}
$$
Here the subscript $a$ of $L_a$ is an auxiliary real parameter unrelated to the inverse coefficient. The ten comparisons used below say the following expressions are nonnegative, in the displayed order:
$$
C,\quad 2.5C+p-\delta,\quad 2.5C+\delta-p,\quad C_*,
$$
and for $a=0.35,0.60$ in turn,
$$
6C-L_a,\qquad
C_*-0.116(L_a+(b-1.15)\eta)\quad (b=-1.15,-0.5).
\tag{6}
$$
The last three comparisons extend throughout both parameter intervals by separate affinity.

For reproducibility, the [integer numerator lists](verify.py) named **multipliers** use denominator $10^8$ and these twelve nonnegative rows numbered from zero:
$$
\begin{gathered}
\mathcal T(W,Z_5,1),\quad W-V,\quad 0.75\delta-H,\quad
1.113\delta-\eta,\quad \eta+0.113\delta,\quad \delta-2\eta+2H,\\
\mathcal T(W',Z',1-q),\quad p+Y/20 .
\end{gathered}
$$
Each triple supplies three consecutive rows. Substitute $p=e+0.06X-0.063Y$ and $\eta=\delta+W/16+O/8-t-V/16$. In each comparison subtract the indicated nonnegative combination of the rows. For the positive $s^2(c+d)H$ term first lower bound $s^2$ by the square of its lower endpoint. The checker verifies that every remaining coefficient of
$$
(\delta,X,Y,W,O,R,t,H,V,e)
$$
exceeds $0.00035$ at all 256 parameter vertices of Section 1. The lower expressions are affine in each parameter separately and all ten variables are nonnegative. This proves the comparisons without any assumption on the numerical search for multipliers.

## 6. Selecting the test

Since $C<f<0.221$, the first comparisons give $|p-\delta|\le2.5C$ and hence $0.85<u<1.15$. Put
$$
h_0=\frac{2-u^2(u-1)}{2(u+1)},\qquad z=1+b_1 .
$$
We have $0.35<h_0<0.60$. We claim $2s(c-d)z\le C_*$. This follows from (6) if $z\le0$. Otherwise take $w=\min(z,0.5)$. The ordered list $(-1+w,u^2-u+1-w,u)$ majorizes the eigenvalues by its more extreme endpoints. Indeed $w\ge(u-1)^2$ since $b_1\ge u^2-2u$ and $u$ is in the stated interval. Therefore
$$
L\ge 2u^2-(-1+w)^2-(u^2-u+1-w)^2
=h_0(p-\delta)+(4+2u(u-1)-2w)w.
$$
The last coefficient is at least $2.745$. If $z\ge0.5$, (3) and (5) give $2.745/2\le L_{h_0}\le6C<6(0.221)$, impossible. Otherwise $-1.15<b_1<-0.5$. The second bound in (3) uses $1.226\delta-\eta\ge0$, so
$$
2.745z\le L_{h_0}+(b_1-1.15)\eta .
$$
This proves the claim by (6) and $2s(c-d)<0.116(2.745)$.

Finally take $D=P-sr$. Subtract the zero path form from (1). The $T,U$ cross terms use $\langle v,\Phi(P)v\rangle=4-b_1-\eta$, $\langle v,Bv\rangle=b_1$ and $T(r)=U(r)=1-H$. Each positive-coefficient overlap $R_1,R_2,R_3$ decreases or stays constant by the entry weights. For the other two overlaps the increase in their signed terms is at most $-2s(k_0O+k_4V)$ by dropping the nonpositive quadratic terms and bounding the first diagonal of $\widetilde P$ by $O$. We get
$$
F(P-sr)\le 2s(c-d)z-C_*\le0 .
$$
The trace is $3-s$, completing the upper bound for arbitrary complex coefficient matrices.

## 7. Graph verification and limitations

The independent graph check uses [the complementary minor test](../seven-125/proof.md) on $(16-y)I-2\,\mathrm{Adj}$, whose full-cube spectrum has just one negative value. The Walsh expansion of its inverse times 256 at distance $d$ is
$$
\sum_{i=0}^d\sum_{j=0}^{8-d}\frac{(-1)^i\binom di\binom{8-d}j}{4(i+j)-y}.
$$
The complementary minor identity and interlacing decide positive definiteness on surviving labels by the sign of the inverse determinant on the three deleted labels. Sorted distances determine the orbit, since after flipping each majority bit to zero the three individual bit counts are recovered by half the sum of incident distances minus half the opposite distance. The checker covers 32 classes and finds exactly 7168 path deletions in the top interval.

These arguments leave the general conjecture open. At nine qubits the additional alternating frequency $-19$ contributes to the determinant norm and the two polynomials of Section 4 have only been certified for eight qubits.

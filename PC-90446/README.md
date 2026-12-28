# PC-90446 · Five outcomes of rank two are impossible

[Physics Commons](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90446) · [Problem proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/3537) · [Research log](log.md)

**Theorem (partial result).** Four projective measurements on $\mathbb C^{10}$, each with five rank-two outcomes, cannot be algebraically fourfold unbiased. All four measurements are unrestricted. This leaves the general existence question open.

The proof uses a common system of real coordinates for three quaternionic transition matrices. Repeated indices in a cubic moment identity constrain which coordinates can interact. For five outcomes, a regular pentagon forces connectivity, and the resulting graph on at most four vertices is impossible.

## 1. Reduction at one outcome

We use [Designolle and Farkas, Definition 1](https://arxiv.org/abs/2609.20728) and the local reduction of [Titov, §3 of the proof for #4029](https://github.com/DTitovAI/physics-commons-research/blob/0b703eeb376765f5082c4ed144eb2c57084382eb/pc-90446-fourfold/proof.md). The quaternionic interpretation follows [Zhang and Cui, §1 of #9080](https://github.com/DelicateNorman/pc-90446/blob/fb7873116d2b2f81ef240a1ababbd2b5123244d5/submission/proof.md), who exclude four outcomes at rank two. We give the details for general n at rank two.

Fix one outcome A of the first measurement, and any outcomes $B_i,C_j,D_k$ of the other three. For any ordering $P,Q,R,S$ of these four projections, the hypothesis is
$$
P(QRS+QSR+RQS+RSQ+SQR+SRQ)P=6P/n^3 .
$$
Summing out settings gives $P(QR+RQ)P=2P/n^2$ and $PQP=P/n$. Let $V_A$ be an isometry onto A's range and set $V_E=\sqrt n E V_A$ for every outcome E of the last three measurements. These are isometries and $V_A^*V_E=cI$ with $c=1/\sqrt n$. For a selected triple write
$$
U=\sqrt n V_{B_i}^*V_{C_j}=cI+isX,\quad
V=\sqrt n V_{C_j}^*V_{D_k}=cI+isY,\quad
W=\sqrt n V_{D_k}^*V_{B_i}=cI+isZ ,
\qquad s=\sqrt{1-c^2}.
$$
Indeed the pair relation gives unitarity and the triples through A give Hermitian parts $cI$, so $X,Y,Z$ are Hermitian involutions. Compressing the fourfold relation at A gives $\operatorname{Re}(UV+VW+WU)=3c^2I$, while the remaining triple gives $\operatorname{Re}(UVW)=cI$, with $\operatorname{Re}$ denoting Hermitian part. Expanding,
$$
\{X,Y\}+\{Y,Z\}+\{Z,X\}=0,\qquad (XYZ-ZYX)/(2i)=(c/s)I.
$$
Multiply the second by X and take traces. Cyclicity gives $\operatorname{tr}X=0$, and likewise for Y and Z. Thus $iX,iY,iZ$ are imaginary units in the same quaternion algebra of scalar real matrices plus traceless skew-Hermitian two-by-two matrices. Use an oriented orthonormal imaginary basis with multiplication $uv=-u\cdot v+u\times v$. For the respective unit vectors $\xi_{ij},\eta_{jk},\theta_{ki}$ we have
$$
\xi_{ij}\cdot\eta_{jk}+\eta_{jk}\cdot\theta_{ki}+\theta_{ki}\cdot\xi_{ij}=0,\qquad
|\det(\xi_{ij},\eta_{jk},\theta_{ki})|=1/\sqrt{n-1}.
\tag{1}
$$
In fact the real part of the product of the three imaginary units is $c/s$.

## 2. Simultaneous real coordinates

Assemble the **unscaled** overlap matrices $L=(V_{B_i}^*V_{C_j})_{ij}$, M from C to D in the same convention, and N from D to B. They are quaternionic unitaries with $LMN=I$ by completeness. Each has real part $J/n$ (J is all ones) and all row and column sums one, since in each setting $\sum_E V_E=\sqrt n V_A$. On the real zero-sum coordinates, using real orthonormal bases in the three copies, they therefore give purely imaginary quaternionic unitaries $L_0,M_0,N_0$ of size $m=n-1$, with $L_0M_0=N_0^*$.

**Lemma.** One can choose a single real orthonormal basis in each of the three zero-sum spaces making all three restricted matrices diagonal.

First, the three real coefficient matrices $H_a$ of a purely imaginary quaternionic unitary in the imaginary basis admit a simultaneous real singular value decomposition with signed entries. Both $H_a H_b^t$ and $H_a^t H_b$ are symmetric by the imaginary parts of the two unitarity identities. Put a nonzero member in ordinary singular value form S. For every other member K in these coordinates, $SK^t=KS$ and $SK=K^t S$, so K commutes with $S^2$. On a positive singular value block the remaining members are symmetric and commute, hence can be orthogonally diagonalized together. On the zero block repeat with the remaining members. The resulting quaternionic diagonal entries are imaginary units.

Apply this separately to $L_0$ and $M_0$. At their common space C, group the right singular directions of $L_0$ by the **unoriented line** u of their imaginary diagonal entry, with projections $E_u$. Likewise group the left singular directions of $M_0$ by lines v, with projections $F_v$. Then $E_uF_v=0$ unless $u\perp v$. Indeed in the two outer singular bases each entry of $L_0M_0$ is the product of the corresponding imaginary units times the real overlap of the intermediate directions. Its real part vanishes.

For distinct lines u and w, at most one line v is perpendicular to both. Hence at most one summand in $\sum_v E_uF_vE_w=E_uE_w=0$ can be nonzero. All vanish. Thus the two projection families commute. Choose a common eigenbasis at C. Within each line group absorb diagonal signs in its outer real basis, then transport the change of basis to that outer space. This diagonalizes both matrices and thus also $N_0$. This proves the lemma.

Write B,C,D for the resulting real $n\times m$ column frames orthogonal to the all-ones vector. Their columns are orthonormal. The imaginary parts of L,M,N are respectively
$$
\ell_{ij}=\sum_p B_{ip}C_{jp}x_p,\qquad
h_{jk}=\sum_q C_{jq}D_{kq}y_q,\qquad
g_{ki}=\sum_r D_{kr}B_{ir}z_r .
$$
Here $(x_p,y_p,z_p)$ are orthonormal triads of the same orientation, since $x_py_pz_p=1$ in the quaternions. Each entry vector is the corresponding vector in (1) times the same positive factor $s/\sqrt n$.

## 3. Constraints from repeated indices

For any frame B define $T^B_{pqr}=\sum_i B_{ip}B_{iq}B_{ir}$, symmetric in all three indices. Multiply the dot-sum in (1), using $\ell,h,g$, by $B_{ip}C_{jq}D_{kr}$ and sum over $i,j,k$. Orthogonality gives
$$
(x_p\cdot y_r)T^C_{pqr}+(y_q\cdot z_p)T^D_{pqr}+(z_r\cdot x_q)T^B_{pqr}=0 .
\tag{2}
$$
For distinct modes p and r, let R have the axes of triad r as columns in triad p's coordinates. It is a proper rotation. Applying (2) at $(p,p,r),(p,r,p),(r,p,p)$ yields the coefficient matrix on $(T^C_{ppr},T^D_{ppr},T^B_{ppr})$
$$
\begin{pmatrix}
 R_{12}&0&R_{13}\\
 0&R_{32}&R_{31}\\
 R_{21}&R_{23}&0
\end{pmatrix}.
$$
Write the rotation as conjugation by a unit quaternion $(d,a,b,c)$, using scalar part d (equivalently the cosine of half the angle and the rotation axis times the sine of half the angle). Its off-diagonal entries in cyclic order are $2(ab-cd),2(bc-ad),2(ca-bd)$ with the opposite entries obtained by changing the minus signs to plus. The determinant above expands to
$$
-16\big(a^2b^2c^2+d^2(a^2b^2+b^2c^2+c^2a^2)\big).
$$
If it vanishes, at most two quaternion coordinates are nonzero. Thus R preserves some coordinate line. With d nonzero it rotates about a coordinate axis or is identity. With d zero it is a half-turn about an axis in a coordinate plane and preserves the normal line. The same argument applies with p and r reversed.

Call the ordered triple of unoriented axis lines the type of a mode. Two distinct types can share at most one line in the same position, since two would force the third. When only the x line is shared, R has a non-diagonal orthogonal block on coordinates 2 and 3, so $R_{23},R_{32}$ are nonzero and all other off-diagonal entries vanish. The displayed matrix forces $T^D_{ppr}=T^D_{rrp}=0$. Cyclically, sharing only y forces both B moments to vanish, and sharing only z forces both C moments to vanish.

## 4. Five rows force connectivity

For a frame B put an edge between p and r if either $T^B_{ppr}$ or $T^B_{rrp}$ is nonzero. We now set $n=5$. This graph on four modes must be connected, independently of the measurements.

Suppose a component S has size one or two, as must occur if disconnected. For each $p\in S$ the entrywise square of column p lies in the span of the constant column and the columns in S, by the definition of the graph. Moreover the row sums of squares on S are constant. Indeed their coefficient on a column outside S vanishes, and on a column inside S it equals the corresponding coefficient for the sum over all modes, since the complementary squares have zero such coefficient. The full row sums are $4/5$ because $BB^t=I-J/5$. Hence each restricted row has squared length $|S|/5$.

One column of constant magnitude cannot have zero sum on five rows. For two columns, multiply their row pairs by $\sqrt{5/2}$ and regard them as five complex numbers $w_i$ on the unit circle. Centering and column orthonormality give $\sum_i w_i=\sum_i w_i^2=0$. The first two elementary symmetric functions vanish. The third and fourth are the conjugates of the second and first times the product of all five, so also vanish. The five points therefore form a regular pentagon, the roots of $X^5-\prod_i w_i$.

On this pentagon the square of the first coordinate cannot be in the span of the constant and the two coordinates. Indeed $(\operatorname{Re}w_i)^2=(w_i^2+2+\bar w_i^2)/4$ has a nonzero second Fourier harmonic orthogonal to that span. This contradicts the square condition. The same connectivity conclusion holds for C and D.

## 5. Incompatible colors

Merge modes of identical type. On the resulting types put an edge whenever two types share a line in the same position, coloring it by that position x, y or z. By Section 3, the connected D graph projects into the graph with x edges deleted, allowing edges inside a type to collapse. Likewise the B and C graphs give connectivity after deleting y and z respectively.

Every triangle is monochromatic. Two equal colors force the third by transitivity. If there were three different colors, the three shared lines would be mutually perpendicular, since each pair occurs in one triad. Then each vertex would have the same three labeled lines, contrary to distinct types.

With $k\ge2$ types and e edges, connectivity after deleting each color requires $2e\ge3(k-1)$ by summing the three edge counts. For two types this is impossible. For three it forces a triangle, which is monochromatic. For four it forces at least five edges. In a four-vertex graph with five or six edges all edges are linked through triangles sharing edges, so all have one color. Deleting it contradicts connectivity.

Finally, with just one type all nonzero entries $\ell_{ij},h_{jk},g_{ki}$ are along three fixed perpendicular axes. Their unit directions have absolute determinant one, contradicting $1/\sqrt{4}=1/2$ in (1). This completes the proof.

## Reproduction and scope

The proof is analytic. Run `python -I check.py` with Python 3.10+ and compare [check_output.txt](check_output.txt). The script checks the determinant by polynomial interpolation on a seven-point grid per variable (degree at most six in each), the pentagon harmonic in the fifth cyclotomic ring, and all absent-or-three-color edge assignments on two to four vertices. A separate rational example checks all 64 contractions in (2) with orthogonal columns rescaled by their squared norms. These are supplementary checks. There is no official checker. The conclusion does not decide whether fourfold unbiased measurements exist for larger outcome counts or higher ranks.

Eric·zhou | hustibpe | hov31653-boop. AI-assisted research with OpenAI Codex (GPT-6). Text and data CC BY 4.0, original code Apache-2.0.

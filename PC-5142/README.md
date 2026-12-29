# PC-5142 · Strong unextendibility for a family of Zauner triples in dimension ten

Eric·zhou · hustibpe · [Physics Commons](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5142)

## Result and limits

Take the two-circulant family $G_{10}^{(1)}(a)$ of [Lampio, Szöllősi and Östergård, §5, p. 9][L] and the associated Zauner triples specified below, with $|a|=1$. I prove the following **partial result**.

* Outside a set of at most **32,560 algebraic parameter values**, no unit vector is unbiased to all three bases. In particular this excludes every transcendental parameter.
* The exclusion also holds for **every Gaussian rational unit phase** $a\in\mathbb Q(i)$, and for every root of unity of order dividing $20\cdot19^e$ for some $e\ge0$. More generally it suffices that $a$ reduce to a twentieth root of unity at some place above 19.

The bound counts parameter values, with no quotient by equivalence. It bounds a candidate exceptional set. I do not assert there are actual exceptions. This does not determine $N(10)$ or settle unrestricted quartets.

[Yang, Liu, Li and Deng][Y] treat product triples and the standard–Fourier pair. [Yu, #3423][H] proves a matching theorem for two incident transitions with special cross ratios and explicitly distinguishes the Zauner family in [L]. Each of the two transitions from the identity below has a fifth-root cross ratio and a minus-one cross ratio. Thus neither is admissible in that matching theorem. The method here builds on symmetry-reduced rank tests as in [Y, §2.6] and [H]. The new ingredients are an exchange-odd calculation without the phase square roots, a degree bound in the family parameter, and a finite-field test uniform on a norm-one residue group.

## 1. The triple

Let $\omega$ be a primitive fifth root of unity and $F_{kj}=\omega^{-kj}/\sqrt5$ for indices modulo five. With $t=a\omega^k$, set

$$
 P_k=1+t+t^2+it^3-it^4,\qquad Q_k=1+it-it^2-t^3+it^4,\qquad
 R_k=\overline{P_k},\quad S_k=\overline{Q_k}.
$$

Use $t^{-1}$ and $-i$ for conjugation of the displayed coefficients when doing Laurent polynomial arithmetic. Direct multiplication gives $P_kR_k+Q_kS_k=10$. With coordinates grouped into pairs by mode $k$, put

$$
 D_k=\frac1{\sqrt{10}}\begin{pmatrix}P_k&Q_k\\ S_k&-R_k\end{pmatrix},\qquad
 H_k=\frac1{\sqrt2}\begin{pmatrix}1&r_k\\1&-r_k\end{pmatrix}.
$$

Choose $|r_k|=1$ with $P_kQ_k+r_k^2R_kS_k=0$. When the products vanish the phase $r_k$ is arbitrary. Let $D,H$ be the corresponding direct sums, and let $T$ apply $F$ separately to the two strings of length five.

Our bases are $I,U=HT,V=HDT$. Both $H_k$ and $H_kD_k$ are flat unitaries, the latter by the phase equation applied to the first column. Thus $U,V$ are flat, with opposite row ratios between the two columns of each two-by-two factor. This gives the claimed minus-one cross ratio, and varying the mode and Fourier column gives a primitive fifth root. Also $U^*V=T^*DT$ is precisely the normalized block circulant of [L] under this indexing. Indeed its two top circulants have first rows given by the coefficients of $P,Q$ at $t=a\omega^k$ including the powers of $a$, divided by $\sqrt{10}$. The lower blocks are the adjoint of the second and the negative adjoint of the first. All entries have modulus $1/\sqrt{10}$.

## 2. Necessary bilinear equations

For a putative common unbiased vector, write its coordinates after applying $H^*$ as $X_k=(x_k,y_k)$, and put $Z_k=(\bar y_k,-\bar x_k)$. Treat the two ten-component strings $X,Z$ as independent in polynomial identities. The zeroth and first components of $Z_k$ will be denoted $Z_{k,0},Z_{k,1}$. A superscript $\tau$ interchanges the strings, without conjugating coefficients. Let

$$
 N_k=y_kZ_{k,0}-x_kZ_{k,1},\qquad
 C_k=R_k S_k x_k Z_{k,0}+P_k Q_k y_k Z_{k,1}.
$$

Unbiasedness to $I$ gives $N_k=1/5$ and $C_k=0$. Indeed equality of the two intensities gives $x_k\bar y_k+r_k^2 y_k\bar x_k=0$, which can be multiplied by $R_kS_k$ without division. The bilinear equations used are $N_k-N_0$ for $1\le k\le4$ and all five $C_k$. The first four are skew under exchange and the next five symmetric.

For each of $U,V$, respectively, use the following ordered pairs of linear forms on a two-vector $b$:

$$
 (L_k(b),M_k(b))=(b_0,b_1)
 \quad\text{or}\quad
 (R_k b_0+Q_k b_1,\ S_k b_0-P_k b_1).
$$

In the second case these are the rows of $\sqrt{10}D_k^*$. For either choice define

$$
 q_d=\sum_{k-l=d} L_k(X_k)M_l(Z_l),\quad d\in\mathbb Z/5.
$$

In the first case $M_l(Z_l)=-\overline{L_l(X_l)}$, and in the second it equals $+\overline{L_l(X_l)}$. In both cases $L_l(Z_l)$ is the opposite sign times $\overline{M_l(X_l)}$. Thus uniform intensities after inverse Fourier transformation of each component force $q_d=q_d^\tau=0$ for $d\ne0$, by taking the nonconstant Fourier coefficients. Equal total intensities of the two components give $q_0+q_0^\tau=0$. All the equations and their exchanges therefore vanish. This use of the two strings avoids making any algebraic choice of $r_k$.

## 3. The finite matrix

Assign mode weights $k$ to both coordinates of $X_k$ and $-k$ to those of $Z_k$, modulo five. Use the exchange-odd part of bidegree $(3,3)$ and weight zero. Its basis consists of

$$
 X^u Z^v-X^v Z^u,\quad u<v,\quad |u|=|v|=3,\quad
 \mathrm{wt}(u)=\mathrm{wt}(v)
$$

where the weights on the two index multisets are computed with the same positive convention before subtraction. There are 220 triples with repetitions and 44 per weight by cyclic translation. The dimension is $5\binom{44}{2}=4730$.

For each equation $f$ of weight $d$, take $g=X^m Z^n f$ with degree-two index multisets $m,n$ and weight difference $-d$. Enter the coefficients of $g-g^\tau$ as a row. The rows use the following rules.

* For each of the four skew norm differences take $m\le n$. For each of the five symmetric $C_k$ and both symmetric zero-frequency equations take $m<n$. There are 55 degree-two multisets, 11 per weight, hence respectively 330 and 275 rows per equation.
* For each of the two bases and each $d=1,2,3,4$ take $q_d$ and all 605 ordered multipliers of opposite weight. Exchanged equations give the same row span because one can also exchange the multiplier.

This gives $4(330)+7(275)+8(605)=8085$ rows. **Full column rank suffices** since then the skew weight-zero polynomial $N_0^3$ is a linear combination of the rows. On a common unbiased vector it would vanish, contradicting $N_0^3=1/125$.

## 4. Specialization in characteristic 19

Work in $K=\mathbb F_{19}[i]$, $i^2=-1$, with conjugation $i\mapsto-i$. Use $\omega=2+4i$ of order five. For each $a=1,-1,i,-i$ the rank is **4730**. The program [check.py](check.py) verifies these four ranks. Here is the reduction it uses to do the linear algebra over the prime field.

Put $c=1+6i$, so $c\bar c=-1$. Make the same invertible substitution in each block of both strings, taking a new two-vector $b$ to

$$
 (b_0+i b_1,\ c(b_0-i b_1)).
$$

It respects weights and exchange. Norm differences only acquire a common determinant factor. Divide the transformed $C_k$ by $ic$ to get coefficients in the prime field, since the numerator is $R_kS_k(b_0+i b_1)(b'_0+i b'_1)+P_kQ_kc^2(b_0-i b_1)(b'_0-i b'_1)$ and $c\bar c=-1$.

For each pair of transformed forms the second row is a fixed multiple of the coefficientwise conjugate of the first. The multiplier is $c$ for $U$ and $-c$ for $V$. Suppress this common factor. The resulting $q_d$ has terms $B_k(X_k)\overline B_l(Z_l)$ where $B_k$ denotes the transformed first row and the bar acts only on coefficients. Its coefficient conjugate is the exchange of the resulting $q_{-d}$. Therefore at $d=0$ use just the real part. For $d=1,2$ use both real and imaginary parts. This is an invertible change of spanning rows over $K$ after exchanging the opposite-weight multipliers and accounting for the sign of skew projection. The resulting matrix is over $\mathbb F_{19}$, whose rank is unchanged by scalar extension.

The norm-one subgroup in $K^\times$ has order 20 and consists of the four tested phases times the five powers of $\omega$. Multiplication of $a$ by $\omega$ merely relabels the modes cyclically, preserving weight differences, and replacing $\omega$ by another primitive fifth root permutes modes and nonzero weights. For the norm differences, a change of reference mode preserves their span. Either embedding of $i$ is covered by field conjugation. Thus the matrix has full rank at every such residue.

If $a$ is algebraic and reduces to a twentieth root at a place over 19, extend that place to include $i,\omega$. In the original Laurent matrix every entry is integral there and a maximal minor is a unit. This lifts full rank to characteristic zero. In particular 19 is inert in $\mathbb Q(i)$, so a norm-one Gaussian rational has valuation zero there and reduces into the norm-one subgroup. Also the 19-power part of a root of unity disappears on reduction. This proves the stated arithmetic exclusions.

## 5. A uniform finite exceptional set

The original $V$ equations contain $R_k S_l$ and $-Q_k P_l$, reaching exponents $-8$ and $8$, respectively. The $C_k$ equations have the same range. Counting the unscaled widths therefore gives $16(5\cdot275+275+4\cdot605)=65{,}120$. I use the following change of variables suggested in the [review of #11325](https://github.com/OpenRSI-Foundation/physics-commons/issues/11325#issuecomment-8162284094) to improve the count.

In the formal polynomial matrix of §3, substitute

$$
 X_k=(x_k,a^{-4}y_k),\qquad Z_k=(Z_{k,0},a^{-4}Z_{k,1})
$$

with the symbols on the right now formal variables. This operation is invertible for every $a\ne0$. It commutes with exchange, preserves the mode weights, and multiplies each skew basis element by a single power of $a$, since its two monomials contain the same total number of second components. It therefore acts by an invertible diagonal column scaling. The physical conjugacy relation need not be imposed on the new formal variables.

The two coefficients in each transformed $V$ form are now drawn from $R,S,a^{-4}Q,-a^{-4}P$, all supported in $[-4,0]$. Their products are supported in $[-8,0]$. The two terms of $C_k$ have coefficients $R_kS_k$ and $a^{-8}P_kQ_k$, also supported in $[-8,0]$. Every norm difference and every $U$ equation acquires only the factor $a^{-4}$.

| Equation | Rows | Exponents before the multiplier | Width at most |
|---|---:|---:|---:|
| Norm differences | 1,320 | $-4$ | 0 |
| $C_k$ | 1,375 | $[-8,0]$ | 8 |
| $U$ | 2,695 | $-4$ | 0 |
| $V$ | 2,695 | $[-8,0]$ | 8 |

If the multiplier $X^m Z^n$ contains $s$ second components, it shifts the entire row by $-4s$, including the exchanged term. This preserves the width. Multiplying each row by a power of $a$ that moves its lower endpoint to zero gives a polynomial matrix of the same rank at every nonzero parameter. At $a=1$ these scalings are the identity. By §4 some maximal minor is nonzero modulo 19 there, so the corresponding determinant over $\mathbb Q(i,\omega)$ is a nonzero polynomial. Its degree is at most the sum of the degree bounds of its selected rows, and hence at most

$$
 8\big(5\cdot275+275+4\cdot605\big)=8(1375+2695)=32{,}560.
$$

Every common unbiased vector forces rank deficiency by §3, hence a zero of this polynomial. Its roots are algebraic and there are at most 32,560 distinct roots. This bound does not require any candidate root to yield an actual extension.

## Reproduction and credit

For §5 the main program enumerates all row multipliers and sums upper bounds on Laurent widths before and after scaling. The second program interpolates the bilinear generators over all 40 nonzero elements of $\mathbb F_{41}$ to check their exponent ranges. Even the coarse post-scaling interval $[-16,8]$ has width below 40, so these exponents are distinct modulo 40. The interpolation checks the formulas in one field. The characteristic-zero bound follows from the support argument above.

Run **python check.py** with NumPy. See [check_output.txt](check_output.txt) and [research log](log.md). An optional second test, **python crosscheck.py**, constructs the matrix of §3 directly over $\mathbb F_{41}$ with $i=9,\omega=10$ and no quadratic-field substitution. It uses the same rank routine. See [second output](crosscheck_output.txt). The computation is modular Gaussian elimination. The script uses binary64 arrays for small integers. Reduced entries are between 0 and 18 in the main test (40 in the second test), and dense products have inner dimension at most 96, so each sum of absolute products is at most $96\cdot18^2=31104$ in the main test and $96\cdot40^2=153600$ in the second. This is well within exact integer range. In the floor reductions, a nonintegral quotient is at least $1/41$ from an integer, and exact integer quotients are representable. The code checks every selected pivot-block inverse. Scalar Gaussian arithmetic uses only small integer additions and products.

* [Lampio, Szöllősi and Östergård, The quaternary complex Hadamard matrices of orders 10, 12, and 14][L]. See the two-circulant family and attribution to Zauner on p. 9.
* [Yang, Liu, Li and Deng, No complete set of mutually unbiased bases in dimension ten contains the Fourier pair or three product bases][Y]. See the product-triple exclusions and rank method.
* [Huai-Ming Yu, Physics Commons #3423](https://github.com/OpenRSI-Foundation/physics-commons/issues/3423) and [pinned materials][H]. See the matching theorem and its scope discussion.

OpenAI Codex assisted with research, proof, code and writing. Text and results are CC BY 4.0. Code is Apache-2.0.

[L]: https://arxiv.org/pdf/1204.5164
[Y]: https://arxiv.org/pdf/2611.21188v2
[H]: https://github.com/hmyuuu/OP/tree/56caa6bf2e77430b526abd3ea5bdbc4e574a92f5/problems/PC-005142-mub-d10-nonfourier-obstructions

# Two frequency comparisons in arbitrary dimension

Eric·zhou (hustibpe) · Supplement to [PC-6940, seven qubits](../proof.md)

## 1. A transfer valid at every rank

Let $n\ge6$, $d=2^n$, $m=2n+1$, and use the Pauli generators and increasing products in [the seven-qubit proof](../proof.md), now with $n$ bits. Put $H=\sum S_i\otimes S_i$, **without** transposition, and let $\Pi_x$ be its spectral projector at $x$, zero if absent. For any nonzero positive semidefinite matrix $D$ of rank $r$ set
$$
p_x=\operatorname{tr}((D\otimes D)\Pi_x),\qquad
K_{n,r}=\frac{r-1}{2(r+1)}
\,\frac{26(n-3)(n-4)}{(n+6)(n+7)} .
$$
Then
$$
p_{13}+p_{-11}\le K_{n,r}(p_9+p_{-7}). \tag{1}
$$
In particular $K_{6,3}=1/4$, $K_{7,3}=3/7$, $K_{8,3}=13/21$. These are spectral weights of the same two-copy operator used to evaluate the witness by $\operatorname{tr}((D\otimes D)H\,\mathrm{swap})$. The comparison also applies to a weighted positive kernel test. Below we give *two* refinements before summation, then an independent identity for all the higher alternating frequencies on triples.

Let $J=U_J K$ denote conjugation followed by the product of the $n$ imaginary generators. Then $JS_i=(-1)^n S_iJ$, $J^2=(-1)^{n(n+1)/2}I$. For an arbitrary list $v_1,\dots,v_r$ with $D=\sum v_i v_i^\dagger$, define
$$
R_j=\sum_{|A|=j}\sum_{a,b}|\langle Jv_a,S_Av_b\rangle|^2.
$$
The normalized coefficient matrices $S_AU_J/\sqrt d$, $|A|\le n$, form an orthonormal eigenbasis for $H$ by the conjugation signs and dimension count. The eigenvalue at length $j$ is $(-1)^{n+j}(m-2j)$. Thus $R_j=d\,p_{(-1)^{n+j}(m-2j)}$ by contracting with the list. Swap has sign $(-1)^{n(n+1)/2+nj+j(j-1)/2}$ by transposition. In particular the symmetric frequencies are $1\bmod8$ and alternating ones are $5\bmod8$.

Write $l=n-6$. For length $l,l+1,l+2,l+3$ the frequencies are respectively $13,-11,9,-7$. Prove (1) for lists of length $r$, allowing dependent columns. For $r=1$ alternation suffices. For $n=6$ the [two-vector inequality](../../six-61/proof.md) bounds the first two squared norms by one sixth the sum of the other two. Its determinant and rotation argument applies to arbitrary pairs by homogeneity of the wedge calculations and the absence of any normalization in those identities. Restrict the pulled-back forms on $\mathbb C^r$ to a uniform orthonormal two-frame. The alternating and symmetric squared norms average with factors $2/[r(r-1)]$ and $6/[r(r+1)]$ by the respective dimension ratios. This gives $(r-1)/(2(r+1))$ as claimed.

## 2. Two restrictions and their iteration

For $n\ge7$ and any $j$ with $0\le j<n$ write
$$
A_j=j(m-j)R_j+(j+1)(m-j-1)R_{j+1},\qquad
B_j=(m-j)R_j+(j+1)R_{j+1}.
$$
In the induction we obtain both
$$
A_l\le K_{n-1,r}A_{l+2},\qquad B_l\le K_{n-1,r}B_{l+2}. \tag{2}
$$
We detail the signs because they change with parity. Any reduced system of $2n-1$ Hermitian anticommuting involutions in dimension $2^{n-1}$ is equivalent to the Pauli system up to unitary and common generator sign. Indeed the even products give a full matrix basis with identical multiplication table, and the volume product is scalar. The antiunitary with the required generator signs is unique up to phase by the scalar commutant. All the squared norms are therefore unchanged by the choice of model.

* For a distinguished pair $1,2$ split by $i S_1S_2$. Both eigenspaces have dimension $d/2$ as $S_1$ exchanges them. On each use the other generators and $J'=S_1J$. This preserves the space and has the required sign $(-1)^{n-1}$ and square $(-1)^{(n-1)n/2}I$. Apply the preceding dimension's inequality on the projected lists. Summing the projected squared forms over both signs replaces a product $S_A$ from the other generators by half the sum of squares for the two products obtained by adjoining one of 1 and 2. Indeed the form is $\langle Jv,S_1 S_A(I\pm i S_1 S_2)w/2\rangle$. Summing over unordered pairs counts a length-$j$ subset $j(m-j)$ times. This proves the first part of (2).
* Split next by $S_1$, with $S_2$ exchanging the two halves. For $a\notin\{1,2\}$ take $\Gamma_a=\sqrt{-1}\, S_2 S_a$. Use $J'=J$ for even $n$ and $J'=S_2J$ for odd $n$. In both cases $J'$ preserves the two spaces and has the required sign and square. Before applying $(I\pm S_1)/2$ on the right, the projected forms involve $\Gamma_A$ for even $n$ and $S_2\Gamma_A$ for odd $n$. For $j=l$ or $l+2$ we have $j\equiv n\bmod2$. At input lengths $j-1,j$ these products, up to phase, are exactly the length-$j$ products excluding 1, once each. The shorter inputs supply those containing 2, the longer those omitting it. Summing squared moduli over signs also includes the products with 1 appended, all with the common factor one half. Sum over the $m$ choices of 1 to get the second part of (2).

Now $A_j+B_j=(j+1)(m-j)(R_j+R_{j+1})$. Hence the factor at this step is
$$
\frac{(l+3)(m-l-2)}{(l+1)(m-l)}
=\frac{(n-3)(n+5)}{(n-5)(n+7)} .
$$
Its product from 7 through $n$ gives the factor multiplying $(r-1)/(2(r+1))$ in (1). Choosing a rank decomposition gives the stated result for every $D$.

## 3. An exterior identity covering all alternating frequencies

Here $P$ has rank three, $D=P$ in the spectral weights, and $\psi$ is its unit determinant. On the third tensor power let $H_{ab}$ act on slots $a,b$ as $H$ and put $G=H_{12}+H_{13}+H_{23}$, $A=G+5I$. Then
$$
A^2-14A=\sum_{a<b}(H_{ab}-5I)(H_{ab}+3I). \tag{3}
$$
Indeed $\{H_{12},H_{13}\}=2H_{23}$ by anticommutation on the shared slot, and likewise for the other pairs. On the alternating cube each summand has nonnegative quadratic form because the pair frequencies are $5\bmod8$. The full sum preserves the cube. The reduced density on any two slots of $\psi$ is the projector on the alternating square of the range divided by three. Therefore, writing $T=\operatorname{tr}(P\Phi(P))$, $U=\sum_i(\operatorname{tr}PS_i)^2$, one gets
$$
\|A\psi\|^2=7(10-T+U)+
\sum_{x\equiv5\bmod8}(x-5)(x+3)p_x . \tag{4}
$$
Here $\langle G\rangle=(U-T)/2$ by direct and exchange terms. This holds for any number of bits with a rank-three projection.

For $6\le n\le8$ the only nonzero coefficients among the allowed alternating frequencies are at $13,-11$ and both equal 128. Thus (1) and (4) imply
$$
\|(I-P)(B(P)-\Phi(P))P\|_F^2
\le 7(10-T+U)+128K_{n,3}(p_9+p_{-7}) .
$$
The left side is the part of $\|A\psi\|^2$ on single replacements as in [Section 4](../proof.md). In particular (4) recovers the expectation of the quadratic identities of the six- and seven-qubit proofs. Even the operator identities follow by contracting each normalized alternating basis vector in a pair of slots. On the alternating cube the sum over the three pairs of its projectors compresses to $2C_I^\dagger C_I/d$ since the two orders in the pair give equal signed terms and the normalized determinant has six terms. Here $C_I$ is contraction by $\langle Jv,S_Iw\rangle$ with cyclic signs as in the seven-qubit proof. The separate positivity certificates used there and in six qubits still require their own justification.

For $n\ge9$ equation (4) retains further terms, starting with $-19$ at nine bits and also $21$ at ten bits. Inequality (1) controls only the indicated pair. The general conjecture and the cutoff $k=2^n-3$ for $n\ge8$ are left open by this argument.

## 4. Reproduction

Run `python -I verify.py` here with Python 3.10 or later, retaining the [Pauli routines](../../verify.py). The exact checks include the recurrence and signs from 6 through 100 bits, counts for the two product lengths in the second splitting through 10 bits, and 30 sample lists and 15 determinant identities at 6 through 10 bits. These finite checks illustrate the formulas. The proof for arbitrary dimensions is analytic.

[Exact sample checks](verify.py) · [Output](check_output.txt) · [PC-6940](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6940) · [Source conjecture](https://arxiv.org/html/2608.02439v1)

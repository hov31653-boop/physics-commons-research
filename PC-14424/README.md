# PC-14424 · Odd-prime certificates for Paley II interferometers

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14424) · [Research log](log.md) · [Checks](check_output.txt)

**Partial result.** Let $q=p^f\equiv1\pmod4$ be an odd prime power and let $P$ be the Paley type II Hadamard matrix of order $2(q+1)$ in the convention below.

1. If $(q+1)/2=\ell^e$ is a power of an odd prime, a four-by-four quotient computes $\operatorname{per}P\bmod\ell$. In particular the permanent is nonzero if 3 is a quadratic nonresidue modulo $\ell$, or if $-2$ is a nonresidue modulo $\ell$. Direct certificates below include orders 1348, 2188 and 2308.
2. For **every** such q, without the prime-power condition on $(q+1)/2$, the doubled matrix $H_2\otimes P$ has permanent $64\bmod p$ in the given convention. The same holds with independently chosen translation-invariant conference cores in the two block columns, as specified in Section 3.

Thus the one-boson-per-output probability is positive in these cases. Arbitrary row and column permutations preserve the permanent, and sign changes only affect its sign. The nonvanishing conclusion applies to equivalent interferometers. The general Wang question and the exact dyadic valuations are unresolved by these results.

[Wang's problem on Minc's list, maintained by Yair Lavi](https://yair-lavi.com/mincs-list/problem-5/index.html) reports a characteristic-prime congruence for Paley **type I**, and results for orders below 512 and binary expansions with at most six zeros. The present calculations concern type II and its doubles. For context the [order-512 example in AlexisFimeyer's repository](https://github.com/AlexisFimeyer/wanless-counterexample) concerns the stronger valuation question. We make no claim on that matrix.

## 1. Matrices and fixed matchings

Let $\chi$ denote the quadratic character on $\mathbb F_q$, extended by zero at zero. Index the projective line by the representatives $(x,1)$ and $(1,0)$ at infinity. Put $C_{uv}=\chi(\det(u,v))$. This is symmetric since $\chi(-1)=1$. Its finite part has entries $\chi(x-y)$ and its border consists of ones except for the zero diagonal. In particular $C^2=qI$. For distinct finite rows x and y, the finite inner product is $-1$ because $z\mapsto(x-z)/(y-z)$ runs bijectively over the field minus 1 when $z\ne y$. The border adds one. Orthogonality with the border row follows by summing the character.

Use the convention
$$
P=D(C),\qquad
D(A)=\begin{pmatrix} A+I&A-I\\ A-I&-A-I\end{pmatrix}.
$$
Squaring gives $P^2=2(q+1)I$ and all entries are signs. Changing projective representatives conjugates C by a diagonal sign matrix, which conjugates P by the duplicated sign matrix and preserves its permanent exactly.

**Fixed matching rule.** Suppose a finite group of odd prime-power order acts on rows and columns, preserving entries. Its action on permutation terms partitions the permanent sum into orbits. Modulo the underlying prime only fixed bijections contribute, since every other orbit has size divisible by that prime and constant weight. Such bijections are equivariant. If the points on each side consist of fixed points and free orbits, with matching counts, fixed points match fixed points and free orbits match free orbits. For sign entries the resulting sum is
$$
\operatorname{per}(\text{fixed submatrix})\ \operatorname{per}(\text{free quotient}),
$$
where the empty permanent is one. The free quotient entry is the sum from one chosen source point over the target orbit. Indeed each target point determines exactly one equivariant matching of these two free orbits, and all its entries have the same sign. The orbit size is odd, so the product is that sign. Choices on different source orbits are independent.

## 2. A nonsplit torus acting on the undoubled type II matrix

View $\mathbb F_{q^2}$ as a two-dimensional space over $\mathbb F_q$. Multiplication by a norm-one element has determinant one. The norm-one subgroup is cyclic of order $q+1$ by cyclicity of the finite-field multiplicative group. Let G be its subgroup of odd order $m=(q+1)/2=\ell^e$. An element fixing a projective point must be a scalar, hence $1$ or $-1$ by the norm condition. Only 1 lies in G. There are two free orbits. Choose a vector on each and transport it around by G to obtain representatives. This makes C invariant under ordinary permutations, with no signs in the group action.

Let Q be the two-by-two orbit row-sum matrix for C. Symmetry and equal orbit sizes make Q symmetric. Restriction to the orbit-constant subspace gives $Q^2=qI$. Its diagonal entries are even (one zero and $m-1$ signs), and its off-diagonal b is odd, hence nonzero. Consequently
$$
Q=\begin{pmatrix}a&b\\ b&-a\end{pmatrix},
\qquad a^2+b^2=q,\qquad a\text{ even}.
$$
Both copies in P carry the same action. The identity blocks give identity matrices in the quotient. Therefore
$$
\begin{aligned}
\operatorname{per}P
&\equiv\operatorname{per} D(Q)\\
&=8\big((1+a^2)b^2-2a^2\big)\\
&\equiv-8\big(a^4+4a^2+1\big)\pmod\ell .
\end{aligned}
$$
The middle equality is expansion of a four-by-four permanent, checked independently by interpolation. The last line uses $q\equiv-1\bmod\ell$.

Vanishing would require $(a^2+2)^2=3\bmod\ell$. If $t^2=3$ and $a^2=t-2$, then $(t-1)^2=-2a^2$. Since $a=0$ cannot solve the original congruence, $-2$ must also be a square. These are sufficient nonvanishing tests when either required square is absent. In particular, $\ell\equiv 5,7\pmod{12}$ works by the quadratic character of 3. The tests need not decide every case.

| q | Order | $\ell$ | a | b | Permanent modulo $\ell$ |
|---:|---:|---:|---:|---:|---:|
| 673 | 1348 | 337 | −12 | −23 | 18 |
| 1093 | 2188 | 547 | −2 | −33 | 283 |
| 1153 | 2308 | 577 | −8 | 33 | 373 |

These entries use actual orbit sums in the script, without requiring a choice among abstract representations as two squares. Each listed order exceeds 512 and has at least seven zeros in binary. At $q=5$ the residue modulo 3 vanishes, while the exact permanent is $-46080$. A zero residue supplies no evidence of exact suppression.

## 3. Doubles and independent block columns

Use the original affine representatives. Let $P_i=D(C_i)$ for $i=1,2$, where each $C_i$ is a symmetric conference matrix of order $q+1$ with squared matrix $qI$, zero diagonal, off-diagonal signs, all-one border off the diagonal and finite part invariant under the same simultaneous additive translations of the field. Both can be C. The row sums in the finite part are zero by orthogonality with the border. Form
$$
K=\begin{pmatrix}P_1&P_2\\ P_1&-P_2\end{pmatrix}.
$$
Block multiplication gives $KK^t=4(q+1)I$. When $P_1=P_2=P$, this is $H_2\otimes P$ for the standard two-by-two sign Hadamard.

Translations form a p-group acting on each copy with infinity fixed and the finite field regular. In each $P_i$ both the fixed submatrix and the free quotient are
$$
T=D([0])=\begin{pmatrix}1&-1\\-1&-1\end{pmatrix}.
$$
The single matrix test would give zero because $\operatorname{per}T=0$. In K each factor of the fixed matching rule becomes $H_2\otimes T$, whose permanent is 8. Thus $\operatorname{per}K\equiv8^2=64\bmod p$, nonzero for every odd p.

This supplies infinitely many examples outside the binary condition quoted above. Take $q=5^{2^j}$, so $q\equiv1\bmod 2^{j+2}$ by repeated squaring. Then $4(q+1)\equiv8\bmod 2^{j+4}$, giving an unbounded number of zero bits.

## Reproduction

Run `python -I check.py` with Python 3.10+. The script checks the quotient polynomial on a five-by-five interpolation grid (each degree at most four), constructs norm-one orbits for six prime q values, and independently computes the full permanents at orders 12 and 20 by inclusion-exclusion. At order 24 it explicitly enumerates the free equivariant matchings and includes the fixed factor. The large examples use residues only. No official checker is available.

Eric·zhou | hustibpe | hov31653-boop. AI-assisted research with OpenAI Codex (GPT-6). Text and data CC BY 4.0, original code Apache-2.0.

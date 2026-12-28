# PC-840 · One order-five subsquare constrains both quantum mates

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-840) · [Original question](https://github.com/OpenRSI-Foundation/physics-commons/issues/82) · [Research log](log.md)

**Partial result.** Suppose an order-ten quantum Latin square A has five rows and five columns whose intersection uses only a five-dimensional subspace. For every rank-one quantum Latin square B orthogonal to A, the following bounds hold. Cardinality counts distinct rays, so changing a cell by a phase has no effect.

| Assumption on A | Maximum multiplicity in B | Minimum cardinality of B |
|---|---:|---:|
| Quantum, with the indicated subsquare | 6 | 21 |
| Classical, with the indicated subsquare | 5 | 25 |
| Classical as above, and some ray occurs five times in B | 5 | 26 |

In the classical case, cardinality 25 requires all multiplicities to be four. Each fivefold ray forces two singleton rays, with squared overlaps $1/4$ with it and with each other. In a proposed triple these conclusions apply to **each** of the two remaining squares independently. Thus, for example, a classical square with this subsquare cannot occur in a triple containing a second square of cardinality below 25, even if the third is unrestricted.

This concerns a single half-order subsquare. [Titov, #515](https://github.com/DTitovAI/physics-commons-research/blob/4e7a690a1d55e64f94831ab0dd5a567b9aa6b8e9/pc-840-quantum-latin-subsquares/proof.md) uses product-basis completeness for a shared subsquare and excludes the aligned order-three pair of [Han et al.](https://arxiv.org/abs/2507.20154). We use the same projector method, with a half-integral identity and a multiplicity argument. The unrestricted question discussed by [Ball and Simoens, §5](https://arxiv.org/abs/2607.12933) remains open. No existence of mates or sharpness of the bounds is claimed.

## 1. Four identical frame sums

Let $P_s$ project onto the ray in B at cell s. Split rows and columns into two halves, labeled 0 and 1, with the given block at 00. Write $S_{ij}$ for the sum of $P_s$ in quadrant ij. Let T be the five-dimensional space of the subsquare in A. Each of its rows and columns spans T, so the off-diagonal quadrants of A lie in $T^\perp$. Each five-entry arm spans that complement, forcing the opposite quadrant back into T.

Orthogonality means the hundred product vectors form an orthonormal basis. Compress their resolution of the identity to T in the first factor and take the partial trace over that factor. This gives $S_{00}+S_{11}=5I$. Each row half and each column half also gives $5I$ by the Latin condition on B. Hence
$$
 S_{00}=S_{01}=S_{10}=S_{11}=\tfrac52 I . \tag{1}
$$

Fix a unit representative v of a ray of multiplicity m in B. The m rows and m columns containing it are called used. Every other entry in a used row or column is orthogonal to v. In a quadrant with t occurrences, (1) gives
$$
 \sum_{s\text{ in the quadrant with row and column unused}} P_s v
 =(\tfrac52-t)v . \tag{2}
$$
Positivity implies $t\le2$. If a row half had at most one unused row, the sum of projectors on the left would be zero or an orthogonal projection, which cannot have a half-integer eigenvalue. Likewise each column half needs two unused columns. Thus $m\le6$.

## 2. A rank and dual-basis bound

Take one row of B as coordinate rays $e_1,\ldots,e_{10}$. Let $u_1,\ldots,u_l$ be unit representatives of all other distinct rays. Subtracting the coordinate terms from (1) in one quadrant gives
$$
 \sum_j c_j u_j u_j^* = \operatorname{diag}(5/2-t_i) ,
$$
where all counts are integers. This diagonal is invertible, so $l\ge10$. Suppose $l=10$ and take dual vectors $w_j$ with $u_k^*w_j=\delta_{kj}$. For any fixed j, take a row containing $u_j$. Subtract the coordinate projectors from this row's identity and apply it to $w_j$. The result is $E w_j=u_j$ for a diagonal zero-one matrix E, since $u_j$ appears once in that row. On any coordinate i where $u_j$ is nonzero we get $(w_j)_i=(u_j)_i$. Applying the quadrant identity to the same dual vector now gives $c_j=5/2-t_i$, impossible. Thus B has at least 21 rays.

## 3. Classical A supplies a third partition

Now A uses just ten coordinate rays up to a common unitary. Regard its symbols as a third set of labels alongside rows and columns. Each symbol class is a basis in B by product orthogonality. The symbols of A split into two halves of five, with symbol bit equal to the XOR of the row and column bits. Any two of the three labels determine a unique cell. For any choice of two label types the four bit quadrants are therefore the same four cell sets, possibly permuted.

Apply (2) with any two label types. Every half of each type has at least two unused labels, where a label is used when it contains v. For the following count, discard all cells containing v and retain only cells with $P_s v\ne0$. Call these active. All three labels of an active cell are unused. The sum of $P_s v$ over active cells incident to each unused label is v, and over all active cells is $(10-m)v$.

If $m=6$, all six halves have two unused labels each. Choose the three halves with bits 000. Every active cell is counted once or three times when summing over the chosen halves, with triple counting exactly in quadrant 00. Thus $6v=4v+2(5/2-t_{00})v$, impossible for integer $t_{00}$. This gives $m\le5$.

## 4. The fivefold case

Suppose $m=5$. For each label type there are two unused labels in one half and three in the other. Select the half with two, calling those two labels the minority labels. Summing over the six selected labels gives $6v$.

If the three selected bits violate the XOR relation, each active cell uses zero or two minority labels. Let the three vector sums over cells using each specific pair be $a,b,c$. Each of $a+b,b+c,c+a$ equals $2v$, so $a=b=c=v$. This contradicts (2) for any such pair of halves. Therefore the selected bits satisfy XOR, and active cells have either one or three minority labels. Writing L for the vector sum over the latter cells gives
$$
 6v=5v+2L,\qquad L=v/2 .
$$

These latter cells have their labels in a two-by-two-by-two cube. If every two shared some label, their projectors would be pairwise orthogonal, and their sum could not map v to $v/2$. Hence two of them are complementary in the cube. No third is possible since it would agree in at least two labels with one of them, which determines the cell. Call their rays x and y. We have
$$
 (P_x+P_y)v=v/2 .
$$
This forces x and y to be distinct. For two distinct unit rays the eigenvalues on their span are $1\pm|\langle x,y\rangle|$ by the two-column Gram matrix. Thus $|\langle x,y\rangle|=1/2$. Choose phases giving inner product $-1/2$. The unit eigenvector for $1/2$ is then $x+y$ up to phase, so each squared overlap with v is $1/4$.

Any other active cell has one minority label, hence shares that label with one of the two special cells. Its ray is orthogonal to the corresponding special ray and cannot be orthogonal to both because $v\in\operatorname{span}(x,y)$. Consequently x and y cannot recur anywhere, since any recurrence would be active and neither is orthogonal to either. Moreover every other ray nonorthogonal to v and different from v, x and y can only use the three minority labels belonging to one fixed special cell, one per occurrence. As each of these labels is a basis, its multiplicity is at most three.

## 5. Counting distinct rays

Let h count fivefold rays and s count singleton rays among N rays of B. The fivefold rays are pairwise orthogonal by Section 4. Each requires two special singletons. By Bessel's inequality a singleton can serve at most four fivefold rays because each such squared overlap is $1/4$. Hence $2h\le4s$ and
$$
 100\le 5h+s+4(N-h-s)=4N+h-3s\le4N-h/2 .
$$
This proves the claimed cardinality bounds and the equality condition.

## Checks

The proof is analytic. Run `python -I check.py` with Python 3.10+ for [supplementary exact checks](check_output.txt) of the half counts, cube patterns, two-ray Gram calculation and cardinality inequalities. This is a necessary-condition proof. It does not submit a candidate triple to the witness verifier in [#1007](https://github.com/OpenRSI-Foundation/physics-commons/issues/1007).

Eric·zhou | hustibpe | hov31653-boop. AI-assisted research with OpenAI Codex (GPT-6). Text and data CC BY 4.0, original code Apache-2.0.

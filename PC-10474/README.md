# PC-10474 · Degree nine in all dimensions

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10474) · [Bandeira, Doppelbauer and Kunisky (BDK)](https://arxiv.org/abs/2202.13259) · [Earlier solution #3429](https://github.com/OpenRSI-Foundation/physics-commons/issues/3429) · [Earlier proof](https://github.com/hmyuuu/OP/blob/cef121afb893238476f590cadcf22771b23424e4/problems/PC-010474-unitary-pd-mub-bound/proof.md)

**Partial result.** For every integer $d\ge2$, the unitary-group positive-definite bound with polynomials of total degree at most eight or nine equals $d+1$. For $d\ge5$ the monomial double-orbit measure of **every** flat unitary gives a dual certificate through degree nine. The unrestricted continuous-function problem remains open.

The prior solution covers degree seven in all dimensions and degree nine at $d=6$. I use its balanced tensor viewpoint. The new steps reduce all dependence on the flat matrix to one real parameter, compress a 131-dimensional sign test to five smaller tests, and certify every integer dimension by forward differences.

## Why one tensor test suffices

Use BDK's orbit construction and dual criterion (Lemma 2.8, Definition 3.4 and §4.2). Write M for the monomial unitary group, H for a flat unitary and $\mu$ for the distribution of $m_1Hm_2$ with independent Haar monomials. In any unitary representation the average is the compression to M-invariants, extended by zero. In mixed tensors with different numbers of ordinary and conjugate factors the average vanishes by scalar phases. Every balanced tensor of total degree at most nine embeds into
$$
E=(\mathbb C^d)^{\otimes4}\otimes(\overline{\mathbb C^d})^{\otimes4}
$$
by adjoining copies of the invariant identity tensor. Denote the representation by R and the invariant-space projection for M by P. It suffices that $P R(H)P$ be Hermitian and bounded below by $-I/d$.

Indeed a normalized positive-definite polynomial has constant component one and positive semidefinite Fourier coefficients on the nonconstant irreducibles in these mixed tensors. Their traces sum to $h(I)-1$. Thus $0\ge\int h\,d\mu\ge1-(h(I)-1)/d$. For the reverse bound the standard quartic in BDK Eq. (2) is
$$
\frac{d+1}{d-1}\left(\sum_{ij}|U_{ij}|^4-1\right).
$$
It vanishes on flat matrices, takes value $d+1$ at the identity and has mean one. Positivity also follows by viewing the sum minus one as the Hilbert–Schmidt overlap of the traceless diagonal projection with its conjugate under the adjoint action.

## A spanning family with free indices

Call the first four tensor positions positive and the last four negative. Use all partitions x of the eight positions such that every block contains equally many positions of each sign. For each x sum the coordinate tensors with indices equal inside blocks, with **no inequality required between blocks**. Denote this vector by $v_x$. The 131 vectors span $E^M$. Indeed torus invariance requires each index to occur with equal multiplicity on the two sides, and permutation invariance gives orbit sums for exact equality patterns. Subtraction of coarser patterns recovers those sums. Redundancy when $d<4$ is harmless.

The Gram entry is $d^u$ where u counts components of the join of x and y. Put $Z=\sqrt d\,H$ and define
$$
C_{ij}=\#\{\text{positive positions in blocks }i,j\}
-\#\{\text{negative positions in blocks }i,j\}.
$$
Here i indexes x and j indexes y. All row and column sums vanish. Write
$$
S(C)=\sum_{a,b}\prod_{ij} Z_{a_i b_j}^{C_{ij}}
$$
with one free index per block, using conjugation for negative powers. The matrix element of $R(H)$ is $d^{-4}S(C)$. Thus the test matrix for $d(I+dPR(H)P)$ on this spanning family has entries
$$
A_{xy}=d^{u+1}+d^{-2}S(C).
$$

## Only one free parameter

A zero row can be removed at cost of a factor d. A row with one $+1$ and one $-1$ can be removed at the same cost while merging those columns by addition, since $Z^\dagger Z=dI$. The column versions follow from row orthogonality. Each operation preserves zero row and column sums and cannot increase the positive mass, initially at most four.

If reduction stops with a nonempty matrix, every row and column has positive mass at least two, so the only possibility is a two-by-two alternating matrix of twos and minus twos. Its sum is $d^3g$, where
$$
g=d^{-3}\operatorname{tr}((WW^\dagger)^2),\qquad W_{ab}=Z_{ab}^2 .
$$
Since $WW^\dagger$ is positive semidefinite with trace $d^2$, we have $1\le g\le d$. The parameter is unchanged by transposition. Thus every term is real, and swapping x and y preserves the sum. The averaged operator is Hermitian. The matrix A is affine in g, so it suffices to check endpoints. A complete enumeration in [check.py](check.py) yields entries $d^{u+1}+d^{v-2}g^e$ with $2\le v\le8$, $e=0,1$ and $v+e\le8$. Precisely 18 ordered entries depend on g. At either endpoint the degrees in d are at most six.

## Exact positivity certificate

Independent permutations of positive and negative slots and simultaneous exchange of the two halves preserve A. The exchange conjugates the raw sum, which is real. This group has five orbits on partition indices. For one representative of each, restrict A to vectors fixed by its stabilizer. These spaces have dimensions 5, 12, 15, 26 and 16.

No negative eigenvalue can escape. If one exists, a corresponding eigenvector has a nonzero coordinate. Translate it to put that coordinate at the chosen representative of its orbit. Averaging over the stabilizer preserves the eigenvalue and that nonzero coordinate. In the orbit-indicator basis the restricted matrix has entry $\sum_{j\in J}A_{ij}$ for any $i\in I$, where I and J are stabilizer orbits. It is similar to a real symmetric matrix by rescaling the indicators. All eigenvalues are therefore real.

For each restricted n-by-n matrix B, test the coefficients of $\det(I+tB)$. Their nonnegativity is equivalent to absence of a negative eigenvalue, since a negative eigenvalue would give a positive root. The verifier uses the exact recurrence
$$
B_0=I,\qquad c_j=\operatorname{tr}(BB_{j-1})/j,\qquad B_j=c_jI-BB_{j-1}.
$$
These are the elementary symmetric coefficients by Newton's identities. If $B_j=0$ all further coefficients vanish.

At $g=1$ and $g=d$ each coefficient is a polynomial in d of degree at most $6n$. Its values at $5,\ldots,5+6n$ determine it exactly. The verifier computes forward differences up to order $6n$ and checks every $\Delta^i c_j(5)\ge0$. By the Newton expansion
$$
c_j(5+s)=\sum_{i=0}^{6n}\binom{s}{i}\Delta^i c_j(5)
$$
all integer $s\ge0$ follow. This checks 8,030 differences at each endpoint. For $d=2,3,4$ the verifier instead checks the individual pairs $(d,g)=(2,2),(3,1),(4,4)$ realized by the real order-two Hadamard, the order-three Fourier matrix and the real order-four Hadamard, each normalized.

## Reproduction

Run the following with Python 3.10+ and assertions enabled. No external packages or input data are required.

```text
python -I check.py
python -I -B fourier.py
```

[Main output](check_output.txt) · [Fourier audit](fourier_output.txt) · [Log](log.md). The second program independently computes the phase sums at the order-six Fourier matrix by summing over one side and testing zero frequencies on the other. It compares 12,039 ordered entries, covering the rest by transposition. The unrestricted infimum and degree ten or higher are outside this certificate.

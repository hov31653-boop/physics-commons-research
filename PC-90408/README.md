# PC-90408 · At least 1,500 isolated labelled seven-qutrit AME classes

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90408) · [Verification code](check.py) · [Output](check_output.txt) · [Research log](log.md)

**Partial result.** For seven labelled qutrits I obtain two conclusions.

1. One explicit state yields at least **420 additional LU classes**, each isolated in the full AME quotient. Together with the 1,080 classes in [#4698](https://github.com/OpenRSI-Foundation/physics-commons/issues/4698) this gives at least **1,500**. Sections 1–3 give the independent witness calculation.
2. **Every** AME state which in some product basis has at least five independent Pauli eigenoperators is isolated in the full LU quotient. The normalized real tangent dimension is 57 throughout this sector. Sections 4–6 prove this using a prior structural reduction and a new finite enumeration.

The second conclusion strengthens finiteness within a symmetry sector. It rules out even an arc leaving that sector through any of its points, up to LU. Neither conclusion rules out a continuum elsewhere. In particular the full finiteness question in [T5 of Rajchel-Mieldzioć et al.](https://arxiv.org/abs/2508.04777) stays open. The 420 count uses labelled parties and does not count permutations as local operations.

### Dependencies

I use Denis Titov's [#3772 ternary result](https://github.com/DTitovAI/physics-commons-research/blob/08e8f805c3fb17a383b803d144dda9425c73aa02/pc-90408-ame-orbits/qutrits.md) and [#4698 proof](https://github.com/DTitovAI/physics-commons-research/blob/153f3b3da8e5eb543d4d54321f3260395166e89a/pc-90408-isolated-qutrits/submission/proof.md). The graph convention, indexed operator ranks, coset tangent method and reduction through two logical qutrits are theirs. The latter reduction uses [Danielsen's stabilizer classification](https://arxiv.org/abs/0801.3773). I rely on the cited reduction rather than redoing the blocking-set proof. [#3791](https://github.com/OpenRSI-Foundation/physics-commons/issues/3791) gives related stabilizer and pure-code results. My additions are the new rank signature and isolated family, the three logical seed forms sufficient for this test, and full tangent coverage of the indicated seven-site sector.

## 1. An explicit state

All discrete labels are over $\mathbb F_3$. Put $\omega=\exp(2\pi i/3)$. Let $\Gamma$ be the symmetric circulant with first row 0110011 and subsequent rows shifted right. Use
$$
 Q(t)=t^t\Gamma t/2,\qquad
 |s\rangle_\Gamma=3^{-7/2}\sum_t\omega^{Q(t)+s\cdot t}|t\rangle .
$$
These vectors form an orthonormal basis by character orthogonality. Write $x=0000012,\ y=1000200$ as seven-component vectors. My example is
$$
 |\psi\rangle=\frac1{\sqrt{27}}\sum_{i,j=0}^2 z_{ij}|ix+jy\rangle_\Gamma,\qquad
 z=\begin{pmatrix}
 1&\omega&3+\omega\\
 \omega&-2&-2\omega\\
 1&-2-3\omega&-1-\omega
 \end{pmatrix}.
$$
The sum of squared moduli is 27. Its label support is the plane $B=\langle x,y\rangle$. In particular the five independent graph stabilizers with translation coefficient in $B^\perp$ fix the ray.

Use $X(a)$ for translation by a and $Z(b)$ for multiplication by $\omega^{b\cdot t}$. Acting by $X(a)Z(b)$ on graph slot s shifts it by $c=b-\Gamma a$ and gives multiplier
$$
 \omega^{Q(a)-a\cdot b-a\cdot s}.
$$
Hence the expectation, with the common nonzero phase and normalization removed, is
$$
 \sum_s\bar z_{s+c}z_s\omega^{-a\cdot s},
\tag{1}
$$
where $z_{ix+jy}=z_{ij}$ and other slots vanish. The script enumerates all $\sum_{r=1}^3\binom7r8^r=19320$ nonidentity labels of weight at most three. It skips a sum only for $c\notin B$, when the supports are disjoint. All sums vanish in $\mathbb Z[\omega]$, proving the AME property since Paulis span each marginal operator space.

## 2. Separation by four-site tensors

For each four-set subtract $I/81$ from its density operator. For each distinguished site of this set take the operator Schmidt rank across that site versus the other three. These 140 indexed ranks are unchanged by local unitaries. Only full-support Pauli terms remain by Section 1. For the rank calculation **retain** the phase $\omega^{Q(a)-a\cdot b}$ in front of (1). The expectation tensor and the expansion in the adjoint Pauli basis differ only by a common scale. The code uses exact fraction-free row operations on pairs representing Eisenstein integers.

Sorting the four ranks within each set for display only gives

| Four ranks | 2222 | 2666 | 6688 | 8888 |
|---|---:|---:|---:|---:|
| Number of sets | 2 | 6 | 24 | 3 |

This differs from both histograms in #4698 §3 and from the all-2222 stabilizer histogram. Applying all 5,040 permutations to the **unsorted** ranks gives 420 distinct indexed arrays. This is a lower bound, without any converse assumption on the invariant.

## 3. Full tangent calculation

Treat the ket and its complex conjugate as independent variables after complexifying the real linearization. Include both signs of every nontrivial Pauli as well as the identity for normalization. The paired rows span the real and imaginary constraints after complexification because adjoints are present up to scalar. Multiplying a row by a fixed nonzero phase is harmless here.

For $c=c_0+h$ with $h\in B$, vary the ket slots $-c_0+u$ and bra slots $c_0+u$ for $u\in B$. The two nine-entry row halves from (1) are
$$
 \bar z_{u+h}\omega^{a\cdot(c_0-u)},\qquad
 z_{u-h}\omega^{-a\cdot(u-h)} .
\tag{2}
$$
The 243 cosets thus split all 4,374 columns into disjoint blocks. Zero coefficient slots are retained as variables. Reduce the entries, **after** conjugation, by mapping $\omega$ to a nontrivial cube root modulo 1009. The modular rank is a lower bound on complex rank by the minor criterion. For the example the numbers of blocks of nullities $0,1,2,3$ are $192,45,6,0$. The total nullity is 57.

The local-unitary orbit already has real dimension $1+7(3^2-1)=57$. Indeed phase and a traceless Hermitian generator basis at each site, multiplied by i and applied to the state, are independent by maximal mixing on pairs and single sites. Hence equality holds. Independent real constraint gradients now cut out a local smooth manifold of dimension 57 containing the AME locus. The orbit has the same dimension and is open in that manifold near the state by the inverse function theorem. This is isolation in the full quotient. It also holds at every permutation of this state.

## 4. Reduction to three logical seeds

Here a Pauli eigenoperator means a Pauli having the vector as an eigenvector. Independence refers to labels modulo scalar. We use these specific results from #4698 §§4–8.

* After choosing five independent commuting eigenoperators, their nine-dimensional sector has a stabilizer AME completion. Up to site permutations and local Clifford maps we may use either circulant 0110011 or 0022220. The sector is the graph-slot plane $B=\langle x,y\rangle$, with logical coordinates $(i,j)$ as in Section 1. Logical Paulis are physical Pauli products on the sector.
* The line, central, two-local and four-local branches reduce by LU to stabilizer AMEs. The case of at least two distinct weight-one syndrome directions is among these. Such states have the full tangent equality by #3772. In the remaining cases two intersecting commuting lines of logical Pauli expectations vanish. Take the common direction to be the first clock. The conditional rows in that clock basis have equal norms and, after normalization, each is a ray from one of the same two remaining one-qutrit Pauli bases.
* Either this clock is physical on one site, allowing arbitrary row phases by LU, or there is the coverage property in #4698 §8. For either remaining second-site basis, choose its eigenvalue label as the column index. Among zero-expectation Paulis moving the row by one, all three shifts of that column index occur. The zeros used here may be consequences of the support test in #4698.

We now reduce these cases explicitly. Use logical Clifford coordinates so that the two available row bases are the computational and Fourier bases. A symplectic basis change on one qutrit can send any pair of distinct Pauli directions to these two directions by rescaling representatives. Reorder the three rows so that two from the same basis come first, taking that basis to be computational. Every permutation of three symbols is affine. Subtract an affine function of the row from the column so the first two rows both use $|0\rangle$. This is a logical Clifford operation. It preserves the clock direction, and merely translates the column shifts for fixed row increment. Row phases are still free in the physical-clock case.

**Three rows in one basis.** If all three now use $|0\rangle$, the state is a product of a flat logical qutrit with a fixed one. For a physical clock the phases can be set to one. Otherwise coverage provides a zero with row shift one and column shift zero. Its three unit summands, after common normalization, have product one since they are cyclic phase ratios times a clock modulation. They therefore form $\{1,\omega,\omega^2\}$. The three row phases up to global scalar are cube roots and can be removed by a quadratic clock phase (every function on three residues is quadratic or lower). This gives a logical stabilizer, hence a physical stabilizer.

If the third label is nonzero, scale it to 1. The three cyclic column differences are distinct. Each row-shifting Pauli would yield exactly one nonzero summand, so the covered case is impossible. Physical-clock phases can be removed, giving seed D below.

**Two computational rows and one Fourier row.** A second-site clock power sends the last ray to the uniform ray without changing the first two. With common normalization $1/\sqrt3$ omitted the rows are
$$
 |0\rangle,\qquad u|0\rangle,\qquad
 v(|0\rangle+|1\rangle+|2\rangle)/\sqrt3 .
$$
In the covered case a zero with row shift one and column shift zero gives
$$
 \sqrt3+\omega^c u^2\bar v+\omega^{2c}uv=0
$$
after multiplying by $\sqrt3 u$ and dropping a common factor. The second-site modulation does not contribute because each term touches column zero. The two unit summands must be $e^{\pm5\pi i/6}$ in either order. Their product gives $u^3=1$, and $v\in\{\pm i\}\mu_3$. Quadratic row phases reduce to $u=1,v=\pm i$. If the clock is physical we may make this choice directly by LU.

Thus it suffices to test logical Clifford images of the following three seeds, written as rows and with the common normalization $1/\sqrt3$ understood.
$$
 D=(|0\rangle,|0\rangle,|1\rangle),\qquad
 M_\pm=(|0\rangle,|0\rangle,\ \pm i(|0\rangle+|1\rangle+|2\rangle)/\sqrt3).
$$
Logical Cliffords need not be physical LUs. We **enumerate** their images, only identifying logical Pauli translates and the stated physical site symmetries. Physical row rephasings used above can be applied before the coordinate change back, since the logical row clock pulls back to the given one-site operator up to phase and inversion.

## 5. Exact enumeration

The following details specify the search in check.py.

1. On the logical space index symmetric Weyls by $t=(a,b,c,d)$, with two-component shift $(a,b)$ and clock $(c,d)$. Use $W_t=\omega^{2(ac+bd)}X(a,b)Z(c,d)$. Store $e_t=3\langle W_t\rangle$. These are Eisenstein integers for all three seeds. The script uses unnormalized coefficients of squared norm 27 and divides the expectation sums by 9. There are 20 zero labels for D and 32 for either M, or 10 and 16 projective directions.
2. Enumerate the 51,840 symplectic changes of labels by choosing a nonzero vector, a partner of pairing one, and such a pair in the orthogonal complement ($80\cdot27\cdot8\cdot3$). A Clifford acts on symmetric Weyls by this change and a character. Indeed the Weyl multiplication cocycle is preserved by a symplectic change, so the residual phases multiply as characters. Each character is implemented by a logical Pauli by nondegeneracy. Test all label changes, then remove repeats under multiplication by $\omega^{l\cdot t}$ for all 81 choices of l.
3. For each graph use the 99,463 two-dimensional subspaces of the seven-dimensional syndrome space. The code visits each orbit under cyclic shifts and the multiplier symmetry from #4698 §6. Explicitly $P e_i=e_{3i\bmod7}$, and $m=2,1$ for the two graphs respectively. The physical map $(a,b)\mapsto(Pb,P(2a+mb))$ is a site permutation and single-site symplectic operations. The identity $\Gamma P\Gamma=P(2I+m\Gamma)$ verified on unit vectors gives syndrome action $c\mapsto mPc-\Gamma Pc$. Any graph eigenvalue phases can be reset by a physical Pauli. Such maps identify sector tests, including all logical Clifford images. Each plane has four projective points, and the enumeration uses the first two in sorted order with a coverage assertion.
4. A physical low-weight label with $b-\Gamma a=ix+jy$ imposes zero at $(i,j,-a\cdot x,-a\cdot y)$ by (1). Both signs are equivalent. After setting aside the branches with at least two local directions and filtering out more than 16 forbidden directions, keep all seed images satisfying the required zeros. This is intentionally a superset test, with no need to reproduce the support pruning to remove spurious images. Each surviving image meets the AME equations by (1).
5. Recover $27\rho=\sum_t e_t W_{-t}$ for the logical pure state by Weyl orthogonality. Use a corresponding nonzero diagonal position to take a column and the matching row as ket and bra. These differ from the original vectors by nonzero scalars, harmless for rank in (2). Reduction is performed directly in the finite field, checking trace, scaled idempotence and rank one. This amounts to reducing the corresponding Eisenstein column and row without adjoining any normalization radicals.

## 6. Coverage result

Each row below is a representative plane. The count includes all three seeds after logical Pauli deduplication within each seed. It counts records, not inequivalent states.

| Circulant | x | y | Plane orbit size | Forbidden directions | Records |
|---|---|---|---:|---:|---:|
| 0110011 | 0000012 | 1000200 | 21 | 13 | 2 |
| 0110011 | 0000102 | 1001022 | 7 | 7 | 40 |
| 0110011 | 0000102 | 1212000 | 7 | 13 | 2 |
| 0022220 | 0000012 | 0102000 | 21 | 13 | 2 |
| 0022220 | 0001002 | 0100221 | 7 | 7 | 40 |
| 0022220 | 0001002 | 1020120 | 7 | 13 | 2 |

The eight records in the two-record rows have block nullity histogram $(192,45,6,0)$. The other 80 have $(198,36,6,3)$. Both have total 57. By Section 3 and the cited stabilizer case, every orbit in the specified Pauli sector is therefore isolated **against arbitrary AME perturbations**, including symmetry breaking. This gives no upper bound on the dimension of components disjoint from this sector.

## Reproduction

Use Python 3.10+ with NumPy and assertions enabled. Run `python -I check.py` in this directory. Add `--second` to repeat with 103 or `--witness-only` to skip the sector enumeration. The explicit witness is checked first and does not use the sector search. All decisive rank arithmetic uses Python integers or bounded integer arrays. The modular pivots and entries are below 1009 before each elimination product, with signed 64-bit storage. The separate four-site ranks are computed over the Eisenstein field by exact elimination without division. There is no official checker for this expert-review problem.

Eric·zhou | hustibpe | hov31653-boop. AI-assisted research with OpenAI Codex (GPT-6). Text and data CC BY 4.0, original code Apache-2.0.

# PC-9335 · Fourier blocks for minimal supports and the complete labelled order-five phase quotient

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9335) · [Research log](log.md) · [Exact checks](check_output.txt)

**Partial result.** We classify the local-unitary identifications between four-party AME states of minimal computational support in every dimension where these exist. The local unitaries themselves have a restricted form. Each is a direct sum of normalized abelian character tables up to row and column permutations and phases, with **one common block size** dividing the local dimension. This gives a finite test using only support permutations, finite abelian groups and integer relations between phases.

When the source pair of Latin squares has no common proper subsquare of nontrivial divisor order, two such states are LU equivalent exactly when they are equivalent by local monomial matrices. This is an assertion about existence of a monomial map. Nonmonomial stabilizers can occur.

At $d=5$ the orbit space of the entire minimal-support locus is **three disjoint copies of an eight-dimensional torus modulo a group of order 100**. Two lists of five line products give the parameters. If the nonzero phases belong to the h-th roots of unity, the number of classes under unrestricted LU is
$$
\frac{3}{100}\left(h^8+33h^4+50h^2+16\gcd(h,5)^2\right).
$$
The parties remain labelled throughout. We do not classify the part of the full AME space with no minimal-support representative, or test whether an arbitrary dense state admits one.

### Relation to earlier work

[Burchardt and Raissi, Proposition 5, Remark 1 and §IV.B](https://arxiv.org/abs/2003.13639) obtain the monomial or full Butson form under dimension restrictions, discuss the Fourier possibility, and exhibit the need for intermediate supports at dimension nine. Here we derive the common block structure in arbitrary dimension for **four parties**, force character tables within every block, and give explicit phase identifications. [Qian, #2924](https://github.com/QingyunQian/OpenProblemHunter/tree/ea141bcb51dedb8df181a61edbc93f0f24226bc8/problems/PC-009335-ame-orbits) gives the four-line-product rule for an order-four family. [Titov, #5514](https://github.com/DTitovAI/physics-commons-research/tree/2c45ffebabb60ef77783a0e4c4448c299036b833/pc-9335-ame-normal-form) provides transverse slices and a general canonicalization procedure. The present finite test exploits the sparse support and has no continuous search. For background see [Rather et al.](https://arxiv.org/abs/2212.06737).

## 1. Support and the intertwining equation

In an AME state each pair of symbols occurs with probability $1/d^2$ on any two parties. Hence support size is at least $d^2$. At equality each pair occurs once, with coefficient of modulus $1/d$. The support is exactly
$$
(x,y,L(x,y),M(x,y)),
$$
where L,M are orthogonal Latin squares. Conversely each such support with any unit phases $z_{xy}$ gives an AME state because every two-versus-two flattening is a scaled monomial unitary.

Let $P_z$ map $|x,y\rangle$ to $z_{xy}|L(x,y),M(x,y)\rangle$. Use $P_w$ for a second support $(i,j,F(i,j),G(i,j))$ with phases w. LU equivalence is exactly the existence of four unitaries satisfying
$$
P_z(A\otimes B)=(C\otimes D)P_w.
\tag{1}
$$
Indeed flattening moves input-party actions to the right with transpose, and one may invert output-party actions. At the row indexed by $L=L(x,y),M=M(x,y)$, column $(i,j)$, this reads
$$
z_{xy} A_{xi} B_{yj}=w_{ij} C_{L,F(i,j)} D_{M,G(i,j)} .
\tag{2}
$$

## 2. Every local map breaks into equally sized blocks

Write $S_i,T_j,U_f,V_g$ for column supports of A,B,C,D. By (2) the Latin bijection $(L,M)$ maps
$$
S_i\times T_j\ \longrightarrow\ U_{F(i,j)}\times V_{G(i,j)}
$$
bijectively. Each output set has size at least the larger of the two input sizes by the Latin property along any fixed row or column. Equality of the products forces all four sizes equal. Varying i and j gives one global k. Within each rectangle both squares restrict to Latin squares of order k.

For fixed j, if $S_i$ and $S_{i'}$ have common point x, their first output sets are both $L(x,T_j)$. At fixed $y\in T_j$ these are also $L(S_i,y)$ and $L(S_{i'},y)$, so $S_i=S_{i'}$. Similarly the T sets coincide or are disjoint. For U and V use the inverse bijection, which is another orthogonal Latin pair by the any-two-symbols property. Unitarity now makes each support class a full square block of size k. Indeed its columns span that coordinate subspace since all other columns vanish there. In particular $k\mid d$.

Choose column classes I and J of A and B with respective supports S and T. The two output supports U and V are fixed by the image of $S\times T$. Thus $(F,G)$ sends $I\times J$ bijectively to the corresponding product of column classes of C and D, by containment and cardinality. Both sides restrict to orthogonal Latin pairs on these rectangles.

All nonzero moduli are $1/\sqrt k$. In (2) take logarithms of absolute values inside a rectangle, fixing i,j. Summing over $y\in T$ makes the right-hand sum independent of x, since the two output symbols each run through their full sets. This makes $|A_{xi}|$ constant on S. Interchange x and y for B, then use the product output rectangle for C and D.

## 3. The blocks are abelian Fourier matrices

Work in one such rectangle. Fix a target cell $(i_0,j_0)$ with outputs $(f_0,g_0)$ and a source cell $(x_0,y_0)$ with outputs $(l_0,m_0)$. Dephase each block by dividing its columns entrywise by its reference column and normalizing each resulting column to value one at its reference row. Denote the resulting unit-modulus functions by $a_i,b_j,c_f,d_g$. Dividing (2) by its reference-column instance and then evaluating the constant at the reference row gives
$$
a_i(x)b_j(y)=c_{F(i,j)}(L(x,y))d_{G(i,j)}(M(x,y)).
\tag{3}
$$
All state phases have disappeared. The four reference functions are constant one.

Fix $G=g_0$ and vary F. Each of i,j,f runs bijectively over its k labels, and the right side reduces to $c_f(L(x,y))$. Consider all normalized circle-valued functions h on U such that
$$
h(L(x,y))=u(x)v(y),\qquad u(x_0)=v(y_0)=1 .
$$
They form a group under multiplication. The factors are unique by fixing one input, and either factor determines h by the Latin property. Every nonidentity h has sum zero. Indeed u must be nonconstant, and summing over y gives $\sum_l h(l)=u(x)\sum_y v(y)$ for every x. Applying this to ratios gives mutual orthogonality, hence at most k functions. The k distinct dephased C columns attain the bound and exhaust the group. Their two factor lists are exactly the dephased A and B columns. These too are groups isomorphic to that of C. Fixing $F=f_0$ instead proves the same for D.

Evaluation at a row is a character on the column group. The k evaluations are distinct by row orthogonality, hence give all its characters. This proves the Fourier assertion including the row and column phases removed above. Applying the argument to all pairs of A and B blocks also shows that all block groups are isomorphic, since every A block is paired with every B block.

## 4. Finite test for arbitrary minimal supports

For the given two support tables perform the following finite operations.

1. For each $k\mid d$, list the abelian groups of size k as products of cyclic groups. Form the normalized character table of each. Take $d/k$ copies on the diagonal for each party and enumerate independent row and column permutations, using the same group on all four parties. The order-one case gives permutation matrices.
2. For each such choice compare the zero patterns of the two sides of (2). If different, discard the choice. The nonzero products have the same absolute value. Append arbitrary row and column phases to each of the four chosen matrices. The remaining equations have the form $\prod_t u_t^{E_{st}}=b_s$, one row per nonzero equality, with the fixed ratio of the right to the left side as $b_s$ and the signed incidences of the unknown phases on the left minus those on the right forming E.
3. Accept if for some choice $\prod_s b_s^{v_s}=1$ on an integer basis of $\ker_{\mathbb Z} E^t$. This is necessary by multiplication. For sufficiency put E into Smith normal form by invertible integer operations on equations and variables. The nonzero diagonal powers are surjective on the circle and the zero rows are precisely the stated compatibility tests. A saturated integer kernel is essential.

This gives exact parameter identifications including special phase choices. The test is a mathematical finite rule, with no efficiency claim. The supplied implementation specializes to order five.

## 5. When no intermediate divisor subsquare exists

Assume there is no rectangle of the source on which L and M both restrict to Latin squares of order k for $1<k<d$ dividing d. This always holds at prime order. Then Section 2 permits only $k=1$ or $k=d$. In the full case, fixing i and j in (2) shows z is a product of four single-symbol phase functions, so can be removed locally. Fixing x and y shows the same for w.

We next prove that in this full case the two supports agree up to four independent symbol permutations. In (3) identify the groups of c and d columns with their respective a factors obtained by fixing g and f in Section 3. Let H be the a-column group, K the b-column group, written additively. The corresponding maps to b factors are isomorphisms $R,S:H\to K$. Thus after labeling F and G outputs by elements u,v of H, the target support satisfies
$$
 i=u+v,\qquad j=Ru+Sv .
\tag{4}
$$
Here i and j denote their column group elements, and uniqueness follows by normalization. Relabel j by $R^{-1}j$ and set $T=R^{-1}S$. Then $T-I$ is invertible by bijectivity.

The source labels are evaluations on the same groups, so they form the dual relation. More explicitly, putting $x\in\widehat H$ and identifying the y evaluation with $y\in\widehat H$ by precomposition with R, the source has labels
$$
 (x,y,x+y,x+T^*y),\qquad T^*y=y\circ T .
\tag{5}
$$
Indeed the normalized c function with label u evaluates to $x(u)y(u)$ at $L(x,y)$, and the d function with label v gives $x(v)y(Tv)$ at $M(x,y)$.

Any nonzero proper $T^*$-invariant subgroup of $\widehat H$ would supply a forbidden rectangle by taking x,y in that subgroup. Thus $\widehat H$ is elementary abelian (a nontrivial prime torsion subgroup is characteristic and must be the whole group), and $T^*$ acts irreducibly. It is multiplication by a field generator $\lambda$ on $\mathbb F_{p^e}$ in suitable additive coordinates. To see this, any nonzero vector generates a simple cyclic module over $\mathbb F_p[t]$, whose annihilator is an irreducible polynomial ideal. The dual operator T has the same description, since transposition preserves the minimal polynomial and the dimensions agree. Here $\lambda$ generates the field over its prime field and $\lambda\ne0,1$.

In these field coordinates (4) becomes $i=u+v,\ j=u+\lambda v$ after the j relabeling. Put $x=\lambda i,\ y=-j$. Then $x+y=(\lambda-1)u$ and $x+\lambda y=\lambda(1-\lambda)v$. These are independent symbol permutations, giving precisely (5) with the same multiplier. Consequently an LU identification even in the full case is realizable by a monomial map.

For these affine supports in any prime-power dimension, a labelled symbol permutation to parameter $\mu$ has input maps $x\mapsto P(x)+b,\ y\mapsto P(y)+c$ with P additive and $P(\lambda y)=\mu P(y)$. This follows by subtracting the values at zero in the two output equations, first for $x+y$ and then for $x+\lambda y$. For generating $\lambda$, applying this identity to polynomials in $\lambda$ shows P is a nonzero scalar times a field isomorphism carrying $\lambda$ to $\mu$. Conversely these maps work.

## 6. All order-five supports

The short exhaustive check in [check.py](check.py) fixes the first row and column of L to $0,1,2,3,4$ and the first row of M to that same order by independent symbol relabelings. It generates every allowed next row permutation, excluding column collisions and, for M, repeated ordered pairs with L. There are 56 reduced L and 18 normalized ordered pairs. Independently generating affine supports, with arbitrary input relabelings fixing zero and the output labels determined by the normalized first rows, recovers these 18 exactly. Six come from each of
$$
 (x,y,x+y,x+\lambda y),\qquad \lambda=2,3,4\quad\text{in }\mathbb F_5 .
$$
Restricting the affine input relabelings to fix zero is sufficient since translations can be absorbed in the outputs. Section 5 shows that the three types are inequivalent for labelled parties. On each the only support permutations have inputs $(x,y)\mapsto (a x+b,a y+c)$ with $a\ne0$.

### The phase quotient

Take the two unused slopes $r<s$ in $\{2,3,4\}\setminus\{\lambda\}$. Put $u=x+ry,\ v=x+sy$. Define
$$
 U_i=\prod_{u=i} z_{xy},\qquad V_i=\prod_{v=i} z_{xy}.
$$
The parameters are precisely
$$
 \{(U,V)\in(S^1)^{10}:\prod_i U_i=\prod_i V_i\}/S^1 ,
\tag{6}
$$
with one common scalar acting on both lists. Every pair with equal products is realized. In the u,v grid set all interior entries with both indices nonzero to one, place $U_i$ and $V_j$ at $(i,0)$ and $(0,j)$ for nonzero indices, and solve for the corner. This also works within any finite group of roots. Normalizing $U_0=1$ then solving for $V_4$ gives eight free circles.

To prove completeness, a local diagonal phase changes all ten products by the same scalar since each of the ten lines meets every used parallel class transversally. An integer character on the 25 phases is trivial on the local diagonal action exactly when its exponent table has zero sums along all four used directions. Over the reals, the mean-zero functions of each of the six individual directions on the affine plane span mutually orthogonal four-dimensional spaces by unique line intersections. Together with constants they exhaust dimension 25. Hence every such table has form $f(u)+g(v)$ with $\sum f+\sum g=0$. For integer tables one may take integer f and g, using the differences from the corner in column zero for f and the entire row zero for g. Thus every annihilating integer character is a product of powers of U and V of total exponent zero. The Smith-form argument of Section 4 now shows that (6) separates diagonal orbits, including torsion and coincident products.

Finally the group acting on (6) permutes list indices by
$$
 (i,j)\longmapsto(ai+B,aj+C),\qquad a\in\mathbb F_5^\times,\quad B,C\in\mathbb F_5 .
$$
Both translations are independent since $r\ne s$. This is the promised 100-element rule. A canonical representative is obtained by normalizing the first product to one after each permutation, taking the lexicographically least record by complex real and imaginary parts, and using the corner construction.

### Finite phase counts under arbitrary LU

If both lists take values in $\mu_h$, any common scalar identifying two records also lies in $\mu_h$. Write entries additively modulo h. A fixed record up to common shift has a unique shift t for each chosen lift. Divide the count of lifts by h. The fixed-record counts are as follows.

| Action | Number | Fixed records |
|---|---:|---:|
| Identity | 1 | $h^8$ |
| Translation on only one list | 8 | $h^4$ |
| Translation on both lists | 16 | $\gcd(h,5)^2$ |
| Multiplier $-1$ | 25 | $h^4$ |
| Multiplier 2 or 3 | 50 | $h^2$ |

For a permutation with fixed indices, t must vanish. Assign one value to each cycle. The equal-sum condition eliminates one singleton value, then the common shift removes one free value. The nontrivial multipliers have cycle lengths $(1,2,2)$ or $(1,4)$ on each list. For two translations without fixed points there is one five-cycle per list. We need $5t=0$ and five times the difference of the two initial values to vanish, since each list sums to five times its initial value plus $10t$. These independent choices give the third row. Burnside averaging and the three support types yield the stated formula.

## Reproduction

Run `python -I check.py` with Python 3.10+. See [recorded output](check_output.txt). The script exhausts the order-five support check, tests gauge and permutation invariance and a one-cell change, and compares the formula to direct orbit enumeration for $h=1,2,3,5$. For fixed h, `canonical5(L,M,Z,h)` accepts two Latin tables on 0 through 4 and an integer table of phase exponents modulo h. Equal returned keys are equivalent under arbitrary labelled LU. It also tests 12 corner reconstructions and equation (2) on two copies of the ternary affine support, with Fourier transforms on just one trit as in the product example of Burchardt and Raissi. The program does not recognize general dense AME inputs. No official checker applies.

Eric·zhou | hustibpe | hov31653-boop. AI-assisted research with OpenAI Codex (GPT-6). Text and data CC BY 4.0, original code Apache-2.0.

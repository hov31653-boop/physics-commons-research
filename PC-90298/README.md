# PC-90298 · A sharp dimension bound with three scalar Pauli checks

**Partial result.** A nine-qubit code detecting all errors of weight at most two and admitting three independent scalar Pauli checks has dimension at most **12**. This includes triples leaving a site unused. Thus a putative $((9,13,3))_2$ code can have at most **two** independent scalar Pauli checks. The unrestricted existence question remains open.

A check acts as a scalar on the code, which is stronger than having scalar compression. Independence is over the binary field modulo phases. No purity, stabilizer-code or simultaneous-invariance hypothesis on the extra sector labels is needed. Restricting a larger code to thirteen dimensions preserves the assumptions, so we argue at dimension thirteen.

## 1. Inputs and what changes

The [question, #2883](https://github.com/OpenRSI-Foundation/physics-commons/issues/2883) has a known 12-dimensional example. [Zhang and Cui, #3039](https://github.com/OpenRSI-Foundation/physics-commons/issues/3039) and [Yu and Qian, #3484](https://github.com/OpenRSI-Foundation/physics-commons/issues/3484) reduced the three-check case. We use the latter's [pinned proof](https://github.com/hmyuuu/OP/blob/2a072f1203dc9bd6e4e31c2204f5c69ab9b55284/problems/PC-090298-nine-qubit-d3-three-check-bound/proof.md), especially Sections 1–7, as a prior result. The only case left there is row 0, with syndrome triples

$$
(000),\ (246)^2,\ (257)^2,\ (347)^2,\ (356)^2.
$$

We exclude this case. The key is to localize the off-diagonal error equations to a **pair** of sectors and use the part of a sector projection attainable with its partner zero. This can be much larger than the actual intersection of the code with that sector. We adapt the determinant argument of #3484, Section 7.3, to these projected spaces. A separate trace argument on the unused qubit handles possible impurity.

### Coordinates

Use the convention of #3484. Integers encode the X mask plus 512 times the Z mask, starting at site 1 in the low bit. Labels add by XOR. Statements about products of labels allow an overall phase. Use Hermitian Pauli operators. Inside the 64-dimensional common check space, define the four sectors by the signs of $F_1,F_2$. Set $L=52344$. Here are the labels from that proof.

| direction i | $F_i$ | $D_i$ | $D'_i$ | $E_i$ | $E'_i$ |
|---|---:|---:|---:|---:|---:|
| 1 | 30 | 6 | 96 | 10 | 160 |
| 2 | 52224 | 3072 | 12288 | 17408 | 69632 |
| 3 | 52254 | 3078 | 12312 | 66690 | 20520 |

Each sector $a$ has dimension 16. At each sign of $L$ there are four coordinates $x$ given by the signs of $D_1,D_2$, with two-dimensional fibers for site 1. The $D_i$ are the three nonconstant characters up to signs. The other eight sites have real one-dimensional joint eigenspaces since the eight defining operators including the checks are commuting, real and independent. We choose real unit vectors there. None of these labels acts on site 1.

Let $W$ be the code isometry from $\mathbb C^{13}$, $Q_a$ the sector projector, $W_a=Q_aW$, and set

$$
V_a=\operatorname{ran}W_a,\quad U_a=\operatorname{ran}W_a^\dagger,\quad
r_a=\dim V_a=\dim U_a,\quad S_a=\operatorname{ran}W\cap\operatorname{ran}Q_a,\quad k_a=\dim S_a.
$$

Write $j_{ab}=\dim(U_a\cap U_b)$. We use these facts from #3484, Sections 3 and 7.

* All 36 distinct products of two different one-site errors of a common nonzero syndrome have zero compression. Indeed the four commuting errors in each occupied nonzero syndrome give three independent relative products modulo the checks. The eight joint projectors have rank eight, forcing the vanishing scalars by the parity argument of Section 3.
* Each pair of row spaces spans at most eight dimensions. The four spaces span 13, and every triple spans at least ten because $k_a=13-\dim\sum_{b\ne a}U_b\le3$. Also $2\le r_a\le5$.

The finite checks in the accompanying scripts verify the row-0 label identities. The earlier exclusions of the other patterns and the intersection bound are cited inputs.

## 2. Pair equations and subspaces

Sectors $a,b$ in direction $i$ agree in the sign of $F_i$ and disagree in the other two. Each sector has one neighbor in every direction. Each of

$$
D_i,\quad D'_i,\quad E_i,\quad E'_i,\quad E_iD_i,\quad E'_iD'_i
$$

**and its product with $F_i$** is among the zero-compression classes modulo checks and phase. Thus each has zero compression after restriction to the pair, by inserting the sign projector of $F_i$. The first two operators preserve sectors. The other four exchange the two sectors and flip $L$. The operators $E_i,E'_i$ preserve $D_i,D'_i$. Within the check space,

$$
D'_i=\pm D_i L F_{m(i)},\qquad (m(1),m(2),m(3))=(3,3,2).
$$

The transverse $F_{m(i)}$ changes sign between the two sectors. Write $W_{a,\ell}$ for the component of $W_a$ of $L$ sign $\ell$. Adding and subtracting the two diagonal equations gives

$$
T_{a,\ell,i}:=W_{a,\ell}^\dagger D_i W_{a,\ell}
=-T_{b,-\ell,i}. \tag{1}
$$

In particular the range lies in $U_a\cap U_b$. Put

$$
X_{ab}=W_a(\ker W_b)\subset V_a,\qquad \dim X_{ab}=r_a-j_{ab}.
$$

Indeed $W_a$ is an isomorphism on $U_a$ onto $V_a$ and the projection of $\ker W_b=U_b^\perp$ onto $U_a$ is the orthogonal complement of $U_a\cap U_b$ in $U_a$. If $U_a\cap U_b\subset U_a\cap U_c$, then $X_{ac}\subset X_{ab}$. For $v\in X_{ab}$ and $w\in V_b$, pair localization gives

$$
\langle v,Bw\rangle=0,\qquad B=E_i,E'_i,E_iD_i,E'_iD'_i. \tag{2}
$$

In fact take the first logical vector with zero component at b. Only the displayed cross term can survive in the pair equation. This is why no invariance of the code under the $F_i$ is required.

### Uniform coordinates

Consider any $Y\subseteq\bigcap_{b\ne a}X_{ab}$, including $S_a$. For each sign let $Y_\ell$ denote its **image** under the sign projection. By (1) each $D_i$ pairs $Y_\ell$ to zero against the entire sign image $V_{a,\ell}$. For a given direction take a preimage with zero component at that neighbor. The preimage may vary with the direction.

Fourier inversion over the four coordinates now gives, for $u\in Y_\ell$ and $v\in V_{a,\ell}$,

$$
\langle u_x,v_x\rangle=\langle u,v\rangle/4. \tag{3}
$$

Consequently $\dim Y_\ell\le2$. If it is two, then $V_{a,\ell}=Y_\ell$ since a vector perpendicular to it vanishes in all four coordinates. Its coordinate maps in an orthonormal basis are $U_x/2$ for two-by-two unitaries $U_x$. In particular all three $T_{a,\ell,i}$ vanish. The compression of any site-1 Pauli axis to this two-space is traceless, being an average of four conjugates.

### An obstruction to a sign projection being injective

Suppose $T_{a,\ell,i}=0$ in one direction. If projection from $V_a$ to sign $\ell$ is injective, then $r_a\le2$. To see this, on $U_a$ normalize the positive definite sign Gram $W_{a,\ell}^\dagger W_{a,\ell}$ to the identity by congruence. The four coordinate Grams multiplied by four become $I\pm B\pm C$ with independent signs, where $B,C$ are the two remaining normalized moments. Each has rank at most two. Thus $B+C$ has at least $r_a-2$ eigenvalues of each sign $+1,-1$. Before the common congruence both moment ranges lie in $U_a\cap(U_c+U_d)$ for the two remaining neighbors $c,d$. Its dimension is at most $r_a+8-10$. Hence

$$
2r_a-4\le\operatorname{rank}(B+C)\le r_a-2.
$$

In particular, if $r_a\ge3$ and both signs have zero moment in one direction, then $V_a$ contains a nonzero vector supported wholly on each sign.

### Every sector of rank at least three uses both signs

First, if $V_a$ were supported on just one sign, normalize its Gram on $U_a$ as above with all three moments $B_i$. For $r=r_a$ the four positive matrices $G_x=I+\sum_i D_i(x)B_i$ have rank at most two. Fourier orthogonality and Cauchy–Schwarz give

$$
r+\sum_i\operatorname{Tr}B_i^2=\tfrac14\sum_x\operatorname{Tr}G_x^2
\ge \tfrac18\sum_x(\operatorname{Tr}G_x)^2\ge r^2/2.
$$

Each $B_i$ is a contraction of rank at most $j_{ab}$ for the corresponding neighbor, by (1).

* If all sector ranks are at most four, any two neighbors $b,c$ satisfy $10\le r+r_b+r_c-j_{ab}-j_{ac}$ by adding them successively to $U_a$. Hence $2\sum_{b\ne a}j_{ab}\le3(r-2)$. At $r=3,4$ the sum is at most 1, 3 respectively, too small for the displayed bound.
* If some sector $o$ has rank five, each of the other three adds at most three dimensions modulo $U_o$. Their total contribution must span eight in the quotient. Thus $\sum_{b\ne o} j_{ob}\le 15-8=7$, too small for a single sign at $r_o=5$. For any $a\ne o$ the other three sectors together span at most $5+3+3=11$, so $k_a\ge2$. If $V_a$ had a single sign then (3) with $Y=S_a$ would force $k_a=2$ and $V_a=S_a$.

In either case only a rank-two sector could have a missing sign.

## 3. The unused qubit and the three matchings

For a site-1 Pauli axis $\sigma$ let its scalar compression on the code be $c_\sigma I$. If $u\in S_a$ and $v\in V_a$, taking a codeword projecting to v gives

$$
\langle u,(\sigma-c_\sigma I)v\rangle=0. \tag{4}
$$

Here $\sigma$ preserves every sector and sign. Call a two-dimensional sign image **good** when it has the uniform coordinate maps of (3) and all three site-1 Pauli compressions on it vanish.

### The determinant test

Suppose $Y\subseteq\bigcap_{b\ne a}X_{ab}$ and $Y_\ell$ is good. Then the following configuration is impossible. For every neighbor b there is $w\in V_b$ with nonzero component of sign $-\ell$, and either

1. $Y$ contains $Y_\ell$ as an actual subspace, or
2. the chosen $w$ is wholly of sign $-\ell$.

Indeed (1) balances the $D_i$ halves of that component, since $T_{a,\ell,i}=0$. In particular both halves are nonzero. In (2) the first alternative permits using only vectors of sign $\ell$ on the a side. In the second alternative only their projections onto that sign contribute. Thus in both alternatives the entire two-dimensional $Y_\ell$ tests the component of interest.

For clarity, here is the determinant argument of Yu and Qian in this setting. Let $v=E_i w_{-\ell}$ and $R_i=E'_iE_i$. The four operators in (2) give orthogonality of both $v$ and $R_i v$ to $Y_\ell$ on each $D_i$ half separately, using $D'_i=\pm D_i$ there up to a sector-and-sign dependent factor. The product $R_i$ is real symmetric because its two factors commute and the product label has even Y count. This operator interchanges the two coordinates x,y of each half with a common sign. It acts trivially on the fiber. Hence

$$
U_x^\dagger v_x+U_y^\dagger v_y=0,\qquad
U_x^\dagger v_y+U_y^\dagger v_x=0.
$$

Adding and subtracting shows that $U_x U_y^\dagger$ has an eigenvalue $+1$ or $-1$. The good-sign condition gives $\sum_x U_x^\dagger A U_x/4=\operatorname{Tr}(A)I/2$ for every two-by-two matrix A. Applying this to matrix units gives orthonormal rows in the square matrix with columns the vectorizations of $U_x/\sqrt2$. The columns are therefore orthonormal too. Thus $U_x U_y^\dagger$ has trace zero for distinct coordinates and determinant $-1$ for this pair. The three directions partition the six pairs of four coordinates into their three matchings. Opposite determinants on every pair are impossible on a triangle.

### A three-dimensional subspace suffices

Suppose $Y\subseteq\bigcap_{b\ne a} X_{ab}$ has dimension three. By (3), each sign projection has rank at most two. The positive effect for the plus sign on Y has eigenvalues $1,t,0$, where $0\le t\le1$, since the complementary effect also has rank at most two.

If $0<t<1$, the two signs both have rank two. In an orthonormal eigenbasis of Y their images, after normalizing nonzero columns, give orthonormal pairs. Let $M$ be the compression of $\sigma$ to Y. Since both sign compressions are traceless, for some real $u,v$ its diagonal is

$$
\big(u,\ -tu-(1-t)v,\ v\big).
$$

In particular $\operatorname{Tr}(\operatorname{diag}(t,1,1-t)M)=0$. If $M$ has rank at most one then $M=0$ by positivity of the weight and Hermiticity. This also makes both sign compressions zero. Their diagonals vanish, and their off-diagonal entries are determined by $M_{12}/\sqrt t$ and $M_{23}/\sqrt{1-t}$.

At $t=0,1$, Y splits into a full two-dimensional sign and a line of the other sign. The trace of M on the two-dimensional summand vanishes. If M has rank at most one, this traceless two-by-two compression must be zero.

These facts have two consequences.

* If $k_a=3$, take $Y=S_a$. Then $M=c_\sigma I$ and either trace identity forces $c_\sigma=0$ for every axis.
* If all $c_\sigma=0$ and Y contains at least two dimensions of $S_a$, (4) forces $\operatorname{rank} M\le1$ for each axis. In the split case Y contains a good sign. In the mixed case both images are good.

Assume now that all $r_b\ge3$. In the split case every neighbor has the required opposite component, by the two-sign result. In the mixed case both sign moments vanish on the a side in all directions by (3), and hence on the corresponding edges on the b side by (1). The injectivity obstruction gives a vector wholly of the desired sign in every neighbor. Both cases contradict the determinant test. In particular, **if all ranks are at least three then all $k_a\le2$**.

A related observation will be useful when $Y=V_a$ and the sign images split as actual summands. If $c_\sigma=0$ for every axis and a uniform two-dimensional sign has a nonzero projection of $S_a$ on it, then that sign is good. In fact (4) with v varying over that sign gives a nonzero kernel vector for each traceless two-by-two compression.

## 4. Exhausting the sector ranks

### A rank-two sector

Let $r_a=2$. Every pair among the other three must span eight because adding $U_a$ must reach ten. Thus every triple containing $U_a$ spans exactly ten, every other $k_b=3$, and $j_{ab}=0$ for all b. There cannot be two rank-two sectors since even adding a rank-five space would give at most nine. The site-1 scalars vanish by Section 3.

If $V_a$ has a single sign, it is uniform by (3) with $Y=V_a$. Also $k_a\ge1$ since any triple spans at most twelve (at most eleven if it contains a rank-five sector). The last observation of Section 3 makes this a good sign, contradicting the determinant test since all three neighbors use both signs.

Thus all four sectors use both signs. If some $r_b=5$, the three-space $S_b$ cannot be mixed. Otherwise both sign images would have dimension two and (3) would force $r_b\le4$. In the split case its good summand contradicts the determinant test. If there is no five, the other three ranks equal four and all pair intersections vanish. Take one of these rank-four sectors b. Now $Y=V_b$ is allowed in (3), so both sign images have dimension two and split as actual summands. The nonzero $S_b$ gives a good summand and again a contradiction.

### A rank-five sector with no two

Every triple now spans at least eleven by Section 3. Fix $r_o=5$. Write $B_a$ for the image of $U_a$ modulo $U_o$ for $a\ne o$. Each has dimension at most three, and any two together span at least six. Therefore all have dimension three and every two intersect trivially. This implies $U_a\cap U_b\subset U_o$ for distinct $a,b\ne o$. Thus

$$
Y_a=X_{ao}\subseteq\bigcap_{b\ne a}X_{ab},\qquad \dim Y_a=3,\qquad k_a=2\quad(a\ne o).
$$

The last equality follows because the triple omitting a has dimension eleven. The codewords with zero component at o form an eight-dimensional subspace of the nine-dimensional orthogonal direct sum of the three $Y_a$.

For any axis, suppose $c_\sigma\ne0$ and change its sign to have $c_\sigma>0$. On each $Y_a$ the compression of $\sigma$ has a nonpositive direction by the positive-weight trace identity or the split-case trace identity in Section 3. Hence $\sigma-c_\sigma I$ is strictly negative on a three-dimensional subspace of the direct sum obtained by taking one such direction per sector. It must intersect the eight-dimensional code subspace nontrivially, contradicting detection. All site-1 scalars therefore vanish. Each $Y_a$ now contradicts the three-dimensional argument of Section 3.

### Ranks three and four only

Every triple spans at least eleven. The only multisets of ranks are $(3,4,4,4)$ and $(4,4,4,4)$. In the first, all pair intersections vanish since each pair belongs to a triple whose ranks sum to eleven. In the second, the positive $j_{ab}$ form a matching of edges with weight one, since within any triple $j_{ab}+j_{ac}\le 12-11=1$.

We show all site-1 scalars vanish. An isolated rank-four sector (all $j_{ab}=0$ there) splits into two uniform two-dimensional signs by (3). At an endpoint of a matching edge there is only one direction in which either sign moment can be nonzero, and its rank is at most one. For a sign of projection rank u, normalization on the support gives coordinate Grams proportional to $I_u\pm B$, each of rank at most two with $\operatorname{rank}B\le1$. Since simultaneous nullities imply $2(u-2)\le1$, we have $u\le2$. Both signs of a rank-four sector therefore have rank two and split as actual summands. Their logical row spaces have zero intersection since their sum has dimension four. Nonzero moments on both would have to occupy the same one-dimensional edge intersection by (1), which is impossible. At least one sign therefore has all moments zero and has uniform unitary coordinates by Fourier inversion.

For ranks $(3,4,4,4)$ this gives at least six uniform summands inside the 15-dimensional direct sum of all sector images. For ranks $(4,4,4,4)$ it gives at least four inside the 16-dimensional sum. If $c_\sigma>0$ after possibly changing sign, each uniform summand gives a strictly negative direction for $\sigma-c_\sigma I$ by tracelessness. The directions are mutually orthogonal also for this form, as the operator preserves sectors and signs. In either case they span more than the codimension of the code, a contradiction.

If any rank-four sector is isolated, its intersection with the code has dimension at least one since the other sector ranks sum to at most twelve. As in the rank-two case it supplies a good summand and contradicts the determinant test. Otherwise there is a perfect matching. For a matched pair a,b, $Y=X_{ab}$ has dimension three and lies in every $X_{ac}$ for $c\ne a$, since all other overlaps at a vanish. The triple omitting a contains the other matching edge, so it spans at most eleven and $k_a=2$. The three-dimensional argument applies one last time. This excludes row 0.

## 5. Sharpness, reproducibility and limits

The [nine-cycle code of S. Yu, Q. Chen, C. H. Lai and C. H. Oh](https://arxiv.org/abs/0704.2122) attains 12. As in #3484, Section 8, products of graph generators indexed by the pairs (2,6), (5,9) and (3,8) act as scalar checks. For cycle adjacency matrix $\Gamma$ a Pauli $(x,z)$ shifts the graph word by $z+\Gamma x$ over the binary field. The all-zero shift of a graph stabilizer acts by the character of its X mask. The included control checks all 351 nonidentity errors through weight two and a nonconstant weight-three stabilizer.

Run **python -I check.py** with Python 3.10 or newer and assertions enabled. [Output](check_output.txt) and [research log](log.md) are included. The script rebuilds the syndrome data, verifies the pair localization, transverse signs and coordinate swaps, checks the small rank cases and tests the attaining example. The dimension, trace and determinant arguments require mathematical review. The script does not search over arbitrary projectors or reverify the other twelve exclusions in #3484. The separate **python -I audit.py** [direct check](audit_output.txt) constructs all 256 real joint lines on sites 2–9 and checks the action of the selectors and swaps for all eight choices of check signs. It uses signed permutations of computational basis amplitudes and shares only the fixed label data with the first script.

No bound of 12 is asserted here for the class with fewer than three independent checks.

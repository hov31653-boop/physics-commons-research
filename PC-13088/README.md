# PC-13088 · Minimum-size qubit UPBs and a determinant bound on face codimension

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13088) · [Original Bell construction](https://arxiv.org/abs/1112.3238) · [Generalized Shifts, Eq. (47) and Example 5](https://arxiv.org/pdf/1205.3076) · [Earlier partial result #6594](https://github.com/OpenRSI-Foundation/physics-commons/issues/6594)

**Theorem.** Suppose an unextendible product basis (UPB) on n qubits has exactly $n+1$ product rays. Then n is odd. For $n=3$ its Bell inequality is a facet. For every $n\ge5$ its equality face has codimension at least $2^{n-1}$ in the affine hull of the local polytope. In particular the Generalized Shifts inequalities are nonfacets at every odd $n\ge5$.

This gives a structural classification at the elementary cardinality lower bound. The three- and five-site facet decisions were already known for Shifts. The argument below treats every matching pattern and supplies a quantitative obstruction. It does not classify larger UPBs.

## From local rays to a tournament

With at most n product rays, assign each to a different site and take a local orthogonal ray at that site. The resulting product is orthogonal to the whole list. For $n+1$ rays, a repetition of a local ray at any site would kill two rows in the same way, leaving at most $n-1$ other rows to kill individually. Thus every site has distinct local rays.

Index the rows by the vertices of $K_{n+1}$. Orthogonality at a site gives a matching since a qubit ray has a unique orthogonal ray. The n matchings must cover all $\binom{n+1}{2}$ pairs. Equality in the matching-size bound is forced. Hence $n+1$ is even, each matching is perfect, and every pair occurs exactly once. The case $n=1$ is excluded by proper span.

Call sites colors. Each edge e in a color is a distinct binary setting there. Orient e from winner to loser according to the deterministic output, taking the endpoint whose local ray was selected as winner. The UPB event at v occurs precisely when v wins all its edges. Such a source is unique if present. The tight assignments are exactly tournaments with a source.

For three sites the factorization of $K_4$ is unique up to labeling and output choices. The [rational check](check.py) enumerates the 64 tournaments and finds rank 26 in the 27 augmented coordinates, hence codimension one. Here and below the augmented coordinate functions are the squarefree sign monomials choosing at most one setting per site, including the constant. They span affine Bell functionals by the binary outcome expansion, and are independent by orthogonality under uniform independent signs. Codimension therefore equals the dimension of this function space vanishing on tight vertices.

## Determinants that vanish on every source

For each color i assign real edge weights $w_{i,e}$ with sum zero within that color. Form an $(n+1)\times n$ matrix M whose entry at row v and column i is the weight of v's incident edge of color i if v loses it, and zero otherwise. The column sums vanish identically. Delete a fixed root row o and let $F_w$ be the resulting determinant.

Each column depends affinely on signs of just its own site. Multilinearity makes $F_w$ an affine Bell functional. On a source assignment the source row is zero. If that row was deleted, the remaining rows sum to zero. In both cases $F_w$ vanishes.

Orient each edge provisionally to fix a sign variable. For a selection T of one edge per color, the coefficient of the product of those n signs in $F_w$ is
$$
2^{-n}\det B_T\,\prod_i w_{i,T_i},
$$
where $B_T$ is the oriented incidence matrix of the selected edges with the root row removed. This follows by taking the sign part of each column, which is a difference of endpoint vectors times half the weight. For a spanning tree the determinant is $\pm1$ by successive expansion at nonroot leaves.

## Which edge selections give independent coefficients?

Label each color by its root neighbor, so that edge $oi$ has color i. For a spanning tree using each color once let S be the set of colors in which the selected edge is **not** incident to o. Choose one such tree per attainable S.

For $n\ge5$ these coefficient functions of w are linearly independent. In a purported nonzero relation choose an inclusion-maximal S with nonzero coefficient. For each color in S set its root weight to zero and the chosen nonroot edge weight to one. Put minus one on a third edge, possible because each matching contains at least three edges. Outside S give the root edge weight one and one other edge weight minus one. All unspecified weights vanish. This kills every term whose set fails to contain S. Maximality leaves just the chosen nonzero term, a contradiction.

Equivalently, the vectors of selected coefficients as w varies span a space of dimension equal to the number of attainable sets. The span of the functionals $F_w$ has at least this dimension. It remains to count enough sets.

## Every even subset is attainable

Fix S of size k. Keep the root edges for colors outside S and contract this forest into a single root, leaving k other vertices. For colors in S allow every edge of their matching except their original root edge. Discard loops and retain edge labels. We need a tree with one allowed edge per color.

We use the following elementary independent-representative criterion for finite sets of vectors. An independent choice of one vector per set exists if and only if the union over every subfamily spans dimension at least its size. Necessity is immediate. For sufficiency induct on the number of sets. If a nonempty proper subfamily attains equality, choose its representatives by induction and project the remaining sets modulo that span. The dimension condition follows by adjoining the tight subfamily to any remaining subfamily. Otherwise choose any nonzero representative from the first set and quotient by its line. Every nonempty remaining subfamily had at least one dimension to spare. The empty and single-set cases are immediate.

Apply this to incidence vectors. The rank for a subfamily of s colors is k minus the number of components away from the contracted root, by choosing a spanning forest in each component. In any such component each vertex has at least $s-1$ distinct neighbors. Indeed only its own root color could have lost an edge there, and distinct matchings have disjoint edges. Thus every component away from the root has at least s vertices.

* For $s=1$ and $k\ge2$, some vertex of S other than the color label retains an edge, giving rank at least one.
* For $2\le s<k$, at most $\lfloor k/s\rfloor\le k-s$ components are away from the root. The rank is at least s.
* For $s=k>0$, a component away from the root would have to contain all of S. For each color i in S, the vertices of $S\setminus\{i\}$ would then be matched internally, impossible for even k.

This proves existence for positive even k. The empty set gives the root star. Uncontracting adds back exactly the fixed root edges. Hence all $2^{n-1}$ even subsets work, proving the theorem.

More precisely a nonempty S fails exactly when for every color i in S the other vertices of S are paired internally in that color. This includes singletons. The same proof handles odd k once that obstruction is absent. For the cyclic matchings on five and seven sites the resulting codimension lower bounds are 26 and 120 respectively. These are lower bounds, with no assertion that determinants span the entire vanishing space.

## Verification

Run `python -I check.py` with Python 3.10+. The script enumerates one-edge-per-color selections for cyclic matchings at 3, 5 and 7 sites and an additional seven-site binary-vector factorization. It checks the exact obstruction above for every subset, verifies the three-site rank, and evaluates an integer determinant on every one of the 32,768 five-site assignments. The proof for arbitrary n is independent of these finite tests. [Output](check_output.txt) · [Log](log.md).

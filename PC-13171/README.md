# PC-13171 · A rank obstruction for exact linear boundary compression

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13171) · [Pak, grid question on p. 6](https://arxiv.org/pdf/1803.06636#page=6) · [Kaibel and Ziegler, width-one strips and shape recursion](https://arxiv.org/pdf/math/0211268)

## What is proved

Write $T(L,U)$ for the number of triangulations of the full lattice square $[0,n]^2$ using every grid point and containing every edge of two prescribed polygonal graphs L and U. Each graph has one integer height at each integer abscissa with consecutive vertices joined. Consider exact summaries of the form
$$
T(L,U)=\sum_{i=1}^r A_i(L)B_i(U)
$$
over the reals. This includes arbitrary separate encoders followed by a fixed bilinear pairing. The functions may depend on n.

**Theorem.** For every $n\ge18$, put $H=\lfloor(n-6)/12\rfloor$ and $m=\lfloor n/2\rfloor$. There are $(2H+1)^m$ lower and equally many upper graphs with fixed endpoints on each side, every pair vertically separated by at least H at every abscissa, for which the matrix T is nonsingular. Thus $r\ge (2H+1)^m=n^{n/2-O(n/\log n)}$. Even after fixing the individual areas under L and U to two appropriate constants the required rank is at least $(2H+1)^m/(2Hm+1)^2$.

This is a partial structural obstruction. It applies to a single bilinear interface required to answer arbitrary paired boundary constraints. It gives no lower bound for returning the single unrestricted integer $Z_n$. In fact individual entries of the middle-region matrix below are easy to evaluate in factored form.

## Construction

Index lower graphs by vectors x and upper graphs by vectors y with m entries in $\{0,\ldots,2H\}$. On every even column set the two heights to $1,1+H$. On internal odd column $2i-1$, set
$$
L_x(2i-1)=n-1-3H-x_i,\qquad U_y(2i-1)=n-1-2H+y_i .
$$
If n is odd, on the final column use the odd formula with both parameters set to zero. Thus at odd columns the gap is $H+x_i+y_i$, while on even columns it is H. Both graphs are strictly interior except at the two vertical sides. Every graph segment is primitive because its horizontal change is one. The whole odd band lies strictly above the even band since $n-1-5H>1+H$.

The two prescribed chains separate the square into three polygonal regions. Their counts multiply: along a chain every edge is already specified, so restrictions and gluing are inverse. All counts on the bottom and top regions are positive. One may always insert all vertical subdivisions and triangulate each strip separately. They depend only on x and only on y, respectively, hence they are invertible diagonal scalings of the middle count matrix.

## Forced factorization of the middle region

No straight segment in the middle joining grid vertices can span two or more columns horizontally. Otherwise it meets three consecutive integer vertical lines. The height at the middle line is the mean of the two outer heights, lying in the same band as the outer heights and hence outside the required opposite band. Thus each triangle lies in one unit strip. Every internal column section of the middle is forced to consist of unit vertical edges since no triangle interior straddles it, and all lattice vertices are used.

A strip of width one with vertical side lengths p and q has $\binom{p+q}{p}$ triangulations. Starting at the bottom connecting edge, the next triangle advances one endpoint by one vertical step. Its third vertex must be the next unused vertex on one of the two sides since no edge may skip a lattice vertex. Conversely any interleaving of the p and q advances fills the convex strip. This also explains why the side offsets do not matter.

Each internal odd column contributes its two incident strips, whose other lengths are H. For odd n there is one further constant strip. Thus up to a nonzero scalar the middle matrix is the m-fold Kronecker power of
$$
K_{ij}=P(i+j),\quad 0\le i,j\le 2H,\qquad
P(t)=\binom{2H+t}{H}^2 .
$$

## Determinant and fixed areas

Put $d=2H$. Apply forward differences at zero to both indices, replacing row i by its order-i difference at row zero and similarly for columns. Both transformations are unit lower triangular on the respective lists. The transformed entries are $\Delta^{i+j}P(0)$. They vanish above degree d and equal $d!/(H!)^2$ on the antidiagonal, by the leading coefficient. Consequently
$$
\det K=(-1)^{d(d+1)/2}\binom{2H}{H}^{d+1}\ne0 .
$$
The tensor product is invertible, proving the rank assertion. Each area's only varying term is plus or minus the sum of its parameters by trapezoidal integration. Partition rows and columns by these sums. The matrix is a sum of at most $(2Hm+1)^2$ zero-padded blocks. Rank subadditivity gives the stated block lower bound. All its entries are positive, so the obstruction persists without any incompatible boundary pairs.

## Reproduction

Run `python -I check.py` under Python 3.10+. The script checks the strip count by enumerating compatible connecting edges, the determinant by integer elimination and the a small tensor example by modular rank. The all-n proof is above. [Checks](check_output.txt) · [Log](log.md).

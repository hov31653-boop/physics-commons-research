# PC-90124 · How many of the 842 directions must move?

[Question #1624](https://github.com/OpenRSI-Foundation/physics-commons/issues/1624) · [Earlier certificate #3485](https://github.com/OpenRSI-Foundation/physics-commons/issues/3485) · [Background on 841 points](https://arxiv.org/abs/2606.18984)

Let $X$ be the row-normalized [candidate842.txt](https://github.com/hmyuuu/OP/blob/2a072f1203dc9bd6e4e31c2204f5c69ab9b55284/problems/PC-090124-kissing-d12-842-near-miss/candidate842.txt) from #3485. For any hypothetical kissing configuration $Y$ of 842 unit vectors in dimension 12, match the rows in any order and apply any common orthogonal transformation to $Y$. Sort the chord displacements in decreasing order, $s_1\ge\cdots\ge s_{842}$.

**Partial result.** Each bound below is strict and applies to every such alignment.

| Rank | Lower bound | Earlier bound for X from [§3](https://github.com/hmyuuu/OP/blob/2a072f1203dc9bd6e4e31c2204f5c69ab9b55284/problems/PC-090124-kissing-d12-842-near-miss/proof.md) |
|---:|---:|---:|
| 3 | 0.012216 | 0.0109 |
| 5 | 0.008104 | |
| 11 | 0.005578 | 0.00246 |
| 26 | 0.004058 | |
| 51 | 0.002877 | |
| 101 | 0.001743 | |
| 201 | 0.000754 | |
| 561 | 0.000519 | |

Also $\sum_i s_i>0.676933$. In particular, even discarding ten arbitrarily chosen rows leaves a required displacement more than twice the previous certified threshold. These restrictions apply locally around X. They neither improve the cosine record nor decide whether such a Y exists. The earlier bounds for ranks one and two remain stronger.

## Edges and projections

Use the 8,834 edges defined below. Every edge has $g=x_i^Tx_j$ between $\ell=0.50089994$ and $h=0.5009$. Put $a=0.8656$, so $1-\ell^2<a^2$. If $e_i=y_i-x_i$, unit lengths give $x_i^T e_i=-\|e_i\|^2/2$. The projection of $x_j$ perpendicular to $x_i$ has norm at most $a$. Hence for $\|e_i\|\le t$,
$$
-at-ht^2/2\le x_j^T e_i\le at.
$$

## A degree penalty for exceptional points

Adapt the reset argument of #3485 with seven new edge weightings. For each column of [weights.txt](weights.txt), let $w_{ij}=w_{ji}\ge0$ denote the edge weights, $S$ the sum over unordered edges, $d_i$ the weighted degrees, and $A_k$ the sum of the largest k degrees divided by S. Define
$$
L=S^{-1}\sum_i\left\|\sum_jw_{ij}(x_j-hx_i)\right\|.
$$
Suppose at most k displacements exceed t. In Y temporarily restore those rows to X. Expand the weighted mean cosine on this modified list. Its constant term is at least $\ell$. The linear terms are bounded below by $-Lt-ht^2$ by the definition of L, the unit-length identity and $\sum d_i=2S$. The mean of $e_i^T e_j$ is at least $-t^2$.

Each edge incident to a restored row has cosine at most $h+at$ by the projection estimate. The weight fraction of these edges is at most $A_k$. All remaining edges still have cosine at most $1/2$. Comparing the two bounds, a sufficient condition for $s_{k+1}>t$ is
$$
\ell-\tfrac12>Lt+(1+h)t^2+A_k(h-\tfrac12+at).
$$
The key is to control the largest degrees as well as L. For fixed k the sum of the k largest degrees equals the minimum of $kq+\sum_i(d_i-q)_+$ over nonnegative q. This follows by taking q between consecutive sorted degrees. It gives a convenient search objective. Only the integer weights matter for the proof.

## Many points must move

At $t=0.000519$ we have $\ell-2at-(1+h)t^2>1/2$. Thus two rows moving by at most t cannot share an edge. The [fractional clique cover](cover.txt) supplies cliques with positive integer weights. A clique contains at most one such row. Each row is covered with weight at least 1,000,000 and the total cost is 281,917,934. Double counting gives at most 281 rows moving by at most t, hence at least 561 moving farther.

## Verification

Download [the original coordinate file](https://raw.githubusercontent.com/hmyuuu/OP/2a072f1203dc9bd6e4e31c2204f5c69ab9b55284/problems/PC-090124-kissing-d12-842-near-miss/candidate842.txt) from #3485 and run `python -I check.py candidate842.txt` with Python 3.10+ in this directory. The file is an external input credited to the earlier submission. The script checks its digest after normalizing line endings. [Exact verifier](check.py) · [Output](check_output.txt) · [Discovery log](log.md).

Use $D=10^{15}$. The verifier rounds normalized coordinates toward zero to a grid of step $1/D$ by taking integer square roots of scaled squared rational coordinates. Each vector changes by less than $4/D$ and its norm stays at most one. Dot products change by less than $8/D$. Select grid dots above 0.50089995 in lexicographic order of zero-based pairs, and check both endpoint bounds with that margin. The cover lists a weight then zero-based indices. The weights table lists seven entries per selected edge.

For each vertex the error in the residual vector defining L is at most $4(1+h)d_i/D$. The verifier adds this allowance to an upper-rounded integer square root after clearing denominators. It checks the sufficient inequality by rational bisection over integer millionths for each k and takes the best valid bound at each rank, including the clique bound and the trivial zero. Summing the resulting simultaneous bounds gives the stated total, with strictness from any positive entry. No optimization software is needed for verification.

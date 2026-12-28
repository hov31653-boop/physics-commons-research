# PC-13186 · Finite exclusions for differential equations of the cubic Ising pressure

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13186) · [H. Arisue and T. Fujiwara, Table I](https://arxiv.org/pdf/hep-lat/0209002#page=3)

## Scope of the incremental result

Let F be the reduced high-temperature series (the even-subgraph log pressure, excluding elementary factors). For a nonzero homogeneous linear differential operator with complex polynomial coefficients let r be its actual order, and d the largest degree in z of any nonzero coefficient. Assuming Table I through degree 46, the following ranges exclude an operator annihilating F. Only pairs with **r at least 3 and d at least 2** are claimed as an extension of Li et al.

| actual r | actual d |
|---|---|
| 3 | 2 through 10 |
| 4 | 2 through 7 |
| 5 | 2 through 6 |
| 6 | 2 through 5 |
| 7 | 2 through 4 |
| 8 | 2 through 3 |
| 9, 10 or 11 | 2 |

These are 32 pairs under the seven upper corners (3,10), (4,7), (5,6), (6,5), (7,4), (8,3) and (11,2). The full rectangular matrices have to include lower orders and degrees since the operator may have lower terms. The data are literature inputs. D-finiteness at unrestricted complexity remains open.

## Prior coverage

J. Li, Y. Li, Y. Qi and H.-Y. Sun, [Differential Transcendence and Non-Holonomicity of the Three-Dimensional Ising Model](https://arxiv.org/abs/2612.02396), 1 December 2026, establish two relevant results for F.

* [Theorem 4.4, equation (4.6)](https://arxiv.org/pdf/2612.02396#page=25) gives algebraic independence of F and its first two derivatives over the rational function field. This covers orders up to two at every degree, including (1,21) and (2,13).
* [Theorem 4.6](https://arxiv.org/pdf/2612.02396#page=26) makes F transcendental over the field of globally meromorphic functions. In particular its analytic germ cannot be entire. Its Taylor radius is positive and finite, with a singularity on the boundary. Evenness forces a distinct opposite singularity. For a polynomial linear ODE of positive order, each of those two points would have to be a zero of the leading coefficient, since solutions extend locally through ordinary points. A polynomial of degree at most one cannot do this. This covers (15,1) and (23,0) and the degree-zero and degree-one parts of the other rectangles.

For reproducibility the full degree-46 scan retains all eleven maximal successful rectangles, including the four entirely covered by these arguments.

    (1,21) (2,13) (3,10) (4,7) (5,6) (6,5)
    (7,4) (8,3) (11,2) (15,1) (23,0)

The finite bounds refer only to F. Adding elementary pressure terms may change them.

## Rank certificate

Write $a_i=[z^i]F$. The constant vanishes by definition. All odd coefficients vanish since an even subgraph decomposes into cycles on a bipartite graph and taking the formal logarithm preserves parity. With even cutoff N the first unknown coefficient thus has index at least N+2.

For order r and degree d take columns indexed by $(k,j)$ for $0\le k\le r,0\le j\le d$ and rows $0\le n<N+2-r$. The entry for $z^j F^{(k)}$ is zero when $n<j$, otherwise

$$
a_{n+k-j}\frac{(n+k-j)!}{(n-j)!}.
$$

No later coefficient can contribute. Rows and columns split by parity of n and j-k respectively. The checker performs elimination in each block modulo the prime 1000000007. Denominators are invertible. Full column rank exhibits a nonvanishing rational minor, so even complex coefficients cannot give an annihilator. A deficient truncated matrix alone would not establish an ODE.

Run `python -I check.py` with Python 3.9 or later. The script lists maximal successful pairs under coordinatewise ordering at three cutoffs. Larger rectangles than the row count permits are skipped. See [output](check_output.txt) and [log](log.md).

Run `python -I audit.py` for the [exact rational rank check](audit_output.txt). Starting from the same coefficient list it clears denominators, differentiates the series iteratively and uses integer row operations on the unsplit matrices. At the seven upper corners the ranks are respectively 44, 40, 42, 42, 40, 36 and 36, each equal to the column count.

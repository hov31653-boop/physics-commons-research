# PC-13186 · Finite exclusions for differential equations of the cubic Ising pressure

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13186) · [H. Arisue and T. Fujiwara, Table I](https://arxiv.org/pdf/hep-lat/0209002#page=3)

Assuming the published even high-temperature coefficients through 46 in Table I for the reduced series F (the even-subgraph log pressure, excluding elementary factors), no nonzero homogeneous linear ODE with complex polynomial coefficients annihilates F in any of the following rectangles. Each pair gives simultaneous upper bounds on derivative order and coefficient degree in z.

    (1,21) (2,13) (3,10) (4,7) (5,6) (6,5)
    (7,4) (8,3) (11,2) (15,1) (23,0)

For example, order at most six requires degree at least six. This statement is about F only. Adding the elementary pressure terms may change the finite bounds. The data are literature inputs, not independently enumerated. D-finiteness at unrestricted complexity remains open.

## Rank certificate

Write $a_i=[z^i]F$. The constant vanishes by definition. All odd coefficients vanish since an even subgraph decomposes into cycles on a bipartite graph and taking the formal logarithm preserves parity. With even cutoff N the first unknown coefficient thus has index at least N+2.

For order r and degree d take columns indexed by $(k,j)$ for $0\le k\le r,0\le j\le d$ and rows $0\le n<N+2-r$. The entry for $z^j F^{(k)}$ is zero when $n<j$, otherwise

$$
a_{n+k-j}\frac{(n+k-j)!}{(n-j)!}.
$$

No later coefficient can contribute. Rows and columns split by parity of n and j-k respectively. The checker performs elimination in each block modulo the prime 1000000007. Denominators are invertible. Full column rank exhibits a nonvanishing rational minor, so even complex coefficients cannot give an annihilator. A deficient truncated matrix alone would not establish an ODE.

Run `python -I check.py` with Python 3.9 or later. The script lists maximal successful pairs under coordinatewise ordering at three cutoffs. Larger rectangles than the row count permits are skipped. See [output](check_output.txt) and [log](log.md).

# PC-13185 · Multiplicative independence of Ising pressure derivatives

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13185) · [Input coefficients, Arisue and Fujiwara, Table I](https://arxiv.org/pdf/hep-lat/0209002#page=3) · [Earlier linear test](https://github.com/OpenRSI-Foundation/physics-commons/issues/10795)

Conditional on Table I giving the reduced pressure coefficients through degree 46, each of these lists is multiplicatively independent modulo nonzero complex constants.

1. $z,1-z^2,F,F',\ldots,F^{(14)}$.
2. $z,1-z^2,1+z^2,F,F',\ldots,F^{(8)},P',\ldots,P^{(8)}$.

Here $P=\log 2-(3/2)\log(1-z^2)+F$. Thus two distinct power products within either list cannot be proportional, even with arbitrary integer exponents. This addresses binomials, with rational prefactors restricted to the displayed elementary factors. The earlier linear rank test did not treat arbitrary powers. General differential algebraicity remains unresolved.

## Proof

Write each non-z entry as $z^v U(t)$ with $t=z^2$ and $U(0)\ne0$. Evenness follows from bipartiteness of the cubic lattice. For derivative k the valuation is the larger of k mod 2 and 4-k for F (2-k for P with k positive), using the nonzero published coefficients. Its unit coefficient at i is the original coefficient at $m=k+v+2i$ multiplied by $m!/(m-k)!$. For P add $3/m$ to the reduced coefficient before multiplying. The first list uses i through 16 and the second through 19, hence m never exceeds 46.

Any constant product first has total valuation zero. Its units therefore multiply to a constant. Taking the logarithmic derivative times t gives a linear dependence with the original exponents among the rows of coefficients of $tU'/U$ in degrees 1 through N. For $U=1-ct$ these are $-c^i$. Otherwise solve $U B=tU'$ successively, with zero constant term for B.

For N equal to 16 and 19 the square determinants modulo 1000000007 are respectively 341089442 and 836873750. Rows use F then P in increasing order followed by elementary units in displayed order. All divisions are invertible as checked by modular inversion. Thus the rational determinants are nonzero, forcing every exponent except that of z to vanish. Valuation then eliminates that exponent too.

Run `python -I check.py` with Python 3.9+. [Output](check_output.txt) gives maximum F and P derivative orders (0 for omitted P), signs c, N and determinant. Two additional checks use smaller orders. A rational truncated log expansion independently checks the main derivative rows. Both methods share the published input. See [log](log.md).

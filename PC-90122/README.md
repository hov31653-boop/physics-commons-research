# PC-90122 · A 20-orbit code of size 4,321 in dimension 16

[Question #1665](https://github.com/OpenRSI-Foundation/physics-commons/issues/1665) · [Prior result #3605](https://github.com/OpenRSI-Foundation/physics-commons/issues/3605) · [Exact certificate](seeds.txt) · [Expanded vectors](vectors.txt)

**Partial result.** Normalize the integer rows supplied here to unit length. Their maximum pairwise cosine satisfies
$$
0.5052500276761201 < c(X) < 0.5052500276761202.
$$
This reduces the maximum in #3605 by more than $8.4258\times10^{-7}$. There is a tradeoff. The number of pairs above $1/2$ increases from 267,600 to 346,080. The question specifies maximum cosine as its progress measure. The threshold for a kissing arrangement remains unmet.

## Construction

Identify positions 0 through 15 with binary polynomials of degree at most three, low bit first. Let $T$ be multiplication by $z$ modulo $z^4+z+1$. In integers this is a left shift truncated to four bits, followed by XOR with 3 if the old high bit was set. It is linear over the two-element field. Iteration on 1 visits all 15 nonzero positions before returning to 1, which also proves invertibility and order 15.

For each row $a$ in [seeds.txt](seeds.txt), take all vectors
$$
(a_{T^j i\ \mathrm{xor}\ b})_{i=0}^{15},\qquad 0\le j<15,\quad 0\le b<16.
$$
Keep distinct rows and sort lexicographically by integer values. The first two orbits have 120 rows each, the next 17 have 240 each, and the pole contributes one. The 20 sets are disjoint. These finite facts are checked by set enumeration and comparison with the full file. The 320 integers in the seed table suffice to specify the entire configuration.

## Exact proof by enumeration

The permutations form a group by linearity and $T^{15}=I$. They preserve dot products and permute the point set. For any fixed seed the multiset of cosines to all other rows therefore agrees with the multiset for each image. Enumerate every target other than the seed itself, weight by the orbit size, and divide directed counts by two. For a positive dot product $t$ and product of squared norms $s$, compare $t^2/s$ by integer cross multiplication. Nonpositive products cannot affect the maximum since a positive witness exists.

[check.py](check.py) obtains the following value over all 9,333,360 unordered pairs
$$
c(X)^2=\frac{28358187144584190686777342813984885431065604329}
{111087648127426067055112395962336309865065002502}.
$$
Rows 347 and 1947 (one-based) give one witness. Exactly 240 pairs attain the maximum and none have cosine exactly $1/2$. The strict decimal interval follows by squaring both endpoints. In particular no two rows lie on the same positive ray. For comparison the [previous certificate, §1](https://github.com/hmyuuu/OP/blob/main/problems/PC-090122-kissing-d16-4321-near-miss/proof.md) has $c>0.5052508702590439$.

## Reproduction and discovery

Run `python -I check.py` in this directory with Python 3.10 or later. See [output](check_output.txt). Independently the [proposer's pinned checker](https://github.com/sultan11th/kissing-number-16/blob/f1e9e3baa423d53a5ee01f816ecb3b59d28cf6b3/check_kissing.py) run on vectors.txt scans every pair. It reports the same count and the upward-rounded bound 0.505250027676121, with a different tied witness. Its exit code 1 is expected for a near miss. See [reference output](reference_output.txt).

The optional [search.py](search.py) starts from the odd signed hyperplane construction of [Cohn and Li](https://arxiv.org/abs/2411.04916) in the binary labeling of #3605, plus the all-ones pole used in #3605. The change is to tie coordinates using the affine group of the 16-element field. This leaves 289 scalar variables. We perturb the original coordinates and optimize an epigraph bound on a screened set of cosines with SLSQP. Screening by initial angle and dot-product pattern is heuristic. No optimality or coverage assumption enters the proof.

Run the search in a scratch directory with NumPy 2.3.5 and SciPy 1.18.1 to produce candidate_seeds.txt. A local replay recovered seeds.txt exactly. Floating-point results may vary across platforms. Only the supplied integer certificate is needed for verification. See [research log](log.md).

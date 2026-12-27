# PC-12943 · A five-deletion stability certificate for E₆

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12943) · [Anders Houlberg, Quantitative Local Stability, pp. 1–4](https://aixiv.online/pdf/2612.06602) · [Background on semidefinite bounds](https://arxiv.org/abs/2404.18794)

**Theorem.** Let C be a 73-point kissing code on the unit five-sphere. For every orthogonal copy of the normalized 72 roots of $E_6$, at most **66** points of C have chord distance at most $1/39$ from the root set. At most **68** have distance at most $9/100$.

Houlberg reports bounds 67 at $1/85$ and 68 at $1/26$ for four classical codes. This argument addresses only the $E_6$ copy. The main additional step handles five missing roots: the remaining exceptional pattern is a clique, and the six potential replacements have incompatible projections onto its sum. This is a local obstruction. It does not decide the global kissing number.

## Normalization and matching

Multiply all vectors by $\sqrt2$ for calculations, so squared norms are 2 and distinct code vectors have inner product at most 1. The radii in the statement always refer to the original unit sphere.

Suppose 67 points match roots at radius $r=1/39$, or 69 at radius $r=9/100$. Choose exactly that many for matching. Matched roots are distinct by the unit-sphere minimum chord 1 and $2r<1$. Denote the unmatched roots by S and the remaining code vectors by X. Thus $(|S|,|X|)$ is $(5,6)$ or $(3,4)$.

For any $x\in X$ and retained root v, the spherical triangle inequality gives
$$
x\cdot v\le 2\cos(\pi/3-2\arcsin(r/2))
=1-r^2/2+\sqrt3\,r\sqrt{1-r^2/4}.
$$
Use rational upper bounds $c=2611/2500$ and $c_3=144/125$, respectively. Call a root violated if its product with x strictly exceeds the applicable bound. Only roots of S can be violated.

Let $\alpha=1733/1000>\sqrt3$. For each root, the open cap $x\cdot v>\alpha$ has angular radius below $\pi/6$ and contains at most one code vector. Because $|X|>|S|$, there is a witness $x_*$ in X with product at most $\alpha$ against **every** root, including the retained roots.

## Reduction to six coordinates

Use the simple roots with Gram matrix A having diagonal 2, entries $-1$ on the chain 1–2–3–4–5 and the edge 3–6, zero elsewhere. The leading principal determinants are $2,3,4,5,6,3$, so A is positive definite. The checker generates the roots as the reflection closure of the six simple roots. In coefficient coordinates a simple reflection subtracts $(A v)_i$ in coordinate i. This preserves integer coordinates and norm, so the closure is finite. The list has 36 nonnegative roots P and their negatives. The unique coordinatewise maximal positive root is $\theta=(1,2,3,2,1,2)$.

For each x separately apply the same reflection sequence to x and to all roots, including the labels in S, until
$u_i=x\cdot\alpha_i\ge0$ for the six simple roots $\alpha_i$. To see existence, maximize the product with the vector having all simple-root products equal to one on the orbit of x. The group permutes a finite spanning set and is finite. A negative coordinate would allow a strict increase by reflection. Now the product against a root of coefficient vector v is $v^T u$ and the squared norm is $u^T A^{-1}u$.

The violated positive roots form an upper set for coordinatewise order. All such sets of size k arise by successively removing k maximal elements, since an upper set can be removed in reverse order of any linear extension. For R the remaining positive roots it suffices to impose $v^Tu\le c$ (or $c_3$) at the maximal elements of R. Negative roots are harmless. We need not impose the strict violations when computing an upper bound.

## Finite certificates

Each test starts with the nonnegative orthant and the remaining-root constraints just described. The witness constraint is $\theta^T u\le\alpha$. Define a clique as a set of roots with every distinct pair having inner product 1. Let $w_S$ denote the sum of its vectors, represented in the current coordinates.

The [checker](check.py) establishes the following strict upper bounds below 2 for the maximum squared norm. Fractions are exact.

| Constraints | Largest squared norm |
|---|---:|
| Witness, at most three violations, bound $c_3$ | $995353/500000$ |
| Witness, four violations, bound c | $74990531/37500000$ |
| Witness, five violations forming a nonclique, bound c | $74990531/37500000$ |
| Witness, five violations forming a clique S, bound c, $w_S^Tu\le7$ | $1778357/937500$ |
| Any five-clique S containing $\theta$, all roots outside S bounded by c, $w_S^Tu\le57/10$ | $153283849/78125000$ |

In the last row the witness constraint is **absent**. The checker finds all 20 roots with inner product 1 against $\theta$, all positive, and tests the 30 choices of four mutually adjacent ones. The only removed roots in that row are the members of S, whether violated or not.

Each region is compact because its cap normal is strictly positive in coefficient coordinates, and $u\ge0$. A convex quadratic on a polytope attains its maximum at a vertex. Six independent active constraints suffice to specify each vertex. The program tries every six-plane choice, solves by rational elimination, drops singular or infeasible intersections and evaluates the norm. This includes degenerate vertices.

## Contradiction

The first row already excludes the 69 matches at radius $9/100$. For the 67 matches, $c<c_3$ so the first three rows force exactly five violations at the witness, and these are a clique. They must be all of S. Row four therefore gives $x_*\cdot w_S>7$.

For every other $x\in X$, put x in its own positive chamber. There must be a violation: otherwise $\theta^Tu\le c<\alpha$, contradicted by the zero-deletion test. The highest root has maximum product, hence belongs to the transformed S. This is still a five-clique, so the last row proves $x\cdot w_S>57/10$ back in the original coordinates. No common chamber for different vectors is assumed.

Finally $\|w_S\|^2=30$ and $\|\sum_{x\in X}x\|^2\le 6\cdot2+2\binom62=42$. Cauchy–Schwarz would require
$$
1260\ge\left(w_S\cdot\sum_{x\in X}x\right)^2
> (7+5\cdot57/10)^2=5041/4>1260 .
$$
This proves both bounds.

Run `python -I check.py` with Python 3.9+ and assertions enabled. [Exact output](check_output.txt) · [Work log](log.md).

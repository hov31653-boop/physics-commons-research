# PC-10477 · An order bound for the group preserving each real basis

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10477) · [Real MUB upper bound](https://arxiv.org/abs/quant-ph/0502024) · [Review, §9.1](https://arxiv.org/pdf/2410.23997) · [Earlier ternary restrictions #10937](https://github.com/OpenRSI-Foundation/physics-commons/issues/10937)

**Theorem.** Let $d=16n^2$ with n having an odd factor greater than one. Suppose $h=d/2+1$ real mutually unbiased bases exist. Let K be the orthogonal symmetries preserving **each** basis as a set of lines, modulo $\{\pm I\}$. Then K is a 2-group of exponent dividing four and
$$
|K|\le 2^{\nu_2(d)}.
$$
In particular in dimension 144 the order is at most 16 and each of the 73 bases splits into at least nine K-orbits. No nontrivial symmetry is assumed in deriving the necessary condition. A small or trivial kernel remains possible, so this does not exclude all complete families. Symmetries permuting the bases are outside the bound.

This uses a real version of the projector-trace approach in [the quaternionic note #11111](https://github.com/OpenRSI-Foundation/physics-commons/issues/11111). The real case has an extra parity obstruction to odd-order elements and a determinant constraint on orbit counts.

## Trace identity

K is finite, since in one basis every lift is a signed permutation. For such an orthogonal lift U let $a=\operatorname{tr}U$, $b=\operatorname{tr}U^2$, and let $f_j$ count its fixed lines in basis j. The rank-one projectors of each basis, centered by subtracting $I/d$, span a copy of the permutation module minus the constant direction. These h spaces are orthogonal by unbiasedness. Their dimensions sum to $h(d-1)=d(d+1)/2-1$, exhausting traceless symmetric matrices. Conjugation on all symmetric matrices therefore has trace
$$
\sum_j f_j-d/2=(a^2+b)/2. \tag{1}
$$
The right side follows by tracing $U\otimes U$ with the symmetrizer $(I+\mathrm{swap})/2$.

If fixed lines occur in two or more bases they all carry the same eigenvalue sign. Opposite signs would give orthogonal lines, impossible between bases. In that case every $f_j=|a|$ by taking traces in each basis. In particular, if $a\ne0$ this always applies.

## Excluding odd-order elements

Suppose there is an element of odd prime order p. Choose its lift with $U^p=I$. Every fixed line has positive sign and every nontrivial cycle has length p. Thus $f_j=a=b$ for all j. Equation (1) reduces to $(a-1)(a-d)=0$. The second case is the identity. The first gives one fixed line per basis and a common positive eigenspace of dimension $1+(d-1)/p$, by counting signed cycles with product one.

Take a unit vector on each fixed line and write G for the Gram matrix of these h vectors. The trace bound gives
$$
1+(d-1)/p\ \ge\ \operatorname{rank}G
\ \ge\ \frac{h^2}{h+h(h-1)/d}=\frac{d+2}{3}.
$$
This forces $p=3$ and equality. All nonzero eigenvalues of G are then $3/2$. Put $s=\sqrt d$. The integer matrix $S=s(G-I)$ has zero diagonal and all off-diagonal entries $\pm1$. Its two possible eigenvalues $s/2,-s$ are even. Reducing the exact identity $(S-(s/2)I)(S+sI)=0$ modulo two gives $S^2=0$. Yet modulo two $S=J-I$ with J all ones and h odd, so $S^2=S\ne0$. This excludes every odd prime order. Cauchy's theorem makes K a 2-group.

## Fixed-line types and determinants

First suppose $a\ne0$ and the class is nonidentity. Put $f=|a|$. It is a positive even integer below d. From (1) and $b\le d$ we obtain $(f-2)(f-d)\ge0$. Hence $f=2$ and $b=d$. This forces $U^2=I$ and determinant $-1$ because the negative eigenspace has dimension $d/2\pm1$.

If $a=0$, fixed lines lie in at most one basis. When $U^2=\pm I$, (1) gives d or zero fixed lines respectively. Both cases have determinant $+1$ by the even multiplicity $d/2$ of the negative eigenvalue in the first case and conjugate imaginary pairs in the second.

It remains to treat $a=0$ with $U^2$ nonscalar. The preceding nonzero-trace result applied to $U^2$ gives $b\in\{0,2,-2\}$. Equation (1) supplies at least $d/2-1>2$ fixed lines in one basis. All are fixed by $U^2$, so $b\ne0$ is impossible. Now $f_j=d/2$ in just one basis. In that basis the fixed coordinates contribute $d/2$ to the trace of $U^2$. To obtain zero trace the remaining coordinates must each contribute $-1$. They therefore occur in signed transpositions whose two signs multiply to $-1$. It follows that $U^4=I$. The fixed coordinates have balanced signs, with $d/4$ negatives, an even number. The transpositions have positive determinant, hence $\det U=+1$.

This proves the exponent assertion. As d is even, determinant descends to K. The elements fixing exactly two lines in every basis are precisely its negative-determinant elements. Their number t is either zero or $|K|/2$.

## Counting orbits basis by basis

Set $k=|K|$, $M=2^{\nu_2(d)}$ and $d=Mu$. For each basis j let $A_j,B_j$ count nonidentity elements with d and $d/2$ fixed lines there, respectively. Such elements are supported on just one basis in the fixed-line count, so $\sum_j(A_j+B_j)\le k-1$.

Suppose $k>M$. Then $l=k/M$ is an integer power of two at least two. The number of K-orbits in basis j, by averaging fixed-line counts, is
$$
\frac{d+2t+dA_j+(d/2)B_j}{k}
=\frac{2t}{k}+\frac{u(2+2A_j+B_j)}{2l}.
$$
The first term is integral and u is odd. Hence $2+2A_j+B_j$ is a positive multiple of $2l$, forcing $A_j+B_j\ge l-1$ in every basis. Consequently
$$
k-1\ge h(l-1)\ge hl/2>Ml=k,
$$
since u is an odd square at least nine and $h>2M$. This contradiction proves the bound.

## Reproduction

The proof is analytic. Run `python -I check.py` with Python 3.10+ for a finite arithmetic audit of the trace roots, parity conditions and orbit bound, including all group order candidates from the ambient projective signed permutations in dimension 144. [Output](check_output.txt) · [Log](log.md).

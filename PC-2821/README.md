# PC-2821 · The sharp borderline energy range is [0,b/2]

[Catalog problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2821) · [Denis Titov, #7325](https://github.com/OpenRSI-Foundation/physics-commons/issues/7325) · [Pinned proof, especially §§2, 3, 6, 7](https://github.com/DTitovAI/physics-commons-research/blob/4151a5af116f47bd2fc3b030afe21f63e4e58cfc/pc-2821-spherical-spacing/proof.md)

The original spacing question was answered by #7325. This extension determines the exact extremal coefficient at the weaker borderline scale studied there. It uses the local-order and comparison-set results of that work. All logarithms are natural and all pair sums are ordered.

## Statement

Let $a=\sqrt{2/\sqrt3}$ and $a_n=a\sqrt{4\pi/n}$. Write $E(X)=\sum_{x\ne y}|x-y|^{-2}$ on the unit sphere and let $e_n$ be its minimum. For fixed $b>0$, impose the chord separation
$$
\operatorname{sep}(X_n)\ge a_n(1-b/\log n).
$$
Then
$$
\lim_{n\to\infty}\max_{X_n}\frac{E(X_n)-e_n}{n^2}=\frac b2 .
$$
Moreover the set of attainable limits of the normalized excess under this constraint is the entire closed interval $[0,b/2]$. The previous empty-cap construction in #7325 proved a lower bound of $b/128$ for the liminf of some sequence.

We separate two dependencies. The range of energies *relative to any reference sequence* with relative spacing loss $O(n^{-1/6})$ uses only the geometric and local-order parts of #7325. Replacing the reference by the unrestricted minimum additionally invokes the near-minimality theorem there, including its planar Gaussian optimality input. The latter input has not been independently verified here.

## 1. Comparison at two length scales

Rescale the sphere to radius $R=\sqrt{n/(4\pi)}$, so its area is n. Use
$$
P_X(t)=n^{-1}\sum_{i\ne j}e^{-t|x_i-x_j|^2},\qquad
J(t)=(\pi/t)(1-e^{-nt/\pi}).
$$
Here the x coordinates in P are rescaled. Integrating P from zero to infinity gives $4\pi E(X)/n^2$ in the original units. The integral of the Gaussian against area from any center is J by the exact chord-cap area formula. Positive definiteness applied to counting measure minus area gives $1+P_X\ge J$.

Use the comparison sets $Y_n$ of #7325 §7 with relative loss $O(n^{-1/6})$. For any fixed $h>0$,
$$
\int_h^\infty(P_X-P_Y)\,dt=o(1).
$$
Indeed both sequences have relative spacing loss tending to zero. By local order from #7325 §3 the average local configurations approach the same rotated triangular pattern at each fixed scale. The integrated kernel is radial, $e^{-h r^2}/r^2$, and minimum distances are bounded away from zero. Disjoint small caps give a uniform $O(1+r^2)$ count up to radius r, making the truncated tails uniformly negligible. This holds along any admissible sequence, including choices maximizing E.

Retain the leading coefficient in the cap argument of #7325 §2. At loss $\epsilon$ the rescaled count satisfies
$$
N_X(r)\le \rho_X\min(\pi r^2,n)+O(1+r),\quad
\rho_X=((1-\epsilon)^2-C/n)^{-1}.
$$
In detail, complete to a saturated packing of spacing $a(1-\epsilon)$. For centers in the cap, the sum of Voronoi degrees minus six per site is at most $O(1+r)$ by planarity in the cap enlarged by twice the spacing and disjoint small caps in the boundary annulus. The cell area estimate (1) in #7325, using the tangent line to $m\tan(\pi/m)/4$ at six, gives total area at least the number of these centers times $(1-\epsilon)^2-C/n$, minus $O(1+r)$. Their cells lie in the cap enlarged by one spacing. Division gives the stated bound, with a fixed positive C for large n.

Integrating the count against $2tr e^{-tr^2}dr$ and averaging over centers yields
$$
0\le 1+P_X-J\le(\rho_X-1)J+O(1+t^{-1/2}).
$$
For fixed $0<h\le1$, $\int_0^h J=\pi\log n+O_h(1)$ by the change of variable $u=nt/\pi$. For Y the factor $\rho_Y-1$ is $O(n^{-1/6})$. For X we may take $\epsilon=b/\log n$, giving $\rho_X-1=2b/\log n+O_b(1/\log^2 n)$. Subtract the two comparisons, take n to infinity and then h to zero. The errors integrated below h are $O(h+\sqrt h)$. Thus the relative excess $(E(X)-E(Y))/n^2$ has liminf at least zero and limsup at most $b/2$.

## 2. Saturating the upper bound

Put $L=\log n$, $q=\lfloor(2b-L^{-1/2})n/L\rfloor$ and $m=n+q$ for sufficiently large n. Use the comparison set $Y_m$ on the unit sphere. A cap of area fraction $q/m$ contains at most q sites for some orientation by averaging. Remove those sites and delete further points arbitrarily until n remain. The spacing relative to $a_n$ is at least
$$
\sqrt{n/m}(1-O(m^{-1/6}))\ge1-b/L
$$
eventually, by $(1+x)^{-1/2}\ge1-x/2$ and the slack $1/(2L^{3/2})$.

On the radius-R sphere shrink this empty cap's chord radius by a factor $1-1/L$. The resulting area fraction and the minimum distance from that smaller cap to any site obey
$$
f=(1-1/L)^2q/m\sim2b/L,\qquad d\ge 2R\sqrt{q/m}/L .
$$
Let $\nu$ be area restricted to the smaller cap's complement. Its squared Gaussian kernel norm is at most $(1-f)nJ$. The cross term with counting measure is at least $n(J-(\pi/t)e^{-td^2})$ by the chord tail integral. For $L^5/n\le t\le h$ the relative tail
$$
\tau(t)=e^{-td^2}/(1-e^{-nt/\pi})
$$
is uniformly $o(1/L)$ since $td^2\ge c_b L^2$. Cauchy–Schwarz in the Gaussian kernel now gives
$$
1+P_X\ \ge\ J\frac{(1-\tau)^2}{1-f}
\ \ge\ J(1+2b/L+o(1/L))
$$
uniformly on this interval. Its J integral is $\pi(L-5\log L+\log h)+o(1)$. Below the interval retain $1+P_X\ge J$. The entire reference surplus below h is at most $o(1)+O(h+\sqrt h)$ by Section 1. Subtract, use the fixed-h tail comparison and let h decrease to zero. The limiting lower bound is $2\pi b/(4\pi)=b/2$, matching the upper bound.

## 3. Range and minimum

Compactness gives a maximum for sufficiently large n since the separation is positive and comparison sets exist. The two bounds prove the maximum statement relative to Y. For any $0<c\le b$ the same construction with c in place of b gives limit $c/2$ under the original constraint. The reference itself gives zero. Finally #7325, statement 2, gives $(E(Y_n)-e_n)/n^2\to0$, since $n^{-1/6}\log n\to0$. This transfers the entire interval to the stated normalization.

## Reproduction

The argument uses inequalities and limits. Run `python -I check.py` for finite exact checks on the floor, cap shrinkage, Gaussian Cauchy–Schwarz factor and coefficient normalization. They do not validate the external local-order or minimum-energy theorem. [Output](check_output.txt) · [Log](log.md).

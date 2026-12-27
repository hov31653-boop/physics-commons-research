# PC-1131 · A uniform bit algorithm for logarithmic energy with error below one

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1131) · [Related catalog discussion #1339](https://github.com/OpenRSI-Foundation/physics-commons/issues/1339) · [Background on a different energy target](https://arxiv.org/abs/2611.15783)

**Verification status.** [Official check, attempt 1](https://github.com/OpenRSI-Foundation/physics-commons/issues/10825#issuecomment-8126205366) returned invalid because the submitted folder has no `submission/Solution.lean`. The [Lean target](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1131) requires polynomial time. The argument below establishes a weaker complexity bound and is for mathematical review only. The [maintainer confirmed eligibility for review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10825#issuecomment-8127886737) without a Lean file or recheck.

**Partial result.** Given $N\ge2$, deterministic search in
$$
2^{O(\sqrt N(1+\log N)^{3/2})}
$$
bit operations suffices to output N rational points on the unit two-sphere with unordered logarithmic energy less than $m_N+1$. In particular the error meets the requested $C\log N$ scale. Polynomial time remains open. The construction is uniform and uses no energy asymptotics.

This adapts the [PC-9734 sweep, #10823](https://github.com/OpenRSI-Foundation/physics-commons/issues/10823) with [fixed geometric details](https://github.com/hov31653-boop/physics-commons-research/blob/1be7f3a7fe65b9b16b46b45d6136642421c7b623/PC-9734/README.md). The logarithmic case uses a different separation proof and one complex moment per order. Local rescaling allows moments to be rounded again at each merge with a bounded error. The objective is the actual discrete minimum plus a tolerance, independently of any asymptotic expansion.

## Separation and discretization

Use the two disk charts
$$
p_\sigma(u)=(2\Re u,2\Im u,\sigma(1-|u|^2))/(1+|u|^2)
$$
with $|u|\le1$. Direct expansion gives the chord
$$
d=\frac{2|f_v(u)|}{\sqrt{(1+|u|^2)(1+|v|^2)}},\qquad
f_v(u)=\begin{cases}u-v&\text{same hemisphere},\\1-\bar v u&\text{opposite hemispheres}.\end{cases}
$$

A minimizing configuration exists by compactness and divergence at collisions. For separation only, rotate any chosen point to the north pole, and extend the north chart to the complex plane. Let $v_i$ be the other planar coordinates, omitting a possible point at infinity. Moving the chosen point cannot increase its product of distances. Therefore
$$
P(u)=\prod_i(1-u/v_i),\qquad |P(u)|\le(1+|u|^2)^{(N-1)/2}.
$$
An antipodal charge contributes only a denominator in the ratio of products. On radius $R=1/\sqrt N$ this bound is below 2. By the Cauchy coefficient estimate, for $|u|<R/3$ the sum of absolute nonconstant terms is bounded by $2\sum_{j\ge1}(|u|/R)^j<1$. No zero lies there. The chord to every neighbor is at least $1/(3\sqrt N)$ by monotonicity of $2r/\sqrt{1+r^2}$.

Put $L=\lceil\log_2 N\rceil$, $M=2^{14+5L}$ and use coordinates in the two disks on the square grid of step $1/M$, assigning equator points only to the north. Rounding toward zero moves each point by at most $3/M$. A rounded minimizer satisfies the enforced minimum distance $\delta=1/(8\sqrt N)$ since $6/M<1/(3\sqrt N)-\delta$. The log energy loss is at most $24N^{5/2}/M<1/4$ by the mean value theorem.

## Sweep and state

Use the following geometric scheme from #10823. Let $s=|u|$ in the north and $2-|u|$ in the south. For longitude, normalize the planar direction by its largest absolute coordinate and use the free coordinate along one of four sides of the unit half-width square. Assign ties and poles deterministically. Partition each hemisphere and side into dyadic squares starting with two unit squares. Use consistent half-open conventions. Squared rational comparisons suffice. The polar angle as a function of s has derivative between 1 and 2, and normalizing the side coordinate to a unit direction is 1-Lipschitz. Thus a square of side w has planar diameter at most $2w$ and chord diameter at most $4w$, while chords between points are at least half their s difference.

Take the least power of two $m\ge64\sqrt N$. Each fine square of side $1/m$ holds at most one selected point. Process rows by increasing s. Before a row starting at b, take the maximal past squares satisfying $b-\sup s\ge128w$ and keep any remaining fine squares separately. This cover only coarsens on the old region. There are at most 129 remaining fine rows and $O(1/w)$ maximal qualifying squares of each size because their parents fail the test or extend past b, placing the upper edge within $258w$ of b. Distances to future points from qualifying squares are at least $64w>\delta$. Keep the recent rows exactly.

Set $D=40+8L$ and $\eta=2^{-D}$. For a qualifying square with $h=mw$ store the exact list of selected points if $h^2\le D$. Otherwise store its count and the following rounded moments for $1\le j\le D$, with c the first grid candidate in this square in fixed order:
$$
M_j=\sum_u \left(\frac{u-c}{4w}\right)^j .
$$
Ignore squares without candidates. Use the exact count for $M_0$. Empty selected sets have zero moments. Each complex rounding to the nearest grid of step $\eta$ in both components has modulus error at most $\eta$; break ties consistently.

When forming a parent from four children of side $w/2$, use the affine change $z_{\rm parent}=\alpha+z_{\rm child}/2$ for the normalized coordinates, where $\alpha=(c_{\rm child}-c)/(4w)$ and $|\alpha|\le1/2$. The binomial sum of absolute coefficients for order j is at most $(|\alpha|+1/2)^j\le1$. Thus any parent's maximum moment error is bounded by the sum of child maximum errors plus $\eta$. Lists supply exact contributions. Merge bottom up, including skipped intermediate levels, and never re-round an unchanged table. Since the whole forest has fewer than $32m^2$ nodes (16 unit roots), every moment error is at most $32m^2\eta$. This argument applies separately to every history of choices.

## Cost update

Apart from a configuration-independent constant, the log energy is a one-body term $(N-1)\sum_u\log(1+|u|^2)/2$ minus the sum over pairs of $\log|f_v(u)|$, with v the later point. Evaluate list pairs and the one-body logs to absolute error $\eta$ per logarithm. When querying a moment square put
$$
\beta=4w f'_v(c)/f_v(c).
$$
Since $|f'_v|\le1$ and $|f_v(c)|\ge32w$, one has $|\beta|\le1/8$. The approximate sum of pair logarithms is
$$
M_0\log|f_v(c)|+\Re\sum_{j=1}^D (-1)^{j+1}\beta^j M_j/j .
$$
Use log precision $\eta$ in the first term. The power series for $\log(1+z)$ gives a tail below $\eta$ per point because the normalized coordinates have modulus at most $1/2$. The moment errors cost at most $32m^2\eta$ per query by the geometric series. For each later point the queried squares are disjoint subtrees. Their moment errors therefore **sum** to at most $32m^2\eta$, by charging each rounding node once. Including the one-body, direct, constant and truncation errors, the total absolute error is bounded by
$$
(4N^2+32Nm^2)\eta < 1/4.
$$
No floating-point operations are needed. Evaluate log moduli via half the log of rational squared moduli. Positive arguments here have polynomial bit size and are bounded above and below by powers of N. Scale by powers of two into $[1,2]$ and use $2\sum_{j\ge0} x^{2j+1}/(2j+1)$ with $x=(q-1)/(q+1)$ for $\log q$, including $\log 2$. For $|x|\le1/3$ the remainder after K terms is below $3(1/3)^{2K+1}$. Increase K to absorb the scaling multiplier and achieve the specified error.

## Why minimization is valid

Start empty. Enumerate zero or one grid candidate per fine square of the next row. Check separation against recent lists and within the row, and reject total counts above N. Accumulate the stated costs, coarsen, and retain the smallest approximate cost and a predecessor for each key of total count, lists and rounded summaries. Every future increment and transition is determined by that key. Keeping a single least-cost history is therefore exact for this deterministic surrogate, even when true moments differ within one key. Finish with N points and backtrack. Comparison to the rounded optimum incurs the surrogate error twice and the mesh loss once, less than one altogether.

Each moment has magnitude at most $N+1$, using $O(D)$ bits per real component. A list point needs $O(D)$ bits. At dyadic scale h the key cost is $O((m/h)\min(h^2D,D^2))$. Summing below and above $\sqrt D$ by geometric series costs $O(mD^{3/2})$ bits. Row choices and recent lists need $O(mD)$ more. State values are excluded from keys and have polynomial bit length since they sum polynomially many rational terms of polynomial bit length. All merges use exact arithmetic before rounding. Even pairwise table comparisons and sequential scans preserve the claimed time bound.

## Checks

Run `python -I check.py` with Python 3.10+ to check dyadic merging against direct rational moments, the two chord formulas, and scalar error bounds. These tests cover the main arithmetic identities, not a production optimizer. [Output](check_output.txt) · [Log](log.md).

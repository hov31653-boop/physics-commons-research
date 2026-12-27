# A strong-coupling exclusion bound for YM-D9

Independent partial calculation for PC-141. The target is the fixed measurement in [Alpöge–Sussman, Theorem.tex, commit 3932084](https://github.com/ethanwsussman/Yang--Mills-LLM-experiment/blob/3932084a9b82fc79466b4a2faad9ec032b637445/YM4%20Lean/doc/Theorem.tex). The prior [audit #4872](https://github.com/OpenRSI-Foundation/physics-commons/issues/4872) identifies the statement. We refine the strong-coupling estimate in [#7331, proof](https://github.com/DavetheSlayer/pc-141-yang-mills/blob/623948e208e5b2b67c10068e365bec6d6b27c501/ym-d9/proof.md) using the defining SU(2) action and a weighted walk sum. No global priority claim is made.

## Result

Write $n=L^K$, $N=2L^M n$, $2L^M\ge8$, $\beta=g^{-2}$ and $s_p=1-\mathrm{Re}\,\mathrm{tr}(U_p)/2$. For $0<\beta<2\arcsin(1/18)$ let $c=\sin(\beta/2)$. For $u>1$ put
$$
W(u)=\max\{6+6(u+u^{-1}),\ 12+u^2+u^{-2}+2(u+u^{-1})\},
\quad D=\lfloor 11n/4\rfloor-1.
$$
Whenever $q=cW(u)<1$,
$$
|F_K(g)|\le 288 n^8 u^{-2D}/(1-q).
$$
Since $W(1)=18$, every fixed $G^2>1/(2\arcsin(1/18))$ admits one choice of $u$ valid uniformly for $g\ge G$. Thus for each fixed $g_0>0$, any sequence of roots as $K\to\infty$ satisfies
$$
\limsup g_K^2\le 1/(2\arcsin(1/18)).
$$
Indeed the target is strictly positive and the bound decays exponentially in $n$ for each such $G$. This applies to all branches. The earlier estimate used $18\tanh\beta<1$.

## 1. Tilted Haar covariance

Identify SU(2) with unit quaternions, with normalized Haar equal to uniform sphere measure on $S^3$ by orthogonal invariance. Multiplication by fixed unit quaternions and conjugation are orthogonal real maps. Thus each incident half-trace is a scalar product of the free link $X$ with a unit vector. Its conditional density is proportional to $\exp(h\cdot X)$, with $h$ the sum of six such vectors times $\beta$. A distinct neighboring bond affects just one staple since $N\ge8$, so $|\Delta h|\le2\beta$.

For every tilt the covariance matrix is bounded above by $I/4$. To see this, set $r=|h|$, $z=r^2/4$. The normalizer is
$$
Z=\sum_{k\ge0}a_k z^k,\qquad a_k=1/(k!(k+1)!).
$$
Indeed the first coordinate has density $2\sqrt{1-t^2}/\pi$ on $[-1,1]$ by spherical slicing. Integration by parts gives successive even moment ratios $(2k-1)/(2k+2)$ for $k\ge1$, yielding the series. For $r>0$,
$$
b(r)=\frac{\partial_r\log Z}{r}
=\frac{\sum_k a_k z^k/(k+2)}{2\sum_k a_k z^k}.
$$
This decreases from $1/4$ because its derivative in $\log z$ is half the covariance of $k$ with the decreasing function $1/(k+2)$ under the normalized series weights (pair two independent copies). The Hessian of $\log Z$ in $h$ is the covariance, with transverse eigenvalue $b$ and radial eigenvalue $b+rb'\le b$. Continuity handles zero.

Along the straight tilt segment the square root of the normalized density moves on the unit sphere of real $L^2$ of Haar measure. Its speed is $\sqrt{\mathrm{Var}(\Delta h\cdot X)}/2\le |\Delta h|/4$. Hence the angle between endpoints is at most $\beta/2$. For endpoint densities $p,p'$ the total variation distance is at most $\sqrt{1-(\int\sqrt{pp'})^2}$ by factoring their difference and using Cauchy–Schwarz. This proves the influence bound $c$.

## 2. Finite comparison and directional decay

Let $C$ be $c$ times the adjacency matrix on bonds sharing a plaquette (distinct bonds only). For a plaquette observable $s_b$ with four-bond support $B$, tilt the entire Gibbs law by $\exp(t s_b)$. At a common environment its one-link conditional changes in total variation by at most $|t|/2$ on $B$ and zero elsewhere. Indeed differentiate each event probability and bound the covariance by the product of standard deviations, at most $1/2$ since the ranges have lengths 1 and 2.

Start two chains in their respective equilibrium laws. At each step update the same uniformly random bond by maximal coupling of the conditionals (sample their common density minimum first, then the residual laws). Marginals stay stationary. For disagreement probabilities $d$ and bond count $H$, telescoping changed neighbors gives
$$
d_{new}\le [(1-1/H)I+C/H]d+|t|\mathbf1_B/(2H).
$$
The matrix has row sum below one, so iteration bounds the componentwise limsup by $|t|(I-C)^{-1}\mathbf1_B/2$. A plaquette $s_a$ on $A$ changes by at most twice the number of disagreements on $A$. Divide the expectation difference by $|t|$ and let $t\to0$ to get
$$
|\mathrm{Cov}(s_a,s_b)|\le\sum_{i\in A,j\in B}\sum_{k\ge0}(C^k)_{ij}.
$$

Lift each walk from a fixed bond to the infinite lattice and weight a step of first-coordinate midpoint displacement $x$ in lattice units by $u^{2x}$. A longitudinal bond has six opposite neighbors at displacement zero and six each at $\pm1/2$. A transverse bond has twelve at zero, one each at $\pm1$ and two each at $\pm1/2$. These give the two rows in $W$, unchanged under $u\mapsto1/u$. Either weighted walk sum of length $k$ from one start is at most $q^k$ including the factors $c$.

The bump centers are separated by $3n$ around a circle of length at least $8n$. Both radii are bounded by $n/8$, and passing from each plaquette center to a bond midpoint costs at most $1/2$. Every lift ending in $B$ from $A$ therefore has absolute displacement at least $D$. Splitting by sign bounds the walk sum into $B$ by $2u^{-2D}q^k$ per start. Sum over four starts and all lengths. For each orientation the support occupies at most $(\lfloor n/4\rfloor+1)^4\le n^4$ centers, including periodic wrapping. Each weight is at most one. Multiplying by $(6n^4)^2$ proves the result.

## 3. Reproducible example and limits

For $L=5,K=3,g^2\ge10$, take $u=3/2$. Replacing $c$ by $1/20$ gives $q\le137/144$, $D=342$, and $|F_K|<10^{-99}$. At $g_0=0.01$, each bump equals one on a centered cube of side $3/80$ since the circumradius is $3/80$. Pair distances there are below four. Using $\pi<4$ yields
$$
r(g_0)\ge 9(3/80)^8(1/100)^4/4^{12}>10^{-27}.
$$
Thus no such coupling solves this example. Run `python -I check.py` for exact arithmetic and the midpoint enumeration. This finite example makes no assumption that 5 or 3 meets the unknown theorem thresholds.

The estimate provides no lower bound on the maximum of $F_K$. The root quantifier requires a positive lower bound uniform in large $K$ for that maximum. Endpoint decay alone cannot supply one. The exclusion for fixed $g_0$ is not uniform down to zero. Neither weak-coupling asymptotics, continuum limits, component non-Gaussianity nor Lean proof verification follows here.

# PC-13187 · Joint independence under all positive integer power substitutions

## Result and attribution

The [catalog question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13187) about one two-variable pressure has already been answered in the negative by the ALLVERSE Team in [arXiv:2612.38610, Theorem 1](https://arxiv.org/pdf/2612.38610). We use their Theorem 5 and adapt their Proposition 6. The earlier transverse result is by [Li, Li, Qi and Sun](https://arxiv.org/abs/2612.02396). The contribution here is a joint statement for *different substitutions*, including the case where they have the same quadratic degree growth. We claim no priority for the single-pressure result.

Let $F(Q,V)$ be the reduced plus-boundary simple cubic Ising pressure of PC-13187, with independent longitudinal and transverse weights. Write $F_{a,b}=F(Q^a,V^b)$ for positive integers $a,b$.

**Theorem.** All members of the following indexed family together are algebraically independent over $\mathbb C(Q,V)$:

$$
\left(\partial_Q^i\partial_V^l F_{a,b}\right)_{a,b\ge1,\ i,l\ge0}.
$$

The same holds separately with $F$ replaced throughout by $\exp F$. In particular one may take the entire mixed derivative families at $(Q,V)$ and $(Q^4,V^2)$ together. The substitutions still involve two independent indeterminates. This gives no conclusion on the diagonal $Q=V$.

## Input

Take $G=F$ or $G=\exp F$. Theorem 5 of the ALLVERSE preprint gives

$$
\deg_Q [V^n]G\le n^2/4,\qquad
[Q^{k^2-j} V^{2k}]G=h_j \quad(0\le j<k),
$$

$$
H(z)=\sum_{j\ge0}h_jz^j=\Theta(z)E(z),\qquad
\Theta(z)=\sum_{u\in\mathbb Z}z^{u^2},\qquad
E(z)=\prod_{m\ge1}(1-z^m)^{-4}.
$$

This is the only external Ising theorem needed. We work in the fraction field of $\mathbb C[Q][[V]]$. Euler operators $\theta=Q\partial_Q$ and $\delta=V\partial_V$ are interchangeable with ordinary derivatives in every finite rectangular array by invertible triangular changes over the base field.

## 1. Separating the dilated counting series

Put $D=z\,d/dz$. For a finite set of distinct positive integers a, suppose

$$
\sum_a L_a(z,D) H(z^a)=B(z)
$$

where B is polynomial, and each L is a finite sum of powers of D with polynomial coefficients on the left. Then all L vanish.

To prove this, suppose some operator is nonzero. Choose an odd prime p exceeding every a, with $\zeta=\exp(2\pi i/p)$ avoiding the finitely many zeros of all nonzero leading coefficients. Approach $z=\zeta e^{-t}$ with real $t\downarrow0$. On this ray D acts as $-d/dt$. We show that, with $C_a=4\sum_{q\ge1}q^{-2}/(ap^2)>0$,

$$
\log|H(z^a)|=C_a/t+o(1/t),\qquad
\frac{D^r H(z^a)}{H(z^a)}\sim C_a^r t^{-2r}\quad(r\ge1).
$$

Indeed, for the product take its analytic logarithm given by the convergent series. For every fixed integer $r\ge0$,

$$
t^{r+1}D^r\log E(z^a)=
4t^{r+1}\sum_{k\ge1}\frac{(ak)^r}{k}
\sum_{m\ge1}m^r \zeta^{akm}e^{-aktm}.
$$

For fixed k, multiplying the inner sum by $(akt)^{r+1}$ yields a Riemann sum for $x^r e^{-x}$ split by residues modulo p. Its limit is $r!$ if p divides k and zero otherwise. The absolute value after this rescaling is bounded uniformly: $u^{r+1}\sum_{m\ge1}m^r e^{-um}$ is bounded near zero by the same Riemann sum and for $u\ge1$ by exponential decay. Thus the outer terms are dominated by a constant times $1/(ak^2)$. The limit is $r! C_a$. For $r=0$ take the real part for log modulus. For positive r the product rule for derivatives of an exponential gives the leading term $(D\log E)^r$ after division by E. Any other term has fewer than r factors of positive derivative orders summing to r, hence is $O(t^{-2r+1})$.

For the theta factor, splitting the Gaussian sum into residue classes gives

$$
\sqrt t\,\Theta(z^a)\longrightarrow
\frac{\sqrt{\pi/a}}{p}\sum_{u\bmod p}\zeta^{a u^2}\ne0 .
$$

The squared modulus of the finite sum is p: change $(u,v)$ to $(u-v,u+v)$ in the double sum and sum the resulting characters. Absolute Gaussian moment sums give $D^r\Theta(z^a)=O(t^{-r-1/2})$ by the same rescaling. Thus each derivative falling on theta instead of E loses at least one power of $t^{-1}$. This proves the displayed asymptotics.

The identity of series is analytic inside the unit disk. Divide it by $H(z^{a_0}) t^{-2r_0}$, where $a_0$ is the smallest active a and $r_0$ the order of its operator. The corresponding term tends to its leading coefficient at $\zeta$ times $C_{a_0}^{r_0}$, including when the order is zero. All larger a are exponentially smaller because $C_a<C_{a_0}$. The polynomial side tends to zero after division. This is impossible.

## 2. Extracting a common upper edge

Suppose there is a polynomial relation P after clearing denominators. Use variables $U_\nu=\theta^i\delta^l G(Q^a,V^b)$ indexed by $\nu=(a,b,i,l)$ in a finite set. Choose P of minimal total degree in the derivative variables, discarding unused variables. Each evaluated gradient component $P_\nu(U)$ is nonzero by minimality and characteristic zero.

Write $\lambda_\nu=a/(4b^2)$, so that the Q-degree at V-order m is at most $\lambda_\nu m^2$. Put $\lambda=\max\lambda_\nu$. Let s be the **minimum V-order among gradient components at this maximum only**, and for these maximum indices put $A_\nu(Q)=[V^s]P_\nu(U)$. Some A is nonzero.

Let n run through positive multiples of twice the least common multiple of all b. Then $M=\lambda n^2$ is integral. Truncate each variable to orders below n to obtain W. At order $n+s<2n$, Taylor expansion in the discarded tails gives

$$
[V^{n+s}]P(W)=
-\sum_\nu\sum_{u=0}^s [V^u]P_\nu(U)\ [V^{n+s-u}]U_\nu .
$$

The left has degree at most $C+\lambda((n-1)^2+(s+1)^2)$ for large n, where C bounds Q-degrees of coefficients of P. Indeed the nonnegative orders in each product sum to at most $n+s$ and are capped by $n-1$. Concentrating the sum into the largest allowed entries maximizes its sum of squares. On the right, a smaller slope contributes degree at most $C'+\lambda_\nu(n+s)^2$, with $C'$ fixed since only finitely many low coefficients of gradients are used. Both bounds fall below $M-j$ for each fixed nonnegative j as n grows. At maximum slope all terms with $u<s$ vanish. Hence

$$
0=[Q^{M-j}]\sum_{\lambda_\nu=\lambda} A_\nu(Q)[V^n]U_\nu .
$$

## 3. Resolving ties

At maximum slope a determines b uniquely. Write $A_\nu=\sum_{d=0}^B c_{\nu d} Q^d$. Define $g_a(m)=[z^m]H(z^a)$, zero off multiples of a. Since $n=2bk$ and $M=ak^2$, the stable coefficient at deficit $j+d$ is exactly $g_a(j+d)$ for all sufficiently large n. Euler derivatives multiply by $(M-j-d)^i n^l$, with zeroth powers interpreted as one. Thus for each fixed j,

$$
\sum_{a,d} R_{a,d}(n,j)g_a(j+d)=0,\qquad
R_{a,d}(v,X)=\sum_{i,l} c_{(a,b,i,l),d}(\lambda v^2-X-d)^i v^l .
$$

Only maximal indices occur here. This is a polynomial identity in v since it holds at infinitely many n. At least one R is nonzero because $(v,X)\mapsto(\lambda v^2-X-d,v)$ is polynomially invertible. Extract one power of v yielding polynomials $p_{a,d}(X)$ not all zero. They satisfy the recurrence for every j, even though the stabilization threshold depended on j.

Multiply by $z^{j+B}$ and sum over j. Removing the finitely many initial terms gives a polynomial right side and the left side

$$
\sum_a\sum_{d=0}^B z^{B-d}p_{a,d}(D-d) H(z^a).
$$

Some operator is nonzero: for each a the powers $z^{B-d}$ are distinct and translation of a nonzero polynomial in D preserves nonvanishing. Section 1 gives the contradiction. This completes the proof.

## Verification scope

The proof uses the stable band from the ALLVERSE preprint as input. The accompanying standard-library check exercises the coefficient indexing, the finite Gauss sums via exact character counts, and the recurrence-to-operator conversion. It does not certify the analytic argument or reprove the stable band. Run `python -I check.py` from this directory. [Output](check_output.txt) · [Work log](log.md).



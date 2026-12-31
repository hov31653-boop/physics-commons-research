# Shifting the transfer errors for 66 through 179

We prove the same two-dimensional kernel formula at $66\le n\le179$. This supplement uses the notation of [the main proof](proof.md), the [transfer test](range-extension.md) and the [conditional dephasing estimate](middle.md). The latter estimate does not use the lower endpoint 180 in its proof. All frequency comparisons below are certified in [tilt.py](tilt.py) using [tilt.jsonl](tilt.jsonl).

## 1. Splitting by the scalar part of the compression

Let $A=|a|^2$, $B=\sum_i(1-s_i^2)$ and $\lambda=A/B$ when $B>0$. Recall $0\le A\le B/3$, $s_i^2\le1-A$, and the available linear budget per unit $B$ is $p+q-(3p-q)\lambda$. If $B=0$ the errors below vanish and only the pointwise transfer inequalities are needed.

Each size has a threshold $a_*$ and two parameter sets. For $A\ge a_*$ use the transfer test with no shift, keeping $s_i^2\le1-a_*$ in the completion of the square. For $A\le a_*$ use a scalar parameter $0<t<1$ and the operator $D=S(a)\otimes I$. Replace $d_i$ by

$$
z_i=d_i+t s_i D e_i,\qquad J_iw=s_i(I-tD)e_i+z_i.
$$

These errors still have second Schmidt support in the rank-two plane. As in [the preceding supplement, §1](middle.md), the real part of $\langle J_iw,D e_i\rangle$ vanishes and $\langle e_i,D e_i\rangle=A$. Hence

$$
\sum_i\|z_i\|^2=B-t(2-t)A(3-B),\qquad
\sum_i\langle z_i,Fz_i\rangle\le t^2 A(3-B). \tag{1}
$$

For the second inequality, only the component in the tensor square of the plane contributes to swap expectation. The old error projects there to $a_i w$, which is alternating. The positive contribution is therefore bounded by the squared norm of the added component, using $\|D\|^2=A$. These statements include $t=0$.

## 2. Transfer with the shifted symmetric vectors

Use the adjusted symmetric loss $L$ and alternating residual $Q$ specified in Section 3 below. For each $l$ with $h=Q(l)/3>0$ the two target frequencies are $u=-2-l$ in the symmetric sector and $v=2-l$ in the alternating sector. As in [the finite extension](finite-extension.md), the sum of the two squared projections of $J_i w$ equals $\|\Pi_l w\|^2$. For a positive charge $R>h$, the elementary inequality

$$
h\|f+z\|^2\le R\|f\|^2+\frac{hR}{R-h}\|z\|^2
$$

follows by completing the square. Apply it to each target with $f$ the corresponding component of $s_i(I-tD)e_i$. Use $W=hR/(R-h)$ on the error at this target. Frequencies used by distinct inputs are disjoint. Unused weights and charges are zero.

For the unshifted large-$A$ case take $R_s(u)=L(u)/(1-a_*)$ and $W(v)=h$ directly since $e_i$ has no alternating part.

In the small-$A$ case define

$$
C_u=\max\{L(u)/L(2-u),L(2-u)/L(u)\},\quad
R_s(u)=\frac{L(u)}{1+t^2 C_u},\qquad
R_a(v)=\frac{L(-2-v)}{t^2}.
$$

The checker verifies positivity of the necessary losses and both charge inequalities $R>h$. We claim that the sum of the charges on $s_i(I-tD)e_i$ is at most $\langle e_i,L(H)e_i\rangle$. For $A=0$ this is immediate. Otherwise write $J=D/\sqrt A$ and $C=S(a/\sqrt A)\otimes S(a/\sqrt A)$. Then $J$ is an involution commuting with $C$, which commutes with $F,H$. The identities $HJ=J(-H+2C)$ and $FJ=JCF$ give two orthogonal cases.

* On $C=+1$, $J$ reflects a symmetric frequency $u$ to the symmetric frequency $2-u$. On this pair the norm of $J$ in the squared norm weighted by $L$ is at most $\sqrt{C_u}$. If at least one target is used, both losses are positive and we may charge both symmetric frequencies using the displayed formula even if one was unused. The factor in the squared norm is at most
$$
s_i^2(1+t\sqrt{A C_u})^2/(1+t^2 C_u)\le(1-A)(1+A)\le1
$$
by Cauchy–Schwarz. Pairs with no charged target cost nothing.
* On $C=-1$, a symmetric input at $x$ maps to the alternating frequency $-2-x$. Its two possible charges are bounded by $s_i^2 L(x)$ and $s_i^2 A L(x)$, respectively. Their sum is at most $L(x)$.

Thus it suffices to control $\sum_i\langle z_i,W(H)z_i\rangle$ by the linear budget. This comparison uses no lower bound on the size of the defect.

**Sharper paired estimate for 66 through 72.** On the positive sector of $C$ the map in the weighted norm interchanges two orthogonal spaces with scale factors $\sqrt{C_u}$ and $1/\sqrt{C_u}$. Its Hermitian part has norm at most $h=(\sqrt{C_u}+1/\sqrt{C_u})/2$, as follows by identifying the two spaces with the unitary involution $J$. The squared norm factor before division by the common charge denominator is therefore bounded by

$$
(1-A)(1+2t\sqrt A h+t^2 A C_u)
\le 1+2t\sqrt A h-A(1-t^2 C_u).
$$

When $t^2 C_u<1$, the last expression is at most $1+t^2h^2/(1-t^2 C_u)$ by completing the square. Use the smaller of this and the previous denominator $1+t^2 C_u$. The negative sector needs only that the denominator be at least one.

## 3. Tail and recurrence details

For n = 80 through 179 the profiles use $p=1+p_0/m$, $q=1+q_0/m$ and a parameter $k_0$ specifying a central alternating radius $2\sqrt{k_0m}$. The symmetric radius is five larger, accommodating both reflections used above. Outside these windows set the adjusted residuals to zero. To compensate, in each sector independently, let $T$ be the maximum positive part of the raw residual ($-L$ or $Q$ before adjustment) divided by $(x-b)^2/m$ on that tail, taking zero on an empty tail. Add $T\pi/(1-\pi)$ times $(x-b)^2/m$ on the central range, where $\pi$ bounds the tail probability after reweighting by $(x-b)^2$. This is the same mass comparison as [Section 4 of the range extension](range-extension.md). Adjustments precede the transfer, so they apply to $e_i,w$.

For the reweighted vector the rank is at most $2(m+1)$. Let $u_0$ be the smallest absolute frequency on the tail. From the product-state calculation in Section 5 of the main proof, before using the subgaussian bound, one has

$$
\Pr(|l|\ge u_0)\le4(m+1)e^{-t' u_0}\cosh(2t')^{m/2}
$$

for any $t'>0$. Optimizing at $2t'=\operatorname{arctanh}(u_0/m)$ (by a limit at one), the positive decay exponent is

$$
\frac m4\big[(1+x)\log(1+x)+(1-x)\log(1-x)\big]
=\sum_{j\ge1}\frac{m x^{2j}}{4j(2j-1)},\qquad x=u_0/m.
$$

Use the first 18 nonnegative terms, capped at 20 and rounded down to twelve decimal places, or the original exponent $k_0$ if larger. An empty tail has $T=0$. The checker uses a lower Taylor sum for the exponential. For the integral enclosures it uses the same scaled backward differences as [bridge.py](bridge.py), checking at each $n$ that the accumulated error in units of $10^{-18}$ is at most $m^2(1+10^{18}(2m+16m^3)/2^n)<10^{10}$. This includes the nonlinear secular parameter.

The last error bound retains the division by $m+j\ge m$ in the recurrence for the omitted terms. The rounding term remains one unit per step.

**Smooth allowance at 66 through 79.** For these fourteen sizes we keep every frequency. Put $r=67/50$ and $c=(r^2+r^{-2})/2$. Let $N$ be an upper bound for $c^{m/2}$ obtained by multiplying $c^n$ by an upper enclosure of $\sqrt c$. At frequency $x$ add to the residual in its sector

$$
\frac{\gamma(x-b)^2}{m}\left(1-\frac{r^x+r^{-x}}{4(m+1)N}\right).
$$

The expectation of this addition is nonnegative for $\gamma\ge0$ by the same reweighted hyperbolic cosine bound at $t'=\log r$. This allows a negative adjustment at very large frequencies while charging the rest of the sector. For these rows the first profile integer divided by 10000 gives $\gamma$ in the alternating sector. The symmetric sector uses one twentieth of that value. The remaining three parameters are in hundredths and the fourteen coefficients are in ten-billionths.

## 4. Checking the cost

For 66 through 68, use the same conditional dephasing argument as [middle.md, Section 3](middle.md), now with width squares $c_i n$ where $(c_1,c_2,c_3)=(9/5,29/10,37/10)$. Start each error bound at $z_i=\sqrt{c_i n}$ and update it successively by $z_i\gets\sqrt{z_i^2+4(n+z_i)/c_j}$ for $j>i$, as obtained by expanding the squared norm in that argument. The second moment is bounded by $4n+1+2(\sum_j 6/c_j+\sqrt{2\sum_i z_i^2})$. Each new square root is rounded upward to six decimal places.

Each profile supplies fourteen nonnegative coefficients for the following functions, in order. Write $s$ for the swap sign, $g(x)=(x^3-(3m-2)x)/m$.

$$
x,\quad x^2/m,\quad g(x),\quad
e^{-h^2}\cosh(hx/\sqrt m)\ (h=1,1.5,2,2.5,3,3.5),\quad
s,\quad sx,\quad -sx,\quad -x,\quad -g(x).
$$

For each unit rank-two vector the corresponding expectation bounds, except for swap, are $3$, $(2m+(37/4)\sqrt n+27)/m$, $24\theta/m$, six copies of $2$, then $4,4,3,24\theta/m$ after the swap slot. These follow from [the moment estimates](range-extension.md), [the refinement](middle.md) and the main proof. The triple argument for $\theta$ applies here verbatim since the intersection graph calculation needs only $m\ge5$ with $2m-11>0$.

For clarity, the sharper first moment bound here follows directly from [the Gaussian inequality (1)](../proof.md). For a unit Schmidt vector $\sum_{i=1}^2 x_i u_i\otimes v_i$, apply Cauchy–Schwarz to the two arrays $\sqrt{x_i x_j}\langle u_i,S_k u_j\rangle$ and $\sqrt{x_i x_j}\langle v_i,S_k v_j\rangle$. For $U=\sum_i x_i u_i u_i^\dagger$ the first squared norm is at most $(\operatorname{tr}U)^2+\operatorname{tr}(U^2)\le3$, and likewise for the other array. Thus $|\langle H\rangle|\le3$.

The second moment argument of [middle.md, §3](middle.md) works for each $n\ge2$. The three width squares $jn$ are positive, and the update inequality there uses only $n>0$. Substituting its norm bounds gives $4n+1+22+2\sqrt{64n/3}+2\sqrt{58/9}\le 2m+(37/4)\sqrt n+27$ independently of the certificate range. The refined widths above use the same update before its last simplification.

Add the largest pointwise shortfall of the linear combination against $W$ to its cost, using zero as the placeholder bound for the swap slot. Call the result $E$ and the swap coefficient $c$. The true summed cost is at most $E\sum_i\|z_i\|^2+c\sum_i\langle z_i,Fz_i\rangle$. By (1), in the unshifted case it suffices that $E<\min(p+q,4q/3)$. In the shifted case set $G=t(2-t)E-ct^2$. The checker verifies $G\ge0$. Since $A(3-B)/B=3\lambda-A\ge\max(0,3\lambda-a_*)$, it suffices that

$$
E-G\max(0,3\lambda-a_*)<p+q-(3p-q)\lambda .
$$

Both sides are piecewise linear, so the tests at $0,a_*/3,1/3$ suffice.

The JSON lines store $n$, threshold in hundredths, then the small and large profiles. For n ≥ 80 the four profile parameters $k_0,t,p_0,q_0$ are in hundredths, followed by coefficients in billionths. Numerical optimization was used only to find candidates. To certify each one the script bounds the hyperbolic cosine from below by forty terms rounded down and the denominator exponential from above by a Taylor sum with a geometric tail. All 228 comparisons use rational arithmetic.

The later [interval estimates](intervals.md) cover $47\le n\le65$ and the [joint certificates](joint.md) cover $13\le n\le46$. Together with the [other ranges](README.md) these complete the two-dimensional kernel case for every $n\ge2$.

# Two-dimensional kernel at n = 12 and n = 180 through 319

This supplement extends the [transfer test](range-extension.md) in both directions. Together with the preceding work it gives the conjectured value for $k=2^n-2$ at $2\le n\le12$ and $n\ge180$. The proof here uses the notation of the [main proof](proof.md) and the [range extension](range-extension.md). In particular $s$ as a function of frequency is the sign of swap, whereas $s_i$ denotes a singular value of the compression.

## 1. Properties of the three errors

Write $A=A_0=|a|^2$, $b_i=1-s_i^2=\|d_i\|^2$ and $B=\sum_i b_i$. We have $A\le B/3$. The inequalities below concern the distribution $y$ obtained by summing the spectral measures of the **unnormalized** errors $d_i$ and dividing by $B$ when $B>0$. If $B=0$, the transfer error cost is already zero, so only the pointwise transfer inequalities are needed. In that case use the first case below at 12.

First, $b_i\ge A+2s_i|a_i|$ from the two antipodal Bloch vectors along axis $i$. On compressing the first factor of $d_i$ to the kernel plane we get $a_i w$, and the remainder has first factor orthogonal to the plane and second factor in the plane. Consequently

$$
s y=-\sum_i a_i^2/B\le0 .
$$

Here and below $sy$ is the expectation of the swap sign. Write $r_l=l$. Also $(sr)y\le4$ by the bound on $HF$ in Section 4 of the main proof.

We need the additional inequality $ry\ge-1-\max_i b_i$. To verify it, write $J_i=S_i\otimes I$, $T_i=I\otimes\tau_i$ on the second kernel plane, and $K_i=-J_i T_i$. We have $e_i=-T_i w$ since $w$ is the singlet. Then $\langle K_i\rangle_w=s_i$, $K_i^2=I$ and $d_i=-T_i(K_i-s_i)w$. Hence $\langle d_i,K_i d_i\rangle=-s_i b_i$. The second-factor compression of $H$ is

$$
S(a)\otimes I-\sum_{j=1}^3 s_j K_j .
$$

For $D=S(a)\otimes I$, $\langle w,Dw\rangle=A$ and $\langle e_i,D e_i\rangle=A$. The relation $J_i D J_i=-D+2a_i J_i$ gives $\langle J_i w,D J_i w\rangle=-A+2a_i^2$. The real part of $\langle J_i w,D e_i\rangle$ vanishes by $\{J_i,D\}=2a_i I$ and $\langle w,T_i w\rangle=0$. Thus $\langle d_i,Dd_i\rangle=-A b_i+2a_i^2$. Bounding the two terms with $j\ne i$ by their norms gives

$$
\langle d_i,Hd_i\rangle\ge (s_i^2-A-2\sqrt{1-A})b_i\ge(-1-b_i)b_i .
$$

## 2. Four rational certificates for n = 12

Use Section 2 of the range extension on each normalized nonzero error, then average its three measures $y,g,t$ with weights $b_i/B$. All its inequalities are linear. There is a useful additional pair of inequalities for each normalized coefficient row $a'$ of that section:

$$
|a'y-a't/2|\le(sa')g-a'g/2.
$$

Indeed, for one monomial $T$ take the Hermitian two-by-two matrices $C_{ij}=\sqrt{x_i x_j}\langle u_i,T u_j\rangle$ and $D_{ij}=\sqrt{x_i x_j}\langle v_i,T v_j\rangle$ in the Schmidt decomposition used there. Subtracting half the product of their traces from the entrywise bilinear pairing amounts to pairing their traceless parts. Bound by the mean of the squared Frobenius norms of those parts, then sum over the monomials.

Put $\lambda=A/B$. Cover the parameters with the following closed boxes. The last columns are the slopes of the transfer test.

| $B$ | $\lambda$ | $p$ | $q$ |
|---|---|---|---|
| $[0,3]$ | $[0,0.29]$ | 0.86 | 1.18 |
| $[0,0.5]$ | $[0.29,1/3]$ | 0.59 | 1.455 |
| $[0.5,1.5]$ | $[0.29,1/3]$ | 0.88 | 1.19 |
| $[1.5,3]$ | $[0.29,1/3]$ | 0.89 | 1.18 |

For lower and upper box endpoints denoted by subscripts minus and plus, let $b_*=\min(1,B_+(1-2\lambda_-))$. This bounds $\max b_i$ since each of the other two is at least $A$. We use $-sy\le\lambda_+$. If $b_*<1$ the inequality $2s_i|a_i|\le b_i-A$ also gives

$$
-sy\le \frac{(\sum_i(b_i-A))^2}{4B(1-b_*)}
\le\frac{B_+(1-3\lambda_-)^2}{4(1-b_*)}.
$$

In (A) of the transfer test, the symmetric weight can be reduced to $hL(u)/(L(u)-(1-B_-\lambda_-)h)$. This follows by retaining $s_i^2\le1-A\le1-B_-\lambda_-$ in the same completion of the square. The budget is the smaller endpoint value of $p+q-(3p-q)\lambda$.

[small_dual.py](small_dual.py) adds the inequalities just proved. At 12 the slopes in [multipliers.json](multipliers.json) are in thousandths and the nonnegative dual multipliers in ten-millionths. With rounding residuals charged as before, all four ratios are below one.

## 3. A second-moment refinement

For any unit Schmidt-rank-at-most-two vector and $180\le n\le319$ we use

$$
\mathbb E l^2\le 2m+(37/4)\sqrt n+27.
$$

In the localization proof of Section 3 of the main proof use Gaussian widths with squares $n,2n,3n$ in that order. After conditioning on the three outcomes in the second factor, choose a Pauli frame in which the reduced state of the first qubit is diagonal. Dephasing the first qubit in that basis leaves a mixture of products, with expectation of $K$ bounded by $n$ in absolute value. It leaves the scalar and longitudinal terms unchanged. The two transverse terms have zero first-factor mean, so the error is bounded by the sum of two standard deviations of the corresponding rotated second-factor observables. By Cauchy–Schwarz this is at most $\sqrt2$ times the square root of the sum of the three second moments about the rotated outcome coordinates. This sum is rotation invariant, even for noncommuting observables, by orthogonality. Averaging over outcomes gives an error at most $\sqrt{2\sum_i r_i^2}$ for final norms $r_i=\|(x_i-B_i)\psi\|$.

At a later isometry with width squared $jn$, the norm update is bounded by $\sqrt{r^2+4n/j+4r/j}\le\sqrt{(r+2/j)^2+4n/j}$ using the two commutator estimates as in Section 3 of the range extension. Thus the three final norms are bounded respectively by

$$
\sqrt{13n/3}+5/3,\qquad \sqrt{10n/3}+2/3,\qquad \sqrt{3n}.
$$

The disturbance of $K$ is at most $\sum_{j=1}^3 6/j=11$. Hence $\|K\|\le n+11+\sqrt{64n/3}+\sqrt{58/9}$ by the triangle inequality. The claimed estimate follows from $H^2$ compressing to $mI-2K$.

## 4. Certificate for 180 through 319

Use the recurrence in Section 5 of the range extension with the same error $10^{-8}$. The omitted terms per step are bounded by $(2\cdot640^2+16\cdot640^4)/2^{180}<10^{-18}$. Choose $p=1+4/m$ and $q=1+6/m$. Take central ranges $u^2\le68m$ and $l^2\le64m$. As in Section 4 there, the reweighted probability outside is at most $4(m+1)e^{-16}<1/2001$. The script bounds both tails by twice the squared displacement divided by $m$. The central residual allowance is therefore the squared displacement divided by $1000m$.

After applying (A) at equality to obtain $W$, use the following function at all frequencies $x$:

$$
G(x)=0.491x^2+\frac{24}{19}\cosh\left(\frac{3x}{2\sqrt m}\right)+4s(x)
+1.5s(x)x-0.78x-\frac{1.09}{m}(x^3-(3m-2)x).
$$

[middle.py](middle.py) computes an upper bound $c$ on $\max_x(mW(x)-G(x))$ by using the first twenty terms of the hyperbolic cosine series rounded down. Its expectation bound uses Section 1 above and the second-moment refinement. The hyperbolic cosine term contributes at most $(24/19)2e^{9/4}<24$ by the main proof. We have $|\mathbb E[x^3-(3m-2)x]|\le24\theta$ by the triple-product estimate of the range extension. Thus the checker compares

$$
c+0.491\big(2m+(37/4)\sqrt n+27\big)+24+6+0.78\cdot3+1.09\cdot24\theta/m
$$

with $4qm/3$. This is strictly smaller in all 140 cases. The bound involving $s$ is needed only for the weighted collection of errors, as this is exactly the measure used to pay the transfer costs.

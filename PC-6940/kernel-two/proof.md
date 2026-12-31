# A two-dimensional kernel for the anticommuting Pauli witness

Eric·zhou (hustibpe) · PC-6940 · Partial result for expert review

## 1. Statement and reduction

Use the $m=2n+1$ anticommuting Pauli strings $S_j$ of [PC-6940](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6940), acting on dimension $d=2^n$. They are the all-$Z$ string and a single $X$ or $Y$ with $Z$ on the less significant bits and identity on the more significant bits. Write $M(n,k)$ for the maximum expectation of $\sum_j S_j\otimes S_j^T$ at Schmidt number at most $k$. Let $\mu(n,k)$ be the maximum adjacency spectral radius of an induced $k$-vertex subgraph of the binary $n$-cube.

**Theorem.** For every $n\ge2$, put $k=d-2$. Then

$$
M(n,k)=1+2\mu(n,k)=m-2\alpha,\qquad
\frac1\alpha=\sum_{j=1}^{n-1}\frac{\binom{n-1}{j}}{2j-\alpha},\qquad 0<\alpha<2.
$$

Deleting the endpoints of any edge attains the graph optimum. This settles the two-dimensional kernel case. The unrestricted conjecture remains open here.

We use the matrix and secular-equation ideas of [Han](https://github.com/OpenRSI-Foundation/physics-commons/issues/7321) and the frequency and integral method of [Qian, §§1–3 and the change of variables in §4](https://github.com/QingyunQian/OpenProblemHunter/blob/361a041dd2e70fd24428c1e2762c54ab468be13d/problems/quantum-information/PC-006940-pauli-threshold/proof.md). Their kernel has dimension one. The main additional step here is to couple the two swap sectors for a rank-two kernel. We include all bounds used below.

By convexity, consider a pure state with coefficient matrix $X$ of rank at most $d-2$ and Hilbert–Schmidt norm one. The witness is $\langle X,\sum_j S_j X S_j\rangle$. For every even subset $A$ of the generator indices let $T_A=i^{|A|/2}\prod_{j\in A} S_j$ in increasing order. These Hermitian unitaries have distinct simultaneous conjugation signs, negative precisely on $A$. Thus $T_A/\sqrt d$ form an orthonormal basis of $d^2$ eigenmatrices, with eigenvalues $m-2|A|$.

Take any rank-two orthogonal projection $P$ into the right kernel of $X$ and put $\rho=P/2$, $r_A=\operatorname{tr}(\rho T_A)$. For the coefficients $x_A$ of $X$, $\operatorname{tr}(\rho X)=0$ gives $x_\varnothing=-\sum_{A\ne\varnothing}r_A x_A$. Weighted Cauchy–Schwarz shows that it suffices to prove

$$
\sum_{A\ne\varnothing}\frac{r_A^2}{|A|-\alpha}\le1/\alpha. \tag{1}
$$

Indeed this implies $\sum_A |A||x_A|^2\ge\alpha$. The secular equation has a unique root by monotonicity and endpoint signs. Also $\alpha\le 2(n-1)/2^{n-1}$ by the weighted arithmetic-harmonic mean inequality for $2j-\alpha$ with weights $\binom{n-1}j$, $j\ge1$.

For the two endpoints of a coordinate edge, take $P$ diagonal on these endpoints. Only complete $X,Y$ pairs away from the varying bit contribute, with $r_A^2=1$ there. Indeed a lone flip has zero diagonal and a complete pair gives a single $Z$ up to sign. The all-$Z$ generator cannot accompany just complete pairs in an even set. Thus the enumerator $F_\rho(t)=\sum_A r_A^2t^{|A|}$ is $(1+t^2)^{n-1}$ and (1) is an equality. Choose $x_\varnothing=-1/\alpha$, $x_A=r_A/(|A|-\alpha)$ otherwise, then normalize. The resulting diagonal matrix vanishes at both endpoints since every contributing $T_A$ has the same value there. Its Rayleigh quotient is $m-2\alpha$. On diagonal matrices the action is identity plus twice cube adjacency. Conversely a vector on any $k$ vertices gives a feasible diagonal matrix. This proves attainment and graph optimality once (1) holds. For $n=2$ the upper bound follows also from $M(n,k)\le k+1$ in [our earlier proof, §2](../proof.md).

## 2. The spectral measures and their first moments

On two copies of the single-register space let $H=\sum_j S_j\otimes S_j$, with **no transpose**, and let $F$ be swap. The summands commute. Their product is $(-1)^n I$ by the Pauli pairs, so the spectrum consists of integers $l\equiv1\bmod4$ in $[-m,m]$. Define

$$
f_l(t)=\Re[(1+it)^{(m+l)/2}(1-it)^{(m-l)/2}].
$$

Expanding the real part of the commuting product gives $\sum_A t^{|A|}T_A\otimes T_A=f_H(t)$ by functional calculus. At $t=1$ the left side equals $dF$ by orthonormality of the Hermitian basis. Since $f_l(1)=2^{m/2}\cos(l\pi/4)$, symmetric frequencies are $1\bmod8$ and alternating frequencies are $-3\bmod8$.

Let $w$ be the unit alternating tensor of an orthonormal basis for $P$. For any Pauli frame $\tau_1,\tau_2,\tau_3$ on $P$ the $e_i=(\tau_i\otimes I)w$ are an orthonormal basis of its symmetric square (tracelessness and the reduced state $P/2$ suffice). Write $\mathbb E_v$ for the spectral distribution of $H$ in a unit vector $v$. Then

$$
4F_\rho(t)=\sum_i\mathbb E_{e_i} f_l(t)+\mathbb E_w f_l(t),
\qquad 4(1+t^2)^{n-1}=3 f_1(t)+f_{-3}(t).
$$

For a frequency $l$ let $b$ denote its sector's reference frequency, $1$ or $-3$. Define

$$
D_b(l)=\frac{m^2}{2d}\int_0^1(f_l(t)-f_b(t))t^{-1-\alpha}\,dt.
$$

By integrating the polynomials after constant terms cancel, (1) is equivalent to

$$
\sum_i\mathbb E_{e_i}D_1(l)+\mathbb E_w D_{-3}(l)\le0. \tag{2}
$$

Compress $S_j$ to $P$ as $a_j I+\sum_i b_{ji}\tau_i$. Put $A_0=\sum_j a_j^2$, $V=\sum_{ji}b_{ji}^2$, $\delta=3-A_0-V$. For any unit Bloch vector $r$, the means $a+Br$ have Euclidean norm at most one, since a real unit combination of the generators squares to identity. Averaging over the sphere gives $A_0+V/3\le1$, hence $\delta\ge2A_0\ge0$. Direct and exchange contractions give

$$
\sum_i\mathbb E_{e_i}(l-1)=-\delta+2A_0,\qquad
\mathbb E_w(l+3)=\delta+2A_0. \tag{3}
$$

Indeed the uncentered means are $3A_0+V$ and $A_0-V$, by tracing against $(I\pm F)/2$ on the tensor square of the range.

**Small cases.** For $n=3,4,5$, [verify.py](verify.py) certifies $D_1(l)\le l-1$ and $D_{-3}(l)\le-(l+3)$ on the full respective frequency sets. It bisects the secular root using rational arithmetic and encloses each integrated coefficient with the correct sign. Thus (3) bounds (2) by $-2\delta$. For n = 6, 7, 8 see the [finite extension](finite-extension.md) after Section 4. The [range extension](range-extension.md) proves n = 9, 10, 11 and 320 through 4999. The [next supplement](middle.md) covers 12 and 180 through 319. The [joint certificates](joint.md) cover 13 through 46. The [interval estimates](intervals.md) cover 47 through 65. The [shifted transfer](tilt.md) covers 66 through 179. Sections 3 through 6 below give the large-size argument for n ≥ 5000.

## 3. A low-Schmidt-rank bound on the second moment

For every vector $z$ of Schmidt rank at most two we claim

$$
\|Hz\|^2\le(m+2n+17\sqrt n+18)\|z\|^2. \tag{4}
$$

To prove this, compress the first factor of $H^2$ to any two-dimensional space containing the first Schmidt support. For $j<k$ set $T_{jk}=iS_jS_k$ and expand its compression as $\sum_{a=0}^3 (M_a)_{jk}\tau_a$ with $\tau_0=I$, completing $M_a$ to real skew matrices. For any unit $r\in\mathbb R^3$, $M_0+\sum_i r_i M_i$ is the matrix of bivector means of a pure state. Its operator norm is at most one, since its bilinear value on any two orthogonal unit directions is the mean of $iS(u)S(v)$, a Hermitian involution. Here $S(u)=\sum u_j S_j$. Taking half sums and differences gives $\|M_a\|\le1$ for every $a$.

Write $L(M)=\sum_{j<k}M_{jk}T_{jk}$, $B_a=L(M_a)$. Orthogonal skew normal form gives $\|L(M)\|\le n\|M\|$ by summing at most $n$ rotated pairs. Hence $\|B_0+\sum_i r_i B_i\|\le n$ for $|r|\le1$ by convexity. The compressed square is $mI-2K$, where $K=\sum_{a=0}^3\tau_a\otimes B_a$. The Clifford relations give $[L(M),L(N)]=2iL([M,N])$ by checking elementary pairs. Consequently

$$
\|[B_i,B_j]\|\le4n,\qquad
\|[B_i,[B_i,B_j]]\|\le16n
$$

including $j=0$. All norms on operators are operator norms.

We give the localization argument for $\|K\|$. Use a real positive Gaussian $g_s$ with $g_s^2$ the probability density of variance $s^2$ and mean zero. On the second factor apply the three isometries $J_i$ successively, where $(J_i v)(x_i)=g_s(x_i-B_i)v$ and each new variable has Lebesgue measure. They act pointwise in earlier variables. The following estimates use functional calculus and the unitary Fourier transform in the new variable.

* $\|(x_i-B_i)J_i v\|=s\|v\|$.
* $\|B_jJ_i-J_iB_j\|\le\|[B_i,B_j]\|/(2s)$. In Fourier space $J_i$ multiplies by $\widehat g_s(t)e^{-itB_i}$, and the commutator with the exponential is bounded by $|t|\|[B_i,B_j]\|$. The density $|\widehat g_s|^2$ has variance $1/(4s^2)$.
* $\|J_i^\dagger B_j J_i-B_j\|\le\|[B_i,[B_i,B_j]]\|/(8s^2)$, integrating the second-order Taylor remainder of the unitary conjugation. The linear term averages to zero.

For a unit input let $\psi=J_3J_2J_1 z$, suppressing identity factors. Its expectation of $K$ changes by at most $18n/s^2$, since at most three terms change at each step. Moving $B_i$ through the later isometries gives $\|(x_i-B_i)\psi\|\le s+(3-i)2n/s$.

At each outcome normalize the vector if nonzero and compare its expectation of $K$ with the product of its marginals. The latter lies in $[-n,n]$ by the Bloch vector bound for the $B_a$. The difference is a sum of three covariances. Each absolute covariance is at most the standard deviation of $B_i$ because $\tau_i$ has variance at most one. Bound the variance by the second moment about $x_i$ and average using Cauchy–Schwarz. This proves

$$
\|K\|\le n+18n/s^2+3s+6n/s.
$$

Taking $s=\sqrt{2n}$ gives (4) since $12\sqrt2<17$.

## 4. Coupling the alternating and symmetric variances

Set $U=\|(H+3)w\|^2$ and $V_s=\sum_i\|(H-1)e_i\|^2$. Diagonalize the real matrix $B^TB$ of Section 2 by a choice of Pauli frame. By a real orthogonal change of generators send the three orthogonal columns of $B$ to $s_i$ times the first three coordinate vectors, $s_i\ge0$, completing zero columns by arbitrary orthogonal directions. This preserves $H$. In these coordinates $S_i$ compresses to $a_i I+s_i\tau_i$ for $1\le i\le3$, and $s_i\le1$.

Let $J=S_i\otimes I$, $C=S_i\otimes S_i$ for each such $i$. Put $d_i=Jw-s_i e_i$. These vectors have second factor supported on $P$, so have Schmidt rank at most two. Since $\langle e_i,Jw\rangle=s_i$,

$$
\sum_i\|d_i\|^2=3-V=\delta+A_0\le3\delta/2.
$$

The operator $R=H-3I+2F$ equals $H-1$ on symmetric tensors and $H-5$ on alternating tensors. The identities $HJ=J(-H+2C)$ and $FJw=-JCw$ imply **exactly** $RJw=-J(H+3)w$.

For any two unit vectors $u,v$, $\sum_j|\langle u,S_j v\rangle|^2\le2$ by bounding the lengths of the real and imaginary parts separately using real unit combinations. Expanding a unit Schmidt-rank-two vector in its Schmidt basis therefore bounds the absolute expectations of $H$ and $HF$ by 4 each, using Cauchy–Schwarz for each pair and the squared sum of Schmidt coefficients at most two. Expanding $R^2$ and using (4), we obtain, for $n\ge5000$,

$$
\|R d_i\|^2\le(m+2n+17\sqrt n+18+40+25)\|d_i\|^2
\le 2.13m\|d_i\|^2.
$$

Here $H$ commutes with swap and $\|-3I+2F\|\le5$. The triangle inequality on the direct sum of the three vectors now gives

$$
\sqrt{3U}\le\sqrt{V_s}+\sqrt{1.5\cdot2.13m\delta}. \tag{5}
$$

This comparison keeps its error proportional to the defect even when the defect tends to zero.

## 5. A relative third-moment bound

For a unit vector $v$ of Schmidt rank at most two, put $h=l-b$ with $b=1$ or $-3$. Then

$$
\mathbb E_v |h|^3\le \left(3+\sqrt{4m\log(4(m+1))}\right)\mathbb E_v h^2. \tag{6}
$$

Indeed, for a unit product vector $p\otimes q$, expand $\cosh(tH)$ by the commuting factors of $e^{\pm tH}$. Only even subsets remain. With $u=\tanh t$, Cauchy–Schwarz bounds the expectation by

$$
(\cosh t)^m\sqrt{F_{pp^\dagger}(u)F_{qq^\dagger}(u)}
\le(\cosh t)^m(1+u^2)^{m/2}
=(\cosh(2t))^{m/2}\le e^{mt^2}.
$$

The middle inequality follows from $|f_l(u)|\le(1+u^2)^{m/2}$ and Section 2. Positivity and the triangle inequality for the square root of $\cosh(tH)$ multiply this bound by at most the Schmidt rank $r$ on any unit vector of that rank. Jensen applied to the convex function $x\mapsto\cosh(t\sqrt x)$ on $x\ge0$ thus yields $\sqrt{\mathbb E l^2}\le 2\sqrt{m\log(2r)}$ after minimizing $mt+\log(2r)/t$. Apply this to the normalization of $(H-b)v$, of Schmidt rank at most $2(m+1)$. Its spectral probabilities are reweighted by $h^2$. This gives (6) by the triangle inequality, with the zero-vector case immediate.

## 6. Integrated bounds and conclusion

For $m\ge10001$, we have $\alpha\le1/m$ by Section 1 (the exponential dominates the quadratic already at $n=5000$ and the inequality persists by induction). Set $\eta_1=1$, $\eta_{-3}=-1$, $\phi(x)=\cos x+\sin x$. Substituting $t=\tan(\pi/4-y)$ as in Qian's argument gives

$$
D_b(l)=\eta_b m^2\int_0^{\pi/4}[\phi(ly)-\phi(by)]\,W(y)\,dy,
\quad W(y)=(\cos y+\sin y)^{-m}\sec(2y)\tan(\pi/4-y)^{-\alpha}.
$$

The sign follows from $\cos(l\pi/4)=\sin(l\pi/4)=\eta_b/\sqrt2$. Write $I_j=\int_0^{1/8}y^jW(y)\,dy$, $c=m^3 I_2/2$, and $a_b=m^2\int_0^{1/8}y\phi'(by)W(y)\,dy$. We use the explicit estimates

$$
0.999\le c\le1.004,\qquad m^4 I_3/6\le1.007,\qquad a_b\ge0.998. \tag{7}
$$

To check them, write $W=e^{-my+v}$ on the short interval. Here $0\le v\le(m+3)y^2+3y/m\le my/6$. In fact $y-\log(\cos y+\sin y)$ has zero initial value and derivative and second derivative $2/(1+\sin2y)\le2$. The derivative of $\log\sec(2y)$ is $2\tan(2y)\le6y$, and that of $-\log\tan(\pi/4-y)$ is $2\sec(2y)\le3$. Using $e^v-1\le ve^v$ and extending the upper integrals to infinity gives

$$
\frac{m^{j+1}I_j}{j!}\le1+
\frac{(m+3)(j+2)(j+1)}{m^2}(6/5)^{j+3}
+\frac{3(j+1)}{m^2}(6/5)^{j+2}.
$$

The lower estimate by integrating $e^{-my}$ loses at most $e^{-m/8}\sum_{i=0}^j (m/8)^i/i!<0.001$ for $j=1,2$. Finally $a_b\ge m^2 I_1-3\sqrt2 m^2 I_2$, proving (7).

On the remaining interval set $r=\pi/4-y$. Then $\cos y+\sin y\ge11/10$ (use the first alternating Taylor bounds at $1/8$), $\sec(2y)\le\pi/(4r)$ and $\tan(r)^{-\alpha}\le r^{-1/2}$. The difference of the two $\phi$ terms vanishes at $r=0$ and is at most $2\sqrt2 |h|r$ by differentiation, since distinct frequencies in a sector differ by at least eight. Thus the tail in $D_b$ is bounded by $6m^2(10/11)^m |h|\le0.0001 h^2/m$.

Taylor expansion in $h$ on the short interval gives linear coefficient $a_b$ before the sector sign. Since $\phi''=-\phi$ and $|\phi'|\le\sqrt2$, replacing the quadratic coefficient by $-c/m$ costs at most $\sqrt2 |b|m^2 I_3 h^2/2$. The cubic remainder is bounded by $\sqrt2 m^2 I_3 |h|^3/6$. Using (6), for any unit vector of rank at most two in the indicated sector we obtain

$$
\left|\mathbb E D_b(l)-\eta_b\left(a_b\mathbb E h-\frac{c}{m}\mathbb E h^2\right)\right|
\le \frac{0.097}{m}\mathbb E h^2. \tag{8}
$$

Indeed the multiplier after extracting $1/m$ is at most
$\sqrt2\cdot1.007(12/m+\sqrt{4\log(4(m+1))/m})+0.0001<0.097$.
The logarithmic ratio decreases and $\log(40004)<11$.

Apply (8) to the three $e_i$ and $w$. The signs in (3) imply that the linear terms sum to at most $-1.996\delta$. By (7) the remaining terms satisfy

$$
\frac{(c+0.097)U-(c-0.097)V_s}{m}
\le \frac{1.101 U-0.902 V_s}{m}.
$$

By (5), with $t=\sqrt{V_s}$ and $q=\sqrt{1.5\cdot2.13m\delta}$, completing the square gives

$$
1.101 U-0.902 V_s
\le \frac{1.101}{3}(t+q)^2-0.902t^2
\le \frac{1.101\cdot0.902}{3\cdot0.902-1.101}q^2
<1.996m\delta
$$

when $\delta>0$, and the weak inequality holds for $\delta=0$. This proves (2), hence (1) and the theorem. The auxiliary [rational checks](verify.py) verify the numerical margins and small cases. The analytic steps are for mathematical review.

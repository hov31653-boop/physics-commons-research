# Two more ranges for the two-dimensional kernel

This supplement to [the main proof](proof.md) and [the finite extension](finite-extension.md) proves the same sharp formula for $n=9,10,11$ and $320\le n\le4999$. Together these arguments give $2\le n\le11$ and all $n\ge320$. The two certificates use only Python's standard library.

## 1. Transfer test common to both ranges

Use the notation of Sections 1–4 of the main proof. Recall that $F$ is swap, $H$ has symmetric frequencies $u=1\bmod8$ and alternating frequencies $l=-3\bmod8$, and the reference frequencies are $1,-3$. The target is (2) there, an upper bound of zero on the summed expectations of $D_b$ in the three $e_i$ and $w$.

Choose positive $p,q$ and set

$$
L(u)=p(u-1)-D_1(u),\qquad Q(l)=D_{-3}(l)+q(l+3).
$$

Let $B=\sum_i\|d_i\|^2=\delta+A_0$. By (3) the linear terms total $-(p+q)B+(3p-q)A_0$. Since $0\le A_0\le B/3$, these terms are at most $-\beta B$ with $\beta=\min(p+q,4q/3)$.

It suffices to majorize the remaining expression by $\beta B$. We may replace $-L,Q$ by larger functions, or by upper bounds in expectation as specified below. With the resulting functions still called $L,Q$, require $L\ge0$. For each $l$ with $h=Q(l)/3>0$ set $u=-2-l$, $v=2-l$. Require a nonnegative weight $W$ such that

$$
L(u)>h,\qquad W(u)\ge h L(u)/(L(u)-h),\qquad W(v)\ge h. \tag{A}
$$

Conditions at absent target frequencies are omitted. It suffices to verify $\mathbb E_z W\le\beta$ for all unit vectors $z$ of Schmidt rank at most two.

Indeed, the transfer identity in Section 1 of the finite extension splits $\|\Pi_l w\|^2$ between the projections of $Jw=s_i e_i+d_i$ at $u,v$ for each of the three directions $J=S_i\otimes I$. Completing the square at $u$ gives the cost in (A). At $v$ only $d_i$ contributes. Summing first over $i$ and then $l$, the $e_i$ terms are absorbed by $L$ since targets of the same type are distinct. The costs on the $d_i$ total at most $\beta B$, as each $d_i$ has Schmidt rank at most two.

## 2. A dual certificate for 9, 10 and 11

[small_dual.py](small_dual.py) uses [multipliers.json](multipliers.json) with slopes $(p,q)$ given by $(0.80,1.12),(0.75,1.20),(0.79,1.19)$ respectively. It bisects the secular root 60 times and uses the endpoint giving an upper bound on each signed term of $D_b$. The polynomial coefficients are given by expanding $(1+x)^{(m+l)/2}(1-x)^{(m-l)/2}$, taking even terms and multiplying degree $2j$ by $(-1)^j$. The recurrence follows by logarithmic differentiation. The resulting upper bounds give lower bounds for $L$, upper bounds for $Q$, and hence admissible weights by equality in (A) at charged frequencies and zero elsewhere.

Here is the justification of the finite linear inequalities used to bound the weight. Let $z=\sum_{i=1}^2 x_i u_i\otimes v_i$ be a unit Schmidt decomposition, padding with zeros. Put $U=\sum_i x_i u_i u_i^\dagger$ and $V=\sum_i x_i v_i v_i^\dagger$. Let $y,g,t$ denote the nonnegative spectral weights of $H$ for the following operators respectively, meaning traces against $\Pi_l$:

$$
zz^\dagger,\quad (U\otimes U+V\otimes V)/2,\quad U\otimes V .
$$

Their masses are $1,c,c$ with $c=(\sum_i x_i)^2\le2$. Let $s$ be the sign of swap at each frequency. For each $j=0,\ldots,n$ let $a$ be the row of degree-$2j$ coefficients of $f_l$ divided by the largest absolute entry in that row. Write $sa$ for entrywise multiplication. The operator $a(H)$ equals a positive multiple of $\sum_{|A|=2j}T_A\otimes T_A$ by Section 2 of the main proof. We have

$$
|a y|\le (sa)g,\quad a g\ge0,\quad |(sa)y|\le(sa)t,\quad
|a t|\le a g,\qquad y_l\le2t_l .
$$

Here row-vector products denote sums. For one Hermitian monomial $T$, the first inequality uses Cauchy–Schwarz on the two arrays $\sqrt{x_i x_j}\langle u_i,T u_j\rangle$ and their counterparts for $v$, followed by the arithmetic mean inequality. Their squared norms are $\operatorname{tr}(UTUT)$ and $\operatorname{tr}(VTVT)$. In the swapped case the products of transitions are $\langle u_i,Tv_j\rangle\langle v_i,T u_j\rangle$. Their absolute sum with weights $x_i x_j$ is at most $\operatorname{tr}(UTVT)$ by interchanging the indices in one sum of squares. For $g$ and $t$ without swap the traces reduce to the mean square and product of two real means. Finally Cauchy–Schwarz on the two projected tensor terms gives $y_l\le2\sum_i x_i^2\|\Pi_l(u_i\otimes v_i)\|^2\le2t_l$.

Writing $r_l=l$ we also have

$$
sg=1,\quad st\le1,\quad (r+sr)g\le6,\quad (sr)g\le3,\quad 0\le(sr)t\le4 .
$$

The first two follow by taking the trace against swap. For the next two apply (1) of [the earlier fixed-rank argument](../proof.md) to $U,V$ separately, giving the stronger $(r+sr)g\le3$ and $rg\ge0$. The last follows from $\sum_j|\langle u_i,S_jv_k\rangle|^2\le2$ and $c\le2$.

The script constructs these rows in the form “left side at most right side”, including redundant nonnegativity rows. The JSON numbers are nonnegative multipliers in millionths, keyed by zero-based row index. After summing the rows it bounds any shortfall against $(W,0,0)$ by the largest positive shortfall in each block times its mass bound $1,2,2$. Thus rounding of the proposed multipliers is fully charged. The three certified ratios of cost to budget are below $0.7085,0.8468,0.9206$. No solver status or optimality claim enters this test.

## 3. Moment bounds for the large finite interval

Throughout the remaining sections $320\le n\le4999$, so $641\le m\le9999$. All expectations in this section concern unit vectors of Schmidt rank at most two. We use

$$
|\mathbb E l|\le3,\qquad
\mathbb E l^2\le 2m+12\sqrt n+23,\qquad
|\mathbb E l^3|\le28m,\qquad
\mathbb E l^4\le35m^2,\qquad
\mathbb E l^8\le5000m^4. \tag{B}
$$

For the first, apply the same transition-array inequality used in Section 2 above, now to the individual generators. The bound is $(sr)g\le3$.

**Second moment.** We sharpen the localization estimate of Section 3 of the main proof. Keep its notation and choose $s=\sqrt{2n}$ for the Gaussian width. Immediately after the $i$-th isometry the norm of $(x_i-B_i)$ applied to the output is $s$. If the current norm is $r$ on a unit vector $\psi$, then after any later isometry $J$ the square of the new norm is at most

$$
r^2+2n+2r.
$$

Indeed, expand $J(x_i-B_i)\psi+(JB_i-B_iJ)\psi$. The second summand has norm at most $2n/s$ by the single-commutator bound. The cross term costs at most $2r$ because $\|B_i-J^\dagger B_i J\|\le 2n/s^2=1$ by the double-commutator bound. Inductively after $k$ later isometries the norm is at most $\sqrt{2n(1+k)}+k$, using $\sqrt{(r+1)^2+2n}$ as an upper bound and the triangle inequality. The sum of the three final norms is at most $(\sqrt6+2+\sqrt2)\sqrt n+3\le6\sqrt n+3$. The total disturbance of $K$ is still at most $18n/s^2=9$. Thus $\|K\|\le n+6\sqrt n+12$, giving the stated bound via $mI-2K$.

**Third moment.** Expand the cube of the commuting sum. Repeated indices contribute $(3m-2)H$. The other terms are $-6\sum_{|A|=3} G_A\otimes G_A$ for Hermitian triple products. The real Gram argument of Section 2 of the finite extension works for $m$ labels, with valency $3\binom{m-3}2$ and eigenvalue $-2(m-5)+1$ by the same signed pair count. It bounds the squared operator norm for a real unit combination by

$$
\theta=1+3\binom{m-3}2/(2m-11).
$$

For complex unit coefficients the squared norm is at most $2\theta$ by real and imaginary separation. By duality this bounds $\sum_A|\langle u,G_A v\rangle|^2$ for any unit pair. Expanding the two Schmidt terms and applying Cauchy–Schwarz gives $|\mathbb E l^3|\le9m+24\theta<28m$.

**Fourth and eighth moments.** The hyperbolic cosine estimate from Section 5 of the main proof gives $\mathbb E e^{t|l|}\le4e^{mt^2}$. Use $x^r\le (r/(et))^r e^{tx}$ for $x\ge0$ with $t=\sqrt{r/(2m)}$. This gives $\mathbb E |l|^r\le4(2r/e)^{r/2}m^{r/2}$, sufficient for both bounds.

## 4. Transfer with a tail allowance

Take

$$
p=1+4/m+9/m^2,\qquad q=1+12/m+100/m^2.
$$

The central symmetric range is $u^2\le80m$, the central alternating range is $l^2\le76m$. In either sector write $x$ for frequency and $b$ for its reference. For any of the vectors $e_i,w$, consider the probability reweighted by $(x-b)^2$, unless its total is zero, when there is nothing to bound. The new state is the normalization of $(H-b)$ times the vector, of Schmidt rank at most $2(m+1)$. By Section 5 of the main proof, the probability outside the central range is at most

$$
4(m+1)e^{-19}<1/4001
$$

by the exponential Markov inequality at $t=\sqrt{19/m}$. The ratio of the outside to inside weighted masses is therefore at most $1/4000$.

[bridge.py](bridge.py) verifies that the residuals $-L,Q$ on the respective tails are at most $2(x-b)^2/m$. Consequently we may discard the tails and add $(x-b)^2/(2000m)$ to the residual on each central range. In (A) this means reducing central $L$ and increasing central $Q$ by the indicated allowance. The reference values stay zero. The script verifies nonnegativity of adjusted $L$ and checks (A) for all charged alternating frequencies with the common polynomial

$$
m W(t)=15-t+(1/2+10/m)t^2-t^3/m+t^4/m^2+t^8/(1000m^4).
$$

It is nonnegative since $1/2-t/m+t^2/m^2\ge1/4$. Using (B) gives

$$
m\mathbb E W\le (1/2+10/m)(2m+12\sqrt n+23)+86<4qm/3=\beta m .
$$

Here $86=15+3+28+35+5$. The final numerical inequality uses an upper enclosure of $\sqrt n$ at each size. This completes the transfer test subject to the certified integral enclosures below.

## 5. Linear-time integral enclosures at each size

For positive odd $j\le m$ put $J_j=m^2/(2d)\int_0^1(f_j(t)-1)t^{-1-\alpha}\,dt$, $Z_j=J_j-J_{j-2}$ for $j\ge3$. Then $D_b(l)=J_{|l|}-J_{|b|}$. Differentiating the generating polynomial gives

$$
4t f'_j=2m f_j-(m+j)f_{j-2}-(m-j)f_{j+2}.
$$

The last term is omitted at $j=m$. Integration by parts yields

$$
(m+j)Z_j=2m^2(\epsilon_j-1/d)+(m-j)Z_{j+2}+4\alpha J_j,
\qquad \epsilon_j=\sqrt2\cos(j\pi/4).
$$

The boundary term at zero vanishes because $f_j-1=O(t^2)$. On $[0,1]$, $|f'_j|\le m\,2^{(m-1)/2}=md$ by differentiating each factor. Hence $|J_j|\le 2m^3$ since $\alpha\le 2m/d<1/2$ by Section 1 of the main proof. Dropping the terms with $1/d$ and $\alpha$ costs less than $(2m^2+16m^4)/d<10^{-18}$ per recurrence step.

The code uses integer units of $10^{-18}$, rounding down at each step. The error propagation factor $(m-j)/(m+j)$ is at most one. At most $m$ steps and at most $m$ summed differences therefore cost less than $2m^2\,10^{-18}<10^{-8}$. This last outward error is added to every nonreference $D_b(l)$ before any comparison. The arrays store differences from $J_m$, with the smaller-index difference accumulated by subtraction. All subsequent denominator clearing and comparisons use integers or rational numbers. As a separate check, exact polynomial integration at $\alpha=0$ is compared with the recurrence at 18 test points.

Running both scripts checks every stated size. The intermediate interval $12\le n\le319$ is outside these certificates.

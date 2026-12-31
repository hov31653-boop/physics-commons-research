# Closing the two-dimensional kernel for 13 through 46 qubits

We prove (2) in [the main proof](proof.md) at the remaining 34 sizes. This gives $M(n,2^n-2)=1+2\mu(n,2^n-2)$ for every $n\ge2$ when combined with the other ranges. The general Schmidt-number conjecture remains open here.

The main change from [the previous supplement](intervals.md) is to keep the spectral measures of the input, its reweighted vectors and the errors in one system of inequalities. In particular the frequency reflected from the opposite side of the spectrum gets its own coefficient. At large scalar compression we also keep the original tensor-square probabilities. We give all the inequalities in the order used by [joint.py](joint.py). The proposed nonnegative multipliers are in [joint.jsonl](joint.jsonl).

## 1. Normalization

Use $m=2n+1$, spectral projections $\Pi_x$ of $H$, swap sign $s(x)=\pm1$, and the vectors $e_i,w$ from [the main proof, §§2 and 4](proof.md). Write $b(x)=1$ on the symmetric frequencies, $-3$ on the alternating ones, and $h_x=(x-b(x))^2/m$. In unnormalized quantities put

$$
a=|a_{\rm vec}|^2,\quad b_0=\sum_i(1-s_i^2),\qquad
P_x=\sum_i\|\Pi_x e_i\|^2+\|\Pi_x w\|^2,\qquad
N_0=b_0+\sum_x h_x P_x .
$$

Here $a_{\rm vec}$ is the scalar vector of the compression. If $N_0=0$ all the weight is at the two reference frequencies and the claim follows immediately. Otherwise define

$$
(B,A,X)=\frac{1}{N_0}(b_0,a,a(3-b_0)),\qquad
E_x=P_x/N_0\quad(x\ne b(x)).
$$

Set $E_x=0$ at the references and outside the spectrum. These are all nonnegative. In a certificate $l\le a\le r$, where $l,r$ are rational interval endpoints. The first nine rows are the following, counting each equality in both directions, positive side first.

$$
B+\sum h_x E_x=1,\quad 3A-B\le0,\quad
X-3A+lB\le0,\quad 3A-X-rB\le0,
$$
$$
\sum_{s=1}(x-1)E_x+B-3A=0,\qquad
\sum_{s=-1}(x+3)E_x-B-A=0.
$$

Indeed $0\le a\le b_0/3$, $X=3A-aB$, and the last two equations are (3) of the main proof. In particular $B,X\le1$ and $A\le1/3$. The objective to bound above is $\sum_x D_{b(x)}(x)E_x$. This is exactly the expression in (2) divided by $N_0$.

## 2. Moment rows

Let $f$ run in order over the degree $2j$ coefficient rows of the polynomials $f_x$ in the main proof divided by $\lfloor\sqrt{\binom{m}{2j}}\rfloor$, $0\le j\le n$. Products of two functions, such as $sf$, are pointwise. A function followed by a measure denotes its integral. Write $|Y|$ for the mass of a measure.

Recall [the three-measure construction](range-extension.md) for a unit vector with Schmidt coefficients $x_j$ and Schmidt bases $u_j,v_j$. Use its own spectral measure $Y$, the spectral measure $G$ of $(U\otimes U+V\otimes V)/2$, and $T$ of $U\otimes V$, where $U=\sum x_j u_j u_j^\dagger$ and $V$ uses $v_j$ instead. For an unnormalized vector multiply all three measures by its squared norm. Add the measures when treating a family. The transition-array proof there, valid for arbitrary Schmidt rank $R$, gives

$$
|G|\le R|Y|,\qquad sG=|Y|,\qquad
(x+sx)G\le |G|+|Y|,\qquad fG\ge0,\qquad |fY|\le(sf)G .
$$

The first inequality uses Cauchy–Schwarz on the Schmidt coefficients. The third is [the Gaussian inequality](../proof.md) on $U,V$, since the two integrals are the squared means and the squared transitions, respectively.

Apply these rows twice, first to $(H-1)e_i/\sqrt{mN_0}$ summed over $i$, then to $(H+3)w/\sqrt{mN_0}$. Each vector has Schmidt rank at most $R=2(m+1)$ by expansion. Their $Y$ measures are the corresponding sectors of $hE$. For each sector use the four mass and first-moment rows above, then the three rows $-fG,fY-(sf)G,-fY-(sf)G\le0$ for each degree. The two auxiliary measures will be denoted by $G_+,G_-$.

### Preserving the original probabilities

When $l\ge0.35$ let $I=A/l\ge 1/N_0$. Complete the alternating part of $E$ to mass $I$ by putting the remainder at $-3$, obtaining $V_0$. Complete the symmetric part to mass $3I$ at $1$, obtaining $U_0$. The two corresponding mass limits on $E$ are the next two rows. Put $G_0=(U_0+V_0)/2$. For each degree use

$$
-fG_0\le0,\quad \pm fV_0\le(sf)G_0,\quad
\pm fU_0\le3(sf)G_0,\quad fG_0/2\le(sf)G_0 .
$$

To see this first use the actual original masses $1/N_0,3/N_0$. The four vectors have both marginals equal to the plane projection divided by two. For each unit vector the auxiliary $G$ is therefore the spectral measure of the tensor square of the projection divided by two. The sum of the four pure projections is the tensor square of the plane projection. This proves the formula for $G_0$ and the first five inequalities. For the last, a Hermitian monomial compressed to the plane satisfies $(\operatorname{tr}C)^2\le2\operatorname{tr}(C^2)$. To increase the masses, add $I-1/N_0$ copies in measure of the coordinate-edge example. On this plane the three varying-bit Pauli generators compress to a Pauli frame and the others compress to zero. Each of those three preserves the plane. On the two copies the other flip pairs annihilate tensors of the two endpoints because the corresponding fixed bits agree, as the $X$ and $Y$ terms cancel with identical lower-bit phases. Thus the restricted $H$ acts as $2F-I$, giving exactly the two reference frequencies. The inequalities are linear and survive this addition.

## 3. Shifted errors

Use the decomposition in [intervals.md, §1](intervals.md), now writing $D=S(a_{\rm vec})\otimes I$, $c=1-ua$, and

$$
J_iw=c s_i(I-tD)e_i+z_i.
$$

Form the three measures $Y,G,T$ for $z_i/\sqrt{N_0}$ summed over $i$, and put $Z=|Y|$. The squared norm and swap calculations there give

$$
Z-B+[(1-ur)^2t(2-t)-u^2r]X\le0,\qquad
sY\le [t^2+r(u^2+2ut)]X.
$$

The first row comes next. The swap inequality occurs in the moment list below. We use $0\le t<1$ and $0\le ur\le1$, so $Z\le2$ for the supplied parameters (the checker also requires $u\le1$).

For each of the following blocks use all degrees before moving to the next block. In each pair the plus sign occurs first. The eighth block is indexed by increasing frequency.

$$
\pm fY\le(sf)G,\quad -fG\le0,\quad \pm(sf)Y\le(sf)T,\quad
\pm fT\le fG,\quad Y_x\le2T_x,\quad
\pm(fY-fT/2)\le(sf)G-fG/2 .
$$

These are precisely the transition bounds of [range-extension.md, §2](range-extension.md) and the traceless bound of [middle.md, §2](middle.md). The latter uses the traceless parts of the two weighted Hermitian transition matrices of order two, padding a rank-one expansion by zero. Next use ten rows

$$
|G|\le2Z,\quad sG=Z,\quad |G|=|T|,\quad (x+sx)G\le3Z,\quad
(sx)G\le3Z,\quad sT\le Z,\quad (sx)T\le4Z,\quad -(sx)T\le0 .
$$

Here $(sx)G\le3Z$ follows since $xG\ge0$ by the squared means. The last two rows use the squared generator transition bound of two on unit pairs and $(\sum x_j)^2\le2$ for each normalized rank-two vector.

The next twelve rows bound the integrals against $Y$ of

$$
x,\quad x^2/m,\quad (x^3-(3m-2)x)/m,\quad
P_{r_j}(x)\ (j=1,\ldots,6),\quad s,\quad sx,\quad -sx .
$$

Use the swap bound above in its slot. The other caps are $3,M/m,18\theta/m$, six copies of $2$, then $4,4$ after swap, all times $Z$. The functions $P_{r_j}$, constant $\theta$, and the joint localization second moment $M$ with width squared $11n/5$ are from [intervals.md, §§2–4](intervals.md). Their derivations need only $2m-11>0$ for the triple argument and $11n/5>6$ for localization in this range. The first and swapped first moments are justified in [tilt.md, §4](tilt.md) and [the main proof, §4](proof.md).

The last linear row is $-(sx^2)G\le(M-2m)Z$. For a single normalized vector, expand $H^2$ and take the trace against swap. For the $U$ half, the swapped moment equals
$$
m-2\sum_{j<k}\operatorname{tr}(UT_{jk}UT_{jk}),\qquad T_{jk}=iS_jS_k .
$$
The sum is the expectation of $\sum \overline{T_{jk}}\otimes T_{jk}$ on $\sum x_a\overline{u_a}\otimes u_a$. Compressing the first factor gives the same admissible affine skew matrices as in the localization proof, since conjugation preserves the real-direction norm bound. Thus the sum is at most $(M-m)/2$. The same reasoning applies to $V$.

## 4. One transfer inequality per alternating frequency

Fix $x$ alternating with $x\ne-3$, and put $y=-2-x$, $v=2-x$, $C=(1-l)(1-ul)^2$. Use the two lists
$$
\begin{aligned}
\mathcal S_x&=(C E_y,\ Ct^2r E_{2-y},\ Y_y),\\
\mathcal A_x&=(Ct^2r E_{-2-v},\ Y_v).
\end{aligned}
$$
At $x=5$ replace the first entry of $\mathcal A_x$ by $t^2 X$. Omit terms with absent coordinates or identically zero factors. Then
$$
3E_x\le\left(\sum_{q\in\mathcal S_x}\sqrt q\right)^2+
         \left(\sum_{q\in\mathcal A_x}\sqrt q\right)^2 .
$$

Indeed [the transfer identity](finite-extension.md) gives the left side by adding the squared norms of the $y,v$ projections of $J_iw$ for all $i$ and dividing by $N_0$. Insert the shifted decomposition and use the triangle inequality in the direct sum indexed by $i$. The unshifted $e_i$ term is symmetric and $c^2s_i^2\le C$. For $a>0$ the reflection $D/\sqrt a$ sends symmetric frequency $j$ only to symmetric $2-j$ and alternating $-2-j$ by [tilt.md, §2](tilt.md). Its norm is one. Hence the reflected terms have squared norms bounded by the stated entries. The reference input at $x=5$ costs at most $t^2 a\sum_i s_i^2/N_0=t^2 X$. For $a=0$ all the reflected terms vanish.

For each $x$ the certificate supplies a nonnegative multiplier $\beta$ and a price $p_q$ per list entry. The checker requires, for each list separately, $\sum_q \beta/p_q\le1$ with positive prices when $\beta>0$. Cauchy–Schwarz then gives the valid row
$$
3\beta E_x-\sum_{q\in\mathcal S_x}p_q q-\sum_{q\in\mathcal A_x}p_q q\le0 .
$$
Zero $\beta$ only requires nonnegative prices. This step removes the square roots in the transfer comparison.

## 5. Exact verification and rounding

For a unit vector of Schmidt rank at most $R$ we use the individual probability cap
$$
\Pr(x)\le\min(1,R L_x),\qquad
L_x=2\sqrt{(m+1)\binom{m}{(m-x)/2}/2^m}.
$$
Indeed the product calculation of [the main proof, §5](proof.md) bounds the probability by $2R e^{-t|x|}\cosh(2t)^{m/2}$ for $t\ge0$. Minimize at $\tanh(2t)=|x|/m$ by a limit at the endpoint. With $j=(m-|x|)/2$ and $p=j/m$ the square of the optimized factor after removing $2R$ is $[2^m p^j(1-p)^{m-j}]^{-1}$. The binomial probability at its mode $j$ is at least $1/(m+1)$, proving the bound by symmetry. The auxiliary measures are positive mixtures of product states, so the same cap with $R=1$ applies after division by their masses.

The certificate contains one line per $n$, with six hyperbolic bases in ten-thousandths followed by the interval records. Each record contains $l,r,t,u$ in thousandths, then the linear multipliers and the transfer lists in increasing $x$. All multipliers and prices are in units of $10^{-15}$. The checker requires that the closed intervals exactly partition $[0,1]$. It computes the signed polynomial integrals and lower hyperbolic values using [intervals.py](intervals.py). Square roots in upper bounds are rounded up. The linear rows are always read as left side at most right side, with equalities taken first as written, then negated. A lower approximation to a hyperbolic function only weakens its upper-bound row.

The verifier accumulates the coefficient of every variable in the weighted row sum. For instance the first two rows give a right side equal to the difference of their multipliers. Every other row has zero right side after collecting variable terms on the left. The objective coefficient is the upper integrated difference at a nonreference $E_x$ and zero elsewhere. Add every positive deficit of the row sum against the objective times an upper bound on that variable. The caps used are

| Variable | Upper bound |
|---|---|
| $B,A,X$ | $1,1/3,1$ |
| $E_x$ with $h_x>0$ | $\min(1,2(m+1)L_x)/h_x$ |
| $(G_\pm)_x$ | $2(m+1)\min(1,L_x)$ |
| $Y_x$ | $2\min(1,2L_x)$ |
| $G_x,T_x$ | $4\min(1,2L_x)$ |

For $E_x$ apply the probability cap to the reweighted measures, whose masses are at most one. For the last two rows of the table use $Z\le2$ and the mass inequalities. Thus any rounding shortfall is included in the certified upper bound. The checker uses only integers and rational arithmetic. The search used second-order cones to find candidates, with no reliance on solver optimality.

All 340 upper bounds are strictly negative after corrections. This proves (2) when $N_0>0$, completing the remaining cases. The argument for the graph optimum and attainment is in [the main proof, §1](proof.md).

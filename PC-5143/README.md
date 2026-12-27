# PC-5143 · No new phased Fourier quintuples from primes at least eleven

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5143) · [Earlier result by Huai-Ming Yu, #3426](https://github.com/OpenRSI-Foundation/physics-commons/issues/3426) · [Reproduction log](log.md)

**Partial result.** Write $G=C_6\times C_2$, let $F$ be its unitary Fourier matrix, and write $\mu_m$ for the m-th roots of unity. Suppose the coordinate basis and four matrices $\operatorname{diag}(w_i)F$, $0\le i\le3$, form five mutually unbiased bases. Divide all four functions pointwise by $w_0$, then divide each by its value at zero. If these normalized functions take values in $\mu_{12M}$, where every prime factor of M is at least 11, they already take values in $\mu_{12}$. There is no upper limit on the primes, multiplicities or number of factors.

Consequently **no arbitrary complex unbiased ray** can be added, by #3426. The descent to twelfth roots is the new step. For example it covers order 132 even though 11 fits inside a length-12 vanishing sum. The theorem leaves $5\le N(12)\le13$ unchanged. It assumes a common Fourier labeling and does not handle unrestricted phases, extra powers of 2 or 3, or factors 5 or 7.

## 1. Removing a prime power

For each pair of functions, mutual unbiasedness means the unnormalized Fourier transform of their quotient has constant squared modulus 12. By Fourier inversion this says every nonzero shift has zero periodic autocorrelation.

Remove prime powers $q=p^a$ of M one at a time, with 11 last. Write a quotient as $f(x)\zeta_q^{b(x)}$, where f takes values in $\mu_m$ for the remaining order m coprime to q and $\zeta_n=\exp(2\pi i/n)$. Here $b$ takes values modulo q. For $t\ne0$ put
$$
d_x=b(x+t)-b(x),\qquad u_x=f(x+t)\overline{f(x)},\qquad
U_j=\sum_{d_x=j}u_x .
$$
The polynomial $\sum_{0\le j<q}U_j X^j$ vanishes at $\zeta_q$. Over $\mathbb Q(\zeta_m)$ its cyclotomic divisor is still $\Phi_q$ by the degree formula $\varphi(mq)=\varphi(m)\varphi(q)$. Since $\Phi_q=\sum_{l=0}^{p-1}X^{lQ}$ with $Q=q/p$, the coefficients in every progression $r+lQ$ are equal. For $p\ge13$ each progression has an empty bin. Thus every $U_j=0$, which gives both zero autocorrelation of f and the moment equation
$$
\sum_x d_x u_x=0\pmod{q}
\quad\text{in }\mathbb Z[\zeta_m]/q .
\tag{1}
$$

For $p=11$ we now have $m=12$. Call a shift bad if some $U_j$ is nonzero. In this event a progression consumes all twelve terms, since a lone term outside cannot sum to zero. Ten bins have one term each and the remaining bin has two. The common coefficient is a root C. The two summands in the double bin are $C\zeta_6^{\pm1}$ by elementary geometry. As $\sum_x d_x=0\bmod q$ and $11$ divides neither 12 nor 2, all $d_x$ are 0 modulo Q and the double bin is 0 modulo q. Indeed first reduce the sum modulo Q, then sum the eleven multiples of Q once and add the repeated bin. Equation (1) still holds since the eleven coefficients agree and the sum of the eleven multiples of Q is 0 modulo q. The autocorrelation of f is now $11C$.

## 2. Why a bad shift cannot occur

If a bad shift has order six then at least eight ratios at shift $2t$ equal $C^2$. Their sum with the other four has modulus at least four, so $2t$ is bad and has order three. It suffices to rule out orders two and three.

Let $h=2$ or $3$ be the order of a bad t. At least one t-cycle is free of exceptional ratios, so $C^h=1$. Multiplying f by a character we may take $C=1$ (a character of the cyclic subgroup extends to G). Each cycle has ratio product one. Thus both exceptional ratios lie in a single cycle, which we translate to $H=\langle t\rangle$. The function f is constant on every other coset. By translation and scalar normalization its values on H are $(v,1,\ldots,1)$ with $v=\zeta_6^{\pm1}$. The two exceptional steps have $d_x=0$ and the other ten have pairwise distinct nonzero $d_x/Q$ modulo 11.

Work modulo q and put $g=bf$. For any primitive h-th root $\omega$ let
$$
P(x)=\sum_{j=0}^{h-1}\omega^j f(x+jt),\qquad
R(x)=\sum_{j=0}^{h-1}\omega^j g(x+jt).
$$
Equation (1) at all shifts s (trivial at zero) says $\sum_x(g(x+s)\bar f(x)-f(x+s)\bar g(x))=0$. The same equation holds with $(g,f)$ replaced by $(R,P)$ by expanding and translating the sum. Now P vanishes off H and $P(0)=v-1$ is a unit root. Both projections acquire the factor $\omega^{-1}$ under translation by t. Therefore, summing the h equal contributions in each term and canceling h gives
$$
R(s)\overline{P(0)}=P(0)\overline{R(-s)} .
\tag{2}
$$

* For $h=2$ take s representing a coset of order three in $G/H$. The cosets of s and $-s$ differ. Each R is the constant value of f there times $b(s)-b(s+t)$ or the corresponding difference at $-s$. Divide (2) by Q and reduce modulo 11. Two nonzero residues times twelfth roots can agree only if the residues agree up to sign. This follows by listing the twelve roots in the basis $1,z,z^2,z^3$ with $z=\zeta_{12}$, $z^4=z^2-1$. Both signs of each difference occur on its cycle, contradicting distinctness.
* For $h=3$ choose an involution s in any nonzero coset of $G/H=C_2^2$. Subtract $b(s)$ from the three colors on this coset and divide by Q to obtain $(0,a,b')$ modulo 11. Their cyclic differences $a,b'-a,-b'$ are distinct and nonzero. From (2), for **both** primitive cube roots $\omega$, the expression
$$
r(a\omega+b'\omega^{-1}),\qquad r=f(s)\overline{v-1}\in\mu_{12},
$$
must be fixed by conjugation modulo 11. The finite test in check.py tries all $11^2$ pairs and all twelve r, reducing coefficients by $z^4=z^2-1$. Of the 720 triples passing the difference condition, zero pass both equations. This computation compares coefficient vectors, with no assumption that the quotient ring is a field.

This proves that dropping q always preserves all six unbiasedness tests.

## 3. Lifting back gives nothing new

At the bottom use the two-orbit classification of [Yu, proof and enumeration](https://github.com/hmyuuu/OP/tree/00bbaf352f8dd3e92864d89735ebba88601bf126/problems/PC-005143-mub-d12-nonextension). Each normalized quintuple can be put into representative A or B via re-anchoring, scalar and character factors, affine reindexing, conjugation and frame order. Apply the same operations to the lift and dephase again. They preserve unbiasedness and act invertibly on the normalized q-parts, since character factors have order dividing six and re-anchoring just subtracts a common color function.

Inductively restore the removed powers in reverse order, assuming the current functions are twelfth roots. At each step the coefficients $u_x$ belong to $\mathbb Z[\zeta_6]$ in representative coordinates. Equation (1) holds there modulo q as well. Indeed if a coefficient sum in this ring is divisible by q in the larger ring, its quotient by q is an algebraic integer in $\mathbb Q(\zeta_6)$ and hence belongs to $\mathbb Z[\zeta_6]$.

Write $b_0=0$, $b_i(0)=0$. For each pair $i<j$ and shift $t\ne0$ apply (1) with $b=b_i-b_j$ and f the representative quotient. Split the coefficients in the basis $1,\zeta_6$. This produces 132 integer rows on 33 unknowns. The script lists rows in pair order, then shift order (index $2x+y$ for $(x,y)$), then coefficient order. Taking the first available nonzero pivot at each column gives these absolute 33-row minors by fraction-free elimination.

| Representative | Absolute determinant |
|---|---:|
| A | $2^{22}3^{14}=20061226008576$ |
| B | $2^{25}3^{13}=53496602689536$ |

Both are units modulo q. All colors therefore vanish, proving the induction. This joint calculation is important because the separate pair equations need not have full rank.

## Reproduction and dependencies

Run `python -I check.py` with Python 3.10+ in this directory. [Output](check_output.txt). The script verifies the finite steps in Sections 2 and 3 and both input quintuples. It uses the two displayed representatives as mathematical data from [Cárdenes Wuttig and Tindall, Eqs. 8–10](https://arxiv.org/abs/2609.40311) and [Yu's enumeration](https://github.com/hmyuuu/OP/blob/00bbaf352f8dd3e92864d89735ebba88601bf126/problems/PC-005143-mub-d12-nonextension/enumerate12.py). The classification and the final arbitrary-ray obstruction are cited results of #3426, not regenerated by this script.

Eric·zhou | hustibpe | hov31653-boop. AI-assisted derivation and verification with OpenAI Codex (GPT-6). Text and data CC BY 4.0, original code Apache-2.0.

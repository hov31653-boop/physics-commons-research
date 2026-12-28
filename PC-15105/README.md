# PC-15105 · A one-basis obstruction at every prime over p

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15105) · [Log](log.md) · [Checks](check_output.txt)

**Partial result.** Let $p<q$ be primes. Use the product coordinates preceding the common permutation of [Damski and Życzkowski](https://arxiv.org/abs/2611.18232). Choose any **one** of the listed product bases, with the standard Weyl phases described below. If a unit vector is unbiased to the whole family, write its coordinates in that basis as $A_{ij}/\sqrt{pq}$, with $|A_{ij}|=1$. Dephase by setting $A_{00}=1$.

Suppose the entries of A are algebraic. At **every** place above p of their field, with $v(p)=1$,
$$
\Delta_v(A):=\max_{ij}v(A_{ij})-\min_{ij}v(A_{ij})\ \ge\ 1/p .
\tag{1}
$$
In particular the phases cannot all be local units at even one such place. This excludes roots of unity of arbitrary orders in just the chosen basis, without assumptions on the phases of the overlaps in any other basis. It also gives a projective height bound $(\log p)/(2p)$. The conclusion is invariant under global phases after dephasing and under rephasing basis vectors by roots of unity. We make no assertion of invariance under arbitrary independent rephasings.

[Qian, #9488](https://github.com/QingyunQian/OpenProblemHunter/blob/022b6fba00d9dc5c86a46ef7d1d48e0318f9dc6d/problems/PC-015105/proof.md) excludes conjugation-stable places for the algebraic phase field with chirps. [PC-6341, #4057, Theorem 1](https://github.com/H-Freax/physics-commons-submissions/blob/bd3a36b82880fa2f1ac5431f882132c822ff7492/PC-6341/submission/solution.md) gives an integrality obstruction using slices from two bases, as well as separate strong nonextension results including dimension 15. Here only a single place and a single basis are tested, with no stability assumption. The estimate applies for instance to dimensions 21 and 22. It does not decide unrestricted extension.

## 1. A bilinear identity and a cyclic convolution

The small factors of the product family form a complete set of $p+1$ mutually unbiased bases. The reduced density matrix on this factor has uniform diagonal in every one by summing the large-factor probabilities. Their traceless diagonal spaces are pairwise orthogonal for the trace inner product and have total dimension $(p+1)(p-1)=p^2-1$. Thus the reduced state is $I/p$ and
$$
A\bar A^t=qI_p .
$$
This is the standard maximal-entanglement reduction used in both cited submissions. Bars denote ordinary complex conjugation under the given embedding. In particular $\bar A_{ij}=1/A_{ij}$.

Take a second basis as follows. If A uses computational coordinates, choose the product eigenbasis of $XZ$ on the two factors. Otherwise choose the computational basis. In prime dimension d, the noncomputational ket matrix of slope r can be taken with entries
$$
d^{-1/2}\lambda_j^{-i}\zeta_d^{r i(i-1)/2},\qquad
\lambda_j=\lambda_0\zeta_d^j,\quad \lambda_0^d=(-1)^{r(d-1)},
$$
where $\zeta_d=\exp(2\pi i/d)$, $X|i\rangle=|i+1\rangle$ and $Z|i\rangle=\zeta_d^i|i\rangle$. Substitution gives the eigenvector equation also at the wraparound. In either direction the small unnormalized transition is a Fourier matrix with diagonal root phases and permutations. Drop the output phases and absorb the input diagonal into a row multiplier D on A, reindexing rows or frequencies if needed. The large unnormalized transition C has root entries and $C^t\bar C=qI$. Set
$$
W=DAC^t,\qquad V=\bar D\bar A\bar C^t,\qquad WV^t=q^2I_p .
\tag{2}
$$
At each output column j form the polynomials
$$
w_j(T)=\sum_{i=0}^{p-1}W_{ij}T^i,\qquad
z_j(T)=\sum_{i=0}^{p-1}V_{ij}T^{-i}
\quad\bmod (T^p-1).
$$
The second basis amplitudes are $w_j(\zeta_p^k)/(pq)$ up to phase. The reversed exponents give their conjugates with the same normalization. Unbiasedness gives $w_j(\zeta_p^k)z_j(\zeta_p^k)=pq$ for every k. Interpolating **in characteristic zero** therefore gives
$$
w_j z_j=pq\quad\bmod(T^p-1).
\tag{3}
$$

## 2. Working modulo p, including ramification

Enlarge the field to contain the roots used above and extend the chosen valuation. Its normalization on the original field is unchanged. Work over its valuation ring $\mathcal O$. Since A has unit complex moduli, its conjugate entries belong to the field automatically. No assumption that conjugation preserves v is used.

Put $m=\min v(A_{ij})$, $M=\max v(A_{ij})$. Choose scalars $\alpha,\beta$ of valuations $-m,M$ respectively, for example the inverse of a minimizing entry and a maximizing entry. The matrices $W'=\alpha W$ and $V'=\beta V$ have integral entries since the transition phases are local units. The scalars are chosen independently. Write $w'_j,z'_j$ for their polynomials and $S_j=w'_j(1)$.

In $(\mathcal O/p\mathcal O)[T]/(T^p-1)$ the Frobenius identity gives $(w'_j)^p=S_j^p$ since $T^p=1$. This holds in the possibly nonreduced ring modulo **p itself**. By (3), $w'_j z'_j=\alpha\beta pq$ vanishes there because $v(\alpha\beta)=M-m\ge0$. Multiplying by $(w'_j)^{p-1}$ gives $S_j^p z'_j=0$ in that ring. The monomials $T^{-i}$ form a free basis over the coefficient ring, so
$$
S_j^p V'_{ij}\in p\mathcal O .
$$
Multiplication by $(V'_{ij})^{p-1}$ yields $v(S_j V'_{ij})\ge1/p$ for every i and j, taking $v(0)=+\infty$. But from (2), for every i,
$$
\sum_j S_j V'_{ij}=\sum_h(W'(V')^t)_{hi}=\alpha\beta q^2 .
$$
The left side has valuation at least $1/p$ and the right side has valuation $M-m$ since $p\ne q$. This proves (1).

## 3. Consequences and checks

For dephased A the field $K=\mathbb Q(A_{ij})$ is closed under conjugation. Conjugation permutes the places above p, preserving local degrees, and transforms a minimum valuation into the negative maximum. Thus the p-part of the usual absolute logarithmic projective height of the entry tuple is
$$
\frac{\log p}{[K:\mathbb Q]}\sum_{v\mid p}[K_v:\mathbb Q_p](-\min_{ij}v(A_{ij}))
=\frac{\log p}{2[K:\mathbb Q]}\sum_{v\mid p}[K_v:\mathbb Q_p]\Delta_v(A)
\ge\frac{\log p}{2p}.
$$
Other contributions are nonnegative because the tuple includes 1. A conjugation-stable place would have all entry valuations zero, contradicting (1). The proof gives a quantitative obstruction even at the remaining places. In particular, already a single candidate ray with all root-of-unity phases in the computational basis is impossible. An arbitrary complex extension is still open in general.

Run `python -I check.py` with Python 3.10+. The analytic proof does not depend on the computations. The script checks the symbolic Frobenius congruence by monomial enumeration for five primes, and tests (2), Fourier reversal and cyclic multiplication on finite-field examples. These are algebraic test inputs, not proposed unbiased vectors. The problem has no official checking program.

Eric·zhou | hustibpe | hov31653-boop. AI-assisted research with OpenAI Codex (GPT-6). Text and data CC BY 4.0, original code Apache-2.0.

# PC-6347 · Complete quaternionic mutually unbiased bases in every power of two

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6347) · [Explicit dimension-eight rays](d8.txt) · [Standalone verifier](check.py) · [Construction](generate.py)

**Theorem.** For every $m\ge1$, dimension $d=2^m$ admits $2d+1$ mutually unbiased bases of the right quaternionic Hilbert space $\mathbb H^d$. In particular this gives 17 bases in dimension 8, 65 in dimension 32 and the whole family $d=2\cdot4^j$. Conversely, if a complete family in dimension $d\ge2$ has a group of right-linear unitary symmetries preserving each basis setwise and acting transitively on the rays of even one basis, then d is a power of two.

The converse has a symmetry hypothesis. Whether other dimensions admit complete families without it remains open here.

**Relation to prior work.** [Kantor, Quaternionic Line-Sets and Quaternionic Kerdock Codes](https://pages.uoregon.edu/kantor/PAPERS/quatpap.pdf), especially Proposition 4.3 and §6, gives the link between minus-type spreads and quaternionic frames. Theorem 1.1 there uses even n with $d=2^{n-2}$, as summarized in [McNulty and Weigert, §9, pp. 65–66](https://arxiv.org/pdf/2410.23997). Here we work directly in the minus-type space. Restrict a binary quadratic form to each line over a larger field and take its trace-zero part. This avoids the parity requirement of an ambient plus-type spread. The proof below includes the passage to quaternionic bases. I make no claim of priority for the finite-geometric construction.

## 1. A partition by singular subspaces

Put $q=2^{m+1}=2d$, $F=\mathbb F_q$, and write T for absolute trace to $\mathbb F_2$. Choose $\delta$ of trace one. The trace is nonzero since its defining polynomial has degree $q/2<q$, and the pairing $T(xy)$ is nondegenerate by invertibility of multiplication by nonzero x.

On $F^2$ take the binary quadratic form
$$
Q(x,y)=T(x^2+xy+\delta^2 y^2).
$$
For every nonzero pair $(u,v)$ the field element $c=u^2+uv+\delta^2v^2$ is nonzero. For $v\ne0$ a zero would give $z^2+z=\delta^2$, impossible by trace, and $v=0$ is immediate. On the field line $(tu,tv)$ the form is $T(ct^2)$, a nonzero binary linear functional of t since squaring is a bijection. Its kernel has binary dimension m. Thus the $q+1$ field lines give $2d+1$ totally singular m-spaces meeting pairwise only at zero and covering every nonzero singular vector once.

For explicit coordinates let $e_0=\delta$ and extend it by a basis $e_1,\ldots,e_m$ of the trace kernel. Write $x=\sum x_i e_i$ and $y_i=T(e_i y)$. Then $T(x)=x_0$ and $T(\delta y)=y_0$. Set $a=(x_1,\ldots,x_m)$, $b=(y_1,\ldots,y_m)$ and $h=(x_0,y_0)$. We obtain
$$
Q=a\cdot b+x_0+y_0+x_0y_0=a\cdot b+\mathbf1_{h\ne0}\pmod 2.
$$

## 2. Quaternionic operators

Label the standard basis by $z\in\mathbb F_2^m$. Use $u_{00}=1,u_{10}=i,u_{01}=j,u_{11}=k$. For each binary label $\ell=(a,b,h)$ define the right-linear operator
$$
D_\ell(e_z s)=e_{z+a}(-1)^{b\cdot z}u_h s,\qquad s\in\mathbb H .
$$
These are unitary, their products are $D_{\ell+\ell'}$ up to real sign, and $D_\ell^2=(-1)^{Q(\ell)}I$. Thus singular labels give self-adjoint involutions. Two operators commute or anticommute according to the polar form $Q(\ell+\ell')+Q(\ell)+Q(\ell')$, by squaring their product. In particular each singular subspace yields commuting operators.

Use real trace $\tau(A)=\operatorname{Re}\sum_z A_{zz}$, cyclic by $\operatorname{Re}(uv)=\operatorname{Re}(vu)$. It gives quaternionic rank on orthogonal projections. Every nonzero label has zero real trace, by a fixed-point-free shift, a nontrivial binary character, or a purely imaginary quaternion.

Choose any binary basis $\ell_1,\ldots,\ell_m$ for one of the singular spaces. For each sign string define
$$
P_\epsilon=2^{-m}\prod_{r=1}^m(I+\epsilon_rD_{\ell_r}).
$$
These are mutually orthogonal projections summing to I. Independence of the labels leaves just the identity term in the real trace, hence $\tau(P_\epsilon)=d/2^m=1$. Their ranges are an orthonormal basis of rays. Between distinct singular spaces the two label sets meet only at zero. Expanding the product of their projections therefore gives
$$
\tau(P_\epsilon P'_\eta)=d/2^{2m}=1/d.
$$
This is the squared quaternionic overlap, proving existence.

Conjugation by any $D_\ell$ changes only the signs on the generators in each subspace. The polar form is nondegenerate, being the sum of the standard binary pairings on the a,b and h coordinates. Every linear functional on an m-space extends to the ambient space and hence is given by pairing with a label. Thus these symmetries preserve every basis and act transitively within each one.

## 3. The converse under symmetry

Let K be the group of projective right-linear unitary symmetries preserving each of the $2d+1$ bases setwise. We first record a trace identity. The d centered projectors $P-I/d$ from one basis span a real space of dimension $d-1$, and the spaces from different bases are orthogonal for $\tau(AB)$. Their dimensions sum to $(2d+1)(d-1)=2d^2-d-1$, the entire traceless quaternionic Hermitian space. An operator fixing every ray therefore commutes with all Hermitian matrices. Commuting with diagonal coordinate projectors makes it diagonal. Commuting with all Hermitian off-diagonal pairs makes its entries equal and real. Thus the kernel on rays is just $\{\pm I\}$ before projectivization, so K is finite.

For a lift U of an element of K, write $f_j$ for its fixed-ray count on basis j. The real trace of conjugation by U on all Hermitian matrices is
$$
1+\sum_j(f_j-1)=\sum_j f_j-2d.
$$
Indeed on each centered span it acts as the permutation representation minus its constant direction.

Consider an element of odd prime order p in K. Adjust its lift by a sign so $U^p=I$. In any of these bases U is monomial. On the diagonal part of the Hermitian space the trace is $f_j$. An off-diagonal quaternionic coordinate is indexed by an unordered pair. Since the permutation has odd order, only pairs of individually fixed rays can contribute trace. If there were a basis without fixed rays, conjugation would have trace zero. This would force $\sum_j f_j=2d$, so at least two bases would have fixed rays.

In fact there must always be two such bases, since with at most one we would be in that same zero-trace situation. For a fixed ray choose a unit vector v with $Uv=v s_v$. The quaternion $s_v$ has p-th power one. For fixed rays in different bases the nonzero inner product intertwines their scalars, so all fixed-ray scalars have a common real part $\alpha$, using the other basis also to compare rays within a basis. Odd p gives $\alpha\ne0$. The invariant real trace of U is $f_j\alpha$, so all bases have the same positive count f.

Each fixed pair contributes $4\alpha^2$ to the real trace on Hermitian matrices. Its action is $z\mapsto s_v z\overline{s_w}$, whose real trace is $4\operatorname{Re}(s_v)\operatorname{Re}(s_w)$ by the basis $1,i,j,k$. Comparing traces yields
$$
(2d+1)f-2d=f+4\binom f2\alpha^2,
\qquad (f-1)(d-f\alpha^2)=0 .
$$
The second factor can vanish only for $f=d$, excluded by faithfulness. Hence $f=1$ and $p\mid d-1$ by the p-cycle decomposition. In particular **no odd prime dividing d divides the order of K**. Transitivity on one basis requires $d\mid |K|$, proving the converse.

## 4. Exact reproduction

The file [d8.txt](d8.txt) has 136 rows, eight consecutive rows per basis. The 32 integers in a row are eight quaternions, each in order $1,i,j,k$. Divide each row by its real Euclidean norm. [check.py](check.py) reads the raw integers and directly multiplies conjugate quaternion pairs, independently of finite fields and the generator. It checks all 476 within-basis and 8,704 cross-basis pairs. Keep Python assertions enabled.

```text
python -I check.py
python -I generate.py
python -I generate.py 3 rebuilt8.txt
python -I check.py rebuilt8.txt 8
python -I generate.py 5 rebuilt32.txt
python -I check.py rebuilt32.txt 32
```

Python 3.10+ suffices. The generator takes m and an output path, with polynomial choices supplied for $1le mle7$. Without arguments it checks all seven partitions. To extract a ray it applies the unscaled projector to coordinate vectors until it finds a nonzero column, then divides out the integer gcd. The finite table in the program limits the sample runs only.

[Eight-dimensional check](check_output.txt) · [All direct checks through d = 32](all_checks.txt) · [Partitions through d = 128](partition_output.txt) · [Research log](log.md)

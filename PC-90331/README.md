# PC-90331 · An interleaved contraction at eight and the limit of contiguous three-dimensional slabs

Eric·zhou · hustibpe · [Physics Commons problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90331)

**Partial result.** For every normalized complex five-party AME tensor of equal local dimension $d$, I obtain

$$
 |Z_8|\le d^{-8065}.
$$

The proposed exponent is 8065. This improves the unrestricted exponent 8029 in [Titov, §5][T], settling the first previously open dyadic index in these sources. The unrestricted question at higher dyadic indices remains open. I also prove that **8047 is optimal at eight** under the individual-vertex norm method when each three-dimensional coordinate slab must be contiguous. For all dyadic $n\ge 2$ I give an obstruction for such orders. Neither the slab restriction nor any stabilizer hypothesis is needed for the first inequality.

## 1. An exact order certificate

Use the graph in [Zhang and Cui, §§4–5][Z]. The vertices $B(r)$ and $A(r)$ represent the conjugate and ordinary tensors. Write $N=n^4$. Each $B(r)$ joins $A(r)$ and $A(r+e_i)$ for $i=1,\ldots,4$ on the torus. Let $j$ count earlier neighbors at a vertex. Its map from the already exposed legs to the other legs has operator norm $d^{-\min(j,5-j)/2}$ because the smaller side has uniform Schmidt coefficients. The frontier of uncontracted legs evolves by this map tensored with identities and by permutations, beginning and ending at a scalar. Thus the order gives an exponent

$$
 \tfrac12\sum \min(j,5-j)=2N-(D_-+D_+)/2,\qquad
 D_-=\sum(2-j)_+,\quad D_+=\sum(j-3)_+ .
$$

This uses the order lemma of [Zhang and Cui][Z] with the deficit notation of [Titov][T].

[order.txt](order.txt) is a permutation of 1 through 8192. With $i=x+8y+64z+512w$, the label of $B$ is $1+i$ and the label of $A$ is $4097+i$. Read left to right. For each $i$ in $0,\ldots,4095$, pair label $1+i$ with $4097+i$ and with

$$
 4097+i+s-8s[\lfloor i/s\rfloor\bmod 8=7],\quad s\in\{1,8,64,512\}.
$$

Increment the count of the later endpoint. In order of $j=0,\ldots,5$ the resulting histogram is

$$
 (14,99,3983,3990,85,21).
$$

It gives $D_-=127$, $D_+=127$, hence the claim. Together with the four-level construction in [Zhang and Cui, §§2–3][Z], this also shows optimality among all orders at eight. The search heuristic has no role in this finite proof. Run **python check.py** beside the two text certificates. The [checker](check.py) also reconstructs open wires using tuples and inverse translations independently of the integer-stride enumeration.

## 2. A ceiling for contiguous slabs at every dyadic index

Fix one coordinate $w$ and require that for every $w$ all $2n^3$ vertices in that slab form a single interval. Allow any slab permutation and arbitrary permutations inside them. I claim

$$
 D_-,D_+\ \ge\ \tfrac32 n^2+1+(n-2)n .
$$

The obstruction in [T, §6] concerns two-dimensional sheets. A slab may interleave those sheets. Here the critical local count comes from a four-symbol code on a three-dimensional torus.

Within a slab each $B$ has neighbors $A$ at offsets $0,e_1,e_2,e_3$. Let $a,b$ be the numbers of earlier external neighbors for each $A,B$, respectively. Both are zero or one, according to the positions of the preceding and following cyclic slabs. Use auxiliary edge labels over $F=\mathbb F_4$. At a vertex with external count $c$, impose a length-four linear code of dimension $2-c$ in which any $2-c$ symbols determine the word and each set of fewer symbols is freely specifiable. If $h$ internal neighbors precede it, revealing the incident labels costs at most $(2-c-h)_+$ field symbols. Indeed the $h$ shared labels are already known. Thus the dimension of any such compatible labeling space lower-bounds the slab contribution to $D_-$. This generalizes the reveal argument in [Titov][T]. These labels constrain the order only.

### No earlier external neighbors

At both colors use the code
$$
 (X,Y,X+pY,X+qY)
$$
for distinct nonzero $p,q\in F$, with the four entries indexed by offsets. Put $X,Y$ at the $A$ sites. As in the translation equations of [Z, §2], a $B$ vertex has first two symbols $X,\tau_1Y$, where $\tau_i$ shifts by $e_i$. Its remaining checks give the square system

$$
 M\binom X Y=0,\quad
 M=\begin{pmatrix}u&p(u+v)\\w'&q(w'+v)\end{pmatrix},
 \qquad (v,u,w')=(1+\tau_1,1+\tau_2,1+\tau_3).
$$

The fields form the regular module of $R=F[v,u,w']/(v^n,u^n,(w')^n)$ since the shifts generate all translates of a point mass and Frobenius gives the stated relations. Kernel and cokernel have equal dimension over $F$.

As the variables range freely, the linear matrix spans a hyperplane of two-by-two matrices. The defining relation has coefficient rows $(1,p^{-1})$ and $(1,q^{-1})$, so its coefficient matrix is invertible. Invertible constant row and column changes therefore take this hyperplane to the symmetric matrices. Indeed under the entrywise pairing the coefficient matrix transforms by inverse transposes on the two sides and can be made the off-diagonal exchange matrix. The three symmetric entries $x,y,z$ are independent linear coordinates, preserving the ideal of $n$th powers by Frobenius in both directions. Hence we may use

$$
 M'=\begin{pmatrix}x&y\\y&z\end{pmatrix}.
$$

Map the cokernel of $M'$ onto the odd-total-degree part of
$$
 F[s,t]/(s^{2n},s^n t^n,t^{2n})
$$
by $x=s^2,y=st,z=t^2$ and sending the two target generators to $t,s$. Both columns vanish in characteristic two. Every surviving odd monomial is generated this way since it is $s$ or $t$ times a product of quadratics. The square of side $2n$ with its upper $n$-by-$n$ corner removed contains $3n^2/2$ odd monomials because $n$ is even. This proves the needed lower bound. The last vertex inside this slab has four earlier neighbors, so it costs one in $D_+$.

### One earlier external neighbor per pair of colors

Take $a=1,b=0$. Give each $A$ a repeated symbol $f$, and each $B$ a word
$$
 (X,Y,(1-p)X+pY,(1-q)X+qY)
$$
where $p,q$ are the two elements of $F$ outside $\{0,1\}$. With $S$ denoting cyclic shift along axis one, propagate an arbitrary length-$n$ row in directions two and three by $(1-p)I+pS$ and $(1-q)I+qS$. The maps commute and their $n$th powers are the identity by Frobenius. This gives $n$ independent parameters. Color exchange with coordinate negation treats $a=0,b=1$. Reversal still gives one earlier external neighbor per pair, so both deficits are at least $n$ in either case.

### Summing

In the slab cycle the numbers of local minima and maxima agree, say $m\ge1$ each, counting the two external directions separately even at $n=2$. A minimum costs at least $3n^2/2$ in $D_-$ and at least one in $D_+$, with roles reversed at a maximum. Both totals are at least
$$
 m(3n^2/2+1)+(n-2m)n,
$$
minimized at $m=1$. At eight this gives 145 on each side. The argument applies to any coordinate by symmetry.

## 3. Attaining the slab ceiling at eight

Take slabs in increasing $w$. The first uses [slab.txt](slab.txt), with labels $1+x+8y+64z$ for $B$ and 512 more for $A$. Its deficits are $(96,1)$. Use its reversal in the last slab, giving $(1,96)$.

In every intermediate slab visit the sheets in increasing $z$. Use the row and color orders of [T, §5]. At $z=0$ scan increasing $y$ with all $A$ before all $B$ in a row. At $z=7$ reverse that list, exchange colors and negate the two internal coordinates modulo eight. At all other $z$ visit all $A$ before all $B$. The checker assembles this permutation and verifies $(8,8)$ for each intermediate slab. Hence the deficits are $(145,145)$, attaining the ceiling. The interleaved certificate exceeds this ceiling and so cannot belong to this class.

## Sources and scope

* [Xinglang Zhang and Zhiqing Cui, Five-party perfect tensors at dyadic replica indices][Z], [proposal #3053](https://github.com/OpenRSI-Foundation/physics-commons/issues/3053). Their general order at eight gives 8004. Their field example attains 8065.
* [Denis Titov, Dyadic five-party contractions with matrix slopes and a sheet bound for arbitrary perfect tensors][T], [#3283](https://github.com/OpenRSI-Foundation/physics-commons/issues/3283). The sheet bound gives 8029 at eight.
* [#3354](https://github.com/OpenRSI-Foundation/physics-commons/issues/3354) and [#4699](https://github.com/OpenRSI-Foundation/physics-commons/issues/4699) address stabilizer classes. No such restriction is used here.

AI assistance and unsuccessful approaches are described in [log.md](log.md). Text and certificate data are CC BY 4.0. Code is Apache-2.0.

[Z]: https://github.com/DelicateNorman/dyadic-perfect-tensors/blob/f39ce2b9912f7ddd835384e3baa3f63ffddd88cb/proof.md
[T]: https://github.com/DTitovAI/physics-commons-research/blob/9fd219bc593a99cb9c1d23a650a22aeea78cf78f/pc-90331-dyadic-sheets/proof.md

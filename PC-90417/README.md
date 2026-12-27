# PC-90417 · Quantitative stability for Lorenz averages

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90417) · [Yue Ma’s issue #3462](https://github.com/OpenRSI-Foundation/physics-commons/issues/3462) · [Pinned certificate](https://github.com/yuema137/physics-commons-tasks/tree/505c40c07d4403eda844016f6f4654ad573e17d2/results/lorenz-x2z-sharp-bound)

Yue Ma supplied the sharp bound and polynomial certificate. This note independently verifies it and derives a stability estimate. No priority claim is made.

Let $u=(x,y,z)$ solve the Lorenz system with derivatives $10(y-x),28x-y-xz,xy-8z/3$. Let $D$ be Euclidean distance to the two-point set $(a,a,27)$ with $a=\pm\sqrt{72}$. Every trajectory satisfies

$$
\limsup_{T\to\infty}\frac1T\int_0^T
\left(x^2z+\frac{D(u)^2}{746496}\right)dt\le1944.
$$

Either constant solution at these equilibria proves sharpness. Along any sequence of times tending to infinity whose averages of $x^2z$ tend to $1944-\epsilon$, the upper limiting fraction of time at distance at least $r>0$ is at most $746496\epsilon/r^2$.

## Proof

Set $X=x/8,Y=y/8,Z=z/27$. The supplied polynomial V is evaluated in these coordinates. The program expands $S=1944-x^2z-\dot V$ over rational numbers and verifies its equality to two summed quadratic forms in the supplied polynomial vectors. By exact symmetric elimination their matrices remain positive definite after subtraction of $I/1024$ and $I/8192$, respectively. The program checks the presence of the following coordinates, giving

$$
S\ge ((Z-1)^2+(X^2-9/8)^2)/1024+(Y-X)^2/8192.
$$

Choose the sign of a to match x, breaking ties arbitrarily. Then $(x-a)^2\le (x^2-72)^2/72$. Since $(y-a)^2\le(5/4)(y-x)^2+5(x-a)^2$,

$$
D^2\le729(Z-1)^2+(1024/3)(X^2-9/8)^2+80(Y-X)^2\le746496 S.
$$

The largest multiplier is $729\cdot1024$, exceeding both $1024^2/3$ and $80\cdot8192$.

Finally $H=x^2+y^2+(z-38)^2$ satisfies
$\dot H=-20x^2-2y^2-(16/3)z(z-38)\le-2H+(8/3)38^2$ by completing the square. This guarantees forward existence and boundedness, so the integral of $\dot V$ divided by T tends to zero. Integration proves the result. The time fraction follows from $r^2 1_{D\ge r}\le D^2$. Pointwise convergence is not implied.

## Reproduction

Run `python -I check.py` with Python 3.10+ and internet access, or pass the downloaded certificate_8.json as the first argument. Only the standard library is used. See [output](check_output.txt) and [log](log.md).

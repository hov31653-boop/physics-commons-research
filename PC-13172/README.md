# PC-13172 · An exact square-root exponential bound in the perimeter

**Claim.** The ordered square-lattice polygon count in [PC-13172](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13172) can be computed deterministically in $2^{O(\sqrt n)}$ bit operations, with n the perimeter. This gives a subexponential bound. It leaves the polynomial-time question in [Pak, Conjecture 2.14](https://arxiv.org/pdf/1803.06636#page=11) open.

**Context.** [Nederlof](https://arxiv.org/abs/1904.11285) gives a general planar pattern counting bound with a soft-O square-root exponent for connected bounded-degree patterns. [Cai and Maran](https://arxiv.org/abs/2208.09948) measure a square-root exponent in host size. Here a natural host has quadratically many vertices. Our grid-specific argument bounds the exponent directly by a constant times the square root of the requested perimeter. We make no claim of priority over all algorithms.

## Normalization

Odd n gives zero by parity. In a simple cycle of even length n, at least two edges run along each axis, and the span in each direction is at most $(n-2)/2$. Count undirected edge sets of single cycles of length n in the square with coordinates $0,\ldots,n/2-1$ that touch both coordinate axes. This chooses exactly one translate. Multiply by $2n$ to restore starting vertex and direction. Two choices giving the same step sequence would identify the same finite vertex set by translation, so the translation would have to be zero, with the same start and first edge.

## Selecting one sparse cut without double counting

A rectangle R consists of consecutive rows and columns of vertices. Split the longer dimension w (horizontal on ties). Stop at a single vertex. Among gaps between successive coordinates allow those leaving at least $\lceil w/4\rceil$ vertices on each side along this dimension. Take the first K allowed gaps, where K is the largest power of two at most their number. Thus $K\ge w/8$ for $w\ge2$.

For the edge set under consideration, weight a gap by the number of selected internal edges crossing it. Bisect the candidate list repeatedly, keeping the half with smaller total weight and the first half on ties. This selects exactly one gap. The final weight is at most $n/K$: every internal edge contributes to at most one gap, and at most n internal edges are possible in a degree-at-most-two configuration on at most n used vertices.

The algorithm tries all K candidate gaps and every subset S of their crossing edges of size at most $\lfloor n/K\rfloor$ at the chosen gap. **Only one gap is cut in a trial.** No other gap has selected edges prescribed. To verify a trial g, record the two half-intervals at each bisection on the route to g. It is enough to count selected edges crossing each interval and verify the comparisons with the prescribed tie rule. There are only $2\log_2 K$ such counts, even when K is large.

## Rectangle tables

A call fixes R, a set of ports and a list of inherited counting queries. Each port is one selected edge to the outside, drawn as a half-edge. All other outward edges are absent. Each query specifies an axis and an interval of gaps in absolute coordinates. Count only edges **internal** to this call crossing those gaps along that axis.

Each table entry counts internal edge sets. Every vertex has degree zero or two including its port incidences. Record:

- the number of used vertices, at most n, and two bits for touching the global axes;
- the answers to all inherited queries;
- a pairing of the ports by disjoint paths, or a special marker for one cycle without paths. The empty pairing without a cycle means no used vertices.

Discard any closed cycle accompanied by another component, since all its vertices already have degree two. Pairings do not cross in boundary order: draw the rectangle with half a lattice spacing of margin and use the half-edges to reach distinct points of its boundary. Even a path using two ports at one corner obeys this rule. With p prescribed ports the number of pairings is at most $2^p$ by the balanced-parenthesis encoding, including the empty case.

At a single vertex accept zero ports as empty and two as one path. In each trial distribute old ports by their inside endpoints and give the two children the respective halves of S. Pass all inherited queries plus the new comparison queries to both children. For each pair of child entries:

1. Add vertex counts, take the union of the touch bits, and add query answers **plus** the contribution from S. The child interiors and S partition the internal edges.
2. Reject counts above n or failed comparisons. Throw away only the current split's comparison answers.
3. Splice the two paths meeting at each paired half-edge of S. Joining the ends of the same path closes a cycle. Retain only the allowed component types. Multiply child multiplicities and add into the resulting parent entry.

Inductively, restriction to the uniquely selected gap supplies exactly one trial for every admissible configuration, and the child edge sets are uniquely determined. Conversely gluing two entries passing the tests reconstructs a configuration with precisely that selected gap. At the root take n vertices, both bits, no ports and the cycle marker. Degree two ensures edge length n.

## Bit complexity

A trial at scale w chooses a subset of at most w positions, of size at most $\min(w,8n/w)$. For $w\le4\sqrt n$ the subset count is at most $2^w$. For $w>4\sqrt n$, the logarithm of the count is

$$
O\left(\frac n w\left(1+\log\frac{w^2}{n}\right)\right).
$$

Indeed for $m=\lfloor8n/w\rfloor\le w/2$, the sum of binomial coefficients through m is at most $(m+1)(ew/m)^m$. The bound holds with fewer available positions by padding.

On each branch the maximum side contracts by a factor at most $3/4$ every two splits, since the longer side is always cut. Depth is $O(\log n)$. Only constantly many splits occur in each dyadic scale. Below $4\sqrt n$ the sum of w over these splits is $O(\sqrt n)$. Above it the logarithmic costs sum to at most a constant times

$$
\sqrt n \sum_{j\ge0}(1+j)2^{-j}=O(\sqrt n).
$$

The K choices and the two recursive calls per trial add only $O(\log^2 n)$ to the logarithm along a branch. Consequently the entire recursion tree has $2^{O(\sqrt n)}$ calls: even without caching, bound the leaves by the maximum product of branching factors along a path (induct on depth), and multiply by depth plus one. Child tables are computed once per trial before iterating over pairs of rows.

Each call has at most the sum of ancestor cut sizes in ports. The same dyadic sum, now using $\min(w,8n/w)$, gives $O(\sqrt n)$ ports. Port locations are fixed within a call. There are $O(\log^2 n)$ inherited counts with values from 0 to n, costing $O(\log^3 n)=O(\sqrt n)$ bits in the exponent. Including the noncrossing pairings, each table has $2^{O(\sqrt n)}$ entries. Even quadratic joins and linear scans for aggregation preserve the bound. Multiplicities use polynomially many bits since a rectangle has $O(n^2)$ edges. Generating subsets in increasing size, comparisons, splicing and arithmetic therefore give the claimed bit bound. Caching is optional.

## Reproduction

Run `python -I check.py` with Python 3.10+ to compare the rectangle implementation with independent ordered depth-first walk enumeration for n=4 through 14. Pass a single perimeter as argument to run the rectangle algorithm alone. Small cases test the implementation. The asymptotic bound is analytical and does not promise competitive wall-clock performance. [Output](check_output.txt) · [Log](log.md).

# PC-91001 · Uniform exclusion in arbitrarily shifted Euler derivative windows

[Problem and prior submission #8971](https://github.com/OpenRSI-Foundation/physics-commons/issues/8971) · [Prior proof, sections 3–5 and 9](https://github.com/DelicateNorman/ising-cold-pressure/blob/5ae6f33d8b97a97c93503098ab7c8fad5ccab5f7/proof.md) · [Input coefficients](https://github.com/DelicateNorman/ising-cold-pressure/blob/5ae6f33d8b97a97c93503098ab7c8fad5ccab5f7/theta.json)

Write $J_k=(t\,d/dt)^k F$ for the ordered low-temperature branch. For **every integer s at least zero**, no nonzero complex polynomial in $t,F,J_{s+1},\ldots,J_{s+r}$ vanishes identically under any of the following simultaneous bounds. Here d bounds total degree in the listed J variables, h bounds t degree, and the degree in F is unrestricted.

| d | (r,h) |
|---|---|
|1|(1,12), (2,8), (3,5), (4,4), (5,3), (8,2), (12,1)|
|2|(1,8), (2,3), (3,1), (5,0)|
|3|(1,5), (2,1), (3,0)|
|4|(1,4)|
|5|(1,3), (2,0)|
|8|(1,2)|

For example even eight consecutive derivatives arbitrarily far out admit no affine linear relation with quadratic polynomial coefficients. The original finite rank table treats s=0. The new step is a simultaneous certificate for infinitely many shifts. Wider or higher degree relations remain possible.

## Argument

We use two inputs from #8971. Its separation result for F applies to any finite order s+r, including polynomials ignoring the first s derivatives. Thus a relation would yield a nonzero relation free of F by collecting its powers. We also use its exact first 27 coefficients A of J1, indexed from zero. The checker does not rederive those inputs.

Form the coefficient matrix through degree 26 with columns
$$
t^a\prod_{k=1}^r J_{s+k}^{b_k},\quad 0\le a\le h,\quad b_k\ge0,\quad \sum b_k\le d.
$$
Each derivative entry at degree n is $A_n n^{s+k-1}$ for positive n, with constant term zero. All positive indices used are units modulo both 113 and 29. Fermat's theorem makes 112 a common period in s since 28 divides 112. Truncated products and shifts preserve the period. This is periodicity of finite matrices modulo primes only.

For each family and each residue from 0 through 111, elimination gives full column rank over at least one of the two fields. A nonzero minor there lifts to a nonzero integer minor for every shift in that residue, proving independence over the complex numbers. The minor and prime may depend on the residue.

## Reproduction

Run `python -I check.py` with Python 3.9+. [Output](check_output.txt) gives d, r, h, number of residues requiring fallback after the 113 test, and residues still unresolved after the 29 test. Every final list is empty. [Log](log.md).

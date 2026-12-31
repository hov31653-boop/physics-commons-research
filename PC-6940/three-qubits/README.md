# PC-6940 · All Schmidt numbers on three qubits per register

Eric·zhou (hustibpe) · Partial solution for expert review

For each fixed list of eight Schmidt coefficients the [proof](proof.md) gives the exact largest witness value. One attaining diagonal placement pairs the largest coefficient with the smallest at opposite vertices of the cube, and continues inward. Orient the pairs to minimize the absolute difference of the two parity sums. In particular the proposed proof gives **M(3,5) = 1 + √(10 + 2√17)** and the conjectured graph formula for all eight values of k. The arbitrary-register conjecture remains open here.

Run `python verify.py` in this directory with Python 3.10 or later. The [standard-library checks](verify.py) have [recorded output](check_output.txt). They test the finite identities and examples. The full argument requires mathematical review.

## Prior announcement

The [review of #15808](https://github.com/OpenRSI-Foundation/physics-commons/issues/15808) identified Z. He's earlier [DataCite abstract, DOI 10.5281/zenodo.25068257](https://api.datacite.org/dois/10.5281/zenodo.25068257), registered on 10 December 2026. It states all eight thresholds, including k = 5, and outlines a fixed-spectrum proof. We credit that announcement. Our materials supply a detailed argument and explicit placement rule. We have only compared the public abstract.

## Research note

The starting point was to ask when one can replace a coefficient matrix by a diagonal one while preserving its singular values. In dimension eight, the seven generators admit a common real structure after removing a factor of i. The skew part of a positive coefficient matrix then gives four planes. The complementary-plane identities lead to sign choices, and a partial-sum argument compares the four skew values with the four eigenvalue gaps. This explains the antipodal placement and supplies a proof of the three-qubit value reported numerically in [Goel et al., Table 1](https://arxiv.org/html/2608.02439v1).

[Physics Commons PC-6940](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6940) · [Earlier singular-value reduction](../proof.md) · [Two-dimensional kernel](../kernel-two/README.md)

# PC-6940 · Pauli witness bounds at fixed Schmidt number

## All eighth fractions

For d = 2ⁿ and n ≥ 3, the following proofs give M(n,k) = 1 + 2μ(n,k) at every internal multiple of d/8. Arbitrary k remains open. The status column records Physics Commons decisions. AI-checked denotes automated review. Follow the issue links for updates.

| k | Maximum | Proof | Physics Commons status |
| --- | --- | --- | --- |
| d/8 | 2n − 5 | [Second moment](eighth/proof.md) | [#16402](https://github.com/OpenRSI-Foundation/physics-commons/issues/16402) accepted, AI-checked, B |
| 2d/8 | 2n − 3 | [Quarter](quarter/proof.md) | [#15810](https://github.com/OpenRSI-Foundation/physics-commons/issues/15810) AI-checked, B |
| 3d/8 | 2n − 5 + 2√2 | [Shifted sums](three-eighths/proof.md) | [#16430](https://github.com/OpenRSI-Foundation/physics-commons/issues/16430) accepted, AI-checked, B |
| 4d/8 | 2n − 1 | [Goel et al.](https://arxiv.org/html/2608.02439v1) | Source paper |
| 5d/8 | 2n − 5 + √(10 + 2√17) | [Paired sums](five-eighths/proof.md) | [#16441](https://github.com/OpenRSI-Foundation/physics-commons/issues/16441) accepted, AI-checked, B |
| 6d/8 | 2n − 3 + 2√2 | [Reversed order](three-quarters/proof.md) | [#16408](https://github.com/OpenRSI-Foundation/physics-commons/issues/16408) accepted, AI-checked, B |
| 7d/8 | 2n − 5 + 2√7 | [Kernel span](three-quarters/seven-eighths.md) | [#16408](https://github.com/OpenRSI-Foundation/physics-commons/issues/16408) accepted, AI-checked, B |

## Other results and supporting arguments

**Eight qubits, k = 253.** [Weighted restrictions and a deficit estimate](eight-253/README.md) give M(8,253) ≈ 16.871919349066 and optimality of deleting a three-vertex path.

**Seven qubits, k = 125.** [#17796](https://github.com/OpenRSI-Foundation/physics-commons/issues/17796) submitted for review. [Two half-dimensional restrictions and an exterior-power certificate](seven-125/README.md) give M(7,125) ≈ 14.783328135758 and optimality of deleting a three-vertex path.

**General transfer.** [A comparison of two pairs of spectral weights](seven-125/transfer/README.md) holds for positive matrices of every rank when n ≥ 6. The supplement derives the exterior identity in all dimensions.

**Six qubits, k = 61.** [#17793](https://github.com/OpenRSI-Foundation/physics-commons/issues/17793) submitted for review. [Two alternating contractions and a joint overlap bound](six-61/README.md) give M(6,61) ≈ 12.637712939681 and optimality of deleting a three-vertex path.

**Five qubits, k = 29.** [#16678](https://github.com/OpenRSI-Foundation/physics-commons/issues/16678) was accepted as AI-checked, B. [A skew-form contraction and a two-plane bound](five-twentynine/README.md) give M(5,29) ≈ 10.3983159490 and optimality of deleting a three-vertex path.

**Four qubits, k = 13.** [#16644](https://github.com/OpenRSI-Foundation/physics-commons/issues/16644) was accepted as AI-checked, B. [A weighted test on a three-dimensional kernel](four-thirteen/README.md) gives M(4,13) ≈ 7.9965858391 and proves optimality of deleting a three-vertex path.

**Three eighths.** [A shifted signed-sum inequality](three-eighths/README.md) gives M(n,3·2ⁿ⁻³) = 2n − 5 + 2√2 for n ≥ 3.

**Three quarters and seven eighths.** [Two bounds above half dimension](three-quarters/README.md) give exact maxima 2n − 3 + 2√2 and 2n − 5 + 2√7 respectively.

**One eighth of the dimension.** [A signed-sum concentration bound](eighth/README.md) gives M(n,2ⁿ⁻³) = 2n − 5 for n ≥ 3 and identifies all positive optimizers at this cutoff.

**Follow-up.** [Two-dimensional kernel](kernel-two/README.md) treats a different family, k = 2ⁿ − 2, for every n ≥ 2.

**Three qubits.** [Fixed-spectrum rearrangement](three-qubits/README.md) gives an explicit diagonal optimizer for every set of Schmidt coefficients when n = 3, including the cutoff k = 5.

**One quarter of the dimension.** [A sharp linear bound](quarter/README.md) proves M(n,2ⁿ⁻²) = 2n − 3 for n ≥ 2 and classifies equality in the bound.

Eric·zhou (hustibpe) · Partial result for expert review

For every register size n ≥ 2, the proposed proof gives **M(n,3) = 1 + 2√2** and **M(n,4) = 5** for the anticommuting Pauli witness. It also gives M(n,k) ≤ k+1 and proves stabilization at n ≥ ⌊k²/2⌋ for each fixed k ≥ 2. The general conjecture remains open.

[Proof](proof.md) · [Exact checks](verify.py) · [Expected output](check_output.txt) · [Research log](log.md)

A Gaussian fourth moment handles four. For three, rotation of the generators and decomposition into Clifford representations reduce the upper bound to four qubits. An exact exterior-power identity controls the unweighted three-dimensional projection. A pairwise transition bound then handles unequal Schmidt coefficients.

## Reproduce

Run in this directory with Python 3.10 or later, standard library only.

```sh
python verify.py
```

The script compares two constructions on every alternating triple in dimensions 4, 8 and 16, checks a matrix polynomial over the integers, verifies rational inequalities and tests the two attaining vectors. The reduction, geometric estimate and analytic inequalities require mathematical review. No official checker is listed.

## Scope and sources

- [Physics Commons PC-6940](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6940) defines the unrestricted optimization over states of bounded Schmidt number.
- [Goel et al., Detecting high-dimensional entanglement with simple measurements](https://arxiv.org/html/2608.02439v1), Eqs. (5)–(7) and Appendix D, supply the conjecture, graph construction and previous bounds. Their half-dimension case includes k = 4 at n = 3. At n = 2, k = 4 is unrestricted.
- [Jiang Han, #7321](https://github.com/OpenRSI-Foundation/physics-commons/issues/7321) addressed k = 2ⁿ−1 for n = 2 through 6. [Qingyun Qian, #10987](https://github.com/OpenRSI-Foundation/physics-commons/issues/10987) addressed that cutoff for all n. This overlaps k = 3 at n = 2. Neither cutoff proof is needed here.

The proposed advances concern the upper bounds for k = 3 from n = 3 onward and k = 4 from n = 4 onward, together with fixed-k reduction. No global priority claim.

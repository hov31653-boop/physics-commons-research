# PC-6940 · Two sharp thresholds above half dimension

Eric·zhou (hustibpe) · Partial solution for expert review

Put d = 2ⁿ and ρ = 1 − k/d. These results concern Schmidt number at most k in the Pauli witness of [Goel et al.](https://arxiv.org/html/2608.02439v1). In both rows the witness maximum equals one plus twice the optimal induced-cube adjacency radius.

| Cutoff | Exact maximum | Range | Proof |
| --- | --- | --- | --- |
| 3d/4 | 2n − 3 + 2√2 | n ≥ 2 | [Reversed eigenvalue order](proof.md) |
| 7d/8 | 2n − 5 + 2√7 | n ≥ 3 | [Kernel and its antiunitary image](seven-eighths.md) |

The [first theorem](proof.md) gives M(n,k) ≤ 2n − 2 − 4ρ + √(9 − 8ρ + 16ρ²) for k ≥ d/2. This improves the source paper's fidelity estimate throughout d/2 < k < d. It is sharp exactly at d/2, 3d/4 and d. The [second theorem](seven-eighths.md) improves this bound again for 7d/8 ≤ k < d. Neither theorem resolves general k.

The first row at n = 2, 3 overlaps [k = 3](../proof.md) and [k = d − 2](../kernel-two/README.md). The second row at n = 3, 4 overlaps k = d − 1 and k = d − 2. See [#7321](https://github.com/OpenRSI-Foundation/physics-commons/issues/7321) and [#10987](https://github.com/OpenRSI-Foundation/physics-commons/issues/10987) for the one-dimensional kernel.

## Verification

Run both commands in this directory with Python 3.10 or later.

```text
python -I verify.py
python -I ../eighth/verify.py
```

The [local checks](verify.py) use exact arithmetic for finite examples and algebraic identities. See [recorded output](check_output.txt). The first theorem is analytic. The second uses the [concentration lemma](../eighth/proof.md) from [#16402](https://github.com/OpenRSI-Foundation/physics-commons/issues/16402), whose [checker](../eighth/verify.py) and [output](../eighth/check_output.txt) are included at this same revision. Both arguments require mathematical review.

At n = 3 the [fixed-spectrum formula](../three-qubits/proof.md) in [#15808](https://github.com/OpenRSI-Foundation/physics-commons/issues/15808) already gives both k = 6 and k = 7. Its extra subtracted minimum makes it at least as strong as the fixed-spectrum estimate (4) here. The [one-eighth lemma](../eighth/proof.md) used for the seven-eighth result has since been accepted as AI-checked in [#16402](https://github.com/OpenRSI-Foundation/physics-commons/issues/16402).

## Research note

The [quarter-dimension method](../quarter/proof.md) bounds an overlap of positive matrices by zero. Above half dimension, ordering the eigenvalues in reverse gives a stronger estimate and a two-variable optimization. To reach the second threshold we split matrix space using the span of the kernel and its antiunitary image. A weighted Cauchy–Schwarz inequality applies the earlier sign-sum lemma on that span. The trace estimate retains its actual dimension to cover intersecting kernels.

[Physics Commons PC-6940](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6940)

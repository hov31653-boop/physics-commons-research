# PC-6940 · Five qubits per register, Schmidt number 29

Eric·zhou (hustibpe) · Partial solution for expert review

The [proof](proof.md) gives **M(5,29) = 1 + 2μ(5,29) = 11 − y**, where 0.601684051030 < y < 0.601684051031. Section 2 specifies the exact equation. This gives a matching quantum upper bound for the value 10.3983 in [Goel et al., Table 2](https://arxiv.org/html/2608.02439v1). The optimal deletion is a three-vertex path.

## Reproduction

From this directory run `python -I verify.py` using Python 3.10 or later. Keep [the parent checker](../verify.py) in its original location. The [local checker](verify.py) verifies the exterior-power identities, all interval constants and the ten graph deletion classes with exact arithmetic. See [recorded output](check_output.txt). The analytic steps require mathematical review.

## Research note

The [four-qubit proof](../four-thirteen/proof.md) uses a weighted kernel test. In five qubits the third exterior power has an additional eigenspace. Contraction by the alternating form of the antiunitary identifies the correction term. A positive operator obtained from the symmetric square bounds this correction by averaging on a two-plane. Section 5 gives a dimension-independent cancellation, although the proof as a whole is specific to five qubits.

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6940) · [Earlier rank-three estimate](../proof.md) · [Four-qubit submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/16644)

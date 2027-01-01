# PC-6940 · Eight qubits per register, Schmidt number 253

Eric·zhou (hustibpe) · Partial solution for expert review

The [proof](proof.md) gives **M(8,253) = 1 + 2μ(8,253) = 17 − y**, with 0.128080650933 < y < 0.128080650934. Section 1 defines the exact root. A three-vertex path is an optimal deletion. This improves the [previous upper bound](../three-quarters/seven-eighths.md) of about 16.93080. The general conjecture remains open.

## Reproduction

Run `python -I verify.py` here with Python 3.10 or later and the [parent Pauli routines](../verify.py) at the same revision. The [checker](verify.py) uses only the standard library. See [recorded output](check_output.txt) for the root signs, interval bounds, rational certificates, two exterior polynomials and graph verification. The analytic steps require mathematical review.

The supporting results are the [six-qubit two-vector lemma](../six-61/proof.md), [seven-qubit reductions](../seven-125/proof.md) and [general spectral comparisons](../seven-125/transfer/README.md). To reproduce the supporting finite checks, run `python -I verify.py` in each corresponding directory. The transfer is proved analytically.

## Research note

The two restrictions in the transfer supplement have different coefficients on the two alternating overlaps. This proof keeps them separate and applies each twice, with a second weighting of one kernel direction by 4/5. A Gaussian calculation bounds the signed deficit on that direction. A search for linear combinations of these estimates produced ten rational certificates. The submitted checker evaluates those fixed lists by exact arithmetic. For the two positivity tests the block symmetries also reduce the number of columns needed to certify annihilating polynomials.

[PC-6940](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6940) · [Goel et al., Eq. (7)](https://arxiv.org/html/2608.02439v1) · [#17793](https://github.com/OpenRSI-Foundation/physics-commons/issues/17793) · [#17796](https://github.com/OpenRSI-Foundation/physics-commons/issues/17796)

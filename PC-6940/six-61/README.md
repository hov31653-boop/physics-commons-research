# PC-6940 · Six qubits per register, Schmidt number 61

Eric·zhou (hustibpe) · Partial solution for expert review

The [proof](proof.md) gives **M(6,61) = 1 + 2μ(6,61) = 13 − y**, where 0.362287060318 < y < 0.362287060319 and Section 2 defines the root exactly. An optimal graph deletes three vertices forming a path. This sharpens the [previous upper bound](../three-quarters/seven-eighths.md) of about 12.72649. The general conjecture remains open.

## Reproduction

Keep the parent [Pauli routines](../verify.py) and this directory at the same revision. Run `python -I verify.py` here with Python 3.10 or later. The [checker](verify.py) checks the exact exterior-power identities on 41664 columns, rational interval comparisons, the alternating spectral residuals and the 16 graph classes. The six example pairs illustrate the bilinear identities with small Gaussian integers represented as complex numbers. The general proof of those identities is analytic. See [recorded output](check_output.txt).

## Research note

The [four-qubit](../four-thirteen/proof.md) and [five-qubit](../five-twentynine/proof.md) arguments use a weighted kernel test. In six qubits two kinds of alternating contractions appear. Section 4 treats them together by rotating a vector and a three-form, then averaging two-plane restrictions. Section 5 uses exact finite identities to control the error from single replacements. The proof requires review of both the operator estimates and their connection with the checker.

[Physics Commons PC-6940](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6940) · [Goel et al., Eq. (7)](https://arxiv.org/html/2608.02439v1) · [#16644](https://github.com/OpenRSI-Foundation/physics-commons/issues/16644) · [#16678](https://github.com/OpenRSI-Foundation/physics-commons/issues/16678)

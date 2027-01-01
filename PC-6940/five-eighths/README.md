# PC-6940 · Five eighths of the dimension

Eric·zhou (hustibpe) · Partial result for expert review

For n ≥ 3, the [proof](proof.md) gives **M(n,5·2ⁿ⁻³) = 2n − 5 + √(10 + 2√17)**. The attaining graph is a square with one leaf times the remaining cube. The n = 3 case overlaps the [three-qubit result and prior announcement](../three-qubits/README.md). The general conjecture remains open here.

## Verification

Run `python -I verify.py` in this directory with Python 3.10 or later. The [checker](verify.py) verifies strict constant comparisons by rational bounds and one real-variable trigonometric inequality with a mesh and rigorous interpolation error. See [recorded output](check_output.txt). The zero minimum in Section 5 follows from a polynomial identity. The matrix reduction and analytic inequalities require mathematical review.

This sharpens the [upper bound in #16408](../three-quarters/proof.md) at this cutoff. Substituting ρ = 3/8 in (1) gives approximately 2n − 0.627719, compared with 2n − 0.728442 here.

## Research note

The [three-eighth proof](../three-eighths/proof.md) uses decreasing multipliers for partial sums. At five eighths, some antipodal pairs of eigenvalues may have two positive entries. A shared parameter at the boundary keeps the multipliers ordered. A signed-sum inequality then follows by conditioning on a single large coordinate, with a cosine-product argument for the complementary case. The current proof requires no coefficient tables from the other cutoffs.

[Physics Commons PC-6940](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6940) · [Goel et al., Eq. (7)](https://arxiv.org/html/2608.02439v1) · [Antiunitary grading](../quarter/proof.md)

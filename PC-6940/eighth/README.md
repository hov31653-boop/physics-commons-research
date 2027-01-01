# PC-6940 · One eighth of the dimension

Eric·zhou (hustibpe) · Partial solution for expert review

For n ≥ 3 and 1 ≤ k ≤ 2ⁿ⁻³, the [proof](proof.md) gives **M(n,k) ≤ 2n − 6 + 8k/2ⁿ**. Equality occurs precisely at k = 2ⁿ⁻³, where M = 2n − 5 = 1 + 2μ(n,k). Section 6 describes all positive semidefinite optimizers. The cases n = 3, 4, 5 overlap earlier small-rank results. This leaves the general conjecture open.

## Verification

Run `python -I verify.py` in this directory with Python 3.10 or later. The [checker](verify.py) reads [five rows of integer coefficients](functions.json). It verifies their inequalities on the real line, all 734 parameter boxes and the constant in the local estimate. Compare with [expected output](check_output.txt). The argument covering all dimensions and connecting these calculations to the witness needs mathematical review.

For review, keep the parent [positive reduction](../proof.md) and [antiunitary grading](../quarter/proof.md) at the same revision. The coefficient table and its verifier are self-contained in this folder.

## Research note

The support of the difference between a positive matrix and its antiunitary image has dimension at most twice the rank. The bivector spectrum consists of signed sums. These facts convert the new step into a question about how much of a signed sum's second moment can lie on one quarter of the sign cube. Three equal coordinates attain the bound. A fourth-moment estimate handles their neighborhood. For the remaining parameters, numerical linear programming with SciPy and NumPy supplied candidate trigonometric bounds. The final verification uses only the Python standard library and rational inequalities. Section 7 compares the resulting lemma to [Fang and Huang](https://arxiv.org/html/2610.40486v1).

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6940) · [Quarter-dimension proof](../quarter/proof.md) · [Goel et al.](https://arxiv.org/html/2608.02439v1)

# PC-6940 · Seven qubits per register, Schmidt number 125

Eric·zhou (hustibpe) · Partial solution for expert review

The [proof](proof.md) gives **M(7,125) = 1 + 2μ(7,125) = 15 − y**, where 0.216671864242 < y < 0.216671864243. Section 2 defines the exact root. Deleting a three-vertex path is optimal. This improves the [earlier upper bound](../three-quarters/seven-eighths.md) of about 14.86214. The general conjecture remains open.

The [general transfer supplement](transfer/README.md) extends the overlap comparison to all n ≥ 6 and positive matrices of any rank. It also derives the quadratic exterior identity directly and explains the additional frequency at n = 9.

## Reproduction

Run `python -I verify.py` in this directory with Python 3.10 or later, keeping the [parent routines](../verify.py) from the same revision. The [checker](verify.py) uses only the standard library. The [recorded output](check_output.txt) covers the rational root interval, comparisons, integer identities and positivity in six exterior blocks and all graph deletion classes. The argument reducing the exterior space to these blocks is in Section 4. The checker does not certify the analytic reductions.

## Research note

The [six-qubit two-plane inequality](../six-61/proof.md) is used in Section 3, including its extension to triples after projection. Two ways of splitting the seven-qubit representation lead to complementary counts of Clifford products. Their sum controls the alternating overlap terms. The exterior calculation supplies a separate positive semidefinite inequality, and the final comparison selects a weight in the three-dimensional kernel. To reproduce the predecessor's finite checks as well, run `python -I verify.py` inside [six-61](../six-61/README.md).

[Physics Commons PC-6940](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6940) · [Goel et al., Eq. (7)](https://arxiv.org/html/2608.02439v1) · [#17793](https://github.com/OpenRSI-Foundation/physics-commons/issues/17793) · [#16408](https://github.com/OpenRSI-Foundation/physics-commons/issues/16408)

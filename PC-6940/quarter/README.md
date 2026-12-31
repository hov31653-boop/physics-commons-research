# PC-6940 · Sharp cutoff at one quarter of the dimension

Eric·zhou (hustibpe) · Partial result for expert review

The [proof](proof.md) gives **M(n,k) ≤ 2n − 5 + 8k/2ⁿ** and classifies equality. It establishes the conjectured value **M(n,2ⁿ⁻²) = 2n − 3** for every n ≥ 2. It also recovers the known half-dimension result of [Goel et al.](https://arxiv.org/html/2608.02439v1). The general conjecture is open here.

Run `python verify.py` in this directory with Python 3.10 or later. The [integer checks](verify.py) and [expected output](check_output.txt) illustrate the identities. The proof does not depend on extrapolating the tests.

At n = 2, 3, 4 the quarter cutoff overlaps the known k = 1, 2, 4 results. At small k, also take the minimum with [k + 1](../proof.md) and the source paper's 2k − 1. The comparison in the proof concerns the source paper's fidelity bound alone.

## Research note

The real structure used in the [three-qubit argument](../three-qubits/proof.md) suggested examining conjugation of every even Clifford degree. Positivity bounds the total squared norm in degrees congruent to two modulo four. Collecting the remaining nonnegative terms gives an exact formula for the deficit. At equality the difference of two orthogonal projections is a bivector, so the possible ranks follow from its signed sums.

[Physics Commons PC-6940](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6940) · [Earlier reduction](../proof.md)

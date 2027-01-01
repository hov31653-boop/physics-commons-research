# PC-6940 · Three eighths of the dimension

Eric·zhou (hustibpe) · Partial result for mathematical review

For every n ≥ 3 the [proof](proof.md) gives **M(n,3·2ⁿ⁻³) = 2n − 5 + 2√2**, equal to one plus twice the optimum induced cube adjacency radius. At n = 3 this repeats the [known k = 3 case](../proof.md). The general conjecture remains open here.

## Reproduction

Run `python -I verify.py` in this directory with Python 3.10 or later. The [checker](verify.py) uses standard-library integer and rational arithmetic with the [coefficient table](functions.json). See [recorded output](check_output.txt). It certifies the global inequalities, covers the parameter boxes and checks the local fourth-moment constant. Sections 1–5 explain why these checks suffice for all register sizes. The mathematical reductions need expert review.

At n = 3 the [fixed-spectrum result](../three-qubits/proof.md) in [#15808](https://github.com/OpenRSI-Foundation/physics-commons/issues/15808) also covers k = 3. The new cutoff values start at n = 4.

## Research note

The [one-eighth proof](../eighth/proof.md) bounds a second moment. Here the trace of the coefficient matrix and the odd part of its antiunitary decomposition must be controlled together. A dual estimate with ordered multipliers turns this into a shifted signed-sum problem. For the local estimate the three leading sign patterns give a three-row matrix with an explicit largest singular value. Numerical linear programming in SciPy with NumPy supplied candidate trigonometric majorants elsewhere. The verifier uses the integer coefficients directly and does not require the numerical solver.

[Physics Commons PC-6940](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6940) · [Goel et al., Eq. (7)](https://arxiv.org/html/2608.02439v1) · [Quarter bound](../quarter/proof.md) · [One-eighth method](https://github.com/OpenRSI-Foundation/physics-commons/issues/16402)

# PC-6940 work log · 2026-12-29 UTC

AI-assisted research with OpenAI Codex (GPT-6). This is a work summary. No session transcript is included.

## Problem and exploratory tests

Checked the [problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6940), the [source paper](https://arxiv.org/html/2608.02439v1) and the cutoff submissions [#7321](https://github.com/OpenRSI-Foundation/physics-commons/issues/7321) and [#10987](https://github.com/OpenRSI-Foundation/physics-commons/issues/10987).

- 13:58–14:01. Local perturbation tests around diagonal candidates through n = 7 gave no positive direction in the tests run. A randomized alternating search at n = 4, k = 11 produced a spurious signal. Direct evaluation gave about 5.358. The surrogate and the actual witness were different. The corrected search at n = 4 through 6 produced no counterexample.
- After 14:21. Tried a relaxation for a two-dimensional kernel. The bound was loose at n = 6. Switched to three orthonormal vectors. Numerical optimization suggested 11 as the maximum projection value for n = 3 through 5. A projection bound alone did not handle unequal eigenvalues.
- Around 14:50–14:52. A numerical exterior-cube calculation at n = 2, 3, 4 showed eigenvalues among −5 and 9. Combined the lower spectral bound with the Gaussian estimate. The compression argument made the finite range sufficient. A ray-angle estimate retained the loss from unequal one-vector means. Completing a square reduced the final scalar test to two rational sign checks.

Exploratory commands included `python local694.py`, `python random694.py`, `python look694.py`, `python r694.py`, `python lpp694.py`, `python tri694.py` and `python wedge694.py` in the scratch directory (NumPy/SciPy). These searches carry no proof weight and are omitted from the submission.

## Verification

Replaced numerical diagonalization with two exact integer constructions. Ran `python -I -X utf8 verify.py` with Python 3.12.14. All 620 columns agreed, with zero residual in the matrix polynomial. The rational inequalities passed, including the endpoint 21/25. The lower witnesses passed over the quadratic number field. See [output](check_output.txt).

The identity is needed only through four qubits. No extrapolation of its spectrum to larger registers is used. The general-k upper bound does not settle the graph conjecture. The proof and its scope are in [proof.md](proof.md).

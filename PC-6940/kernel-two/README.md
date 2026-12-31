# PC-6940 · Deleting two adjacent cube vertices

Eric·zhou (hustibpe) · Partial result for expert review

For Schmidt number at most **k = 2ⁿ − 2**, the proposed proof gives the exact optimum of the anticommuting Pauli witness for **every n ≥ 2**. Deleting an edge's two endpoints attains the optimum. The value is 2n + 1 − 2α, with α the root of the secular equation in [Section 1](proof.md). The unrestricted conjecture remains open here.

The kernel now has two orthogonal vectors. Their alternating tensor creates a second frequency class with the opposite sign in the integral. The main estimate compares its variance with those of three symmetric vectors, using a rank-two bound on a Clifford operator's second moment. At small sizes a finite set of rational inequalities suffices.

## Verification

[Xiao Huang's community review of #15793](https://github.com/OpenRSI-Foundation/physics-commons/issues/16428) confirms the 47–65 argument and reports reproducing all seven checks at that revision. The later 13–46 certificates are separate.

[Main proof](proof.md) · [Extension for n = 6, 7, 8](finite-extension.md) · [Ranges 9–11 and 320–4999](range-extension.md) · [Ranges 12 and 180–319](middle.md) · [Range 13–46](joint.md) · [Range 47–65](intervals.md) · [Range 66–179](tilt.md) · [Exact checks](verify.py) · [Optional numerical tests](spot_check.py) · [Output](check_output.txt) · [Log](log.md)

Run in this directory with Python 3.10 or later.

```sh
python verify.py
python spot_check.py
python small_dual.py
python middle.py
python bridge.py
python tilt.py
python intervals.py
python joint.py
```

The first command checks the original finite inequalities and large-size margins. The second requires NumPy and tests conventions at n = 2, 3, 4. The [rational dual checker](small_dual.py) reads [multipliers.json](multipliers.json) for n = 9 through 12. The [moment checker](middle.py) covers n = 180 through 319. The [integer checker](bridge.py) covers n = 320 through 4999. The [shifted transfer checker](tilt.py) reads [tilt.jsonl](tilt.jsonl) for n = 66 through 179. The [interval checker](intervals.py) reads [intervals.jsonl](intervals.jsonl) for n = 47 through 65. The [joint checker](joint.py) reads [joint.jsonl](joint.jsonl) and checks 340 certificates covering n = 13 through 46. All six certificate scripts use only the standard library. The analytic lemmas require mathematical review. There is no official checker.

## Sources and related work

- [Physics Commons PC-6940](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6940) and [Goel et al., Eq. (7)](https://arxiv.org/html/2608.02439v1) give the conjecture and diagonal construction. The two-qubit case here is already known.
- [Jiang Han #7321](https://github.com/OpenRSI-Foundation/physics-commons/issues/7321) and [Qingyun Qian #10987](https://github.com/OpenRSI-Foundation/physics-commons/issues/10987) concern k = 2ⁿ − 1. We adapt their singular-kernel and integral arguments, particularly [Qian's pinned proof](https://github.com/QingyunQian/OpenProblemHunter/blob/361a041dd2e70fd24428c1e2762c54ab468be13d/problems/quantum-information/PC-006940-pauli-threshold/proof.md).
- [Our earlier submission #13869](https://github.com/OpenRSI-Foundation/physics-commons/issues/13869) concerned k = 3, 4 and stabilization at fixed k. The new infinite family has growing k. No global priority claim.

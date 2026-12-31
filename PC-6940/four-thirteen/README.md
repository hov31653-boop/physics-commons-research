# PC-6940 · Four qubits per register, Schmidt number 13

Eric·zhou (hustibpe) · Partial solution for expert review

The [proof](proof.md) gives **M(4,13) = 1 + 2μ(4,13) = 9 − y**, where 1.003414160877 < y < 1.003414160878 and Section 3 specifies the exact equation. This proves the upper bound for the graph entry 7.9966 in [Goel et al., Table 2](https://arxiv.org/html/2608.02439v1). An optimal deletion consists of three vertices forming a path. This result concerns n = 4 only.

## Verification

From this directory run `python -I verify.py` with Python 3.10 or later. Keep [the parent checker](../verify.py) in its original location. The [local checker](verify.py) calls its exterior-power test and checks the new scalar estimates, secular equation and all 560 induced graphs by integer or rational arithmetic. See [recorded output](check_output.txt). The argument for arbitrary complex inputs requires mathematical review.

## Research note

In the [two-dimensional kernel method](../kernel-two/proof.md) the two deleted vertices are interchangeable. Here the central vertex has a different weight in the dual test. Keeping all five Clifford components of the shifted inverse produces an exact quadratic form. The single replacements in the [rank-three exterior-power estimate](../proof.md) and the cancellation in Section 5 control a compressed generator. Its smallest eigenvector gives a direction to downweight even for a noncoordinate kernel.

[Physics Commons PC-6940](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6940) · [Earlier antiunitary grading](../quarter/proof.md)

# Research and verification log

AI-assisted derivation and Python checks by OpenAI Codex (GPT-6) for Eric·zhou, hustibpe. This is a summary of the work. No session transcript is included.

## Scope and provenance

I checked the Physics Commons problem statement, the contribution index and the issue search. See [#2883](https://github.com/OpenRSI-Foundation/physics-commons/issues/2883), [#3039](https://github.com/OpenRSI-Foundation/physics-commons/issues/3039) and [#3484](https://github.com/OpenRSI-Foundation/physics-commons/issues/3484). I used the row numbering, sector operators, pair-rank and intersection bounds, and the determinant idea from the [pinned argument of Huai-Ming Yu and Qingyun Qian](https://github.com/hmyuuu/OP/blob/2a072f1203dc9bd6e4e31c2204f5c69ab9b55284/problems/PC-090298-nine-qubit-d3-three-check-bound/proof.md). That proof also supplied the graph-word convention for the [Yu–Chen–Lai–Oh construction](https://arxiv.org/abs/0704.2122). Those inputs and the attaining example are prior work.

## Development

The scalar relaxation in Section 9 of #3484 has a feasible point. I kept the row spaces of the sector projections instead. Checking products with the sector selector gave pair localization for all four crossing errors. The transverse selector in the primed diagonal error then separated the opposite signs of L.

The first dimension count could not justify assuming maximal pair rank at a rank-five sector. The final proof first rules out a missing sign for ranks at least three, then excludes three-dimensional intersections when no rank is two. Only at this point do the triples have dimension at least eleven, which forces the needed quotient dimensions. I used codimension and trace on the untouched qubit to avoid assuming purity.

## Reproduction and limitations

Run python -I check.py and python -I audit.py from this directory with Python 3.10 or later. The first script checks Pauli labels by binary arithmetic and tests the graph example. An early test confused the smallest integer in a coset with its smallest weight. The final test minimizes weight over the full check group. The second script independently acts on real vectors of the occupied qubits, omitting global phases. Its 768 checks cover 256 lines in each of three directions.

Both scripts check finite data. The mathematical proof and its dependence on the previous reduction need review. I found no matching row-0 exclusion in the sources checked. I make no priority claim or assertion about existence at rank thirteen without three scalar checks.

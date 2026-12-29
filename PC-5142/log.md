# PC-5142 research record

Eric·zhou · hustibpe. OpenAI Codex (GPT-6) searched the sources, derived the reduction, wrote and tested the code, and drafted the argument. This is a research summary, not a session export. Times are UTC, 28 December 2026.

- Around 05:23–05:25, checked the problem, accepted contributions, and GitHub issues #3423, #6976, #7646. Read the scope discussion in Yu's pinned materials and checked the displayed family on page 9 of arXiv:1204.5164 against the PDF. Consulted Yang et al., arXiv:2611.21188v2, on product triples and rank certificates. Searched for prior exclusions of Zauner triples in this dimension.
- Around 05:25–05:27, first eliminated the standard-basis diagonal equations in the original coordinates and tried a weight-zero bidegree (3,3) test over the field of 41 elements. For residues 2 and -1 it reached rank 4871 of 4871. The required phase square roots made uniform treatment awkward.
- Around 05:27–05:29, changed to the coordinates before the two-row mixers and rotated the formal conjugate by the alternating matrix. This removed the square roots. Exchange made the odd part sufficient. Its 4730 columns all pivoted at four residues modulo 41. Counting the Laurent widths by row type gave a bound for the number of exceptional parameters.
- Around 05:29–05:31, chose 19 to obtain a small norm-one residue group and a nonsplit quadratic field. The substitution with c of norm -1 made conjugation exchange the output rows up to scalar. A first implementation made the cross coefficient imaginary after scaling by 1/c. Dividing by i as well gives the prime-field matrix. Preliminary runs reached full rank for all four representatives.
- Around 05:31–05:35, replayed the main computation with binary64 arrays, explicit inverse checks and a singular control. Checked the original complex block-circulant matrices independently at 55 phases including the fourth roots and (3+4i)/5. The largest entrywise orthonormality or flatness error was below 8e-16. This diagnostic is not used in the proof. The optional comparison implements the direct undescended equations modulo 41, sharing only the elimination and assertion routines with the main verification.

The conclusion concerns the family specified in the note. Neither the nonexistence of arbitrary quartets nor the absence of all exceptional phases has been established here.

## Revision on 29 December 2026

The [reviewer of #11325](https://github.com/OpenRSI-Foundation/physics-commons/issues/11325#issuecomment-8162284094) identified an error in my degree argument. I had counted the range of one linear form for V even though a bilinear product is required. The original V rows reach both exponents −8 and 8. The original count of 43,560 is withdrawn. Counting unscaled widths correctly gives 65,120.

Following the reviewer's suggestion, I scaled the second formal component of each string by the same power a^(-4). The scaling commutes with exchange, so each multiplier contributes a common shift to its row. After clearing that shift the C and V rows each have width at most eight, and the norm and U rows have width zero. This gives 32,560 potential parameter values at most.

Reran check.py and crosscheck.py with Python 3.12.14 and NumPy 2.3.5. The main program now enumerates the widths for all 8,085 rows. The second interpolates the generators at all 40 nonzero residues modulo 41 before and after scaling. Both checks agree with the revised support calculation. All four ranks in each field remain 4,730. The rank tests use the original matrix constructions and share the same elimination routine. The rescaling in Section 5 is invertible at every nonzero specialization and trivial at a = 1.

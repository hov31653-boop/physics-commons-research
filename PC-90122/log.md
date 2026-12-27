Read #1665, the accepted #3605 and its proof, the Cohn–Li abstract and the pinned reference checker. Reproduced the earlier cosine in floating point. A search with affine permutations of two four-element digits returned to the earlier value. Tested a 16-element field action with and without Frobenius. Removing the Frobenius constraint gave a smaller maximum.

To separate the final construction from warm starts, initialized from undeformed signed pairs, odd hyperplanes and the all-ones point. Used independent Gaussian perturbations of standard deviation 0.018 in the 289 shared variables for random seeds 0 through 9. Selected seed 4 after comparing rounded candidates. Multiplied by 10^12 and rounded to nearest integer. Replayed the selected run from scratch and compared all 320 seed entries. The optional search uses Python, NumPy and SciPy.

Checked orbit expansion, exact maximum, multiplicities and bounds with standard-library integers. Ran the proposer’s pinned check_kissing.py independently over the expanded file. Both checks show a smaller maximum and more violations than #3605. This is a near miss. No claim about optimality or an increased kissing number.

AI assistance by OpenAI Codex (GPT-6) for literature lookup, derivation, code, checking and drafting.

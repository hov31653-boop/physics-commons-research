Studied the PC-90124 listing, #1624, #3485 and its pinned proof and candidate. The 841-point paper is background only. Verified the input against the SHA-256 listed in the earlier materials. Began with equal weights on the near-maximal contacts. The residual cost was too high. Penalizing concentration on the k heaviest vertices allowed larger guaranteed displacements after arbitrary deletions.

Used NumPy and SciPy L-BFGS-B to search for nonnegative edge weights and a cutoff q. The loss was the sum of residual norms plus alpha times the top-k degree surrogate, divided by total weight. Smoothed absolute values and norms with sqrt(x^2 + eps^2) at eps = 0.08, 0.004, 0.0002. Kept columns for (k, alpha) = (2, 0.94), (4, 0.98), (10, 1.025), (25, 1.1), (50, 1.19), (100, 1.39), (200, 2.05). Rounded and rescaled to maximum 10^7. The weights found for one exception did not beat the previous bound and were omitted.

Enumerated maximal cliques with pivoting and used a fractional cover LP with unit costs, then rounded weights upward in millionths. Ran the integer and rational checker. Independently recomputed the rank thresholds using dense floating-point matrix products and quadratic roots. Both methods gave the same displayed ranks and total. No search optimality is needed.

OpenAI Codex (GPT-6) assisted with research, derivation, optimization, verification and drafting.

# Research log · PC-6940 · 2026-12-29 UTC

AI-assisted work using OpenAI Codex (GPT-6). This is a research summary. No session transcript is attached.

- Rechecked the source, prior submissions and the earlier projection work. The single-kernel proof in #10987 suggested an averaged trace obstruction for a two-dimensional kernel.
- Around 15:01–15:03, reran the exploratory SciPy relaxation with `python work/lpp694.py`. First moments alone allowed a positive excess of about 0.131767 at n = 6, with relaxed support −11, 1, 13. This was a relaxation, with no physical counterexample. The two swap sectors needed a joint constraint.
- Around 15:03–15:07, compared the alternating vector with the three Pauli translates. The displaced vectors have low Schmidt rank. Bounding their squared norm by the defect gave a relative error. To handle their second moment, compressed the bivectors and localized three approximately commuting observables with Gaussian measurements. Bounding a hyperbolic cosine on products and reweighting the spectral distribution controlled the third moment.
- Around 15:08–15:12, kept separate signed slopes for the two sectors. Direct integration of the polynomial coefficients sufficed for n = 3, 4, 5. Conservative Taylor and localization bounds gave a sufficient cutoff n = 5000. Drafted the proof and replaced floating point margins with exact rational tests. The exploratory LP is omitted because the proof does not use its output.
- Ran `python -I -X utf8 verify.py` and `python -I -X utf8 spot_check.py` in this directory with Python 3.12.14. All nine nontrivial small-size inequalities passed. The relative error envelope was 0.0963380837 and the variance coefficient was below 1.977, against 1.996 available. The NumPy tests independently constructed the Pauli matrices and checked means, transfer, the enumerator and swap in dimensions 4, 8 and 16. See [check_output.txt](check_output.txt).

The proof has no computational dependence on a 5000-qubit simulation. Its estimates are uniform above the stated cutoff. The intermediate range requires more work.

## Finite extension

After submitting the initial result, I used the two possible output frequencies of each Pauli translate separately. This made the obstruction at n = 6 a degree-one spectral overlap problem. Extending to n = 8 required an operator norm bound for complex combinations of Clifford triples. A real Gram matrix averaged over index permutations supplied the bound. The extended `python verify.py` checked the signed slopes, costs and all 680 rows of the intersection graph. At n = 8 the cost was 1317/640 against 54/25 available. The new remaining interval is 9 through 4999.

## Second extension

Using SciPy linear programming on three spectral distributions produced candidate multipliers for 9, 10 and 11. A trial constraint on a mixed first moment was relaxed from 3 to the justified 4 before selecting the multipliers. At 12 the relaxation did not give a certificate. I rounded the multipliers to millionths and charged all positive residuals to the mass bounds. Running `python small_dual.py` gave certified cost ratios below 0.7085, 0.8468 and 0.9206.

For larger registers a global quadratic approximation left large errors at extreme frequencies. I split off the tails of the reweighted distributions, used a polynomial through degree eight on the remaining transfer costs and sharpened the Gaussian localization estimate. A backward difference recurrence replaced explicit high-degree polynomial integration. Running `python bridge.py` checked 710059 positive costs in 4680 sizes and independently compared 18 values with direct coefficient integration at zero exponent parameter. The open interval in this approach is now 12 through 319. No session data is included.

## Third extension

The unconstrained numerical dual at 12 exceeded the budget. I added the traceless transition inequality, bounds on the mean and swap of the errors, and four parameter boxes. The largest certified cost ratio for 12 is below 0.9939. For 180 through 319 I localized with three different Gaussian widths and dephased the conditional qubit state. A signed moment bound with a hyperbolic cosine term replaced the eighth-degree polynomial. Running `python small_dual.py` and `python middle.py` verified the new ranges, with the tightest middle comparison at 180. The interval 13 through 179 remains outside the proof.

## Fourth extension

I shifted the errors along the scalar part of the compression and used separate symmetric and alternating output weights. SciPy supplied candidate coefficients for two cases at each size. A coarse three-term estimate of the decay exponent failed at n = 80. Retaining 18 terms in its positive series gave a sufficient rational lower bound. Running `python tilt.py` checked all 200 profiles for n = 80 through 179, including both the unrounded rational exponent bound and a faster run with downward rounding of that bound. The tightest certified ratio was below 0.99605 at n = 93. The remaining interval for this method is 13 through 79.

For 73 through 79 the cutoff was too expensive. A smooth allowance using the same exponential moment at log(67/50) worked for seven more sizes. After fixing a variable reuse in the verifier, the final replay checked 214 profiles. The worst ratio was below 0.99790 at n = 74. The interval 13 through 72 remains open here.

For 66 through 72 I used the Hermitian part of the weighted reflection on each frequency pair. Adjusting the Gaussian widths also sharpened the bound at 66, 67 and 68. The combined run verified 228 profiles and the worst ratio was below 0.99971 at n = 69. The search at 65 did not yield a certificate. The outstanding range is 13 through 65.

## Fifth extension

The review of [#15265](https://github.com/OpenRSI-Foundation/physics-commons/issues/15265) prompted explicit first and second moment justifications in [tilt.md](tilt.md). For smaller sizes, rescaling the symmetric term by a function of the scalar compression reduced the cost of shifting the errors. The refined bound on diagonal triple transitions lowered the cubic cap. Joint Gaussian localization of three observables improved the second moment for the three smallest new sizes. Numerical optimization supplied integer parameters, then the independent rational [interval checker](intervals.py) checked every frequency and the partition of the full unit interval at each size. All 200 comparisons passed for 47 through 65. The largest ratio was below 0.99972 at n = 51. No certificate was obtained at 46. The remaining interval for this kernel is 13 through 46.

## Sixth extension

The earlier interval method lost too much on the high frequencies at 46. I kept the frequency measures of the reweighted inputs and of the shifted errors as separate variables with shared transfer constraints. Normalizing by the defect plus the two weighted masses gave a bounded system even for small defects. The original tensor-square probabilities supplied extra constraints at large scalar compression. Clarabel supplied candidate multipliers, which were converted into nonnegative integers and two Cauchy tests per alternating frequency.

An independent direct evaluation on test vectors exposed a missing positive mass coefficient in the first implementation of the transposed expression for the padded measures. I restored it, repeated the direct comparison in rational arithmetic on all 340 records, and obtained exact agreement. The full coefficientwise check in [joint.py](joint.py) passed for every size from 13 through 46, with the largest corrected normalized upper bound below −0.001493 at 18. Together the arguments cover every n ≥ 2 at k = 2ⁿ − 2. The unrestricted problem remains open here.

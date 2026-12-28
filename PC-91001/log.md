Read #8971 and the pinned proof and theta.json. Discarded a logarithm separation idea already covered there. Shifting every positive derivative multiplies coefficient n by n^s. Chose primes exceeding 26 with nested periods.

## Revision following [review of #10808](https://github.com/OpenRSI-Foundation/physics-commons/issues/10808#issuecomment-8142780478)

The first program iterated over an obsolete column after replacing the vector during elimination. This could overstate rank. The corrected program reads each entry by index from the current vector and computes the full rank even if a column is dependent.

Rechecked the 27 input entries against the pinned theta.json and the family list against section 9. Reran all 2,016 cases. Exactly three need the second prime. For (d,r,h) = (1,2,8) the residues 7 and 11 give ranks 26 and 27 over the two fields respectively. For (1,12,1) residue 88 gives 25 and 26. All pass. The previous fallback count and family attribution are withdrawn. The mathematical conclusion is unchanged.

The separate row algorithm in audit.py checks all 4,032 ranks, including the second prime even when the first suffices. It uses the same literature inputs. Neither calculation rederives the separation theorem.

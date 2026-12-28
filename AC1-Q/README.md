# AC1-Q · Coarsening and reoptimising a Sidon autoconvolution witness

Jonas J. Gebendorfer · 28 December 2026 · Unrefereed computational note

**C₁ₐ < 1.502640182967427845.** This is a new integer vector on one quarter of the grid of [Milton Roberto Escobar Brunaud’s R4](https://github.com/MiltonREB/sidon-autoconvolution-certificate/tree/921327dadfdd97d158dfc6690b5ee681f20655c8/evidence/R4-2026-12-27). Its quotient is about 1.45305652626 × 10⁻¹² below that of R4. All checks reported here were run internally. Independent verification is welcome.

## Exact data

Q.u64le.gz expands to 989586 unsigned little-endian 64-bit integers with no header. SHA-256 of the decompressed bytes is
`33585329b196289dfd6da1afed07820d4dd4dca5d4ca40971e06d397cd8e4568`.

| Quantity | Exact value |
|---|---:|
| Cell count n | 989586 |
| Sum S | 8913398255119329127530 |
| Maximum P | 60319548630833745700227116329018795377 |
| Unique maximising index, zero-based | 359652 |
| Second index | 359370 |
| Gap | 5119255366882211594 |

Place these heights on consecutive equal cells of width w = 1/(2n) on [−1/4,1/4], extending by zero elsewhere. The integral is wS. Every pair of cell indicators convolves to a tent of height w centred at −1/2+(i+j+1)w. Thus the knot values equal w times the ordinary linear self-convolution coefficients, with zero at the outer boundaries and affine interpolation. Its maximum is wP. Therefore

    C₁ₐ ≤ 2nP/S² = 3316187825077346837361386174420466313441329 / 2206907457065675030533538565582696416775025
                  = 1.50264018296742784419531660222340787789…
                  < 1.502640182967427845.

## Reproduce the bound

Run in this directory on Linux with GNU utilities, Bash, Python 3, a C++17 compiler and GMP development headers.

    sha256sum -c SHA256SUMS
    bash replay.sh

The two programs reconstruct all 1,979,171 coefficients separately. The first squares a single integer in radix 2¹⁵² > S². The other computes transforms of length 2²¹ ≥ 2n−1 modulo five distinct primes, checks their primality and root orders, and reconstructs by the Chinese remainder theorem. The product exceeds S², an upper bound for every coefficient by nonnegativity. The complete lists agree byte for byte. The two largest entries are also summed directly. The final rational check compares to R4 at n = 3958344, S = 35653593020477316510120 and P = 241278194523568299372081390244508309586. See replay.log for expected output. The new upper bound uses only Q.u64le.gz.

## How Q was found

Average consecutive groups of four R4 heights, rounding down then adding one to the entries with largest remainders (earliest first at ties) until the sum is exactly one quarter of the initial sum. This preserves the integral. The intermediate quotient is 1.50264018296921671568969…, slightly worse than R4. After computing the exact convolution gaps, two passes of preconditioned nonlinear conjugate gradients on positive excesses targeted decreases of 1.35 and 1.88 in units of 10⁻¹² relative to that coarsened vector. Each pass included a local linear programme and integer balancing. The output of pass W is Q.

For approximate rediscovery, run `bash rediscover.sh /absolute/path/to/R4.raw` in a fresh copy of search/ with FFTW3 including threads, OpenMP, NumPy and SciPy. File names V and W are local to this search. Numerical results can vary with platform and scheduling. Use the fixed witness above for verification.

## Attribution and scope

R4 derives from Gebendorfer F through Escobar Brunaud’s F′, F20 and R series. This work coarsens R4 and changes its integer heights by a new constrained numerical optimisation. The numerical data and derived reports retain [CC BY-NC-SA 4.0](https://creativecommons.org/licenses/by-nc-sa/4.0/). The original R4 attribution, historical notices and code licence are preserved in ATTRIBUTION.md, PRIOR_CREDITS.md, SUN_NOTICE.md and LICENSE-MIT.txt. The code here adapts the [N-R verification and search tools](https://github.com/RhudeJJJJ/optimizationproblems/tree/f36ad9e7b2bc5781af3ccc7efc17ed6a7de8b752/AC1-NR). No endorsement is implied. OpenAI ChatGPT and Codex assisted with the method, optimisation, verification, writing and preparation for submission.

# AC1-N-R · A further step from M for the first autocorrelation constant

Jonas J. Gebendorfer · 27 December 2026 · Unrefereed computational note

The integer vector **N-R** certifies **C₁ₐ < 1.502640211943341605**. This separate optimisation from M supersedes [N](https://github.com/RhudeJJJJ/optimizationproblems/tree/05d8d693811ddf2c13b32b71020741ba205598ff/AC1-N) as the strongest witness in [PR 1577](https://github.com/teorth/optimizationproblems/pull/1577). Both vectors are available at their own revisions. All checks reported here were run internally.

## Exact certificate

NR.u64le.gz expands to 989586 consecutive unsigned little-endian 64-bit heights. SHA-256 of the decompressed bytes is
`3d7f82c4e55cd8cc4dceed884c7d12fc5381550d16fcdb9c326744006d0b7f6d`.

| Quantity | Value |
|---|---:|
| Cell count n | 989586 |
| Sum S | 8913398255101964381833 |
| Peak P | 60319549793760773522250157378003484154 |
| Unique maximum index, zero-based | 349935 |
| Second index | 350154 |
| Gap | 3896628921060796589 |

Put the heights on consecutive equal cells of width w = 1/(2n) on [−1/4,1/4], extending by zero elsewhere. The integral is wS. Each pair of cell indicators convolves to a triangle of height w centred at −1/2+(i+j+1)w. At knot k the value is w times the sum of products with i+j=k. Between knots the convolution is affine, with zero values at the two outer boundaries. Hence its maximum is wP. This gives

    C₁ₐ ≤ Q = 2nP/S²
            = 119382764004417097653578888478137911740040488 / 79448668454054743311215228537992585820439889
            = 1.5026402119433416042989527377…
            < 1.502640211943341605
            < 1.502640211943360899.

The gain over the exact quotient of M is approximately 2.96444546 × 10⁻¹¹. The earlier N witness has the same n and S and peak 60319549793761548030647926377710155402 at index 349816. Subtracting the exact quotients gives a further gain of approximately 1.92940343 × 10⁻¹⁴. The original N archive was recovered and checked separately after the N-R search. To repeat that comparison, unpack N as described at the link above and run `bash replay.sh /path/to/AC1_N_release/N.u64le.gz` here. Compare with N.gmp and N.ntt.

## Reproduction

From this directory, the simplest check needs only verify.py and NR.u64le.gz with 64-bit CPython 3.11+ and its standard C decimal extension.

    python3 -I verify.py

The script traps inexact operations and rounding during the square. A radix of 10⁴² exceeds the product of the largest height and S, hence no carry mixes coefficients. It checks the mass, total, peak, runner-up, exact rational comparison and upward rounding. The following checks also need Linux with GNU utilities, Bash, GNU C++17 and GMP development headers.

    sha256sum -c SHA256SUMS
    bash replay.sh NR.u64le.gz
    python3 -B control.py

The two C++ programs compute all 1,979,171 coefficients separately. The first squares one integer in radix 2¹⁵² > S². The other squares by number-theoretic transforms of length 2²¹ ≥ 2n−1 modulo five distinct primes. It checks primality and root orders, then reconstructs each coefficient by the Chinese remainder theorem. The product exceeds S², which bounds each coefficient by nonnegativity. The two complete decimal lists must agree byte for byte. See independent.log and control.log for the outputs and negative tests.

## Additional comparison with M

Run `python3 -I verify.py ../AC1-M/M.u64le.gz` with the [pinned M vector](https://github.com/RhudeJJJJ/optimizationproblems/tree/e45f92b2d51eb681a72dc09c3c927554b8ff3470/AC1-M). Expected output is in decimal.log. The comparison uses the [segment criterion](https://github.com/RhudeJJJJ/optimizationproblems/blob/e45f92b2d51eb681a72dc09c3c927554b8ff3470/AC1-M/Descent.md) for a single starting point.

For x = M, y = N-R and j = 349935 let F denote the maximum of the linear self-convolution. Write Bₖ(u,v) for coefficient k of the linear convolution. The mixed product gives

    C = Bⱼ(x,x) − F(y)            = 1157602632222733869084761892
    E = maxₖ |Bₖ(x−y,x−y)|        = 136516465776419138889066
    C − E                         = 1157466115756957449945872826 > 0.

For z(t) = (1−t)x + ty write fₖ(t) = Bₖ(z(t),z(t)) and rₖ = Bₖ(x−y,x−y). At any maximising row k and t < 1,

    fₖ(t) ≥ fⱼ(t) = F(y) + (1−t)C − t(1−t)rⱼ,
    fₖ′(t) = (fₖ(1)−fₖ(t))/(1−t) − (1−t)rₖ ≤ −C + E.

The maximum of finitely many quadratics is continuous and piecewise quadratic. Integrating on each piece shows strict descent along the full segment. The upper bound itself only needs y.

## Search and sources

We recomputed the gaps at M, started with the displacement 0.02(M−L) and jointly optimised the near-maximum coefficients, targeting a reduction of 30 × 10⁻¹². The search refreshed quadratic terms every 50 steps and stopped at step 325 of 425. A local linear program and mass-preserving integer rounding changed 616579 heights, preserving the support. Exactly 388039 old coefficients exceed the new peak.

For approximate rediscovery in a fresh copy run `cd search && bash rediscover.sh /absolute/path/to/AC1-M` using FFTW3 with threads, OpenMP, NumPy and SciPy. Floating-point runs may vary. The archived integer heights define N-R. See search.log, refine.log and [credits and licences](CREDIT.md).

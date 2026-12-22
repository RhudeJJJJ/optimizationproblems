# A coarsened and reoptimised witness for the first autocorrelation constant

Jonas J. Gebendorfer · 22 December 2026

**Result.** The integer step function K gives **C₁ₐ < 1.502640212416471052**.
The statement concerns an upper bound. Optimality and third-party verification of K are open.

## Fixed integer certificate

All indices start at zero. The file `K.u64le.gz` decompresses to 989,586 consecutive unsigned 64-bit little-endian heights. The SHA-256 digest of these bytes is `fd63a9dc672862ab1af3ae5b967f6c6a4c282a6480e9e088e93e6dc423366675`.

| Quantity | Exact value |
|---|---:|
| Number of cells N | 989586 |
| Sum S | 8913398255101964381402 |
| Maximum M of the ordinary self-convolution | 60319549812753314114969903769524486263 |
| Unique maximising index | 350008 |
| Difference to the second largest coefficient | 1216665301365394621139 |

The reduced rational value is

```
29845691010501650550888303595834329131528559/19862167113513685825882969810523673130871401
```

For the problem on [Tao's page 1a](https://teorth.github.io/optimizationproblems/constants/1a.html), put height aᵢ on cell i of width w = 1/(2N) in [−1/4, 1/4], extending by zero elsewhere. Its integral is wS. Convolving two cell indicators gives a triangle of height w centred at −1/2 + (i+j+1)w. At knot −1/2 + (k+1)w the convolution therefore equals w times the sum of aᵢaⱼ over i+j=k. Between knots it is linear, and it vanishes at the two endpoints. Thus the supremum divided by the squared integral is exactly 2NM/S². The program checks the strict upper endpoint with rational arithmetic.

## Reproduce

Run from this directory on 64-bit CPython 3.11 or later with the standard C decimal extension.

```sh
python3 -I replay.py
```

Only `K.u64le.gz` and `replay.py` are needed. The square packs heights into decimal blocks. By Cauchy–Schwarz each coefficient is at most the sum of the squared heights, strictly below the radix. Exact squaring thus recovers all 1,979,171 coefficients without carries. The verifier traps inexact operations, checks the sum of all coefficients against S², recomputes the peak by a direct dot product, and checks uniqueness and rounding.

A second route uses GNU C++17 and GMP on Linux.

```sh
gzip -dc K.u64le.gz > K.raw
g++ -O3 -std=c++17 audit.cpp -lgmpxx -lgmp -o audit
./audit K.raw 989586 -
```

The program uses base 2¹⁹², checks all coefficients against modular transforms of length 2²² including zero padding, and requires the product of the primes to exceed N times the largest squared height. Its output gives S, M, the index, multiplicity, runner-up index and gap. Both checks are internal.

## Reconstruct the change from F10

The parent is Milton Roberto Escobar Brunaud's [F10, version 2.0](https://doi.org/10.5281/zenodo.25530891), [pinned archive](https://github.com/MiltonREB/sidon-autoconvolution-certificate/blob/b9400fe08669d18fee22c520a9bdebae3475abad/evidence/J-F9-F10-2026-12-22/F10_public_verification_RELEASE.zip). F10 descends from Gebendorfer's F. The comparison uses the exact F10 ratio reproduced from its 1,979,172 integers with the GMP and modular checker above. The gain is approximately 1.843827969E-11.

For F10 heights f, set xᵢ = floor((f₂ᵢ + f₂ᵢ₊₁)/2). Coarsening alone incurs a small loss. Two separate corrections to x illustrate how to recover it.

* A compact alternative K0 adds the 50 signed amounts in `sparse.txt` at the indicated indices. A linear program targeted the 1,000 largest parent coefficients using only height decreases. This gives Q < 1.502640212434755180.
* K uses a new correction to x directly. Read `delta.i32le.gz` as signed little-endian 32-bit integers dᵢ. Then aᵢ = xᵢ + 16384 dᵢ. K0 is not an intermediate input.

With the F10 ZIP in this directory, the following also checks the archive and input hashes, verifies reconstruction of K byte for byte, and certifies K0.

```sh
python3 -I replay.py F10_public_verification_RELEASE.zip
```

## Discovery and credit

We minimised a weighted sum of squared positive violations of a tentative peak threshold, using FFTs for the linearised convolution and its adjoint. The weights approximate inverse powers of local row energies under a multiscale difference preconditioner. A small linear program then lowered selected heights near the residual peaks before quantisation. The optional search in `search/` uses Linux, GNU C++17, GNU MP, OpenMP, FFTW3 including its threaded library, Python, NumPy and SciPy. Run `bash search/run.sh F10_public_verification_RELEASE.zip`. Floating-point scheduling, solver versions and line searches may change the output. The archived integers alone define K.

The witnesses retain [CC BY-NC-SA 4.0](https://creativecommons.org/licenses/by-nc-sa/4.0/). Changes to F10 include pair averaging, rounding and integer corrections. See the upstream notices [F10](F10-notice.md) and [Sun](Sun-notice.md) for the earlier chain through [Y](https://doi.org/10.5281/zenodo.25464848), [F](https://github.com/RhudeJJJJ/optimizationproblems/tree/5d9c36da9259e71feed76cdb396074e1308b7e78/AC1-J), Shuang Sun, G. Du, L. S. Cumes and Mats Heming Julner with Escapement. The search and arithmetic tools adapt the AC1-J supplement. No endorsement is implied.

OpenAI ChatGPT and Codex assisted with the method, numerical search, verification, writing and preparation of the submission.

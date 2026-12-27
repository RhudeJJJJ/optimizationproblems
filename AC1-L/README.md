# Reoptimising the convolution plateau for the first autocorrelation constant

Jonas J. Gebendorfer · 27 December 2026

**AC1-L gives C₁ₐ < 1.502640212274857879.** This is a constructive upper bound for [problem 1a](https://teorth.github.io/optimizationproblems/constants/1a.html). It improves the exact value of [Jason Pantano's 989,586-cell construction](https://github.com/Jallocates/autoconvolution-lean-records/tree/ecea4f5bcae6ea2e6465f82987ab4fb96da6aaef) by approximately 1.4018794398E-10. The two exact computations described below are internal. Third-party verification is welcome. Optimality is open.

## A finite certificate

The file `L.u64le.gz` expands to consecutive unsigned 64-bit little-endian heights bᵢ. All indices start at zero.

| Quantity | Value |
|---|---:|
| Number of cells N | 989586 |
| Sum S | 8913398255101964381833 |
| Peak M of the ordinary linear self-convolution | 60319549807068624743836874026296182315 |
| Unique maximising index | 350416 |
| Second highest coefficient at index | 350137 |
| Difference between the two coefficients | 3635173832322396795 |

SHA-256 of the decompressed bytes is `ae1b362b58015adc13e2026f560a1c645ace0d6f8c389197aa3f5273894d833d`. SHA-256 of the archive is `b0a7a7d52b306acd4f1b38c4002da97649cdc2a8e77829d06e90806b3ef669a9`.

The reduced fraction for Q = 2NM/S² is

```
119382764030755624171509113640372667744743180/79448668454054743311215228537992585820439889
```

It is approximately 1.5026402122748578780192835630838258…. Rounding it **up** to 18 digits after the decimal point gives the displayed upper bound.

Put height bᵢ on cell i of width w = 1/(2N) in [−1/4, 1/4], extending by zero elsewhere. The integral is wS. Each pair of cell indicators contributes a triangle of height w centred at −1/2 + (i+j+1)w. At the knot −1/2 + (k+1)w the convolution therefore has value w times the sum of bᵢbⱼ over i+j=k. Between successive knots the convolution is affine, with zero boundary values at ±1/2. Its maximum divided by the squared integral is exactly Q. This proves the bound for the continuous problem.

## Check the result

Run the following command in this directory with 64-bit CPython 3.11 or later and its standard C decimal extension.

```sh
python3 -I replay.py
```

Only `replay.py` and `L.u64le.gz` are needed. The program checks the digest and mass. It squares an integer written in base 10⁴², with the first height in the most significant block. Each coefficient is at most S times the largest height, strictly below the radix. Exact squaring therefore recovers all 1,979,171 coefficients without carries. The program traps inexact operations and rounding, checks the sum of all coefficients against S², recomputes the peak by a direct dot product, and checks uniqueness and the strict rational inequalities for the rounded endpoint.

A separate implementation uses GNU C++17 and GMP on Linux.

```sh
gzip -dc L.u64le.gz > L.raw
g++ -O3 -std=c++17 audit.cpp -lgmpxx -lgmp -o audit
./audit L.raw 989586 -
```

It squares in base 2¹⁴⁴ with the first height in the least significant block. It also checks every coefficient and the zero padding by five modular transforms of length 2²¹. The program verifies primality and root orders, and requires the prime product to exceed S times the largest height. Output fields are S, M, maximising index, multiplicity, runner-up index and gap.

## How much of the plateau must move?

The parent a is Pantano's [pinned integer vector](https://github.com/Jallocates/autoconvolution-lean-records/blob/ecea4f5bcae6ea2e6465f82987ab4fb96da6aaef/1a/c1a_live_dec26_989586.u64le.gz) from [Pan2026-1a](https://doi.org/10.5281/zenodo.25672440), a refinement of [Gebendorfer's K](https://github.com/RhudeJJJJ/optimizationproblems/tree/f2e6c18d139bd8f32a3c91000d3d7668676cf457/AC1-K). It has the same N and S. Its peak M₀ = 60319549812696102033456478950271738216 occurs at index 922962. The new construction changes 618447 heights. Exactly **458914 parent coefficients** exceed the new peak and hence all had to decrease on this grid at this mass.

Let d = b − a. Write A, B and R for the linear self-convolutions of a, b and d. For every real t in [0,1] the heights a+td remain admissible with the same sum and satisfy

```
((a+td) ∗ (a+td))ₖ = (1−t) Aₖ + t Bₖ − t(1−t) Rₖ.
```

The exact check gives max(−Rₖ) = 31122146037237362180724690, strictly less than Δ = M₀ − M = 5627477289619604923975555901. Thus the peak is bounded above by M₀ − t[Δ − (1−t) max(−Rₖ)], strictly below M₀ for every 0 < t ≤ 1. This compares each point with the parent. It makes no claim of monotonicity between intermediate points.

The first-order approximation about a drops the term t²Rₖ. At full step its largest absolute coefficient error is 31122146037237362180724690, less than 0.5531% of the actual peak reduction. This estimate concerns this particular change of heights. The certificate for the upper bound uses the full quadratic convolution.

To reproduce the comparisons, place the pinned parent file in this directory and run

```sh
python3 -I replay.py c1a_live_dec26_989586.u64le.gz
```

This checks both vectors, computes their mixed product exactly and recovers R = A + B − 2(a ∗ b) coefficient by coefficient.

## A convex set of improving changes

There is also a sufficient condition for mixing several candidates. For fixed a, put H(x) = maxₖ (x ∗ x)ₖ + ‖x − a‖₂². Each term before taking the maximum is convex. In any direction v its quadratic coefficient is (v ∗ v)ₖ + ‖v‖₂² ≥ 0 by Cauchy–Schwarz with zero extension. Hence H is convex. If several admissible candidates x have H(x) < M₀, every convex combination of them and a with positive total weight on the candidates has convolution peak below M₀. For L the optional comparison above gives ‖b − a‖₂² = 3100157872553898667881404252 < Δ, as required. This is a sufficient test on a fixed grid at a fixed mass.

## Discovery and credit

We searched over individual cell heights with a mass correction. The numerical search used a sequence of trial peak levels and penalised positive violations by weighted squares. FFTs evaluated the linearised convolution and its adjoint, with periodic updates for the quadratic term. Multiscale differences preconditioned the search. Row weights used estimated responses of individual convolution coefficients to these differences. A small linear program refined the remaining peaks, followed by mass-preserving integer rounding.

The [optional search](search/run.sh) uses Linux, GNU C++17, GNU MP, OpenMP, FFTW3 including its threaded library, Python, NumPy and SciPy. Run `bash search/run.sh c1a_live_dec26_989586.u64le.gz`. The output can vary with platform, floating-point arithmetic and solver versions. The archived integers alone define L.

The numerical witness is shared under [CC BY-NC-SA 4.0](https://creativecommons.org/licenses/by-nc-sa/4.0/), continuing the upstream terms on the Du-derived data. Changes to Pantano's vector consist of reoptimisation and integer rounding on the same grid. See [Pantano's MIT notice](LICENSE-Pan.txt), [K](https://github.com/RhudeJJJJ/optimizationproblems/tree/f2e6c18d139bd8f32a3c91000d3d7668676cf457/AC1-K), [Milton Roberto Escobar Brunaud's F10](https://doi.org/10.5281/zenodo.25530891) and the inherited [F10](F10-notice.md) and [Sun](Sun-notice.md) notices for the earlier chain through F, Shuang Sun, G. Du, L. S. Cumes and Mats Heming Julner with Escapement. The verification and search programs adapt earlier AC1 supplements by J. J. Gebendorfer. No endorsement is implied.

OpenAI ChatGPT and Codex assisted with the method, numerical search, verification, writing and preparation of the submission.

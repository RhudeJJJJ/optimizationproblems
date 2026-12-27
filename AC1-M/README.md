# AC1-M · A strict descent from six earlier profiles

Jonas J. Gebendorfer · Unrefereed computational note · 27 December 2026

**C₁ₐ < 1.502640211972986059.** The witness M improves the exact quotient of [AC1-L](https://github.com/teorth/optimizationproblems/pull/1577) by approximately 3.01871819113439 × 10⁻¹⁰. All checks reported here were run internally. Independent verification is welcome.

## Certificate

M.u64le.gz expands to 989586 consecutive unsigned little-endian 64-bit integers. SHA-256 of the decompressed bytes is fba61ee49375a6886a3da0cc13d099fd67e003b93ef22ce63b8af104d7500058.

| Quantity | Exact value |
|---|---:|
| N | 989586 |
| Sum S | 8913398255101964381833 |
| Peak P | 60319549794950772393275123434521768530 |
| Unique peak index (zero-based) | 350554 |
| Runner-up index | 350306 |
| Gap | 65367893977400146479 |

Put these heights on N equal cells of width w = 1/(2N) in [−1/4,1/4] and extend by zero. The integral is wS. Each pair of cell indicators convolves to a triangle of height w centred at −1/2+(i+j+1)w. The convolution is affine between these knots and vanishes at both outer boundaries. Its maximum is wP, hence

    Q = 2NP/S²
      = 119382764006772310099143112598149317665057160 / 79448668454054743311215228537992585820439889
      = 1.50264021197298605890584455990530546665…

The reported endpoint rounds up. All 1,979,171 coefficients were checked.

## Reproduce

On Linux with GNU coreutils, 64-bit CPython 3.11+ with its C decimal extension, GNU C++17 and GMP, run from the AC1-M directory.

    sha256sum -c SHA256SUMS
    python3 -I verify.py L.u64le.gz
    python3 control.py
    gzip -dc M.u64le.gz > M.raw
    g++ -O3 -std=c++17 audit.cpp -lgmpxx -lgmp -o audit
    ./audit M.raw 989586 -

Only verify.py and M.u64le.gz are needed for the stand-alone command python3 -I verify.py. Supplying L also checks the mixed product. The Python check uses radix 10⁴² with the first cell most significant, trapping rounding and inexact operations. The C++ check uses radix 2¹⁴⁴ in reverse order and verifies every coefficient by five modular transforms with product greater than the coefficient bound. control.py tests a corrupted byte and a false peak. Expected outputs are in M.replay, M.audit, M.ntt and control.log.

## Discovery

The direct extrapolation 2L−Pan has a negative entry (minimum −545852960965). We started from 0.75 times the displacement L−Pan, clipping the displacement below at −0.8 times the corresponding L height, then reoptimised at L. The search uses exact L gaps, preconditioned nonlinear conjugate gradients on squared excesses, FFTs for forward and adjoint actions, periodic quadratic refreshes, local linear programming and mass-preserving integer rounding. The main sequence used nominal Q decreases of 155, 255, 420 and finally 306 in units of 10⁻¹², all relative to L. The high target explores directions. Relaxing it suppresses remaining peaks. V and M1 were separate earlier continuations. The X output of the last refinement is M. A total of 636297 heights changed and 512040 old coefficients were strictly above the new peak.

For approximate rediscovery run (cd search && bash discover.sh) in a fresh copy. This needs FFTW3 including threads, OpenMP, NumPy and SciPy in addition to the tools above. Floating-point runs can differ across platforms and schedules. Preconditioning and local refinement retain the old approximate Q reference in the L search code. Only the exact replay certifies the final result. See CREDIT.md for sources, licences and AI disclosure.

## Structural result

The proof in Descent.md shows strict descent to M along every segment from the convex hull of all six earlier profiles. Sechs_Profile.md explains why the corresponding claim would fail for V. Run bash monotone.sh for both, allowing about 1.2 GB scratch storage. The files hull-test.txt, cone.log and endpoint.log contain expected results. The labels M1 and V are local to this experiment.

For any starting mixture x of the six earlier profiles, let z(t) = (1−t)x + tM. For 0 ≤ s < t ≤ 1 the verified margin gives

    Q(z(s)) − Q(z(t)) ≥ (2N/S²) × 4551965990489640994388910946 × (t−s).

Thus M uniquely minimises Q on the convex hull of these seven vectors. This finite comparison leaves the global optimum open. The upper bound above uses M alone.

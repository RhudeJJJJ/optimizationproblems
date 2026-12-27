# Geb2026N — AC1-N certificate (27 December 2026)

Provisional upper bound: **1.502640211943360899**. The nonnegative integer vector on 989586 equal cells has sum 8913398255101964381833 and unique linear self-convolution peak 60319549793761548030647926377710155402 at zero-based index 349816. The exact quotient is 2*n*P/S^2. The author personally reviewed the information and references and authorised publication. ChatGPT assisted the search, verification and writing. No third-party or Lean verification is claimed.

## Reconstruct the frozen archive

The twelve binary parts are contiguous pieces of the original ZIP, not independent archives. From this directory in a checkout of this pinned commit:

```sh
cat part-{00,01,02,03,04,05,06,07,08,09,10,11} > AC1_N_release.zip
echo '99e25644bfbe372ed1f60e003c6b107d4b1da361fb2113607313dd4d2a0bd48d  AC1_N_release.zip' | sha256sum -c -
unzip AC1_N_release.zip
cd AC1_N_release
sha256sum -c SHA256SUMS
python3 -I verify.py
gzip -dc N.u64le.gz > N.raw
g++ -O3 -std=c++17 ntt_crt.cpp -o ntt_crt
./ntt_crt N.raw 989586
```

Raw N SHA-256: `65e7575c928ee5c47fc8c58bffed0c6f64c4a5c4018035f73098c27d39ca6055`.
The archive contains the full witness, exact Decimal and GMP checks, a separately written NTT/CRT reconstruction with five different primes, negative controls, logs, discovery code, provenance, licences and notices. All 1979171 coefficients were reconstructed in the new internal audit. L and M remain unchanged at their original pinned commits. The parts were used to accommodate binary transfer limits. Independent replay is welcome.

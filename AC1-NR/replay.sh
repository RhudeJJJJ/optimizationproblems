#!/bin/bash
# AC1. Given the file of 989586 heights, independently compute all 1979171
# linear self-convolution coefficients, then compare their decimal expansions.
# Usage: bash replay.sh path/to/file.u64le.gz
# Linux, bash, Python 3, GNU utilities, C++17 and GMP development headers.
set -euo pipefail
data=$(realpath "$1")
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
g++ -std=c++17 -O3 check.cpp -lgmpxx -lgmp -o "$work/check"
g++ -std=c++17 -O3 ntt.cpp -lgmpxx -lgmp -o "$work/ntt"
cp small_tests.py ntt_tests.py "$work"
cd "$work"
python3 -I small_tests.py
python3 -I ntt_tests.py
python3 -I - "$data" > heights <<'PY'
import sys,struct,gzip,hashlib
src=open(sys.argv[1],"rb").read()
print("input hash:",hashlib.sha256(src).hexdigest(), file=sys.stderr)
raw=gzip.decompress(src) if src.startswith(b'\x1f\x8b') else src
if len(raw)!=989586*8: sys.exit("wrong input size")
print("uncompressed hash:",hashlib.sha256(raw).hexdigest(), file=sys.stderr)
for (v,) in struct.iter_unpack("<Q",raw):print(v)
PY
./check --dump < heights > results.gmp 2> gmp.coeff
./ntt --dump < heights > results.ntt 2> ntt.coeff
cmp gmp.coeff ntt.coeff
test "$(wc -l < gmp.coeff)" -eq 1979171
sha256sum gmp.coeff ntt.coeff
cat results.gmp results.ntt

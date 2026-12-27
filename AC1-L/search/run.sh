#!/bin/bash
# Approximate discovery. Use replay.py to verify the archived certificate.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
parent="$(realpath "${1:?provide the Pantano gzip path}")"
out="$(mktemp -d)"
echo "Working directory: $out"
cp "$here/"*.cpp "$here/"*.py "$here/comp" "$out/"
cd "$out"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=5
gzip -dc "$parent" > A.raw
echo 'c1da107ab18f5697718f87bcb522679b9e9e740dc7670e8d9ec066bbf42c71b4  A.raw' | sha256sum -c -
g++ -std=c++17 -O3 dump.cpp -lgmpxx -lgmp -o dump
./dump 989586 8 A.coeff < A.raw > A.out
python3 stats.py A
ln -s A.heights heights
ln -s A.gap gaps
python3 row.py
sh comp clipped
dd if=/dev/zero of=Zero.vec bs=7916688 count=1 status=none
./clipped 245 C 1550 Zero.vec .25 120
./clipped 142 E 560 Cend.vec .32 100
python3 refine.py Ebest L
gzip -n -9 -c L.raw > L.u64le.gz
sha256sum L.raw
echo "Compare L.raw with the raw digest in README.md."

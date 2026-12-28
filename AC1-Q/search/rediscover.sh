#!/bin/bash
# From a fresh copy of the search directory, pass uncompressed upstream R4.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=4
cp "$1" R4.raw
echo 'b2a57e927822750472b2b5a37d8cf8d63f4a5052ff133e32157649a2b2735729  R4.raw' | sha256sum -c -
g++ -O3 dump.cpp -lgmpxx -lgmp -o dump
python3 shrink.py
./dump 989586 8 A.coeff < A.raw | tee A.out
python3 setup.py
sh comp clipped
python3 row.py
export OMP_NUM_THREADS=3
./clipped 1.35 V 450 /dev/null .32 50 > V.log
python3 refine.py Vbest V > V.ref
export OMP_NUM_THREADS=4
bash step 1.88 W 400 V.vec
sha256sum W.raw

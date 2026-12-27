#!/bin/bash
# Approximate discovery. The archived witnesses, not the numerical search, define the bounds.
set -euo pipefail
export OMP_NUM_THREADS=5 OPENBLAS_NUM_THREADS=1
gzip -dc ../L.u64le.gz > A.raw
gzip -dc ../Pan.u64le.gz > Pan.raw
g++ -std=c++17 -O3 dump.cpp -lgmpxx -lgmp -o dump
./dump 989586 8 A.coeff < A.raw > A.out
python3 stats.py A
ln -sf A.heights heights
ln -sf A.gap gaps
python3 row.py
sh comp clipped
python3 - <<'PY'
from convert import *
d=(a-np.fromfile('Pan.raw','<i8'))*(n/s*1e12)
np.maximum(.75*d,-.8e12*h).tofile('push.vec')
PY
./clipped 155 P 1350 push.vec .29 90 > P.log
./clipped 69 R 480 Pend.vec .35 80 > R.log
python3 refine.py Rbest M1
./clipped 255 T 1750 Pend.vec .25 70 > T.log
./clipped 125 U 500 Tend.vec .36 65 > U.log
python3 refine.py Ubest U
./clipped 420 W 2700 Tend.vec .235 65 > W.log
./clipped 306 X 1000 Wend.vec .32 60 > X.log
python3 refine.py Xbest X

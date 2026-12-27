#!/bin/bash
# Approximate numerical search in a fresh directory. Supply the AC1-M path.
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=5
gzip -dc "$1/M.u64le.gz" > A.raw
gzip -dc "$1/L.u64le.gz" > L.raw
sha256sum -c <<'END'
fba61ee49375a6886a3da0cc13d099fd67e003b93ef22ce63b8af104d7500058  A.raw
ae1b362b58015adc13e2026f560a1c645ace0d6f8c389197aa3f5273894d833d  L.raw
END
g++ -std=c++17 -O3 dump.cpp -lgmpxx -lgmp -o dump
./dump 989586 8 A.coeff < A.raw | tee A.out
python3 stats.py A > stats.log
ln -s A.heights heights
ln -s A.gap gaps
python3 row.py
sh comp clipped
python3 - <<'PY'
from convert import *
d=(a-np.fromfile('L.raw','<i8'))*(n/s*1e12)
(.02*d).tofile('push.vec')
PY
./clipped 30 test2 425 push.vec .35 50 > test2.log
python3 refine.py test2best test2 > test2.ref
./dump 989586 8 test2.coeff < test2.raw | tee test2.out
sha256sum test2.raw

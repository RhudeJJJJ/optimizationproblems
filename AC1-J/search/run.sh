#!/usr/bin/env bash
# Optional numerical search on Linux x86-64, starting at B.
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
out="$(mktemp -d "${TMPDIR:-/tmp}/ac1-search-XXXXXXXX")"
echo "Retaining search output in $out"
cp "$here/"*.py "$here/"*.cpp "$out/"
cd "$out"
export OPENBLAS_NUM_THREADS=1
gzip -dc "$here/../data/B.gz" >x.raw
for exe in ac dump; do
    g++ -O3 "$exe.cpp" -lgmpxx -lgmp -o "$exe"
done
./dump 989586 8 <x.raw >x.out
python3 statac.py
g++ -O3 -march=native -ffast-math -fopenmp weighted.cpp -o w \
    -l:libfftw3_threads.so.3 -l:libfftw3.so.3
step() {
    local target="$1" tag="$2" iterations="$3"
    shift 3
    echo "$tag target $target at most $iterations iterations"
    ./w "$target" "$tag" "$iterations" "$@" >"$tag.log"
    tail -n 1 "$tag.log"
    if [[ ! -s "$tag$iterations.vec" ]]; then
        cp "${tag}best.vec" "$tag$iterations.vec"
    fi
}
repair() {
    python3 safer.py "$1best"
    python3 quant.py "lp$1best"
}
export OMP_NUM_THREADS=5
step 75000 P 2150
step 14000 Q 1100 P2150.vec
step 11100 R 375 Q1100.vec
export OMP_NUM_THREADS=6
# The next run started from the best R checkpoint at iteration 375.
step 175000 L 2850 R375.vec
step 51000 M 1750 L2850.vec
step 32000 T 800 M1750.vec
export OMP_NUM_THREADS=5
step 23500 U 1200 T800.vec
repair U
export OMP_NUM_THREADS=6
step 260000 N 2500 Ubest.vec
step 68000 O 1525 N2500.vec
step 36000 A 1700 O1525.vec
export OMP_NUM_THREADS=5
step 30500 D 1050 Abest.vec
repair D
# Construct cell-dependent offsets for the local version of F.
cp lpDbest.raw x.raw
./dump 989586 8 <x.raw >x.out
python3 statac.py
python3 - <<'PY'
from common import *
import scipy.fft as f
m=2000000
w=f.irfft(f.rfft((h>1.e-4)*1.,n=m)*f.rfft(np.diff(np.r_[0,h,0])**2,n=m))[:2*n]
(920000/np.maximum(w,5e-2)).tofile('roww')
PY
g++ -O3 -march=native -ffast-math -fopenmp opt.cpp -o opt \
    -l:libfftw3_threads.so.3 -l:libfftw3.so.3
export OMP_NUM_THREADS=6
for name in '120 .004' '190 .0017' '80 .006'; do
    set -- $name
    ./opt "$1" "Z$1-" 380 /dev/null 0 0 "$2" >"Z$1.log"
    tail -n 1 "Z$1.log"
done
python3 mix.py Z120 Z190 Z80
python3 make_g.py
./ac 1979172 8 <G.raw
python3 -IB "$here/../design_profile.py" G.raw

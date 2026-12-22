#!/usr/bin/env bash
# Optional numerical search on Linux x86-64. The fixed integers determine the bound.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
source_file=$(realpath "$1")
out=$(mktemp -d)
echo "Working directory $out"
cp "$here/"*.py "$here/"*.cpp "$out/"
cd "$out"
export OPENBLAS_NUM_THREADS=1
PYTHONPATH="$here/.." python3 - "$source_file" <<'PY'
from replay import source,encode,Path,sys
Path('x.raw').write_bytes(encode(source(sys.argv[1])))
PY
g++ -O3 dump.cpp -lgmpxx -lgmp -o dump
./dump 989586 8 <x.raw >x.out
python3 statac.py
python3 setup.py
python3 sparse.py
g++ -O3 -march=native -ffast-math -fopenmp q.cpp -o q -l:libfftw3_threads.so.3 -l:libfftw3.so.3
OMP_NUM_THREADS=3 ./q 6 P 800
if [[ ! -s P275.vec ]]; then cp Pbest.vec P275.vec; fi
OMP_NUM_THREADS=4 ./q 19 L 850 P275.vec
python3 polish.py Pbest Lbest
echo 'Use audit.cpp on the generated raw files before drawing any conclusion.'

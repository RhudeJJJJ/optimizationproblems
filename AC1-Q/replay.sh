#!/bin/bash
# Linux, Python 3, GNU utilities, C++17 and GMP
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
g++ -std=c++17 -O3 check.cpp -lgmpxx -lgmp -o "$work/check"
g++ -std=c++17 -O3 ntt.cpp -lgmpxx -lgmp -o "$work/ntt"
python3 -I - > "$work/heights" <<'PY'
import gzip, struct, hashlib, sys
raw=gzip.decompress(open("Q.u64le.gz","rb").read())
if len(raw)!=989586*8 or hashlib.sha256(raw).hexdigest()!='33585329b196289dfd6da1afed07820d4dd4dca5d4ca40971e06d397cd8e4568':
    sys.exit('unexpected input')
for x, in struct.iter_unpack('<Q',raw): print(x)
PY
cd "$work"
./check --dump < heights > results.gmp 2> gmp.coeff
./ntt --dump < heights > results.ntt 2> ntt.coeff
cmp gmp.coeff ntt.coeff
test "$(wc -l < gmp.coeff)" -eq 1979171
sha256sum gmp.coeff ntt.coeff
cat results.gmp results.ntt
python3 -I - <<'PY'
from fractions import Fraction
from decimal import Decimal, localcontext
import sys
n,s,p,k=989586,8913398255119329127530,60319548630833745700227116329018795377,359652
for fn in ['results.gmp','results.ntt']:
    r=dict(t.strip().split('=',1) for t in open(fn))
    if tuple(map(int,[r[v] for v in ('N','S','peak','peak_index','peak_multiplicity')]))!=(n,s,p,k,1):
        sys.exit('wrong extrema or input')
    q=Fraction(2*n*p,s*s)
    if Fraction(r['ratio']) != q: sys.exit('wrong quotient')
r4=Fraction(2*3958344*241278194523568299372081390244508309586,35653593020477316510120**2)
bound=Fraction('1.502640182967427845')
if not bound-Fraction(1,10**18) < q < bound < r4: sys.exit('rounding or comparison failed')
with localcontext() as ctx:
    ctx.prec=45
    print('R4 minus Q =',Decimal((r4-q).numerator)/(r4-q).denominator,'(approx.)')
print('PASS strict comparison against R4 and rounding')
PY

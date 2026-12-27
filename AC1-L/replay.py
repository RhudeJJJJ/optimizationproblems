"""Verify AC1-L with 64-bit CPython and its standard C decimal extension."""
from decimal import Decimal, Inexact, MAX_EMAX, MAX_PREC, Rounded, localcontext
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import gzip, struct, sys

HERE = Path(__file__).resolve().parent
N, S = 989586, 8913398255101964381833
LENGTH = 2*N - 1
WIDTH = 42
PAN = (60319549812696102033456478950271738216, 922962)
RESULT = (60319549807068624743836874026296182315, 350416)
ENDPOINT = '1.502640212274857879'
DATA_HASH = 'ae1b362b58015adc13e2026f560a1c645ace0d6f8c389197aa3f5273894d833d'
PARENT_HASH = 'c1da107ab18f5697718f87bcb522679b9e9e740dc7670e8d9ec066bbf42c71b4'


def require(condition, label):
    if not condition:
        raise ValueError(label)


def read(path, digest):
    raw = gzip.decompress(Path(path).read_bytes())
    require(len(raw) == N*8 and sha256(raw).hexdigest() == digest, 'length or SHA-256')
    a = [v for v, in struct.iter_unpack('<Q', raw)]
    require(sum(a) == S and max(a)*S < 10**WIDTH, 'mass or radix')
    return a


def pack(a):
    # Height zero goes first, in the most significant block.
    return Decimal(''.join(str(t).zfill(WIDTH) for t in a))


def product(x, y):
    with localcontext() as ctx:
        ctx.prec, ctx.Emax = MAX_PREC, MAX_EMAX
        ctx.traps[Inexact] = ctx.traps[Rounded] = True
        out = format(x*y, 'f').zfill(LENGTH*WIDTH)
    require(len(out) == LENGTH*WIDTH, 'product length')
    return out


def coeff(digits, i):
    return int(digits[i*WIDTH:(i+1)*WIDTH])


def check(a, packed, expected):
    digits = product(packed, packed)
    bound = sum(t*t for t in a)
    total = 0
    peak = second = k = j = -1
    for i in range(LENGTH):
        c = coeff(digits, i)
        require(c <= bound, 'Cauchy bound')
        total += c
        if c > peak:
            second, j, peak, k = peak, k, c, i
        elif c > second:
            second, j = c, i
    require(total == S*S and peak > second, 'total or tie')
    require((peak, k) == expected, 'peak')
    require(peak == sum(a[i]*a[k-i] for i in range(max(0,k+1-N), min(N,k+1))),
            'direct peak sum')
    print('N S M k j gap', N, S, peak, k, j, peak-second)
    return digits


def dec(q):
    with localcontext() as ctx:
        ctx.prec = 56
        return Decimal(q.numerator)/q.denominator


def segment(path, b, y, bb):
    a = read(path, PARENT_HASH)
    x = pack(a)
    aa = check(a, x, PAN)
    ab = product(x, y)
    e = sum((u-v)**2 for u,v in zip(a,b))
    gap = PAN[0] - RESULT[0]
    tot = error = higher = 0
    linear = neg = -S*S
    for i in range(LENGTH):
        c, t, w = coeff(aa, i), coeff(ab, i), coeff(bb, i)
        r = w - 2*t + c
        tot += t
        higher += (c > RESULT[0])
        error = max(error, abs(r))
        neg = max(neg, -r)
        linear = max(linear, 2*t-c)
    require(tot == S*S and 0 <= neg <= error <= e, 'mixed convolution')
    require(neg < gap, 'segment improvement condition')
    print('parent coefficients strictly above new maximum', higher)
    print('changed cells', sum(u != v for u,v in zip(a,b)))
    print('energy E, max |d*d|, max (-(d*d)), M0-M', e, error, neg, gap)
    print('uniform quadratic error / gain ~', dec(Fraction(error,gap)))
    print('linearised gain ~', dec(Fraction(2*N*(PAN[0]-linear),S*S)))
    print('PASS every t in (0,1] improves on the parent')


if __name__ == '__main__':
    require(len(sys.argv) <= 2, 'usage: replay.py [parent.u64le.gz]')
    b = read(HERE/'L.u64le.gz', DATA_HASH)
    y = pack(b)
    bb = check(b, y, RESULT)
    q = Fraction(2*N*RESULT[0], S*S)
    q0 = Fraction(2*N*PAN[0], S*S)
    require(Fraction(ENDPOINT)-Fraction(1,10**18) < q < Fraction(ENDPOINT) < q0,
            'strict upward rounding or comparison')
    print('Q =', q)
    print('Q ~', dec(q))
    print('Parent - Q ~', dec(q0-q))
    print('PASS Q <', ENDPOINT, flush=True)
    if len(sys.argv) == 2:
        segment(sys.argv[1], b, y, bb)

"""Optional Fourier design replay. The exact verifiers do not import NumPy."""
import sys
from pathlib import Path

import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from check import DIR, score, pareto, need, split, data


def plan(n, signs, passes, left, right):
    x = np.arange(n) / n
    A, B = 1 - x, x
    for _ in range(passes):
        deficit = np.minimum.reduce([a*A + b*B for a,b in zip(left, right)])
        # Move the convolution's one-cell index shift to the frequency side.
        target = np.fft.rfft(np.roll(deficit - deficit.mean(), -1)) * n
        target[0] = 0
        need(target[-1].real >= 0, 'negative Nyquist mode')
        v = np.fft.irfft(np.sqrt(target) * signs, n=n)
        H = np.r_[0, np.convolve(v,v), 0] / n
        prefix = np.r_[0, 2*np.cumsum(v)[:-1]] / n
        B = x + prefix + H[:n]
        A = 1 - x - prefix + H[n:-1]
    return v


def choose(n, left, right):
    x = np.arange(n) / n
    deficit = left[:,None]*(1-x) + right[:,None]*x
    active = deficit.argmin(axis=0)
    slope = (right - left)[active]
    weights = (np.cumsum(slope[::-1])[::-1] - slope)*2/n
    v = plan(n, 1, 1, left, right)
    products = np.fft.rfft(v)*np.fft.rfft(weights).conj()
    return np.where(products.real < 0, -1, 1)


if __name__ == '__main__':
    if len(sys.argv)==1:
        a=data('F','cff44efbaae42fa963028ec891a91a1d5f53501d93458f44d35eef591da0b9cf')
        d=data('DF','6243c061107cf4e099ca03c174b63b70d3bbe1740bb24a2cf4c188a18f0cccc2',True)
        g=split(a,d)
    else:
        need(len(sys.argv)==2,'supply an optional raw G file')
        g=np.fromfile(sys.argv[1],dtype='<u8').tolist()
        need(len(g)==1979172,'G length')
    _, c = score('G',g,True)
    del g
    m = max(c)
    frontier = pareto(c)
    del c
    left = np.array([(m-a)/m for a,b in frontier])
    right = np.array([(m-b)/m for a,b in frontier])
    n = 4096
    v = plan(n, choose(n, left, right), 7, left, right)
    values = [10**15 + int(round(1e15*t)) for t in v]
    if len(sys.argv)==2:
        out=Path('regenerated_b.txt')
        out.write_text(''.join(f'{v}\n' for v in values))
        print('Profile for supplied G written to',out.resolve())
        sys.exit(0)
    expected = list(map(int,(DIR/'data'/'b.txt').read_text().split()))
    print('NumPy', np.__version__, 'max integer difference',
          max(abs(x-y) for x,y in zip(values,expected,strict=True)))
    need(values == expected, 'floating-point design differs from stored profile')
    print('PASS regenerated all 4096 profile entries')

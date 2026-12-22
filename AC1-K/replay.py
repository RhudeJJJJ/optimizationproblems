"""Reproduce the fixed witnesses with CPython 3.11+ (64 bit), standard library only."""
import gzip, sys, zipfile, struct
from hashlib import sha256
from pathlib import Path
from fractions import Fraction
from decimal import Decimal, localcontext, MAX_PREC, MAX_EMAX, Inexact, Rounded
from array import array

HERE = Path(__file__).resolve().parent
N = 989586
F10 = Fraction(59691382021968326484252291049720817238326055,
               39724334227182150550601994785061900364240082)

def require(condition, label):
    if not condition:
        raise ValueError(label)

def source(path):
    raw = Path(path).read_bytes()
    require(sha256(raw).hexdigest() == '28a893d27c57091bc8a3d623e31e32bd081dd2134b594458c3cca08c6054403a', 'F10 zip hash')
    with zipfile.ZipFile(path) as z:
        a = gzip.decompress(z.read('data/witness_F10.u64le.gz'))
    require(len(a)==16*N and sha256(a).hexdigest() == '5090daebaaef194e971708c7b38c5ab632558bd3bf0d8d301a9e431ccddbf33c', 'F10 data')
    return [(u+v)//2 for u,v in struct.iter_unpack('<QQ', a)]

def sparse(x):
    y = x.copy()
    changes = [tuple(map(int, row.split())) for row in (HERE/'sparse.txt').read_text().splitlines()]
    require(len(changes)==len(set(i for i,d in changes))==50, 'patch size')
    for i,d in changes:
        require(0<=i<N and -y[i]<=d<0, 'patch')
        y[i]+=d
    return y

def encode(a):
    require(len(a)==N and 0<=min(a)<=max(a)<2**64 and max(a)>0, 'heights')
    t=array('Q',a)
    if sys.byteorder=='big': t.byteswap()
    return t.tobytes()

def verify(a, expected, upper):
    # The first height is the most significant digit. Output is read in the same order.
    raw=encode(a)
    print('sha256',sha256(raw).hexdigest(),flush=True)
    s=sum(a)
    bound=sum(t*t for t in a)  # Cauchy-Schwarz, with zero extension
    w=len(str(bound))
    with localcontext() as ctx:
        ctx.prec,ctx.Emax = MAX_PREC,MAX_EMAX
        ctx.traps[Inexact] = ctx.traps[Rounded] = True
        p=Decimal(''.join(str(t).zfill(w) for t in a))
        digits=format(p*p,'f').zfill((2*N-1)*w)
    require(len(digits)==(2*N-1)*w, 'length')
    total=0
    peak=second=index=-1
    for i in range(2*N-1):
        t=int(digits[i*w:(i+1)*w])
        require(t<=bound,'coefficient bound')
        total+=t
        if t>peak:
            peak,second,index=t,peak,i
        elif t>second:
            second=t
    require(total==s*s and peak>second, 'total or tie')
    require(peak==sum(a[i]*a[index-i] for i in range(max(0,index+1-N),min(N,index+1))), 'direct sum')
    print('N S M k gap',N,s,peak,index,peak-second)
    require((s,peak,index)==expected, 'certificate')
    q=Fraction(2*N*peak,s*s)
    require(Fraction(upper)-Fraction(1,10**18)<q<Fraction(upper)<F10,'strict bound')
    print('Q =',q)
    with localcontext() as ctx:
        ctx.prec=52
        print('Q ~',Decimal(q.numerator)/q.denominator)
        diff=F10-q
        print('F10 - Q ~',Decimal(diff.numerator)/diff.denominator)
    print('PASS Q <',upper)
    return q

def dense(x):
    delta = gzip.decompress((HERE/'delta.i32le.gz').read_bytes())
    require(len(delta)==4*N, 'correction count')
    return [t+16384*d for t,(d,) in zip(x,struct.iter_unpack('<i',delta))]

if __name__=='__main__':
    raw = gzip.decompress((HERE/'K.u64le.gz').read_bytes())
    require(len(raw)==8*N and sha256(raw).hexdigest()=='fd63a9dc672862ab1af3ae5b967f6c6a4c282a6480e9e088e93e6dc423366675','K data')
    k = [v for v, in struct.iter_unpack('<Q',raw)]
    q = verify(k,(8913398255101964381402,60319549812753314114969903769524486263,350008),'1.502640212416471052')
    if len(sys.argv)>1:
        x=source(sys.argv[1])
        require(dense(x)==k,'reconstruction from F10')
        print('K reconstructed from F10')
        y=sparse(x)
        q0=verify(y,(8913398255118955171702,60319549813717245703549452742735708650,367164),'1.502640212434755180')
        require(q<q0<F10,'order')

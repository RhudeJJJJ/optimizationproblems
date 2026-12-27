"""One fixed row for mixtures with the final witness, by direct integer summation."""
import gzip,struct
from verify import RESULT,N,S
names='Pan Plateau3 Zwischenstufe L M1 V M'.split()
A=[]
for name in names:
    x=struct.unpack('<%dQ'%N,gzip.decompress(open(name+'.u64le.gz','rb').read()))
    assert sum(x)==S
    A.append(x)
b,k=RESULT
def entry(x,y):
    return sum(x[i]*y[k-i] for i in range(max(0,k+1-N),min(N,k+1)))
print('k',k)
assert entry(A[-1],A[-1])==b
margins=[]
for i,x in enumerate(A):
    for j in range(i+1):
        if j==len(A)-1: continue
        z=entry(x,A[j])-b
        margins.append(z)
        print(names[i],names[j],z,flush=True)
print('minimum surplus',min(margins))
print('PASS strict minimum at M' if min(margins)>0 else 'Inconclusive for the full hull')

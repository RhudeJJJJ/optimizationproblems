"""Simultaneous two-row comparison for every convex mixture. Run after products.sh."""
from pathlib import Path
import struct
ids='Pan Plateau3 Zwischenstufe L M1 V'.split()
N=989586
S=8913398255101964381833
for name in ids:
    raw=Path(name+'.raw').read_bytes()
    x=struct.unpack('<%dQ'%N,raw)
    assert sum(x)==S
def get(i,l,k):
    f=Path(ids[max(i,l)]+'-'+ids[min(i,l)]+'.dat')
    with f.open('rb') as fp:
        fp.seek(k*18)
        b=fp.read(18)
        assert len(b)==18
        return int.from_bytes(b,'little')
t=[0,0,100,10,45,0]
for k in (941389,349872):
    margins=[]
    for i in range(6):
        for l in range(i+1):
            a,b=t[i],t[l]
            z=get(i,l,k)*10000-(100-a)*(100-b)*get(5,5,k)-a*b*get(2,2,k)-(a*(100-b)+b*(100-a))*get(5,2,k)
            if i in (2,5) and l in (2,5):
                assert z==0
            else:
                assert z>0
                margins.append(z)
    print(k,'strict pairs',len(margins),'min margin times 10000',min(margins))
print('PASS projection onto the V to Zwischenstufe segment for both rows')

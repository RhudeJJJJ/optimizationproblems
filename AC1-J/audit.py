"""Alternative final-bound replay, Python 3, C++17 and GMP. Uses no reference outputs."""
import gzip, tempfile, subprocess
from pathlib import Path
from fractions import Fraction
from hashlib import sha256
from array import array
import sys
root=Path(__file__).resolve().parent
def require(test):
    if not test: raise ArithmeticError('audit failed')
def read(name,kind):
    a=array(kind)
    a.frombytes(gzip.decompress((root/'data'/(name+'.gz')).read_bytes()))
    if sys.byteorder!='little':a.byteswap()
    require(len(a)==989586 and a.itemsize==8)
    return a
x=read('F','Q')
e=read('DF','q')
a=array('Q')
for v,w in zip(x,e,strict=True):
    a.append(v+w)
    a.append(v-w)
s=sum(a)
if sys.byteorder!='little':a.byteswap()
require(sha256(a.tobytes()).hexdigest()=='fc641cfe9089ef8c7d6885f4dd18b79d41cd069ff49cdc75525fdc108c646b41')
with tempfile.TemporaryDirectory() as temp:
    d=Path(temp)
    (d/'parent').write_bytes(a.tobytes())
    subprocess.run(['g++','-std=c++17','-O3',str(root/'audit.cpp'),'-lgmpxx','-lgmp','-o','square'],cwd=d,check=True)
    subprocess.run(['./square','parent',str(len(a)),'coeff'],cwd=d,check=True)
    raw=(d/'coeff').read_bytes()
    require(len(raw)==2*len(a)*24 and raw[-24:]==bytes(24))
    c=[0]+[int.from_bytes(raw[i:i+24],'little') for i in range(0,len(raw),24)]
del raw
require(sum(c)==s*s)
# For each neighbouring pair (x,y) use the line x+(y-x)t.
# Keep the upper hull in order of increasing slope. A fixed reference
# pair rules out lines lying strictly below it at both endpoints.
cut=max(min(c[i],c[i+1]) for i in range(len(c)-1))
lines={}
for i in range(len(c)-1):
    x,y=c[i],c[i+1]
    if x<cut and y<cut:continue
    k=y-x
    if k not in lines or lines[k][0]<x:lines[k]=x,i
hull=[]
for k in sorted(lines):
    x,i=lines[k]
    while len(hull)>1:
        p,b,_=hull[-2]
        r,d,_=hull[-1]
        if (b-d)*(k-r)<(d-x)*(r-p):break
        hull.pop()
    hull.append((k,x,i))
# Direct product of the short profile by nested loops.
b=[int(v) for v in (root/'data'/'b.txt').read_text().splitlines()]
l=len(b)
require(l==4096 and min(b)>0)
z=[0]*(2*l+1)
for i,u in enumerate(b):
    for j in range(i):
        z[1+i+j]+=2*u*b[j]
    z[1+2*i]+=u*u
require(sum(z)==sum(b)**2)
peak,k=max((x*(z[l+j]+z[j])+r*z[j],i*l+j-1)
           for j in range(l) for r,x,i in hull)
def at(k):
    i,j=divmod(k+1,l)
    return c[i]*z[l+j]+c[i+1]*z[j]
require(at(k)==peak)
N=l*len(a)
unit=Fraction(2*N,(s*sum(b))**2)
q=unit*peak
require(Fraction('1.502640214129079530')<q<Fraction('1.502640214129079531'))
print('support lines',len(hull),'J cells',N,'S',s*sum(b),'M',peak,'index',k)
print('Q',q)
print('PASS independent arithmetic for the final upper bound')

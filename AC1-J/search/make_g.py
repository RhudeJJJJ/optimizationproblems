from common import *
from pathlib import Path
import gzip,hashlib,numpy as np
x=np.load('fit.npy')
print('mix',x.tolist())
v=x[0]*h*1e-6
for y,tag in zip(x[1:],('Z120','Z190','Z80'),strict=True):
 v+=y*np.fromfile(tag+'-best.vec')*1e-12
d=np.rint(v*(s/n)).astype('<i8')
assert (abs(d).astype('uint64')<=a).all()
raw=d.tobytes()
Path('DF.gz').write_bytes(gzip.compress(raw,compresslevel=7,mtime=0))
print('DF',hashlib.sha256(raw).hexdigest(),(d!=0).sum())
z=np.empty(2*n,dtype='<u8')
z[::2]=a+d.view('<u8')
z[1::2]=a-d.view('<u8')
assert int(z.max())<2**63 and sum(map(int,z))==2*s
z.tofile('G.raw')
print('G',hashlib.sha256(z.tobytes()).hexdigest())

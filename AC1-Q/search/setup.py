import numpy as np
n=989586
s,p=map(int,open('A.out').read().split()[:2])
a=np.fromfile('A.raw','<u8')
c=np.memmap('A.coeff',dtype='<u8',mode='r').reshape(-1,3)[:-1]
b=np.frombuffer(p.to_bytes(24,'little'),'<u8')
g=(np.longdouble(b[1])-c[:,1]).astype(float)*2.**64+(np.longdouble(b[0])-c[:,0]).astype(float)
g*=2*n/s**2
assert g.min()==0 and b[2]==0 and c[:,2].max()==0
g.tofile('gaps')
h=a.astype(float)*(n/s)
h.tofile('heights')
print(np.histogram(g,[0,1e-14,1e-13,1e-12,1e-11,1e-10,1e-9,1e-8,1e-7,1e-6,1e-5,10]))
print(a.max(),(a>0).sum(),np.sort(g)[[0,1,100,1000,10000,100000]],np.argsort(g)[:20],np.argsort(-h)[:20])

import sys,numpy as np
name=sys.argv[1]
n=989586
s,m=map(int,open(name+'.out').read().split()[:2])
a=np.fromfile(name+'.raw','<u8')
h=a.astype(float)*(n/s)
c=np.memmap(name+'.coeff',dtype='<u8',mode='r').reshape(-1,3)[:-1]
b=np.frombuffer(m.to_bytes(24,'little'),'<u8')
g=(np.longdouble(b[1])-c[:,1]).astype(float)*2.**64+(np.longdouble(b[0])-c[:,0]).astype(float)
g*=2*n/s**2
assert g.min()==0 and b[2]==0 and c[:,2].max()==0
print(h.mean(),h.min(),h.max(),np.sort(g)[[0,1,100,1000,10000,100000]])
h.tofile(name+'.heights')
g.tofile(name+'.gap')
print(np.histogram(h,[0,1e-14,1e-7,1e-4,.002,.1,1,3,10,100,1e10]))
for t in range(0,2000000,100000):
 print(t,np.histogram(g[t:t+100000], [0,1e-15,1e-13,1e-12,1e-11,1e-10,1e-9,1e-8,1e-7,1e-6,1e-4,10])[0])


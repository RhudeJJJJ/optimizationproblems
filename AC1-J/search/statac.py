import numpy as np
n=989586
s,m=map(int,open('x.out').read().split()[:2])
a=np.fromfile('x.raw','<u8')
h=a.astype(float)*(n/s)
c=np.memmap('coeff',dtype='<u8',mode='r').reshape(-1,5)[:-1]
b=np.frombuffer(m.to_bytes(40,'little'),'<u8')
g=(np.longdouble(b[1])-c[:,1]).astype(float)*2.**64+(np.longdouble(b[0])-c[:,0]).astype(float)
g*=2*n/s**2
if __name__=='__main__':
 assert g.min()==0 and b[2]==0
 print(h.mean(),h.min(),h.max(),np.sort(g)[[0,1,100,1000,10000,100000]])
 h.tofile('heights')
 g.tofile('gaps')

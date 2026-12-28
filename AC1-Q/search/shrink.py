import numpy as np
x=np.fromfile('R4.raw','<u8').reshape(-1,4)
a=(x//4).sum(axis=1)
d=(x%4).sum(axis=1)
a+=d//4
l=int((d%4).sum())//4
a[np.argsort(-(d%4).astype(float),kind='stable')[:l]]+=1
a.tofile('A.raw')

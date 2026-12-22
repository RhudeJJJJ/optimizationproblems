from scout import *
import numpy as np
from scipy.optimize import linprog
from pathlib import Path
import gzip
Q=2*n*m/s**2
def optimize(tag,amount=1.):
 d=np.fromfile(tag+'.vec')*1.e-12*amount
 f=h+d
 w=(g-score(d))*1e12
 hi=np.argsort(-f)
 J=np.argpartition(w,400)[:400];J=J[np.argsort(w[J])]
 def donors(j):
  ix=j-hi[:200]
  ix=ix[(ix>=0)&(ix<n)]
  ix=ix[f[ix]>.002]
  if not len(ix):
   ix=j-hi
   ix=ix[(ix>=0)&(ix<n)]
   ix=ix[f[ix]>.002]
  return ix[:3]
 K=np.unique(np.concatenate([donors(j) for j in J[:150]]))
 idx=J[:,None]-K[None,:]
 A=np.where((idx>=0)&(idx<n),f[idx.clip(0,n-1)],0.)
 res=linprog(np.r_[np.full(len(K),Q/2),-1.],np.c_[-A,np.ones(len(J))],w[J],bounds=[(0,None)]*len(K)+[(None,w[J].max())],method='highs-ipm',options={'ipm_optimality_tolerance':1e-10})
 assert res.success
 if -res.fun>w.min(): d[K]-=res.x[:-1]*n/4.e12
 print(tag,amount,'baseline',w[J[[0,5,50,-1]]],'lp',-res.fun,flush=True)
 for bits in (14,):
  u=np.rint(d*(s/n)/(2**bits)).astype('i8')
  assert max(abs(u))<2**31
  raw=a.view('<i8')+(u<<bits)
  assert raw.min()>=0
  win=(g-score((u<<bits)*(n/s)))*1e12
  print('gain',win.min(), 'idx',win.argmin(),'near',np.sum(win<win.min()+.01))
  name=tag+'-'+str(amount)
  raw.tofile(name+'.raw')
  Path(name+'.gz').write_bytes(gzip.compress(u.astype('<i4').tobytes(),compresslevel=5,mtime=0))
if __name__=='__main__':
 for tag in sys.argv[1:]:optimize(tag)

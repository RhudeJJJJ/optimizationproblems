from statac import *
from scipy.optimize import linprog
import sys
Q=2*n*m/s**2
def repair(h,g,rs):
 order=np.argpartition(g,rs)[:rs];J=order[np.argsort(g[order])]
 hi=np.argsort(-h)
 def donors(row):
  x=row-hi[:150]
  x=x[(x>=0)&(x<n)]
  x=x[h[x]>.001]
  if not len(x):
   x=row-hi
   x=x[(x>=0)&(x<n)]
   x=x[h[x]>.001]
  return x[:2]
 K=np.unique(np.concatenate([donors(row) for row in J[:300]]))
 for nt in [100,200,400,800,rs]:
  nt=min(rs,nt)
  idx=J[:nt,None]-K[None,:]
  v=np.where((idx>=0)&(idx<n),h[idx.clip(0,n-1)],0.)
  w=g[J[:nt]]*1e12
  res=linprog(np.r_[np.full(len(K),Q/2),-1.],np.c_[-v,np.ones(len(v))],w,bounds=[(0,None)]*len(K)+[(None,w.max())],method='highs-ipm',options={'ipm_optimality_tolerance':1e-10})
  assert res.success
  y=res.x[:-1];b=res.x[-1]
  print(nt,len(K),-res.fun,b,w.max(),sum(y>1e-9),flush=True)
  d=-y*n*1e-12/4
  delta=np.rint(d*(s/n)).astype('i8')
  np.savetxt('patch%d.txt'%nt,np.array([K[delta!=0],delta[delta!=0]]).T,fmt='%d')
  if nt>=rs:break
  K=np.unique(np.r_[K[y>1e-9],np.concatenate([donors(row) for row in J[nt:min(nt+180,rs)]])])
if __name__=='__main__':repair(h,g,1000)

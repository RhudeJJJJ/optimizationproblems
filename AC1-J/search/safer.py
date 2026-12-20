from scout import *
from scipy.optimize import linprog
hi=np.argsort(-h)
def repair(d,name,verbose=True):
 f0=h+d
 assert f0.min()>=0
 q=Q
 # work in 1e-9 units, exact shape checked afterwards
 w=(g-score(d))*1e9
 c0=Q/2
 def rows(J,K):
  idx=J[:,None]-K[None,:]
  v=np.where((idx>=0)&(idx<n),f0[idx.clip(0,n-1)],0)
  return v
 def additions(J):
  ls=[]
  for j in J:
   I=j-hi[:500]
   I=I[(I>=0)&(I<n)]
   I=I[f0[I]>.02]
   if len(I)<2:
    I=j-hi
    I=I[(I>=0)&(I<n)]
    I=I[f0[I]>.02]
   ls.extend(I[:3])
  return np.array(ls,dtype=int)
 J=np.argsort(w)[:200]
 K=np.unique(additions(J))
 best=w.min()
 d0=d
 for it in range(1):
  A=rows(J,K)
  res=linprog(np.r_[np.full(len(K),c0),-1.],np.c_[-A,np.ones(len(J))],w[J],bounds=[(0,20)]*len(K)+[(None,float(w[J].max()))],method='highs-ipm',options={'ipm_optimality_tolerance':1e-9})
  if not res.success: print(res.message);break
  y=res.x[:-1];b=res.x[-1]
  x=d.copy()
  x[K]-=y*n/4.e9
  if (h+x).min()<0:break
  gain=(g-score(x))*1.e9
  if verbose:print(it,len(K),len(J),-res.fun,gain.min(),(y>0).sum(),b,flush=True)
  if gain.min()>best:best=gain.min();d0=x
  # price new columns exactly for linearized LP
  z=np.zeros(2*n-1);z[J]=-res.ineqlin.marginals
  price=I(F(z)*F(f0).conj())[:n]
  price[f0<.02]=-1
  K1=np.argpartition(-price,50)[:50]
  J1=np.argpartition(gain,50)[:50]
  if price.max()<=c0+1.e-6 and gain.min()>-res.fun-.0005:break
  K=np.unique(np.r_[K[y>1e-10],K1,additions(J1)])
  J=np.unique(np.r_[J[-res.ineqlin.marginals>1e-10],J1])
 print(name,'best',best,flush=True)
 np.save(name,d0)
if __name__=='__main__':
 for tag in sys.argv[1:]:
  repair(np.fromfile(tag+'.vec')*1.e-12,'lp'+tag)

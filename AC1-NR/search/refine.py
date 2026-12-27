from convert import *
from scipy.optimize import linprog
hi=np.argsort(-h)
d=np.fromfile(sys.argv[1]+'.vec')
d-=h*d.mean()
# gamma is gain in Q, all improvements measured in units of 10^-12
outtag=sys.argv[2]
gbase=score(d)
print(np.percentile(gbase,[0,.0001,.001,.01,.1,1]),(gbase<0).sum(),flush=True)
d0=d.copy()
def add(j):
 a=[]
 for u in j:
  z=u-hi[:2000]
  z=z[(z>=0)&(z<n)]
  z=z[h[z]>.0001]
  if z.size<3:
   z=u-hi;z=z[(z>=0)&(z<n)];z=z[h[z]>.0001]
  a.extend(z[:4])
 return np.unique(a)
J=np.argsort(gbase)[:110]
K=add(J)
Q=1.5026402124150458
best=gbase.min()
for it in range(2):
 z=J[:,None]-K[None,:]
 mat=np.where((z>=0)&(z<n),h[z.clip(0,n-1)],0.)
 # Small changes compared to baseline, preserve mass by redistributing proportionally.
 res=linprog(np.r_[np.full(len(K),Q/2),-1],np.c_[-mat,np.ones(len(J))],gbase[J],bounds=[(0,20)]*len(K)+[(None,float(gbase[J].max()))],method='highs',options={'threads':1})
 if not res.success:print(res.message);break
 y=res.x[:-1];d1=d.copy();d1[K]-=y*n/4
 d1-=h*d1.mean()
 c=score(d1)
 print(it,len(J),len(K),-res.fun,c.min(),y.sum(),abs(d1).max(),flush=True)
 if c.min()>best:
  best=c.min();d0=d1
 if c.min()>-res.fun-1e-6:break
 J1=np.argsort(c)[:60]
 J=np.unique(np.r_[J,J1])
 K=np.unique(np.r_[K,add(J1)])
out(outtag,d0);d0.tofile(outtag+'.vec')


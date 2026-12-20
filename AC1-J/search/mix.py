from common import *
import sys
import scipy.fft as f
from scipy.optimize import minimize
B=2000000
F=lambda x:f.rfft(x,n=B,workers=3)
I=lambda x:f.irfft(x,n=B,workers=3)[:2*n-1]*(2/n)
names=sys.argv[1:]
H=F(h)
V=[H*1e-6]+[F(np.fromfile(a+'-best.vec')*1e-12) for a in names]
l=len(V)
p=Q*g*1e12
o=np.where(p<20000)[0]
e=np.where(p[:-1]+p[1:]<40000)[0]
base=np.r_[p[o],.5*(p[e]+p[e+1])]
lin=np.zeros((l,len(base)))
T=[]
for i,x in enumerate(V):
 lin[i,len(o):]=-np.diff(I(H*x))[e]*1e12 if i else (p[e+1]-p[e])*1e-6
 for j,y in enumerate(V[:i+1]):
  a=I(x*y)*1e12
  T.append(np.r_[a[o],-.5*(a[e]+a[e+1])])
print('done',len(T),len(base),flush=True)
mat=np.array(T);del T
i,j=np.tril_indices(l)
k=1.+(i!=j)
def allv(x):
 return base+x@lin+(k*x[i]*x[j])@mat
best=-1
for start in [0,1,2]:
 x=np.zeros(l);x[0]=[8,9.5,12][start];x[1+start]=1
 vals=allv(x)
 a=np.argpartition(vals,40)[:40]
 for it in range(35):
  U=lin[:,a];W=mat[:,a];b=base[a]
  def rows(t):
   z=t[:-1]
   return b+z@U+(k*z[i]*z[j])@W-t[-1]
  def jac(t):
   z=t[:-1]
   M=U.copy()
   for idx,(p1,p2) in enumerate(zip(i,j)):
    M[p1]+=k[idx]*z[p2]*W[idx]
    M[p2]+=k[idx]*z[p1]*W[idx]
   return np.vstack([M,-np.ones(len(b))]).T
  res=minimize(lambda t:-t[-1],np.r_[x,vals.min()],jac=lambda t:np.r_[np.zeros(l),-1.],constraints={'type':'ineq','fun':rows,'jac':jac},bounds=[(0,20)]+[(-1.,1.4)]*(l-1)+[(-5000,500)],method='SLSQP',options={'ftol':1e-10,'maxiter':125})
  x=res.x[:-1]; vals=allv(x)
  if vals.min()>best:
   best=vals.min()
   np.save('fit',x)
   print(it,len(a),res.fun,vals.min(),x,flush=True)
  if vals.min()>-res.fun-1e-5:break
  a=np.unique(np.r_[a,np.argpartition(vals,15)[:15]])
print('best',best)

from eval import *
import sys
a=np.fromfile('A.raw','<i8')
s=8913398255101964381833
def balance(d):
 d=d-h*d.mean()
 d=d*(s/n*1e-12)
 w=np.floor(d).astype(np.int64)
 k=-int(w.sum())
 assert 0<=k<=n
 if k:w[np.argpartition(w-d,k-1)[:k]]+=1
 assert w.sum()==0 and (a+w).min()>=0
 return w
def out(name,d):
 w=balance(d)
 (a+w).tofile(name+'.raw')
 print(name,abs(w).max(), np.sqrt(np.mean(w.astype(float)**2)),np.count_nonzero(w),w[w>0].sum())
 assess(w*(n/s*1e12))
if __name__=='__main__':
 for p in sys.argv[1:]:
  d=np.fromfile(p+'.vec');out(p,d)


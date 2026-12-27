import numpy as np
from scipy import fft
n=989586; B=2*10**6
h=np.fromfile('heights');g=np.fromfile('gaps')*1e12
F=lambda v:fft.rfft(v,B)
I=lambda v:fft.irfft(v,B)
H=F(h)
def score(d):
 V=F(d)
 return g-(4/n)*I((H+V*5e-13)*V)[:g.size]
def assess(d):
 d=d-d.mean()*h
 s=score(d); k=s.argmin()
 print(np.percentile(s,[0,.0001,.001,.01,.1,1,2,5,10,20]),'k',k,'D',abs(d).max(),'x', (h+d*1e-12).min(), flush=True)
 print([(round(s[i],4),int(i)) for i in np.argsort(s)[:10]],flush=True)
 return d
if __name__=="__main__":
 import sys
 for p in sys.argv[1:]:
  d=np.fromfile(p)
  assess(d)


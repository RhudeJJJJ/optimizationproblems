from statac import *
import sys,subprocess,hashlib
from decimal import Decimal,getcontext
from fractions import Fraction
getcontext().prec=60
for tag in sys.argv[1:]:
 d=np.load(tag+'.npy')
 bits=53
 assert (h+d).min()>=-1e-14 and (h+d).max()<1024
 arr=np.rint((h+d)*2**bits).astype('<u8')
 raw=arr.tobytes()
 open(tag+'.raw','wb').write(raw)
 print(tag,'sha',hashlib.sha256(raw).hexdigest(), 'zeros',(arr==0).sum(),'std',d.std(), 'L1',abs(d).mean(),'Linf',max(abs(d)))
 S,M,K,N,J,D=map(int,subprocess.check_output(['./ac',str(n),'8'],input=raw).split())
 r=Fraction(2*n*M,S*S)
 print('S M K N J D',S,M,K,N,J,D)
 print('score',r,Decimal(r.numerator)/r.denominator,'improvement',Decimal(2*n*m)/s**2-Decimal(r.numerator)/r.denominator,flush=True)

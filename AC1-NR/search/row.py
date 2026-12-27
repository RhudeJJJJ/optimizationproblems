from eval import *
Q=1.5026402124150458; U=np.zeros(B)
U[:n]=h; e=(h>1.e-5).astype(float)
power=F(e)*F((U-Q/2)**2)*1e-5
for k,w in zip([1,5,23,101,457,1559,4096],[.6,.1,.025,.005,.001,.00025,.0001]):
 power+=w*F(np.r_[np.zeros(k),e[:-k]*e[k:]])*F((U-np.roll(U,-k))**2)
v=I(power)[:g.size]/n
w=1/np.maximum(v,1e-4)
w.tofile('roww')


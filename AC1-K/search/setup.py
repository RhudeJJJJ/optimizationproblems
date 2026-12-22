from scout import *
u=(h>.002)*1.
v=0
for k,w in zip([1,5,23,101,457,1559,4096],[.6,.1,.025,.005,.001,.00025,.0001]):
 v+=w*I(F(np.convolve(h,np.r_[1.,np.zeros(k-1),-1.])**2)*F(u[k:]*u[:-k]))[:2*n]
print(np.quantile(v[:-1][g<1e-8],[0,.01,.1,.25,.5,.75,.9,.99,1]))
np.clip((1400000/np.maximum(v,1))**.81,.1,1000).tofile('weight')

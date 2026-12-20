from statac import *
import scipy.fft as f,sys,time
B=2000000
F=lambda x:f.rfft(x,n=B,workers=4)
I=lambda x:f.irfft(x,n=B,workers=4)
R=np.sqrt(n)
H=F(h)/R
